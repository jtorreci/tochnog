#!/usr/bin/env python3
"""Apply the compiler-driven P3.3b InitState migration.

The legacy declarations must already have been removed from initia.cc and
tochnog.h.  GCC diagnostics identify every active bare use of a moved member.
The tool replaces that exact token with ``ini.<member>``, adds one function
entry alias, and repeats the syntax-only build until it is clean.  It preserves
source bytes by decoding and encoding through latin-1 (a one-to-one byte map).

With no source arguments, every canonical production and unit-test .cc
translation unit is checked.  A second invocation after a successful migration
performs no writes.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass
import json
import os
from functools import lru_cache
from pathlib import Path
import re
import subprocess
import sys
from typing import Iterable

ROOT = Path(__file__).resolve().parent.parent
ALIAS = "auto &ini = tn::current_run().init;"
ALIAS_RE = re.compile(
    r"\bauto\s*&\s*ini\s*=\s*"
    r"(?:tn::current_run\(\)|[A-Za-z_]\w*)\s*(?:\.|->)\s*init\s*;"
)
CONTROL_PARENS = {
    "if", "for", "while", "switch", "catch", "constexpr", "sizeof",
    "alignof", "decltype", "static_assert",
}


class CodemodError(RuntimeError):
    """A source location cannot be rewritten without risking semantics."""


@dataclass(frozen=True)
class Token:
    text: str
    start: int
    end: int


@dataclass(frozen=True)
class FunctionBody:
    name: str
    header_start: int
    open: int
    close: int


@dataclass(frozen=True)
class Missing:
    path: Path
    line: int
    column: int
    name: str


def read_source(path: Path) -> str:
    return path.read_bytes().decode("latin-1")


def write_source(path: Path, text: str) -> None:
    path.write_bytes(text.encode("latin-1"))


def line_column(text: str, offset: int) -> tuple[int, int]:
    line = text.count("\n", 0, offset) + 1
    start = text.rfind("\n", 0, offset) + 1
    return line, offset - start + 1


def source_path(name: str) -> Path:
    path = Path(name)
    if not path.is_absolute():
        path = ROOT / path
    try:
        path = path.resolve()
        path.relative_to(ROOT)
    except (OSError, ValueError) as exc:
        raise CodemodError(f"diagnostic points outside the repository: {name}") from exc
    if path.suffix not in (".cc", ".h"):
        raise CodemodError(f"refusing to rewrite non-C++ source: {path}")
    return path


def member_names() -> set[str]:
    header = (ROOT / "init_state.h").read_text(encoding="ascii")
    body = header.split("struct InitState {", 1)[1].split("\n};", 1)[0]
    names: set[str] = set()
    for line in body.splitlines():
        line = line.strip()
        if not line or line.startswith("//"):
            continue
        match = re.match(
            r"(?:long int|double|char|std::vector<double>)\s+\*?\s*"
            r"(\w+)\s*(?:\[|=|\{|;)",
            line,
        )
        if not match:
            raise CodemodError(f"init_state.h: unrecognized declaration: {line}")
        names.add(match.group(1))
    return names


@lru_cache(maxsize=1)
def dependency_root() -> Path:
    """Find the same dependencies that factory gate.sh links into its export."""
    local = ROOT / "external-downloads"
    if local.exists():
        return local
    result = subprocess.run(
        ["git", "rev-parse", "--git-common-dir"], cwd=ROOT,
        text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False,
    )
    if result.returncode == 0:
        main = (Path(result.stdout.strip()) / "..").resolve()
        candidate = main / "external-downloads"
        if candidate.exists():
            return candidate
    return local


def canonical_flags() -> list[str]:
    """Mirror the default auto-detected flags in scripts/build_safe.sh."""
    deps = dependency_root()
    flags = [
        "-Wall", "-D_REENTRANT", "-Ithird_party/superlu", "-I/usr/include",
    ]
    if (
        Path("/usr/lib/x86_64-linux-gnu/libsuperlu.so").is_file()
        or Path("/usr/lib/x86_64-linux-gnu/libsuperlu.a").is_file()
    ):
        flags.append("-I/usr/include/superlu")
    elif (deps / "superlu-6.0.1/lib/libsuperlu.a").is_file():
        flags.append("-I" + str(deps / "superlu-6.0.1/SRC"))
    elif (deps / "superlu-4.3/lib/libsuperlu_4.3.a").is_file():
        flags.append("-I" + str(deps / "superlu-4.3/SRC"))
    else:
        flags.append("-DSUPERLU_USE=0")

    suitesparse = deps / "suitesparse-7.14.1"
    if (
        (suitesparse / "lib/libcholmod.a").is_file()
        and (suitesparse / "lib/libumfpack.a").is_file()
    ):
        flags.extend([
            "-DTN_SUITESPARSE",
            "-I" + str(suitesparse / "include/suitesparse"),
        ])

    amgcl = deps / "amgcl-1.5.1"
    if (amgcl / "amgcl/make_solver.hpp").is_file():
        flags.extend(["-DTN_AMGCL", "-isystem", str(amgcl)])

    sqlite = deps / "numlib-runtime/include/sqlite3.h"
    if sqlite.is_file() and not Path("/usr/include/sqlite3.h").is_file():
        flags.append("-I" + str(sqlite.parent))
    return flags


def diagnostic_location(diagnostic: dict) -> str:
    locations = diagnostic.get("locations", [])
    if not locations:
        return "<unknown>"
    point = locations[0].get("caret", {})
    return "{}:{}:{}".format(
        point.get("file", "<unknown>"),
        point.get("line", 0),
        point.get("column", 0),
    )


def diagnose(source: Path, names: set[str]) -> tuple[list[Missing], list[str]]:
    command = [
        "g++", "-std=gnu++17", "-fsyntax-only", "-iquote", ".",
        "-fdiagnostics-format=json", "-fmax-errors=0", *canonical_flags(),
        str(source.relative_to(ROOT)),
    ]
    result = subprocess.run(
        command,
        cwd=ROOT,
        text=True,
        encoding="utf-8",
        errors="replace",
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env={**os.environ, "LC_ALL": "C"},
        check=False,
    )
    try:
        diagnostics = json.loads(result.stderr)
    except json.JSONDecodeError as exc:
        raise CodemodError(
            f"{source.relative_to(ROOT)}: compiler did not return JSON diagnostics:\n"
            f"{result.stderr}"
        ) from exc

    missing: set[Missing] = set()
    other: list[str] = []
    for diagnostic in diagnostics:
        if diagnostic.get("kind") not in ("error", "fatal error"):
            continue
        message = diagnostic.get("message", "")
        match = re.search(r"['‘]([^'’]+)['’] was not declared in this scope", message)
        locations = diagnostic.get("locations", [])
        if match and match.group(1) in names and locations:
            point = locations[0]["caret"]
            missing.add(Missing(
                source_path(point["file"]),
                int(point["line"]),
                int(point.get("byte-column", point["column"])),
                match.group(1),
            ))
        else:
            other.append(f"{diagnostic_location(diagnostic)}: {message}")
    if result.returncode and not missing and not other:
        raise CodemodError(
            f"{source.relative_to(ROOT)}: compiler failed without an error diagnostic"
        )
    return sorted(missing, key=lambda item: (
        str(item.path), item.line, item.column, item.name
    )), other


def mask_noncode(text: str) -> str:
    """Blank comments and literals while preserving every byte offset."""
    masked = list(text)
    i = 0
    n = len(text)
    while i < n:
        if text.startswith("//", i):
            end = text.find("\n", i + 2)
            if end < 0:
                end = n
            for j in range(i, end):
                masked[j] = " "
            i = end
            continue
        if text.startswith("/*", i):
            end = text.find("*/", i + 2)
            if end < 0:
                end = n - 2
            end = min(n, end + 2)
            for j in range(i, end):
                if masked[j] != "\n":
                    masked[j] = " "
            i = end
            continue
        if text[i] in ('"', "'"):
            quote = text[i]
            masked[i] = " "
            i += 1
            while i < n:
                if text[i] == "\\":
                    for j in range(i, min(n, i + 2)):
                        if masked[j] != "\n":
                            masked[j] = " "
                    i += 2
                    continue
                if text[i] == quote:
                    masked[i] = " "
                    i += 1
                    break
                if masked[i] != "\n":
                    masked[i] = " "
                i += 1
            continue
        i += 1
    return "".join(masked)


TOKEN_RE = re.compile(r"[A-Za-z_]\w*|::|->|[^\s]")


def tokens(masked: str) -> list[Token]:
    return [Token(match.group(0), match.start(), match.end())
            for match in TOKEN_RE.finditer(masked)]


def delimiter_pairs(items: list[Token], opening: str, closing: str) -> dict[int, int]:
    stack: list[int] = []
    pairs: dict[int, int] = {}
    for index, token in enumerate(items):
        if token.text == opening:
            stack.append(index)
        elif token.text == closing and stack:
            begin = stack.pop()
            pairs[begin] = index
            pairs[index] = begin
    return pairs


def function_bodies(masked: str, items: list[Token]) -> list[FunctionBody]:
    parens = delimiter_pairs(items, "(", ")")
    braces = delimiter_pairs(items, "{", "}")
    bodies: list[FunctionBody] = []
    for open_index, token in enumerate(items):
        if token.text != "{" or open_index not in braces:
            continue
        close_index = braces[open_index]
        previous = open_index - 1
        # The legacy procedural sources normally put ')' directly before the
        # body.  Qualifiers are accepted for modern helpers and tests.
        while previous >= 0 and items[previous].text in {
            "const", "noexcept", "override", "final",
        }:
            previous -= 1
        if previous >= 0 and items[previous].text == "try":
            previous -= 1  # function-try-block: int main(...) try { ... }
        if previous < 0 or items[previous].text != ")" or previous not in parens:
            continue
        paren_open = parens[previous]
        name_index = paren_open - 1
        if name_index < 0:
            continue
        name = items[name_index].text
        if not re.match(r"^[A-Za-z_]\w*$", name) or name in CONTROL_PARENS:
            continue
        if name == "constexpr" or (
            name_index > 0 and items[name_index - 1].text in {"if", "for", "while"}
        ):
            continue

        header_index = name_index - 1
        while header_index >= 0 and items[header_index].text not in {";", "{", "}"}:
            header_index -= 1
        header_start = items[header_index + 1].start if header_index + 1 < len(items) else 0
        bodies.append(FunctionBody(
            name=name,
            header_start=header_start,
            open=token.end,
            close=items[close_index].start,
        ))
    return sorted(bodies, key=lambda body: body.open)


def enclosing_function(bodies: Iterable[FunctionBody], offset: int) -> FunctionBody | None:
    candidates = [body for body in bodies if body.open <= offset < body.close]
    if not candidates:
        return None
    return max(candidates, key=lambda body: body.open)


def macro_definition_ranges(text: str) -> list[tuple[int, int]]:
    ranges: list[tuple[int, int]] = []
    lines = text.splitlines(keepends=True)
    offset = 0
    index = 0
    while index < len(lines):
        line = lines[index]
        if re.match(r"^[ \t]*#[ \t]*define\b", line):
            start = offset
            end = offset + len(line)
            while lines[index].rstrip("\r\n").endswith("\\") and index + 1 < len(lines):
                index += 1
                end += len(lines[index])
            ranges.append((start, end))
        else:
            offset += len(line)
            index += 1
            continue
        offset = end
        index += 1
    return ranges


def offset_at(text: str, path: Path, line: int, column: int) -> int:
    lines = text.splitlines(keepends=True)
    if line < 1 or line > len(lines):
        raise CodemodError(f"{path.relative_to(ROOT)}:{line}:{column}: invalid line")
    offset = sum(len(item) for item in lines[:line - 1]) + column - 1
    if offset < 0 or offset > len(text):
        raise CodemodError(f"{path.relative_to(ROOT)}:{line}:{column}: invalid column")
    return offset


def default_copy_lambda_ranges(
    masked: str,
    items: list[Token],
    body: FunctionBody,
) -> list[tuple[int, int, int]]:
    brackets = delimiter_pairs(items, "[", "]")
    parens = delimiter_pairs(items, "(", ")")
    braces = delimiter_pairs(items, "{", "}")
    ranges: list[tuple[int, int, int]] = []
    for index, token in enumerate(items):
        if (
            token.text != "[" or index not in brackets
            or token.start < body.open or token.start >= body.close
        ):
            continue
        close = brackets[index]
        capture = masked[token.end:items[close].start]
        if not any(part.strip() == "=" for part in capture.split(",")):
            continue
        after = close + 1
        if after < len(items) and items[after].text == "(":
            if after not in parens:
                continue
            after = parens[after] + 1
        while after < len(items) and items[after].text in {
            "mutable", "constexpr", "noexcept",
        }:
            after += 1
        if after < len(items) and items[after].text == "{" and after in braces:
            lambda_open = items[after].end
            lambda_close = items[braces[after]].start
            ranges.append((token.start, lambda_open, lambda_close))
    return ranges


def ensure_include(text: str, path: Path) -> str:
    if re.search(r"^[ \t]*#[ \t]*include\s*[<\"]run_context\.h[>\"]", text, re.M):
        return text
    if path.name == "run_context.h":
        raise CodemodError("run_context.h cannot include itself for an InitState alias")
    match = re.search(r"^[ \t]*#[ \t]*include\s*[<\"]tochnog\.h[>\"][^\n]*\n", text, re.M)
    if match:
        return text[:match.end()] + '#include "run_context.h"\n' + text[match.end():]
    match = re.search(r"^[ \t]*#[ \t]*include[^\n]*\n", text, re.M)
    if match:
        return text[:match.end()] + '#include "run_context.h"\n' + text[match.end():]
    raise CodemodError(f"{path.relative_to(ROOT)}: cannot place run_context.h include")


def alias_insertion(
    text: str,
    body: FunctionBody,
    binding_open: int | None = None,
) -> tuple[int, int, str]:
    opening = body.open if binding_open is None else binding_open
    line_start = text.rfind("\n", 0, opening) + 1
    leading = re.match(r"[ \t]*", text[line_start:opening]).group(0)
    indent = leading + "  "
    end = opening
    if end < len(text) and text[end] not in "\r\n":
        while end < len(text) and text[end] in " \t":
            end += 1
        return opening, end, f"\n{indent}{ALIAS}\n{indent}"
    return opening, opening, f"\n{indent}{ALIAS}"


def innermost_brace_scope(
    lexical: list[Token],
    offset: int,
) -> tuple[int, int] | None:
    braces = delimiter_pairs(lexical, "{", "}")
    candidates = [
        (lexical[opening].end, lexical[closing].start)
        for opening, closing in braces.items()
        if opening < closing and lexical[opening].end <= offset < lexical[closing].start
    ]
    return max(candidates, key=lambda scope: scope[0]) if candidates else None


def alias_binding_open(
    masked: str,
    lexical: list[Token],
    body: FunctionBody,
    first_use: int,
) -> int:
    """Find the innermost context-guard block that contains this use."""
    patterns = [
        r"\btn::RunScope\s+[A-Za-z_]\w*\s*\([^;]*\)\s*;",
        r"\b(?:tn::)?RunContext\s*\*\s*(?P<run>[A-Za-z_]\w*)\s*=\s*"
        r"tn::active_run\(\)\s*;\s*if\s*\(\s*(?P=run)\s*==\s*nullptr\s*\)\s*"
        r"return\s*;",
    ]
    candidates: list[tuple[int, int]] = []
    for pattern in patterns:
        for match in re.finditer(pattern, masked[body.open:first_use]):
            scope = innermost_brace_scope(lexical, body.open + match.start())
            if scope and scope[0] <= first_use < scope[1]:
                candidates.append((match.end(), scope[0]))
    return max(candidates)[1] if candidates else body.open


def visible_init_alias(
    masked: str,
    lexical: list[Token],
    body: FunctionBody,
    first_use: int,
) -> bool:
    """A valid alias in an enclosing scope is visible; a sibling's is not."""
    for match in ALIAS_RE.finditer(masked[body.header_start:first_use]):
        scope = innermost_brace_scope(lexical, body.header_start + match.start())
        if scope and scope[0] <= first_use < scope[1]:
            return True
    return False


def scoped_alias_insertion(
    text: str,
    masked: str,
    body: FunctionBody,
    first_use: int,
    binding_open: int,
) -> tuple[int, int, str] | None:
    """Place an alias after an existing same-block context guard.

    Unit tests and worker callbacks deliberately install a RunScope inside
    the function.  Error-exit helpers instead check active_run() for null.
    Binding ini before either guard would call current_run() without a context.
    The alias remains before every migrated use, immediately after the last
    applicable guard in the same brace block.
    """
    use_depth = masked.count("{", 0, first_use) - masked.count("}", 0, first_use)
    prefix = masked[binding_open:first_use]
    candidates: list[re.Match[str]] = []
    patterns = [
        r"\btn::RunScope\s+[A-Za-z_]\w*\s*\([^;]*\)\s*;",
        r"\b(?:tn::)?RunContext\s*\*\s*(?P<run>[A-Za-z_]\w*)\s*=\s*"
        r"tn::active_run\(\)\s*;\s*if\s*\(\s*(?P=run)\s*==\s*nullptr\s*\)\s*"
        r"return\s*;",
    ]
    for pattern in patterns:
        for match in re.finditer(pattern, prefix):
            end = binding_open + match.end()
            depth = masked.count("{", 0, end) - masked.count("}", 0, end)
            if depth == use_depth:
                candidates.append(match)
    if not candidates:
        return None
    position = binding_open + max(candidates, key=lambda match: match.end()).end()
    line_start = text.rfind("\n", 0, position) + 1
    indent = re.match(r"[ \t]*", text[line_start:position]).group(0)
    end = position
    if end < len(text) and text[end] not in "\r\n":
        while end < len(text) and text[end] in " \t":
            end += 1
        return position, end, f"\n{indent}{ALIAS}\n{indent}"
    return position, position, f"\n{indent}{ALIAS}"


def apply_missing(missing: list[Missing], names: set[str]) -> int:
    grouped: dict[Path, list[Missing]] = defaultdict(list)
    for item in missing:
        grouped[item.path].append(item)

    replacements = 0
    for path, items in grouped.items():
        text = read_source(path)
        masked = mask_noncode(text)
        lexical = tokens(masked)
        bodies = function_bodies(masked, lexical)
        macro_ranges = macro_definition_ranges(text)
        edits: list[tuple[int, int, str]] = []
        aliases: dict[tuple[int, int], FunctionBody] = {}
        rewritten_by_body: dict[tuple[int, int], list[int]] = defaultdict(list)

        for item in items:
            offset = offset_at(text, path, item.line, item.column)
            relative = path.relative_to(ROOT)
            if any(start <= offset < end for start, end in macro_ranges):
                raise CodemodError(
                    f"{relative}:{item.line}:{item.column}: diagnostic points into a "
                    "macro definition; fix the macro by hand"
                )
            if text[offset:offset + len(item.name)] != item.name:
                # assert() expands to a builtin macro and GCC points at the
                # assert token rather than its argument.  Accept only one
                # unambiguous whole-token occurrence on that source line;
                # actual project macro definitions were rejected above.
                line_start = text.rfind("\n", 0, offset) + 1
                line_end = text.find("\n", offset)
                if line_end < 0:
                    line_end = len(text)
                occurrences = list(re.finditer(
                    r"\b" + re.escape(item.name) + r"\b",
                    text[line_start:line_end],
                ))
                if len(occurrences) != 1:
                    found = text[offset:offset + max(20, len(item.name))]
                    raise CodemodError(
                        f"{relative}:{item.line}:{item.column}: expected {item.name!r}, "
                        f"found {found!r}; macro expansions require a hand fix"
                    )
                offset = line_start + occurrences[0].start()
            body = enclosing_function(bodies, offset)
            if body is None:
                raise CodemodError(
                    f"{relative}:{item.line}:{item.column}: cannot find an enclosing "
                    f"function for {item.name}; a file-scope/static initializer must "
                    "be migrated by hand"
                )
            edits.append((offset, offset + len(item.name), "ini." + item.name))
            binding_open = alias_binding_open(masked, lexical, body, offset)
            key = (body.open, binding_open)
            aliases[key] = body
            rewritten_by_body[key].append(offset)

        for (open_offset, binding_open), body in aliases.items():
            masked_region = masked[body.header_start:body.close]
            # A valid InitState alias and its generated member accesses are
            # rerunnable output.  Any other ini token is still a collision,
            # even when the function also contains a valid alias.
            unrelated_ini = ALIAS_RE.sub("", masked_region)
            unrelated_ini = re.sub(r"\bini\s*\.", "", unrelated_ini)
            if re.search(r"\bini\b", unrelated_ini):
                line, column = line_column(text, body.open)
                raise CodemodError(
                    f"{path.relative_to(ROOT)}:{line}:{column}: function {body.name} "
                    "already uses identifier ini"
                )
            for capture, lambda_open, lambda_close in default_copy_lambda_ranges(
                masked, lexical, body
            ):
                copied_use = any(
                    lambda_open <= offset < lambda_close
                    for offset in rewritten_by_body[(open_offset, binding_open)]
                )
                copied_use = copied_use or re.search(
                    r"\bini\s*\.\s*(?:" + "|".join(sorted(map(re.escape, names))) + r")\b",
                    masked[lambda_open:lambda_close],
                )
                if copied_use:
                    line, column = line_column(text, capture)
                    raise CodemodError(
                        f"{path.relative_to(ROOT)}:{line}:{column}: [=] lambda would "
                        "copy InitState through the ini reference; use [&]"
                    )
            first_use = min(rewritten_by_body[(open_offset, binding_open)])
            if not visible_init_alias(masked, lexical, body, first_use):
                insertion = scoped_alias_insertion(
                    text, masked, body, first_use, binding_open
                )
                edits.append(insertion or alias_insertion(text, body, binding_open))

        # Multiple diagnostics can name one token through different template
        # instantiations.  Deduplicate identical edits before applying them.
        unique_edits = sorted(set(edits), key=lambda edit: (edit[0], edit[1], edit[2]))
        for start, end, replacement in reversed(unique_edits):
            text = text[:start] + replacement + text[end:]
            if replacement.startswith("ini."):
                replacements += 1
        text = ensure_include(text, path)
        write_source(path, text)
    return replacements


def prepare_precision_includes(sources: list[Path]) -> int:
    """TN_PRECISION deliberately uses current_run() without an alias."""
    changed = 0
    for source in sources:
        text = read_source(source)
        if not re.search(r"\bTN_PRECISION\b", mask_noncode(text)):
            continue
        updated = ensure_include(text, source)
        if updated != text:
            write_source(source, updated)
            changed += 1
    return changed


def declaration_use(masked: str, token: Token) -> bool:
    """Recognize a direct local/parameter declarator, not an extern one."""
    boundary = max(
        masked.rfind(";", 0, token.start),
        masked.rfind("{", 0, token.start),
        masked.rfind("}", 0, token.start),
        masked.rfind("(", 0, token.start),
    )
    prefix = masked[boundary + 1:token.start]
    if re.search(r"\bextern\b", prefix):
        return False
    direct = re.search(
        r"(?:\blong(?:\s+int)?|\bint|\bdouble|\bchar|\bauto)\s*"
        r"(?:(?:\*|&|\bconst\b)\s*)*$",
        prefix,
    )
    if direct:
        return True
    # Later declarators in `double first=0., *second=nullptr` no longer
    # have the type in their own comma segment.  Accept only a bare pointer
    # or reference declarator, never an expression after an initializer.
    if not re.match(
        r"\s*(?:(?:const|static|constexpr)\s+)*"
        r"(?:long(?:\s+int)?|int|double|char|auto)\b",
        prefix,
    ):
        return False
    segment = prefix.rsplit(",", 1)[-1]
    return bool(re.fullmatch(r"\s*(?:(?:\*|&|\bconst\b)\s*)*", segment))


def shadow_scopes(
    masked: str,
    lexical: list[Token],
    bodies: list[FunctionBody],
    names: set[str],
) -> list[tuple[str, int, int]]:
    """Return parameter/local scopes for declarations of moved names."""
    braces = delimiter_pairs(lexical, "{", "}")
    containing_braces = [
        (lexical[opening].end, lexical[closing].start)
        for opening, closing in braces.items()
        if opening < closing
    ]
    scopes: list[tuple[str, int, int]] = []
    for token in lexical:
        if token.text not in names or not declaration_use(masked, token):
            continue
        functions = [
            body for body in bodies
            if body.header_start <= token.start < body.close
        ]
        if not functions:
            continue
        body = max(functions, key=lambda item: item.header_start)
        if token.start < body.open:
            scopes.append((token.text, body.open, body.close))
            continue
        blocks = [
            (opening, closing) for opening, closing in containing_braces
            if opening <= token.start < closing
        ]
        if blocks:
            opening, closing = max(blocks, key=lambda item: item[0])
            scopes.append((token.text, opening, closing))
    return scopes


def remaining_bare_uses(names: set[str]) -> list[str]:
    findings: list[str] = []
    paths = sorted([
        *ROOT.glob("*.cc"), *ROOT.glob("*.h"),
        *(ROOT / "tests/unit").glob("*.cc"),
    ])
    for path in paths:
        if path.name == "init_state.h":
            continue
        text = read_source(path)
        masked = mask_noncode(text)
        lexical = tokens(masked)
        shadows = shadow_scopes(masked, lexical, function_bodies(masked, lexical), names)
        for token in lexical:
            if token.text not in names:
                continue
            prefix = masked[:token.start]
            if re.search(r"(?:\.|->)\s*$", prefix):
                continue
            if declaration_use(masked, token):
                continue
            if any(
                name == token.text and opening <= token.start < closing
                for name, opening, closing in shadows
            ):
                continue
            line, column = line_column(text, token.start)
            findings.append(f"{path.relative_to(ROOT)}:{line}:{column}: {token.text}")
    return findings


def canonical_sources() -> list[Path]:
    # build_safe.sh selects sysposix; sysother and syssgi are alternative
    # platform implementations, not additional canonical translation units.
    # Unit tests are compiled by the same build and must be reproducible when
    # the orchestrator reruns this script on the integrated base.
    production = [
        path for path in ROOT.glob("*.cc")
        if path.name not in {"sysother.cc", "syssgi.cc"}
    ]
    return sorted([*production, *(ROOT / "tests/unit").glob("*.cc")])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "sources", nargs="*", type=Path,
        help="translation units to migrate (default: the canonical root sources)",
    )
    parser.add_argument(
        "--check", action="store_true",
        help="diagnose and scan without writing source files",
    )
    args = parser.parse_args()
    names = member_names()
    sources = args.sources or canonical_sources()
    sources = [source_path(str(path)) for path in sources]

    if not args.check:
        changed = prepare_precision_includes(sources)
        if changed:
            print(f"added run_context.h for TN_PRECISION in {changed} files")

    for source in sources:
        # GCC reports an undeclared identifier once per function.  Replacing
        # that occurrence reveals the next one, so converge this TU before
        # moving on.  Secondary type/declaration errors can be cascades of
        # the missing names; they become fatal only when no moved name remains.
        for iteration in range(1, 257):
            missing, other = diagnose(source, names)
            if not missing:
                if other:
                    raise CodemodError(
                        f"{source.relative_to(ROOT)}: non-codemod compiler errors:\n  "
                        + "\n  ".join(other)
                    )
                break
            print(
                f"iteration {iteration}: {source.relative_to(ROOT)}: "
                f"{len(missing)} diagnostics"
            )
            if args.check:
                for item in missing:
                    print(
                        f"{item.path.relative_to(ROOT)}:{item.line}:{item.column}: "
                        f"bare InitState member {item.name}"
                    )
                return 1
            replacements = apply_missing(missing, names)
            print(f"  rewrote {replacements} uses")
        else:
            raise CodemodError(
                f"{source.relative_to(ROOT)}: migration did not converge after 256 passes"
            )

    findings = remaining_bare_uses(names)
    if findings:
        print(
            "Remaining bare moved names (including inactive #if branches); "
            "convert or justify each by hand:\n  " + "\n  ".join(findings),
            file=sys.stderr,
        )
        return 1
    print("InitState codemod: syntax checks and bare-use scan are clean")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (CodemodError, OSError, ValueError) as exc:
        print(f"codemod_init_state: {exc}", file=sys.stderr)
        sys.exit(1)
