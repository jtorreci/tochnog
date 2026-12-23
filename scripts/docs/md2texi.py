#!/usr/bin/env python3
"""Generate Texinfo bodies from the Markdown documentation sources.

Directory input uses its README.md for chapter grouping and page order. Every
Markdown page in the directory is retained; unlisted pages are appended in an
"Additional pages" chapter. File inputs produce one chapter per document, which
is used for the verification manual.

    scripts/docs/md2texi.py --manual user --output body.texi ProjectDocs/manual-user
    scripts/docs/md2texi.py --manual verification --output body.texi DOCUMENT ...

Conversion problems are diagnosed on stderr. A malformed or missing page is
replaced by readable fallback content instead of aborting the whole manual.
"""

import argparse
from dataclasses import dataclass, field
from pathlib import Path
import re
import sys
import textwrap
import unicodedata


CANON = [
    ("Description", ("description", "what it does", "purpose", "overview", "descripción",
                     "why it is useful", "model")),
    ("Syntax", ("syntax", "usage", "input syntax", "uso", "sintaxis", "record")),
    ("Parameters", ("parameters", "parámetros", "values", "options", "arguments")),
    ("Example", ("example", "examples", "ejemplo", "ejemplos")),
    ("Output", ("output", "results", "salida")),
    ("Notes", ("notes", "behaviour to know", "behavior", "limitations", "notas", "remarks")),
    ("Where", ("where", "files and functions", "files", "archivos y funciones", "source files")),
    ("Implementation", ("implementation details", "implementation", "detalles de implementación",
                        "implementación", "technical details")),
    ("External dependencies", ("external dependencies", "external features", "dependencies",
                               "dependencias")),
    ("Hardcoded parameters", ("hardcoded parameters", "hard-coded parameters", "constants and limits")),
    ("Pending refactorings", ("pending refactorings", "future work", "trabajo futuro", "pending work")),
    ("Verification", ("validation", "tests", "verification", "validación")),
    ("Differences with the Professional version",
     ("differences with the professional version", "diferencias con la versión professional",
      "differences with professional")),
    ("See also", ("see also", "related pages")),
    ("History", ("history", "historial")),
]

MANUAL_INFO = {
    "user": ("tochnog-user", "Tochnog GNU User Manual"),
    "developer": ("tochnog-developer", "Tochnog GNU Developer Manual"),
    "verification": ("tochnog-verification", "Tochnog GNU Verification Manual"),
}

LIST_ITEM = re.compile(r"^(\s*)([-+*]|\d+[.)])\s+(.*)$")
IMAGE = re.compile(r"^\s*!\[([^\]]*)\]\(([^)\s]+)\)\s*$")
LINK = re.compile(r"\[([^\]]+)\]\(([^)\s]+)(?:\s+['\"][^)]*['\"])?\)")
INLINE = re.compile(
    r"(`+)(.+?)\1"
    r"|!\[([^\]]*)\]\(([^)\s]+)\)"
    r"|\[([^\]]+)\]\(([^)\s]+)(?:\s+['\"][^)]*['\"])?\)"
    r"|\*\*(.+?)\*\*"
    r"|__(.+?)__"
    r"|(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])"
    r"|(?<![\w_])_(?!\s)(.+?)(?<!\s)_(?![\w_])",
    re.S,
)


def canonical(heading):
    value = heading.strip().lower()
    for name, variants in CANON:
        if value in variants or any(value.startswith(variant) for variant in variants):
            return name
    return heading.strip()


def escape(text):
    return text.replace("@", "@@").replace("{", "@{").replace("}", "@}")


def argument(text):
    return escape(text).replace(",", "@comma{}")


def unescape_markdown(text):
    return re.sub(r"\\([\\`*_{}\[\]()#+\-.!|>])", r"\1", text)


def slug(value):
    value = unicodedata.normalize("NFKD", value).encode("ascii", "ignore").decode("ascii")
    value = re.sub(r"[^A-Za-z0-9_-]+", "-", value).strip("-")
    return value or "page"


def node_name(manual, stem):
    return manual + "-" + slug(stem)


def plain_text(text):
    text = re.sub(r"!\[([^\]]*)\]\([^)]*\)", r"\1", text)
    text = LINK.sub(r"\1", text)
    text = re.sub(r"(`+)(.+?)\1", r"\2", text)
    return text.replace("**", "").replace("__", "").replace("*", "").strip()


def split_row(line):
    line = line.strip()
    if line.startswith("|"):
        line = line[1:]
    if line.endswith("|") and not line.endswith(r"\|"):
        line = line[:-1]
    cells, current, in_code = [], [], False
    index = 0
    while index < len(line):
        char = line[index]
        if char == "`":
            in_code = not in_code
        if char == "\\" and index + 1 < len(line) and line[index + 1] == "|":
            current.append("|")
            index += 2
            continue
        if char == "|" and not in_code:
            cells.append("".join(current).strip())
            current = []
        else:
            current.append(char)
        index += 1
    cells.append("".join(current).strip())
    return cells


def table_separator(line):
    cells = split_row(line)
    return bool(cells) and all(re.fullmatch(r":?-{3,}:?", cell.replace(" ", "")) for cell in cells)


@dataclass
class Diagnostics:
    warnings = 0

    def warn(self, source, message):
        self.warnings += 1
        print("%s: %s" % (source, message), file=sys.stderr)


@dataclass
class Context:
    manual: str
    diagnostics: Diagnostics
    nodes: dict = field(default_factory=dict)
    source: Path = Path(".")

    def for_source(self, source):
        return Context(self.manual, self.diagnostics, self.nodes, source)


class Renderer:
    def __init__(self, context, page_mode=True):
        self.ctx = context
        self.page_mode = page_mode

    def inline(self, text):
        output, position = [], 0
        for match in INLINE.finditer(text):
            output.append(escape(unescape_markdown(text[position:match.start()])))
            if match.group(1):
                output.append("@code{" + escape(match.group(2)) + "}")
            elif match.group(3) is not None:
                caption = match.group(3)
                self.ctx.diagnostics.warn(self.ctx.source, "inline image emitted as its caption")
                output.append("@emph{" + self.inline(caption) + "}")
            elif match.group(5) is not None:
                output.append(self.link(match.group(5), match.group(6)))
            elif match.group(7) is not None:
                output.append("@strong{" + self.inline(match.group(7)) + "}")
            elif match.group(8) is not None:
                output.append("@strong{" + self.inline(match.group(8)) + "}")
            elif match.group(9) is not None:
                output.append("@emph{" + self.inline(match.group(9)) + "}")
            else:
                output.append("@emph{" + self.inline(match.group(10)) + "}")
            position = match.end()
        output.append(escape(unescape_markdown(text[position:])))
        return "".join(output)

    def link(self, label, target):
        if target.startswith(("http://", "https://", "mailto:")):
            return "@uref{%s,%s}" % (argument(target), self.inline(label).replace(",", "@comma{}"))
        if target.startswith("#"):
            self.ctx.diagnostics.warn(self.ctx.source, "same-page anchor has no node: " + target)
            return self.inline(label)
        target_path = target.split("#", 1)[0]
        resolved = (self.ctx.source.parent / target_path).resolve()
        node = self.ctx.nodes.get(resolved)
        if node:
            manual, node_name_value = node
            if manual == self.ctx.manual:
                return "@ref{%s}" % node_name_value
            filename, title = MANUAL_INFO[manual]
            rendered = self.inline(label).replace(",", "@comma{}")
            return "@ref{%s,%s,%s,%s,%s}" % (node_name_value, rendered, rendered,
                                               filename, argument(title))
        if not resolved.exists():
            self.ctx.diagnostics.warn(self.ctx.source, "broken link: " + target)
            return self.inline(label)
        parts = resolved.parts
        other_manual = None
        if "manual-user" in parts:
            other_manual = "user"
        elif "manual-developer" in parts:
            other_manual = "developer"
        elif resolved.name == "DIVERGENCES-PROFESSIONAL.md":
            other_manual = "verification"
        if target_path.endswith("/") and other_manual:
            filename, title = MANUAL_INFO[other_manual]
            rendered = self.inline(label).replace(",", "@comma{}")
            return "@ref{Top,%s,%s,%s,%s}" % (rendered, rendered, filename, argument(title))
        if other_manual and resolved.suffix == ".md":
            node_value = node_name(other_manual, resolved.stem)
            if resolved.name == "DIVERGENCES-PROFESSIONAL.md":
                node_value = node_name("verification", resolved.stem)
            filename, title = MANUAL_INFO[other_manual]
            rendered = self.inline(label).replace(",", "@comma{}")
            return "@ref{%s,%s,%s,%s,%s}" % (node_value, rendered, rendered,
                                               filename, argument(title))
        self.ctx.diagnostics.warn(self.ctx.source, "link has no generated node: " + target)
        return self.inline(label)

    def heading(self, level, title):
        title = canonical(plain_text(title))
        if self.page_mode:
            command = {2: "subsection", 3: "subsubsection"}.get(level, "subsubheading")
        else:
            command = {2: "section", 3: "subsection", 4: "subsubsection"}.get(level, "subsubheading")
        return "@%s %s" % (command, self.inline(title))

    def image(self, match):
        caption, target = match.group(1), match.group(2)
        source = (self.ctx.source.parent / target).resolve()
        if not source.is_file():
            self.ctx.diagnostics.warn(self.ctx.source, "missing figure: " + target)
            return "@emph{%s}" % self.inline(caption or target)
        if source.suffix.lower() == ".svg" and not any(source.with_suffix(ext).is_file()
                                                        for ext in (".pdf", ".png")):
            self.ctx.diagnostics.warn(self.ctx.source,
                                      "figure has no PDF or PNG print counterpart: " + target)
            return "@emph{%s}" % self.inline(caption or target)
        base = target.rsplit(".", 1)[0]
        extension = source.suffix.lower().lstrip(".")
        return "\n".join([
            "@float Figure",
            "@ifhtml",
            "@image{%s,,,%s,%s}" % (base, argument(caption), extension),
            "@end ifhtml",
            "@iftex",
            "@image{%s,,,%s}" % (base, argument(caption)),
            "@end iftex",
            "@caption{%s}" % self.inline(caption),
            "@end float",
        ])

    def table(self, lines, start):
        rows, index = [], start
        while index < len(lines) and lines[index].strip().startswith("|"):
            rows.append(lines[index])
            index += 1
        if len(rows) < 2 or not table_separator(rows[1]):
            return None, start
        header = split_row(rows[0])
        width = len(header)
        fractions = [".30", ".70"] if width == 2 else ["%.3f" % (1.0 / width)] * width
        output = ["@multitable @columnfractions " + " ".join(fractions)]
        output.append("@headitem " + " @tab ".join(self.inline(cell) for cell in header))
        for row in rows[2:]:
            cells = split_row(row)
            if len(cells) != width:
                self.ctx.diagnostics.warn(self.ctx.source, "table row padded to the header width")
                cells = (cells + [""] * width)[:width]
            output.append("@item " + " @tab ".join(self.inline(cell) for cell in cells))
        output.append("@end multitable")
        return "\n".join(output), index

    def list_block(self, lines, start):
        first = LIST_ITEM.match(lines[start])
        base = len(first.group(1).expandtabs(4))
        ordered = first.group(2)[0].isdigit()
        output = ["@enumerate" if ordered else "@itemize"]
        index = start
        while index < len(lines):
            match = LIST_ITEM.match(lines[index])
            if not match or len(match.group(1).expandtabs(4)) != base \
                    or match.group(2)[0].isdigit() != ordered:
                break
            content = match.group(3)
            index += 1
            body = []
            while index < len(lines):
                candidate = lines[index]
                if candidate.strip():
                    indent = len(candidate) - len(candidate.lstrip(" "))
                    nested = LIST_ITEM.match(candidate)
                    if nested and len(nested.group(1).expandtabs(4)) <= base:
                        break
                    if not nested and indent < base:
                        break
                    if not nested and indent == base:
                        break
                body.append(candidate)
                index += 1
            item_text = content + "\n" + textwrap.dedent("\n".join(body))
            rendered = self.blocks(item_text.splitlines())
            output.append("@item\n" + rendered)
        output.append("@end enumerate" if ordered else "@end itemize")
        return "\n".join(output), index

    def blocks(self, lines):
        output, paragraph = [], []

        def flush():
            if paragraph:
                output.append(self.inline(" ".join(part.strip() for part in paragraph)))
                paragraph.clear()

        index = 0
        while index < len(lines):
            line = lines[index]
            stripped = line.strip()
            if not stripped:
                flush()
                index += 1
                continue
            if stripped.startswith("```"):
                flush()
                language = stripped[3:].strip()
                code = []
                index += 1
                while index < len(lines) and not lines[index].strip().startswith("```"):
                    code.append(lines[index])
                    index += 1
                if index == len(lines):
                    self.ctx.diagnostics.warn(self.ctx.source, "unterminated fenced code block")
                else:
                    index += 1
                # The whole block is one part: joining the lines with the block
                # separator would put a blank line between every code line.
                output.append("\n".join(
                    ["@example" + (" " + escape(language) if language else "")]
                    + [escape(part) for part in code]
                    + ["@end example"]))
                continue
            heading = re.match(r"^(#{2,6})\s+(.+?)\s*$", stripped)
            if heading:
                flush()
                output.append(self.heading(len(heading.group(1)), heading.group(2)))
                index += 1
                continue
            image = IMAGE.match(line)
            if image:
                flush()
                output.append(self.image(image))
                index += 1
                continue
            if stripped.startswith("|"):
                table, new_index = self.table(lines, index)
                if table is not None:
                    flush()
                    output.append(table)
                    index = new_index
                    continue
            if LIST_ITEM.match(line):
                flush()
                rendered, index = self.list_block(lines, index)
                output.append(rendered)
                continue
            if stripped.startswith(">"):
                flush()
                quote = []
                while index < len(lines) and lines[index].strip().startswith(">"):
                    part = lines[index].strip()[1:]
                    quote.append(part[1:] if part.startswith(" ") else part)
                    index += 1
                output.append("@quotation\n" + self.blocks(quote) + "\n@end quotation")
                continue
            if stripped.startswith("# "):
                index += 1
                continue
            paragraph.append(line)
            index += 1
        flush()
        return "\n\n".join(part for part in output if part != "")


def read_text(path, diagnostics):
    try:
        return path.read_text(encoding="utf-8")
    except (OSError, UnicodeError) as error:
        diagnostics.warn(path, "cannot read page: %s" % error)
        return ""


def page_title(path, text):
    match = re.search(r"^#\s+(.+?)\s*$", text, re.M)
    return plain_text(match.group(1)) if match else path.stem


def without_title(text):
    return re.sub(r"^#\s+.+?\s*$", "", text, count=1, flags=re.M).splitlines()


@dataclass
class Chapter:
    title: str
    pages: list


def directory_chapters(directory, diagnostics):
    readme = directory / "README.md"
    text = read_text(readme, diagnostics)
    disk_pages = sorted(path for path in directory.glob("*.md") if path.name != "README.md")
    if not text:
        diagnostics.warn(readme, "README is absent or empty; using alphabetical page order")
        return "", [Chapter("Pages", disk_pages)], disk_pages
    intro = text.split("\n## ", 1)[0]
    chapters = []
    matches = list(re.finditer(r"^##\s+(.+?)\s*$", text, re.M))
    listed = set()
    for number, match in enumerate(matches):
        end = matches[number + 1].start() if number + 1 < len(matches) else len(text)
        body = text[match.end():end]
        pages = []
        for link in LINK.finditer(body):
            target = (directory / link.group(2).split("#", 1)[0]).resolve()
            if target.parent != directory.resolve() or target.suffix != ".md" or not target.is_file():
                continue
            if target in listed:
                diagnostics.warn(readme, "duplicate README page retained only once: " + target.name)
                continue
            listed.add(target)
            pages.append(target)
        chapters.append(Chapter(plain_text(match.group(1)), pages))
    unlisted = [path for path in disk_pages if path.resolve() not in listed]
    if unlisted:
        diagnostics.warn(readme, "%d unlisted pages added to Additional pages" % len(unlisted))
        chapters.append(Chapter("Additional pages", unlisted))
    if not chapters:
        chapters = [Chapter("Pages", disk_pages)]
    return intro, chapters, disk_pages


def make_nodes(manual, pages, diagnostics):
    nodes, used = {}, set()
    for page in pages:
        base = node_name(manual, page.stem)
        value = base
        suffix = 2
        while value in used:
            value = "%s-%d" % (base, suffix)
            suffix += 1
        if value != base:
            diagnostics.warn(page, "node name collision resolved as " + value)
        used.add(value)
        nodes[page.resolve()] = (manual, value)
    return nodes


def node_line(node, next_node="", previous="", up="Top"):
    return "@node %s, %s, %s, %s" % (node, next_node, previous, up)


def render_page(path, context):
    text = read_text(path, context.diagnostics)
    title = page_title(path, text)
    try:
        body = Renderer(context.for_source(path)).blocks(without_title(text))
    except Exception as error:  # A single page must not prevent the other manuals from building.
        context.diagnostics.warn(path, "conversion failed; emitting literal Markdown: %s" % error)
        body = "@example\n" + escape(text) + "\n@end example"
    return title, body


def generate_directory(directory, manual, diagnostics):
    intro, chapters, pages = directory_chapters(directory, diagnostics)
    nodes = make_nodes(manual, pages, diagnostics)
    context = Context(manual, diagnostics, nodes, directory / "README.md")
    chapter_nodes = ["%s-chapter-%03d" % (manual, number) for number in range(1, len(chapters) + 1)]
    navigation = chapter_nodes + ([manual + "-command-index"] if manual == "user" else [])
    output = []
    if intro.strip():
        output.append(Renderer(context).blocks(without_title(intro)))
    output.append("@menu")
    for number, chapter in enumerate(chapters):
        output.append("* %s:: %s" % (chapter_nodes[number], escape(chapter.title)))
    if manual == "user":
        output.append("* %s-command-index:: Command index" % manual)
    output.append("@end menu")
    for number, chapter in enumerate(chapters):
        next_node = navigation[number + 1] if number + 1 < len(navigation) else ""
        previous = navigation[number - 1] if number else ""
        output.extend(["", node_line(chapter_nodes[number], next_node, previous),
                       "@chapter " + escape(chapter.title)])
        if chapter.pages:
            output.append("@menu")
            for page in chapter.pages:
                title = page_title(page, read_text(page, diagnostics))
                output.append("* %s:: %s" % (nodes[page.resolve()][1], escape(title)))
            output.append("@end menu")
        for page_number, page in enumerate(chapter.pages):
            next_page = (nodes[chapter.pages[page_number + 1].resolve()][1]
                         if page_number + 1 < len(chapter.pages) else "")
            previous_page = nodes[chapter.pages[page_number - 1].resolve()][1] if page_number else ""
            title, body = render_page(page, context)
            output.extend(["", node_line(nodes[page.resolve()][1], next_page, previous_page,
                                         chapter_nodes[number]),
                           "@section " + escape(title)])
            if manual == "user":
                output.append("@findex " + escape(page.stem))
            output.append(body)
    if manual == "user":
        previous = chapter_nodes[-1] if chapter_nodes else ""
        output.extend(["", node_line(manual + "-command-index", "", previous),
                       "@chapter Command index", "@printindex fn"])
    return "\n".join(output) + "\n", len(pages)


def document_title(path, text):
    if text:
        return page_title(path, text)
    if path.name == "DIVERGENCES-PROFESSIONAL.md":
        return "Divergences with Tochnog Professional"
    if path.name == "VERIFICATION.md":
        return "Verification"
    if path.name == "README.md" and path.parent.name == "validation-suite":
        return "Validation suite"
    return plain_text(path.stem.replace("-", " "))


def document_node(nodes, manual, path):
    entry = nodes.get(path.resolve())
    return entry[1] if entry else node_name(manual, path.stem)


def generate_documents(documents, manual, diagnostics):
    nodes = make_nodes(manual, [path for path in documents if path.is_file()], diagnostics)
    context = Context(manual, diagnostics, nodes)
    output = ["@menu"]
    titles = []
    for path in documents:
        text = read_text(path, diagnostics) if path.is_file() else ""
        titles.append(document_title(path, text))
        node = document_node(nodes, manual, path)
        output.append("* %s:: %s" % (node, escape(titles[-1])))
    output.append("@end menu")
    for number, path in enumerate(documents):
        node = document_node(nodes, manual, path)
        next_node = (document_node(nodes, manual, documents[number + 1])
                     if number + 1 < len(documents) else "")
        previous = document_node(nodes, manual, documents[number - 1]) if number else ""
        output.extend(["", node_line(node, next_node, previous), "@chapter " + escape(titles[number])])
        if not path.is_file():
            diagnostics.warn(path, "document is missing; emitting a placeholder chapter")
            output.append("This document has not been added yet. This placeholder keeps the manual structure complete.")
            continue
        try:
            output.append(Renderer(context.for_source(path), page_mode=False).blocks(without_title(
                read_text(path, diagnostics))))
        except Exception as error:
            diagnostics.warn(path, "conversion failed; emitting literal Markdown: %s" % error)
            output.append("@example\n" + escape(read_text(path, diagnostics)) + "\n@end example")
    return "\n".join(output) + "\n", len(documents)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--manual", required=True, choices=tuple(MANUAL_INFO))
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("inputs", nargs="+", type=Path)
    args = parser.parse_args()
    diagnostics = Diagnostics()
    inputs = [path.resolve() for path in args.inputs]
    if len(inputs) == 1 and inputs[0].is_dir():
        generated, count = generate_directory(inputs[0], args.manual, diagnostics)
    else:
        generated, count = generate_documents(inputs, args.manual, diagnostics)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    # A Texinfo comment, not a "%" line: Texinfo ignores "@comment", but it
    # prints a "%" line as ordinary text in the manual.
    args.output.write_text("@comment Generated by scripts/docs/md2texi.py; do not edit.\n"
                           + generated, encoding="utf-8")
    print("%s: %d documents, %d conversion warnings" % (args.output, count, diagnostics.warnings))
    return 0


if __name__ == "__main__":
    sys.exit(main())
