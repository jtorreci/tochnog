#!/usr/bin/env python3
"""Generate the keyword reference of the Tochnog GNU user manual.

Inputs (repository-relative):
  ProjectDocs/pro-keywords-2026-11-24.txt   section<TAB>keyword of the Professional manual
  ProjectDocs/manual-user/*.md              one page per keyword or topic
  ProjectDocs/DIVERGENCES-PROFESSIONAL.md   divergence rows (classes A-D)
  database.cc (now and at the initial commit) for the "new in GNU" badge

Outputs in ProjectDocs/user-manual/generated/:
  keywords-init.tex, keywords-data.tex, topics.tex, coverage.tex, report.txt

Standard library only. Run from anywhere: python3 manual_gen.py
"""
import os
import re
import subprocess
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
MANUAL = os.path.dirname(HERE)
REPO = os.path.dirname(os.path.dirname(MANUAL))
PAGES = os.path.join(REPO, "ProjectDocs", "manual-user")
KEYWORDS = os.path.join(REPO, "ProjectDocs", "pro-keywords-2026-11-24.txt")
DIVERGENCES = os.path.join(REPO, "ProjectDocs", "DIVERGENCES-PROFESSIONAL.md")
OUT = os.path.join(MANUAL, "generated")
INITIAL_COMMIT = "a2407e0"

# ------------------------------------------------------------------ escaping

SPECIAL = {
    "\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#",
    "_": r"\_", "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}",
    "^": r"\textasciicircum{}",
}


def esc(text):
    return "".join(SPECIAL.get(c, c) for c in text)


def esc_code(text):
    """Inline code: escaped, breakable after underscores and slashes."""
    out = esc(text)
    out = out.replace(r"\_", r"\_\allowbreak{}").replace("/", r"/\allowbreak{}")
    return r"\texttt{" + out + "}"


def kw_label(name):
    return "kw:" + name


def page_label(name):
    return "page:" + name


# ------------------------------------------------------------------ inline markdown

INLINE = re.compile(
    r"(`+)(.+?)\1"                       # code span
    r"|\[([^\]]+)\]\(([^)\s]+)\)"        # link
    r"|\*\*(.+?)\*\*"                    # bold
    r"|(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])"  # italic
)


class Ctx:
    def __init__(self, keywords, pages):
        self.keywords = keywords
        self.pages = pages


def link_target(url, ctx):
    m = re.match(r"(?:\.\./)?(?:manual-user/)?([A-Za-z0-9_\-]+)\.md(?:#.*)?$", url)
    if m:
        name = m.group(1)
        if name in ctx.keywords:
            return kw_label(name)
        if name in ctx.pages:
            return page_label(name)
    return None


def inline(text, ctx):
    out, pos = [], 0
    for m in INLINE.finditer(text):
        out.append(esc(text[pos:m.start()]))
        if m.group(1):
            out.append(esc_code(m.group(2)))
        elif m.group(3):
            label = link_target(m.group(4), ctx)
            body = inline(m.group(3), ctx)
            if label:
                out.append(r"\hyperref[" + label + "]{" + body + "}")
            elif m.group(4).startswith("http"):
                out.append(r"\href{" + m.group(4).replace("%", r"\%").replace("#", r"\#")
                           + "}{" + body + "}")
            else:
                out.append(body)
        elif m.group(5):
            out.append(r"\textbf{" + inline(m.group(5), ctx) + "}")
        else:
            out.append(r"\emph{" + inline(m.group(6), ctx) + "}")
        pos = m.end()
    out.append(esc(text[pos:]))
    return "".join(out)


# ------------------------------------------------------------------ block markdown

LIST_ITEM = re.compile(r"^(\s*)([-*+]|\d+[.)])\s+(.*)$")


def split_row(line):
    line = line.strip()
    if line.startswith("|"):
        line = line[1:]
    if line.endswith("|"):
        line = line[:-1]
    # a | inside a code span is not a separator
    cells, cur, in_code = [], [], False
    for c in line:
        if c == "`":
            in_code = not in_code
        if c == "|" and not in_code:
            cells.append("".join(cur).strip())
            cur = []
        else:
            cur.append(c)
    cells.append("".join(cur).strip())
    return cells


def render_table(rows, ctx):
    header = split_row(rows[0])
    body = [split_row(r) for r in rows[2:]] if len(rows) > 1 else []
    n = len(header)
    spec = "@{}" + ("l" if n > 1 else "X") + "X" * (n - 1) + "@{}"
    if n > 1 and max((len(r[0]) for r in body), default=0) > 28:
        spec = "@{}" + "X" * n + "@{}"
    lines = [r"\begin{xltabular}{\linewidth}{" + spec + "}", r"\toprule"]
    lines.append(" & ".join(r"\textsf{\bfseries\small " + inline(h, ctx) + "}" for h in header)
                 + r" \\ \midrule\endhead")
    for r in body:
        r = (r + [""] * n)[:n]
        lines.append(" & ".join(r"\small " + inline(c, ctx) for c in r) + r" \\")
    lines.append(r"\bottomrule")
    lines.append(r"\end{xltabular}")
    return "\n".join(lines)


def render_list(items, ctx):
    """items: list of (indent, ordered, text)."""
    out, stack = [], []
    for indent, ordered, text in items:
        while stack and indent < stack[-1][0]:
            out.append(r"\end{" + stack.pop()[1] + "}")
        if not stack or indent > stack[-1][0]:
            env = "enumerate" if ordered else "itemize"
            stack.append((indent, env))
            out.append(r"\begin{" + env + "}")
        out.append(r"\item " + inline(text, ctx))
    while stack:
        out.append(r"\end{" + stack.pop()[1] + "}")
    return "\n".join(out)


def render_blocks(lines, ctx):
    out, i, n = [], 0, len(lines)
    para = []

    def flush():
        if para:
            out.append(inline(" ".join(s.strip() for s in para), ctx))
            out.append("")
            para.clear()

    while i < n:
        line = lines[i]
        s = line.strip()
        if s.startswith("```"):
            flush()
            lang = s[3:].strip().lower()
            j = i + 1
            code = []
            while j < n and not lines[j].strip().startswith("```"):
                code.append(lines[j].rstrip("\n"))
                j += 1
            opt = "[language=tochnog]" if lang in ("", "tochnog", "text", "dat") else ""
            out.append(r"\begin{lstlisting}" + opt)
            out.extend(code)
            out.append(r"\end{lstlisting}")
            i = j + 1
            continue
        if s.startswith("|"):
            flush()
            rows = []
            while i < n and lines[i].strip().startswith("|"):
                rows.append(lines[i])
                i += 1
            out.append(render_table(rows, ctx))
            continue
        if LIST_ITEM.match(line):
            flush()
            items = []
            while i < n:
                m = LIST_ITEM.match(lines[i])
                if m:
                    items.append([len(m.group(1).expandtabs(4)), m.group(2)[0].isdigit(),
                                  m.group(3)])
                    i += 1
                elif lines[i].strip() and items and lines[i].startswith((" ", "\t")) \
                        and not lines[i].strip().startswith("```"):
                    items[-1][2] += " " + lines[i].strip()
                    i += 1
                else:
                    break
            out.append(render_list(items, ctx))
            out.append("")
            continue
        if s.startswith(">"):
            flush()
            quote = []
            while i < n and lines[i].strip().startswith(">"):
                quote.append(lines[i].strip()[1:].strip())
                i += 1
            out.append(r"\begin{quote}" + inline(" ".join(quote), ctx) + r"\end{quote}")
            continue
        if s.startswith("###"):
            flush()
            out.append(r"\paragraph{" + inline(s.lstrip("#").strip(), ctx) + "}")
            i += 1
            continue
        if not s:
            flush()
            i += 1
            continue
        para.append(line)
        i += 1
    flush()
    return "\n".join(out).strip()


# ------------------------------------------------------------------ pages

CANON = [
    ("Description", ("description", "what it does", "purpose", "overview", "descripción",
                     "why it is useful", "model")),
    ("Syntax", ("syntax", "usage", "input syntax", "uso", "sintaxis", "record")),
    ("Parameters", ("parameters", "parámetros", "values", "options", "arguments")),
    ("Example", ("example", "examples", "ejemplo", "ejemplos")),
    ("Output", ("output", "results", "salida")),
    ("Notes", ("notes", "behaviour to know", "behavior", "limitations", "notas", "remarks")),
    ("Verification", ("validation", "tests", "verification", "validación")),
    ("Differences", ("differences with the professional version", "diferencias con la versión professional",
                     "differences with professional")),
    ("Future work", ("future work", "trabajo futuro")),
]
SPANISH_MARKERS = ("## Uso", "## Parámetros", "## Descripción", "## Ejemplo")


def canonical(heading):
    h = heading.strip().lower()
    for canon, keys in CANON:
        if h in keys or any(h.startswith(k) for k in keys):
            return canon
    return None


def read_page(path):
    with open(path, encoding="utf-8") as f:
        text = f.read()
    sections, cur, title = [], None, None
    for line in text.split("\n"):
        if line.startswith("# ") and title is None:
            title = line[2:].strip()
            cur = ("", [])
            sections.append(cur)
            continue
        if line.startswith("## "):
            cur = (line[3:].strip(), [])
            sections.append(cur)
            continue
        if cur is None:
            cur = ("", [])
            sections.append(cur)
        cur[1].append(line)
    spanish = any(m in text for m in SPANISH_MARKERS)
    return title, sections, spanish


# ------------------------------------------------------------------ divergences

CLASS_ENV = {"A": "divergence", "B": "knowndiff", "C": "gnuextension", "D": "prosuspect"}


def read_divergences():
    rows, cls = [], None
    with open(DIVERGENCES, encoding="utf-8") as f:
        for line in f:
            m = re.match(r"^## ([ABCD])\.", line)
            if m:
                cls = m.group(1)
                continue
            if line.startswith("## "):
                cls = None
                continue
            if cls and line.startswith("| ") and not line.startswith("| id |") \
                    and not line.startswith("|---"):
                cells = split_row(line)
                if len(cells) < 7:
                    cells = (cells + [""] * 7)[:7]
                if len(cells) > 7:
                    # extra | inside a cell: keep id, feature and the last four cells
                    cells = cells[:2] + [" | ".join(cells[2:len(cells) - 4])] + cells[-4:]
                rows.append(dict(cls=cls, id=cells[0], feature=cells[1], gnu=cells[2],
                                 pro=cells[3], decision=cells[4], date=cells[5], doc=cells[6]))
    return rows


def render_divergence(row, ctx):
    env = CLASS_ENV[row["cls"]]
    out = [r"\begin{" + env + "}[" + esc(row["id"]) + "]"]
    out.append(r"\tnfield{Feature}{" + inline(row["feature"], ctx) + "}")
    out.append(r"\tnfield{GNU}{" + inline(row["gnu"], ctx) + "}")
    out.append(r"\tnfield{Professional}{" + inline(row["pro"], ctx) + "}")
    label = {"A": "Decision", "B": "Status", "C": "Rationale", "D": "How the GNU handles it"}[row["cls"]]
    out.append(r"\tnfield{" + label + "}{" + inline(row["decision"], ctx)
               + (r" \hfill{\color{tnmuted}\small " + esc(row["date"]) + "}" if row["date"] else "")
               + "}")
    out.append(r"\end{" + env + "}")
    return "\n".join(out)


# ------------------------------------------------------------------ keywords

def section_key(sec):
    return tuple(int(p) for p in sec.split("."))


def db_names(source):
    return set(re.findall(r'"([a-z][a-z0-9_]*)"', source))


def main():
    os.makedirs(OUT, exist_ok=True)
    keywords = []
    with open(KEYWORDS, encoding="utf-8") as f:
        for line in f:
            if "\t" in line:
                sec, name = line.rstrip("\n").split("\t", 1)
                keywords.append((sec.strip(), name.strip()))
    kwset = {k for _, k in keywords}
    pages = {f[:-3] for f in os.listdir(PAGES) if f.endswith(".md")}
    ctx = Ctx(kwset, pages)

    with open(os.path.join(REPO, "database.cc"), encoding="latin-1") as f:
        now = db_names(f.read())
    initial = db_names(subprocess.run(["git", "-C", REPO, "show", INITIAL_COMMIT + ":database.cc"],
                                      capture_output=True, text=True, encoding="latin-1").stdout)
    new_names = {k for k in kwset if k in now and k not in initial}

    divs = read_divergences()
    by_page = defaultdict(list)
    for row in divs:
        for name in re.findall(r"manual-user/([A-Za-z0-9_\-]+)\.md", row["doc"]):
            if row not in by_page[name]:
                by_page[name].append(row)

    report = defaultdict(list)

    def render_entry(name, sec, page):
        parts = [r"\kwentry{" + esc_code(name)[8:-1] + "}{" + name + "}{" + sec + "}"
                 + (r"\kwnew" if name in new_names else "")]
        if page is None:
            parts.append(r"\tnpending")
            report["pending"].append(name)
            return "\n".join(parts)
        title, sections, spanish = read_page(os.path.join(PAGES, page + ".md"))
        if spanish:
            report["spanish"].append(page)
            parts.append(r"\tntranslate")
        rows = by_page.get(page, [])
        ids = [r["id"] for r in rows]
        for heading, body in sections:
            canon = canonical(heading) if heading else "Description"
            text = render_blocks(body, ctx)
            if canon == "Differences":
                if rows:
                    continue  # replaced by the typed boxes below
                if text:
                    parts.append(r"\kwpart{Differences with the Professional version}")
                    parts.append(text)
                continue
            if not text:
                continue
            if heading and canon != "Description" or (heading and canon is None):
                parts.append(r"\kwpart{" + inline(canon or heading, ctx) + "}")
            parts.append(text)
        if rows:
            parts.append(r"\kwpart{Differences with the Professional version}")
            for row in rows:
                parts.append(render_divergence(row, ctx))
                report["boxes_" + row["cls"]].append(row["id"])
        return "\n".join(parts)

    init_out, data_out = [], []
    for sec, name in sorted(keywords, key=lambda t: section_key(t[0])):
        page = name if name in pages else None
        entry = render_entry(name, sec, page)
        (init_out if sec.startswith("4.") else data_out).append(entry)
        report["page" if page else "nopage"].append(name)
        if name in new_names:
            report["new"].append(name)

    topics = sorted(pages - kwset)
    topic_out = []
    for page in topics:
        title, sections, spanish = read_page(os.path.join(PAGES, page + ".md"))
        topic_out.append(r"\section{" + inline(title or page, ctx) + r"}\label{" + page_label(page) + "}")
        if spanish:
            report["spanish"].append(page)
            topic_out.append(r"\tntranslate")
        for heading, body in sections:
            text = render_blocks(body, ctx)
            if heading and text:
                topic_out.append(r"\kwpart{" + inline(heading, ctx) + "}")
            if text:
                topic_out.append(text)
        for row in by_page.get(page, []):
            topic_out.append(render_divergence(row, ctx))
            report["boxes_" + row["cls"]].append(row["id"])

    def write(name, chunks):
        with open(os.path.join(OUT, name), "w", encoding="utf-8") as f:
            f.write("% Generated by scripts/manual_gen.py; do not edit.\n")
            f.write("\n\n".join(chunks) + "\n")

    write("keywords-init.tex", init_out)
    write("keywords-data.tex", data_out)
    write("topics.tex", topic_out)

    placed = {i for c in "ABCD" for i in report["boxes_" + c]}
    unplaced = [r for r in divs if r["id"] not in placed]
    cov = [
        r"\begin{tabular}{@{}lr@{}}\toprule",
        r"Keywords of the Professional manual & " + str(len(keywords)) + r" \\",
        r"\quad with a written entry & " + str(len(report["page"])) + r" \\",
        r"\quad entry being written & " + str(len(report["pending"])) + r" \\",
        r"\quad new since Tochnog GNU 2014 & " + str(len(report["new"])) + r" \\",
        r"\midrule",
        r"Divergence boxes (A / B / C / D) & " + " / ".join(
            str(len(report["boxes_" + c])) for c in "ABCD") + r" \\",
        r"\bottomrule\end{tabular}",
    ]
    write("coverage.tex", cov)
    with open(os.path.join(OUT, "report.txt"), "w", encoding="utf-8") as f:
        f.write("keywords %d, with page %d, pending %d, new %d, topics %d\n" % (
            len(keywords), len(report["page"]), len(report["pending"]), len(report["new"]), len(topics)))
        f.write("boxes A %d B %d C %d D %d; divergence rows %d, without a page %d\n" % (
            *(len(report["boxes_" + c]) for c in "ABCD"), len(divs), len(unplaced)))
        f.write("spanish pages (%d): %s\n" % (len(report["spanish"]), " ".join(report["spanish"])))
        f.write("rows without a page: %s\n" % " ".join(r["id"] for r in unplaced))
    with open(os.path.join(OUT, "report.txt"), encoding="utf-8") as f:
        sys.stdout.write(f.read())


if __name__ == "__main__":
    main()
