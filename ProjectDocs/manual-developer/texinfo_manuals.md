# texinfo_manuals — developer

**Status:** complete

## Where

- `scripts/docs/md2texi.py`: `main()` dispatches directory and standalone-document conversion;
  `generate_directory()` reads README chapter groups and emits page nodes; `Renderer` converts Markdown blocks
  and inline markup; `generate_documents()` builds the verification chapters.
- `scripts/docs/build_manuals.sh`: generates the Texinfo bodies, copies figures and builds HTML, PDF and Info.
- `ProjectDocs/texinfo/tochnog-user.texi`, `tochnog-developer.texi` and `tochnog-verification.texi`: hand-written
  manual top files with the title pages, GNU FDL copying notices, tables of contents and generated-body includes.
- `ProjectDocs/texinfo/gnu-manual.css`: the project stylesheet used by every split-node HTML manual.

## Implementation

The Markdown files remain the only content sources. A manual-directory README supplies chapter titles and page
order. Each linked page becomes one `@node` and one `@section`; duplicate README entries are diagnosed and kept
only at their first position. Any Markdown page absent from the README is retained in an `Additional pages`
chapter, also with a diagnostic.

Run the complete build from any working directory:

```
bash scripts/docs/build_manuals.sh
```

The script writes generated bodies and logs under `build/docs/`, and produces these deliverables:

| Manual | HTML | PDF | Info |
|---|---|---|---|
| User | `build/docs/html/tochnog-user/index.html` | `build/docs/tochnog-user.pdf` | `build/docs/tochnog-user.info` |
| Developer | `build/docs/html/tochnog-developer/index.html` | `build/docs/tochnog-developer.pdf` | `build/docs/tochnog-developer.info` |
| Verification | `build/docs/html/tochnog-verification/index.html` | `build/docs/tochnog-verification.pdf` | `build/docs/tochnog-verification.info` |

The conversion contract is:

| Markdown source | Texinfo output |
|---|---|
| README `##` group | `@chapter` and a menu |
| Page title | `@node` and `@section` |
| Canonical, Spanish and legacy `##` headings | Canonical `@subsection` where known; otherwise a plain `@subsection` |
| Fenced code | `@example`, with the code lines in their original layout |
| Pipe table | `@multitable` with generated column fractions |
| Ordered and unordered lists, including nesting | `@enumerate` and `@itemize` |
| Inline code, strong text and emphasis | `@code`, `@strong` and `@emph` |
| Relative `.md` link | `@ref`, including cross-manual references where a generated node exists |
| Web link | `@uref` |
| Block-level SVG figure with a PDF or PNG counterpart | `@float Figure`, `@image` and `@caption`; HTML selects SVG and PDF selects the print counterpart |
| User page file name | `@findex` command-index entry |

The user body ends with `@printindex fn`. HTML is split by node, references `gnu-manual.css` and sets
`HTML_MATH=mathjax`. The build copies `fig/` beside the generated sources and HTML nodes so that both HTML and PDF
resolve the same figure base name. A `<manual>_html` compatibility symlink beside each contracted HTML directory
makes Texinfo's default cross-manual URLs resolve locally.

Conversion is deliberately fault-tolerant. Broken or unsupported relative links remain readable as plain text and
produce a diagnostic on standard error. Missing optional verification documents become placeholder chapters. An
unterminated fence is diagnosed, and a page that raises an unexpected conversion error is emitted as literal
Markdown instead of preventing the other pages from building.

Known limits: only standalone image lines become figures; an inline image becomes its caption with a diagnostic.
Raw HTML, footnotes and TeX mathematics have no dedicated Markdown mapping. Relative links to documents outside
the three generated manuals need an explicit generated-node mapping before they can become cross-references.
Tables use generated equal-width columns, except for two-column tables, and very wide source tables can require
editorial simplification for comfortable print reading. The prose of the `Top` node, which holds the README
introduction, is printed in the HTML and Info outputs; the classic `texinfo.tex` print layout does not print the
body of the `Top` node, so the PDF opens with the table of contents. A manual that has an introduction page prints
that page in every output.

## External dependencies

- Python 3 and its standard library for conversion.
- GNU Texinfo with `texi2any` for HTML and Info.
- `texi2pdf` and a TeX installation for PDF.
- MathJax for any future Texinfo mathematics displayed in HTML; ordinary pages do not require it.

No Python package, network download or Tochnog binary is needed to build the manuals.

## Hardcoded parameters

- Output root: `build/docs/`; generated bodies: `build/docs/texinfo/`; build logs: `build/docs/logs/`.
- Node prefixes: `user-`, `developer-` and `verification-`; chapter nodes add a three-digit sequence number.
- Two-column tables use fractions `.30` and `.70`; other tables use equal fractions.
- HTML uses node splitting, `gnu-manual.css` and `HTML_MATH=mathjax`; `<manual>_html` symlinks preserve the
  default Texinfo cross-manual URL convention.
- Verification sources are `ProjectDocs/VERIFICATION.md`, `ProjectDocs/DIVERGENCES-PROFESSIONAL.md` and
  `validation-suite/README.md`, in that order; absent files receive placeholders.

## Pending refactorings

None. The current conversion limits are listed under Implementation.

## Verification

Check the developer page and run the complete build:

```
python3 scripts/docs/check_pages.py --strict ProjectDocs/manual-developer/texinfo_manuals.md
bash scripts/docs/build_manuals.sh
```

The expected deliverables can be checked without inspecting implementation state:

```
test -s build/docs/tochnog-user.pdf && test -s build/docs/tochnog-developer.pdf && test -s build/docs/tochnog-verification.pdf
test -s build/docs/tochnog-user.info && ls build/docs/html/tochnog-user/index.html build/docs/html/tochnog-developer/index.html build/docs/html/tochnog-verification/index.html
```

A scratch fixture exercises escaping, canonical headings, nested lists, tables, working and broken links, the
command index, HTML, PDF, Info and an SVG/PDF figure pair. A second fixture checks that the lines of a fenced
code block keep their original layout in the generated `@example` block and in the HTML output. Generated node
counts should equal the number of `.md` pages in each manual directory, excluding the README, plus chapter and
index nodes. Build logs remain under `build/docs/logs/` for diagnosing Texinfo and TeX warnings.
