# texinfo_manuals — developer

**Status:** complete

## Where

- `scripts/docs/md2texi.py`: `main()` dispatches directory and standalone-document conversion;
  `directory_chapters()` reads the reference README topic groups and page order; `book_structure()` reads
  `book/README.md` for the Part I chapter order and the chapters' linked section pages;
  `generate_directory()` emits Part I and Part II with node navigation; `Renderer` converts Markdown blocks,
  inline markup and Texinfo math; `generate_documents()` builds the verification chapters.
- `scripts/docs/build_manuals.sh`: generates the Texinfo bodies, copies `fig/` and `book/fig/` figures and builds
  HTML, PDF and Info.
- `ProjectDocs/texinfo/tochnog-user.texi`, `tochnog-developer.texi` and `tochnog-verification.texi`: hand-written
  manual top files with the title pages, GNU FDL copying notices, tables of contents and generated-body includes.
- `ProjectDocs/texinfo/gnu-manual.css`: the project stylesheet used by every split-node HTML manual.

## Implementation

The Markdown files remain the only content sources. The user manual is a book with two parts. Part I follows the
ordered chapter links of `ProjectDocs/manual-user/book/README.md`; each present chapter becomes one `@chapter`
(`user-book-<slug>` node) and its Markdown `##` headings become `@section`. A linked chapter file that does not
exist is skipped with a warning, so the build stays green while teams are still writing chapters. A chapter's
links to other local book `.md` pages that are not top-level chapters are emitted as `@section` nodes of that
chapter, with their own `##` headings lowered one level. Duplicate chapter links are diagnosed and kept once.
The part titles come from the book README's `#` and `## Part II` headings; `@part` separates Part I from Part II.

Part II is the keyword reference: `ProjectDocs/manual-user/README.md` supplies the topic chapters and page order.
Each topic `##` heading becomes one `@chapter` (`user-chapter-NNN` node); each linked page becomes one `@section`
(`user-<slug>` node); duplicate README entries are diagnosed and kept only at their first position. Any Markdown
page absent from the README is retained in an `Additional pages` chapter, also with a diagnostic. Entry pages
linked from both `book/README.md` and the reference README therefore appear in both parts with distinct node
names (`user-book-*` in Part I, `user-*` in Part II). Only Part II emits `@findex page-stem`, once per reference
page, so the command index has one entry per keyword page. Top-level navigation and the top menu include the
Part I chapters, the Part II topics and the user command index in that order.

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
| Part I chapter link in `book/README.md` | `@chapter` under `@part`, then each `##` heading as `@section` |
| Missing Part I chapter file | warning and no chapter |
| Local section page linked from a Part I chapter | `@section` node with headings lowered one level |
| README `##` group | `@chapter` and a menu |
| Page title | `@node` and `@section` |
| Canonical, Spanish and legacy `##` headings | Canonical `@subsection` where known; otherwise a plain `@subsection` |
| Fenced code | `@example`, with the code lines in their original layout |
| Pipe table | `@multitable` with generated column fractions |
| Ordered and unordered lists, including nesting | `@enumerate` and `@itemize` |
| Inline code, strong text and emphasis | `@code`, `@strong` and `@emph` |
| Inline Markdown math `$...$` | `@math{...}` |
| Display Markdown math `$$...$$` | `@displaymath` ... `@end displaymath` |
| Relative `.md` link | `@ref`, including cross-manual references where a generated node exists |
| Web link | `@uref` |
| Block-level SVG figure with a PDF or PNG counterpart | `@float Figure`, `@image` and `@caption`; HTML selects SVG and PDF selects the print counterpart |
| User page file name | `@findex` command-index entry |

The user body ends with `@printindex fn`. HTML is split by node, references `gnu-manual.css` and sets
`HTML_MATH=mathjax`, which makes the `@math` and `@displaymath` output render through MathJax. The build copies
`fig/` from the manual directory and `book/fig/` from the Part I book directory into the generated `fig/`
directory, then into the HTML tree, so that both HTML (SVG) and PDF (PDF or PNG counterpart) resolve the same
figure base name. A `<manual>_html` compatibility symlink beside each contracted HTML directory makes Texinfo's
default cross-manual URLs resolve locally.

Math conversion keeps braces and backslashes as TeX, including subscripts, superscripts and escaped braces;
only `@` is doubled for Texinfo. Inline math works in prose, headings, list items and table cells; display math
starts a line with `$$`, either on one line or multi-line until the closing `$$`. Display math text after a
closing delimiter and an unterminated or empty display math block produce diagnostics.

The HTML output renders the mathematics with MathJax and accepts the full LaTeX vocabulary. The PDF output uses
`texinfo.tex`, whose mathematics is plain TeX: `\sigma`, `\epsilon`, `\nabla`, `\cdot`, `\frac`, `\sqrt`,
`\int`, `\sum`, `\left`, `\right`, `\overline`, `\vec` and the plain TeX symbol and Greek names are available, but
the LaTeX-only commands `\mathbf`, `\boldsymbol`, `\mathrm`, `\mathcal`, `\mathbb`, `\text` and `\operatorname`
are undefined there and stop the PDF build. The plain TeX font commands `\bf`, `\rm`, `\cal` and `\it` are
accepted inside `@math` as alternatives. A chapter that needs those commands must write its own markup instead.

Conversion is deliberately fault-tolerant. Broken or unsupported relative links remain readable as plain text and
produce a diagnostic on standard error. Missing Part I chapters are skipped with a diagnostic instead of failing
the build. Missing optional verification documents become placeholder chapters. An unterminated fence is
diagnosed, and a page that raises an unexpected conversion error is emitted as literal Markdown instead of
preventing the other pages from building.

Known limits: only standalone image lines become figures; an inline image becomes its caption with a diagnostic.
Raw HTML and footnotes have no dedicated Markdown mapping. Inline math must not start or end with whitespace,
and display math must begin a line with `$$`. The PDF mathematics is plain TeX, so the LaTeX-only commands
`\mathbf`, `\boldsymbol`, `\mathrm`, `\mathcal`, `\mathbb`, `\text` and `\operatorname` fail the PDF build even
though the HTML output accepts them. Relative links to documents outside the three generated manuals
need an explicit generated-node mapping before they can become cross-references.
Tables use generated equal-width columns, except for two-column tables, and very wide source tables can require
editorial simplification for comfortable print reading. The prose of the `Top` node, which holds the README
introduction, is printed in the HTML and Info outputs; the classic `texinfo.tex` print layout does not print the
body of the `Top` node, so the PDF opens with the table of contents. A manual that has an introduction page prints
that page in every output.

## External dependencies

- Python 3 and its standard library for conversion.
- GNU Texinfo with `texi2any` for HTML and Info.
- `texi2pdf` and a TeX installation for PDF.
- MathJax, loaded by Texinfo's `HTML_MATH=mathjax` setting in HTML output that contains `@math` or
  `@displaymath`.

No Python package, network download or Tochnog binary is needed to build the manuals.

## Hardcoded parameters

- Output root: `build/docs/`; generated bodies: `build/docs/texinfo/`; build logs: `build/docs/logs/`.
- Node prefixes: `user-`, `developer-` and `verification-`; chapter nodes add a three-digit sequence number.
  Part I chapter and section nodes use the `user-book-` prefix. The user command index node is
  `user-command-index`.
- Part I and Part II sources: `ProjectDocs/manual-user/book/README.md` and
  `ProjectDocs/manual-user/README.md`.
- Two-column tables use fractions `.30` and `.70`; other tables use equal fractions.
- HTML uses node splitting, `gnu-manual.css` and `HTML_MATH=mathjax`; `<manual>_html` symlinks preserve the
  default Texinfo cross-manual URL convention.
- Verification sources are `ProjectDocs/VERIFICATION.md`, `ProjectDocs/DIVERGENCES-PROFESSIONAL.md` and
  `validation-suite/README.md`, in that order; absent files receive placeholders.
- Figure directories copied during the build: the manual directory's `fig/` and, for the user manual,
  `ProjectDocs/manual-user/book/fig/`.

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
code block keep their original layout in the generated `@example` block and in the HTML output. The book
fixture checks Part I chapter order and section levels, Part II README topic and page order, distinct nodes for
shared entry pages, one command-index entry per reference page, a warning for a missing Part I chapter, inline
and display math conversion in the body and HTML MathJax output, and a `book/fig` SVG/PDF pair in HTML and PDF.
Generated node counts should equal the number of `.md` pages in each manual directory, excluding the README,
plus Part I chapter and section nodes, chapter and index nodes. Build logs remain under `build/docs/logs/` for
diagnosing Texinfo and TeX warnings.
