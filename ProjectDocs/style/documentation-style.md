# Documentation style guide

This guide is the contract for every page in `ProjectDocs/manual-user/`, `ProjectDocs/manual-developer/` and the
verification documents. The Texinfo generator (`scripts/docs/`) reads the headings listed here, so the heading names
are exact. The audit that produced this guide is `ProjectDocs/report/documentation-audit-2026-12-23.md`.

## General rules

- Write in English. A verbatim quotation of a source or of the owner may stay in its language, inside quotation
  marks.
- A page describes the current state. Dates, task IDs (`C194`, `F5 T5`, wave or sprint names), commit hashes and
  bug histories go only in the closing `## History` section. Never use private paths (`/tmp/...`, `scratchpad/`,
  `odd/tasks/...`) outside that section.
- Name code by file and function (`bounda.cc`, `bounda_time()`), never by line number: line numbers drift.
- Put record names, keywords, files and functions in code font: `bounda_dof`, `-ra`, `so.cc`.
- One page per keyword or feature. The file name is the keyword in lowercase snake_case.
- Link to other pages with relative links (`[bounda_time](bounda_time.md)`). Every link must resolve.

## User pages (`ProjectDocs/manual-user/<keyword>.md`)

Use these sections in this order. A section marked optional is left out when it has nothing to say. A required
section is never left out: write "None." or "No known differences." when that is the answer.

```markdown
# <keyword>

<One sentence: what the keyword does.>

**Status:** complete | partial: <what is missing> | GNU extension | Professional alias

## Description
<What it does and why it is useful, in user terms. No code internals.>

## Syntax
<The record exactly as written in an input file, in a code block. Explain the index and every value.>

## Parameters
| Parameter | Meaning |
|---|---|

## Example
<A complete input file in a ```tochnog block, from `echo -no` to `end_data`, that runs as it is.
Say in one line what to look at in the output.>

## Output (optional)
<Files or records the keyword produces.>

## Notes (optional)

## Differences with the Professional version
<Each known difference, with its id from DIVERGENCES-PROFESSIONAL.md, or "No known differences.">

## See also (optional)

## History (optional)
```

An alias page holds only its title and one line: `Alias of [<target>](<target>.md).`

## Developer pages (`ProjectDocs/manual-developer/<keyword>.md`)

```markdown
# <keyword> — developer

**Status:** complete | partial: <what is missing>

## Where
<Files and functions. No line numbers.>

## Implementation
<How it works: data flow, records read and written, the algorithm.>

## External dependencies
<Libraries used, or "None.">

## Hardcoded parameters
<Constants and limits in the code, or "None.">

## Pending refactorings
<Known debt, with its BACKLOG id, or "None.">

## Verification
<The tests that cover it: suite input names, unit tests, and Professional probes.>

## History (optional)
```

Architecture pages (for example `architecture.md` or `run_context.md`) choose their own sections, but follow the
general rules and end with `## History` when they keep one.

## Examples

- A user example is a complete input in a fenced block whose language is `tochnog`. A later documentation test
  extracts every such block and runs it, so it must run with the current binary and exit 0, unless the page
  says it shows an error.
- A fragment that is not a complete input uses a plain fence (no language).

## Figures

- Store a figure next to the pages, in `fig/` (`ProjectDocs/manual-user/fig/`, `ProjectDocs/manual-developer/fig/`).
- Provide `<name>.svg` for HTML and `<name>.pdf` (or `<name>.png`) for print, under the same base name. Reference it
  as `![<caption>](fig/<name>.svg)`. The generator turns it into `@image{fig/<name>, <width>}`, and Texinfo picks
  the right file per output.
- Commit the figure's source next to it: a TikZ `.tex` or a Python (matplotlib) `.py` that regenerates it.

## Canonical headings

The generator accepts only these `##` headings (case-sensitive). Any other `##` heading on a feature page is a style
error. The architecture pages are exempt.

- User: `Description`, `Syntax`, `Parameters`, `Example`, `Output`, `Notes`,
  `Differences with the Professional version`, `See also`, `History`.
- Developer: `Where`, `Implementation`, `External dependencies`, `Hardcoded parameters`, `Pending refactorings`,
  `Verification`, `Differences with the Professional version`, `See also`, `History`.
