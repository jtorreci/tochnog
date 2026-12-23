#!/usr/bin/env python3
"""Check documentation pages against ProjectDocs/style/documentation-style.md.

    scripts/docs/check_pages.py [--strict] [--architecture] page.md [page.md ...]

Always checked (error): relative links that do not resolve.
With --strict, also errors: a `##` heading outside the canonical list (skipped with --architecture), Spanish
headings, `file.cc:<line>` references, and dates, task IDs or commit hashes outside the `## History` section.
Without --strict those are printed as warnings. Exits 1 when any error is found.
"""
import argparse, os, re, sys

USER = ['Description', 'Syntax', 'Parameters', 'Example', 'Output', 'Notes',
        'Differences with the Professional version', 'See also', 'History']
DEV = ['Where', 'Implementation', 'External dependencies', 'Hardcoded parameters', 'Pending refactorings',
       'Verification', 'Differences with the Professional version', 'See also', 'History']
LINK = re.compile(r'\]\(([^)#\s]+)(?:#[^)]*)?\)')
SPANISH = re.compile(r'^#+\s*(uso|par[aá]metros?|descripci[oó]n|ejemplos?|implementaci[oó]n|pendiente|detalles|'
                     r'dise[nñ]o|archivos|notas|verificaci[oó]n|estado|salida)\b', re.I | re.M)
LINEREF = re.compile(r'\b[\w/.-]+\.(?:cc|h|py|sh):\d+')
HISTORYISH = re.compile(r'\b(?:20\d\d-\d\d-\d\d|C\d{2,3}|F\d{1,2} T\d+\w*|[Ss]print \d+|[Ww]ave \d+)\b|'
                        r'`[0-9a-f]{7,10}`')


def strip_code(text):
    text = re.sub(r'^```.*?^```', '', text, flags=re.M | re.S)
    return re.sub(r'`[^`\n]*`', lambda m: m.group(0) if re.fullmatch(r'`[0-9a-f]{7,10}`', m.group(0)) else '',
                  text)


def check(path, strict, architecture):
    errors, warnings = [], []
    text = open(path, encoding='utf-8', errors='replace').read()
    base = os.path.dirname(path)
    nocode = re.sub(r'`[^`\n]*`', '', re.sub(r'^```.*?^```', '', text, flags=re.M | re.S))
    for m in LINK.finditer(nocode):
        tgt = m.group(1)
        if not tgt.startswith(('http:', 'https:', 'mailto:')) and \
                not os.path.exists(os.path.normpath(os.path.join(base, tgt))):
            errors.append('broken link: ' + tgt)
    style = errors if strict else warnings
    body = text.split('\n## History', 1)[0]
    canon = DEV if os.sep + 'manual-developer' + os.sep in os.path.abspath(path) else USER
    if not architecture and os.path.basename(path) != 'README.md':
        for h in re.findall(r'^##\s+(.+?)\s*$', text, re.M):
            if h not in canon:
                style.append('non-canonical heading: ## ' + h)
    for m in SPANISH.finditer(text):
        style.append('Spanish heading: ' + m.group(0).strip())
    prose = strip_code(body)
    for m in LINEREF.finditer(prose):
        style.append('line reference: ' + m.group(0))
    hist = sorted(set(m.group(0) for m in HISTORYISH.finditer(prose)))
    if hist:
        style.append('history outside ## History: ' + ', '.join(hist[:8]) + (' ...' if len(hist) > 8 else ''))
    return errors, warnings


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--strict', action='store_true')
    ap.add_argument('--architecture', action='store_true', help='free section structure (architecture pages)')
    ap.add_argument('pages', nargs='+')
    a = ap.parse_args()
    n_err = 0
    for p in a.pages:
        errors, warnings = check(p, a.strict, a.architecture)
        n_err += len(errors)
        for e in errors:
            print('ERROR %s: %s' % (p, e))
        for w in warnings:
            print('warn  %s: %s' % (p, w))
    print('pages: %d checked, %d errors' % (len(a.pages), n_err))
    return 1 if n_err else 0


if __name__ == '__main__':
    sys.exit(main())
