#!/usr/bin/env python3
"""Report prose that a documentation page shares with the proprietary Professional manual.

    scripts/docs/check_pro_overlap.py page.md [page.md ...]

The Professional manual may be used for structure and topics only (ProjectDocs/style/documentation-style.md).
This check removes code blocks and code spans, splits the rest into lowercase words, and reports every run of
8 consecutive words that also occurs in the Professional manual text and contains at least 3 common English
function words (so shared keyword lists and input syntax do not count). Exits 1 when any page has such a run.

The manual text is read from $TN_PRO_TEXT, default ~/dev/tochnog-factory/ref/UserManual-professional.txt.
"""
import os, re, sys

N = 8
STOP = set('the a an of to is in and for that are be this by with as on it which can or at from'.split())


def words(text):
    return re.findall(r'[a-z]+', text.lower())


def prose(path):
    text = open(path, encoding='utf-8', errors='replace').read()
    text = re.sub(r'^```.*?^```', '', text, flags=re.M | re.S)
    return words(re.sub(r'`[^`\n]*`', '', text))


def main():
    pages = sys.argv[1:]
    if not pages:
        print(__doc__.strip())
        return 2
    ref = os.environ.get('TN_PRO_TEXT', os.path.expanduser('~/dev/tochnog-factory/ref/UserManual-professional.txt'))
    if not os.path.isfile(ref):
        print(f'ERROR Professional manual text not found: {ref}')
        return 2
    pro = words(open(ref, encoding='utf-8', errors='replace').read())
    shingles = set(tuple(pro[i:i + N]) for i in range(len(pro) - N + 1))
    bad = 0
    for page in pages:
        w = prose(page)
        runs = [' '.join(w[i:i + N]) for i in range(len(w) - N + 1)
                if tuple(w[i:i + N]) in shingles and sum(x in STOP for x in w[i:i + N]) >= 3]
        if runs:
            bad += 1
            print(f'ERROR {page}: {len(runs)} runs shared with the Professional manual, first: "{runs[0]}"')
    print(f'pro-overlap: {len(pages)} checked, {bad} with shared prose')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
