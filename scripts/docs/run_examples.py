#!/usr/bin/env python3
"""Run the complete input examples of documentation pages.

    scripts/docs/run_examples.py [--bin PATH] page.md [page.md ...]

Every fenced block whose language is `tochnog` (ProjectDocs/style/documentation-style.md) is written to a
fresh temporary directory as `example<N>.dat` and run with the Tochnog binary, under a 4 GB address-space
limit and a timeout. A block passes when the run exits 0. Prints one line per block and exits 1 when any
block fails.

The binary is --bin, else $TN_BIN, else ~/dev/tochnog-factory/bin/tochnog. Its runtime libraries are taken
from a `lib/` directory next to the binary when it exists.
"""
import argparse, os, re, resource, subprocess, sys, tempfile

FENCE = re.compile(r'^```tochnog[ \t]*\n(.*?)^```', re.M | re.S)
MEM = 4000000 * 1024


def limit():
    resource.setrlimit(resource.RLIMIT_AS, (MEM, MEM))


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--bin', default=os.environ.get('TN_BIN',
                    os.path.expanduser('~/dev/tochnog-factory/bin/tochnog')))
    ap.add_argument('--timeout', type=int, default=120)
    ap.add_argument('pages', nargs='+')
    a = ap.parse_args()
    env = dict(os.environ, LC_ALL='C')
    lib = os.path.join(os.path.dirname(os.path.abspath(a.bin)), 'lib')
    if os.path.isdir(lib):
        env['LD_LIBRARY_PATH'] = lib + (':' + env['LD_LIBRARY_PATH'] if env.get('LD_LIBRARY_PATH') else '')
    bad = total = 0
    for page in a.pages:
        text = open(page, encoding='utf-8').read()
        for n, m in enumerate(FENCE.finditer(text), 1):
            total += 1
            with tempfile.TemporaryDirectory(prefix='tn-doc-') as d:
                name = 'example%d' % n
                open(os.path.join(d, name + '.dat'), 'w').write(m.group(1))
                try:
                    p = subprocess.run([a.bin, name + '.dat'], cwd=d, env=env, stdin=subprocess.DEVNULL,
                                       capture_output=True, text=True, errors='replace',
                                       timeout=a.timeout, preexec_fn=limit)
                    rc, tail = p.returncode, (p.stdout + p.stderr).strip().splitlines()[-3:]
                except subprocess.TimeoutExpired:
                    rc, tail = 124, ['timeout']
            ok = rc == 0
            bad += not ok
            print('%s %s block %d: rc=%d%s' % ('OK  ' if ok else 'FAIL', page, n, rc,
                                               '' if ok else ' | ' + ' / '.join(tail)))
    print('examples: %d run, %d failed' % (total, bad))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
