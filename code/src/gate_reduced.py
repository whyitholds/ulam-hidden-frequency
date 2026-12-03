#!/usr/bin/env python3
"""gate_reduced.py -- compares the outputs of the reduced run (n < 1e7) with the stored reference tables in data/.
  python3 gate_reduced.py bits  [--bits-dir DIR] [--only a_b]   sha256 of the first 1250000 bytes of each bitset = data/ref_bits_sha256_n1e7.tsv
  python3 gate_reduced.py lines                                   the fitted lines of decades [1e5,1e6) and [1e6,1e7) in $ULAM_WORK/stability.json
                                                                  equal data/ref_lines_D6_D7.tsv (exactly, as repr of the float)
  python3 gate_reduced.py w2 FILE.json                            the output of w2_generation.py --out: members, line count, largest |k| needed and
                                                                  the number not generated equal data/ref_w2_kmax.tsv
Exit 0 iff every compared item agrees; an empty comparison exits 5 (a gate over no points is void)."""
import os, sys, json, hashlib
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', 'data')
WORK = os.environ.get('ULAM_WORK') or os.path.join(HERE, '..', 'work')


def table(name):
    rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(DATA, name))][1:]
    return {r[0]: r[1:] for r in rows}


def finish(n, bad, what):
    print(f'{what}: {n - len(bad)} of {n} agree' + (f'; DIFFER: {bad}' if bad else ''))
    if n == 0: print('GATE VOID: nothing compared'); sys.exit(5)
    sys.exit(1 if bad else 0)


def main():
    mode = sys.argv[1]
    if mode == 'bits':
        d = sys.argv[sys.argv.index('--bits-dir') + 1] if '--bits-dir' in sys.argv else os.path.join(WORK, 'bits')
        only = sys.argv[sys.argv.index('--only') + 1] if '--only' in sys.argv else None
        ref = table('ref_bits_sha256_n1e7.tsv'); n = 0; bad = []
        for k, (h,) in ref.items():
            a, b = k[2:-1].split(',')
            if only and only != f'{a}_{b}': continue
            p = os.path.join(d, f'u{a}_{b}.bits')
            if not os.path.exists(p): print(f'{k}: no file'); continue
            n += 1
            if hashlib.sha256(open(p, 'rb').read()[:1250000]).hexdigest() != h: bad.append(k)
        finish(n, bad, 'bitsets, n < 1e7, sha256')
    elif mode == 'lines':
        ref = table('ref_lines_D6_D7.tsv'); st = json.load(open(os.path.join(WORK, 'stability.json'))); n = 0; bad = []
        for k, v in ref.items():
            a, b = k[2:-1].split(',')
            if f'{a}_{b}' not in st: continue
            n += 1; dd = st[f'{a}_{b}']['decades']
            got = [repr(dd[i][q]) for i in (0, 1) for q in ('beta_a', 'beta_b')]
            if got != v[:4]: bad.append(k)
        finish(n, bad, 'lines of the decades [1e5,1e6), [1e6,1e7)')
    elif mode == 'w2':
        ref = table('ref_w2_kmax.tsv'); rows = json.load(open(sys.argv[2])); n = 0; bad = []
        for r in rows:
            k = f"U({r['a']},{r['b']})"; n += 1
            if [str(r['K']), str(r['n_lines']), str(r['kmax']), str(r['not_generated'])] != ref[k]: bad.append(k)
        finish(n, bad, 'w2_generation: members, lines, largest |k|, not generated')


main()
