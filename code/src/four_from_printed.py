#!/usr/bin/env python3
"""four_from_printed.py -- the members on the wrong side of both lines, recomputed from the pairs alpha, beta PRINTED in Table 2
(data/pairs_fit2.tsv: twelve decimals), not from the stored fits.  Reads the bitsets in $ULAM_WORK/bits (n < N; N = 1e8 for the
full run, 1e7 for the reduced one: the four members lie below 4000).
GATE (known answer): 1470 in U(11,13), 2409 in U(11,21), 2849 in U(11,25), 3794 in U(13,21).
RED (--red): the printed beta of U(13,21) displaced by 2e-7 after parsing; the escape set must then differ.
keeps: every member, every other printed pair.  Exact test (uint64 phase).
usage: python3 four_from_printed.py [--n N] [--red]"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get('ULAM_WORK') or os.path.join(HERE, '..', 'work')
N = int(float(sys.argv[sys.argv.index('--n') + 1])) if '--n' in sys.argv else 10 ** 8
TWO64 = 1 << 64; Q = np.uint64(1 << 62); HALF = np.uint64(1 << 63)
FOUR = {(11, 13, 1470), (11, 21, 2409), (11, 25, 2849), (13, 21, 3794)}
RED = '--red' in sys.argv
def fix(f): return np.uint64(int(round((float(f) % 1.0) * TWO64)) % TWO64)
def wrong(tu, f): return fix(f) * tu + Q < HALF
def bits(a, b):
    p = os.path.join(WORK, 'bits', f'u{a}_{b}.bits')
    if not os.path.exists(p) or os.path.getsize(p) < (N + 7) // 8: raise SystemExit(f'NO BITSET for U({a},{b}) to {N}')
    m = np.unpackbits(np.fromfile(p, dtype=np.uint8, count=(N + 7) // 8), bitorder='little')[:N]
    return np.flatnonzero(m).astype(np.uint64)
cells = [l.rstrip('\n').split('\t') for l in open(os.path.join(HERE, '..', 'data', 'pairs_fit2.tsv'))][1:]
cells = [(c[0][2:-1].split(',')[0], c[0][2:-1].split(',')[1], c[1], c[2]) for c in cells]
if len(cells) != 48: raise SystemExit(f'{len(cells)} printed rows, not 48')
esc = set()
for a, b, x, y in cells:
    a, b = int(a), int(b); al, be = float(x), float(y)
    if RED and (a, b) == (13, 21): be += 2e-7
    tu = bits(a, b)
    esc |= {(a, b, int(n)) for n in tu[wrong(tu, al) & wrong(tu, be)]}
print('printed rows: 48; n <', N)
print('from the printed digits:', len(esc), 'escapes', sorted(esc)[:12])
if RED:
    print('RED (printed beta of U(13,21) + 2e-7):', 'FIRED' if esc != FOUR else 'DID NOT FIRE'); sys.exit(0 if esc != FOUR else 4)
print('EXACTLY THE FOUR' if esc == FOUR else 'DIFFERENT FROM THE FOUR'); sys.exit(0 if esc == FOUR else 1)
