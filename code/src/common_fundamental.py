#!/usr/bin/env python3
"""common_fundamental.py -- the note's test as printed: on each of the 48 sequences, phi the stronger and psi the other of the two lines between 10^7 and 10^8
(the third decade, W = 9*10^7), integers 1 <= q1, q2 <= 12: no f for which q1 f is exactly congruent modulo 1 to +-phi has q2 f within 3 q2 / W of +-psi.
Input: data/ref_decades_K_S.tsv (the fitted lines and |S| of the decade [1e7,1e8), from stability.py).  Expected: 0 of 48 have a common fundamental.
(The field `common` of window.py, read by the older per-start table, is the same test on the decade [1e6,1e7), W = 9e6: a different computation.)
RED (--red): the psi of U(9,11) is replaced by a planted line fold(2 f) with f = (phi + 1)/3 (a common fundamental with q1 = 3, q2 = 2); it must be detected.
usage: python3 common_fundamental.py [--red]   (exit 0 iff 0 found; with --red exit 0 iff the plant is found)"""
import os, sys
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
RED = '--red' in sys.argv
fold = lambda x: min(x % 1.0, 1 - x % 1.0)
W = 9 * 10 ** 7; tol = 3.0 / W; Q = 12
T = [l.rstrip('\n').split('\t') for l in open(os.path.join(D, 'ref_decades_K_S.tsv'))][1:]
T = [r for r in T if int(r[1]) == 10 ** 7]
assert len(T) == 48
found = []
for r in T:
    fa, fb, Sa, Sb = float(r[5]), float(r[6]), float(r[3]), float(r[4])
    phi, psi = (fa, fb) if Sa >= Sb else (fb, fa)
    if RED and r[0] == 'U(9,11)':
        psi = fold(2 * ((phi + 1) / 3))
    hit = None
    for q1 in range(1, Q + 1):
        for q2 in range(1, Q + 1):
            for j in range(q1):
                for s in (1, -1):
                    f = ((s * phi + j) / q1) % 1.0
                    if abs(fold(q2 * f) - fold(psi)) <= q2 * tol: hit = (q1, q2)
    if hit: found.append((r[0], hit))
print(f'{len(found)} of 48 have a common fundamental (q1, q2 <= {Q}, tolerance 3 q2/W, W = 9e7): {found}')
if RED:
    ok = found == [('U(9,11)', found[0][1])] if found else False
    print('RED: ' + ('the planted common fundamental was detected' if ok else 'NOT detected -- the test is void')); sys.exit(0 if ok else 4)
print('PASS' if not found else 'FAIL'); sys.exit(0 if not found else 1)
