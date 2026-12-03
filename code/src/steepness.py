#!/usr/bin/env python3
"""steepness.py -- the sensitivity line of Section 4: 'an error delta in a frequency moves the phase of a member n by delta*n, about
delta*W cycles at the end of a decade, which is the size of the overshoot of the members on the wrong side'.  A description, not a test of a
hypothesis.
For U(27,29) and U(21,23) at D7 = [1e6, 1e7), at the better line of the per-decade fit of stability.py: the wrong-side share on D7
and on its second half at f + j*0.005/W, j = -4..4, and the median overshoot past the half-circle's edge of the wrong-side
members at j = 0 (overshoot = 1/4 - ||frac(f n)||, in cycles).
Asserted: (i) the median overshoot lies in [0.003, 0.03] cycles, the size of delta*W for the fits' differences; (ii) on both starts
the D7b share at j = -4 and at j = +4 (delta = -+0.02/W) exceeds the share at j = 0: the share rises on both sides of the fit.
--red: the shift step is set to 0 (no frequency change) -- (ii) must fail.
usage: python3 steepness.py [--red]  (bitsets in $ULAM_WORK/bits, lines in $ULAM_WORK/stability.json)"""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
WORK = os.environ.get('ULAM_WORK') or os.path.join(HERE, '..', 'work')
import flib
LO, HI = 10 ** 6, 10 ** 7; W = HI - LO; MID = (LO + HI) // 2
RED = '--red' in sys.argv
STEP = 0.0 if RED else 0.005 / W


def wrong(t, f):
    p = np.mod(f * t.astype(np.float64), 1.0)
    return (p <= 0.25) | (p >= 0.75)


fails = []
for a, b in [(27, 29), (21, 23)]:
    d = json.load(open(os.path.join(WORK, 'stability.json')))[f'{a}_{b}']
    m = flib.load_bits(os.path.join(WORK, 'bits', f'u{a}_{b}.bits'), HI)
    t = np.flatnonzero(m[LO:HI]).astype(np.int64) + LO
    al, be = d['decades'][1]['beta_a'], d['decades'][1]['beta_b']
    f = al if wrong(t, al).mean() <= wrong(t, be).mean() else be
    th = t[t >= MID]
    curve = [(j, wrong(t, f + j * STEP).mean(), wrong(th, f + j * STEP).mean()) for j in range(-4, 5)]
    p = np.mod(f * t.astype(np.float64), 1.0); w = wrong(t, f)
    over = 0.25 - np.minimum(p[w], 1.0 - p[w])
    med = float(np.median(over))
    s0 = curve[4][2]; move = max(abs(c[2] - s0) for c in curve if abs(c[0]) <= 2) / s0
    rises = curve[0][2] > s0 and curve[8][2] > s0
    print(f'U({a},{b}) D7 better line {f:.12f}: share on D7 / D7b at f + j*0.005/W:')
    for j, s, sh in curve: print(f'   j = {j:+d}: {s:.4f} / {sh:.4f}')
    print(f'   median overshoot of the {int(w.sum())} wrong-side members: {med:.4f} cycles; D7b share moves by {100 * move:.0f} per cent within |j| <= 2, '
          f'by {100 * (curve[0][2] / s0 - 1):+.0f} / {100 * (curve[8][2] / s0 - 1):+.0f} per cent at j = -4 / +4')
    if not (0.003 <= med <= 0.03): fails.append(f'U({a},{b}) overshoot')
    if not rises: fails.append(f'U({a},{b}) steepness')
print(f'{len(fails)} failures {fails}' + (' (RED: steepness must fail)' if RED else ''))
if RED: sys.exit(0 if fails and all('steepness' in x for x in fails) else 4)
sys.exit(1 if fails else 0)
