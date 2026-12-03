#!/usr/bin/env python3
"""w2_generation.py -- the sentence 'every line is k1*alpha + k2*beta with |k1|, |k2| <= 13' of Section 4, recomputed from the members of the
48 starts U(a,b), a, b odd, coprime, 9 <= a < b <= 30, on the decade [1e6, 1e7), with the line finder of flib.py (as analyse.py calls it).

  lines: flib.find_lines at threshold min(0.03, line_thr), kept at >= line_thr (as analyse.py); b1 = the strongest line,
  b2 = the strongest line that is not a harmonic of b1 (flib.explain).  A line f is GENERATED if fold(k1 b1 + k2 b2) is
  within TOL / W (TOL = 3, flib's) of f for some integers |k1|, |k2| <= KMAX, (k1, k2) != (0, 0).
GATE: the line count and the |k| <= 10 unexplained count equal the outputs of analyse.py ($ULAM_WORK/ana/u{a}_{b}.json) at that
decade, for every start that has one.  RED (--red): a planted line at b1 + 0.1234567 must come out NOT generated.
usage: python3 w2_generation.py [--red] [--out FILE]  (bitsets in $ULAM_WORK/bits)"""
import os, sys, json, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
WORK = os.environ.get('ULAM_WORK') or os.path.join(HERE, '..', 'work')
import flib
LO, HI, KMAX = 10 ** 6, 10 ** 7, 13
RED = '--red' in sys.argv


def bits_path(a, b):
    c = [os.path.join(WORK, 'bits', f'u{a}_{b}.bits')]
    c = [p for p in c if os.path.exists(p) and os.path.getsize(p) >= (HI + 7) // 8]
    if not c: raise SystemExit(f'NO BITSET for U({a},{b})')
    return c[0]


def need_k(f, b1, b2, W):
    best = None
    for k in range(1, KMAX + 1):                       # the least max(|k1|, |k2|) that generates f
        k1, k2 = np.meshgrid(np.arange(-k, k + 1), np.arange(-k, k + 1))
        msk = ~((k1 == 0) & (k2 == 0))
        if np.min(np.abs(f - flib.fold(k1[msk] * b1 + k2[msk] * b2))) <= flib.TOL / W:
            return k
    return best


def main():
    starts = [(a, b) for a in range(9, 31, 2) for b in range(a + 2, 31, 2) if np.gcd(a, b) == 1]
    if len(starts) != 48: raise SystemExit(f'{len(starts)} starts, not 48')
    rows, fails, gate_bad, gate_n = [], 0, 0, 0
    for a, b in starts:
        m = flib.load_bits(bits_path(a, b), HI)
        tw = np.flatnonzero(m[LO:HI]).astype(np.int64) + LO
        thr = flib.line_thr(len(tw), HI - LO)
        lines, W = flib.find_lines(tw, LO, HI, thr=min(0.03, thr))
        L05 = [l for l in lines if l[1] >= thr]
        ex = flib.explain(L05, W)
        b1, b2 = ex['beta1'], ex['beta2']
        test = [f for f, s in L05[1:]]
        if RED and (a, b) == (9, 17): test = test + [float(flib.fold(b1 + 0.1234567))]
        ks = [need_k(f, b1, b2, W) for f in test if abs(f - b2) > 1e-15]
        ungen = sum(1 for k in ks if k is None)
        kmax = max([k for k in ks if k is not None] or [0])
        fails += ungen
        st = os.path.join(WORK, 'ana', f'u{a}_{b}.json')
        g = ''
        if os.path.exists(st):
            d = [x for x in json.load(open(st))['decades'] if x['lo'] == LO][0]
            ok = d['n_lines'] == len(L05) and len(d['unexplained2']) == len(ex['unexplained2'])
            gate_n += 1; gate_bad += (not ok); g = 'gate ok' if ok else f"GATE DIFF stored {d['n_lines']}/{len(d['unexplained2'])}"
        rows.append(dict(a=a, b=b, K=int(len(tw)), n_lines=len(L05), beta1=b1, beta2=b2, unexpl10=len(ex['unexplained2']),
                         kmax=kmax, not_generated=ungen))
        print(f'U({a},{b}) K={len(tw)} lines {len(L05)} b1 {b1:.9f} b2 {b2:.9f} unexpl(|k|<=10) {len(ex["unexplained2"])} '
              f'max |k| needed {kmax} NOT generated at |k|<=13: {ungen}  {g}', flush=True)
    print(f'GATE: {gate_n - gate_bad} / {gate_n} starts equal the outputs of analyse.py (line count and |k|<=10 unexplained count)')
    print(f'W2: {sum(r["n_lines"] for r in rows)} lines on 48 starts at [1e6, 1e7); not generated at |k| <= 13: {fails}; '
          f'largest |k| needed {max(r["kmax"] for r in rows)}')
    if '--out' in sys.argv:
        json.dump(rows, open(sys.argv[sys.argv.index('--out') + 1], 'w'), indent=1)
    # FAIL CLOSED ON ZERO: a gate over no points is void
    if gate_n != len(starts): print(f'W2 GATE VOID: compared {gate_n} of {len(starts)} starts (outputs of analyse.py missing)'); sys.exit(5)
    if gate_bad: print('W2 GATE FAILED'); sys.exit(3)
    if RED: print('RED: FIRED' if fails == 1 else 'RED: DID NOT FIRE'); sys.exit(0 if fails == 1 else 4)
    sys.exit(0 if fails == 0 else 1)


main()
