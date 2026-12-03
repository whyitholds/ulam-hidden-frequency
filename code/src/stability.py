#!/usr/bin/env python3
"""The two lines per decade, eps = beta_a + beta_b - 1/2, the arithmetic of the sum, and the decay of the second line's |S|.
Inputs: $ULAM_WORK/bits/u{a}_{b}.bits (1e7, or 1e8), $ULAM_WORK/windows.json (beta1, beta2 at 1e7, from window.py).
Per decade [1e5,1e6), [1e6,1e7), [1e7,1e8) (those that fit in the bitset) the line near a fraction k/a and the line near k'/b are
fitted by window.zoom (4 rounds of a 41-point grid over +-2/W shrinking by 8 per round), each decade starting from the previous
decade's value.  Writes $ULAM_WORK/stability.json; prints the log.
usage: python3 stability.py [a_b ...]"""
import os, sys, json, csv
import math
from math import gcd
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get('ULAM_WORK') or os.path.join(HERE, '..', 'work')   # data directory: bits/, ana/, windows.json, stability.json
sys.path.insert(0, HERE)
import flib
from window import zoom, Sabs
RUN = os.path.join(WORK, 'bits'); WJ = os.path.join(WORK, 'windows.json'); SJ = os.path.join(WORK, 'stability.json')
wrap = lambda x: (x + 0.5) % 1.0 - 0.5


def nearest_farey(x, Q):
    best = None
    for q in range(1, Q + 1):
        p = round(x * q)
        for pp in (p - 1, p, p + 1):
            if pp < 0 or gcd(pp, q) != 1: continue
            d = abs(x - pp / q)
            if best is None or d < best[0] - 1e-15: best = (d, pp, q)
    return best


def centre(t, f):
    return float((np.angle(np.exp(2j * np.pi * np.mod(f * t.astype(np.float64), 1.0)).mean()) / (2 * np.pi)) % 1.0)


def nbits(a, b):
    return (os.path.getsize(os.path.join(RUN, f'u{a}_{b}.bits')) - 8) * 8


def main(todo):
    W = {(r['a'], r['b']): r for r in json.load(open(WJ))}
    out = {}
    if os.path.exists(SJ):
        out = {tuple(int(x) for x in k.split('_')): v for k, v in json.load(open(SJ)).items()}
    for a, b in todo:
        w = W[(a, b)]; b1, b2 = w['beta1'], w['beta2']
        if b2 is None or abs(b2 - 0.5) < 1e-6:
            print(f"U({a},{b}): no second independent line (beta2 = {b2}); skipped"); continue
        N = 10 ** 8 if nbits(a, b) >= 10 ** 8 else 10 ** 7
        m = flib.load_bits(os.path.join(RUN, f'u{a}_{b}.bits'), N)
        # which line is q = a, which q = b
        qa = {}
        for f in (b1, b2):
            d, p, q = nearest_farey(f, b); qa['a' if q == a else ('b' if q == b else 'other')] = (f, p, q)
        if 'a' not in qa or 'b' not in qa:
            print(f"U({a},{b}): lines not one q = a and one q = b: {qa}"); continue
        fa, fb = qa['a'][0], qa['b'][0]
        decs = [(10 ** e, 10 ** (e + 1)) for e in range(5, 8) if 10 ** (e + 1) <= N]
        rec = dict(a=a, b=b, N=N, decades=[])
        for lo, hi in decs:
            t = np.flatnonzero(m[lo:hi]).astype(np.int64) + lo; Wd = hi - lo
            za, zb = zoom(t, fa, Wd, rounds=4), zoom(t, fb, Wd, rounds=4)
            fa, fb = za, zb                         # carry the refined values to the next (longer) decade
            rec['decades'].append(dict(lo=lo, hi=hi, K=len(t), beta_a=za, beta_b=zb, S_a=Sabs(t, za), S_b=Sabs(t, zb),
                                       eps=za + zb - 0.5, c_a=centre(t, za), c_b=centre(t, zb)))
        # arithmetic of the sum at the D7 values
        d7 = next(d for d in rec['decades'] if d['lo'] == 10 ** 6)
        _, k, _ = nearest_farey(d7['beta_a'], a); _, kp, _ = nearest_farey(d7['beta_b'], b)
        da = a * b * (d7['beta_a'] - k / a); db = a * b * (d7['beta_b'] - kp / b)
        s_ = 2 * (k * b + kp * a) - a * b
        g = d7['beta_a'] + d7['beta_b']; C = d7['c_a'] + d7['c_b']
        rec.update(k=k, kp=kp, delta_a=da, delta_b=db, s=s_, eps_ab=a * b * d7['eps'], ident_err=a * b * d7['eps'] - (s_ / 2 + da + db),
                   psi_a_gamma=wrap(g * a - C - 0.5), psi_b_gamma=wrap(g * b - C - 0.5),
                   seeds_line_a=(wrap(d7['beta_a'] * a - d7['c_a']), wrap(d7['beta_a'] * b - d7['c_a'])),
                   seeds_line_b=(wrap(d7['beta_b'] * a - d7['c_b']), wrap(d7['beta_b'] * b - d7['c_b'])))
        # (4) slopes of log10 |S| per decade for both lines, 4 log-spaced sub-windows per decade from 1e4
        edges = np.unique(np.round(10 ** np.arange(4, np.log10(N) + 1e-9, 0.25)).astype(np.int64))
        sl = {}
        for lab, f0 in (('a', d7['beta_a']), ('b', d7['beta_b'])):
            xs, ys = [], []
            for lo, hi in zip(edges[:-1], edges[1:]):
                t = np.flatnonzero(m[lo:hi]).astype(np.int64) + lo
                f = zoom(t, f0, hi - lo, rounds=4) if hi - lo > 0 else f0
                xs.append(np.log10(np.sqrt(lo * hi))); ys.append(np.log10(Sabs(t, f)))
            X = np.array(xs); Y = np.array(ys); A_ = np.vstack([X, np.ones_like(X)]).T
            coef, res, *_ = np.linalg.lstsq(A_, Y, rcond=None)
            r_ = Y - A_ @ coef; se = np.sqrt((r_ @ r_) / (len(X) - 2) / ((X - X.mean()) ** 2).sum())
            sl[lab] = dict(slope=float(coef[0]), se=float(se), logS=[float(y) for y in Y], logn=[float(x) for x in X])
        rec['slopes'] = sl
        out[(a, b)] = rec
        D = rec['decades']
        print(f"U({a},{b}) N={N:.0e}: " + ' | '.join(f"[{d['lo']:.0e},{d['hi']:.0e}) a {d['beta_a']:.10f} ({d['S_a']:.3f}) b {d['beta_b']:.10f} ({d['S_b']:.3f}) "
              f"ab*eps {a * b * d['eps']:+.6f}" for d in D)
              + f" || k/a={k}/{a} k'/b={kp}/{b} s={s_:+d} delta_a {da:+.4f} delta_b {db:+.4f} ident_err {rec['ident_err']:+.1e} | gamma: psi_a {rec['psi_a_gamma']:+.3f} "
              f"psi_b {rec['psi_b_gamma']:+.3f} | slopes per decade: S_a {sl['a']['slope']:+.4f}+-{sl['a']['se']:.4f}, S_b {sl['b']['slope']:+.4f}+-{sl['b']['se']:.4f}",
              flush=True)
    json.dump({f'{a}_{b}': v for (a, b), v in out.items()}, open(SJ, 'w'), indent=0)


if __name__ == '__main__':
    if len(sys.argv) > 1: todo = [tuple(int(x) for x in s.split('_')) for s in sys.argv[1:]]
    else:
        todo = [(a, b) for a in range(9, 31, 2) for b in range(a + 2, 31, 2) if math.gcd(a, b) == 1]   # the 48 starts: a, b odd, coprime, 9 <= a < b <= 30
    main(todo)
