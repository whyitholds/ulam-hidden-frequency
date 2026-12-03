#!/usr/bin/env python3
"""table_precise.py -- Table 1 of the note, recomputed from the definitions with a precise maximiser.

For each of the five starts U(9, b): the Ulam sequence below 10^6 (ulam_vec_gen.py, the vectorised generator); its members n in
[10^5, 10^6), K of them; for each of the two lines (near k/a and near k'/b):
  1. a start value: the top bin of the zero-padded FFT of the indicator within 1/(2ab) of the fraction, then 7 rounds of a
     41-point zoom of |S(theta)|, S(theta) = K^-1 sum_n e(theta n) (no window);
  2. the maximiser: theta is held as an integer Theta = theta 2^64, the phase of n is Theta n mod 2^64 (exact uint64
     arithmetic), and the derivative of |S|^2, whose sign is -sign Im(conj(S) sum_n (n - c) e(theta n)), is bisected on the
     integer Theta from a bracket of +-1e-8 until the bracket is one unit (2^-64); its two ends must have opposite signs;
  3. the share on the wrong side: the members with cos(2 pi theta n) >= 0, i.e. Theta n mod 2^64 in [0, 2^62] or
     [3 2^62, 2^64), counted in integers; and the MARGIN: the least distance, in theta, at which some member would cross a
     quarter point, so that the count is the same for every theta within the margin of the maximiser.
Prints the table's digits. Asserts: the K of the table; the grid fits (GRID below, from an earlier grid search of step about 2e-10)
within 1e-9 of the maximisers (the same peaks); every margin above 1e-13; no printed digit within 1e-3 of a
rounding boundary (frequency to ten decimals, share and offset to four).
The local-maximum gate: the derivative is positive at Theta - 1e-14 and negative at Theta + 1e-14, so the maximiser lies
within 1e-14 of Theta; the margin must exceed 1e-13, ten times that, so the counts hold at the true maximiser.
usage: python3 table_precise.py [--red] [--nowrite]
  default: writes $ULAM_WORK/table_precise.json;  --nowrite: recomputes and compares Theta and the counts with data/table_precise.json
  (the stored copy), writing nothing;  --red: every reported maximiser is moved by +3e-11, about a tenth of the old grid step;
  the local-maximum gate must reject it -- exit 1 with that gate failing.
"""
import os, sys, json, math, time
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
WORK = os.environ.get('ULAM_WORK') or os.path.join(HERE, '..', 'work')
STORED = os.path.join(HERE, '..', 'data', 'table_precise.json')
from ulam_vec_gen import sgen  # noqa: E402

RED = '--red' in sys.argv
STARTS = [(9, 11), (9, 17), (9, 19), (9, 23), (9, 25)]
GRID = {(9, 11): (0.2242683603, 0.2746417799), (9, 17): (0.4430263888, 0.0576337023), (9, 19): (0.4457264045, 0.0536629743),
        (9, 23): (0.1100509855, 0.3904575606), (9, 25): (0.2212340152, 0.2792184859)}       # an earlier grid fit
KMD = {(9, 17): 35740, (9, 19): 34696, (9, 23): 36011, (9, 11): 70977, (9, 25): 36718}
TWO64 = 1 << 64; Q1 = 1 << 62; Q3 = 3 << 62
fails = []


def kfrac(a, b):
    inv = pow(2 * b, -1, a)
    return min(inv, a - inv)


def S_and_D(nu, nc, Th):
    ph = (np.uint64(Th) * nu).astype(np.float64) / float(TWO64)       # exact phase mod 1, rounded once to 53 bits
    z = np.exp(2j * np.pi * ph)
    S = z.mean(); T = (nc * z).sum()
    return S, -float(np.imag(np.conj(S) * T))                        # |S|, and the sign of d|S|^2/dtheta


def wrong(nu, Th):
    p = np.uint64(Th) * nu
    return int(np.count_nonzero((p <= np.uint64(Q1)) | (p >= np.uint64(Q3))))


def margin(n, Th):
    """least |theta' - theta| at which some member's phase reaches 1/4 or 3/4 (exact rationals on the extreme members)."""
    th = Fr(Th, TWO64)
    ph = (np.uint64(Th) * n.astype(np.uint64)).astype(np.float64) / float(TWO64)
    d = np.minimum(np.abs(ph - 0.25), np.abs(ph - 0.75)) / n
    i = np.argsort(d)[:20]                                           # re-decide the closest twenty exactly
    best = None
    for j in i:
        m = int(n[j]); p = (th * m) % 1
        dd = min(abs(p - Fr(1, 4)), abs(p - Fr(3, 4))) / m
        best = dd if best is None or dd < best else best
    return float(best)


def near_boundary(x, digits):
    s = abs(x) * 10 ** digits
    return abs(s - math.floor(s) - 0.5) < 1e-3


def main():
    t0 = time.time(); out = {}
    for a, b in STARTS:
        u = sgen([a, b], 10 ** 6 - 1)
        n = u[(u >= 10 ** 5) & (u < 10 ** 6)].astype(np.int64)
        K = int(n.size)
        if K != KMD[(a, b)]: fails.append(f'U({a},{b}) K {K}')
        nu = n.astype(np.uint64); nc = (n - (10 ** 5 + 10 ** 6) // 2).astype(np.float64)
        L = 1 << 21
        x = np.zeros(L); x[n - 10 ** 5] = 1.0
        F = np.abs(np.fft.rfft(x)) / K; fr = np.arange(F.size) / L
        row = dict(a=a, b=b, K=K, lines=[])
        for num, den, gfit in ((kfrac(a, b), a, GRID[(a, b)][0]), (kfrac(b, a), b, GRID[(a, b)][1])):
            c = num / den; win = (fr > c - 0.5 / (a * b)) & (fr < c + 0.5 / (a * b))
            f0 = float(fr[win][np.argmax(F[win])])
            bb, w = f0, 2.0 / (9 * 10 ** 5)
            for _ in range(7):
                g = bb - w + 2 * w * np.arange(41) / 40
                v = [abs(np.exp(2j * np.pi * np.mod(gg * n.astype(np.float64), 1.0)).mean()) for gg in g]
                bb = float(g[int(np.argmax(v))]); w /= 8
            lo = int(round((bb - 1e-8) * TWO64)); hi = int(round((bb + 1e-8) * TWO64))
            _, dlo = S_and_D(nu, nc, lo); _, dhi = S_and_D(nu, nc, hi)
            if not (dlo > 0 > dhi): fails.append(f'U({a},{b}) line {num}/{den}: no sign change on the bracket ({dlo:.3e}, {dhi:.3e})')
            steps = 0
            while hi - lo > 1:
                mid = (lo + hi) // 2
                _, dm = S_and_D(nu, nc, mid)
                if dm > 0: lo = mid
                else: hi = mid
                steps += 1
            Th = (lo + hi) // 2
            if RED: Th += int(round(3e-11 * TWO64))
            dd = int(round(1e-14 * TWO64))
            _, dm_ = S_and_D(nu, nc, Th - dd); _, dp_ = S_and_D(nu, nc, Th + dd)
            if not (dm_ > 0 > dp_): fails.append(f'U({a},{b}) {num}/{den}: LOCAL-MAX gate: derivative {dm_:+.3e} at -1e-14, {dp_:+.3e} at +1e-14')
            S, _ = S_and_D(nu, nc, Th)
            th = Fr(Th, TWO64)
            v = wrong(nu, Th); mg = margin(n, Th)
            off = float(a * b * (th - Fr(num, den)))
            row['lines'].append(dict(frac=f'{num}/{den}', theta=float(th), theta_str=f'{float(th):.15f}', Theta=Th, bracket=(hi - lo) / TWO64,
                                     steps=steps, absS=float(abs(S)), wrong=v, share=v / K, margin=mg, offset=off, grid=gfit,
                                     wrong_at_grid=wrong(nu, int(round(gfit * TWO64)))))
            if abs(float(th) - gfit) > 1e-9: fails.append(f'U({a},{b}) {num}/{den}: maximiser {float(th):.13f} not within 1e-9 of the grid fit {gfit}')
            if mg <= 1e-13: fails.append(f'U({a},{b}) {num}/{den}: margin {mg:.2e} <= 1e-13, ten times the certified interval')
            for x, dg, nm in ((float(th), 10, 'theta'), (v / K, 4, 'share'), (off, 4, 'offset')):
                if near_boundary(x, dg): fails.append(f'U({a},{b}) {num}/{den}: {nm} {x} within 1e-3 of a rounding boundary at {dg} decimals')
        out[f'U({a},{b})'] = row
        la, lb = row['lines']
        print(f"U({a},{b}) K={K}: alpha {la['theta_str']} (grid {la['grid']}) beta {lb['theta_str']} (grid {lb['grid']}); "
              f"wrong {la['wrong']}, {lb['wrong']} -> shares {la['share']:.6f}, {lb['share']:.6f} (at the grid fit, rounded: {la['wrong_at_grid']}, {lb['wrong_at_grid']}); "
              f"offsets {la['offset']:+.6f}, {lb['offset']:+.6f}; margins {la['margin']:.2e}, {lb['margin']:.2e}; brackets {la['bracket']:.1e}, {lb['bracket']:.1e}; |S| {la['absS']:.5f}, {lb['absS']:.5f}", flush=True)
    print('\nTable 1 digits (alpha, beta to ten decimals; offsets and shares to four):')
    for k, r in out.items():
        la, lb = r['lines']
        print(f"{k}: {la['theta']:.10f} {lb['theta']:.10f} {la['frac']} {lb['frac']} {la['offset']:+.4f} {lb['offset']:+.4f} {la['share']:.4f} {lb['share']:.4f}")
    if '--nowrite' in sys.argv:          # recompute and compare with the stored file, write nothing
        old = json.load(open(STORED))
        same = all(old[k]['lines'][i][f] == out[k]['lines'][i][f] for k in out for i in range(2) for f in ('Theta', 'wrong'))
        if not same: fails.append('the recomputation differs from the stored table_precise.json')
        print('stored table_precise.json ' + ('reproduced (Theta and the counts, exactly)' if same else 'NOT reproduced'))
    elif not RED:
        os.makedirs(WORK, exist_ok=True); json.dump(out, open(os.path.join(WORK, 'table_precise.json'), 'w'), indent=1)
    if RED:
        ok = sum('LOCAL-MAX' in f for f in fails) == 10
        print('RED: the moved maximisers are ' + ('REJECTED by the local-maximum gate at all ten lines, as they must be' if ok else f'NOT all rejected -- the gate is void ({fails})'))
        print(f'{time.time() - t0:.0f} s'); return 1 if ok else 4
    print(('ALL PASS' if not fails else f'{len(fails)} FAIL: ' + '; '.join(fails)) + f'; {time.time() - t0:.0f} s')
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
