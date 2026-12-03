#!/usr/bin/env python3
"""section4_derived.py -- four numbers of Section 4 that no other program of this package prints, recomputed from small tables in data/:
  (1) the largest differences between the three fits on [1e6,1e7), delta W from 0.022 to 0.046 cycles
      (data/ref_fit_differences_D7.tsv: per start the per-decade fit (1), fit (2) and fit (3) lines of that decade; W = 9e6);
  (2) the line threshold 4 sqrt(ln L / K) is at least 3 times (3.099) the highest peak of the random sets of noise.py
      (data/ref_noise_output.txt, the printed output of noise.py; 12 null runs);
  (3) every decade u = 5, 6, 7 of the 48 sequences has more than 2e4 members and a line threshold max(0.05, 4 sqrt(ln L / K)) below 0.15
      (data/ref_decades_K_S.tsv: K per decade; L = 2^(ceil(log2 W) + 1), W = 9 * 10^u);
  (4) both lines of all 48 have |S| > 0.25 at [1e7,1e8) (the same table, third decade).
Each check prints PASS or FAIL.  --red moves one input of each check (a fit moved by 1e-8, one null peak raised, one K cut to 19000, one |S| set to 0.2);
every check must then FAIL (exit 0 iff all four fail).
usage: python3 section4_derived.py [--red]"""
import os, re, sys, math
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
RED = '--red' in sys.argv
def rows(n): return [l.rstrip('\n').split('\t') for l in open(os.path.join(D, n))][1:]
res = {}
def check(tag, ok, info): res[tag] = ok; print(('PASS ' if ok else 'FAIL ') + tag + ': ' + info)

# (1)
W = 9 * 10 ** 6; mx = {'fs': 0.0, 'hs': 0.0, 'fh': 0.0}
R = rows('ref_fit_differences_D7.tsv')
for i, r in enumerate(R):
    sa, sb, fa, fb, ha, hb = (float(x) for x in r[1:])
    if RED and i == 0: ha += 1e-8
    for lab, x, y in (('fs', fa, sa), ('fs', fb, sb), ('hs', ha, sa), ('hs', hb, sb), ('fh', fa, ha), ('fh', fb, hb)):
        mx[lab] = max(mx[lab], abs(x - y) * W)
lo, hi = min(mx.values()), max(mx.values())
check('A.X2-7 delta W', len(R) == 48 and round(lo, 3) == 0.022 and round(hi, 3) == 0.046,
      f'largest |delta f| W per pair of fits on [1e6,1e7): {lo:.4f} .. {hi:.4f} (printed 0.022 to 0.046)')
# (2)
log = open(os.path.join(D, 'ref_noise_output.txt'), encoding='utf-8').read()
nulls = [(float(m.group(1)), float(m.group(2))) for m in re.finditer(r'null seed \d: K=\d+ top heights \[([\d.]+), [^\]]*\]\s+sqrt\(ln L / K\) = ([\d.]+)', log)]
if RED: nulls[0] = (nulls[0][0] * 1.5, nulls[0][1])
ratio = min(4 * sq / top for top, sq in nulls)
check('A.U1a threshold ratio', len(nulls) == 12 and ratio >= 3.0, f'{len(nulls)} null runs; least 4 sqrt(ln L / K) / highest null peak = {ratio:.3f} (printed: at least three times; 3.099 rounds to 3.10)')
# (3), (4)
T = rows('ref_decades_K_S.tsv'); 
if RED:
    T[0][2] = '19000'; T[2][4] = '0.2'
thr = []; ok_k = True; 
for r in T:
    lo_ = int(r[1]); u = int(round(math.log10(lo_)))
    if u not in (5, 6, 7): continue
    K = int(r[2]); Wd = 9 * 10 ** u; L = 1 << (int(math.ceil(math.log2(Wd))) + 1)
    thr.append((max(0.05, 4 * math.sqrt(math.log(L) / K)), K, r[0], u))
check('A.U1b members and threshold', len(thr) == 144 and min(t[1] for t in thr) > 2 * 10 ** 4 and max(t[0] for t in thr) < 0.15,
      f'{len(thr)} decades; least K {min(t[1] for t in thr)} ({min(thr, key=lambda t: t[1])[2]}, u = {min(thr, key=lambda t: t[1])[3]}); largest threshold {max(t[0] for t in thr):.4f}')
D8 = [r for r in T if int(r[1]) == 10 ** 7]
check('S4.lines |S| > 0.25', len(D8) == 48 and all(float(r[3]) > 0.25 and float(r[4]) > 0.25 for r in D8),
      f'{len(D8)} starts at [1e7,1e8); least |S| over both lines {min(min(float(r[3]), float(r[4])) for r in D8):.4f}')
if RED:
    fired = not any(res.values()); print('RED: ' + ('every check FAILED, as it must' if fired else 'SOME CHECK STILL PASSES -- void')); sys.exit(0 if fired else 4)
sys.exit(0 if all(res.values()) else 1)
