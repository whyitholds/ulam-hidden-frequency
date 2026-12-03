#!/usr/bin/env python3
"""Noise check for the line threshold THR.
Arc starts U(1,2), U(3,5), U(5,7), U(7,9) generated to 1e6; null controls:
Bernoulli sets with the same density in the same window (seeds 1..3).  For each window [1e5, 1e6): the normalised Hann
spectrum heights of the picked lines down to 0.005, how many lines lie above 0.01/0.02/0.03/0.05, and how many of them
are not harmonics of the top line.  Also the outside share of the arc fit (arc starts should be small).
usage: python3 noise.py"""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ulam_fft_gen import Gen
import flib

LO, HI = 100_000, 1_000_000
for a, b in ((1, 2), (3, 5), (5, 7), (7, 9)):
    g = Gen([a, b], HI).run(); m = g.m[:HI].astype(bool)
    t = flib.members(m, LO, HI)
    t0 = time.time()
    lines, W = flib.find_lines(t, LO, HI, thr=0.005, maxlines=60)
    ex = flib.explain([l for l in lines if l[1] >= 0.03], W)
    hs = np.array([s for f, s in lines])
    cnt = {thr: int((hs >= thr).sum()) for thr in (0.01, 0.02, 0.03, 0.05)}
    nh = {}
    for thr in (0.01, 0.02, 0.03, 0.05):
        e = flib.explain([l for l in lines if l[1] >= thr], W); nh[thr] = len(e['nonharm'])
    fit = flib.arc_fit(t, LO, HI, [lines[0][0]])
    thr = flib.line_thr(len(t), HI - LO); eT = flib.explain([l for l in lines if l[1] >= thr], W)
    print(f"U({a},{b}) K={len(t)} line_thr {thr:.4f}: lines {eT['n']}, non-harmonic {len(eT['nonharm'])} | lines>=thr {cnt} non-harmonic {nh} top {[(round(f, 6), round(s, 3)) for f, s in lines[:6]]} "
          f"out_share {fit['out_share']:.4f} {time.time() - t0:.1f}s", flush=True)
    # null: same density
    rho = len(t) / (HI - LO)
    for sd in range(1, 4):
        rng = np.random.default_rng(sd)
        tn = np.flatnonzero(rng.random(HI - LO) < rho).astype(np.int64) + LO
        ln, _ = flib.find_lines(tn, LO, HI, thr=0.005, maxlines=5)
        print(f"   null seed {sd}: K={len(tn)} top heights {[round(s, 4) for f, s in ln[:3]]}  sqrt(ln L / K) = {np.sqrt(np.log(2 ** 21) / len(tn)):.4f}")

# positive controls (synthetic, seeded): wide arc = Bernoulli members on n with {beta n} in [0.25, 0.75] (one frequency,
# expected outside share ~1/3, one hump, no non-harmonic line); two arcs = union of two middle-third Bernoulli arc sets with
# independent frequencies beta1, beta2 (expected: a non-harmonic line at beta2, every line explained by k1 b1 + k2 b2).
n = np.arange(LO, HI); rng = np.random.default_rng(7)
b1, b2 = 0.2830, 0.1617
for lab, mask, rho in (('wide arc [1/4, 3/4]', np.abs(np.mod(b1 * n, 1.0) - 0.5) <= 0.25, 0.16),
                       ('two arcs b1, b2', (np.abs(np.mod(b1 * n, 1.0) - 0.5) <= 1 / 6) | (np.abs(np.mod(b2 * n, 1.0) - 0.5) <= 1 / 6), 0.14)):
    tn = n[mask & (rng.random(len(n)) < rho)].astype(np.int64)
    ln, W = flib.find_lines(tn, LO, HI, thr=0.03)
    thr = flib.line_thr(len(tn), HI - LO); e = flib.explain([l for l in ln if l[1] >= thr], W)
    fit = flib.arc_fit(tn, LO, HI, [f for f, s in ln[:flib.NCAND]]); occ, runs = flib.humps(fit['prof'])
    print(f"control {lab}: K={len(tn)} lines {e['n']} non-harmonic {len(e['nonharm'])} beta2 {e['beta2']} unexplained by 2 freqs "
          f"{len(e['unexplained2'])} | out_share {fit['out_share']:.3f} occupied bins {occ}/60 runs {runs}")
