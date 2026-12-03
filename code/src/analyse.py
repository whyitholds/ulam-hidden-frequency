#!/usr/bin/env python3
"""Per-start analysis of a bitset made by ulam_fft_gen.py.
usage: python3 analyse.py a b N [tracked_beta]
reads $ULAM_WORK/bits/u{a}_{b}.bits, writes $ULAM_WORK/ana/u{a}_{b}.json.  Deterministic."""
import os, sys, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get('ULAM_WORK') or os.path.join(HERE, '..', 'work')   # data directory: bits/, ana/, windows.json, stability.json
sys.path.insert(0, HERE)
import flib

RUN = os.path.join(WORK, 'bits'); ANA = os.path.join(WORK, 'ana'); os.makedirs(ANA, exist_ok=True)
wrap = lambda x: (x + 0.5) % 1.0 - 0.5


def main(a, b, N, btracked=None):
    T0 = time.time()
    m = flib.load_bits(os.path.join(RUN, f'u{a}_{b}.bits'), N)
    t = np.flatnonzero(m).astype(np.int64)
    out = dict(a=a, b=b, N=N, K=int(len(t)), K_at={str(h): int((t < h).sum()) for h in (10 ** 5, 10 ** 6, 10 ** 7, 10 ** 8) if h <= N})
    decs = [(10 ** e, 10 ** (e + 1)) for e in range(4, 8) if 10 ** (e + 1) <= N]
    out['decades'] = []
    for lo, hi in decs:
        tw = t[(t >= lo) & (t < hi)]
        thr = flib.line_thr(len(tw), hi - lo)
        lines, W = flib.find_lines(tw, lo, hi, thr=min(0.03, thr))
        L05 = [l for l in lines if l[1] >= thr]
        ex = flib.explain(L05, W)
        cands = [f for f, s in lines[:flib.NCAND]]
        if not cands:
            f, F, L, w = flib.spectrum(tw, lo, hi); cands = [float(f[int(np.argmax(F))])]
        fit = flib.arc_fit(tw, lo, hi, cands)
        occ, runs = flib.humps(fit['prof'])
        out['decades'].append(dict(lo=lo, hi=hi, K=int(len(tw)), lines=[(round(f, 12), round(s, 4)) for f, s in lines[:25]],
                                   thr=thr, n_lines=len(L05), n_lines_003=len(lines), nonharm=[(round(f, 12), round(s, 4)) for f, s in ex['nonharm']],
                                   beta2=ex['beta2'], unexplained2=[(round(f, 12), round(s, 4)) for f, s in ex['unexplained2']],
                                   out_share=fit['out_share'], beta_fit=fit['beta'], fit_cand=fit['cand'], prof=fit['prof'],
                                   occupied_bins=occ, runs=runs))
        print(f"  [{lo:.0e},{hi:.0e}) K={len(tw)} lines>={thr:.3f}: {len(L05)} non-harm {len(ex['nonharm'])} unexpl2 {len(ex['unexplained2'])} "
              f"top {[(round(f, 6), round(s, 3)) for f, s in lines[:4]]} out {fit['out_share']:.4f} (cand {fit['cand']}) occ {occ} runs {runs} "
              f"{time.time() - T0:.0f}s", flush=True)
    # crystal checks
    out['period'] = flib.periodic(t)
    lo = N // 10
    out['even_last_decade'] = int(((t >= lo) & (t % 2 == 0)).sum())
    # R83 estimator at each power of ten >= 1e6 up to N
    out['r83'] = {}
    for H in (10 ** 6, 10 ** 7, 10 ** 8):
        if H > N: continue
        tt = t[t <= H]
        r = flib.r83_beta(tt, H)
        r['psi_a'], r['psi_b'] = wrap(r['beta'] * a - r['centre']), wrap(r['beta'] * b - r['centre'])
        w = tt[tt > H // 10]
        ins, x = flib.best_arc(np.mod(r['raw'] * w.astype(np.float64), 1.0))
        c_arc = (x + 1.0 / 6) % 1.0
        if r['raw'] > 0.5: c_arc = (-c_arc) % 1.0
        r['centre_arc'] = c_arc; r['out_share_arc'] = 1 - ins / len(w)
        r['psi_a_arc'], r['psi_b_arc'] = wrap(r['beta'] * a - c_arc), wrap(r['beta'] * b - c_arc)
        if btracked is not None:
            r2 = flib.r83_beta(tt, H, start=min(btracked, 1 - btracked) if r['raw'] <= 0.5 else 1 - btracked)
            r['tracked_beta'], r['tracked_err'], r['tracked_strength'] = r2['beta'], r2['err'], r2['strength']
        out['r83'][str(H)] = r
        print(f"  R83 H={H:.0e}: beta {r['beta']:.10f} +-{r['err']:.1e} |S| {r['strength']:.3f} centre {r['centre']:.4f} psi_a {r['psi_a']:+.3f} "
              f"psi_b {r['psi_b']:+.3f}" + (f" | tracked {r['tracked_beta']:.10f} |S| {r['tracked_strength']:.3f}" if btracked is not None else ''),
              flush=True)
    out['t_analyse'] = round(time.time() - T0, 1)
    json.dump(out, open(os.path.join(ANA, f'u{a}_{b}.json'), 'w'), indent=1)
    return out


if __name__ == '__main__':
    a, b, N = int(sys.argv[1]), int(sys.argv[2]), int(float(sys.argv[3]))
    btracked = float(sys.argv[4]) if len(sys.argv) > 4 else None
    print(f"U({a},{b}) N={N}", flush=True)
    main(a, b, N, btracked)
