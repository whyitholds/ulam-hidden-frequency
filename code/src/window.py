#!/usr/bin/env python3
"""Window question: what window does each start have, judged at its own spectral line, with q-fold pullbacks excluded?
Per start (bitset to 1e7; Hann lines of analyse.py's [1e6, 1e7) decade):
 (1) beta' = the strongest line, unless a submultiple (beta1 + j)/q (q = 2..6) is itself a significant line (then the
     fundamental is that submultiple); |S|/N at k beta' (k = 1..6) and the largest |S|/N over the submultiples per q;
     common fundamental of beta1 and the strongest non-harmonic line beta2: f with fold(q1 f) = beta1, fold(q2 f) = beta2
     (q1, q2 <= 12, tolerance 3/W).
 (2) per decade [1e4,1e5), [1e5,1e6), [1e6,1e7), absolute phases beta' n mod 1: occupied components on 1000 bins,
     mass outside the fixed middle third (1/3, 2/3); best arc of length 1/3 (offset free): outside mass and centre; best two-arc
     S_x = (x,2x) u (1-2x,1-x) (x in [0.05, 0.2], step 1e-4): x and outside mass; shoulder = members outside the best
     1/3-arc.  Sum-free test on the occupied support S (100000-point circle grid), at occupancy thresholds 1%, 3%, 10%.
 (3) pullback test: outside mass of the best 1/3-arc at q beta' (q = 2, 3, 4).
 (4) if a line at exactly 1/2 is significant: the same support numbers for even and odd members separately.
Reads $ULAM_WORK/bits and $ULAM_WORK/ana; writes $ULAM_WORK/windows.json when run on the default list of 48 starts; prints the log.
usage: python3 window.py [a_b ...]"""
import os, sys, csv, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get('ULAM_WORK') or os.path.join(HERE, '..', 'work')   # data directory: bits/, ana/, windows.json, stability.json
sys.path.insert(0, HERE)
import flib
RUN = os.path.join(WORK, 'bits'); ANA = os.path.join(WORK, 'ana')
N = 10 ** 7; DECS = [(10 ** 4, 10 ** 5), (10 ** 5, 10 ** 6), (10 ** 6, 10 ** 7)]
MG = 100000


def Sabs(t, f):
    return float(abs(np.exp(2j * np.pi * np.mod(f * t.astype(np.float64), 1.0)).mean()))


def zoom(t, f0, W, rounds=6):
    b, w = f0, 2.0 / W
    tf = t.astype(np.float64)
    for _ in range(rounds):
        g = np.linspace(b - w, b + w, 41)
        v = [abs(np.exp(2j * np.pi * np.mod(x * tf, 1.0)).mean()) for x in g]
        b = float(g[int(np.argmax(v))]); w /= 8
    return b


def local_max(t, f, W, n=11):
    tf = t.astype(np.float64)
    return max(abs(np.exp(2j * np.pi * np.mod(x * tf, 1.0)).mean()) for x in np.linspace(f - 1.0 / W, f + 1.0 / W, n))


def support(ps):
    """ps: absolute phases in [0,1). Returns dict of window numbers."""
    K = len(ps)
    h, _ = np.histogram(ps, bins=1000, range=(0, 1))
    res = {}
    for thr in (0.01, 0.03, 0.10):
        occ = h > thr * h.max()
        # components
        comps = []
        if (~occ).any():
            st = int(np.flatnonzero(~occ)[0]); k = st
            while k < st + 1000:
                if occ[k % 1000]:
                    m = k
                    while m < st + 1000 and occ[m % 1000]: m += 1
                    comps.append(((k % 1000) / 1000, (m % 1000) / 1000 if m % 1000 else 1.0, (m - k) / 1000)); k = m
                else: k += 1
        else: comps = [(0.0, 1.0, 1.0)]
        # sum-free tests on a fine grid
        g = np.repeat(occ, MG // 1000).astype(float)
        F = np.fft.rfft(g); ss = np.fft.irfft(F * F, MG) > 0.5          # S + S (cell sums cover i + j .. i + j + 2 fine cells)
        ss = ss | np.roll(ss, 1)
        Sb = g > 0.5
        idx = np.minimum((ps * MG).astype(np.int64), MG - 1)
        res[thr] = dict(occ=float(occ.mean()), comps=[(round(a, 3), round(b, 3)) for a, b, l in comps if l >= 0.01],
                        ncomp=sum(1 for a, b, l in comps if l >= 0.01),
                        overlap=float((Sb & ss).mean()), in_SS=float(ss[idx].mean()), uncovered=float((~(Sb | ss)).mean()))
    out_mid = float(np.mean(~((ps > 1 / 3) & (ps < 2 / 3))))
    ins, x = flib.best_arc(ps); c = (x + 1.0 / 6) % 1.0
    srt = np.sort(ps)
    def inside(a, b): return np.searchsorted(srt, b) - np.searchsorted(srt, a)
    xs = np.arange(0.05, 0.2 + 1e-9, 1e-4)        # two separated arcs (x < 1/4); S_x is sum-free for x <= 1/6
    o = np.array([1 - (inside(x_, 2 * x_) + inside(1 - 2 * x_, 1 - x_)) / K for x_ in xs]); ib = int(np.argmin(o))
    d = (ps - c + 0.5) % 1.0 - 0.5; outm = np.abs(d) > 1.0 / 6
    sh = (float(np.percentile(d[outm], 1)), float(np.percentile(d[outm], 99))) if outm.sum() > 10 else (np.nan, np.nan)
    sh_neg = float((d[outm] < 0).mean()) if outm.sum() else np.nan
    return dict(out_mid=out_mid, out_arc=1 - ins / K, centre=c, x=float(xs[ib]), out_Sx=float(o[ib]), shoulder=sh, shoulder_low=sh_neg, thr=res)


def analyse(a, b):
    o = json.load(open(os.path.join(ANA, f'u{a}_{b}.json'))); d7 = next(x for x in o['decades'] if x['lo'] == 10 ** 6)
    m = flib.load_bits(os.path.join(RUN, f'u{a}_{b}.bits'), N)
    t7 = np.flatnonzero(m[10 ** 6:]).astype(np.int64) + 10 ** 6; W = N - 10 ** 6
    b1 = zoom(t7, d7['lines'][0][0], W); b2 = d7['beta2']
    thr = flib.line_thr(len(t7), W)
    sub = {}
    for q in range(2, 7):
        best = (0.0, None)
        for j in range(q):
            for s_ in (1, -1):
                f = ((s_ * b1 + j) / q) % 1.0; f = min(f, 1 - f)
                v = local_max(t7, f, W)
                if v > best[0]: best = (v, f)
        sub[q] = best
    fund = [(v, f, q) for q, (v, f) in sub.items() if v >= thr]
    if fund:
        v, f, q = max(fund); bp = zoom(t7, f, W); why = f'submultiple (beta1 + j)/{q} is a line (|S| {v:.3f})'
    else:
        bp = b1; why = 'strongest line; no submultiple above the line threshold'
    harm = {k: Sabs(t7, k * bp) for k in range(1, 7)}
    common = None
    if b2 is not None:
        tol = 3.0 / W
        for q1 in range(1, 13):
            for q2 in range(1, 13):
                if common: break
                for j in range(q1):
                    for s_ in (1, -1):
                        f = ((s_ * b1 + j) / q1) % 1.0
                        if abs(flib.fold(q2 * f) - b2) <= q2 * tol: common = (q1, q2, f); break
    half = any(abs(f - 0.5) <= 3.0 / W for f, s in d7['lines'] if s >= thr)
    sup2 = None
    if b2 is not None:
        b2z = zoom(t7, b2, W); sp2 = support(np.mod(b2z * t7.astype(np.float64), 1.0))
        sup2 = dict(beta2=b2z, S=Sabs(t7, b2z), out_arc=sp2['out_arc'], centre=sp2['centre'], occ=sp2['thr'][0.03]['occ'],
                    comps=sp2['thr'][0.03]['comps'], overlap=sp2['thr'][0.03]['overlap'], in_SS=sp2['thr'][0.03]['in_SS'])
    rec = dict(a=a, b=b, beta1=b1, beta2=b2, sup2=sup2, beta_prime=bp, why=why, line_thr=thr, harm=harm, sub={q: v for q, (v, f) in sub.items()},
               common=common, half_line=half, S_half=Sabs(t7, 0.5), decades=[])
    for lo, hi in DECS:
        t = np.flatnonzero(m[lo:hi]).astype(np.int64) + lo
        ps = np.mod(bp * t.astype(np.float64), 1.0)
        sp = support(ps)
        pull = {}
        for q in (2, 3, 4):
            ins, x = flib.best_arc(np.mod(q * ps, 1.0)); pull[q] = 1 - ins / len(t)
        dd = dict(lo=lo, hi=hi, K=len(t), S1=Sabs(t, bp), pull=pull, **sp)
        if half:
            for lab, sel in (('even', t % 2 == 0), ('odd', t % 2 == 1)):
                pp = ps[sel]; ins, x = flib.best_arc(pp)
                h, _ = np.histogram(pp, bins=1000, range=(0, 1)); occ = h > 0.03 * h.max()
                dd[lab] = dict(share=float(sel.mean()), out_arc=1 - ins / len(pp), centre=(x + 1 / 6) % 1.0, occ=float(occ.mean()),
                               out_mid=float(np.mean(~((pp > 1 / 3) & (pp < 2 / 3)))))
        rec['decades'].append(dd)
    return rec


def fmt(rec):
    L = [f"U({rec['a']},{rec['b']}): beta1 {rec['beta1']:.9f}, beta2 {rec['beta2'] if rec['beta2'] is None else round(rec['beta2'], 9)}, "
         f"beta' {rec['beta_prime']:.9f} ({rec['why']}); line_thr {rec['line_thr']:.3f}; |S| at k beta' (k=1..6): "
         + ' '.join(f"{v:.3f}" for v in rec['harm'].values()) + "; max |S| at submultiples q=2..6: " + ' '.join(f"{v:.3f}" for v in rec['sub'].values())
         + f"; common fundamental of beta1, beta2 (q<=12): {rec['common']}; |S(1/2)| {rec['S_half']:.3f}"]
    if rec['sup2']:
        q = rec['sup2']
        L.append(f"   at beta2 {q['beta2']:.9f} ([1e6,1e7)): |S| {q['S']:.3f} out(best 1/3-arc) {q['out_arc']:.4f} centre {q['centre']:.4f} occ3% {q['occ']:.3f} "
                 f"comps {q['comps']} S n (S+S) {q['overlap']:.4f} members in S+S {q['in_SS']:.4f}")
    for d in rec['decades']:
        t3 = d['thr'][0.03]
        L.append(f"   [{d['lo']:.0e},{d['hi']:.0e}) K={d['K']} |S(beta')| {d['S1']:.3f} | out(mid third) {d['out_mid']:.4f} out(best 1/3-arc) {d['out_arc']:.4f} "
                 f"centre {d['centre']:.4f} | best S_x x={d['x']:.4f} out {d['out_Sx']:.4f} | shoulder range {d['shoulder'][0]:+.3f}..{d['shoulder'][1]:+.3f} "
                 f"(low side {d['shoulder_low']:.2f}) | occ3% {t3['occ']:.3f} comps {t3['comps']} | S n (S+S) {t3['overlap']:.4f}, members in S+S "
                 f"{t3['in_SS']:.4f}, uncovered {t3['uncovered']:.4f} (1%: {d['thr'][0.01]['overlap']:.4f}/{d['thr'][0.01]['uncovered']:.4f}; "
                 f"10%: {d['thr'][0.1]['overlap']:.4f}/{d['thr'][0.1]['uncovered']:.4f}) | pullback: out(best 1/3-arc) at 2,3,4 beta' "
                 + ' '.join(f"{d['pull'][q]:.4f}" for q in (2, 3, 4))
                 + (f" | even {d['even']['share']:.3f}: out {d['even']['out_arc']:.4f} centre {d['even']['centre']:.3f} occ {d['even']['occ']:.3f}; "
                    f"odd {d['odd']['share']:.3f}: out {d['odd']['out_arc']:.4f} centre {d['odd']['centre']:.3f} occ {d['odd']['occ']:.3f}" if 'even' in d else ''))
    return '\n'.join(L)


if __name__ == '__main__':
    if len(sys.argv) > 1:
        todo = [tuple(int(x) for x in s.split('_')) for s in sys.argv[1:]]
    else:
        todo = [(a, b) for a in range(9, 31, 2) for b in range(a + 2, 31, 2) if math.gcd(a, b) == 1]   # the 48 starts: a, b odd, coprime, 9 <= a < b <= 30
    recs = []
    for a, b in todo:
        rec = analyse(a, b); recs.append(rec); print(fmt(rec), flush=True)
    wj = os.path.join(WORK, 'windows.json'); keep = {}
    if os.path.exists(wj): keep = {(r['a'], r['b']): r for r in json.load(open(wj))}
    for r in recs: keep[(r['a'], r['b'])] = r
    os.makedirs(WORK, exist_ok=True)
    json.dump(list(keep.values()), open(wj, 'w'), indent=0, default=str)
