#!/usr/bin/env python3
"""fig_torus.py -- Figure 2 of the note: two frequencies at once for U(9,17).

The members n of U(9,17) in [10^5, 10^6) (sgen.py), K of them, and the pair alpha, beta of Table 1: the maximisers near 4/9 and
near 1/17 of |K^-1 sum_n e(theta n)| on that decade, recomputed here by table_precise.py's method (the FFT start value in a
window of half-width 1/(2ab) about the fraction, the 41-point zoom, the bisection on the integer Theta = theta 2^64; the
transcription refine() of fig_phase.py, with table_precise's S_and_D), and required to equal table_precise.json's Theta
exactly and to print, to ten decimals, the digits of Table 1's row. The points (alpha n mod 1, beta n mod 1), each shifted
to [-1/2, 1/2) (the exact uint64 phase read as a signed integer, divided by 2^64), small and rasterised at 400 dpi; the
square [-1/4, 1/4]^2, where both cosines are nonnegative. Counted in integers: the members inside the closed square
(cos(2 pi alpha n) >= 0 and cos(2 pi beta n) >= 0), and those with |alpha n| <= 1/4 only and |beta n| <= 1/4 only.

usage: python3 fig_torus.py
writes $ULAM_WORK/figs/fig_torus.pdf and fig_torus.png; prints the counts.
"""
import os, sys, json
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ulam_vec_gen import sgen  # noqa: E402
from table_precise import kfrac, TWO64, Q1, Q3  # noqa: E402
from fig_phase import fft_top, refine, FIGS  # noqa: E402

A, B = 9, 17
LO, HI = 10 ** 5, 10 ** 6
PRINTED = ('0.4430263888', '0.0576337023')       # Table 1 of the note, row U(9,17)
JSON = os.path.join(HERE, '..', 'data', 'table_precise.json')


def fit(n):
    """table_precise.main()'s start value for each line, then refine(); returns [(Theta, |S|, 'k/a'), ...] for alpha, beta."""
    _, F, fr = fft_top(n, LO, HI - LO, 0.0, 0.5)
    out = []
    for num, den in ((kfrac(A, B), A), (kfrac(B, A), B)):
        c = num / den; win = (fr > c - 0.5 / (A * B)) & (fr < c + 0.5 / (A * B))
        f0 = float(fr[win][np.argmax(F[win])])
        Th, absS = refine(n, f0, HI - LO, (LO + HI) // 2)
        out.append((Th, absS, f'{num}/{den}'))
    return out


def side(Th, nu):
    """the wrong side: cos(2 pi theta n) >= 0, i.e. Theta n mod 2^64 in [0, 2^62] or [3 2^62, 2^64)."""
    p = np.uint64(Th) * nu
    return (p <= np.uint64(Q1)) | (p >= np.uint64(Q3)), p


def compute():
    u = sgen([A, B], HI - 1)
    n = u[(u >= LO) & (u < HI)].astype(np.int64)
    nu = n.astype(np.uint64)
    (Ta, Sa, fa), (Tb, Sb, fb) = fit(n)
    wa, pa = side(Ta, nu); wb, pb = side(Tb, nu)
    x = pa.view(np.int64).astype(np.float64) / float(TWO64)        # alpha n mod 1 in [-1/2, 1/2)
    y = pb.view(np.int64).astype(np.float64) / float(TWO64)
    Tpa, Tpb = (int(round(Fr(s) * TWO64)) for s in PRINTED)       # the printed ten-decimal values, for comparison
    wpa, _ = side(Tpa, nu); wpb, _ = side(Tpb, nu)
    stored = json.load(open(JSON, encoding='utf-8'))['U(9,17)']['lines']
    return dict(K=int(n.size), Theta=(Ta, Tb), absS=(Sa, Sb), fracs=(fa, fb), theta=(Ta / TWO64, Tb / TWO64),
                both=int(np.count_nonzero(wa & wb)), a_only=int(np.count_nonzero(wa & ~wb)), b_only=int(np.count_nonzero(wb & ~wa)),
                wa=int(np.count_nonzero(wa)), wb=int(np.count_nonzero(wb)),
                inside=[int(m) for m in n[wa & wb]],
                printed_counts=(int(np.count_nonzero(wpa & wpb)), int(np.count_nonzero(wpa)), int(np.count_nonzero(wpb))),
                stored_Theta=(stored[0]['Theta'], stored[1]['Theta']), stored_wrong=(stored[0]['wrong'], stored[1]['wrong']),
                x=x, y=y)


def report(C):
    ok_json = C['Theta'] == C['stored_Theta']
    ok_print = tuple(f'{t:.10f}' for t in C['theta']) == PRINTED
    print(f"U(9,17) on [10^5, 10^6): K = {C['K']}")
    print(f"   alpha = {C['theta'][0]:.15f} (near {C['fracs'][0]}, |S| = {C['absS'][0]:.4f}), "
          f"beta = {C['theta'][1]:.15f} (near {C['fracs'][1]}, |S| = {C['absS'][1]:.4f})")
    print(f"   Theta equal to table_precise.json: {'PASS' if ok_json else 'FAIL'}; ten decimals {tuple(f'{t:.10f}' for t in C['theta'])} "
          f"= Table 1 {PRINTED}: {'PASS' if ok_print else 'FAIL'}")
    print(f"   inside the closed square [-1/4, 1/4]^2: {C['both']}" + (f"  MEMBERS INSIDE: {C['inside']}" if C['both'] else ''))
    print(f"   |alpha n| <= 1/4 only: {C['a_only']} = {C['a_only'] / C['K']:.4f}; |beta n| <= 1/4 only: {C['b_only']} = "
          f"{C['b_only'] / C['K']:.4f}  (Table 1: 0.0219, 0.0629; all on the wrong side: {C['wa']}, {C['wb']}; "
          f"table_precise.json: {C['stored_wrong'][0]}, {C['stored_wrong'][1]})")
    pc = C['printed_counts']
    print(f"   at the printed ten-decimal values instead: inside {pc[0]}, wrong side of alpha {pc[1]}, of beta {pc[2]}")
    return ok_json and ok_print


def draw(C):
    import logging, matplotlib
    logging.getLogger('fontTools').setLevel(logging.ERROR)     # its notes on the cm fonts' header dates
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    plt.rcParams.update({'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
                         'axes.formatter.use_mathtext': True, 'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 6.5,
                         'ytick.labelsize': 6.5, 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
                         'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'pdf.fonttype': 42, 'savefig.facecolor': 'white',
                         'figure.facecolor': 'white', 'axes.unicode_minus': False})
    fig, ax = plt.subplots(figsize=(2.8, 2.8))
    ax.scatter(C['x'], C['y'], s=0.25, c='0.25', marker='.', linewidths=0, rasterized=True)
    ax.add_patch(Rectangle((-0.25, -0.25), 0.5, 0.5, fill=False, edgecolor='black', lw=0.8, zorder=3))
    ax.set_xlim(-0.5, 0.5); ax.set_ylim(-0.5, 0.5); ax.set_aspect('equal')
    tk = [-0.5, -0.25, 0, 0.25, 0.5]
    tl = [r'$-\frac{1}{2}$', r'$-\frac{1}{4}$', r'$0$', r'$\frac{1}{4}$', r'$\frac{1}{2}$']
    ax.set_xticks(tk); ax.set_xticklabels(tl); ax.set_yticks(tk); ax.set_yticklabels(tl)
    ax.set_xlabel(r'$\alpha n \ \mathrm{mod}\ 1$'); ax.set_ylabel(r'$\beta n \ \mathrm{mod}\ 1$')
    fig.tight_layout(pad=0.3)
    os.makedirs(FIGS, exist_ok=True)
    fig.savefig(os.path.join(FIGS, 'fig_torus.pdf'), dpi=400)
    fig.savefig(os.path.join(FIGS, 'fig_torus.png'), dpi=400)
    plt.close(fig)


def main():
    C = compute()
    ok = report(C)
    draw(C)
    print('wrote', os.path.join(FIGS, 'fig_torus.pdf'), 'and fig_torus.png')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
