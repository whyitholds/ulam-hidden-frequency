#!/usr/bin/env python3
"""fig_phase.py -- Figure 1 of the note: the phases of the terms and of the sums of two terms.

Three panels in one row, the same axes, the horizontal axis theta*n mod 1 on [0, 1]:
  (a) the Ulam sequence U(1,2), terms a <= N = 10^6, at the frequency the note quotes in Section 1.1 (Steinerberger's
      angle 2.5714474995, printed there), theta = 2.5714474995 / (2 pi) cycles -- NOT fitted (nothing of this sequence is written to any file but the histogram);
  (b) the Ulam sequence U(2,3), terms a <= N, at its own measured frequency;
  (c) the sequence grown by the same rule (s = 1) from {2, 3} u R, R the integers 4..60 each taken with probability 0.3 by
      numpy.random.default_rng(2) (one draw per integer, in increasing order), terms a <= N, at its own measured frequency.
In (b) and (c) theta is the frequency in (0, 1/2] of the highest peak of |sum_{a <= N} e(theta a)| outside the main lobe at
0 -- the top bin, on [0.004, 1/2] (the note's range for lines, Section 4), of the zero-padded transform of the indicator of
the terms (length 2^(ceil(log2 N) + 1), the note's L) -- refined with the note's own maximiser: the 7 rounds of the 41-point
zoom of |S| and the bisection on the sign of d|S|^2/dtheta over theta held as an integer Theta = theta 2^64, transcribed
from table_precise.main() (steps 1 and 2) with its S_and_D imported; the local-maximum gate of table_precise is kept.
In each panel: the histogram of theta*a mod 1 over the terms (shaded bars, forty bins) and of theta*(x + y) mod 1 over all
pairs of terms x < y with x + y <= L = 2*10^4 (a step line, the same bins), each normalised to unit area; light vertical
lines at 1/4 and 3/4, between which the cosine is negative. Every phase is Theta*n mod 2^64, exact in uint64 arithmetic;
'negative cosine' is Theta*n mod 2^64 in the open interval (2^62, 3*2^62), counted in integers.

usage: python3 fig_phase.py
writes $ULAM_WORK/figs/fig_phase.pdf and fig_phase.png; prints the numbers of each panel.
"""
import os, sys
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from ulam_vec_gen import sgen  # noqa: E402
from table_precise import S_and_D, margin, TWO64, Q1, Q3  # noqa: E402

FIGS = os.path.join(os.environ.get('ULAM_WORK') or os.path.join(HERE, '..', 'work'), 'figs')
N = 10 ** 6                      # terms a <= N
L = 2 * 10 ** 4                  # pairs x < y with x + y <= L
SEED, PROB, RLO, RHI = 2, 0.3, 4, 60
BINS = 40
LO_F = 0.004                     # outside the main lobe at 0: the note's range for lines, [0.004, 1/2]
ALPHA_U12 = '2.5714474995'       # the angle printed in the note's Section 1.1 (Steinerberger's quotation)
PI50 = '3.14159265358979323846264338327950288419716939937510'


def random_start(seed=SEED):
    """R: each integer RLO..RHI taken with probability PROB, one uniform draw per integer in increasing order."""
    rng = np.random.default_rng(seed)
    ints = np.arange(RLO, RHI + 1)
    return [int(x) for x in ints[rng.random(ints.size) < PROB]]


def fft_top(n, offset, span, flo, fhi):
    """top bin of |FFT| / K of the indicator of n - offset (zero-padded to 2^(ceil(log2 span) + 1)) on flo <= f <= fhi."""
    Lf = 1 << (int(np.ceil(np.log2(span))) + 1)
    x = np.zeros(Lf); x[n - offset] = 1.0
    F = np.abs(np.fft.rfft(x)) / n.size; fr = np.arange(F.size) / Lf
    win = (fr >= flo) & (fr <= fhi)
    return float(fr[win][np.argmax(F[win])]), F, fr


def refine(n, f0, W, centre):
    """table_precise.main(), steps 1 (the zoom, from the start value f0) and 2 (the bisection on the integer Theta), and its
    local-maximum gate, transcribed line for line; W is the length of the range (9*10^5 on a decade), centre its middle."""
    nu = n.astype(np.uint64); nc = (n - centre).astype(np.float64)
    bb, w = f0, 2.0 / W
    for _ in range(7):
        g = bb - w + 2 * w * np.arange(41) / 40
        v = [abs(np.exp(2j * np.pi * np.mod(gg * n.astype(np.float64), 1.0)).mean()) for gg in g]
        bb = float(g[int(np.argmax(v))]); w /= 8
    lo = int(round((bb - 1e-8) * TWO64)); hi = int(round((bb + 1e-8) * TWO64))
    _, dlo = S_and_D(nu, nc, lo); _, dhi = S_and_D(nu, nc, hi)
    if not (dlo > 0 > dhi):
        raise SystemExit(f'refine: no sign change on the bracket ({dlo:.3e}, {dhi:.3e})')
    while hi - lo > 1:
        mid = (lo + hi) // 2
        _, dm = S_and_D(nu, nc, mid)
        if dm > 0: lo = mid
        else: hi = mid
    Th = (lo + hi) // 2
    dd = int(round(1e-14 * TWO64))
    _, dm_ = S_and_D(nu, nc, Th - dd); _, dp_ = S_and_D(nu, nc, Th + dd)
    if not (dm_ > 0 > dp_):
        raise SystemExit(f'refine: LOCAL-MAX gate fails: derivative {dm_:+.3e} at -1e-14, {dp_:+.3e} at +1e-14')
    S, _ = S_and_D(nu, nc, Th)
    return Th, float(abs(S))


def theta_printed():
    """Theta = round(2^64 * 2.5714474995 / (2 pi)), pi to fifty decimals."""
    return int(round(Fr(ALPHA_U12) / (2 * Fr(PI50)) * TWO64))


def pair_sums(t, Lp):
    tt = t[t < Lp]
    out = [tt[i] + tt[i + 1:][tt[i + 1:] <= Lp - tt[i]] for i in range(tt.size)]
    return np.concatenate(out) if out else np.zeros(0, dtype=np.int64)


def neg_count(Th, n):
    p = np.uint64(Th) * n.astype(np.uint64)                       # Theta n mod 2^64, exact
    return int(np.count_nonzero((p > np.uint64(Q1)) & (p < np.uint64(Q3)))), p


def panel(name, start, how, Lp=L):
    t = sgen(start, N)
    out = dict(name=name, start=list(start), how=how)
    if how == 'printed':
        Th = theta_printed()
    else:
        f0, F, fr = fft_top(t, 0, N, LO_F, 0.5)
        Th, absS = refine(t, f0, N, N // 2)
        th = Th / TWO64
        win = (fr >= LO_F) & (fr <= 0.5)
        far = win & (np.abs(fr - th) > 5.0 / N)                     # every other bin of the range
        lobe = (fr >= 1.5 / N) & (fr < LO_F)                        # the zero peak's side lobes, below the range
        out.update(f0=f0, absS=absS, other_bin=float(F[far].max()), other_at=float(fr[far][np.argmax(F[far])]),
                   lobe_bin=float(F[lobe].max()))
    K = int(t.size)
    neg, p = neg_count(Th, t)
    ph = p.astype(np.float64) / float(TWO64)
    s = pair_sums(t, Lp)
    negp, ps = neg_count(Th, s)
    php = ps.astype(np.float64) / float(TWO64)
    edges = np.linspace(0.0, 1.0, BINS + 1)
    out.update(Theta=Th, theta=Th / TWO64, K=K, neg=neg, share=neg / K, meancos=float(np.cos(2 * np.pi * ph).mean()),
               P=int(s.size), negp=negp, sharep=negp / s.size,
               ht=np.histogram(ph, bins=edges, density=True)[0], hp=np.histogram(php, bins=edges, density=True)[0],
               ct=np.histogram(ph, bins=edges)[0], cp=np.histogram(php, bins=edges)[0], edges=edges,
               margin_terms=margin(t, Th), margin_pairs=margin(s, Th))
    return out


def panels(seed=SEED, Lp=L):
    R = random_start(seed)
    spec = [('U(1,2)', [1, 2], 'printed'), ('U(2,3)', [2, 3], 'fit'), ('random', sorted([2, 3] + R), 'fit')]
    return R, [panel(nm, st, how, Lp) for nm, st, how in spec]


def report(P):
    if P['how'] == 'printed':
        print(f"{P['name']}: theta = 2.5714474995/(2 pi) (printed, not fitted)")
    else:
        print(f"{P['name']}: theta = {P['theta']:.10f} (|S| = {P['absS']:.4f}; top bin {P['f0']:.7f}; highest other bin of "
              f"[0.004, 1/2] {P['other_bin']:.4f} at {P['other_at']:.7f}; highest bin of [1.5/N, 0.004) {P['lobe_bin']:.4f}; "
              f"margins: terms {P['margin_terms']:.2e}, pair sums {P['margin_pairs']:.2e})")
    print(f"   terms {P['K']}; negative cosine {P['neg']} = {P['share']:.4f}; mean cosine {P['meancos']:+.4f}; "
          f"pairs {P['P']}; pair sums with negative cosine {P['negp']} = {P['sharep']:.4f}")
    if P['how'] == 'printed':
        ok = P['margin_terms'] > 2.0 ** -64 and P['margin_pairs'] > 2.0 ** -64
        print('   the counts are the same for the exact theta (within 2^-65 of Theta/2^64): ' + ('PASS' if ok else 'FAIL'))


def draw(R, PS):
    import logging, matplotlib
    logging.getLogger('fontTools').setLevel(logging.ERROR)     # its notes on the cm fonts' header dates
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
                         'axes.formatter.use_mathtext': True, 'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 6.5,
                         'ytick.labelsize': 6.5, 'legend.fontsize': 6.5, 'axes.linewidth': 0.5, 'xtick.major.width': 0.5,
                         'ytick.major.width': 0.5, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'pdf.fonttype': 42,
                         'savefig.facecolor': 'white', 'figure.facecolor': 'white', 'axes.unicode_minus': False})
    fig, axes = plt.subplots(1, 3, figsize=(5.0, 1.9), sharey=True)
    top = max(max(P['ht'].max(), P['hp'].max()) for P in PS)
    for ax, P, lab in zip(axes, PS, ('(a)', '(b)', '(c)')):
        e = P['edges']
        ax.bar(e[:-1], P['ht'], width=np.diff(e), align='edge', color='0.75', edgecolor='none', label='terms')
        ax.stairs(P['hp'], e, baseline=None, color='black', lw=0.8, label='sums of two terms', zorder=3)
        for q in (0.25, 0.75):
            ax.axvline(q, color='0.55', lw=0.5, ls=(0, (2, 2)), zorder=0)
        ax.set_xlim(0, 1); ax.set_ylim(0, 1.08 * top)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
        ax.set_xticklabels([r'$0$', r'$\frac{1}{4}$', r'$\frac{1}{2}$', r'$\frac{3}{4}$', r'$1$'])
        ax.set_xlabel(r'$\theta n \ \mathrm{mod}\ 1$')
        ax.text(0.04, 0.96, lab, transform=ax.transAxes, ha='left', va='top')
        for sp in ('top', 'right'):
            ax.spines[sp].set_visible(False)
    axes[0].set_ylabel('density')
    hl = dict(zip(*axes[0].get_legend_handles_labels()[::-1]))
    lbl = ['terms', 'sums of two terms']; h = [hl[k] for k in lbl]
    fig.legend(h, lbl, loc='upper center', ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.0), handlelength=1.6)
    fig.tight_layout(rect=(0, 0, 1, 0.9), w_pad=0.6)
    os.makedirs(FIGS, exist_ok=True)
    fig.savefig(os.path.join(FIGS, 'fig_phase.pdf'))
    fig.savefig(os.path.join(FIGS, 'fig_phase.png'), dpi=300)
    plt.close(fig)


def main():
    R, PS = panels()
    print(f'R = {R}  (seed {SEED}, probability {PROB}, integers {RLO}..{RHI}); N = {N}, L = {L}, {BINS} bins')
    for P in PS:
        report(P)
    draw(R, PS)
    print('wrote', os.path.join(FIGS, 'fig_phase.pdf'), 'and fig_phase.png')


if __name__ == '__main__':
    main()
