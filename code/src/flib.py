"""Spectral-line analysis helpers.  Deterministic; no random elements except the explicit
null control (seeded).  Bitset format: bit n of little-endian u64 word n/64 = [n member].

Definitions:
  window D = [lo, hi): members t in D, W = hi - lo, K = #members.
  spectrum: Hann-windowed indicator, |S_w(f)| / sum(w over members), zero-padded FFT (pad factor 2), f in [FMIN, 1/2].
  lines: greedy peak picking: top bin -> refined by maximising the Hann-weighted |S| (zoom grid) -> recorded -> bins within
         EXCL/W of it removed -> repeat while the normalised height >= THR (or MAXLINES reached).
  harmonic: line f is a harmonic of beta1 if |f - fold(k beta1)| <= TOL/W for some 2 <= k <= KH (fold(x) = distance of x mod 1
         to the nearest integer, i.e. into [0, 1/2]).  Two-frequency check: f = fold(k1 beta1 + k2 beta2), |k1|, |k2| <= K2.
  arc fit: for a candidate beta, phases psi = beta t mod 1; the most-populated closed arc of length 1/3 is found on a 3600-bin
         histogram (circular sliding sum of 1200 bins); outside share = 1 - inside / K.  'best-fitting frequency' = the beta
         minimising the outside share over a 201-point grid of +-2/W around each of the top NCAND lines of the window.
  single-line estimator (survey): FFT peak of the indicator on (H/10, H] (f >= 0.004), then 7 rounds of 41-point zoom
         grids maximising |mean exp(2 pi i beta t)| (start width 2/H, /8 per round); beta folded into (0, 1/2]; precision =
         half the difference of the same fit on the two halves of the window; centre = circular mean phase.
"""
import numpy as np

FMIN = 0.004
THR = 0.05          # floor of the line threshold (normalised Hann |S|); see line_thr (see noise.py)
EXCL = 6.0          # exclusion half-width around a picked line, in units of 1/W
MAXLINES = 200
TOL = 3.0           # harmonic tolerance, units of 1/W
KH = 20
K2 = 10
NCAND = 5
NBIN_FINE = 3600
NPROF = 60


def line_thr(K, W):
    """significance threshold for a line in a window of length W with K members: max(THR, 4 sqrt(ln L / K)), L = padded FFT
    length; the Bernoulli null maximum is about 1.2-1.3 sqrt(ln L / K) (noise.py), so the threshold is >= 3x the null max."""
    L = 1 << (int(np.ceil(np.log2(W))) + 1)
    return max(THR, 4.0 * np.sqrt(np.log(L) / max(K, 1)))


def load_bits(path, n):
    b = np.fromfile(path, dtype=np.uint8, count=(n + 7) // 8)
    return np.unpackbits(b, bitorder='little')[:n].astype(bool)


def members(m, lo, hi):
    return np.flatnonzero(m[lo:hi]).astype(np.int64) + lo


def fold(x):
    x = np.mod(x, 1.0)
    return np.minimum(x, 1.0 - x)


# ---------------------------------------------------------------- spectrum and lines
def _hann(t, lo, W):
    return 0.5 - 0.5 * np.cos(2 * np.pi * (t - lo + 0.5) / W)


def hann_S(t, lo, W, betas, w=None):
    """normalised Hann-weighted |S| at each beta (chunked over betas)."""
    if w is None: w = _hann(t, lo, W)
    tf = (t - lo).astype(np.float64); out = []
    for b in np.atleast_1d(betas):
        z = np.exp(2j * np.pi * np.mod(b * tf, 1.0))
        out.append(abs((w * z).sum()) / w.sum())
    return np.array(out)


def spectrum(t, lo, hi):
    W = hi - lo
    L = 1 << (int(np.ceil(np.log2(W))) + 1)
    w = _hann(t, lo, W)
    x = np.zeros(L); x[t - lo] = w
    # no mean removal needed: the Hann leak of f = 0 is negligible beyond 2/W << FMIN
    F = np.abs(np.fft.rfft(x)) / w.sum()
    f = np.arange(len(F)) / L
    F[(f < FMIN) | (f > 0.5)] = 0.0
    return f, F, L, w


def refine_line(t, lo, W, f0, w, rounds=6):
    b0, span = f0, 2.0 / W
    for _ in range(rounds):
        g = np.linspace(b0 - span, b0 + span, 41)
        v = hann_S(t, lo, W, g, w)
        b0 = float(g[int(np.argmax(v))]); span /= 8
    return b0, float(hann_S(t, lo, W, [b0], w)[0])


def find_lines(t, lo, hi, thr=THR, maxlines=MAXLINES):
    """greedy line picking on the padded Hann spectrum; position by Gaussian (log-parabolic) interpolation of the three
    top bins (Hann main lobe), height = exact normalised Hann |S| at that position."""
    W = hi - lo
    f, F, L, w = spectrum(t, lo, hi)
    F0 = F; F = F.copy(); out = []
    ex = int(np.ceil(EXCL * L / W))
    while len(out) < maxlines:
        i = int(np.argmax(F))
        if F[i] < 0.8 * thr: break
        nxt = F0[i + 1] if i + 1 < len(F0) else F0[i - 1]       # f = 1/2 bin: the spectrum is symmetric about 1/2
        y0, y1, y2 = np.log(max(F0[i - 1], 1e-300)), np.log(F0[i]), np.log(max(nxt, 1e-300))
        den = y0 - 2 * y1 + y2
        d = 0.5 * (y0 - y2) / den if den < 0 else 0.0
        b = (i + max(-0.5, min(0.5, d))) / L
        b = min(b, 1.0 - b)
        s = float(hann_S(t, lo, W, [b], w)[0])
        F[max(i - ex, 0): i + ex + 1] = 0.0
        if s >= thr: out.append((b, s))
    out.sort(key=lambda x: -x[1])
    return out, W


def explain(lines, W):
    """harmonic / two-frequency bookkeeping. Returns dict with beta1, harmonic flags, beta2, combo flags."""
    if not lines: return dict(beta1=None, n=0, nonharm=[], beta2=None, unexplained2=[])
    b1 = lines[0][0]; tol = TOL / W
    nonharm = []
    for f, s in lines[1:]:
        k = np.arange(2, KH + 1)
        if np.min(np.abs(f - fold(k * b1))) > tol: nonharm.append((f, s))
    b2, unexpl = None, []
    if nonharm:
        b2 = nonharm[0][0]
        k1, k2 = np.meshgrid(np.arange(-K2, K2 + 1), np.arange(-K2, K2 + 1))
        combos = fold(k1.ravel() * b1 + k2.ravel() * b2)
        for f, s in nonharm[1:]:
            if np.min(np.abs(f - combos)) > tol: unexpl.append((f, s))
    return dict(beta1=b1, n=len(lines), nonharm=nonharm, beta2=b2, unexplained2=unexpl)


# ---------------------------------------------------------------- arc fit
def best_arc(psi):
    """psi in [0,1): (inside count of the best closed arc of length 1/3 on the fine histogram, arc start x)."""
    h = np.bincount(np.minimum((psi * NBIN_FINE).astype(np.int64), NBIN_FINE - 1), minlength=NBIN_FINE)
    c = np.concatenate([h, h[:NBIN_FINE // 3]]).cumsum()
    win = c[NBIN_FINE // 3 - 1:NBIN_FINE // 3 - 1 + NBIN_FINE] - np.concatenate([[0], c[:NBIN_FINE - 1]])
    j = int(np.argmax(win))
    return int(win[j]), j / NBIN_FINE


def arc_fit(t, lo, hi, cands):
    """minimise the outside share over +-2/W grids around each candidate beta."""
    W = hi - lo; K = len(t); tf = (t - lo).astype(np.float64)
    best = None
    for ci, b0 in enumerate(cands):
        g = np.linspace(b0 - 2.0 / W, b0 + 2.0 / W, 201)
        for b in g:
            psi = np.mod(b * tf, 1.0)
            ins, x = best_arc(psi)
            if best is None or ins > best[0]: best = (ins, float(b), x, ci)
    ins, b, x, ci = best
    psi = np.mod(b * tf + (1.0 / 3 - x), 1.0)          # best arc moved onto [1/3, 2/3]
    prof = np.bincount(np.minimum((psi * NPROF).astype(np.int64), NPROF - 1), minlength=NPROF)
    return dict(beta=b, out_share=1.0 - ins / K, cand=ci, prof=prof.tolist(), K=K)


def humps(prof, frac=0.1):
    """occupied bins (>= frac * uniform share) and the number of circular runs of occupied bins."""
    p = np.asarray(prof, float); occ = p >= frac * p.sum() / len(p)
    if occ.all(): return int(occ.sum()), 1
    k = np.argmin(occ)            # start at an empty bin
    o = np.roll(occ, -k)
    runs = int(np.sum(o[1:] & ~o[:-1]) + (1 if o[0] else 0))
    return int(occ.sum()), runs


# ---------------------------------------------------------------- single-line estimator (FFT peak, then a zoom)
def r83_S(t, betas):
    tf = t.astype(np.float64)
    return np.array([abs(np.exp(2j * np.pi * ((bb * tf) % 1.0)).mean()) for bb in np.atleast_1d(betas)])


def r83_fft_peak(t, lo, hi):
    tt = t[(t > lo) & (t <= hi)]
    L = 1 << int(np.ceil(np.log2(hi - lo + 1)))
    x = np.zeros(L, dtype=np.float32); x[tt - lo - 1] = 1; x -= x.mean()
    F = np.abs(np.fft.rfft(x)); f = np.arange(len(F)) / L
    F[f < FMIN] = 0
    i = int(np.argmax(F)); return f[i], F[i] / len(tt)


def r83_refine(t, b0, w):
    for _ in range(7):
        g = np.linspace(b0 - w, b0 + w, 41); v = r83_S(t, g); j = int(np.argmax(v)); b0 = g[j]; w = w / 8
    return b0


def r83_beta(t, H, start=None):
    """t: all members <= H (sorted).  Returns beta (folded), err, strength, centre; start: refine around this beta
    instead of the FFT peak (to follow a given line)."""
    lo = H // 10; w = t[t > lo]
    if start is None:
        bf, _ = r83_fft_peak(t, lo, H)
    else:
        bf = start
    br = r83_refine(w, bf, 2.0 / H)
    half = lo + (H - lo) // 2
    b1 = r83_refine(w[w <= half], br, 4.0 / H); b2 = r83_refine(w[w > half], br, 4.0 / H)
    z = np.exp(2j * np.pi * ((br * w.astype(np.float64)) % 1.0)).mean()
    beta = min(br, 1 - br)
    ctr = (np.angle(z) / (2 * np.pi)) % 1.0
    if br > 0.5: ctr = (-ctr) % 1.0
    return dict(beta=float(beta), err=float(abs(b1 - b2) / 2), strength=float(abs(z)), centre=float(ctr), raw=float(br))


def periodic(t, pmax=5000):
    """smallest p <= pmax with constant differences pattern on the last half of the members."""
    h = len(t) // 2; d = np.diff(t[h:])
    for p in range(1, pmax + 1):
        if len(d) > 4 * p and (d[p:] == d[:-p]).all(): return p
    return None
