#!/usr/bin/env python3
"""The census: per start, the share of members on the wrong side of the better of its two lines, per decade, and the class of the start.
The wrong-side count at a frequency f over members t is exact: with F = round(frac(f) 2^64), the phase of t is F t mod 2^64
(uint64 arithmetic), and cos(2 pi f t) >= 0 iff (F t + 2^62) mod 2^64 < 2^63.  (A float reading is run beside it at the
better line of every decade of the 48 and the two are compared.)  Lines, zooms and spectra are window.zoom, window.Sabs,
flib.spectrum.
modes (each writes $ULAM_WORK/census/<mode>.json and prints its log):
  measure48  the 48 from the stored members and stability.json: per decade the two lines' counts, the better line, the
             halves' counts (phase-free and best phase), the float check, and at [1e7, 1e8) where the wrong-side members sit
  reds       the base (the steady start with the largest share at D8) and RED-1 / RED-2 (thinning the wrong side must change the class)
  classes    the class table of the 48 (phase-free; best phase beside) and the five clearest steady starts
  gates      the scan on Example 1 of the note on [1e7, 1e8) and on U(3,13) (needs $ULAM_WORK/census/control8.json and
             $ULAM_WORK/census/ctl8/u3_13.bits, which this package does not make)
  five       the fine scan on the five, the class at f*
usage: python3 census.py MODE  (the bitsets: $ULAM_WORK/bits/u<a>_<b>.bits, with $ULAM_WORK/stability.json)
"""
import os, sys, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get('ULAM_WORK') or os.path.join(HERE, '..', 'work')
BITS = os.path.join(WORK, 'bits'); OUT = os.path.join(WORK, 'census'); sys.path.insert(0, HERE)
import window, flib
TWO64 = 1 << 64; Q = np.uint64(1 << 62); HALF = np.uint64(1 << 63)
M31 = (1 << 31) - 1; CQ = int(round(0.7548776662466927 * M31))
KMAX = 200; HMIN, LAT, NGRID = 0.15, 12, 201
LAT12 = [(k1, k2) for k1 in range(0, LAT + 1) for k2 in range(-LAT, LAT + 1) if (k1 > 0 or k2 > 0)]
assert len(LAT12) == 312


def log(*x): print(*x, flush=True)
def fix(f): return np.uint64(int(round((float(f) % 1.0) * TWO64)) % TWO64)
def wcount(tu, f): return int(np.count_nonzero(fix(f) * tu + Q < HALF))
def wmask(tu, f): return fix(f) * tu + Q < HALF
def wfloat(t, f): return int(np.count_nonzero(np.cos(2 * np.pi * np.mod(f * t.astype(np.float64), 1.0)) >= 0.0))
def fold(x): x = np.mod(x, 1.0); return np.minimum(x, 1.0 - x)


def load(path, n):
    b = np.fromfile(path, dtype=np.uint8, count=(n + 7) // 8)
    m = np.unpackbits(b, bitorder='little')[:n].astype(bool); assert len(m) == n; return m


def best_phase_count(t, f):
    ph = np.mod(f * t.astype(np.float64), 1.0)
    h = np.bincount(np.minimum((ph * 3600).astype(np.int64), 3599), minlength=3600)
    c = np.concatenate([h, h[:1800]]).cumsum(); win = c[1799:1799 + 3600] - np.concatenate([[0], c[:3599]])
    return int(len(t) - win.max())                                # members outside the fullest half-circle


def members(m, lo, hi): return np.flatnonzero(m[lo:hi]).astype(np.int64) + lo


def halves_of(t, lo, hi):
    mid = (lo + hi) // 2
    return [(lo, mid, t[t < mid]), (mid, hi, t[t >= mid])]


def classify(H, key='w'):
    """H: list of six dicts with lo, hi, K and the count under `key`; the class rule."""
    w = np.array([h[key] for h in H], float); K = np.array([h['K'] for h in H], float)
    x = np.array([math.log10(math.sqrt(h['lo'] * h['hi'])) for h in H]); y = np.log((w + 0.5) / K)
    s8 = (w[-2] + w[-1]) / (K[-2] + K[-1])
    A_ = np.vstack([x, np.ones_like(x)]).T; coef = np.linalg.lstsq(A_, y, rcond=None)[0]; r = y - A_ @ coef
    se = math.sqrt((r @ r) / (len(x) - 2) / ((x - x.mean()) ** 2).sum()); lam = float(coef[0])
    hi_, lo_ = math.exp(lam + 2 * se), math.exp(lam - 2 * se)
    if s8 > 0.05: c = 'NOT ONE-SIDED'
    elif w[-2] == 0 and w[-1] == 0: c = 'ZERO'
    elif hi_ < 0.80: c = 'FALLING'
    elif lo_ > 0.90: c = 'STEADY'
    else: c = 'SLOW'
    binse = [math.sqrt(max(wi, 1) * (1 - wi / Ki)) / Ki for wi, Ki in zip(w, K)]
    return dict(cls=c, s8=float(s8), lam=lam, se=se, rho=math.exp(lam), rho_hi=hi_, rho_lo=lo_, shares=(w / K).tolist(), binom_se=binse)


def measure_decades(m, decs, lines_per_dec, locate_last=False, ba_bb_last=None):
    """lines_per_dec: list of tuples of candidate lines per decade; the better = the smaller exact count over the decade."""
    out = []
    for (lo, hi), lines in zip(decs, lines_per_dec):
        t = members(m, lo, hi); tu = t.astype(np.uint64)
        cnt = [wcount(tu, f) for f in lines]; j = int(np.argmin(cnt)); f = lines[j]
        d = dict(lo=lo, hi=hi, K=int(len(t)), lines=[float(x) for x in lines], counts=cnt, better=j, f=float(f), w=cnt[j],
                 w_float=wfloat(t, f), b=best_phase_count(t, f), halves=[])
        for a_, b_, th in halves_of(t, lo, hi):
            d['halves'].append(dict(lo=a_, hi=b_, K=int(len(th)), w=wcount(th.astype(np.uint64), f), b=best_phase_count(th, f)))
        if locate_last and (lo, hi) == decs[-1]:
            tf = t.astype(np.float64); ph = np.mod(f * tf, 1.0); wr = wmask(tu, f)
            dist = np.minimum(ph, 1 - ph); over = 0.25 - dist[wr]
            loc = dict(n_wrong=int(wr.sum()), overshoot_q50=float(np.quantile(over, 0.5)) if wr.any() else None,
                       overshoot_q99=float(np.quantile(over, 0.99)) if wr.any() else None,
                       all_q005=float(np.quantile(ph, 0.005)), all_q995=float(np.quantile(ph, 0.995)))
            if ba_bb_last is not None:
                p1, p2 = np.mod(ba_bb_last[0] * tf, 1.0), np.mod(ba_bb_last[1] * tf, 1.0)
                i1 = np.minimum((p1 * 120).astype(np.int64), 119); i2 = np.minimum((p2 * 120).astype(np.int64), 119)
                Hh = np.bincount(i1 * 120 + i2, minlength=14400); core = Hh >= len(t) / float(14400)
                incore = core[i1 * 120 + i2]
                loc.update(core_mass=float(incore.mean()), core_area=float(core.mean()),
                           wrong_in_core=float(incore[wr].mean()) if wr.any() else None)
            d['locate'] = loc
        out.append(d)
    return out


def six(D, key='w'):
    return [dict(lo=h['lo'], hi=h['hi'], K=h['K'], w=h[key]) for d in D for h in d['halves']]


# ------------------------------------------------------------------ the 48
def measure48():
    res = {}
    for R in ['']:
        run = BITS; st = json.load(open(os.path.join(WORK, 'stability.json')))
        for key, r in st.items():
            a, b = r['a'], r['b']; m = load(os.path.join(run, f'u{a}_{b}.bits'), r['N'])
            decs = [(d['lo'], d['hi']) for d in r['decades']]; lines = [(d['beta_a'], d['beta_b']) for d in r['decades']]
            D = measure_decades(m, decs, lines, locate_last=True, ba_bb_last=lines[-1])
            res[key] = dict(a=a, b=b, root=R, N=r['N'], decades=D)
            log(f"U({a},{b}) " + ' | '.join(f"[{d['lo']:.0e}) better {'ab'[d['better']]} w {d['w']} (float {d['w_float']}) of {d['K']}" for d in D))
    json.dump(res, open(os.path.join(OUT, 'measure48.json'), 'w'), indent=0)
    bad = [(k, d['lo']) for k, v in res.items() for d in v['decades'] if d['w'] != d['w_float']]
    log(f"exact vs the float reading at the better line: {sum(len(v['decades']) for v in res.values()) - len(bad)} equal, {len(bad)} differ {bad}")


def classes_of(meas):
    return {k: dict(a=v['a'], b=v['b'], pf=classify(six(v['decades'], 'w')), bp=classify(six(v['decades'], 'b')), K8=v['decades'][-1]['K'])
            for k, v in meas.items()}


def reds():
    meas = json.load(open(os.path.join(OUT, 'measure48.json'))); C = classes_of(meas)   # held: not printed here
    st = sorted([k for k, c in C.items() if c['pf']['cls'] == 'STEADY'], key=lambda k: (-C[k]['pf']['s8'], -C[k]['K8']))
    if not st: log('NO STEADY start: no base for the REDs'); sys.exit(2)
    base = st[0]; v = meas[base]; a, b = v['a'], v['b']
    m = load(os.path.join(BITS, f'u{a}_{b}.bits'), v['N'])
    res = dict(base=f'U({a},{b})')
    for lab, pfun, must in (('RED-1 halving', lambda n: np.power(2.0, -(np.log10(n) - 5)), 'FALLING'),
                            ('RED-2 one over the log', lambda n: math.log(1e5) / np.log(n), 'not STEADY')):
        H = []
        for d in v['decades']:
            t = members(m, d['lo'], d['hi']); tu = t.astype(np.uint64); wr = wmask(tu, d['f'])
            hq = ((t * t) % M31) * CQ % M31 / M31
            keep = (~wr) | (hq < pfun(t.astype(np.float64))); tk = t[keep]
            for a_, b_, th in halves_of(tk, d['lo'], d['hi']):
                H.append(dict(lo=a_, hi=b_, K=int(len(th)), w=wcount(th.astype(np.uint64), d['f'])))
        c = classify(H)
        ok = (c['cls'] == 'FALLING') if must == 'FALLING' else (c['cls'] != 'STEADY')
        res[lab] = dict(c, must=must, PASS=ok, halves=H)
        log(f"{lab} on U({a},{b}): shares " + ' '.join(f"{s:.5f}" for s in c['shares']) + f" rho {c['rho']:.3f} [{c['rho_lo']:.3f}, {c['rho_hi']:.3f}] -> {c['cls']} (must: {must}) {'PASS' if ok else 'FAIL'}")
    json.dump(res, open(os.path.join(OUT, 'reds.json'), 'w'), indent=0)
    if not (res['RED-1 halving']['PASS'] and res['RED-2 one over the log']['PASS']):
        log('REDS FAIL -> stop and ask'); sys.exit(1)
    log('REDS PASS')


def classes():
    meas = json.load(open(os.path.join(OUT, 'measure48.json'))); C = classes_of(meas)
    for k in sorted(C, key=lambda k: tuple(int(x) for x in k.split('_'))):
        c, D = C[k], meas[k]['decades']; loc = D[-1]['locate']
        log(f"U({c['a']},{c['b']}) phase-free {c['pf']['cls']:13s} s8 {c['pf']['s8']:.5f} rho {c['pf']['rho']:.3f} [{c['pf']['rho_lo']:.3f}, {c['pf']['rho_hi']:.3f}] "
            f"| best phase {c['bp']['cls']:13s} s8 {c['bp']['s8']:.5f} | halves " + ' '.join(f"{s:.5f}" for s in c['pf']['shares'])
            + f" | D8 wrong {loc['n_wrong']}, overshoot q50 {loc['overshoot_q50']}, q99 {loc['overshoot_q99']}, in core {loc.get('wrong_in_core')} (core mass {loc['core_mass']:.3f})")
    from collections import Counter
    log('phase-free classes:', dict(Counter(c['pf']['cls'] for c in C.values())), '| best phase:', dict(Counter(c['bp']['cls'] for c in C.values())))
    flag = [k for k, c in C.items() if c['pf']['cls'] == 'STEADY' and c['bp']['cls'] in ('ZERO', 'FALLING')]
    log('BEST PHASE CLEARS WHERE PHASE-FREE IS STEADY:', flag if flag else 'none')
    st = sorted([k for k, c in C.items() if c['pf']['cls'] == 'STEADY'], key=lambda k: (-C[k]['pf']['s8'], -C[k]['K8']))
    five = st[:5]; log('THE FIVE CLEAREST STEADY:', ', '.join(f"U({C[k]['a']},{C[k]['b']})" for k in five))
    json.dump(dict(classes=C, five=five, best_phase_flag=flag), open(os.path.join(OUT, 'classes.json'), 'w'), indent=0)


# ------------------------------------------------------------------ the fine scan
def scan(t, lo, hi, ba=None, bb=None, tag=''):
    W = hi - lo; tu = t.astype(np.uint64); T0 = time.process_time()
    f, F, L, w = flib.spectrum(t, lo, hi); del w
    F1 = F[1:-1]; idx = np.flatnonzero((F1 >= HMIN) & (F1 >= F[:-2]) & (F1 > F[2:])) + 1
    idx = idx[np.argsort(-F[idx])]; npk = len(idx); take = idx[:KMAX]
    heights = F[take].tolist(); f0s = f[take].tolist(); del f, F, F1
    peaks = [window.zoom(t, x, W, rounds=6) for x in f0s]
    if ba is None: ba, bb = peaks[0], peaks[1] if len(peaks) > 1 else peaks[0]
    lat = [(k1, k2, k1 * ba + k2 * bb) for k1, k2 in LAT12]
    cands = [('peak', i, p) for i, p in enumerate(peaks)] + [('lattice', (k1, k2), fr) for k1, k2, fr in lat]
    best = None; rows = []; seen = {}
    for src, lab, f0 in cands:
        key = round(float(fold(f0)), 13)
        if key in seen: rows.append(dict(src=src, lab=lab, f0=float(f0), dup=seen[key])); continue
        grid = f0 + np.linspace(-2.0 / W, 2.0 / W, NGRID); ws = np.array([wcount(tu, g) for g in grid]); j = int(np.argmin(ws))
        row = dict(src=src, lab=lab, f0=float(f0), w_center=int(ws[NGRID // 2]), w_min=int(ws[j]), f_min=float(grid[j])); rows.append(row)
        seen[key] = len(rows) - 1
        if best is None or ws[j] < best['w_min']: best = dict(row)
    fs = best['f_min']; latd = min(abs(float(fold(fs)) - float(fold(fr))) for k1, k2, fr in lat)
    out = dict(tag=tag, K=int(len(t)), n_peaks_ge=npk, taken=len(take), cap_bound=npk > KMAX, last_height=heights[-1] if heights else None,
               top_peaks=[(float(p), float(h)) for p, h in zip(peaks[:10], heights[:10])], ba=float(ba), bb=float(bb),
               f_star=fs, w_star=best['w_min'], s_star=best['w_min'] / len(t), src_star=best['src'], lab_star=str(best['lab']),
               S_star=window.Sabs(t, fs), b_star=best_phase_count(t, fs) / len(t), lattice_dist=latd, off_lattice=latd > 2.0 / W,
               n_cands=len(cands), cpu=time.process_time() - T0, rows=rows)
    log(f"SCAN {tag}: K {len(t)}; peaks >= {HMIN}: {npk} (taken {len(take)}, cap bound {npk > KMAX}, last height {out['last_height']}); f* {fs:.12f} "
        f"({best['src']} {best['lab']}) w* {best['w_min']} s* {out['s_star']:.6f} |S| {out['S_star']:.3f} best-phase {out['b_star']:.6f}; "
        f"lattice distance {latd:.2e} (off lattice: {out['off_lattice']}); cpu {out['cpu']:.0f} s")
    return out


def example1(lo, hi):
    """Example 1 of the note (the set built from the fractional parts of sqrt q): the members in [lo, hi); coordinates frac(n sqrt q), q = 2, 3, 5, 7, in
    exact uint64 fixed point; a coordinate within 1e-9 of a tenth's edge is re-decided by an integer digit rule."""
    S = []
    for q in (2, 3, 5, 7):
        r = math.isqrt(q << 128); S.append(np.uint64(r - (math.isqrt(q) << 64)))
    E = [int(round(x * TWO64)) for x in (0.1, 0.4, 0.6, 0.9)]; MARG = int(1e-9 * TWO64)
    out = []; nre = 0
    for c0 in range(lo, hi, 10 ** 7):
        n = np.arange(c0, min(c0 + 10 ** 7, hi), dtype=np.uint64)
        cls = []
        for qi, q in enumerate((2, 3, 5, 7)):
            ph = S[qi] * n
            half = (ph > np.uint64(E[1])) & (ph < np.uint64(E[2])); zero = (ph < np.uint64(E[0])) | (ph > np.uint64(E[3]))
            near = np.zeros(len(n), bool)
            for e in E: near |= (ph > np.uint64(max(e - MARG, 0))) & (ph < np.uint64(e + MARG))
            for i in np.flatnonzero(near):
                nn = int(n[i]); dg = math.isqrt(q * (10 * nn) ** 2) - 10 * math.isqrt(q * nn * nn)
                half[i] = dg in (4, 5); zero[i] = dg in (9, 0); nre += 1
            cls.append((half, zero))
        h = np.array([c[0] for c in cls]); z = np.array([c[1] for c in cls])
        one_half = (h.sum(0) == 1) & ((h | z).all(0)); four_half = h.all(0)
        out.append(n[one_half | four_half].astype(np.int64))
    t = np.concatenate(out)
    log(f"Example 1 on [{lo:.0e}, {hi:.0e}): {len(t)} members, density {len(t) / (hi - lo):.6f} (1/125 = 0.008); {nre} coordinates re-decided by integer roots")
    return t


def gates():
    res = {}
    t = example1(10 ** 7, 10 ** 8)
    s = scan(t, 10 ** 7, 10 ** 8, tag='G-EX1 Example 1'); s['density'] = len(t) / 9e7
    s['PASS'] = s['s_star'] >= 0.0025; res['G-EX1'] = s
    log(f"G-EX1: least phase-free share over the reach {s['s_star']:.6f} (bound 1/320 = 0.003125, bar 0.0025) -> {'PASS' if s['PASS'] else 'FAIL'}")
    c8 = json.load(open(os.path.join(OUT, 'control8.json')))['3_13']; f8 = c8['decades'][3]['f']
    m = load(os.path.join(OUT, 'ctl8', 'u3_13.bits'), 10 ** 8); t = members(m, 10 ** 7, 10 ** 8)
    s = scan(t, 10 ** 7, 10 ** 8, ba=f8, bb=f8, tag='G-LINE U(3,13)')
    near0 = [r for r in s['rows'] if 'w_min' in r and abs(float(fold(r['f_min'])) - float(fold(f8))) <= 2.0 / 9e7 and r['w_min'] == 0]
    s['PASS'] = s['w_star'] == 0 and len(near0) > 0; res['G-LINE'] = s
    log(f"G-LINE: w* {s['w_star']} at {s['f_star']:.12f}; candidates with 0 wrong-side members within 2/W of the carried line {f8:.12f}: {len(near0)} -> {'PASS' if s['PASS'] else 'FAIL'}")
    for k in res: res[k]['rows'] = res[k]['rows'][:60]
    json.dump(res, open(os.path.join(OUT, 'gates.json'), 'w'), indent=0)
    if not (res['G-EX1']['PASS'] and res['G-LINE']['PASS']): log('GATES FAIL -> the scan does not read the 48'); sys.exit(1)
    log('GATES PASS')


def five():
    meas = json.load(open(os.path.join(OUT, 'measure48.json'))); CL = json.load(open(os.path.join(OUT, 'classes.json')))
    res = {}; tally = {'SURVIVES': 0, 'CLEARED': 0, 'SLOW': 0}
    for k in CL['five']:
        v = meas[k]; a, b = v['a'], v['b']; m = load(os.path.join(BITS, f'u{a}_{b}.bits'), v['N'])
        d8 = v['decades'][-1]; ba, bb = d8['lines']; t = members(m, 10 ** 7, 10 ** 8)
        s = scan(t, 10 ** 7, 10 ** 8, ba=ba, bb=bb, tag=f'U({a},{b})')
        H = []
        for d in v['decades']:
            td = members(m, d['lo'], d['hi'])
            for a_, b_, th in halves_of(td, d['lo'], d['hi']): H.append(dict(lo=a_, hi=b_, K=int(len(th)), w=wcount(th.astype(np.uint64), s['f_star'])))
        c = classify(H); verdict = 'SURVIVES' if c['cls'] == 'STEADY' else ('CLEARED' if c['cls'] in ('ZERO', 'FALLING') else 'SLOW')
        tally[verdict] += 1; s['class_at_fstar'] = c; s['verdict'] = verdict; s['rows'] = s['rows'][:60]; res[k] = s
        log(f"U({a},{b}) at f*: shares " + ' '.join(f"{x:.5f}" for x in c['shares']) + f" rho {c['rho']:.3f} [{c['rho_lo']:.3f}, {c['rho_hi']:.3f}] -> {c['cls']} => {verdict}")
        json.dump(dict(scans=res, tally=tally), open(os.path.join(OUT, 'five.json'), 'w'), indent=0)
        if verdict == 'CLEARED' and s['off_lattice']:
            log(f"STOP: a CLEARED f* OFF THE LATTICE on U({a},{b}) — the scan stops here")
            open(os.path.join(OUT, 'STOP.txt'), 'w').write(f"U({a},{b}) f* {s['f_star']!r} cleared off the lattice (distance {s['lattice_dist']:.3e})\n"); sys.exit(3)
    letter = 'NATURAL FAMILY AGAINST ONE FREQUENCY' if tally['SURVIVES'] >= 4 else ('ARTEFACT' if tally['CLEARED'] >= 4 else 'MIXED')
    log(f"THE FIVE: {tally} -> LETTER: {letter}")
    json.dump(dict(scans=res, tally=tally, letter=letter), open(os.path.join(OUT, 'five.json'), 'w'), indent=0)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    dict(measure48=measure48, reds=reds, classes=classes, gates=gates, five=five)[sys.argv[1]]()
