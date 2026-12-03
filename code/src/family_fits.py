#!/usr/bin/env python3
"""family_fits: the fits and counts of Section 4 on the stored members of the 48 two-seed starts U(a,b)
(a, b odd, coprime, 9 <= a < b <= 30, n < 1e8).  Nothing is regenerated here.  census.py is imported unchanged: its classify,
measure_decades, six, halves_of, members, load, wcount, wmask, wfloat; through it window and flib.
Inputs: $ULAM_WORK/bits/u<a>_<b>.bits (n < 1e8) and $ULAM_WORK/stability.json (per-decade lines, from stability.py).

Steps per start:  1 the pair (alpha, beta) fitted once on the members in [1e5, 1e8) (fit (2)), the class under it;
2 the lines fitted per decade with the Hann window (fit (3)), the class under it; 3 the members on the wrong side of both lines
at the fixed pair, every n < 1e8 (the four exceptions), the independence expectation, and the zero-information arm (beta moved
by 0.1234567); the class under the stored per-decade fits (fit (1)) is read again beside them.

The zoom: the same 41-point grid of half-width 2/W, divided by 8 per round, as window.zoom (unwindowed, |K^-1 sum e(theta n)|) and
flib.refine_line (Hann, |sum w e(theta (n - lo))| / sum w); the 41 grid values of a round are computed by rotation
z_{j+1} = z_j * e(delta n) (two complex exponentials per round instead of 41).  Gated in mode `canary` against the stored
fits (stability.py's zoom(rounds = 4) carried D6 -> D7 -> D8) and against the direct window.zoom / flib.refine_line; RED:
rounds = 3 must miss the stored value.

modes (outputs in $ULAM_WORK/family_fits/):
  canary              the zoom's gate and its RED
  gate                the census (class by the stored per-decade fits) of all 48 -> gate.json, compared with census classes.json
  run [a_b ...]       steps 1, 2, 3 and the second pair, per start, Pool(6) -> per/<a>_<b>.json
  red                 the RED of step 3 on U(9,11): five planted non-members must raise every count by five
"""
import os, sys, json, math, time, re
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import census as R                                               # the census, imported, never modified
window, flib = R.window, R.flib
WORK = R.WORK; BITS = R.BITS; OUT = os.path.join(WORK, 'family_fits'); PER = os.path.join(OUT, 'per')
ROUNDS = 7                       # the 7th round's step is still above float64 noise of |S|
OFF = 0.1234567                  # the no-line arm's shift
EDGE = 1e-6
SIX = ['9_11', '9_17', '9_19', '9_23', '9_25', '9_13']           # the six starts of the zoom's canary
DECS = [(10 ** e, 10 ** (e + 1)) for e in (5, 6, 7)]              # D6, D7, D8
ALLD = [(1, 10)] + [(10 ** e, 10 ** (e + 1)) for e in range(1, 8)]  # D1 ... D8


def log(*x): print(*x, flush=True)


def starts():
    S = {}
    for k, r in json.load(open(os.path.join(WORK, 'stability.json'))).items():
        S[k] = dict(a=r['a'], b=r['b'], N=r['N'], bits=os.path.join(BITS, f"u{r['a']}_{r['b']}.bits"),
                    decs=[(d['lo'], d['hi']) for d in r['decades']], lines=[(d['beta_a'], d['beta_b']) for d in r['decades']])
    assert len(S) >= 1 and all(v['N'] == 10 ** 8 and v['decs'] == DECS for v in S.values())   # 48 in the full run (run_full.sh checks)
    return S


def keysort(k): return tuple(int(x) for x in k.split('_'))


# ------------------------------------------------------------------ the zoom (rotation form)
def fastzoom(t, f0, W, rounds=ROUNDS, w=None, lo=0, _mut=1.0):
    """w None: maximise |K^-1 sum e(theta t)| (window.zoom); w given: maximise |sum w e(theta (t - lo))| / sum w (flib.refine_line).
    Returns (theta, amplitude, argmax index per round, final grid step).  _mut != 1 is the canary's RED only (a wrong rotation step)."""
    tf = (t - lo).astype(np.float64); b, hw = float(f0), 2.0 / W
    norm = float(len(t)) if w is None else float(w.sum()); idx = []; v = None
    for _ in range(rounds):
        g = np.linspace(b - hw, b + hw, 41); d = (g[-1] - g[0]) / 40.0
        z = np.exp(2j * np.pi * np.mod(g[0] * tf, 1.0)); r = np.exp(2j * np.pi * np.mod(_mut * d * tf, 1.0))
        if w is not None: z *= w
        v = np.empty(41)
        for j in range(41):
            v[j] = abs(z.sum()) / norm
            if j < 40: z *= r
        jm = int(np.argmax(v)); idx.append(jm); b = float(g[jm]); step = d; hw /= 8
    return b, float(v[jm]), idx, float(step)


# ------------------------------------------------------------------ the counts
def both_reading(t, fa, fb):
    """per member: cos at both lines (phases frac(f n) in float64); the both-sides count, M, the edge count, the exact uint64 count"""
    tf = t.astype(np.float64)
    pa, pb = np.mod(fa * tf, 1.0), np.mod(fb * tf, 1.0)
    ca, cb = np.cos(2 * np.pi * pa), np.cos(2 * np.pi * pb)
    ga, gb = ca >= 0.0, cb >= 0.0; both = ga & gb
    tu = t.astype(np.uint64); ea, eb = R.wmask(tu, fa), R.wmask(tu, fb)
    da, db = np.abs(np.minimum(pa, 1 - pa) - 0.25), np.abs(np.minimum(pb, 1 - pb) - 0.25)
    edge = (da <= EDGE) | (db <= EDGE)
    mn = np.minimum(ca, cb)
    return dict(ga=ga, gb=gb, both=both, both_exact=ea & eb, ga_exact=ea, gb_exact=eb, edge=edge, mn=mn)


def summarise(t, rd, decs):
    rows = []
    for lo, hi in decs:
        s = (t >= lo) & (t < hi); K = int(s.sum())
        if K == 0: continue
        rows.append(dict(lo=lo, hi=hi, K=K, wa=int(rd['ga'][s].sum()), wb=int(rd['gb'][s].sum()), both=int(rd['both'][s].sum()),
                         both_exact=int(rd['both_exact'][s].sum()), wa_exact=int(rd['ga_exact'][s].sum()), wb_exact=int(rd['gb_exact'][s].sum()),
                         edge=int(rd['edge'][s].sum()), M=float(rd['mn'][s].max())))
    return rows


def Mof(t, rd, lo=0, hi=1 << 62):
    s = (t >= lo) & (t < hi); i = int(np.argmax(np.where(s, rd['mn'], -9.0)))
    return float(rd['mn'][i]), int(t[i])


def indep(rows): return float(sum(r['wa'] * r['wb'] / r['K'] for r in rows))


# ------------------------------------------------------------------ STEP 0
def gate():
    S = starts(); res = {}
    for k in sorted(S, key=keysort):
        v = S[k]; m = R.load(v['bits'], v['N'])
        D = R.measure_decades(m, v['decs'], v['lines'])
        res[k] = dict(pf=R.classify(R.six(D, 'w')), D=[dict(lo=d['lo'], K=d['K'], counts=d['counts'], better=d['better'], w=d['w']) for d in D])
        log(f"U({v['a']},{v['b']}) {res[k]['pf']['cls']}")
    json.dump(res, open(os.path.join(OUT, 'gate.json'), 'w'), indent=0)
    # against the census output of census.py classes (cls, lam, se, s8, shares bit-equal), when it is there
    cj = os.path.join(WORK, 'census', 'classes.json'); bad_json = []
    from collections import Counter
    cnt = Counter(r['pf']['cls'] for r in res.values())
    if os.path.exists(cj):
        C = json.load(open(cj))['classes']
        bad_json = [k for k in res if any(res[k]['pf'][q] != C[k]['pf'][q] for q in ('cls', 'lam', 'se', 's8', 'shares'))]
    log(f"STEP 0: classes {dict(cnt)}; against census/classes.json (cls, lam, se, s8, shares bit-equal): "
        f"{(48 - len(bad_json)) if os.path.exists(cj) else 'file absent'} / 48 {bad_json}")
    ok = cnt['STEADY'] == 14 and cnt['ZERO'] == 14 and 48 - cnt['STEADY'] - cnt['ZERO'] == 20 and not bad_json
    log('STEP 0 GATE ' + ('PASS' if ok else 'FAIL'))
    if not ok: sys.exit(1)


# ------------------------------------------------------------------ the canary of the zoom
def canary():
    S = starts(); rep = []
    for k in SIX:
        v = S[k]; m = R.load(v['bits'], v['N'])
        for i in (1, 2):                                          # D7 from the stored D6 value, D8 from the stored D7 value
            lo, hi = v['decs'][i]; t = R.members(m, lo, hi)
            for li in (0, 1):
                got = fastzoom(t, v['lines'][i - 1][li], hi - lo, rounds=4)[0]; want = v['lines'][i][li]
                red = fastzoom(t, v['lines'][i - 1][li], hi - lo, rounds=4, _mut=0.5)[0]       # RED: the rotation at half the grid step
                r3 = fastzoom(t, v['lines'][i - 1][li], hi - lo, rounds=3)[0]                   # information: one round fewer
                rep.append((k, lo, 'ab'[li], got == want, red == want, got - want, r3 == want))
                log(f"U({v['a']},{v['b']}) [{lo:.0e}) line {'ab'[li]}: fastzoom(rounds 4) - stored = {got - want:+.3e} -> {'EQUAL' if got == want else 'DIFFERS'}; "
                    f"RED (half rotation step): {'EQUAL (RED FAILED)' if red == want else 'differs (RED fires)'}; rounds 3 (information): {'equal' if r3 == want else 'differs'}")
    # direct comparisons on U(9,13) at D7 (cheap): window.zoom and flib.refine_line against the rotation form
    v = S['9_13']; m = R.load(v['bits'], v['N']); lo, hi = v['decs'][1]; t = R.members(m, lo, hi); W = hi - lo
    T0 = time.process_time(); d1 = window.zoom(t, v['lines'][0][0], W, rounds=6); t_dir = time.process_time() - T0
    T0 = time.process_time(); f1 = fastzoom(t, v['lines'][0][0], W, rounds=6)[0]; t_fast = time.process_time() - T0
    w = flib._hann(t, lo, W)
    d2 = flib.refine_line(t, lo, W, v['lines'][0][0], w, rounds=6)[0]; f2 = fastzoom(t, v['lines'][0][0], W, rounds=6, w=w, lo=lo)[0]
    step6 = 2.0 / W / 8 ** 5 / 20
    log(f"direct vs rotation on U(9,13) [1e6,1e7), rounds 6 (final step {step6:.2e}): unwindowed {d1 - f1:+.3e} ({(d1 - f1) / step6:+.1f} steps; "
        f"cpu {t_dir:.1f} s vs {t_fast:.1f} s); Hann {d2 - f2:+.3e} ({(d2 - f2) / step6:+.1f} steps)")
    ok = all(r[3] for r in rep) and not any(r[4] for r in rep)
    json.dump(dict(rows=rep, direct_unwindowed=d1 - f1, direct_hann=d2 - f2, step6=step6), open(os.path.join(OUT, 'canary.json'), 'w'), indent=0)
    log('CANARY ' + ('PASS' if ok else 'FAIL') + f": {sum(r[3] for r in rep)} / {len(rep)} equal to the stored fits; RED fired on {sum(not r[4] for r in rep)} / {len(rep)}")
    if not ok: sys.exit(1)


# ------------------------------------------------------------------ STEPS 1-3 per start
def one(k):
    S = starts(); v = S[k]; a, b = v['a'], v['b']; cpu = {}; T0 = time.process_time()
    m = R.load(v['bits'], v['N']); tall = np.flatnonzero(m).astype(np.int64); assert tall[0] >= 1
    out = dict(a=a, b=b, stored=v['lines'])
    # STEP 1: the fixed pair on [1e5, 1e8)
    t15 = tall[tall >= 10 ** 5]; W = 10 ** 8 - 10 ** 5
    al = fastzoom(t15, v['lines'][2][0], W); be = fastzoom(t15, v['lines'][2][1], W)
    alpha, beta = al[0], be[0]
    out['fix'] = dict(alpha=alpha, beta=beta, S_alpha=al[1], S_beta=be[1], idx_alpha=al[2], idx_beta=be[2], step=al[3],
                      d_from_D8=(alpha - v['lines'][2][0], beta - v['lines'][2][1]))
    tu15 = t15.astype(np.uint64); ca, cb = R.wcount(tu15, alpha), R.wcount(tu15, beta)
    line1b = alpha if ca <= cb else beta
    out['fix'].update(w15=(ca, cb), line1b='a' if ca <= cb else 'b')
    cpu['fit1'] = time.process_time() - T0; T0 = time.process_time()
    D1a = R.measure_decades(m, DECS, [(alpha, beta)] * 3)
    D1b = R.measure_decades(m, DECS, [(line1b,)] * 3)
    out['c1a'] = R.classify(R.six(D1a, 'w')); out['c1b'] = R.classify(R.six(D1b, 'w'))
    out['D1a'] = [dict(lo=d['lo'], K=d['K'], counts=d['counts'], better=d['better'], w=d['w'], w_float=d['w_float']) for d in D1a]
    out['c0'] = R.classify(R.six(R.measure_decades(m, DECS, v['lines']), 'w'))     # the per-decade-fit reading again, for the side-by-side
    cpu['class1'] = time.process_time() - T0; T0 = time.process_time()
    # STEP 2: Hann per decade
    hl = []
    for (lo, hi), (fa0, fb0) in zip(DECS, v['lines']):
        t = R.members(m, lo, hi); Wd = hi - lo; w = flib._hann(t, lo, Wd)
        za = fastzoom(t, fa0, Wd, w=w, lo=lo); zb = fastzoom(t, fb0, Wd, w=w, lo=lo)
        hl.append(dict(lo=lo, alpha=za[0], beta=zb[0], H_alpha=za[1], H_beta=zb[1], idx_alpha=za[2], idx_beta=zb[2], step=za[3],
                       d=(za[0] - fa0, zb[0] - fb0), W=Wd))
    out['hann'] = hl
    D2 = R.measure_decades(m, DECS, [(h['alpha'], h['beta']) for h in hl])
    out['c2'] = R.classify(R.six(D2, 'w'))
    out['D2'] = [dict(lo=d['lo'], K=d['K'], counts=d['counts'], better=d['better'], w=d['w'], w_float=d['w_float']) for d in D2]
    cpu['hann'] = time.process_time() - T0; T0 = time.process_time()
    # STEP 3: both lines at the fixed pair, every member n < 1e8 (seeds included)
    rd = both_reading(tall, alpha, beta); rows = summarise(tall, rd, ALLD)
    M_all, n_all = Mof(tall, rd); M_15, n_15 = Mof(tall, rd, 10 ** 5)
    out['both'] = dict(rows=rows, total=sum(r['both'] for r in rows), total_exact=sum(r['both_exact'] for r in rows),
                       M=M_all, M_n=n_all, M15=M_15, M15_n=n_15, edge=int(rd['edge'].sum()), edge15=int(rd['edge'][tall >= 10 ** 5].sum()),
                       indep=indep(rows), K=len(tall), wa=int(rd['ga'].sum()), wb=int(rd['gb'].sum()))
    # arm (ii): beta + OFF (keeps: the members and alpha)
    rz = both_reading(tall, alpha, beta + OFF); rz_rows = summarise(tall, rz, ALLD)
    out['noline'] = dict(total=sum(r['both'] for r in rz_rows), expect_half=0.5 * int(rz['ga'].sum()), indep=indep(rz_rows),
                         total15=int(rz['both'][tall >= 10 ** 5].sum()), expect_half15=0.5 * int(rz['ga'][tall >= 10 ** 5].sum()))
    # the second reading: the stored per-decade fits, D6 - D8, each decade at its own pair
    sec = []
    for (lo, hi), (fa0, fb0) in zip(DECS, v['lines']):
        t = R.members(m, lo, hi); r2 = both_reading(t, fa0, fb0); rr = summarise(t, r2, [(lo, hi)])[0]
        rr['indep'] = rr['wa'] * rr['wb'] / rr['K']; sec.append(rr)
    out['stored_reading'] = sec
    cpu['both'] = time.process_time() - T0; T0 = time.process_time()
    # a second pair: fitted unwindowed on [1e6, 1e7) from the stored D7 fit; every member n < 1e7
    t67 = tall[(tall >= 10 ** 6) & (tall < 10 ** 7)]; W7 = 9 * 10 ** 6
    ea = fastzoom(t67, v['lines'][1][0], W7); eb = fastzoom(t67, v['lines'][1][1], W7)
    t7 = tall[tall < 10 ** 7]; re_ = both_reading(t7, ea[0], eb[0]); M7, n7 = Mof(t7, re_)
    out['ext'] = dict(alpha=ea[0], beta=eb[0], idx_alpha=ea[2], idx_beta=eb[2], step=ea[3], both=int(re_['both'].sum()),
                      both_exact=int(re_['both_exact'].sum()), M=M7, M_n=n7, edge=int(re_['edge'].sum()), K=len(t7))
    cpu['ext'] = time.process_time() - T0
    out['cpu'] = cpu
    json.dump(out, open(os.path.join(PER, f'{k}.json'), 'w'), indent=0)
    return k, cpu


def run(keys):
    import multiprocessing as mp
    os.makedirs(PER, exist_ok=True); S = starts()
    keys = keys or sorted(S, key=lambda k: -os.path.getsize(S[k]['bits']))
    with mp.Pool(6) as P:
        for k, cpu in P.imap_unordered(one, keys):
            log(f"{k} done: cpu " + ' '.join(f"{a} {b:.1f}" for a, b in cpu.items()) + f" | total {sum(cpu.values()):.1f} s")


# ------------------------------------------------------------------ the RED of step 3
def red():
    S = starts(); k = '9_11'; v = S[k]; P = json.load(open(os.path.join(PER, f'{k}.json')))
    alpha, beta = P['fix']['alpha'], P['fix']['beta']
    m = R.load(v['bits'], v['N'])
    def count(mm):
        t = np.flatnonzero(mm).astype(np.int64); rd = both_reading(t, alpha, beta)
        return int(rd['both'].sum()), int(rd['both_exact'].sum()), summarise(t, rd, ALLD)[-1]['both']
    base = count(m)
    # five non-members, the smallest n >= 1e7 + 1 with both cosines >= 0 (float and exact agree on each)
    cand = np.arange(10 ** 7 + 1, 10 ** 7 + 10 ** 6, dtype=np.int64); cand = cand[~m[cand]]
    rd = both_reading(cand, alpha, beta); ok = rd['both'] & rd['both_exact'] & ~rd['edge']
    plant = cand[ok][:5]; assert len(plant) == 5 and not m[plant].any()
    m2 = m.copy(); m2[plant] = True; planted = count(m2); del m2
    restored = count(m)
    res = dict(start=f'U(9,11)', plant=plant.tolist(), plant_cos=[(float(np.cos(2 * np.pi * ((alpha * n) % 1.0))), float(np.cos(2 * np.pi * ((beta * n) % 1.0)))) for n in plant.tolist()],
               base=base, planted=planted, restored=restored,
               PASS=planted[0] - base[0] == 5 and planted[1] - base[1] == 5 and planted[2] - base[2] == 5 and restored == base)
    log(f"RED on U(9,11): plant {plant.tolist()}; count (float, exact, D8) base {base} -> planted {planted} -> restored {restored}: {'PASS' if res['PASS'] else 'FAIL'}")
    json.dump(res, open(os.path.join(OUT, 'red.json'), 'w'), indent=0)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    mode = sys.argv[1]
    if mode == 'run': run(sys.argv[2:])
    else: dict(canary=canary, gate=gate, red=red)[mode]()
