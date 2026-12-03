#!/usr/bin/env python3
"""mirror_arm.py -- the zero arm of the headline of Section 4 under the near-mirror.
The headline: with one pair alpha, beta fitted per sequence on [1e5, 1e8) (fit (2), data/pairs_fit2.tsv), exactly four members below 1e8 of the
forty-eight U(a,b) have cos >= 0 at both lines.
The near-mirror: eps = alpha + beta - 1/2, with |eps| * ab in [0.097, 0.114].  An exact identity, for every member n:
        cos(2 pi n beta) = (-1)^n cos(2 pi (n alpha - n eps)).
THE ARM: beta* = 1/2 - alpha, the exact mirror.
   keeps: the members, alpha, the parity of every member.  drops: only the offset eps.
   Under it every ODD member has a negative cosine at one line (barring cos = 0) and every EVEN member has the same sign at
   both, so its escape count both* is the even members on the wrong side of alpha.
THE TURN ZONE: members with |n eps| < 1.  Inside it the drift n eps has not completed a turn; beyond it n eps mod 1 runs over the
   circle and the identity forces nothing member by member.
Readings, per sequence and in total (exact uint64 phases):
   K and K in the zone; wa, wb (wrong at alpha, at beta); both (the headline's count); both* (the arm's count);
   one-line members (wrong at exactly one line): in the zone / beyond it;
   every member wrong at both lines: n, parity, n eps in turns, its two phases; the even members and their sides.
GATE: per start, K, the exact counts wa, wb and both equal the stored reference (data/ref_classes_both.tsv), and the
   identity holds to 1e-6 on every member; the total of both is 4.  RED (--red): member 1470 of U(11,13) removed -> its gate
   must fail.
Load: 48 bitsets of 12.5 MB (n < 1e8), about 183 million members, vector arithmetic; about 30 s on one core.
usage: python3 mirror_arm.py [--red] [--out FILE.json]   (bitsets in $ULAM_WORK/bits; full run only)"""
import os, sys, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', 'data')
WORK = os.environ.get('ULAM_WORK') or os.path.join(HERE, '..', 'work')
N = 10 ** 8
TWO64 = 1 << 64; Q = np.uint64(1 << 62); HALF = np.uint64(1 << 63)
RED = '--red' in sys.argv


def fix(f): return np.uint64(int(round((float(f) % 1.0) * TWO64)) % TWO64)
def wrong(tu, f): return fix(f) * tu + Q < HALF                      # cos(2 pi f n) >= 0, exact, as census.wmask
def phase(tu, f):                                                     # signed phase of f n in [-1/2, 1/2)
    p = (fix(f) * tu).astype(np.float64) / float(TWO64)
    return p - np.round(p)


def bits(a, b):
    p = os.path.join(WORK, 'bits', f'u{a}_{b}.bits')
    if not os.path.exists(p) or os.path.getsize(p) < (N + 7) // 8: raise SystemExit(f'NO BITSET for U({a},{b}) to {N}')
    m = np.unpackbits(np.fromfile(p, dtype=np.uint8, count=(N + 7) // 8), bitorder='little')[:N]
    return np.flatnonzero(m).astype(np.int64)


def tab(n): return {l.split('\t')[0]: l.rstrip('\n').split('\t')[1:] for l in list(open(os.path.join(DATA, n)))[1:]}
PAIRS, REF = tab('pairs_fit2.tsv'), tab('ref_classes_both.tsv')


def one(a, b):
    k = f'U({a},{b})'
    al, be = float(PAIRS[k][0]), float(PAIRS[k][1]); eps = al + be - 0.5
    t = bits(a, b)
    if RED: t = t[t != 1470]
    tu = t.astype(np.uint64)
    ga, gb, gs = wrong(tu, al), wrong(tu, be), wrong(tu, 0.5 - al)
    both, bstar = ga & gb, ga & gs
    want = (int(REF[k][4]), int(REF[k][6]), int(REF[k][7]), int(REF[k][5]))
    got = (len(t), int(ga.sum()), int(gb.sum()), int(both.sum()))
    # the identity, on every member (float phases are good to ~1e-8 at n < 1e8)
    xa, xb = phase(tu, al), phase(tu, be)
    drift = t.astype(np.float64) * eps
    par = np.where(t % 2 == 0, 1.0, -1.0)
    idd = float(np.max(np.abs(np.cos(2 * np.pi * xb) - par * np.cos(2 * np.pi * (xa - drift)))))
    zone = np.abs(drift) < 1.0
    onel = ga ^ gb
    ev = t % 2 == 0
    esc = [dict(n=int(n), parity='even' if n % 2 == 0 else 'odd', turns=float(n * eps), phase_a=float(x), phase_b=float(y),
                cos_a=float(np.cos(2 * np.pi * x)), cos_b=float(np.cos(2 * np.pi * y)))
           for n, x, y in zip(t[both], xa[both], xb[both])]
    # (no per-member list of the even members: half of all members)
    return dict(a=a, b=b, alpha=al, beta=be, eps=eps, ab_eps=eps * a * b, zone_end=1.0 / abs(eps), K=len(t),
                K_zone=int(zone.sum()), wa=got[1], wb=got[2], both=got[3], both_star=int(bstar.sum()),
                one_line_zone=int((onel & zone).sum()), one_line_beyond=int((onel & ~zone).sum()),
                even=int(ev.sum()), even_wrong_a=int((ev & ga).sum()), identity_err=idd,
                gate=(got == tuple(want) and idd < 1e-6), want=list(want), got=list(got), escapes=esc)


def main():
    T0 = time.process_time()
    starts = [(a, b) for a in range(9, 31, 2) for b in range(a + 2, 31, 2) if np.gcd(a, b) == 1]
    if len(starts) != 48: raise SystemExit(f'{len(starts)} starts, not 48')
    if RED: starts = [(11, 13)]
    R = []
    for a, b in starts:
        r = one(a, b); R.append(r)
        print(f"U({a},{b}) ab*eps {r['ab_eps']:+.4f} zone n<{r['zone_end']:.0f} K {r['K']} K_zone {r['K_zone']} "
              f"wa {r['wa']} wb {r['wb']} both {r['both']} both* {r['both_star']} one-line zone/beyond "
              f"{r['one_line_zone']}/{r['one_line_beyond']} even {r['even']} (wrong at alpha {r['even_wrong_a']}) "
              f"id {r['identity_err']:.1e} gate {'ok' if r['gate'] else 'DIFF ' + str(r['want']) + ' vs ' + str(r['got'])}",
              flush=True)
        for e in r['escapes']:
            print(f"   ESCAPE n {e['n']} ({e['parity']}) n*eps {e['turns']:+.4f} turns; phases {e['phase_a']:+.4f}, "
                  f"{e['phase_b']:+.4f}; cos {e['cos_a']:+.4f}, {e['cos_b']:+.4f}", flush=True)
    bad = [r for r in R if not r['gate']]
    if RED:
        print('RED:', 'FIRED (the gate failed on the planted removal)' if bad else 'DID NOT FIRE'); sys.exit(0 if bad else 4)
    S = lambda k: sum(r[k] for r in R)
    print(f"TOTAL: K {S('K')}; in the turn zone {S('K_zone')}; both (the headline) {S('both')}; both* (the exact-mirror "
          f"arm) {S('both_star')}; one-line members in the zone {S('one_line_zone')}, beyond it {S('one_line_beyond')}; "
          f"even members {S('even')} (wrong at alpha {S('even_wrong_a')}); ab*eps from {min(r['ab_eps'] for r in R):+.4f} "
          f"to {max(r['ab_eps'] for r in R):+.4f}; largest zone end {max(r['zone_end'] for r in R):.0f}; "
          f"CPU {time.process_time() - T0:.1f} s")
    if '--out' in sys.argv: json.dump(R, open(sys.argv[sys.argv.index('--out') + 1], 'w'), indent=1)
    if bad or S('both') != 4: print('GATE FAILED:', [(r['a'], r['b']) for r in bad]); sys.exit(3)
    print('GATE: 48 / 48 equal the stored counts; identity holds')


main()
