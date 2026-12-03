#!/usr/bin/env python3
"""check_family_counts.py -- the counts of Section 4, asserted against the per-start outputs of family_fits.py
($ULAM_WORK/family_fits/per/*.json): the classes under the three fits, the members on the wrong side of both lines, the number of
members, the independence expectation, the smallest cosine from 10^5 on, and the no-line arm.  It recomputes nothing heavy;
it checks that every number Section 4 prints is what those outputs give.  Needs all 48 files (the full run).
usage: python3 check_family_counts.py [--red]   (--red plants a wrong count, 15 for 16; it must fail)"""
import os, sys, json, glob
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.environ.get('ULAM_WORK') or os.path.join(HERE, '..', 'work')
PER = sorted(glob.glob(os.path.join(WORK, 'family_fits', 'per', '*.json')))
fails = []
def check(name, ok, detail):
    print(('PASS ' if ok else 'FAIL ') + name + ': ' + detail)
    if not ok: fails.append(name)

D = [json.load(open(p)) for p in PER]
check('48 starts', len(D) == 48, f'{len(D)} per-start files')
def cls(key): return {(d['a'], d['b']): d[key]['cls'] for d in D}
c0, c1a, c1b, c2 = cls('c0'), cls('c1a'), cls('c1b'), cls('c2')
cnt = lambda c, w: sum(1 for v in c.values() if v == w)
RED = '--red' in sys.argv
want = dict(fit1=14, fixed=16, hann=14, common=11, zero=14)
if RED: want['fixed'] = 15
check('steady, fit (1)', cnt(c0, 'STEADY') == want['fit1'], f"{cnt(c0, 'STEADY')} (note: fourteen)")
check('steady, fit (2)', cnt(c1a, 'STEADY') == want['fixed'] and c1a == c1b, f"{cnt(c1a, 'STEADY')} (note: sixteen); one line throughout gives the same classes: {c1a == c1b}")
check('steady, fit (3)', cnt(c2, 'STEADY') == want['hann'], f"{cnt(c2, 'STEADY')} (note: fourteen)")
common = [k for k in c0 if all(c[k] == 'STEADY' for c in (c0, c1a, c1b, c2))]
check('steady under all three fits', len(common) == want['common'], f'{len(common)} (note: eleven)')
z = [k for k in c0 if c0[k] == 'ZERO']
check('zero, the same fourteen under every fit', len(z) == want['zero'] and all(c[k] == 'ZERO' for c in (c1a, c2) for k in z) and all(cnt(c, 'ZERO') == 14 for c in (c1a, c2)), f'{len(z)} (note: fourteen)')
tot = sum(d['both']['total_exact'] for d in D)
check('both lines, members below 1e8', tot == 4, f'{tot} (note: exactly four)')
K = sum(d['both']['K'] for d in D)
check('members below 1e8, in millions', 182.5e6 <= K < 183.5e6, f'{K} (note: about 183 million)')
hi = [r for d in D for r in d['both']['rows'] if r['both_exact'] > 0]
check('the four lie below 4000', all(r['hi'] <= 10 ** 4 for r in hi) and all(d['both']['M_n'] < 4000 for d in D if d['both']['total_exact'] > 0), f"decades of the hits: {sorted(set((r['lo'], r['hi']) for r in hi))}; their n: {sorted(d['both']['M_n'] for d in D if d['both']['total_exact'] > 0)}")
starts4 = sorted((d['a'], d['b']) for d in D if d['both']['total_exact'] > 0)
check('one each in U(11,13), U(11,21), U(11,25), U(13,21)', starts4 == [(11, 13), (11, 21), (11, 25), (13, 21)], str(starts4))
ind4 = sum(r['wa'] * r['wb'] / r['K'] for d in D for r in d['both']['rows'] if r['lo'] >= 10 ** 4 and r['K'] > 0)
check('independence from 1e4 on, about 60 000', 55000 <= ind4 <= 65000, f'{ind4:.0f} (59 925 in the record)')
M15 = max(d['both']['M15'] for d in D)
check('from 1e5 on, a cosine at most -0.36 at one line', M15 <= -0.36, f'largest smaller cosine on [1e5, 1e8): {M15:.4f}')
nl = sum(d['noline']['total'] for d in D); nh = sum(d['noline']['expect_half'] for d in D)
check('no-line arm far from nought', nl > 10 ** 6 and abs(nl - nh) / nh < 0.01, f'{nl} against {nh:.0f}')
print(f'{len(fails)} failures' + (' (RED: the planted count must fail)' if RED else ''))
sys.exit((1 if fails else 0) if not RED else (0 if fails == ['steady, fit (2)'] else 4))
