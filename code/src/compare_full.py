#!/usr/bin/env python3
"""compare_full.py -- compares the outputs of the full run (n < 1e8) of family_fits.py with the stored reference tables in data/:
the pair alpha, beta of fit (2) (twelve decimals, data/pairs_fit2.tsv), the class of each start under the four readings and the
number of members and of members on the wrong side of both lines (data/ref_classes_both.tsv).
usage: python3 compare_full.py     (every start with a file $ULAM_WORK/family_fits/per/<a>_<b>.json is compared)
Exit 0 iff all compared starts agree; nothing compared exits 5."""
import os, sys, json, glob
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, '..', 'data')
WORK = os.environ.get('ULAM_WORK') or os.path.join(HERE, '..', 'work')
def tab(n): return {l.split('\t')[0]: l.rstrip('\n').split('\t')[1:] for l in list(open(os.path.join(DATA, n)))[1:]}
pairs, cls = tab('pairs_fit2.tsv'), tab('ref_classes_both.tsv')
n = 0; bad = []; tot = 0; tot_ref = 0; Ksum = 0
for p in sorted(glob.glob(os.path.join(WORK, 'family_fits', 'per', '*.json'))):
    d = json.load(open(p)); k = f"U({d['a']},{d['b']})"; n += 1
    got = [f"{d['fix']['alpha']:.12f}", f"{d['fix']['beta']:.12f}"]
    got2 = [d['c0']['cls'], d['c1a']['cls'], d['c1b']['cls'], d['c2']['cls'], str(d['both']['K']), str(d['both']['total_exact'])]
    ok = got == pairs[k] and got2 == cls[k][:6]
    print(k, 'agrees' if ok else f'DIFFERS: {got} {got2} vs {pairs[k]} {cls[k][:6]}')
    if not ok: bad.append(k)
    tot += d['both']['total_exact']; Ksum += d['both']['K']
print(f'{n - len(bad)} of {n} starts agree with the stored reference; members on the wrong side of both lines, summed: {tot}; members summed: {Ksum}')
if n == 0: print('GATE VOID: nothing compared'); sys.exit(5)
sys.exit(1 if bad else 0)
