#!/usr/bin/env python3
"""table2_band.py -- arithmetic on the printed pairs of Table 2 (data/pairs_fit2.tsv): the least and the largest of a*b*|alpha + beta - 1/2|
over the forty-eight sequences (the band quoted for the near-mirror), and the number of rows.
usage: python3 table2_band.py"""
import os, math
rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'pairs_fit2.tsv'))][1:]
v = []
for k, x, y in rows:
    a, b = (int(z) for z in k[2:-1].split(','))
    v.append(a * b * abs(float(x) + float(y) - 0.5))
print(f'{len(v)} rows; a*b*|alpha+beta-1/2| from {min(v):.4f} to {max(v):.4f}')
assert len(v) == 48 and 0.0970 <= min(v) and max(v) <= 0.1142
