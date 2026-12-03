#!/usr/bin/env python3
"""Bit-for-bit comparison of two Ulam bitsets on [0, L) (layout: bit n of byte n/8, little-endian bit order; the layout of
ulam_fft_gen.py and ulam_bitset_gen.c).  Both files must hold at least L bits, else FAIL (a check over missing points fails).
usage: python3 -I compare_bits.py FILE_A FILE_B L [label]      exit 0 iff IDENTICAL on [0, L)"""
import sys
import numpy as np


def bits(path, L):
    b = np.fromfile(path, dtype=np.uint8)
    if 8 * len(b) < L:
        print(f'FAIL {path}: holds {8 * len(b)} bits < L = {L}'); sys.exit(2)
    return np.unpackbits(b, bitorder='little')[:L]


A, B, L = sys.argv[1], sys.argv[2], int(float(sys.argv[3]))
lab = sys.argv[4] if len(sys.argv) > 4 else ''
u, v = bits(A, L), bits(B, L)
d = np.flatnonzero(u != v)
ka, kb = int(u.sum()), int(v.sum())
if L <= 0 or ka == 0:
    print(f'{lab} FAIL: empty range or no members'); sys.exit(2)
if d.size == 0:
    print(f'{lab} IDENTICAL on [0, {L}): members {ka} = {kb}'); sys.exit(0)
print(f'{lab} DIFFER on [0, {L}): first index {int(d[0])}, {d.size} bits differ; members {ka} vs {kb}'); sys.exit(1)
