#!/usr/bin/env python3
"""Exact generator for Ulam sequences U(seeds) with no assumption on the phases of the terms.

Rule: n <= max seed: member iff n is a seed;  n > max seed: member iff r(n) == S (Ulam: S = 1), where
r(n) = #{ {x, y}: x < y members, x + y = n }.

Algorithm: online (relaxed) self-convolution by divide and conquer over power-of-two aligned blocks (CDQ).  R[n] holds the
part of r(n) already known, saturated at S + 1.  A pair {x > y} with x + y = n is counted at the unique node [l, r) of the
recursion whose midpoint separates x (left half) from n (right half):
  l == 0: both summands lie in [0, mid): R[mid:r] += (conv(m[0:mid], m[0:mid]) - diagonal) / 2     (cyclic FFT of size r)
  l  > 0: y = n - x < r - l <= l: R[mid:r] += conv(m[l:mid], m[0:r-l])  (cyclic FFT of size s = r - l; outputs in [s/2, s)
          are free of wrap-around; the FFT of the prefix m[0:s] is computed once per size and cached).
Pairs whose larger summand x lies in the same leaf as n are added sequentially inside the leaf: for l > 0 the partner
y = n - x < l is already known, so only n with R[n] <= S (candidates) need the intra-leaf count.  Total cost
O(N log^2 N) (FFT) + O(#candidates * leaf members) (leaf).
Exactness: every FFT output is rounded to the nearest integer; the largest distance of an FFT value from an integer is
recorded and asserted < MARGIN (float64; values are integers <= K, the error is ~1e-16 * K * log N).

Output: PREFIX.bits = bit n of little-endian u64 word n/64 = [n member], n < N, (N >> 6) + 1 words,
and PREFIX.json (meta: seeds, N, K, max rounding error, timings).
usage: python3 ulam_fft_gen.py N PREFIX seed1 seed2 ... [--S 1] [--leaf 256]
"""
import sys, os, json, time
import numpy as np

MARGIN = 0.05          # assert: every FFT value within this distance of an integer


class Gen:
    def __init__(self, seeds, N, S=1, leaf=256):
        self.seeds = sorted(set(int(s) for s in seeds)); self.maxseed = self.seeds[-1]
        self.N = int(N); self.S = int(S); self.cap = self.S + 1; self.leaf = int(leaf)
        self.P = 1 << max(int(np.ceil(np.log2(max(self.N, 2)))), int(np.log2(self.leaf)))
        self.m = np.zeros(self.P, np.uint8)
        self.R = np.zeros(self.P, np.uint8)
        self.pref = {}              # s -> rfft(m[0:s], s)
        self.maxerr = 0.0; self.nfft = 0; self.ncand = 0; self.t_fft = 0.0; self.t_leaf = 0.0
        self.seedset = set(self.seeds)

    # ------------------------------------------------------------------ leaves
    def leaf0(self, r):
        """first leaf [0, r): direct."""
        m, S = self.m, self.S
        mem = []
        for n in range(1, r):
            if n <= self.maxseed:
                inn = n in self.seedset
            else:
                c = 0
                for x in mem:
                    y = n - x
                    if y <= x: break
                    c += m[y]
                    if c > S: break
                inn = (c == S)
            if inn:
                m[n] = 1; mem.append(n)

    def leafl(self, l, r):
        """leaf [l, r), l > 0: R[n] has every pair whose larger summand is < l; add pairs with larger summand in [l, n)."""
        m, R, S = self.m, self.R, self.S
        cand = np.flatnonzero(R[l:r] <= S) + l
        self.ncand += len(cand)
        lm = []                       # leaf members so far
        mb = m                        # local alias
        for n in cand.tolist():
            if n <= self.maxseed:
                if n in self.seedset: mb[n] = 1; lm.append(n)
                continue
            c = int(R[n])
            for x in lm:
                c += mb[n - x]
                if c > S: break
            if c == S:
                mb[n] = 1; lm.append(n)

    # ------------------------------------------------------------------ FFT contributions
    def _round(self, v):
        rv = np.rint(v)
        e = float(np.max(np.abs(v - rv))) if len(v) else 0.0
        if e > self.maxerr: self.maxerr = e
        assert e < MARGIN, f"FFT rounding error {e} >= {MARGIN}"
        return rv

    def contrib(self, l, mid, r):
        t0 = time.time()
        s = r - l; hi = min(r, self.N)
        if l == 0:
            A = np.fft.rfft(self.m[0:mid].astype(np.float64), s)
            c = np.fft.irfft(A * A, s)[mid:hi]
            c = self._round(c)
            n = np.arange(mid, hi)
            ev = (n & 1) == 0
            c[ev] -= self.m[n[ev] >> 1]
            add = (c / 2)
            assert np.all(add == np.rint(add)), "odd ordered count"
        else:
            Bp = self.pref.get(s)
            if Bp is None:
                Bp = np.fft.rfft(self.m[0:s].astype(np.float64), s); self.pref[s] = Bp
            A = np.fft.rfft(self.m[l:mid].astype(np.float64), s)
            add = self._round(np.fft.irfft(A * Bp, s)[s // 2: s // 2 + (hi - mid)])
        self.nfft += 1
        seg = self.R[mid:hi]
        np.minimum(seg + np.minimum(add, self.cap).astype(np.uint8), self.cap, out=seg)
        self.t_fft += time.time() - t0

    # ------------------------------------------------------------------ recursion
    def solve(self, l, r):
        if l >= self.N: return
        if r - l <= self.leaf:
            t0 = time.time()
            if l == 0: self.leaf0(min(r, self.N))
            else: self.leafl(l, min(r, self.N))
            self.t_leaf += time.time() - t0
            return
        mid = (l + r) // 2
        self.solve(l, mid)
        if mid < self.N:
            self.contrib(l, mid, r)
            self.solve(mid, r)

    def run(self):
        t0 = time.time()
        self.solve(0, self.P)
        self.t_total = time.time() - t0
        return self

    # ------------------------------------------------------------------ output
    def bits(self):
        nw = (self.N >> 6) + 1
        b = np.zeros(nw * 64, np.uint8); b[:self.N] = self.m[:self.N]
        return np.packbits(b, bitorder='little')          # bytes; = little-endian u64 words

    def write(self, prefix):
        self.bits().tofile(prefix + '.bits')
        meta = dict(seeds=self.seeds, N=self.N, S=self.S, K=int(self.m[:self.N].sum()), leaf=self.leaf, P=self.P,
                    max_round_err=self.maxerr, margin=MARGIN, nfft=self.nfft, ncand=self.ncand,
                    t_fft=round(self.t_fft, 2), t_leaf=round(self.t_leaf, 2), t_total=round(self.t_total, 2),
                    generator='ulam_fft_gen.py')
        json.dump(meta, open(prefix + '.json', 'w'), indent=1)
        return meta


def main(argv):
    S, leaf, pos = 1, 256, []
    i = 0
    while i < len(argv):
        if argv[i] == '--S': S = int(argv[i + 1]); i += 2
        elif argv[i] == '--leaf': leaf = int(argv[i + 1]); i += 2
        else: pos.append(argv[i]); i += 1
    N, prefix, seeds = int(float(pos[0])), pos[1], [int(x) for x in pos[2:]]
    g = Gen(seeds, N, S, leaf).run()
    meta = g.write(prefix)
    print(json.dumps(meta), flush=True)


if __name__ == '__main__':
    main(sys.argv[1:])
