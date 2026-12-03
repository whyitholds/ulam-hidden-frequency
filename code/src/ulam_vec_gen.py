"""s-additive generator from the definition (Ulam = s = 1, start of two terms).

next term = least integer greater than the last term with EXACTLY s representations
x + y, x < y, x and y earlier terms.  cnt[z] counts those representations among the
terms so far; a term added later is larger than every z it could still change
below it, so cnt[z] for z <= the current term is final.
"""
import numpy as np


def sgen(start, N, s=1):
    start = sorted(start)
    cnt = np.zeros(N + 1, dtype=np.int32)
    buf = np.zeros(max(1024, N // 4), dtype=np.int64)
    n = 0
    for x in start:
        if n:
            ys = x + buf[:n]
            cnt[ys[ys <= N]] += 1
        buf[n] = x; n += 1
    x = start[-1]
    while True:
        lo = x + 1
        if lo > N:
            break
        step = 64; z = -1
        while lo <= N:
            hi = min(N + 1, lo + step)
            hit = np.flatnonzero(cnt[lo:hi] == s)
            if hit.size:
                z = lo + int(hit[0]); break
            lo = hi; step *= 2
        if z < 0:
            break
        k = np.searchsorted(buf[:n], N - z, side='right')
        if k:
            cnt[z + buf[:k]] += 1
        if n == buf.size:
            buf = np.concatenate([buf, np.zeros(buf.size, dtype=np.int64)])
        buf[n] = z; n += 1; x = z
    return buf[:n].copy()


def brute(start, N, s=1):
    """Independent slow generator: counts representations afresh for each candidate."""
    t = sorted(start); S = set(t); z = t[-1]
    while True:
        z += 1
        if z > N:
            return t
        c = 0
        for x in t:
            y = z - x
            if y <= x:
                break
            if y in S:
                c += 1
                if c > s:
                    break
        if c == s:
            t.append(z); S.add(z)
