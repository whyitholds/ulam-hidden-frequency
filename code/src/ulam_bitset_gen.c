/* ulam_bitset_gen.c -- an independent Ulam-sequence generator (bitset accumulators), a second route to the same terms.
 * Rule: seeds a < b are members; n > b is a member iff n has exactly one
 * representation n = x + y with x < y both members.
 * Method: two bitset accumulators ONE (>= 1 representation) and TWO (>= 2).
 * When n becomes a member, every earlier member x < n contributes the sum x + n:
 * the member bitset restricted to [0, n) is shifted left by n bits and merged:
 * TWO |= ONE & shifted; ONE |= shifted.  Bit n is set in MEM only after the merge
 * (so x < y strictly).  Output: little-endian uint64 words, bit n of word n/64,
 * ceil((N+1)/64) words, no header (same layout as the .bits files of ulam_fft_gen.py).
 * Usage: ulam_bitset_gen a b N out.bits
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

int main(int argc, char **argv) {
    if (argc != 5) { fprintf(stderr, "usage: ulam_bitset_gen a b N out\n"); return 2; }
    long a = atol(argv[1]), b = atol(argv[2]), N = atol(argv[3]);
    if (!(0 < a && a < b && b < N)) { fprintf(stderr, "bad args\n"); return 2; }
    long W = N / 64 + 2;
    uint64_t *mem = calloc(W, 8), *one = calloc(W, 8), *two = calloc(W, 8);
    if (!mem || !one || !two) { fprintf(stderr, "oom\n"); return 1; }
#define GET(v, i) (((v)[(i) >> 6] >> ((i) & 63)) & 1ULL)
#define SET(v, i) ((v)[(i) >> 6] |= 1ULL << ((i) & 63))
    long K = 0;
    /* add a member n: merge sums x + n for x in MEM (all < n), targets <= N */
    #define ADD(n) do { \
        long nn = (n); \
        long tmax = 2 * nn - 1; if (tmax > N) tmax = N; \
        if (tmax >= nn) { \
            long s = nn >> 6; int r = (int)(nn & 63); \
            for (long w = s; w <= (tmax >> 6); w++) { \
                uint64_t lo = (w - s >= 0) ? mem[w - s] : 0; \
                uint64_t hi = (r && w - s - 1 >= 0) ? mem[w - s - 1] : 0; \
                uint64_t sh = r ? ((lo << r) | (hi >> (64 - r))) : lo; \
                two[w] |= one[w] & sh; one[w] |= sh; \
            } \
        } \
        SET(mem, nn); K++; \
    } while (0)
    ADD(a);
    ADD(b);
    for (long n = b + 1; n <= N; n++) {
        if (GET(one, n) && !GET(two, n)) ADD(n);
    }
    long nw = (N + 1 + 63) / 64;
    /* clear bits > N in the last word */
    if ((N + 1) % 64) mem[nw - 1] &= (1ULL << ((N + 1) % 64)) - 1;
    FILE *f = fopen(argv[4], "wb");
    if (!f) { perror("open"); return 1; }
    if ((long)fwrite(mem, 8, nw, f) != nw) { perror("write"); return 1; }
    fclose(f);
    fprintf(stderr, "U(%ld,%ld) N=%ld K=%ld\n", a, b, N, K);
    return 0;
}
