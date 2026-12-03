# Code for Section 4 and the figures

This directory holds the programs that produce the numbers of Section 4 of the note (the forty-eight Ulam sequences `U(a, b)` with `a`, `b` odd and coprime,
`9 <= a < b <= 30`, computed below `10^8`; Tables 1 and 2) and Figures 1 and 2. The theorems of the note need no code.
The sequences are not stored: the programs regenerate them. Every program is a copy of the program that produced the printed numbers; `CHANGES.md` lists every change.

Requirements: Python 3 with `numpy` (and `matplotlib` with the `cmr10` font for the figures), a C compiler (`cc`) for the second generator.
Run the commands from this directory. The data directory is `$ULAM_WORK` (default `./work`).

## Layout

```
README.md  CHANGES.md
run_reduced.sh        the whole pipeline below 10^7, with gates and REDs (about 25 minutes on an unloaded four-core machine; much longer on a loaded one)
run_full.sh           the full range, below 10^8 (hours; see "Time")
data/                 small reference tables (CHANGES.md): Table 1's digits, Table 2's pairs, class table, line table, hashes
src/
  ulam_fft_gen.py     the generator of U(a,b): exact, by block convolution (FFT), writes <prefix>.bits and .json
  ulam_vec_gen.py     a second, vectorised generator from the definition (used for n < 10^6: Table 1, Figures)
  ulam_bitset_gen.c   a third route: bitset accumulators in C
  compare_bits.py     bit-for-bit comparison of two bitsets on [0, L)
  flib.py             spectrum, Hann window, line picking, harmonic bookkeeping
  noise.py            the null control of the line threshold (random sets of the same density)
  analyse.py          per start: lines of each decade of length up to 10^7
  window.py           per start: the strongest line, the second line, common fundamental (order <= 12)
  stability.py        per start: the two lines fitted decade by decade, carried from one decade to the next (fit (1))
  census.py           wrong-side share per decade at the better line, the class of a start (zero / steady / falling / undecided); the scan
  family_fits.py      fit (2) (one pair on [10^5, 10^8)), fit (3) (Hann window), their classes, the members on the wrong side of both lines, the zero arm
  table_precise.py    Table 1 (n < 10^6), maximisers to 10^-14 by bisection on the integer Theta = theta 2^64
  w2_generation.py    every line in [10^6, 10^7) is k1 alpha + k2 beta with |k1|, |k2| <= 13
  steepness.py        sensitivity of the share to the frequency (U(27,29), U(21,23), [10^6, 10^7))
  four_from_printed.py  the four members on the wrong side of both lines, from the printed twelve-decimal pairs
  mirror_arm.py       the exact-mirror arm and the turn zone
  fig_phase.py  fig_torus.py   Figures 1 and 2
  check_family_counts.py       the counts printed in Section 4, asserted against family_fits.py's per-start output
  section4_derived.py  four numbers computed inline in the author's claims script (delta W, null ratio, members/threshold, |S|), from data/ tables
  common_fundamental.py  the note's common-fundamental test as printed, on [10^7, 10^8)
  table2_band.py  gate_reduced.py  compare_full.py        small comparison scripts (new)
```

## Quick start

    sh run_reduced.sh 4        # 4 parallel jobs; writes ./work/reduced.log; every step prints PASS or "RED ... fired"

It generates the 48 sequences below `10^7`, compares each bitset with the stored hash (the gate), regenerates one start from changed seeds and shows that the
comparison fails (the RED), runs the second generator on all 48, runs the line analysis and compares the fitted lines of the decades `[10^5, 10^6)` and `[10^6, 10^7)`
with the stored ones, recomputes Table 1 and compares it digit for digit, runs the line lattice, the four exceptions from the printed pairs, the sensitivity line and the two figures,
each with its own RED.

## Map: printed number or object, command, inputs, time

`W` is `$ULAM_WORK`; `<ab>` is one of the 48 starts, e.g. `9_11`. Times are CPU minutes on one core of a laptop, measured on a loaded machine; see "Time".

| Section 4 (Section, text) | produced by | command | inputs | time |
|---|---|---|---|---|
| the forty-eight sequences, terms below `10^8` | `ulam_fft_gen.py` | `python3 src/ulam_fft_gen.py 100000000 $W/bits/u<ab> <a> <b>` | the two seeds | 1.1-1.3 min each, RSS 8.4 GB (full run) |
| "a second, independently written program gives the same terms up to `3*10^7`" | `ulam_bitset_gen.c`, `compare_bits.py` | `cc -O2 -o ug src/ulam_bitset_gen.c; ./ug <a> <b> 30000000 out.bits; python3 src/compare_bits.py out.bits $W/bits/u<ab>.bits 30000001` | the seeds, the first generator's bitset | reduced run: 48 starts to `10^7` about 5 wall-min with 4 jobs min; to `3*10^7`: about 90 CPU-min for the 48 (as measured in the author's run, not re-timed) |
| the line `[0.004, 1/2]`, threshold `max(0.05, 4 sqrt(ln L / K))`, shoulder rule, harmonic rule (order 20, tolerance `3/W`) | `flib.py` (`FMIN`, `THR`, `EXCL`, `TOL`, `KH`) | used by `analyse.py`, `window.py`, `w2_generation.py` | | |
| the threshold is at least three times the highest peak of random sets of the same density on `[10^5, 10^6)` (four densities, three draws) | `noise.py` | `python3 src/noise.py` | none (seeded) | 2 min. It prints, for each of the 12 null runs, the highest peaks and `sqrt(ln L / K)`; the ratio `4 sqrt(ln L / K) / highest` is read from that output (not computed by the program) |
| "every line lies within `3/W` of an integer combination of the two, with coefficients at most 13; 13 is reached on `U(9,23)`, `U(17,25)`, `U(17,29)`" | `w2_generation.py` | `python3 src/w2_generation.py --out $W/w2.json` | bitsets to `10^7`; `ana/` (its gate) | about 1 min per 10 starts; reduced run: gated against `data/ref_w2_kmax.tsv` |
| the two lines per decade, fit (1) | `analyse.py`, `window.py`, `stability.py` | `python3 src/analyse.py <a> <b> 10000000; python3 src/window.py; python3 src/stability.py` | bitsets (`10^8` for the third decade) | about 1 CPU-min per start (reduced); the decade `[10^7,10^8)` adds about 5 or more min |
| the census, fourteen steady / fourteen zero / twenty others (fit (1)) | `census.py` | `python3 src/census.py measure48; python3 src/census.py classes` | bitsets to `10^8`, `stability.json` | about 1 min + seconds (author's run) |
| fit (2): one pair on `[10^5, 10^8)` (Table 2), fit (3): Hann window per decade; sixteen / fourteen steady, eleven under all three, the same fourteen zero | `family_fits.py`, `check_family_counts.py` | `python3 src/family_fits.py run; python3 src/check_family_counts.py` | bitsets to `10^8`, `stability.json` | about 15 CPU-s per start |
| Table 2 (the forty-eight pairs, twelve decimals) | `family_fits.py` (key `fix`) | as above; stored in `data/pairs_fit2.tsv`, compared by `compare_full.py` | | |
| "exactly four of the about 183 million members below `10^8` are on the wrong side of both lines: 1470, 2409, 2849, 3794" | `family_fits.py` (key `both`), `check_family_counts.py` | as above | | |
| "recomputed from the digits printed there, the same four" | `four_from_printed.py` | `python3 src/four_from_printed.py` (full), `--n 1e7` (reduced) | `data/pairs_fit2.tsv`, bitsets | 10 s |
| near mirrors: `|alpha + beta - 1/2|` between `0.0970/(ab)` and `0.1142/(ab)` | `table2_band.py` | `python3 src/table2_band.py` | `data/pairs_fit2.tsv` | seconds |
| with an exact mirror `2 272 011` even members would have none | `mirror_arm.py` | `python3 src/mirror_arm.py` | bitsets to `10^8`, the two data tables | 30 s |
| `sum K p_alpha p_beta` about 60 000; cosine at most `-0.36` from `10^5`; `beta + 0.1234567` arm | `family_fits.py` (keys `both`, `noline`), `check_family_counts.py` | as above | | |
| Table 1 (five rows, `n < 10^6`, bisection to `10^-14`) | `table_precise.py` | `python3 src/table_precise.py --nowrite` (compare) or without (write) | none (regenerates) | about 1 min |
| the kind of each row of Table 1 | `census.py classes` (class of the start); the five rows are the two smallest steady and the smallest of each other kind in the order of `(a, b)` | | | |
| footnote: `|S| = 0.29` at the weak line of `U(9,11)` | `table_precise.py` (it prints `|S|`) | | | |
| sensitivity: `delta W` of the fits (`0.022` to `0.046`); median distance past the edge `0.008`, `0.012` | `steepness.py` prints the medians and the shares; the `delta W` range is the largest `|f_fit(2) - f_fit(1)| W` etc. from `family_fits.py`'s per-start `fix`, `hann` and `stored` entries (not printed by a program: see the report) | `python3 src/steepness.py` | bitsets to `10^7`, `stability.json` | 30 s |
| sensitivity `delta W` range `0.022` to `0.046` (largest differences between the three fits on `[10^6,10^7)`) | `section4_derived.py` (check `A.X2-7`) | `python3 src/section4_derived.py` (`--red`) | `data/ref_fit_differences_D7.tsv` | seconds |
| threshold at least three times the highest random-set peak (3.099) | `section4_derived.py` (`A.U1a`) | same | `data/ref_noise_output.txt` (printed output of `noise.py`) | seconds |
| more than `2*10^4` members and threshold below `0.15` in each decade `u = 5, 6, 7` | `section4_derived.py` (`A.U1b`) | same | `data/ref_decades_K_S.tsv` | seconds |
| two lines each, `|S| > 0.25` at `[10^7,10^8)` | `section4_derived.py` (`S4.lines`) | same | `data/ref_decades_K_S.tsv` (third decade) | seconds |
| "no common fundamental frequency detected through harmonic order 12" between `10^7` and `10^8` | `common_fundamental.py` | `python3 src/common_fundamental.py` (`--red`) | `data/ref_decades_K_S.tsv` (third decade) | seconds |
| Figure 1 (three panels) | `fig_phase.py` | `python3 src/fig_phase.py` | none | 1 min |
| Figure 2 (`U(9,17)`, `10^5`..`10^6`) | `fig_torus.py` | `python3 src/fig_torus.py` | none; `data/table_precise.json` for the check | 1 min |
| the scan (every peak `>= 0.15`, the 312 lattice points, 201 frequencies; `2.2`-`3.2` per cent; dense cells) | `census.py five` (and `reds`, `gates`) | `python3 src/census.py reds; python3 src/census.py five` | bitsets to `10^8`, `census/classes.json` | about 2.3 h and 9.5 GB (author's run, not re-timed) |

Note on the common fundamental: the field `common` that `window.py` writes (and that an older per-start table of the author's carried as its
`common_fundamental` column) is the same test on the decade `[10^6,10^7)` with `W = 9*10^6`: a different computation. `common_fundamental.py` tests the decade the note names,
`[10^7,10^8)` with `W = 9*10^7`, on the fitted third-decade lines.

## What needs the full `10^8` run, and how long it takes

* Everything in the table with "bitsets to `10^8`": generation of the 48 sequences (1.1-1.3 CPU-min each, about 1 CPU-hours for the 48; with four jobs about
  20 minutes), then `stability.py` for the third decade, `census.py measure48`/`classes`, `family_fits.py run` (about 12 CPU-min for the 48), and the counts.
  `sh run_full.sh 4` runs these; set `SECOND=1` to add the second generator to `3*10^7` (about 90 CPU-min) and `SCAN=1` to add the scan (about 2.3 h).
* Memory: the generator at `10^8` needs 8.4 GB (measured on `U(9,11)`, see below); `family_fits.py` needs about 1.7 GB; the scan about 9.5 GB. Nothing exceeds 16 GB.
* The comparison with the stored values at the full range is `python3 src/compare_full.py` (pairs, classes, member counts, both-lines counts for every start that has been run)
  and `python3 src/check_family_counts.py` (the counts printed in Section 4; needs all 48).

## Gates and REDs

| step | gate (known answer) | RED (one input changed; the comparison must fail) |
|---|---|---|
| generation, `n < 10^7` | sha256 of the bitset = `data/ref_bits_sha256_n1e7.tsv` (48) | `U(9,17)` regenerated from the seeds `9, 19` |
| second generator | bit-for-bit equal to the first on `[0, 10^7)` (48) | (the comparison reports the first differing index) |
| lines | the fitted lines of two decades = `data/ref_lines_D6_D7.tsv` | |
| Table 1 | `Theta` and the counts = `data/table_precise.json` | `table_precise.py --red` moves every maximiser by `3e-11`; the local-maximum gate must reject all ten |
| line lattice | lines and unexplained counts = `analyse.py` output, and = `data/ref_w2_kmax.tsv` | `w2_generation.py --red` plants a line at `b1 + 0.1234567`; it must come out not generated |
| four exceptions | exactly 1470, 2409, 2849, 3794 | `four_from_printed.py --red` moves one printed `beta` by `2e-7` |
| sensitivity | median overshoot in `[0.003, 0.03]`, the share rises on both sides | `steepness.py --red` sets the shift to 0 |
| counts of Section 4 | `check_family_counts.py` | `--red` plants a wrong count |
| zoom of `family_fits.py` | equals the stored fits at every decade (`canary`) | rounds `3` instead of `4` must miss |
| the count on the wrong side of both lines | `family_fits.py red`: five planted non-members raise every count by five | |

## Time (measured on the machine that produced this package; the machine was shared and loaded)

Measured on one machine shared with other work (load 50 to 150 on 10 cores during the reduced run, so wall times there are not
representative); CPU times are `user` seconds of `/usr/bin/time`.

| step | measured |
|---|---|
| `ulam_fft_gen.py`, `n < 10^8`, `U(11,13)` | 66.5 s CPU, 95 s wall |
| `ulam_fft_gen.py`, `n < 10^8`, `U(9,11)` (the densest of the 48) | 80.2 s CPU, 143 s wall, maximum resident set 8.4 GB |
| `ulam_fft_gen.py`, `n < 10^7`, `U(27,29)` | 4.3 s |
| `analyse.py`, `n < 10^7`, `U(27,29)` | 25 s |
| `window.py`, one start | 11 s |
| `stability.py`, `n < 10^7`, one start | 9 s |
| `stability.py`, `n < 10^8`, `U(11,13)` | more than 5 CPU-min (the sub-window fits of the slope table up to `10^8`); see the report for the final figure |
| `run_reduced.sh`, steps 1-4 (48 starts, generation, hashes, RED, the second generator at `10^7`, 4 jobs) | about 8 min wall |
| estimate, full run, 4 jobs, unloaded | generation about 20 min wall; lines about 25 min; fits about 5 min; about 1 hour in all, without the optional `SECOND=1` (about 90 CPU-min more) and `SCAN=1` (about 2.3 h) |


## Not re-run here

* `census.py` modes `gates` and `five`: about 2.3 hours and 9.5 GB for `five` (the author's figures); not re-run. `gates` also needs a control that is NOT in this package:
  `U(3,13)` generated to `10^8` (`ulam_fft_gen.py` can make it) with its line carried decade by decade from the strongest line of `[10^6,10^7)` by `window.zoom` (4 rounds), stored as
  `census/control8.json` (key `3_13`, decade entries with the line `f`) and `census/ctl8/u3_13.bits`; the author's chain that made it selects five one-line controls from a run of 99 one-line starts, which is not included.
* The full 48-start `10^8` run (`run_full.sh`): not run as a whole, because it costs about an hour or more on an unloaded machine. One start, `U(11,13)`, was run in full (generation, lines to `10^8`, `family_fits.py run`) and agrees with the stored values.
* `mirror_arm.py`: not run (needs all 48 bitsets to `10^8`; about 30 s once they exist).
* `noise.py`: not run (about 2 minutes); its printed output is stored in `data/ref_noise_output.txt` and `section4_derived.py` reads that.
* `check_family_counts.py`: not run (needs all 48 per-start outputs of `family_fits.py` at `10^8`).
* `census.py measure48`, `classes`, `reds`: not run.
