# Changes made to the programs

The programs were copied from the author's working directory. Their algorithms were not rewritten. This file lists every change.
The changes fall into five classes; the table gives, for each program, which classes apply and the number of lines removed / added
(counted by `diff`, a line that is edited counts once on each side).

1. **Paths.** Absolute and repository-relative paths were replaced by one data directory, `$ULAM_WORK` (default `../work` beside `src/`),
   with the layout `bits/u<a>_<b>.bits` (the sequences), `ana/` (output of `analyse.py`), `windows.json`, `stability.json`,
   `census/`, `family_fits/per/<a>_<b>.json`, `figs/`; the small reference tables are read from `data/`.
2. **Names.** Files received neutral names (table below); module imports were changed to match. No identifier of an algorithm was changed.
3. **Comments and docstrings.** Comments and docstrings that named working sessions, people, roles, internal row numbers or internal
   file names were removed or replaced by a plain description of what the program does. Every docstring that was replaced still states
   the program's inputs, outputs and usage.
4. **Constants that were loaded from a file.** `census.py` loaded three constants from a file outside the repository
   (`KMAX = 200`, the last index 119 of the torus grid and its cell count 14400, used by the scan and by the location of the wrong-side members);
   they are written inline. The fence reports them (see the report), they are not disguised.
5. **Inputs.** Where a program read a stored output of another working program (a list of starts, stored per-start files, a text of the note),
   it now reads one of the small tables in `data/` or recomputes from the sequences (details below).

| original (not shipped) | file in `src/` | classes | lines removed / added |
|---|---|---|---|
| exact generator by block convolution | `ulam_fft_gen.py` | 3 | 7 / 6 |
| vectorised generator from the definition | `ulam_vec_gen.py` | none (byte-identical) | 0 / 0 |
| bitset generator in C | `ulam_bitset_gen.c` | 2, 3 | 4 / 4 |
| bit-for-bit comparison of two bitsets | `compare_bits.py` | 2, 3 | 3 / 3 |
| line-analysis helpers | `flib.py` | 3 | 9 / 8 |
| noise check of the line threshold | `noise.py` | 2, 3 | 5 / 5 |
| per-start line analysis | `analyse.py` | 1, 3 | 11 / 12 |
| window / support analysis | `window.py` | 1, 3, 5 | 21 / 17 |
| per-decade fit of the two lines | `stability.py` | 1, 3, 5 | 16 / 15 |
| census (wrong-side share, class of a start) | `census.py` | 1, 2, 3, 4 | 96 / 32 |
| fits (2), (3) and the counts on the wrong side of both lines | `family_fits.py` | 1, 2, 3, 5 | 49 / 38 |
| Table 1 | `table_precise.py` | 1, 3 | 15 / 17 |
| line lattice, `|k| <= 13` | `w2_generation.py` | 1, 3 | 15 / 13 |
| sensitivity of the share to the frequency | `steepness.py` | 1, 3, 5 | 19 / 15 |
| Figure 1 | `fig_phase.py` | 1, 3 | 7 / 5 |
| Figure 2 | `fig_torus.py` | 1, 3 | 5 / 5 |
| the four exceptions from the printed pairs | `four_from_printed.py` | 1, 3, 5 | 20 / 17 |
| the near-mirror arm | `mirror_arm.py` | 1, 3, 5 | 26 / 25 |
| counts printed in Section 4, asserted | `check_family_counts.py` | 1, 3 | 8 / 8 |

## Changes that are more than a path or a comment

* `window.py`: the list of starts was read from a file of starts; it is now the list of the 48 (`a`, `b` odd, coprime, `9 <= a < b <= 30`), written in the code.
  The list of two further starts that were not among the 48 was removed. The file `windows.json` was written only when the program ran on its default list;
  it is now written (merged with an existing file) after every run, so that `stability.py` can be run on a subset. The tables written to a folder of the working
  directory (`out/*.tsv`) were not part of this program's code (its docstring named them) and are not written.
* `stability.py`: the list of starts is the same list of 48. A list of six starts named `MATURING`, unused in the code, was removed.
* `census.py`: the modes `measure48`, `reds`, `classes`, `gates`, `five` are kept. The mode `ext` (an analysis of other seed sets, not used in Section 4) and its
  helpers (`carried`, `gen`, `ext_one`) were removed. In `measure48`, `reds` and `five` the stored roots of the working directory were replaced by the single
  directory `$ULAM_WORK/bits` and the file `$ULAM_WORK/stability.json`. The mode `gates` needs two inputs this package does not make (a run of `U(3,13)`
  to 1e8 and its carried line, `census/control8.json`, `census/ctl8/u3_13.bits`); see the report.
* `family_fits.py`: the stored roots were replaced as in `census.py`; the comparison of the census with a stored result page was removed (the comparison with
  `census/classes.json` remains, if that file exists); the assertion that exactly 48 starts are present was relaxed to at least one (so that one start can be checked
  at the full range; `run_full.sh` runs all 48); the table-writing mode `report` was not copied; the six reference values of the six starts of an earlier outside check
  (`REF_M`) were removed, and the name of that group of six starts is now `SIX`, the starts of the zoom's canary. The step that fits a second pair on
  [1e6, 1e7) and counts every member below 1e7 is kept (its output key is `ext`).
* `table_precise.py`: the stored comparison table is `data/table_precise.json` (read with `--nowrite`); without `--nowrite` the table is written to `$ULAM_WORK`.
  `fig_torus.py` reads the same table.
* `w2_generation.py`: the comparison with the stored line counts is made against `$ULAM_WORK/ana/` (the output of `analyse.py`) and the bitsets are those of `$ULAM_WORK/bits`.
* `steepness.py`: the better line of the per-decade fit was read from a stored per-start file; it is now read from `stability.json` (decade `[1e6,1e7)`), the same numbers.
* `four_from_printed.py`: the twelve-decimal pairs were read from the text of the note; they are read from `data/pairs_fit2.tsv`, written from the stored fits and
  printed to twelve decimals; the number of members read is a parameter `--n` (default 1e8).
* `mirror_arm.py`: the stored per-start counts of the gate are read from `data/ref_classes_both.tsv`; the pairs from `data/pairs_fit2.tsv`.
* `check_family_counts.py`: reads `$ULAM_WORK/family_fits/per/*.json`.

## New files (written for this package, not copied)

`run_reduced.sh`, `run_full.sh` (drivers), `src/section4_derived.py`, `src/common_fundamental.py`, `src/gate_reduced.py`, `src/compare_full.py` (comparisons with the reference tables), `src/table2_band.py`
(three lines of arithmetic on the printed pairs), `README.md`, `CHANGES.md`, and the reference tables in `data/` (below).

## Reference tables in `data/` (derived from the author's stored runs; each is small)

| file | content | used by |
|---|---|---|
| `table_precise.json` | the maximisers and counts behind Table 1 | `table_precise.py --nowrite`, `fig_torus.py` |
| `pairs_fit2.tsv` | Table 2: `alpha`, `beta` of fit (2) to twelve decimals, 48 rows | `four_from_printed.py`, `mirror_arm.py`, `table2_band.py`, `compare_full.py` |
| `ref_classes_both.tsv` | per start: the class under fits (1), (2), (2) with one line, (3); the number of members below 1e8; the members on the wrong side of both lines; of alpha; of beta | `compare_full.py`, `mirror_arm.py` |
| `ref_lines_D6_D7.tsv` | the fitted lines of the three decades, per start | `gate_reduced.py lines` |
| `ref_bits_sha256_n1e7.tsv` | sha256 of the first 1250000 bytes (members below 1e7) of each bitset | `gate_reduced.py bits` |
| `ref_fit_differences_D7.tsv` | per start: the lines of fit (1), (2), (3) on `[10^6,10^7)` | `section4_derived.py` |
| `ref_decades_K_S.tsv` | per start and decade: members, `|S|` of both lines, the fitted lines | `section4_derived.py`, `common_fundamental.py` |
| `ref_noise_output.txt` | printed output of `noise.py` | `section4_derived.py` |
| `ref_w2_kmax.tsv` | per start: members in `[1e6,1e7)`, lines, largest `|k|` needed, lines not generated | `gate_reduced.py w2` |

## Not copied

The checkers that compare the text of the note with these outputs (they read the note's `.tex` file and the author's internal result pages), and the figure checker
that recomputes each number of the figures' captions by a second route and reads the note's text. The figure scripts print the numbers of the captions themselves.
