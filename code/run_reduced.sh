#!/bin/sh
# Reduced run of the whole pipeline: the 48 sequences U(a,b) to n < 1e7 (a, b odd, coprime, 9 <= a < b <= 30), the lines of the
# decades [1e5,1e6) and [1e6,1e7), Table 1 (n < 1e6), the third-column check of Table 2 (the four members below 4000), the
# decade [1e6,1e7) line lattice, the sensitivity line, and Figures 1 and 2.  Each result is compared with the stored reference
# in data/ (the gate) and one input is changed to show the comparison fails (the RED).
# usage: sh run_reduced.sh [JOBS]      (JOBS parallel generator / analysis processes, default 4)   about 25 minutes on 4 cores
# data directory: $ULAM_WORK (default ./work); everything is written there; the log is $ULAM_WORK/reduced.log
set -e
HERE=$(cd "$(dirname "$0")" && pwd); S=$HERE/src; J=${1:-4}
export ULAM_WORK=${ULAM_WORK:-$HERE/work}; W=$ULAM_WORK
mkdir -p "$W/bits" "$W/ana" "$W/red" "$W/gen2"; LOG=$W/reduced.log; : > "$LOG"
say() { echo "$@" | tee -a "$LOG"; }
# must_pass TAG cmd...   : the command must exit 0;  must_exit TAG CODE cmd... : it must exit with CODE (a RED that fires)
must_pass() { tag=$1; shift; rc=0; "$@" > "$W/out_$tag.txt" 2>&1 || rc=$?; tail -n "${TAILN:-3}" "$W/out_$tag.txt" | tee -a "$LOG"; [ $rc -eq 0 ] || { say "FAIL $tag (exit $rc)"; exit 1; }; say "PASS $tag"; }
must_exit() { tag=$1; want=$2; shift 2; rc=0; "$@" > "$W/out_$tag.txt" 2>&1 || rc=$?; tail -n 2 "$W/out_$tag.txt" | tee -a "$LOG"; [ $rc -eq "$want" ] || { say "RED $tag DID NOT FIRE (exit $rc, wanted $want)"; exit 4; }; say "RED $tag fired (exit $rc, as it must)"; }
STARTS=$(python3 -c "
import math
print(' '.join(f'{a}_{b}' for a in range(9, 31, 2) for b in range(a + 2, 31, 2) if math.gcd(a, b) == 1))")
[ "$(echo $STARTS | wc -w)" -eq 48 ] || { say "not 48 starts"; exit 2; }
N=10000000; export S W N
say "== 1. generate the 48 sequences to n < 1e7 (ulam_fft_gen.py)"
echo $STARTS | tr ' ' '\n' | xargs -P "$J" -n 1 sh -c 'ab=$0; a=${ab%_*}; b=${ab#*_}; python3 -B "$S/ulam_fft_gen.py" "$N" "$W/bits/u$ab" $a $b > /dev/null'
say "== 2. GATE: the bitsets equal the stored ones (sha256 of bits 0..1e7-1)"
must_pass gate_bits python3 -B "$S/gate_reduced.py" bits
say "== 3. RED: U(9,17) generated from the seeds 9, 19 instead; the same comparison must FAIL"
python3 -B "$S/ulam_fft_gen.py" $N "$W/red/u9_17" 9 19 > /dev/null
must_exit red_bits 1 python3 -B "$S/gate_reduced.py" bits --bits-dir "$W/red" --only 9_17
say "== 4. second generator (ulam_bitset_gen.c) on every start, bit-for-bit against the first"
cc -O2 -o "$W/ulam_bitset_gen" "$S/ulam_bitset_gen.c"
echo $STARTS | tr ' ' '\n' | xargs -P "$J" -n 1 sh -c 'ab=$0; a=${ab%_*}; b=${ab#*_}; "$W/ulam_bitset_gen" $a $b "$N" "$W/gen2/u$ab.bits" 2> /dev/null'
: > "$W/gen2/compare.txt"; bad=0
for ab in $STARTS; do python3 -B "$S/compare_bits.py" "$W/gen2/u$ab.bits" "$W/bits/u$ab.bits" $N "U($ab)" >> "$W/gen2/compare.txt" || bad=1; done
say "second generator: $(grep -c IDENTICAL "$W/gen2/compare.txt") of 48 IDENTICAL on [0, 1e7)"; [ $bad = 0 ] || { say "SECOND GENERATOR DIFFERS"; exit 3; }
say "== 5. lines per decade: analyse.py (n < 1e7), window.py, stability.py"
echo $STARTS | tr ' ' '\n' | xargs -P "$J" -n 1 sh -c 'ab=$0; a=${ab%_*}; b=${ab#*_}; python3 -B "$S/analyse.py" $a $b "$N" > "$W/ana/log_$ab.txt"'
python3 -B "$S/window.py" > "$W/window.log"
python3 -B "$S/stability.py" > "$W/stability.log"
say "== 6. GATE: the fitted lines of the decades [1e5,1e6), [1e6,1e7) equal the stored ones"
must_pass gate_lines python3 -B "$S/gate_reduced.py" lines
say "== 7. Table 1 (n < 1e6): recomputed and compared with the stored table (data/table_precise.json); its RED"
must_pass table1 python3 -B "$S/table_precise.py" --nowrite
must_exit table1_red 1 python3 -B "$S/table_precise.py" --red
say "== 8. the line lattice of the decade [1e6,1e7): every line is k1 alpha + k2 beta with |k1|, |k2| <= 13; GATE against analyse.py and the stored table; RED"
must_pass w2 python3 -B "$S/w2_generation.py" --out "$W/w2.json"
must_pass gate_w2 python3 -B "$S/gate_reduced.py" w2 "$W/w2.json"
must_exit w2_red 0 python3 -B "$S/w2_generation.py" --red
say "== 9. the four members on the wrong side of both lines, from the printed pairs (Table 2), n < 1e7; RED"
must_pass four python3 -B "$S/four_from_printed.py" --n $N
must_exit four_red 0 python3 -B "$S/four_from_printed.py" --n $N --red
say "== 10. sensitivity of the share to the frequency (U(27,29), U(21,23), decade [1e6,1e7)); RED"
TAILN=12 must_pass steep python3 -B "$S/steepness.py"
must_exit steep_red 0 python3 -B "$S/steepness.py" --red
say "== 11. Figures 1 and 2"
TAILN=12 must_pass fig_phase python3 -B "$S/fig_phase.py"
TAILN=8 must_pass fig_torus python3 -B "$S/fig_torus.py"
say "REDUCED RUN DONE"
