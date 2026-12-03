#!/bin/sh
# Full run: the 48 sequences to n < 1e8 and every number of Section 4 that needs the whole range.  NOT run by run_reduced.sh.
# usage: sh run_full.sh [JOBS]  (JOBS parallel processes, default 4)
# Estimated cost (see README.md): generation 48 x about 1.6 min = 75 CPU-min; analysis of the decades 48 x about 1 min = 45 CPU-min;
# family_fits.py 48 x about 15 s; the second generator to 3e7 about 90 CPU-min (optional, STEP 2); the scan of census.py `five` about
# 2.3 hours and 9.5 GB of memory (optional, STEP 7).  Peak memory of the generator at 1e8 is below 16 GB (measured: see README).
# Data directory $ULAM_WORK (default ./work_full); the log is $ULAM_WORK/full.log.
set -e
HERE=$(cd "$(dirname "$0")" && pwd); S=$HERE/src; J=${1:-4}
export ULAM_WORK=${ULAM_WORK:-$HERE/work_full}; W=$ULAM_WORK
mkdir -p "$W/bits" "$W/ana" "$W/gen2"; LOG=$W/full.log; : > "$LOG"
say() { echo "$@" | tee -a "$LOG"; }
STARTS=$(python3 -c "
import math
print(' '.join(f'{a}_{b}' for a in range(9, 31, 2) for b in range(a + 2, 31, 2) if math.gcd(a, b) == 1))")
[ "$(echo $STARTS | wc -w)" -eq 48 ] || { say "not 48 starts"; exit 2; }
export S W
say "== 1. the 48 sequences to n < 1e8 (ulam_fft_gen.py)"
echo $STARTS | tr ' ' '\n' | xargs -P "$J" -n 1 sh -c 'ab=$0; a=${ab%_*}; b=${ab#*_}; [ -s "$W/bits/u$ab.json" ] || python3 -B "$S/ulam_fft_gen.py" 100000000 "$W/bits/u$ab" $a $b > /dev/null'
say "== 2. (optional, set SECOND=1) the second generator to 3e7, bit-for-bit against the first"
if [ "${SECOND:-0}" = 1 ]; then
  cc -O2 -o "$W/ulam_bitset_gen" "$S/ulam_bitset_gen.c"
  echo $STARTS | tr ' ' '\n' | xargs -P "$J" -n 1 sh -c 'ab=$0; a=${ab%_*}; b=${ab#*_}; "$W/ulam_bitset_gen" $a $b 30000000 "$W/gen2/u$ab.bits" 2> /dev/null'
  for ab in $STARTS; do python3 -B "$S/compare_bits.py" "$W/gen2/u$ab.bits" "$W/bits/u$ab.bits" 30000001 "U($ab)" | tee -a "$LOG"; done
fi
say "== 3. lines: analyse.py on [0, 1e7), window.py, stability.py (the decades [1e5,1e6), [1e6,1e7), [1e7,1e8))"
echo $STARTS | tr ' ' '\n' | xargs -P "$J" -n 1 sh -c 'ab=$0; a=${ab%_*}; b=${ab#*_}; python3 -B "$S/analyse.py" $a $b 10000000 > "$W/ana/log_$ab.txt"'
python3 -B "$S/window.py" > "$W/window.log"
python3 -B "$S/stability.py" > "$W/stability.log"
say "== 4. the census: classes of the 48 under fit (1)"
python3 -B "$S/census.py" measure48 | tail -2 | tee -a "$LOG"
python3 -B "$S/census.py" classes | tail -4 | tee -a "$LOG"
say "== 5. fits (2) and (3), the classes under them, the members on the wrong side of both lines"
python3 -B "$S/family_fits.py" canary | tail -2 | tee -a "$LOG"
python3 -B "$S/family_fits.py" gate | tail -3 | tee -a "$LOG"
python3 -B "$S/family_fits.py" run | tail -2 | tee -a "$LOG"
python3 -B "$S/family_fits.py" red | tail -1 | tee -a "$LOG"
say "== 6. GATE against the stored reference (data/), and the printed counts"
python3 -B "$S/compare_full.py" | tail -2 | tee -a "$LOG"
python3 -B "$S/check_family_counts.py" | tee -a "$LOG"
python3 -B "$S/check_family_counts.py" --red | tail -1 | tee -a "$LOG" || true
python3 -B "$S/four_from_printed.py" | tee -a "$LOG"
python3 -B "$S/four_from_printed.py" --red | tee -a "$LOG" || true
python3 -B "$S/mirror_arm.py" | tail -3 | tee -a "$LOG"
python3 -B "$S/table2_band.py" | tee -a "$LOG"
if [ "${SCAN:-0}" = 1 ]; then
  say "== 7. (optional, SCAN=1) the scan of every spectral peak, the lattice and 201 frequencies, on the five clearest steady starts"
  python3 -B "$S/census.py" reds | tail -3 | tee -a "$LOG"
  python3 -B "$S/census.py" five | tail -8 | tee -a "$LOG"
fi
say "FULL RUN DONE"
