#!/usr/bin/env bash
# Stage 4QE: the stratified fits of Paper 1 (stages 9I and 9J) with the noise
# term of the model's selection ceiling at its present value (2.0 times the
# per-axis error; CS_CEIL as in the scripts).
#
# The committed tables data/stage9i_tables_* and data/stage9j_tables_* were
# written on 2026-10-10 with the earlier value 1.4142 (see the commands of
# block B in data/dr4_t3_gates_B.txt: they are reproduced in every bit only
# through calcs/dr4_t3_cs1414.py, which puts 1.4142 back). This script runs
# the same configuration (the two-epoch mode at its identity point) WITHOUT
# that wrapper, tag c20. It reads no pair velocity beyond what the committed
# run read; the cell log-probabilities it stores (data/stage9i_lpp_t3c20_*,
# data/stage9j_lpp_t3c20_*) are then combined with the pairs on corrected
# velocities by the reader.
#
# Run from the repository root:  bash calcs/stage4qe_strata_c20.sh
# GPU; in October the two stages took 21 and 14 minutes per cell (four cells each).
set -u
export T3MODE=two T3_TAG=c20 T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1
unset T3_ROT
LOG=data/stage4qe_strata_c20.log
echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) start 9I (tag c20, ceiling term as in the script)" >> "$LOG"
py -X utf8 calcs/stage9i_finealpha.py > data/stage4qe_strata_c20_9i_console.txt 2>&1
rc=$?
echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) end 9I exit $rc" >> "$LOG"
if [ "$rc" -ne 0 ]; then
  exit "$rc"
fi
echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) start 9J" >> "$LOG"
py -X utf8 calcs/stage9j_stdext.py > data/stage4qe_strata_c20_9j_console.txt 2>&1
rc=$?
echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) end 9J exit $rc" >> "$LOG"
exit "$rc"
