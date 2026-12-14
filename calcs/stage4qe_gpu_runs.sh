#!/usr/bin/env bash
# Stage 4QE, the model-side runs on the GPU that are not in the refit queue
# (calcs/stage4qe_queue.sh): the forward median (stage 7K-a), the step of the
# median velocity on the Cookson selection (stage 7L), the narrow-bin meter
# at its switch-off point (stages 9L, 9L-b) and the matched census (stage
# 11G). Each of 7K-a, 7L and 11G is run twice, to new file names:
#
#   off   T3_ROT unset, tag off4qe: the script as it was. Its output must be
#         the stored output line for line, apart from the lines that print a
#         date or a run time (checked by calcs/stage4qe_gpu_reads.py).
#   rot   T3_ROT=1, tag rot4qe: the cells are chosen on the older-rule cubes
#         fitted on corrected pair velocities (tag rot4qe of the refit queue)
#         and lines marked 4QE set the model against the corrected data.
#
# The meter was run on corrected velocities by the refit queue (steps M1 and
# M2); here it is run once more with T3_ROT unset (tag off4qe), which must
# give its stored outputs again.
#
# Last step, K_cs: a diagnosis. The switch-off run of stage 7K-a does not give
# its stored output of 2026-10-11 again (its ratios at the fitted cells are
# higher by 0.001). calcs/stage4qe_7ka_ceiling.py runs the same script with the
# noise term of the model's selection ceiling at 1.4142 sigma, its value until
# the evening of that day, in place of 2.0, and compares.
#
#   bash calcs/stage4qe_gpu_runs.sh list   prints the steps and their state
#   bash calcs/stage4qe_gpu_runs.sh        runs the steps that are not finished
#
# A step whose output ends with its "done" line is skipped. Between steps the
# file data/stage4qe_gpu_runs.stop is honoured. Log: data/stage4qe_gpu_runs.log
# (UTC start and end, duration, exit code per step); console output of all
# steps: data/stage4qe_gpu_runs_console.log. A failed step stops the script.
# No stored output is written to: every output name carries a tag.

set -u
cd "$(dirname "$0")/.." || exit 1
MODE="${1:-run}"
LOG=data/stage4qe_gpu_runs.log
CON=data/stage4qe_gpu_runs_console.log
STOP=data/stage4qe_gpu_runs.stop

# every variable that the scripts, the loader or the integrator read from the
# environment; all are unset before each step, then the step sets its own
FITVARS="FPME WSHAPE FUNCS QLAW ARMTAG ESEC WSRV WSAT LKER LKERF T3MODE T3_SRC
T3_TAG T3_TOBS T3_DT T3_RHO T3_FPMSEL T3_SIGO T3_AGRID T3_LAWS T3GATES T3SENS
T3GATES_SEED T3_ROT T3_ROTREF SEL_LEGACY ADAPT WTRUTH T3_PULLDIR T3_MATCH
T3_VEL T3_QMEM T3_PLX T3_MOCKMULT T3_OCACHE S9L_TAG S7K_TAG S7L_TAG S11G_TAG"

utc() { date -u +%Y-%m-%dT%H:%M:%SZ; }
log() { echo "$(utc) $*" | tee -a "$LOG"; }

STEPS="K_off K_rot L_off L_rot M1_off M2_off G_off G_rot K_cs"

out_of() {
  case "$1" in
    K_off) echo data/stage7ka_median_off4qe.txt ;;
    K_rot) echo data/stage7ka_median_rot4qe.txt ;;
    L_off) echo data/stage7l_step_off4qe.txt ;;
    L_rot) echo data/stage7l_step_rot4qe.txt ;;
    M1_off) echo data/stage9l_fpmmeter_off4qe.txt ;;
    M2_off) echo data/stage9lb_contrast_off4qe.txt ;;
    G_off) echo data/stage11g_censusmatched_off4qe.txt ;;
    G_rot) echo data/stage11g_censusmatched_rot4qe.txt ;;
    K_cs) echo data/stage7ka_median_cs14142.txt ;;
  esac
}

finished() {
  local f
  f="$(out_of "$1")"
  [ -f "$f" ] && grep -q "^done (" "$f"
}

run_step() {
  case "$1" in
    K_off) S7K_TAG=off4qe py -X utf8 calcs/stage7ka_median.py ;;
    K_rot) T3_ROT=1 S7K_TAG=rot4qe py -X utf8 calcs/stage7ka_median.py ;;
    L_off) S7L_TAG=off4qe py -X utf8 calcs/stage7l_step.py ;;
    L_rot) T3_ROT=1 S7L_TAG=rot4qe py -X utf8 calcs/stage7l_step.py ;;
    M1_off) ADAPT=0 S9L_TAG=off4qe py -X utf8 calcs/stage9l_fpmmeter.py ;;
    M2_off) ADAPT=0 S9L_TAG=off4qe py -X utf8 calcs/stage9lb_contrast.py ;;
    G_off) S11G_TAG=off4qe py -X utf8 calcs/stage11g_censusmatched.py ;;
    G_rot) T3_ROT=1 S11G_TAG=rot4qe py -X utf8 calcs/stage11g_censusmatched.py ;;
    K_cs) py -X utf8 calcs/stage4qe_7ka_ceiling.py ;;
  esac
}

if [ "$MODE" = list ]; then
  for s in $STEPS; do
    if finished "$s"; then echo "$s finished ($(out_of "$s"))"
    else echo "$s pending ($(out_of "$s"))"; fi
  done
  exit 0
fi

log "RUNS start"
for s in $STEPS; do
  if [ -f "$STOP" ]; then log "stop file found before $s; stopping"; exit 0; fi
  if finished "$s"; then log "STEP $s skipped (finished: $(out_of "$s"))"; continue; fi
  for v in $FITVARS; do unset "$v"; done
  log "STEP $s start"
  t0=$(date +%s)
  echo "===== $(utc) $s =====" >> "$CON"
  # the console text without the two lines of a library warning that prints
  # the path of the local Python installation
  run_step "$s" 2>&1 | grep -v -e 'UserWarning: CUDA path could not be detected'     -e '^  warnings.warn($' >> "$CON"
  rc=${PIPESTATUS[0]}
  t1=$(date +%s)
  log "STEP $s end exit $rc duration $((t1 - t0)) s ($(( (t1 - t0 + 30) / 60 )) min)"
  if [ "$rc" -ne 0 ]; then log "STEP $s FAILED; stopping"; exit 1; fi
  if ! finished "$s"; then log "STEP $s left no finished output; stopping"; exit 1; fi
done
log "RUNS end: all steps finished"
