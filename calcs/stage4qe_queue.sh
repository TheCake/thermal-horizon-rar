#!/usr/bin/env bash
# Stage 4QE, step E3: the GPU refits of Paper 1 on corrected pair velocities
# (the turn of the east/north axes between the two stars of a pair removed;
# switch T3_ROT=1 of calcs/dr4_t3_loader.py). Restart-safe queue.
#
#   bash calcs/stage4qe_queue.sh list   prints the steps and their state, runs nothing
#   bash calcs/stage4qe_queue.sh        runs the steps that are not finished, in order
#
# One fitter invocation per step. A step whose finished output exists is
# skipped. Between steps the file data/stage4qe_queue.stop is honoured (create
# it to stop the queue after the running step). Every step writes one line
# with its UTC start and one with its UTC end, duration and exit code to
# data/stage4qe_queue.log; its console output goes to
# data/stage4qe_queue_<step>.log. A step that fails stops the queue.
#
# Steps (tag rot4qe; every output name is new):
#   A31, A101  full sample, older transfer rule (the "photow3" cubes), seeds 31
#              and 101, both families per step; two-epoch mode at its identity
#              point, which stores the cell log-probabilities
#   M1, M2     the narrow-bin meter and its contrast statistic (stages 9L, 9L-b)
#   C31, C101  the pairs removed by the Cookson selection ("anticook"), older
#              transfer rule, seeds 31 and 101
#
# Each fitter step checks itself at the switch-off point: the same run also
# sums the cube on the uncorrected histograms and gate G4QE-0 demands that this
# cube equal the archived cube of 2026-10-13 / 2026-10-14 in every bit. After
# the step the queue also demands that the row PROFOFF of each family is a row
# of the archived text, character for character.
#
# The integrated orbits of steps A31 and A101 are kept in data/stage4qe_orbits
# (one file per grid cell, about 5 GB in all) and read again by C31 and C101,
# which fit another sample with the same orbits; a restarted step reads its
# own. The directory is removed when all steps are finished.
#
# After step A31 the queue projects the total from the measured duration as
# if no orbit were read again (4 fitter steps of that length plus the meter).
# If the projection exceeds 12 hours it stops: the author is told first.

set -u
cd "$(dirname "$0")/.." || exit 1
MODE="${1:-run}"
TAG=rot4qe
LOG=data/stage4qe_queue.log
STOP=data/stage4qe_queue.stop
LIMIT_S=43200          # 12 hours
ORBITS=data/stage4qe_orbits   # integrated orbits kept between steps (about 5 GB)

# every variable that the fitters, the loader or the integrator read from the
# environment; all are unset before each step, then the step sets its own
FITVARS="FPME WSHAPE FUNCS QLAW ARMTAG ESEC WSRV WSAT LKER LKERF T3MODE T3_SRC
T3_TAG T3_TOBS T3_DT T3_RHO T3_FPMSEL T3_SIGO T3_AGRID T3_LAWS T3GATES T3SENS
T3GATES_SEED T3_ROT T3_ROTREF SEL_LEGACY ADAPT WTRUTH T3_PULLDIR T3_MATCH
T3_VEL T3_QMEM T3_PLX T3_MOCKMULT T3_OCACHE S9L_TAG"

utc() { date -u +%Y-%m-%dT%H:%M:%SZ; }
log() { echo "$(utc) $*" | tee -a "$LOG"; }

STEPS="A31 A101 M1 M2 C31 C101"

sample_of() { case "$1" in A*) echo full ;; C*) echo anticook ;; esac; }
seed_of()   { case "$1" in *101) echo 101 ;; *31) echo 31 ;; esac; }

is_done() {
  local st="$1" s seed law k
  case "$st" in
    A*|C*)
      s="$(sample_of "$st")"; seed="$(seed_of "$st")"
      [ -f "data/stage7j_${s}_photow3_t3${TAG}.txt" ] || return 1
      for law in simple BE; do
        grep -q "^PROF ${s} seed ${seed} ${law}: " \
          "data/stage7j_${s}_photow3_t3${TAG}.txt" || return 1
        for k in cube cubevt logpp cubeoff cubevtoff; do
          [ -s "data/stage7j_${k}_${s}_photow3_t3${TAG}_${seed}_${law}.npy" ] \
            || return 1
        done
      done
      return 0 ;;
    M1)
      [ -s "data/stage9l_fpmmeter_${TAG}.txt" ] \
        && [ -s "data/stage9l_tables_${TAG}_31.npz" ] \
        && [ -s "data/stage9l_tables_${TAG}_101.npz" ] ;;
    M2)
      [ -s "data/stage9lb_contrast_${TAG}.txt" ] \
        && [ -s "data/stage9lb_calib_${TAG}.npz" ] ;;
  esac
}

run_step() {
  local st="$1" s seed
  for v in $FITVARS; do unset "$v"; done
  export T3_ROT=1
  case "$st" in
    A*|C*)
      s="$(sample_of "$st")"; seed="$(seed_of "$st")"
      export FPME=1 T3MODE=two T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied \
             T3_SIGO=scale:1 T3_TAG="$TAG" T3_OCACHE="$ORBITS"
      export T3_ROTREF="data/stage7j_cube_${s}_photow3_{seed}_{law}.npy"
      py -X utf8 calcs/stage7j_marginal.py "$s" photow "$seed" ;;
    M1)
      # the meter is a stage of August 2026: its selection ceiling is written
      # in the script and its integrator is the one of that time (ADAPT=0)
      export ADAPT=0 S9L_TAG="$TAG"
      py -X utf8 calcs/stage9l_fpmmeter.py ;;
    M2)
      export ADAPT=0 S9L_TAG="$TAG"
      py -X utf8 calcs/stage9lb_contrast.py ;;
  esac
}

# after a fitter step: the gate lines and the switch-off rows
check_step() {
  local st="$1" s seed law txt arch row n
  if [ "$st" = "M1" ]; then
    if grep -q "^GATES: .* ALL PASS" "data/stage9l_fpmmeter_${TAG}.txt"; then
      log "CHECK M1: the meter's own gates pass"; return 0
    fi
    log "CHECK M1: the meter's gate line is missing or failed -> FAIL"; return 1
  fi
  if [ "$st" = "M2" ]; then
    n="$(grep -c "T3ROT sky tables .* -> PASS" "data/stage9lb_contrast_${TAG}.txt")"
    if [ "$n" -eq 2 ] && ! grep -q "GB9LB-0/1 FAILED" "data/stage9lb_contrast_${TAG}.txt"; then
      log "CHECK M2: corrected sky tables accepted in both realizations"
      log "RESULT M2: $(grep "PRIMARY Q1 z(truth)" "data/stage9lb_contrast_${TAG}.txt" | tr -d '\r' | tr '\n' ' ')"
      return 0
    fi
    log "CHECK M2: sky tables or identity gates failed -> FAIL"; return 1
  fi
  case "$st" in A*|C*) ;; *) return 0 ;; esac
  s="$(sample_of "$st")"; seed="$(seed_of "$st")"
  txt="data/stage7j_${s}_photow3_t3${TAG}.txt"
  arch="data/stage7j_${s}_photow3.txt"
  for law in simple BE; do
    n="$(grep -c "^G4QE-0 ${s} seed ${seed} ${law}: .* -> PASS (bar: exactly 0)" "$txt")"
    if [ "$n" -lt 1 ]; then
      log "CHECK $st $law: gate G4QE-0 has no PASS line in $txt -> FAIL"; return 1
    fi
    # line ends are stripped on both sides (the text files may carry CR LF)
    row="$(grep "^PROFOFF ${s} seed ${seed} ${law}: " "$txt" | tail -1 | tr -d '\r')"
    row="PROF${row#PROFOFF}"
    if tr -d '\r' < "$arch" | grep -qxF "$row"; then
      log "CHECK $st $law: G4QE-0 PASS; switch-off row is a row of $arch: [$row]"
    else
      log "CHECK $st $law: switch-off row NOT found in $arch: [$row] -> FAIL"; return 1
    fi
    log "RESULT $st $law: $(grep "^PROF ${s} seed ${seed} ${law}: " "$txt" | tail -1 | tr -d '\r')"
  done
  return 0
}

if [ "$MODE" = "list" ]; then
  for st in $STEPS; do
    if is_done "$st"; then echo "$st  finished"; else echo "$st  pending"; fi
  done
  [ -e "$STOP" ] && echo "stop file present: $STOP"
  exit 0
fi
if [ "$MODE" != "run" ]; then echo "argument: list | (none)"; exit 2; fi

log "QUEUE start (tag $TAG; T3_ROT=1 in every step)"
for st in $STEPS; do
  if [ -e "$STOP" ]; then log "QUEUE stop file $STOP found: stopping before $st"; exit 0; fi
  if is_done "$st"; then
    # a finished step is not run again, but its checks are read again
    if ! check_step "$st"; then log "QUEUE stopped: the finished output of step $st fails its check"; exit 1; fi
    log "STEP $st skipped (finished output exists)"; continue
  fi
  T0="$(date -u +%s)"
  log "STEP $st start"
  run_step "$st" >> "data/stage4qe_queue_${st}.log" 2>&1
  RC=$?
  T1="$(date -u +%s)"
  DT=$((T1 - T0))
  log "STEP $st end exit $RC duration ${DT} s ($((DT / 60)) min)"
  if [ "$RC" -ne 0 ]; then log "QUEUE stopped: step $st failed (see data/stage4qe_queue_${st}.log)"; exit 1; fi
  if ! is_done "$st"; then log "QUEUE stopped: step $st ended without its finished output"; exit 1; fi
  if ! check_step "$st"; then log "QUEUE stopped: step $st failed its switch-off check"; exit 1; fi
  if [ "$st" = "A31" ]; then
    PROJ=$((4 * DT + 600))
    log "PROJECTION after A31: 4 fitter steps + meter = ${PROJ} s ($((PROJ / 3600)) h $(((PROJ % 3600) / 60)) min) against the limit of 12 h"
    if [ "$PROJ" -gt "$LIMIT_S" ]; then
      log "QUEUE stopped: the projection exceeds 12 hours; the author is told first"
      exit 3
    fi
  fi
done
if [ -d "$ORBITS" ]; then
  rm -rf "$ORBITS"
  log "orbit files removed ($ORBITS)"
fi
log "QUEUE end: all steps finished"
