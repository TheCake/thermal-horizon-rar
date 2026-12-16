#!/usr/bin/env bash
# Stage 4QG (calcs/stage4qg_spec.md): the stratified fits of Paper 1 (stages
# 9I and 9J) for realization 31 on the JOINT noise grid (FPM + 4.2, 6.0;
# WS + 0.10, 0.20; calcs/stage4qg_run.py), without and with the depth term,
# everything else as in tag c20 (configuration of calcs/stage4qf_realizations.sh,
# eccentricity cell pinned with T3_ETAWR=1.05,0.30). EDR3 only.
#
#   run  family  depth term  tag
#   r0   simple  off         c20j0s
#   r1   simple  on          c20j1s
#   r2   BE      off         c20j0b
#   r3   BE      on          c20j1b
#
# After r0 (and after r2) the identity check G1 runs: the tables restricted
# to the old nodes of both axes against tag c20, exactly 0
# (calcs/stage4qg_identity.py); its line goes to the log as PASS or FAIL.
# A run with the depth term on (r1, r3) starts only if G1 of r0 is on record
# as PASS in the log and data/stage4qg_gates.txt holds a PASS line for each
# of G2, G3, G4, G5 and no FAIL line.
#
# A step is done when its text exists (written last by the fit script); a
# step whose table exists without its text stops the queue (PARTIAL: inspect
# by hand, nothing is overwritten). Every step logs its start, end, exit code
# and duration with UTC times.
#
# Run from the repository root:
#   bash calcs/stage4qg.sh list            state of every step
#   bash calcs/stage4qg.sh run r0          one run (9I, then 9J, then G1 for r0, r2)
#   bash calcs/stage4qg.sh run r2 r3       several, in the order given
# Stop between steps: create data/stage4qg.stop
# GPU. About 45 min (9I) + 25 min (9J) per run expected from the single-axis
# runs of stage 4QF; the first run gives the rate.
set -u
MODE="${1:-list}"
if [ "$#" -gt 0 ]; then shift; fi
RUNS="$*"
LOG=data/stage4qg.log
STOP=data/stage4qg.stop
GATES=data/stage4qg_gates.txt
SEED=31

for r in $RUNS; do
  case "$r" in r0|r1|r2|r3) ;; *) echo "unknown run $r (r0 r1 r2 r3)"; exit 2;; esac
done

export T3MODE=two T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1
export T3_ETAWR=1.05,0.30
unset T3_ROT T3_FPMX T3GATES T3_SRC T3_VEL SEL_LEGACY ADAPT T3_TAG T3_CELLS T3_SEEDX
unset S4QG_DEPTH S4QG_DEPTH_SCALE S4QG_REDUCED S4QG_DIAG

now() { date -u +%Y-%m-%dT%H:%M:%SZ; }

law_of() {  # run -> family
  case "$1" in r0|r1) echo simple;; *) echo BE;; esac
}

depth_of() {  # run -> 0 | 1
  case "$1" in r0|r2) echo 0;; *) echo 1;; esac
}

tag_of() {  # run -> tag
  case "$1" in r0) echo c20j0s;; r1) echo c20j1s;; r2) echo c20j0b;; *) echo c20j1b;; esac
}

txt_of() {  # stage tag -> text output of the fit script
  if [ "$1" = "9i" ]; then echo "data/stage9i_finealpha_t3$2.txt"
  else echo "data/stage9j_stdext_t3$2.txt"; fi
}

state_of() {  # stage tag law -> done | partial | todo
  local txt tab
  txt=$(txt_of "$1" "$2")
  tab="data/stage$1_tables_t3$2_${SEED}_$3.npz"
  if [ -f "$txt" ]; then echo done
  elif [ -f "$tab" ]; then echo partial
  else echo todo; fi
}

g1_result() {  # tag -> PASS | FAIL | none (the last G1 line of that tag)
  if [ -f "$LOG" ] && grep -q "G1 identity $1 " "$LOG"; then
    if grep "G1 identity $1 " "$LOG" | tail -n 1 | grep -q ": PASS"; then
      echo PASS
    else
      echo FAIL
    fi
  else
    echo none
  fi
}

gates_ok() {  # 0 if G1 of r0 passed and G2..G5 are on record as PASS, none as FAIL
  # With S4QG_G3_BY_ADDITION=1 a FAIL of G3 alone does not block a run: the
  # dated addition of 2026-12-15 in calcs/stage4qg_spec.md ("G3 failed against
  # a mark that was mis-centred") says why. The record keeps its FAIL line, and
  # G1, G2, G4 and G5 must still be on record as PASS.
  local g
  if [ "$(g1_result c20j0s)" != "PASS" ]; then return 1; fi
  if [ ! -f "$GATES" ]; then return 1; fi
  if [ "${S4QG_G3_BY_ADDITION:-0}" = "1" ]; then
    if grep -q "^G[1245] FAIL" "$GATES"; then return 1; fi
    for g in G2 G4 G5; do
      if ! grep -q "^$g PASS" "$GATES"; then return 1; fi
    done
    if ! grep -q "^G3 FAIL" "$GATES"; then return 1; fi
    return 0
  fi
  if grep -q "^G[1-5] FAIL" "$GATES"; then return 1; fi
  for g in G2 G3 G4 G5; do
    if ! grep -q "^$g PASS" "$GATES"; then return 1; fi
  done
  return 0
}

run_step() {  # stage run
  local st=$1 r=$2 tag law dep s script con rc t0 t1
  tag=$(tag_of "$r"); law=$(law_of "$r"); dep=$(depth_of "$r")
  s=$(state_of "$st" "$tag" "$law")
  if [ "$s" = "done" ]; then
    return 0
  fi
  if [ "$s" = "partial" ]; then
    echo "$(now) PARTIAL $st run $r tag $tag cell $SEED $law: table without text; queue stops (inspect by hand)" >> "$LOG"
    exit 3
  fi
  if [ -f "$STOP" ]; then
    echo "$(now) stop file found before $st run $r tag $tag; queue stops" >> "$LOG"
    exit 0
  fi
  if [ "$st" = "9i" ]; then script=calcs/stage9i_finealpha.py
  else script=calcs/stage9j_stdext.py; fi
  con="data/stage4qg_console_${st}_${tag}_$(date -u +%Y%m%dT%H%M%SZ).txt"
  echo "$(now) start $st run $r tag $tag cell $SEED $law depth $dep (console $con)" >> "$LOG"
  t0=$(date -u +%s)
  if [ "$dep" = "1" ]; then
    S4QG_DEPTH=1 T3_TAG=$tag T3_CELLS=$SEED:$law py -X utf8 calcs/stage4qg_run.py "$script" > "$con" 2>&1
  else
    T3_TAG=$tag T3_CELLS=$SEED:$law py -X utf8 calcs/stage4qg_run.py "$script" > "$con" 2>&1
  fi
  rc=$?
  t1=$(date -u +%s)
  echo "$(now) end $st run $r tag $tag cell $SEED $law depth $dep exit $rc; duration $(( (t1 - t0) / 60 )) min $(( (t1 - t0) % 60 )) s" >> "$LOG"
  if [ "$rc" -ne 0 ]; then
    exit "$rc"
  fi
  if grep -q "GATES FAILED" "$(txt_of "$st" "$tag")"; then
    echo "$(now) GATES FAILED in $(txt_of "$st" "$tag"); queue stops" >> "$LOG"
    exit 4
  fi
}

identity() {  # run (r0 or r2)
  local r=$1 tag law line rc
  tag=$(tag_of "$r"); law=$(law_of "$r")
  if [ "$(g1_result "$tag")" = "none" ]; then
    line=$(py -X utf8 calcs/stage4qg_identity.py "$tag" "$SEED" "$law" 2>&1)
    rc=$?
    echo "$(now) $line" >> "$LOG"
    if [ "$rc" -ne 0 ] && [ "$(g1_result "$tag")" != "FAIL" ]; then
      echo "$(now) G1 identity $tag (old nodes of FPM and WS) vs c20 cell $SEED $law: FAIL (comparison exit $rc)" >> "$LOG"
    fi
  fi
  if [ "$(g1_result "$tag")" != "PASS" ]; then
    echo "$(now) G1 of run $r did not pass; queue stops" >> "$LOG"
    exit 5
  fi
}

if [ "$MODE" = "list" ]; then
  for r in r0 r1 r2 r3; do
    tag=$(tag_of "$r"); law=$(law_of "$r")
    echo "run $r ($law $SEED, depth $(depth_of "$r"), tag $tag): 9i $(state_of 9i "$tag" "$law")   9j $(state_of 9j "$tag" "$law")   G1: $(g1_result "$tag")"
  done
  if gates_ok; then echo "checks G1 to G5: all on record as PASS"; else echo "checks G1 to G5: not all on record as PASS (runs with the depth term will not start)"; fi
  if [ -f "$STOP" ]; then echo "stop file present: $STOP"; fi
  if [ -f "$LOG" ]; then echo "durations so far:"; grep "duration" "$LOG" | sed 's/^/  /'; fi
  exit 0
fi

if [ "$MODE" = "run" ]; then
  if [ -z "$RUNS" ]; then echo "usage: bash calcs/stage4qg.sh run r0|r1|r2|r3 ..."; exit 2; fi
  echo "$(now) queue run: $RUNS" >> "$LOG"
  for r in $RUNS; do
    if [ "$(depth_of "$r")" = "1" ] && ! gates_ok; then
      echo "$(now) run $r has the depth term on, and the checks G1 to G5 are not all on record as PASS; queue stops" >> "$LOG"
      exit 6
    fi
    if [ "$(depth_of "$r")" = "1" ] && [ "${S4QG_G3_BY_ADDITION:-0}" = "1" ]; then
      echo "$(now) run $r starts with G3 on record as FAIL, by the dated addition of 2026-12-15 in calcs/stage4qg_spec.md; G1, G2, G4, G5 on record as PASS" >> "$LOG"
    fi
    run_step 9i "$r"
    run_step 9j "$r"
    if [ "$(depth_of "$r")" = "0" ]; then
      identity "$r"
    fi
  done
  echo "$(now) queue done (runs: $RUNS)" >> "$LOG"
  exit 0
fi

echo "usage: bash calcs/stage4qg.sh list | run r0|r1|r2|r3 ..."
exit 2
