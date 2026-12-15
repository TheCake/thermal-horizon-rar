#!/usr/bin/env bash
# Stage 4QF, part A (calcs/stage4qf_spec.md): more realizations of the model
# population for the stratified fits of Paper 1 (stages 9I and 9J, both
# families), in the configuration of tag c20 (calcs/stage4qe_strata_c20.sh)
# with the eccentricity cell pinned at the values of all four c20 cells
# (eta 1.05, near-parabolic weight 0.30; switch T3_ETAWR) and the new seeds
# added with the switch T3_SEEDX of the two fit scripts.
#
# One tag per cell, so that no text output is ever written twice:
#   step 0 (identity cell)  tag c20id0, realization 31, simple family
#   new cells               tag c20r<seed>s (simple) and c20r<seed>b (BE)
# Each cell writes data/stage9i_tables_t3<tag>_<seed>_<law>.npz, its
# log-probability table, data/stage9i_finealpha_t3<tag>.txt, then the same
# for stage 9J. A step is done when its text exists (written last by the fit
# script); a step whose table exists without its text stops the queue
# (PARTIAL: inspect by hand, nothing is overwritten). Step 0 compares its
# tables with those of tag c20 (calcs/stage4qf_identity.py); the result goes
# to the log as PASS or FAIL, and on FAIL nothing else runs.
#
# Run from the repository root:
#   bash calcs/stage4qf_realizations.sh list         state of every step
#   bash calcs/stage4qf_realizations.sh id           step 0 only
#   bash calcs/stage4qf_realizations.sh run          step 0 (if not done),
#                                                    then seeds 202 303 404 505
#   bash calcs/stage4qf_realizations.sh run more     the same with the further
#                                                    seeds 606 707 808 909
#                                                    (only if the plan's rule
#                                                    asks for them)
# Stop between cells: create data/stage4qf_realizations.stop
# GPU; about 22 min (9I) + 14 min (9J) per cell as measured on 2026-12-14.
set -u
MODE="${1:-list}"
SET="${2:-}"
SEEDS="202 303 404 505"
if [ "$SET" = "more" ]; then
  SEEDS="606 707 808 909"
fi
LOG=data/stage4qf_realizations.log
STOP=data/stage4qf_realizations.stop

export T3MODE=two T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1
export T3_ETAWR=1.05,0.30
unset T3_ROT T3_FPMX T3GATES T3_SRC T3_VEL SEL_LEGACY ADAPT T3_TAG T3_CELLS T3_SEEDX

now() { date -u +%Y-%m-%dT%H:%M:%SZ; }

lawtag() {  # law -> one letter of the tag
  if [ "$1" = "simple" ]; then echo s; else echo b; fi
}

txt_of() {  # stage tag -> text output of the fit script
  if [ "$1" = "9i" ]; then echo "data/stage9i_finealpha_t3$2.txt"
  else echo "data/stage9j_stdext_t3$2.txt"; fi
}

state_of() {  # stage tag seed law -> done | partial | todo
  local txt tab
  txt=$(txt_of "$1" "$2")
  tab="data/stage$1_tables_t3$2_$3_$4.npz"
  if [ -f "$txt" ]; then echo done
  elif [ -f "$tab" ]; then echo partial
  else echo todo; fi
}

run_step() {  # stage tag seed law
  local st=$1 tag=$2 seed=$3 law=$4 s script con rc
  s=$(state_of "$st" "$tag" "$seed" "$law")
  if [ "$s" = "done" ]; then
    return 0
  fi
  if [ "$s" = "partial" ]; then
    echo "$(now) PARTIAL $st tag $tag cell $seed $law: table without text; queue stops (inspect by hand)" >> "$LOG"
    exit 3
  fi
  if [ -f "$STOP" ]; then
    echo "$(now) stop file found before $st tag $tag cell $seed $law; queue stops" >> "$LOG"
    exit 0
  fi
  if [ "$st" = "9i" ]; then script=calcs/stage9i_finealpha.py
  else script=calcs/stage9j_stdext.py; fi
  con="data/stage4qf_console_${st}_${tag}_$(date -u +%Y%m%dT%H%M%SZ).txt"
  echo "$(now) start $st tag $tag cell $seed $law (console $con)" >> "$LOG"
  T3_TAG=$tag T3_CELLS=$seed:$law T3_SEEDX=$seed py -X utf8 "$script" > "$con" 2>&1
  rc=$?
  echo "$(now) end $st tag $tag cell $seed $law exit $rc" >> "$LOG"
  if [ "$rc" -ne 0 ]; then
    exit "$rc"
  fi
  if grep -q "GATES FAILED" "$(txt_of "$st" "$tag")"; then
    echo "$(now) GATES FAILED in $(txt_of "$st" "$tag"); queue stops" >> "$LOG"
    exit 4
  fi
}

id_result() {  # the last identity line of the log: PASS | FAIL | none
  if [ -f "$LOG" ] && grep -q "identity c20id0 vs c20" "$LOG"; then
    if grep "identity c20id0 vs c20" "$LOG" | tail -n 1 | grep -q ": PASS"; then
      echo PASS
    else
      echo FAIL
    fi
  else
    echo none
  fi
}

step0() {
  run_step 9i c20id0 31 simple
  run_step 9j c20id0 31 simple
  if [ "$(id_result)" = "none" ]; then
    line=$(py -X utf8 calcs/stage4qf_identity.py c20id0 c20 31 simple 2>&1)
    rc=$?
    echo "$(now) $line" >> "$LOG"
    if [ "$rc" -ne 0 ] && [ "$(id_result)" != "FAIL" ]; then
      echo "$(now) identity c20id0 vs c20 cell 31 simple: FAIL (comparison exit $rc)" >> "$LOG"
    fi
  fi
  if [ "$(id_result)" != "PASS" ]; then
    echo "$(now) step 0 did not pass; nothing else runs" >> "$LOG"
    exit 5
  fi
}

if [ "$MODE" = "list" ]; then
  echo "step 0 (identity, tag c20id0, cell 31 simple):"
  echo "  9i $(state_of 9i c20id0 31 simple)   9j $(state_of 9j c20id0 31 simple)   identity: $(id_result)"
  for seed in $SEEDS; do
    for law in simple BE; do
      tag="c20r${seed}$(lawtag $law)"
      echo "seed $seed $law (tag $tag): 9i $(state_of 9i "$tag" "$seed" "$law")   9j $(state_of 9j "$tag" "$seed" "$law")"
    done
  done
  if [ -f "$STOP" ]; then echo "stop file present: $STOP"; fi
  exit 0
fi

if [ "$MODE" = "id" ]; then
  step0
  exit 0
fi

if [ "$MODE" = "run" ]; then
  echo "$(now) queue run ${SET:-four} seeds: $SEEDS" >> "$LOG"
  step0
  for seed in $SEEDS; do
    for law in simple BE; do
      run_step 9i "c20r${seed}$(lawtag $law)" "$seed" "$law"
    done
    for law in simple BE; do
      run_step 9j "c20r${seed}$(lawtag $law)" "$seed" "$law"
    done
  done
  echo "$(now) queue done" >> "$LOG"
  exit 0
fi

echo "usage: bash calcs/stage4qf_realizations.sh list|id|run [more]"
exit 2
