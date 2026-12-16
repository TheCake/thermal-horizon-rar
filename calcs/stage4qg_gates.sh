#!/usr/bin/env bash
# Stage 4QG (calcs/stage4qg_spec.md): the checks G2 to G5 of the depth term,
# run after run R0 and its check G1 (calcs/stage4qg.sh run r0).
#
#   G2  both fit scripts from start to end on the reduced grid g2 of
#       calcs/stage4qg_depth.py (amplitudes 0.0, 0.3 in 9I and 0.7, 1.2 in 9J;
#       FPM 1.2, 3.0, 6.0; WS 0.0, 0.045, 0.20), once with the switch off
#       (tag c20jg2a) and once with the switch on and the term multiplied by
#       zero (tag c20jg2b); then every bit of every table is compared
#       (calcs/stage4qg_gates.py g2). On FAIL nothing else runs.
#   G3, G4, G5  one run of calcs/stage9i_finealpha.py through the wrapper with
#       the depth term on, the grid "diag" and T3GATES=1: the fit script
#       stops after its definitions and executes
#       calcs/stage4qg_gates_body.py, which writes
#       data/stage4qg_gates_diag.txt.
# At the end (also after a failed G2) calcs/stage4qg_gates.py write collects
# G1 to G5 in data/stage4qg_gates.txt. No stored output is overwritten: a
# step whose outputs exist is skipped, the two collecting files are written
# once.
#
# Run from the repository root:  bash calcs/stage4qg_gates.sh run
# GPU, about 25 minutes in all. Log: data/stage4qg.log (UTC times).
set -u
MODE="${1:-}"
LOG=data/stage4qg.log
SEED=31
LAW=simple

export T3MODE=two T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1
export T3_ETAWR=1.05,0.30
unset T3_ROT T3_FPMX T3GATES T3_SRC T3_VEL SEL_LEGACY ADAPT T3_TAG T3_CELLS T3_SEEDX
unset S4QG_DEPTH S4QG_DEPTH_SCALE S4QG_REDUCED S4QG_DIAG_OUT

now() { date -u +%Y-%m-%dT%H:%M:%SZ; }

txt_of() {  # stage tag -> text output of the fit script
  if [ "$1" = "9i" ]; then echo "data/stage9i_finealpha_t3$2.txt"
  else echo "data/stage9j_stdext_t3$2.txt"; fi
}

g2_step() {  # stage tag on(0|1)
  local st=$1 tag=$2 on=$3 script con rc t0 t1
  if [ -f "$(txt_of "$st" "$tag")" ]; then
    return 0
  fi
  if [ -f "data/stage${st}_tables_t3${tag}_${SEED}_${LAW}.npz" ]; then
    echo "$(now) PARTIAL G2 $st tag $tag: table without text; stops (inspect by hand)" >> "$LOG"
    exit 3
  fi
  if [ "$st" = "9i" ]; then script=calcs/stage9i_finealpha.py
  else script=calcs/stage9j_stdext.py; fi
  con="data/stage4qg_console_${st}_${tag}_$(date -u +%Y%m%dT%H%M%SZ).txt"
  echo "$(now) start G2 $st tag $tag reduced grid g2 depth $on (console $con)" >> "$LOG"
  t0=$(date -u +%s)
  if [ "$on" = "1" ]; then
    S4QG_REDUCED=g2 S4QG_DEPTH=1 S4QG_DEPTH_SCALE=0 T3_TAG=$tag T3_CELLS=$SEED:$LAW py -X utf8 calcs/stage4qg_run.py "$script" > "$con" 2>&1
  else
    S4QG_REDUCED=g2 T3_TAG=$tag T3_CELLS=$SEED:$LAW py -X utf8 calcs/stage4qg_run.py "$script" > "$con" 2>&1
  fi
  rc=$?
  t1=$(date -u +%s)
  echo "$(now) end G2 $st tag $tag exit $rc; duration $(( (t1 - t0) / 60 )) min $(( (t1 - t0) % 60 )) s" >> "$LOG"
  if [ "$rc" -ne 0 ]; then
    exit "$rc"
  fi
}

if [ "$MODE" != "run" ]; then
  echo "usage: bash calcs/stage4qg_gates.sh run"
  exit 2
fi

if ! grep "G1 identity c20j0s " "$LOG" | tail -n 1 | grep -q ": PASS"; then
  echo "$(now) checks G2 to G5 not started: G1 of run R0 is not on record as PASS" >> "$LOG"
  echo "G1 of run R0 is not on record as PASS; nothing run"
  exit 5
fi
echo "$(now) checks G2 to G5: start" >> "$LOG"

g2_step 9i c20jg2a 0
g2_step 9j c20jg2a 0
g2_step 9i c20jg2b 1
g2_step 9j c20jg2b 1
line=$(py -X utf8 calcs/stage4qg_gates.py g2 2>&1)
rc=$?
echo "$(now) $line" >> "$LOG"
if [ "$rc" -ne 0 ]; then
  echo "$(now) G2 did not pass; the stage stops here" >> "$LOG"
  py -X utf8 calcs/stage4qg_gates.py write > /dev/null 2>> "$LOG"
  exit 6
fi

if [ ! -f data/stage4qg_gates_diag.txt ]; then
  con="data/stage4qg_console_diag_c20jgd_$(date -u +%Y%m%dT%H%M%SZ).txt"
  echo "$(now) start G3 G4 G5 (grid diag, depth on, T3GATES=1; console $con)" >> "$LOG"
  t0=$(date -u +%s)
  S4QG_REDUCED=diag S4QG_DEPTH=1 T3GATES=1 T3_TAG=c20jgd T3_CELLS=$SEED:$LAW py -X utf8 calcs/stage4qg_run.py calcs/stage9i_finealpha.py > "$con" 2>&1
  rc=$?
  t1=$(date -u +%s)
  echo "$(now) end G3 G4 G5 exit $rc; duration $(( (t1 - t0) / 60 )) min $(( (t1 - t0) % 60 )) s" >> "$LOG"
  if [ "$rc" -ne 0 ]; then
    exit "$rc"
  fi
  grep "^G[345] " data/stage4qg_gates_diag.txt | sed "s/^/$(now) /" >> "$LOG"
fi

py -X utf8 calcs/stage4qg_gates.py write > /dev/null 2>> "$LOG"
echo "$(now) checks G2 to G5: done (data/stage4qg_gates.txt)" >> "$LOG"
exit 0
