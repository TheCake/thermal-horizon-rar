#!/usr/bin/env bash
# Stage 4QL: the corrected read time of stage 4QK (calcs/stage4qk_spec.md,
# calcs/stage4qk_run.py with T3_PHASE=1) applied to the four further model
# populations of stage 4QI (202, 303, 404, 505), both families. Everything
# else is the 4QI run of the same population (calcs/stage4qi.sh): the joint
# noise grid, the wobble nodes 0.25, 0.35, 0.5, 0.7, depth term off,
# T3_ETAWR=1.05,0.15, EDR3 only. The queue is calcs/stage4qk.sh with the
# population list changed and ONE addition: T3_SEEDX=<pop> beside
# T3_CELLS=<pop>:<law> (populations 202 to 505 are not among the fit scripts'
# own SEEDS = (31, 101); with T3_CELLS alone the loop never meets them; see
# the header of calcs/stage4qi.sh). The wrapper, the checks and the fit
# scripts are used unchanged (stage4qk_run.py reads no seed; the tag rule
# 'ends in p15' and the prefix c20j0sk / c20j0bk hold for these tags).
#
#   id     family  cell  T3_SEEDX  tag             4QI reference (checks)
#   q202s  simple  202   202       c20j0sk202p15   c20j0sk202e15
#   q303s  simple  303   303       c20j0sk303p15   c20j0sk303e15
#   q404s  simple  404   404       c20j0sk404p15   c20j0sk404e15
#   q505s  simple  505   505       c20j0sk505p15   c20j0sk505e15
#   q202b  BE      202   202       c20j0bk202p15   c20j0bk202e15
#   q303b  BE      303   303       c20j0bk303p15   c20j0bk303e15
#   q404b  BE      404   404       c20j0bk404p15   c20j0bk404e15
#   q505b  BE      505   505       c20j0bk505p15   c20j0bk505e15
#
# Output names: data/stage9{i,j}_tables_t3<tag>_<pop>_<law>.npz,
# data/stage9{i,j}_lpp_t3<tag>_<pop>_<law>.npy, data/stage9i_finealpha_t3<tag>.txt,
# data/stage9j_stdext_t3<tag>.txt. The wrapper refuses to overwrite any of them.
#
# Checks after a run (calcs/stage4qk_checks.py, unchanged), one log line each,
# PASS or FAIL; a FAIL ends the id with exit 5 and the run is not read:
#   W0  eta 1.05 and weight 0.15, keys and shapes of the 4QI run of the same
#       population, 4 wobble nodes
#   I0  the amplitude-0 table and log-probability array of 9I equal those of
#       the 4QI run bit for bit; grids, priors and data histograms equal
#   D0  every non-zero amplitude node differs from the 4QI run (the fix acted)
#
# Per id: a lock directory data/stage4ql_lock_<tag> (removed on exit; after a
# hard kill remove it by hand), its own console file per step
# (data/stage4ql_console_<step>_<tag>_<time>.txt), log lines appended to
# data/stage4ql.log. A step whose text output exists is skipped; a table
# without its text is PARTIAL and stops that id. Stop file: data/stage4ql.stop
# (checked before each step).
#
# Run from the repository root:
#   bash calcs/stage4ql.sh list            state of every id
#   bash calcs/stage4ql.sh dry [ids]       environment and commands (all eight
#                                          if no id); runs nothing
#   bash calcs/stage4ql.sh run <id>        one id (9I, 9J, its checks)
#   bash calcs/stage4ql.sh start           the eight ids side by side, each in
#                                          the background, 15 s apart
#   bash calcs/stage4ql.sh start dry       prints what start would launch
# GPU.
set -u
MODE="${1:-list}"
if [ "$#" -gt 0 ]; then shift; fi
RUNS="$*"
LOG=data/stage4ql.log
STOP=data/stage4ql.stop
ALLRUNS="q202s q303s q404s q505s q202b q303b q404b q505b"
WRAPPER=calcs/stage4qk_run.py

# the environment of calcs/stage4qk.sh, line for line
export T3MODE=two T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1
export T3_ETAWR=1.05,0.30
unset T3_ROT T3_FPMX T3GATES T3_SRC T3_VEL SEL_LEGACY ADAPT T3_TAG T3_CELLS T3_SEEDX
unset S4QG_DEPTH S4QG_DEPTH_SCALE S4QG_REDUCED S4QG_DIAG S4QG_CHECK_ONLY
export T3_PHASE=1

WR=0.15
ETAWR="1.05,$WR"

if [ "$MODE" != "start" ]; then
  for r in $RUNS; do
    case " $ALLRUNS " in *" $r "*) ;; *) echo "unknown id $r ($ALLRUNS)"; exit 2;; esac
  done
fi

now() { date -u +%Y-%m-%dT%H:%M:%SZ; }
law_of() { case "$1" in *b) echo BE;; *) echo simple;; esac; }
seed_of() { local s=${1#q}; echo "${s%?}"; }
fl_of() { case "$1" in *b) echo b;; *) echo s;; esac; }
tag_of() { echo "c20j0$(fl_of "$1")k$(seed_of "$1")p15"; }
ref_of() { echo "c20j0$(fl_of "$1")k$(seed_of "$1")e15"; }  # the 4QI run
CHECKS="W0 I0 D0"

check_args() {
  local c=$1 r=$2 tag law sd ref
  tag=$(tag_of "$r"); law=$(law_of "$r"); sd=$(seed_of "$r"); ref=$(ref_of "$r")
  case "$c" in
    W0) echo "W0 $tag $sd $law $ref 1.05 $WR";;
    I0) echo "I0 $tag $sd $law $ref";;
    D0) echo "D0 $tag $sd $law $ref";;
  esac
}

txt_of() {
  if [ "$1" = "9i" ]; then echo "data/stage9i_finealpha_t3$2.txt"
  else echo "data/stage9j_stdext_t3$2.txt"; fi
}

state_of() {  # stage tag law seed -> done | partial | todo
  local txt tab
  txt=$(txt_of "$1" "$2")
  tab="data/stage$1_tables_t3$2_$4_$3.npz"
  if [ -f "$txt" ]; then echo done
  elif [ -f "$tab" ]; then echo partial
  else echo todo; fi
}

ck_result() {  # check tag -> PASS | FAIL | none
  local ln
  if [ -f "$LOG" ] && grep -q " $1 check $2 " "$LOG"; then
    ln=$(grep " $1 check $2 " "$LOG" | tail -n 1)
    if echo "$ln" | grep -q ": PASS"; then echo PASS; else echo FAIL; fi
  else
    echo none
  fi
}

script_of() { if [ "$1" = "9i" ]; then echo calcs/stage9i_finealpha.py; else echo calcs/stage9j_stdext.py; fi; }

env_prefix() {  # id -> the per-step environment, as written in the command
  local r=$1
  echo "T3_ETAWR=$ETAWR T3_TAG=$(tag_of "$r") T3_CELLS=$(seed_of "$r"):$(law_of "$r") T3_SEEDX=$(seed_of "$r")"
}

run_step() {  # stage id
  local st=$1 r=$2 tag law sd s script con rc t0 t1
  tag=$(tag_of "$r"); law=$(law_of "$r"); sd=$(seed_of "$r")
  s=$(state_of "$st" "$tag" "$law" "$sd")
  if [ "$s" = "done" ]; then return 0; fi
  if [ "$s" = "partial" ]; then
    echo "$(now) PARTIAL $st run $r tag $tag cell $sd $law: table without text; this id stops (inspect by hand)" >> "$LOG"
    exit 3
  fi
  if [ -f "$STOP" ]; then
    echo "$(now) stop file found before $st run $r tag $tag; this id stops" >> "$LOG"
    exit 0
  fi
  script=$(script_of "$st")
  con="data/stage4ql_console_${st}_${tag}_$(date -u +%Y%m%dT%H%M%SZ).txt"
  echo "$(now) start $st run $r tag $tag cell $sd $law weight $WR T3_ETAWR $ETAWR T3_SEEDX $sd T3_PHASE 1 wrapper $WRAPPER (console $con)" >> "$LOG"
  t0=$(date -u +%s)
  T3_ETAWR=$ETAWR T3_TAG=$tag T3_CELLS=$sd:$law T3_SEEDX=$sd py -X utf8 "$WRAPPER" "$script" > "$con" 2>&1
  rc=$?
  t1=$(date -u +%s)
  echo "$(now) end $st run $r tag $tag cell $sd $law exit $rc; duration $(( (t1 - t0) / 60 )) min $(( (t1 - t0) % 60 )) s" >> "$LOG"
  if [ "$rc" -ne 0 ]; then exit "$rc"; fi
  if grep -q "GATES FAILED" "$(txt_of "$st" "$tag")"; then
    echo "$(now) GATES FAILED in $(txt_of "$st" "$tag"); this id stops" >> "$LOG"
    exit 4
  fi
}

check() {  # check id; once per tag; a FAIL ends with exit 5
  local c=$1 r=$2 tag line rc res
  tag=$(tag_of "$r")
  if [ "$(ck_result "$c" "$tag")" = "none" ]; then
    line=$(py -X utf8 calcs/stage4qk_checks.py $(check_args "$c" "$r") 2>&1)
    rc=$?
    line=$(printf '%s' "$line" | tr '\r\n' '  ')
    echo "$(now) run $r weight $WR $line" >> "$LOG"
    if [ "$rc" -ne 0 ] && [ "$(ck_result "$c" "$tag")" != "FAIL" ]; then
      echo "$(now) run $r $c check $tag : FAIL (comparison exit $rc)" >> "$LOG"
    fi
  fi
  res=$(ck_result "$c" "$tag")
  if [ "$res" != "PASS" ]; then
    echo "$(now) $c of run $r tag $tag did not pass; this id stops and is not read" >> "$LOG"
    exit 5
  fi
}

dry_env() {
  local r=$1 tag law sd st c
  tag=$(tag_of "$r"); law=$(law_of "$r"); sd=$(seed_of "$r")
  echo "run $r ($law, population $sd, weight $WR, tag $tag, reference $(ref_of "$r")); exported for every step:"
  T3_ETAWR=$ETAWR env | grep -E '^(T3|S4QG)' | sort | sed 's/^/    /'
  for st in 9i 9j; do
    echo "  $st ($(state_of "$st" "$tag" "$law" "$sd")): $(env_prefix "$r") py -X utf8 $WRAPPER $(script_of "$st")"
    echo "      writes $(txt_of "$st" "$tag"), data/stage${st}_tables_t3${tag}_${sd}_${law}.npz, data/stage${st}_lpp_t3${tag}_${sd}_${law}.npy"
  done
  for c in $CHECKS; do
    echo "  then: py -X utf8 calcs/stage4qk_checks.py $(check_args "$c" "$r")"
  done
}

if [ "$MODE" = "dry" ]; then
  if [ -z "$RUNS" ]; then RUNS=$ALLRUNS; fi
  for r in $RUNS; do dry_env "$r"; done
  exit 0
fi

if [ "$MODE" = "list" ]; then
  for r in $ALLRUNS; do
    tag=$(tag_of "$r"); law=$(law_of "$r"); sd=$(seed_of "$r")
    cks=""
    for c in $CHECKS; do cks="$cks   $c: $(ck_result "$c" "$tag")"; done
    lk=""; if [ -d "data/stage4ql_lock_$tag" ]; then lk="   (lock present)"; fi
    echo "id $r ($law $sd, T3_SEEDX $sd, tag $tag, reference $(ref_of "$r")): 9i $(state_of 9i "$tag" "$law" "$sd")   9j $(state_of 9j "$tag" "$law" "$sd")$cks$lk"
  done
  if [ -f "$STOP" ]; then echo "stop file present: $STOP"; fi
  exit 0
fi

if [ "$MODE" = "start" ]; then
  if [ "$RUNS" = "dry" ]; then
    for r in $ALLRUNS; do echo "would launch: nohup bash calcs/stage4ql.sh run $r > /dev/null 2>&1 &   (then 15 s pause)   [$(env_prefix "$r") py -X utf8 $WRAPPER ...]"; done
    exit 0
  fi
  if [ -n "$RUNS" ]; then echo "usage: bash calcs/stage4ql.sh start [dry]"; exit 2; fi
  for r in $ALLRUNS; do
    nohup bash calcs/stage4ql.sh run "$r" > /dev/null 2>&1 &
    echo "launched $r (pid $!)"
    sleep 15
  done
  exit 0
fi

if [ "$MODE" = "run" ]; then
  set -- $RUNS
  if [ "$#" -ne 1 ]; then echo "usage: bash calcs/stage4ql.sh run <one id> ($ALLRUNS)"; exit 2; fi
  r=$1; tag=$(tag_of "$r")
  LOCK="data/stage4ql_lock_$tag"
  if ! mkdir "$LOCK" 2>/dev/null; then
    echo "$(now) run $r tag $tag: lock $LOCK exists; not started" >> "$LOG"
    echo "lock $LOCK exists; not started"
    exit 6
  fi
  trap 'rmdir "$LOCK" 2>/dev/null' EXIT
  echo "$(now) id run: $r tag $tag cell $(seed_of "$r") $(law_of "$r") T3_SEEDX $(seed_of "$r") weight $WR T3_PHASE 1 (calcs/stage4ql.sh, pid $$)" >> "$LOG"
  run_step 9i "$r"
  run_step 9j "$r"
  for c in $CHECKS; do check "$c" "$r"; done
  echo "$(now) id done: $r tag $tag (calcs/stage4ql.sh)" >> "$LOG"
  exit 0
fi

echo "usage: bash calcs/stage4ql.sh list | dry [ids] | run <one id> | start [dry]   ids: $ALLRUNS"
exit 2
