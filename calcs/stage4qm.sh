#!/usr/bin/env bash
# Stage 4QM: the corrected read time of stage 4QK (calcs/stage4qk.sh,
# T3_PHASE=1) at the eccentricity weights 0.10 and 0.20, populations 31 and
# 101, both families; the preference for the weight 0.15 (stage 4QH, line W1)
# was measured on tables with the read-time defect and is to be measured
# again. Everything else is stage 4QK: the joint noise grid, the wobble nodes
# 0.25, 0.35, 0.5, 0.7, depth term off, EDR3 only. The wrapper is
# calcs/stage4qm_run.py (calcs/stage4qk_run.py imported unchanged; only its
# 'p15' tag rule is widened to p10 / p20, each tied to the weight of T3_ETAWR).
#
#   id        family  cell  weight  tag             W0 shapes of    I0 reference
#   w10q31s   simple  31    0.10    c20j0skp10      c20j0skp15      c20j0ske10 (4QH)
#   w10q101s  simple  101   0.10    c20j0sk101p10   c20j0sk101p15   c20j0sk101e10 (none)
#   w10q31b   BE      31    0.10    c20j0bkp10      c20j0bkp15      c20j0bke10 (4QH)
#   w10q101b  BE      101   0.10    c20j0bk101p10   c20j0bk101p15   c20j0bk101e10 (none)
#   w20q31s   simple  31    0.20    c20j0skp20      c20j0skp15      c20j0ske20 (none)
#   w20q101s  simple  101   0.20    c20j0sk101p20   c20j0sk101p15   c20j0sk101e20 (none)
#   w20q31b   BE      31    0.20    c20j0bkp20      c20j0bkp15      c20j0bke20 (none)
#   w20q101b  BE      101   0.20    c20j0bk101p20   c20j0bk101p15   c20j0bk101e20 (none)
#
# (c20j0se20 / c20j0be20 and c20j0s101e10 / c20j0b101e10 of stage 4QH exist
# but on the old wobble grid 0.7, 1.0, 1.4: not identity partners.)
#
# Checks after a run (calcs/stage4qm_checks.py), one log line each:
#   W0  eta 1.05 and the run's weight, keys and shapes of the 4QK run of the
#       same population and family, 4 wobble nodes; PASS or FAIL
#   I0  amplitude-0 table and log-probability array of 9I bit for bit against
#       the uncorrected run at the same weight, population, family and wobble
#       grid; PASS or FAIL; where no such run exists the line says
#       'I0 NO REFERENCE' and the run is still readable
# A FAIL ends the id with exit 5 and the run is not read. D0 is not run.
#
# Per id: a lock directory data/stage4qm_lock_<tag> (removed on exit; after a
# hard kill remove it by hand), its own console file per step
# (data/stage4qm_console_<stage>_<tag>_<UTC>.txt), log lines appended to
# data/stage4qm.log. A step whose text output exists is skipped; a table
# without its text is PARTIAL and stops that id. The wrapper refuses to
# overwrite any output of a tag. Stop file: data/stage4qm.stop.
#
# Run from the repository root:
#   bash calcs/stage4qm.sh list            state of every id
#   bash calcs/stage4qm.sh dry [ids]       environment and commands (all eight
#                                          if no id); runs nothing
#   bash calcs/stage4qm.sh run <id>        one id (9I, 9J, its checks)
#   bash calcs/stage4qm.sh start           the eight ids side by side, each in
#                                          the background, 15 s apart
#   bash calcs/stage4qm.sh start dry       prints what start would launch
# GPU. About three hours an id when the eight run together (stage 4QL).
set -u
MODE="${1:-list}"
if [ "$#" -gt 0 ]; then shift; fi
RUNS="$*"
LOG=data/stage4qm.log
STOP=data/stage4qm.stop
ALLRUNS="w10q31s w10q101s w10q31b w10q101b w20q31s w20q101s w20q31b w20q101b"
WRAPPER=calcs/stage4qm_run.py

# the environment of calcs/stage4qk.sh, line for line (T3_ETAWR set per id)
export T3MODE=two T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1
export T3_ETAWR=1.05,0.30
unset T3_ROT T3_FPMX T3GATES T3_SRC T3_VEL SEL_LEGACY ADAPT T3_TAG T3_CELLS T3_SEEDX
unset S4QG_DEPTH S4QG_DEPTH_SCALE S4QG_REDUCED S4QG_DIAG S4QG_CHECK_ONLY
export T3_PHASE=1

if [ "$MODE" != "start" ]; then
  for r in $RUNS; do
    case " $ALLRUNS " in *" $r "*) ;; *) echo "unknown id $r ($ALLRUNS)"; exit 2;; esac
  done
fi

now() { date -u +%Y-%m-%dT%H:%M:%SZ; }
ww_of() { echo "${1:1:2}"; }                       # w10q31s -> 10
wr_of() { echo "0.$(ww_of "$1")"; }                # -> 0.10
etawr_of() { echo "1.05,$(wr_of "$1")"; }
law_of() { case "$1" in *b) echo BE;; *) echo simple;; esac; }
fl_of() { case "$1" in *b) echo b;; *) echo s;; esac; }
seed_of() { local s=${1#w??q}; echo "${s%?}"; }    # -> 31 | 101
pop_of() { if [ "$(seed_of "$1")" = "31" ]; then echo ""; else seed_of "$1"; fi; }
tag_of() { echo "c20j0$(fl_of "$1")k$(pop_of "$1")p$(ww_of "$1")"; }
shape_ref_of() { echo "c20j0$(fl_of "$1")k$(pop_of "$1")p15"; }   # stage 4QK
id_ref_of() { echo "c20j0$(fl_of "$1")k$(pop_of "$1")e$(ww_of "$1")"; }
CHECKS="W0 I0"

check_args() {
  local c=$1 r=$2 tag law sd
  tag=$(tag_of "$r"); law=$(law_of "$r"); sd=$(seed_of "$r")
  case "$c" in
    W0) echo "W0 $tag $sd $law $(shape_ref_of "$r") 1.05 $(wr_of "$r")";;
    I0) echo "I0 $tag $sd $law $(id_ref_of "$r") $(wr_of "$r")";;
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

ck_result() {  # check tag -> PASS | NOREF | FAIL | none
  local ln
  if [ -f "$LOG" ] && grep -q " $1 check $2 " "$LOG"; then
    ln=$(grep " $1 check $2 " "$LOG" | tail -n 1)
    if echo "$ln" | grep -q ": PASS"; then echo PASS
    elif echo "$ln" | grep -q ": I0 NO REFERENCE"; then echo NOREF
    else echo FAIL; fi
  else
    echo none
  fi
}

script_of() { if [ "$1" = "9i" ]; then echo calcs/stage9i_finealpha.py; else echo calcs/stage9j_stdext.py; fi; }

run_step() {  # stage id
  local st=$1 r=$2 tag law sd ew s script con rc t0 t1
  tag=$(tag_of "$r"); law=$(law_of "$r"); sd=$(seed_of "$r"); ew=$(etawr_of "$r")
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
  con="data/stage4qm_console_${st}_${tag}_$(date -u +%Y%m%dT%H%M%SZ).txt"
  echo "$(now) start $st run $r tag $tag cell $sd $law weight $(wr_of "$r") T3_ETAWR $ew T3_PHASE 1 wrapper $WRAPPER (console $con)" >> "$LOG"
  t0=$(date -u +%s)
  T3_ETAWR=$ew T3_TAG=$tag T3_CELLS=$sd:$law py -X utf8 "$WRAPPER" "$script" > "$con" 2>&1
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
    line=$(py -X utf8 calcs/stage4qm_checks.py $(check_args "$c" "$r") 2>&1)
    rc=$?
    line=$(printf '%s' "$line" | tr '\r\n' '  ')
    echo "$(now) run $r weight $(wr_of "$r") $line" >> "$LOG"
    if [ "$rc" -ne 0 ] && [ "$(ck_result "$c" "$tag")" != "FAIL" ]; then
      echo "$(now) run $r $c check $tag : FAIL (comparison exit $rc)" >> "$LOG"
    fi
  fi
  res=$(ck_result "$c" "$tag")
  if [ "$res" != "PASS" ] && { [ "$c" != "I0" ] || [ "$res" != "NOREF" ]; }; then
    echo "$(now) $c of run $r tag $tag did not pass; this id stops and is not read" >> "$LOG"
    exit 5
  fi
}

dry_env() {
  local r=$1 tag law sd ew st c
  tag=$(tag_of "$r"); law=$(law_of "$r"); sd=$(seed_of "$r"); ew=$(etawr_of "$r")
  echo "run $r ($law, population $sd, weight $(wr_of "$r"), tag $tag, W0 shapes of $(shape_ref_of "$r"), I0 reference $(id_ref_of "$r")); exported for every step:"
  T3_ETAWR=$ew env | grep -E '^(T3|S4QG)' | sort | sed 's/^/    /'
  for st in 9i 9j; do
    echo "  $st ($(state_of "$st" "$tag" "$law" "$sd")): T3_ETAWR=$ew T3_TAG=$tag T3_CELLS=$sd:$law py -X utf8 $WRAPPER $(script_of "$st")"
    echo "      writes $(txt_of "$st" "$tag"), data/stage${st}_tables_t3${tag}_${sd}_${law}.npz, data/stage${st}_lpp_t3${tag}_${sd}_${law}.npy"
  done
  for c in $CHECKS; do
    echo "  then: py -X utf8 calcs/stage4qm_checks.py $(check_args "$c" "$r")"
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
    lk=""; if [ -d "data/stage4qm_lock_$tag" ]; then lk="   (lock present)"; fi
    echo "id $r ($law $sd, weight $(wr_of "$r"), tag $tag): 9i $(state_of 9i "$tag" "$law" "$sd")   9j $(state_of 9j "$tag" "$law" "$sd")$cks$lk"
  done
  if [ -f "$STOP" ]; then echo "stop file present: $STOP"; fi
  exit 0
fi

if [ "$MODE" = "start" ]; then
  if [ "$RUNS" = "dry" ]; then
    for r in $ALLRUNS; do echo "would launch: nohup bash calcs/stage4qm.sh run $r > /dev/null 2>&1 &   (then 15 s pause)"; done
    exit 0
  fi
  if [ -n "$RUNS" ]; then echo "usage: bash calcs/stage4qm.sh start [dry]"; exit 2; fi
  for r in $ALLRUNS; do
    nohup bash calcs/stage4qm.sh run "$r" > /dev/null 2>&1 &
    echo "launched $r (pid $!)"
    sleep 15
  done
  exit 0
fi

if [ "$MODE" = "run" ]; then
  set -- $RUNS
  if [ "$#" -ne 1 ]; then echo "usage: bash calcs/stage4qm.sh run <one id> ($ALLRUNS)"; exit 2; fi
  r=$1; tag=$(tag_of "$r")
  LOCK="data/stage4qm_lock_$tag"
  if ! mkdir "$LOCK" 2>/dev/null; then
    echo "$(now) run $r tag $tag: lock $LOCK exists; not started" >> "$LOG"
    echo "lock $LOCK exists; not started"
    exit 6
  fi
  trap 'rmdir "$LOCK" 2>/dev/null' EXIT
  echo "$(now) id run: $r tag $tag cell $(seed_of "$r") $(law_of "$r") weight $(wr_of "$r") T3_PHASE 1 (calcs/stage4qm.sh, pid $$)" >> "$LOG"
  run_step 9i "$r"
  run_step 9j "$r"
  for c in $CHECKS; do check "$c" "$r"; done
  echo "$(now) id done: $r tag $tag (calcs/stage4qm.sh)" >> "$LOG"
  exit 0
fi

echo "usage: bash calcs/stage4qm.sh list | dry [ids] | run <one id> | start [dry]   ids: $ALLRUNS"
exit 2
