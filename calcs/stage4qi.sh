#!/usr/bin/env bash
# Stage 4QI (calcs/stage4qi_spec.md, "The runs"): six model populations, both
# families, at the eccentricity weight 0.15 with the wobble factor free on
# the nodes 0.25, 0.35, 0.5, 0.7. Each id is one process of the fit pair (9I,
# then 9J) on the JOINT noise grid of stage 4QG, depth term off, EDR3 only;
# nothing in the fit scripts or the wrappers is changed. Every id is k10s /
# k10b of calcs/stage4qh.sh except T3_ETAWR (1.05,0.15), the tag, the cell
# and, for populations 202 to 505, T3_SEEDX.
#
#   id     family  cell  T3_SEEDX  tag             wrapper
#   i31s   simple  31    -         c20j0ske15      calcs/stage4qg_runk.py
#   i101s  simple  101   -         c20j0sk101e15   calcs/stage4qg_runk.py
#   i202s  simple  202   202       c20j0sk202e15   calcs/stage4qg_runk.py
#   i303s  simple  303   303       c20j0sk303e15   calcs/stage4qg_runk.py
#   i404s  simple  404   404       c20j0sk404e15   calcs/stage4qg_runk.py
#   i505s  simple  505   505       c20j0sk505e15   calcs/stage4qg_runk.py
#   i31b   BE      31    -         c20j0bke15      calcs/stage4qh_runk.py
#   i101b  BE      101   -         c20j0bk101e15   calcs/stage4qh_runk.py
#   i202b .. i505b  as the simple ones, tag c20j0bk<pop>e15, calcs/stage4qh_runk.py
#
# Populations 31 and 101 are the fit scripts' own SEEDS = (31, 101) and are
# selected by T3_CELLS alone. For 202 to 505 BOTH switches are needed:
# T3_SEEDX=<pop> appends the population to SEEDS (stage9i_finealpha.py
# L116-120, L267-269; stage9j_stdext.py L99-103, L251-253; it asserts
# T3MODE=two and T3_ETAWR), and T3_CELLS=<pop>:<law> keeps that one cell
# (9I L841-847, 9J L758-764); with T3_CELLS alone the loop over SEEDS never
# meets the population. Output names: data/stage9{i,j}_tables_t3<tag>_<pop>_<law>.npz,
# data/stage9{i,j}_lpp_t3<tag>_<pop>_<law>.npy, data/stage9i_finealpha_t3<tag>.txt,
# data/stage9j_stdext_t3<tag>.txt.
#
# Checks after a run (calcs/stage4qi_checks.py), one log line each, PASS or
# FAIL; a FAIL ends the invocation with exit 5:
#   every id   W0  eta 1.05 and weight 0.15, keys and shapes of k10s / k10b
#                  (c20j0ske10 / c20j0bke10; 4 wobble nodes there and here)
#   i31.       K0  tables and log-probability arrays at the wobble node 0.7
#                  equal to c20j0se15 / c20j0be15 (node 0.7 = index 0) exactly
#   others     P0  arrays free of population and weight (A_FINE, A_EXT, LNPI,
#                  FPM, SQ, D2) equal to c20j0ske10 / c20j0bke10 exactly
#              S0  model tables (STD, SYN, STDX, lpp) differ from those of
#                  i31. of this stage; if that run is not done at check time:
#                  REFERENCE ABSENT (not a failure; a later `run <id>` of the
#                  finished id repeats S0 only, its steps being done)
#
# Several copies run side by side (one id each). Per id: a lock directory
# data/stage4qi_lock_<tag> (mkdir is atomic; removed on exit; a second copy
# of the same id refuses while it exists; after a hard kill remove it by
# hand), its own console file per step, log lines appended with one echo
# each to data/stage4qi.log. A step whose text output exists is skipped; a
# table without its text is PARTIAL and stops that id (nothing overwritten).
# A check already logged for the tag is not repeated (S0 after REFERENCE
# ABSENT is). Stop file: data/stage4qi.stop (checked before each step).
#
# Run from the repository root:
#   bash calcs/stage4qi.sh list            state of every id
#   bash calcs/stage4qi.sh dry <ids>       environment and commands; runs nothing
#   bash calcs/stage4qi.sh run <id>        one id (9I, 9J, its checks)
# GPU. About two hours an id when twelve run together (spec).
set -u
MODE="${1:-list}"
if [ "$#" -gt 0 ]; then shift; fi
RUNS="$*"
LOG=data/stage4qi.log
STOP=data/stage4qi.stop
ALLRUNS="i31s i101s i202s i303s i404s i505s i31b i101b i202b i303b i404b i505b"

for r in $RUNS; do
  case " $ALLRUNS " in *" $r "*) ;; *) echo "unknown id $r ($ALLRUNS)"; exit 2;; esac
done

# the environment of calcs/stage4qh.sh, line for line
export T3MODE=two T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1
export T3_ETAWR=1.05,0.30
unset T3_ROT T3_FPMX T3GATES T3_SRC T3_VEL SEL_LEGACY ADAPT T3_TAG T3_CELLS T3_SEEDX
unset S4QG_DEPTH S4QG_DEPTH_SCALE S4QG_REDUCED S4QG_DIAG S4QG_CHECK_ONLY

WR=0.15
ETAWR="1.05,$WR"

now() { date -u +%Y-%m-%dT%H:%M:%SZ; }

law_of() {  # id -> family
  case "$1" in *b) echo BE;; *) echo simple;; esac
}

seed_of() {  # id -> model population (cell)
  local s=${1#i}; echo "${s%?}"
}

fl_of() {  # id -> family letter
  case "$1" in *b) echo b;; *) echo s;; esac
}

tag_of() {  # id -> tag
  local sd; sd=$(seed_of "$1")
  if [ "$sd" = "31" ]; then echo "c20j0$(fl_of "$1")ke15"
  else echo "c20j0$(fl_of "$1")k${sd}e15"; fi
}

wrapper_of() {  # id -> wrapper (as k10s / k10b)
  case "$1" in *b) echo calcs/stage4qh_runk.py;; *) echo calcs/stage4qg_runk.py;; esac
}

seedx_of() {  # id -> T3_SEEDX value, empty for the scripts' own 31 and 101
  case "$(seed_of "$1")" in 31|101) echo "";; *) seed_of "$1";; esac
}

kref_of() { echo "c20j0$(fl_of "$1")e15"; }    # K0: 4QH weight 0.15, standard KW
pref_of() { echo "c20j0$(fl_of "$1")ke10"; }   # W0 / P0: 4QH k10s / k10b
sref_of() { echo "i31$(fl_of "$1")"; }         # S0: population 31 of this stage

checks_of() {
  if [ "$(seed_of "$1")" = "31" ]; then echo "W0 K0"; else echo "W0 P0 S0"; fi
}

check_args() {  # check id -> arguments of calcs/stage4qi_checks.py
  local c=$1 r=$2 tag law sd
  tag=$(tag_of "$r"); law=$(law_of "$r"); sd=$(seed_of "$r")
  case "$c" in
    W0) echo "W0 $tag $sd $law $(pref_of "$r") 1.05 $WR";;
    K0) echo "K0 $tag $sd $law $(kref_of "$r")";;
    P0) echo "P0 $tag $sd $law $(pref_of "$r")";;
    S0) echo "S0 $tag $sd $law $(tag_of "$(sref_of "$r")")";;
  esac
}

txt_of() {  # stage tag -> text output of the fit script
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

ck_result() {  # check tag -> PASS | FAIL | ABSENT | none (the last line of that check and tag)
  local ln
  if [ -f "$LOG" ] && grep -q " $1 check $2 " "$LOG"; then
    ln=$(grep " $1 check $2 " "$LOG" | tail -n 1)
    if echo "$ln" | grep -q ": PASS"; then echo PASS
    elif echo "$ln" | grep -q ": REFERENCE ABSENT"; then echo ABSENT
    else echo FAIL; fi
  else
    echo none
  fi
}

env_prefix() {  # id -> the per-step environment, as written in the command
  local r=$1 sx
  sx=$(seedx_of "$r")
  if [ -n "$sx" ]; then echo "T3_ETAWR=$ETAWR T3_TAG=$(tag_of "$r") T3_CELLS=$(seed_of "$r"):$(law_of "$r") T3_SEEDX=$sx"
  else echo "T3_ETAWR=$ETAWR T3_TAG=$(tag_of "$r") T3_CELLS=$(seed_of "$r"):$(law_of "$r")"; fi
}

run_step() {  # stage id
  local st=$1 r=$2 tag law wr sd sx s script con rc t0 t1
  tag=$(tag_of "$r"); law=$(law_of "$r"); wr=$(wrapper_of "$r"); sd=$(seed_of "$r"); sx=$(seedx_of "$r")
  s=$(state_of "$st" "$tag" "$law" "$sd")
  if [ "$s" = "done" ]; then
    return 0
  fi
  if [ "$s" = "partial" ]; then
    echo "$(now) PARTIAL $st run $r tag $tag cell $sd $law weight $WR: table without text; this id stops (inspect by hand)" >> "$LOG"
    exit 3
  fi
  if [ -f "$STOP" ]; then
    echo "$(now) stop file found before $st run $r tag $tag; this id stops" >> "$LOG"
    exit 0
  fi
  if [ "$st" = "9i" ]; then script=calcs/stage9i_finealpha.py
  else script=calcs/stage9j_stdext.py; fi
  con="data/stage4qi_console_${st}_${tag}_$(date -u +%Y%m%dT%H%M%SZ).txt"
  echo "$(now) start $st run $r tag $tag cell $sd $law depth 0 weight $WR T3_ETAWR $ETAWR T3_SEEDX ${sx:-unset} wrapper $wr (console $con)" >> "$LOG"
  t0=$(date -u +%s)
  if [ -n "$sx" ]; then
    T3_ETAWR=$ETAWR T3_TAG=$tag T3_CELLS=$sd:$law T3_SEEDX=$sx py -X utf8 "$wr" "$script" > "$con" 2>&1
  else
    T3_ETAWR=$ETAWR T3_TAG=$tag T3_CELLS=$sd:$law py -X utf8 "$wr" "$script" > "$con" 2>&1
  fi
  rc=$?
  t1=$(date -u +%s)
  echo "$(now) end $st run $r tag $tag cell $sd $law depth 0 weight $WR exit $rc; duration $(( (t1 - t0) / 60 )) min $(( (t1 - t0) % 60 )) s" >> "$LOG"
  if [ "$rc" -ne 0 ]; then
    exit "$rc"
  fi
  if grep -q "GATES FAILED" "$(txt_of "$st" "$tag")"; then
    echo "$(now) GATES FAILED in $(txt_of "$st" "$tag"); this id stops" >> "$LOG"
    exit 4
  fi
}

check() {  # check id; once per tag (S0 again after REFERENCE ABSENT); a FAIL ends with exit 5
  local c=$1 r=$2 tag line rc res prev
  tag=$(tag_of "$r")
  prev=$(ck_result "$c" "$tag")
  if [ "$prev" = "none" ] || { [ "$c" = "S0" ] && [ "$prev" = "ABSENT" ]; }; then
    line=$(py -X utf8 calcs/stage4qi_checks.py $(check_args "$c" "$r") 2>&1)
    rc=$?
    line=$(printf '%s' "$line" | tr '\r\n' '  ')
    echo "$(now) run $r weight $WR $line" >> "$LOG"
    if [ "$rc" -ne 0 ] && [ "$(ck_result "$c" "$tag")" != "FAIL" ]; then
      echo "$(now) run $r $c check $tag : FAIL (comparison exit $rc)" >> "$LOG"
    fi
  fi
  res=$(ck_result "$c" "$tag")
  if [ "$res" != "PASS" ] && [ "$res" != "ABSENT" ]; then
    echo "$(now) $c of run $r tag $tag did not pass; this id stops" >> "$LOG"
    exit 5
  fi
}

dry_env() {  # id -> the environment and commands of its steps, printed only
  local r=$1 tag law wr sd st script c
  tag=$(tag_of "$r"); law=$(law_of "$r"); wr=$(wrapper_of "$r"); sd=$(seed_of "$r")
  echo "run $r ($law, population $sd, depth term 0, weight $WR, tag $tag); exported for every step:"
  T3_ETAWR=$ETAWR env | grep -E '^(T3|S4QG)' | sort | sed 's/^/    /'
  for st in 9i 9j; do
    if [ "$st" = "9i" ]; then script=calcs/stage9i_finealpha.py
    else script=calcs/stage9j_stdext.py; fi
    echo "  $st ($(state_of "$st" "$tag" "$law" "$sd")): $(env_prefix "$r") py -X utf8 $wr $script"
    echo "      writes $(txt_of "$st" "$tag"), data/stage${st}_tables_t3${tag}_${sd}_${law}.npz, data/stage${st}_lpp_t3${tag}_${sd}_${law}.npy"
  done
  for c in $(checks_of "$r"); do
    echo "  then: py -X utf8 calcs/stage4qi_checks.py $(check_args "$c" "$r")"
  done
}

if [ "$MODE" = "dry" ]; then
  if [ -z "$RUNS" ]; then echo "usage: bash calcs/stage4qi.sh dry <ids> ($ALLRUNS)"; exit 2; fi
  for r in $RUNS; do dry_env "$r"; done
  exit 0
fi

if [ "$MODE" = "list" ]; then
  for r in $ALLRUNS; do
    tag=$(tag_of "$r"); law=$(law_of "$r"); sd=$(seed_of "$r")
    cks=""
    for c in $(checks_of "$r"); do cks="$cks   $c: $(ck_result "$c" "$tag")"; done
    lk=""; if [ -d "data/stage4qi_lock_$tag" ]; then lk="   (lock present)"; fi
    echo "id $r ($law $sd, T3_ETAWR $ETAWR, T3_SEEDX $(seedx_of "$r" | sed 's/^$/unset/'), $(wrapper_of "$r"), tag $tag): 9i $(state_of 9i "$tag" "$law" "$sd")   9j $(state_of 9j "$tag" "$law" "$sd")$cks$lk"
  done
  if [ -f "$STOP" ]; then echo "stop file present: $STOP"; fi
  exit 0
fi

if [ "$MODE" = "run" ]; then
  set -- $RUNS
  if [ "$#" -ne 1 ]; then echo "usage: bash calcs/stage4qi.sh run <one id> ($ALLRUNS)"; exit 2; fi
  r=$1; tag=$(tag_of "$r")
  LOCK="data/stage4qi_lock_$tag"
  if ! mkdir "$LOCK" 2>/dev/null; then
    echo "$(now) run $r tag $tag: lock $LOCK exists (another copy running, or left by a hard kill); not started" >> "$LOG"
    echo "lock $LOCK exists; not started"
    exit 6
  fi
  trap 'rmdir "$LOCK" 2>/dev/null' EXIT
  echo "$(now) id run: $r tag $tag cell $(seed_of "$r") $(law_of "$r") weight $WR (calcs/stage4qi.sh, pid $$)" >> "$LOG"
  run_step 9i "$r"
  run_step 9j "$r"
  for c in $(checks_of "$r"); do check "$c" "$r"; done
  echo "$(now) id done: $r tag $tag (calcs/stage4qi.sh)" >> "$LOG"
  exit 0
fi

echo "usage: bash calcs/stage4qi.sh list | dry <ids> | run <one id>   ids: $ALLRUNS"
exit 2
