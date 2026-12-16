#!/usr/bin/env bash
# Stage 4QH (calcs/stage4qh_spec.md, "The runs"): the eccentricity component
# of the stratified model. Each id is one process of the fit pair (9I, then
# 9J) on the JOINT noise grid of stage 4QG, depth term off, EDR3 only;
# nothing in the fit scripts or the 4QG wrappers is changed.
#
#   id     family  cell  T3_ETAWR    KW grid               tag           wrapper
#   w00s   simple  31    1.05,0.00   0.7, 1.0, 1.4         c20j0se00     calcs/stage4qg_run.py
#   w05s   simple  31    1.05,0.05   0.7, 1.0, 1.4         c20j0se05     calcs/stage4qg_run.py
#   w15s   simple  31    1.05,0.15   0.7, 1.0, 1.4         c20j0se15     calcs/stage4qg_run.py
#   w20s   simple  31    1.05,0.20   0.7, 1.0, 1.4         c20j0se20     calcs/stage4qg_run.py
#   w00b   BE      31    1.05,0.00   0.7, 1.0, 1.4         c20j0be00     calcs/stage4qg_run.py
#   w05b   BE      31    1.05,0.05   0.7, 1.0, 1.4         c20j0be05     calcs/stage4qg_run.py
#   w15b   BE      31    1.05,0.15   0.7, 1.0, 1.4         c20j0be15     calcs/stage4qg_run.py
#   w20b   BE      31    1.05,0.20   0.7, 1.0, 1.4         c20j0be20     calcs/stage4qg_run.py
#   p101s  simple  101   1.05,0.10   0.7, 1.0, 1.4         c20j0s101e10  calcs/stage4qg_run.py (T3_SEEDX=101)
#   p101b  BE      101   1.05,0.10   0.7, 1.0, 1.4         c20j0b101e10  calcs/stage4qg_run.py (T3_SEEDX=101)
#   k10s   simple  31    1.05,0.10   0.25, 0.35, 0.5, 0.7  c20j0ske10    calcs/stage4qg_runk.py
#   k10b   BE      31    1.05,0.10   0.25, 0.35, 0.5, 0.7  c20j0bke10    calcs/stage4qh_runk.py
#
# w..: as r0 / r2 of calcs/stage4qg.sh except T3_ETAWR and the tag.
# p101.: as r4 / r5 of calcs/stage4qg.sh except T3_ETAWR (0.10) and the tag.
# k10s: as r8 of calcs/stage4qg_more.sh except T3_ETAWR (0.10) and the tag.
# k10b: as k10s except the family (cell 31:BE), the tag and the wrapper
#   (calcs/stage4qh_runk.py = calcs/stage4qg_runk.py with its tag-prefix
#   refusal widened to accept c20j0bk; nothing else lifted).
#
# Checks after a run (calcs/stage4qh_checks.py), one log line each, PASS or
# FAIL; a FAIL ends the invocation with exit 5:
#   every id   W0  weight and eta as set, keys and shapes of R0 (simple) /
#                  R2 (BE); for k10. with 4 nodes on the wobble axis
#   p101.      P0  arrays free of the weight equal to R4 / R5 (c20j0s101 /
#                  c20j0b101); a stage whose reference is absent is not
#                  compared and does not fail (rerun by hand later:
#                  py -X utf8 calcs/stage4qh_checks.py P0 <tag> 101 <law> <ref>)
#   k10.       K0  tables and log-probability arrays at wobble node 0.7
#                  equal to R6 / R7 (c20j0se10 / c20j0be10) exactly
#
# Several copies run side by side (one id each). Per id: a lock directory
# data/stage4qh_lock_<tag> (mkdir is atomic; removed on exit; a second copy
# of the same id refuses while it exists; after a hard kill remove it by
# hand), its own console file per step, log lines appended with one echo
# each to data/stage4qh.log. A step whose text output exists is skipped; a
# table without its text is PARTIAL and stops that id (nothing overwritten).
# A check already logged for the tag is not repeated. Stop file:
# data/stage4qh.stop (checked before each step).
#
# Run from the repository root:
#   bash calcs/stage4qh.sh list            state of every id
#   bash calcs/stage4qh.sh dry <ids>       environment and commands; runs nothing
#   bash calcs/stage4qh.sh run <id>        one id (9I, 9J, its checks)
# GPU. About 75 to 110 minutes an id (spec); at most eight side by side.
set -u
MODE="${1:-list}"
if [ "$#" -gt 0 ]; then shift; fi
RUNS="$*"
LOG=data/stage4qh.log
STOP=data/stage4qh.stop
ALLRUNS="w00s w05s w15s w20s w00b w05b w15b w20b p101s p101b k10s k10b"

for r in $RUNS; do
  case " $ALLRUNS " in *" $r "*) ;; *) echo "unknown id $r ($ALLRUNS)"; exit 2;; esac
done

# the environment of calcs/stage4qg.sh and calcs/stage4qg_more.sh, line for line
export T3MODE=two T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1
export T3_ETAWR=1.05,0.30
unset T3_ROT T3_FPMX T3GATES T3_SRC T3_VEL SEL_LEGACY ADAPT T3_TAG T3_CELLS T3_SEEDX
unset S4QG_DEPTH S4QG_DEPTH_SCALE S4QG_REDUCED S4QG_DIAG S4QG_CHECK_ONLY

now() { date -u +%Y-%m-%dT%H:%M:%SZ; }

law_of() {  # id -> family
  case "$1" in *b) echo BE;; *) echo simple;; esac
}

seed_of() {  # id -> realization (cell)
  case "$1" in p101*) echo 101;; *) echo 31;; esac
}

w_of() {  # id -> weight of the near-parabolic component
  case "$1" in w00*) echo 0.00;; w05*) echo 0.05;; w15*) echo 0.15;; w20*) echo 0.20;; *) echo 0.10;; esac
}

etawr_of() { echo "1.05,$(w_of "$1")"; }

tag_of() {  # id -> tag
  case "$1" in
    w??s) echo "c20j0se$(w_of "$1" | cut -c3-4)";;
    w??b) echo "c20j0be$(w_of "$1" | cut -c3-4)";;
    p101s) echo c20j0s101e10;; p101b) echo c20j0b101e10;;
    k10s) echo c20j0ske10;; k10b) echo c20j0bke10;;
  esac
}

wrapper_of() {  # id -> wrapper
  case "$1" in k10s) echo calcs/stage4qg_runk.py;; k10b) echo calcs/stage4qh_runk.py;; *) echo calcs/stage4qg_run.py;; esac
}

kwrule_of() { case "$1" in k10*) echo k;; *) echo std;; esac; }

wref_of() {  # id -> reference tag of W0 (cell 31)
  case "$(law_of "$1")" in BE) echo c20j0b;; *) echo c20j0s;; esac
}

pref_of() {  # p101. -> reference tag of P0 (cell 101)
  case "$1" in p101s) echo c20j0s101;; p101b) echo c20j0b101;; esac
}

kref_of() {  # k10. -> reference tag of K0 (cell 31, weight 0.10, standard KW)
  case "$1" in k10s) echo c20j0se10;; k10b) echo c20j0be10;; esac
}

checks_of() {  # id -> its checks, in order
  case "$1" in p101*) echo "W0 P0";; k10*) echo "W0 K0";; *) echo W0;; esac
}

check_args() {  # check id -> arguments of calcs/stage4qh_checks.py
  local c=$1 r=$2 tag law sd
  tag=$(tag_of "$r"); law=$(law_of "$r"); sd=$(seed_of "$r")
  case "$c" in
    W0) echo "W0 $tag $sd $law $(wref_of "$r") 1.05 $(w_of "$r") $(kwrule_of "$r")";;
    P0) echo "P0 $tag $sd $law $(pref_of "$r")";;
    K0) echo "K0 $tag $sd $law $(kref_of "$r")";;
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

run_step() {  # stage id
  local st=$1 r=$2 tag law ew wr sd s script con rc t0 t1
  tag=$(tag_of "$r"); law=$(law_of "$r"); ew=$(etawr_of "$r"); wr=$(wrapper_of "$r"); sd=$(seed_of "$r")
  s=$(state_of "$st" "$tag" "$law" "$sd")
  if [ "$s" = "done" ]; then
    return 0
  fi
  if [ "$s" = "partial" ]; then
    echo "$(now) PARTIAL $st run $r tag $tag cell $sd $law weight $(w_of "$r"): table without text; this id stops (inspect by hand)" >> "$LOG"
    exit 3
  fi
  if [ -f "$STOP" ]; then
    echo "$(now) stop file found before $st run $r tag $tag; this id stops" >> "$LOG"
    exit 0
  fi
  if [ "$st" = "9i" ]; then script=calcs/stage9i_finealpha.py
  else script=calcs/stage9j_stdext.py; fi
  con="data/stage4qh_console_${st}_${tag}_$(date -u +%Y%m%dT%H%M%SZ).txt"
  echo "$(now) start $st run $r tag $tag cell $sd $law depth 0 weight $(w_of "$r") T3_ETAWR $ew wrapper $wr (console $con)" >> "$LOG"
  t0=$(date -u +%s)
  if [ "$sd" != "31" ]; then
    T3_ETAWR=$ew T3_TAG=$tag T3_CELLS=$sd:$law T3_SEEDX=$sd py -X utf8 "$wr" "$script" > "$con" 2>&1
  else
    T3_ETAWR=$ew T3_TAG=$tag T3_CELLS=$sd:$law py -X utf8 "$wr" "$script" > "$con" 2>&1
  fi
  rc=$?
  t1=$(date -u +%s)
  echo "$(now) end $st run $r tag $tag cell $sd $law depth 0 weight $(w_of "$r") exit $rc; duration $(( (t1 - t0) / 60 )) min $(( (t1 - t0) % 60 )) s" >> "$LOG"
  if [ "$rc" -ne 0 ]; then
    exit "$rc"
  fi
  if grep -q "GATES FAILED" "$(txt_of "$st" "$tag")"; then
    echo "$(now) GATES FAILED in $(txt_of "$st" "$tag"); this id stops" >> "$LOG"
    exit 4
  fi
}

check() {  # check id; once per tag; a FAIL ends with exit 5
  local c=$1 r=$2 tag line rc res
  tag=$(tag_of "$r")
  if [ "$(ck_result "$c" "$tag")" = "none" ]; then
    line=$(py -X utf8 calcs/stage4qh_checks.py $(check_args "$c" "$r") 2>&1)
    rc=$?
    line=$(printf '%s' "$line" | tr '\r\n' '  ')
    echo "$(now) run $r weight $(w_of "$r") $line" >> "$LOG"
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
  local r=$1 tag law ew wr sd st script extra c
  tag=$(tag_of "$r"); law=$(law_of "$r"); ew=$(etawr_of "$r"); wr=$(wrapper_of "$r"); sd=$(seed_of "$r")
  extra=""; if [ "$sd" != "31" ]; then extra="T3_SEEDX=$sd "; fi
  echo "run $r ($law, realization $sd, depth term 0, weight $(w_of "$r"), tag $tag); exported for every step:"
  T3_ETAWR=$ew env | grep -E '^(T3|S4QG)' | sort | sed 's/^/    /'
  for st in 9i 9j; do
    if [ "$st" = "9i" ]; then script=calcs/stage9i_finealpha.py
    else script=calcs/stage9j_stdext.py; fi
    echo "  $st ($(state_of "$st" "$tag" "$law" "$sd")): ${extra}T3_TAG=$tag T3_CELLS=$sd:$law py -X utf8 $wr $script"
    echo "      writes $(txt_of "$st" "$tag"), data/stage${st}_tables_t3${tag}_${sd}_${law}.npz, data/stage${st}_lpp_t3${tag}_${sd}_${law}.npy"
  done
  for c in $(checks_of "$r"); do
    echo "  then: py -X utf8 calcs/stage4qh_checks.py $(check_args "$c" "$r")"
  done
}

if [ "$MODE" = "dry" ]; then
  if [ -z "$RUNS" ]; then echo "usage: bash calcs/stage4qh.sh dry <ids> ($ALLRUNS)"; exit 2; fi
  for r in $RUNS; do dry_env "$r"; done
  exit 0
fi

if [ "$MODE" = "list" ]; then
  for r in $ALLRUNS; do
    tag=$(tag_of "$r"); law=$(law_of "$r"); sd=$(seed_of "$r")
    cks=""
    for c in $(checks_of "$r"); do cks="$cks   $c: $(ck_result "$c" "$tag")"; done
    lk=""; if [ -d "data/stage4qh_lock_$tag" ]; then lk="   (lock present)"; fi
    echo "id $r ($law $sd, T3_ETAWR $(etawr_of "$r"), $(wrapper_of "$r"), tag $tag): 9i $(state_of 9i "$tag" "$law" "$sd")   9j $(state_of 9j "$tag" "$law" "$sd")$cks$lk"
  done
  if [ -f "$STOP" ]; then echo "stop file present: $STOP"; fi
  exit 0
fi

if [ "$MODE" = "run" ]; then
  set -- $RUNS
  if [ "$#" -ne 1 ]; then echo "usage: bash calcs/stage4qh.sh run <one id> ($ALLRUNS)"; exit 2; fi
  r=$1; tag=$(tag_of "$r")
  LOCK="data/stage4qh_lock_$tag"
  if ! mkdir "$LOCK" 2>/dev/null; then
    echo "$(now) run $r tag $tag: lock $LOCK exists (another copy running, or left by a hard kill); not started" >> "$LOG"
    echo "lock $LOCK exists; not started"
    exit 6
  fi
  trap 'rmdir "$LOCK" 2>/dev/null' EXIT
  echo "$(now) id run: $r tag $tag cell $(seed_of "$r") $(law_of "$r") weight $(w_of "$r") (calcs/stage4qh.sh, pid $$)" >> "$LOG"
  run_step 9i "$r"
  run_step 9j "$r"
  for c in $(checks_of "$r"); do check "$c" "$r"; done
  echo "$(now) id done: $r tag $tag (calcs/stage4qh.sh)" >> "$LOG"
  exit 0
fi

echo "usage: bash calcs/stage4qh.sh list | dry <ids> | run <one id>   ids: $ALLRUNS"
exit 2
