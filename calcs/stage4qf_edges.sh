#!/usr/bin/env bash
# Stage 4QF, part D (calcs/stage4qf_spec.md, the dated addition "Part D"):
# the stratified fits of Paper 1 (stages 9I and 9J) for realization 31 of
# both families with ONE nuisance axis extended by two nodes beyond its end,
# everything else as in tag c20 (configuration of calcs/stage4qf_realizations.sh,
# eccentricity cell pinned with T3_ETAWR=1.05,0.30):
#   kw   wobble scale factor  + 0.35, 0.5   (calcs/stage4qf_edges_run.py kw)
#   fpm  noise factor         + 3.6, 4.2    (the scripts' switch T3_FPMX)
#   ws   second noise width   + 0.07, 0.10  (calcs/stage4qf_edges_run.py ws)
#   ff   share of unbound     + 0.0, 0.02   (calcs/stage4qf_edges_run.py ff)
# Order: kw, fpm, ws, ff; within an axis: simple 31 (9I, 9J), the IDENTITY
# step (calcs/stage4qf_edges_identity.py: the extended tables restricted to
# the old nodes against tag c20, exactly 0; on FAIL the queue stops), then
# BE 31 (9I, 9J). One tag per axis and cell: c20<axis>31s, c20<axis>31b.
#
# A step is done when its text exists (written last by the fit script); a
# step whose table exists without its text stops the queue (PARTIAL: inspect
# by hand, nothing is overwritten). Every step logs its start, end, exit code
# and duration in minutes (the rate per axis is on record).
#
# Run from the repository root:
#   bash calcs/stage4qf_edges.sh list                 state of every step
#   bash calcs/stage4qf_edges.sh run                  all four axes
#   bash calcs/stage4qf_edges.sh run kw fpm           the named axes only
# Stop between steps: create data/stage4qf_edges.stop
# GPU. Expected about 45-60 min per cell and axis (see the report of part D).
set -u
MODE="${1:-list}"
if [ "$#" -gt 0 ]; then shift; fi
AXES="$*"
if [ -z "$AXES" ]; then AXES="kw fpm ws ff"; fi
for a in $AXES; do
  case "$a" in kw|fpm|ws|ff) ;; *) echo "unknown axis $a (kw fpm ws ff)"; exit 2;; esac
done
LOG=data/stage4qf_edges.log
STOP=data/stage4qf_edges.stop
SEED=31

export T3MODE=two T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1
export T3_ETAWR=1.05,0.30
unset T3_ROT T3_FPMX T3GATES T3_SRC T3_VEL SEL_LEGACY ADAPT T3_TAG T3_CELLS T3_SEEDX

now() { date -u +%Y-%m-%dT%H:%M:%SZ; }

lawtag() {  # law -> one letter of the tag
  if [ "$1" = "simple" ]; then echo s; else echo b; fi
}

tag_of() {  # axis law -> tag
  echo "c20$1${SEED}$(lawtag "$2")"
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

run_step() {  # stage axis law
  local st=$1 ax=$2 law=$3 tag s script con rc t0 t1
  tag=$(tag_of "$ax" "$law")
  s=$(state_of "$st" "$tag" "$law")
  if [ "$s" = "done" ]; then
    return 0
  fi
  if [ "$s" = "partial" ]; then
    echo "$(now) PARTIAL $st tag $tag cell $SEED $law: table without text; queue stops (inspect by hand)" >> "$LOG"
    exit 3
  fi
  if [ -f "$STOP" ]; then
    echo "$(now) stop file found before $st tag $tag cell $SEED $law; queue stops" >> "$LOG"
    exit 0
  fi
  if [ "$st" = "9i" ]; then script=calcs/stage9i_finealpha.py
  else script=calcs/stage9j_stdext.py; fi
  con="data/stage4qf_console_${st}_${tag}_$(date -u +%Y%m%dT%H%M%SZ).txt"
  echo "$(now) start $st axis $ax tag $tag cell $SEED $law (console $con)" >> "$LOG"
  t0=$(date -u +%s)
  if [ "$ax" = "fpm" ]; then
    T3_TAG=$tag T3_CELLS=$SEED:$law T3_FPMX=3.6,4.2 py -X utf8 "$script" > "$con" 2>&1
  else
    T3_TAG=$tag T3_CELLS=$SEED:$law py -X utf8 calcs/stage4qf_edges_run.py "$ax" "$script" > "$con" 2>&1
  fi
  rc=$?
  t1=$(date -u +%s)
  echo "$(now) end $st axis $ax tag $tag cell $SEED $law exit $rc; duration $(( (t1 - t0) / 60 )) min $(( (t1 - t0) % 60 )) s" >> "$LOG"
  if [ "$rc" -ne 0 ]; then
    exit "$rc"
  fi
  if grep -q "GATES FAILED" "$(txt_of "$st" "$tag")"; then
    echo "$(now) GATES FAILED in $(txt_of "$st" "$tag"); queue stops" >> "$LOG"
    exit 4
  fi
}

id_result() {  # axis -> PASS | FAIL | none (the last identity line of that axis)
  local tag
  tag=$(tag_of "$1" simple)
  if [ -f "$LOG" ] && grep -q "identity $tag axis $1" "$LOG"; then
    if grep "identity $tag axis $1" "$LOG" | tail -n 1 | grep -q ": PASS"; then
      echo PASS
    else
      echo FAIL
    fi
  else
    echo none
  fi
}

identity() {  # axis
  local ax=$1 tag line rc
  tag=$(tag_of "$ax" simple)
  if [ "$(id_result "$ax")" = "none" ]; then
    line=$(py -X utf8 calcs/stage4qf_edges_identity.py "$tag" "$ax" "$SEED" simple 2>&1)
    rc=$?
    echo "$(now) $line" >> "$LOG"
    if [ "$rc" -ne 0 ] && [ "$(id_result "$ax")" != "FAIL" ]; then
      echo "$(now) identity $tag axis $ax (old nodes) vs c20 cell $SEED simple: FAIL (comparison exit $rc)" >> "$LOG"
    fi
  fi
  if [ "$(id_result "$ax")" != "PASS" ]; then
    echo "$(now) identity of axis $ax did not pass; queue stops" >> "$LOG"
    exit 5
  fi
}

if [ "$MODE" = "list" ]; then
  for ax in $AXES; do
    ts=$(tag_of "$ax" simple); tb=$(tag_of "$ax" BE)
    echo "axis $ax: simple $SEED (tag $ts): 9i $(state_of 9i "$ts" simple)   9j $(state_of 9j "$ts" simple)   identity: $(id_result "$ax")"
    echo "        BE $SEED (tag $tb): 9i $(state_of 9i "$tb" BE)   9j $(state_of 9j "$tb" BE)"
  done
  if [ -f "$STOP" ]; then echo "stop file present: $STOP"; fi
  if [ -f "$LOG" ]; then echo "durations so far:"; grep "duration" "$LOG" | sed 's/^/  /'; fi
  exit 0
fi

if [ "$MODE" = "run" ]; then
  echo "$(now) queue run axes: $AXES" >> "$LOG"
  for ax in $AXES; do
    run_step 9i "$ax" simple
    run_step 9j "$ax" simple
    identity "$ax"
    run_step 9i "$ax" BE
    run_step 9j "$ax" BE
  done
  echo "$(now) queue done (axes: $AXES)" >> "$LOG"
  exit 0
fi

echo "usage: bash calcs/stage4qf_edges.sh list|run [kw] [fpm] [ws] [ff]"
exit 2
