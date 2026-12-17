#!/usr/bin/env bash
# WB1 (design note private/t3_prep/wb1_build_design_1217.md): the queue of
# the model tables, through calcs/dr4_wb1_run.py (9I only, amplitude nodes
# 0 and 1). Nothing here reads a DR4 file or a velocity of a candidate pair.
#
# Ids:
#   ident        THE IDENTITY RUN: EDR3 clean strata (Paper 1's pairs), the
#                environment of stage 4QK, population 31, BE, weight 0.15,
#                WB1_NODES=0,1, every other switch at its default; checked
#                by `py -X utf8 calcs/dr4_wb1_checks.py identity wb1id31`
#                against c20j0bkp15. Also the timed run (minutes per node).
#   sa, sb       candidate list, stand-ins a and b, population 31, stored BE
#                table, weight 0.15, depth dev: the check that the tables do
#                not depend on the data side (checks.py standin wb1sa31
#                wb1sb31); timed in the candidate configuration
#   f<H>w<W>p<P> THE FORECAST SET (36 ids): H in 674 730 (WB1_TABLE
#                data/efe_boost_be_h<H>.npy), W in 10 15 20 (weight
#                0.<W>), P in 31 101 202 303 404 505; candidate list,
#                stand-in a, depth dev, nodes 0 and 1, rho nested, T_OBS
#                5.28 yr, DT 1.43 yr, selection-side inflation 3.0,
#                sigma_O = forecast DR4 errors, joint noise grid.
#   g<H>w<W>p<P> THE QUICK FORECAST ON THE V4 LIST (36 ids): exactly the
#                configuration of the f ids with WB1_LIST=v4
#                (data/dr4_t3b_sample_candidates_v4.csv, 38,772 pairs);
#                tags wb1g...
#   h<H>w<W>r<R>p<P>  THE FULL CONFIGURATION of the draft registration
#                (private/t3_prep/dr4_prereg_draft2_1217.md Section 4), NOT
#                to be started by a helper: v4 list, nodes 0, 0.8 and 1, the
#                companion grid 0.05 apart from 0 to 0.50 (WB1_FCOMP=fine,
#                0.70 kept), rho R in n (nested), 0, 1; noise factor grid
#                0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0, 8.4 in units of
#                the candidates' own errors (WB1_FPMLOW=0.9,
#                WB1_FPMX=4.2,6.0,8.4); 108 ids; tags wb1h...
#
#   bash calcs/dr4_wb1.sh list              state of every id
#   bash calcs/dr4_wb1.sh dry [ids]         environment, commands, the count
#                                           and the wall-clock estimate; runs
#                                           nothing
#   bash calcs/dr4_wb1.sh run <id>          one id (9I, then nothing else)
#   WB1_QUEUE_GO=1 bash calcs/dr4_wb1.sh start [N]
#                                           the 36 forecast ids, at most N
#                                           (default 12) side by side
#   WB1_QUEUE_GO=1 bash calcs/dr4_wb1.sh startv4 [N]    the 36 g ids
#   WB1_QUEUE_GO=1 WB1_FULL_GO=1 bash calcs/dr4_wb1.sh startfull [N]
#                                           the 108 h ids (author's go only)
#   bash calcs/dr4_wb1.sh dryv4 | dryfull   listing and estimate of a set
# Log data/dr4_wb1.log; stop file data/dr4_wb1.stop (checked before each id).
set -u
MODE="${1:-list}"
if [ "$#" -gt 0 ]; then shift; fi
ARGS="$*"
LOG=data/dr4_wb1.log
STOP=data/dr4_wb1.stop
WRAPPER=calcs/dr4_wb1_run.py
POPS="31 101 202 303 404 505"
WTS="10 15 20"
HS="674 730"
# minutes per run of two nodes, from the timed run (set after it; see dry)
MIN_PER_RUN_ALONE="${WB1_MIN_PER_RUN:-unmeasured}"

FORECAST=""
for h in $HS; do for w in $WTS; do for p in $POPS; do
  FORECAST="$FORECAST f${h}w${w}p${p}"
done; done; done
V4=""
for h in $HS; do for w in $WTS; do for p in $POPS; do
  V4="$V4 g${h}w${w}p${p}"
done; done; done
FULL=""
for h in $HS; do for w in $WTS; do for r in n 0 1; do for p in $POPS; do
  FULL="$FULL h${h}w${w}r${r}p${p}"
done; done; done; done
ALL="ident sa sb$FORECAST$V4$FULL"

now() { date -u +%Y-%m-%dT%H:%M:%SZ; }

clear_env() {
  for v in $(env | grep -oE '^(T3[A-Z_]*|WB1_[A-Z_]*|S4QG_[A-Z_]*|SEL_LEGACY|ADAPT)=' | tr -d '='); do
    unset "$v"
  done
}

# sets the environment of an id and the variables TAG, POP
set_env() {
  local id=$1
  clear_env
  export T3MODE=two T3_PHASE=1
  case "$id" in
    ident)
      export T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1
      export T3_ETAWR=1.05,0.15 T3_CELLS=31:BE WB1_NODES=0,1
      TAG=wb1id31; POP=31;;
    sa|sb)
      export T3_TOBS=5.28 T3_DT=1.43 T3_RHO=nested T3_FPMSEL=3.0 T3_SIGO=table
      export T3_ETAWR=1.05,0.15 T3_CELLS=31:BE WB1_NODES=0,1
      export WB1_SAMPLE=cand WB1_STANDIN=${id#s} WB1_DEPTH=dev
      TAG=wb1${id}31; POP=31;;
    f*|g*)
      local h w p k
      k=${id:0:1}
      h=${id#?}; h=${h%%w*}
      w=${id#*w}; w=${w%%p*}
      p=${id##*p}
      export T3_TOBS=5.28 T3_DT=1.43 T3_RHO=nested T3_FPMSEL=3.0 T3_SIGO=table
      export T3_ETAWR=1.05,0.$w T3_CELLS=$p:BE WB1_NODES=0,1
      export WB1_SAMPLE=cand WB1_STANDIN=a WB1_DEPTH=dev
      export WB1_TABLE=data/efe_boost_be_h$h.npy
      if [ "$k" = "g" ]; then export WB1_LIST=v4; fi
      if [ "$p" != "31" ] && [ "$p" != "101" ]; then export T3_SEEDX=$p; fi
      TAG=wb1${k}${h}w${w}p${p}; POP=$p;;
    h*)
      local h w r p rho
      h=${id#h}; h=${h%%w*}
      w=${id#*w}; w=${w%%r*}
      r=${id#*r}; r=${r%%p*}
      p=${id##*p}
      case "$r" in n) rho=nested;; 0) rho=0;; 1) rho=1;; *) echo "bad rho in $id"; exit 2;; esac
      export T3_TOBS=5.28 T3_DT=1.43 T3_RHO=$rho T3_FPMSEL=3.0 T3_SIGO=table
      export T3_ETAWR=1.05,0.$w T3_CELLS=$p:BE WB1_NODES=0,0.8,1
      export WB1_SAMPLE=cand WB1_STANDIN=a WB1_DEPTH=dev WB1_FCOMP=fine
      export WB1_FPMX=4.2,6.0,8.4 WB1_FPMLOW=0.9
      export WB1_TABLE=data/efe_boost_be_h$h.npy WB1_LIST=v4
      if [ "$p" != "31" ] && [ "$p" != "101" ]; then export T3_SEEDX=$p; fi
      TAG=wb1h${h}w${w}r${r}p${p}; POP=$p;;
    *) echo "unknown id $id"; exit 2;;
  esac
}

state_of() {
  if [ -f "data/stage9i_finealpha_t3$1.txt" ]; then echo done
  elif ls data/stage9i_tables_t3$1_* > /dev/null 2>&1; then echo partial
  else echo todo; fi
}

run_one() {
  local id=$1 con rc t0 t1 s
  set_env "$id"
  s=$(state_of "$TAG")
  if [ "$s" = "done" ]; then return 0; fi
  if [ "$s" = "partial" ]; then
    echo "$(now) PARTIAL $id tag $TAG: tables without text; stops (inspect by hand)" >> "$LOG"; return 3
  fi
  if [ -f "$STOP" ]; then echo "$(now) stop file before $id" >> "$LOG"; return 0; fi
  if [ -n "${WB1_TABLE:-}" ] && [ ! -f "$WB1_TABLE" ]; then
    echo "$(now) $id: boost table $WB1_TABLE missing; not started" >> "$LOG"; return 4
  fi
  con="data/dr4_wb1_console_${TAG}_$(date -u +%Y%m%dT%H%M%SZ).txt"
  echo "$(now) start $id tag $TAG ($(env | grep -E '^(T3|WB1_)' | sort | tr '\n' ' '))" >> "$LOG"
  t0=$(date -u +%s)
  T3_TAG=$TAG py -X utf8 "$WRAPPER" calcs/stage9i_finealpha.py > "$con" 2>&1
  rc=$?
  t1=$(date -u +%s)
  echo "$(now) end $id tag $TAG exit $rc; duration $(( (t1 - t0) / 60 )) min $(( (t1 - t0) % 60 )) s" >> "$LOG"
  if [ "$rc" -eq 0 ] && grep -q "GATES FAILED" "data/stage9i_finealpha_t3$TAG.txt"; then
    echo "$(now) GATES FAILED in $id; stops" >> "$LOG"; return 4
  fi
  [ "$rc" -eq 0 ] && echo "$(now) id done: $id tag $TAG" >> "$LOG"
  return $rc
}

case "$MODE" in
  list)
    for id in $ALL; do set_env "$id"; echo "$id tag $TAG: $(state_of "$TAG")"; done
    [ -f "$STOP" ] && echo "stop file present: $STOP";;
  dry)
    ids="${ARGS:-$ALL}"
    for id in $ids; do
      set_env "$id"
      echo "$id (tag $TAG):"
      env | grep -E '^(T3|WB1_)' | sort | sed 's/^/    /'
      echo "    T3_TAG=$TAG py -X utf8 $WRAPPER calcs/stage9i_finealpha.py"
    done
    n=$(echo $FORECAST | wc -w)
    echo
    echo "forecast set: $n runs (6 populations x 3 weights x 2 H0), nodes 0 and 1 each, 9I only"
    echo "planned parallelism: 12 side by side (the stated limit), in $(( (n + 11) / 12 )) waves"
    echo "timed run alone: $MIN_PER_RUN_ALONE min per run of two nodes (WB1_MIN_PER_RUN; from the ident/sa runs)"
    echo "measured 2026-12-17 (data/dr4_wb1.log): one node alone, EDR3 identity configuration, 7.8 and 8.0 min including the fixed part"
    echo "estimate: two nodes alone about 15 min; side by side a run slows about x2 at 8 (4QL: 15.3 min per node per run against about 7.5 alone)"
    echo "          and an assumed x2.5 at 12: about 38 min per run, 3 waves of 12 = about 2 h for the 36 runs (not measured at 12)"
    echo "disk: about 0.19 GB per run (lpp of two nodes), about 7 GB for the set; check free space first"
    for h in $HS; do
      [ -f "data/efe_boost_be_h$h.npy" ] || echo "MISSING: data/efe_boost_be_h$h.npy (the forecast ids of H0 $h cannot start)"
    done;;
  dryv4|dryfull)
    if [ "$MODE" = "dryv4" ]; then set_ids=$V4; else set_ids=$FULL; fi
    for id in $set_ids; do
      set_env "$id"
      echo "$id tag $TAG: T3_RHO=$T3_RHO T3_ETAWR=$T3_ETAWR T3_CELLS=$T3_CELLS ${T3_SEEDX:+T3_SEEDX=$T3_SEEDX }WB1_TABLE=$WB1_TABLE WB1_NODES=$WB1_NODES WB1_LIST=$WB1_LIST ${WB1_FCOMP:+WB1_FCOMP=$WB1_FCOMP} ${WB1_FPMX:+WB1_FPMX=$WB1_FPMX }${WB1_FPMLOW:+WB1_FPMLOW=$WB1_FPMLOW }[$(state_of "$TAG")]"
    done
    n=$(echo $set_ids | wc -w)
    echo
    if [ "$MODE" = "dryv4" ]; then
      echo "v4 quick forecast: $n runs, nodes 0 and 1, 9I only, 12 side by side"
      echo "run time does not depend on the number of pairs (the evaluator loops over the 500,000 model orbits; the pairs enter as pools and counts)"
      echo "the f set of the same configuration took 1 h 53 min for 36 runs at 12 side by side (data/dr4_wb1.log, 08:26:49 to 10:20:08 UTC); runs 24 to 46 min"
      echo "estimate: about 2 h; disk about 0.19 GB per run, 6.8 GB in all"
    else
      echo "full configuration: $n runs (2 H0 x 3 weights x 3 rho x 6 populations), nodes 0, 0.8, 1, fine companion grid"
      echo "noise factor grid: 10 nodes (0.9 to 8.4) against 8 in the timed run; time and disk of the evaluation scale with the nodes"
      echo "timed (data/dr4_wb1.log, tag wb1h674w15rnp31n08, 8 noise nodes): one node alone 15.1 min, 189 MB"
      echo "estimate with 10 noise nodes: one node alone about 18.6 min, a run of three nodes about 54 min alone, about 107 min at 12 side by side"
      echo "  (x2 from the f set); 108 runs in 9 waves: about 16 h (13 to 23 h); disk about 236 MB per node, 0.71 GB per run, about 76 GB in all"
    fi;;
  startv4|startfull)
    [ "${WB1_QUEUE_GO:-}" = "1" ] || { echo "$MODE needs WB1_QUEUE_GO=1 (not to be started by a helper)"; exit 2; }
    if [ "$MODE" = "startfull" ]; then
      [ "${WB1_FULL_GO:-}" = "1" ] || { echo "startfull needs WB1_FULL_GO=1 as well (the author's go)"; exit 2; }
      set_ids=$FULL
    else
      set_ids=$V4
    fi
    np_=${ARGS:-12}
    for id in $set_ids; do
      while [ "$(jobs -rp | wc -l)" -ge "$np_" ]; do sleep 20; done
      [ -f "$STOP" ] && break
      ( run_one "$id" ) &
      sleep 15
    done
    wait;;
  run)
    set -- $ARGS
    [ "$#" -eq 1 ] || { echo "usage: run <one id>"; exit 2; }
    run_one "$1"; exit $?;;
  start)
    [ "${WB1_QUEUE_GO:-}" = "1" ] || { echo "start needs WB1_QUEUE_GO=1 (not to be started by a helper)"; exit 2; }
    np_=${ARGS:-12}
    for id in $FORECAST; do
      while [ "$(jobs -rp | wc -l)" -ge "$np_" ]; do sleep 20; done
      [ -f "$STOP" ] && break
      ( run_one "$id" ) &
      sleep 15
    done
    wait;;
  *) echo "usage: list | dry [ids] | dryv4 | dryfull | run <id> | start [N] | startv4 [N] | startfull [N]"; exit 2;;
esac
