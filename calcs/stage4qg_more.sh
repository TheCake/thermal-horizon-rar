#!/usr/bin/env bash
# Stage 4QG, parts V and K (calcs/stage4qg_spec.md, the dated addition of
# 2026-12-16 07:46 UTC): three further runs of the stratified fits of Paper 1
# (stages 9I and 9J), realization 31, depth term off, the JOINT noise grid
# (calcs/stage4qg_run.py), everything else as in runs r0 and r2 of
# calcs/stage4qg.sh. EDR3 only. A separate queue so that calcs/stage4qg.sh,
# from which a queue may be running, is never changed on disk.
#
#   run  family  T3_ETAWR    KW grid               tag        wrapper
#   r6   simple  1.05,0.10   0.7, 1.0, 1.4         c20j0se10  calcs/stage4qg_run.py
#   r7   BE      1.05,0.10   0.7, 1.0, 1.4         c20j0be10  calcs/stage4qg_run.py
#   r8   simple  1.05,0.30   0.25, 0.35, 0.5, 0.7  c20j0sk    calcs/stage4qg_runk.py
#
# r6 and r7 differ from r0 and r2 ONLY in T3_ETAWR (the weight of the
# near-parabolic eccentricity component, 0.10 in place of 0.30) and the tag;
# no script is changed (part V). r8 differs from r0 only in the wobble-factor
# grid (by source replacement in calcs/stage4qg_runk.py, which also keeps the
# synthetic truth at kw = 1.0) and the tag (part K).
# After r6 and r7 check V0 runs, after r8 check K0
# (calcs/stage4qg_more_checks.py); each writes one line with PASS or FAIL to
# the log; a FAIL stops the queue. Order on the GPU (plan): r6 r8 r7.
#
# The log is the one of calcs/stage4qg.sh, data/stage4qg.log, with lines of
# the same form; the stop file is the same, data/stage4qg.stop. A step is
# done when its text exists; a step whose table exists without its text
# stops the queue (PARTIAL: inspect by hand, nothing is overwritten).
#
# Run from the repository root:
#   bash calcs/stage4qg_more.sh list             state of every step
#   bash calcs/stage4qg_more.sh dry r6 r8 r7     environment and command of
#                                                every step; runs nothing
#   bash calcs/stage4qg_more.sh run r6 r8 r7     the runs, in the order given
#   bash calcs/stage4qg_more.sh waitrun r6 r8 r7 wait for the queue of
#                                                calcs/stage4qg.sh (r4 r5) to
#                                                end, then as run
# waitrun polls once a minute and uses no GPU while it waits. The queue has
# ended when no process "bash.exe calcs/stage4qg.sh ..." and no python
# process of the fit scripts (stage9i_finealpha, stage9j_stdext,
# stage4qg_run, stage4qg_runk, stage4qg_identity) is listed (read-only
# listing through PowerShell Get-CimInstance; nothing is ever stopped) on
# two polls in a row. If the log then holds "queue done (runs: ... r5)" after
# the last "queue run: ... r5" line, it says so; otherwise it writes what the
# log shows (a failure or a stop of r4 or r5) and proceeds: the new runs do
# not depend on r4 and r5. A listing that fails counts as busy.
# Start waitrun with a command line that does NOT contain the text
# "calcs/stage4qg.sh" directly after "bash.exe" (it would wait for itself
# only if it were started as that script; "bash calcs/stage4qg_more.sh ..."
# is safe).
# GPU. About 71 min per run for r6 and r7 (43 + 25 min, as r0 to r3); r8 has
# four wobble nodes in place of three: at most about 95 min.
set -u
MODE="${1:-list}"
if [ "$#" -gt 0 ]; then shift; fi
RUNS="$*"
LOG=data/stage4qg.log
STOP=data/stage4qg.stop
SEED=31
ALLRUNS="r6 r7 r8"

for r in $RUNS; do
  case "$r" in r6|r7|r8) ;; *) echo "unknown run $r ($ALLRUNS)"; exit 2;; esac
done

# the environment of calcs/stage4qg.sh, line for line
export T3MODE=two T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_FPMSEL=tied T3_SIGO=scale:1
export T3_ETAWR=1.05,0.30
unset T3_ROT T3_FPMX T3GATES T3_SRC T3_VEL SEL_LEGACY ADAPT T3_TAG T3_CELLS T3_SEEDX
unset S4QG_DEPTH S4QG_DEPTH_SCALE S4QG_REDUCED S4QG_DIAG S4QG_CHECK_ONLY

now() { date -u +%Y-%m-%dT%H:%M:%SZ; }

law_of() {  # run -> family
  case "$1" in r7) echo BE;; *) echo simple;; esac
}

etawr_of() {  # run -> T3_ETAWR of the run
  case "$1" in r6|r7) echo 1.05,0.10;; *) echo 1.05,0.30;; esac
}

tag_of() {  # run -> tag
  case "$1" in r6) echo c20j0se10;; r7) echo c20j0be10;; *) echo c20j0sk;; esac
}

wrapper_of() {  # run -> wrapper
  case "$1" in r8) echo calcs/stage4qg_runk.py;; *) echo calcs/stage4qg_run.py;; esac
}

ref_of() {  # run -> reference run of calcs/stage4qg.sh and its tag
  case "$1" in r7) echo "r2 c20j0b";; *) echo "r0 c20j0s";; esac
}

check_of() {  # run -> its check
  case "$1" in r8) echo K0;; *) echo V0;; esac
}

check_cmd() {  # run -> the arguments of calcs/stage4qg_more_checks.py
  local r=$1
  set -- $(ref_of "$r")
  echo "$(check_of "$r") $(tag_of "$r") $SEED $(law_of "$r") $2"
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

ck_result() {  # check tag -> PASS | FAIL | none (the last line of that check and tag)
  if [ -f "$LOG" ] && grep -q "$1 check $2 " "$LOG"; then
    if grep "$1 check $2 " "$LOG" | tail -n 1 | grep -q ": PASS"; then
      echo PASS
    else
      echo FAIL
    fi
  else
    echo none
  fi
}

run_step() {  # stage run
  local st=$1 r=$2 tag law ew wr s script con rc t0 t1
  tag=$(tag_of "$r"); law=$(law_of "$r"); ew=$(etawr_of "$r"); wr=$(wrapper_of "$r")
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
  echo "$(now) start $st run $r tag $tag cell $SEED $law depth 0 T3_ETAWR $ew (console $con)" >> "$LOG"
  t0=$(date -u +%s)
  T3_ETAWR=$ew T3_TAG=$tag T3_CELLS=$SEED:$law py -X utf8 "$wr" "$script" > "$con" 2>&1
  rc=$?
  t1=$(date -u +%s)
  echo "$(now) end $st run $r tag $tag cell $SEED $law depth 0 exit $rc; duration $(( (t1 - t0) / 60 )) min $(( (t1 - t0) % 60 )) s" >> "$LOG"
  if [ "$rc" -ne 0 ]; then
    exit "$rc"
  fi
  if grep -q "GATES FAILED" "$(txt_of "$st" "$tag")"; then
    echo "$(now) GATES FAILED in $(txt_of "$st" "$tag"); queue stops" >> "$LOG"
    exit 4
  fi
}

check() {  # run -> V0 (r6, r7) or K0 (r8), once; a FAIL stops the queue
  local r=$1 tag ck line rc
  tag=$(tag_of "$r"); ck=$(check_of "$r")
  if [ "$(ck_result "$ck" "$tag")" = "none" ]; then
    line=$(py -X utf8 calcs/stage4qg_more_checks.py $(check_cmd "$r") 2>&1)
    rc=$?
    echo "$(now) $line" >> "$LOG"
    if [ "$rc" -ne 0 ] && [ "$(ck_result "$ck" "$tag")" != "FAIL" ]; then
      echo "$(now) $ck check $tag : FAIL (comparison exit $rc)" >> "$LOG"
    fi
  fi
  if [ "$(ck_result "$ck" "$tag")" != "PASS" ]; then
    echo "$(now) $ck of run $r did not pass; queue stops" >> "$LOG"
    exit 5
  fi
}

busy() {  # -> number of queue and fit processes listed; "x" if the listing failed
  local n
  n=$(powershell.exe -NoProfile -NonInteractive -Command 'try { @(Get-CimInstance Win32_Process -ErrorAction Stop | Where-Object { ($_.Name -match "^(py|python)[0-9.]*\.exe$" -and $_.CommandLine -match "stage9i_finealpha|stage9j_stdext|stage4qg_run|stage4qg_identity") -or ($_.Name -eq "bash.exe" -and $_.CommandLine -match "bash\.exe.{0,2} +calcs/stage4qg\.sh ") }).Count } catch { "x" }' 2>/dev/null | tr -d '\r\n ')
  case "$n" in ''|*[!0-9]*) echo x;; *) echo "$n";; esac
}

prev_queue_state() {  # -> done | failed: <what the log shows> | unknown
  local ln tailtxt bad
  ln=$(grep -n "queue run: .*\br5\b" "$LOG" 2>/dev/null | tail -n 1 | cut -d: -f1)
  if [ -z "$ln" ]; then echo "unknown (no queue line naming r5 in the log)"; return; fi
  tailtxt=$(tail -n +"$ln" "$LOG")
  if echo "$tailtxt" | grep -q "queue done (runs: .*\br5\b"; then echo done; return; fi
  bad=$(echo "$tailtxt" | grep -E "PARTIAL|queue stops|exit [1-9][0-9]*;|GATES FAILED|did not pass" | tail -n 1 | cut -c1-200)
  if [ -n "$bad" ]; then echo "failed: $bad"
  else echo "failed: no queue done line and no failure line after the queue line of r5 (the queue ended without writing its last line)"; fi
}

dry_env() {  # run -> the environment and command of its steps, printed only
  local r=$1 tag law ew wr st script
  tag=$(tag_of "$r"); law=$(law_of "$r"); ew=$(etawr_of "$r"); wr=$(wrapper_of "$r")
  echo "run $r ($law, realization $SEED, depth term 0, tag $tag); exported for every step:"
  T3_ETAWR=$ew env | grep -E '^(T3|S4QG)' | sort | sed 's/^/    /'
  for st in 9i 9j; do
    if [ "$st" = "9i" ]; then script=calcs/stage9i_finealpha.py
    else script=calcs/stage9j_stdext.py; fi
    echo "  $st ($(state_of "$st" "$tag" "$law")): T3_TAG=$tag T3_CELLS=$SEED:$law py -X utf8 $wr $script"
    echo "      writes $(txt_of "$st" "$tag"), data/stage${st}_tables_t3${tag}_${SEED}_${law}.npz, data/stage${st}_lpp_t3${tag}_${SEED}_${law}.npy"
  done
  echo "  then: py -X utf8 calcs/stage4qg_more_checks.py $(check_cmd "$r")   ($(check_of "$r") vs run $(ref_of "$r"))"
}

run_queue() {
  echo "$(now) queue run: $RUNS (calcs/stage4qg_more.sh)" >> "$LOG"
  for r in $RUNS; do
    run_step 9i "$r"
    run_step 9j "$r"
    check "$r"
  done
  echo "$(now) queue done (runs: $RUNS; calcs/stage4qg_more.sh)" >> "$LOG"
  exit 0
}

if [ "$MODE" = "dry" ]; then
  if [ -z "$RUNS" ]; then echo "usage: bash calcs/stage4qg_more.sh dry r6|r7|r8 ..."; exit 2; fi
  for r in $RUNS; do dry_env "$r"; done
  exit 0
fi

if [ "$MODE" = "list" ]; then
  for r in $ALLRUNS; do
    tag=$(tag_of "$r"); law=$(law_of "$r")
    echo "run $r ($law $SEED, T3_ETAWR $(etawr_of "$r"), $(wrapper_of "$r"), tag $tag): 9i $(state_of 9i "$tag" "$law")   9j $(state_of 9j "$tag" "$law")   $(check_of "$r"): $(ck_result "$(check_of "$r")" "$tag")"
  done
  n=$(busy)
  if [ "$n" = "0" ]; then echo "queue of calcs/stage4qg.sh (r4 r5): ended; the log shows: $(prev_queue_state)"
  else echo "queue of calcs/stage4qg.sh (r4 r5): running or not known ($n queue or fit processes listed; x = listing failed)"; fi
  if [ -f "$STOP" ]; then echo "stop file present: $STOP"; fi
  exit 0
fi

if [ "$MODE" = "run" ]; then
  if [ -z "$RUNS" ]; then echo "usage: bash calcs/stage4qg_more.sh run r6|r7|r8 ..."; exit 2; fi
  run_queue
fi

if [ "$MODE" = "waitrun" ]; then
  if [ -z "$RUNS" ]; then echo "usage: bash calcs/stage4qg_more.sh waitrun r6|r7|r8 ..."; exit 2; fi
  echo "$(now) waitrun $RUNS (calcs/stage4qg_more.sh): waiting for the queue of calcs/stage4qg.sh (r4 r5) to end" >> "$LOG"
  idle=0; warned=0
  while [ "$idle" -lt 2 ]; do
    n=$(busy)
    if [ "$n" = "0" ]; then
      idle=$((idle + 1))
    else
      idle=0
      if [ "$n" = "x" ] && [ "$warned" = "0" ]; then
        echo "$(now) waitrun: the process listing failed; counted as busy, still waiting" >> "$LOG"
        warned=1
      fi
    fi
    if [ "$idle" -lt 2 ]; then sleep 60; fi
  done
  pq=$(prev_queue_state)
  if [ "$pq" = "done" ]; then
    echo "$(now) waitrun: queue of r4 r5 done, no fit process running; starting $RUNS" >> "$LOG"
  else
    echo "$(now) waitrun: queue of r4 r5 has ended, no fit process running, but the log shows: $pq; the runs $RUNS do not depend on r4 and r5; starting" >> "$LOG"
  fi
  run_queue
fi

echo "usage: bash calcs/stage4qg_more.sh list | dry r6|r7|r8 ... | run r6|r7|r8 ... | waitrun r6|r7|r8 ..."
exit 2
