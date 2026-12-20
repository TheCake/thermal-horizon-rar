#!/usr/bin/env bash
# WB2 (PREREG-DR4-WB2.md, section 3, item 3, and section 4): the queue of the 24 new
# model tables, the 36 nested tables of WB1's set q (calcs/dr4_wb1_real.sh)
# at the eccentricity weights 0.25 and 0.30, everything else identical: the
# grids of dr4_wb1_real.GRID_Q, the errors, kept pairs and strata of WB1's
# pull A (data/dr4_wb1_pull_A_20261219T112642Z, fixed below; no other
# directory is accepted), the seeds by WB1's rule (T3_SEEDX = P for P not 31
# or 101), the gate data/dr4_wb1_gate_A.txt as it is (read, never written).
# This file is WB1's queue script with these changes only: the ids, tags and
# queue files are WB2's; the fit wrapper is calcs/dr4_wb2_tables_run.py (WB1's
# wrapper imported, not changed); state and recovery through
# calcs/dr4_wb2_tables_queue.py (WB1's rules, six scale nodes, own console
# prefix); no set k; start takes an explicit weight filter; the process test
# refuses while a fit of EITHER queue (WB1's or this one) is alive.
#
# Ids = tags wb2q<H>w<W>rnp<P>: W in 25 30 (IN THAT ORDER: the twelve of 0.25
# first), H in 674 730, P in 31 101 202 303 404 505.
# Files: data/stage9i_{finealpha_t3<tag>.txt, tables_t3<tag>_<P>_BE.npz,
# lpp_t3<tag>_<P>_BE.npy}; log data/dr4_wb2_tables.log; lock
# data/dr4_wb2_tables.lock.d; stop data/dr4_wb2_tables.stop; failed
# data/dr4_wb2_tables.failed; consoles data/dr4_wb2_tables_console_<tag>_<UTC>.txt.
#
#   bash calcs/dr4_wb2_tables.sh list
#   bash calcs/dr4_wb2_tables.sh dry [ids]      (ids may also name the dry-only
#                                                weights 10 15 20, for the identity proof)
#   bash calcs/dr4_wb2_tables.sh plan <id>      (the wrapper's --plan: every check, no fit)
#   WB2T_QUEUE_GO=1 bash calcs/dr4_wb2_tables.sh run <id>
#   WB2T_QUEUE_GO=1 bash calcs/dr4_wb2_tables.sh start N 25|30|all
#   bash calcs/dr4_wb2_tables.sh recover <id>
# Stop gracefully: create data/dr4_wb2_tables.stop (no new id starts; running
# ids end normally); remove it by hand before the next start.
set -u
MODE="${1:-list}"
if [ "$#" -gt 0 ]; then shift; fi
ARGS="$*"
WRAPPER=calcs/dr4_wb2_tables_run.py
QPY=calcs/dr4_wb2_tables_queue.py
POPS="31 101 202 303 404 505"
for v in WB1R_FPMX WB1R_FPMLOW WB1R_WSX WB1R_WTS WB1R_SET WB1R_RECORD WB1R_GATE WB1R_REHEARSE; do
  if [ -n "${!v:-}" ]; then echo "$v is not accepted: the grids are WB1's set q and the gate is the real one"; exit 2; fi
done
LOG=data/dr4_wb2_tables.log; STOP=data/dr4_wb2_tables.stop; FAILED=data/dr4_wb2_tables.failed
LOCK=data/dr4_wb2_tables.lock.d; CONP=data/dr4_wb2_tables_console_
ADIR=data/dr4_wb1_pull_A_20261219T112642Z
if [ -n "${WB1R_ADIR:-}" ] && [ "${WB1R_ADIR%/}" != "$ADIR" ]; then
  echo "WB1R_ADIR must be $ADIR (or unset), not $WB1R_ADIR"; exit 2
fi
GR=$(WB1_SAMPLE=cand WB1_LIST=v4 py -X utf8 $QPY grids) || exit 2
eval "$GR"
HS="674 730"

IDS=""
for w in $WTS; do for h in $HS; do for p in $POPS; do
  IDS="$IDS wb2q${h}w${w}rnp${p}"
done; done; done

is_id() { case " $IDS " in *" $1 "*) return 0;; *) return 1;; esac; }
is_dry_id() { printf '%s' "$1" | grep -qE '^wb2q(674|730)w(10|15|20|25|30)rnp(31|101|202|303|404|505)$'; }

now() { date -u +%Y-%m-%dT%H:%M:%SZ; }

# The machine's process list: MATCH lines for every process whose command line
# holds the fit wrapper of WB1's queue or of this one (the names are built by
# concatenation so that this command's own line does not hold them).
PSQ='$p1 = "dr4_wb1_real" + "_run.py"; $p2 = "dr4_wb2_tables" + "_run.py"; $o = [StringComparison]::OrdinalIgnoreCase; Get-CimInstance Win32_Process -ErrorAction Stop | ForEach-Object { $c = $_.CommandLine; if ($c) { if (($c.IndexOf($p1, $o) -ge 0) -or ($c.IndexOf($p2, $o) -ge 0)) { "MATCH " + $_.ProcessId + " " + $c.Substring(0, [Math]::Min(100, $c.Length)) } } elseif ($_.Name -match "^(python.*|py)\.exe$") { "UNREADABLE " + $_.ProcessId + " " + $_.Name } }; "END"'

fits_alive() {  # exit 0: a fit lives; 1: none; 2: the list cannot be read; 3: an unreadable python
  local out me
  me=$(cat /proc/$$/winpid 2>/dev/null || echo 0)
  out=$(powershell.exe -NoProfile -NonInteractive -Command "\$me = $me; $PSQ" 2>/dev/null | tr -d '\r') || return 2
  case "$out" in *END*) ;; *) return 2;; esac
  FITS=$(printf '%s\n' "$out" | grep -E '^(MATCH|UNREADABLE) ')
  if printf '%s\n' "$out" | grep -q '^MATCH '; then return 0; fi
  if printf '%s\n' "$out" | grep -q '^UNREADABLE '; then return 3; fi
  return 1
}

proc_ctime() {
  powershell.exe -NoProfile -NonInteractive -Command "\$p = Get-CimInstance Win32_Process -Filter 'ProcessId=$1'; if (\$p) { \$p.CreationDate.ToUniversalTime().ToString('o') }" 2>/dev/null | tr -d '\r'
}

holder_alive() {
  local pid w c now_w now_c
  read -r pid w c < "$LOCK/pid" 2>/dev/null || return 1
  [ -n "$pid" ] && kill -0 "$pid" 2>/dev/null || return 1
  [ -n "$w" ] && [ -n "$c" ] || return 0
  now_w=$(cat "/proc/$pid/winpid" 2>/dev/null)
  now_c=$(proc_ctime "${now_w:-$w}")
  [ -z "$now_c" ] && return 0
  [ "$now_c" = "$c" ]
}

take_lock() {
  if ! mkdir "$LOCK" 2>/dev/null; then
    local pid
    if [ ! -f "$LOCK/pid" ]; then
      echo "the lock $LOCK is being taken (no process id in it yet): held; retry later or, if it stays so, remove it by hand after confirming that no fit runs"; exit 4
    fi
    pid=$(cat "$LOCK/pid" 2>/dev/null)
    if holder_alive; then
      echo "the queue is running (lock $LOCK, process $pid); refused"; exit 4
    fi
    fits_alive; local fa=$?
    if [ "$fa" -ne 1 ]; then
      echo "the lock $LOCK is held by a dead process $pid but a fit is alive or the process list cannot be read (code $fa); refused"
      [ -z "${FITS:-}" ] || printf '%s\n' "$FITS"
      exit 4
    fi
    if [ "$(cat "$LOCK/pid" 2>/dev/null)" != "$pid" ]; then
      echo "the lock $LOCK changed while it was being judged stale; refused"; exit 4
    fi
    rm -rf "$LOCK"
    echo "$(now) stale lock removed (process ${pid:-unknown})" >> "$LOG"
    mkdir "$LOCK" 2>/dev/null || { echo "the lock $LOCK was taken meanwhile; refused"; exit 4; }
  fi
  local mw
  mw=$(cat /proc/$$/winpid 2>/dev/null)
  echo "$$ $mw $(proc_ctime "$mw")" > "$LOCK/pid.tmp.$$" && mv "$LOCK/pid.tmp.$$" "$LOCK/pid"
  trap 'rm -rf "$LOCK"' EXIT
  fits_alive; local fb=$?
  if [ "$fb" -eq 0 ]; then echo "a fit is alive; refused:"; printf '%s\n' "$FITS"; exit 4; fi
  if [ "$fb" -eq 3 ]; then echo "a python process whose command line cannot be read is alive; refused:"; printf '%s\n' "$FITS"; exit 4; fi
  if [ "$fb" -eq 2 ]; then echo "the Windows process list cannot be read; refused"; exit 4; fi
}

gates_failed_line() {
  local f
  for f in "data/stage9i_finealpha_t3$TAG.txt" "$CONP${TAG}"_*; do
    if [ -f "$f" ] && grep -q '^GATES FAILED (G9I-0 ' "$f"; then
      grep -q " GATES FAILED in $1;" "$LOG" 2>/dev/null || echo "$(now) GATES FAILED in $1; found in $f" >> "$LOG"
      return 0
    fi
  done
  return 1
}

clear_env() {
  for v in $(env | grep -oE '^(T3[A-Z_]*|WB1_[A-Z_]*|WB1R_[A-Z_]*|S4QG_[A-Z_]*|SEL_LEGACY|ADAPT)=' | tr -d '='); do
    unset "$v"
  done
}

set_env() {  # WB1's set_env for an id of set q, with the tag and the weight of WB2
  local id=$1 h w p
  clear_env
  is_dry_id "$id" || { echo "$id is not an id of the WB2 tables"; exit 2; }
  local rest=${id#wb2q}
  h=${rest%%w*}
  w=${rest#*w}; w=${w%%r*}
  p=${rest##*p}
  export T3MODE=two T3_PHASE=1 T3_TOBS=5.28 T3_DT=1.43 T3_RHO=nested T3_FPMSEL=3.0 T3_SIGO=table
  export T3_ETAWR=1.05,0.$w T3_CELLS=$p:BE WB1_NODES=0,0.8,1
  export WB1_SAMPLE=cand WB1_STANDIN=a WB1_DEPTH=dev WB1_FCOMP=fine
  export WB1_FPMX=$FPMX WB1_FPMLOW=$FPMLOW
  if [ -n "$WSX" ]; then export WB1_WSX=$WSX; fi
  export WB1_TABLE=data/efe_boost_be_h$h.npy WB1_LIST=v4
  export WB1R_ERR=real WB1R_QUAL=dr4 WB1R_KEEP=pull WB1R_ADIR=$ADIR
  if [ "$p" != "31" ] && [ "$p" != "101" ]; then export T3_SEEDX=$p; fi
  TAG=$id
  POP=$p
}

state_of() { py -X utf8 $QPY state "$1" "$TAG" "$POP" "$LOG"; }

fail_id() {
  echo "$(now) FAILED $1 tag $TAG: $2; the queue starts no further id ($FAILED)" >> "$LOG"
  echo "$(now) $1 tag $TAG: $2" >> "$FAILED"
}

gate_pass() {  # the gate of pull A, read as WB1's queue reads it
  env -u WB1R_GATE -u WB1R_REHEARSE WB1_SAMPLE=cand WB1_LIST=v4 WB1R_ADIR=$ADIR py -X utf8 -c "
import sys; sys.path.insert(0, 'calcs')
import dr4_wb1_real as W
ok, why = W.gate_status(W.ADIR)
print('gate of pull A:', 'PASS' if ok else 'NOT PASS', why)
sys.exit(0 if ok else 1)"
}

run_one() {
  local id=$1 con rc t0 t1 s
  set_env "$id"
  s=$(state_of "$id")
  if [ "$s" = "done" ]; then return 0; fi
  if [ "$s" = "failed" ]; then fail_id "$id" "failed before (log)"; return 9; fi
  if [ "$s" = "partial" ]; then
    echo "$(now) PARTIAL $id tag $TAG: files without a finished run; stops" >> "$LOG"
    fail_id "$id" "partial files"; return 3
  fi
  if [ -f "$FAILED" ]; then echo "$(now) $FAILED present before $id; not started" >> "$LOG"; return 8; fi
  if [ -f "$STOP" ]; then echo "$(now) stop file before $id" >> "$LOG"; return 0; fi
  if [ -f "$LOG" ]; then
    ls_=$(grep -nE " (start|end) $id tag " "$LOG" | tail -1)
    case "$ls_" in
      *" start $id tag "*) echo "$id: the log holds a start line without an end line (line ${ls_%%:*}); starting it again";;
      *) echo "$id: no earlier start without an end line";;
    esac
  fi
  con="$CONP${TAG}_$(date -u +%Y%m%dT%H%M%SZ).txt"
  echo "$(now) start $id tag $TAG ($(env | grep -E '^(T3|WB1_|WB1R_)' | sort | tr '\n' ' '))" >> "$LOG"
  t0=$(date -u +%s)
  T3_TAG=$TAG py -X utf8 "$WRAPPER" calcs/stage9i_finealpha.py > "$con" 2>&1
  rc=$?
  t1=$(date -u +%s)
  echo "$(now) end $id tag $TAG exit $rc; duration $(( (t1 - t0) / 60 )) min $(( (t1 - t0) % 60 )) s" >> "$LOG"
  gates_failed_line "$id"
  s=$(state_of "$id")
  if [ "$s" != "done" ]; then fail_id "$id" "state $s after the run (exit $rc)"; return 4; fi
  echo "$(now) id done: $id tag $TAG" >> "$LOG"
  return 0
}

case "$MODE" in
  list)
    for id in $IDS; do set_env "$id"; echo "$id tag $TAG: $(state_of "$id")"; done
    if [ -f "$FAILED" ]; then echo "failed-id file present: $FAILED"; fi
    if [ -f "$STOP" ]; then echo "stop file present: $STOP"; fi
    if [ -d "$LOCK" ]; then echo "lock present: $LOCK"; fi
    exit 0;;
  dry)
    ids="${ARGS:-$IDS}"
    for id in $ids; do
      set_env "$id"
      echo "$id tag $TAG: $(env | grep -E '^(T3|WB1_|WB1R_)' | sort | tr '\n' ' ')"
    done
    echo
    echo "table set wb2q; grids FPMLOW=$FPMLOW FPMX=$FPMX WSX=$WSX WTS=$WTS KW=$KW; queue order:$IDS"
    WB1_SAMPLE=cand WB1_LIST=v4 py -X utf8 $QPY figures
    gate_pass || echo "(start and run refuse while the gate does not read PASS)";;
  plan)
    set -- $ARGS
    [ "$#" -eq 1 ] || { echo "usage: plan <one id>"; exit 2; }
    set_env "$1"
    T3_TAG=$TAG py -X utf8 "$WRAPPER" --plan; exit $?;;
  run)
    [ "${WB2T_QUEUE_GO:-}" = "1" ] || { echo "run needs WB2T_QUEUE_GO=1"; exit 2; }
    set -- $ARGS
    [ "$#" -eq 1 ] || { echo "usage: run <one id>"; exit 2; }
    is_id "$1" || { echo "run: $1 is not an id of the queue"; exit 2; }
    gate_pass || exit 5
    take_lock
    run_one "$1"; exit $?;;
  start)
    [ "${WB2T_QUEUE_GO:-}" = "1" ] || { echo "start needs WB2T_QUEUE_GO=1"; exit 2; }
    set -- $ARGS
    [ "$#" -eq 2 ] || { echo "usage: start N 25|30|all"; exit 2; }
    np_=$1; filt=$2
    case "$np_" in ''|*[!0-9]*|0) echo "start: N must be a positive number ($np_)"; exit 2;; esac
    case "$filt" in 25|30|all) ;; *) echo "start: the filter is 25, 30 or all, not $filt"; exit 2;; esac
    gate_pass || exit 5
    [ -f "$FAILED" ] && { echo "$FAILED exists: a failed id; inspect it, then recover it"; exit 6; }
    [ -f "$STOP" ] && { echo "$STOP exists: remove it by hand to start"; exit 6; }
    take_lock
    echo "$(now) queue start N=$np_ filter $filt (process $$)" >> "$LOG"
    for id in $IDS; do
      if [ "$filt" != "all" ]; then case "$id" in *w${filt}rnp*) ;; *) continue;; esac; fi
      while [ "$(jobs -rp | wc -l)" -ge "$np_" ]; do sleep 20; done
      [ -f "$STOP" ] && break
      if [ -f "$FAILED" ]; then
        echo "$(now) queue stops starting ids: $FAILED present" >> "$LOG"; break
      fi
      ( run_one "$id" ) &
      sleep 15
    done
    wait
    [ -f "$FAILED" ] && { echo "$(now) queue ended with a failed id ($FAILED)" >> "$LOG"; exit 7; }
    echo "$(now) queue end filter $filt" >> "$LOG"
    exit 0;;
  recover)
    set -- $ARGS
    [ "$#" -eq 1 ] || { echo "usage: recover <one id>"; exit 2; }
    is_id "$1" || { echo "recover: $1 is not an id of the queue"; exit 2; }
    take_lock
    set_env "$1"
    if gates_failed_line "$1"; then
      echo "$1: its fit printed a failed-gates line; it cannot be recovered"; exit 3
    fi
    py -X utf8 $QPY recoverable "$1" "$TAG" "$POP" "$LOG" || exit 3
    n=0; left=""
    for f in "data/stage9i_finealpha_t3$TAG.txt" "data/stage9i_tables_t3${TAG}_${POP}_BE.npz" \
             "data/stage9i_lpp_t3${TAG}_${POP}_BE.npy"; do
      if [ -e "$f" ]; then
        rm -f -- "$f"
        if [ -e "$f" ]; then left="$left $f"; else n=$((n + 1)); fi
      fi
    done
    if [ -n "$left" ]; then
      echo "$(now) recover-incomplete $1 tag $TAG: removed $n files, left$left" >> "$LOG"
      echo "recover: could not remove$left; logged as incomplete"; exit 5
    fi
    stamp=$(date -u +%Y%m%dT%H%M%SZ); m=0
    for f in "$CONP${TAG}"_[0-9]*Z.txt; do
      if [ -f "$f" ]; then
        mv -n -- "$f" "$f.recovered-$stamp" || {
          echo "$(now) recover-incomplete $1 tag $TAG: removed $n files, console $f not moved" >> "$LOG"
          echo "recover: could not move $f aside; logged as incomplete"; exit 5; }
        m=$((m + 1))
      fi
    done
    echo "$(now) recover $1 tag $TAG; removed $n files" >> "$LOG"
    if [ -f "$FAILED" ]; then
      grep -v " $1 tag $TAG:" "$FAILED" > "$FAILED.tmp" || true
      if [ -s "$FAILED.tmp" ]; then mv -f "$FAILED.tmp" "$FAILED"; else rm -f "$FAILED" "$FAILED.tmp"; fi
    fi
    echo "recover: $1 tag $TAG; removed $n files; $m console files moved aside; state now $(state_of "$1")"
    exit 0;;
  *) echo "usage: list | dry [ids] | plan <id> | run <id> | start N 25|30|all | recover <id>"; exit 2;;
esac
