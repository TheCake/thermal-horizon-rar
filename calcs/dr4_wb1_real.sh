#!/usr/bin/env bash
# WB1: the queue of the 108 model tables on the REAL DR4 errors
# (PREREG-DR4-WB1.md, Section 9, step 3), through
# calcs/dr4_wb1_real_run.py. The full configuration of the h ids of
# calcs/dr4_wb1.sh (v4 list, nodes 0, 0.8, 1, fine companion grid, depth
# stand-in) with the noise grid of PREREG-DR4-WB1.md, Section 4 (0.9 to 16.5, below), with sigma_O = the DR4 errors of pull A, the
# kept pairs of pull A and strata = quartiles of the DR4 statistic, edges
# frozen in the gate file of pull A. Reads no motion of any pair.
#
# Ids q<H>w<W>r<R>p<P>: R in n (nested), 0, 1 IN THAT ORDER (the 36 nested
# first), H in 674 730, W in 10 15 20, P in 31 101 202 303 404 505. Tags
# wb1q... (nothing collides with the forecast tags wb1f, wb1g, wb1h).
#
# THE GRIDS ARE FIXED (PREREG-DR4-WB1.md, Section 4): noise factors 0.9, 1.2, 1.5, 1.8, 2.1,
# 2.4, 3.0, 4.2, 6.0, 8.4, 11.8, 16.5 (WB1_FPMLOW=0.9, the joint grid,
# WB1_FPMX=4.2,6.0,8.4,11.8,16.5); weights 0.10 0.15 0.20; no second-width
# extension. They are dr4_wb1_real.GRID_Q, printed by
# calcs/dr4_wb1_real_queue.py grids q; no environment variable changes them,
# and the wrapper refuses a run whose grids differ.
#
# The companion motion scale (the fit script's KW_GRID) is on six nodes,
# 0.25, 0.35, 0.5, 0.7, 1.0, 1.4 (rulings Q1; calcs/dr4_wb1_real_run.py R3
# for every wb1q and wb1k tag, asserted there against dr4_wb1_real.GRID_Q).
#
# No rebuild exists in this test (PREREG-DR4-WB1.md, Section 4): one table set, q.
#
#   bash calcs/dr4_wb1_real.sh list
#   bash calcs/dr4_wb1_real.sh dry [ids]
#   WB1R_ADIR=<pull A dir> bash calcs/dr4_wb1_real.sh run <id>
#   WB1R_QUEUE_GO=1 WB1R_ADIR=<pull A dir> bash calcs/dr4_wb1_real.sh start [N [n]]
#     N side by side (default 12); with the word n only the 36 ids of the
#     nested noise correlation (r n); without it every id of the set, in
#     the order of the list, ids already done skipped (so a later plain
#     start builds the other 72)
#   bash calcs/dr4_wb1_real.sh recover <id>
#
# THE REHEARSAL SET k (rulings Q): the same code with the word k first,
#   bash calcs/dr4_wb1_real.sh k list | dry [ids] | run <id> | start [N] | recover <id>
# builds the 36 nested ids k<H>w<W>rnp<P> (tags wb1k...) with the grids of q
# on the stand-in pull A data/dr4_wb1_k_pullA (the forecast errors; written
# by `py -X utf8 calcs/dr4_wb1_real_checks.py standin-k`) and its rehearsal
# gate data/dr4_wb1_k_gate_A.txt (line `list: k`), WB1R_REHEARSE=1; its own
# log data/dr4_wb1_k.log, lock data/dr4_wb1_k.lock.d, stop, failed and
# console files (data/dr4_wb1_k.*, data/dr4_wb1_k_console_*). Class real
# refuses every k id and the k mode every q id; WB1R_ADIR, if set in the k
# mode, must be data/dr4_wb1_k_pullA. The process test is common: while any
# fit of either set lives, run, start and recover of both refuse.
# Every run and start refuses unless data/dr4_wb1_gate_A.txt reads PASS for
# the signed list and the manifest of WB1R_ADIR. The state of an
# id (calcs/dr4_wb1_real_queue.py): done only if its last end line in the log
# has exit 0, it has no failed-gates line, and its text, table and lpp files
# exist with the expected shapes; a done id is skipped. A failed or partial id
# writes the failed file and a log line; the queue then starts no
# further id, and start refuses while that file exists.
# THE LOCK: run, start and recover each take the lock directory
# data/dr4_wb1_real.lock.d (mkdir, atomic; the holder's process id in
# data/dr4_wb1_real.lock.d/pid) and refuse while ANY process of
# calcs/dr4_wb1_real_run.py is alive on the machine: the Windows process list
# is read by command line (PowerShell Get-CimInstance Win32_Process); if it
# cannot be read, they refuse. A lock whose process is dead while no fit is
# alive is stale (a restart, a closed window): the program removes it itself
# and writes `<UTC> stale lock removed (process <pid>)` to the log. The
# lock records the holder's process id, its Windows id and its start time; a
# live process with that id but another start time (an id reused after a
# restart) is not the holder, so its lock is stale too. The program decides;
# nothing is removed by hand.
# RECOVERY (PREREG-DR4-WB1.md, Section 9, step 3): `recover <id>` takes the
# lock as above and refuses unless the id is failed or partial; it refuses an
# id whose fit printed a failed-gates line (in the log, in its text file or
# in any of its console files, moved-aside ones included; the log line is
# written if it is missing): that stops the test. Otherwise it removes
# exactly that id's outputs by its tag (data/stage9i_finealpha_t3<tag>.txt,
# data/stage9i_tables_t3<tag>_<P>_BE.npz, data/stage9i_lpp_t3<tag>_<P>_BE.npy;
# a file that remains is an error and nothing is logged), moves its console
# files aside to <console name>.recovered-<UTC> (they stay in data/: the
# record of why the build failed), appends `<UTC> recover <id> tag <tag>;
# removed <n> files` to the log (n = the outputs really removed), and removes
# the id's lines from the failed file (the file itself when no line is
# left). Every program that judges the set complete (this queue's state, the
# decision program, Test 4) reads for each id only the lines after its last
# recover line: the id is complete only if an end line with exit 0 follows
# it; a failed-gates line of the id anywhere in the log refuses.
set -u
SET=q
if [ "${1:-}" = "k" ]; then SET=k; shift; fi
MODE="${1:-list}"
if [ "$#" -gt 0 ]; then shift; fi
ARGS="$*"
WRAPPER=calcs/dr4_wb1_real_run.py
POPS="31 101 202 303 404 505"
for v in WB1R_FPMX WB1R_FPMLOW WB1R_WSX WB1R_WTS WB1R_SET WB1R_RECORD; do
  if [ -n "${!v:-}" ]; then echo "$v is not accepted: the grids are fixed and there is no rebuild (PREREG-DR4-WB1.md, Section 4)"; exit 2; fi
done
if [ "$SET" = "k" ]; then
  L=k; LOG=data/dr4_wb1_k.log; STOP=data/dr4_wb1_k.stop; FAILED=data/dr4_wb1_k.failed
  LOCK=data/dr4_wb1_k.lock.d; CONP=data/dr4_wb1_k_console_; RS="n"
  KADIR=data/dr4_wb1_k_pullA; KGATE=data/dr4_wb1_k_gate_A.txt
  if [ -n "${WB1R_ADIR:-}" ] && [ "${WB1R_ADIR%/}" != "$KADIR" ]; then
    echo "set k: WB1R_ADIR must be $KADIR (or unset), not $WB1R_ADIR"; exit 2
  fi
  ADIR=$KADIR
else
  L=q; LOG=data/dr4_wb1_real.log; STOP=data/dr4_wb1_real.stop; FAILED=data/dr4_wb1_real.failed
  LOCK=data/dr4_wb1_real.lock.d; CONP=data/dr4_wb1_real_console_; RS="n 0 1"
  ADIR="${WB1R_ADIR:-}"
fi
GR=$(WB1_SAMPLE=cand WB1_LIST=v4 py -X utf8 calcs/dr4_wb1_real_queue.py grids $L) || exit 2
eval "$GR"
WTS_=$WTS
HS="674 730"

IDS=""
for r in $RS; do for h in $HS; do for w in $WTS_; do for p in $POPS; do
  IDS="$IDS ${L}${h}w${w}r${r}p${p}"
done; done; done; done

is_id() { case " $IDS " in *" $1 "*) return 0;; *) return 1;; esac; }

now() { date -u +%Y-%m-%dT%H:%M:%SZ; }

# The machine's process list (PowerShell, Get-CimInstance Win32_Process):
# MATCH lines for every process whose command line holds dr4_wb1_real_run.py
# (case-insensitive; the id and the first 100 characters of the command line);
# UNREADABLE lines for every python or py process whose command line cannot be
# read (elevated, another session). Orphan queue shells of a dead master are
# not looked for: a forked subshell of the caller has the caller's own
# command line, so they cannot be told apart without the process tree.
PSQ='$p = "dr4_wb1_real" + "_run.py"; $o = [StringComparison]::OrdinalIgnoreCase; Get-CimInstance Win32_Process -ErrorAction Stop | ForEach-Object { $c = $_.CommandLine; if ($c) { if ($c.IndexOf($p, $o) -ge 0) { "MATCH " + $_.ProcessId + " " + $c.Substring(0, [Math]::Min(100, $c.Length)) } } elseif ($_.Name -match "^(python.*|py)\.exe$") { "UNREADABLE " + $_.ProcessId + " " + $_.Name } }; "END"'

fits_alive() {  # exit 0: a fit (or an orphan queue shell) lives; 1: none; 2: the list cannot be read; 3: an unreadable python
  local out me
  me=$(cat /proc/$$/winpid 2>/dev/null || echo 0)
  out=$(powershell.exe -NoProfile -NonInteractive -Command "\$me = $me; $PSQ" 2>/dev/null | tr -d '\r') || return 2
  case "$out" in *END*) ;; *) return 2;; esac
  FITS=$(printf '%s\n' "$out" | grep -E '^(MATCH|UNREADABLE) ')
  if printf '%s\n' "$out" | grep -q '^MATCH '; then return 0; fi
  if printf '%s\n' "$out" | grep -q '^UNREADABLE '; then return 3; fi
  return 1
}

proc_ctime() {  # Windows process id -> its creation time (round-trip form), empty if none
  powershell.exe -NoProfile -NonInteractive -Command "\$p = Get-CimInstance Win32_Process -Filter 'ProcessId=$1'; if (\$p) { \$p.CreationDate.ToUniversalTime().ToString('o') }" 2>/dev/null | tr -d '\r'
}

holder_alive() {  # the lock's record '<pid> <winpid> <ctime>': that process lives with that start time
  local pid w c now_w now_c
  read -r pid w c < "$LOCK/pid" 2>/dev/null || return 1
  [ -n "$pid" ] && kill -0 "$pid" 2>/dev/null || return 1
  [ -n "$w" ] && [ -n "$c" ] || return 0          # a record without its start time: held while the id lives
  now_w=$(cat "/proc/$pid/winpid" 2>/dev/null)
  now_c=$(proc_ctime "${now_w:-$w}")
  [ -z "$now_c" ] && return 0                     # unreadable: treated as the holder
  [ "$now_c" = "$c" ]
}

take_lock() {  # the lock directory (atomic); no fit may be alive; a stale lock is removed and logged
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
  if [ "$fb" -eq 0 ]; then echo "a fit or a queue shell is alive; refused:"; printf '%s\n' "$FITS"; exit 4; fi
  if [ "$fb" -eq 3 ]; then echo "a python process whose command line cannot be read is alive; refused:"; printf '%s\n' "$FITS"; exit 4; fi
  if [ "$fb" -eq 2 ]; then echo "the Windows process list cannot be read; refused"; exit 4; fi
}

gates_failed_line() {  # id: write the failed-gates log line if a console or the text holds the fit's own line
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

set_env() {
  local id=$1 h w r p rho
  clear_env
  is_id "$id" || { echo "$id is not an id of set $L"; exit 2; }
  local rest=${id#[qk]}         # the table-set letter first (r would confuse the next lines)
  h=${rest%%w*}
  w=${rest#*w}; w=${w%%r*}
  r=${rest#*w*r}; r=${r%%p*}
  p=${rest##*p}
  case "$r" in n) rho=nested;; 0) rho=0;; 1) rho=1;; *) echo "bad id $id"; exit 2;; esac
  export T3MODE=two T3_PHASE=1 T3_TOBS=5.28 T3_DT=1.43 T3_RHO=$rho T3_FPMSEL=3.0 T3_SIGO=table
  export T3_ETAWR=1.05,0.$w T3_CELLS=$p:BE WB1_NODES=0,0.8,1
  export WB1_SAMPLE=cand WB1_STANDIN=a WB1_DEPTH=dev WB1_FCOMP=fine
  export WB1_FPMX=$FPMX WB1_FPMLOW=$FPMLOW
  if [ -n "$WSX" ]; then export WB1_WSX=$WSX; fi
  export WB1_TABLE=data/efe_boost_be_h$h.npy WB1_LIST=v4
  export WB1R_ERR=real WB1R_QUAL=dr4 WB1R_KEEP=pull WB1R_ADIR=$ADIR
  if [ "$L" = "k" ]; then export WB1R_REHEARSE=1 WB1R_GATE=$KGATE; fi
  if [ "$p" != "31" ] && [ "$p" != "101" ]; then export T3_SEEDX=$p; fi
  TAG=wb1${L}${h}w${w}r${r}p${p}
  POP=$p
}

state_of() {  # id (after set_env) -> done | failed | partial | todo
  py -X utf8 calcs/dr4_wb1_real_queue.py state "$1" "$TAG" "$POP" "$LOG"
}

fail_id() {  # id reason
  echo "$(now) FAILED $1 tag $TAG: $2; the queue starts no further id ($FAILED)" >> "$LOG"
  echo "$(now) $1 tag $TAG: $2" >> "$FAILED"
}

gate_pass() {  # exit 0 if the gate of pull A reads PASS for ADIR and the v4 list
  [ -n "$ADIR" ] || { echo "WB1R_ADIR is not set"; return 1; }
  if [ "$L" = "k" ]; then  # set k: the stand-in gate of k, a rehearsal gate naming set k
    env -u WB1R_GATE -u WB1R_REHEARSE WB1_SAMPLE=cand WB1_LIST=v4 WB1R_ADIR=$ADIR WB1R_REHEARSE=1 WB1R_GATE=$KGATE py -X utf8 -c "
import io, sys; sys.path.insert(0, 'calcs')
import dr4_wb1_real as W
ok, why = W.gate_status(W.ADIR)
if ok and 'list: k' not in io.open(W.GATE, encoding='utf-8').read().splitlines():
    ok, why = False, W.GATE + ': no line \"list: k\"'
print('gate of set k (rehearsal):', 'PASS' if ok else 'NOT PASS', why)
sys.exit(0 if ok else 1)"
    return $?
  fi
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
  # an earlier start of this id with no end line after it (an interruption
  # before any file existed): said before the id starts again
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
  gates_failed_line "$id"          # whatever the exit code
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
    exit 0;;
  dry)
    ids="${ARGS:-$IDS}"
    for id in $ids; do
      set_env "$id"
      echo "$id tag $TAG: $(env | grep -E '^(T3|WB1_|WB1R_)' | sort | tr '\n' ' ')"
    done
    echo
    echo "table set $L; grids FPMLOW=$FPMLOW FPMX=$FPMX WSX=$WSX WTS=$WTS KW=$KW"
    WB1_SAMPLE=cand WB1_LIST=v4 py -X utf8 calcs/dr4_wb1_real_queue.py figures $L
    gate_pass || echo "(start and run refuse while the gate does not read PASS)";;
  run)
    set -- $ARGS
    [ "$#" -eq 1 ] || { echo "usage: run <one id>"; exit 2; }
    is_id "$1" || { echo "run: $1 is not an id of set $L"; exit 2; }
    gate_pass || exit 5
    take_lock
    run_one "$1"; exit $?;;
  start)
    [ "${WB1R_QUEUE_GO:-}" = "1" ] || { echo "start needs WB1R_QUEUE_GO=1"; exit 2; }
    set -- $ARGS
    np_=${1:-12}; filt=${2:-}
    case "$np_" in ''|*[!0-9]*) echo "start: N must be a number ($np_)"; exit 2;; esac
    case "$filt" in ''|n) ;; *) echo "start: the only filter is n (the nested ids), not $filt"; exit 2;; esac
    [ "$#" -le 2 ] || { echo "usage: start [N [n]]"; exit 2; }
    gate_pass || exit 5
    [ -f "$FAILED" ] && { echo "$FAILED exists: a failed id; inspect it, then recover it"; exit 6; }
    take_lock
    for id in $IDS; do
      if [ "$filt" = "n" ]; then case "$id" in *rnp*) ;; *) continue;; esac; fi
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
    exit 0;;
  recover)
    set -- $ARGS
    [ "$#" -eq 1 ] || { echo "usage: recover <one id>"; exit 2; }
    is_id "$1" || { echo "recover: $1 is not an id of the queue (set $L)"; exit 2; }
    take_lock
    set_env "$1"
    if gates_failed_line "$1"; then
      echo "$1: its fit printed a failed-gates line; it cannot be recovered and this stops the test"; exit 3
    fi
    py -X utf8 calcs/dr4_wb1_real_queue.py recoverable "$1" "$TAG" "$POP" "$LOG" || exit 3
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
  *) echo "usage: [k] list | dry [ids] | run <id> | start [N [n]] | recover <id>"; exit 2;;
esac
