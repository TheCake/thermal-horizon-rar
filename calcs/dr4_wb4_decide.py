# -*- coding: utf-8 -*-
"""
WB4, THE DECISION PROGRAM OF THE THIRD SUCCESSOR: a copy of calcs/dr4_wb3_decide.py with the smallest diff that
implements the design of WB4: WB3 with ONE repair and fresh random numbers. The noise-factor grid has fourteen nodes,
WB3's twelve followed by 23.1 and 32.3 (tables wb4q<H>w20rnp<P>, calcs/dr4_wb4_join.py, SHA-256 list
data/dr4_wb4_tables.sha256); every seed base of the SEED table is WB3's raised by 1,000,000,000 (no mock or reference
sky of WB3 is drawn again; the repeat stays base + 500). Everything else is WB3's, by the same code. Configuration
calcs/dr4_wb4_cfg.json (override WB4_CFG for trials and rehearsals). Outputs data/dr4_wb4_decide_*, gates
data/dr4_wb4_gate_*. Environment WB4_AS_WB3=1: every setting, grid, table, hash list, seed and line is WB3's (identity
mode), outputs data/dr4_wb4id_*. WB3's own identity mode (WB3_AS_WB2) is not a mode of this program: it is refused at
start and its branches stay as dead code (WB3_ID is False). No mode writes a name of WB1, WB2 or WB3. The text below is
WB3's.

WB3, THE DECISION PROGRAM OF THE SECOND SUCCESSOR: a copy of calcs/dr4_wb2_decide.py with the smallest diff that
implements the design of WB3: one eccentricity weight (0.20, calcs/dr4_wb3_cfg.json), both H0 values as in WB2; the
companion scale on 0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0 and the second width on 0, 0.045, 0.1, 0.2, 0.3, 0.45 km/s, read
from the tables wb3q<H>w20rnp<P> (calcs/dr4_wb3_join.py) whose SHA-256 list data/dr4_wb3_tables.sha256 replaces the
queue-log gate; the weight clause of the edge rule is not read when the weight axis has one node (both places); the
error rates: the three registered truths and the width truths, new seeds, at most 5 wrong words and at most 2 wrong
letters of 200 per registered truth, read only with at least 150 of 200 completed, no eccentricity truths. Outputs data/dr4_wb3_decide_*, gates
data/dr4_wb3_gate_*. Environment WB3_AS_WB2=1: every setting, grid, tag, seed and line is WB2's (identity mode),
outputs data/dr4_wb3id_*. No mode writes a name of WB1 or WB2. The text below is WB2's.

WB2, THE DECISION PROGRAM OF THE SUCCESSOR TEST: a copy of calcs/dr4_wb1_decide.py with the smallest diff
that implements PREREG-DR4-WB2.md, section 3 (clean strata, item 1; eccentricity weights, item 3 and
section 4; f_c box, item 4; nothing held, item 5; error-rate truths drawn from the close-pair result, items 6
and 7 (`rates` needs --b1); Test 4 on the box in use; no power mark 2, item 8 and section 5). Every changed
setting is read from calcs/dr4_wb2_cfg.json (its SHA-256 is printed in every output); a value "NOT FIXED"
refuses every step but `setting`. Environment WB2_AS_WB1=1: every setting takes WB1's value (identity
mode, outputs data/dr4_wb2id_*). Outputs data/dr4_wb2_decide_*, gates data/dr4_wb2_gate_*; no mode writes
a name of WB1 (guard_write). Power mark 2 and its resolve are refused in both modes. New step:
  setting [--trial [suffix]]  a descriptive print on the close pairs (data/dr4_wb2_setting.txt; trial
                             data/dr4_wb2_decide_trial_setting[_suffix].txt, re-runnable under a new suffix)
The text below is WB1's.

WB1, THE DECISION PROGRAM of the DR4 wide-binary test (Newtonian gravity against
the Cadoni-Tuveri law at its predicted strength). Rules: the registration of the
test, PREREG-DR4-WB1.md (Sections 4 to 12).

Built on the reader of the full configuration, calcs/dr4_wb1_power_full.py, which
is IMPORTED, not edited: its per-bin reading, marginalization, drawing, averaging
and line functions are used as they stand. The loading of the tables is this
file's own (load_run_x, unit_tables): a copy of the reader's arithmetic with the
grids declared for each table set (PREREG-DR4-WB1.md, Section 4) and checked by value against what
the tables store. The reader parses
its command line at import; it is handed the harmless mode `shapes` and a path
that is never written.

THE LETTERS are the small functions word(), conj_arr() / conjunctions(),
candidate(), side_holds(), cell_of(), wide_rule(), f1_verdict(), resolve_words() in
the block "RULES"; everything else is machinery.

REAL MODES (list q, no --rehearsal): no override of a registered value is accepted;
names are fixed (data/dr4_wb1_decide_<name>.txt and .pkl); a result is never
overwritten; it is written before anything of it is printed; every step records
the SHA-256 of its inputs and verifies those of the step before; a failed check
means verdict FAIL, no gate file, exit 1. The read writes no result file of any
kind unless its result is complete: a failure or an interruption after its attempt
file appends one line to that file and nothing else (PREREG-DR4-WB1.md, Section 12). Class real
refuses to run while a switch of the side reading (SIDE_BINDS, PREREG-DR4-WB1.md, Sections 7 and 10) is unset.
  mark2 [--repeat]
  resolve mark2 | resolve mark3                  (the near-the-mark repeat, PREREG-DR4-WB1.md, Section 6)
  b1 --data <npz> --pairs <csv> --mark2 <pkl> --units n|all
  mark3 ref <H> <r> <d> | mark3 reach <H> <r> <d> | mark3 combine   (--b1 <pkl> [--repeat])
  read --mark3 <pkl> [--resolved <pkl>] --data <npz> --pairs <csv>
  cells --read <pkl> --test4 <file>
  rates <N|CT1|CT08|N-ecc|CT1-ecc|CT08-ecc> <k0> <k1> ; rates combine --candidates <list> (the gate of the error
                                                 rates and of the eccentricity truths, PREREG-DR4-WB1.md, Section 10)
  others --read <pkl> --mark3 <pkl> --data <npz> --pairs <csv>   (the four readings with rho 0 and 1, after the
                                                 letter; they fire nothing; PREREG-DR4-WB1.md, Section 7)
The real set q decides on two readings (rho nested, the two boost tables).
TRIALS (any list, registered values; class 'trial', refused by every real mode):
  rates <truth> <k0> <k1> --list h ; rates combine --list h      (PREREG-DR4-WB1.md, Section 10)
  gate4ql ; gatefull                                                   (identity gates)
REHEARSAL (--rehearsal: overrides allowed, names dr4_wb1_decide_rehearsal_*, gates
and work files in the rehearsal directory, class 'rehearsal'):
  rehearse units | chain | skies | rates
"""
import os
import sys
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '1')
import argparse
import copy
import csv
import datetime
import hashlib
import io
import json
import pickle
import re
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
T0 = time.time()

_argv = sys.argv
ENV0 = dict(os.environ)                  # the environment before the reader's imports set T3_ROT
_never = os.path.join(tempfile.gettempdir(), f'wb1_decide_import_{os.getpid()}_never_written.txt')
sys.argv = [os.path.join(HERE, 'dr4_wb1_power_full.py'), 'shapes', _never]
import dr4_wb1_power_full as F          # noqa: E402
sys.argv = _argv
import numpy as np                       # noqa: E402
from scipy.special import logsumexp      # noqa: E402

CLEAN, ALLQ, DIRS = F.CLEAN, F.ALLQ, F.DIRS
G2 = F.G2
PRINT = dict(quiet=False)


def mask_paths(s):
    """outside class real no absolute local path is printed or written: the temporary root of the run
    reads <T>, the repository root <repo> (both spellings of the separator, and the doubled backslash of
    a repr; case ignored)"""
    if RUN.get('cls') == 'real':
        return s
    for root_, tag_ in ((RUN.get('tmp'), '<T>'), (ROOT, '<repo>')):
        if root_:
            for v_ in sorted({root_, root_.replace('\\', '/'), root_.replace('\\', '\\\\')}, key=len, reverse=True):
                s = re.sub(re.escape(v_), lambda m_: tag_, s, flags=re.I)
    return s


def out(s=''):
    """every line goes to the output; real modes print only after the files are written; outside
    class real the local roots are masked (mask_paths)"""
    s = mask_paths(str(s))
    F.LINES.append(s)
    if not PRINT['quiet']:
        print(s, flush=True)


F.out = out                              # the reader's own lines go the same way


def check(name, ok, txt):
    F.CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


F.check = check


def checks_ok():
    return all(ok for _, ok in F.CHECKS)


def failed_checks():
    return [n for n, ok in F.CHECKS if not ok]


# ------------------------------------------------------------ registered constants
SEED = dict(mark2=20261220, mark3=20261221, boot=20261222, rates=20261223)
REPEAT_OFFSET = 500
NREF = dict(mark2=500, mark3=2000, rates=200)
N_MOCK = 500                  # mock real skies: the first 500 central reference skies (PREREG-DR4-WB1.md, Section 6)
N_MOCK_BOOT, N_RES, RES_HOLD = 200, 100, 95     # reach with the bootstrap (PREREG-DR4-WB1.md, Section 6)
N_MOCK_STOP = dict(mark2=500, mark3=200)        # the mock STOP (PREREG-DR4-WB1.md, Section 4)
N_BOOT, BOOT_HOLD = 2000, 1900                  # the read (PREREG-DR4-WB1.md, Section 7)
N_WDEV = 500                  # the wide-bin rule's reference (PREREG-DR4-WB1.md, Section 7)
N_GOF = 500                   # close-bin goodness of fit (PREREG-DR4-WB1.md, Section 9, step 5)
REACH_P = 0.50
T_DET, T_SUP, T_LIM = 25.0, 10.0, 10.0
P_HI, P_LO, CAP = 0.05, 0.01, 0.01
WIDE_P = 0.01
EDGE_SHARE, EDGE_W, STOP_SHARE, STOP_MOCK_SHARE = 0.10, 0.50, 0.50, 0.20
NEAR_SHARE, NEAR_O = (0.45, 0.55), (0.08, 0.12)
FC_LO0, FC_HI0 = 0.10, 0.35
FW_MAX = 0.50
DELTAS, DELTAS_SIDE = (-0.10, 0.0, 0.10), (-0.20, 0.0, 0.20)
# PREREG-DR4-WB1.md, Sections 7, 7b and 10: the side reading with the wider box binds the letters of a
# direction when its switch is on (True: binding, False: not binding; None would be unset, and class real
# refuses to run with an unset switch). Every outcome is printed without and with the side reading. Both are
# set ON (binding), without a rule (the fast route, 2026-12-18):
SIDE_BIND_UPWARD = True       # the upward letters (DETECTION and SUPPORT)
SIDE_BIND_LIMIT = True        # LIMIT
SIDE_BINDS = dict(upward=SIDE_BIND_UPWARD, limit=SIDE_BIND_LIMIT)
# PREREG-DR4-WB1.md, Section 7: where the read requires the sign clauses of a letter. 'sky': on the sky
# itself; 'half': in at least half of the bootstrap resamples instead (word and threshold stay on the sky
# and in at least 1,900 of 2,000 resamples). Set at the freeze; None = unset: class real refuses to run,
# trials and rehearsals apply 'sky' and print the letter of both forms. THE LINE SET AT THE FREEZE:
CLAUSES_FORM = 'sky'          # 'sky' or 'half' (set: the first form stays, by the trials of 2026-12-18)
# PREREG-DR4-WB1.md, Section 7: how the bootstrap of the read (2,000 resamples) and of the reach at power mark 3
# (100 resamples) holds a letter, the same for every letter. 'A': the word and the threshold in every read in at
# least 95 per cent of the resamples; 'B': the same in at least 80 per cent; 'C': T of the letter's sign in every
# read in at least 95 per cent of the resamples, the word and the threshold read on the sky itself. None = unset:
# class real refuses to run; trials and rehearsals judge by 'A' and say so. THE LINE SET BY THE AUTHOR:
BOOT_FORM = 'C'               # set: form C (the fast route, 2026-12-18); A and B are printed beside it
BOOT_SHARE = dict(A=0.95, B=0.80, C=0.95)
OLD_PINS = (0.10, 0.20, 0.35)
NESTED = 'n'
KW_VALUES = (0.25, 0.35, 0.5, 0.7)                   # the forecast and stand-in sets f, g, h
KW_REAL = (0.25, 0.35, 0.5, 0.7, 1.0, 1.4)           # PREREG-DR4-WB1.md, Section 4: the real set q and the set k
KW_EDR3 = (0.25, 0.35, 0.5, 0.7)    # the scale grid of the corrected EDR3 tables whose best nodes the settings take
KW_ASDR4 = 0.5                      # PREREG-DR4-WB1.md, Section 6: the companion motion scale in the setting "as DR4"
FF_VALUES = (0.05, 0.10)
SQ_VALUES = (0.0, 0.1, 0.2, 0.3)
WS_BASE = (0.0, 0.045, 0.10, 0.20)
W_BASE = (0.10, 0.15, 0.20)
# PREREG-DR4-WB1.md, Section 4: no rebuild; every clause of the edge rule other than the growth of the f_c box
# is a STOP of b1
STOP_KINDS = ('ws_stop', 'w_stop', 'sq_stop', 'kw_stop')            # PREREG-DR4-WB1.md, Section 4: no corner clause
# PREREG-DR4-WB1.md, Section 4: the grids each table set declares (the real set q: PREREG-DR4-WB1.md, Section 4 (a)); checked by value
FPM_REAL = (0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0, 8.4, 11.8, 16.5)
GOF_OFFSET, EDGE_OFFSET = 20_000_000, 10_000_000
RATES_MOCK_OFFSET, RATES_REF_OFFSET, RATES_GOF_OFFSET = 40_000_000, 50_000_000, 30_000_000
GATE_B1 = os.path.join(ROOT, 'data', 'dr4_wb1_gate_B1.txt')
GATE_MARK3 = os.path.join(ROOT, 'data', 'dr4_wb1_gate_mark3.txt')
GATE_MARK2 = os.path.join(ROOT, 'data', 'dr4_wb1_gate_mark2.txt')       # PREREG-DR4-WB1.md, Section 6
GATE_A = os.path.join(ROOT, 'data', 'dr4_wb1_gate_A.txt')               # written by the data side
# PREREG-DR4-WB1.md, Section 10: the gate of the error rates and the truths of the eccentricity weight on the real tables
GATE_RATES = os.path.join(ROOT, 'data', 'dr4_wb1_gate_rates.txt')
REAL_LIST = 'q'
R_FORMAT_LISTS = ('h', 'q', 'k')
QLOGS = {'h': os.path.join(ROOT, 'data', 'dr4_wb1.log'), 'q': os.path.join(ROOT, 'data', 'dr4_wb1_real.log'),
         'k': os.path.join(ROOT, 'data', 'dr4_wb1_k.log')}
# the units each table set declares (rho options; every boost table of the configuration): the real set q and the
# forecast set h six units, the set k the two nested units only (trial and rehearsal classes); 'fk' = the stand-in
# tables of f declared like k (two nested units), for rehearsals of a two-unit list
SET_UNITS = {'q': ('n',), 'h': ('n', '0', '1'), 'k': ('n',), 'f': ('n', '0', '1'), 'fk': ('n',)}
# PREREG-DR4-WB1.md, Section 7: the real set q decides on two readings (rho nested, the two boost tables); the four
# readings with rho 0 and 1 are read after the letter by the mode `others`, which fires nothing
OTHER_RS = ('0', '1')
# the switches of the identity gates (fixed in real modes; set by a rehearsal or a gate)
SW = dict(truths='posterior', caps=True, clauses='outside')
RUN = dict(cls='trial', tmp=None, prefix='dr4_wb1_decide_trial_', real=False, qlog=None)
# the rehearsal marker of the data side's gates (calcs/dr4_wb1_real.py MARK): every gate this
# program writes in class rehearsal carries it; a real gate must not
MARK = 'rehearsal: STAND-IN (checks only; no real mode accepts it)'
PREFIX = dict(real='dr4_wb1_decide_', rehearsal='dr4_wb1_decide_rehearsal_', trial='dr4_wb1_decide_trial_')
DATA_DIR = os.path.join(ROOT, 'data')

# ------------------------------------------------------------ WB2: the configuration (PREREG-DR4-WB2.md, sections 3 to 5)
WB1_PROGRAM_SHA = '291d4944fdb90cb555571f9bb01183363a6a43d4e8207b0f0cb60cf796850e6a'   # PREREG-DR4-WB1.md, Section 13
if any(os.environ.get(k_) for k_ in ('WB2_AS_WB1', 'WB2_CFG', 'WB3_AS_WB2', 'WB3_CFG')):
    sys.exit('dr4_wb4_decide: WB2_AS_WB1 / WB2_CFG / WB3_AS_WB2 / WB3_CFG are set; this program has no mode of WB1 or '
             'WB2 and its override is WB4_CFG (unset them)')
WB2_ID = False                # WB3: WB1's identity mode of the copied program is not a mode of this one
WB3_ID = False                # WB4: WB2's identity mode of WB3's program is not a mode of this one (its branches: dead code)
WB4_ID = os.environ.get('WB4_AS_WB3') == '1'           # WB4 identity mode: every setting is WB3's, new names only
NOT_FIXED = 'NOT FIXED'
CFG2_NAME = 'dr4_wb3_cfg.json' if WB4_ID else 'dr4_wb4_cfg.json'
CFG2_PATH = os.path.abspath(os.environ.get('WB4_CFG') or os.path.join(HERE, CFG2_NAME))
CFG2_OWN = os.path.normcase(CFG2_PATH) == os.path.normcase(os.path.abspath(os.path.join(HERE, CFG2_NAME)))
with open(CFG2_PATH, 'rb') as _fi:
    _raw2 = _fi.read()
CFG2_SHA = hashlib.sha256(_raw2).hexdigest()
CFG2 = json.loads(_raw2.decode('utf-8'))
S2_KEYS = ('clean', 'weights', 'box', 't4_clause')   # PREREG-DR4-WB2.md, section 3, items 5-7: nothing held, no centre; the truths are posterior draws
WB1_S2 = dict(clean=[0, 1, 2], weights=[0.10, 0.15, 0.20], box=[0.10, 0.35], t4_clause=True)
S2 = dict(WB1_S2, mark2=True) if WB2_ID else dict({k: CFG2.get(k, NOT_FIXED) for k in S2_KEYS}, mark2=False)
TEST = 'WB3' if WB4_ID else 'WB4'
TAG2 = 'wb4id' if WB4_ID else 'wb4'
if not WB3_ID:
    # WB3: the grids of the merged tables (calcs/dr4_wb3_join.py) and the new seed base of the error rates (no mock sky
    # of WB2 is reused: WB2's rates seeds lie below 2.0e8, these from 1.02e9 to below 1.2e9, inside 32 bits)
    KW_REAL = (0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0)
    WS_BASE = (0.0, 0.045, 0.10, 0.20, 0.30, 0.45)
    SEED['rates'] = 1_020_261_223
TABLES_SHA_LIST = os.path.join(ROOT, 'data', 'dr4_wb3_tables.sha256')     # WB3: written by calcs/dr4_wb3_join.py
if WB3_ID:
    print("IDENTITY MODE: WB2's configuration, outputs under dr4_wb3id_*, not a step of WB3", flush=True)
# WB4: the fourteen noise factors (WB3's twelve, then 23.1 and 32.3), the hash list of the wb4 tables and every seed base
# of the SEED table raised by 1,000,000,000 against WB3's (WB3: mark2 20,261,220, mark3 20,261,221, boot 20,261,222,
# rates 1,020,261,223 -> 1,020,261,220 / 1,020,261,221 / 1,020,261,222 / 2,020,261,223); the offsets added to them
# (REPEAT_OFFSET 500 and the others) are WB3's. Identity mode (WB4_AS_WB3=1): all of these are WB3's.
FPM_WB4 = (0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0, 8.4, 11.8, 16.5, 23.1, 32.3)
WB4_SEED_RAISE = 1_000_000_000
if not WB4_ID:
    if FPM_REAL + (23.1, 32.3) != FPM_WB4:
        sys.exit('dr4_wb4_decide: the twelve factors of WB3 are not the first twelve of WB4; the run stops')
    FPM_REAL = FPM_WB4
    for k_ in SEED:
        SEED[k_] += WB4_SEED_RAISE
    TABLES_SHA_LIST = os.path.join(ROOT, 'data', 'dr4_wb4_tables.sha256')   # WB4: written by calcs/dr4_wb4_join.py list
else:
    print("IDENTITY MODE: WB3's configuration, outputs under dr4_wb4id_*, not a step of WB4", flush=True)
FPM_WORD = {12: 'twelve', 14: 'fourteen'}[len(FPM_REAL)]


def W_REH():
    """WB3: the weight of the rehearsal's own mock skies: WB2's 0.15 in identity mode, else the configuration's one weight
    (unit_tables loads only the configuration's weights)"""
    return F.W_CENTRE if WB3_ID else W_BASE[0]




def s2_unfixed(keys=S2_KEYS):
    """the settings of the configuration still marked NOT FIXED (anywhere inside a value)"""
    return [k for k in keys if NOT_FIXED in json.dumps(S2.get(k))]


def s2_line():
    return (f'configuration {os.path.relpath(CFG2_PATH, ROOT).replace(os.sep, "/")} SHA-256 {CFG2_SHA}; mode '
            + ('IDENTITY (WB2_AS_WB1=1: every setting is WB1\'s)' if WB2_ID else TEST) + '; settings '
            + json.dumps({k: S2[k] for k in S2_KEYS + ('mark2',)}))


# PREREG-DR4-WB2.md, section 3, item 1: the clean strata (the reader's own functions read F.CLEAN at call time)
CLEAN = tuple(S2['clean']) if not s2_unfixed(('clean',)) else (0, 1)
F.CLEAN = CLEAN
# PREREG-DR4-WB2.md, section 3, item 3 and section 4: the weight list (None while NOT FIXED: only `setting` runs, on the weights whose tables exist)
W_BASE = tuple(S2['weights']) if not s2_unfixed(('weights',)) else None
# PREREG-DR4-WB2.md, section 3, item 4: the f_c box at the start (the growth to 0.45 and the STOP clauses unchanged)
if not s2_unfixed(('box',)):
    FC_LO0, FC_HI0 = float(S2['box'][0]), float(S2['box'][1])
# A1: the sign of T_4 a clause of every letter (WB1: always; identity mode ignores the key). A value other than true or
# false refuses every step (s2_unfixed below treats it as not fixed)
T4_CLAUSE = True if WB2_ID else S2['t4_clause']
if not WB2_ID and not isinstance(T4_CLAUSE, bool):
    S2['t4_clause'] = NOT_FIXED
# outputs and gates under the new names only
PREFIX = {k: v.replace('dr4_wb1_', f'dr4_{TAG2}_') for k, v in PREFIX.items()}
GATE_B1 = os.path.join(ROOT, 'data', f'dr4_{TAG2}_gate_B1.txt')
GATE_MARK3 = os.path.join(ROOT, 'data', f'dr4_{TAG2}_gate_mark3.txt')
GATE_RATES = os.path.join(ROOT, 'data', f'dr4_{TAG2}_gate_rates.txt')
# GATE_A and GATE_MARK2 stay WB1's: read only (the data side's gate A; the mark-2 gate the close-pair data recorded)
# PREREG-DR4-WB2.md, section 4: the queue logs of the set q: WB1's, and the log of the new weights' tables if it exists
# (calcs/dr4_wb2_tables_queue.py)
if not WB2_ID:                 # identity mode: WB1's one log, as WB1 reads it
    QLOGS['q'] = [QLOGS['q'], os.path.join(ROOT, 'data', 'dr4_wb2_tables.log')]
W_NEW = (0.25, 0.30)          # PREREG-DR4-WB2.md, section 4: the weights of the tables built for WB2 (tags wb2q...)
# the names the WB2 data side (calcs/dr4_wb2_data.py) writes for all pairs after pull B2; the read of class real takes these only
_DT = 'wb3' if WB4_ID else 'wb4'     # WB4: the names of the WB4 data side (identity mode: WB3's, read only)
WB2_DATA = dict(data=os.path.join(ROOT, 'data', f'dr4_{_DT}_data_all.npz'),
                pairs=os.path.join(ROOT, 'data', f'dr4_{_DT}_data_all_pairs.csv'),
                test4csv=os.path.join(ROOT, 'data', f'dr4_{_DT}_data_all_test4.csv'))


def is_real_name(path):
    """a name only class real may write: the two gates, and every data/dr4_wb1_decide_*
    that is not a rehearsal's or a trial's (results, attempt files, work directories)"""
    a = os.path.normcase(os.path.abspath(path))
    if a in (os.path.normcase(GATE_B1), os.path.normcase(GATE_MARK3), os.path.normcase(GATE_MARK2),
             os.path.normcase(GATE_RATES)):
        return True
    d, b = os.path.split(a)
    while d != os.path.dirname(d) and os.path.normcase(d) != os.path.normcase(DATA_DIR):
        d, b = os.path.dirname(d), os.path.basename(d)
    if os.path.normcase(d) != os.path.normcase(DATA_DIR):
        return False
    return (b.startswith(PREFIX['real']) and not b.startswith(PREFIX['rehearsal'])
            and not b.startswith(PREFIX['trial']))


def wb1_name(path):
    """WB2: a path with any part named dr4_wb1* (an output, gate, work directory or attempt file of WB1)"""
    return any(x.lower().startswith(('dr4_wb1', 'dr4_wb2', 'dr4_wb3')) for x in os.path.normpath(os.path.abspath(path)).split(os.sep))   # WB3: WB2's names too


def guard_write(path):
    """no class but real produces or overwrites a real name; nothing is overwritten"""
    if wb1_name(path):
        sys.exit(f'dr4_wb2_decide: {path} is a name of WB1; no mode of this program writes it')
    if is_real_name(path) and RUN['cls'] != 'real':
        sys.exit(f'dr4_wb1_decide: class {RUN["cls"]} may not write the real name {path}')
    if os.path.exists(path):
        sys.exit(f'dr4_wb1_decide: {path} exists; nothing is overwritten (each step runs once)')


def write_atomic(path, data):
    """publishing a file: the bytes to a temporary name of this process (flush, fsync), then
    an exclusive rename (os.rename refuses an existing destination on Windows); a destination
    that appears meanwhile means another run published it: exit, nothing written. An error of
    the publish itself (a full disk, a file held by a scanner) is retried a few times and then
    leaves no file of any status, so the step stays resumable"""
    guard_write(path)
    tmp = f'{path}.partial{os.getpid()}'
    for i in range(3):
        try:
            with open(tmp, 'wb') as fo:
                fo.write(data)
                fo.flush()
                os.fsync(fo.fileno())
            publish_exclusive(tmp, path)
            break
        except FileExistsError:
            if os.path.exists(tmp):
                os.remove(tmp)
            sys.exit(f'dr4_wb1_decide: {path} is already published by another run; nothing written')
        except OSError:
            if os.path.exists(tmp):
                try:
                    os.remove(tmp)
                except OSError:
                    pass
            if i == 2:
                raise
            time.sleep(1 + 2*i)
    return sha256_file(path)


def publish_exclusive(tmp, path, nt=None):
    """move tmp to path only if path does not exist (FileExistsError otherwise): os.rename on
    Windows refuses an existing destination; elsewhere os.rename would overwrite, so a hard link
    (which refuses an existing name on every system) and then the unlink of tmp (PREREG-DR4-WB1.md, Section 12);
    nt: the branch, for the test only"""
    if (os.name == 'nt') if nt is None else nt:
        os.rename(tmp, path)
    else:
        os.link(tmp, path)
        try:
            os.unlink(tmp)
        except OSError:
            pass                      # the destination is published; a stray partial file is inert


def stamp():
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')


def rel(p):
    return F.rel(p)


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fi:
        for b in iter(lambda: fi.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def sha256_text(t):
    return hashlib.sha256(t.encode('utf-8')).hexdigest()


PROGRAM_SHA = sha256_file(os.path.abspath(__file__))


def ends(vals):
    """the indices of the lowest and the highest value (never by position)"""
    v = np.asarray(vals, float)
    return int(np.argmin(v)), int(np.argmax(v))


# ------------------------------------------------------------ configuration and tables
def cfg_of(lst, alias=False, set_='', root=None):
    """the configuration of a table set; root = the directory of the tables. PREREG-DR4-WB1.md, Section 4:
    the noise-factor grid is the one the set declares (q: the twelve registered factors of
    PREREG-DR4-WB1.md, Section 4 (a); f: the stand-in tables' eight; h: the forecast tables' ten); load_run_x checks
    every table against it by value, with the spreads, the amplitude nodes and the weight"""
    tab_lst = 'f' if lst == 'fk' else lst            # the stand-in 'fk' reads the tables of f
    if alias or lst == 'fk':
        c = dict(F.CFG_FULL, name='alias', list=tab_lst, amps=(0.0, 1.0), fcgrid=F.FC_COARSE,
                 fpmgrid=tuple(F.FPM_EDR3), truth_amps=(0.0, 1.0), asdr4_fpm=(1.2, 1.2, 3.0),
                 alias_r=True)
    else:
        c = dict(F.CFG_FULL, list=lst)
    c['wsgrid'] = WS_BASE if lst in ('q', 'k') else (0.0, 0.045, 0.10, 0.20)   # WB3: the stand-in sets keep WB2's four widths
    c['weights'] = W_BASE
    c['set'] = set_
    c['root'] = root or 'data'
    declared = {'q': FPM_REAL, 'k': FPM_REAL, 'f': tuple(F.FPM_EDR3), 'fk': tuple(F.FPM_EDR3), 'h': tuple(F.FPM_FULL)}
    kw_declared = {'q': KW_REAL, 'k': KW_REAL, 'f': KW_VALUES, 'fk': KW_VALUES, 'h': KW_VALUES}
    if lst not in declared:
        sys.exit(f'dr4_wb1_decide: no grid is declared for the table set {lst!r}')
    c['fpmgrid'] = declared[lst]
    c['kwgrid'] = kw_declared[lst]
    c['rs'] = SET_UNITS[lst]                         # the list's own declaration of its units
    c['units_list'] = lst
    return c


def tag_of(cfg, h, w, r, p):
    ww = f'{int(round(w*100)):02d}'
    L = cfg['list'] + cfg.get('set', '')
    if cfg['list'] in R_FORMAT_LISTS:
        if cfg['list'] == 'q' and not WB3_ID:
            return f'{"wb3" if WB4_ID else "wb4"}{L}{h}w{ww}r{r}p{p}'   # WB4: the merged tables (calcs/dr4_wb4_join.py); identity: WB3's
        if cfg['list'] == 'q' and any(abs(w - x) < 1e-9 for x in W_NEW):
            return f'wb2{L}{h}w{ww}r{r}p{p}'          # PREREG-DR4-WB2.md, section 4: the new weights' tables (calcs/dr4_wb2_tables_queue.py)
        return f'wb1{L}{h}w{ww}r{r}p{p}'
    assert r == 'n' or cfg['alias_r'], (cfg['list'], r)
    return f'wb1{L}{h}w{ww}p{p}'


F.tag_of = tag_of                        # used by the reader's own functions (gatefull)


def kw_declared(tag):
    """the companion-motion-scale grid a table was built with, as the queue of the builder declares it by the tag's
    class (calcs/dr4_wb1_real_queue.py: KW6 for its six-node classes, KW4 otherwise), read from that file's text"""
    if 'kw' not in KW_DECL:
        t = io.open(os.path.join(HERE, 'dr4_wb1_real_queue.py'), encoding='utf-8').read()
        g = lambda nm: re.search(rf"^{nm} = '([^']*)'", t, re.M).group(1)
        KW_DECL['kw'] = (tuple(float(x) for x in g('KW4').split(',')), tuple(float(x) for x in g('KW6').split(',')),
                         tuple(re.findall(r"'([^']+)'", re.search(r'^KW6_CLASSES = \(([^)]*)\)', t, re.M).group(1))))
    if 'kw2' not in KW_DECL:                  # PREREG-DR4-WB2.md, section 4: the queue of the new weights' tables declares its own classes
        t = io.open(os.path.join(HERE, 'dr4_wb2_tables_queue.py'), encoding='utf-8').read()
        g = lambda nm: re.search(rf"^{nm} = '([^']*)'", t, re.M).group(1)
        KW_DECL['kw2'] = (tuple(float(x) for x in g('KW4').split(',')), tuple(float(x) for x in g('KW6').split(',')),
                          tuple(re.findall(r"'([^']+)'", re.search(r'^KW6_CLASSES = \(([^)]*)\)', t, re.M).group(1))))
    if tag.startswith('wb4'):                 # WB4: the grid the join program declares for its tables (KW, read from its text)
        if 'kw4' not in KW_DECL:
            t = io.open(os.path.join(HERE, 'dr4_wb4_join.py'), encoding='utf-8').read()
            KW_DECL['kw4'] = tuple(float(x) for x in re.search(r"^KW = \(([^)]*)\)", t, re.M).group(1).split(','))
        return KW_DECL['kw4']
    if tag.startswith('wb3'):                 # WB3: the grid the join program declares for its tables (KW3, read from its text)
        if 'kw3' not in KW_DECL:
            t = io.open(os.path.join(HERE, 'dr4_wb3_join.py'), encoding='utf-8').read()
            KW_DECL['kw3'] = tuple(float(x) for x in re.search(r"^KW3 = '([^']*)'", t, re.M).group(1).split(','))
        return KW_DECL['kw3']
    if tag.startswith('wb2'):
        kw4, kw6, cls6 = KW_DECL['kw2']
        return kw6 if tag.startswith(cls6) else kw4
    kw4, kw6, cls6 = KW_DECL['kw']
    return kw6 if tag.startswith(cls6) else kw4


KW_DECL = {}


def setting_nodes_v(cfg, nodes, st, a):
    """the reader's setting_nodes, with the companion motion scale taken by VALUE: the reader carries the index of
    the EDR3 best node (on the EDR3 tables' four-node grid KW_EDR3) over to the configuration's grid; here the
    value is read on KW_EDR3 and placed on the configuration's grid by value; in the setting "as DR4" it must be
    KW_ASDR4 (0.5) on every grid"""
    nd, notes = F.setting_nodes(cfg, nodes, st, a)
    if 'edr3' not in KW_DECL:
        t = io.open(os.path.join(HERE, 'stage4qg_runk.py'), encoding='utf-8').read()
        KW_DECL['edr3'] = tuple(float(x) for x in re.search(r'^KW_NEW = \[([^\]]*)\]', t, re.M).group(1).split(','))
    if KW_DECL['edr3'] != KW_EDR3:
        sys.exit(f'dr4_wb1_decide: the EDR3 tables\' scale grid {KW_DECL["edr3"]} (calcs/stage4qg_runk.py KW_NEW) is '
                 f'not {KW_EDR3}; the run stops')
    v = KW_EDR3[nd['kw']]
    grid = [round(x, 9) for x in cfg['kwgrid']]
    if (st == 'as DR4' and abs(v - KW_ASDR4) > 1e-12) or round(v, 9) not in grid:
        sys.exit(f'dr4_wb1_decide: the companion motion scale of the setting "{st}" is {v:g}, not '
                 f'{"the registered 0.5" if st == "as DR4" else "a node of the grid"} {list(cfg["kwgrid"])}; the run stops')
    return dict(nd, kw=grid.index(round(v, 9))), notes


def asdr4_check_wb2(cfg):
    """WB2 (PREREG-DR4-WB2.md, section 3, item 5) in place of the reader's rule of the setting "as DR4" (three clean strata,
    data/dr4_wb1_noise_check.txt): no noise factor is held, every truth of WB2 is a joint draw of the close-pair
    posterior, so the rule has no object; nothing is checked or stopped here"""
    out('  the setting "as DR4": its noise factors are not held in WB2 (PREREG-DR4-WB2.md, section 3, item 5; every truth a joint posterior draw)')


if not WB2_ID:
    F.asdr4_check = asdr4_check_wb2


def files_of(cfg, tag, p):
    return G2.files31(tag, 'BE', cfg['root'], seed=p)


def load_run_x(cfg, tag, pop, w):
    """F.load_run (9I only) with the grids of the configuration: the arithmetic is
    the reader's; the checks: stored amplitude nodes, noise factors (values and
    order), spreads, weight, strata, axis lengths (the second width from the
    configuration). A table that cannot be read as described stops the run."""
    f = files_of(cfg, tag, pop)
    for k in ('t9i', 'l9i'):
        if not os.path.exists(os.path.join(ROOT, f[k])):
            sys.exit(f'dr4_wb1_decide: {f[k]} absent; nothing written')
    with np.load(os.path.join(ROOT, f['t9i']), allow_pickle=True) as z:
        ag = [float(x) for x in z['A_FINE']]
        LNPI = np.asarray(z['LNPI'], float)
        D2 = np.asarray(z['D2'])
        fpm = tuple(float(x) for x in z['FPM'])
        sq = tuple(float(x) for x in z['SQ'])
        eta, wr = float(z['eta']), float(z['wr'])
        kwn = int(z['STD'].shape[5])
        kwv = tuple(float(x) for x in z['KW']) if 'KW' in z.files else None
        wsv = tuple(float(x) for x in z['WS']) if 'WS' in z.files else None      # WB3: stored by the join program
    lpp = np.load(os.path.join(ROOT, f['l9i']), mmap_mode='r')
    nkw = len(cfg['kwgrid'])
    want = (len(ag), 4, len(cfg['fcgrid']), 2, len(cfg['fpmgrid']), nkw, 4, len(cfg['wsgrid']), 4, 20, 6)
    ok = (abs(eta - F.ETA) < 1e-12 and abs(wr - w) < 1e-12 and kwn == nkw
          and (kwv is None or (len(kwv) == nkw and np.allclose(kwv, cfg['kwgrid'], atol=1e-12, rtol=0)))
          and len(kw_declared(tag)) == nkw and np.allclose(kw_declared(tag), cfg['kwgrid'], atol=1e-12, rtol=0)
          and len(LNPI) == len(cfg['fcgrid']) and len(fpm) == len(cfg['fpmgrid'])
          and np.allclose(fpm, cfg['fpmgrid'], atol=1e-12, rtol=0)
          and len(sq) == len(SQ_VALUES) and np.allclose(sq, SQ_VALUES, atol=1e-12, rtol=0)
          and len(ag) == len(cfg['amps']) and np.allclose(ag, sorted(cfg['amps']), atol=1e-12, rtol=0)
          and tuple(lpp.shape) == want
          and (wsv is None or (len(wsv) == len(cfg['wsgrid']) and np.allclose(wsv, cfg['wsgrid'], atol=1e-12, rtol=0)))
          and (not tag.startswith(('wb3', 'wb4')) or (kwv is not None and wsv is not None))     # WB3: KW and WS stored, checked above
          and (not tag.startswith('wb4') or (len(fpm) == len(FPM_WB4) and np.allclose(fpm, FPM_WB4, atol=1e-12, rtol=0)
                                            and tuple(cfg['fpmgrid']) == FPM_WB4)))   # WB4: the fourteen factors stored
    check(f'grid-{tag}', ok, f'stored amplitude nodes {ag}, noise factors {list(fpm)}, spreads '
          f'{list(sq)}, companion motion scale {list(kwv) if kwv else f"{kwn} nodes, values not stored in the table"} (the builder queue declares {list(kw_declared(tag))} for this tag), (eta, wr) '
          f'({eta}, {wr}), axis lengths {tuple(lpp.shape)}; needed {sorted(cfg["amps"])}, {list(cfg["fpmgrid"])}, '
          f'{list(SQ_VALUES)}, {list(cfg["kwgrid"])}, ({F.ETA}, {w}), {want}')
    if not ok:
        sys.exit(f'dr4_wb1_decide: {tag} cannot be read as described; the run stops, nothing written')
    src = [ag.index(a) for a in cfg['amps']]
    T = {}
    dims = None
    pbad = []
    for q in ALLQ:
        m = np.stack([np.asarray(lpp[i, q], dtype=float) for i in src])
        d = m.shape[:7]
        nb, nc = m.shape[7], m.shape[8]*m.shape[9]
        dims = dict(sh=d, nb=nb, nc=nc, nv=m.shape[8], ng=m.shape[9])
        m = np.ascontiguousarray(m.reshape(-1, nb, nc))
        bad = np.isnan(m)
        assert np.all(bad.all(axis=2) | (~bad).all(axis=2)), 'partial NaN bin'
        sk = bad.all(axis=2)
        if sk.any():
            sys.exit(f'dr4_wb1_decide: {tag}: missing bins (no probabilities); the run stops')
        m[bad] = 0.0
        ps = np.exp(m).sum(axis=2)
        if np.isposinf(m).any() or float(np.max(np.abs(ps - 1.0))) > 1e-9:
            pbad.append(q)
        T[q] = (m.reshape(m.shape[0], nb*nc), sk)
        del m, bad, ps
    check(f'probs-{tag}', not pbad, 'probabilities finite, not negative, summing to 1 per row, '
          f'stratum and bin' + (f'; failed in strata {pbad}' if pbad else ''))
    return dict(T=T, dims=dims, LNPI=LNPI, D2=D2, fpm=fpm)


TABLE_CACHE = {}


def unit_tables(cfg, h, r):
    """{'A': {w: tab}, 'B': {w: tab}}, pair counts per stratum and bin; r aliased to
    'n' for aliased tables"""
    rr = 'n' if cfg['alias_r'] else r
    key = (cfg['list'], cfg.get('set', ''), cfg['root'], h, rr, tuple(cfg['fpmgrid']),
           tuple(cfg['wsgrid']), tuple(cfg['weights']), tuple(cfg['amps']))
    if key not in TABLE_CACHE:
        halves = {'A': {}, 'B': {}}
        cq, lnpi = None, None
        for w in cfg['weights']:
            for hn, mem in (('A', F.HALF_A6), ('B', F.HALF_B6)):
                runs = [load_run_x(cfg, tag_of(cfg, h, w, rr, p), p, w) for p in mem]
                c0 = {q: np.asarray(runs[0]['D2'][q]).reshape(4, -1).sum(axis=1).astype(np.int64)
                      for q in ALLQ}
                for r_ in runs:
                    c = {q: np.asarray(r_['D2'][q]).reshape(4, -1).sum(axis=1).astype(np.int64)
                         for q in ALLQ}
                    if not all(np.array_equal(c[q], c0[q]) for q in ALLQ) or \
                            not np.array_equal(r_['LNPI'], runs[0]['LNPI']):
                        sys.exit('dr4_wb1_decide: pair counts or stored priors differ between '
                                 'populations; the run stops')
                halves[hn][w] = F.avg_runs(runs)
                if cq is None:
                    cq, lnpi = c0, runs[0]['LNPI']
                if not all(np.array_equal(c0[q], cq[q]) for q in ALLQ) or \
                        not np.array_equal(runs[0]['LNPI'], lnpi):
                    sys.exit('dr4_wb1_decide: pair counts or stored priors differ between weights; '
                             'the run stops')
                del runs
        TABLE_CACHE[key] = (halves, cq)
    return TABLE_CACHE[key]


def table_files(cfg, units):
    fl = []
    for (h, r) in units:
        rr = 'n' if cfg['alias_r'] else r
        for w in cfg['weights']:
            for p in F.POPS6:
                f = files_of(cfg, tag_of(cfg, h, w, rr, p), p)
                fl += [f['t9i'], f['l9i']]
    return sorted(set(fl))


def tables_hash(cfg, units):
    """one hash over the sorted (file, SHA-256) of every table read"""
    parts = [f'{os.path.basename(f)} {table_sha(f)}' for f in table_files(cfg, units)]
    return sha256_text('\n'.join(parts))


TSHA = {}


def table_sha(f):
    """WB3: the SHA-256 of a table file, computed once per process (the tables are read only; 2 GB each)"""
    k = os.path.normcase(os.path.abspath(os.path.join(ROOT, f)))
    if k not in TSHA:
        TSHA[k] = sha256_file(os.path.join(ROOT, f))
    return TSHA[k]


def gate_tables_list(cfg, rs):
    """WB3, in place of the queue-log gate: every table file of the configuration (each H0, weight, unit and population)
    is named in data/dr4_wb3_tables.sha256 (lines '<sha256>  <data/name>', written by calcs/dr4_wb3_join.py after its
    identity checks) with the SHA-256 recomputed here; a file absent, not listed or of another hash refuses"""
    if not os.path.isfile(TABLES_SHA_LIST):
        sys.exit(f'dr4_wb4_decide: {rel(TABLES_SHA_LIST)} absent: the tables list of {TEST} does not open; nothing written')
    listed = {}
    for ln in io.open(TABLES_SHA_LIST, encoding='utf-8').read().splitlines():
        m = re.match(r'^([0-9a-f]{64})  (\S+)$', ln)
        if m:
            listed[m.group(2).replace('\\', '/')] = m.group(1)
    fl = table_files(cfg, [(h, r) for h in cfg['hs'] for r in rs])
    bad = [f for f in fl if listed.get(f.replace('\\', '/')) is None
           or not os.path.isfile(os.path.join(ROOT, f)) or table_sha(f) != listed[f.replace('\\', '/')]]
    check('tables-list-gate', not bad and len(fl) > 0, f'{rel(TABLES_SHA_LIST)} SHA-256 {sha256_file(TABLES_SHA_LIST)}: '
          f'{len(fl) - len(bad)} of {len(fl)} table files of the configuration listed with the hash recomputed'
          + (f'; failing {bad[:4]}' if bad else ''))
    if bad or not fl:
        sys.exit('dr4_wb3_decide: the tables list gate does not open; nothing written')
    return True


# the queue's recover pattern, copied by value from calcs/dr4_wb1_real_queue.py (RECOVER),
# formatted with re.escape(id); compared with the queue file in the tests (t-queue-gate)
RECOVER = r'^\S+ recover {} tag '


def queue_id_complete(lines, qid, tag):
    """the reference behaviour of the queue's state() (calcs/dr4_wb1_real_queue.py): only the
    lines after the id's last recover line count; the id is complete only if an end line of
    the id with exit 0 follows it; a failed-gates line of the id anywhere in the log refuses"""
    if any(f'GATES FAILED in {qid};' in ln for ln in lines):
        return False
    rec = [i for i, ln in enumerate(lines) if re.search(RECOVER.format(re.escape(qid)), ln)]
    after = lines[rec[-1] + 1:] if rec else lines
    ends_ = [ln for ln in after if re.search(rf' end {re.escape(qid)} tag {re.escape(tag)} exit ', ln)]
    if not ends_:
        return False
    m = re.search(r' exit (-?\d+);', ends_[-1])
    return m is not None and int(m.group(1)) == 0


def gate_queue(cfg, rs):
    """the queue-log gate of the tables read (PREREG-DR4-WB1.md, Sections 9 and 12): for each id
    of the set, after its last recover line, an end line with exit 0; no failed-gates line of
    any id of the set anywhere in the log"""
    L = cfg['list'] + cfg.get('set', '')
    if cfg['list'] not in R_FORMAT_LISTS:
        out(f'queue-log gate: not applied (list {L}: tables of a trial or a rehearsal)')
        return True
    if cfg['list'] == 'q' and not WB3_ID:
        return gate_tables_list(cfg, rs)          # WB3: the hash list of the merged and built tables
    log = RUN.get('qlog') or QLOGS[cfg['list']]
    logs = [x for x in log if os.path.exists(x)] or log[:1] if isinstance(log, list) else [log]    # WB2: several logs
    lines = [ln for x in logs if os.path.exists(x) for ln in io.open(x, encoding='utf-8', errors='replace').read().splitlines()]
    log = logs[0]
    bad = []
    for h in cfg['hs']:
        for w in cfg['weights']:
            for r in rs:
                for p in F.POPS6:
                    fid = f'{L}{h}w{int(round(w*100)):02d}r{r}p{p}'
                    qt = tag_of(cfg, h, w, r, p)            # WB2: a wb2q id is its tag (calcs/dr4_wb2_tables_queue.py)
                    if qt.startswith('wb2'):
                        fid = qt
                    if not queue_id_complete(lines, fid, 'wb1' + fid if not qt.startswith('wb2') else qt):
                        bad.append(fid)
    n = len(cfg['hs'])*len(cfg['weights'])*len(rs)*6
    check('queue-gate', not bad, f'{" + ".join(rel(x) for x in logs)}: after each id\'s last recover line an end line with exit 0, '
          f'and no line of failed gates, for {n - len(bad)} of {n} ids' + (f'; failing {bad[:5]}' if bad else ''))
    if bad:
        sys.exit('dr4_wb1_decide: the queue-log gate of the tables does not open; nothing written')
    return True


# ------------------------------------------------------------ data side
HEX64 = re.compile(r'^[0-9a-f]{64}$')


def load_data(npz, pairs_csv=None, test4_csv=None, need_test4=False):
    """the data side (calcs/dr4_wb1_data.py; PREREG-DR4-WB1.md, Sections 2 and 9): npz with exactly counts, pairs and meta (a 0-d str array holding ONE JSON
    object); the per-pair csv (columns stratum, sbin, iv, ig, and class in the last column).
    Refused (sys.exit, before anything is read of the pairs): a class other than this run's
    (the classes of the program, no rule of the registration); a rehearsal file without the marker or a real file with it; class real with a
    table-set letter other than q (PREREG-DR4-WB1.md, Sections 2 and 4); a missing or empty key the step needs, a hash that is
    not 64 hex digits (PREREG-DR4-WB1.md, Section 12). PREREG-DR4-WB1.md, Sections 11 and 12: pairs_csv_sha256 and, for the read,
    test4_csv_sha256 are recomputed from the files and compared with the meta. Returns
    (counts, pairs, meta): meta holds the keys of the data side's meta as read, plus
    data_sha256 and raw"""
    with np.load(npz, allow_pickle=False) as z:
        files = set(z.files)
        if not {'counts', 'pairs', 'meta'} <= files:
            sys.exit(f'dr4_wb1_decide: {npz} lacks counts, pairs or meta; refused')
        raw = json.loads(str(z['meta']))
        counts = np.asarray(z['counts']).astype(np.int64)
        pairs = np.asarray(z['pairs'], np.int64)
    dcls = raw.get('class')
    setting_trial = RUN.get('mode') == 'setting' and RUN['cls'] == 'trial' and dcls == 'real'   # WB2: close pairs only
    if dcls not in ('real', 'rehearsal') or ((dcls == 'real') != (RUN['cls'] == 'real') and not setting_trial):
        sys.exit(f'dr4_wb1_decide: the data file {npz} is of class {dcls!r}; this run is of class '
                 f'{RUN["cls"]}; refused (the classes of the program, no rule of the registration)')
    if (raw.get('marker') == MARK) != (dcls == 'rehearsal'):
        sys.exit(f'dr4_wb1_decide: the data file {npz}: rehearsal marker {"missing" if dcls == "rehearsal" else "present"}')
    if (raw.get('list') == REAL_LIST) != (dcls == 'real'):
        sys.exit(f'dr4_wb1_decide: the data file {npz}: table-set letter {raw.get("list")!r} does not fit class '
                 f'{dcls} (PREREG-DR4-WB1.md, Sections 2 and 4)')
    need = ['list', 'candidate_list', 'list_sha256', 'manifest_A', 'manifest_B1', 'pairs_csv_sha256', 'which',
            'gate_mark2_sha256']
    if need_test4:
        need += ['manifest_B2', 'test4_csv_sha256', 'gate_B1_sha256', 'gate_mark3_sha256']
    miss = [k for k in need if not raw.get(k)]
    badhex = [k for k in need if k.endswith(('sha256', 'manifest_A', 'manifest_B1', 'manifest_B2'))
              and raw.get(k) and not HEX64.match(str(raw[k]))]
    if miss or badhex:
        sys.exit(f'dr4_wb1_decide: the data file {npz}: missing {miss}, not a SHA-256 {badhex}; refused (PREREG-DR4-WB1.md, Section 12)')
    # PREREG-DR4-WB1.md, Section 9: the data side's status file: first line
    # `status: DONE`, its class, and the npz's SHA-256 equal to the file loaded here
    stat = npz[:-4] + '_status.txt'
    sl = io.open(stat, encoding='utf-8').read().split('\n') if os.path.isfile(stat) else []
    sv = {l.split(': ', 1)[0]: l.split(': ', 1)[1] for l in sl[1:] if ': ' in l}
    nsha = sha256_file(npz)
    if not sl or sl[0] != 'status: DONE' or sv.get('class') != dcls or sv.get('npz_sha256') != nsha or \
            sv.get('pairs_csv_sha256') != raw.get('pairs_csv_sha256'):
        sys.exit(f'dr4_wb1_decide: the status file {stat} is absent, not DONE, of another class or does not '
                 f'name this npz ({nsha}) and its pairs file; refused')
    meta = dict(raw, raw=raw, cls=dcls)
    assert counts.shape == (4, 4, 20, 6), counts.shape
    if pairs_csv:
        got = sha256_file(pairs_csv)
        if raw['pairs_csv_sha256'] != got:
            sys.exit(f'dr4_wb1_decide: SHA-256 of {pairs_csv} recomputed {got}; the meta names '
                     f'{raw["pairs_csv_sha256"]}; refused (PREREG-DR4-WB1.md, Section 12)')
        with io.open(pairs_csv, encoding='utf-8') as fi:
            rd = csv.DictReader(fi)
            if rd.fieldnames[-1] != 'class':
                sys.exit(f'dr4_wb1_decide: {pairs_csv} has no class column last; refused')
            rows = list(rd)
        if any(r['class'] != dcls for r in rows):
            sys.exit(f'dr4_wb1_decide: {pairs_csv} holds rows of another class; refused')
        pairs = np.array([[int(r['stratum']), int(r['sbin']), int(r['iv']), int(r['ig'])] for r in rows],
                         np.int64).reshape(-1, 4)
    if need_test4:
        got = sha256_file(test4_csv) if test4_csv and os.path.isfile(test4_csv) else None
        if got is None or raw['test4_csv_sha256'] != got:
            sys.exit(f'dr4_wb1_decide: SHA-256 of {test4_csv} recomputed {got}; the meta names '
                     f'{raw["test4_csv_sha256"]}; refused (PREREG-DR4-WB1.md, Sections 11, 12)')
    rebuilt = np.zeros_like(counts)
    np.add.at(rebuilt, (pairs[:, 0], pairs[:, 1], pairs[:, 2], pairs[:, 3]), 1)
    if not np.array_equal(rebuilt, counts):
        sys.exit(f'dr4_wb1_decide: the per-pair list ({len(pairs)} pairs) does not rebuild the counts; refused')
    check('data-locks', True, f'data file {os.path.basename(npz)} (class {dcls}, table set {raw["list"]}, '
          f'candidate list {raw["candidate_list"]} {raw["list_sha256"]}): keys present, hashes recomputed '
          f'(pairs csv{" and Test 4 csv" if need_test4 else ""}), pairs rebuild the counts')
    meta['data_sha256'] = sha256_file(npz)
    return counts, pairs, meta


def H_of(counts, bins=(0, 1, 2, 3)):
    c = np.zeros(counts.shape, dtype=float)
    for b in bins:
        c[:, b] = counts[:, b]
    return {q: c[q].reshape(1, -1) for q in ALLQ}


def boot_counts(counts, rng):
    """one stratified resample (PREREG-DR4-WB1.md, Section 7): pairs with replacement within each stratum and
    separation bin = a multinomial of the bin's cell counts"""
    out_ = np.zeros_like(counts)
    for q in ALLQ:
        for b in range(4):
            n = counts[q, b].reshape(-1)
            N = int(n.sum())
            if N:
                out_[q, b] = rng.multinomial(N, n/N).reshape(20, 6)
    return out_


def Hstack(clist):
    return {q: np.stack([c[q].reshape(-1) for c in clist]).astype(float) for q in ALLQ}


def counts_of_H(H, k):
    return np.stack([np.asarray(H[q][k]).reshape(4, 20, 6) for q in ALLQ]).astype(np.int64)


# ------------------------------------------------------------ the companion box (PREREG-DR4-WB1.md, Section 6)
def box_nodes(box, cfg):
    """the grid indices of the box, in the tables' order (NOT sorted by value)"""
    grid = list(cfg['fcgrid'])
    return [i for i, x in enumerate(grid) if box[0] - 1e-9 <= x <= box[1] + 1e-9]


def box_pairs(box, cfg, deltas=DELTAS):
    grid = list(cfg['fcgrid'])
    pairs = []
    for i in box_nodes(box, cfg):
        for dl in deltas:
            for j, x in enumerate(grid):
                if abs(x - (grid[i] + dl)) < 1e-9 and -1e-9 <= x <= FW_MAX + 1e-9:
                    pairs.append((i, j))
    lp = np.full(len(pairs), -np.log(len(pairs)))
    return pairs, lp


def box_truths(box, cfg, weights):
    """before B1: centre (0.20, 0, 0.15) and corners at the ends (by value) of the
    box and of the weights in use (PREREG-DR4-WB1.md, Section 6)"""
    grid = list(cfg['fcgrid'])
    idx = {round(x, 6): i for i, x in enumerate(grid)}
    tl = [dict(name='centre', ic=idx[round(F.FC_CENTRE, 6)], iw=idx[round(F.FC_CENTRE, 6)],
               w=F.W_CENTRE)]
    fcs = [grid[i] for i in box_nodes(box, cfg)]
    for fc in (min(fcs), max(fcs)):
        for dl in (-0.10, 0.10):
            # PREREG-DR4-WB1.md, Section 6: the same nearest-end rule as the truths after B1 (land)
            iw = land(cfg, idx[round(fc, 6)], dl)
            fw = grid[iw]
            for w in (min(weights), max(weights)):
                t = dict(name=f'f_c {fc:g} f_w {fw:g} w {w:g}', ic=idx[round(fc, 6)], iw=iw, w=w)
                if not any(x['ic'] == t['ic'] and x['iw'] == t['iw'] and x['w'] == t['w'] for x in tl):
                    tl.append(t)
    return tl


DELTA_TRUTHS = (('delta 0', 0.0), ('delta -0.1', -0.10), ('delta +0.1', 0.10))


def delta_truths():
    """PREREG-DR4-WB1.md, Section 6: after B1 the truths differ only in delta; the central truth is delta 0"""
    return [dict(name=nm, delta=dl) for nm, dl in DELTA_TRUTHS]


def fc_logprior(box, cfg):
    pairs, _ = box_pairs(box, cfg)
    cnt = {}
    for ic, iw in pairs:
        cnt[ic] = cnt.get(ic, 0) + 1
    tot = sum(cnt.values())
    return {ic: np.log(c/tot) for ic, c in cnt.items()}


def land(cfg, ic, delta):
    """the node of the wide-bin companion fraction f_c + delta (PREREG-DR4-WB1.md, Section 6): outside
    [0, 0.50] the nearest end; inside, the node at that value, or the nearest node of the grid
    within [0, 0.50] (only the coarse stand-in grid lacks some values); never delta 0"""
    grid = list(cfg['fcgrid'])
    want = min(max(grid[ic] + delta, 0.0), FW_MAX)
    inside = [j for j, x in enumerate(grid) if -1e-9 <= x <= FW_MAX + 1e-9]
    return min(inside, key=lambda j: (abs(grid[j] - want), grid[j]))


def axes_of(cfg, box):
    """the values of every nuisance axis, for reading ends by value"""
    return dict(fpm=list(cfg['fpmgrid']), sq=list(SQ_VALUES), ws=list(cfg['wsgrid']),
                kw=list(cfg['kwgrid']), w=list(cfg['weights']),
                fc=[cfg['fcgrid'][i] for i in box_nodes(box, cfg)])


# ------------------------------------------------------------ RULES
def judge_arr(T, Tq, T4, Nsets, CTsets, self_in=None, caps=None):
    """p_N, p_L, q_L, q_N (largest over the truths; self_in = ('N'|'CT', index): the
    skies are the members of that set, each left out of it) and the words (PREREG-DR4-WB1.md, Section 6)"""
    caps = SW['caps'] if caps is None else caps
    T = np.atleast_1d(np.asarray(T, float))

    def shares(ref, ge, own):
        r = np.sort(ref)
        n = len(r)
        c = (n - np.searchsorted(r, T, side='left')) if ge else np.searchsorted(r, T, side='right')
        return (c - 1.0)/(n - 1) if own else c/float(n)
    pN = np.max([shares(r, True, self_in == ('N', k)) for k, r in enumerate(Nsets)], axis=0)
    qN = np.max([shares(r, False, self_in == ('N', k)) for k, r in enumerate(Nsets)], axis=0)
    pL = np.max([shares(r, False, self_in == ('CT', k)) for k, r in enumerate(CTsets)], axis=0)
    qL = np.max([shares(r, True, self_in == ('CT', k)) for k, r in enumerate(CTsets)], axis=0)
    w = np.array([word(a, b, c, d, caps) for a, b, c, d in zip(pN, pL, qL, qN)], dtype=object)
    return dict(T=T, Tq=np.atleast_2d(np.asarray(Tq, float)), T4=np.atleast_1d(np.asarray(T4, float)),
                pN=pN, pL=pL, qL=qL, qN=qN, word=w)


def judge(T, Tq, T4, Nsets, CTsets, self_in=None, caps=None):
    a = judge_arr([T], [Tq], [T4], Nsets, CTsets, self_in=self_in, caps=caps)
    return dict(T=float(a['T'][0]), Tq=a['Tq'][0], T4=float(a['T4'][0]), pN=float(a['pN'][0]),
                pL=float(a['pL'][0]), qL=float(a['qL'][0]), qN=float(a['qN'][0]), word=a['word'][0])


def word(pN, pL, qL, qN, caps=True):
    law = pL >= P_HI and pN <= P_LO
    newt = pN >= P_HI and pL <= P_LO
    if caps:
        if law and qL >= CAP:
            return 'LIKE THE LAW'
        if newt and qN >= CAP:
            return 'LIKE NEWTON'
        if (pN <= P_LO and pL <= P_LO) or law or newt:
            return 'LIKE NEITHER'
        return 'UNDECIDED'
    if newt:
        return 'LIKE NEWTON'
    if law:
        return 'LIKE THE LAW'
    if pN <= P_LO and pL <= P_LO:
        return 'LIKE NEITHER'
    return 'UNDECIDED'


def test_word(words_):
    s = set(words_)
    return s.pop() if len(s) == 1 else 'UNDECIDED'


def conj_arr(reads):
    """PREREG-DR4-WB1.md, Section 7, over every read: with the sign clauses (DETECTION, SUPPORT, LIMIT), the
    word and threshold alone (*_T, the resample's part under PREREG-DR4-WB1.md, Section 7), and the clauses
    (up_q, dn_q, read on the sky itself under PREREG-DR4-WB1.md, Section 7)"""
    law = np.all([r['word'] == 'LIKE THE LAW' for r in reads], axis=0)
    newt = np.all([r['word'] == 'LIKE NEWTON' for r in reads], axis=0)
    up_q = np.all([np.all(r['Tq'] > 0, axis=1) & ((r['T4'] > 0) | (not T4_CLAUSE)) for r in reads], axis=0)
    dn_q = np.all([np.all(r['Tq'] < 0, axis=1) & ((r['T4'] < 0) | (not T4_CLAUSE)) for r in reads], axis=0)
    det_t = law & np.all([r['T'] >= T_DET for r in reads], axis=0)
    sup_t = law & np.all([r['T'] >= T_SUP for r in reads], axis=0)
    lim_t = newt & np.all([-r['T'] >= T_LIM for r in reads], axis=0)
    sgn_up = np.all([r['T'] > 0 for r in reads], axis=0)       # T of the upward sign in every read
    sgn_dn = np.all([r['T'] < 0 for r in reads], axis=0)       # T of the downward sign in every read
    return dict(DETECTION=det_t & up_q, SUPPORT=sup_t & up_q, LIMIT=lim_t & dn_q,
                DETECTION_T=det_t, SUPPORT_T=sup_t, LIMIT_T=lim_t, up_q=up_q, dn_q=dn_q,
                law_all=law, newt_all=newt, sgn_up=sgn_up, sgn_dn=sgn_dn)


def clause_of(letter):
    return 'dn_q' if letter == 'LIMIT' else 'up_q'


def conjunctions(reads):
    c = conj_arr([dict(word=np.array([r['word']], dtype=object), T=np.array([r['T']]),
                       Tq=np.atleast_2d(r['Tq']), T4=np.array([r['T4']])) for r in reads])
    return {k: bool(v[0]) for k, v in c.items()}


def candidate(reads, upward):
    """PREREG-DR4-WB1.md, Section 7 step 1: the upward letter in force or LIMIT; a sky that misses the letter in
    force gets no letter, a lower one is not tried"""
    c = conjunctions(reads)
    if c[upward]:
        return upward
    if c['LIMIT']:
        return 'LIMIT'
    return None


def clauses_form():
    """the form in force (CLAUSES_FORM; unset reads as 'sky', which only trials and rehearsals can do)"""
    return CLAUSES_FORM if CLAUSES_FORM in ('sky', 'half') else 'sky'


def candidate_form(reads, upward, form):
    """PREREG-DR4-WB1.md, Section 7 step 1 in the form of the sign clauses: 'sky' = candidate() (the full
    conjunction on the sky); 'half' = word and threshold on the sky, the clauses left to the resamples"""
    if form != 'half':
        return candidate(reads, upward)
    c = conjunctions(reads)
    if c[upward + '_T']:
        return upward
    if c['LIMIT_T']:
        return 'LIMIT'
    return None


def boot_holds(L, cnt, need, nb, form):
    """PREREG-DR4-WB1.md, Section 7: the bootstrap holds letter L. 'sky': word and threshold (clauses
    outside) or the full conjunction (inside) in at least `need` resamples; 'half': word and threshold in
    at least `need` resamples and the sign clauses in at least half of the nb resamples"""
    if form == 'half':
        return cnt[L + '_T'] >= need and cnt[clause_of(L)] >= 0.5*nb
    return cnt[(L + '_T') if SW['clauses'] == 'outside' else L] >= need


def real_unset():
    """the registered constants that class real needs set and that are unset (a list of plain sentences)"""
    u = []
    sw_ = [k for k, v in SIDE_BINDS.items() if v not in (True, False)]
    if sw_:
        u.append(f'the switch(es) {sw_} of the side reading (PREREG-DR4-WB1.md, Sections 7 and 10) are unset; they are '
                 'set at the freeze from the error-rate trial')
    if CLAUSES_FORM not in ('sky', 'half'):
        u.append('the form of the sign clauses (CLAUSES_FORM, PREREG-DR4-WB1.md, Section 7) is unset')
    if BOOT_FORM not in ('A', 'B', 'C'):
        u.append('the form of the bootstrap requirement (BOOT_FORM, PREREG-DR4-WB1.md, Section 7) is unset; the author '
                 'sets it')
    return u


def forms_consistent():
    """the form 'half' of the sign clauses goes with the bootstrap form A only (PREREG-DR4-WB1.md, Section 7)"""
    return not (CLAUSES_FORM == 'half' and BOOT_FORM in ('B', 'C'))


def boot_form():
    """the bootstrap form in force (BOOT_FORM; unset reads as 'A', which only trials and rehearsals can do)"""
    return BOOT_FORM if BOOT_FORM in ('A', 'B', 'C') else 'A'


def sign_of(L):
    return 'sgn_dn' if L == 'LIMIT' else 'sgn_up'


def boot_form_holds(L, cnt, nb, bform, cform):
    """PREREG-DR4-WB1.md, Section 7: the bootstrap holds letter L in form bform ('A': word and threshold in
    every read in at least 95 per cent of the nb resamples; 'B': the same in at least 80 per cent; 'C': T of the
    letter's sign in every read in at least 95 per cent, the word and the threshold being read on the sky
    itself by the candidate); cform: the form of the sign clauses (boot_holds)"""
    need = int(np.ceil(BOOT_SHARE[bform]*nb))
    if bform == 'C':
        return cnt[sign_of(L)] >= need
    return boot_holds(L, cnt, need, nb, cform)


def wide_rule(ps):
    """PREREG-DR4-WB1.md, Section 7: the units in which p < 0.01 in both directions"""
    return [u for u, v in ps.items() if all(x < WIDE_P for x in v)]


def letter_word(letter):
    """the word a letter carries"""
    return 'LIKE NEWTON' if letter == 'LIMIT' else 'LIKE THE LAW'


def side_dir(letter):
    """the switch of PREREG-DR4-WB1.md, Sections 7, 7b and 10 that governs a letter"""
    return 'limit' if letter == 'LIMIT' else 'upward'


def side_binds_in_force():
    """the switches as set (PREREG-DR4-WB1.md, Sections 7 and 10); an unset switch reads as off (trials and rehearsals only:
    class real refuses to run while one is unset)"""
    return {k: bool(v) for k, v in SIDE_BINDS.items()}


def side_holds(letter, side_word, binds):
    """PREREG-DR4-WB1.md, Section 7: where the switch of the letter's direction is on, the letter stands only if the word
    of the side reading (its own conjunction over every read, on the sky itself) is the letter's word"""
    if letter is None:
        return None
    if not binds.get(side_dir(letter)):
        return letter
    return letter if side_word == letter_word(letter) else None


def cell_of(letter, side_word=None, binds=None):
    """PREREG-DR4-WB1.md, Section 7: Test 4 moves no cell; with binds (PREREG-DR4-WB1.md, Sections 7 and 10) the letter first
    passes the side reading of its direction"""
    if binds is not None:
        letter = side_holds(letter, side_word, binds)
    if letter == 'DETECTION':
        return 6
    if letter == 'SUPPORT':
        return 3
    if letter == 'LIMIT':
        return -3
    return 0


def f1_verdict(L1ok, ok):
    """PREREG-DR4-WB1.md, Section 6 (mark 2): STOP if L1 is not RESOLVING, LIMIT is not within reach, or
    neither DETECTION nor SUPPORT is"""
    return 'PASS' if (L1ok and ok['LIMIT'] and (ok['DETECTION'] or ok['SUPPORT'])) else 'STOP'


def resolve_words(first, repeat, near):
    """PREREG-DR4-WB1.md, Section 6: for each near quantity the word of the first run stands if the
    repeat agrees; otherwise L1 is not RESOLVING or the letter is vetoed.
    first, repeat: {'L1': bool, 'LIMIT': bool, 'DETECTION': bool, 'SUPPORT': bool}"""
    res = dict(first)
    for qn in near:
        if first[qn] != repeat[qn]:
            res[qn] = False
    return res


def a5_eligible(words_, stop_ok):
    """PREREG-DR4-WB1.md, Sections 6, 7: the upward letter in force is DETECTION if within reach, else SUPPORT"""
    up = 'DETECTION' if words_['DETECTION'] else 'SUPPORT'
    return (words_['L1'] and words_['LIMIT'] and words_[up] and stop_ok), up


# ------------------------------------------------------------ fits at fixed amplitude
def combine_pairs(Lq, pairs, bins, ai):
    cb = [s for s in F.CLOSE_BINS if s in bins]
    wb = [s for s in F.WIDE_BINS if s in bins]
    res = []
    for ic, iw in pairs:
        X = 0.0
        if cb:
            X = X + Lq[:, cb, ai, ic].sum(axis=1)
        if wb:
            X = X + Lq[:, wb, ai, iw].sum(axis=1)
        res.append(X)
    return np.stack(res, axis=1)                 # (B, P, FF, FPM, KW, SQ, WS)


def profile_fit(Lw, pairs, ai, bins_fit, bins_dev):
    """the joint best node at amplitude ai (flat; ties to the first in axis order):
    shared (W, P, FF, KW, WS) on the clean strata, each clean stratum's FPM and SQ, the
    fourth stratum's given the shared; and the log-likelihood of bins_dev (clean
    strata) at that node -> (Ldev (B,), nodes)"""
    W = len(Lw)
    Xf = {(k, q): combine_pairs(Lw[k][q], pairs, bins_fit, ai) for k in range(W) for q in ALLQ}
    Xd = ({(k, q): combine_pairs(Lw[k][q], pairs, bins_dev, ai) for k in range(W) for q in CLEAN}
          if tuple(bins_dev) != tuple(bins_fit) else Xf)
    S = np.stack([sum(Xf[(k, q)].max(axis=(3, 5)) for q in CLEAN) for k in range(W)], axis=1)
    B = S.shape[0]
    flat = S.reshape(B, -1)
    am = flat.argmax(axis=1)
    idx = np.unravel_index(am, S.shape[1:])
    Ldev = np.zeros(B)
    nodes = []
    for b in range(B):
        k, p, ff, kw, ws = (int(v[b]) for v in idx)
        nd = dict(w=k, p=p, ff=ff, kw=kw, ws=ws, node={})
        for q in ALLQ:
            sub = Xf[(k, q)][b, p, ff, :, kw, :, ws]
            fp, sq = np.unravel_index(int(np.argmax(sub)), sub.shape)
            nd['node'][q] = (int(fp), int(sq))
            if q in CLEAN:
                Ldev[b] += Xd[(k, q)][b, p, ff, fp, kw, sq, ws]
        nodes.append(nd)
    return Ldev, nodes


def saturated(Hq, bins):
    tot = 0.0
    for q in CLEAN:
        h = Hq[q].reshape(Hq[q].shape[0], 4, -1)
        for b in bins:
            n = h[:, b]
            N = n.sum(axis=1, keepdims=True)
            with np.errstate(divide='ignore', invalid='ignore'):
                t = np.where(n > 0, n*np.log(n/np.where(N > 0, N, 1)), 0.0)
            tot = tot + t.sum(axis=1)
    return tot


def deviance(Hq, Lw, pairs, ai, bins_fit, bins_dev):
    """PREREG-DR4-WB1.md, Section 4: 2 sum n ln(n / (N p)) over the cells with n > 0 of bins_dev (clean strata),
    p conditional within stratum and bin, at the joint best node of the fit on bins_fit;
    a positive count at p = 0 gives -inf in the log-likelihood and an infinite deviance"""
    Ldev, nodes = profile_fit(Lw, pairs, ai, bins_fit, bins_dev)
    d = 2.0*(saturated(Hq, bins_dev) - Ldev)
    d[~np.isfinite(Ldev)] = np.inf
    return d, nodes


def amp_posteriors(Lw, pairs, lp, ai, bins, box_idx, axes):
    """flat posteriors at amplitude ai: per clean stratum FPM and SQ, WS, KW, FF, the
    weight, f_c over the box (in box_idx order)"""
    W = len(Lw)
    X = {(k, q): combine_pairs(Lw[k][q], pairs, bins, ai) for k in range(W) for q in CLEAN}
    M = {(k, q): logsumexp(X[(k, q)], axis=(3, 5)) for k in range(W) for q in CLEAN}
    tot = {k: lp[None, :, None, None, None] + sum(M[(k, q)] for q in CLEAN) for k in range(W)}
    S = np.stack([tot[k] for k in range(W)], axis=1)            # (B, W, P, FF, KW, WS)
    lz = logsumexp(S, axis=(1, 2, 3, 4, 5))
    d = {}
    for nm, ax in (('w', 1), ('pair', 2), ('ff', 3), ('kw', 4), ('ws', 5)):
        keep = tuple(i for i in range(1, 6) if i != ax)
        d[nm] = np.exp(logsumexp(S, axis=keep) - lz[:, None])
    for q in CLEAN:
        J = np.stack([X[(k, q)] + (tot[k] - M[(k, q)])[:, :, :, None, :, None, :]
                      for k in range(W)], axis=1)              # (B, W, P, FF, FPM, KW, SQ, WS)
        d[f'fpm{q}'] = np.exp(logsumexp(J, axis=(1, 2, 3, 5, 6, 7)) - lz[:, None])
        d[f'sq{q}'] = np.exp(logsumexp(J, axis=(1, 2, 3, 4, 5, 7)) - lz[:, None])
    fc = np.zeros((d['pair'].shape[0], len(box_idx)))
    for k, (ic, iw) in enumerate(pairs):
        fc[:, box_idx.index(ic)] += d['pair'][:, k]
    d['fc'] = fc
    return d


def stop_set(post, axes, b):
    """PREREG-DR4-WB1.md, Section 4: the (axis, stratum, end) with more than 0.5 under one amplitude for sky b;
    ends by value; the lower end of the f_c box never fires if it is 0 (PREREG-DR4-WB1.md, Section 4)"""
    s = set()
    for q in CLEAN:
        if post[f'fpm{q}'][b, ends(axes['fpm'])[1]] > STOP_SHARE:
            s.add(('fpm', q, 'top'))
        if post[f'sq{q}'][b, ends(axes['sq'])[1]] > STOP_SHARE:
            s.add(('sq', q, 'top'))
    if post['ws'][b, ends(axes['ws'])[1]] > STOP_SHARE:
        s.add(('ws', None, 'top'))
    for nm in ('kw', 'w', 'fc'):
        if nm == 'w' and len(axes['w']) == 1:
            continue                  # WB3: an axis of one node has no end to rest on; its clause is not read
        lo, hi = ends(axes[nm])
        if post[nm][b, lo] > STOP_SHARE and not (nm == 'fc' and axes['fc'][lo] <= 1e-9):
            s.add((nm, None, 'low'))
        if post[nm][b, hi] > STOP_SHARE:
            s.add((nm, None, 'high'))
    return s


def stop_sets_sky(Hq, tabs, pairs, lp, box_idx, axes):
    """per sky: the PREREG-DR4-WB1.md, Section 4 sets under amplitude 0 and under amplitude 1 (all bins)"""
    Lw = [F.per_bin(Hq, t) for t in tabs]
    res = []
    for ai in (0, 1):
        post = amp_posteriors(Lw, pairs, lp, ai, (0, 1, 2, 3), box_idx, axes)
        res.append([stop_set(post, axes, b) for b in range(post['ws'].shape[0])])
    return res


def edge_clauses_detail(post, axes):
    """the edge rule of PREREG-DR4-WB1.md, Section 4 on a close-pair posterior (the two read
    amplitudes averaged); ends by value. The f_c box's ends (fc_high, fc_low) only make the
    box grow; every other clause is a STOP of b1 (STOP_KINDS): more than 0.10 on the highest
    second width; more than 0.5 on an end of the eccentricity weight; more than 0.5 on the
    top spread of a clean stratum or on an end of the companion motion scale. -> list of
    dict(kind, text, axis, stratum, end, value, share): the clause, the axis, the end that fired (its value
    on the grid) and the posterior share on it"""
    fires = []

    def add(kind, text, axis, stratum, end, value, share):
        fires.append(dict(kind=kind, text=text, axis=axis, stratum=stratum, end=end, value=value, share=float(share)))
    for q in CLEAN:
        sq_hi = ends(axes['sq'])[1]
        if post[f'sq{q}'][0, sq_hi] > STOP_SHARE:
            add('sq_stop', f'top spread Q{q + 1} {post[f"sq{q}"][0, sq_hi]:.3f}', 'sq', q, 'high', axes['sq'][sq_hi],
                post[f'sq{q}'][0, sq_hi])
    ws_hi = ends(axes['ws'])[1]
    if post['ws'][0, ws_hi] > EDGE_SHARE:
        add('ws_stop', f'highest second width {post["ws"][0, ws_hi]:.3f}', 'ws', None, 'high', axes['ws'][ws_hi],
            post['ws'][0, ws_hi])
    for kind, ax, lim, nm in (('w_stop', 'w', EDGE_W, 'eccentricity weight ends'),
                              ('kw_stop', 'kw', STOP_SHARE, 'companion scale ends')):
        if ax == 'w' and len(axes['w']) == 1:
            continue                  # WB3: the weight axis of one node: its clause is not read
        lo, hi = ends(axes[ax])
        if post[ax][0, lo] > lim or post[ax][0, hi] > lim:
            e = 'high' if post[ax][0, hi] >= post[ax][0, lo] else 'low'
            ie = hi if e == 'high' else lo
            add(kind, f'{nm} {post[ax][0, lo]:.3f}/{post[ax][0, hi]:.3f}', ax, None, e, axes[ax][ie], post[ax][0, ie])
    c_lo, c_hi = ends(axes['fc'])
    if post['fc'][0, c_hi] > EDGE_SHARE:
        add('fc_high', f'{axes["fc"][c_hi]:g} {post["fc"][0, c_hi]:.3f}', 'fc', None, 'high', axes['fc'][c_hi],
            post['fc'][0, c_hi])
    if post['fc'][0, c_lo] > EDGE_SHARE and axes['fc'][c_lo] > 1e-9:
        add('fc_low', f'{axes["fc"][c_lo]:g} {post["fc"][0, c_lo]:.3f}', 'fc', None, 'low', axes['fc'][c_lo],
            post['fc'][0, c_lo])
    return fires


def edge_clauses(post, axes):
    """the edge rule (edge_clauses_detail) as a list of (kind, text)"""
    return [(x['kind'], x['text']) for x in edge_clauses_detail(post, axes)]


# ------------------------------------------------------------ close-pair posterior (truths)
def asdr4_fpm_nodes(cfg, nodes):
    """the noise-factor node of every stratum in the setting "as DR4" (the reader's rule, as power
    mark 2 has it: the three clean strata at their registered factors, the fourth stratum at
    the EDR3 best node at amplitude 0), by index on the configuration's grid. WB2 (PREREG-DR4-WB2.md, section 3, item 5): None, nothing held"""
    if not WB2_ID:
        return None
    nd = setting_nodes_v(cfg, nodes, 'as DR4', 0.0)[0]
    return {q: nd['node'][q][0] for q in ALLQ}


def close_posterior(Lw, cfg, ai, box, pairs, fpm_fix):
    """PREREG-DR4-WB1.md, Sections 4, 6: per (f_c node, weight) the posterior of (FF, KW, WS) from the
    clean strata's close bins and each stratum's SQ given them, CONDITIONED on the noise factor
    of every stratum being at its node of the setting "as DR4" (fpm_fix = {stratum: index}):
    a slice of the joint posterior, renormalized, so that a draw never carries another factor
    and every other nuisance keeps its link to the factor; and the joint posterior of (f_c,
    weight) WITHIN this amplitude (normalized: no normalizing constant or likelihood level of
    the close bin is kept). A slice with no posterior mass is a failed check, never a fallback.
    WB2 (PREREG-DR4-WB2.md, section 3, item 5): fpm_fix None = no slice, the full joint (each stratum's own noise factor is drawn)"""
    box_idx = box_nodes(box, cfg)
    lpri = fc_logprior(box, cfg)
    res, lzs = {}, {}
    zero = {q: [0, 0] for q in ALLQ}                 # cells of the slice at zero likelihood, of all cells
    masked = [0, 0]                                  # (FF, KW, WS) combinations with posterior zero, of all
    for k in range(len(Lw)):
        Xq = {q: Lw[k][q][0, 0, ai] for q in ALLQ}
        for ic in box_idx:
            S = {}
            for q in ALLQ:
                s_ = np.full_like(Xq[q][ic], -np.inf)              # (FF, FPM, KW, SQ, WS)
                f = fpm_fix[q] if fpm_fix is not None else slice(None)
                s_[:, f] = Xq[q][ic][:, f]
                S[q] = s_
                sl = Xq[q][ic][:, f]
                zero[q][0] += int(np.sum(~np.isfinite(sl)))
                zero[q][1] += int(sl.size)
            M = {q: logsumexp(S[q], axis=(1, 3)) for q in ALLQ}
            sh = sum(M[q] for q in CLEAN)
            # PREREG-DR4-WB1.md, Section 6: a combination at which any stratum (the fourth included) has zero likelihood
            # on the slice has posterior zero and is never drawn; no NaN arises from it
            dead = np.zeros(sh.shape, bool)
            for q in ALLQ:
                dead |= ~np.isfinite(M[q])
            sh = np.where(dead, -np.inf, sh)
            masked[0] += int(np.sum(dead))
            masked[1] += int(dead.size)
            lzs[(ic, k)] = float(logsumexp(sh)) + lpri[ic]
            with np.errstate(invalid='ignore'):
                cond = {q: S[q] - M[q][:, None, :, None, :] for q in ALLQ}
            for q in ALLQ:
                cond[q][~np.isfinite(cond[q])] = -np.inf
            res[(ic, k)] = dict(shared=sh - logsumexp(sh) if np.isfinite(logsumexp(sh)) else sh, cond=cond,
                                fpm_fix=dict(fpm_fix) if fpm_fix is not None else None)
    keys = sorted(lzs)
    v = np.array([lzs[k] for k in keys])
    if not np.isfinite(v).any():
        check('close-posterior-slice' if fpm_fix is not None else 'close-posterior-empty', False,
              f'the close-pair posterior has no mass at the noise factors of the setting "as DR4" {fpm_fix} '
              f'(PREREG-DR4-WB1.md, Section 6)' if fpm_fix is not None else 'the close-pair posterior has no mass')
        sys.exit('dr4_wb1_decide: the conditioned close-pair posterior is empty; the run stops')
    p = np.exp(v - v.max())
    p /= p.sum()
    return dict(nodes=res, pjoint={k: float(x) for k, x in zip(keys, p)},
                zero_cells={q: tuple(zero[q]) for q in ALLQ}, zero_combos=tuple(masked))


def draw_from_posterior(post, rng, n):
    shp = post['shared'].shape
    ps = np.exp(post['shared']).ravel()
    ks = rng.choice(len(ps), size=n, p=ps/ps.sum())
    nodes = []
    for k in ks:
        ff, kw, ws = (int(v) for v in np.unravel_index(int(k), shp))
        nd = dict(ff=ff, kw=kw, ws=ws, node={})
        for q in ALLQ:
            c = post['cond'][q][ff, :, kw, :, ws]
            pc = np.exp(c).ravel()
            j = int(rng.choice(len(pc), p=pc/pc.sum()))
            fp, sq = np.unravel_index(j, c.shape)
            nd['node'][q] = (int(fp), int(sq))
        nodes.append(nd)
    return nodes


def draw_joint(cp, rng, n):
    """PREREG-DR4-WB1.md, Section 6: n joint draws of (f_c, weight, FF, KW, WS, each stratum's FPM and SQ)"""
    keys = sorted(cp['pjoint'])
    pw = np.array([cp['pjoint'][k] for k in keys])
    pick = rng.choice(len(keys), size=n, p=pw/pw.sum())
    out_ = [None]*n
    for j, key in enumerate(keys):
        idx = np.nonzero(pick == j)[0]
        if len(idx) == 0:
            continue
        for i, nd in zip(idx, draw_from_posterior(cp['nodes'][key], rng, len(idx))):
            out_[i] = dict(nd, ic=key[0], k=key[1])
    return out_


def draw_rows(tab, tr, cq, rng, nsky):
    dm = tab['dims']
    nb, nc, sh = dm['nb'], dm['nc'], dm['sh']
    H, ok = {}, True
    for q in ALLQ:
        fp, sq = tr['node'][q]
        rc = int(np.ravel_multi_index((tr['a'], tr['ic'], tr['ff'], fp, tr['kw'], sq, tr['ws']), sh))
        rw = int(np.ravel_multi_index((tr['a'], tr['iw'], tr['ff'], fp, tr['kw'], sq, tr['ws']), sh))
        M, SK = tab['T'][q]
        lp = M[rw].copy()
        sk = SK[rw].copy()
        for s in F.CLOSE_BINS:
            lp[s*nc:(s + 1)*nc] = M[rc][s*nc:(s + 1)*nc]
            sk[s] = SK[rc][s]
        ok = ok and not sk.any()
        c = np.where(sk, 0, cq[q])
        H[q] = F.R.draw_mocks(rng, np.where(np.repeat(sk, nc), -np.inf, lp), c, nsky,
                              (nb, dm['nv'], dm['ng']))
    return H, ok


# ------------------------------------------------------------ reference skies of a unit
def seed_case(base, ih, r, ist, d, a, it):
    return (base + 1_000_000*ih + 3_000_000*F.R_CODE[r] + 100_000*ist + 10_000*d
            + 1000*F.AMP_CODE[a] + 10*it)


def ref_unit_dir(cfg, h, r, d, ctx, settings, nref, base, wdev=False, mockcount=N_MOCK):
    """the reference skies of unit (h, r) in direction d: {(st, a, it): dict(T, Tq,
    T4[, wdev])} and the counts of the first `mockcount` central skies"""
    ih = cfg['hs'].index(h)
    halves, cq = unit_tables(cfg, h, r)
    g, rd = DIRS[d][2], DIRS[d][3]
    ws = list(cfg['weights'])
    tabs_r = [halves[rd][w] for w in ws]
    res, counts = {}, {}
    n = 0
    t0 = time.time()
    for ist, st in enumerate(settings):
        tl = ctx['truths']
        tls = tl if ctx['setting_truths'][st] == 'all' else tl[:1]
        for a in cfg['truth_amps']:
            for it, t in enumerate(tls):
                seed = seed_case(base, ih, r, ist, d, a, it)
                ai = cfg['amps'].index(a)
                if 'delta' in t and SW['truths'] == 'posterior':
                    rng = np.random.default_rng(seed)
                    nds = draw_joint(ctx['b1']['posterior'][(h, r, g, a)], rng, nref)
                    keyset = {}
                    for kk, nd in enumerate(nds):
                        iw = land(cfg, nd['ic'], t['delta'])
                        keyset.setdefault((nd['ic'], iw, nd['k'], nd['ff'], nd['kw'], nd['ws'],
                                           tuple(nd['node'][q] for q in ALLQ)), []).append(kk)
                    H = {q: np.zeros((nref, 480)) for q in ALLQ}
                    for key in sorted(keyset):
                        ks = keyset[key]
                        tr = dict(a=ai, ic=key[0], iw=key[1], ff=key[3], kw=key[4], ws=key[5],
                                  node={q: key[6][q] for q in ALLQ})
                        Hk, okk = draw_rows(halves[g][ws[key[2]]], tr, cq, rng, len(ks))
                        if not okk:
                            check(f'draw-{h}-{r}-{d}-{a:g}-{it}', False, 'a missing bin in a drawn row')
                        for q in ALLQ:
                            H[q][ks] = Hk[q]
                elif 'delta' in t:
                    bn = ctx['b1']['bestnode'][(h, r, g, a)]
                    ic = ctx['pairs'][bn['p']][0]
                    tr = dict(a=ai, ic=ic, iw=land(cfg, ic, t['delta']), ff=bn['ff'], kw=bn['kw'],
                              ws=bn['ws'], node=dict(bn['node']))
                    H, lost, dp, okc = F.draw_truth(halves[g][ws[bn['w']]], tr, cq, seed, nref)
                    if not (dp <= 1e-9 and okc and lost == 0):
                        check(f'draw-{h}-{r}-{d}-{a:g}-{it}', False, f'sum p {dp:.2e}, lost {lost}')
                else:
                    nd = ctx['nodes_fn'](st, h, r, g, a)
                    tr = dict(a=ai, ic=t['ic'], iw=t['iw'], **nd)
                    H, lost, dp, okc = F.draw_truth(halves[g][t['w']], tr, cq, seed, nref)
                    if not (dp <= 1e-9 and okc and lost == 0):
                        check(f'draw-{h}-{r}-{d}-{a:g}-{it}', False, f'sum p {dp:.2e}, lost {lost}')
                x = F.read_sky_set(H, tabs_r, ctx['pairs'], ctx['lp'], tcw=False)
                rec = dict(T=x['T'], Tq=x['Tq'], T4=x['T4'])
                if it == 0:
                    counts[(st, a)] = {q: H[q][:mockcount].astype(np.int32) for q in ALLQ}
                    if wdev and st == ctx['line'] and a in (0.0, 1.0):
                        nn = min(N_WDEV, nref)
                        devs = []
                        for s0 in range(0, nn, 100):
                            sub = {q: H[q][s0:min(s0 + 100, nn)] for q in ALLQ}
                            Lw = [F.per_bin(sub, tb) for tb in tabs_r]
                            dv, _ = deviance(sub, Lw, ctx['pairs'], ai, (0, 1, 2, 3), (1, 2, 3))
                            devs.append(dv)
                        rec['wdev'] = np.concatenate(devs)
                res[(st, a, it)] = rec
                n += nref
                del H
    out(f'  unit H0 {h} r {r} {DIRS[d][1]}: {n} reference skies in {time.time() - t0:.0f} s')
    return res, counts


def refsets(REF, cfg, ctx, st, h, r, d, drop=None):
    """the H_N and H_CT reference sets of a read; drop = (a, k): the sky k of the
    central set of amplitude a left out (its own unit; PREREG-DR4-WB1.md, Section 6)"""
    tl = ctx['truths']
    tls = tl if ctx['setting_truths'][st] == 'all' else tl[:1]
    N = [REF[(h, r, d)][(st, 0.0, it)]['T'] for it in range(len(tls))]
    Ca = [b for b in cfg['truth_amps'] if b != 0.0]
    C = [REF[(h, r, d)][(st, b, it)]['T'] for b in Ca for it in range(len(tls))]
    if drop is not None:
        a, k = drop
        if a == 0.0:
            N[0] = np.delete(N[0], k)
        else:
            j = Ca.index(a)*len(tls)
            C[j] = np.delete(C[j], k)
    return N, C, Ca, len(tls)


def judge_sky(REF, cfg, ctx, st, h, r, d, T, Tq, T4):
    N, C, _, _ = refsets(REF, cfg, ctx, st, h, r, d)
    return judge(T, Tq, T4, N, C)


# ------------------------------------------------------------ marks
def context(cfg, kind, B1=None, box=(FC_LO0, FC_HI0), identity_asdr4=False):
    """the truths, the box, the companion pairs, the nodes of the settings, the axes"""
    nodes, _, _, _ = F.prolog(dict(cfg, settings=('as DR4',)))
    if SW.get('identity'):
        pairs, lp = F.sector_pairs(list(cfg['fcgrid']), cfg['deltas'])
        truths, _ = F.truths_of(cfg)
    else:
        pairs, lp = box_pairs(box, cfg)
        truths = box_truths(box, cfg, cfg['weights'])
    if kind in ('mark3', 'rates'):
        truths = delta_truths()
        line, settings, st_truths = 'after B1', ('after B1',), {'after B1': 'all'}
    else:
        line = 'as DR4'
        settings = ('as DR4', 'as EDR3', 'pessimistic') if kind == 'mark2' else ('as DR4',)
        st_truths = {'as DR4': 'all', 'as EDR3': 'central', 'pessimistic': 'central'}

    def nodes_fn(st, h, r, g, a):
        if identity_asdr4:
            return setting_nodes_v(cfg, nodes, 'as DR4', a)[0]
        return setting_nodes_v(cfg, nodes, st, a)[0]
    out('COMPANION BOX in use: f_c ' + ', '.join(f'{cfg["fcgrid"][i]:g}' for i in box_nodes(box, cfg))
        + f'; {len(pairs)} pairs (f_c, f_w), flat prior')
    out('TRUTHS: ' + '; '.join(t['name'] for t in truths))
    return dict(nodes=nodes, nodes_fn=nodes_fn, pairs=pairs, lp=lp, truths=truths, box=box,
                box_idx=box_nodes(box, cfg), line=line, settings=settings, setting_truths=st_truths,
                b1=B1, axes=axes_of(cfg, box))


def l1_lines(cfg, ctx, REF, units, st):
    res = []
    tl = ctx['truths']
    for (h, r) in units:
        for d, dn, _, _ in DIRS:
            N = [REF[(h, r, d)][(st, 0.0, it)]['T'] for it in range(len(tl))]
            C = [REF[(h, r, d)][(st, 1.0, it)]['T'] for it in range(len(tl))]
            m0, m1 = float(np.median(N[0])), float(np.median(C[0]))
            ts = 0.5*(m0 + m1)
            sn = [float(np.mean(x >= ts)) for x in N]
            sc = [float(np.mean(x < ts)) for x in C]
            o = max(sn) + max(sc)
            ok = m1 > m0 and o <= F.O_MARK
            res.append((h, r, d, m0, m1, ts, o, ok))
            out(f'  L1 H0 {h} r {r} {dn}: medians H_N {m0:+.2f}, H_CT {m1:+.2f} '
                f'({"above" if m1 > m0 else "NOT ABOVE"}); t* {ts:+.2f}; o {o:.4f} (H_N '
                f'{tl[int(np.argmax(sn))]["name"]} {max(sn):.4f} / H_CT {tl[int(np.argmax(sc))]["name"]} '
                f'{max(sc):.4f})')
    ok = all(x[7] for x in res)
    omax = max(x[6] for x in res)
    near = NEAR_O[0] <= omax <= NEAR_O[1]
    out(f'  L1 ({st}): {"RESOLVING" if ok else "NOT RESOLVING"} (largest o {omax:.4f})'
        + (' NEAR THE MARK' if near else ''))
    return dict(ok=ok, omax=omax, near=near, rows=res)


def mock_reads(cfg, ctx, REF, CNT, units_read, st, sh, d, a, nmock):
    Hc = CNT[(sh, NESTED, d)][(st, a)]
    reads = []
    for (h, r) in units_read:
        N, C, Ca, nt = refsets(REF, cfg, ctx, st, h, r, d)
        if (h, r) == (sh, NESTED):
            x = REF[(h, r, d)][(st, a, 0)]
            self_in = ('N', 0) if a == 0.0 else ('CT', Ca.index(a)*nt)
            j = judge_arr(x['T'][:nmock], x['Tq'][:nmock], x['T4'][:nmock], N, C, self_in=self_in)
            reads.append(j)
        else:
            halves, _ = unit_tables(cfg, h, r)
            Hq = {q: Hc[q][:nmock].astype(float) for q in ALLQ}
            y = F.read_sky_set(Hq, [halves[DIRS[d][3]][w] for w in cfg['weights']], ctx['pairs'],
                               ctx['lp'], tcw=False)
            reads.append(judge_arr(y['T'], y['Tq'], y['T4'], N, C))
    return reads


def mock_stops(cfg, ctx, CNT, units, st, nmock):
    """PREREG-DR4-WB1.md, Sections 4, 6: the one-direction posterior STOP of each central mock sky"""
    res = {}
    for sh in cfg['hs']:
        for d in (0, 1):
            for a in (0.0, 1.0):
                Hc = CNT[(sh, NESTED, d)][(st, a)]
                nm = min(nmock, Hc[0].shape[0])
                Hq = {q: Hc[q][:nm].astype(float) for q in ALLQ}
                fire = np.zeros(nm, bool)
                for (h, r) in units:
                    halves, _ = unit_tables(cfg, h, r)
                    tabs = [halves[DIRS[d][3]][w] for w in cfg['weights']]
                    for s0 in range(0, nm, 100):
                        sub = {q: Hq[q][s0:s0 + 100] for q in ALLQ}
                        s_a0, s_a1 = stop_sets_sky(sub, tabs, ctx['pairs'], ctx['lp'], ctx['box_idx'],
                                                   ctx['axes'])
                        for k in range(len(s_a0)):
                            if s_a0[k] & s_a1[k]:
                                fire[s0 + k] = True
                for k in range(nm):
                    res[(sh, d, a, k)] = bool(fire[k])
    return res


def reach_sky(own, n_hold, need):
    """PREREG-DR4-WB1.md, Section 7, the rule of the read applied to a mock sky: the sky itself returns the full
    conjunction (word, threshold, sign clauses) and enough of its resamples hold"""
    return bool(own) and n_hold >= need


def reach_block(cfg, ctx, REF, CNT, units_read, st, label, boot=None, stopsets=None,
                nboot_need=None, sidew=None, binds=None):
    """the reach of the three letters per boost table as truth and drawing direction.
    boot: {(sh, d, a, k): conj_arr of its resamples}; the share divides by nboot_need
    (200) and a missing sky is a failure; both forms of the sign clauses are kept.
    sidew: {(sh, d, a): the side reading's word of each mock sky} (PREREG-DR4-WB1.md, Sections 7 and 10): every reach is
    also printed with the side reading binding (a letter stands only if the side word of the
    sky itself is the letter's word); binds: the switches as set; reach and eligibility are
    judged with them (unset: without the side reading)"""
    res = {}
    binds = binds or {}
    for sh in cfg['hs']:
        for d, dn, _, _ in DIRS:
            for a in cfg['truth_amps']:
                nmock = min(N_MOCK, CNT[(sh, NESTED, d)][(st, a)][0].shape[0])
                reads = mock_reads(cfg, ctx, REF, CNT, units_read, st, sh, d, a, nmock)
                # stored for every mock real sky: its T, sign-clause T and word in EVERY unit read (in the unit
                # order units_read), so that later questions need not rest on the sky's own unit alone
                res[('sky', sh, d, a)] = dict(units=list(units_read), T=np.array([x['T'] for x in reads]),
                                              Tq=np.array([x['Tq'] for x in reads]), T4=np.array([x['T4'] for x in reads]),
                                              word=np.array([x['word'] for x in reads], dtype=object))
                conj = conj_arr(reads)
                wshare = {w_: float(np.mean(np.all([x['word'] == w_ for x in reads], axis=0)))
                          for w_ in ('LIKE THE LAW', 'LIKE NEWTON', 'LIKE NEITHER', 'UNDECIDED')}
                line = f'  {label} H0 {sh} {dn} truth {a:g}: words (same in every read) ' + ', '.join(
                    f'{k} {v:.3f}' for k, v in wshare.items())
                sw_ = sidew.get((sh, d, a)) if sidew is not None else None
                if sidew is not None and (sw_ is None or len(sw_) < nmock):
                    check(f'reach-side-{sh}-{d}-{a:g}', False, 'the side reading of the mock skies is missing')
                    sw_ = None
                for nm in ('DETECTION', 'SUPPORT', 'LIMIT'):
                    side_ok = (np.asarray(sw_[:nmock]) == letter_word(nm)) if sw_ is not None else None
                    xb = None
                    if boot is not None and a in (0.0, 1.0):
                        h_in, h_out, miss = 0, 0, []
                        f1, f2, f3, h_b = 0, 0, 0, 0
                        fb = dict(A=0, B=0, C=0)          # the three bootstrap forms (PREREG-DR4-WB1.md, Section 7)
                        fbb = dict(A=0, B=0, C=0)         # the same with the side reading binding
                        for k in range(nboot_need):
                            cj = boot.get((sh, d, a, k))
                            if cj is None:
                                miss.append(k)
                                continue
                            need = RES_HOLD*len(cj[nm])/N_RES
                            # PREREG-DR4-WB1.md, Section 7: the rule of the read: the sky itself returns the full
                            # conjunction, and its resamples hold the letter
                            own = bool(conj[nm][k])
                            own_t = bool(conj[nm + '_T'][k])
                            n_t = np.sum(cj[nm + '_T'])
                            n_cl = np.sum(cj[clause_of(nm)])
                            h_in += int(reach_sky(own, np.sum(cj[nm]), need))
                            h_out += int(reach_sky(own, n_t, need))
                            # the three forms of Section 7: the sign clauses on the sky itself (the registered
                            # form), holding in at least half of the resamples, in at least 95 per cent of them;
                            # word and threshold always in at least 95 of 100 resamples and on the sky itself
                            f1 += int(reach_sky(own, n_t, need))
                            f2 += int(reach_sky(own_t, n_t, need) and n_cl >= 0.5*len(cj[nm]))
                            f3 += int(reach_sky(own_t, n_t, need) and n_cl >= need)
                            nres_ = len(cj[nm])
                            n_sg = np.sum(cj[sign_of(nm)])
                            okf = dict(A=reach_sky(own, n_t, BOOT_SHARE['A']*nres_),
                                       B=reach_sky(own, n_t, BOOT_SHARE['B']*nres_),
                                       C=reach_sky(own, n_sg, BOOT_SHARE['C']*nres_))
                            for f_ in fb:
                                fb[f_] += int(okf[f_])
                                if side_ok is not None:
                                    fbb[f_] += int(okf[f_] and bool(side_ok[k]))
                            if side_ok is not None:
                                hold_n = n_t if SW['clauses'] == 'outside' else np.sum(cj[nm])
                                if clauses_form() == 'half':
                                    h_b += int(reach_sky(own_t and bool(side_ok[k]), n_t, need)
                                               and n_cl >= 0.5*len(cj[nm]))
                                else:
                                    h_b += int(reach_sky(own and bool(side_ok[k]), hold_n, need))
                        if miss:
                            check(f'reach-skies-{sh}-{d}-{a:g}-{nm}', False,
                                  f'{len(miss)} of the {nboot_need} mock skies have no resamples')
                        x_in, x_out = h_in/nboot_need, h_out/nboot_need
                        x = x_out if SW['clauses'] == 'outside' else x_in
                        if clauses_form() == 'half':
                            x = f2/nboot_need             # PREREG-DR4-WB1.md, Section 7: the form in force
                        if boot_form() in ('B', 'C'):
                            x = fb[boot_form()]/nboot_need    # PREREG-DR4-WB1.md, Section 7: the bootstrap form in force
                        res[(sh, d, a, nm, 'bootforms')] = {f_: fb[f_]/nboot_need for f_ in fb}
                        res[(sh, d, a, nm, 'inside')] = x_in
                        res[(sh, d, a, nm, 'outside')] = x_out
                        res[(sh, d, a, nm, 'forms')] = (f1/nboot_need, f2/nboot_need, f3/nboot_need)
                        if side_ok is not None:
                            xb = h_b/nboot_need if boot_form() == 'A' else fbb[boot_form()]/nboot_need
                        line += (f'; {nm} {x:.3f} (clauses outside {x_out:.3f}, inside {x_in:.3f}; three forms '
                                 f'(Section 7): the clauses on the sky itself {f1/nboot_need:.3f}, in at least half '
                                 f'of the resamples {f2/nboot_need:.3f}, in at least {RES_HOLD} of {N_RES} '
                                 f'{f3/nboot_need:.3f}; the bootstrap forms A {fb["A"]/nboot_need:.3f}, B '
                                 f'{fb["B"]/nboot_need:.3f}, C {fb["C"]/nboot_need:.3f})')
                    else:
                        x = float(np.mean(conj[nm]))
                        if side_ok is not None:
                            xb = float(np.mean(conj[nm] & side_ok))
                        line += f'; {nm} {x:.3f}'
                    res[(sh, d, a, nm)] = x
                    if xb is not None:
                        res[(sh, d, a, nm, 'side')] = xb
                        line += f' [with the side reading binding {xb:.3f}]'
                if stopsets is not None and a in (0.0, 1.0):
                    v = [stopsets[(sh, d, a, k)] for k in range(nmock) if (sh, d, a, k) in stopsets]
                    res[(sh, d, a, 'STOP')] = float(np.mean(v)) if v else float('nan')
                    line += f'; posterior STOP (one direction) {res[(sh, d, a, "STOP")]:.3f}'
                out(line + ('' if a in (0.0, 1.0) else ' [law at 0.8: beside, without the bootstrap]'))
    words_ = {}
    for nm, a in (('DETECTION', 1.0), ('SUPPORT', 1.0), ('LIMIT', 0.0)):
        v0 = [res[(sh, d, a, nm)] for sh in cfg['hs'] for d in (0, 1)]
        vb = [res.get((sh, d, a, nm, 'side')) for sh in cfg['hs'] for d in (0, 1)]
        have_b = all(x is not None for x in vb)
        bind = bool(binds.get(side_dir(nm)))
        if bind and not have_b:
            check(f'reach-side-{nm}', False, 'the side reading binds but its reach was not computed')
        v = vb if (bind and have_b) else v0
        ok = all(x >= REACH_P for x in v)
        near = NEAR_SHARE[0] <= min(v) <= NEAR_SHARE[1]
        words_[nm] = dict(ok=ok, lo=min(v), hi=max(v), near=near, side_binds=bind,
                          lo_without=min(v0), lo_with=min(vb) if have_b else None)
        other = ''
        if boot is not None:
            ow = 'inside' if SW['clauses'] == 'outside' else 'outside'
            vo = [res[(sh, d, a, nm, ow)] for sh in cfg['hs'] for d in (0, 1)]
            other = f'; second column, the clauses {ow} the bootstrap: {min(vo):.3f} to {max(vo):.3f}'
        if boot is not None:
            other += '; the bootstrap forms (PREREG-DR4-WB1.md, Section 7; judged by ' + boot_form() + (
                ', BOOT_FORM unset: a trial or a rehearsal judges by A' if BOOT_FORM is None else '') + '): ' + '; '.join(
                f'{f_} {min(res[(sh, d, a, nm, "bootforms")][f_] for sh in cfg["hs"] for d in (0, 1)):.3f} to '
                f'{max(res[(sh, d, a, nm, "bootforms")][f_] for sh in cfg["hs"] for d in (0, 1)):.3f}' for f_ in ('A', 'B', 'C'))
        if have_b:
            other += (f'; without the side reading {min(v0):.3f} to {max(v0):.3f}, with it binding '
                      f'{min(vb):.3f} to {max(vb):.3f}; judged {"WITH" if bind else "without"} it (switch '
                      f'{side_dir(nm)}: {SIDE_BINDS.get(side_dir(nm))})')
        out(f'  reach {nm}: {"within reach" if ok else "NOT within reach"} ({min(v):.3f} to '
            f'{max(v):.3f}; clauses {SW["clauses"]} the bootstrap){" NEAR THE MARK" if near else ""}'
            + other)
    return res, words_


# ------------------------------------------------------------ gates and identities
def gate_path(kind):
    """real: the fixed paths the pull script reads; rehearsal: the rehearsal directory;
    trial: none (a trial never writes a gate)"""
    if RUN['cls'] == 'real':
        return dict(A=GATE_A, mark2=GATE_MARK2, B1=GATE_B1, mark3=GATE_MARK3, rates=GATE_RATES)[kind]
    if RUN['cls'] == 'rehearsal':
        given = RUN.get('gates', {}).get(kind)
        return given or os.path.join(RUN['tmp'], f'dr4_{TAG2}_gate_{kind}_rehearsal.txt')
    return None


def write_gate(kind, list_sha, man_sha, result_sha, lines, list_letter=None):
    """PREREG-DR4-WB1.md, Sections 9 and 12: called only by main() AFTER the result file is on
    disk; the gate names the list, the manifest of the pull B1 directory (gates B1 and
    mark3) and the SHA-256 of the result read back from disk. Written only with every
    check passed and no field missing (PREREG-DR4-WB1.md, Section 12); first line 'kind: <kind>', last line PASS
    (the form of calcs/dr4_wb1_pull.py gate_ok); a rehearsal gate carries the marker
    line; atomic (temporary name, rename)"""
    path = gate_path(kind)
    if path is None:
        out(f'gate file of kind {kind}: NOT written (class {RUN["cls"]} writes no gate)')
        return False
    miss = [n for n, v in (('list_sha256', list_sha), ('manifest_sha256', man_sha),
                           ('result_sha256', result_sha)) if not v]
    if miss:
        check(f'gate-{kind}-fields', False, f'the gate would name no {miss}')
    if not checks_ok():
        out(f'gate file of kind {kind}: NOT written (failed checks: {failed_checks()})')
        return False
    letter = list_letter or REAL_LIST
    if (RUN['cls'] == 'real') != (letter == REAL_LIST):
        check(f'gate-{kind}-letter', False, f'class {RUN["cls"]} with table set {letter}')
        return False
    # kind first; a rehearsal gate has the marker as its second line (the data side's form)
    txt = [f'kind: {kind}'] + ([MARK] if RUN['cls'] != 'real' else []) + [
        f'list: {letter}', f'list_sha256: {list_sha}', f'manifest_sha256: {man_sha}',
        f'result_sha256: {result_sha}'] + ([] if WB2_ID else [f'test: {TEST}', f'configuration_sha256: {CFG2_SHA}']) + list(lines) + ['PASS']
    write_atomic(path, ('\n'.join(txt) + '\n').encode('utf-8'))
    out(f'gate file {rel(path)} written: PASS (result {result_sha})')
    return True


def gate_reads_ok(path, kind, list_sha, man_sha, rehearsal=None):
    """calcs/dr4_wb1_pull.py gate_ok restated line by line (importing it would change the
    working directory, os.chdir at its L104): regular file, first line 'kind: <kind>',
    ends in a newline with last line exactly PASS, names the list's and the manifest's
    SHA-256; and a missing expected value is a failure (PREREG-DR4-WB1.md, Section 12); plus the rehearsal marker:
    present in class rehearsal, absent in class real"""
    rehearsal = (RUN['cls'] != 'real') if rehearsal is None else rehearsal
    if not list_sha or not man_sha:
        return False, f'expected list {list_sha} / manifest {man_sha} missing'
    if not (os.path.isfile(path) and not os.path.islink(path)):
        return False, 'not a regular file'
    raw = io.open(path, encoding='utf-8', newline='').read()
    ls = raw.split('\n')
    if ls[0] != f'kind: {kind}':
        return False, f'first line is not kind: {kind}'
    if not raw.endswith('\n') or ls[-1] != '' or ls[-2] != 'PASS':
        return False, 'last line is not exactly PASS'
    if f'list_sha256: {list_sha}' not in ls:
        return False, 'does not name the list SHA-256'
    if f'manifest_sha256: {man_sha}' not in ls:
        return False, 'does not name the manifest SHA-256'
    if (MARK in ls) != rehearsal:
        return False, 'rehearsal marker ' + ('missing' if rehearsal else 'present')
    if rehearsal and kind != 'A' and ls[1] != MARK:
        return False, 'the rehearsal marker is not the second line'
    letters = [l[len('list: '):] for l in ls if l.startswith('list: ')]
    if len(letters) != 1 or (letters[0] == REAL_LIST) == rehearsal:
        return False, f'table-set letter {letters} does not fit the class'
    return True, ''


def gate_result_sha(path):
    for l in io.open(path, encoding='utf-8').read().split('\n'):
        if l.startswith('result_sha256: '):
            return l[len('result_sha256: '):]
    return None


def load_input(path, kinds, want_cls=None):
    """a previous step's result: its class must be that of this run (a real mode
    refuses a rehearsal's or a trial's), its kind one of `kinds`; -> (result, sha)"""
    if not path or not os.path.isfile(path):
        sys.exit(f'dr4_wb1_decide: input {path} absent; nothing written')
    sha = sha256_file(path)
    with open(path, 'rb') as fi:
        R = pickle.load(fi)
    want = want_cls or RUN['cls']
    if R.get('cls') != want:
        sys.exit(f'dr4_wb1_decide: input {rel(path)} is of class {R.get("cls")}, this run {want}; '
                 'refused')
    if R.get('kind') not in kinds:
        sys.exit(f'dr4_wb1_decide: input {rel(path)} is a {R.get("kind")}, not one of {kinds}')
    if R.get('status') != 'OK':
        sys.exit(f'dr4_wb1_decide: input {rel(path)} has status {R.get("status")}; refused')
    wb1_ok = WB2_ID and R.get('kind') in ('mark2', 'mark2_resolved') and R.get('program') == WB1_PROGRAM_SHA
    if R.get('program') != PROGRAM_SHA and not wb1_ok:       # identity mode: WB1's mark-2 result is read as b1's input
        sys.exit(f'dr4_wb1_decide: input {rel(path)} was written by the program {R.get("program")}, this is '
                 f'{PROGRAM_SHA}; refused (PREREG-DR4-WB1.md, Section 12)')
    cfg_refused(R, rel(path))
    if RUN['cls'] == 'real' and (R.get('list') != REAL_LIST or not R.get('list_sha256')):
        sys.exit(f'dr4_wb1_decide: input {rel(path)} names list {R.get("list")} / '
                 f'{R.get("list_sha256")}; refused (PREREG-DR4-WB1.md, Section 2)')
    return R, sha


def cfg_stamp(obj):
    """WB2 mode: a result or work part stores the configuration's SHA-256 (identity mode: unchanged, WB1's keys)"""
    return obj if WB2_ID else dict(obj, configuration_sha256=CFG2_SHA)


def cfg_refused(R, name):
    """WB2 mode: a result or work part written under another configuration is refused"""
    if not WB2_ID and R.get('configuration_sha256') != CFG2_SHA:
        sys.exit(f'dr4_wb2_decide: input {name} was written under the configuration {R.get("configuration_sha256")}, '
                 f'this run uses {CFG2_SHA} ({os.path.relpath(CFG2_PATH, ROOT)}); refused')


def a4_audit(B1):
    """PREREG-DR4-WB1.md, Section 5: nothing in a b1 result allows the difference of the close bin's
    log-evidences between amplitudes to be formed: no key of a likelihood level or a
    normalizing constant; every stored posterior normalized within its amplitude"""
    bad = []
    forbidden = re.compile(r'(^|_)(lz|lnz|logz|loglik|evidence|lmax|ldev|dev|saturated|deviance|'
                           r'lnl|level)($|_)', re.I)

    def walk(x, path):
        if isinstance(x, dict):
            for k, v in x.items():
                if isinstance(k, str) and forbidden.search(k):
                    bad.append(f'{path}/{k}')
                walk(v, f'{path}/{k}')
        elif isinstance(x, (list, tuple)):
            for i, v in enumerate(x):
                walk(v, f'{path}[{i}]')
    walk(B1, '')
    for key, cp in B1.get('posterior', {}).items():
        s = sum(cp['pjoint'].values())
        if abs(s - 1.0) > 1e-9:
            bad.append(f'pjoint {key} sums to {s}')
        for k2, nd in cp['nodes'].items():
            live = np.isfinite(nd['shared'])
            if any(np.isnan(np.asarray(x, float)).any() for x in [nd['shared']] + list(nd['cond'].values())):
                bad.append(f'NaN in {key} {k2}')
            if not live.any():
                # PREREG-DR4-WB1.md, Section 6: a (f_c, weight) with no mass on the slice has posterior zero, never drawn
                if cp['pjoint'].get(k2, 0.0) != 0.0:
                    bad.append(f'{key} {k2} has no mass but a joint weight {cp["pjoint"].get(k2)}')
                continue
            if abs(float(logsumexp(nd['shared']))) > 1e-9:
                bad.append(f'shared {key} {k2} not normalized')
            for q, c in nd['cond'].items():
                z = logsumexp(c, axis=(1, 3))
                if z.shape != live.shape:
                    bad.append(f'cond {key} {k2} Q{q + 1} of shape {z.shape}, the shared posterior {live.shape}')
                elif float(np.max(np.abs(z[live]))) > 1e-9:
                    bad.append(f'cond {key} {k2} Q{q + 1} not normalized')
    return bad


# ------------------------------------------------------------ mark 2 and the repeat
def cfg_args(args):
    """the configuration of a step: list, set, table root and (rehearsal only) the boost
    tables used"""
    c = cfg_of(args.list, args.alias, set_=args.set or '', root=args.tables_root)
    if args.hs:
        c['hs'] = tuple(int(x) for x in args.hs.split(','))
    return c


def list_sha256_of(path):
    """the list's SHA-256 as calcs/dr4_wb1_pull.py read_list() computes it (restated, since
    importing the pull script changes the working directory): lines starting with '#'
    skipped; the first other line is the header, which must hold no value column (its
    header_ok: no column containing pmra, pmdec, pm1, pm2, radial_velocity, rv1, rv2 or vel
    unless it ends in _error1, _error2, _error or starts with sigv); the columns source_id1
    and source_id2 of every further line, as integers; the SHA-256 of the UTF-8 text
    ''.join(f"{a},{b}\\n" for a, b in sorted(zip(s1, s2))). Never the hash of the file."""
    words = ('pmra', 'pmdec', 'pm1', 'pm2', 'radial_velocity', 'rv1', 'rv2', 'vel')
    s1, s2, head = [], [], None
    with io.open(path, encoding='utf-8') as fi:
        for ln in fi:
            if ln.startswith('#'):
                continue
            fl = ln.rstrip('\n').split(',')
            if head is None:
                head = fl
                bad = [c for c in head if any(w in c.lower() for w in words)
                       and not c.lower().endswith(('_error1', '_error2', '_error'))
                       and not c.lower().startswith('sigv')]
                if bad:
                    sys.exit(f'dr4_wb1_decide: {path}: the header holds value columns {bad}; refused')
                j = [head.index('source_id1'), head.index('source_id2')]
                continue
            s1.append(int(fl[j[0]]))
            s2.append(int(fl[j[1]]))
    return sha256_text(''.join(f'{a},{b}\n' for a, b in sorted(zip(s1, s2)))), len(s1)


def candidates_sha(args):
    """PREREG-DR4-WB1.md, Sections 2 and 12: the list's SHA-256 recomputed from the candidate file, by the pull script's
    definition (list_sha256_of)"""
    if not args.candidates or not os.path.isfile(args.candidates):
        sys.exit('dr4_wb1_decide: --candidates <the candidate list> is needed (PREREG-DR4-WB1.md, Section 2); nothing written')
    RUN['list_sha256'], _ = list_sha256_of(args.candidates)
    return RUN['list_sha256']


def gate_field(path, key):
    vals = [l[len(key) + 2:] for l in io.open(path, encoding='utf-8').read().split('\n')
            if l.startswith(key + ': ')]
    return vals[0] if len(vals) == 1 else None


def gate_A_manifest(lsha):
    """PREREG-DR4-WB1.md, Section 6: mark 2 takes the manifest of pull A from gate A (written by the data side, which
    recomputes it), after checking that gate as the pull script's gate_ok does; a lock"""
    gp = gate_path('A')
    man = gate_field(gp, 'manifest_sha256') if gp and os.path.isfile(gp) else None
    ok, why = gate_reads_ok(gp, 'A', lsha, man) if gp else (False, 'no gate path')
    if ok and not HEX64.match(man or ''):
        ok, why = False, 'its manifest is not a SHA-256'
    check('gate-A', ok, f'{rel(gp) if gp else gp}: {why or "PASS, kind A, the candidate list, the manifest of pull A"}')
    if not ok:
        sys.exit(f'dr4_wb1_decide: gate A does not open ({why}); nothing written')
    return man


def first_run_near(which):
    """PREREG-DR4-WB1.md, Section 6: a repeat exists only after a first verdict NEAR; returns the first run's SHA-256"""
    p = out_path(which, '.pkl')
    A, sa = load_input(p, (which,))
    if A['verdict'] != 'NEAR' or A['repeat'] or A['base'] != SEED[which]:
        sys.exit(f'dr4_wb1_decide: --repeat refused: the first run of {which} is {A["verdict"]} (a repeat '
                 'exists only after a first verdict NEAR)')
    return sa


def mark2(args):
    cfg = dict(cfg_args(args), rs=(NESTED,))
    lsha = candidates_sha(args)
    manA = gate_A_manifest(lsha)
    first = first_run_near('mark2') if args.repeat else None
    base = SEED['mark2'] + (REPEAT_OFFSET if args.repeat else 0)
    out(f'{TEST} DECISION PROGRAM, POWER MARK 2. Machine clock {stamp()}. Units H0 {list(cfg["hs"])} '
        f'x r nested; list {cfg["list"]}; N {args.nref}; seed base {base}. Reach WITHOUT the '
        f'bootstrap (PREREG-DR4-WB1.md, Section 6). Class {RUN["cls"]}.')
    gate_queue(cfg, (NESTED,))
    units = [(h, NESTED) for h in cfg['hs']]
    inputs = dict(program=PROGRAM_SHA, tables=tables_hash(cfg, units))
    ctx = context(cfg, 'mark2')
    REF, CNT = {}, {}
    for (h, r) in units:
        for d in (0, 1):
            REF[(h, r, d)], CNT[(h, r, d)] = ref_unit_dir(cfg, h, r, d, ctx, ctx['settings'],
                                                          args.nref, base)
    L1 = l1_lines(cfg, ctx, REF, units, 'as DR4')
    stops = mock_stops(cfg, ctx, CNT, units, 'as DR4', args.nmockstop2)
    reach, rw = reach_block(cfg, ctx, REF, CNT, units, 'as DR4', 'mark 2', stopsets=stops)
    for st in ('as EDR3', 'pessimistic'):
        out(f'  description, setting {st} (central truths only; p values over 1 and 2 truths):')
        reach_block(cfg, ctx, REF, CNT, units, st, f'mark 2 {st}')
    words_ = dict(L1=L1['ok'], **{k: v['ok'] for k, v in rw.items()})
    near = (['L1'] if L1['near'] else []) + [k for k in ('LIMIT', 'DETECTION', 'SUPPORT') if rw[k]['near']]
    v = f1_verdict(words_['L1'], words_)
    if not checks_ok():
        verdict = 'FAIL'
    elif near and not args.repeat:
        verdict = 'NEAR'
    else:
        verdict = v
    out(f'VERDICT OF POWER MARK 2 (PREREG-DR4-WB1.md, Section 6): {verdict}'
        + (f' (failed checks: {failed_checks()})' if verdict == 'FAIL' else '')
        + (f' (near the mark: {near}; repeat with --repeat, then resolve mark2)' if verdict == 'NEAR'
           else '') + f'; words {words_}')
    res = dict(kind='mark2', verdict=verdict, words=words_, near=near, L1=L1, reach=rw, base=base,
               cfg=cfg, inputs=dict(inputs, candidates=lsha, manifest_A=manA, first=first),
               repeat=bool(args.repeat), list_sha256=lsha, manifest_A=manA)
    if verdict == 'PASS' and not args.repeat:
        res['gates'] = [dict(kind='mark2', list=cfg['list'], list_sha=lsha, man_sha=manA,
                             lines=[f'mark2: words {words_}'])]
    return res


def resolve(args):
    """PREREG-DR4-WB1.md, Section 6: the words of the first run and of its repeat for the near quantities"""
    which = args.sub[0]
    first_p = out_path(f'{which}' if which == 'mark2' else 'mark3', '.pkl')
    rep_p = out_path(f'{which}_repeat' if which == 'mark2' else 'mark3_repeat', '.pkl')
    A, sa = load_input(first_p, (which,))
    B, sb = load_input(rep_p, (which,))
    return resolve_core(which, A, sa, B, sb, first_p)


def resolve_core(which, A, sa, B, sb, first_p='(given)'):
    """PREREG-DR4-WB1.md, Section 6: the repeat must have passed every check and not be FAIL; the
    two runs must share the program, the tables and (mark 3) the b1 result, (mark 2) the
    candidate list; any failure: status FAILED, no verdict, no gate"""
    out(f'{TEST} DECISION PROGRAM, RESOLVE {which}. Machine clock {stamp()}. Near quantities of the '
        f'first run: {A.get("near")}.')
    bad = []
    if A['base'] + REPEAT_OFFSET != B['base'] or not B['repeat'] or A['repeat']:
        bad.append('not the first run and its repeat (base + 500)')
    if A['verdict'] != 'NEAR':
        bad.append(f'the first run is {A["verdict"]}, not NEAR')
    if B['verdict'] == 'FAIL' or not all(ok for _, ok in B.get('checks', [('none', False)])):
        bad.append('the repeat has a failed check or the verdict FAIL')
    if not all(ok for _, ok in A.get('checks', [('none', False)])):
        bad.append('the first run has a failed check')
    if B['inputs'].get('first') != sa:
        bad.append('the repeat does not name this first run (PREREG-DR4-WB1.md, Section 6)')
    shared = ('program', 'tables') + (('b1',) if which == 'mark3' else ('candidates', 'manifest_A'))
    for k in shared:
        if not A['inputs'].get(k) or A['inputs'].get(k) != B['inputs'].get(k):
            bad.append(f'first run and repeat differ in {k} ({A["inputs"].get(k)} / {B["inputs"].get(k)})')
    if A.get('list_sha256') != B.get('list_sha256') or not A.get('list_sha256'):
        bad.append('first run and repeat name different candidate lists')
    check(f'resolve-{which}-inputs', not bad, 'repeat clean; first run and repeat share '
          + ', '.join(shared) + (f'; FAILED: {bad}' if bad else ''))
    res = dict(kind=f'{which}_resolved', first_sha=sa, repeat_sha=sb, cfg=A['cfg'],
               list_sha256=A.get('list_sha256'), manifest_A=A.get('manifest_A'),
               inputs=dict(A['inputs'], program=PROGRAM_SHA, first=sa, repeat=sb))
    if bad:
        res.update(verdict=None, status=f'FAILED ({"; ".join(bad)})')
        out(f'RESOLVE {which}: FAILED, no verdict, no gate ({bad})')
        return res
    w = resolve_words(A['words'], B['words'], A['near'])
    res['words'] = w
    for q in A['near']:
        out(f'  {q}: first run {A["words"][q]}, repeat {B["words"][q]} -> '
            f'{"stands" if A["words"][q] == B["words"][q] else "NOT RESOLVING / vetoed"}')
    if which == 'mark2':
        v = 'FAIL' if not checks_ok() else f1_verdict(w['L1'], w)
        res['verdict'] = v
        out(f'VERDICT OF POWER MARK 2 AFTER THE REPEAT: {v}')
        if v == 'PASS':
            res['gates'] = [dict(kind='mark2', list=A['cfg']['list'], list_sha=A.get('list_sha256'),
                                 man_sha=A.get('manifest_A'),
                                 lines=[f'mark2 resolved: words {w}; first {sa}; repeat {sb}'])]
    else:
        elig, up = a5_eligible(w, A['stop_ok'])
        if up == 'SUPPORT' and A['words'].get('DETECTION') and 'SUPPORT' not in A['near'] and \
                A['rw']['SUPPORT']['near']:
            check('resolve-support-near', False, 'SUPPORT became the letter in force but its near share '
                  'was not resolved with this repeat')
        v = 'FAIL' if not checks_ok() else ('PASS' if elig else 'STOP')
        res.update(verdict=v, upward=up, first_path=rel(first_p) if os.path.isabs(str(first_p)) else first_p,
                   b1_close_sha256=A.get('b1_close_sha256'), meta=A.get('meta'))
        out(f'UPWARD LETTER IN FORCE AFTER THE REPEAT: {up}; ELIGIBILITY: {v}')
        if v == 'PASS':
            res['gates'] = [dict(kind='mark3', list=(A.get('meta') or {}).get('list'), list_sha=A.get('list_sha256'),
                                 man_sha=(A.get('meta') or {}).get('manifest_B1'),
                                 lines=[f'mark3 resolved: words {w}; upward {up}; first {sa}; repeat {sb}'])]
    return res


# ------------------------------------------------------------ b1
def tables_counts(cfg, units):
    return {(h, r): unit_tables(cfg, h, r)[1] for (h, r) in units}


def counts_match(counts, cqs, bins, label):
    """PREREG-DR4-WB1.md, Section 9: the data's pair counts per stratum and separation bin equal the
    tables' counts (those with which every reference sky is drawn; cqs = {unit: counts})
    in every unit; a mismatch is a STOP, never a silent LIKE NEITHER"""
    bad = []
    for (h, r), cq in cqs.items():
        for q in ALLQ:
            for b in bins:
                if int(counts[q, b].sum()) != int(cq[q][b]):
                    bad.append((h, r, q + 1, b, int(counts[q, b].sum()), int(cq[q][b])))
    check(f'{label}-counts-as-tables', not bad, 'the data\'s pairs per stratum and separation bin '
          f'{list(bins)} equal the tables\' counts in every unit' + (f'; differ (unit, stratum, bin, '
                                                                    f'data, tables) {bad[:4]}' if bad else ''))
    return bad


def close_sha(counts):
    return hashlib.sha256(np.ascontiguousarray(counts[:, 0]).astype('<i8').tobytes()).hexdigest()


def b1(args, counts=None, meta=None, cfg=None, M2=None, M2sha=None):
    if not S2['mark2']:
        # PREREG-DR4-WB2.md, section 3, item 8 and section 5: no power mark 2 (it guarded the fetch of the close pairs, which are fetched); the list and the manifest
        # of pull A are checked against gate A instead, the tables are those of the configuration
        M2, M2sha = dict(verdict='PASS', inputs={}), None
    elif M2 is None:
        M2, M2sha = load_input(args.mark2, ('mark2', 'mark2_resolved'))
        # PREREG-DR4-WB1.md, Section 6: the first run's PASS or a resolve result, never a repeat by itself; and its gate
        if M2['kind'] == 'mark2' and (M2.get('repeat') or M2.get('base') != SEED['mark2']):
            sys.exit('dr4_wb1_decide: b1 refuses a repeat of power mark 2 by itself (PREREG-DR4-WB1.md, Section 6)')
        gp = gate_path('mark2')
        okg, why = gate_reads_ok(gp, 'mark2', M2.get('list_sha256'), M2.get('manifest_A'))
        if okg and gate_result_sha(gp) != M2sha:
            okg, why = False, f'names the result {gate_result_sha(gp)}, not {M2sha}'
        check('b1-gate-mark2', okg, f'{rel(gp)}: {why or "PASS, kind mark2, list, manifest of pull A, result"}')
        if not okg:
            sys.exit('dr4_wb1_decide: b1 refuses without the gate of power mark 2 (PREREG-DR4-WB1.md, Section 6)')
    if M2['verdict'] != 'PASS':
        sys.exit('dr4_wb1_decide: b1 refuses: power mark 2 is not PASS (nor a resolved PASS; PREREG-DR4-WB1.md, Section 6)')
    if cfg is None:
        cfg = cfg_args(args)
    rs = (NESTED,) if args.units == 'n' else tuple(cfg['rs'])
    out(f'{TEST} DECISION PROGRAM, B1 (the close pairs). Machine clock {stamp()}. Units H0 '
        f'{list(cfg["hs"])} x r {list(rs)}; noise factors {list(cfg["fpmgrid"])}; second widths '
        f'{list(cfg["wsgrid"])}; weights {list(cfg["weights"])}. Class {RUN["cls"]}. No '
        'evidence ratio of the close bin is computed, kept or printed (PREREG-DR4-WB1.md, Section 5).')
    if counts is None:
        if not args.pairs:
            sys.exit('dr4_wb1_decide: b1 needs --pairs (the per-pair file whose hash is verified)')
        counts, _, meta = load_data(args.data, args.pairs)
    RUN['list_sha256'] = meta.get('list_sha256')
    gp2 = gate_path('mark2')
    if gp2 is not None:                           # PREREG-DR4-WB1.md, Section 12: the gate hash the data side recorded
        g2sha = sha256_file(gp2) if os.path.isfile(gp2) else None
        check('b1-gate-mark2-as-data', bool(g2sha) and meta.get('gate_mark2_sha256') == g2sha,
              f'the data side recorded the mark-2 gate {meta.get("gate_mark2_sha256")}; the gate read {g2sha}')
    if not S2['mark2']:                           # PREREG-DR4-WB2.md, section 3, item 8: gate A names the list and the manifest of pull A
        manA = gate_A_manifest(meta.get('list_sha256'))
        check('b1-manifest-A-as-gateA', bool(manA) and meta.get('manifest_A') == manA,
              f'the data side names the manifest of pull A of gate A; the list {meta.get("list_sha256")} is the one gate A names')
    else:
        check('b1-manifest-A-as-mark2', bool(M2.get('manifest_A')) and meta.get('manifest_A') == M2.get('manifest_A'),
              'the data side names the manifest of pull A of power mark 2')
        check('b1-list-as-mark2', bool(M2.get('list_sha256')) and meta.get('list_sha256') == M2.get('list_sha256'),
              f'the data side names the candidate list of power mark 2 ({meta.get("list_sha256")})')
    if RUN['cls'] == 'real':
        check('b1-data-letter', meta.get('list') == REAL_LIST and cfg['list'] == REAL_LIST,
              'data and tables of the set q (PREREG-DR4-WB1.md, Sections 2, 4)')
    extra = int(counts[:, 1:].sum())
    check('b1-close-only', extra == 0, f'the counts hold the close bin only (pairs in other bins {extra})')
    Hc = H_of(counts, bins=(0,))
    gate_queue(cfg, rs)
    units = [(h, r) for h in cfg['hs'] for r in rs]
    inputs = dict(program=PROGRAM_SHA, tables=tables_hash(cfg, units), mark2=M2sha,
                  data=meta.get('data_sha256'), pairs_csv=meta.get('pairs_csv_sha256'),
                  manifest_B1=meta.get('manifest_B1'))
    m2u = [(h, NESTED) for h in cfg['hs']]
    if S2['mark2']:
        check('b1-tables-as-mark2', bool(M2['inputs'].get('tables'))
              and M2['inputs']['tables'] == tables_hash(cfg, m2u),
              f'the tables of the nested units are those power mark 2 read ({M2["kind"]})')
    nodes0 = F.prolog(dict(cfg, settings=('as DR4',)))[0]
    fpm_fix = asdr4_fpm_nodes(cfg, nodes0)
    out('the reference skies after pull B1 are drawn from the close-pair posterior conditioned on the noise '
        'factors of the setting "as DR4": ' + ', '.join(f'Q{q + 1} {cfg["fpmgrid"][fpm_fix[q]]:g}' for q in ALLQ)
        + ' (PREREG-DR4-WB1.md, Section 6)' if fpm_fix is not None else 'the reference skies after pull B1 are '
        'drawn from the full joint close-pair posterior, each stratum\'s noise factor included (PREREG-DR4-WB2.md, section 3, item 5: nothing held)')
    counts_match(counts, tables_counts(cfg, units), (0,), 'b1')
    # every check that needs no fit is a lock: a failure refuses, computes nothing, writes nothing
    if not checks_ok():
        sys.exit(f'dr4_wb1_decide: b1\'s locks do not open ({failed_checks()}); nothing is computed or written')
    ws = list(cfg['weights'])
    box = (FC_LO0, FC_HI0)
    stops = []

    def edge_pass(box, label):
        bi = box_nodes(box, cfg)
        pairs, lp = box_pairs(box, cfg)
        axes = axes_of(cfg, box)
        fires = []
        for (h, r) in units:
            halves, _ = unit_tables(cfg, h, r)
            for g in ('A', 'B'):
                Lw = [F.per_bin(Hc, halves[g][w], nread=len(cfg['amps'])) for w in ws]
                ps = [amp_posteriors(Lw, pairs, lp, cfg['amps'].index(a), (0,), bi, axes)
                      for a in (0.0, 1.0)]
                post = {k: 0.5*(ps[0][k] + ps[1][k]) for k in ps[0]}
                tag = f'H0 {h} r {r} half {g}'
                for kind, txt in edge_clauses(post, axes):
                    fires.append((tag, kind, txt))
                lo, hi = ends(axes['fc'])
                out(f'  edge rule {label} {tag}: f_c box ends (by value) {axes["fc"][lo]:g} '
                    f'{post["fc"][0, lo]:.3f} / {axes["fc"][hi]:g} {post["fc"][0, hi]:.3f}; highest factor '
                    + '/'.join(f'{post[f"fpm{q}"][0, ends(axes["fpm"])[1]]:.3f}' for q in CLEAN)
                    + f'; highest width {post["ws"][0, ends(axes["ws"])[1]]:.3f}')
        return fires
    # PREREG-DR4-WB1.md, Section 4: the edge rule, every clause read first
    fires = edge_pass(box, '') if not stops else []
    kinds = {f[1] for f in fires}
    for f in fires:
        out(f'  EDGE CLAUSE FIRES: {f}')
    # PREREG-DR4-WB1.md, Section 4: every clause other than the growth of the f_c box is a STOP, its reason named
    stopped_by = dict(edge=sorted({f[1] for f in fires if f[1] in STOP_KINDS}), gof=[])
    for f in fires:
        if f[1] in STOP_KINDS:
            stops.append(f'edge rule ({f[0]}): {f[2]} (PREREG-DR4-WB1.md, Section 4: STOP)')
    grown = None
    if 'fc_high' in kinds or 'fc_low' in kinds:
        box = (0.0 if 'fc_low' in kinds else FC_LO0, 0.45 if 'fc_high' in kinds else FC_HI0)
        grown = box
        out(f'  the f_c box grows to {box} (no new table); the clause is read again on it once (PREREG-DR4-WB1.md, Section 4)')
        f2 = edge_pass(box, '(box grown)')
        if any(f[1] == 'fc_high' for f in f2):
            stops.append('more than 0.10 on the grown upper end 0.45 of the f_c box (PREREG-DR4-WB1.md, Section 4: STOP)')
            stopped_by['edge'].append('fc_grown_high')
    # the fit (PREREG-DR4-WB1.md, Section 4): best nodes and posteriors of the truths' nuisances
    BEST, POST, GOF = {}, {}, {}
    if not stops:
        pairs, lp = box_pairs(box, cfg)
        for (h, r) in units:
            halves, _ = unit_tables(cfg, h, r)
            for g in ('A', 'B'):
                Lw = [F.per_bin(Hc, halves[g][w], nread=len(cfg['amps'])) for w in ws]
                for a in cfg['truth_amps']:
                    ai = cfg['amps'].index(a)
                    _, nd = profile_fit(Lw, pairs, ai, (0,), (0,))
                    BEST[(h, r, g, a)] = nd[0]
                    POST[(h, r, g, a)] = close_posterior(Lw, cfg, ai, box, pairs, fpm_fix)
                    n0 = nd[0]
                    out(f'  H0 {h} r {r} half {g} law {a:g}: joint best node weight {ws[n0["w"]]:g}, '
                        f'f_c {cfg["fcgrid"][pairs[n0["p"]][0]]:g}, far-star {FF_VALUES[n0["ff"]]:g}, '
                        f'companion scale {cfg["kwgrid"][n0["kw"]]:g}, second width '
                        f'{cfg["wsgrid"][n0["ws"]]:g} km/s; ' + ', '.join(
                            f'Q{q + 1} factor {cfg["fpmgrid"][n0["node"][q][0]]:g} spread '
                            f'{SQ_VALUES[n0["node"][q][1]]:g}' for q in ALLQ))
                    zc, zm = POST[(h, r, g, a)]['zero_cells'], POST[(h, r, g, a)]['zero_combos']
                    out(f'    zero likelihood {"on the slice" if fpm_fix is not None else "in the full joint, not"} "as DR4" (PREREG-DR4-WB1.md, Section 6): ' + ', '.join(
                        f'Q{q + 1} {zc[q][0]} of {zc[q][1]} cells' for q in ALLQ)
                        + f'; (f_c, weight, FF, KW, WS) at posterior zero {zm[0]} of {zm[1]}')
        # close-bin goodness of fit on the final grids; PREREG-DR4-WB1.md, Section 9, step 5: only whether the rule is met is
        # printed, the p values stay in the result file for the final report after the read
        for (h, r) in units:
            ih = cfg['hs'].index(h)
            halves, _ = unit_tables(cfg, h, r)
            for a in (0.0, 1.0):
                ai = cfg['amps'].index(a)
                for d, dn, g, rd in DIRS:
                    Lr = [F.per_bin(Hc, halves[rd][w], nread=len(cfg['amps'])) for w in ws]
                    dreal, _ = deviance(Hc, Lr, pairs, ai, (0,), (0,))
                    nd = BEST[(h, r, g, a)]
                    tr = dict(a=ai, ic=pairs[nd['p']][0], iw=pairs[nd['p']][0], ff=nd['ff'],
                              kw=nd['kw'], ws=nd['ws'], node=nd['node'])
                    seed = (SEED['mark3'] + GOF_OFFSET + 1_000_000*ih + 3_000_000*F.R_CODE[r]
                            + 10_000*d + 1000*F.AMP_CODE[a])
                    cq0 = {q: np.array([int(counts[q, 0].sum()), 0, 0, 0]) for q in ALLQ}
                    H, lost, dp, okc = F.draw_truth(halves[g][ws[nd['w']]], tr, cq0, seed, args.ngof)
                    devs = []
                    for s0 in range(0, args.ngof, 100):
                        sub = {q: H[q][s0:s0 + 100] for q in ALLQ}
                        Ls = [F.per_bin(sub, halves[rd][w], nread=len(cfg['amps'])) for w in ws]
                        dv, _ = deviance(sub, Ls, pairs, ai, (0,), (0,))
                        devs.append(dv)
                    GOF[(h, r, a, d)] = float(np.mean(np.concatenate(devs) >= dreal[0]))
                    out(f'  close-bin goodness of fit H0 {h} r {r} hypothesis {a:g} {dn}: below '
                        f'{WIDE_P}: {"yes" if GOF[(h, r, a, d)] < WIDE_P else "no"} ({args.ngof} skies)')
                met = all(GOF[(h, r, a, d)] < WIDE_P for d in (0, 1))
                out(f'  close-bin goodness of fit H0 {h} r {r} hypothesis {a:g}: STOP rule (both '
                    f'directions below {WIDE_P}) {"MET" if met else "not met"}')
                if met:
                    stops.append(f'close-bin goodness of fit, H0 {h} r {r} hypothesis {a:g}')
                    stopped_by['gof'].append(f'H0 {h} r {r} hypothesis {a:g}')
    if not checks_ok():
        verdict = 'FAIL'
    elif stops:
        verdict = 'STOP'
    else:
        verdict = 'PASS'
    out(f'B1: {verdict}' + (f' ({stops})' if stops else '')
        + (f' (failed checks: {failed_checks()})' if verdict == 'FAIL' else ''))
    res = dict(kind='b1', units=rs, box=box, grown=grown, bestnode=BEST, posterior=POST, gof=GOF,
               stops=stops, stopped_by=stopped_by, verdict=verdict, ok=verdict == 'PASS',
               meta=meta or {}, cfg=cfg, inputs=inputs, list_sha256=meta.get('list_sha256'),
               b1_close_sha256=close_sha(counts))
    bad = a4_audit(res)
    check('b1-evidence-audit', not bad, 'no quantity in the b1 result from which a difference of the close '
          'bin\'s log-evidences between amplitudes can be formed' + (f'; found {bad[:4]}' if bad else ''))
    if bad:
        res['verdict'], res['ok'] = 'FAIL', False
    if res['verdict'] == 'PASS' and args.units == 'all':    # the gate after all six units, on the one box
        res['gates'] = [dict(kind='B1', list=meta.get('list'), list_sha=meta.get('list_sha256'), man_sha=meta.get('manifest_B1'),
                             lines=[f'b1 units {list(rs)}; box {box}; grids {list(cfg["fpmgrid"])} / '
                                    f'{list(cfg["wsgrid"])} / {list(cfg["weights"])}'])]
    return res


# ------------------------------------------------------------ mark 3
def mark3_setup(args, cfg=None):
    B1, b1sha = load_input(args.b1, ('b1',))
    if not B1['ok'] or B1['verdict'] != 'PASS':
        sys.exit('dr4_wb1_decide: mark3 refuses: b1 is not PASS')
    first = first_run_near('mark3') if args.repeat else None
    if cfg is None:
        cfg = cfg_args(args)
    if set(B1['units']) != set(cfg['rs']) or B1['cfg']['list'] != cfg['list'] or \
            tuple(B1['cfg']['hs']) != tuple(cfg['hs']) or \
            tuple(B1['cfg']['fpmgrid']) != tuple(cfg['fpmgrid']) or \
            tuple(B1['cfg']['wsgrid']) != tuple(cfg['wsgrid']) or \
            tuple(B1['cfg']['weights']) != tuple(cfg['weights']):
        sys.exit('dr4_wb1_decide: mark3 refuses: the b1 result is not of these units, list and grids')
    RUN['list_sha256'] = B1.get('list_sha256')
    gate_queue(cfg, cfg['rs'])
    base = SEED['mark3'] + (REPEAT_OFFSET if args.repeat else 0)
    units = [(h, r) for h in cfg['hs'] for r in cfg['rs']]
    th = tables_hash(cfg, units)
    check('mark3-tables-as-b1', th == B1['inputs']['tables'], 'the tables are those b1 read')
    ident = dict(list=cfg['list'] + cfg.get('set', ''), b1=b1sha, tables=th, base=base, hs=list(cfg['hs']), first=first,
                 nref=args.nref, nres=args.nres, nmockboot=args.nmockboot, nmockstop=args.nmockstop3,
                 program=PROGRAM_SHA, cls=RUN['cls'], switches=dict(SW))
    idhash = sha256_text(json.dumps(ident, sort_keys=True))
    work = os.path.join(DATA_DIR if RUN['cls'] != 'rehearsal' else RUN['tmp'],
                        f'{PREFIX[RUN["cls"]]}work_{idhash[:16]}')
    if is_real_name(work) and RUN['cls'] != 'real':
        sys.exit('dr4_wb1_decide: a real work directory in class ' + RUN['cls'])
    ctx = context(cfg, 'mark3', B1=B1, box=B1['box'])
    return cfg, ctx, B1, b1sha, base, ident, idhash, work


def side_read(Hc, tabs, prs, lps, n=None):
    """the counts Hc (the first n skies) read with the wider box of the side reading -> dict(T, Tq, T4)"""
    n = Hc[0].shape[0] if n is None else min(n, Hc[0].shape[0])
    T, Tq, T4 = [], [], []
    for s0 in range(0, n, 500):
        y = F.read_sky_set({q: Hc[q][s0:min(s0 + 500, n)].astype(float) for q in ALLQ}, tabs, prs, lps, tcw=False)
        T.append(y['T'])
        Tq.append(y['Tq'])
        T4.append(y['T4'])
    return dict(T=np.concatenate(T), Tq=np.concatenate(Tq), T4=np.concatenate(T4))


def mark3_ref(args, cfg, ctx, h, r, d, base):
    REF, CNT = ref_unit_dir(cfg, h, r, d, ctx, ctx['settings'], args.nref, base, wdev=True,
                            mockcount=args.nref)
    # PREREG-DR4-WB1.md, Section 7: the two central reference sets read once more with the wider box (the side reading's sets)
    halves, _ = unit_tables(cfg, h, r)
    tabs = [halves[DIRS[d][3]][w] for w in cfg['weights']]
    prs, lps = box_pairs(ctx['box'], cfg, DELTAS_SIDE)
    st = ctx['line']
    for a in (0.0, 1.0):
        REF[('side', st, a)] = side_read(CNT[(st, a)], tabs, prs, lps)
    return REF, CNT


def mark3_reach_unit(args, cfg, ctx, CNT, h, r, d, base):
    """in unit (h, r), direction d: the resamples of the first nmockboot mock skies of
    each case (sources: the nested units; truths N and the law at 1), read here; and
    the posterior STOP sets of the first nmockstop mock skies read here"""
    halves, _ = unit_tables(cfg, h, r)
    tabs = [halves[DIRS[d][3]][w] for w in cfg['weights']]
    out_r, sets = {}, {}
    st = ctx['line']
    for sh in cfg['hs']:
        ih = cfg['hs'].index(sh)
        for a in (0.0, 1.0):
            Hc = CNT[(sh, NESTED, d)][(st, a)]
            for k in range(min(args.nmockboot, Hc[0].shape[0])):
                rng = np.random.default_rng(np.random.SeedSequence([base, 7, ih, d, F.AMP_CODE[a], k]))
                c0 = counts_of_H(Hc, k)
                cl = [boot_counts(c0, rng) for _ in range(args.nres)]
                y = F.read_sky_set(Hstack(cl), tabs, ctx['pairs'], ctx['lp'], tcw=False)
                out_r[(sh, a, k)] = (y['T'], y['Tq'], y['T4'])
            nm = min(args.nmockstop3, Hc[0].shape[0])
            Hq = {q: Hc[q][:nm].astype(float) for q in ALLQ}
            for s0 in range(0, nm, 100):
                sub = {q: Hq[q][s0:s0 + 100] for q in ALLQ}
                s_a0, s_a1 = stop_sets_sky(sub, tabs, ctx['pairs'], ctx['lp'], ctx['box_idx'], ctx['axes'])
                for kk in range(len(s_a0)):
                    sets[(sh, a, s0 + kk)] = (s_a0[kk], s_a1[kk])
    # PREREG-DR4-WB1.md, Section 7: the mock real skies (the first N_MOCK central skies of each truth) read here once more
    # with the wider box of the side reading
    prs, lps = box_pairs(ctx['box'], cfg, DELTAS_SIDE)
    for sh in cfg['hs']:
        for a in cfg['truth_amps']:
            y = side_read(CNT[(sh, NESTED, d)][(st, a)], tabs, prs, lps, n=N_MOCK)
            out_r[('side', sh, a)] = (y['T'], y['Tq'], y['T4'])
    return out_r, sets


def part_missing(kind, data, cfg, ctx, args):
    """PREREG-DR4-WB1.md, Section 12: what a work part lacks against what its step must have written"""
    st = ctx['line']
    nt = len(ctx['truths'])
    miss = []
    if kind == 'ref':
        REF, CNT = data
        for a in cfg['truth_amps']:
            for it in range(nt):
                x = REF.get((st, a, it))
                if x is None or len(x['T']) != args.nref:
                    miss.append(('ref', a, it))
                elif a in (0.0, 1.0) and it == 0 and len(x.get('wdev', ())) != min(N_WDEV, args.nref):
                    miss.append(('wdev', a))
            c = CNT.get((st, a))
            if c is None or any(c[q].shape[0] != args.nref for q in ALLQ):
                miss.append(('counts', a))
        for a in (0.0, 1.0):
            x = REF.get(('side', st, a))
            if x is None or len(x['T']) != args.nref:
                miss.append(('side', a))
    else:
        BOOTR, SETS = data
        for sh in cfg['hs']:
            for a in (0.0, 1.0):
                for k in range(min(args.nmockboot, args.nref)):
                    y = BOOTR.get((sh, a, k))
                    if y is None or len(y[0]) != args.nres:
                        miss.append(('resamples', sh, a, k))
                for k in range(min(args.nmockstop3, args.nref)):
                    if (sh, a, k) not in SETS:
                        miss.append(('stop', sh, a, k))
            for a in cfg['truth_amps']:
                y = BOOTR.get(('side', sh, a))
                if y is None or len(y[0]) != min(N_MOCK, args.nref):
                    miss.append(('side', sh, a))
    return miss


def mark3_near(l1_near, near_of, up):
    """the near quantities of mark 3 (PREREG-DR4-WB1.md, Section 6); PREREG-DR4-WB1.md, Section 6: SUPPORT's near share is resolved with the
    same repeat whenever SUPPORT is, or may become (a near DETECTION can be vetoed), the
    letter in force"""
    near = (['L1'] if l1_near else []) + [k for k in ('LIMIT', 'DETECTION') if near_of[k]]
    if near_of['SUPPORT'] and (up == 'SUPPORT' or 'DETECTION' in near):
        near.append('SUPPORT')
    return near


def side_words_mock(cfg, REF, CNT, BOOTR, units, st):
    """PREREG-DR4-WB1.md, Section 7: the side reading's word of every mock real sky (truth sh, direction d, amplitude a): each
    read (unit, the sky's one direction) judged against the two central sets of that unit read with the
    wider box; in the sky's own unit against its own set with the sky left out; the word is the side
    reading's own conjunction over the reads (one word in every read, else UNDECIDED)"""
    res = {}
    for sh in cfg['hs']:
        for d in (0, 1):
            for a in cfg['truth_amps']:
                nmock = min(N_MOCK, CNT[(sh, NESTED, d)][(st, a)][0].shape[0])
                ws = []
                for (h, r) in units:
                    Ns = [REF[(h, r, d)][('side', st, 0.0)]['T']]
                    Cs = [REF[(h, r, d)][('side', st, 1.0)]['T']]
                    if (h, r) == (sh, NESTED) and a in (0.0, 1.0):
                        x = REF[(h, r, d)][('side', st, a)]
                        j = judge_arr(x['T'][:nmock], x['Tq'][:nmock], x['T4'][:nmock], Ns, Cs,
                                      self_in=('N', 0) if a == 0.0 else ('CT', 0))
                    else:
                        T, Tq, T4 = BOOTR[(h, r, d)][('side', sh, a)]
                        j = judge_arr(T[:nmock], Tq[:nmock], T4[:nmock], Ns, Cs)
                    ws.append(j['word'])
                W = np.array(ws, dtype=object)
                same = np.all(W == W[0], axis=0)
                res[(sh, d, a)] = np.where(same, W[0], 'UNDECIDED')
    return res


def mark3_combine(args, cfg, ctx, REF, CNT, BOOTR, SETS, base, B1, b1sha, ident):
    units = [(h, r) for h in cfg['hs'] for r in cfg['rs']]
    st = ctx['line']
    L1 = l1_lines(cfg, ctx, REF, units, st)
    boot = {}
    for sh in cfg['hs']:
        for d in (0, 1):
            for a in (0.0, 1.0):
                for k in range(min(args.nmockboot, CNT[(sh, NESTED, d)][(st, a)][0].shape[0])):
                    reads = []
                    for (h, r) in units:
                        T, Tq, T4 = BOOTR[(h, r, d)][(sh, a, k)]
                        # in the sky's own unit its resamples are judged
                        # against its own set with that sky left out
                        drop = (a, k) if (h, r) == (sh, NESTED) else None
                        N, C, _, _ = refsets(REF, cfg, ctx, st, h, r, d, drop=drop)
                        reads.append(judge_arr(T, Tq, T4, N, C))
                    boot[(sh, d, a, k)] = conj_arr(reads)
    stops = {}
    for sh in cfg['hs']:
        for d in (0, 1):
            for a in (0.0, 1.0):
                for k in range(min(args.nmockstop3, CNT[(sh, NESTED, d)][(st, a)][0].shape[0])):
                    stops[(sh, d, a, k)] = any(SETS[(h, r, d)][(sh, a, k)][0] & SETS[(h, r, d)][(sh, a, k)][1]
                                               for (h, r) in units)
    sidew = side_words_mock(cfg, REF, CNT, BOOTR, units, st)
    binds = side_binds_in_force()
    out(f'SIDE READING (PREREG-DR4-WB1.md, Sections 7 and 10): switches upward {SIDE_BINDS["upward"]}, limit {SIDE_BINDS["limit"]} '
        '(an unset switch would read as off); every reach is printed without and with the side reading binding')
    out('THE STOP AT THE READ ON A MOCK REAL SKY (PREREG-DR4-WB1.md, Sections 4 and 6): a mock sky is drawn from one '
        'half of the simulated populations and read only with the other, so it has ONE direction; read in the other '
        'direction it would be read with the half that drew it, which no reading of a mock sky may do. The real read '
        'stops only where the same axis end fires in both directions. What one direction can show: how often the stop '
        'fires there, an UPPER value of the real rule\'s share (a sky that fires in both directions fires in each). What '
        'it cannot show: whether the other direction would agree on the same sky, so the share of the real rule is not '
        'measured here. The share printed per truth, boost table and direction is that one-direction share.')
    out(f'REACH AT POWER MARK 3 (the first {args.nmockboot} mock real skies per case, {args.nres} '
        f'resamples each; the rule of the read (PREREG-DR4-WB1.md, Section 7): a sky counts if the sky itself returns the full '
        f'conjunction and, in the bootstrap form {boot_form()} in force, at least '
        f'{int(np.ceil(BOOT_SHARE[boot_form()]*args.nres))} of {args.nres} resamples return '
        + ('T of the sign of the letter in every read' if boot_form() == 'C' else 'the word and the threshold in every read')
        + ' (clauses outside, PREREG-DR4-WB1.md, Section 7); the inside form beside; the law at 0.8 without the bootstrap)')
    reach, rw = reach_block(cfg, ctx, REF, CNT, units, st, 'mark 3', boot=boot, stopsets=stops,
                            nboot_need=args.nmockboot, sidew=sidew, binds=binds)
    stop_ok = all(reach[(sh, d, a, 'STOP')] <= STOP_MOCK_SHARE for sh in cfg['hs'] for d in (0, 1)
                  for a in (0.0, 1.0))
    words_ = dict(L1=L1['ok'], **{k: v['ok'] for k, v in rw.items()})
    elig, up = a5_eligible(words_, stop_ok)
    near = mark3_near(L1['near'], {k: v['near'] for k, v in rw.items()}, up)
    if not checks_ok():
        verdict = 'FAIL'
    elif near and not args.repeat:
        verdict = 'NEAR'
    else:
        verdict = 'PASS' if elig else 'STOP'
    out(f'UPWARD LETTER IN FORCE (PREREG-DR4-WB1.md, Sections 6 and 7b): {up}' + ('' if up == 'DETECTION' else ' (DETECTION is not within reach)'))
    out(f'ELIGIBILITY (PREREG-DR4-WB1.md, Section 6): L1 {"RESOLVING" if L1["ok"] else "NOT RESOLVING"}; LIMIT '
        f'{"within reach" if rw["LIMIT"]["ok"] else "NOT within reach"}; {up} '
        f'{"within reach" if rw[up]["ok"] else "NOT within reach"}; posterior STOP share at most '
        f'{STOP_MOCK_SHARE}: {"yes" if stop_ok else "NO"} -> VERDICT {verdict}'
        + (f' (near the mark: {near}; repeat with --repeat, then resolve mark3)' if verdict == 'NEAR' else '')
        + (f' (failed checks: {failed_checks()})' if verdict == 'FAIL' else ''))
    res = dict(kind='mark3', cfg=cfg, base=base, REF=REF, CNT=CNT, L1=L1, reach=reach, rw=rw,
               words=words_, upward=up, stop_ok=stop_ok, verdict=verdict, near=near, side_binds=binds,
               repeat=bool(args.repeat), truths=ctx['truths'], box=ctx['box'], meta=B1['meta'],
               setting=st, switches=dict(SW), inputs=dict(ident, b1=b1sha),
               list_sha256=B1.get('list_sha256'), b1_close_sha256=B1.get('b1_close_sha256'))
    if verdict == 'PASS' and not args.repeat:
        res['gates'] = [dict(kind='mark3', list=B1['meta'].get('list'), list_sha=B1.get('list_sha256'), man_sha=B1['meta'].get('manifest_B1'),
                             lines=[f'mark3: words {words_}; upward {up}; identity '
                                    f'{sha256_text(json.dumps(ident, sort_keys=True))}'])]
    return res


def mark3_all(args, cfg=None):
    cfg, ctx, B1, b1sha, base, ident, idhash, work = mark3_setup(args, cfg)
    out(f'{TEST} DECISION PROGRAM, POWER MARK 3 (one process). Machine clock {stamp()}. N {args.nref}; seed '
        f'base {base}; truths {SW["truths"]}; class {RUN["cls"]}.')
    REF, CNT, BOOTR, SETS = {}, {}, {}, {}
    units = [(h, r) for h in cfg['hs'] for r in cfg['rs']]
    for (h, r) in units:
        for d in (0, 1):
            REF[(h, r, d)], CNT[(h, r, d)] = mark3_ref(args, cfg, ctx, h, r, d, base)
    for (h, r) in units:
        for d in (0, 1):
            BOOTR[(h, r, d)], SETS[(h, r, d)] = mark3_reach_unit(args, cfg, ctx, CNT, h, r, d, base)
    return mark3_combine(args, cfg, ctx, REF, CNT, BOOTR, SETS, base, B1, b1sha, ident)


def write_work(p, obj):
    """PREREG-DR4-WB1.md, Section 12: a work part to a temporary name, then an atomic rename; a leftover temporary
    file of a killed step is replaced"""
    tmp = p + '.partial'
    with open(tmp, 'wb') as fo:
        pickle.dump(cfg_stamp(obj), fo)
        fo.flush()
        os.fsync(fo.fileno())
    os.replace(tmp, p)


def load_work_part(work, name, idhash, kind, cfg, ctx, args):
    """a complete part of this run's identity, or the run stops (PREREG-DR4-WB1.md, Section 12)"""
    p = os.path.join(work, name)
    if not os.path.isfile(p):
        sys.exit(f'dr4_wb1_decide: {p} absent (a .partial file is an unfinished step); nothing written')
    with open(p, 'rb') as fi:
        x = pickle.load(fi)
    if x.get('identity') != idhash:
        sys.exit(f'dr4_wb1_decide: {p} belongs to another run; refused')
    cfg_refused(x, p)
    miss = part_missing(kind, x['data'], cfg, ctx, args)
    check(f'part-{name}', not miss, f'work part {name} complete' + (f'; missing {miss[:4]}' if miss else ''))
    if miss:
        sys.exit(f'dr4_wb1_decide: {p} is incomplete; nothing written')
    return x


def mark3_step(args):
    """the split over processes: ref <H> <r> <d>, reach <H> <r> <d>, combine; each
    work file carries the identity of the run and is loaded only by its own identity"""
    cfg, ctx, B1, b1sha, base, ident, idhash, work = mark3_setup(args)
    os.makedirs(work, exist_ok=True)
    step = args.sub[0]
    if step in ('ref', 'reach'):
        h, r, d = int(args.sub[1]), args.sub[2], int(args.sub[3])
        p = os.path.join(work, f'{step}_h{h}_r{r}_d{d}.pkl')
        if os.path.exists(p):
            sys.exit(f'dr4_wb1_decide: {p} exists; not overwritten')
        if step == 'ref':
            data = mark3_ref(args, cfg, ctx, h, r, d, base)
        else:
            CNT = {}
            for sh in cfg['hs']:
                CNT[(sh, NESTED, d)] = load_work_part(work, f'ref_h{sh}_r{NESTED}_d{d}.pkl', idhash, 'ref',
                                                      cfg, ctx, args)['data'][1]
            data = mark3_reach_unit(args, cfg, ctx, CNT, h, r, d, base)
        miss = part_missing(step, data, cfg, ctx, args)
        check(f'part-{step}-{h}-{r}-{d}-written', not miss, 'the part is complete before it is written')
        if not checks_ok():
            sys.exit(f'dr4_wb1_decide: failed checks in step {step}: {failed_checks()}; nothing written')
        write_work(p, dict(identity=idhash, ident=ident, data=data, checks=list(F.CHECKS)))
        out(f'work part {p} written')
        return None
    REF, CNT, BOOTR, SETS = {}, {}, {}, {}
    for h in cfg['hs']:
        for r in cfg['rs']:
            for d in (0, 1):
                x = load_work_part(work, f'ref_h{h}_r{r}_d{d}.pkl', idhash, 'ref', cfg, ctx, args)
                REF[(h, r, d)], CNT[(h, r, d)] = x['data']
                F.CHECKS.extend(x['checks'])
                y = load_work_part(work, f'reach_h{h}_r{r}_d{d}.pkl', idhash, 'reach', cfg, ctx, args)
                BOOTR[(h, r, d)], SETS[(h, r, d)] = y['data']
                F.CHECKS.extend(y['checks'])
    return mark3_combine(args, cfg, ctx, REF, CNT, BOOTR, SETS, base, B1, b1sha, ident)


# ------------------------------------------------------------ the read
def read_real(args, M3=None, m3sha=None, resolved=None, counts=None, pairlist=None, meta=None,
              rsha=None):
    if M3 is None:
        M3, m3sha = load_input(args.mark3, ('mark3',))
        if args.resolved:
            resolved, rsha = load_input(args.resolved, ('mark3_resolved',))
            if resolved['first_sha'] != m3sha:
                sys.exit('dr4_wb1_decide: the resolved result is not of this mark 3')
    if M3['base'] != SEED['mark3'] or M3['repeat']:
        sys.exit(f'dr4_wb1_decide: read uses the first ensemble of mark 3 (seed base {SEED["mark3"]})')
    verdict = resolved['verdict'] if resolved else M3['verdict']
    upward = resolved['upward'] if resolved else M3['upward']
    cfg = M3['cfg']
    SW.update(M3['switches'])
    RUN['list_sha256'] = M3.get('list_sha256')
    out(f'{TEST} DECISION PROGRAM, THE READ (once). Machine clock {stamp()}. Mark 3 verdict {verdict}; '
        f'upward letter in force: {upward}. Class {RUN["cls"]}.')
    if verdict != 'PASS':
        sys.exit('dr4_wb1_decide: read refuses: mark 3 is not PASS (nor a resolved PASS)')
    units = [(h, r) for h in cfg['hs'] for r in cfg['rs']]
    stops = []
    # the locks before the data are touched (PREREG-DR4-WB1.md, Sections 9, 10, 12): the mark-3 gate of this class, naming
    # the list, the pull B1 manifest and the very result this read uses
    gp = gate_path('mark3')
    lsha, man1 = M3.get('list_sha256'), (M3.get('meta') or {}).get('manifest_B1')
    if gp is not None:
        okg, why = gate_reads_ok(gp, 'mark3', lsha, man1)
        want = rsha if resolved else m3sha
        if okg and gate_result_sha(gp) != want:
            okg, why = False, f'names the result {gate_result_sha(gp)}, not {want}'
        check('read-gate-mark3', okg, f'{rel(gp)}: {why or "PASS, kind mark3, list, manifest and result"}')
        if not okg:
            sys.exit('dr4_wb1_decide: read refuses without its mark-3 gate')
    elif RUN['cls'] == 'trial':
        sys.exit('dr4_wb1_decide: a trial does not read data')
    gate_queue(cfg, cfg['rs'])
    RUN['tables_sha256'] = tables_hash(cfg, units)
    check('read-tables-as-mark3', RUN['tables_sha256'] == M3['inputs']['tables'],
          'the tables are those mark 3 read')
    if counts is None:
        if not args.pairs or not args.data or not args.data.endswith('.npz'):
            sys.exit('dr4_wb1_decide: the read needs --data <npz> and --pairs (hashes verified)')
        t4 = args.test4csv or (args.data[:-4] + '_test4.csv')
        if not WB2_ID and RUN['cls'] == 'real' and any(
                os.path.normcase(os.path.abspath(p_)) != os.path.normcase(WB2_DATA[k_])
                for k_, p_ in (('data', args.data), ('pairs', args.pairs), ('test4csv', t4))):
            sys.exit('dr4_wb2_decide: the real read takes the WB2 data side\'s names only: '
                     + ', '.join(rel(v) for v in WB2_DATA.values()))
        counts, pairlist, meta = load_data(args.data, args.pairs, test4_csv=t4, need_test4=True)
    # PREREG-DR4-WB1.md, Sections 9, 12: every gate hash the data side recorded (mark 2, B1, mark 3) against the gate files
    if gp is not None:
        for kind in ('mark2', 'B1', 'mark3'):
            gk = gate_path(kind)
            gsha = sha256_file(gk) if gk and os.path.isfile(gk) else None
            check(f'read-gate-{kind}-as-data', bool(gsha) and meta.get(f'gate_{kind}_sha256') == gsha,
                  f'the data side recorded the {kind} gate {meta.get(f"gate_{kind}_sha256")}; the gate read {gsha}')
        # PREREG-DR4-WB1.md, Sections 9 and 10: the gate of the error rates on the real tables (the pull script requires it
        # before pull B2 by its gate_ok: kind rates, the list's SHA-256 and the manifest of pull A, last line PASS)
        gr = gate_path('rates')
        okr, whyr = gate_reads_ok(gr, 'rates', lsha, meta.get('manifest_A'))
        check('read-gate-rates', okr, f'{rel(gr)}: {whyr or "PASS, kind rates, the list and the manifest of pull A"}')
    check('read-list-as-mark3', bool(lsha) and meta.get('list_sha256') == lsha,
          f'the data side names the candidate list of mark 3 ({meta.get("list_sha256")})')
    check('read-manifest-as-b1', bool(man1) and meta.get('manifest_B1') == man1,
          'the data side names the pull B1 manifest of b1')
    if RUN['cls'] == 'real':
        check('read-data-letter', meta.get('list') == cfg['list'] == REAL_LIST, 'data and tables of the set q (PREREG-DR4-WB1.md, Sections 2 and 4)')
    # PREREG-DR4-WB1.md, Section 9: every check that can fail without reading the sky is a lock before the attempt file
    counts_match(counts, tables_counts(cfg, units), (0, 1, 2, 3), 'read')
    cs = close_sha(counts)
    check('read-close-as-b1', bool(M3.get('b1_close_sha256')) and cs == M3.get('b1_close_sha256'),
          'the close bin of the read is the one b1 fitted (SHA-256 of its counts)')
    F.prolog(dict(cfg, settings=('as DR4',)))          # the tables' own preliminary checks
    if not checks_ok():
        sys.exit(f'dr4_wb1_decide: the read\'s locks do not open ({failed_checks()}); nothing is computed, '
                 'no attempt is used (PREREG-DR4-WB1.md, Section 9)')
    begin_attempt()
    box = M3['box']
    ctx = dict(truths=M3['truths'], setting_truths={M3['setting']: 'all'}, box=box,
               box_idx=box_nodes(box, cfg), line=M3['setting'], axes=axes_of(cfg, box))
    ctx['pairs'], ctx['lp'] = box_pairs(box, cfg)
    REF = M3['REF']
    st = M3['setting']

    def read_once(cn, with_stop=False):
        Hq = H_of(cn)
        reads, sets = {}, {}
        for (h, r) in units:
            halves, _ = unit_tables(cfg, h, r)
            for d in (0, 1):
                tabs = [halves[DIRS[d][3]][w] for w in cfg['weights']]
                x = F.read_sky_set(Hq, tabs, ctx['pairs'], ctx['lp'], tcw=False)
                reads[(h, r, d)] = judge_sky(REF, cfg, ctx, st, h, r, d, x['T'][0], x['Tq'][0], x['T4'][0])
                if with_stop:
                    s0, s1 = stop_sets_sky(Hq, tabs, ctx['pairs'], ctx['lp'], ctx['box_idx'], ctx['axes'])
                    sets[(h, r, d)] = (s0[0], s1[0])
        return reads, sets
    reads, sets = read_once(counts, with_stop=True)
    out('THE REAL SKY, per unit and direction:')
    for (h, r, d), v in reads.items():
        out(f'  H0 {h} r {r} {DIRS[d][1]}: T {v["T"]:+.3f}; T_q ' + '/'.join(f'{x:+.2f}' for x in v['Tq'])
            + f'; T_4 {v["T4"]:+.2f}; p_N {v["pN"]:.4f}, p_L {v["pL"]:.4f}, q_L {v["qL"]:.4f}, q_N '
            f'{v["qN"]:.4f} -> {v["word"]}')
    tw = test_word([v['word'] for v in reads.values()])
    tw_before_wide = tw
    out(f'  WORD OF THE TEST: {tw}')
    bad = []
    Hq = H_of(counts)
    if tw in ('LIKE NEWTON', 'LIKE THE LAW'):
        a = 0.0 if tw == 'LIKE NEWTON' else 1.0
        pmap = {}
        for (h, r) in units:
            halves, _ = unit_tables(cfg, h, r)
            ps = []
            for d in (0, 1):
                Lw = [F.per_bin(Hq, halves[DIRS[d][3]][w]) for w in cfg['weights']]
                dv, _ = deviance(Hq, Lw, ctx['pairs'], cfg['amps'].index(a), (0, 1, 2, 3), (1, 2, 3))
                ref = REF[(h, r, d)][(st, a, 0)]['wdev']
                p = float(np.mean(ref >= dv[0]))
                ps.append(p)
                out(f'  wide-bin fit H0 {h} r {r} {DIRS[d][1]} ({tw}): p {p:.4f} ({len(ref)} skies)')
            pmap[(h, r)] = ps
        bad = wide_rule(pmap)
        if bad:
            tw = 'LIKE NEITHER'
            out(f'  the wide-bin rule turns the word into LIKE NEITHER (units {bad})')
            for v in reads.values():
                v['word'] = 'LIKE NEITHER'
    for (h, r) in units:
        common = sets[(h, r, 0)][0] & sets[(h, r, 0)][1] & sets[(h, r, 1)][0] & sets[(h, r, 1)][1]
        if common:
            stops.append(f'posterior STOP H0 {h} r {r}: {sorted(map(str, common))}')
    if not checks_ok():
        stops.append(f'failed checks: {failed_checks()}')
    form = clauses_form()
    other = 'half' if form == 'sky' else 'sky'
    cand = candidate_form(list(reads.values()), upward, form)
    sig = candidate_form(list(reads.values()), 'DETECTION', form)
    cand_o = candidate_form(list(reads.values()), upward, other)
    sig_o = candidate_form(list(reads.values()), 'DETECTION', other)
    out(f'CANDIDATE LETTER: {cand}; with DETECTION and LIMIT alone: {sig}; STOP: {stops if stops else "none"} '
        f'(sign clauses: form {form}, CLAUSES_FORM {CLAUSES_FORM}; in the form {other}: {cand_o} / {sig_o})')
    # the bootstrap (PREREG-DR4-WB1.md, Section 7): every resample records the conjunctions of all three letters
    hold = {}
    if (cand or sig or cand_o or sig_o) and not stops:
        rng = np.random.default_rng(SEED['boot'])
        nb = args.nboot
        cnt = {k: 0 for k in ('DETECTION', 'SUPPORT', 'LIMIT', 'DETECTION_T', 'SUPPORT_T', 'LIMIT_T', 'up_q', 'dn_q',
                              'sgn_up', 'sgn_dn')}
        t1 = time.time()
        for b0 in range(0, nb, 100):
            cl = [boot_counts(counts, rng) for _ in range(min(100, nb - b0))]
            Hb = Hstack(cl)
            rds = []
            for (h, r) in units:
                halves, _ = unit_tables(cfg, h, r)
                for d in (0, 1):
                    tabs = [halves[DIRS[d][3]][w] for w in cfg['weights']]
                    y = F.read_sky_set(Hb, tabs, ctx['pairs'], ctx['lp'], tcw=False)
                    N, C, _, _ = refsets(REF, cfg, ctx, st, h, r, d)
                    rds.append(judge_arr(y['T'], y['Tq'], y['T4'], N, C))
            cj = conj_arr(rds)
            for k in cnt:
                cnt[k] += int(np.sum(cj[k]))
        bf = boot_form()
        need = int(np.ceil(BOOT_SHARE[bf]*nb))          # the resamples needed in the form in force
        key = (lambda L: L + '_T') if SW['clauses'] == 'outside' else (lambda L: L)
        hold = dict(n=nb, need=need, counts=cnt, clauses=SW['clauses'], form=form, boot_form=bf,
                    ok={L: boot_form_holds(L, cnt, nb, bf, form) for L in ('DETECTION', 'SUPPORT', 'LIMIT')},
                    ok_other={L: boot_form_holds(L, cnt, nb, bf, other) for L in ('DETECTION', 'SUPPORT', 'LIMIT')},
                    ok_forms={f_: {L: boot_form_holds(L, cnt, nb, f_, form) for L in ('DETECTION', 'SUPPORT', 'LIMIT')}
                              for f_ in ('A', 'B', 'C')})
        out(f'BOOTSTRAP: {nb} stratified resamples (seed {SEED["boot"]}; {time.time() - t1:.0f} s); per '
            f'letter, word and threshold in every read (the clauses on the sky itself, PREREG-DR4-WB1.md, Section 7): '
            + ', '.join(f'{L} {cnt[L + "_T"]}' for L in ('DETECTION', 'SUPPORT', 'LIMIT'))
            + f'; with the clauses inside: ' + ', '.join(f'{L} {cnt[L]}' for L in ('DETECTION', 'SUPPORT', 'LIMIT'))
            + f'; needed {need} of {nb} in the form {bf} in force ({"T of the sign of the letter in every read" if bf == "C" else "word and threshold in every read"}); the sign clauses in the resamples: upward {cnt["up_q"]}, downward {cnt["dn_q"]} '
            f'of {nb} (the form half needs {int(np.ceil(0.5*nb))}); T of the upward sign in every read {cnt["sgn_up"]}, '
            f'of the downward sign {cnt["sgn_dn"]}')
        out(f'BOOTSTRAP FORM (PREREG-DR4-WB1.md, Section 7): BOOT_FORM {BOOT_FORM} -> judged by {bf}'
            + (' (unset: a trial or a rehearsal judges by A)' if BOOT_FORM is None else '') + '; the letters held '
            'under each form: ' + '; '.join(f'{f_}: ' + ', '.join(L for L, v in hold['ok_forms'][f_].items() if v)
                                            for f_ in ('A', 'B', 'C')))
    letter = cand if (cand and not stops and hold.get('ok', {}).get(cand)) else None
    signed = sig if (sig and not stops and hold.get('ok', {}).get(sig)) else None
    letter_o = cand_o if (cand_o and not stops and hold.get('ok_other', {}).get(cand_o)) else None
    out(f'SIGN CLAUSES (PREREG-DR4-WB1.md, Section 7): form {form} in force: letter {letter}; in the form {other}: '
        f'{letter_o}')
    # side readings (PREREG-DR4-WB1.md, Section 7)
    side = {}
    prs_side, lp_side = box_pairs(box, cfg, DELTAS_SIDE)
    sw = []
    for (h, r) in units:
        halves, _ = unit_tables(cfg, h, r)
        for d in (0, 1):
            tabs = [halves[DIRS[d][3]][w] for w in cfg['weights']]
            x = F.read_sky_set(Hq, tabs, prs_side, lp_side, tcw=False)
            Ns, Cs = [], []
            for a in (0.0, 1.0):
                Tc = side_read(M3['CNT'][(h, r, d)][(st, a)], tabs, prs_side, lp_side)['T']
                check(f'read-side-sets-{h}-{r}-{d}-{a:g}', np.array_equal(Tc, M3['REF'][(h, r, d)][('side', st, a)]['T']),
                      'the side reading\'s central set re-read here is the one mark 3 judged its reach with')
                (Ns if a == 0.0 else Cs).append(Tc)
            j = judge(x['T'][0], x['Tq'][0], x['T4'][0], Ns, Cs)
            sw.append(j['word'])
            side[('m020', h, r, d)] = j
            for x0 in OLD_PINS:
                i0 = list(cfg['fcgrid']).index(x0)
                side[('old', x0, h, r, d)] = float(F.read_sky_set(Hq, tabs, [(i0, i0)], np.zeros(1),
                                                                  tcw=False)['T'][0])
    sw_word = test_word(sw)
    # PREREG-DR4-WB1.md, Section 7: where the switch of a direction is on, its letter stands only if the side reading's word
    # (its own conjunction, on the sky itself) is the letter's word; both outcomes are printed
    binds = side_binds_in_force()
    letter_unbound, signed_unbound = letter, signed
    letter_b = side_holds(letter, sw_word, dict(upward=True, limit=True))
    signed_b = side_holds(signed, sw_word, dict(upward=True, limit=True))
    letter, signed = side_holds(letter, sw_word, binds), side_holds(signed, sw_word, binds)
    out(f'SIDE READING (PREREG-DR4-WB1.md, Sections 7 and 10): word {sw_word}; switches upward {SIDE_BINDS["upward"]}, limit '
        f'{SIDE_BINDS["limit"]}. Letter without the side reading {letter_unbound}, with it '
        f'binding {letter_b}, as the switches are set {letter}; with DETECTION and LIMIT alone: '
        f'{signed_unbound} / {signed_b} / {signed}')
    oe = None
    if tw == 'LIKE NEITHER':
        oe = {}
        for (h, r) in units:
            halves, _ = unit_tables(cfg, h, r)
            for d in (0, 1):
                tabs = [halves[DIRS[d][3]][w] for w in cfg['weights']]
                Lw = [F.per_bin(Hq, t_) for t_ in tabs]
                for a in (0.0, 1.0):
                    ai = cfg['amps'].index(a)
                    _, nds = profile_fit(Lw, ctx['pairs'], ai, (0, 1, 2, 3), (0, 1, 2, 3))
                    nd = nds[0]
                    ic, iw = ctx['pairs'][nd['p']]
                    tab = tabs[nd['w']]
                    oev = np.zeros((4, 4, 20))
                    for q in ALLQ:
                        fp, sq = nd['node'][q]
                        for b in range(4):
                            row = int(np.ravel_multi_index((ai, ic if b == 0 else iw, nd['ff'], fp,
                                                            nd['kw'], sq, nd['ws']), tab['dims']['sh']))
                            pc = np.exp(tab['T'][q][0][row].reshape(4, 20, 6)[b]).sum(axis=1)
                            obs = counts[q, b].sum(axis=1)
                            oev[q, b] = obs - obs.sum()*pc/pc.sum()
                    oe[(h, r, d, a)] = oev
    # PREREG-DR4-WB1.md, Section 12: every resume is reported with the result
    # (PREREG-DR4-WB1.md, Section 12: the resumes and the failure lines are read from the attempt file)
    att = RUN.get('attempt_path')
    res_l, fail_l, part_l, glued_l = attempt_history(att) if att and os.path.isfile(att) else ([], [], None, [])
    n_res = len(res_l)
    out(f'resumes of this read: {n_res}; failure lines in the attempt file: {len(fail_l)}'
        + (f'; a partial last line, not counted: {part_l!r}' if part_l else '')
        + (f'; lines glued onto a cut line (counted under their own head): {glued_l}' if glued_l else ''))
    for l in res_l + fail_l:
        out(f'  attempt file: {l}')
    # PREREG-DR4-WB1.md, Section 9: after the attempt file a posterior STOP is a result (status OK, the word STOP, cell 0)
    res = dict(kind='read', word_before_wide=tw_before_wide, clauses_form=clauses_form(), boot_form=boot_form(), resumes=n_res, resume_lines=res_l, failure_lines=fail_l, reads=reads, word=tw, candidate=cand, signed_candidate=sig, stops=stops,
               outcome='STOP' if stops else (letter or 'no letter'),
               wide_bad=bad, obs_minus_exp=oe, boot=hold, letter=letter, signed=signed, side=side,
               letter_unbound=letter_unbound, signed_unbound=signed_unbound, side_binds=binds,
               letter_side_binding=letter_b, signed_side_binding=signed_b,
               side_word=sw_word, upward=upward, meta=meta, provisional=True,
               list_sha256=meta.get('list_sha256'), pairs_csv_sha256=meta.get('pairs_csv_sha256'),
               test4_csv_sha256=meta.get('test4_csv_sha256'),
               inputs=dict(program=PROGRAM_SHA, mark3=m3sha, resolved=rsha, data=meta.get('data_sha256'),
                           pairs_csv=meta.get('pairs_csv_sha256'), test4_csv=meta.get('test4_csv_sha256'),
                           manifest_B1=meta.get('manifest_B1')))
    for (h, r) in units:
        for d in (0, 1):
            out(f'  side reading m 0.20 (two central sets only, re-read under the wider box; p values '
                f'over one truth a side) H0 {h} r {r} {DIRS[d][1]}: {side[("m020", h, r, d)]["word"]}; old '
                'rule T at f_c = f_w pinned 0.10/0.20/0.35: ' + '/'.join(
                    f'{side[("old", x0, h, r, d)]:+.3f}' for x0 in OLD_PINS))
    if sw_word != tw:
        out(f'  NOTE FOR THE FIRST PARAGRAPH OF THE REPORT: the side reading at m = 0.20 gives {sw_word}, '
            f'the test {tw}')
    if oe is not None:
        for d in (0, 1):
            for a in (0.0, 1.0):
                out(f'  LIKE NEITHER, observed minus expected per velocity cell, H0 {units[0][0]} r '
                    f'{units[0][1]} {DIRS[d][1]}, hypothesis {a:g}:')
                for q in ALLQ:
                    for b in range(4):
                        out(f'    Q{q + 1} bin {b}: ' + ' '.join(f'{x:+.1f}' for x in oe[(units[0][0], units[0][1], d, a)][q, b]))
    out(f'T OF EVERY STRATUM beside the letter ({"/".join(f"Q{q + 1}" for q in CLEAN)}, then T_4 on all four; per unit and direction): ' + '; '.join(
        f'H0 {h} r {r} {DIRS[d][1]} ' + '/'.join(f'{x:+.2f}' for x in v['Tq']) + f', {v["T4"]:+.2f}'
        for (h, r, d), v in reads.items()))
    out(f'PROVISIONAL OUTCOME (before Test 4 and the cells): letter {letter}; with DETECTION and LIMIT '
        f'alone: {signed}')
    return res


def quick_reads(M3, counts):
    cfg = M3['cfg']
    box = M3['box']
    ctx = dict(truths=M3['truths'], setting_truths={M3['setting']: 'all'}, box=box,
               box_idx=box_nodes(box, cfg), line=M3['setting'])
    ctx['pairs'], ctx['lp'] = box_pairs(box, cfg)
    Hq = H_of(counts)
    reads = []
    for h in cfg['hs']:
        for r in cfg['rs']:
            halves, _ = unit_tables(cfg, h, r)
            for d in (0, 1):
                tabs = [halves[DIRS[d][3]][w] for w in cfg['weights']]
                x = F.read_sky_set(Hq, tabs, ctx['pairs'], ctx['lp'], tcw=False)
                reads.append(judge_sky(M3['REF'], cfg, ctx, M3['setting'], h, r, d, x['T'][0],
                                       x['Tq'][0], x['T4'][0]))
    return reads


def margin(reads, letter):
    if letter == 'LIMIT':
        if not all(r['word'] == 'LIKE NEWTON' for r in reads):
            return -1e9
        return min(min(r['qN'], r['pN'] - P_HI, (-r['T'] - T_LIM)/20, -np.max(r['Tq'])/5,
                       -r['T4']/10 if T4_CLAUSE else np.inf) for r in reads)
    thr = T_DET if letter == 'DETECTION' else T_SUP
    if not all(r['word'] == 'LIKE THE LAW' for r in reads):
        return -1e9
    return min(min(r['qL'], r['pL'] - P_HI, (r['T'] - thr)/20, np.min(r['Tq'])/5, r['T4']/10 if T4_CLAUSE else np.inf)
               for r in reads)


def parse_test4(text, t4csv_sha, list_name):
    """the Test 4 outcome file (PREREG-DR4-WB1.md, Sections 7 and 11): its hash lines
    must pass: one 'test4_csv_sha256:' line equal to the read's record (recomputed by the
    read from the _test4.csv), one 'list:' line equal to the read's table-set letter, and
    exactly one 'outcome:' line, which may be one of the three words or 'NONE (...)'.
    -> (outcome as written, None) or (None, why)"""
    lines = text.split('\n')
    ps = [l[len('test4_csv_sha256:'):].strip() for l in lines if l.startswith('test4_csv_sha256:')]
    if len(ps) != 1 or not t4csv_sha or ps[0] != t4csv_sha:
        return None, (f'test4_csv_sha256 {ps} is not the read\'s record of the Test 4 per-pair file '
                      f'({t4csv_sha})')
    ls = [l[len('list:'):].strip() for l in lines if l.startswith('list:')]
    if len(ls) != 1 or list_name is None or ls[0] != list_name:
        return None, f'list {ls} is not the read\'s table set ({list_name})'
    oc = [l for l in lines if l.startswith('outcome:')]
    if len(oc) != 1:
        return None, f'{len(oc)} outcome lines (exactly one needed)'
    w = oc[0][len('outcome:'):].strip()
    if w not in ('supporting', 'silent', 'contradicting') and not re.match(r'^(NONE|FAILED) \(.*\)$', w):
        return None, f'outcome {w!r} is neither one of the three words nor NONE (...) nor FAILED (...)'
    return w, None


def cells(args, R=None, rsha=None, test4_text=None, test4_sha=None):
    """PREREG-DR4-WB1.md, Section 7: DETECTION +6, SUPPORT +3, LIMIT -3, anything else 0, whatever Test
    4 says. For an upward candidate the Test 4 read must have been attempted: its outcome
    file must exist and pass the hash checks; its outcome line (a word or NONE) is
    recorded beside with the file's SHA-256 and changes no amount. For LIMIT and for no
    letter no Test 4 file is needed"""
    if R is None:
        R, rsha = load_input(args.read, ('read',))
    RUN['list_sha256'] = R.get('list_sha256')
    letter = R['letter']
    upward = (R.get('candidate') in ('DETECTION', 'SUPPORT') or R.get('signed_candidate') == 'DETECTION') \
        and R.get('outcome') != 'STOP'
    test4, t4sha, t4_resumes = None, None, None
    if upward:
        path = args.test4 if args is not None else None
        if test4_text is None:
            if path is None and RUN['cls'] == 'real':
                path = os.path.join(DATA_DIR, f'dr4_{TAG2}_test4_read_{REAL_LIST}.txt')
            if not path or not os.path.isfile(path):
                sys.exit('dr4_wb1_decide: Test 4 has to be run first (its outcome file '
                         f'{path} does not exist); no cells written')
            test4_text = io.open(path, encoding='utf-8').read()
            test4_sha = sha256_file(path)
        test4, why = parse_test4(test4_text, R.get('test4_csv_sha256'), R.get('list'))
        if why:
            sys.exit(f'dr4_wb1_decide: cells refuses the Test 4 file: {why}; no cells written')
        t4sha = test4_sha
        rl = [l for l in test4_text.split('\n') if l.startswith('resumes:')]
        t4_resumes = rl[0] if len(rl) == 1 else 'resumes: not recorded'
        out(f'Test 4 read: {t4_resumes}')
    # PREREG-DR4-WB1.md, Section 7: the cell follows the side reading where its switch is on (recomputed here from the letter
    # without it and the side word, and checked against the read's own)
    binds = side_binds_in_force()
    if R.get('side_binds') != binds:
        sys.exit(f'dr4_wb1_decide: cells refuses: the read applied the switches {R.get("side_binds")}, this '
                 f'program {binds}')
    if R.get('clauses_form') != clauses_form():
        sys.exit(f'dr4_wb1_decide: cells refuses: the read applied the form {R.get("clauses_form")!r} of the sign '
                 f'clauses, this program {clauses_form()!r} (PREREG-DR4-WB1.md, Section 7)')
    if R.get('boot_form') != boot_form():
        sys.exit(f'dr4_wb1_decide: cells refuses: the read applied the bootstrap form {R.get("boot_form")!r}, this '
                 f'program {boot_form()!r} (PREREG-DR4-WB1.md, Section 7)')
    c = cell_of(R.get('letter_unbound'), R.get('side_word'), binds)
    su = R.get('signed_unbound')
    sc = cell_of(su, R.get('side_word'), binds) if su in ('DETECTION', 'LIMIT') else 0
    check('cells-side-reading', c == cell_of(letter) and sc == (cell_of(R['signed']) if R['signed'] in
                                                               ('DETECTION', 'LIMIT') else 0),
          f'the cells from the letter without the side reading ({R.get("letter_unbound")}), the side word '
          f'({R.get("side_word")}) and the switches {binds} are the read\'s ({letter}, {R["signed"]})')
    out(f'SIDE READING (PREREG-DR4-WB1.md, Sections 7 and 10): word {R.get("side_word")}; switches upward {SIDE_BINDS["upward"]}, limit '
        f'{SIDE_BINDS["limit"]}; letter without it {R.get("letter_unbound")}, with it binding '
        f'{R.get("letter_side_binding")}; cell with the switches as set {c:+d}')
    out(f'CELLS (PREREG-DR4-WB1.md, Section 7): {"STOP (the read stopped; PREREG-DR4-WB1.md, Section 9), " if R.get("outcome") == "STOP" else ""}'
        f'letter {letter}, cell {c:+d}; with DETECTION and LIMIT alone: {R["signed"]}, '
        f'cell {sc:+d}; Test 4 (reported beside, moves no cell): '
        + (f'{test4} (outcome file SHA-256 {t4sha})' if upward else 'not needed (no upward candidate)'))
    out(f'the read: resumes {R.get("resumes", 0)}; failure lines before it completed '
        f'{len(R.get("failure_lines") or [])}')
    return dict(R, kind='final', test4_beside=test4, test4_outcome_sha256=t4sha, cell=c, signed_cell=sc,
                test4_resumes=t4_resumes if upward else None,
                provisional=False, inputs=dict(R['inputs'], read=rsha, test4_outcome=t4sha))


# ------------------------------------------------------------ the other readings, after the letter
OTHERS_OFFSET = 70_000_000          # the seed base of the reference skies of the other readings: SEED['mark3'] + this


def others(args):
    """PREREG-DR4-WB1.md, Section 7: the four readings with rho 0 and rho 1 (the two boost tables), read after the letter
    and firing nothing. It refuses to run unless the read's complete result exists (status OK), and never writes to it.
    Per reading and direction: the close-pair posterior of these tables on the read's close bin and box (as b1 does
    it), the reference skies of power mark 3's truths drawn from it (its sizes), the real sky read, T and the word; a
    flag line where a word differs from the word of the test or T has the sign opposite to the deciding readings'.
    No cell moves by them (cells does not read this result)."""
    if not args.read or not os.path.isfile(args.read):
        sys.exit('dr4_wb1_decide: others refuses: the result file of the read does not exist (it runs only after the '
                 'read); nothing written')
    R, rsha = load_input(args.read, ('read',))
    M3, m3sha = load_input(args.mark3, ('mark3',))
    if R['inputs'].get('mark3') != m3sha:
        sys.exit(f'dr4_wb1_decide: others refuses: the read used the mark 3 result {R["inputs"].get("mark3")}, '
                 f'not this one ({m3sha})')
    if not args.data or not os.path.isfile(args.data) or sha256_file(args.data) != R['inputs'].get('data'):
        sys.exit('dr4_wb1_decide: others refuses: the data file is not the one the read read')
    cfg = M3['cfg']
    SW.update(M3['switches'])
    counts, _, meta = load_data(args.data, args.pairs)
    box = M3['box']
    units = [(h, r) for h in cfg['hs'] for r in OTHER_RS]
    gate_queue(cfg, OTHER_RS)
    out(f'{TEST} DECISION PROGRAM, THE OTHER READINGS (after the letter; they fire nothing). Machine clock {stamp()}. Read '
        f'result {rel(args.read)} (SHA-256 {rsha}): outcome {R.get("outcome")}, word {R.get("word")}. Readings: '
        + ', '.join(f'H0 {h} rho {r}' for h, r in units) + f'; box {box}; reference skies {args.nref} per truth.')
    ctx = context(cfg, 'mark3', B1=dict(posterior={}, bestnode={}), box=box)
    pairs, lp = ctx['pairs'], ctx['lp']
    ws = list(cfg['weights'])
    Hc = H_of(counts, bins=(0,))
    base = SEED['mark3'] + OTHERS_OFFSET
    dec_T = [v['T'] for v in R['reads'].values()]
    sgn = 1 if R.get('letter') in ('DETECTION', 'SUPPORT') else (-1 if R.get('letter') == 'LIMIT'
                                                                  else int(np.sign(np.median(dec_T))))
    rows, flags = [], []
    # the word of these readings has no wide-bin comparison (its reference is not drawn here): it is compared with
    # the test's word BEFORE the wide-bin rule of the read
    w_cmp = R.get('word_before_wide', R.get('word'))
    out(f'The words below are read without the wide-bin comparison and compared with the word of the test before the '
        f'wide-bin rule ({w_cmp}).')
    if R.get('wide_bad'):
        out(f'The word of the read was turned into {R.get("word")} by the wide-bin rule (units {R.get("wide_bad")}); that turn '
            'is not compared here and flags nothing.')
    for (h, r) in units:
        halves, _ = unit_tables(cfg, h, r)
        Lw = {g: [F.per_bin(Hc, halves[g][w], nread=len(cfg['amps'])) for w in ws] for g in ('A', 'B')}
        for g in ('A', 'B'):
            for a in cfg['truth_amps']:
                ai = cfg['amps'].index(a)
                ctx['b1']['posterior'][(h, r, g, a)] = close_posterior(Lw[g], cfg, ai, box, pairs,
                                                                     asdr4_fpm_nodes(cfg, ctx['nodes']))
                ctx['b1']['bestnode'][(h, r, g, a)] = profile_fit(Lw[g], pairs, ai, (0,), (0,))[1][0]
        for d in (0, 1):
            REFu, _ = ref_unit_dir(cfg, h, r, d, ctx, ctx['settings'], args.nref, base, mockcount=0)
            tabs = [halves[DIRS[d][3]][w] for w in ws]
            x = F.read_sky_set(H_of(counts), tabs, pairs, lp, tcw=False)
            j = judge_sky({(h, r, d): REFu}, cfg, ctx, ctx['line'], h, r, d, x['T'][0], x['Tq'][0], x['T4'][0])
            flag = (j['word'] != w_cmp) or (sgn != 0 and np.sign(j['T']) == -sgn)
            rows.append(dict(h=h, r=r, d=d, T=j['T'], word=j['word'], pN=j['pN'], pL=j['pL'], flag=flag))
            out(f'  H0 {h} rho {r} {DIRS[d][1]}: T {j["T"]:+.3f}; p_N {j["pN"]:.4f}, p_L {j["pL"]:.4f} -> {j["word"]}'
                + ('  [FLAG]' if flag else ''))
            if flag:
                flags.append(f'H0 {h} rho {r} {DIRS[d][1]}')
    out(('FLAG (printed beside the letter; no cell moves): a word other than the word of the test before the wide-bin '
         f'rule ({w_cmp}) or T of the opposite sign in ' + ', '.join(flags)) if flags else
        'No flag: every other reading gives the word of the test and T of the sign of the deciding readings.')
    return dict(kind='others', rows=rows, flags=flags, read_sha256=rsha, mark3_sha256=m3sha,
                list_sha256=R.get('list_sha256'), inputs=dict(program=PROGRAM_SHA, read=rsha, mark3=m3sha,
                                                              data=R['inputs'].get('data')))


# ------------------------------------------------------------ rates (PREREG-DR4-WB1.md, Section 10)
RATES_TRUTHS = (('N', 0.0), ('CT1', 1.0), ('CT08', 0.8))
# the stress truths outside the registered box (trial class; no pass line): the wide-bin
# companion fraction 0.20 above (Newton) or below (the law) the close-bin one
# and two stress truths whose mock real sky is drawn under the noise setting "pessimistic" of the
# forecast (the reference skies stay "as DR4"): what the noise assumption of the references costs
RATES_STRESS = (('N+20', 0.0, 0.20, 'as DR4'), ('CT1-20', 1.0, -0.20, 'as DR4'), ('CT08-20', 0.8, -0.20, 'as DR4'),
                ('N-pess', 0.0, 0.0, 'pessimistic'), ('CT1-pess', 1.0, 0.0, 'pessimistic'))
# the three truths with the eccentricity weight differing between the close bin and the wide bins (PREREG-DR4-WB1.md,
# Section 10; a gate on the real tables, the fast route of 2026-12-18): the close bin drawn from the table of weight
# 0.15, the wide bins from that of the second weight; offset 0; 50 skies each. Line: a wrong letter in the upper count
# (with the second reading binding) in more than 5 of 50 skies of any of them = STOP
RATES_ECC = (('N-ecc', 0.0, 0.10), ('CT1-ecc', 1.0, 0.20), ('CT08-ecc', 0.8, 0.20))
if not WB3_ID:
    RATES_ECC = ()            # WB3: the eccentricity truths are not run (one weight node; they need tables of other weights)
RATES_ECC_CLOSE, RATES_ECC_MAX = 0.15, 5
# PREREG-DR4-WB2.md, section 3, items 6 and 7 (WB2): the close bin at the drawn weight, the wide bins one weight node lower (Newton) or higher (the law),
# the end node at an end of the grid (the third numbers of RATES_ECC above are WB1's and unused in WB2)
RATES_ECC_SHIFT = {'N-ecc': -1, 'CT1-ecc': +1, 'CT08-ecc': +1}
# A2 (WB2 only): the same at a shift of TWO weight nodes; 50 skies each; REPORTED ONLY (no gate, no verdict)
RATES_ECC2 = () if (WB2_ID or not WB3_ID) else (('N-ecc2', 0.0, -2), ('CT1-ecc2', 1.0, +2), ('CT08-ecc2', 0.8, +2))
RATES_ECC_SHIFT.update({w: s for w, _, s in RATES_ECC2})
# A4 (WB2 only): the width truths, 50 skies each, part of the gate (a wrong letter in more than 2 of 50 = STOP): the close
# bin as drawn; the wide bins 'quiet' (second width at its node 0, each clean stratum's noise factor at 1.2) or 'loud'
# (second width one node higher, each clean stratum's noise factor two nodes higher, the end node at a grid end)
RATES_WIDTH = () if WB2_ID else (('N-wq', 0.0, 'quiet'), ('CT1-wq', 1.0, 'quiet'), ('CT08-wq', 0.8, 'quiet'),
                                 ('N-wl', 0.0, 'loud'), ('CT1-wl', 1.0, 'loud'), ('CT08-wl', 0.8, 'loud'))
RATES_WIDTH_KIND = {w: s for w, _, s in RATES_WIDTH}
RATES_WIDTH_MAX = 2
RATES_N = dict(N=200, CT1=200, CT08=200, **{w: 50 for w, _, _, _ in RATES_STRESS}, **{w: 50 for w, _, _ in RATES_ECC},
               **{w: 50 for w, _, _ in RATES_ECC2}, **{w: 50 for w, _, _ in RATES_WIDTH})
RATES_ALL = [w for w, _ in RATES_TRUTHS] + [w for w, _, _, _ in RATES_STRESS] + [w for w, _, _ in RATES_ECC] \
    + [w for w, _, _ in RATES_ECC2] + [w for w, _, _ in RATES_WIDTH]
RATES_AMP = dict(RATES_TRUTHS, **{w: a for w, a, _, _ in RATES_STRESS}, **{w: a for w, a, _ in RATES_ECC},
                 **{w: a for w, a, _ in RATES_ECC2}, **{w: a for w, a, _ in RATES_WIDTH})
RATES_SETTING = dict({w: 'as DR4' for w, _ in RATES_TRUTHS}, **{w: s for w, _, _, s in RATES_STRESS},
                     **{w: 'as DR4' for w, _, _ in RATES_ECC}, **{w: 'as DR4' for w, _, _ in RATES_ECC2},
                     **{w: 'as DR4' for w, _, _ in RATES_WIDTH})
RATES_GATE = [w for w, _ in RATES_TRUTHS] + [w for w, _, _ in RATES_ECC] \
    + [w for w, _, _ in RATES_WIDTH]     # the truths of the gate on the real tables (WB2: the width truths too, A4)
RATES_WRONG_MAX, RATES_COMPLETE, RATES_SIDE_N = 2, 160, 50        # of 200 skies; side reading on 50
# WB3: at most 5 wrong words and at most 2 wrong letters of 200 per registered truth (amendment A2); the completion line
# lowered to 150 of 200 (amendment A3; a stopped sky has no word and stays in the 200)
RATES_WRONG_LETTER_MAX = None
if not WB3_ID:
    RATES_WRONG_MAX, RATES_COMPLETE, RATES_WRONG_LETTER_MAX = 5, 150, 2
RATES_GOF_N = 50              # PREREG-DR4-WB1.md, Section 10: the close-bin goodness of fit on the first 50 skies of each registered truth


def rates_truth(which, k):
    """(amplitude, offset of the wide-bin companion fraction) of rates sky k: the registered
    truths cycle the offset through -0.10, 0, +0.10 by sky index; a stress truth has its own"""
    for w, a in RATES_TRUTHS:
        if w == which:
            return a, DELTAS[k % 3]
    for w, a, dl, _ in RATES_STRESS:
        if w == which:
            return a, dl
    for w, a, _ in RATES_ECC + RATES_ECC2 + RATES_WIDTH:
        if w == which:
            return a, 0.0
    sys.exit(f'dr4_wb1_decide: no rates truth {which}')


def rates_seeds(which, k, nref=None):
    """every seed of one rates sky: the mock sky's, its reference skies' (its one direction, PREREG-DR4-WB1.md, Section 10)
    and those of its close-bin goodness of fit (one per hypothesis, PREREG-DR4-WB1.md, Section 10)"""
    wi = RATES_ALL.index(which)
    mock = SEED['rates'] + RATES_MOCK_OFFSET + 1000*wi + k
    base = SEED['rates'] + RATES_REF_OFFSET + 20_000*(200*wi + k)
    refs = [seed_case(base, 0, NESTED, 0, k % 2, a, it) for a in (0.0, 1.0, 0.8) for it in range(3)]
    gofs = [SEED['rates'] + RATES_GOF_OFFSET + 10*(1000*wi + k) + j for j in (0, 1)]
    return mock, base, refs, gofs


def rates_part(args, cfg, which, k0, k1):
    """PREREG-DR4-WB1.md, Section 10: one sky per k, drawn with the setting "as DR4" (half A for
    even k, B for odd), its wide-bin companion fraction at the close-bin one plus the offset of
    rates_truth; the close-pair step on both halves as b1 does it (edge rule; growth of the f_c
    box); then, in the sky's ONE direction (PREREG-DR4-WB1.md, Section 10: the direction whose drawing half is the
    sky's own, so that it is read with the other half only), 200 reference skies a side drawn
    from the close-pair posterior of that sky, as the read does it; the word in that direction; a
    "letter" is the conjunction of word, threshold and sign clauses on the sky in that direction
    (there is no bootstrap in rates). For the stress truths and the first 50 skies of each
    registered truth also the word with the wider box (m = 0.20, two central reference sets
    re-read with it); for the first 50 skies of each registered truth the close-bin goodness of
    fit in that direction (PREREG-DR4-WB1.md, Section 10; its stops are recorded apart, the sky is still read)"""
    a_true, _ = rates_truth(which, 0)
    h, r = cfg['hs'][0], NESTED
    ctx = context(cfg, 'rates')
    halves, cq = unit_tables(cfg, h, r)
    ws = list(cfg['weights'])
    centre = box_truths((FC_LO0, FC_HI0), cfg, cfg['weights'])[0]
    if a_true not in cfg['truth_amps']:
        sys.exit(f'dr4_wb1_decide: rates {which}: amplitude {a_true:g} is not in these tables')
    B1R = getattr(args, 'b1_result', None)
    if not WB2_ID:
        # PREREG-DR4-WB2.md, section 3, items 6 and 7: every mock sky's truth is one joint draw of the REAL close-pair posterior of its drawing half, at
        # the truth's own amplitude (as the reference skies of mark 3 draw a truth of amplitude a: posterior (h, r, g, a))
        if B1R is None or RATES_SETTING[which] != 'as DR4':
            sys.exit(f'dr4_wb2_decide: rates {which}: WB2 draws its truths from the close-pair result (--b1); '
                     'the noise setting "pessimistic" is not a truth of WB2; nothing written')
        out(f'rates {which}: each mock real sky one joint draw of the close-pair posterior (b1 {args.b1_sha}) of its '
            f'drawing half at amplitude {a_true:g}, nothing held (PREREG-DR4-WB2.md, section 3, items 5 to 7); its reference skies drawn from its own')
    else:
        nd_true = setting_nodes_v(cfg, ctx['nodes'], RATES_SETTING[which], a_true)[0]
        out(f'rates {which}: the mock real skies drawn with the noise setting "{RATES_SETTING[which]}" ('
            + ', '.join(f'Q{q + 1} {cfg["fpmgrid"][nd_true["node"][q][0]]:g}' for q in ALLQ)
            + f', second width {cfg["wsgrid"][nd_true["ws"]]:g}); the reference skies "as DR4" (Section 6)')
    stress = which not in dict(RATES_TRUTHS)
    res = []
    for k in range(k0, k1):
        _, delta = rates_truth(which, k)
        d0 = k % 2                                      # PREREG-DR4-WB1.md, Section 10: the sky's one direction
        g0, rd0 = DIRS[d0][2], DIRS[d0][3]
        mseed, base, _, gofseeds = rates_seeds(which, k)
        extra = {}
        if not WB2_ID:
            # PREREG-DR4-WB2.md, section 3, item 6: the draw with the mock seed (one generator for the draw and the sky, as ref_unit_dir)
            rng = np.random.default_rng(mseed)
            nd = draw_joint(B1R['posterior'][(h, r, g0, a_true)], rng, 1)[0]
            tr = dict(a=cfg['amps'].index(a_true), ic=nd['ic'], iw=land(cfg, nd['ic'], delta), ff=nd['ff'], kw=nd['kw'],
                      ws=nd['ws'], node={q: nd['node'][q] for q in ALLQ})
            kd, k2, clamped = nd['k'], nd['k'], False
            trw = tr
            if which in RATES_ECC_SHIFT or which in RATES_WIDTH_KIND:
                if which in RATES_ECC_SHIFT:
                    # PREREG-DR4-WB2.md, section 3, item 7: the wide bins one (A2: two) weight node(s) lower (Newton) / higher (the law); at a grid
                    # end the end node
                    k2 = nd['k'] + RATES_ECC_SHIFT[which]
                    clamped = not 0 <= k2 < len(ws)
                    k2 = min(max(k2, 0), len(ws) - 1)
                else:
                    # A4: the wide bins at another second width and other noise factors of the clean strata
                    fg, nws = len(cfg['fpmgrid']), len(cfg['wsgrid'])
                    if RATES_WIDTH_KIND[which] == 'quiet':
                        i12 = [round(x, 9) for x in cfg['fpmgrid']].index(1.2)
                        trw = dict(tr, ws=0, node={q: ((i12 if q in CLEAN else tr['node'][q][0]), tr['node'][q][1])
                                                   for q in ALLQ})
                    else:
                        want = [tr['ws'] + 1] + [tr['node'][q][0] + 2 for q in CLEAN]
                        clamped = want[0] >= nws or any(x >= fg for x in want[1:])
                        trw = dict(tr, ws=min(tr['ws'] + 1, nws - 1),
                                   node={q: ((min(tr['node'][q][0] + 2, fg - 1) if q in CLEAN else tr['node'][q][0]),
                                             tr['node'][q][1]) for q in ALLQ})
                c0 = {q: np.array([cq[q][0], 0, 0, 0], dtype=cq[q].dtype) for q in ALLQ}
                c1 = {q: np.array([0, cq[q][1], cq[q][2], cq[q][3]], dtype=cq[q].dtype) for q in ALLQ}
                Ha, oka = draw_rows(halves[g0][ws[kd]], tr, c0, rng, 1)
                Hb, okb = draw_rows(halves[g0][ws[k2]], trw, c1, rng, 1)
                H = {q: Ha[q] + Hb[q] for q in ALLQ}
            else:
                H, oka = draw_rows(halves[g0][ws[kd]], tr, cq, rng, 1)
                okb = True
            check(f'rates-draw-{which}-{k}', oka and okb, 'the drawn rows hold every bin of the tables')
            extra = dict(truth=dict(f_c=cfg['fcgrid'][tr['ic']], f_w=cfg['fcgrid'][tr['iw']], w=ws[kd], w_wide=ws[k2],
                                    ff=FF_VALUES[tr['ff']], kw=cfg['kwgrid'][tr['kw']], ws=cfg['wsgrid'][tr['ws']],
                                    fpm=[cfg['fpmgrid'][tr['node'][q][0]] for q in ALLQ],
                                    sq=[SQ_VALUES[tr['node'][q][1]] for q in ALLQ], ws_wide=cfg['wsgrid'][trw['ws']],
                                    fpm_wide=[cfg['fpmgrid'][trw['node'][q][0]] for q in ALLQ]), clamped=clamped)
            t_ = extra['truth']
            out(f'  rates {which} sky {k}: truth drawn (half {g0}): f_c {t_["f_c"]:g}, f_w {t_["f_w"]:g}, weight {t_["w"]:g}'
                + (f', wide weight {t_["w_wide"]:g}{" (CLAMPED at the grid end)" if clamped else ""}' if which in RATES_ECC_SHIFT else '')
                + (f', wide bins: second width {t_["ws_wide"]:g}, noise factors ' + '/'.join(f'{x:g}' for x in t_['fpm_wide'])
                   + (' (CLAMPED at a grid end)' if clamped else '') if which in RATES_WIDTH_KIND else '')
                + f', far-star {t_["ff"]:g}, scale {t_["kw"]:g}, second width {t_["ws"]:g}; noise factors '
                + '/'.join(f'{x:g}' for x in t_['fpm']) + '; spreads ' + '/'.join(f'{x:g}' for x in t_['sq']))
        elif which in dict((w, 0) for w, _, _ in RATES_ECC):
            iw = land(cfg, centre['ic'], delta)
            tr = dict(a=cfg['amps'].index(a_true), ic=centre['ic'], iw=iw, **nd_true)
            # the close bin from the table of weight 0.15, the wide bins from the second weight's table (the seed of
            # the wide piece: the mock seed + 500, inside the truth's own block of 1,000)
            w2 = {w: x for w, _, x in RATES_ECC}[which]
            c0 = {q: np.array([cq[q][0], 0, 0, 0], dtype=cq[q].dtype) for q in ALLQ}
            c1 = {q: np.array([0, cq[q][1], cq[q][2], cq[q][3]], dtype=cq[q].dtype) for q in ALLQ}
            Ha, _, _, oka = F.draw_truth(halves[g0][RATES_ECC_CLOSE], tr, c0, mseed, 1)
            Hb, _, _, okb = F.draw_truth(halves[g0][w2], tr, c1, mseed + 500, 1)
            check(f'rates-ecc-draw-{which}-{k}', oka and okb, 'the two pieces hold the counts of the tables')
            H = {q: Ha[q] + Hb[q] for q in ALLQ}
        else:
            iw = land(cfg, centre['ic'], delta)
            tr = dict(a=cfg['amps'].index(a_true), ic=centre['ic'], iw=iw, **nd_true)
            H, _, _, _ = F.draw_truth(halves[g0][F.W_CENTRE], tr, cq, mseed, 1)
        c = counts_of_H(H, 0)
        Hc = H_of(c, bins=(0,))
        Lw = {g: [F.per_bin(Hc, halves[g][w], nread=len(cfg['amps'])) for w in ws] for g in ('A', 'B')}
        box = (FC_LO0, FC_HI0)

        detail = []                                     # every clause that fired: half, axis, end, share

        def clauses_on(box, grown=False):
            pairs, lp = box_pairs(box, cfg)
            axes = axes_of(cfg, box)
            kinds = set()
            for g in ('A', 'B'):
                ps = [amp_posteriors(Lw[g], pairs, lp, cfg['amps'].index(a), (0,), box_nodes(box, cfg), axes)
                      for a in (0.0, 1.0)]
                fx = edge_clauses_detail({x: 0.5*(ps[0][x] + ps[1][x]) for x in ps[0]}, axes)
                kinds |= {x['kind'] for x in fx}
                detail.extend(dict(x, half=g, grown_box=grown) for x in fx)
            return kinds
        kinds = clauses_on(box)
        status, why = 'read', []
        if kinds & set(STOP_KINDS):                     # as b1: every such clause is a STOP (Section 4)
            status, why = 'stop', sorted(kinds & set(STOP_KINDS))
        elif 'fc_high' in kinds or 'fc_low' in kinds:
            box = (0.0 if 'fc_low' in kinds else FC_LO0, 0.45 if 'fc_high' in kinds else FC_HI0)
            if 'fc_high' in clauses_on(box, grown=True):
                status, why = 'stop', ['fc_grown_high']
        if status != 'read':
            # stored for every stopped sky: the clause, the axis, the end (its value) and the posterior share, per half
            sd = [x for x in detail if x['kind'] in why or (why == ['fc_grown_high'] and x['grown_box']
                                                              and x['kind'] == 'fc_high')]
            res.append(dict(k=k, delta=delta, d=d0, status=status, stopped_by=why, stop_detail=sd, word=None,
                            side_word=None, gof=None, gof_stop=None, T=None, DETECTION=False, SUPPORT=False, LIMIT=False,
                            **extra))
            out(f'  rates {which} sky {k}: stopped by ' + '; '.join(
                f'{x["kind"]} half {x["half"]}: {x["axis"]}{"" if x["stratum"] is None else " Q" + str(x["stratum"] + 1)} '
                f'{x["end"]} end ({x["value"]:g}) share {x["share"]:.3f}' for x in sd))
            out(f'  rates {which} sky {k} (offset {delta:+.2f}): {status}; carried no further (clauses {sorted(kinds)})')
            continue
        pairs, lp = box_pairs(box, cfg)
        B1 = dict(posterior={}, bestnode={})
        for g in ('A', 'B'):
            for a in cfg['truth_amps']:
                ai = cfg['amps'].index(a)
                B1['posterior'][(h, r, g, a)] = close_posterior(Lw[g], cfg, ai, box, pairs,
                                                                asdr4_fpm_nodes(cfg, ctx['nodes']))
                B1['bestnode'][(h, r, g, a)] = profile_fit(Lw[g], pairs, ai, (0,), (0,))[1][0]
        ctx2 = dict(ctx, b1=B1, pairs=pairs, lp=lp, box=box, box_idx=box_nodes(box, cfg),
                    axes=axes_of(cfg, box), truths=delta_truths())
        side = stress or k < RATES_SIDE_N
        prs_side, lp_side = box_pairs(box, cfg, DELTAS_SIDE)
        REFk, CNTk = ref_unit_dir(cfg, h, r, d0, ctx2, ('after B1',), args.nref, base,
                                  mockcount=args.nref if side else 0)
        tabs = [halves[rd0][w] for w in ws]
        x = F.read_sky_set(H_of(c), tabs, pairs, lp, tcw=False)
        j0 = judge_sky({(h, r, d0): REFk}, cfg, ctx2, 'after B1', h, r, d0, x['T'][0], x['Tq'][0], x['T4'][0])
        sw = None
        if side:
            xs = F.read_sky_set(H_of(c), tabs, prs_side, lp_side, tcw=False)
            Tc = [side_read(CNTk[('after B1', a)], tabs, prs_side, lp_side)['T'] for a in (0.0, 1.0)]
            sw = judge(xs['T'][0], xs['Tq'][0], xs['T4'][0], [Tc[0]], [Tc[1]])['word']
        # PREREG-DR4-WB1.md, Section 10: the close-bin goodness of fit in the sky's one direction, as b1 does it per direction
        gof, gof_stop = None, None
        if not stress and k < RATES_GOF_N:
            gof = {}
            for j_, a in enumerate((0.0, 1.0)):
                ai = cfg['amps'].index(a)
                Lr = [F.per_bin(Hc, halves[rd0][w], nread=len(cfg['amps'])) for w in ws]
                dreal, _ = deviance(Hc, Lr, pairs, ai, (0,), (0,))
                nd = B1['bestnode'][(h, r, g0, a)]
                trg = dict(a=ai, ic=pairs[nd['p']][0], iw=pairs[nd['p']][0], ff=nd['ff'], kw=nd['kw'], ws=nd['ws'],
                           node=nd['node'])
                cq0 = {q: np.array([int(c[q, 0].sum()), 0, 0, 0]) for q in ALLQ}
                Hg, _, _, _ = F.draw_truth(halves[g0][ws[nd['w']]], trg, cq0, gofseeds[j_], args.ngof)
                devs = []
                for s0 in range(0, args.ngof, 100):
                    sub = {q: Hg[q][s0:s0 + 100] for q in ALLQ}
                    Ls = [F.per_bin(sub, halves[rd0][w], nread=len(cfg['amps'])) for w in ws]
                    dv, _ = deviance(sub, Ls, pairs, ai, (0,), (0,))
                    devs.append(dv)
                gof[a] = float(np.mean(np.concatenate(devs) >= dreal[0]))
            gof_stop = any(p_ < WIDE_P for p_ in gof.values())
        cj = conjunctions([j0])
        wd = j0['word']
        res.append(dict(k=k, delta=delta, d=d0, status='read', stopped_by=[], word=wd, side_word=sw, T=[j0['T']],
                        gof=gof, gof_stop=gof_stop, **{L: cj[L] for L in ('DETECTION', 'SUPPORT', 'LIMIT')}, **extra))
        out(f'  rates {which} sky {k} (offset {delta:+.2f}, {DIRS[d0][1]}): T {j0["T"]:+.2f}; '
            f'{wd}' + (f'; with the wider box {sw}' if side else '')
            + (f'; close-bin goodness of fit p {gof[0.0]:.3f} / {gof[1.0]:.3f}{" STOP" if gof_stop else ""}'
               if gof is not None else '') + f'; DETECTION {cj["DETECTION"]}, '
            f'SUPPORT {cj["SUPPORT"]}, LIMIT {cj["LIMIT"]}')
    return res


def rates_report(allres, nper=200):
    """PREREG-DR4-WB1.md, Section 10: per registered truth the pass line (the word of the
    wrong direction, in the sky's one direction, in at most 2 of 200 skies, and at least 160 of
    200 complete, counting the stops of the edge rule); per truth the skies stopped by each
    clause (a sky stopped by several clauses is counted under each); the stops of the close-bin
    goodness of fit apart, of the first 50 skies (PREREG-DR4-WB1.md, Section 10); per truth the counts of each
    letter (the conjunction on the sky in its one direction; no bootstrap) without and with the
    side reading binding (a letter counts only if the word with the wider box is the letter's
    word); the stress truths have no pass line. The rule on the side reading (PREREG-DR4-WB1.md, Section 10) is printed
    with its counts, every sky in the denominator ("of 50"). Scaled to the skies present when
    fewer are run (a rehearsal)"""
    out('END-TO-END ERROR RATES (PREREG-DR4-WB1.md, Section 10), one unit (H0 67.4, rho nested); every sky in '
        'the denominator; each sky read in its ONE direction, with the half that did not draw it (PREREG-DR4-WB1.md, Section 10); '
        'a letter is the conjunction on the sky in that direction (no bootstrap in rates):')
    ok_all, complete = True, True
    tab = {}
    for which in RATES_ALL:
        v = allres.get(which, [])
        if not v or which in dict((w, 0) for w, _, _ in RATES_ECC2) or which in RATES_WIDTH_KIND:   # A2, A4: own blocks
            continue
        n = len(v)
        stress = which not in dict(RATES_TRUTHS)
        st = {s: sum(x['status'] == s for x in v) for s in ('read', 'stop')}
        w = {k: sum(x['word'] == k for x in v) for k in ('LIKE THE LAW', 'LIKE NEWTON', 'LIKE NEITHER', 'UNDECIDED')}
        wrong_word = 'LIKE THE LAW' if RATES_AMP[which] == 0.0 else 'LIKE NEWTON'
        nw = w[wrong_word]
        by = {}
        for x in v:
            if x['status'] == 'stop':
                for kk in x['stopped_by']:
                    by[kk] = by.get(kk, 0) + 1
        # the stored detail of every stop: the clause, the end, and the larger posterior share of the two halves
        sdet = {}
        for x in v:
            if x['status'] == 'stop':
                best = {}
                for dd in x.get('stop_detail') or []:
                    key_ = (dd['kind'], dd['end'], dd['value'])
                    best[key_] = max(best.get(key_, 0.0), dd['share'])
                for key_, sh_ in best.items():
                    sdet.setdefault(key_, []).append(sh_)
        # every sky of the side-reading range in the denominator (PREREG-DR4-WB1.md, Section 10): the stress truths all
        # their skies, a registered truth its first 50 (stopped skies count, with no letter)
        sidev = [x for x in v if stress or x['k'] < RATES_SIDE_N]
        nside = len(sidev)
        lt = {}
        for L in ('DETECTION', 'SUPPORT', 'LIMIT'):
            lt[L] = (sum(bool(x[L]) for x in sidev),
                     sum(bool(x[L]) and x.get('side_word') == letter_word(L) for x in sidev))
        tab[which] = dict(n=n, nside=nside, letters=lt, sidev=sidev)
        gv = [x for x in v if not stress and x['k'] < RATES_GOF_N]
        ng_stop = sum(bool(x.get('gof_stop')) for x in gv)
        ng_run = sum(x.get('gof') is not None for x in gv)
        line = (f'  {which}: {n} skies; completed {st["read"]}, stopped by the edge rule {st["stop"]} (by clause '
                + (', '.join(f'{kk} {x}' for kk, x in sorted(by.items())) or 'none')
                + '; a sky stopped by several clauses is counted under each)'
                + (f'; close-bin goodness of fit (the sky\'s one direction; apart, the sky still read): would stop '
                   f'{ng_stop} of {len(gv)} (run on {ng_run}; the others stopped before it)' if not stress else '')
                + '; words ' + ', '.join(f'{k} {x}' for k, x in w.items())
                + '; letters ' + ', '.join(f'{k} {sum(bool(x[k]) for x in v)}' for k in ('DETECTION', 'SUPPORT', 'LIMIT'))
                + f'; of the {nside} skies of the side reading, letters without / with it binding: '
                + ', '.join(f'{L} {a}/{b}' for L, (a, b) in lt.items()))
        if sdet:
            out(f'    {which}, the stops by clause and end (the larger share of the two halves; 0.5-0.6 / 0.6-0.8 / '
                'above 0.8, or for the second width and the ends of the f_c box 0.1-0.5 / above 0.5): ' + '; '.join(
                    f'{kd} {en} end ({val:g}) {len(v_)} skies: ' + (
                        f'{sum(0.5 < y <= 0.6 for y in v_)}/{sum(0.6 < y <= 0.8 for y in v_)}/{sum(y > 0.8 for y in v_)}'
                        if kd not in ('ws_stop', 'fc_high', 'fc_low') else f'{sum(y <= 0.5 for y in v_)}/{sum(y > 0.5 for y in v_)}')
                    for (kd, en, val), v_ in sorted(sdet.items(), key=lambda kv: str(kv[0]))))
        if stress:
            out(line + ' [stress truth: no pass line]')
            if RATES_SETTING[which] == 'pessimistic':
                right = ('LIMIT',) if RATES_AMP[which] == 0.0 else ('DETECTION', 'SUPPORT')
                wrong = ('DETECTION', 'SUPPORT') if RATES_AMP[which] == 0.0 else ('LIMIT',)
                has = sum(any(bool(x[L]) for L in right) for x in v)
                reg = allres.get('N' if RATES_AMP[which] == 0.0 else 'CT1', [])
                hreg = sum(any(bool(x[L]) for L in right) for x in reg)
                out(f'    noise "pessimistic" with references "as DR4": the right candidate letter ({"/".join(right)}) '
                    f'on {has} of {n} skies, lost on {n - has}' + (f' (the registered truth with the noise "as DR4": '
                                                                   f'on {hreg} of {len(reg)})' if reg else '')
                    + f'; a wrong letter ({"/".join(wrong)}) fires on {sum(any(bool(x[L]) for L in wrong) for x in v)}')
            continue
        ok = nw <= RATES_WRONG_MAX*n/nper
        enough = st['read'] >= RATES_COMPLETE*n/nper          # WB3: 150 of 200 (A3); WB2: 160
        lw_ = ''
        if RATES_WRONG_LETTER_MAX is not None:
            # WB3: a wrong letter = an upward letter (DETECTION or SUPPORT) on a sky of Newton, LIMIT on a sky of the law,
            # on the sky in its one direction; counted WITHOUT the side reading (that reading is run on the first 50 skies
            # only, so the count without it is the larger one); the count with it binding printed beside
            wl_ = ('DETECTION', 'SUPPORT') if RATES_AMP[which] == 0.0 else ('LIMIT',)
            nl = sum(any(bool(x[L]) for L in wl_) for x in v)
            nl_side = sum(any(bool(x[L]) and x.get('side_word') == letter_word(L) for L in wl_) for x in sidev)
            okl = nl <= RATES_WRONG_LETTER_MAX*n/nper
            ok = ok and okl
            lw_ = (f'; a wrong letter ({"/".join(wl_)}) on {nl} of {n} skies (with the side reading binding, of its '
                   f'{nside}: {nl_side}) -> ' + ('pass' if okl else 'FAIL'))
        ok_all &= ok
        complete &= enough
        out(line + f'; the wrong word ({wrong_word}) in its one direction {nw} -> ' + ('pass' if nw <= RATES_WRONG_MAX*n/nper else 'FAIL')
            + lw_ + ('' if enough else f' (fewer than {RATES_COMPLETE} of {nper} completed)'))
    v = 'INCOMPLETE' if not complete else ('PASS' if ok_all else 'FAIL')
    out(f'  VERDICT OF RATES (pass line: the wrong word, each sky in its one direction, in at most {RATES_WRONG_MAX} '
        f'of {nper} skies for each registered truth, read only with at least {RATES_COMPLETE} of {nper} completed, '
        f'the stops of the edge rule counted): {v}' if WB3_ID else
        f'  VERDICT OF RATES (WB3 pass line: for each registered truth the wrong word, each sky in its one direction, in at '
        f'most {RATES_WRONG_MAX} of {nper} skies and a wrong letter in at most {RATES_WRONG_LETTER_MAX} of {nper}; a sky '
        f'stopped by the edge rule is a sky without a word and stays in the {nper}; read only with at least {RATES_COMPLETE} of '
        f'{nper} completed): {v}')
    # the rule on the side reading (PREREG-DR4-WB1.md, Section 10): binding for a direction unless a wrong letter of that direction fires
    # in at most 5 of 50 stress skies without it AND binding would cost more than 0.05 of that letter's share
    # among the first 50 skies of a registered truth; every sky in the denominators (PREREG-DR4-WB1.md, Section 10)
    for dname, wrongs, stress_t, reg_t in (('upward', ('DETECTION', 'SUPPORT'), ('N+20',), ('CT1', 'CT08')),
                                          ('limit', ('LIMIT',), ('CT1-20', 'CT08-20'), ('N',))):
        have = [t for t in stress_t if t in tab]
        regs = [t for t in reg_t if t in tab]
        if not have or not regs:
            out(f'  side reading, {dname} letters: not decidable here (stress truths {have}, registered {regs})')
            continue
        # a wrong letter fires: the union of the direction's letters, per sky
        fired = {t: sum(any(bool(x[L]) for L in wrongs) for x in tab[t]['sidev']) for t in have}
        few = all(fired[t] <= 5*tab[t]['nside']/50 for t in have)
        cost = max((tab[t]['letters'][L][0] - tab[t]['letters'][L][1])/max(tab[t]['nside'], 1)
                   for t in regs for L in wrongs)
        binding = not (few and cost > 0.05)
        out(f'  side reading, {dname} letters: a wrong letter fires without it on '
            + ', '.join(f'{t} {fired[t]} of {tab[t]["nside"]}' for t in have)
            + f' stress skies (at most 5 of 50: {"yes" if few else "no"}); binding would cost '
            + ', '.join(f'{t} {L} {tab[t]["letters"][L][0] - tab[t]["letters"][L][1]} of {tab[t]["nside"]}'
                        for t in regs for L in wrongs)
            + f' (largest share {cost:.3f}; more than 0.05: {"yes" if cost > 0.05 else "no"}) -> the side reading is '
            f'{"BINDING" if binding else "not binding"} (the switch {dname} of PREREG-DR4-WB1.md, Sections 7 and 10: '
            f'{"True" if binding else "False"})')
    return v


def rates_width_verdict(allres):
    """A4 (WB2): the six width truths: a wrong letter (an upward letter on a Newtonian sky, LIMIT on a sky of the law,
    on the sky in its one direction, its word with the wider allowance the letter's word; no wide-bin comparison in
    rates) in more than 2 of 50 skies of any of them = STOP; beside each the words, the letters, completed and stopped"""
    out('  THE WIDTH TRUTHS (A4; part of the gate): the close bin as drawn; wide bins "quiet" (second width at node 0, '
        'clean strata\'s noise factor 1.2) or "loud" (second width one node higher, clean strata\'s noise factor two '
        'nodes higher, the end node at a grid end):')
    v, bad, miss = 'PASS', [], []
    for w, a, kind in RATES_WIDTH:
        x = allres.get(w, [])
        if len(x) != RATES_N[w]:
            miss.append(w)
        if not x:
            out(f'    {w}: ABSENT')
            continue
        wrong = ('DETECTION', 'SUPPORT') if a == 0.0 else ('LIMIT',)
        n_up = sum(any(bool(s[L]) and s.get('side_word') == letter_word(L) for L in wrong) for s in x)
        if n_up > RATES_WIDTH_MAX*len(x)/50:
            bad.append(w)
        out(f'    {w} (amplitude {a:g}, wide bins {kind}): {len(x)} skies, completed {sum(s["status"] == "read" for s in x)}, '
            f'stopped {sum(s["status"] == "stop" for s in x)}, clamped {sum(bool(s.get("clamped")) for s in x)}; words '
            + ', '.join(f'{k} {sum(s["word"] == k for s in x)}' for k in ('LIKE THE LAW', 'LIKE NEWTON', 'LIKE NEITHER', 'UNDECIDED'))
            + '; letters ' + ', '.join(f'{L} {sum(bool(s[L]) for s in x)}' for L in ('DETECTION', 'SUPPORT', 'LIMIT'))
            + f'; a wrong letter ({"/".join(wrong)}) with the wider allowance binding {n_up}; line: more than '
            f'{RATES_WIDTH_MAX} of 50 -> ' + ('STOP' if w in bad else 'pass'))
    v = 'INCOMPLETE' if miss else ('STOP' if bad else 'PASS')
    out(f'  VERDICT OF THE WIDTH TRUTHS: {v}' + (f' (missing or incomplete: {miss})' if miss else ''))
    return v


def rates_reported_only(allres):
    """WB2, REPORTED ONLY (no gate, no verdict): A2 the eccentricity truths at a shift of two weight nodes (absent
    parts said so); A3 the registered truths' counts split by the drawn noise factor of stratum Q1 (at most 1.5; 1.8 to
    3.0; 4.2 and above) and by the drawn second width"""
    out('  REPORTED ONLY (A2; no gate, no verdict): THE ECCENTRICITY TRUTHS AT A SHIFT OF TWO WEIGHT NODES (close bin at '
        'the drawn weight; wide bins two nodes lower for Newton, higher for the law; the end node at a grid end):')
    for w, a, s in RATES_ECC2:
        x = allres.get(w, [])
        if not x:
            out(f'    {w}: ABSENT (no part run); nothing to report')
            continue
        wrong = ('DETECTION', 'SUPPORT') if a == 0.0 else ('LIMIT',)
        ww = 'LIKE THE LAW' if a == 0.0 else 'LIKE NEWTON'
        out(f'    {w} (amplitude {a:g}, wide bins {s:+d} nodes): {len(x)} of {RATES_N[w]} skies; clamped at a grid end '
            f'{sum(bool(y.get("clamped")) for y in x)}; completed {sum(y["status"] == "read" for y in x)}; the wrong word '
            f'({ww}) {sum(y["word"] == ww for y in x)}; a wrong letter ({"/".join(wrong)}) in the upper count on '
            f'{sum(any(bool(y[L]) and y.get("side_word") == letter_word(L) for L in wrong) for y in x)} (as the trial '
            f'counts it: {sum(any(bool(y[L]) for L in wrong) for y in x)})')
    out('  REPORTED ONLY (A3; the gate is unchanged): the registered truths split by the drawn truth nodes')
    groups = (('Q1 noise factor <= 1.5', lambda t: t['fpm'][0] <= 1.5 + 1e-9),
              ('Q1 noise factor 1.8-3.0', lambda t: 1.8 - 1e-9 <= t['fpm'][0] <= 3.0 + 1e-9),
              ('Q1 noise factor >= 4.2', lambda t: t['fpm'][0] >= 4.2 - 1e-9))
    for which, a in RATES_TRUTHS:
        v = allres.get(which, [])
        if not v:
            continue
        ww = 'LIKE THE LAW' if a == 0.0 else 'LIKE NEWTON'
        wss = sorted({y['truth']['ws'] for y in v if y.get('truth')})
        gs = list(groups) + [(f'second width {x:g} km/s', lambda t, x=x: abs(t['ws'] - x) < 1e-12) for x in wss]
        for nm, f in gs:
            sel = [y for y in v if y.get('truth') and f(y['truth'])]
            out(f'    {which} {nm}: skies {len(sel)}; completed {sum(y["status"] == "read" for y in sel)}; the wrong word '
                f'({ww}) {sum(y["word"] == ww for y in sel)}; letters '
                + ', '.join(f'{L} {sum(bool(y[L]) for y in sel)}' for L in ('DETECTION', 'SUPPORT', 'LIMIT')))


def rates_gate_missing(parts, truths=None):
    """the truths of the gate (or of `truths`) whose skies are not all present exactly once in the parts
    {(which, k0, k1): [k]} -> [(truth, skies present)]"""
    miss = []
    for w in (RATES_GATE if truths is None else truths):
        ks = sorted(k for (w_, _, _), v in parts.items() if w_ == w for k in v)
        if ks != list(range(RATES_N[w])):
            miss.append((w, len(set(ks))))
    return miss


def rates_ecc_verdict(allres):
    """PREREG-DR4-WB1.md, Section 10: the three truths of the eccentricity weight: a wrong letter in the upper count (the
    letter with the second reading binding: its word with the wider box is the letter's word) in more than 5 of 50
    skies of any of them = STOP; every sky in the denominator"""
    if not WB3_ID:
        out('  THE TRUTHS OF THE ECCENTRICITY WEIGHT: NOT RUN in WB3 (one weight node; they need tables of other weights)')
        return 'NOT RUN'
    out('  THE TRUTHS OF THE ECCENTRICITY WEIGHT (close bin 0.15; wide bins 0.10 for Newton, 0.20 for the law):' if WB2_ID else
        '  THE TRUTHS OF THE ECCENTRICITY WEIGHT (PREREG-DR4-WB2.md, section 3, item 7: close bin at the drawn weight; wide bins one node lower for '
        'Newton, higher for the law; skies CLAMPED at a grid end: ' + ', '.join(
            f'{w} {sum(bool(s.get("clamped")) for s in allres.get(w, []))} of {len(allres.get(w, []))}' for w, _, _ in RATES_ECC) + '):')
    v, bad, miss = 'PASS', [], []
    for w, a, w2 in RATES_ECC:
        x = allres.get(w, [])
        if len(x) != RATES_N[w]:
            miss.append(w)
            continue
        wrong = ('DETECTION', 'SUPPORT') if a == 0.0 else ('LIMIT',)
        n_up = sum(any(bool(s[L]) and s.get('side_word') == letter_word(L) for L in wrong) for s in x)
        n_tr = sum(any(bool(s[L]) for L in wrong) for s in x)
        if n_up > RATES_ECC_MAX*len(x)/50:
            bad.append(w)
        out((f'    {w} (amplitude {a:g}, wide bins {w2:g}' if WB2_ID else f'    {w} (amplitude {a:g}, wide bins {RATES_ECC_SHIFT[w]:+d} node')
            + f'): a wrong letter ({"/".join(wrong)}) in the upper count on {n_up} '
            f'of {len(x)} (as the trial counts it: {n_tr}); line: more than {RATES_ECC_MAX} of 50 -> '
            + ('STOP' if w in bad else 'pass'))
    v = 'INCOMPLETE' if miss else ('STOP' if bad else 'PASS')
    out(f'  VERDICT OF THE TRUTHS OF THE ECCENTRICITY WEIGHT: {v}' + (f' (missing or incomplete: {miss})' if miss else ''))
    return v


def rates_seed_check(nref=None):
    seen = {}
    dup = []
    for which in RATES_ALL:
        for k in range(RATES_N[which]):
            m, b, refs, gofs = rates_seeds(which, k)
            for s in [m] + refs + gofs:
                if s in seen:
                    dup.append((which, k, s, seen[s]))
                seen[s] = (which, k)
    check('rates-seeds-unique', not dup, f'{len(seen)} seeds of the {sum(RATES_N.values())} rates skies (mock '
          'skies, reference cases of the sky\'s one direction, goodness of fit), every one distinct'
          + (f'; duplicates {dup[:3]}' if dup else ''))


# ------------------------------------------------------------ identity gates
def gate4ql(args):
    out(f'{TEST} DECISION PROGRAM, identity gate 1 (stage 4QL). Machine clock {stamp()}. Switches: caps '
        'off, best-node truths.')
    SW['caps'] = False
    ref = io.open(os.path.join(ROOT, 'data', 'stage4ql_read.txt'), encoding='utf-8').read()
    Hreal = F.edr3_real()
    for a_law, t_idx in ((0.9, 4), (0.8, 3), (0.5, 2)):
        pp = []
        amps = (0.0, a_law)
        halves = {}
        for hn, mem in (('A', F.HALF_A6), ('B', F.HALF_B6)):
            runs = [F.load_run('c20j0bkp15' if p == 31 else f'c20j0bk{p}p15', p, 0.15, amps,
                               F.FC_COARSE, F.FPM_EDR3, nine_j=True) for p in mem]
            halves[hn] = F.avg_runs(runs)
        LNPI = halves['A']['LNPI']
        diag = [(i, i) for i in range(len(F.FC_COARSE))]
        cq = {q: np.asarray(Hreal[q][0]).reshape(4, -1).sum(axis=1).astype(np.int64) for q in ALLQ}
        for d, dn, g, rd in DIRS:
            Lg = F.per_bin(Hreal, halves[g])
            refT = {}
            for a, t in ((0.0, 0), (a_law, t_idx)):
                bn = F.best_node(Lg, LNPI, amps.index(a))
                tr = dict(a=amps.index(a), ic=bn['fc'], iw=bn['fc'], ff=bn['ff'], kw=bn['kw'],
                          ws=bn['ws'], node=bn['node'])
                H, _, _, _ = F.draw_truth(halves[g], tr, cq, 20261217 + 1000*d + 100*1 + t, 500)
                refT[a] = F.read_sky_set(H, [halves[rd]], diag, LNPI, tcw=False)['T']
            x = F.read_sky_set(Hreal, [halves[rd]], diag, LNPI, tcw=False)
            j = judge(x['T'][0], x['Tq'][0], x['T4'][0], [refT[0.0]], [refT[a_law]], caps=False)
            mine = (f'  [BE] real sky read with {rd} T {j["T"]:+.3f} against {dn} skies: p_N '
                    f'{j["pN"]:.4f}, p_L {j["pL"]:.4f}')
            hit = mine in ref.split('\n')
            check(f'gate4ql-{a_law:g}-{dn}', hit, f'{mine.strip()} : '
                  + ('in data/stage4ql_read.txt' if hit else 'NOT in data/stage4ql_read.txt'))
            pp.append(j['word'])
        both = test_word(pp)
        if a_law in (0.9, 0.8):
            m = re.search(rf'^  \[BE\] L2 c\({a_law:g}\): (.+?) \[', ref, re.M)
            check(f'gate4ql-word-{a_law:g}', m is not None and m.group(1) == both,
                  f'word {both}; data/stage4ql_read.txt {m.group(1) if m else None}')


def gatefull(args):
    """identity gate 2: switches truths bestnode, caps off and the reader's companion
    prior and truths; N 100; seed base 20261218; setting index 0; aliased tables"""
    SW['truths'], SW['caps'], SW['identity'] = 'bestnode', False, True
    cfg = dict(cfg_of('f', True), nsky=100)
    out(f'{TEST} DECISION PROGRAM, identity gate 2. Machine clock {stamp()}.')
    ctx = context(cfg, 'gate', identity_asdr4=True)
    ctx['setting_truths'] = {'as DR4': 'all'}
    REF6, CNT6 = {}, {}
    for h in cfg['hs']:
        for r in cfg['rs']:
            for d in (0, 1):
                REF6[(h, r, d)], CNT6[(h, r, d)] = ref_unit_dir(cfg, h, r, d, ctx, ('as DR4',), 100,
                                                                20261218, mockcount=100)
    REF = {(h, r): {('as DR4', d, a, it): REF6[(h, r, d)][('as DR4', a, it)]
                    for d in (0, 1) for a in cfg['truth_amps'] for it in range(len(ctx['truths']))}
           for h in cfg['hs'] for r in cfg['rs']}
    CNT = {(h, NESTED): {('as DR4', d, a): CNT6[(h, NESTED, d)][('as DR4', a)]
                         for d in (0, 1) for a in cfg['truth_amps']} for h in cfg['hs']}
    F.SEED0 = 20261218
    MOCK = {}
    for h in cfg['hs']:
        for r in cfg['rs']:
            MOCK[(h, r)] = F.read_mocks(dict(cfg, settings=('as DR4',), mock_src_r=(NESTED,)), h, r,
                                        CNT, ctx['pairs'], ctx['lp'])
    fcfg = dict(cfg, settings=('as DR4',), setting_truths={'as DR4': 'all'}, mock_src_r=(NESTED,),
                mock_reads='all')
    n0 = len(F.LINES)
    SUMM = {}
    F.g1_block(fcfg, REF, ctx['truths'], SUMM)
    F.g2_block(fcfg, REF, MOCK, ctx['truths'], SUMM)

    def keep(l):
        return ((l.startswith('  as DR4 ') and (' r_draw n ' in l or (' H0 ' in l and ' law ' in l)))
                or l.startswith('  G1 as DR4') or l.startswith('  G2 as DR4, mock real skies of r n'))
    mine = [l for l in F.LINES[n0:] if keep(l)]
    ref = [l for l in io.open(os.path.join(ROOT, 'data', 'dr4_wb1_power_full_trialmulti.txt'),
                              encoding='utf-8').read().split('\n') if keep(l)]
    bad = [k for k in range(max(len(mine), len(ref))) if k >= len(mine) or k >= len(ref) or mine[k] != ref[k]]
    check('gatefull', not bad and len(ref) > 0,
          f'G1 and G2 lines of the setting as DR4 (mock skies of r nested): {len(ref)} lines of '
          'data/dr4_wb1_power_full_trialmulti.txt against ' + f'{len(mine)} here: '
          + ('identical' if not bad else f'{len(bad)} differ, first {ref[bad[0]] if bad[0] < len(ref) else None!r} '
             f'vs {mine[bad[0]] if bad[0] < len(mine) else None!r}'))
    L1 = l1_lines(cfg, ctx, REF6, [(h, r) for h in cfg['hs'] for r in cfg['rs']], 'as DR4')
    g1 = SUMM.get(('G1', 'as DR4', 1.0))
    check('gatefull-L1', g1 is not None and abs(g1[2] - L1['omax']) < 1e-12 and (g1[0] == 'RESOLVING') == L1['ok'],
          f'this program\'s L1 (largest o {L1["omax"]:.4f}) against the reader\'s G1 ({g1[0] if g1 else None})')


# ------------------------------------------------------------ hand-made tests
def begin_attempt():
    """PREREG-DR4-WB1.md, Sections 9 and 12: the attempt file is written once the read's locks
    have opened (mark 3 and its gate, the tables, the queue gate, the data file's class,
    keys and hashes) and before anything of the pairs is computed. From here on a failure or
    an interruption appends one line to it and writes no result file of any kind (PREREG-DR4-WB1.md, Sections 9 (step 10) and 12);
    only a complete result is published"""
    att = RUN.get('attempt_path')
    if att is None:
        return
    rec = [f'program_sha256 {PROGRAM_SHA}', f'data_sha256 {RUN["data_sha256"]}', f'tables_sha256 {RUN["tables_sha256"]}',
           f'class {RUN["cls"]}']
    if RUN.get('resume'):
        # PREREG-DR4-WB1.md, Section 12: a resume compares every field of the attempt record (the
        # program, the data file, the tables as hashed now, the class; the queue gate has passed
        # again above), appends a line with the time (flush, fsync), and runs the step from its
        # start. A record that lacks a field is damaged: no way on, refused
        have = [l.rstrip('\r') for l in io.open(att, encoding='utf-8', newline='').read().split('\n')]
        heads = ('read attempt ', 'program_sha256 ', 'data_sha256 ', 'tables_sha256 ', 'class ', 'argv ')
        if not all(any(l.startswith(h_) for l in have) for h_ in heads):
            sys.exit('dr4_wb1_decide: --resume refused: the attempt record is incomplete (damaged); there is '
                     'no way on from it (PREREG-DR4-WB1.md, Section 12)')
        miss = [l for l in rec if l not in have]
        if miss:
            sys.exit(f'dr4_wb1_decide: --resume refused: the attempt file records other values ({miss})')
        with io.open(att, 'a', encoding='utf-8', newline='\n') as fo:
            fo.write(f'resumed {stamp()} argv {" ".join(sys.argv[1:])}\n')
            fo.flush()
            os.fsync(fo.fileno())
        out(f'attempt file {rel(att)}: resumed (program, data file, tables and class as recorded)')
    else:
        # written whole: a temporary file (flush, fsync), then an exclusive rename
        txt_ = '\n'.join([f'read attempt {stamp()}', *rec, f'argv {" ".join(sys.argv[1:])}']) + '\n'
        tmp = f'{att}.partial{os.getpid()}'
        with open(tmp, 'wb') as fo:
            fo.write(txt_.encode('utf-8'))
            fo.flush()
            os.fsync(fo.fileno())
        try:
            publish_exclusive(tmp, att)
        except FileExistsError:
            os.remove(tmp)
            sys.exit(f'dr4_wb1_decide: {att} was written by another run at the same time; nothing written')
    RUN['attempted'] = True
    if RUN['cls'] == 'rehearsal' and os.environ.get('WB1_DECIDE_REHEARSE_CRASH') == '1':
        raise RuntimeError('a crash injected after the attempt file (rehearsal only, a test of PREREG-DR4-WB1.md, Section 12)')
    out(f'attempt file {rel(att)} written (the locks are open)')


def attempt_note(att, what):
    """PREREG-DR4-WB1.md, Sections 9 (step 10) and 12: a failure or an interruption of the read appends ONE line to the attempt file
    (the time and what happened; flush, fsync) and nothing else: no result file, no rename"""
    what = ' '.join(str(what).split())[:400]
    with io.open(att, 'a', encoding='utf-8', newline='\n') as fo:
        fo.write(f'failed {stamp()} {what}\n')
        fo.flush()
        os.fsync(fo.fileno())


def read_failed(att, what):
    """PREREG-DR4-WB1.md, Sections 9 (step 10) and 12: the read did not complete: one line to the attempt file, the console lines printed,
    no result file of any kind; exit 1. If the read is never completed its outcome is FAILED (PREREG-DR4-WB1.md, Section 12)
    and the attempt file is its record"""
    attempt_note(att, what)
    out(f'THE READ DID NOT COMPLETE: {what}. One line appended to the attempt file {rel(att)}; no result file '
        'is written; resumable by the same call with --resume')
    if PRINT['quiet']:
        print('\n'.join(F.LINES), flush=True)
    sys.exit(1)


def attempt_history(att):
    """the resume lines and the failure lines of an attempt file, as printed in the complete result. A
    partial last line (no newline: a write cut by a kill) is not counted and is returned apart; a resume or
    failure line glued onto a cut line is counted under its own head and returned apart as glued"""
    parts = io.open(att, encoding='utf-8', newline='').read().split('\n')
    partial = parts[-1].rstrip('\r') if parts[-1] != '' else None
    res_, fail_, glued = [], [], []
    for l in (p_.rstrip('\r') for p_ in parts[:-1]):
        ms_ = list(re.finditer(r'(resumed|failed) \d{4}-\d\d-\d\d ', l))
        if not ms_:
            continue
        if ms_[0].start() > 0 or len(ms_) > 1:
            glued.append(l)
        for j_, m_ in enumerate(ms_):
            e_ = ms_[j_ + 1].start() if j_ + 1 < len(ms_) else len(l)
            (res_ if m_.group(1) == 'resumed' else fail_).append(l[m_.start():e_])
    return res_, fail_, partial, glued


def sandboxed(fn):
    """runs fn; the checks it adds are taken back (a test that provokes a failure)"""
    n = len(F.CHECKS)
    try:
        return fn()
    finally:
        del F.CHECKS[n:]


def exits(fn):
    """True if fn stops the run (sys.exit), with its checks taken back"""
    n = len(F.CHECKS)
    try:
        fn()
        return False
    except SystemExit:
        return True
    finally:
        del F.CHECKS[n:]


def with_cls(cls, fn):
    keep = RUN['cls']
    RUN['cls'] = cls
    try:
        return fn()
    finally:
        RUN['cls'] = keep


def hand_tests(tdir):
    def rd(w, T, tq=(1, 1, 1), t4=1.0):
        return dict(word=w, T=T, Tq=np.array(tq, float), T4=t4)
    L, N = 'LIKE THE LAW', 'LIKE NEWTON'
    cases = [
        ([rd(L, 30)]*4, 'DETECTION', 'DETECTION'), ([rd(L, 12)]*4, 'DETECTION', None),
        ([rd(L, 12)]*4, 'SUPPORT', 'SUPPORT'), ([rd(L, 30)]*4, 'SUPPORT', 'SUPPORT'),
        ([rd(L, 12)]*3 + [rd(L, 9)], 'SUPPORT', None),
        ([rd(L, 30)]*3 + [rd(L, 30, tq=(1, -1, 1))], 'DETECTION', None),
        ([rd(L, 30, t4=-1)]*4, 'DETECTION', None),
        ([rd(N, -12, (-1, -1, -1), -1)]*4, 'DETECTION', 'LIMIT'),
        ([rd(N, -12, (-1, 1, -1), -1)]*4, 'DETECTION', None),
        ([rd(N, -12, (-1, -1, -1), 1)]*4, 'SUPPORT', None),
        ([rd(L, 30)]*3 + [rd('UNDECIDED', 30)], 'DETECTION', None), ([rd('LIKE NEITHER', 30)]*4, 'DETECTION', None)]
    bad = [i for i, (rs, up, want) in enumerate(cases) if candidate(rs, up) != want]
    check('t-letters', not bad, f'{len(cases)} cases of the candidate letter' + (f'; failed {bad}' if bad else ''))
    wc = [((0.06, 0.0, 0.5, 0.5), N), ((0.0, 0.06, 0.5, 0.5), L), ((0.0, 0.06, 0.005, 0.5), 'LIKE NEITHER'),
          ((0.06, 0.0, 0.5, 0.005), 'LIKE NEITHER'), ((0.005, 0.009, 0.5, 0.5), 'LIKE NEITHER'),
          ((0.03, 0.0, 0.5, 0.5), 'UNDECIDED'), ((0.05, 0.01, 0.5, 0.01), N), ((0.01, 0.05, 0.01, 0.5), L)]
    badw = [a for a, b in wc if word(*a) != b]
    check('t-words', not badw, f'{len(wc)} cases of the words with the caps' + (f'; failed {badw}' if badw else ''))
    t4ok = 'list: q\ntest4_csv_sha256: abc\n'
    cc = [('DETECTION', 'supporting', 6), ('DETECTION', 'silent', 6), ('DETECTION', 'contradicting', 6),
          ('DETECTION', 'NONE (check failed: G3)', 6), ('SUPPORT', 'silent', 3), ('SUPPORT', 'contradicting', 3),
          ('LIMIT', None, -3), (None, None, 0)]
    badc = []

    def rh(letter, side_word=None, binds=None, cand=None):
        binds = side_binds_in_force() if binds is None else binds
        sg = letter if letter != 'SUPPORT' else None
        sw0 = letter_word(letter) if (side_word is None and letter) else side_word
        return dict(letter=side_holds(letter, sw0, binds), candidate=cand or letter,
                    signed=side_holds(sg, sw0, binds), signed_candidate=sg, letter_unbound=letter,
                    signed_unbound=sg, side_word=sw0, side_binds=binds, clauses_form=clauses_form(), boot_form=boot_form(), list='q', test4_csv_sha256='abc',
                    inputs={}, list_sha256='L')
    for letter, t4, want in cc:
        Rh = rh(letter)
        txt = (t4ok + f'outcome: {t4}\n') if t4 else None
        Rc = sandboxed(lambda: cells(None, R=Rh, rsha='r', test4_text=txt, test4_sha='t'))
        if Rc['cell'] != want or Rc['test4_beside'] != t4:
            badc.append((letter, t4, Rc['cell']))
    # PREREG-DR4-WB1.md, Section 7: the side reading binds a letter of a direction whose switch is on
    sc_ = [('DETECTION', L, dict(upward=True, limit=False), 'DETECTION', 6),
           ('DETECTION', 'LIKE NEITHER', dict(upward=True, limit=False), None, 0),
           ('DETECTION', 'UNDECIDED', dict(upward=False, limit=True), 'DETECTION', 6),
           ('SUPPORT', N, dict(upward=True, limit=True), None, 0),
           ('SUPPORT', L, dict(upward=True, limit=True), 'SUPPORT', 3),
           ('LIMIT', N, dict(upward=False, limit=True), 'LIMIT', -3),
           ('LIMIT', 'UNDECIDED', dict(upward=False, limit=True), None, 0),
           ('LIMIT', L, dict(upward=True, limit=False), 'LIMIT', -3),
           (None, L, dict(upward=True, limit=True), None, 0)]
    bads = [(l_, s_, b_) for l_, s_, b_, wl, wc_ in sc_
            if side_holds(l_, s_, b_) != wl or cell_of(l_, s_, b_) != wc_]
    keep_sb = dict(SIDE_BINDS)
    for l_, s_, b_, wl, wc_ in sc_:
        SIDE_BINDS.update(b_)
        try:
            Rh = rh(l_, side_word=s_, binds=dict(b_))
            txt = (t4ok + 'outcome: silent\n') if l_ in ('DETECTION', 'SUPPORT') else None
            Rc = sandboxed(lambda: cells(None, R=Rh, rsha='r', test4_text=txt, test4_sha='t'))
            if Rc['cell'] != wc_:
                bads.append(('cells', l_, s_, b_, Rc['cell']))
            # a read made under other switches is refused
            if not exits(lambda: cells(None, R=dict(Rh, side_binds={k: not v for k, v in b_.items()}), rsha='r',
                                       test4_text=txt, test4_sha='t')):
                bads.append(('switches', l_, s_, b_))
        finally:
            SIDE_BINDS.clear()
            SIDE_BINDS.update(keep_sb)
    check('t-side-binds', not bads, f'{len(sc_)} cases of the letter and the cell with the side reading binding '
          '(PREREG-DR4-WB1.md, Sections 7 and 10), through side_holds, cell_of and cells; a read of other switches is refused by cells'
          + (f'; failed {bads}' if bads else ''))
    if any(v not in (True, False) for v in SIDE_BINDS.values()):
        import subprocess
        pu = subprocess.run([sys.executable, '-X', 'utf8', os.path.abspath(__file__), 'cells'], cwd=ROOT,
                            capture_output=True, text=True, encoding='utf-8', errors='replace', env=ENV0)
        check('t-side-unset-real', pu.returncode != 0 and 'unset' in pu.stderr,
              'with a switch of the side reading unset, a call of class real is refused before anything is read '
              'or written (PREREG-DR4-WB1.md, Sections 7 and 10)')
    # PREREG-DR4-WB1.md, Section 7: the two forms of the sign clauses
    up_off = [rd(L, 30)]*3 + [rd(L, 30, tq=(1, -1, 1))]
    dn_off = [rd(N, -12, (-1, -1, -1), -1)]*3 + [rd(N, -12, (-1, -1, -1), 1)]
    cf = [(candidate_form(up_off, 'DETECTION', 'sky'), None), (candidate_form(up_off, 'DETECTION', 'half'), 'DETECTION'),
          (candidate_form(dn_off, 'DETECTION', 'sky'), None), (candidate_form(dn_off, 'DETECTION', 'half'), 'LIMIT'),
          (candidate_form([rd(L, 30)]*4, 'DETECTION', 'half'), 'DETECTION'),
          (candidate_form([rd(L, 12)]*4, 'DETECTION', 'half'), None)]
    c0 = dict(DETECTION=1000, SUPPORT=1000, LIMIT=0, DETECTION_T=1900, SUPPORT_T=1950, LIMIT_T=1900, up_q=999, dn_q=1000)
    bh = [(boot_holds('DETECTION', c0, 1900, 2000, 'half'), False),
          (boot_holds('DETECTION', dict(c0, up_q=1000), 1900, 2000, 'half'), True),
          (boot_holds('DETECTION', dict(c0, DETECTION_T=1899, up_q=2000), 1900, 2000, 'half'), False),
          (boot_holds('LIMIT', c0, 1900, 2000, 'half'), True),
          (boot_holds('LIMIT', dict(c0, dn_q=999), 1900, 2000, 'half'), False),
          (boot_holds('DETECTION', c0, 1900, 2000, 'sky'), SW['clauses'] == 'outside'),
          (boot_holds('LIMIT', dict(c0, dn_q=0), 1900, 2000, 'sky'), SW['clauses'] == 'outside')]
    badf = [i for i, (x, y) in enumerate(cf) if x != y] + [10 + i for i, (x, y) in enumerate(bh) if x != y]
    check('t-clauses-form', not badf and clauses_form() in ('sky', 'half'),
          f'{len(cf)} candidates and {len(bh)} bootstrap cases in the two forms of the sign clauses (on the sky; in at '
          'least half of the resamples, word and threshold on the sky and in 1,900 of 2,000): a sky whose clauses fail '
          'on it has no candidate in the form sky and one in the form half; 999 of 2,000 resamples fail the form '
          'half, 1,000 hold it (PREREG-DR4-WB1.md, Section 7)' + (f'; failed {badf}' if badf else ''))
    Rh = rh('DETECTION')
    miss = exits(lambda: cells(argparse.Namespace(test4=os.path.join(tdir, 'absent.txt')), R=Rh, rsha='r'))
    wrong = exits(lambda: cells(None, R=dict(Rh, test4_csv_sha256='xyz'), rsha='r',
                                test4_text=t4ok + 'outcome: silent\n', test4_sha='t'))
    check('t-cells', not badc and miss and wrong,
          f'{len(cc)} cases of the cells (PREREG-DR4-WB1.md, Section 7: DETECTION +6, SUPPORT +3, LIMIT -3, Test 4 beside and moving '
          'no cell, NONE accepted); a missing Test 4 file and one failing its hash check stop cells'
          + (f'; failed {badc}' if badc else ''))
    wr = [({1: [0.005, 0.009], 2: [0.5, 0.5]}, [1]), ({1: [0.005, 0.02], 2: [0.009, 0.5]}, []), ({1: [0.01, 0.0]}, [])]
    check('t-widerule', all(wide_rule(x) == y for x, y in wr), f'{len(wr)} cases of the wide-bin rule')
    good = 'list: q\ntest4_csv_sha256: abc\ntables_sha256: t\nprogram_sha256: p\n'
    t4c = [(good + 'outcome: silent\nbeside: supporting\n', 'silent'),
           (good + 'outcome: silent\noutcome: supporting\n', None),
           (good + 'outcome: NONE (check failed: G3)\n', 'NONE (check failed: G3)'),
           (good + 'outcome: maybe\n', None),
           (good + 'outcome: FAILED (the Test 4 read was interrupted)\n', 'FAILED (the Test 4 read was interrupted)'),
           (good.replace('abc', 'xyz') + 'outcome: silent\n', None),
           (good.replace('list: q', 'list: f') + 'outcome: silent\n', None),
           (good + 'beside: supporting\n', None),
           (good.replace('test4_csv_sha256', 'pairs_sha256') + 'outcome: silent\n', None)]
    check('t-test4-file', all(parse_test4(t, 'abc', 'q')[0] == w for t, w in t4c),
          f'{len(t4c)} Test 4 outcome files (good; two outcome lines; NONE accepted; another word; another test4_csv_sha256; another '
          'list; a word only beside; the old pairs_sha256 line instead of test4_csv_sha256)')
    # ends by value on the fine grid's order
    cfg = cfg_of('h')
    box = (FC_LO0, FC_HI0)
    axes = axes_of(cfg, box)
    vals = axes['fc']
    post = {f'fpm{q}': np.zeros((1, len(axes['fpm']))) for q in CLEAN}
    post.update({f'sq{q}': np.zeros((1, 4)) for q in CLEAN})
    post.update(ws=np.zeros((1, len(axes['ws']))), kw=np.full((1, 4), 0.25),      # WB3: the axis lengths of the grids
                w=np.full((1, len(axes['w'])), 1./len(axes['w'])))
    fc = np.zeros((1, len(vals)))
    fc[0, int(np.argmax(vals))] = 0.9
    s1 = stop_set(dict(post, fc=fc), axes, 0)
    fc2 = np.zeros((1, len(vals)))
    fc2[0, len(vals) - 1] = 0.9                  # the LAST element is 0.30 on the fine grid
    s2 = stop_set(dict(post, fc=fc2), axes, 0)
    check('t-ends-by-value', vals[-1] != max(vals) and ('fc', None, 'high') in s1 and ('fc', None, 'high') not in s2,
          f'the box in the order of the fine grid {vals}: 0.9 on 0.35 fires the upper end, 0.9 on the last '
          f'element ({vals[-1]:g}) does not')
    # the floor, passed explicitly
    axes0 = axes_of(cfg, (0.0, 0.45))
    p0 = dict(post, fc=np.zeros((1, len(axes0['fc']))))
    p0['fc'][0, int(np.argmin(axes0['fc']))] = 0.9
    check('t-floor', ('fc', None, 'low') not in stop_set(p0, axes0, 0)
          and not any(k == 'fc_low' for k, _ in edge_clauses(p0, axes0)),
          'a grown box with lower end 0: neither the posterior STOP nor the edge rule fires on it')
    # PREREG-DR4-WB1.md, Section 12: a failed check, or a missing field, blocks the gate
    gB1 = gate_path('B1')

    def inj():
        F.CHECKS.append(('t-injected', False))
        return write_gate('B1', 'x', 'y', 'z', [])
    w1 = sandboxed(inj)
    w2 = sandboxed(lambda: write_gate('B1', None, 'y', 'z', []))
    w3 = sandboxed(lambda: write_gate('B1', 'x', 'y', None, []))
    g_none = gate_reads_ok(gB1, 'B1', None, None, rehearsal=True)[0]
    check('t-failed-check-blocks', not w1 and not w2 and not w3 and not os.path.exists(gB1) and not g_none,
          'no gate file with a failed check (3), with a missing list SHA-256 or result SHA-256 (PREREG-DR4-WB1.md, Section 12); a gate '
          'check expecting a missing value fails (PREREG-DR4-WB1.md, Section 12)')
    # the audit of PREREG-DR4-WB1.md, Section 4 (no close-bin evidence)
    pz = dict(nodes={(0, 0): dict(shared=np.log(np.full((2, 1, 2), 0.25)), cond={0: np.zeros((2, 2, 1, 1, 2))})},
              pjoint={(0, 0): 1.0})
    pz['nodes'][(0, 0)]['cond'][0][:] = np.log(0.5)
    clean_ = a4_audit(dict(posterior={(1, 'n', 'A', 0.0): pz}))
    inj1 = a4_audit(dict(posterior={(1, 'n', 'A', 0.0): dict(pz, lz=-3.0)}))
    inj2 = a4_audit(dict(posterior={(1, 'n', 'A', 0.0): dict(pz, pjoint={(0, 0): 0.7})}))
    inj3 = a4_audit(dict(gof={}, extra=dict(loglik=1.0)))
    check('t-evidence-audit', not clean_ and inj1 and inj2 and inj3,
          'the audit passes a normalized posterior and finds an injected lz, an unnormalized joint '
          'posterior and a log-likelihood key')
    # resolve words
    f_ = dict(L1=True, LIMIT=True, DETECTION=True, SUPPORT=True)
    r1 = resolve_words(f_, dict(f_), ['DETECTION'])
    r2 = resolve_words(f_, dict(f_, DETECTION=False), ['DETECTION'])
    r3 = resolve_words(dict(f_, L1=False), dict(f_), ['L1'])
    e2, up2 = a5_eligible(r2, True)
    check('t-resolve', r1['DETECTION'] and not r2['DETECTION'] and not r3['L1'] and up2 == 'SUPPORT' and e2,
          'agreement keeps the word; disagreement vetoes the letter or L1; a vetoed DETECTION makes SUPPORT the letter')
    # PREREG-DR4-WB1.md, Section 6: resolve on a failed repeat, on runs that differ in their inputs
    A = dict(kind='mark2', base=SEED['mark2'], repeat=False, verdict='NEAR', near=['LIMIT'], words=dict(f_),
             checks=[('x', True)], inputs=dict(program='p', tables='t', candidates='c', b1='b', manifest_A='m',
                                               first='a'),
             list_sha256='L', manifest_A='m', cfg={'list': 'f'}, rw=dict(SUPPORT=dict(near=False)), stop_ok=True,
             meta={})
    B = dict(A, base=SEED['mark2'] + REPEAT_OFFSET, repeat=True, verdict='PASS')
    ok_ = sandboxed(lambda: resolve_core('mark2', A, 'a', B, 'b'))
    fl1 = sandboxed(lambda: resolve_core('mark2', A, 'a', dict(B, checks=[('y', False)]), 'b'))
    fl2 = sandboxed(lambda: resolve_core('mark2', A, 'a', dict(B, verdict='FAIL'), 'b'))
    fl3 = sandboxed(lambda: resolve_core('mark2', A, 'a', dict(B, inputs=dict(B['inputs'], tables='t2')), 'b'))
    A3 = dict(A, kind='mark3', base=SEED['mark3'])
    B3 = dict(A3, base=SEED['mark3'] + REPEAT_OFFSET, repeat=True, verdict='PASS')
    fl4 = sandboxed(lambda: resolve_core('mark3', A3, 'a', dict(B3, inputs=dict(B3['inputs'], b1='b2')), 'b'))
    fl5 = sandboxed(lambda: resolve_core('mark2', A, 'a', dict(B, inputs=dict(B['inputs'], first='other')), 'b'))
    check('t-resolve-inputs', ok_.get('status') is None and ok_['verdict'] == 'PASS'
          and ok_['inputs']['tables'] == 't' and ok_['gates'][0]['kind'] == 'mark2'
          and all(str(x.get('status', '')).startswith('FAILED') and x.get('verdict') is None and not x.get('gates')
                  for x in (fl1, fl2, fl3, fl4, fl5)),
          'resolve FAILS (no verdict, no gate) on a repeat with a failed check, a repeat FAIL, other tables, '
          'another b1 result (PREREG-DR4-WB1.md, Section 6), a repeat naming another first run (PREREG-DR4-WB1.md, Section 6); a clean pair resolves, carries '
          'the tables hash on to b1 and requests the gate of mark 2 (PREREG-DR4-WB1.md, Section 6)')
    nr = [mark3_near(False, dict(LIMIT=False, DETECTION=True, SUPPORT=True), 'DETECTION'),
          mark3_near(False, dict(LIMIT=False, DETECTION=False, SUPPORT=True), 'DETECTION'),
          mark3_near(False, dict(LIMIT=False, DETECTION=False, SUPPORT=True), 'SUPPORT')]
    check('t-near-support', nr == [['DETECTION', 'SUPPORT'], [], ['SUPPORT']],
          f'SUPPORT is near when it is, or may become, the letter in force (PREREG-DR4-WB1.md, Section 6): {nr}')
    # PREREG-DR4-WB1.md, Sections 9, 10: gates of the right kind and class; results of the right class
    gp = os.path.join(tdir, 'thand_gate.txt')

    def gate(lines):
        with io.open(gp, 'w', encoding='utf-8', newline='\n') as fo:
            fo.write('\n'.join(lines) + '\n')
    gate(['kind: B1', MARK, 'list: f', 'list_sha256: a', 'manifest_sha256: b', 'PASS'])
    g1 = gate_reads_ok(gp, 'mark3', 'a', 'b', rehearsal=True)[0]
    gate(['kind: mark3', MARK, 'list: f', 'list_sha256: a', 'manifest_sha256: b', 'PASS'])
    g2 = gate_reads_ok(gp, 'mark3', 'a', 'b', rehearsal=True)[0]
    g3 = gate_reads_ok(gp, 'mark3', 'a', 'b', rehearsal=False)[0]
    g4 = gate_reads_ok(gp, 'mark3', 'a', 'other manifest', rehearsal=True)[0]
    gate(['kind: mark3', 'list: q', 'list_sha256: a', 'manifest_sha256: b', 'PASS'])
    g5 = gate_reads_ok(gp, 'mark3', 'a', 'b', rehearsal=False)[0]
    g6 = gate_reads_ok(gp, 'mark3', 'a', 'b', rehearsal=True)[0]
    os.remove(gp)
    pp = os.path.join(tdir, 'thand_res.pkl')
    with open(pp, 'wb') as fo:
        pickle.dump(dict(kind='mark3', cls='rehearsal', status='OK'), fo)
    ref1 = with_cls('real', lambda: exits(lambda: load_input(pp, ('mark3',))))
    with open(pp, 'wb') as fo:
        pickle.dump(dict(kind='mark3', cls='rehearsal', status='FAILED (x)'), fo)
    ref2 = exits(lambda: load_input(pp, ('mark3',)))
    with open(pp, 'wb') as fo:
        pickle.dump(dict(kind='mark3', cls='rehearsal', status='OK', program='another program'), fo)
    ref3 = exits(lambda: load_input(pp, ('mark3',)))
    with open(pp, 'wb') as fo:
        pickle.dump(cfg_stamp(dict(kind='mark3', cls='rehearsal', status='OK', program=PROGRAM_SHA)), fo)
    ref4 = not exits(lambda: load_input(pp, ('mark3',)))
    with open(pp, 'wb') as fo:          # WB2 mode: a result of another configuration is refused
        pickle.dump(dict(kind='mark3', cls='rehearsal', status='OK', program=PROGRAM_SHA,
                         configuration_sha256='another configuration'), fo)
    ref5 = WB2_ID or exits(lambda: load_input(pp, ('mark3',)))
    os.remove(pp)
    check('t-identity-inputs', (not g1) and g2 and (not g3) and (not g4) and g5 and (not g6) and ref1 and ref2
          and ref3 and ref4 and ref5,
          'a gate of the other kind, of the other class (marker) or naming another manifest is refused; a '
          'real run refuses a rehearsal result; a FAILED result is refused; a result of another program is '
          'refused, one of this program read (PREREG-DR4-WB1.md, Section 12)')
    # the classes of the program, no rule of the registration: the class of the data file, and the real names
    npz = os.path.join(tdir, 'thand_data.npz')
    cnt0 = np.zeros((4, 4, 20, 6), np.int64)

    def data_of(cls):
        if os.path.exists(npz):
            os.remove(npz)
        h64 = sha256_text('x')
        m = dict(list='q' if cls == 'real' else 'f', candidate_list='v4', list_sha256=h64, manifest_A=h64,
                 manifest_B1=h64, pairs_csv_sha256=h64, which='B1', gate_mark2_sha256=h64)
        if cls:
            m['class'] = cls
        if cls == 'rehearsal':
            m['marker'] = MARK
        np.savez(npz, counts=cnt0, pairs=np.zeros((0, 4), np.int64), meta=np.array(json.dumps(m)))
        with io.open(npz[:-4] + '_status.txt', 'w', encoding='utf-8', newline='\n') as fo:
            fo.write(f'status: DONE\nclass: {cls}\nnpz_sha256: {sha256_file(npz)}\npairs_csv_sha256: {h64}\n')
    data_of('real')
    d1 = exits(lambda: load_data(npz))
    d2 = with_cls('real', lambda: not exits(lambda: load_data(npz)))
    data_of('rehearsal')
    d3 = with_cls('real', lambda: exits(lambda: load_data(npz)))
    d4 = not exits(lambda: load_data(npz))
    data_of(None)
    d5 = exits(lambda: load_data(npz)) and with_cls('real', lambda: exits(lambda: load_data(npz)))
    os.remove(npz)
    os.remove(npz[:-4] + '_status.txt')
    names = [GATE_B1, GATE_MARK3, GATE_MARK2, os.path.join(DATA_DIR, PREFIX['real'] + 'read_attempt_' + '0' * 64 + '.txt'), os.path.join(DATA_DIR, PREFIX['real'] + 'read.pkl'),
             os.path.join(DATA_DIR, PREFIX['real'] + 'read_attempt.txt'),
             os.path.join(DATA_DIR, PREFIX['real'] + 'work_0123456789abcdef', 'ref_h674_rn_d0.pkl')]
    n1 = all(is_real_name(p) for p in names) and not is_real_name(os.path.join(DATA_DIR, PREFIX['rehearsal'] + 'x.txt'))
    n2 = all(with_cls(c, lambda: exits(lambda: guard_write(p))) for c in ('rehearsal', 'trial') for p in names)
    check('t-data-class-names', d1 and d2 and d3 and d4 and d5 and n1 and n2,
          'a real-class data file is refused by class rehearsal and read by class real; a rehearsal-class '
          'file is refused by class real; a file without a class is refused by both; classes rehearsal and '
          'trial cannot write a real gate, result, attempt file or work directory (the classes of the program, no rule of the registration)')
    # the classes of the program, no rule of the registration: overrides
    ns = argparse.Namespace(**{k: None for k in OVERRIDE_KEYS}, alias=False)
    ns2 = argparse.Namespace(**dict(vars(ns), nboot=20))
    ns3 = argparse.Namespace(**dict(vars(ns), hs='674'))
    check('t-overrides', overrides_given(ns) == [] and overrides_given(ns2) == ['nboot']
          and overrides_given(ns3) == ['hs'], 'an override is detected (refused outside class rehearsal)')
    # PREREG-DR4-WB1.md, Section 4: the edge rule; every clause but the f_c box is a STOP
    axj = dict(axes, fpm=list(FPM_REAL), ws=[0.0, 0.045, 0.10, 0.20], w=[0.10, 0.15, 0.20])   # WB3: the test's own axes
    pj = dict(post, fc=np.zeros((1, len(vals))), ws=np.zeros((1, 4)), w=np.full((1, 3), 1/3.))
    for q in CLEAN:
        pj[f'fpm{q}'] = np.zeros((1, len(FPM_REAL)))      # WB4: the length of the grid
        pj[f'fpm{q}'][0, len(FPM_REAL) - 1] = 0.9        # all on the highest factor alone
    e1 = {k for k, _ in edge_clauses(pj, axj)}
    e2 = {k for k, _ in edge_clauses(dict(pj, ws=np.array([[0.1, 0.1, 0.2, 0.6]])), axj)}
    plow = dict(pj, ws=np.array([[0.9, 0.1, 0.0, 0.0]]))     # the corner of least noise (PREREG-DR4-WB1.md, Section 4)
    for q in CLEAN:
        plow[f'fpm{q}'] = np.zeros((1, len(FPM_REAL)))
        plow[f'fpm{q}'][0, 0] = 0.9
    e3 = {k for k, _ in edge_clauses(plow, axj)}
    e4 = {k for k, _ in edge_clauses(dict(pj, w=np.array([[0.6, 0.3, 0.1]])), axj)}
    e5 = {k for k, _ in edge_clauses(dict(pj, kw=np.array([[0.0, 0.1, 0.3, 0.6]])), axj)}
    pfc = np.zeros((1, len(vals)))
    pfc[0, int(np.argmax(vals))] = 0.3
    e6 = {k for k, _ in edge_clauses(dict(pj, fc=pfc), axj)}
    check('t-edge-rule', not (e1 & set(STOP_KINDS)) and e2 == {'ws_stop'} and not (e3 & set(STOP_KINDS))
          and e4 == {'w_stop'} and e5 == {'kw_stop'} and e6 == {'fc_high'}
          and set(STOP_KINDS) == {'ws_stop', 'w_stop', 'sq_stop', 'kw_stop'},
          f'all mass on the highest of {FPM_WORD} noise factors: no clause {sorted(e1)}; highest second width '
          f'{sorted(e2)}; mass on the corner of least noise no longer stops {sorted(e3)} (PREREG-DR4-WB1.md, Section 4); weight end '
          f'{sorted(e4)}; companion scale end {sorted(e5)}: each a STOP kind; the f_c box end only grows the '
          f'box {sorted(e6)} (PREREG-DR4-WB1.md, Section 4)')
    # the stored detail of a stop: the end and the share
    dk = edge_clauses_detail(dict(pj, kw=np.array([[0.0, 0.1, 0.3, 0.6]])), axj)
    dl = edge_clauses_detail(dict(pj, kw=np.array([[0.7, 0.1, 0.1, 0.1]])), axj)
    dw = edge_clauses_detail(dict(pj, ws=np.array([[0.1, 0.1, 0.2, 0.6]])), axj)
    k1 = [x for x in dk if x['kind'] == 'kw_stop']
    k2 = [x for x in dl if x['kind'] == 'kw_stop']
    w1 = [x for x in dw if x['kind'] == 'ws_stop']
    same = all([(x['kind'], x['text']) for x in edge_clauses_detail(pp_, axj)] == edge_clauses(pp_, axj)
               for pp_ in (pj, plow, dict(pj, w=np.array([[0.6, 0.3, 0.1]]))))
    check('t-edge-detail', len(k1) == 1 and k1[0]['end'] == 'high' and abs(k1[0]['value'] - max(axj['kw'])) < 1e-12
          and abs(k1[0]['share'] - 0.6) < 1e-12 and len(k2) == 1 and k2[0]['end'] == 'low'
          and abs(k2[0]['value'] - min(axj['kw'])) < 1e-12 and abs(k2[0]['share'] - 0.7) < 1e-12
          and len(w1) == 1 and w1[0]['end'] == 'high' and abs(w1[0]['share'] - 0.6) < 1e-12 and same,
          'the detail of a stop of the edge rule: the clause, the axis, the end that fired (by value) and the posterior '
          'share on it, for both ends of the companion motion scale and for the second width; the clauses and their '
          'texts are those of the rule (stored for every stopped sky of the error-rate trial)')
    # the grids and the units each table set declares
    cq_, ck_, ch_, cfk_ = cfg_of('q'), cfg_of('k'), cfg_of('h'), cfg_of('fk')
    gs_ok = (tuple(cq_['kwgrid']) == KW_REAL == tuple(ck_['kwgrid']) and len(KW_REAL) == (6 if WB3_ID else 7)
             and (WB3_ID or (tuple(cq_['wsgrid']) == (0.0, 0.045, 0.10, 0.20, 0.30, 0.45) and tuple(cq_['weights']) == (0.20,)
                             and tag_of(cq_, 730, 0.20, 'n', 31) == ('wb3q730w20rnp31' if WB4_ID else 'wb4q730w20rnp31')
                             and len(FPM_REAL) == (12 if WB4_ID else 14)))      # WB3 grids and tags (WB4: fourteen factors)
             and tuple(ch_['kwgrid']) == KW_VALUES == tuple(cfg_of('f', True)['kwgrid']) and len(KW_VALUES) == 4
             and tuple(ck_['fpmgrid']) == FPM_REAL and tuple(ck_['rs']) == ('n',) and tuple(ck_['hs']) == (674, 730)
             and tuple(cq_['rs']) == ('n',) and tuple(ch_['rs']) == ('n', '0', '1')
             and tuple(cfk_['rs']) == ('n',) and cfk_['list'] == 'f' and 'k' in R_FORMAT_LISTS and 'k' in QLOGS
             and tag_of(ck_, 674, 0.15, 'n', 31) == 'wb1k674w15rnp31'
             and axes_of(ck_, (FC_LO0, FC_HI0))['kw'] == list(KW_REAL))
    check('t-set-grids', gs_ok, 'the companion motion scale has six nodes (0.25 to 1.4) in the sets q and k and four in '
          'f, g, h; the set k declares the two nested units (both boost tables, rho nested) and the ' + FPM_WORD + ' noise '
          'factors; q and h six units; the stand-in fk reads the tables of f with the units of k')
    # the three forms of the bootstrap requirement
    cb = dict(DETECTION=0, SUPPORT=0, LIMIT=0, DETECTION_T=1600, SUPPORT_T=1899, LIMIT_T=1900, up_q=2000, dn_q=2000,
              sgn_up=1900, sgn_dn=1899)
    bfc = [(boot_form_holds('LIMIT', cb, 2000, 'A', 'sky'), True), (boot_form_holds('SUPPORT', cb, 2000, 'A', 'sky'), False),
           (boot_form_holds('DETECTION', cb, 2000, 'B', 'sky'), True),
           (boot_form_holds('DETECTION', dict(cb, DETECTION_T=1599), 2000, 'B', 'sky'), False),
           (boot_form_holds('SUPPORT', cb, 2000, 'C', 'sky'), True), (boot_form_holds('LIMIT', cb, 2000, 'C', 'sky'), False),
           (boot_form_holds('DETECTION', dict(cb, DETECTION_T=0), 2000, 'C', 'sky'), True),
           (boot_form_holds('SUPPORT', dict(cb, SUPPORT_T=95, sgn_up=95), 100, 'A', 'sky'), True),
           (boot_form_holds('SUPPORT', dict(cb, SUPPORT_T=80, sgn_up=94), 100, 'B', 'sky'), True),
           (boot_form_holds('SUPPORT', dict(cb, SUPPORT_T=100, sgn_up=94), 100, 'C', 'sky'), False)]
    badb = [i for i, (x, y) in enumerate(bfc) if x != y]
    keep_bf = BOOT_FORM
    unset_msgs = []
    try:
        globals()['BOOT_FORM'] = None
        u0 = real_unset()
        d0 = boot_form()
        globals()['BOOT_FORM'] = 'C'
        u1 = real_unset()
        d1 = boot_form()
    finally:
        globals()['BOOT_FORM'] = keep_bf
    # the companion motion scale of a setting by value; the forms of the sign clauses and of the bootstrap together
    fake = {a_: dict(ff=0, kw=2, ws=1, node={q: (0, min(q, 3)) for q in ALLQ}) for a_ in (0.0, 1.0)}
    sv = []
    for cfg_, want in ((cfg_of('k'), list(KW_REAL).index(0.5)), (cfg_of('h'), 2),      # WB3: 0.5 is node 0 of its grid
                       (dict(cfg_of('k'), kwgrid=(0.1, 0.25, 0.35, 0.5, 0.7)), 3)):
        nd_ = setting_nodes_v(cfg_, fake, 'as DR4', 0.0)[0]
        sv.append(nd_['kw'] == want and abs(cfg_['kwgrid'][nd_['kw']] - KW_ASDR4) < 1e-12)
    off = exits(lambda: setting_nodes_v(cfg_of('k'), {a_: dict(fake[a_], kw=3) for a_ in fake}, 'as DR4', 0.0))
    keep_cf = CLAUSES_FORM
    cons = []
    try:
        for cf_, bf_, want in (('sky', 'B', True), ('half', 'A', True), ('half', 'B', False), ('half', 'C', False),
                               ('sky', 'C', True)):
            globals()['CLAUSES_FORM'], globals()['BOOT_FORM'] = cf_, bf_
            cons.append(forms_consistent() == want)
    finally:
        globals()['CLAUSES_FORM'], globals()['BOOT_FORM'] = keep_cf, keep_bf
    check('t-kw-by-value', all(sv) and off and all(cons),
          'the companion motion scale of the setting "as DR4" is placed by its value 0.5 on every grid (the four-node, the '
          'six-node and a grid where 0.5 has another index), and a setting off 0.5 stops the run; the form "half" of the '
          'sign clauses is refused with the bootstrap forms B and C (PREREG-DR4-WB1.md, Sections 6 and 7)')
    check('t-boot-forms', not badb and d0 == 'A' and d1 == 'C' and any('BOOT_FORM' in x for x in u0)
          and not any('BOOT_FORM' in x for x in u1),
          f'{len(bfc)} cases of the three bootstrap forms (A: word and threshold in 95 per cent of the resamples; B: in '
          '80 per cent; C: T of the sign in every read in 95 per cent, word and threshold on the sky): 1,900 of 2,000 '
          'holds A and C, 1,899 does not; 1,600 holds B, 1,599 does not; unset, a trial or rehearsal judges by A and '
          'class real refuses (PREREG-DR4-WB1.md, Section 7)' + (f'; failed {badb}' if badb else ''))
    # the fast route: two deciding readings on q, form C, the switches on, the other readings after the letter
    fr = (tuple(cfg_of('q')['rs']) == ('n',) and SET_UNITS['q'] == ('n',) and OTHER_RS == ('0', '1')
          and BOOT_FORM == 'C' and boot_form() == 'C' and CLAUSES_FORM == 'sky' and forms_consistent()
          and side_binds_in_force() == dict(upward=True, limit=True) and real_unset() == [])
    o_abs = exits(lambda: others(argparse.Namespace(read=os.path.join(tdir, 'absent_read.pkl'), mark3=None,
                                                    data=None, pairs=None, nref=20)))
    check('t-fast-route', fr and o_abs, 'the real set q decides on two readings (rho nested, both boost tables); the '
          'bootstrap form C is set, the sign clauses on the sky, both switches of the side reading ON, nothing a real '
          'run needs is unset; the mode of the other readings refuses to run before the result of the read exists')
    def esky(k, a, wrong_up=False, wrong_tr=False):
        L_ = ('DETECTION' if a == 0.0 else 'LIMIT')
        d_ = dict(k=k, status='read', stopped_by=[], DETECTION=False, SUPPORT=False, LIMIT=False,
                  side_word=('LIKE THE LAW' if a else 'LIKE NEWTON') if not wrong_up else letter_word(L_))
        if wrong_up or wrong_tr:
            d_[L_] = True
        return d_
    def eset(nw_n, nw_c1=0, nw_c08=0, drop=None):
        r_ = {'N-ecc': [esky(k, 0.0, k < nw_n) for k in range(50)],
              'CT1-ecc': [esky(k, 1.0, k < nw_c1) for k in range(50)],
              'CT08-ecc': [esky(k, 0.8, k < nw_c08, wrong_tr=k < 10) for k in range(50)]}
        if drop:
            r_.pop(drop)
        return r_
    nl = len(F.LINES)
    ev = [rates_ecc_verdict(eset(5)), rates_ecc_verdict(eset(6)), rates_ecc_verdict(eset(0, nw_c08=6)),
          rates_ecc_verdict(eset(0, drop='CT1-ecc'))]
    del F.LINES[nl:]
    full_ = {(w, 0, RATES_N[w]): list(range(RATES_N[w])) for w in RATES_GATE}
    part_ = {k_: v_ for k_, v_ in full_.items() if k_[0] != 'CT08'}
    part_[('CT08', 0, 25)] = list(range(25))
    dup_ = dict(full_)
    dup_[('N', 0, 25)] = list(range(25))
    gm = [rates_gate_missing(full_), rates_gate_missing(part_), rates_gate_missing(dup_)]
    check('t-rates-early-combine', gm[0] == [] and gm[1] == [('CT08', 25)] and gm[2] == [('N', 200)],
          'class real: the combine of the error rates judges only when every truth of the gate has all its skies '
          'exactly once (an early call writes nothing and exits with code 3; a doubled part is not complete) '
          f'(PREREG-DR4-WB1.md, Section 10) {gm}')
    check('t-rates-ecc', (ev == ['PASS', 'STOP', 'STOP', 'INCOMPLETE'] and rates_truth('N-ecc', 7) == (0.0, 0.0)
          and RATES_N['CT08-ecc'] == 50 and set(RATES_GATE) == {'N', 'CT1', 'CT08', 'N-ecc', 'CT1-ecc', 'CT08-ecc'}
          | {w for w, _, _ in RATES_WIDTH}) if WB3_ID else          # WB2 (A4): the six width truths are truths of the gate
          (ev == ['NOT RUN']*4 and 'N-ecc' not in RATES_N and set(RATES_GATE) == {'N', 'CT1', 'CT08'}
           | {w for w, _, _ in RATES_WIDTH}),     # WB3: the eccentricity truths are not run
          'the truths of the eccentricity weight: a wrong letter in the upper count (with the second reading binding) on '
          '5 of 50 passes, on 6 of 50 stops (also when it fires as the trial counts it on 10 skies but binds on 6); a '
          f'missing truth is INCOMPLETE (PREREG-DR4-WB1.md, Section 10) {ev}')
    # PREREG-DR4-WB1.md, Section 4: the rebuild path no longer exists
    gone = [n for n in ('EXT_ADD', 'REBUILD_KINDS', 'REBUILT_LIST', 'synth_extended', 'table_grid')
            if n in globals()]
    no_r = exits(lambda: cfg_of('r')) and 'r' not in R_FORMAT_LISTS and 'r' not in QLOGS
    check('t-no-rebuild', not gone and no_r,
          'no rebuild names in the program, no table set r (cfg_of refuses it); the --record argument is '
          'refused by the command line (chain-no-rebuild) (PREREG-DR4-WB1.md, Section 4)' + (f'; still present {gone}' if gone else ''))
    # PREREG-DR4-WB1.md, Section 4: grids declared per set and checked by value
    cq_ = cfg_of('q')
    nchk = len(F.CHECKS)
    pro_ok = True
    try:
        F.prolog(dict(cq_, settings=('as DR4',)))
    except Exception as e_:                               # noqa: BLE001
        pro_ok = False
        out(f'  prolog on the registered grid raised {type(e_).__name__}: {e_}')
    pro_ok = pro_ok and all(ok for _, ok in F.CHECKS[nchk:])
    del F.CHECKS[nchk:]
    cbad = dict(cfg_of('f', True), hs=(674,))
    cbad['fpmgrid'] = tuple(x * 1.01 for x in cbad['fpmgrid'])
    g_bad = exits(lambda: load_run_x(cbad, tag_of(cbad, 674, 0.15, 'n', 31), 31, 0.15))
    cbad['fpmgrid'] = tuple(cfg_of('f', True)['fpmgrid']) + (8.4,)          # another number of nodes
    g_len = exits(lambda: load_run_x(cbad, tag_of(cbad, 674, 0.15, 'n', 31), 31, 0.15))
    check('t-grid', cq_['fpmgrid'] == FPM_REAL and len(FPM_REAL) == (12 if WB4_ID else 14) and pro_ok and g_bad and g_len,
          f'class real declares the {FPM_WORD} noise factors 0.9 to {FPM_REAL[-1]:g} and the reader\'s preliminary checks pass '
          'on them; a stand-in table whose stored factors differ by value from the declared ones is refused, '
          'and one with another number of nodes gets the same clean refusal (PREREG-DR4-WB1.md, Section 4)')
    # the list's SHA-256 by the pull script's definition (the identifier lines, never the file)
    v4 = os.path.join(ROOT, 'data', 'dr4_t3b_sample_candidates_v4.csv')
    if os.path.isfile(v4):
        lsh, nn = list_sha256_of(v4)
        check('t-list-sha', lsh == 'df46c118e218d09a6bccd09747f1599ba088d0be91a8a65f7baef3a1acb1eae7'
              and nn == 38772 and lsh != sha256_file(v4),
              f'the v4 candidate list: {nn} pairs, list SHA-256 {lsh} (the pull script\'s value), not the '
              f'file\'s hash')
    else:
        check('t-list-sha', False, f'{v4} absent')
    # PREREG-DR4-WB1.md, Section 6: a repeat needs a first run NEAR; b1 refuses a repeat by itself and a missing mark-2 gate
    keep_rep = RUN.get('report')
    RUN['report'] = False
    p2 = out_path('mark2', '.pkl')

    def m2pkl(**kw):
        d_ = dict(kind='mark2', cls=RUN['cls'], status='OK', program=PROGRAM_SHA, verdict='PASS', repeat=False,
                  base=SEED['mark2'], list_sha256='L', manifest_A='m', inputs={})
        d_.update(kw)
        with open(p2, 'wb') as fo:
            pickle.dump(cfg_stamp(d_), fo)
    m2pkl(verdict='PASS')
    r_pass = exits(lambda: first_run_near('mark2'))
    m2pkl(verdict='NEAR')
    r_near = not exits(lambda: first_run_near('mark2'))
    nsb = argparse.Namespace(mark2=p2, mode='b1', list='f', set='', tables_root=None, hs=None,
                             alias=True, units='n', data=None, pairs=None)
    m2pkl(verdict='PASS', repeat=True, base=SEED['mark2'] + REPEAT_OFFSET)
    b_rep = exits(lambda: b1(nsb))
    m2pkl(verdict='PASS')
    b_gate = exits(lambda: b1(nsb))                     # no gate of mark 2 in this directory
    os.remove(p2)
    RUN['report'] = keep_rep
    check('t-mark2-repeat', r_pass and r_near and b_rep and b_gate,
          'a repeat of mark 2 after a first PASS is refused, after a first NEAR allowed; b1 refuses a repeat of '
          'mark 2 by itself and a mark 2 without its gate (PREREG-DR4-WB1.md, Section 6)')
    check('t-undecided', test_word(['LIKE NEWTON', 'LIKE THE LAW']) == 'UNDECIDED'
          and test_word(['LIKE NEWTON', 'UNDECIDED']) == 'UNDECIDED' and word(0.03, 0.02, 0.5, 0.5) == 'UNDECIDED',
          'the word UNDECIDED from hand-made reads: two reads that disagree, and p values between the marks '
          '(the branch no rehearsal sky has to reach, PREREG-DR4-WB1.md, Section 12)')
    # PREREG-DR4-WB1.md, Section 6: the close-pair posterior conditioned on the noise factors "as DR4"
    cf6 = cfg_of('f', True)
    rng_ = np.random.default_rng(5)
    fix = {0: 0, 1: 1, 2: 5, 3: 7}
    boxs = (FC_LO0, FC_HI0)
    prs, _ = box_pairs(boxs, cf6)
    shape6 = (1, 1, 1, len(cf6['fcgrid']), 2, 8, 4, 4, 4)
    Lr = [{q: rng_.normal(0, 3, shape6) for q in ALLQ}]
    cp = close_posterior(Lr, cf6, 0, boxs, prs, fix)
    dr = draw_joint(cp, np.random.default_rng(6), 400)
    only = all(nd['node'][q][0] == fix[q] for nd in dr for q in ALLQ)
    flat = [{q: np.repeat(rng_.normal(0, 3, shape6[:5] + (1,) + shape6[6:]), 8, axis=5) for q in ALLQ}]
    cp_fix = close_posterior(flat, cf6, 0, boxs, prs, fix)
    cp_all = {}                                         # the old marginal over the factor, by hand
    for key in cp_fix['nodes']:
        ic, k = key
        X = {q: flat[k][q][0, 0, 0][ic] for q in ALLQ}
        M = {q: logsumexp(X[q], axis=(1, 3)) for q in ALLQ}
        sh = sum(M[q] for q in CLEAN)
        cp_all[key] = (sh - logsumexp(sh), {q: logsumexp(X[q] - M[q][:, None, :, None, :], axis=1) for q in ALLQ})
    same_m = all(np.allclose(cp_fix['nodes'][key]['shared'], cp_all[key][0], atol=1e-12)
                 and all(np.allclose(logsumexp(cp_fix['nodes'][key]['cond'][q], axis=1), cp_all[key][1][q], atol=1e-12)
                         for q in ALLQ) for key in cp_fix['nodes'])
    empty = [{q: Lr[0][q].copy() for q in ALLQ}]
    for q in CLEAN:
        empty[0][q][..., fix[q], :, :, :] = -np.inf
    z_fail = exits(lambda: close_posterior(empty, cf6, 0, boxs, prs, fix))
    check('t-slice-asdr4', only and same_m and z_fail,
          'a draw from the conditioned close-pair posterior never carries another noise factor; with a '
          'likelihood flat in the factor the other nuisances (f_c, weight, FF, KW, WS, each spread) have '
          'the same marginal as the unconditioned posterior; a slice without posterior mass is a failed '
          'check, not a fallback (PREREG-DR4-WB1.md, Section 6)')
    # PREREG-DR4-WB1.md, Section 6: rows at zero likelihood on the slice (the fourth stratum included) have posterior zero
    q4 = [q for q in ALLQ if q not in CLEAN][0]
    bx = box_nodes(boxs, cf6)
    Lz = [{q: Lr[0][q].copy() for q in ALLQ}]
    Lz[0][q4][0, 0, 0, :, 0, fix[q4], 1, :, :] = -np.inf             # FF 0, KW 1: every SQ and WS, every f_c
    Lz[0][q4][0, 0, 0, bx[0], :, fix[q4]] = -np.inf                  # the first f_c node: no mass at all
    Lz[0][CLEAN[0]][0, 0, 0, bx[1], 1, fix[CLEAN[0]], 2, 3, 0] = -np.inf   # one cell of a clean stratum
    zbad = []
    try:
        with np.errstate(invalid='raise'):
            cpz = close_posterior(Lz, cf6, 0, boxs, prs, fix)
            drz = draw_joint(cpz, np.random.default_rng(7), 2000)
    except (FloatingPointError, ValueError) as e:
        zbad.append(f'raised {type(e).__name__}: {e}')
        cpz, drz = None, []
    if cpz is not None:
        aud = a4_audit(dict(posterior={'z': cpz}))
        if aud:
            zbad.append(f'audit {aud[:3]}')
        if any(nd['ff'] == 0 and nd['kw'] == 1 for nd in drz):
            zbad.append('a draw at a zero row')
        if any(nd['ic'] == bx[0] for nd in drz):
            zbad.append('a draw at a node of no mass')
        if cpz['pjoint'][(bx[0], 0)] != 0.0:
            zbad.append('a node of no mass has joint weight')
        want4 = 128 + 16*(len(bx) - 1)
        if cpz['zero_cells'][q4][0] != want4 or cpz['zero_cells'][CLEAN[0]][0] != 1:
            zbad.append(f'zero cells {cpz["zero_cells"]} (fourth stratum {want4} wanted)')
        if len(drz) != 2000 or any(nd is None for nd in drz):
            zbad.append('draws missing')
    check('t-zero-rows', not zbad, 'a synthetic table with rows at zero likelihood on the slice (a row of the '
          'fourth stratum, a whole f_c node, one cell of a clean stratum): the posterior is formed without NaN or '
          'floating-point error, the audit passes, no draw lands on a row of posterior zero, and the zero cells '
          'are counted per stratum (PREREG-DR4-WB1.md, Section 6)' + (f'; failed {zbad}' if zbad else ''))
    # left out of its own set
    REF = {(1, 'n', 0): {('s', 0.0, 0): dict(T=np.array([1.0, 2.0, 3.0])), ('s', 1.0, 0): dict(T=np.array([5.0]))}}
    ctxt = dict(truths=[dict(name='c')], setting_truths={'s': 'all'})
    Nn, _, _, _ = refsets(REF, dict(truth_amps=(0.0, 1.0)), ctxt, 's', 1, 'n', 0, drop=(0.0, 1))
    check('t-left-out', list(Nn[0]) == [1.0, 3.0], 'a resample of sky k is judged against its own set without sky k')
    # PREREG-DR4-WB1.md, Section 10: rates
    rates_seed_check(NREF['rates'])
    def rsky(k, status='read', word='LIKE NEWTON', side='LIKE NEWTON', **kw):
        d_ = dict(k=k, delta=0.0, status=status, stopped_by=['ws_stop'] if status == 'stop' else [], word=word,
                  side_word=side if status == 'read' and k < RATES_SIDE_N else None, DETECTION=False,
                  SUPPORT=False, LIMIT=False)
        d_.update(kw)
        return d_
    rr = [rsky(k, 'stop', None, None) for k in range(12)] + [rsky(k, LIMIT=True) for k in range(12, 200)]
    nl = len(F.LINES)
    v1 = rates_report({'N': rr})
    show = any('completed 188, stopped by the edge rule 12 (by clause ws_stop 12' in l for l in F.LINES[nl:])
    rr2 = [rsky(k, 'stop', None, None) for k in range(41)] + [rsky(k) for k in range(41, 200)]
    v2 = rates_report({'N': rr2})
    rr3 = [rsky(k, word='LIKE THE LAW', side='LIKE THE LAW', SUPPORT=True) for k in range(3)] + \
        [rsky(k) for k in range(3, 200)]
    v3 = rates_report({'N': rr3})
    if WB3_ID:
        check('t-rates-denominator', show and v1 == 'PASS' and v2 == 'INCOMPLETE' and v3 == 'FAIL',
              'rates: stopped skies stay in the denominator of 200, counted by clause; 188 of 200 completed: the '
              'pass line is read (PASS); 159 of 200: INCOMPLETE; the wrong word in its one direction in 3 of 200: '
              'FAIL (PREREG-DR4-WB1.md, Section 10)')
    else:
        # WB3: at least 150 of 200 completed (A3); at most 5 wrong words and at most 2 wrong letters of 200 (the letter counted without the side reading)
        ww = lambda n_, nl_: [rsky(k, word='LIKE THE LAW', side='LIKE THE LAW', DETECTION=k < nl_) for k in range(n_)] + \
            [rsky(k) for k in range(n_, 200)]
        v4, v5 = rates_report({'N': ww(5, 0)}), rates_report({'N': ww(6, 0)})
        v6, v7 = rates_report({'N': ww(5, 2)}), rates_report({'N': ww(3, 3)})
        late = [rsky(k, SUPPORT=k in (60, 61, 62)) for k in range(200)]
        v8 = rates_report({'N': late})
        v9 = rates_report({'N': [rsky(k, 'stop', None, None) for k in range(51)] + [rsky(k) for k in range(51, 200)]})
        check('t-rates-denominator', show and v1 == 'PASS' and v2 == 'PASS' and v3 == 'FAIL' and v4 == 'PASS'
              and v5 == 'FAIL' and v6 == 'PASS' and v7 == 'FAIL' and v8 == 'FAIL' and v9 == 'INCOMPLETE',
              'WB3 rates: stopped skies stay in the denominator of 200, counted by clause; 188 and 159 of 200 completed: '
              'PASS, 149: INCOMPLETE (the line 150 of 200); 5 wrong words PASS, 6 FAIL; 2 wrong letters PASS, 3 FAIL (also 3 '
              f'letters on skies past the side reading\'s first 50): {[v1, v2, v3, v4, v5, v6, v7, v8, v9]}')
    # PREREG-DR4-WB1.md, Section 10: the rule of PREREG-DR4-WB1.md, Section 10 counts a wrong letter as the union of the direction's letters, of 50
    # skies with every sky (stopped ones too) in the denominator
    st20 = [rsky(k, 'stop', None, None) for k in range(4)] + \
        [rsky(k, word='LIKE THE LAW', side='LIKE THE LAW', DETECTION=(k < 7), SUPPORT=(7 <= k < 10)) for k in range(4, 50)]
    ct = [rsky(k, word='LIKE THE LAW', side='LIKE NEITHER' if k < 5 else 'LIKE THE LAW', SUPPORT=True)
          for k in range(200)]
    nl = len(F.LINES)
    rates_report({'N+20': st20, 'CT1': ct, 'N': rr})
    lines_ = F.LINES[nl:]
    union_ok = any('a wrong letter fires without it on N+20 6 of 50 stress skies (at most 5 of 50: no)' in l
                   for l in lines_)
    cost_ok = any('CT1 SUPPORT 5 of 50' in l and 'BINDING' in l for l in lines_)
    check('t-rates-side-rule', union_ok and cost_ok,
          'the rule of PREREG-DR4-WB1.md, Section 10: a wrong letter is the union of DETECTION and SUPPORT per sky (3 + 3 skies: 6 of 50, '
          'not 3), stopped skies in the denominator of 50; the cost counted of the first 50 skies (PREREG-DR4-WB1.md, Section 10)')
    seq = [rates_truth('N', k)[1] for k in range(6)] + [rates_truth('N+20', 0)[1], rates_truth('CT1-20', 7)[1]]
    check('t-rates-offsets', seq == [-0.10, 0.0, 0.10, -0.10, 0.0, 0.10, 0.20, -0.20],
          f'the offset of the wide-bin companion fraction cycles -0.10, 0, +0.10 by sky index; the stress '
          f'truths +0.20 (Newton) and -0.20 (the law): {seq}')
    parts = {('N', 0, 25): list(range(25)), ('N', 25, 50): list(range(25, 50))}
    pk1 = rates_parts_ok(parts, {'N': 50})
    pk2 = rates_parts_ok({**parts, ('N', 20, 30): list(range(20, 30))}, {'N': 50})
    pk3 = rates_parts_ok({('N', 0, 25): list(range(25))}, {'N': 50})
    check('t-rates-parts', not pk1 and pk2 and pk3, 'rates combine: complete, non-overlapping parts pass; an '
          'overlap or a gap is named (PREREG-DR4-WB1.md, Section 12)')
    # PREREG-DR4-WB1.md, Section 12: result before gate; atomic work parts
    keep_tmp = RUN['tmp']
    RUN['tmp'] = os.path.join(tdir, 'tgate')
    os.makedirs(RUN['tmp'], exist_ok=True)
    rp, tp = os.path.join(tdir, 't_res.pkl'), os.path.join(tdir, 't_res.txt')
    res = dict(kind='b1', verdict='PASS', list_sha256='L',
               gates=[dict(kind='B1', list='f', list_sha='L', man_sha='M', lines=['test'])])
    nl = len(F.LINES)
    finalize(res, rp, tp, 'f')
    g_path = gate_path('B1')
    order_ok = os.path.isfile(rp) and os.path.isfile(g_path) and gate_result_sha(g_path) == sha256_file(rp)
    os.remove(g_path)
    blocked = exits(lambda: finalize(res, rp, os.path.join(tdir, 't_res2.txt'), 'f')) and not os.path.exists(g_path)
    for p in (rp, tp):
        os.remove(p)
    os.rmdir(RUN['tmp'])
    RUN['tmp'] = keep_tmp
    del F.LINES[nl:]
    # PREREG-DR4-WB1.md, Section 12: the exclusive publish on both branches (rename on Windows; hard link, then unlink, elsewhere)
    pub_ok = []
    for br in (True, False):
        a_, b_ = os.path.join(tdir, f'tpub_{br}.tmp'), os.path.join(tdir, f'tpub_{br}.txt')
        for p_, t_ in ((a_, b'new'), (b_, b'old')):
            with open(p_, 'wb') as fo:
                fo.write(t_)
        try:
            publish_exclusive(a_, b_, nt=br)
            refused = False
        except FileExistsError:
            refused = True
        kept = open(b_, 'rb').read() == b'old'
        os.remove(b_)
        publish_exclusive(a_, b_, nt=br)
        moved = open(b_, 'rb').read() == b'new' and not os.path.exists(a_)
        os.remove(b_)
        pub_ok.append(refused and kept and moved)
    check('t-publish-exclusive', all(pub_ok), 'publishing refuses an existing name and leaves it as it was, and '
          'publishes to a free name leaving no temporary file, on both branches: the rename of Windows and the hard '
          f'link then unlink used elsewhere (PREREG-DR4-WB1.md, Section 12) {pub_ok}')
    wp = os.path.join(tdir, 'twork.pkl')
    with open(wp + '.partial', 'wb') as fo:
        fo.write(b'a killed step')
    write_work(wp, dict(identity='i', data=1))
    atomic_ok = os.path.isfile(wp) and not os.path.exists(wp + '.partial')
    os.remove(wp)
    cfgp = dict(truth_amps=(0.0, 1.0), hs=(674,))
    ctxp = dict(line='s', truths=[1, 2, 3])
    argsp = argparse.Namespace(nref=4, nres=2, nmockboot=2, nmockstop3=2)
    refp = ({**{('s', a, it): dict(T=np.zeros(4), wdev=np.zeros(4)) for a in (0.0, 1.0) for it in range(3)},
             **{('side', 's', a): dict(T=np.zeros(4)) for a in (0.0, 1.0)}},
            {('s', a): {q: np.zeros((4, 480)) for q in ALLQ} for a in (0.0, 1.0)})
    m_ok = part_missing('ref', refp, cfgp, ctxp, argsp)
    refp[0].pop(('s', 1.0, 2))
    m_bad = part_missing('ref', refp, cfgp, ctxp, argsp)
    check('t-result-then-gate', order_ok and blocked and atomic_ok and not m_ok and m_bad == [('ref', 1.0, 2)],
          'the gate is written after the result and names the result\'s SHA-256 read from disk; when the result '
          'cannot be written no gate is (PREREG-DR4-WB1.md, Section 12); a leftover temporary work file is replaced by an atomic write; '
          'a work part missing a case is named (PREREG-DR4-WB1.md, Section 12)')
    # PREREG-DR4-WB1.md, Section 9: counts against the tables
    cq = {q: np.array([10, 5, 5, 5]) for q in ALLQ}
    cn = np.zeros((4, 4, 20, 6), np.int64)
    for q in ALLQ:
        for b in range(4):
            cn[q, b, 0, 0] = cq[q][b]
    m1 = counts_match(cn, {(674, 'n'): cq}, (0, 1, 2, 3), 'unit')
    cn[1, 2, 0, 0] -= 1
    cn[1, 3, 0, 0] += 1
    m2 = sandboxed(lambda: counts_match(cn, {(674, 'n'): cq}, (0, 1, 2, 3), 'unit'))
    m3 = counts_match(cn, {(674, 'n'): cq}, (0,), 'unit')
    check('t-counts-as-tables', not m1 and len(m2) == 2 and not m3,
          'a pair moved between two wide bins is found (STOP in b1 and the read, PREREG-DR4-WB1.md, Section 9); the close bin alone '
          'still matches')
    # PREREG-DR4-WB1.md, Section 7: the reach rule is the read's
    check('t-reach-rule', reach_sky(True, 95, 95) and not reach_sky(False, 100, 95) and not reach_sky(True, 94, 95),
          'a mock sky counts only if the sky itself returns the full conjunction and 95 of 100 resamples hold (PREREG-DR4-WB1.md, Section 7)')
    # the queue gate (class real's branch) on a synthetic log
    cfgq = dict(cfg_of('h'), hs=(674,))
    qlog = os.path.join(tdir, 'tqueue.log')

    def qlog_of(bad_id=None):
        with io.open(qlog, 'w', encoding='utf-8', newline='\n') as fo:
            for w in cfgq['weights']:
                for p in F.POPS6:
                    fid = f'h674w{int(round(w*100)):02d}rnp{p}'
                    fo.write(f'2026-12-18T00:00:00Z end {fid} tag wb1{fid} exit {1 if fid == bad_id else 0}; x\n')
    RUN['qlog'] = qlog
    qlog_of()
    q1 = not exits(lambda: gate_queue(cfgq, (NESTED,)))
    tid = 'h674w15rnp202' if 0.15 in cfgq['weights'] else f'h674w{int(round(cfgq["weights"][0]*100)):02d}rnp202'   # WB3: one weight
    qlog_of(tid)
    q2 = exits(lambda: gate_queue(cfgq, (NESTED,)))
    t = '2026-12-18T00:00:00Z'
    endl = lambda x, e: f'{t} end {x} tag wb1{x} exit {e}; x'                   # noqa: E731
    recl = lambda x: f'{t} recover {x} tag wb1{x}; removed 3 files'            # noqa: E731

    def case(target_lines, extra=()):
        with io.open(qlog, 'w', encoding='utf-8', newline='\n') as fo:
            for w in cfgq['weights']:
                for p in F.POPS6:
                    fid = f'h674w{int(round(w*100)):02d}rnp{p}'
                    if fid != tid:
                        fo.write(endl(fid, 0) + '\n')
            for l in list(target_lines) + list(extra):
                fo.write(l + '\n')
        return not exits(lambda: gate_queue(cfgq, (NESTED,)))
    qa = case([endl(tid, 1), recl(tid), endl(tid, 0)])
    qb = case([endl(tid, 0), recl(tid)])
    qc = case([endl(tid, 0), recl(tid), endl(tid, 1)])
    qd = case([f'{t} GATES FAILED in {tid}; x', recl(tid), endl(tid, 0)])
    qe = case([endl(tid, 0)], extra=[recl('h674w15rnp31'), endl('h674w15rnp31', 0), recl('h730w15rnp31'),
                                     f'{t} recover', f'{t} recover {tid}'])
    qsrc = io.open(os.path.join(HERE, 'dr4_wb1_real_queue.py'), encoding='utf-8').read()
    mq = re.search(r"^RECOVER = (r'[^'\n]*')", qsrc, re.M)
    same_pat = mq is not None and eval(mq.group(1)) == RECOVER                    # noqa: S307
    RUN['qlog'] = None
    os.remove(qlog)
    check('t-queue-gate', q1 and q2 and qa and not qb and not qc and not qd and qe and same_pat,
          'the queue-log gate opens on every id at exit 0 and closes on one at exit 1; (a) exit 1, recover, '
          'exit 0: opens; (b) exit 0, recover, nothing after: refuses; (c) exit 0, recover, exit 1: refuses; '
          '(d) failed gates, recover, exit 0: refuses; (e) recover lines of other ids or of another form '
          'change nothing; the recover pattern equals the queue file\'s RECOVER'
          + f' [{qa}, {qb}, {qc}, {qd}, {qe}, {same_pat}]')


OVERRIDE_KEYS = ('nref', 'nboot', 'nmockboot', 'nmockstop', 'nres', 'ngof', 'truths', 'caps', 'clauses',
                 'hs', 'tables_root', 'gate_b1', 'gate_mark3', 'gate_a', 'gate_mark2')


def overrides_given(args):
    got = [k for k in OVERRIDE_KEYS if getattr(args, k, None) is not None]
    if getattr(args, 'alias', False):
        got.append('alias')
    return got


# ------------------------------------------------------------ rehearsal
def mock_sky(tab, tr, cq, seed, wide_tr=None, mix=None, reverse_wide=False, close=None):
    """a synthetic sky drawn from the stand-in tables (rehearsal input); close: the close
    bin of another sky put in its place (so that the read's close bin is b1's)"""
    H, _, _, _ = F.draw_truth(tab, tr, cq, seed, 1)
    c = counts_of_H(H, 0)
    if wide_tr is not None:
        H2, _, _, _ = F.draw_truth(tab, wide_tr, cq, seed + 1, 1)
        c[:, 1:] = counts_of_H(H2, 0)[:, 1:]
    if mix is not None:
        half = {q: cq[q]//2 for q in ALLQ}
        rest = {q: cq[q] - half[q] for q in ALLQ}
        Ha, _, _, _ = F.draw_truth(tab, tr, half, seed + 2, 1)
        Hb, _, _, _ = F.draw_truth(mix[0], mix[1], rest, seed + 3, 1)
        c = counts_of_H(Ha, 0) + counts_of_H(Hb, 0)
    if reverse_wide:
        c[:, 1:] = c[:, 1:, :, ::-1].copy()
    if close is not None:
        c[:, 0] = close[:, 0]
    idx = np.nonzero(c)
    pairs = np.repeat(np.stack(idx, axis=1), c[idx], axis=0)
    return c, pairs


def write_rehearsal_data(T, c, pl, lsha, list_name, which, gates=None, prefix=None, gate_override=None,
                         tag=None):
    """synthetic data files of the data side's form (calcs/dr4_wb1_data.py unblind, write_data;
    PREREG-DR4-WB1.md, Section 9): npz (counts, pairs, meta as one JSON string with class rehearsal
    and the marker), _pairs.csv, for all pairs _test4.csv, and _status.txt (status DONE, the
    npz's and the csv files' SHA-256). gates: {kind: path} of the gates the data side
    records (mark2 for the close pairs; mark2, B1 and mark3 for all pairs). gate_override:
    {kind: a wrong hash} for the test of PREREG-DR4-WB1.md, Section 12. A synthetic input"""
    cc = c.copy()
    pp = pl
    if which == 'B1':
        cc[:, 1:] = 0
        pp = pl[pl[:, 1] == 0]
    prefix = prefix or os.path.join(T, f'rehearsal_data_{which}')
    with io.open(prefix + '_pairs.csv', 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('pair,catalogue_row,source_id1,source_id2,stratum,sbin,iv,ig,q,vt,gam,class\n')
        for k, r_ in enumerate(pp):
            fo.write(f'{k},{k},0,0,{r_[0]},{r_[1]},{r_[2]},{r_[3]},1.0,0.5,45.0,rehearsal\n')
    h = sha256_text
    meta = {'class': 'rehearsal', 'list': list_name, 'candidate_list': 'v4-rehearsal', 'list_sha256': lsha,
            'which': which, 'rot': 1, 'manifest_A': h('rehearsal manifest A'),
            'manifest_B1': h('rehearsal manifest B1'), 'kept_pairs_sha256': h('rehearsal kept pairs'),
            'gate_A_sha256': h('rehearsal gate A'), 'pairs_csv_sha256': sha256_file(prefix + '_pairs.csv'),
            'program_sha256': h('rehearsal data side'), 'jobs': {}, 'rv_rule': 'rehearsal',
            'rv_counts': {}, 'edges': [1.0, 1.1, 1.2], 'n_pairs': int(len(pp)), 'marker': MARK}
    meta.update({f'gate_{k}_sha256': sha256_file(v) for k, v in (gates or {}).items()})
    meta.update({f'gate_{k}_sha256': v for k, v in (gate_override or {}).items()})
    if tag:
        meta['rehearsal_tag'] = tag                # another content, the same counts
    files = [f'pairs_csv_sha256: {meta["pairs_csv_sha256"]}']
    if which == 'all':
        meta['manifest_B2'] = h('rehearsal manifest B2')
        with io.open(prefix + '_test4.csv', 'w', encoding='utf-8', newline='\n') as fo:
            fo.write('q,sbin,iv,ig,vt,gam_deg,s_kau,in_edr3,class\n')
            for r_ in pp:
                fo.write(f'{r_[0] + 1},{r_[1]},{r_[2]},{r_[3]},0.5,45.0,1.0,0,rehearsal\n')
        meta['test4_csv_sha256'] = sha256_file(prefix + '_test4.csv')
        files.append(f'test4_csv_sha256: {meta["test4_csv_sha256"]}')
    np.savez(prefix + '.npz', counts=cc, pairs=pp, meta=np.array(json.dumps(meta, sort_keys=True)))
    with io.open(prefix + '_status.txt', 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(['status: DONE', 'class: rehearsal', f'list: {list_name}', f'list_sha256: {lsha}',
                            f'mode: unblind-{which} (synthetic)', MARK,
                            f'npz_sha256: {sha256_file(prefix + ".npz")}'] + files) + '\n')
    return prefix


def copy_data(prefix, dest_dir, new_stem=None):
    """a copy of a data file set (npz, csv files, status) in another directory, or under
    another name (new_stem) in the same one"""
    import shutil
    os.makedirs(dest_dir, exist_ok=True)
    dst = os.path.join(dest_dir, new_stem or os.path.basename(prefix))
    for ext in ('.npz', '_pairs.csv', '_test4.csv', '_status.txt'):
        if os.path.isfile(prefix + ext):
            shutil.copyfile(prefix + ext, dst + ext)
    return dst


def sky_of_rates(cfg, halves, cq, ctx0, which, k):
    """the sky of the rates rehearsal (truth `which`, sky k): drawn with the centre truth of
    the setting "as DR4" (its nodes, second width 0.045), half by k % 2, weight 0.15"""
    centre = box_truths((FC_LO0, FC_HI0), cfg, cfg['weights'])[0]
    a = dict(RATES_TRUTHS)[which]
    nd = setting_nodes_v(cfg, ctx0['nodes'], 'as DR4', a)[0]
    tr = dict(a=cfg['amps'].index(a), ic=centre['ic'], iw=centre['iw'], **nd)
    H, _, _, _ = F.draw_truth(halves[DIRS[k % 2][2]][W_REH()], tr, cq, rates_seeds(which, k)[0], 1)
    c = counts_of_H(H, 0)
    idx = np.nonzero(c)
    return c, np.repeat(np.stack(idx, axis=1), c[idx], axis=0)


SIZES = ['--nref', '20', '--nmockboot', '8', '--nmockstop', '8', '--nres', '10', '--nboot', '20', '--ngof', '20']


def step(T, argv, cls_flags=None, env=None, show=('VERDICT', 'B1:', 'RESOLVE', 'ELIGIB', 'status:',
                                                   'refus', 'exists', 'CANDIDATE', 'PROVISIONAL', 'CELLS',
                                                   'needs', 'attempt', 'STOPPED', 'RECOVERED:', 'edge rule (')):
    """one step of the chain as its own process, exactly as the integration rehearsal calls it"""
    import subprocess
    flags = ['--rehearsal', '--tmp', T] if cls_flags is None else cls_flags
    cmd = [sys.executable, '-X', 'utf8', os.path.abspath(__file__)] + argv + flags
    t0 = time.time()
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, encoding='utf-8', errors='replace',
                       env=dict(ENV0, **(env or {})))
    if p.returncode != 0 and p.stderr.strip():
        out(f'      stderr: {p.stderr.strip().split(chr(10))[-1][:220]}')
    shown = ' '.join(a if not os.path.isabs(a) else '<T>' + a[len(T):] if a.startswith(T) else a
                     for a in argv + flags)
    out(f'  $ py -X utf8 calcs/dr4_wb1_decide.py {shown}   -> exit {p.returncode} ({time.time() - t0:.0f} s)')
    for l in (p.stdout + '\n' + p.stderr).split('\n'):
        if any(s in l for s in show):
            out(f'      {l.strip()[:220]}')
    if 'Traceback' in p.stderr:
        out('      ' + p.stderr.strip().split('\n')[-1][:220])
    return p


def rpath(T, name):
    return os.path.join(T, PREFIX['rehearsal'] + name)


def rload(p):
    with open(p, 'rb') as fi:
        return pickle.load(fi)


def rehearse_chain(args):
    """PREREG-DR4-WB1.md, Section 10: the chain of the real steps as processes in class rehearsal, nothing
    forced; where the stand-in tables cannot give a branch's input, a synthetic input is
    made and said so"""
    T = RUN['tmp']
    S = SIZES
    if args.list == 'fk':
        # the stand-in of a two-unit list (the set k): both boost tables, the nested units only, by the list's
        # own declaration of its units
        fl = ['--list', 'fk', '--alias', '--hs', '674,730']
        cfg = dict(cfg_of('fk', True), hs=(674, 730))
    else:
        fl = ['--list', 'f', '--alias', '--hs', '674']
        cfg = dict(cfg_of('f', True), hs=(674,))
    out(f'the list of this chain: {fl[1]}; units ' + ', '.join(f'H0 {h} rho {r}' for h in cfg['hs'] for r in cfg['rs']))
    halves, cq = unit_tables(cfg, 674, NESTED)
    ctx0 = context(cfg, 'mark2')
    out('SYNTHETIC INPUT 1: a candidate list file (identifier columns only), gate A naming its list SHA-256 '
        '(by the pull script\'s definition), and one sky drawn from the stand-in tables with the centre truth '
        'of the setting "as DR4" (second width 0.045): the sky N 1 of the rates rehearsal, whose close pairs '
        'fire no clause of the edge rule; class rehearsal')
    cand = os.path.join(T, 'rehearsal_candidates.csv')
    with io.open(cand, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('source_id1,source_id2,sep_AU\n3,4,2000\n1,2,1000\n')
    lsha, _ = list_sha256_of(cand)
    check('chain-list-sha', lsha == sha256_text('1,2\n3,4\n') and lsha != sha256_file(cand),
          'the list SHA-256 is that of the sorted identifier lines, not of the file')
    gA = os.path.join(T, f'dr4_{TAG2}_gate_A_rehearsal.txt')
    with io.open(gA, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(['kind: A', MARK, 'gate A (synthetic input 1)', 'list: f', 'candidate_list: v4-rehearsal',
                            f'list_sha256: {lsha}', f'manifest_sha256: {sha256_text("rehearsal manifest A")}',
                            'PASS']) + '\n')
    c, pl = sky_of_rates(cfg, halves, cq, ctx0, 'N', 1)
    GA = ['--gate-a', gA]
    # the class rules (the classes of the program, no rule of the registration) and the removed rebuild path (PREREG-DR4-WB1.md, Section 4)
    p1 = step(T, ['mark2', '--list', 'h', '--candidates', cand], cls_flags=[])
    p2 = step(T, ['gate4ql'], cls_flags=[])
    p3 = step(T, ['mark2', '--candidates', cand, '--nboot', '5'], cls_flags=[])
    p4 = step(T, ['mark2', '--candidates', cand], cls_flags=['--rehearsal', '--trial', '--tmp', T])
    p5 = step(T, ['mark2', '--repeat', '--candidates', cand] + GA + fl + S)
    check('chain-class-rules', all(p.returncode != 0 for p in (p1, p2, p3, p4, p5)),
          'a real mode on list h without a class flag, a trial mode without --trial, an override without '
          '--rehearsal and two class flags at once are refused (the classes of the program, no rule of the registration); a repeat of mark 2 without a first '
          'run NEAR is refused (PREREG-DR4-WB1.md, Section 6)')
    pr1 = step(T, ['b1', '--record', cand] + fl + S)
    pr2 = step(T, ['mark2', '--candidates', cand, '--list', 'r'], cls_flags=[])
    check('chain-no-rebuild', pr1.returncode == 2 and 'unrecognized arguments: --record' in pr1.stderr
          and pr2.returncode != 0, 'the argument --record and the table set r no longer exist (PREREG-DR4-WB1.md, Section 4)')
    # mark 2 and its gate (PREREG-DR4-WB1.md, Section 6); the recovery of a lost gate (PREREG-DR4-WB1.md, Section 12)
    m2 = ['mark2', '--candidates', cand] + GA + fl + S
    step(T, m2)
    M2p = rpath(T, 'mark2.pkl')
    if not os.path.isfile(M2p):
        check('chain-mark2', False, 'mark 2 wrote no result')
        return
    M2 = rload(M2p)
    if M2['verdict'] == 'NEAR':
        step(T, ['mark2', '--repeat', '--candidates', cand] + GA + fl + S)
        step(T, ['resolve', 'mark2'] + fl + S)
        M2p = rpath(T, 'mark2_resolved.pkl')
        M2 = rload(M2p)
        m2 = ['resolve', 'mark2'] + fl + S
    gM2 = gate_path('mark2')
    g2ok = os.path.isfile(gM2) and gate_result_sha(gM2) == sha256_file(M2p)
    check('chain-mark2', M2.get('status') == 'OK' and M2['verdict'] in ('PASS', 'STOP')
          and g2ok == (M2['verdict'] == 'PASS'),
          f'mark 2: {M2["verdict"]} (status {M2.get("status")}); its gate '
          f'{"written after the result and naming it" if g2ok else "absent"} (PREREG-DR4-WB1.md, Section 6)')
    def recover_test(call, pkl_, gpath):
        p_before = sha256_file(pkl_)
        t_before = io.open(pkl_[:-4] + '.txt', encoding='utf-8').read()
        os.remove(gpath)
        os.remove(pkl_[:-4] + '.txt')
        pk = step(T, call)
        pk2 = step(T, call[:-2] + ['--ngof', '21'])
        check('chain-gate-recover', pk.returncode == 0 and 'RECOVERED:' in pk.stdout and os.path.isfile(gpath)
              and gate_result_sha(gpath) == p_before and sha256_file(pkl_) == p_before
              and io.open(pkl_[:-4] + '.txt', encoding='utf-8').read() == t_before and pk2.returncode != 0,
              f'({call[0]}) with the text record and the gate deleted after the step, the same call rewrites both from '
              'its stored result and nothing else (the result unchanged); another call is refused (PREREG-DR4-WB1.md, '
              'Section 12)')
    m2_synth = M2['verdict'] != 'PASS'
    if m2_synth:
        # since the nearest-end rule of PREREG-DR4-WB1.md, Section 6, the corner truths of mark 2 land on the nearest node of the coarse stand-in grid
        # (f_w 0.2 and 0.5 at f_c 0.35); at the rehearsal's sizes mark 2 then need not pass
        out('SYNTHETIC INPUT 1b: mark 2 is not PASS at the rehearsal\'s sizes; a copy of its result with the '
            'verdict PASS and a rehearsal gate naming that copy are written, so that the chain can be rehearsed '
            '(the recovery of a lost gate is then rehearsed on the gate of b1 of all units)')
        M2f = rload(rpath(T, 'mark2.pkl'))
        M2s = dict(M2, verdict='PASS', synthetic='verdict set to PASS by the rehearsal (synthetic input 1b)')
        M2p = os.path.join(T, PREFIX['rehearsal'] + 'mark2_synthetic_pass.pkl')
        with open(M2p, 'wb') as fo:
            pickle.dump(M2s, fo)
        with io.open(gM2, 'w', encoding='utf-8', newline='\n') as fo:
            fo.write('\n'.join(['kind: mark2', MARK, f'list: {M2f["cfg"]["list"]}',
                                f'list_sha256: {M2f.get("list_sha256")}',
                                f'manifest_sha256: {M2f.get("manifest_A")}',
                                f'result_sha256: {sha256_file(M2p)}', 'synthetic input 1b', 'PASS']) + '\n')
    else:
        recover_test(m2, M2p, gM2)
    out('SYNTHETIC INPUT 2: the data side\'s files of the close pairs of that sky, written after the gate of '
        'mark 2, recording its hash')
    DB1 = write_rehearsal_data(T, c, pl, lsha, 'f', 'B1', gates={'mark2': gM2})
    b1d = ['--data', DB1 + '.npz', '--pairs', DB1 + '_pairs.csv', '--mark2', M2p]
    # b1 of the nested units
    step(T, ['b1'] + b1d + ['--units', 'n'] + fl + S)
    B1p = rpath(T, 'b1_n.pkl')
    B1x = rload(B1p) if os.path.isfile(B1p) else {}
    gB1 = gate_path('B1')
    no_gate_yet = not os.path.isfile(gB1)
    btxt = io.open(B1p[:-4] + '.txt', encoding='utf-8').read() if os.path.isfile(B1p[:-4] + '.txt') else ''
    no_p = not re.search(r'goodness of fit[^\n]*\bp \d', btxt)
    check('chain-b1-nested', B1x.get('verdict') in ('PASS', 'STOP') and no_gate_yet and no_p,
          f'b1 of the nested units: {B1x.get("verdict")} {B1x.get("stops")}; no B1 gate yet (it follows all six '
          'units on the one box); no goodness-of-fit p value printed (PREREG-DR4-WB1.md, Section 4)')
    # the STOP of the edge rule (PREREG-DR4-WB1.md, Section 4): a sky at the corner of least noise, by construction
    out('SYNTHETIC INPUT 3: the close pairs of a sky drawn at the lowest factor with second width 0 (its '
        'companion scale meets an end: a STOP of the edge rule; the corner clause itself is gone, PREREG-DR4-WB1.md, Section 4)')
    T6 = os.path.join(T, 'edge_stop')
    os.makedirs(T6, exist_ok=True)
    nd0 = setting_nodes_v(cfg, ctx0['nodes'], 'as DR4', 0.0)[0]
    t0_ = ctx0['truths'][0]
    low = dict(ic=t0_['ic'], iw=t0_['iw'], **dict(nd0, ws=ends(cfg['wsgrid'])[0], node={
        q: (ends(cfg['fpmgrid'])[0] if q in CLEAN else nd0['node'][q][0], nd0['node'][q][1]) for q in ALLQ}))
    c6, pl6 = mock_sky(halves['A'][W_REH()], dict(low, a=0), cq, 776001)
    D6 = write_rehearsal_data(T6, c6, pl6, lsha, 'f', 'B1', gates={'mark2': gM2})
    step(T6, ['b1', '--data', D6 + '.npz', '--pairs', D6 + '_pairs.csv', '--mark2', M2p, '--units', 'n',
              '--gate-mark2', gM2] + fl + S)
    B6 = rload(rpath(T6, 'b1_n.pkl')) if os.path.isfile(rpath(T6, 'b1_n.pkl')) else {}
    check('chain-b1-stop', B6.get('verdict') == 'STOP' and any('edge rule' in s for s in B6.get('stops', []))
          and not os.path.exists(gate_path('B1').replace(T, T6)),
          f'a sky at the lowest factor with second width 0: b1 {B6.get("verdict")}, reason {B6.get("stops")}, '
          f'clauses {B6.get("stopped_by")}; no gate (PREREG-DR4-WB1.md, Sections 4, 10)')
    T9 = os.path.join(T, 'b1_lock')
    os.makedirs(T9, exist_ok=True)
    D9 = write_rehearsal_data(T9, c, pl, lsha, 'f', 'B1', gates={'mark2': gM2}, gate_override={'mark2': '0' * 64})
    p9 = step(T9, ['b1', '--data', D9 + '.npz', '--pairs', D9 + '_pairs.csv', '--mark2', M2p, '--units', 'n',
                   '--gate-mark2', gM2] + fl + S)
    check('chain-b1-lock', p9.returncode != 0 and 'locks do not open' in p9.stderr
          and not os.path.exists(rpath(T9, 'b1_n.pkl')) and 'edge rule' not in p9.stdout,
          'b1 with a data file that recorded another mark-2 gate is refused before any fit; no result')
    if B1x.get('verdict') != 'PASS':
        out('  the chain ends here (b1 is not PASS)')
        return
    step(T, ['b1'] + b1d + ['--units', 'all'] + fl + S)
    B1all = rpath(T, 'b1_all.pkl')
    if not os.path.isfile(B1all) or rload(B1all)['verdict'] != 'PASS':
        check('chain-b1-all', False, f'b1 of all units is not PASS')
        return
    gok = os.path.isfile(gB1) and gate_result_sha(gB1) == sha256_file(B1all)
    check('chain-b1-all', gok, f'b1 of all {len(cfg["hs"])*len(cfg["rs"])} units of the list on the one box of the companion fraction: PASS; the B1 gate '
          'written after its result and naming it (PREREG-DR4-WB1.md, Section 4)')
    if m2_synth:
        recover_test(['b1'] + b1d + ['--units', 'all'] + fl + S, B1all, gB1)
    # mark 3, split over processes as the real run
    for sub in ('ref', 'reach'):
        for h in cfg['hs']:
            for r in cfg['rs']:
                for d in ('0', '1'):
                    step(T, ['mark3', sub, str(h), r, d, '--b1', B1all] + fl + S)
    step(T, ['mark3', 'combine', '--b1', B1all] + fl + S)
    M3p = rpath(T, 'mark3.pkl')
    M3 = rload(M3p) if os.path.isfile(M3p) else {}
    check('chain-mark3', M3.get('status') == 'OK' and M3.get('verdict') in ('PASS', 'STOP', 'NEAR'),
          f'mark 3: {M3.get("verdict")}')
    nun = len(cfg['hs'])*len(cfg['rs'])
    sk_ = [v for k_, v in (M3.get('reach') or {}).items() if isinstance(k_, tuple) and k_[0] == 'sky']
    bf_ = [v for k_, v in (M3.get('reach') or {}).items() if isinstance(k_, tuple) and k_[-1] == 'bootforms']
    check('chain-mark3-stored', bool(sk_) and all(v['T'].shape[0] == nun == len(v['units']) and v['word'].shape == v['T'].shape
                                                  for v in sk_) and len(bf_) == 3*2*len(cfg['hs'])*2
          and all(set(v) == {'A', 'B', 'C'} for v in bf_),
          f'mark 3 stores, for every mock real sky, its T and word in every one of the {nun} units of the list, and the '
          'reach of every letter under the three bootstrap forms (PREREG-DR4-WB1.md, Section 7)')
    res_args = []
    if M3.get('verdict') == 'NEAR':
        for sub in ('ref', 'reach'):
            for h in cfg['hs']:
                for r in cfg['rs']:
                    for d in ('0', '1'):
                        step(T, ['mark3', sub, str(h), r, d, '--b1', B1all, '--repeat'] + fl + S)
        step(T, ['mark3', 'combine', '--b1', B1all, '--repeat'] + fl + S)
        step(T, ['resolve', 'mark3'] + fl + S)
        if os.path.isfile(rpath(T, 'mark3_resolved.pkl')):
            res_args = ['--resolved', rpath(T, 'mark3_resolved.pkl')]
    gM3 = gate_path('mark3')
    if not os.path.isfile(gM3):
        out('SYNTHETIC INPUT 4: mark 3 is not PASS at the rehearsal\'s sizes; a copy of its result with the '
            'verdict PASS and a rehearsal gate naming that copy are written, so that the read can be rehearsed')
        M3s = dict(M3, verdict='PASS', synthetic='verdict set to PASS by the rehearsal (synthetic input 4)')
        M3p = os.path.join(T, PREFIX['rehearsal'] + 'mark3_synthetic_pass.pkl')
        with open(M3p, 'wb') as fo:
            pickle.dump(M3s, fo)
        with io.open(gM3, 'w', encoding='utf-8', newline='\n') as fo:
            fo.write('\n'.join(['kind: mark3', MARK, f'list: {M3["meta"].get("list")}',
                                f'list_sha256: {M3.get("list_sha256")}',
                                f'manifest_sha256: {M3["meta"].get("manifest_B1")}',
                                f'result_sha256: {sha256_file(M3p)}', 'synthetic input 4', 'PASS']) + '\n')
        res_args = []
    out('SYNTHETIC INPUT 4b: the gate of the error rates (kind rates, the list and the manifest of pull A), as the '
        'combine of the error rates writes it; the error rates themselves are rehearsed apart (rehearse rates)')
    gR = gate_path('rates')
    with io.open(gR, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(['kind: rates', MARK, 'list: f', f'list_sha256: {lsha}',
                            f'manifest_sha256: {sha256_text("rehearsal manifest A")}',
                            f'result_sha256: {sha256_text("synthetic input 4b")}', 'synthetic input 4b', 'PASS']) + '\n')
    out('SYNTHETIC INPUT 5: the data side\'s files of all pairs of the same sky, written after the gates, '
        'recording the hashes of the gates of mark 2, B1 and mark 3')
    gates_all = {'mark2': gM2, 'B1': gB1, 'mark3': gM3}
    D = write_rehearsal_data(T, c, pl, lsha, 'f', 'all', gates=gates_all)
    with open(os.path.join(T, 'rehearsal_sky.pkl'), 'wb') as fo:
        pickle.dump(dict(counts=c, pairs=pl, D={'B1': DB1, 'all': D}, M3p=M3p), fo)

    def rd_args(prefix):
        return ['read', '--data', prefix + '.npz', '--pairs', prefix + '_pairs.csv', '--mark3', M3p] + res_args
    gflags = ['--gate-mark2', gM2, '--gate-b1', gB1, '--gate-mark3', gM3, '--gate-rates', gR]
    # PREREG-DR4-WB1.md, Section 9: the counts lock refuses before the attempt file
    c5 = c.copy()
    iv, ig = [int(x[0]) for x in np.nonzero(c5[1, 2])]
    c5[1, 2, iv, ig] -= 1
    c5[1, 3, iv, ig] += 1
    idx = np.nonzero(c5)
    pl5 = np.repeat(np.stack(idx, axis=1), c5[idx], axis=0)
    T5 = os.path.join(T, 'counts_lock')
    D5 = write_rehearsal_data(T5 if os.makedirs(T5, exist_ok=True) is None else T5, c5, pl5, lsha, 'f', 'all',
                              gates=gates_all)
    p5 = step(T5, rd_args(D5) + gflags + fl + S)
    j3_ok = p5.returncode != 0 and not os.path.exists(attempt_path_of(D5 + '.npz')) \
        and not os.path.exists(rpath(T5, 'read.pkl')) and 'THE REAL SKY' not in p5.stdout
    # PREREG-DR4-WB1.md, Section 12: a data file that recorded another B1 gate is refused before the attempt
    T7 = os.path.join(T, 'b1gate_lock')
    os.makedirs(T7, exist_ok=True)
    D7 = write_rehearsal_data(T7, c, pl, lsha, 'f', 'all', gates=gates_all, gate_override={'B1': '0' * 64})
    p7 = step(T7, rd_args(D7) + gflags + fl + S)
    k5_ok = p7.returncode != 0 and 'read-gate-B1-as-data' in p7.stderr + p7.stdout \
        and not os.path.exists(attempt_path_of(D7 + '.npz'))
    # PREREG-DR4-WB1.md, Sections 9 and 10: without the gate of the error rates the read is refused before its attempt
    T11 = os.path.join(T, 'rates_gate_lock')
    os.makedirs(T11, exist_ok=True)
    D11 = write_rehearsal_data(T11, c, pl, lsha, 'f', 'all', gates=gates_all, tag='rates_gate_lock')
    p11 = step(T11, rd_args(D11) + gflags[:-2] + fl + S)
    rg_ok = p11.returncode != 0 and 'read-gate-rates FAIL' in p11.stderr + p11.stdout \
        and not os.path.exists(attempt_path_of(D11 + '.npz'))
    # the read
    RUN.setdefault('cleanup', []).extend([attempt_path_of(D + '.npz')])
    step(T, rd_args(D) + fl + S)
    Rp = rpath(T, 'read.pkl')
    R = rload(Rp) if os.path.isfile(Rp) else {}
    att = os.path.isfile(attempt_path_of(D + '.npz'))
    check('chain-read', R.get('status') == 'OK' and att and R.get('pairs_csv_sha256') and R.get('test4_csv_sha256'),
          f'the read: status {R.get("status")}; outcome {R.get("outcome")}, candidate {R.get("candidate")}, letter '
          f'{R.get("letter")}; attempt file named by the data file\'s SHA-256 {"written" if att else "MISSING"} '
          '(PREREG-DR4-WB1.md, Section 12); pairs_csv_sha256 and test4_csv_sha256 recorded')
    pr = step(T, rd_args(D) + fl + S)
    T8 = os.path.join(T, 'renamed_copy')                # a copy under another name in another directory
    Dc = copy_data(D, T8, new_stem='rehearsal_data_all_renamed')
    pc = step(T8, rd_args(Dc) + fl + S)
    pt = step(T, rd_args(D) + ['--list', 'f'], cls_flags=['--trial'])
    T3 = os.path.join(T, 'gate_missing')
    os.makedirs(T3, exist_ok=True)
    D3 = write_rehearsal_data(T3, c, pl, lsha, 'f', 'all', gates=gates_all, tag='gate_missing')
    pl_ = step(T3, rd_args(D3) + fl + S)
    lock_ok = pl_.returncode != 0 and not os.path.exists(attempt_path_of(D3 + '.npz')) \
        and not os.path.exists(rpath(T3, 'read.pkl'))
    T2 = os.path.join(T, 'crash')
    os.makedirs(T2, exist_ok=True)
    D2 = write_rehearsal_data(T2, c, pl, lsha, 'f', 'all', gates=gates_all, tag='crash')
    RUN['cleanup'].append(attempt_path_of(D2 + '.npz'))
    pf = step(T2, rd_args(D2) + gflags + fl + S, env={'WB1_DECIDE_REHEARSE_CRASH': '1'})
    no_files = not any(os.path.exists(rpath(T2, n_)) for n_ in ('read.pkl', 'read.pkl.sha256', 'read.txt'))
    left_any = sorted(n_ for n_ in os.listdir(T2) if n_.startswith(PREFIX['rehearsal'] + 'read'))
    att1 = io.open(attempt_path_of(D2 + '.npz'), encoding='utf-8').read()
    one_fail = sum(l.startswith('failed ') for l in att1.split('\n')) == 1
    pf2 = step(T2, rd_args(D2) + gflags + fl + S)
    # a stray text record without a result refuses the resume, renames nothing
    stray = rpath(T2, 'read.txt')
    with io.open(stray, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('stray\n')
    pfs = step(T2, rd_args(D2) + gflags + fl + S + ['--resume'])
    stray_ok = pfs.returncode != 0 and 'without a result' in pfs.stderr and os.path.isfile(stray) \
        and 'resumed ' not in io.open(attempt_path_of(D2 + '.npz'), encoding='utf-8').read()
    os.remove(stray)
    pf3 = step(T2, rd_args(D2) + gflags + fl + S + ['--resume'])
    R3 = rload(rpath(T2, 'read.pkl')) if os.path.isfile(rpath(T2, 'read.pkl')) else {}
    fields = ('reads', 'word', 'candidate', 'signed_candidate', 'stops', 'wide_bad', 'boot', 'letter', 'signed',
              'side', 'side_word', 'outcome', 'upward', 'letter_unbound', 'signed_unbound', 'side_binds')
    same = R3.get('status') == 'OK' and all(repr(R3.get(f)) == repr(R.get(f)) for f in fields)
    att2 = io.open(attempt_path_of(D2 + '.npz'), encoding='utf-8').read()
    pf4 = step(T2, rd_args(D2) + gflags + fl + S + ['--resume'])
    check('chain-read-resume', pf3.returncode == 0 and same and 'resumed ' in att2 and R3.get('resumes') == 1
          and len(R3.get('failure_lines') or []) == 1 and stray_ok and pf4.returncode != 0,
          'after the interrupted read, a second call without --resume is refused; a resume beside a stray text '
          'record is refused and renames nothing; with the flag the read runs from its start, appends a line to '
          'the attempt file, prints the resume and the failure line, and its result equals the uninterrupted '
          'read of the same pairs in every field of the outcome (the data file differs only by a tag, so the '
          'fields of its identity differ); a resume beside a complete result is refused (PREREG-DR4-WB1.md, Sections 9 (step 10) and 12)')
    check('chain-read-locks', pr.returncode != 0 and pc.returncode != 0 and 'attempt' in pc.stderr
          and pt.returncode != 0 and lock_ok and j3_ok and k5_ok and rg_ok
          and pf.returncode != 0 and no_files and not left_any and one_fail
          and os.path.exists(attempt_path_of(D2 + '.npz')) and pf2.returncode != 0,
          'a second read is refused, and so is a renamed copy of the data in another directory (PREREG-DR4-WB1.md, Section 12); a read '
          'in class trial is refused; a read whose gate is missing, one whose counts differ from the tables\' '
          '(PREREG-DR4-WB1.md, Section 9) and one whose data recorded another B1 gate (PREREG-DR4-WB1.md, Section 12) write no attempt and no result; a read that '
          f'crashes after its attempt file writes no result file of any kind (left: {left_any}), appends one '
          f'failure line ({one_fail}) and cannot be repeated without --resume (PREREG-DR4-WB1.md, Sections 9 (step 10) and 12)')
    if R.get('status') != 'OK':
        return
    t4 = os.path.join(T, 'rehearsal_test4_outcome.txt')
    with io.open(t4, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write(f'WB1 TEST 4 RESULT (synthetic input 6)\nlist: {R.get("list")}\n'
                 f'test4_csv_sha256: {sha256_file(D + "_test4.csv")}\noutcome: silent\n')
    step(T, ['cells', '--read', Rp, '--test4', t4] + fl + S)
    Fp = rpath(T, 'final.pkl')
    Fr = rload(Fp) if os.path.isfile(Fp) else {}
    check('chain-cells', Fr.get('status') == 'OK' and 'cell' in Fr,
          f'cells: outcome {Fr.get("outcome")}, letter {Fr.get("letter")}, Test 4 beside {Fr.get("test4_beside")}, '
          f'cell {Fr.get("cell")}')
    # PREREG-DR4-WB1.md, Section 7: the other readings (rho 0 and 1), after the letter, firing nothing
    r_before = sha256_file(Rp)
    oargs = ['--mark3', M3p, '--data', D + '.npz', '--pairs', D + '_pairs.csv'] + fl + S
    T10 = os.path.join(T, 'others_early')
    os.makedirs(T10, exist_ok=True)
    po0 = step(T10, ['others', '--read', os.path.join(T10, PREFIX['rehearsal'] + 'read.pkl')] + oargs)
    po = step(T, ['others', '--read', Rp] + oargs)
    Op = rpath(T, 'others.pkl')
    Ox = rload(Op) if os.path.isfile(Op) else {}
    n_oth = len(cfg['hs'])*len(OTHER_RS)*2
    check('chain-others', po0.returncode != 0 and 'does not exist' in po0.stderr and not os.path.exists(
              os.path.join(T10, PREFIX['rehearsal'] + 'others.pkl'))
          and po.returncode == 0 and Ox.get('status') == 'OK' and len(Ox.get('rows', [])) == n_oth
          and sha256_file(Rp) == r_before and 'cell' not in Ox,
          f'the other readings: refused before the read\'s result exists; after it, {len(Ox.get("rows", []))} of '
          f'{n_oth} readings and directions with T and word, flags {Ox.get("flags")}; the read\'s result unchanged; no '
          'cell (PREREG-DR4-WB1.md, Section 7)')


def rehearse_skies(args):
    """branch skies through the read FUNCTION against the chain's mark 3 (posterior truths):
    the wide bins drawn per branch with the setting "as DR4" (second width 0.045) unless a
    branch says otherwise, the close bin the chain's (so that the read's close bin is b1's);
    synthetic inputs, said so. The skies' data side files are not written: the meta is that
    of the chain's all-pair file, the counts are the branch sky's"""
    T = RUN['tmp']
    sky = rload(os.path.join(T, 'rehearsal_sky.pkl'))
    M3p = sky['M3p']
    M3 = rload(M3p)
    m3sha = sha256_file(M3p)
    cfg = M3['cfg']
    _, _, meta = load_data(sky['D']['all'] + '.npz', sky['D']['all'] + '_pairs.csv',
                           test4_csv=sky['D']['all'] + '_test4.csv', need_test4=True)
    h = cfg['hs'][0]
    halves, cq = unit_tables(cfg, h, NESTED)
    ctx0 = context(cfg, 'mark2')
    nd0 = setting_nodes_v(cfg, ctx0['nodes'], 'as DR4', 0.0)[0]
    t = ctx0['truths'][0]
    base = dict(ic=t['ic'], iw=t['iw'], **nd0)
    top = dict(base, node={q: (ends(cfg['fpmgrid'])[1] if q in CLEAN else nd0['node'][q][0], nd0['node'][q][1])
                           for q in ALLQ}, ws=ends(cfg['wsgrid'])[1])
    close = sky['counts']
    out(f'SYNTHETIC INPUTS: branch skies (wide bins drawn per branch from the stand-in tables with the setting '
        f'"as DR4" unless said, the close bin of the chain\'s data) read against {os.path.basename(M3p)} '
        f'({M3.get("verdict")}; truths {M3["switches"]["truths"]}; upward letter {M3["upward"]})')

    def chosen(tr, letter, ncand=8):
        best = None
        for sd in range(ncand):
            c, _ = mock_sky(halves['A'][W_REH()], tr, cq, 779000 + 37*sd, close=close)
            m = margin(quick_reads(M3, c), letter)
            if best is None or m > best[0]:
                best = (m, 779000 + 37*sd)
        out(f'  for {letter} the sky of seed {best[1]} is chosen among {ncand} by its margin {best[0]:.3f} '
            '(an input chosen, the rules unchanged)')
        return best[1]
    skies = [('Newtonian sky (LIMIT expected)', dict(tr=dict(base, a=0), seed=chosen(dict(base, a=0), 'LIMIT'))),
             ('law at 1 (an upward letter expected)',
              dict(tr=dict(base, a=1), seed=chosen(dict(base, a=1), M3['upward']))),
             ('half Newton, half law (UNDECIDED hoped for)', dict(tr=dict(base, a=0), mix=(halves['A'][W_REH()], dict(base, a=1)))),
             ('law at 1, angle groups of the wide bins reversed (wide-bin rule expected)',
              dict(tr=dict(base, a=1), reverse=True)),
             ('Newtonian at the top noise factor and second width (posterior STOP expected)', dict(tr=dict(top, a=0))),
             ('one pair moved between two wide bins (refused by the counts lock, PREREG-DR4-WB1.md, Section 9)', dict(tr=dict(base, a=0), move=True)),
             ('another close bin (refused by the close-bin lock, PREREG-DR4-WB1.md, Section 9)', dict(tr=dict(base, a=0), own_close=True))]
    outcomes = []
    for i, (nm, sk) in enumerate(skies):
        out('')
        out(f'=== BRANCH SKY: {nm}')
        c, pl = mock_sky(halves['A'][W_REH()], sk['tr'], cq, sk.get('seed', 778000 + 10*i), mix=sk.get('mix'),
                         reverse_wide=sk.get('reverse', False), close=None if sk.get('own_close') else close)
        if sk.get('move'):
            iv, ig = [int(x[0]) for x in np.nonzero(c[1, 2])]
            c[1, 2, iv, ig] -= 1
            c[1, 3, iv, ig] += 1
        nchk = len(F.CHECKS)
        try:
            R = read_real(args, M3=M3, m3sha=m3sha, counts=c, pairlist=pl, meta=meta)
            outcomes.append((nm, R['word'], R['candidate'], R['letter'], R['stops'], bool(R['wide_bad']),
                             R['boot'].get('counts'), R['outcome']))
        except SystemExit as e:
            outcomes.append((nm, None, None, None, [f'refused: {e.code}'], False, None, 'refused'))
        del F.CHECKS[nchk:]            # a branch sky's own failed checks are its outcome, kept below
    out('')
    out('BRANCH OUTCOMES (word, candidate, letter, STOP, wide-bin rule, bootstrap counts, outcome):')
    for o in outcomes:
        out(f'  {o}')
    reached = {'LIMIT (candidate)': any(o[2] == 'LIMIT' for o in outcomes),
               'an upward letter (candidate)': any(o[2] in ('DETECTION', 'SUPPORT') for o in outcomes),
               'LIKE NEITHER (wide-bin rule)': any(o[5] and o[1] == 'LIKE NEITHER' for o in outcomes),
               'posterior STOP (outcome STOP, status OK)': any(o[7] == 'STOP' for o in outcomes[4:5]),
               'refused by the counts lock (PREREG-DR4-WB1.md, Section 9)': any('counts-as-tables' in str(o[4]) for o in outcomes[5:6]),
               'refused by the close-bin lock (PREREG-DR4-WB1.md, Section 9)': any('close-as-b1' in str(o[4]) for o in outcomes[6:7])}
    und = any(o[1] == 'UNDECIDED' for o in outcomes)
    out('BRANCHES: ' + ', '.join(f'{k} {"yes" if v else "NO"}' for k, v in reached.items())
        + f'; UNDECIDED {"yes" if und else "not reached by a rehearsal sky: it is tested by hand-made inputs (t-words, t-undecided; PREREG-DR4-WB1.md, Section 12)"}'
        + '; final letters: ' + ', '.join(f'{o[0][:20]}: {o[3]}' for o in outcomes))
    bk = [o[6] for o in outcomes if o[6]]
    check('rehearse-boot-three', all(set(c) >= {'DETECTION', 'SUPPORT', 'LIMIT', 'DETECTION_T', 'SUPPORT_T',
                                                'LIMIT_T'} for c in bk),
          f'every bootstrap of the read ({len(bk)}) records the conjunctions of all three letters, both forms')
    check('rehearse-branches-locks', reached['refused by the counts lock (PREREG-DR4-WB1.md, Section 9)'] and reached['refused by the close-bin lock (PREREG-DR4-WB1.md, Section 9)'],
          'the two data locks refuse the read before its attempt')
    check('rehearse-branches', all(reached.values()),
          'every branch reached at least as a candidate (UNDECIDED: see the line above)')


def rehearse(args):
    part = args.sub[0] if args.sub else 'units'
    out(f'{TEST} DECISION PROGRAM, REHEARSAL part {part}. Machine clock {stamp()}. Stand-in tables of the '
        f'first list (r aliased), H0 67.4 only; sizes N {args.nref}, reach {args.nmockboot} x {args.nres}, '
        f'bootstrap {args.nboot}: a test of the machinery, its numbers mean nothing. Directory {RUN["tmp"]}.')
    args.alias = True
    if part == 'units':
        hand_tests(RUN['tmp'])
    elif part == 'chain':
        try:
            rehearse_chain(args)
        finally:
            # the rehearsal's own attempt files in data/ are removed at its end (none is left)
            for p in RUN.get('cleanup', []):
                if os.path.basename(p).startswith(PREFIX['rehearsal'] + 'read_attempt_') and os.path.isfile(p):
                    os.remove(p)
                    out(f'rehearsal attempt file removed: {os.path.basename(p)}')
    elif part == 'skies':
        rehearse_skies(args)
    elif part == 'rates':
        cfgr = dict(cfg_of('f', True), hs=(674,))
        allres = {which: rates_part(args, cfgr, which, 0, 6 if which in ('N', 'CT1') else 3)
                  for which in ('N', 'CT1', 'N+20', 'CT1-20', 'N-pess', 'CT1-pess', 'N-ecc', 'CT1-ecc')}
        v = rates_report(allres)
        ve = rates_ecc_verdict(allres)
        check('rehearse-rates', v in ('PASS', 'FAIL', 'INCOMPLETE') and ve in ('PASS', 'STOP', 'INCOMPLETE'),
              f'rates verdict {v}, the truths of the eccentricity weight {ve} (sizes of a rehearsal)')
    else:
        sys.exit(f'dr4_wb1_decide: no rehearsal part {part}')
    return None


# ------------------------------------------------------------ main
# ------------------------------------------------------------ WB2: the step `setting` (PREREG-DR4-WB2.md, section 3, items 3, 5 and 6; section 4)
W_CANDIDATES = (0.10, 0.15, 0.20, 0.25, 0.30)        # PREREG-DR4-WB2.md, section 4: the weight nodes WB2 may use


def weights_available(cfg):
    """PREREG-DR4-WB2.md, section 4: the weights whose 12 tables (two boost tables x six populations, rho nested) exist and whose queue ids are
    complete in the queue logs of the set (no exit)"""
    logs = QLOGS[cfg['list']] if isinstance(QLOGS.get(cfg['list']), list) else [QLOGS.get(cfg['list'])]
    lines = [ln for x in logs if x and os.path.exists(x) for ln in io.open(x, encoding='utf-8', errors='replace').read().splitlines()]
    L = cfg['list'] + cfg.get('set', '')
    got = []
    for w in W_CANDIDATES:
        ok = True
        for h in cfg['hs']:
            for p in F.POPS6:
                f = files_of(cfg, tag_of(cfg, h, w, NESTED, p), p)
                qt = tag_of(cfg, h, w, NESTED, p)
                fid = qt if qt.startswith('wb2') else f'{L}{h}w{int(round(w*100)):02d}r{NESTED}p{p}'
                ok = ok and all(os.path.exists(os.path.join(ROOT, f[k])) for k in ('t9i', 'l9i')) and (
                    cfg['list'] not in R_FORMAT_LISTS or queue_id_complete(lines, fid, qt))
        if ok:
            got.append(w)
    return tuple(got)


def passenger_posteriors(Lw, pairs, lp, ai, bins):
    """the strata outside the clean fit, read given it (PREREG-DR4-WB2.md, section 3, item 5: "their best node given the clean fit"): for each such
    stratum the posterior of its noise factor and spread, each shared node weighted by the clean strata's posterior
    and the stratum's own (FPM, SQ) conditional on it (calcs/dr4_wb1_look_fit.py, passengers, per=False)"""
    W = len(Lw)
    tot = {}
    for k in range(W):
        tot[k] = lp[None, :, None, None, None] + sum(logsumexp(combine_pairs(Lw[k][q], pairs, bins, ai), axis=(3, 5))
                                                      for q in CLEAN)
    d = {}
    for q in ALLQ:
        if q in CLEAN:
            continue
        Js = []
        for k in range(W):
            X = combine_pairs(Lw[k][q], pairs, bins, ai)              # (B, P, FF, FPM, KW, SQ, WS)
            Mq = logsumexp(X, axis=(3, 5))
            with np.errstate(invalid='ignore'):
                rest = np.where(np.isfinite(Mq), tot[k] - Mq, -np.inf)
            Js.append(X + rest[:, :, :, None, :, None, :])
        J = np.stack(Js, axis=1)                                      # (B, W, P, FF, FPM, KW, SQ, WS)
        jz = logsumexp(J, axis=(1, 2, 3, 4, 5, 6, 7))
        d[f'fpm{q}'] = np.exp(logsumexp(J, axis=(1, 2, 3, 5, 6, 7)) - jz[:, None])
        d[f'sq{q}'] = np.exp(logsumexp(J, axis=(1, 2, 3, 4, 5, 7)) - jz[:, None])
    return d


def setting(args):
    """PREREG-DR4-WB2.md, section 3, items 3, 5 and 6, and section 4: on the close pairs only, per table set (H0) and half, the close-pair posterior of b1 (the clean
    strata of the configuration, the amplitudes 0 and 1 averaged with equal weight) on the configuration's box, grown
    once by the edge rule as b1 grows it; the strata outside the clean fit read given it. Printed: every marginal,
    the edge-rule lines, the share on the top eccentricity weight (the line 0.2 of PREREG-DR4-WB2.md, section 4) and the averaged marginals (a
    descriptive print: PREREG-DR4-WB2.md, section 3, item 5 holds nothing). Writes the text only, no gate"""
    cfg = cfg_args(args)
    ws = tuple(S2['weights']) if not s2_unfixed(('weights',)) else weights_available(cfg)
    if len(ws) < 2:
        sys.exit(f'dr4_wb2_decide: setting: weights with complete tables {ws}; nothing written')
    cfg['weights'] = ws
    rs = (NESTED,)
    units = [(h, r) for h in cfg['hs'] for r in rs]
    out(f'{TEST} DECISION PROGRAM, SETTING (PREREG-DR4-WB2.md, section 3, items 3, 5, 6; section 4). Machine clock {stamp()}. Units H0 '
        f'{list(cfg["hs"])} x r {list(rs)}; clean strata {[q + 1 for q in CLEAN]}; weights {list(ws)}'
        + (' (the weights whose tables exist and are complete)' if s2_unfixed(('weights',)) else '')
        + f'; box at the start ({FC_LO0:g}, {FC_HI0:g}); class {RUN["cls"]}. ' + s2_line())
    if not args.pairs:
        sys.exit('dr4_wb2_decide: setting needs --data and --pairs (the close pairs)')
    counts, _, meta = load_data(args.data, args.pairs)
    RUN['list_sha256'] = meta.get('list_sha256')
    extra = int(counts[:, 1:].sum())
    check('setting-close-only', extra == 0, f'the counts hold the close bin only (pairs in other bins {extra})')
    if extra:
        sys.exit('dr4_wb2_decide: setting reads the close bin only; nothing written')
    Hc = H_of(counts, bins=(0,))
    gate_queue(cfg, rs)
    counts_match(counts, tables_counts(cfg, units), (0,), 'setting')
    if not checks_ok():
        sys.exit(f'dr4_wb2_decide: setting\'s locks do not open ({failed_checks()}); nothing computed')
    pas = [q for q in ALLQ if q not in CLEAN]

    def shares(v, vals):
        return ' '.join(f'{x:g}:{y:.3f}' for x, y in zip(vals, v))

    def one_box(box, label):
        bi = box_nodes(box, cfg)
        pairs, lp = box_pairs(box, cfg)
        axes = axes_of(cfg, box)
        order = sorted(range(len(bi)), key=lambda j: axes['fc'][j])
        posts, fires = {}, []
        for (h, r) in units:
            halves, _ = unit_tables(cfg, h, r)
            for g in ('A', 'B'):
                Lw = [F.per_bin(Hc, halves[g][w], nread=len(cfg['amps'])) for w in ws]
                ps = [dict(amp_posteriors(Lw, pairs, lp, cfg['amps'].index(a), (0,), bi, axes),
                           **{'p' + k: v for k, v in passenger_posteriors(Lw, pairs, lp, cfg['amps'].index(a), (0,)).items()})
                      for a in (0.0, 1.0)]
                post = {k: 0.5*(ps[0][k] + ps[1][k]) for k in ps[0]}
                posts[(h, r, g)] = post
                tag = f'H0 {h} r {r} half {g}'
                for kind, txt in edge_clauses(post, axes):
                    fires.append((tag, kind, txt))
                lo, hi = ends(axes['fc'])
                out(f'  edge rule {label} {tag}: f_c box ends (by value) {axes["fc"][lo]:g} '
                    f'{post["fc"][0, lo]:.3f} / {axes["fc"][hi]:g} {post["fc"][0, hi]:.3f}; highest factor '
                    + '/'.join(f'{post[f"fpm{q}"][0, ends(axes["fpm"])[1]]:.3f}' for q in CLEAN)
                    + f'; highest width {post["ws"][0, ends(axes["ws"])[1]]:.3f}')
                out(f'    eccentricity weight: {shares(post["w"][0], ws)}')
                out(f'    far-star fraction: {shares(post["ff"][0], FF_VALUES)}')
                out(f'    companion motion scale: {shares(post["kw"][0], cfg["kwgrid"])}')
                out(f'    second width (km/s): {shares(post["ws"][0], cfg["wsgrid"])}')
                out(f'    f_c: {shares(post["fc"][0][order], [axes["fc"][j] for j in order])}')
                for q in CLEAN:
                    out(f'    noise factor Q{q + 1}: {shares(post[f"fpm{q}"][0], cfg["fpmgrid"])}')
                    out(f'    spread Q{q + 1}: {shares(post[f"sq{q}"][0], SQ_VALUES)}')
                for q in pas:
                    out(f'    (given the clean fit) noise factor Q{q + 1}: {shares(post[f"pfpm{q}"][0], cfg["fpmgrid"])}')
                    out(f'    (given the clean fit) spread Q{q + 1}: {shares(post[f"psq{q}"][0], SQ_VALUES)}')
        for f in fires:
            out(f'  EDGE CLAUSE FIRES: {f}')
        return posts, fires, axes, order
    box = (FC_LO0, FC_HI0)
    posts, fires, axes, order = one_box(box, '')
    kinds = {f[1] for f in fires}
    stops = sorted({f[1] for f in fires if f[1] in STOP_KINDS})
    if 'fc_high' in kinds or 'fc_low' in kinds:
        box = (0.0 if 'fc_low' in kinds else FC_LO0, 0.45 if 'fc_high' in kinds else FC_HI0)
        out(f'  the f_c box grows to {box} (as b1 grows it); every marginal read again on it')
        posts, f2, axes, order = one_box(box, '(box grown)')
        stops = sorted(set(stops) | {f[1] for f in f2 if f[1] in STOP_KINDS}
                       | ({'fc_grown_high'} if any(f[1] == 'fc_high' for f in f2) else set()))
    out(f'EDGE RULE as b1 would read it on these tables: box in use {box}; STOP clauses that fire: {stops or "none"}')
    n = len(posts)
    avg = {k: sum(p_[k][0] for p_ in posts.values())/n for k in next(iter(posts.values()))}
    out(f'AVERAGED over the {n} (table set, half), amplitudes 0 and 1 averaged in each:')
    out(f'  eccentricity weight: {shares(avg["w"], ws)}')
    out(f'  f_c: {shares(avg["fc"][order], [axes["fc"][j] for j in order])}')
    for q in ALLQ:
        v = avg[f'fpm{q}'] if q in CLEAN else avg[f'pfpm{q}']
        out(f'  noise factor Q{q + 1}{"" if q in CLEAN else " (given the clean fit)"}: {shares(v, cfg["fpmgrid"])}'
            + f'; share on the top node {v[ends(cfg["fpmgrid"])[1]]:.3f}')
    top = ends(ws)[1]
    out(f'PREREG-DR4-WB2.md, section 4: share on the top eccentricity weight {ws[top]:g}: ' + ', '.join(
        f'H0 {h} half {g} {p_["w"][0, top]:.3f}' for (h, r, g), p_ in posts.items())
        + f'; averaged {avg["w"][top]:.3f} (line 0.2: '
        + ('MORE than 0.2' if any(p_['w'][0, top] > 0.2 for p_ in posts.values()) else 'not more than 0.2')
        + ' in at least one (table set, half))')
    out('A DESCRIPTIVE PRINT (PREREG-DR4-WB2.md, section 3, item 5: nothing is held; the error-rate truths are drawn from the result of b1, item 6)')
    return None


REAL_MODES = ('mark2', 'resolve', 'b1', 'mark3', 'read', 'cells', 'rates', 'others')


def out_path(name, ext):
    """real: data/dr4_wb1_decide_<name>; trial: data/dr4_wb1_decide_trial_<name>;
    rehearsal: the rehearsal directory for the steps, data/ for the rehearsal's own report"""
    pre = PREFIX[RUN['cls']]
    if RUN['cls'] == 'rehearsal' and not RUN.get('report'):
        return os.path.join(RUN['tmp'], pre + name + ext)
    return os.path.join(DATA_DIR, pre + name + ext)


GATE_MODES = ('mark2', 'resolve', 'b1', 'mark3')
CALL_KEYS = ('mode', 'sub', 'list', 'set', 'alias', 'hs', 'tables_root', 'repeat', 'units', 'nref', 'nboot',
             'nmockboot', 'nres', 'ngof', 'nmockstop', 'truths', 'caps', 'clauses')
PATH_KEYS = ('data', 'pairs', 'mark2', 'b1', 'mark3', 'resolved', 'read', 'test4', 'candidates', 'test4csv',
             'gate_a', 'gate_mark2', 'gate_b1', 'gate_mark3', 'gate_rates')


def call_of(args):
    """the call of a step: its arguments, paths made absolute (PREREG-DR4-WB1.md, Section 12)"""
    c = {k: getattr(args, k, None) for k in CALL_KEYS}
    c.update({k: os.path.abspath(getattr(args, k)) if getattr(args, k, None) else None for k in PATH_KEYS})
    c['class'] = RUN['cls']
    return c


def input_hashes(args):
    """the SHA-256 of every input file the call names (PREREG-DR4-WB1.md, Section 12)"""
    return {k: sha256_file(getattr(args, k)) for k in PATH_KEYS
            if getattr(args, k, None) and os.path.isfile(getattr(args, k))}


def attempt_path_of(npz):
    """PREREG-DR4-WB1.md, Section 12: the read's attempt file, named by the data file's content, in one fixed place, the
    repository's data directory (a copy of the data file anywhere meets it)"""
    return os.path.join(DATA_DIR, f'{PREFIX[RUN["cls"]]}read_attempt_{sha256_file(npz)}.txt')


def recover_gate(pkl):
    """PREREG-DR4-WB1.md, Section 12: a step that finds its own complete result (the same call, the same input hashes,
    the same program, status OK) rewrites from it whichever of its SHA-256 sidecar, its text
    record and its gate are missing, in the order result, sidecar, text, gate, and nothing
    else; any other existing result is refused as before"""
    guard_write(pkl + '.probe') if is_real_name(pkl) and RUN['cls'] != 'real' else None
    try:
        with open(pkl, 'rb') as fi:
            R = pickle.load(fi)
    except Exception:                                    # noqa: BLE001
        sys.exit(f'dr4_wb1_decide: {pkl} exists and cannot be read; nothing is overwritten')
    same = (R.get('cls') == RUN['cls'] and R.get('program') == PROGRAM_SHA and R.get('status') == 'OK'
            and R.get('call') == RUN['call'] and R.get('call_inputs') == RUN['call_inputs'])
    gates = R.get('gates') or []
    missing = [g for g in gates if not os.path.exists(gate_path(g['kind']))]
    txt = pkl[:-4] + '.txt'
    no_txt = not os.path.exists(txt) and bool(R.get('text'))
    no_side = not os.path.exists(pkl + '.sha256')
    if same and not (missing or no_txt or no_side):
        sys.exit(f'dr4_wb1_decide: the result {pkl} of this very call is already published, complete; nothing '
                 'written')
    if not same:
        sys.exit(f'dr4_wb1_decide: {pkl} exists and is not the result of this call, these inputs and this '
                 'program; nothing is overwritten (each step runs once)')
    rsha = sha256_file(pkl)
    if no_side:
        write_atomic(pkl + '.sha256', f'{rsha}  {os.path.basename(pkl)}\n'.encode('utf-8'))
    if no_txt:
        write_atomic(txt, R['text'].encode('utf-8'))
    for g in missing:
        write_gate(g['kind'], g['list_sha'], g['man_sha'], rsha, g['lines'], g.get('list'))
    print('\n'.join(F.LINES) + f'\nRECOVERED: the result {pkl} (SHA-256 {rsha}) of this very call was complete; '
          f'rewritten from it: {"the sidecar " if no_side else ""}{"the text record " if no_txt else ""}'
          f'{"the gate" if missing else ""}; nothing '
          'else', flush=True)
    sys.exit(0)


def finalize(res, pkl, txt, list_name):
    """PREREG-DR4-WB1.md, Section 12: the result first (temporary name, atomic rename); its SHA-256, read
    back from disk, in the sidecar <result>.sha256; then the text record (which carries the
    lines of the gates to be written); then the gates naming the result's SHA-256, always
    last. Status FAILED on any failed check"""
    status = None
    if res is not None:
        for g in res.get('gates', []):
            if not (g.get('list_sha') and g.get('man_sha') and g.get('list')):
                check(f'gate-{g["kind"]}-fields', False, f'the gate would name list {g.get("list_sha")} and '
                      f'manifest {g.get("man_sha")} (PREREG-DR4-WB1.md, Section 12)')
        status = res.get('status') or ('OK' if checks_ok() else f'FAILED (failed checks: {", ".join(failed_checks())})')
        res = cfg_stamp(dict(res, cls=RUN['cls'], program=PROGRAM_SHA, status=status, checks=list(F.CHECKS),
                             call=RUN.get('call'), call_inputs=RUN.get('call_inputs'),
                             list=res.get('list') or list_name,
                             list_sha256=res.get('list_sha256') or RUN.get('list_sha256')))
    head = [f'list: {(res or {}).get("list") or list_name}',
            f'list_sha256: {(res or {}).get("list_sha256") or RUN.get("list_sha256")}',
            f'status: {status or ("OK" if checks_ok() else "FAILED")}', f'class: {RUN["cls"]}', s2_line()]
    if res is not None:
        out(f'result {rel(pkl)}; status {status}; its SHA-256 in {os.path.basename(pkl)}.sha256; the gate '
            'comes last')
        for g in (res.get('gates', []) if status == 'OK' else []):
            out(f'gate to be written after this record: kind {g["kind"]}, list {g.get("list")}, list_sha256 '
                f'{g["list_sha"]}, manifest_sha256 {g["man_sha"]}, result_sha256 = the sidecar\'s; '
                + '; '.join(g['lines']))
        res['text'] = '\n'.join(head + F.LINES) + '\n'
        rsha = write_atomic(pkl, pickle.dumps(res))
        write_atomic(pkl + '.sha256', f'{rsha}  {os.path.basename(pkl)}\n'.encode('utf-8'))
        write_atomic(txt, res['text'].encode('utf-8'))
        for g in res.get('gates', []):
            if status == 'OK':
                write_gate(g['kind'], g['list_sha'], g['man_sha'], rsha, g['lines'], g.get('list'))
            else:
                out(f'gate file of kind {g["kind"]}: NOT written (status {status})')
        print(f'result {rel(pkl)}: SHA-256 {rsha} (read back from disk)', flush=True)
        return res
    write_atomic(txt, ('\n'.join(head + F.LINES) + '\n').encode('utf-8'))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=list(REAL_MODES) + ['rehearse', 'gate4ql', 'gatefull', 'setting'])
    ap.add_argument('sub', nargs='*')
    ap.add_argument('--list', default=REAL_LIST)
    ap.add_argument('--set', default='')
    ap.add_argument('--rehearsal', action='store_true')
    ap.add_argument('--trial', action='store_true')
    for k in ('nref', 'nboot', 'nmockboot', 'nmockstop', 'nres', 'ngof'):
        ap.add_argument(f'--{k}', type=int, default=None)
    ap.add_argument('--truths', default=None, choices=['posterior', 'bestnode'])
    ap.add_argument('--caps', default=None, choices=['on', 'off'])
    ap.add_argument('--clauses', default=None, choices=['outside', 'inside'])
    ap.add_argument('--alias', action='store_true')
    ap.add_argument('--hs', default=None)
    ap.add_argument('--tables-root', dest='tables_root', default=None)
    ap.add_argument('--gate-b1', dest='gate_b1', default=None)
    ap.add_argument('--gate-mark3', dest='gate_mark3', default=None)
    ap.add_argument('--gate-a', dest='gate_a', default=None)
    ap.add_argument('--gate-mark2', dest='gate_mark2', default=None)
    ap.add_argument('--gate-rates', dest='gate_rates', default=None)
    ap.add_argument('--repeat', action='store_true')
    ap.add_argument('--resume', action='store_true')
    ap.add_argument('--units', default='n', choices=['n', 'all'])
    for k in ('data', 'pairs', 'mark2', 'b1', 'mark3', 'resolved', 'read', 'test4', 'tmp',
              'candidates', 'test4csv'):
        ap.add_argument(f'--{k}', default=None)
    args = ap.parse_args()
    # the classes of the program, no rule of the registration: the class is always explicit; class real = no class flag, list q, no override
    if args.rehearsal and args.trial:
        sys.exit('dr4_wb1_decide: one class flag at most')
    cls = 'rehearsal' if args.rehearsal else ('trial' if args.trial else 'real')
    # WB2: power mark 2 and its resolve are not modes of this program (PREREG-DR4-WB2.md, section 3, item 8; the mark-2 gate is WB1's, never written)
    if args.mode == 'mark2' or (args.mode == 'resolve' and args.sub[:1] == ['mark2']):
        sys.exit('dr4_wb2_decide: power mark 2 is not run in WB2 (PREREG-DR4-WB2.md, section 3, item 8); in identity mode WB1\'s result is read')
    if not CFG2_OWN and cls == 'real':
        sys.exit(f'dr4_wb4_decide: class real reads calcs/{CFG2_NAME} only (WB4_CFG is for trials and rehearsals)')
    if args.mode == 'setting':
        if cls == 'rehearsal' or s2_unfixed(('clean', 'box')) or (cls == 'real' and args.sub):
            sys.exit('dr4_wb2_decide: setting runs in class real (no suffix) or trial (an optional suffix), with the '
                     'clean strata and the box fixed')
    elif not WB2_ID and s2_unfixed():
        sys.exit(f'dr4_wb2_decide: the configuration {CFG2_PATH} holds NOT FIXED values {s2_unfixed()}; only the step '
                 '`setting` runs; nothing read or written')
    ov = overrides_given(args)
    if cls == 'real':
        if args.mode not in REAL_MODES:
            sys.exit(f'dr4_wb1_decide: {args.mode} is not a real mode; it needs --trial or --rehearsal')
        if args.list != REAL_LIST or args.set:
            sys.exit(f'dr4_wb1_decide: class real reads the table set q only (PREREG-DR4-WB1.md, Sections 2, 4); '
                     f'list {args.list}{args.set} needs --trial or --rehearsal')
        unset = real_unset()
        if unset:
            sys.exit('dr4_wb1_decide: class real refuses to run: ' + '; '.join(unset))
    if not forms_consistent():
        sys.exit('dr4_wb1_decide: the form "half" of the sign clauses goes with the bootstrap form A only (CLAUSES_FORM '
                 f'{CLAUSES_FORM!r}, BOOT_FORM {BOOT_FORM!r}; PREREG-DR4-WB1.md, Section 7); the run stops')
    if ov and cls != 'rehearsal':
        sys.exit(f'dr4_wb1_decide: overrides {ov} are accepted only with --rehearsal')
    if args.mode in ('read', 'cells', 'others') and cls == 'trial':
        sys.exit('dr4_wb1_decide: a trial does not read data')
    if args.mode == 'rehearse' and cls != 'rehearsal':
        sys.exit('dr4_wb1_decide: rehearse needs --rehearsal')
    if cls == 'rehearsal' and not args.tmp:
        sys.exit('dr4_wb1_decide: class rehearsal needs --tmp <its own directory>')
    RUN['cls'] = cls
    RUN['real'] = cls == 'real'
    RUN['mode'] = args.mode
    RUN['report'] = args.mode == 'rehearse'
    RUN['gates'] = {k: os.path.abspath(v) for k, v in (('B1', args.gate_b1), ('mark3', args.gate_mark3),
                                                        ('A', args.gate_a), ('mark2', args.gate_mark2),
                                                        ('rates', args.gate_rates)) if v}
    if cls != 'real':
        # no rehearsal or trial may name a real gate (and so remove or rewrite it): the four gate files, and
        # every real name or gate name in the repository's data/
        real_g = {os.path.normcase(os.path.abspath(p_)) for p_ in (GATE_A, GATE_B1, GATE_MARK2, GATE_MARK3, GATE_RATES)}
        for k_, v_ in RUN['gates'].items():
            nv_ = os.path.normcase(v_)
            in_data = os.path.normcase(os.path.dirname(v_)) == os.path.normcase(DATA_DIR)
            if nv_ in real_g or is_real_name(v_) or (in_data and os.path.basename(nv_).startswith(('dr4_wb1_gate_', f'dr4_{TAG2}_gate_'))):
                sys.exit(f'dr4_wb1_decide: class {cls} refuses the gate path --gate-{k_.lower()} {v_}: a real gate '
                         'or a real name in data/; nothing read or written')
    PRINT['quiet'] = cls == 'real'
    RUN['tmp'] = os.path.abspath(args.tmp) if args.tmp else None      # PREREG-DR4-WB1.md, Section 12: no stray temporary directory
    if cls == 'rehearsal':
        os.makedirs(RUN['tmp'], exist_ok=True)
        if is_real_name(RUN['tmp']):
            sys.exit('dr4_wb1_decide: the rehearsal directory has a real name')
    SW['truths'] = args.truths or 'posterior'
    SW['caps'] = (args.caps or 'on') == 'on'
    SW['clauses'] = args.clauses or 'outside'
    kind_n = {'mark2': NREF['mark2'], 'mark3': NREF['mark3'], 'rates': NREF['rates'], 'rehearse': 20}
    args.nref = args.nref or kind_n.get(args.mode, NREF['mark3'])
    args.nboot = args.nboot or N_BOOT
    args.nmockboot = args.nmockboot or N_MOCK_BOOT
    args.nres = args.nres or N_RES
    args.ngof = args.ngof or N_GOF
    args.nmockstop2 = args.nmockstop or N_MOCK_STOP['mark2']
    args.nmockstop3 = args.nmockstop or N_MOCK_STOP['mark3']
    if args.mode == 'mark2':
        name = 'mark2' + ('_repeat' if args.repeat else '')
    elif args.mode == 'resolve':
        name = f'{args.sub[0]}_resolved'
    elif args.mode == 'b1':
        name = f'b1_{args.units}'
    elif args.mode == 'mark3':
        name = ('mark3' + ('_repeat' if args.repeat else '')) if (args.sub[:1] in (['combine'], ['all']) or not args.sub) \
            else 'mark3_' + '_'.join(args.sub) + ('_repeat' if args.repeat else '')
    elif args.mode == 'cells':
        name = 'final'
    else:
        name = args.mode + ('_' + '_'.join(args.sub) if args.sub else '')
    txt, pkl = out_path(name, '.txt'), out_path(name, '.pkl')
    if args.mode == 'setting' and cls == 'real':
        txt = os.path.join(DATA_DIR, f'dr4_{TAG2}_setting.txt')     # WB2: the name of the spec
    RUN['call'], RUN['call_inputs'] = call_of(args), input_hashes(args)
    if args.resume:
        # PREREG-DR4-WB1.md, Section 12: only the read has an attempt file; a resume needs the
        # attempt file, no result of any kind, the flag and the hashes (begin_attempt); nothing is renamed
        if args.mode != 'read' or not args.data or not os.path.isfile(attempt_path_of(args.data)):
            sys.exit('dr4_wb1_decide: --resume is for a read with an attempt file')
        if os.path.exists(pkl):
            sys.exit(f'dr4_wb1_decide: {pkl} is a complete result; nothing to resume (a missing sidecar, text or '
                     'gate is restored by the same call without --resume)')
        left = [p for p in (pkl + '.sha256', txt) if os.path.exists(p)]
        if left:
            sys.exit(f'dr4_wb1_decide: --resume refused: {left} exist without a result; nothing is renamed or '
                     'overwritten')
    if os.path.exists(pkl):
        recover_gate(pkl)                       # PREREG-DR4-WB1.md, Section 12: exits
    for p in (txt, pkl):
        guard_write(p)
    F.LINES.clear()
    res = None
    if args.mode == 'read':
        # PREREG-DR4-WB1.md, Section 12: the attempt file carries the SHA-256 of the data file and lies in the
        # repository's data directory, so a copy of the data anywhere meets the same lock;
        # refused if one exists; written once the locks have opened
        if not args.data or not args.data.endswith('.npz') or not os.path.isfile(args.data):
            sys.exit('dr4_wb1_decide: the read needs --data <npz>')
        att = attempt_path_of(args.data)
        RUN['data_sha256'] = sha256_file(args.data)
        if is_real_name(att) and cls != 'real':
            sys.exit('dr4_wb1_decide: only class real reads beside a real data file')
        if os.path.exists(att) and not args.resume:
            sys.exit(f'dr4_wb1_decide: {att} exists: the read was attempted and has no complete result; it is '
                     'resumed only by --resume (PREREG-DR4-WB1.md, Section 12)')
        RUN['resume'] = bool(args.resume)
        RUN['attempt_path'] = att
        try:
            res = read_real(args)
        except BaseException as e:            # PREREG-DR4-WB1.md, Sections 9 (step 10) and 12: after the attempt file a failure appends one line, writes no result
            if not RUN.get('attempted'):
                raise                         # a refused lock: no attempt used, nothing written
            why = e.code if isinstance(e, SystemExit) else f'{type(e).__name__}: {e}'
            read_failed(att, f'the read stopped: {why}')
        if not checks_ok():
            read_failed(att, f'failed checks: {", ".join(failed_checks())}')
    elif args.mode == 'mark2':
        res = mark2(args)
    elif args.mode == 'resolve':
        res = resolve(args)
    elif args.mode == 'b1':
        res = b1(args)
    elif args.mode == 'mark3':
        res = mark3_all(args) if (cls != 'real' and args.sub == ['all']) else mark3_step(args)
    elif args.mode == 'cells':
        res = cells(args)
    elif args.mode == 'others':
        res = others(args)
    elif args.mode == 'rates':
        res = rates_step(args)
    elif args.mode == 'rehearse':
        res = rehearse(args)
    elif args.mode == 'setting':
        res = setting(args)
    elif args.mode == 'gate4ql':
        gate4ql(args)
    else:
        gatefull(args)
    npass = sum(ok for _, ok in F.CHECKS)
    out(f'checks: {npass} of {len(F.CHECKS)} PASS' + ('' if npass == len(F.CHECKS) else
                                                      f' (failed: {", ".join(failed_checks())})'))
    out(f'run time {time.time() - T0:.0f} s; program SHA-256 {PROGRAM_SHA}; class {cls}')
    if args.mode == 'read':
        try:
            res = finalize(res, pkl, txt, args.list)
        except BaseException as e:            # PREREG-DR4-WB1.md, Sections 9 (step 10) and 12: a publish that fails before the result exists is a failure line
            if os.path.exists(pkl):
                raise                         # the complete result is published; the same call restores the rest
            why = e.code if isinstance(e, SystemExit) else f'{type(e).__name__}: {e}'
            read_failed(att, f'publishing the result failed: {why}')
    else:
        res = finalize(res, pkl, txt, args.list)
    if PRINT['quiet']:
        print('\n'.join(F.LINES), flush=True)
    failed = (not checks_ok()) or (res is not None and (res.get('verdict') == 'FAIL'
                                                        or str(res.get('status', 'OK')) != 'OK'))
    if failed:
        sys.exit(1)


def rates_parts_ok(parts, truths):
    """PREREG-DR4-WB1.md, Section 12: the parts of rates cover each truth's skies once (no gap,
    no overlap); truths = {truth: number of skies}; parts = {(truth, k0, k1): [k of its skies]}
    -> list of defects"""
    bad = []
    for w, n in truths.items():
        ks = [k for (t_, _, _), v in parts.items() if t_ == w for k in v]
        dup = sorted({k for k in ks if ks.count(k) > 1})
        gap = sorted(set(range(n)) - set(ks))
        if dup:
            bad.append((w, 'overlap', dup[:5]))
        if gap:
            bad.append((w, 'gap', gap[:5]))
    return bad


def rates_step(args):
    cfg = cfg_of(args.list, args.alias)
    units = [(cfg['hs'][0], NESTED)]
    th = tables_hash(cfg, units)
    b1sha = None
    if not WB2_ID:
        # PREREG-DR4-WB2.md, section 3, item 6: the error rates need the close-pair result (PASS) of these tables; its SHA-256 enters the work
        # directory's name, every part file and the gate
        B1R, b1sha = load_input(args.b1, ('b1',))
        if not B1R['ok'] or B1R['verdict'] != 'PASS':
            sys.exit('dr4_wb2_decide: rates refuses: the close-pair step (b1) is not PASS')
        want = [(cfg['hs'][0], NESTED, g, a) for g in ('A', 'B') for a in cfg['truth_amps']]
        if B1R['cfg']['list'] != cfg['list'] or any(tuple(B1R['cfg'][x]) != tuple(cfg[x]) for x in
                                                    ('fpmgrid', 'wsgrid', 'weights', 'kwgrid')) \
                or any(x not in B1R['posterior'] for x in want):
            sys.exit('dr4_wb2_decide: rates refuses: the b1 result is not of this list, these grids and weights, or '
                     f'lacks the posteriors {want}')
        RUN['list_sha256'] = B1R.get('list_sha256')
        args.b1_result, args.b1_sha = B1R, b1sha
        out(f'rates: the close-pair result {rel(args.b1)} SHA-256 {b1sha} (box in use {B1R["box"]})')
    ident = sha256_text(json.dumps([args.list, PROGRAM_SHA, args.nref, th, RUN['cls']] + ([b1sha] if b1sha else [])))[:16]
    work = os.path.join(DATA_DIR if RUN['cls'] != 'rehearsal' else RUN['tmp'],
                        f'{PREFIX[RUN["cls"]]}rates_work_{ident}')
    if is_real_name(work) and RUN['cls'] != 'real':
        sys.exit('dr4_wb1_decide: rates writes a real name only in class real')
    if RUN['cls'] == 'real' and args.sub[0] != 'combine' and args.sub[0] not in RATES_GATE + [w for w, _, _ in RATES_ECC2]:
        sys.exit(f'dr4_wb1_decide: class real runs the truths of the gate only ({RATES_GATE})')
    os.makedirs(work, exist_ok=True)
    rates_seed_check(args.nref)
    if args.sub[0] != 'combine':
        which, k0, k1 = args.sub[0], int(args.sub[1]), int(args.sub[2])
        if which not in RATES_N or not (0 <= k0 < k1 <= RATES_N[which]):
            sys.exit(f'dr4_wb1_decide: rates {which} {k0} {k1}: no such truth or range')
        p = os.path.join(work, f'rates_{which}_{k0}_{k1}.pkl')
        if os.path.exists(p):
            sys.exit(f'dr4_wb1_decide: {p} exists')
        gate_queue(cfg, (NESTED,))
        res = rates_part(args, cfg, which, k0, k1)
        write_work(p, dict(program=PROGRAM_SHA, tables=th, which=which, k0=k0, k1=k1, res=res,
                           **({'b1_sha256': b1sha} if b1sha else {})))
        return None
    allres, parts = {}, {}
    for fn in sorted(os.listdir(work)):
        if fn.startswith('rates_') and fn.endswith('.pkl'):
            with open(os.path.join(work, fn), 'rb') as fi:
                x = pickle.load(fi)
            if x['program'] != PROGRAM_SHA or x['tables'] != th or x.get('b1_sha256') != b1sha:
                sys.exit(f'dr4_wb1_decide: {fn} was written by another program, on other tables or another b1 result')
            cfg_refused(x, fn)
            if [r_['k'] for r_ in x['res']] != list(range(x['k0'], x['k1'])):
                check(f'rates-part-{fn}', False, 'the part does not hold every sky of its range')
            allres.setdefault(x['which'], []).extend(x['res'])
            parts[(x['which'], x['k0'], x['k1'])] = [r_['k'] for r_ in x['res']]
    if RUN['cls'] == 'real':
        # class real: the combine judges and writes only when every truth of the gate has all its skies; otherwise it
        # writes nothing and exits with code 3 (an early call is a progress check, never a verdict); WB2 mode: the
        # two-node eccentricity truths must be complete too (PREREG-DR4-WB2.md, section 3, item 7: they are run and
        # reported; they still enter no verdict and no gate condition)
        miss = rates_gate_missing(parts) + rates_gate_missing(parts, [w for w, _, _ in RATES_ECC2])
        if miss:
            print('dr4_wb1_decide: rates combine: the parts are not yet complete for the gate ('
                  + '; '.join(f'{w}: {n} of {RATES_N[w]} skies' for w, n in miss) + '); nothing judged, nothing written',
                  file=sys.stderr, flush=True)
            sys.exit(3)
    e2 = [w for w, _, _ in RATES_ECC2]          # A2: reported only, never a part of the verdict's coverage
    bad = rates_parts_ok(parts, {w: RATES_N[w] for w in RATES_ALL if (w in allres or RUN['cls'] == 'trial') and w not in e2})
    bad2 = rates_parts_ok(parts, {w: RATES_N[w] for w in e2 if w in allres})
    if bad2:
        out(f'  REPORTED ONLY: the parts of the two-node eccentricity truths do not cover their skies once: {bad2}')
    check('rates-parts', not bad, 'the parts cover each truth\'s skies once (200 per registered truth, 50 per '
          'stress truth)' + (f'; {bad}' if bad else ''))
    v = rates_report(allres)
    ve = rates_ecc_verdict(allres)
    vw = 'PASS'
    if not WB2_ID:
        vw = rates_width_verdict(allres)        # A4: part of the gate
        rates_reported_only(allres)             # A2, A3: reported only
    res = dict(kind='rates', verdict=v if not bad else 'INCOMPLETE', verdict_ecc=ve, list_sha256=RUN.get('list_sha256'),
               **({} if WB2_ID else {'verdict_width': vw}))
    if RUN['cls'] in ('real', 'rehearsal'):
        # PREREG-DR4-WB1.md, Section 10: the gate of the error rates on the tables of the list: the three registered truths
        # complete (200 skies each) and PASS, and the three truths of the eccentricity weight complete and PASS
        gate_ok_ = (not bad and v == 'PASS' and (ve == 'PASS' or (not WB3_ID and ve == 'NOT RUN')) and vw == 'PASS'
                    and all(len(allres.get(w, [])) == RATES_N[w] for w in RATES_GATE))
        out(f'GATE OF THE ERROR RATES (PREREG-DR4-WB1.md, Section 10): {"PASS" if gate_ok_ else "STOP"} (the registered truths '
            f'{v}, the truths of the eccentricity weight {ve}' + ('' if WB2_ID else f', the width truths {vw}') + ')')
        if gate_ok_:
            lsha = candidates_sha(args)
            res['gates'] = [dict(kind='rates', list=cfg['list'], list_sha=lsha, man_sha=gate_A_manifest(lsha),
                                 lines=[f'rates: registered truths {v}; eccentricity truths {ve}; tables {th}'
                                       + (f'; b1 result {b1sha}; width truths {vw}' if b1sha else '')])]
    return res


if __name__ == '__main__':
    main()
