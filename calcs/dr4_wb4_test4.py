# -*- coding: utf-8 -*-
"""
WB4: a copy of calcs/dr4_wb3_test4.py with the WB3 names replaced by WB4 names: the real set q read from the tables
wb4q<H>w20rnp<P>, whose noise-factor axis has fourteen nodes (the twelve of WB3, then 23.1 and 32.3; the loader
requires exactly these for the real set q), through the hash list data/dr4_wb4_tables.sha256; configuration
calcs/dr4_wb4_cfg.json (env WB4_CFG for rehearsals); gates, data side and outputs under dr4_wb4_. The identity switch
of the decision program (WB4_AS_WB3) and the variables of WB3's and WB2's modes are refused here. The paragraph below
is WB3's, with its names now WB4's.
WB3: a copy of calcs/dr4_wb2_test4.py with the WB2 names replaced by WB3 names: the configuration
calcs/dr4_wb4_cfg.json (env WB4_CFG for rehearsals; one eccentricity weight, 0.20); the real set q read from the
tables wb4q<H>w20rnp<P> (calcs/dr4_wb4_join.py; both H0 as in WB2); in place of the queue-log gate of the real set,
the hash list data/dr4_wb4_tables.sha256 (every table file listed with its SHA-256 recomputed, as
calcs/dr4_wb4_decide.py gate_tables_list); gates B1 and mark3 data/dr4_wb4_gate_*; the data side of
calcs/dr4_wb4_data.py (data/dr4_wb4_data_all*); outputs and attempt files under dr4_wb4_. WB1's identity mode
(WB2_AS_WB1) is not a mode of this copy. The text below is WB2's.

WB2: a copy of calcs/dr4_wb1_test4.py; the clean strata, the weights and the f_c box from
calcs/dr4_wb2_cfg.json (identity mode WB2_AS_WB1=1: WB1's); tags wb2q... for the weights 0.25 / 0.30 with their
queue log data/dr4_wb2_tables.log; gates B1 and mark3, outputs and attempt files under dr4_wb2_ (dr4_wb2id_).
WB2 mode: the data file names of the WB2 data side (data/dr4_wb2_data_all.npz, _test4.csv, _status.txt), and
the companion box of the read is the box in use, named in the B1 gate (not the start box of the configuration).
The text below is WB1's.

WB1, TEST 4: the matched band count read beside a DETECTION or a SUPPORT of
WB1 (PREREG-DR4-WB1.md, Section 11, which takes PREREG-DR4-T3T4.md Section 14;
DR4.md L878-889; PREREG-FIX24.md L18-23; calcs/stage11g_censusmatched.py
L131-132 and L237-241, with the changes stated there). The data side's names
are those of calcs/dr4_wb1_data.py; the order of locks, attempt file and read
is that of PREREG-DR4-WB1.md, Section 9, item 10.

THE COUNT (PREREG-DR4-WB1.md, Section 11): among the read pairs of the separation bins 6-20 and 20-50 kAU
(the builder's bins, calcs/dr4_wb1_real.py sbin_of L167-172: [0.2, 2), [2, 6),
[6, 20), [20, 50] kAU, the last upper end included; every pair must sit in
its bin, with finite values and cells that recompute, else the read stops),
those with angle >= 75 deg and scaled speed v~ in [1.414, 1.67), exact values;
all four strata. Overshoot v~ in [1.67, 2.2): reported, no cell.

THE EXPECTATION (PREREG-DR4-WB1.md, Section 11). The band cuts the speed cells 14 and 15
(and the overshoot 15 and 16). Rule 'llin' (THE rule): inside a cut cell i the
density in ln v is log-linear, exp(t u) with u in [0, 1] the position across
the cell, t = (ln p[i+1] - ln p[i-1]) / 2 (the central difference of the log
probability of the two neighbouring cells of equal ln-width, per stratum,
separation bin, angle cell [75, 90], row (node)), t clipped to [-30, 30];
the part of the cell inside [u0, u1] is (e^(t u1) - e^(t u0)) / (e^t - 1)
(u1 - u0 when |t| < 1e-9). Rules beside: 'lnv' (flat in ln v, the old rule),
'lin' (flat in v). Posterior: the close bin only; Z_q = marg_q of
calcs/dr4_wb1_power_full.py (executed from its source text) over (FPM, SQ);
log w(k, p, FF, KW, WS) = lp[p] + Z_Q1 + Z_Q2 + Z_Q3; per stratum (all four)
its own (FPM, SQ) weights; mu_a = sum w x sum_q sum softmax x sum over the
bins 6-20 and 20-50 kAU of N(q, b) x band probability (a, f_w node, ...).
Each read amplitude has its own posterior. Beside: 'lnv' and 'lin' shares,
the old wide-pair-fitted expectations ('post', 'best'), amplitude 0.8 where
tabulated, the overshoot.

THE OUTCOME (PREREG-DR4-WB1.md, Section 11): options = the six units x the two halves (twelve);
contradicting if under ANY option P(N >= n | mu_1) < 0.025 or
P(N <= n | mu_1) < 0.025; else supporting if under EVERY option
P(N >= n | mu_0) < 0.05 and P(N_new >= n_new | mu_0,new) < 0.05; else silent.
Tails: Poisson, summed term by term in log space (exact for every mu).

THE READ (PREREG-DR4-WB1.md, Section 9, item 10; the data side's files as
calcs/dr4_wb1_data.py writes them):
  py -X utf8 calcs/dr4_wb1_test4.py read q [--resume]                (class real)
  py -X utf8 calcs/dr4_wb1_test4.py rehearse <workdir> <f|h> <data .npz>
        <gate A> <gate mark2> <gate B1> <gate mark3> [table set name] [--resume]
                                                                     (class rehearsal)
  (round 3: four gates, mark2 against manifest_A; the data side's status file
  <npz without .npz>_status.txt must read 'status: DONE', name the class and
  the npz's SHA-256; every gate's SHA-256 equals the meta's gate_<k>_sha256;
  all hashes are taken in the lock, the npz counts are loaded after the
  attempt file; letter g is refused, no wb1g table exists.)
  One code path (read_main: lock, attempt file, read_core); a class changes
  names, markers and the table set, never logic.
  THE LOCK (refusal: exit 3, nothing written, the attempt not used up): class
  real: WB1_T4_READ=GO, letter q, the fixed names data/dr4_wb1_data_all.npz,
  data/dr4_wb1_data_all_test4.csv, data/dr4_wb1_data_all_status.txt,
  data/dr4_wb1_gate_{A,mark2,B1,mark3}.txt, result
  data/dr4_wb1_test4_read_q.txt, attempt data/dr4_wb1_test4_attempt_q.txt.
  Class rehearsal: a stand-in letter, no path equal to a real name, outputs
  <workdir>/dr4_wb1_test4_rehearsal_{read,attempt}_<letter>.txt. Both: the
  result absent; the attempt file absent, or, with --resume only, present
  and recording the same hashes of every file the read opens (program, npz,
  per-pair file, status file, four gates, reader, queue log, every table
  file; the queue log's hash is recorded but at a resume the queue gate is
  passed again instead); a line 'resumed: <time>' is appended and the read
  runs from its start. An incomplete attempt record (damage or editing) is
  never a licence to read: every field present is still compared (a
  mismatch refuses; a repeated key makes a record incomplete); if they match,
  the record is copied aside under a numbered name (<attempt>.damaged.<n>),
  the original staying in place, and the
  final result 'outcome: NONE (FAILED (attempted): attempt record
  incomplete)' is published without a read (PREREG-DR4-WB1.md, Section 12).
  Exit codes: 0 a word; 2 a FAILED record; 3 a refusal, nothing written;
  4 the result could not be published, nothing written, resumable; 5 another
  process published the result first, this one wrote no result. Attempt record and
  result are written to a temporary file of the process (flush, fsync) and
  published by an exclusive rename; a publish that fails after retries
  writes nothing (exit 4, resumable). The result carries 'resumes: <n>'; the npz meta (one JSON object, calcs/dr4_wb1_data.py) with class =
  the read's class, list = the letter, candidate_list, list_sha256, which = all,
  manifest_A, manifest_B1, test4_csv_sha256 (64 hex), n_pairs, the rehearsal
  marker present exactly for class rehearsal; the four gates by the pull
  script's gate_ok rule, restated (calcs/dr4_wb1_pull.py imports dr4_t3_build
  and dr4_wb1_model, which read the environment at import): gate A against
  (list_sha256, manifest_A), mark2 likewise, B1 and mark3 against
  (list_sha256, manifest_B1),
  a line 'list: <letter>', the marker line present exactly for class
  rehearsal; the queue log of the letter's tables (q: data/dr4_wb1_real.log;
  restated from calcs/dr4_wb1_decide.py gate_queue).
  THEN the attempt file, and every later exit but an interruption writes the
  complete result file (written whole or not at all):
  'outcome: supporting|silent|contradicting' (exit 0) or the FAILED record
  'outcome: NONE (FAILED (attempted): check failed: <name>)' /
  'outcome: NONE (FAILED (attempted): error: <type>)' (exit 2); a FAILED
  record is final for Test 4 (it moves no cell; a passing error loses the
  Test 4 reading). An interruption (a kill, KeyboardInterrupt) writes no
  result; the read is then resumed with --resume, and its outcome is the
  first complete result. Checks: the
  per-pair file's SHA-256 recomputed = meta test4_csv_sha256 (written as
  test4_csv_sha256:), its last column 'class' equal to the read's class in
  every row, bins and cells, the counts against the npz counts (the manifest's,
  built from kept_pairs.csv) and against the counts stored with every table.
  The result's header carries PREREG-DR4-WB1.md, Section 11: in this test the
  outcome is reported beside and moves no cell.

  py -X utf8 calcs/dr4_wb1_test4.py selftest [nsky]
      MOCK DATA ONLY, on the first candidate list's tables (wb1f*, r nested
      only) as stand-ins; every file it writes but its output lives in a NEW
      temporary directory made by the run and removed by its full name.
      Output data/dr4_wb1_test4_selftest_v11_n<nsky>.txt (never overwritten).
No GPU. No network. selftest opens no file of pair velocities.
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '2')
import csv
import glob
import hashlib
import io
import json
import re
import shutil
import sys
import tempfile
import time

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.special import logsumexp, gammaln
from scipy.stats import poisson

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
T0 = time.time()
PROGRAM_SHA = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()

# ------------------------------------------------------------ constants
SBINS = [(0.2, 2), (2, 6), (6, 20), (20, 50)]          # calcs/dr4_t3_loader.SBINS
VE = np.logspace(np.log10(0.02), np.log10(6.0), 21)    # stage9i L201-203
GE = np.linspace(0, 90, 7)
NV, NG = 20, 6
NB = 4
NC = NV*NG
WIDE6 = (2, 3)
BAND = (1.414, 1.67)                   # stage11g L131
OVER = (1.67, 2.2)                     # stage11g L132
GCUT = 75.0
IG_BAND = NG - 1
assert abs(GE[IG_BAND] - GCUT) < 1e-12
HLOG = float(np.log(VE[1]/VE[0]))
P_CONTRA, P_SUPPORT = 0.025, 0.05      # DR4.md L883-886
H6_LINE = 0.10                         # PREREG-DR4-WB1.md, Section 11: the first line (0.10)
B_LINE = 0.15                          # PREREG-DR4-WB1.md, Section 11: the second line (0.15), fixed before the run
WORDS = ('supporting', 'silent', 'contradicting')
CODE = {'supporting': 'SUP', 'silent': 'SIL', 'contradicting': 'CON'}
MARK = 'rehearsal: STAND-IN (checks only; no real mode accepts it)'   # calcs/dr4_wb1_real.py L64

ALLQ = (0, 1, 2, 3)
CLEAN = (0, 1, 2)
CLOSE_BINS, WIDE_BINS = (0,), (1, 2, 3)
POPS6 = (31, 101, 202, 303, 404, 505)
HALVES = (('A', (31, 202, 404)), ('B', (101, 303, 505)))
WEIGHTS = (0.10, 0.15, 0.20)
FC_LO, FC_HI = 0.10, 0.35
# WB4: the configuration of calcs/dr4_wb4_decide.py (WB2's form, PREREG-DR4-WB2.md, section 3, items 1, 3 and 4)
if any(os.environ.get(k) for k in ('WB2_AS_WB1', 'WB2_CFG', 'WB3_AS_WB2', 'WB3_CFG', 'WB4_AS_WB3')):   # WB4: + WB3's
    sys.exit('dr4_wb4_test4: WB2_AS_WB1 / WB2_CFG / WB3_AS_WB2 / WB3_CFG / WB4_AS_WB3 is set; this program has no '
             'mode of WB1, WB2 or WB3 (unset them)')
WB2_ID = False                 # WB4: WB1's identity mode of the copied program is not a mode of this one
TAG2 = 'wb4'
# WB4, in place of WB2's queue log of its new tables: the hash list of the merged and built tables
TABLES_SHA_LIST = os.path.join(ROOT, 'data', 'dr4_wb4_tables.sha256')     # written by calcs/dr4_wb4_join.py
# WB4: the noise-factor grid of the real set q (WB3's twelve nodes, then 23.1 and 32.3); load_half requires it
FPM_REAL = (0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0, 8.4, 11.8, 16.5, 23.1, 32.3)
# as calcs/dr4_wb4_decide.py: WB4_CFG names a test configuration for rehearsals; class real reads the repository's only
CFG2_PATH = os.path.abspath(os.environ.get('WB4_CFG') or os.path.join(ROOT, 'calcs', 'dr4_wb4_cfg.json'))
CFG2_OWN = os.path.normcase(CFG2_PATH) == os.path.normcase(os.path.abspath(os.path.join(ROOT, 'calcs', 'dr4_wb4_cfg.json')))
CFG2_SHA = hashlib.sha256(open(CFG2_PATH, 'rb').read()).hexdigest()
if not WB2_ID:
    _c2 = json.loads(open(CFG2_PATH, encoding='utf-8').read())
    if any('NOT FIXED' in json.dumps(_c2.get(k)) for k in ('clean', 'weights', 'box')):
        sys.exit(f'dr4_wb4_test4: {os.path.relpath(CFG2_PATH, ROOT)} holds NOT FIXED values; nothing read or written')
    CLEAN, WEIGHTS = tuple(_c2['clean']), tuple(_c2['weights'])
    FC_LO, FC_HI = float(_c2['box'][0]), float(_c2['box'][1])
M_DELTA = 0.10
DELTAS = (-M_DELTA, 0.0, M_DELTA)
FC_COARSE = (0.0, 0.10, 0.20, 0.35, 0.50, 0.70)
FC_FINE = (0.0, 0.10, 0.20, 0.35, 0.50, 0.70, 0.05, 0.15, 0.25, 0.30, 0.40, 0.45)
CFG = {
    'f': dict(list='f', set='', hs=(674, 730), rs=('n',), qlog=None),
    'h': dict(list='h', set='', hs=(674, 730), rs=('n', '0', '1'),
              qlog=os.path.join(ROOT, 'data', 'dr4_wb1.log')),
    'q': dict(list='q', set='', hs=(674, 730), rs=('n', '0', '1'),
              qlog=os.path.join(ROOT, 'data', 'dr4_wb1_real.log')),
}
REAL_LISTS = ('q',)                    # the real table set (calcs/dr4_wb1_real.sh: tags wb1q...)
THE = ('close', 'llin')
VARIANTS = [THE, ('close', 'lnv'), ('close', 'lin'), ('post', 'lnv'), ('best', 'lnv')]
VNAME = {('close', 'llin'): 'close-pair posterior, log-linear shares',
         ('close', 'lnv'): 'close-pair posterior, flat ln v shares (old rule)',
         ('close', 'lin'): 'close-pair posterior, flat v shares',
         ('post', 'lnv'): 'old: posterior on all bins incl. the wide pairs',
         ('best', 'lnv'): 'old: joint best node on all bins'}
PAIR_COLS = ('q', 'sbin', 'iv', 'ig', 'vt', 'gam_deg', 's_kau', 'in_edr3', 'class')   # calcs/dr4_wb1_data.py
REHEARSAL_LISTS = ('f', 'h')           # stand-in letters f, g, h; no wb1g table exists, so g is refused
CLASS_LISTS = {'real': REAL_LISTS, 'rehearsal': REHEARSAL_LISTS}
GATE_KINDS = (('A', 'manifest_A'), ('mark2', 'manifest_A'), ('B1', 'manifest_B1'),
              ('mark3', 'manifest_B1'))           # PREREG-DR4-WB1.md, Sections 9 and 10: each gate and its manifest
META_HEX = ('list_sha256', 'manifest_A', 'manifest_B1', 'test4_csv_sha256', 'gate_A_sha256',
            'gate_mark2_sha256', 'gate_B1_sha256', 'gate_mark3_sha256')
META_NEED = ('class', 'list', 'candidate_list', 'which', 'n_pairs') + META_HEX
H10_LINE = ('PREREG-DR4-WB1.md, Section 11: in this test the Test 4 outcome is reported beside and moves no cell '
            '(the code computes and writes it unchanged)')
SEED_SELFTEST = 20261234
OUT_SELF = os.path.join(ROOT, "data", f"dr4_{TAG2}_test4_selftest_v11.txt")
REAL_NAMES = dict(npz=os.path.join(ROOT, 'data', 'dr4_wb1_data_all.npz'),
                  csv=os.path.join(ROOT, 'data', 'dr4_wb1_data_all_test4.csv'),
                  out=os.path.join(ROOT, 'data', f'dr4_{TAG2}_test4_read_q.txt'),
                  attempt=os.path.join(ROOT, 'data', f'dr4_{TAG2}_test4_attempt_q.txt'),
                  status=os.path.join(ROOT, 'data', 'dr4_wb1_data_all_status.txt'))
if not WB2_ID:                  # WB4: the names the WB4 data side (calcs/dr4_wb4_data.py) writes after pull B2
    REAL_NAMES.update(npz=os.path.join(ROOT, 'data', 'dr4_wb4_data_all.npz'),
                      csv=os.path.join(ROOT, 'data', 'dr4_wb4_data_all_test4.csv'),
                      status=os.path.join(ROOT, 'data', 'dr4_wb4_data_all_status.txt'))
    # the real set q holds the nested unit only (calcs/dr4_wb2_decide.py SET_UNITS['q']; no wb1q...r0/r1 table exists):
    # WB1's ('n', '0', '1') would refuse the real read with "table files absent"
    CFG['q'] = dict(CFG['q'], rs=('n',))
    # WB4: the gate of the real set reads the hash list (its SHA-256 is recorded as queue_log_sha256)
    CFG['q'] = dict(CFG['q'], qlog=TABLES_SHA_LIST)
BOX_READ = []                   # WB2: the companion box in use at the read, from the B1 gate (set in the lock)
READER = os.path.join(ROOT, 'calcs', 'dr4_wb1_power_full.py')
GATES = {'A': os.path.join(ROOT, 'data', 'dr4_wb1_gate_A.txt'),
         'mark2': os.path.join(ROOT, 'data', 'dr4_wb1_gate_mark2.txt'),
         'B1': os.path.join(ROOT, 'data', f'dr4_{TAG2}_gate_B1.txt'),
         'mark3': os.path.join(ROOT, 'data', f'dr4_{TAG2}_gate_mark3.txt')}

LINES, CHECKS = [], []


def out(s=''):
    print(s, flush=True)
    LINES.append(str(s))


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f'{name}: {"PASS" if ok else "FAIL"} -- {txt}')


def rel(p):
    p = os.path.abspath(p)
    if p.lower().startswith(ROOT.lower() + os.sep):
        return os.path.relpath(p, ROOT).replace(os.sep, '/')
    return '<outside the repository>/' + os.path.basename(p)


# ------------------------------------------------------------ hashes
HASHES = {}


def sha_file(path, cache=True):
    path = os.path.abspath(path)
    if not cache or path not in HASHES:
        h = hashlib.sha256()
        with open(path, 'rb') as f:
            for blk in iter(lambda: f.read(1 << 24), b''):
                h.update(blk)
        if not cache:
            return h.hexdigest()
        HASHES[path] = h.hexdigest()
    return HASHES[path]


def tables_sha(paths):
    return hashlib.sha256('\n'.join(sorted(sha_file(p) for p in paths)).encode('ascii')).hexdigest()


# ------------------------------------------------------------ marg_q of the committed reader
def _reader_marg_q():
    raw = open(READER, 'rb').read()                          # one read: hashed and executed
    src = raw.decode('utf-8')
    i = src.index('\ndef marg_q(')
    j = src.index('\n\n\ndef ', i + 1)
    txt = src[i:j]
    ns = dict(np=np, logsumexp=logsumexp, CLOSE_BINS=CLOSE_BINS, WIDE_BINS=WIDE_BINS)
    exec(txt, ns)
    return (ns['marg_q'], hashlib.sha256(txt.encode('utf-8')).hexdigest()[:16],
            hashlib.sha256(raw).hexdigest())


MARG_Q, MARG_Q_SHA, READER_SHA = _reader_marg_q()


# ------------------------------------------------------------ shares and band probabilities
def cell_shares(lo, hi, rule='lnv'):
    sh = np.zeros(NV)
    for i in range(NV):
        a, b = VE[i], VE[i + 1]
        x0, x1 = max(a, lo), min(b, hi)
        if x1 <= x0:
            continue
        sh[i] = (np.log(x1/x0)/np.log(b/a)) if rule == 'lnv' else (x1 - x0)/(b - a)
    return sh


def cut_cells(lo, hi):
    """[(cell, u0, u1)] of the cells the interval [lo, hi) touches, u in ln v units of the cell"""
    res = []
    for i in range(NV):
        a, b = VE[i], VE[i + 1]
        x0, x1 = max(a, lo), min(b, hi)
        if x1 > x0:
            res.append((i, float(np.log(x0/a)/HLOG), float(np.log(x1/a)/HLOG)))
    return res


def loglin_share(t, u0, u1):
    t = np.clip(t, -30.0, 30.0)
    small = np.abs(t) < 1e-9
    ts = np.where(small, 1.0, t)
    val = (np.exp(ts*u1) - np.exp(ts*u0))/np.expm1(ts)
    return np.where(small, u1 - u0, val)


def band_prob(Pr, lo, hi, rule):
    """Pr (rows, NB*NC) cell probabilities -> (rows, NB) probability of [lo, hi)
    in the angle cell [75, 90] per separation bin (all bins; the caller keeps
    the wide ones)"""
    P5 = Pr.reshape(-1, NB, NV, NG)[..., IG_BAND]          # (rows, NB, NV)
    if rule in ('lnv', 'lin'):
        return (P5*cell_shares(lo, hi, rule)[None, None, :]).sum(axis=2)
    assert rule == 'llin', rule
    tot = 0.0
    for i, u0, u1 in cut_cells(lo, hi):
        if u0 <= 0.0 and u1 >= 1.0:
            tot = tot + P5[..., i]
            continue
        lp_ = np.log(np.maximum(P5[..., max(i - 1, 0)], 1e-300))
        ln_ = np.log(np.maximum(P5[..., min(i + 1, NV - 1)], 1e-300))
        t = (ln_ - lp_)/(2.0 if 0 < i < NV - 1 else 1.0)
        tot = tot + P5[..., i]*loglin_share(t, u0, u1)
    return tot


# ------------------------------------------------------------ Poisson tails, summed term by term
def _lt(i, mu):
    return i*np.log(mu) - mu - gammaln(i + 1.0)


def p_ge(k, mu):
    """P(N >= k), summed term by term in log space from k to max(k, mu) + 40
    + 40 sqrt(mu) (the last term asserted below e^-39 of the sum)"""
    k = int(k)
    if k <= 0:
        return 1.0
    if mu <= 0:
        return 0.0
    hi = int(max(k, mu) + 40 + 40*np.sqrt(mu + 1.0))
    lt = _lt(np.arange(k, hi + 1, dtype=float), mu)
    s = logsumexp(lt)
    assert lt[-1] - s < -39.0, (k, mu)
    return float(min(1.0, np.exp(s)))


def p_le(k, mu):
    k = int(k)
    if k < 0:
        return 0.0
    if mu <= 0:
        return 1.0
    return float(min(1.0, np.exp(logsumexp(_lt(np.arange(0, k + 1, dtype=float), mu)))))


# ------------------------------------------------------------ tables
def files(tag, pop):
    """calcs/stage4qg_read2.py files31 (law BE, directory data)"""
    return (os.path.join(ROOT, 'data', f'stage9i_tables_t3{tag}_{pop}_BE.npz'),
            os.path.join(ROOT, 'data', f'stage9i_lpp_t3{tag}_{pop}_BE.npy'))


def tag_of(cfg, h, w, r, p):
    """calcs/dr4_wb1_decide.py tag_of (q, h with r; f, g without)"""
    ww = f'{int(round(w*100)):02d}'
    L = cfg['list'] + cfg.get('set', '')
    if cfg['list'] in ('h', 'q'):
        if cfg['list'] == 'q':
            return f'wb4{L}{h}w{ww}r{r}p{p}'          # WB4: the merged or built tables (calcs/dr4_wb4_join.py)
        return f'wb1{L}{h}w{ww}r{r}p{p}'
    assert r == 'n', r
    return f'wb1{L}{h}w{ww}p{p}'


def all_table_files(cfg):
    return [f_ for h in cfg['hs'] for r in cfg['rs'] for w in WEIGHTS for p in POPS6
            for f_ in files(tag_of(cfg, h, w, r, p), p)]


def stored_counts(cfg):
    """the pair counts per stratum and bin stored with every table (npz D2)"""
    cq = None
    for h in cfg['hs']:
        for r in cfg['rs']:
            for w in WEIGHTS:
                for p in POPS6:
                    ft, _ = files(tag_of(cfg, h, w, r, p), p)
                    if not os.path.exists(ft):
                        return None, f'absent: {rel(ft)}'
                    with np.load(ft, allow_pickle=True) as z:
                        c = {q: np.asarray(z['D2'][q]).reshape(NB, -1).sum(axis=1)
                             .astype(np.int64) for q in ALLQ}
                    if cq is None:
                        cq = c
                    elif not all(np.array_equal(c[q], cq[q]) for q in ALLQ):
                        return None, f'counts differ in {rel(ft)}'
    return cq, ''


TABLE_CACHE = {}
USE_CACHE = [False]


def load_half(cfg, h, w, r, mem):
    """one half at one weight: per stratum the log of the population-averaged
    cell probability (power_full avg_runs) at amplitudes 0, 1 (0.8 if
    tabulated); grids taken from the files and required equal across them"""
    key = (cfg['list'], cfg.get('set', ''), h, w, r, tuple(mem))
    if USE_CACHE[0] and key in TABLE_CACHE:
        return TABLE_CACHE[key]
    a_idx, cq, dev, fpm0, sh0 = None, None, 0.0, None, None
    mms, paths = [], []
    for p in mem:
        ft, fl = files(tag_of(cfg, h, w, r, p), p)
        for f_ in (ft, fl):
            if not os.path.exists(f_):
                raise RuntimeError(f'absent: {rel(f_)}')
            sha_file(f_)
            paths.append(f_)
        with np.load(ft, allow_pickle=True) as z:
            ag = [float(x) for x in z['A_FINE']]
            fpm = tuple(float(x) for x in z['FPM'])
            nfc = len(z['LNPI'])
            c = {q: np.asarray(z['D2'][q]).reshape(NB, -1).sum(axis=1).astype(np.int64)
                 for q in ALLQ}
            ok_w = abs(float(z['wr']) - w) < 1e-12 and abs(float(z['eta']) - 1.05) < 1e-12
        m = np.load(fl, mmap_mode='r')
        if not ok_w or (fpm0 is not None and fpm != fpm0) or m.shape[4] != len(fpm) \
                or m.shape[2] != nfc or m.shape[8:] != (NB, NV, NG) or m.shape[0] != len(ag) \
                or (sh0 is not None and m.shape[2:8] != sh0):
            raise RuntimeError(f'{tag_of(cfg, h, w, r, p)}: grid or shape differs ({m.shape})')
        if cfg['list'] == 'q' and (len(fpm) != len(FPM_REAL)
                                   or max(abs(a_ - b_) for a_, b_ in zip(fpm, FPM_REAL)) > 1e-12):
            raise RuntimeError(f'{tag_of(cfg, h, w, r, p)}: stored FPM {fpm} is not the fourteen noise factors '
                               f'of WB4 {FPM_REAL}')      # WB4: the longer grid of the real set
        fpm0, sh0 = fpm, m.shape[2:8]
        ia = [ag.index(0.0), ag.index(1.0)] + ([ag.index(0.8)] if 0.8 in ag else [])
        if a_idx is None:
            a_idx, cq, amps = ia, c, [ag[i] for i in ia]
        if ia != a_idx or not all(np.array_equal(c[q], cq[q]) for q in ALLQ):
            raise RuntimeError('amplitude axis or pair counts differ between populations')
        mms.append(m)
    fcgrid = {6: FC_COARSE, 12: FC_FINE}.get(sh0[0])
    if fcgrid is None:
        raise RuntimeError(f'companion grid of {sh0[0]} nodes is not known')
    T = {}
    nan = False
    for q in ALLQ:
        P = None
        for m in mms:
            x = np.asarray(m[a_idx, q], dtype=float)
            nan |= bool(np.isnan(x).any())
            e = np.exp(x)
            P = e if P is None else P + e
        P /= len(mms)
        ps = P.reshape(P.shape[:-2] + (-1,)).sum(axis=-1)
        dev = max(dev, float(np.nanmax(np.abs(ps - 1.0))) if not nan else np.inf)
        T[q] = np.log(P.reshape(-1, NB*NC))
        del P
    res = dict(T=T, sh=sh0, cq=cq, dev=dev, amps=amps, paths=paths, nan=nan, fcgrid=fcgrid,
               fpm=fpm0)
    if USE_CACHE[0]:
        TABLE_CACHE[key] = res
    return res


def sector_pairs(grid, box=None):
    """the prior box (PREREG-DR4-WB1.md, Section 11: marginalized as in the read): WB2 takes the read's prior,
    calcs/dr4_wb2_decide.py box_pairs: flat over the kept (f_c, f_w) pairs, in its order (f_w within 0-0.50);
    box None = (FC_LO, FC_HI)"""
    lo, hi = box if box is not None else (FC_LO, FC_HI)
    fcs = [i for i, x in enumerate(grid) if lo - 1e-9 <= x <= hi + 1e-9]
    pairs = []
    for i in fcs:
        for dl in DELTAS:
            for j, x in enumerate(grid):
                if abs(x - (grid[i] + dl)) < 1e-9 and -1e-9 <= x <= 0.50 + 1e-9:
                    pairs.append((i, j))
    return pairs, np.full(len(pairs), -np.log(len(pairs)))


# ------------------------------------------------------------ the expectation
RULES = ('llin', 'lnv', 'lin')


def unit_expect(tabs_w, Hq, Nq, pairs, lp, gate=None, marg=None):
    """-> res[(nuis, rule, ai)] = (band (S,), overshoot (S,))"""
    marg = marg or MARG_Q
    S = next(iter(Hq.values())).shape[0]
    ws_sorted = sorted(tabs_w.items())
    sh = ws_sorted[0][1]['sh']
    na = len(ws_sorted[0][1]['amps'])
    Zc_w, Ec_w = [], {}
    Zo_w, Eo_w, Mo_w, Eb_w = [], [], [], []
    for w, tab in ws_sorted:
        Zc = 0.0
        Ec = {}
        Zo, Eo, Mo, Eb = 0.0, 0.0, 0.0, 0.0
        for q in ALLQ:
            M = tab['T'][q]
            L = np.empty((S, NB, M.shape[0]))
            for b in range(NB):
                L[:, b] = Hq[q][:, b*NC:(b + 1)*NC] @ M[:, b*NC:(b + 1)*NC].T
            L = L.reshape((S, NB, na) + sh)
            Pr = np.exp(M)
            Ex = {}
            for r in RULES + ('over',):
                pb = (band_prob(Pr, *OVER, 'llin') if r == 'over' else band_prob(Pr, *BAND, r))
                pb = pb.reshape((na,) + sh + (NB,))
                Ex[r] = np.stack([np.einsum('a...b,sb->sa...', pb[:, jw][..., list(WIDE6)],
                                            Nq[q][:, list(WIDE6)]) for _, jw in pairs], 2)
            Lc = np.stack([L[:, 0, :, ic] for ic, _ in pairs], 2)
            zq = marg(L, pairs, CLOSE_BINS)
            if gate is not None:
                gate.append(float(np.max(np.abs(zq - logsumexp(Lc, axis=(4, 6))))))
            wq = np.exp(Lc - zq[:, :, :, :, None, :, None, :])
            for r in Ex:
                Ec[r] = Ec.get(r, 0.0) + (wq*Ex[r]).sum(axis=(4, 6))
            if q in CLEAN:
                Zc = Zc + zq
            La = np.stack([L[:, 0, :, ic] + L[:, 1:, :, jw].sum(axis=1) for ic, jw in pairs], 2)
            za = logsumexp(La, axis=(4, 6))
            wa = np.exp(La - za[:, :, :, :, None, :, None, :])
            Zo = Zo + za
            Eo = Eo + (wa*Ex['lnv']).sum(axis=(4, 6))
            Lr = np.moveaxis(La, (4, 6), (-2, -1))
            Lr = Lr.reshape(Lr.shape[:-2] + (-1,))
            am = np.argmax(Lr, axis=-1)
            Mo = Mo + np.take_along_axis(Lr, am[..., None], -1)[..., 0]
            Er = np.moveaxis(Ex['lnv'], (4, 6), (-2, -1))
            Er = Er.reshape(Er.shape[:-2] + (-1,))
            Eb = Eb + np.take_along_axis(Er, am[..., None], -1)[..., 0]
            del L, La, Lc, wq, wa
        Zc_w.append(Zc + lp[None, None, :, None, None, None])
        for r in Ec:
            Ec_w.setdefault(r, []).append(Ec[r])
        Zo_w.append(Zo + lp[None, None, :, None, None, None])
        Eo_w.append(Eo); Mo_w.append(Mo); Eb_w.append(Eb)
    res = {}
    Zc = np.stack(Zc_w, 1)
    Zo, Mo = np.stack(Zo_w, 1), np.stack(Mo_w, 1)
    Eo, Eb = np.stack(Eo_w, 1), np.stack(Eb_w, 1)
    EC = {r: np.stack(v, 1) for r, v in Ec_w.items()}
    ax = (1, 2, 3, 4, 5)
    for ai in range(na):
        Za = Zc[:, :, ai]
        wt = np.exp(Za - logsumexp(Za, axis=ax, keepdims=True))
        over = (wt*EC['over'][:, :, ai]).sum(axis=ax)
        for r in RULES:
            res[('close', r, ai)] = ((wt*EC[r][:, :, ai]).sum(axis=ax), over)
        Za = Zo[:, :, ai]
        wt = np.exp(Za - logsumexp(Za, axis=ax, keepdims=True))
        res[('post', 'lnv', ai)] = ((wt*Eo[:, :, ai]).sum(axis=ax), np.full(S, np.nan))
        k = np.argmax(Mo[:, :, ai].reshape(S, -1), axis=1)
        res[('best', 'lnv', ai)] = (Eb[:, :, ai].reshape(S, -1)[np.arange(S), k],
                                    np.full(S, np.nan))
    return res


def all_units(cfg, Hq, Nq, Nnew, hooks=None, chunk=50):
    """expectations per (unit, half). hooks (self-test only, never set by the
    command line): 'tab' alters a loaded half (on a copy), 'marg' replaces marg_q"""
    hooks = hooks or {}
    E, Enew, meta, gate, paths = {}, {}, {}, [], []
    for h in cfg['hs']:
        for r in cfg['rs']:
            for hn, mem in HALVES:
                key = (f'H{h} r{r}', hn)
                tabs = {w: load_half(cfg, h, w, r, mem) for w in WEIGHTS}
                if 'tab' in hooks:
                    tabs = {w: hooks['tab'](t) for w, t in tabs.items()}
                w_ref = WEIGHTS[0]          # WB4: was tabs[0.15] (WB1/WB2 weight lists hold 0.15; WB4's holds 0.20 only)
                pairs, lp = sector_pairs(tabs[w_ref]['fcgrid'])
                S = next(iter(Hq.values())).shape[0]

                def run(Nx, g):
                    parts = [unit_expect(tabs, {q: Hq[q][s0:s0 + chunk] for q in Hq},
                                         {q: Nx[q][s0:s0 + chunk] for q in Nx}, pairs, lp, g,
                                         hooks.get('marg')) for s0 in range(0, S, chunk)]
                    return {k: tuple(np.concatenate([p[k][i] for p in parts]) for i in (0, 1))
                            for k in parts[0]}
                E[key] = run(Nq, gate)
                Enew[key] = E[key] if Nnew is None else run(Nnew, None)
                meta[key] = (max(t['dev'] for t in tabs.values()), tabs[w_ref]['cq'],
                             tabs[w_ref]['amps'], any(t['nan'] for t in tabs.values()))
                for t in tabs.values():
                    paths.extend(t['paths'])
                del tabs
    return E, Enew, meta, gate, sorted(set(paths))


# ------------------------------------------------------------ tails, options, word
def option_tails(n, n_new, mu0, mu1, mu0n):
    return (p_ge(n, mu1), p_le(n, mu1), p_ge(n, mu0), p_ge(n_new, mu0n))


def word_from(tails):
    if any(a < P_CONTRA or b < P_CONTRA for a, b, _, _ in tails):
        return 'contradicting'
    if all(c < P_SUPPORT and d < P_SUPPORT for _, _, c, d in tails):
        return 'supporting'
    return 'silent'


def options_of(E, var, ai, s, j=0):
    return np.array([float(r[var + (ai,)][j][s]) for r in E.values()])


def word_of_sky(E, Enew, var, s, n, n_new):
    mu0, mu1 = options_of(E, var, 0, s), options_of(E, var, 1, s)
    mu0n = options_of(Enew, var, 0, s)
    t = [option_tails(n, n_new, a, b, c) for a, b, c in zip(mu0, mu1, mu0n)]
    return word_from(t), t, mu0, mu1, mu0n


# ------------------------------------------------------------ the data side
def sbin_of(s_kau):
    """calcs/dr4_wb1_real.py sbin_of (L167-172), restated: [0.2, 2), [2, 6),
    [6, 20), [20, 50] kAU, the last upper end included"""
    b = np.full(len(s_kau), -1)
    for k, (lo, hi) in enumerate(SBINS):
        top = (s_kau <= hi) if k == len(SBINS) - 1 else (s_kau < hi)
        b[(s_kau >= lo) & top] = k
    return b


def parse_pairs(text):
    rd = csv.DictReader(io.StringIO(text))
    miss = [c for c in PAIR_COLS if c not in (rd.fieldnames or [])]
    if miss:
        raise ValueError(f'columns missing: {miss}')
    if (rd.fieldnames or [])[-1:] != ['class']:
        raise ValueError('the last column is not class')
    rows = list(rd)
    d = {c: np.array([float(r[c]) for r in rows], dtype=float) for c in PAIR_COLS if c != 'class'}
    d['class'] = np.array([r['class'] for r in rows], dtype=object)
    for c in ('q', 'sbin', 'iv', 'ig', 'in_edr3'):
        x = d[c]
        if not np.all(np.isfinite(x)) or not np.all(x == np.round(x)):
            raise ValueError(f'column {c}: not an integer in every row')
        d[c] = x.astype(np.int64)
    return d


def pairs_check(d):
    """-> list of failures. q in 1..4, in_edr3 in {0, 1}, finite values, sbin
    equal to the builder's bin of s_kau (so inside 0..3), angle in [0, 90],
    (iv, ig) equal to the cells of calcs/dr4_wb1_data.py cells()"""
    bad = []
    if len(d['q']) == 0:
        return ['no pairs']
    if not set(np.unique(d['q']).tolist()) <= {1, 2, 3, 4}:
        bad.append('q outside 1..4')
    if not set(np.unique(d['in_edr3']).tolist()) <= {0, 1}:
        bad.append('in_edr3 outside {0, 1}')
    fin = np.isfinite(d['vt']) & np.isfinite(d['gam_deg']) & np.isfinite(d['s_kau'])
    if not fin.all():
        bad.append(f'{int((~fin).sum())} pairs with a non-finite vt, angle or s')
    with np.errstate(invalid='ignore'):
        sb = sbin_of(d['s_kau'])
        mb = (sb != d['sbin']) | (sb < 0)
        if mb.any():
            bad.append(f'{int(mb.sum())} pairs whose sbin is not the builder\'s bin of s_kau')
        g = d['gam_deg']
        if not np.all((g[fin] >= 0) & (g[fin] <= 90)):
            bad.append('angle outside [0, 90]')
        x = np.clip(d['vt'], 0.021, 5.9)
        iv = np.searchsorted(VE, x, side='right') - 1
        iv[x == VE[-1]] = NV - 1
        ig = np.searchsorted(GE, g, side='right') - 1
        ig[g == GE[-1]] = NG - 1
    mis = (~fin) | (iv != d['iv']) | (ig != d['ig'])
    if mis.any():
        bad.append(f'{int(mis.sum())} pairs whose cells do not recompute')
    return bad


def counts_of(d):
    H, N, Nn = {}, {}, {}
    for q in ALLQ:
        m = d['q'] == q + 1
        h = np.zeros(NB*NC)
        np.add.at(h, d['sbin'][m]*NC + d['iv'][m]*NG + d['ig'][m], 1.0)
        H[q] = h[None, :]
        N[q] = h.reshape(NB, NC).sum(axis=1)[None, :]
        mn = m & (d['in_edr3'] == 0)
        Nn[q] = np.bincount(d['sbin'][mn], minlength=NB).astype(float)[None, :]
    wide = np.isin(d['sbin'], WIDE6)
    perp = d['gam_deg'] >= GCUT
    band = wide & perp & (d['vt'] >= BAND[0]) & (d['vt'] < BAND[1])
    over = wide & perp & (d['vt'] >= OVER[0]) & (d['vt'] < OVER[1])
    return H, N, Nn, int(band.sum()), int((band & (d['in_edr3'] == 0)).sum()), int(over.sum())


# ------------------------------------------------------------ gates
def gate_ok(path, kind, list_sha, man_sha):
    """calcs/dr4_wb1_pull.py gate_ok (L699-720 at 2026-12-18; kinds of GATE_KIND
    L122-123: A, mark2, B1, mark3), restated line by line"""
    if kind not in ('A', 'mark2', 'B1', 'mark3'):
        return False, f'{rel(path)}: no gate kind belongs to this name'
    if not (os.path.isfile(path) and not os.path.islink(path)):
        return False, f'{rel(path)}: not a regular file'
    raw = io.open(path, encoding='utf-8', newline='').read()
    lines = raw.split('\n')
    if lines[0] != f'kind: {kind}':
        return False, f"{rel(path)}: first line is not 'kind: {kind}'"
    if not raw.endswith('\n') or len(lines) < 2 or lines[-1] != '' or lines[-2] != 'PASS':
        return False, f'{rel(path)}: last line is not exactly PASS'
    if f'list_sha256: {list_sha}' not in lines:
        return False, f'{rel(path)}: does not name the list SHA-256'
    if man_sha is None or f'manifest_sha256: {man_sha}' not in lines:
        return False, f'{rel(path)}: does not name the manifest SHA-256'
    return True, ''


RECOVER = r'^\S+ recover {} tag '      # calcs/dr4_wb1_real_queue.py RECOVER, copied by value


def gate_queue(cfg, text=None):
    """the queue-log gate (calcs/dr4_wb1_decide.py gate_queue, with the recover
    rule of PREREG-DR4-WB1.md, Section 12 and calcs/dr4_wb1_real_queue.py state()):
    per table id only the lines after the id's last recover line count; the id
    is complete only if the last end line among them has exit 0 and the tag
    wb1<id>; a failed-gates line of the id anywhere in the log refuses"""
    L = cfg['list'] + cfg.get('set', '')
    if text is None and cfg['list'] == 'q':
        return gate_tables_list(cfg)               # WB4: the hash list in place of the queue log
    if text is not None:
        lines = text.split('\n')
    else:
        lines = io.open(cfg['qlog'], encoding='utf-8', errors='replace').read().splitlines() \
            if cfg['qlog'] and os.path.exists(cfg['qlog']) else []
    pe = re.compile(r'^\S+ end (' + re.escape(L) + r'\d+w\d+r[n01]p\d+) tag (\S+) exit (-?\d+);')
    pg = re.compile(r'^\S+ GATES FAILED in (' + re.escape(L) + r'\d+w\d+r[n01]p\d+);')
    gfail = {m.group(1) for m in (pg.match(l) for l in lines) if m}
    bad = []
    for h in cfg['hs']:
        for w in WEIGHTS:
            for r in cfg['rs']:
                for p in POPS6:
                    fid = f'{L}{h}w{int(round(w*100)):02d}r{r}p{p}'
                    rec = [i for i, l in enumerate(lines) if re.search(RECOVER.format(re.escape(fid)), l)]
                    after = lines[rec[-1] + 1:] if rec else lines
                    e = None
                    for l in after:
                        m = pe.match(l)
                        if m and m.group(1) == fid:
                            e = (m.group(2), int(m.group(3)))
                    if e is None or e[1] != 0 or e[0] != 'wb1' + fid or fid in gfail:
                        bad.append(fid)
    return bad


def gate_tables_list(cfg):
    """WB4, in place of the queue-log gate of the real set: every table file of the set (each H0, weight, unit and
    population; npz and npy) is named in data/dr4_wb4_tables.sha256 (lines '<sha256>  <data/name>', written by
    calcs/dr4_wb4_join.py) with its SHA-256 recomputed here; -> the files absent, not listed or of another hash
    (as calcs/dr4_wb4_decide.py gate_tables_list; an absent list refuses every file)"""
    listed = {}
    if os.path.isfile(TABLES_SHA_LIST):
        for ln in io.open(TABLES_SHA_LIST, encoding='utf-8').read().splitlines():
            m = re.match(r'^([0-9a-f]{64})  (\S+)$', ln)
            if m:
                listed[m.group(2).replace('\\', '/')] = m.group(1)
    bad = []
    for f_ in all_table_files(cfg):
        k = os.path.relpath(f_, ROOT).replace(os.sep, '/')
        if k not in listed or not os.path.isfile(f_) or sha_file(f_) != listed[k]:
            bad.append(k)
    return bad


# ------------------------------------------------------------ the read
class PublishFailed(Exception):
    """the exclusive publish of a file did not succeed; nothing was published"""


class PublishExists(PublishFailed):
    """the destination already exists (another process published first)"""


PUBLISH_TRIES, PUBLISH_WAIT = [5], [0.5]       # lists: the self-test shortens the wait


def _rm(p):
    try:
        os.remove(p)
    except OSError:
        pass


def publish(path, text, exclusive=True):
    """write text to a temporary file of this process beside path (flush, fsync)
    and rename it to path: exclusively (refused if path exists: os.rename on
    Windows, os.link and unlink elsewhere), or with exclusive False replacing
    path (os.replace). An OSError of the rename is retried PUBLISH_TRIES times,
    PUBLISH_WAIT seconds apart. Any failure (the temporary write included, or
    path existing) raises PublishFailed: nothing published, the temporary file
    removed. A kill leaves at most the temporary file, never a partial path."""
    part = f'{path}.{os.getpid()}.part'
    try:
        with io.open(part, 'w', encoding='utf-8', newline='\n') as f:
            f.write(text)
            f.flush()
            os.fsync(f.fileno())
    except Exception as e:
        _rm(part)
        raise PublishFailed(f'temporary write: {type(e).__name__}')
    last = None
    for _ in range(PUBLISH_TRIES[0]):
        if exclusive and os.path.exists(path):
            _rm(part)
            raise PublishExists(f'{rel(path)} exists')
        try:
            if not exclusive:
                os.replace(part, path)
            elif os.name == 'nt':
                os.rename(part, path)
            else:
                os.link(part, path)
                _rm(part)                                   # published once linked
            return
        except FileExistsError:
            _rm(part)
            raise PublishExists(f'{rel(path)} exists')
        except OSError as e:
            last = e
            time.sleep(PUBLISH_WAIT[0])
    _rm(part)
    raise PublishFailed(f'rename failed {PUBLISH_TRIES[0]} times: {type(last).__name__}')


class Result:
    def __init__(self, outp, letter, cls, meta, hashes, attempt=None):
        self.outp, self.R, self.failed, self.done, self.attempt = outp, [], [], False, attempt
        self.R.append(f'WB1 TEST 4 RESULT (calcs/dr4_wb1_test4.py, class {cls})')
        self.R.append(f'note: {H10_LINE}')
        self.R.append(f'class: {cls}')
        self.R.append(f'list: {letter}')
        self.R.append(f'candidate_list: {meta["candidate_list"]}')
        self.R.append(f'list_sha256: {meta["list_sha256"]}')
        for k, v in hashes.items():                         # every hash, all from the lock
            self.R.append(f'{k}: {v}')

    def need(self, name, ok, txt):
        txt = str(txt).replace('\r', ' ').replace('\n', ' ')
        self.R.append(f'check: {name} {"PASS" if ok else "FAIL"} -- {txt}')
        if not ok:
            self.failed.append(name)
        return ok

    def write(self, word=None, error=None, reason=None):
        """the lines are built locally and kept only if the exclusive publish
        succeeded; a failed publish raises PublishFailed (no result, no record);
        'resumes:' is counted from the attempt records read just before"""
        if self.done:
            return 2
        if reason is not None:
            oc, st = f'NONE (FAILED (attempted): {reason})', 2
        elif error is not None:
            oc, st = f'NONE (FAILED (attempted): error: {error})', 2
        elif self.failed or word is None:
            oc, st = f'NONE (FAILED (attempted): check failed: {self.failed[0] if self.failed else "unknown"})', 2
        else:
            oc, st = word, 0
        lines = list(self.R) + [f'resumes: {count_resumes(self.attempt)}', f'program_sha256: {PROGRAM_SHA}',
                                f'configuration_sha256: {CFG2_SHA}',
                                f'outcome: {oc}']
        publish(self.outp, '\n'.join(lines) + '\n', exclusive=True)
        self.R, self.done = lines, True
        return st


def read_core(res, cfg, cls, npz, csvp, meta, hashes, hooks=None):
    """everything after the attempt file; writes the result through res"""
    if not res.need('test4-csv-sha256', hashes['test4_csv_sha256'] == meta['test4_csv_sha256'],
                    'SHA-256 of the per-pair file (computed in the lock) = the meta\'s test4_csv_sha256'):
        return res.write()
    raw = open(csvp, 'rb').read()
    if not res.need('files-unchanged', hashlib.sha256(raw).hexdigest() == hashes['test4_csv_sha256']
                    and sha_file(npz, cache=False) == hashes['data_npz_sha256'],
                    'the per-pair file and the npz read now are those hashed in the lock'):
        return res.write()
    with np.load(npz, allow_pickle=False) as z:                    # the counts: after the attempt
        counts = np.asarray(z['counts'], dtype=np.int64)
    try:
        d = parse_pairs(raw.decode('utf-8'))
    except (ValueError, UnicodeDecodeError) as e:
        res.need('pairs-parse', False, str(e))
        return res.write()
    ncls = int(np.sum(d['class'] != cls))
    if not res.need('pairs-class', ncls == 0, f'every row of the per-pair file of class {cls} '
                    f'({ncls} rows of another class)'):
        return res.write()
    bad = pairs_check(d)
    if not res.need('pairs-cells', not bad, '; '.join(bad) if bad else
                    f'{len(d["q"])} pairs: builder\'s bins, finite values, cells recompute'):
        return res.write()
    H, N, Nn, nb, nbn, no = counts_of(d)
    res.R.extend(BOX_READ)
    res.R.append(f'counts: n_band {nb} n_band_new {nbn} n_over {no} pairs {len(d["q"])} '
                 f'pairs_new {int((d["in_edr3"] == 0).sum())}')
    hist = np.stack([H[q][0].reshape(NB, NV, NG) for q in ALLQ]).astype(np.int64)
    if not res.need('counts-manifest', counts.shape == hist.shape and np.array_equal(counts, hist)
                    and int(meta['n_pairs']) == len(d['q']),
                    'the per-pair file\'s cells per stratum, bin, speed and angle cell = the data side\'s '
                    'counts (built from the manifest kept_pairs.csv) and n_pairs'):
        return res.write()
    cq, why = stored_counts(cfg)
    if not res.need('counts-tables-stored', cq is not None and all(
            np.array_equal(cq[q], N[q][0].astype(np.int64)) for q in ALLQ),
            why or f'pairs per stratum and bin = the counts stored with every {cfg["list"]} table '
                   f'(the q tables are built from the same manifest)'):
        return res.write()
    same_new = all(np.array_equal(N[q], Nn[q]) for q in ALLQ)
    try:
        E, Enew, meta_t, g8, paths = all_units(cfg, H, N, None if same_new else Nn, hooks=hooks)
    except RuntimeError as e:
        res.need('tables', False, str(e))
        return res.write()
    res.need('tables-read', tables_sha(paths) == hashes['tables_sha256'],
             f'the {len(paths)} table files read are the same files as those hashed in the lock (tables_sha256; '
             f'the hashes come from the lock, a change between lock and read is not re-hashed)')
    res.need('G8-marg_q', max(g8) < 1e-9, f'largest |marg_q - own close-bin log-sum| {max(g8):.2e}')
    res.need('probs', all(np.isfinite(m[0]) and m[0] < 1e-9 and not m[3] for m in meta_t.values()),
             f'largest |sum - 1| {max(m[0] for m in meta_t.values()):.2e}')
    res.need('counts-tables', all(all(np.array_equal(m[1][q], N[q][0].astype(np.int64)) for q in ALLQ)
                                  for m in meta_t.values()), 'the tables read carry the read counts')
    if res.failed:
        return res.write()
    amps = next(iter(meta_t.values()))[2]
    w, tails, mu0, mu1, mu0n = word_of_sky(E, Enew, THE, 0, nb, nbn)
    for (key, t, a, b, c) in zip(E.keys(), tails, mu0, mu1, mu0n):
        res.R.append(f'option {key[0]} half {key[1]}: n {nb} mu_0 {a:.6f} mu_1 {b:.6f} n_new {nbn} '
                     f'mu_0_new {c:.6f} P_ge_mu1 {t[0]:.6g} P_le_mu1 {t[1]:.6g} P_ge_mu0 {t[2]:.6g} '
                     f'P_ge_new_mu0 {t[3]:.6g}')
    res.R.append(f'beside: overshoot expectations (close-pair posterior, log-linear) mu_0 '
                 f'{np.round(options_of(E, THE, 0, 0, 1), 4).tolist()} mu_1 '
                 f'{np.round(options_of(E, THE, 1, 0, 1), 4).tolist()}')
    if 0.8 in amps:
        res.R.append(f'beside: band expectation at amplitude 0.8 (close-pair posterior, log-linear) '
                     f'{np.round(options_of(E, THE, amps.index(0.8), 0), 4).tolist()}')
    for var in VARIANTS[1:]:
        wv, _, a, b, _ = word_of_sky(E, Enew, var, 0, nb, nbn)
        res.R.append(f'beside: {VNAME[var]}: reading code {CODE[wv]}; mu_0 {np.round(a, 4).tolist()} '
                     f'mu_1 {np.round(b, 4).tolist()}')
    return res.write(w)


def canon(p):
    return os.path.normcase(os.path.abspath(str(p)))


REAL_CANON = {canon(p) for p in list(REAL_NAMES.values()) + list(GATES.values())}


ATTEMPT_END = 'end: attempt record'
EXIT_WORD = {3: 'refused (nothing written)', 4: 'not published (nothing written, resumable)',
             5: 'another process published the result first (this one wrote nothing)'}


def count_resumes(attempt):
    """the 'resumed:' lines of the attempt record, read now (its copies aside repeat its lines)"""
    if attempt is None or not os.path.exists(attempt):
        return 0
    return sum(1 for l in open(attempt, 'rb').read().decode('utf-8', 'replace').splitlines()
               if l.startswith('resumed: '))


def lock(*a, **k):
    """the lock; an exception inside it is a refusal (exit 3, nothing written)"""
    try:
        return _lock(*a, **k)
    except Exception as e:
        return (False, f'error in the lock: {type(e).__name__}: {str(e)[:200]}', None, None, None, False)


def _lock(cls, env, letter, npz, csvp, gates, outp, attempt, set_name='', qlog_text=None,
          cfg_override=None, resume=False):
    """-> (ok, reason, meta, hashes, cfg, attempt_incomplete). Reads the npz meta
    (not its counts), the data side's status file, the four gates and the
    queue log, and hashes every file the read opens: the npz, the per-pair
    file, the status file, the four gates, the reader calcs/dr4_wb1_power_full.py,
    the queue log (when read) and every table file of the set (npz and npy);
    the program's own hash is recorded beside. No pair, no velocity, nothing
    computed.
    Class real: WB1_T4_READ=GO, letter q, every path the real name, no
    rehearsal marker anywhere. Class rehearsal: a stand-in letter, no path a
    real name, the output names carrying 'rehearsal', the marker in the meta
    and as a line of every gate. Same tests otherwise.
    Resume: every field the attempt record holds (a cut last line is not a
    field) must equal the current hash, the queue log's excepted (the gate is
    passed again); a record without all its fields or its end line is
    incomplete, and read_main then reads nothing (PREREG-DR4-WB1.md, Section 12)."""
    fail = lambda why: (False, why, None, None, None, False)
    if cls not in CLASS_LISTS:
        return fail(f'class {cls!r}')
    if letter not in CLASS_LISTS[cls]:
        return fail(f'list {letter!r}: class {cls} accepts {CLASS_LISTS[cls]} only')
    if cls == 'real':
        if env.get('WB1_T4_READ') != 'GO':
            return fail('WB1_T4_READ is not GO')
        want = dict(npz=npz, csv=csvp, out=outp, attempt=attempt, status=npz[:-4] + '_status.txt')
        if any(canon(want[k]) != canon(REAL_NAMES[k]) for k in want) or set(gates) != set(GATES) or \
                any(canon(gates[k]) != canon(GATES[k]) for k in GATES):
            return fail('a real read takes the real names only')
    else:
        if set(gates) != set(GATES):
            return fail(f'gates {sorted(gates)}, needed {sorted(GATES)}')
        paths = [npz, csvp, npz[:-4] + '_status.txt', outp, attempt] + list(gates.values())
        if any(canon(p) in REAL_CANON for p in paths):
            return fail('a rehearsal touches a real name')
        if not all('rehearsal' in os.path.basename(p) for p in (outp, attempt)):
            return fail('rehearsal outputs must carry the word rehearsal in their names')
    if os.path.exists(outp):
        return fail(f'{rel(outp)} exists: the read has its complete result (the first complete result is the '
                    'outcome; PREREG-DR4-WB1.md, Section 12)')
    if os.path.exists(attempt) and not resume:
        return fail(f'{rel(attempt)} exists and no complete result: an interrupted read is resumed only with '
                    '--resume (PREREG-DR4-WB1.md, Section 12)')
    if resume and not os.path.exists(attempt):
        return fail('--resume: no attempt file, nothing to resume')
    if not os.path.exists(attempt) and glob.glob(glob.escape(attempt) + '.damaged.*'):
        return fail(f'{rel(attempt)} is absent but copies of a damaged attempt record exist beside it: '
                    'not a first read (PREREG-DR4-WB1.md, Section 12)')
    statp = npz[:-4] + '_status.txt'
    if not (npz.endswith('.npz') and os.path.isfile(npz) and os.path.isfile(csvp) and os.path.isfile(statp)):
        return fail(f'{rel(npz)}, {rel(csvp)} or {rel(statp)} absent')
    hashes = dict(data_npz_sha256=sha_file(npz, cache=False), test4_csv_sha256=sha_file(csvp, cache=False),
                  status_sha256=sha_file(statp, cache=False))
    st_lines = io.open(statp, encoding='utf-8').read().splitlines()
    if not st_lines or st_lines[0] != 'status: DONE' or f'class: {cls}' not in st_lines or \
            f'npz_sha256: {hashes["data_npz_sha256"]}' not in st_lines:
        return fail(f'{rel(statp)}: not status DONE of class {cls} naming the SHA-256 of the npz read')
    with np.load(npz, allow_pickle=False) as z:                    # the meta only, not the counts
        meta = json.loads(str(z['meta']))
    if not isinstance(meta, dict):
        return fail('meta is not one JSON object')
    miss = [k for k in META_NEED if meta.get(k) in (None, '')]
    if miss:
        return fail(f'meta keys missing or empty: {miss}')
    badhex = [k for k in META_HEX if not re.fullmatch(r'[0-9a-f]{64}', str(meta[k]))]
    if badhex:
        return fail(f'meta hashes not 64 hex digits: {badhex}')
    if meta['class'] != cls:
        return fail(f'meta class {meta["class"]!r}, this read is of class {cls}')
    if meta['list'] != letter:
        return fail(f'meta list {meta["list"]!r}, this read takes {letter!r}')
    if meta['which'] != 'all':
        return fail(f'meta which {meta["which"]!r}, needed all')
    if (meta.get('marker') == MARK) != (cls == 'rehearsal') or \
            (cls == 'real' and 'marker' in meta):
        return fail('rehearsal marker in the meta does not fit the class')
    for k, mk in GATE_KINDS:
        ok, why = gate_ok(gates[k], k, meta['list_sha256'], meta[mk])
        if not ok:
            return fail(f'gate {k}: {why}')
        lines = io.open(gates[k], encoding='utf-8').read().splitlines()
        if (MARK in lines) != (cls == 'rehearsal'):
            return fail(f'gate {k}: rehearsal marker {"present" if MARK in lines else "absent"}')
        if f'list: {letter}' not in lines:
            return fail(f'gate {k}: no line list: {letter}')
        hashes[f'gate_{k}_sha256'] = sha_file(gates[k], cache=False)
        if hashes[f'gate_{k}_sha256'] != meta[f'gate_{k}_sha256']:
            return fail(f'gate {k}: its SHA-256 differs from the data meta\'s gate_{k}_sha256')
    if not WB2_ID:
        # WB2 (M4): the companion box in use at the read (PREREG-DR4-WB1.md, Section 11: "as in the read") is b1's box,
        # named in the B1 gate whose hash the data side recorded; a real read without it is refused
        global FC_LO, FC_HI
        bx = [re.search(r'; box \(([0-9.]+), ([0-9.]+)\);', l) for l in io.open(gates['B1'], encoding='utf-8').read().splitlines()]
        bx = [m for m in bx if m]
        if len(bx) == 1:
            FC_LO, FC_HI = float(bx[0].group(1)), float(bx[0].group(2))
            BOX_READ[:] = [f'box in use (gate B1): ({FC_LO:g}, {FC_HI:g})']
        elif cls == 'real':
            return fail('gate B1: no single line naming the box in use')
        else:
            BOX_READ[:] = [f'box in use: the configuration\'s ({FC_LO:g}, {FC_HI:g}) (a rehearsal gate B1 names none)']
    hashes['reader_sha256'] = READER_SHA
    cfg = dict(cfg_override or CFG[letter], set=set_name)
    if cfg['qlog'] is not None or qlog_text is not None:
        bad = gate_queue(cfg, text=qlog_text)
        if bad:
            return fail(f'queue log: {bad[:4]}')
        if qlog_text is None:
            hashes['queue_log_sha256'] = sha_file(cfg['qlog'], cache=False)
    tfiles = all_table_files(cfg)
    absent = [f_ for f_ in tfiles if not os.path.isfile(f_)]
    if absent:
        return fail(f'{len(absent)} table files absent, e.g. {rel(absent[0])}')
    hashes['tables_sha256'] = tables_sha(tfiles)
    incomplete = False
    if resume:                                              # the same program and every file the read opens
        try:
            txt = open(attempt, 'rb').read().decode('utf-8')
        except UnicodeDecodeError:
            txt = ''
        lines = txt.splitlines()
        if txt and not txt.endswith('\n'):
            lines = lines[:-1]                              # a cut last line is not a field
        pairs_ = [l.split(': ', 1) for l in lines if ': ' in l]
        rec = dict(pairs_)
        keys = [k for k, _ in pairs_ if k != 'resumed']
        # every recorded field present is compared, every occurrence of it; the queue log is a gate, not an
        # identity: its hash is kept in the record but not required equal (the gate passed again above; the
        # tables carry the identity)
        want = {k: v for k, v in dict(hashes, program_sha256=PROGRAM_SHA).items() if k != 'queue_log_sha256'}
        diff = sorted({k for k, v in pairs_ if k in want and v != want[k]})
        if diff:
            return fail(f'--resume: {diff} differ from the hashes the attempt file records')
        complete = (bool(lines) and lines[0].startswith('attempt of the Test 4 read') and ATTEMPT_END in lines
                    and all(k in rec for k in list(want) + ['started', 'argv'])
                    and len(keys) == len(set(keys)))       # a repeated key: damaged
        incomplete = not complete                           # never a licence to read (read_main)
    return True, '', meta, hashes, cfg, incomplete


def read_main(cls, env, letter, npz, csvp, gates, outp, attempt, argv, set_name='', qlog_text=None,
              hooks=None, cfg_override=None, resume=False):
    """-> (exit status, reason). The lock refuses with 3 and writes nothing (a
    refused lock does not use up the attempt). After it the attempt record is
    published whole (with resume: a 'resumed: <time>' line appended, flushed
    and fsynced) and the read runs from its start; an incomplete record is
    copied aside under a numbered name (the original stays) and the final record 'outcome: NONE
    (FAILED (attempted): attempt record incomplete)' is published, without a
    read (PREREG-DR4-WB1.md, Section 12). Exit codes: 0 a word; 2 a FAILED
    record; 3 a refusal (nothing written); 4 the result could not be
    published (nothing written, resumable); 5 another process published the
    result first (this one wrote no result). An error of the program's own (an
    Exception) or a failed check writes the complete result with 'outcome:
    NONE (FAILED (attempted): ...)' (exit 2); for Test 4 this record is final
    (Test 4 moves no cell, so a passing error costs only the Test 4 reading).
    An interruption (KeyboardInterrupt, a kill) writes nothing, and a result
    whose publish fails (exit 4) is not written either: the attempt file stays
    without a result and the read may be resumed with the flag."""
    ok, why, meta, hashes, cfg, incomplete = lock(cls, env, letter, npz, csvp, gates, outp, attempt, set_name,
                                                  qlog_text, cfg_override, resume)
    if not ok:
        return 3, why
    res = Result(outp, letter, cls, meta, hashes, attempt)  # before the attempt: nothing can fail after it here
    now = time.strftime("%Y-%m-%dT%H:%M:%S")
    record = (f'attempt of the Test 4 read (class {cls}, list {letter})\nstarted: {now}\n'
              f'program_sha256: {PROGRAM_SHA}\nconfiguration_sha256: {CFG2_SHA}\n'
              + ''.join(f'{k}: {v}\n' for k, v in hashes.items())
              + f'argv: {" ".join(argv)}\n')
    try:                                                    # the attempt record: written whole, published by rename
        if not resume:
            publish(attempt, record + ATTEMPT_END + '\n', exclusive=True)
        elif incomplete:
            # an incomplete record (only damage or editing can make one): COPIED aside under a numbered name
            # (flush, fsync; exclusive), the original stays in place untouched; then only the FAILED result.
            # There is never a moment without an attempt file; a kill here leaves the same state for the next
            # --resume, which takes this branch again.
            raw = open(attempt, 'rb').read()
            n = 1
            while True:
                try:
                    with open(f'{attempt}.damaged.{n}', 'xb') as f:
                        f.write(raw)
                        f.flush()
                        os.fsync(f.fileno())
                    break
                except FileExistsError:
                    n += 1
        else:
            with io.open(attempt, 'a', encoding='utf-8', newline='\n') as f:
                f.write(f'resumed: {now}\n')
                f.flush()
                os.fsync(f.fileno())
    except (PublishFailed, OSError) as e:
        return 3, f'the attempt record could not be written ({type(e).__name__}: {e}); nothing read'
    if incomplete:
        try:
            return res.write(reason='attempt record incomplete'), ''
        except PublishExists as e:
            return 5, f'a result was already published by another process ({e}); this process wrote no result'
        except PublishFailed as e:
            return 4, f'the FAILED record could not be published ({e}); no result, the read stays resumable'
    try:
        return read_core(res, cfg, cls, npz, csvp, meta, hashes, hooks=hooks), ''
    except PublishExists as e:
        return 5, f'a result was already published by another process ({e}); this process wrote no result'
    except PublishFailed as e:
        return 4, f'the result could not be published ({e}); no result, the read stays resumable'
    except Exception as e:                                  # an error of its own: a complete FAILED record
        if not res.done:
            msg = str(e).replace('\r', ' ').replace('\n', ' ')[:300]
            res.R.append(f'error: {type(e).__name__}: {msg}')
            try:
                return res.write(error=type(e).__name__), ''
            except PublishExists as e2:
                return 5, f'a result was already published by another process ({e2}); this process wrote no result'
            except PublishFailed as e2:
                return 4, f'the FAILED record could not be published ({e2}); no result, the read stays resumable'
        return 2, ''


# ------------------------------------------------------------ mock pairs
DENSITIES = ('lnv', 'steep', 'pchip')
DENS_TXT = {'lnv': 'flat in ln v within each cell',
            'steep': 'falling as exp(-4 x) in ln v, x from 0 at the lower to 1 at the upper cell edge',
            'pchip': 'smooth: the cumulative over ln v interpolated through the cell edges by a monotone '
                     'cubic (PCHIP) of the truth\'s own cell probabilities (neither flat nor log-linear)'}


def pairs_from_cells(rng, Hq_one, dens, Pw=None, edr3_frac=0.0):
    """one sky's cell counts {q: (NB*NC,)} -> per-pair exact values. The speed
    density applies to the band's region (bins 6-20 and 20-50 kAU, angle cell
    [75, 90]); elsewhere flat in ln v (the count does not depend on it). Pw
    {q: (NB, NC)} the truth's cell probabilities (for 'pchip')."""
    cols = {c: [] for c in PAIR_COLS}
    lnE = np.log(VE)
    for q in ALLQ:
        h = Hq_one[q].astype(np.int64)
        cell = np.repeat(np.arange(NB*NC), h)
        n = cell.size
        b, rem = np.divmod(cell, NC)
        iv, ig = np.divmod(rem, NG)
        x = rng.random(n)
        reg = np.isin(b, WIDE6) & (ig == IG_BAND)
        if dens == 'steep':
            x = np.where(reg, -np.log(1.0 - x*(1.0 - np.exp(-4.0)))/4.0, x)
        lnv = lnE[iv] + x*HLOG
        if dens == 'pchip':
            for bb in WIDE6:
                col = Pw[q][bb].reshape(NV, NG)[:, IG_BAND]
                cum = np.concatenate([[0.0], np.cumsum(col)])
                f = PchipInterpolator(lnE, cum)
                m = reg & (b == bb)
                for i in np.unique(iv[m]):
                    mi = np.nonzero(m & (iv == i))[0]
                    xs = np.linspace(lnE[i], lnE[i + 1], 257)
                    cs = f(xs)
                    cs = np.maximum.accumulate(cs)
                    tgt = cs[0] + x[mi]*(cs[-1] - cs[0])
                    lnv[mi] = np.interp(tgt, cs, xs)
        vt = np.exp(lnv)
        vt = np.minimum(np.maximum(vt, VE[iv]), np.nextafter(VE[iv + 1], 0))
        g = GE[ig] + rng.random(n)*(GE[ig + 1] - GE[ig])
        lo = np.array([s[0] for s in SBINS])[b]; hi = np.array([s[1] for s in SBINS])[b]
        s = np.minimum(np.exp(np.log(lo) + rng.random(n)*np.log(hi/lo)), np.nextafter(hi, 0))
        e = (rng.random(n) < edr3_frac).astype(np.int64)
        for c, v in (('q', np.full(n, q + 1)), ('sbin', b), ('iv', iv), ('ig', ig), ('vt', vt),
                     ('gam_deg', g), ('s_kau', s), ('in_edr3', e)):
            cols[c].append(v)
    d = {c: np.concatenate(v) for c, v in cols.items() if c != 'class'}
    for c in ('q', 'sbin', 'iv', 'ig', 'in_edr3'):
        d[c] = d[c].astype(np.int64)
    d['class'] = np.array(['rehearsal']*len(d['q']), dtype=object)
    return d


def csv_text(d, mutate=None):
    """the data side's format (calcs/dr4_wb1_data.py write_test4)"""
    rows = [','.join(PAIR_COLS)]
    for i in range(len(d['q'])):
        row = [str(int(d['q'][i])), str(int(d['sbin'][i])), str(int(d['iv'][i])), str(int(d['ig'][i])),
               repr(float(d['vt'][i])), repr(float(d['gam_deg'][i])), repr(float(d['s_kau'][i])),
               str(int(d['in_edr3'][i])), str(d['class'][i])]
        if mutate is not None:
            row = mutate(i, row)
            if row is None:
                continue
        rows.append(','.join(row))
    return '\n'.join(rows) + '\n'


def mock_data_prefix(TMP, name, d, text=None, meta_over=None, counts_over=None, gates=None, status=None):
    """a stand-in data side in the temporary directory: <prefix>.npz (counts,
    pairs, meta naming the gates' hashes), <prefix>_test4.csv, <prefix>_status.txt"""
    gates = gates or {k: os.path.join(TMP, f'gate_{k}.txt') for k in GATES}
    gh = {f'gate_{k}_sha256': (sha_file(p, cache=False) if os.path.isfile(p) else '0'*64)
          for k, p in gates.items()}
    prefix = os.path.join(TMP, name)
    txt = text if text is not None else csv_text(d)
    io.open(prefix + '_test4.csv', 'w', encoding='utf-8', newline='\n').write(txt)
    counts = np.zeros((4, NB, NV, NG), dtype=np.int64)
    np.add.at(counts, (d['q'] - 1, d['sbin'], d['iv'], d['ig']), 1)
    if counts_over is not None:
        counts = counts_over(counts)
    meta = dict(**{'class': 'rehearsal'}, list='f', list_sha256='aa'*32, candidate_list='v4',
                which='all', rot=1, manifest_A='a1'*32, manifest_B1='b1'*32, manifest_B2='b2'*32,
                test4_csv_sha256=hashlib.sha256(txt.encode('utf-8')).hexdigest(),
                n_pairs=int(len(d['q'])), marker=MARK, **gh)
    if meta_over:
        meta.update(meta_over)
        meta = {k: v for k, v in meta.items() if v is not None}
    np.savez(prefix + '.npz', counts=counts,
             pairs=np.stack([d['q'] - 1, d['sbin'], d['iv'], d['ig']], 1),
             meta=np.array(json.dumps(meta, sort_keys=True)))
    st = status or ['status: DONE', f'class: {meta.get("class")}', f'list: {meta.get("list")}',
                    f'npz_sha256: {sha_file(prefix + ".npz", cache=False)}']
    io.open(prefix + '_status.txt', 'w', encoding='utf-8', newline='\n').write('\n'.join(st) + '\n')
    return prefix


def mock_gates(TMP, tag='', marker=True, swap=False, mans=('a1'*32, 'b1'*32), letter='f'):
    """rehearsal gates: the rehearsal marker as second line, a stand-in letter"""
    g = {}
    for k in ('A', 'mark2', 'B1', 'mark3'):
        p = os.path.join(TMP, f'gate{tag}_{k}.txt')
        man = mans[0] if (k in ('A', 'mark2')) != swap else mans[1]
        io.open(p, 'w', encoding='utf-8', newline='\n').write(
            f'kind: {k}\n' + (MARK + '\n' if marker else '') + f'list: {letter}\n'
            f'list_sha256: {"aa"*32}\nmanifest_sha256: {man}\nPASS\n')
        g[k] = p
    return g


# ------------------------------------------------------------ selftest
def selftest(nsky):
    cfg = dict(CFG['f'])
    USE_CACHE[0] = True
    out(f'WB1 TEST 4 -- SELF-TEST ON MOCK SKIES (third version) -- {time.strftime("%Y-%m-%d %H:%M")}')
    out(f'program_sha256 {PROGRAM_SHA}; marg_q executed from {rel(READER)} (function text SHA-256, '
        f'first 16 hex, {MARG_Q_SHA})')
    out(f'configuration {rel(CFG2_PATH)} SHA-256 {CFG2_SHA}')
    out('STAND-IN TABLES: the first candidate list (wb1f*, H0 67.4 and 73.0, r nested only, weights '
        f'{"/".join(f"{w:.2f}" for w in WEIGHTS)} (WB4: the configuration\'s), populations 31 ... 505). Options here: 2 units x 2 halves = 4 (the read: 12).')
    out('STAND-IN COUNTS PER STRATUM AND BIN (checked, G9): the npz D2 histograms of the wb1f runs, built by '
        'calcs/stage9i_finealpha.py under calcs/dr4_wb1_run.py with WB1_SAMPLE=cand from '
        'data/edr3_binaries.fits.gz (EDR3 columns) wrapped by dr4_wb1_model.Blind (proper motions 0, radial '
        'velocities NaN), rows of data/dr4_t3b_sample_candidates.csv, separation from EDR3 sep_AU, strata '
        'from the EDR3 pair-maximum ruwe quartiles; every pair in the stand-in cell (v~ 1.0, 45 deg). '
        'No DR4 column enters.')
    out(f'LINES OF PREREG-DR4-WB1.md, SECTION 11: the first (contradicting under the law\'s central truth above '
        f'{H6_LINE:.2f} for either boost table: Test 4 does not enter SUPPORT\'s cell); the second (with the log-linear '
        f'expectation, contradicting under the law\'s central truth above {B_LINE:.2f} under any of the '
        f'three mock densities for either boost table: Test 4 moves no cell in this test, a DETECTION '
        f'takes the cell of a silent Test 4, +6, and Test 4 is reported beside only).')
    iv1 = int(np.searchsorted(VE, 1.0, side='right') - 1); ig45 = int(np.searchsorted(GE, 45.0, side='right') - 1)
    okd, nf = True, 0
    for f_ in all_table_files(cfg):
        if f_.endswith('.npz'):
            with np.load(f_, allow_pickle=True) as z:
                D2 = np.asarray(z['D2'], float)
            okd &= bool(np.all(D2.sum(axis=(2, 3)) == D2[:, :, iv1, ig45]))
            nf += 1
    notes_ok = True
    for t in glob.glob(os.path.join(ROOT, 'data', 'stage9i_finealpha_t3wb1f*.txt')):
        tx = io.open(t, encoding='utf-8', errors='replace').read()
        notes_ok &= ('sample cand (data/dr4_t3b_sample_candidates.csv' in tx and 'blinded' in tx
                     and 'STAND-IN DATA (a)' in tx)
    check('G9 stand-in provenance', okd and notes_ok,
          f'{nf} npz files: all pairs in the stand-in cell {okd}; run texts name cand, blinded, stand-in {notes_ok}')
    out('cut cells and positions (u in units of the cell\'s ln width): band ' + ', '.join(
        f'cell {i} [{a:.4f}, {b:.4f}]' for i, a, b in cut_cells(*BAND)) + '; overshoot ' + ', '.join(
        f'cell {i} [{a:.4f}, {b:.4f}]' for i, a, b in cut_cells(*OVER)))
    # G14: the log-linear share is exact on a log-linear density, tends to the flat share at slope 0
    P = np.zeros((1, NB*NC))
    t_true = -1.3
    lnE = np.log(VE)
    dens = np.exp(t_true*(lnE[:-1] - lnE[0])/HLOG)                 # cell integrals of exp(t x/h)
    cellp = dens*(np.expm1(t_true)/t_true)
    cellp /= cellp.sum()
    P.reshape(NB, NV, NG)[2, :, IG_BAND] = cellp
    exact = 0.0
    for i, u0, u1 in cut_cells(*BAND):
        exact += cellp[i]*(np.exp(t_true*u1) - np.exp(t_true*u0))/np.expm1(t_true)
    got = band_prob(P, *BAND, 'llin')[0, 2]
    flat = band_prob(P, *BAND, 'lnv')[0, 2]
    s0 = float(loglin_share(np.array(0.0), 0.2, 0.7))
    check('G14 log-linear share', abs(got - exact) < 1e-12*max(exact, 1e-300) + 1e-15 and abs(s0 - 0.5) < 1e-12,
          f'on a log-linear density (slope {t_true} per cell): rule llin {got:.10f}, exact {exact:.10f}, '
          f'flat ln v {flat:.10f}; at slope 0 the share of [0.2, 0.7] is {s0:.12f}')
    # G3
    worst, npairs = 0.0, 0
    for mu in (0.5, 4.2, 30.0, 80.0, 200.0, 744.0, 800.0, 1000.0, 3000.0):
        for k in (0, 1, 3, 9, 25, 60, 90, 150, 260, 700, 760, 950, 1050, 2900, 3100):
            npairs += 1
            for x, y in ((p_ge(k, mu), float(poisson.sf(k - 1, mu))),
                         (p_le(k, mu), float(poisson.cdf(k, mu)))):
                if abs(x - y) > 1e-15:
                    worst = max(worst, abs(x - y)/max(abs(x), abs(y)))
    check('G3 Poisson tails (log-space sums vs scipy, mu up to 3000)', worst < 1e-9,
          f'largest relative difference {worst:.2e} over {npairs} (k, mu) pairs, {2*npairs} comparisons '
          f'(both tails); P(N >= 1 | 1000) = {p_ge(1, 1000.0):.6f}')
    TMP = tempfile.mkdtemp(prefix='wb1_test4_selftest_')
    try:
        _selftest_body(cfg, nsky, TMP)
    finally:
        shutil.rmtree(TMP)
        out(f'temporary directory of this run removed: {not os.path.exists(TMP)}')
    nf = sum(1 for _, ok in CHECKS if not ok)
    out('')
    out(f'CHECKS: {len(CHECKS) - nf} PASS, {nf} FAIL. Processor time {time.process_time():.0f} s, '
        f'wall {time.time() - T0:.0f} s.')


def _selftest_body(cfg, nsky, TMP):
    fc = list(FC_COARSE)
    cq, _ = stored_counts(cfg)
    W0 = f'{int(round(WEIGHTS[0]*100)):02d}'      # WB4: the ids of the configuration's first weight
    qtext = '\n'.join(f'2026-12-19T00:00Z end q{h}w{int(round(w*100)):02d}r{r}p{p} tag '
                      f'wb1q{h}w{int(round(w*100)):02d}r{r}p{p} exit 0; x'
                      for h in (674, 730) for w in WEIGHTS for r in ('n', '0', '1') for p in POPS6)
    # G7: queue gate code (q ids)
    good = gate_queue(CFG['q'], text=qtext)
    bad1 = gate_queue(CFG['q'], text='\n'.join(qtext.split('\n')[1:]))
    # WB4: the ids of the configuration's first weight (WB2's text named w10 and an r1 id, neither in a set of
    # one weight and the nested unit)
    bad2 = gate_queue(CFG['q'], text=qtext + f'\n2026-12-19T00:00Z GATES FAILED in q730w{W0}rnp505; y')
    check('G7 queue-log gate code (q ids, synthetic log)', not good and bad1 == [f'q674w{W0}rnp31']
          and bad2 == [f'q730w{W0}rnp505'], f'complete -> open; one end missing -> {bad1}; failed gates -> {bad2}')
    # G7b: the recover rule (PREREG-DR4-WB1.md, Section 12); the pattern equal to the queue's own
    qsrc = io.open(os.path.join(ROOT, 'calcs', 'dr4_wb1_real_queue.py'), encoding='utf-8').read()
    mq = re.search(r"^RECOVER = r'([^']*)'", qsrc, re.M)
    X, Y = f'q674w{W0}rnp31', f'q674w{W0}rnp101'
    base = [l for l in qtext.split('\n') if f' end {X} ' not in l and f' end {Y} ' not in l]
    t_ = '2026-12-19T01:00:00Z'
    E_ = lambda i, c: f'{t_} end {i} tag wb1{i} exit {c}; duration 1 min 0 s'
    R_ = lambda i: f'{t_} recover {i} tag wb1{i}; removed 3 files'
    yok = [R_(Y), E_(Y, 0)]
    rcases = [('a: end 1, recover, end 0', [E_(X, 1), R_(X), E_(X, 0)], []),
              ('b: end 0, recover, nothing', [E_(X, 0), R_(X)], [X]),
              ('c: end 0, recover, end 1', [E_(X, 0), R_(X), E_(X, 1)], [X]),
              ('d: GATES FAILED, recover, end 0', [f'{t_} GATES FAILED in {X}; y', R_(X), E_(X, 0)], [X]),
              ('e: a recover line of another id after this id\'s end 0', [E_(X, 0)] + yok, []),
              ('e2: the other id recovered and not rebuilt', [E_(X, 0), E_(Y, 0), R_(Y)], [Y]),
              ('f: recover lines of other forms', [E_(X, 0), f'{t_} recover', f'{t_} recover {X}x tag z;',
                                                    'recover ' + X + ' tag wb1' + X], [])]
    rr = []
    for nm, extra, want in rcases:
        got = gate_queue(CFG['q'], text='\n'.join(base + (yok if 'e' not in nm[:2] else []) + extra))
        rr.append((nm, got, got == want))
    check('G7b recover rule of the queue log', mq is not None and mq.group(1) == RECOVER and all(x[2] for x in rr),
          f'RECOVER here {RECOVER!r}, in calcs/dr4_wb1_real_queue.py '
          f'{mq.group(1) if mq else None!r}; ' + '; '.join(f'{n} -> refused {g}' for n, g, _ in rr))

    # ---- mock skies: central truths, random nuisance nodes
    out('pairs per stratum and bin (stand-in counts): ' + '; '.join(f'Q{q + 1} {cq[q].tolist()}' for q in ALLQ)
        + f'; at s >= 6 kAU: {int(sum(cq[q][2] + cq[q][3] for q in ALLQ))}')
    # WB4: the truth's weight is the configuration's when 0.15 is not in it (one weight, 0.20)
    W_TRUTH = 0.15 if any(abs(w - 0.15) < 1e-9 for w in WEIGHTS) else WEIGHTS[0]
    out(f'truths: central (f_c 0.20, f_w 0.20, weight {W_TRUTH:.2f}), amplitude 0 and 1, each boost table, drawn from '
        'half A; per sky FF, KW, WS and per stratum FPM (six lowest nodes) and SQ at random')
    out('mock speed densities in the band region: ' + '; '.join(f'{k}: {v}' for k, v in DENS_TXT.items()))
    rng = np.random.default_rng(SEED_SELFTEST)
    truths = [(674, 0, 'Newton'), (674, 1, 'law'), (730, 0, 'Newton'), (730, 1, 'law')]
    skies = []
    for it, (h, ai, name) in enumerate(truths):
        tA = load_half(cfg, h, W_TRUTH, 'n', HALVES[0][1])
        sh, na = tA['sh'], len(tA['amps'])
        H = {q: np.zeros((nsky, NB*NC)) for q in ALLQ}
        mu_t = {r: np.zeros(nsky) for r in RULES}
        PW = []
        for k in range(nsky):
            ff, kw, ws = rng.integers(0, sh[1]), rng.integers(0, sh[3]), rng.integers(0, sh[5])
            pw = {}
            for q in ALLQ:
                fp, sq = rng.integers(0, 6), rng.integers(0, sh[4])
                rc, rw = (int(np.ravel_multi_index((ai, i_, ff, fp, kw, sq, ws), (na,) + sh))
                          for i_ in (fc.index(0.20), fc.index(0.20)))
                lpr = tA['T'][q][rw].copy()
                lpr[0:NC] = tA['T'][q][rc][0:NC]
                p = np.exp(lpr).reshape(NB, NC)
                p = p/p.sum(axis=1, keepdims=True)
                pw[q] = p
                for b in range(NB):
                    H[q][k, b*NC:(b + 1)*NC] = rng.multinomial(int(cq[q][b]), p[b])
                for r in RULES:
                    bp = band_prob(p.reshape(1, -1), *BAND, r)[0]
                    mu_t[r][k] += float(sum(cq[q][b]*bp[b] for b in WIDE6))
            PW.append(pw)
        nbd = {dn: np.zeros(nsky, dtype=np.int64) for dn in DENSITIES}
        okc = True
        for k in range(nsky):
            one = {q: H[q][k] for q in ALLQ}
            for dn in DENSITIES:
                d = pairs_from_cells(rng, one, dn, Pw=PW[k])
                okc &= not pairs_check(d)
                Hc, _, _, nb, _, _ = counts_of(d)
                okc &= all(np.array_equal(Hc[q][0], one[q]) for q in ALLQ)
                nbd[dn][k] = nb
        check(f'G4b per-pair values recompute their cells [{name} H{h}]', okc,
              f'{nsky} skies x 3 densities: pairs_check empty, counts_of histogram = the drawn cells')
        skies.append(dict(name=f'{name} central truth, boost table H{h}', law=(ai == 1), h=h, H=H,
                          nb=nbd, mu_t=mu_t, PW=PW))

    out('')
    out('SHARE RULE ERROR at each sky\'s own truth node: mean band count from exact values / mean expectation '
        'by rule (z = mean difference / its standard error)')
    for s_ in skies:
        for dn in DENSITIES:
            parts = []
            for r in ('llin', 'lnv'):
                dl = s_['nb'][dn] - s_['mu_t'][r]
                z = dl.mean()/(dl.std(ddof=1)/np.sqrt(nsky))
                parts.append(f'rule {r} {s_["nb"][dn].mean():.3f} / {s_["mu_t"][r].mean():.3f} = '
                             f'{s_["nb"][dn].mean()/s_["mu_t"][r].mean():.4f} (z {z:+.2f})')
                if dn == 'lnv' and r == 'lnv':
                    check(f'G1 exact-value count = flat-share expectation on a flat density [{s_["name"]}]',
                          abs(z) < 3.5, f'z {z:+.2f}')
            out(f'  {s_["name"]}, density {dn}: ' + '; '.join(parts))

    Hall = {q: np.concatenate([s_['H'][q] for s_ in skies]) for q in ALLQ}
    S = Hall[0].shape[0]
    Nall = {q: Hall[q].reshape(S, NB, NC).sum(axis=2) for q in ALLQ}
    t1 = time.time()
    E, Enew, meta, g8, paths = all_units(cfg, Hall, Nall, None)
    out(f'expectations of {S} mock skies under {len(E)} unit-halves: {time.time() - t1:.0f} s; '
        f'tables_sha256 {tables_sha(paths)} ({len(paths)} files)')
    check('G8 posterior uses the reader\'s marg_q (close bin)', max(g8) < 1e-9,
          f'largest |marg_q - own log-sum| {max(g8):.2e} over {len(g8)} blocks')
    check('G5 probabilities sum to 1', max(m[0] for m in meta.values()) < 1e-9,
          f'largest |sum - 1| {max(m[0] for m in meta.values()):.2e}')

    out('')
    out(f'RATES over {nsky} mock skies per truth: supporting / silent / contradicting; THE TEST = the close-pair posterior with the '
        f'log-linear shares; beside: the old flat ln v share')
    off = 0
    RATE = {}
    for s_ in skies:
        out(f'  truth {s_["name"]}:')
        for dn in DENSITIES:
            for var in (THE, ('close', 'lnv')):
                cnt = {w: 0 for w in WORDS}
                for k in range(nsky):
                    n = int(s_['nb'][dn][k])
                    cnt[word_of_sky(E, Enew, var, off + k, n, n)[0]] += 1
                RATE[(s_['name'], var, dn)] = cnt
                lab = ('THE TEST (log-linear)' if var == THE else 'beside (old flat ln v)')
                out(f'    density {dn:<6} {lab:<24}: {cnt["supporting"]/nsky:.3f} / {cnt["silent"]/nsky:.3f} / '
                    f'{cnt["contradicting"]/nsky:.3f}   mean n {s_["nb"][dn].mean():.2f}')
        for var in VARIANTS[2:]:
            cnt = {w: 0 for w in WORDS}
            for k in range(nsky):
                n = int(s_['nb']['lnv'][k])
                cnt[word_of_sky(E, Enew, var, off + k, n, n)[0]] += 1
            out(f'    density lnv    beside: {VNAME[var]:<46}: {cnt["supporting"]/nsky:.3f} / '
                f'{cnt["silent"]/nsky:.3f} / {cnt["contradicting"]/nsky:.3f}')
        m0 = np.mean([options_of(E, THE, 0, off + k).mean() for k in range(nsky)])
        m1 = np.mean([options_of(E, THE, 1, off + k).mean() for k in range(nsky)])
        out(f'    mean over skies of the mean expectation over options (log-linear): mu_0 {m0:.2f}  mu_1 {m1:.2f}')
        off += nsky
    out(f'  binomial standard error of a share near 0.10 / 0.15: {np.sqrt(0.09/nsky):.3f} / '
        f'{np.sqrt(0.1275/nsky):.3f}')
    law = [s_ for s_ in skies if s_['law']]
    lc = {(s_['h'], dn): RATE[(s_['name'], THE, dn)]['contradicting']/nsky for s_ in law for dn in DENSITIES}
    out('SECOND LINE (PREREG-DR4-WB1.md, Section 11): contradicting under the law\'s central truth with the log-linear expectation: ' +
        ', '.join(f'H{h} {dn} {v:.3f}' for (h, dn), v in sorted(lc.items())) + f' against {B_LINE:.2f} -> ' +
        ('CROSSED: Test 4 moves no cell in this test (a DETECTION takes the cell of a silent Test 4, +6); '
         'Test 4 is reported beside only' if any(v > B_LINE for v in lc.values()) else 'not crossed'))
    h6 = {s_['h']: RATE[(s_['name'], THE, 'lnv')]['contradicting']/nsky for s_ in law}
    out('FIRST LINE (PREREG-DR4-WB1.md, Section 11; flat mock density): ' + ', '.join(f'H{h} {v:.3f}' for h, v in sorted(h6.items()))
        + f' against {H6_LINE:.2f} -> ' + ('EXCEEDED' if any(v > H6_LINE for v in h6.values()) else 'not exceeded'))
    newt_s = max(RATE[(s_['name'], THE, dn)]['supporting']/nsky for s_ in skies if not s_['law']
                 for dn in DENSITIES)
    out(f'largest share supporting under the Newtonian truths (log-linear, any density): {newt_s:.3f}')

    # ---- END TO END through read_main (lock off for the stand-in letter), files in TMP
    out('')
    out('END TO END (read_main of class rehearsal, the read\'s own code path, on stand-in data sides and '
        'rehearsal gates in this run\'s temporary directory; list f tables)')
    gd = mock_gates(TMP)

    def RH(prefix, tag, gates=None, **kw):
        r_ = os.path.join(TMP, f'{tag}_dr4_wb1_test4_rehearsal_read_f.txt')
        a_ = os.path.join(TMP, f'{tag}_dr4_wb1_test4_rehearsal_attempt_f.txt')
        st, why = read_main('rehearsal', {}, 'f', prefix + '.npz', prefix + '_test4.csv', gates or gd,
                            r_, a_, ['selftest'], **kw)
        return st, why, r_, a_
    e2e_ok, form_ok = True, True
    cases = [(0, 0.0, 'pchip', False), (nsky, 0.0, 'steep', False), (3*nsky, 0.0, 'lnv', False),
             (nsky + 1, 0.10, 'pchip', False), (2, 0.0, 'lnv', True)]
    for j, (si, frac, dn, at50) in enumerate(cases):
        s_ = skies[si // nsky]
        one = {q: s_['H'][q][si % nsky] for q in ALLQ}
        d = pairs_from_cells(np.random.default_rng(SEED_SELFTEST + 100 + j), one, dn,
                             Pw=s_['PW'][si % nsky], edr3_frac=frac)
        if at50:
            i50 = np.nonzero(d['sbin'] == 3)[0][0]
            d['s_kau'][i50] = 50.0
        prefix = mock_data_prefix(TMP, f'e2e_{j}', d)
        st, why, res, att = RH(prefix, f'e2e{j}')
        body = io.open(res, encoding='utf-8').read().split('\n')
        oc = [l for l in body if l.startswith('outcome:')]
        bare = [l for l in body if not l.startswith('outcome:') and any(
            re.search(rf'\b{w}\b', l) for w in WORDS)]
        nopt = sum(1 for l in body if l.startswith('option '))
        heads = all(any(l.startswith(h_) for l in body) for h_ in
                    ('class: rehearsal', 'list: f', 'candidate_list: v4', 'list_sha256: ',
                     'test4_csv_sha256: ' + hashlib.sha256(open(prefix + '_test4.csv', 'rb').read()).hexdigest(),
                     'tables_sha256: ', 'program_sha256: ', 'counts: ', 'data_npz_sha256: ', 'gate_A_sha256: ',
                     'gate_mark2_sha256: ', 'reader_sha256: ' + READER_SHA, 'note: PREREG-DR4-WB1.md, Section 11',
                     'status_sha256: ', 'resumes: 0'))
        form_ok &= len(oc) == 1 and not bare and nopt == len(E) and heads and st == 0 \
            and os.path.exists(att)
        Hc, Nc, Nn, nb, nbn, no = counts_of(d)
        if frac == 0:
            wb = word_of_sky(E, Enew, THE, si, nb, nbn)[0]
        else:
            Eb, Ebn, _, _, _ = all_units(cfg, Hc, Nc, Nn)
            wb = word_of_sky(Eb, Ebn, THE, 0, nb, nbn)[0]
        e2e_ok &= oc == [f'outcome: {wb}']
        out(f'  case {j}: {s_["name"]}, density {dn}, share in EDR3 {frac:.2f}'
            + (', one pair at s = 50.0 kAU' if at50 else '') + f': n_band {nb} n_band_new {nbn}; '
            f'file "{oc[0] if oc else "?"}", batch route {CODE[wb]}; exit {st}')
    check('G11 result-file form', form_ok, 'attempt file written; one outcome line, no bare word '
          'elsewhere, one option line per unit-half; the note of Section 11, class, list, candidate_list, list_sha256, '
          'test4_csv_sha256 equal to the hash of the file read, data_npz_sha256, gate hashes, tables_sha256, '
          'program_sha256, counts present; exit 0')
    check('G12 file route = batch route (a sky with 10 per cent in EDR3; a pair at exactly 50.0 kAU accepted)',
          e2e_ok, 'the outcome of read_main equals the in-memory word on the same exact values')

    # ---- G10: the lock and the attempt file (real semantics)
    s_ = skies[0]
    one = {q: s_['H'][q][0] for q in ALLQ}
    d0 = pairs_from_cells(np.random.default_rng(SEED_SELFTEST + 300), one, 'lnv', Pw=s_['PW'][0])
    pre = mock_data_prefix(TMP, 'lock', d0)
    GO = {'WB1_T4_READ': 'GO'}
    lk = []

    def L(nm, cls='rehearsal', env=None, letter='f', want=3, prefix=None, gates=None, outp=None,
          attempt=None, prepare=None):
        tag = f'L{len(lk)}'
        r_ = outp or os.path.join(TMP, f'{tag}_dr4_wb1_test4_rehearsal_read_{letter}.txt')
        a_ = attempt or os.path.join(TMP, f'{tag}_dr4_wb1_test4_rehearsal_attempt_{letter}.txt')
        p_ = prefix or pre
        if prepare:
            prepare(r_, a_)
        pre_r, pre_a = os.path.exists(r_), os.path.exists(a_)
        st, why = read_main(cls, env or {}, letter, p_ + '.npz', p_ + '_test4.csv', gates or gd, r_, a_,
                            ['selftest'], cfg_override=CFG['f'])
        # a refused lock writes nothing and does not use up the attempt
        clean = st != 3 or (os.path.exists(r_) == pre_r and os.path.exists(a_) == pre_a)
        lk.append((nm, st, why[:70] if why else '-', st == want and clean))
    real_out = dict(outp=REAL_NAMES['out'], attempt=REAL_NAMES['attempt'])
    L('real, no GO', cls='real', letter='q')
    L('real, letter f', cls='real', env=GO, letter='f')
    L('real, letter h', cls='real', env=GO, letter='h')
    L('real, letter q, rehearsal-class inputs at stand-in paths', cls='real', env=GO, letter='q')
    L('rehearsal, letter q', letter='q')
    L('rehearsal writing the real result name', **real_out)
    L('rehearsal reading the real gate paths', gates=dict(GATES))
    L('rehearsal output without the word rehearsal', outp=os.path.join(TMP, 'result.txt'))
    L('attempt file exists', prepare=lambda r_, a_: io.open(a_, 'w').write('x'))
    L('result exists', prepare=lambda r_, a_: io.open(r_, 'w').write('x'))
    L('meta of class real', prefix=mock_data_prefix(TMP, 'm_real', d0, meta_over={'class': 'real', 'marker': None}))
    L('meta list q', prefix=mock_data_prefix(TMP, 'm_q', d0, meta_over=dict(list='q')))
    L('meta without the marker', prefix=mock_data_prefix(TMP, 'm_nomark', d0, meta_over=dict(marker=None)))
    L('meta without candidate_list', prefix=mock_data_prefix(TMP, 'm_nocl', d0, meta_over=dict(candidate_list=None)))
    L('meta hash not 64 hex', prefix=mock_data_prefix(TMP, 'm_hex', d0, meta_over=dict(manifest_A='xyz')))
    L('gates without the marker', gates=mock_gates(TMP, '_nm', marker=False))
    L('gates of letter q', gates=mock_gates(TMP, '_lq', letter='q'))
    L('manifests swapped (A names B1\'s)', gates=mock_gates(TMP, '_sw', swap=True))
    L('rehearsal, letter g (no g tables)', letter='g')
    L('gate mark2 absent from the set', gates={k: v for k, v in gd.items() if k != 'mark2'})
    L('meta names another mark2 gate hash', prefix=mock_data_prefix(TMP, 'm_g2', d0,
                                                                     meta_over=dict(gate_mark2_sha256='0'*64)))
    L('status FAILED', prefix=mock_data_prefix(TMP, 's_fail', d0, status=['status: FAILED (x)', 'class: rehearsal']))
    L('status names another npz', prefix=mock_data_prefix(TMP, 's_npz', d0, status=[
        'status: DONE', 'class: rehearsal', 'npz_sha256: ' + '0'*64]))
    L('all conditions met (rehearsal)', want=0)
    check('G10 lock: classes, letters, real names, attempt after the lock, meta, gates per manifest, marker',
          all(x[3] for x in lk), '; '.join(f'{n}: exit {s} ({o})' for n, s, o, _ in lk))
    for p_ in REAL_NAMES.values():
        if os.path.exists(p_):
            check('G10b no real name written', False, f'{rel(p_)} exists after the self-test')

    # ---- G13: failed checks write NONE and exit 2 (before and after the expectation)
    wide = np.nonzero(d0['sbin'] == 3)[0][0]
    iv19 = np.nonzero(d0['iv'] == 19)[0]
    C = {c: i for i, c in enumerate(PAIR_COLS)}

    def mut(i0, col, val):
        def f(i, row):
            if i == i0:
                row = list(row); row[C[col]] = val
            return row
        return f
    bad = [('sbin -1', dict(text=csv_text(d0, mut(wide, 'sbin', '-1'))), 'pairs-cells'),
           ('s_kau outside its bin', dict(text=csv_text(d0, mut(wide, 's_kau', repr(5.0)))), 'pairs-cells'),
           ('s_kau 50.5 kAU in bin 20-50', dict(text=csv_text(d0, mut(wide, 's_kau', repr(50.5)))), 'pairs-cells'),
           ('NaN vt in cell 19', dict(text=csv_text(d0, mut(int(iv19[0]) if iv19.size else wide, 'vt', 'nan'))),
            'pairs-cells'),
           ('a non-integer cell', dict(text=csv_text(d0, mut(wide, 'iv', '3.5'))), 'pairs-parse'),
           ('one row of class real', dict(text=csv_text(d0, mut(wide, 'class', 'real'))), 'pairs-class'),
           ('meta hash of another file', dict(meta_over=dict(test4_csv_sha256='0'*64)), 'test4-csv-sha256'),
           ('npz counts differ from the file', dict(counts_over=lambda c: c + (np.arange(c.size).reshape(c.shape) == 7)),
            'counts-manifest'),
           ('one pair dropped everywhere (tables\' stored counts differ)',
            dict(text=csv_text(d0, lambda i, row: None if i == wide else row), drop=wide), 'counts-tables-stored')]
    rep, g13 = [], True
    for j, (nm, kw_, want) in enumerate(bad):
        dd = d0
        if 'drop' in kw_:
            keep = np.arange(len(d0['q'])) != kw_.pop('drop')
            dd = {c: v[keep] for c, v in d0.items()}
        pre_j = mock_data_prefix(TMP, f'bad_{j}', dd, **kw_)
        st, _, r_, a_ = RH(pre_j, f'bad{j}')
        body = io.open(r_, encoding='utf-8').read().split('\n')
        oc = [l for l in body if l.startswith('outcome:')]
        ok = st == 2 and oc == [f'outcome: NONE (FAILED (attempted): check failed: {want})'] and \
            any(l.startswith('test4_csv_sha256: ') for l in body)
        g13 &= ok
        rep.append(f'{nm}: exit {st} {oc}')
    # after the expectation: the three checks, made to fail by self-test hooks
    def bad_probs(t):
        t2 = dict(t); T2 = dict(t['T']); T2[1] = T2[1] + 0.01; t2['T'] = T2; t2['dev'] = 1.0
        return t2

    def bad_counts(t):
        t2 = dict(t); c2 = {q: v.copy() for q, v in t['cq'].items()}; c2[2] = c2[2] + 1; t2['cq'] = c2
        return t2
    for nm, hk, want in (('marg_q replaced (G8)', dict(marg=lambda L, p, b: MARG_Q(L, p, b) + 1e-6), 'G8-marg_q'),
                         ('tables not normalized (probs)', dict(tab=bad_probs), 'probs'),
                         ('tables carry other counts', dict(tab=bad_counts), 'counts-tables')):
        st, _, r_, a_ = RH(pre, f'post{want}', hooks=hk)
        body = io.open(r_, encoding='utf-8').read().split('\n')
        oc = [l for l in body if l.startswith('outcome:')]
        ok = st == 2 and oc == [f'outcome: NONE (FAILED (attempted): check failed: {want})'] and \
            any(l.startswith('test4_csv_sha256: ') for l in body)
        g13 &= ok
        rep.append(f'{nm}: exit {st} {oc}')
    # an exception inside the read
    st, _, r_, a_ = RH(pre, 'exc', hooks=dict(
        marg=lambda L, p, b: (_ for _ in ()).throw(MemoryError('mock\nsecond line'))))
    body = io.open(r_, encoding='utf-8').read().split('\n')
    oc = [l for l in body if l.startswith('outcome:')]
    g13 &= st == 2 and oc == ['outcome: NONE (FAILED (attempted): error: MemoryError)'] and \
        'second line' not in body and any(l.startswith('test4_csv_sha256: ') for l in body) and \
        re.match(r'^NONE \(.*\)$', oc[0][len('outcome:'):].strip()) is not None   # the form cells accepts
    rep.append(f'an exception in the expectation (its message holding a newline): exit {st} {oc}')
    check('G13 every failed check and every error writes the FAILED record with test4_csv_sha256 and exits 2; '
          'newlines stripped', g13, '; '.join(rep))

    # ---- G15: interruption, publish failures, incomplete attempt records, resume
    def kill(L, p, b):
        raise KeyboardInterrupt('mock kill')

    def same(got, n):
        """equal to the uninterrupted result in every line but 'resumes:', which must read n"""
        a = [l for l in got.split('\n') if not l.startswith('resumes: ')]
        b = [l for l in ref.split('\n') if not l.startswith('resumes: ')]
        return a == b and f'resumes: {n}' in got.split('\n')
    real_rename = os.rename

    def rename_hook(mode):
        cnt = [0]

        def f(src, dst):
            if dst.endswith('_read_f.txt'):
                cnt[0] += 1
                if mode == 'kill':
                    raise KeyboardInterrupt('mock kill during the write')
                if mode == 'always' or cnt[0] == 1:
                    raise PermissionError('mock: the file is held by another process')
            return real_rename(src, dst)
        return f

    def read_res(r_):
        return io.open(r_, encoding='utf-8').read() if os.path.exists(r_) else ''

    def P(tag):
        return (os.path.join(TMP, f'{tag}_dr4_wb1_test4_rehearsal_read_f.txt'),
                os.path.join(TMP, f'{tag}_dr4_wb1_test4_rehearsal_attempt_f.txt'))
    r15 = []
    st, _, r_ref, a_ref = RH(pre, 'ref')
    ref = read_res(r_ref)
    r15.append(('uninterrupted: resumes 0, one outcome line', st == 0 and 'resumes: 0' in ref.split('\n')
                and sum(1 for l in ref.split('\n') if l.startswith('outcome:')) == 1))
    try:
        RH(pre, 'int', hooks=dict(marg=kill))
        r15.append(('interrupted read raises', False))
    except KeyboardInterrupt:
        r15.append(('interrupted read raises', True))
    r_i, a_i = P('int')
    r15.append(('after the kill: attempt file, no result', os.path.exists(a_i) and not os.path.exists(r_i)))
    st, why, _, _ = RH(pre, 'int')
    r15.append((f'second call without the flag refused ({why[:40]})', st == 3 and not os.path.exists(r_i)))
    io.open(r_i + '.part', 'w').write('a stale partial write')
    st, _, _, _ = RH(pre, 'int', resume=True)
    r15.append(('with --resume: complete, equal to the uninterrupted result, resumes 1', st == 0
                and same(read_res(r_i), 1)))
    st, _, _, _ = RH(pre, 'int', resume=True)
    r15.append(('a further --resume after the complete result refused', st == 3))
    st, _, _, _ = RH(pre, 'none', resume=True)
    r15.append(('--resume without an attempt file refused', st == 3))
    pre2 = mock_data_prefix(TMP, 'lock2', d0)
    try:
        RH(pre2, 'int2', hooks=dict(marg=kill))
    except KeyboardInterrupt:
        pass
    mock_data_prefix(TMP, 'lock2', d0, text=csv_text(d0, mut(wide, 'vt', repr(float(d0['vt'][wide]) * (1 + 1e-12)))))
    st, why, _, _ = RH(pre2, 'int2', resume=True)
    r15.append((f'--resume after the per-pair file changed refused ({why[:50]})', st == 3))
    old_wait = PUBLISH_WAIT[0]
    PUBLISH_WAIT[0] = 0.01
    try:
        os.rename = rename_hook('kill')                     # a KeyboardInterrupt during the publish
        try:
            RH(pre, 'intw')
            r15.append(('interrupt during the publish raises', False))
        except KeyboardInterrupt:
            r15.append(('interrupt during the publish raises', True))
        os.rename = real_rename
        r_w, a_w = P('intw')
        r15.append(('after it: attempt file, no result', os.path.exists(a_w) and not os.path.exists(r_w)))
        st, _, _, _ = RH(pre, 'intw', resume=True)
        r15.append(('resumed after it: equal to the uninterrupted result', st == 0 and same(read_res(r_w), 1)))
        os.rename = rename_hook('once')                     # a rename that fails once: retried
        st, _, r_o, _ = RH(pre, 'once')
        os.rename = real_rename
        r15.append(('a rename failing once: published on the retry, one outcome line, equal', st == 0
                    and same(read_res(r_o), 0)))
        os.rename = rename_hook('always')                   # a rename that always fails: nothing written
        st, why, r_a, a_a = RH(pre, 'always')
        os.rename = real_rename
        left = [f_ for f_ in os.listdir(TMP) if f_.startswith('always_') and f_.endswith('.part')]
        r15.append((f'a rename always failing: exit 4, no result, no FAILED record, no temporary file '
                    f'({why[:40]})', st == 4 and not os.path.exists(r_a) and os.path.exists(a_a) and not left))
        st, _, _, _ = RH(pre, 'always', resume=True)
        r15.append(('resumed after it: equal to the uninterrupted result', st == 0 and same(read_res(r_a), 1)))
    finally:
        os.rename = real_rename
        PUBLISH_WAIT[0] = old_wait
    # incomplete attempt records (damage or editing): never a licence to read (PREREG-DR4-WB1.md, Section 12)
    full = open(a_ref, 'rb').read()

    def noread(L, p, b):
        raise RuntimeError('the read ran')
    dup = [l for l in full.decode().splitlines() if l.startswith('data_npz_sha256: ')][0].encode() + b'\n'
    for tag, raw in (('empty', b''), ('trunc', full[:len(full)//2]),
                     ('noend', full.replace(ATTEMPT_END.encode() + b'\n', b'')), ('dupkey', full + dup)):
        r_x, a_x = P(tag)
        open(a_x, 'wb').write(raw)
        st, _, _, _ = RH(pre, tag)
        ok1 = st == 3
        st, _, _, _ = RH(pre, tag, resume=True, hooks=dict(marg=noread))
        body = read_res(r_x).split('\n')
        oc = [l for l in body if l.startswith('outcome:')]
        kept = os.path.exists(a_x + '.damaged.1') and open(a_x + '.damaged.1', 'rb').read() == raw \
            and open(a_x, 'rb').read() == raw               # copied aside, the original untouched
        r15.append((f'attempt record {tag}: refused without the flag; with it no read, the record copied aside, '
                    f'one FAILED outcome line', ok1 and st == 2 and kept
                    and oc == ['outcome: NONE (FAILED (attempted): attempt record incomplete)']
                    and any(l.startswith('resumes: ') for l in body)))
    # a kill between the copy and the publish of the FAILED record: the attempt file is still there
    r_k, a_k = P('kcopy')
    raw = full[:len(full)//2]
    open(a_k, 'wb').write(raw)
    PUBLISH_WAIT[0] = 0.01
    os.rename = rename_hook('kill')
    try:
        RH(pre, 'kcopy', resume=True)
        kraised = False
    except KeyboardInterrupt:
        kraised = True
    finally:
        os.rename = real_rename
        PUBLISH_WAIT[0] = old_wait
    state_ok = kraised and open(a_k, 'rb').read() == raw and os.path.exists(a_k + '.damaged.1') \
        and not os.path.exists(r_k)
    st_plain, _, _, _ = RH(pre, 'kcopy')
    st_res, _, _, _ = RH(pre, 'kcopy', resume=True)
    oc = [l for l in read_res(r_k).split('\n') if l.startswith('outcome:')]
    r15.append(('a kill between the copy and the publish: attempt file kept, no result; a plain read refused; '
                '--resume ends in the FAILED record', state_ok and st_plain == 3 and st_res == 2
                and oc == ['outcome: NONE (FAILED (attempted): attempt record incomplete)']
                and os.path.exists(a_k + '.damaged.2')))
    r_g2, a_g2 = P('gone')                                  # second guard: copies aside, no attempt file
    open(a_g2 + '.damaged.1', 'wb').write(raw)
    st, _, _, _ = RH(pre, 'gone')
    r15.append(('copies of a damaged record without an attempt file: a plain read refused', st == 3
                and not os.path.exists(r_g2) and not os.path.exists(a_g2)))
    r_x, a_x = P('trunc2')
    open(a_x, 'wb').write(full[:len(full)//2])
    io.open(r_x, 'w').write('x')
    st, _, _, _ = RH(pre, 'trunc2', resume=True)
    r15.append(('an incomplete attempt record with a result present refused', st == 3))
    r_x, a_x = P('trunc3')                                  # a present field that differs refuses
    bad_rec = full.replace(f'program_sha256: {PROGRAM_SHA}'.encode(), b'program_sha256: ' + b'0' * 64)
    open(a_x, 'wb').write(bad_rec[:len(bad_rec)//2])
    st, _, _, _ = RH(pre, 'trunc3', resume=True)
    r15.append(('an incomplete record whose present field differs refused, nothing written', st == 3
                and not os.path.exists(r_x) and not os.path.exists(a_x + '.damaged.1')))
    # two resumes: resumes 2
    try:
        RH(pre, 'two', hooks=dict(marg=kill))
    except KeyboardInterrupt:
        pass
    try:
        RH(pre, 'two', resume=True, hooks=dict(marg=kill))
    except KeyboardInterrupt:
        pass
    st, _, _, _ = RH(pre, 'two', resume=True)
    r15.append(('two resumes: complete, resumes 2', st == 0 and same(read_res(P('two')[0]), 2)))
    # another process publishes the result first: this one writes nothing, its own exit code
    r_p, a_p = P('race')

    def other(L, p, b):
        if not os.path.exists(r_p):
            io.open(r_p, 'w').write('the other process\'s result\n')
        return MARG_Q(L, p, b)
    st, why, _, _ = RH(pre, 'race', hooks=dict(marg=other))
    r15.append((f'a result published by another process first: exit 5, its file untouched ({why[:40]})', st == 5
                and read_res(r_p) == 'the other process\'s result\n'))
    # a line appended to the queue log after the attempt does not refuse a resume
    qlp = os.path.join(TMP, 'queue_rehearsal.log')
    io.open(qlp, 'w', newline='\n').write('\n'.join(
        f'2026-12-19T00:00Z end f{h}w{int(round(w*100)):02d}rnp{p} tag wb1f{h}w{int(round(w*100)):02d}rnp{p} exit 0; x'
        for h in (674, 730) for w in WEIGHTS for p in POPS6) + '\n')
    cfq = dict(CFG['f'], qlog=qlp)
    try:
        RH(pre, 'qlog', cfg_override=cfq, hooks=dict(marg=kill))
    except KeyboardInterrupt:
        pass
    io.open(qlp, 'a', newline='\n').write('2026-12-19T01:00Z stale lock removed\n')
    st, why, _, _ = RH(pre, 'qlog', cfg_override=cfq, resume=True)
    oc_q = [l for l in read_res(P('qlog')[0]).split('\n') if l.startswith('outcome:')]
    oc_r = [l for l in ref.split('\n') if l.startswith('outcome:')]
    r15.append((f'a line appended to the queue log after the attempt: resume runs ({why[:30]})', st == 0
                and oc_q == oc_r))
    # an exception inside the lock: a refusal
    pre3 = os.path.join(TMP, 'garbage')
    open(pre3 + '.npz', 'wb').write(b'not a zip file')
    io.open(pre3 + '_test4.csv', 'w').write('x\n')
    io.open(pre3 + '_status.txt', 'w', newline='\n').write(
        f'status: DONE\nclass: rehearsal\nnpz_sha256: {sha_file(pre3 + ".npz", cache=False)}\n')
    st, why, r_g, a_g = RH(pre3, 'garb')
    r15.append((f'an exception inside the lock: exit 3, nothing written ({why[:45]})', st == 3
                and not os.path.exists(r_g) and not os.path.exists(a_g)))
    check('G15 interruption, publish failures, incomplete attempt records and resume',
          all(ok for _, ok in r15), '; '.join(f'{n}: {ok}' for n, ok in r15))
    # G6
    T = lambda a, b, c, d_: (a, b, c, d_)
    w1 = word_from([T(0.3, 0.8, 0.01, 0.01), T(0.4, 0.7, 0.02, 0.02)])
    w2 = word_from([T(0.3, 0.8, 0.01, 0.01), T(0.4, 0.7, 0.20, 0.20)])
    w3 = word_from([T(0.3, 0.8, 0.01, 0.01), T(0.4, 0.01, 0.02, 0.02)])
    w4 = word_from([T(0.3, 0.8, 0.01, 1.0), T(0.4, 0.7, 0.02, 1.0)])
    check('G6 word logic', (w1, w2, w3, w4) == ('supporting', 'silent', 'contradicting', 'silent'),
          f'{w1}, {w2}, {w3}, {w4}')
    selftest_wb4(cfg, TMP)


def selftest_wb4(cfg, TMP):
    """WB4: G16, the hash-list gate of the real set (gate_tables_list) on a synthetic list of the stand-in files;
    G17, the real set's tables (wb4q<H>w20rnp<P>, both H0) read by this program's loader, when the list and every
    table exist (else printed as NOT RUN, no check)"""
    global TABLES_SHA_LIST
    keep = TABLES_SHA_LIST
    fl = all_table_files(cfg)
    rel_ = [os.path.relpath(f_, ROOT).replace(os.sep, '/') for f_ in fl]
    full = [f'{sha_file(f_)}  {r_}' for f_, r_ in zip(fl, rel_)]
    cases = []
    try:
        for nm, lines, want in (('complete', full, []), ('one line missing', full[1:], rel_[:1]),
                                ('one hash wrong', [('0' * 64) + full[2][64:]] + full[:2] + full[3:], rel_[2:3]),
                                ('a line with one space', [full[0].replace('  ', ' ', 1)] + full[1:], rel_[:1]),
                                ('list absent', None, rel_)):
            TABLES_SHA_LIST = os.path.join(TMP, f'g16_{len(cases)}.sha256')
            if lines is not None:
                io.open(TABLES_SHA_LIST, 'w', encoding='utf-8', newline='\n').write('# synthetic\n' + '\n'.join(lines) + '\n')
            got = gate_tables_list(cfg)
            cases.append((nm, len(got), got == want))
    finally:
        TABLES_SHA_LIST = keep
    check('G16 hash-list gate of the real set (WB4; synthetic lists of the stand-in files)', all(x[2] for x in cases),
          f'{len(fl)} files; ' + '; '.join(f'{n}: {k} refused, as expected {ok}' for n, k, ok in cases))
    cq_ = dict(CFG['q'])
    tq = all_table_files(cq_)
    miss = [rel(f_) for f_ in tq if not os.path.isfile(f_)]
    if miss or not os.path.isfile(TABLES_SHA_LIST):
        out(f'G17 NOT RUN (no check): the real set q needs {len(tq)} table files and {rel(TABLES_SHA_LIST)}; absent: '
            f'{len(miss)} files{" and the list" if not os.path.isfile(TABLES_SHA_LIST) else ""}'
            + (f', e.g. {miss[0]}' if miss else ''))
        return
    bad = gate_tables_list(cq_)
    rows, ok = [], not bad
    for h in cq_['hs']:
        for w in WEIGHTS:
            for hn, mem in HALVES:
                t = load_half(cq_, h, w, 'n', mem)
                good = (not t['nan'] and t['dev'] < 1e-9 and t['amps'][:2] == [0.0, 1.0])
                ok &= good
                rows.append(f'H0 {h} w {w:.2f} half {hn}: shape {t["sh"]}, amps {t["amps"]}, sum dev {t["dev"]:.1e}, '
                            f'NaN {t["nan"]}')
                del t
    check('G17 the real set q (WB4 tables, both H0) through the hash-list gate and this program\'s loader', ok,
          f'gate refuses {bad[:3]}; ' + '; '.join(rows))


# ------------------------------------------------------------ main
def main():
    args = sys.argv[1:]
    resume = '--resume' in args                             # PREREG-DR4-WB1.md, Section 12
    args = [a for a in args if a != '--resume']
    if resume and (not args or args[0] not in ('read', 'rehearse')):
        print('dr4_wb1_test4: --resume belongs to read and rehearse only')
        sys.exit(3)
    if args and args[0] == 'selftest' and len(args) in (1, 2, 3):
        nsky = int(args[1]) if len(args) >= 2 else 250
        lab = args[2] if len(args) == 3 else ''          # WB4: a label for a second run (letters and digits)
        if lab and not re.fullmatch(r'[A-Za-z0-9]+', lab):
            sys.exit('dr4_wb4_test4: the label takes letters and digits only')
        outp = OUT_SELF.replace('.txt', f'_n{nsky}' + (f'_{lab}' if lab else '') + '.txt')
        if os.path.exists(outp):
            sys.exit(f'dr4_wb1_test4: {rel(outp)} exists and is not overwritten')
        selftest(nsky)
        body = '\n'.join(LINES) + '\n'
        io.open(outp, 'w', encoding='utf-8').write(body)
        print(f'written {rel(outp)}; SHA-256 {hashlib.sha256(body.encode("utf-8")).hexdigest()}')
        sys.exit(0 if all(ok for _, ok in CHECKS) else 1)
    elif args and args[0] == 'read' and len(args) == 2:
        # class real: the fixed names (calcs/dr4_wb1_data.py, calcs/dr4_wb1_pull.py); letter q, table set q only
        letter = args[1]
        if not CFG2_OWN:
            print('dr4_wb4_test4: class real reads calcs/dr4_wb4_cfg.json only (WB4_CFG is for rehearsals); nothing read '
                  'or written')
            sys.exit(3)
        st, why = read_main('real', os.environ, letter, REAL_NAMES['npz'], REAL_NAMES['csv'], dict(GATES),
                            REAL_NAMES['out'], REAL_NAMES['attempt'], sys.argv, resume=resume)
        print(f'dr4_wb1_test4: exit {st}' + (f'; {EXIT_WORD.get(st, "")}: {why}' if why
                                             else f'; {rel(REAL_NAMES["out"])}'))
        sys.exit(st)
    elif args and args[0] == 'rehearse' and len(args) in (8, 9):
        # class rehearsal: the same lock and read in their rehearsal form
        workdir, letter, npz, ga, g2, gb, gm = (os.path.abspath(a) if i != 1 else a
                                                for i, a in enumerate(args[1:8]))
        set_name = args[8] if len(args) == 9 else ''
        if not npz.endswith('.npz'):
            print('dr4_wb1_test4: the data file must end in .npz; nothing written')
            sys.exit(3)
        if not os.path.isdir(workdir):
            print('dr4_wb1_test4: the rehearsal directory does not exist; nothing written')
            sys.exit(3)
        outp = os.path.join(workdir, f'dr4_wb1_test4_rehearsal_read_{letter}.txt')
        att = os.path.join(workdir, f'dr4_wb1_test4_rehearsal_attempt_{letter}.txt')
        st, why = read_main('rehearsal', os.environ, letter, npz, npz[:-4] + '_test4.csv',
                            dict(A=ga, mark2=g2, B1=gb, mark3=gm), outp, att, sys.argv, set_name=set_name,
                            resume=resume)
        print(f'dr4_wb1_test4: rehearsal exit {st}' + (f'; {EXIT_WORD.get(st, "")}: {why}' if why
                                                        else f'; {rel(outp)}'))
        sys.exit(st)
    else:
        print('usage: py -X utf8 calcs/dr4_wb1_test4.py selftest [nsky] | read q [--resume] | rehearse '
              '<workdir> <letter f|h> <data .npz> <gate A> <gate mark2> <gate B1> <gate mark3> [set] [--resume]')
        sys.exit(3)


if __name__ == '__main__':
    main()
