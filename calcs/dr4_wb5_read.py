# -*- coding: utf-8 -*-
"""
WB5, THE READ PROGRAM OF THE PLAIN TEST (spec of 2026-12-21 with its additions 1 and 2 and the items of the third outside
read). Newton (amplitude 0) against the Cadoni-Tuveri law at amplitude 1 on the SAME statistic, list, tables,
configuration, companion box and close-pair setting as WB4: T = lnZ(1) - lnZ(0) over the four separation bins, T_close
the same over the close bin alone, S = T - T_close (by the chain rule the log evidence ratio of the wide pairs given the
close ones), all by the engine of the frozen program calcs/dr4_wb4_decide.py, IMPORTED as a library (never edited, its
command line never run); its engine is calcs/dr4_wb1_power_full.py (read_sky_set with tcw=True returns T and Tclose;
its 'Twide' is the wide bins alone and is NOT S). T, S and the deviances use the clean strata of the configuration
(calcs/dr4_wb4_cfg.json: Q1 and Q2). Importing the frozen module sets T3_ROT=1 and changes the working directory to the
repository root (calcs/stage4qi_read.py, imported by the engine); this program uses absolute paths only.
Reference ensemble: the stored first run of WB4's power mark 3, data/dr4_wb4_decide_mark3.pkl (SHA-256 checked).
The data are loaded with the WB5 data side's own consumer, calcs/dr4_wb5_data.py load_data.

THE RULE is plain_letter(), plain_cell(), wide_k(), wide_falls() and outcome_of() below, with ONE switch RULE:
  V1: SUPPORT if T >= 10 in every reading, LIMIT if T <= -10 in every reading.
  V2: as V1, and S of the letter's sign (S > 0 for SUPPORT, S < 0 for LIMIT) in every reading.
  V3: SUPPORT if S >= 10 in every reading, LIMIT if S <= -10 in every reading.
  Anything else: no letter, cell 0. SUPPORT +3, LIMIT -3 (DETECTION_ON = True would add DETECTION at 25, +6).
  A T or S that is not finite: NOT AVAILABLE, cell 0, never a letter.
  The wide-pair fit: for the letter's hypothesis, per reading (H0 table h, half d), k = the number of the 500 reference
  deviances >= the sky's deviance of the wide bins (1, 2, 3) at the joint best node of the fit on all four bins. The
  letter falls iff for some h BOTH halves have k <= 4: "THE LETTER'S HYPOTHESIS DOES NOT FIT THE WIDE PAIRS", cell 0.
  If wide pairs were lost at the fetch, each reference sky (whose counts are stored, mark 3 CNT) is thinned to the read
  counts per stratum and bin (without replacement, seed THIN_SEED) and its deviance recomputed; with none lost the stored
  'wdev' is used unchanged.

MODES (every mode refuses if WB4_AS_WB3 or WB4_CFG is set)
  count [--run first|repeat]   the rule on the stored mock skies of WB4's power mark 3 (with --run: that run's T_close
                               only, cached in --work) -> data/dr4_wb5_count.txt
  stress [--truths a,b] [--k0 --k1] | stress combine   fresh mock skies -> parts in --work, data/dr4_wb5_stress.txt
  identity                     -> data/dr4_wb5_identity.txt, and data/dr4_wb5_gate.txt only if every check passes
  rehearse [--nboot n]         stand-in skies (class rehearsal) through read and beside -> data/dr4_wb5_read_rehearsal_*
  read [--resume]              the real read, once: the DECIDING record only -> data/dr4_wb5_read.txt, .pkl, .pkl.sha256
  beside                       everything else, a second record -> data/dr4_wb5_beside.txt, .pkl
The real sky's T is never printed or written before its deciding record is complete. No archive or network call. No
mode writes a name of WB1 to WB4 (wb5_write asserts it).
"""
import os
import sys
for _k in ('WB4_AS_WB3', 'WB4_CFG', 'WB2_AS_WB1', 'WB2_CFG', 'WB3_AS_WB2', 'WB3_CFG'):
    if os.environ.get(_k):
        sys.exit(f'dr4_wb5_read: the environment variable {_k} is set; the frozen module would honour it at import; '
                 'WB5 imports WB4 as it stands (unset it)')
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '1')
import argparse
import csv
import datetime
import glob
import io
import json
import pickle
import re
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, 'data')
sys.path.insert(0, HERE)
T0 = time.time()

_argv = sys.argv
sys.argv = [os.path.join(HERE, 'dr4_wb4_decide.py')]
import dr4_wb4_decide as D               # noqa: E402  the frozen program, as a library (it changes the working directory)
sys.argv = _argv
import numpy as np                       # noqa: E402

F = D.F
D.PRINT['quiet'] = True                  # the frozen module's own lines are never printed by this program
assert D.TEST == 'WB4' and D.TAG2 == 'wb4' and not D.WB4_ID, 'the frozen module did not import as WB4'
assert D.SEED['mark3'] == 1_020_261_221 and D.SEED['boot'] == 1_020_261_222 and D.SEED['rates'] == 2_020_261_223
import dr4_wb5_free as FREE              # noqa: E402  the guard G (another helper's module; imported, never copied or edited)
FREE_SHA = D.sha256_file(os.path.join(HERE, 'dr4_wb5_free.py'))

M3_PATH = os.path.join(DATA, 'dr4_wb4_decide_mark3.pkl')
M3R_PATH = os.path.join(DATA, 'dr4_wb4_decide_mark3_repeat.pkl')
M3_TXT = os.path.join(DATA, 'dr4_wb4_decide_mark3.txt')
M3R_TXT = os.path.join(DATA, 'dr4_wb4_decide_mark3_repeat.txt')
B1_PATH = os.path.join(DATA, 'dr4_wb4_decide_b1_all.pkl')
B1_DATA = os.path.join(DATA, 'dr4_wb1_data_B1.npz')          # WB4's close-pair data (its b1 job: wb4_jobs_b1_1222.json)
GATE_B1_WB4 = os.path.join(DATA, 'dr4_wb4_gate_B1.txt')
CFG_PATH = os.path.join(HERE, 'dr4_wb4_cfg.json')
TABLES_LIST = os.path.join(DATA, 'dr4_wb4_tables.sha256')
MANIFEST_B1 = os.path.join(DATA, 'dr4_wb1_pull_B1_20261220T040924Z', 'MANIFEST.sha256')
CAND = os.path.join(DATA, 'dr4_t3b_sample_candidates_v4.csv')
GATE = os.path.join(DATA, 'dr4_wb5_gate.txt')
REAL_DATA = os.path.join(DATA, 'dr4_wb5_data_all.npz')       # the WB5 data side's names (calcs/dr4_wb5_data.py PREFIX5)
OUT = dict(count=os.path.join(DATA, 'dr4_wb5_count.txt'), stress=os.path.join(DATA, 'dr4_wb5_stress.txt'),
           identity=os.path.join(DATA, 'dr4_wb5_identity.txt'), read=os.path.join(DATA, 'dr4_wb5_read'),
           beside=os.path.join(DATA, 'dr4_wb5_beside'))
REAL_MARK = D.MARK
WORK = dict(dir=os.environ.get('WB5_READ_WORK'))   # the work directory (--work or WB5_READ_WORK); never under data/

# ------------------------------------------------------------ the constants of WB5
RULE = 'V2G'                             # the main session's decision (addition 3): V2G; V1, V2, V3 (and V2S) printed
RULES = ('V1', 'V2', 'V3', 'V2G')
G_MIN = 5.0                              # V2G: G >= 5 in every reading (SUPPORT), G <= -5 (LIMIT)
G_OFFSETS = (-2, -1, 0, 1, 2)            # G = t_free of calcs/dr4_wb5_free.py with these offsets (addition 3)
T_SUP, T_LIM, T_DET = 10.0, 10.0, 25.0
DETECTION_ON = False
K_MAX = 4                                # falls at k <= 4 of 500 in both halves (= p < 0.01)
N_WDEV = 500
N_BOOT = 2000                            # beside only
LOST_MAX, LOST_SHARE = 56, 0.01          # the data side's final allowance (MAX_LOST, CELL_PERCENT over the clean strata)
STRESS_SEED = D.SEED['rates'] + 5_000_000_000      # 7,020,261,223: every seed of WB1 to WB4 lies below 5e9
REH_SEED = STRESS_SEED + 900_000
THIN_SEED = STRESS_SEED + 800_000
STRESS_LINE = 0.05
UPPER_CELL = 10                          # beside: "upper velocity cells" = cells 10..19 of the 20 (upper half by index)
NA = 'NOT AVAILABLE'
LETTER_FELL = "THE LETTER'S HYPOTHESIS DOES NOT FIT THE WIDE PAIRS"
CLEAN_LINE = (f'G = t_free(offsets={G_OFFSETS}) of calcs/dr4_wb5_free.py; clean strata of the configuration (T, T_close, S, G '
              f'and the deviances): '
              f'{", ".join(f"Q{q + 1}" for q in D.CLEAN)}')


# ------------------------------------------------------------ THE RULE
def plain_letter(Ts, Ss, rule=None, Gs=None):
    """the letter of the rule in force (or of `rule`) from the readings' T, S (and G for V2G); None = no letter; NA if any
    number the rule reads is not finite"""
    rule = rule or RULE
    if rule not in RULES:
        raise ValueError(f'the rule is one of {RULES}')
    Ts = np.asarray(Ts, float).ravel()
    Ss = np.asarray(Ss, float).ravel()
    if Ts.size == 0 or Ts.size != Ss.size:
        raise ValueError('T and S of the same readings are needed')
    fin = np.all(np.isfinite(Ts)) and np.all(np.isfinite(Ss))
    if rule == 'V2G':
        if Gs is None:
            raise ValueError('V2G needs G')
        Gs = np.asarray(Gs, float).ravel()
        if Gs.size != Ts.size:
            raise ValueError('G of the same readings is needed')
        fin = fin and np.all(np.isfinite(Gs))
    if not fin:
        return NA
    X = Ss if rule == 'V3' else Ts
    up_s = bool(np.all(Ss > 0)) if rule in ('V2', 'V2G') else True
    dn_s = bool(np.all(Ss < 0)) if rule in ('V2', 'V2G') else True
    if rule == 'V2G':
        up_s = up_s and bool(np.all(Gs >= G_MIN))
        dn_s = dn_s and bool(np.all(Gs <= -G_MIN))
    if DETECTION_ON and np.all(X >= T_DET) and up_s:
        return 'DETECTION'
    if np.all(X >= T_SUP) and up_s:
        return 'SUPPORT'
    if np.all(X <= -T_LIM) and dn_s:
        return 'LIMIT'
    return None


def plain_cell(letter):
    return {'DETECTION': 6, 'SUPPORT': 3, 'LIMIT': -3}.get(letter, 0)


def letter_hyp(letter):
    return 0.0 if letter == 'LIMIT' else 1.0


def wide_k(dev, ref):
    """the number of reference deviances at or above the sky's (unrounded floats)"""
    return int(np.sum(np.asarray(ref, float) >= float(dev)))


def wide_falls(kmap):
    """kmap {h: [k of each half read]}: the H0 tables in which every half read has k <= K_MAX; non-empty = falls"""
    return [h for h, ks in kmap.items() if len(ks) and all(k <= K_MAX for k in ks)]


def outcome_of(letter, fell):
    if letter == NA:
        return NA, 0
    if letter is None:
        return 'NO LETTER', 0
    if fell:
        return LETTER_FELL, 0
    return letter, plain_cell(letter)


def is_letter(x):
    return x in ('SUPPORT', 'LIMIT', 'DETECTION')


def selftest():
    """unit tests of every outcome of the rule functions (addition 1, B; addition 2, J)"""
    global DETECTION_ON
    r = []
    ref = np.arange(500, dtype=float)
    k4, k5 = wide_k(495.5, ref), wide_k(494.5, ref)
    r.append(('k counts ties, unrounded', k4 == 4 and k5 == 5 and wide_k(495.0, ref) == 5
              and wide_k(495.0 + 1e-12, ref) == 4))
    r.append(('k 4 and 4: falls', wide_falls({674: [k4, k4], 730: [100, 100]}) == [674]))
    r.append(('k 4 and 5: stands', wide_falls({674: [k4, k5], 730: [k5, k4]}) == []))
    r.append(('T exactly 10 counts (V1, V2), S exactly 10 (V3)',
              all(plain_letter([10.0] * 4, [0.5] * 4, v) == 'SUPPORT' for v in ('V1', 'V2'))
              and plain_letter([10.0] * 4, [10.0] * 4, 'V3') == 'SUPPORT'))
    r.append(('T exactly -10 counts', plain_letter([-10.0] * 4, [-0.5] * 4, 'V2') == 'LIMIT'
              and plain_letter([-10.0] * 4, [-10.0] * 4, 'V3') == 'LIMIT'))
    r.append(('V2 needs the sign of S in every reading', plain_letter([12.0] * 4, [0.5, 0.5, 0.5, -0.1], 'V2') is None
              and plain_letter([12.0] * 4, [0.5, 0.5, 0.5, 0.0], 'V2') is None
              and plain_letter([-12.0] * 4, [-0.5, -0.5, -0.5, 0.1], 'V2') is None
              and plain_letter([12.0] * 4, [0.5, 0.5, 0.5, -0.1], 'V1') == 'SUPPORT'))
    r.append(('V3 reads S only', plain_letter([1.0] * 4, [11.0] * 4, 'V3') == 'SUPPORT'
              and plain_letter([12.0] * 4, [9.0] * 4, 'V3') is None))
    r.append(('one reading short: no letter', plain_letter([12, 12, 12, 9.999999], [1.0] * 4, 'V1') is None
              and plain_letter([-12, -12, -12, -9.999999], [-1.0] * 4, 'V1') is None))
    r.append(('mixed signs: no letter', plain_letter([12, 12, -12, 12], [1, 1, -1, 1], 'V1') is None))
    r.append(('NaN or inf: NOT AVAILABLE', plain_letter([np.nan, 12, 12, 12], [1] * 4, 'V2') == NA
              and plain_letter([12] * 4, [1, 1, 1, np.inf], 'V2') == NA and outcome_of(NA, False) == (NA, 0)
              and plain_letter([12] * 4, [1] * 4, 'V2G', [5, 5, np.nan, 5]) == NA))
    r.append(('V2G: G exactly 5 counts, 4.999 in one reading does not', plain_letter([12] * 4, [1] * 4, 'V2G', [5.0] * 4)
              == 'SUPPORT' and plain_letter([12] * 4, [1] * 4, 'V2G', [5, 5, 5, 4.999]) is None
              and plain_letter([-12] * 4, [-1] * 4, 'V2G', [-5.0] * 4) == 'LIMIT'
              and plain_letter([-12] * 4, [-1] * 4, 'V2G', [-5, -5, -5, -4.999]) is None
              and plain_letter([12] * 4, [-1, 1, 1, 1], 'V2G', [9] * 4) is None
              and plain_letter([9.99, 12, 12, 12], [1] * 4, 'V2G', [9] * 4) is None))
    try:
        plain_letter([12] * 4, [1] * 4, 'V2G')
        r.append(('V2G without G refuses', False))
    except ValueError:
        r.append(('V2G without G refuses', True))
    r.append(('outcomes and cells', outcome_of('SUPPORT', False) == ('SUPPORT', 3) and outcome_of('LIMIT', False) ==
              ('LIMIT', -3) and outcome_of(None, False) == ('NO LETTER', 0) and outcome_of('SUPPORT', True) ==
              (LETTER_FELL, 0) and outcome_of('LIMIT', True) == (LETTER_FELL, 0) and plain_cell('DETECTION') == 6))
    r.append(('hypotheses', letter_hyp('LIMIT') == 0.0 and letter_hyp('SUPPORT') == 1.0
              and letter_hyp('DETECTION') == 1.0))
    keep = DETECTION_ON
    try:
        DETECTION_ON = False
        a_ = plain_letter([30.0] * 4, [1.0] * 4, 'V2')
        DETECTION_ON = True
        b_ = plain_letter([30.0] * 4, [1.0] * 4, 'V2')
        c_ = plain_letter([24.9, 30, 30, 30], [1.0] * 4, 'V2')
    finally:
        DETECTION_ON = keep
    r.append(('DETECTION only when switched on', a_ == 'SUPPORT' and b_ == 'DETECTION' and c_ == 'SUPPORT'))
    # decide(): the deciding function with every non-finite case (outside read 2026-12-21, item 1)
    ok_ref = np.arange(500, dtype=float)
    T4, S4, G4 = [12.0] * 4, [1.0] * 4, [6.0] * 4

    def fit_with(dv=100.0, ref=ok_ref, h2=None):
        return lambda a: {674: [(dv, ref), (100.0, ok_ref)], 730: [(100.0, ok_ref), (100.0, ok_ref)] if h2 is None else h2}
    hs = (674, 730)
    r.append(('decide: a letter stands', decide(T4, S4, G4, fit_with(), hs)['outcome'] == 'SUPPORT'))
    r.append(('decide: k <= 4 in both halves of one table falls',
              decide(T4, S4, G4, fit_with(495.5, ok_ref, [(495.5, ok_ref), (495.5, ok_ref)]), hs)['outcome'] == LETTER_FELL))
    r.append(('decide: non-finite D -> NOT AVAILABLE', decide(T4, S4, G4, fit_with(np.nan), hs)['outcome'] == NA
              and decide(T4, S4, G4, fit_with(np.inf), hs)['outcome'] == NA))
    r.append(('decide: 499 references -> NOT AVAILABLE', decide(T4, S4, G4, fit_with(100.0, ok_ref[:499]), hs)['outcome'] == NA))
    bad_ref = ok_ref.copy()
    bad_ref[7] = np.nan
    r.append(('decide: a non-finite reference -> NOT AVAILABLE', decide(T4, S4, G4, fit_with(100.0, bad_ref), hs)['outcome'] == NA))
    r.append(('decide: non-finite T, S or G -> NOT AVAILABLE, cell 0', all(
        decide(t, s_, g, fit_with(), hs)['outcome'] == NA and decide(t, s_, g, fit_with(), hs)['cell'] == 0
        for t, s_, g in (([np.nan] + T4[1:], S4, G4), (T4, [np.inf] + S4[1:], G4), (T4, S4, [np.nan] + G4[1:])))))
    r.append(('decide: no letter needs no fit', decide([1.0] * 4, S4, G4, lambda a: 1/0, hs)['outcome'] == 'NO LETTER'))
    return r


# ------------------------------------------------------------ files
LINES = []


def mask(s):
    s = str(s)
    for root_, tag_ in ((WORK['dir'], '<work>'), (ROOT, '<repo>')):
        if not root_:
            continue
        for v_ in sorted({root_, root_.replace('\\', '/'), root_.replace('\\', '\\\\')}, key=len, reverse=True):
            s = re.sub(re.escape(v_), lambda m_: tag_, s, flags=re.I)
    return s


def say(s=''):
    s = mask(s)
    LINES.append(s)
    print(s, flush=True)


def stamp():
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')


def sha_file(p):
    return D.sha256_file(p)


PROG_SHA = sha_file(os.path.abspath(__file__))


def rel(p):
    return mask(os.path.relpath(p, ROOT).replace(os.sep, '/'))


def wb5_write(path, data, work_ok=False):
    """the one writer: a new file only (never overwritten), dr4_wb5_* in data/ (or, with work_ok, a work file in the work
    directory given by --work); refuses every name of WB1 to WB4"""
    a = os.path.normpath(os.path.abspath(path))
    parts = [x.lower() for x in a.split(os.sep)]
    assert not any(x.startswith(('dr4_wb1', 'dr4_wb2', 'dr4_wb3', 'dr4_wb4')) for x in parts), f'a name of WB1-WB4: {path}'
    in_data = os.path.normcase(os.path.dirname(a)) == os.path.normcase(DATA) and os.path.basename(a).startswith('dr4_wb5_')
    wd = WORK['dir']
    in_work = bool(work_ok and wd) and os.path.normcase(a).startswith(os.path.normcase(os.path.abspath(wd)) + os.sep) \
        and not os.path.normcase(a).startswith(os.path.normcase(DATA) + os.sep)
    assert in_data or in_work, f'not a name this program writes: {path}'
    if isinstance(data, str):
        data = data.encode('utf-8')
    tmp = f'{a}.partial{os.getpid()}'
    with open(tmp, 'xb') as fo:
        fo.write(data)
        fo.flush()
        os.fsync(fo.fileno())
    os.rename(tmp, a)                    # refuses an existing destination on Windows
    return sha_file(a)


# the registered inputs, by their committed hashes (data/dr4_wb4_decide_mark3.pkl.sha256 and its result fields)
REGISTERED = dict(mark3='a6b86d0cf502157d95d548f89768d353030418cbe432b30d2184c8479cecf8c7',
                  list='df46c118e218d09a6bccd09747f1599ba088d0be91a8a65f7baef3a1acb1eae7',
                  close='80b5b2a9a74c359dd03173d451261f9e542d093d300bf30dcee923aaa61ac76a')
ENGINE_SHA = D.sha256_file(os.path.join(HERE, 'dr4_wb1_power_full.py'))


def load_m3(path=M3_PATH, first=True):
    """the reference ensemble: the registered first run by its committed hash, seed base and repeat False (first=True);
    the repeat (count only) by its own published .sha256 file and repeat True"""
    want = io.open(path + '.sha256', encoding='utf-8').read().split()[0]
    got = sha_file(path)
    if got != want or (first and got != REGISTERED['mark3']):
        sys.exit(f'dr4_wb5_read: {rel(path)} SHA-256 {got} is not the registered / published one')
    R, _ = D.load_input(path, ('mark3',), want_cls='real')
    if R['program'] != D.PROGRAM_SHA or R['configuration_sha256'] != D.CFG2_SHA:
        sys.exit('dr4_wb5_read: the reference ensemble was not written by this frozen program and configuration')
    if (R['repeat'] is not (not first)) or (first and R['base'] != D.SEED['mark3']):
        sys.exit('dr4_wb5_read: the reference ensemble is not the run asked for (seed base, repeat)')
    if first and (R['list_sha256'] != REGISTERED['list'] or R['b1_close_sha256'] != REGISTERED['close']):
        sys.exit('dr4_wb5_read: the reference ensemble names another list or close bin')
    if not structure_ok(R['cfg']):
        sys.exit('dr4_wb5_read: the reference ensemble is not of the structure this program reads')
    return R, got


def structure_ok(cfg):
    """H0 tables (674, 730), rho ('n',), amplitudes beginning (0, 1), clean strata (0, 1)"""
    return (tuple(cfg['hs']) == (674, 730) and tuple(cfg['rs']) == ('n',) and tuple(cfg['amps'][:2]) == (0.0, 1.0)
            and tuple(D.CLEAN) == (0, 1) and tuple(F.CLEAN) == (0, 1))


def ctx_of(M3):
    cfg = M3['cfg']
    box = M3['box']
    ctx = dict(truths=M3['truths'], setting_truths={M3['setting']: 'all'}, box=box, box_idx=D.box_nodes(box, cfg),
               line=M3['setting'], axes=D.axes_of(cfg, box))
    ctx['pairs'], ctx['lp'] = D.box_pairs(box, cfg)
    ctx['prs_side'], ctx['lp_side'] = D.box_pairs(box, cfg, D.DELTAS_SIDE)
    D.SW.update(M3['switches'])
    return cfg, ctx


def units_of(cfg):
    return [(h, r) for h in cfg['hs'] for r in cfg['rs']]


def tabs_of(cfg, h, r, half):
    halves, _ = D.unit_tables(cfg, h, r)
    return [halves[half][w] for w in cfg['weights']]


def tables_ok():
    bad = D.failed_checks()
    if bad:
        raise RuntimeError(f'checks of the frozen module failed while loading the tables: {bad}')


# ------------------------------------------------------------ the read functions (one for every sky)
def read_TS(Hq, tabs, ctx):
    """T, T_close, S (and T_q, T_4) of a batch of skies Hq {q: (B, 480)} with the tables of one reading"""
    x = F.read_sky_set(Hq, tabs, ctx['pairs'], ctx['lp'], tcw=True)
    return dict(T=x['T'], Tclose=x['Tclose'], S=x['T'] - x['Tclose'], Tq=x['Tq'], T4=x['T4'], Twide=x['Twide'])


def read_G(Hq, tabs, ctx):
    """the guard G of addition 3: t_free of calcs/dr4_wb5_free.py, offsets G_OFFSETS"""
    return np.asarray(FREE.t_free(Hq, tabs, ctx['pairs'], ctx['lp'], offsets=G_OFFSETS, chunk=25)['T_free'], float)


def wide_dev(Hq, tabs, ctx, cfg, a):
    """the deviance of the wide bins (1, 2, 3; clean strata) at the joint best node of the fit on all four bins"""
    out_ = []
    B = next(iter(Hq.values())).shape[0]
    for s0 in range(0, B, 100):
        sub = {q: Hq[q][s0:s0 + 100] for q in Hq}
        Lw = [F.per_bin(sub, t) for t in tabs]
        dv, _ = D.deviance(sub, Lw, ctx['pairs'], cfg['amps'].index(a), (0, 1, 2, 3), (1, 2, 3))
        out_.append(dv)
    return np.concatenate(out_)


def Hq_of_counts(clist):
    return {q: np.stack([np.asarray(c[q]).reshape(-1) for c in clist]).astype(float) for q in D.ALLQ}


def qstat(x):
    x = np.asarray(x, float)
    return f'median {np.median(x):+.2f}, min {x.min():+.2f}, max {x.max():+.2f}'


def thin_refs(Hc, counts, seed):
    """the stored counts of the reference skies {q: (n, 480)}, each thinned to the read counts per stratum and bin
    (multivariate hypergeometric: pairs removed without replacement); bins whose counts already equal stay"""
    rng = np.random.default_rng(seed)
    out_ = {q: np.array(Hc[q], dtype=np.int64) for q in D.ALLQ}
    for q in D.ALLQ:
        for b in range(4):
            want = int(counts[q, b].sum())
            sl = slice(b*120, (b + 1)*120)
            for s in range(out_[q].shape[0]):
                cur = out_[q][s, sl]
                if int(cur.sum()) < want:
                    raise RuntimeError('a reference sky has fewer pairs than the read')
                if int(cur.sum()) > want:
                    out_[q][s, sl] = rng.multivariate_hypergeometric(cur, want)
    return {q: out_[q].astype(float) for q in D.ALLQ}


# ------------------------------------------------------------ count
def parse_record(txt):
    rec = {}
    for ln in io.open(txt, encoding='utf-8').read().splitlines():
        m_ = re.match(r'\s*mark 3 H0 (\d+) (\S+) truth ([0-9.]+): (.*)', ln)
        if not m_:
            continue
        sh, d, a, rest = int(m_.group(1)), {'A->B': 0, 'B->A': 1}[m_.group(2)], float(m_.group(3)), m_.group(4)
        wm = re.search(r'words \(same in every read\) (.*?);', rest)
        e = dict(words={k: float(v) for k, v in re.findall(r'(LIKE THE LAW|LIKE NEWTON|LIKE NEITHER|UNDECIDED) ([0-9.]+)',
                                                            wm.group(1))})
        if a not in (0.0, 1.0):
            for nm in ('DETECTION', 'SUPPORT', 'LIMIT'):
                e[nm] = float(re.search(r'; ' + nm + r' ([0-9.]+) \[', '; ' + rest.split('; ', 1)[1]).group(1))
        rec[(sh, d, a)] = e
    return rec


RUNS = {'first': (M3_PATH, M3_TXT), 'repeat': (M3R_PATH, M3R_TXT)}


def count_mode(args):
    """the rule's thresholds on the STORED T of WB4's power mark 3 (both runs); nothing is recomputed, no table is loaded"""
    say(f'WB5 COUNT (the stored mock skies of WB4 power mark 3; stored values only, no table loaded). Machine clock {stamp()}. '
        f'Rule in force {RULE}.')
    say(f'program calcs/dr4_wb5_read.py SHA-256 {PROG_SHA}; frozen library calcs/dr4_wb4_decide.py {D.PROGRAM_SHA}; '
        f'guard module calcs/dr4_wb5_free.py {FREE_SHA}; configuration {D.CFG2_SHA}. {CLEAN_LINE}')
    say('S and G are NOT available for the stored skies (the stored reads hold T, T_q, T_4 and the words; T_close and G would '
        'need a recompute, not done here). This count therefore applies the thresholds on T alone (variant V1). The count '
        f'under the rule in force ({RULE}) is carried by the fresh skies of data/dr4_wb5_stress.txt and of '
        'data/dr4_wb5_free_count2.txt.')
    allok = True
    for run, (pkl, txt) in RUNS.items():
        M, msha = load_m3(pkl, first=(run == 'first'))
        say()
        say(f'=== {run} run: {rel(pkl)} SHA-256 {msha} (seed base {M["base"]}, repeat {M["repeat"]}); record {rel(txt)} '
            f'SHA-256 {sha_file(txt)}')
        cfg, ctx = M['cfg'], dict(truths=M['truths'], setting_truths={M['setting']: 'all'})
        D.SW.update(M['switches'])
        st = M['setting']
        HS, TA, units = list(cfg['hs']), list(cfg['truth_amps']), units_of(cfg)
        rec = parse_record(txt)
        nchk, nfail = 0, 0
        for sh in HS:
            for d in (0, 1):
                for a in TA:
                    s = M['reach'][('sky', sh, d, a)]
                    assert [tuple(u) for u in s['units']] == units
                    n = s['T'].shape[1]
                    reads = [dict(T=s['T'][i], Tq=s['Tq'][i], T4=s['T4'][i], word=s['word'][i]) for i in range(len(units))]
                    for i, (h, r) in enumerate(units):
                        N, C, Ca, nt = D.refsets(M['REF'], cfg, ctx, st, h, r, d)
                        self_in = None
                        if (h, r) == (sh, D.NESTED):
                            self_in = ('N', 0) if a == 0.0 else ('CT', Ca.index(a)*nt)
                            nchk += 1
                            nfail += not np.array_equal(M['REF'][(h, r, d)][(st, a, 0)]['T'][:n], s['T'][i])
                        j = D.judge_arr(s['T'][i], s['Tq'][i], s['T4'][i], N, C, self_in=self_in)
                        nchk += 1
                        nfail += not np.array_equal(j['word'], s['word'][i])
                    e = rec[(sh, d, a)]
                    for w_, v in e['words'].items():
                        mine = float(np.mean(np.all([r_['word'] == w_ for r_ in reads], axis=0)))
                        nchk += 1
                        if abs(mine - v) > 0.0005:
                            nfail += 1
                            say(f'  IDENTITY FAIL H0 {sh} d {d} truth {a:g} word {w_}: {mine:.3f} vs record {v:.3f}')
                    if a not in (0.0, 1.0):
                        cj = D.conj_arr(reads)
                        for L in ('DETECTION', 'SUPPORT', 'LIMIT'):
                            mine = float(np.mean(cj[L]))
                            nchk += 1
                            if abs(mine - e[L]) > 0.0005:
                                nfail += 1
                                say(f'  IDENTITY FAIL H0 {sh} d {d} truth {a:g} {L}: {mine:.3f} vs record {e[L]:.3f}')
        allok &= nfail == 0
        say(f'IDENTITY ({run} run): {nchk - nfail} of {nchk} PASS (stored T of the own reading = the reference skies it came '
            f'from; words recomputed from the stored T with the frozen judge_arr = the stored words; the word shares and the '
            f'truth-0.8 letters without bootstrap = the record text to its 3 decimals)')
        say(f'The mock skies: {n} per case (H0 table of the draw x half) and truth; each drawn from ONE half and read in ONE '
            f'direction with both H0 tables: two readings, not four. "Every reading" below = these two.')
        say('Per case: SUPPORT (T >= 10 in both readings), LIMIT (T <= -10 in both), no letter; WRONG (SUPPORT under 0, LIMIT '
            'under 1 or 0.8); then after the wide-pair fit where the stored deviances allow it (own H0 table, one half, the '
            'letter\'s hypothesis = the truth\'s amplitude: truth 1 SUPPORT, truth 0 LIMIT; k among the 499 other reference '
            'skies, falls at k <= 4); T >= 25 in both readings')
        for a in TA:
            tot = dict(n=0, SUPPORT=0, LIMIT=0, none=0, wrong=0, fell=0, wrong_c=0, sup_c=0, lim_c=0, t25=0)
            for sh in HS:
                for d in (0, 1):
                    s = M['reach'][('sky', sh, d, a)]
                    T = np.asarray(s['T'], float)
                    n = T.shape[1]
                    ref = M['REF'][(sh, D.NESTED, d)][(st, a, 0)].get('wdev')
                    letters = [plain_letter(T[:, k], np.ones(len(units)), 'V1') for k in range(n)]
                    fell = np.zeros(n, bool)
                    for k, L in enumerate(letters):
                        if is_letter(L) and ref is not None and letter_hyp(L) == a and k < len(ref):
                            fell[k] = bool(wide_falls({sh: [wide_k(ref[k], ref) - 1]}))
                    held = [None if fell[k] else L for k, L in enumerate(letters)]
                    wrong = lambda L: is_letter(L) and (L == 'LIMIT') != (a == 0.0)
                    c = dict(n=n, SUPPORT=sum(L == 'SUPPORT' for L in letters), LIMIT=sum(L == 'LIMIT' for L in letters),
                             none=sum(not is_letter(L) for L in letters), wrong=sum(wrong(L) for L in letters),
                             fell=int(fell.sum()), wrong_c=sum(wrong(L) for L in held),
                             sup_c=sum(L == 'SUPPORT' for L in held), lim_c=sum(L == 'LIMIT' for L in held),
                             t25=int(np.sum(np.all(T >= T_DET, axis=0))))
                    for k_ in c:
                        tot[k_] += c[k_]
                    say(f'  {run} H0 {sh} {D.DIRS[d][1]} truth {a:g} (n {n}): SUPPORT {c["SUPPORT"]/n:.3f}  LIMIT '
                        f'{c["LIMIT"]/n:.3f}  none {c["none"]/n:.3f}  WRONG {c["wrong"]} | after the fit: SUPPORT '
                        f'{c["sup_c"]/n:.3f}  LIMIT {c["lim_c"]/n:.3f}  WRONG {c["wrong_c"]} (fell {c["fell"]}) | T>=25 '
                        f'{c["t25"]/n:.3f}')
            n = tot['n']
            say(f'  {run} ALL FOUR CASES truth {a:g} (n {n}): SUPPORT {tot["SUPPORT"]/n:.3f}  LIMIT {tot["LIMIT"]/n:.3f}  '
                f'no letter {tot["none"]/n:.3f}  WRONG {tot["wrong"]} ({tot["wrong"]/n:.4f}); after the wide-pair fit '
                f'SUPPORT {tot["sup_c"]/n:.3f}  LIMIT {tot["lim_c"]/n:.3f}  WRONG {tot["wrong_c"]}; fell {tot["fell"]}; '
                f'T>=25 {tot["t25"]/n:.3f}')
        del M
    say()
    say(f'COUNT IDENTITY: {"PASS" if allok else "FAIL"}; run time {time.time() - T0:.0f} s')
    sha = wb5_write(OUT['count'], '\n'.join(LINES) + '\n')
    print(f'written {rel(OUT["count"])} SHA-256 {sha}')


# ------------------------------------------------------------ identity
def cmpd(a, b):
    """the largest absolute difference; infinite if a shape differs, an array is empty or an operand is not finite"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape or a.size == 0 or not (np.all(np.isfinite(a)) and np.all(np.isfinite(b))):
        return float('inf')
    return float(np.max(np.abs(a - b)))


def zero_cells(cfg, units):
    """per table (unit, half, stratum): entries of the read rows (amplitudes 0 and 1) that are -inf, NaN or +inf"""
    info, tot = {}, 0
    for (h, r) in units:
        halves, _ = D.unit_tables(cfg, h, r)
        for half in ('A', 'B'):
            for w in cfg['weights']:
                tab = halves[half][w]
                for q in D.ALLQ:
                    M = tab['T'][q][0]                     # every row (all amplitudes), as the guard module checks
                    nz = int((~np.isfinite(M)).sum())
                    info[(h, r, half, q)] = nz
                    tot += nz
    return info, tot


def wdev_ok(M3, cfg):
    st = M3['setting']
    bad = []
    for (h, r) in units_of(cfg):
        for d in (0, 1):
            for a in (0.0, 1.0):
                w = M3['REF'][(h, r, d)][(st, a, 0)].get('wdev')
                if w is None or len(w) != N_WDEV or not np.all(np.isfinite(w)):
                    bad.append((h, r, d, a))
    return bad


def identity_mode(args):
    say(f'WB5 IDENTITY. Machine clock {stamp()}. RULE in force {RULE}. program calcs/dr4_wb5_read.py SHA-256 {PROG_SHA}; '
        f'frozen library {D.PROGRAM_SHA}; guard module calcs/dr4_wb5_free.py {FREE_SHA}; configuration {D.CFG2_SHA}. '
        f'{CLEAN_LINE}')
    say('The environment sets neither WB4_AS_WB3 nor WB4_CFG (refused at start); the frozen module imported as WB4 '
        '(TEST, TAG2, seed bases checked) and changed the working directory to the repository root at import (its engine '
        'imports calcs/stage4qi_read.py); this program uses absolute paths only.')
    M3, m3sha = load_m3()
    say(f'reference ensemble {rel(M3_PATH)} SHA-256 {m3sha} (equal to its .sha256 file)')
    cfg, ctx = ctx_of(M3)
    st = M3['setting']
    units = units_of(cfg)
    checks = []
    zinfo, ztot = zero_cells(cfg, units)
    tables_ok()
    say('(iii) entries of the read rows (amplitudes 0 and 1) of the tables as the read uses them (the six population '
        'tables of each H0 averaged per half), that are -inf (probability 0), NaN or +inf, per table: '
        + '; '.join(f'H0 {h} half {hf} Q{q + 1} {n}' for (h, r, hf, q), n in sorted(zinfo.items())))
    ok3 = ztot == 0
    checks.append(('iii-zero-cells', ok3))
    say(f'    total {ztot}: {"PASS: no 0 * -inf can arise in F.per_bin; the arithmetic needs no change" if ok3 else "FAIL"}')
    t1 = time.time()
    worst, nv = 0.0, 0
    for sh in cfg['hs']:
        for d in (0, 1):
            for a_i, a in enumerate(cfg['truth_amps']):
                ks = [k for k in range(10) if k % 3 == a_i]
                Hc = M3['CNT'][(sh, D.NESTED, d)][(st, a)]
                Hq = {q: Hc[q][ks].astype(float) for q in D.ALLQ}
                s = M3['reach'][('sky', sh, d, a)]
                for i, u in enumerate(units):
                    x = read_TS(Hq, tabs_of(cfg, u[0], u[1], D.DIRS[d][3]), ctx)
                    for nm in ('T', 'T4', 'Tq'):
                        worst = max(worst, cmpd(x[nm], s[nm][i][ks]))
                        nv += np.size(x[nm])
    tables_ok()
    ok1 = worst <= 1e-9 and nv == 320
    worstg, worst0, ng, worstb, nb = 0.0, 0.0, 0, 0.0, 0
    for sh in cfg['hs']:
        for d in (0, 1):
            for a in cfg['truth_amps']:
                Hc = M3['CNT'][(sh, D.NESTED, d)][(st, a)]
                Hq = {q: Hc[q][:3].astype(float) for q in D.ALLQ}
                s = M3['reach'][('sky', sh, d, a)]
                for i, u in enumerate(units):
                    tabs = tabs_of(cfg, u[0], u[1], D.DIRS[d][3])
                    g1 = read_G(Hq, tabs, ctx)
                    g2 = FREE.t_free(Hq, tabs, ctx['pairs'], ctx['lp'], offsets=G_OFFSETS)['T_free']
                    t0_ = FREE.t_free(Hq, tabs, ctx['pairs'], ctx['lp'], offsets=(0,))['T_free']
                    worstg = max(worstg, cmpd(g1, g2))
                    worst0 = max(worst0, cmpd(t0_, s['T'][i][:3]))
                    ng += len(g1)
                    if a == 1.0 and (u[0] == sh):        # the brute-force loop of the module, five offsets, one sky
                        Hb = {q: Hq[q][:1] for q in D.ALLQ}
                        worstb = max(worstb, cmpd(read_G(Hb, tabs, ctx), FREE.brute_T(Hb, tabs, ctx['pairs'], ctx['lp'],
                                                                                        G_OFFSETS)))
                        nb += 1
    tables_ok()
    okg = worstg <= 1e-9 and worst0 <= 1e-9 and worstb <= 1e-9 and ng == 72 and nb == 4
    checks.append(('vi-guard-G', okg))
    checks.append(('i-stored-mock-skies', ok1))
    say(f'(i) {nv} values (T, T_q of the clean strata, T_4) of 40 stored mock skies (10 per case: k = 0..9 of the stored '
        f'sets, truths 0 / 1 / 0.8 by k mod 3), both readings each, recomputed by read_TS from the stored counts against '
        f'the stored reads: largest difference {worst:.3e} (line 1e-9): {"PASS" if ok1 else "FAIL"} ({time.time() - t1:.0f} s)')
    say(f'(vi) the guard G on {ng // 2} stored mock skies x 2 readings ({ng} values; 3 per case and truth): read_G (offsets '
        f'{G_OFFSETS}, batches of 25) against the module\'s own t_free (its default batches): largest difference {worstg:.3e}; '
        f't_free with offsets (0,) against the stored T: largest difference {worst0:.3e}; read_G against the module\'s '
        f'brute-force loop brute_T with the five offsets on {nb} skies (own reading, truth 1, one per case): largest '
        f'difference {worstb:.3e} (line 1e-9 all; non-finite operands or a wrong number of values fail): '
        f'{"PASS" if okg else "FAIL"}; module calcs/dr4_wb5_free.py SHA-256 {FREE_SHA}')
    bad = wdev_ok(M3, cfg)
    okw = not bad
    checks.append(('v-wdev-present-finite', okw))
    worstd, nd = 0.0, 0
    for (h, r) in units:
        for d in (0, 1):
            for a in (0.0, 1.0):
                Hc = M3['CNT'][(h, r, d)][(st, a)]
                Hq = {q: Hc[q][:10].astype(float) for q in D.ALLQ}
                dv = wide_dev(Hq, tabs_of(cfg, h, r, D.DIRS[d][3]), ctx, cfg, a)
                worstd = max(worstd, cmpd(dv, M3['REF'][(h, r, d)][(st, a, 0)]['wdev'][:10]))
                nd += len(dv)
    tables_ok()
    ok5 = worstd <= 1e-9 and nd == 80
    checks.append(('v-wdev-recomputed', ok5))
    say(f'(v) the 500 reference deviances present and finite for every reading and both hypotheses: '
        f'{"PASS" if okw else f"FAIL {bad}"}; the wide-bin deviance of this program on the first 10 reference skies of every '
        f'reading and hypothesis ({nd}, from the stored counts CNT, which are those skies) against the stored wdev: largest '
        f'difference {worstd:.3e} (line 1e-9): {"PASS" if ok5 else "FAIL"}')
    with np.load(B1_DATA, allow_pickle=False) as z:
        cB1 = np.asarray(z['counts']).astype(np.int64)
        meta = json.loads(str(z['meta']))
    cs = D.close_sha(cB1)
    ok2 = cs == M3['b1_close_sha256']
    checks.append(('ii-close-bin', ok2))
    say(f'(ii) close counts of {rel(B1_DATA)} (SHA-256 {sha_file(B1_DATA)}, class {meta.get("class")}, which '
        f'{meta.get("which")}): close-bin SHA-256 {cs}; mark 3 b1_close_sha256 {M3["b1_close_sha256"]}: '
        f'{"PASS" if ok2 else "FAIL"}; close pairs per stratum {[int(cB1[q, 0].sum()) for q in D.ALLQ]}')
    Hc = D.H_of(cB1, bins=(0,))
    tc = []
    for (h, r) in units:
        for d in (0, 1):
            x = read_TS(Hc, tabs_of(cfg, h, r, D.DIRS[d][3]), ctx)
            tc.append(f'H0 {h} {D.DIRS[d][1]} {x["Tclose"][0]:+.3f}')
    say('    T_close of the REAL close pairs (read before by WB4\'s close-pair step), four readings: ' + '; '.join(tc))
    st_ = selftest()
    ok4 = all(ok for _, ok in st_)
    checks.append(('iv-rule-unit-tests', ok4))
    say(f'(iv) unit tests of every outcome of the rule functions: {sum(ok for _, ok in st_)} of {len(st_)} PASS: '
        + '; '.join(f'{n} {"PASS" if ok else "FAIL"}' for n, ok in st_))
    th = D.tables_hash(cfg, units)
    ok6 = th == M3['inputs']['tables']
    ok7 = sha_file(CFG_PATH) == M3['configuration_sha256']
    man = sha_file(MANIFEST_B1)
    g1 = io.open(GATE_B1_WB4, encoding='utf-8').read().split('\n')
    ok8 = f'manifest_sha256: {man}' in g1 and f'list_sha256: {M3["list_sha256"]}' in g1
    checks += [('tables-as-mark3', ok6), ('cfg-as-mark3', ok7), ('list-manifest-as-gate-B1', ok8)]
    say(f'tables hash {th} as mark 3: {ok6}; configuration as mark 3: {ok7}; list {M3["list_sha256"]} and pull B1 '
        f'manifest {man} as in data/dr4_wb4_gate_B1.txt: {ok8}')
    allok = all(ok for _, ok in checks)
    say(f'IDENTITY: {"PASS" if allok else "FAIL"} ({", ".join(f"{n} {ok}" for n, ok in checks)}); run time '
        f'{time.time() - T0:.0f} s')
    if args.trial:
        p = os.path.join(args.work, f'identity_trial_{datetime.datetime.now(datetime.timezone.utc):%Y%m%dT%H%M%SZ}.txt')
        wb5_write(p, '\n'.join(LINES) + '\n', work_ok=True)
        print(f'trial: written {rel(p)}; no record in data/, no gate')
        return
    sha = wb5_write(OUT['identity'], '\n'.join(LINES) + '\n')
    print(f'written {rel(OUT["identity"])} SHA-256 {sha}')
    if allok and not args.no_gate:
        gl = ['kind: wb5', 'list: q', f'list_sha256: {M3["list_sha256"]}', f'manifest_sha256: {man}', 'test: WB5',
              f'mark3_pkl_sha256: {m3sha}', f'close_counts_sha256: {cs}', f'identity_record_sha256: {sha}',
              f'tables_sha256: {th}'] + [f'{k}: {v}' for k, v in gate_values().items()] + [f'written: {stamp()}', 'PASS']
        gsha = wb5_write(GATE, '\n'.join(gl) + '\n')
        print(f'gate written {rel(GATE)} SHA-256 {gsha}')
    elif allok:
        print('every check passed; the gate was NOT written (--no-gate)')
    else:
        print('a check failed: no gate written')


# ------------------------------------------------------------ fresh mock skies (stress, rehearsal)
# name: (amplitude of the draw, kind, wrong letter)
EXTRA = {'N-noise+1': (0.0, ('noise', +1), 'SUPPORT'), 'CT1-noise-1': (1.0, ('noise', -1), 'LIMIT'),
         'N-noise+2': (0.0, ('noise', +2), 'SUPPORT'),
         'MIX-N': (0.0, ('mix', +1), 'SUPPORT'), 'MIX-L': (1.0, ('mix', +1), 'LIMIT'),
         'N-farfield': (0.0, ('far', 2), 'SUPPORT'),
         'SPLIT-LN': (1.0, ('split', 0.0), 'SUPPORT'), 'SPLIT-NL': (0.0, ('split', 1.0), 'LIMIT')}
STRESS_TRUTHS = [w for w, _ in D.RATES_TRUTHS] + [w for w, _, _, s in D.RATES_STRESS if s == 'as DR4'] \
    + [w for w, _, _ in D.RATES_WIDTH] + list(EXTRA)


def truth_of(which, k):
    if which in EXTRA:
        return EXTRA[which][0], 0.0
    return D.rates_truth(which, k)


def wrong_of(which):
    if which in EXTRA:
        return EXTRA[which][2]
    return 'SUPPORT' if truth_of(which, 0)[0] == 0.0 else 'LIMIT'


def lined(which):
    return which not in EXTRA


def draw_sky(cfg, B1, which, k, seed, close=None):
    """one mock sky of truth `which`: half d = k % 2 (drawn from that half, read with the other), the drawing H0 table by
    (k // 2) % 2; one joint draw of WB4's REAL close-pair posterior at the draw's amplitude (draw_joint, as the frozen
    rates_part); wide companion fraction land(close + offset). Width truths: the frozen rates_part's quiet / loud wide
    bins. The EXTRA truths by the frozen mock_sky: noise = wide_tr with the clean strata's noise node moved (clipped),
    close = the real close counts; mix = half of each stratum and bin's pairs drawn with the clean strata's noise node one
    higher, in all four bins; far = wide_tr with the far-star share at its upper node and the companion scale two nodes
    higher (clipped); split = wide_tr at the other amplitude."""
    a_true, delta = truth_of(which, k)
    d = k % 2
    g = D.DIRS[d][2]
    h = cfg['hs'][(k//2) % len(cfg['hs'])]
    r = D.NESTED
    halves, cq = D.unit_tables(cfg, h, r)
    ws = list(cfg['weights'])
    rng = np.random.default_rng(seed)
    nd = D.draw_joint(B1['posterior'][(h, r, g, a_true)], rng, 1)[0]
    tr = dict(a=cfg['amps'].index(a_true), ic=nd['ic'], iw=D.land(cfg, nd['ic'], delta), ff=nd['ff'], kw=nd['kw'],
              ws=nd['ws'], node={q: nd['node'][q] for q in D.ALLQ})
    tab = halves[g][ws[nd['k']]]
    clipped = False
    fg, nws, nkw = len(cfg['fpmgrid']), len(cfg['wsgrid']), len(cfg['kwgrid'])

    def moved(sh_):
        want = {q: tr['node'][q][0] + sh_ for q in D.CLEAN}
        return (any(not 0 <= v < fg for v in want.values()),
                dict(tr, node={q: ((min(max(want[q], 0), fg - 1) if q in D.CLEAN else tr['node'][q][0]), tr['node'][q][1])
                               for q in D.ALLQ}))
    if which in EXTRA:
        kind, par = EXTRA[which][1]
        s2 = int(rng.integers(2**31 - 10))
        if kind == 'noise':
            clipped, trw = moved(par)
            c, _ = D.mock_sky(tab, tr, cq, s2, wide_tr=trw, close=close)
        elif kind == 'mix':
            clipped, tr2 = moved(par)
            c, _ = D.mock_sky(tab, tr, cq, s2, mix=(tab, tr2))
        elif kind == 'far':
            clipped = tr['kw'] + par >= nkw
            trw = dict(tr, ff=len(D.FF_VALUES) - 1, kw=min(tr['kw'] + par, nkw - 1))
            c, _ = D.mock_sky(tab, tr, cq, s2, wide_tr=trw)
        else:
            c, _ = D.mock_sky(tab, tr, cq, s2, wide_tr=dict(tr, a=cfg['amps'].index(par)))
    elif which in D.RATES_WIDTH_KIND:
        if D.RATES_WIDTH_KIND[which] == 'quiet':
            i12 = [round(x, 9) for x in cfg['fpmgrid']].index(1.2)
            trw = dict(tr, ws=0, node={q: ((i12 if q in D.CLEAN else tr['node'][q][0]), tr['node'][q][1]) for q in D.ALLQ})
        else:
            trw = dict(tr, ws=min(tr['ws'] + 1, nws - 1),
                       node={q: ((min(tr['node'][q][0] + 2, fg - 1) if q in D.CLEAN else tr['node'][q][0]),
                                 tr['node'][q][1]) for q in D.ALLQ})
        c0 = {q: np.array([cq[q][0], 0, 0, 0], dtype=cq[q].dtype) for q in D.ALLQ}
        c1 = {q: np.array([0, cq[q][1], cq[q][2], cq[q][3]], dtype=cq[q].dtype) for q in D.ALLQ}
        Ha, oka = D.draw_rows(tab, tr, c0, rng, 1)
        Hb, okb = D.draw_rows(tab, trw, c1, rng, 1)
        if not (oka and okb):
            raise RuntimeError(f'a missing bin in a drawn row ({which} sky {k})')
        c = D.counts_of_H({q: Ha[q] + Hb[q] for q in D.ALLQ}, 0)
    else:
        H, ok = D.draw_rows(tab, tr, cq, rng, 1)
        if not ok:
            raise RuntimeError(f'a missing bin in a drawn row ({which} sky {k})')
        c = D.counts_of_H(H, 0)
    fc, fw = cfg['fcgrid'][tr['ic']], cfg['fcgrid'][tr['iw']]
    bx = B1['box']
    return c, dict(d=d, h=h, a_true=a_true, delta=delta, f_c=fc, f_w=fw, applied=round(fw - fc, 6),
                   fw_in_box=bool(bx[0] - 1e-9 <= fw <= bx[1] + 1e-9), clipped=bool(clipped), seed=seed, k=k)


def read_mock_batch(cfg, ctx, M3, skies):
    """per sky in the two H0 readings of its one direction: T, T_close, S, T at the side box (+-0.20, frozen side_read);
    the wide-pair k under both hypotheses (one half); the letters of V1, V2, V3 and V2 with the side-sign clause"""
    st = M3['setting']
    units = units_of(cfg)
    nu = len(units)
    res = [dict(T=[None]*nu, Tclose=[None]*nu, S=[None]*nu, G=[None]*nu, Tside=[None]*nu, wk={0.0: {}, 1.0: {}})
           for _ in skies]
    for d in (0, 1):
        idx = [i for i, s in enumerate(skies) if s['d'] == d]
        if not idx:
            continue
        Hq = Hq_of_counts([skies[i]['c'] for i in idx])
        for iu, (h, r) in enumerate(units):
            tabs = tabs_of(cfg, h, r, D.DIRS[d][3])
            x = read_TS(Hq, tabs, ctx)
            xs = D.side_read(Hq, tabs, ctx['prs_side'], ctx['lp_side'])
            gg = read_G(Hq, tabs, ctx)
            for a in (0.0, 1.0):
                dv = wide_dev(Hq, tabs, ctx, cfg, a)
                ref = M3['REF'][(h, r, d)][(st, a, 0)]['wdev']
                for j, i in enumerate(idx):
                    res[i]['wk'][a][h] = wide_k(dv[j], ref)
            for j, i in enumerate(idx):
                for nm in ('T', 'Tclose', 'S'):
                    res[i][nm][iu] = float(x[nm][j])
                res[i]['Tside'][iu] = float(xs['T'][j])
                res[i]['G'][iu] = float(gg[j])
    for r_ in res:
        L = {v: plain_letter(r_['T'], r_['S'], v, r_['G']) for v in RULES}
        v2 = L['V2']
        sgn = np.asarray(r_['Tside'])
        L['V2S'] = v2 if not is_letter(v2) or (np.all(sgn > 0) if v2 != 'LIMIT' else np.all(sgn < 0)) else None
        r_['letters'] = L
        r_['fell'] = {v: (bool(wide_falls({h: [k] for h, k in r_['wk'][letter_hyp(x)].items()})) if is_letter(x) else False)
                      for v, x in L.items()}
    return res


def stress_part(args):
    M3, m3sha = load_m3()
    B1, b1sha = D.load_input(B1_PATH, ('b1',), want_cls='real')
    if B1['box'] != M3['box'] or b1sha != M3['inputs']['b1']:
        sys.exit('dr4_wb5_read: the close-pair result is not the one mark 3 used')
    with np.load(B1_DATA, allow_pickle=False) as z:
        cB1 = np.asarray(z['counts']).astype(np.int64)
    if D.close_sha(cB1) != M3['b1_close_sha256']:
        sys.exit('dr4_wb5_read: the close counts are not those of the close-pair step')
    cfg, ctx = ctx_of(M3)
    truths = args.truths.split(',') if args.truths else STRESS_TRUTHS
    os.makedirs(args.work, exist_ok=True)
    for which in truths:
        wi = STRESS_TRUTHS.index(which)
        for b0 in range(args.k0, args.k1, args.chunk):
            b1_ = min(b0 + args.chunk, args.k1)
            pf = os.path.join(args.work, f'stress_{which}_{b0:04d}_{b1_:04d}.pkl')
            if os.path.exists(pf):
                continue
            t1 = time.time()
            skies = []
            for k in range(b0, b1_):
                c, info = draw_sky(cfg, B1, which, k, STRESS_SEED + 1000*wi + k, close=cB1)
                skies.append(dict(info, c=c))
            res = read_mock_batch(cfg, ctx, M3, skies)
            for s, r_ in zip(skies, res):
                r_.update({k_: v for k_, v in s.items() if k_ != 'c'})
            tables_ok()
            wb5_write(pf, pickle.dumps(dict(which=which, k0=b0, k1=b1_, res=res, m3=m3sha, b1=b1sha, program=PROG_SHA,
                                            secs=time.time() - t1)), work_ok=True)
            print(f'{which} skies {b0}-{b1_ - 1}: {time.time() - t1:.1f} s', flush=True)
            F.LINES.clear()


def stress_combine(args):
    say(f'WB5 STRESS (fresh mock skies; no bootstrap). Machine clock {stamp()}. RULE in force {RULE}. {CLEAN_LINE}')
    say(f'program calcs/dr4_wb5_read.py SHA-256 {PROG_SHA}; guard module calcs/dr4_wb5_free.py {FREE_SHA}; frozen library '
        f'{D.PROGRAM_SHA}; reference ensemble '
        f'data/dr4_wb4_decide_mark3.pkl {sha_file(M3_PATH)}; close-pair posterior data/dr4_wb4_decide_b1_all.pkl '
        f'{sha_file(B1_PATH)}; real close counts data/dr4_wb1_data_B1.npz {sha_file(B1_DATA)}')
    say(f'Seed of sky k of truth i (order {STRESS_TRUTHS}): {STRESS_SEED} + 1000 i + k (every WB1-WB4 seed lies below 5e9). '
        f'Each sky: one joint draw of WB4\'s real close-pair posterior (draw_joint) at the draw\'s amplitude, from half A '
        f'(k even) or B (k odd) of H0 table 674 ((k // 2) even) or 730 (odd); the wide companion fraction at land(close + '
        f'offset) (offsets -0.10 / 0 / +0.10 cycling for N, CT1, CT08; +0.20 N+20; -0.20 CT1-20, CT08-20; 0 otherwise); '
        f'width truths: the frozen rates_part quiet / loud wide bins; noise truths (frozen mock_sky, wide_tr): the clean '
        f'strata\'s noise node moved in the wide bins only (clipped to the grid), the close bin = the REAL close counts; '
        f'MIX-N / MIX-L (frozen mock_sky, mix): half of the pairs of every stratum and bin (cq // 2) drawn at the sky\'s '
        f'node, the rest with the clean strata\'s noise node one higher, in all four bins, close bin drawn; N-farfield: '
        f'wide_tr with the far-star share at its upper node ({D.FF_VALUES[-1]}) and the companion scale two nodes higher '
        f'(clipped); SPLIT-LN: close bin drawn under the law, wide bins under Newton; SPLIT-NL the reverse. Every other '
        f'sky\'s close bin is drawn with it. Read with the other half\'s tables in both H0 readings (two readings); the '
        f'wide-pair fit in the one half read (falls at k <= 4). V2S = V2 and T recomputed by the frozen side_read (the '
        f'companion pairs with offsets -0.20 / 0 / +0.20, DELTAS_SIDE) of the letter\'s sign in both readings. V2G (the rule in '
        f'force) = V2 and G >= {G_MIN:g} in both readings (SUPPORT) / G <= -{G_MIN:g} (LIMIT).')
    say(f'Line, fixed before the run: under the rule in force, wrong letters (counted BEFORE the wide-pair fit) at most '
        f'{STRESS_LINE} of all skies of the truth, for the central, the RATES_STRESS (+-0.20) and the width truths. The '
        f'EXTRA truths ({", ".join(EXTRA)}) are reported without a line (addition 2, P2). Wrong letter per truth: '
        + ', '.join(f'{w} {wrong_of(w)}' for w in STRESS_TRUTHS))
    parts = sorted(glob.glob(os.path.join(args.work, 'stress_*.pkl')))
    allres, secs = {}, 0.0
    for pf in parts:
        x = pickle.load(open(pf, 'rb'))
        secs += x.get('secs', 0.0)
        for r_ in x['res']:
            allres.setdefault(x['which'], {})[r_['k']] = r_
    verdict = {v: True for v in ('V1', 'V2', 'V3', 'V2S', 'V2G')}
    for which in STRESS_TRUTHS:
        if which not in allres:
            say(f'  {which}: no skies')
            continue
        rs = [allres[which][k] for k in sorted(allres[which])]
        n = len(rs)
        a = rs[0]['a_true']
        T = np.array([r_['T'] for r_ in rs])
        Tc = np.array([r_['Tclose'] for r_ in rs])
        S = np.array([r_['S'] for r_ in rs])
        G = np.array([r_['G'] for r_ in rs])
        app = {}
        for r_ in rs:
            app[r_['applied']] = app.get(r_['applied'], 0) + 1
        say()
        say(f'  {which} (amplitude of the draw {a:g}; n {n}; seeds {rs[0]["seed"]}..{rs[-1]["seed"]}; '
            f'{"LINED" if lined(which) else "no line"}): median T {np.median(T[:, 0]):+.1f} / {np.median(T[:, 1]):+.1f}; '
            f'T_close {qstat(Tc)}; median S {np.median(S[:, 0]):+.1f} / {np.median(S[:, 1]):+.1f}; median G {np.median(G[:, 0]):+.1f} / '
            f'{np.median(G[:, 1]):+.1f} (H0 674 / 730 reading); '
            f'offsets applied (f_w - f_c after land) ' + ', '.join(f'{k_:+.2f}: {v}' for k_, v in sorted(app.items()))
            + f'; f_w inside the fitted box {sum(r_["fw_in_box"] for r_ in rs)} of {n}'
            + (f'; a node clipped at a grid end in {sum(r_["clipped"] for r_ in rs)}' if which in EXTRA else ''))
        wl = wrong_of(which)
        for v in ('V1', 'V2', 'V3', 'V2S', 'V2G'):
            L = [r_['letters'][v] for r_ in rs]
            fell = [r_['fell'][v] for r_ in rs]
            held = [None if f else l for l, f in zip(L, fell)]
            sup, lim = sum(l == 'SUPPORT' for l in L), sum(l == 'LIMIT' for l in L)
            na = sum(l == NA for l in L)
            wr = sum(l == wl for l in L)
            wrc = sum(l == wl for l in held)
            ok = wr <= STRESS_LINE*n
            if lined(which):
                verdict[v] &= ok
            say(f'    {v}{" (in force)" if v == RULE else ""}: crossings before the fit SUPPORT {sup}, LIMIT {lim}, none '
                f'{n - sup - lim - na}{f", NOT AVAILABLE {na}" if na else ""}; WRONG ({wl}) {wr} ({wr/n:.3f})'
                f'{(" PASS" if ok else " FAIL") if lined(which) else ""}; after the fit: SUPPORT '
                f'{sum(l == "SUPPORT" for l in held)}, LIMIT {sum(l == "LIMIT" for l in held)}, fell {sum(fell)}, WRONG {wrc}')
        if which in [w for w, _ in D.RATES_TRUTHS]:
            for dl in (-0.10, 0.0, 0.10):
                sel = [r_ for r_ in rs if abs(r_['delta'] - dl) < 1e-9]
                f0 = sum(bool(wide_falls({h: [k] for h, k in r_['wk'][0.0].items()})) for r_ in sel)
                f1 = sum(bool(wide_falls({h: [k] for h, k in r_['wk'][1.0].items()})) for r_ in sel)
                say(f'    wide-pair fit firing (k <= 4 in both H0 readings of some table; one half), offset {dl:+.2f} '
                    f'(n {len(sel)}): under Newton {f0}, under the law {f1}')
    say()
    say('STRESS, the lined truths: ' + '; '.join(f'{v} {"PASS" if ok else "FAIL"}{" (in force)" if v == RULE else ""}'
                                                for v, ok in verdict.items())
        + f' (wrong letters before the fit at most {STRESS_LINE} of the skies of every lined truth); parts {len(parts)}; '
        f'compute {secs:.0f} s in the parts')
    sha = wb5_write(OUT['stress'], '\n'.join(LINES) + '\n')
    pk = wb5_write(OUT['stress'][:-4] + '.pkl', pickle.dumps(dict(res=allres, lines=LINES)))
    print(f'written {rel(OUT["stress"])} SHA-256 {sha}; pkl {pk}')


# ------------------------------------------------------------ the data and the locks of the read
def load_data5(npz, cls):
    """the data side's own consumer (calcs/dr4_wb5_data.py load_data: arrays, complete WB5 meta, class, pairs and Test 4
    files re-hashed, pairs rebuild counts, _lost.csv = meta lost_pairs), plus the status file -> counts, pairs, rows, meta.
    Opens the sky's arrays: called only after the attempt file is written"""
    for k_, v_ in (('WB1_SAMPLE', 'cand'), ('WB1_LIST', 'v4')):   # the data side's environment (its s4_data.sh)
        if os.environ.get(k_, v_) != v_:
            sys.exit(f'dr4_wb5_read: {k_} is set to another value than {v_}; refused')
        os.environ[k_] = v_
    import dr4_wb5_data as WD           # noqa: E402  (imported here only: it redirects names inside dr4_wb1_data)
    pcsv, t4 = npz[:-4] + '_pairs.csv', npz[:-4] + '_test4.csv'
    counts, pairs, meta = WD.load_data(npz, cls, pcsv, t4 if os.path.isfile(t4) else None)
    counts = np.asarray(counts).astype(np.int64)
    pairs = np.asarray(pairs, np.int64)
    with io.open(pcsv, encoding='utf-8') as fi:
        rows = list(csv.DictReader(fi))
    if counts.shape != (4, 4, 20, 6) or pairs.ndim != 2 or pairs.shape[1] != 4:
        sys.exit('dr4_wb5_read: counts or pairs of another shape; refused')
    return counts, pairs, rows, dict(meta, data_sha256=sha_file(npz), pairs_csv=sha_file(pcsv))


def data_files_ok(npz, cls):
    """before the attempt, by hashes only (no array opened): the npz exists and its status file says DONE, the class and
    the npz's SHA-256"""
    stat = npz[:-4] + '_status.txt'
    if not os.path.isfile(npz) or not os.path.isfile(stat):
        return False, 'the data file or its status file is absent', None
    sl = io.open(stat, encoding='utf-8').read().split('\n')
    sv = {l.split(': ', 1)[0]: l.split(': ', 1)[1] for l in sl[1:] if ': ' in l}
    nsha = sha_file(npz)
    if sl[0] != 'status: DONE' or sv.get('class') != cls or sv.get('npz_sha256') != nsha:
        return False, 'the status file is not DONE, of another class or does not name this npz', nsha
    return True, '', nsha


def gate_values():
    """the values the gate names and the read verifies (besides the list, manifest, reference ensemble, close counts)"""
    return {'read_program_sha256': PROG_SHA, 'free_module_sha256': FREE_SHA, 'library_sha256': D.PROGRAM_SHA,
            'engine_sha256': ENGINE_SHA, 'tables_list_sha256': sha_file(TABLES_LIST), 'rule': RULE}


def gate_check(path, cls, ident_path):
    """the WB5 gate, read FIRST, before any data file is opened: form (private note GATE_FORMAT), the list, the pull B1
    manifest, the registered reference ensemble by its hash, the close counts, and every value of gate_values(); the
    identity record it names exists with that SHA-256; a rehearsal gate has 'rehearsal' in its name and the marker"""
    if not os.path.isfile(path):
        return False, 'absent'
    raw = io.open(path, encoding='utf-8', newline='').read()
    ls = raw.split('\n')
    if cls == 'real' and os.path.normcase(os.path.abspath(path)) != os.path.normcase(GATE):
        return False, 'class real reads data/dr4_wb5_gate.txt only'
    if cls == 'rehearsal' and 'rehearsal' not in os.path.basename(path):
        return False, 'a rehearsal gate carries rehearsal in its name'
    need = ['kind: wb5', 'list: q', f'list_sha256: {REGISTERED["list"]}', 'test: WB5',
            f'mark3_pkl_sha256: {REGISTERED["mark3"]}', f'close_counts_sha256: {REGISTERED["close"]}',
            f'manifest_sha256: {sha_file(MANIFEST_B1)}'] + [f'{k}: {v}' for k, v in gate_values().items()]
    miss = [n_.split(':')[0] for n_ in need if n_ not in ls]
    if ls[0] != 'kind: wb5' or not raw.endswith('\n') or len(ls) < 2 or ls[-2] != 'PASS' or miss:
        return False, f'not of the form or names other values ({miss})'
    if (REAL_MARK in ls) != (cls == 'rehearsal'):
        return False, 'the rehearsal marker does not fit the class'
    idl = [l for l in ls if l.startswith('identity_record_sha256: ')]
    if len(idl) != 1 or not os.path.isfile(ident_path) or sha_file(ident_path) != idl[0].split(': ', 1)[1]:
        return False, 'the identity record it names is absent or of another SHA-256'
    return True, ''


CAND_IDS = {}


def cand_ids():
    if 'ids' not in CAND_IDS:
        with io.open(CAND, encoding='utf-8') as fi:
            rd = csv.DictReader(l for l in fi if not l.startswith('#'))
            CAND_IDS['ids'] = {frozenset((r['source_id1'], r['source_id2'])) for r in rd}
    return CAND_IDS['ids']


def locks_before(cls, M3, cfg):
    """the locks that need no sky: configuration, structure, tables, zero cells, reference deviances, candidate list"""
    L = []
    L.append(('configuration', D.CFG2_SHA == M3['configuration_sha256'] == sha_file(CFG_PATH),
              f'calcs/dr4_wb4_cfg.json {D.CFG2_SHA}'))
    L.append(('structure', structure_ok(cfg), 'H0 tables (674, 730), rho (n,), amplitudes beginning (0, 1), clean strata '
              '(0, 1)'))
    units = units_of(cfg)
    th = D.tables_hash(cfg, units)
    L.append(('tables', th == M3['inputs']['tables'], f'tables hash {th}'))
    listed = {os.path.basename(p): h for h, p in (l.split() for l in io.open(TABLES_LIST, encoding='utf-8').read()
                                                  .splitlines() if l.strip())}
    tf = D.table_files(cfg, units)
    L.append(('tables-list', all(listed.get(os.path.basename(f)) == D.table_sha(f) for f in tf) and len(tf) == len(listed),
              f'every table file named in data/dr4_wb4_tables.sha256 with its SHA-256 ({len(tf)} files)'))
    _, ztot = zero_cells(cfg, units)
    L.append(('zero-cells', ztot == 0, f'non-finite entries of the tables (every row): {ztot}'))
    bad = wdev_ok(M3, cfg)
    L.append(('reference-deviances', not bad, 'the 500 reference deviances present and finite in every reading, both '
              'hypotheses' + (f'; missing {bad}' if bad else '')))
    csha, n_ = D.list_sha256_of(CAND)
    L.append(('candidate-list', csha == M3['list_sha256'] == REGISTERED['list'], f'list hash recomputed {csha} ({n_} pairs)'))
    tables_ok()
    return L


def locks_data(cls, M3, cfg, counts, pairs, rows, meta, gate):
    """the locks on the data side's arrays (after the attempt file): -> (list of (name, ok, text), lost info). The texts
    carry no number of the wide pairs except the lost counts"""
    L = []
    units = units_of(cfg)
    letter_ok = meta.get('list') == 'q' if cls == 'real' else meta.get('list') in ('f', 'g', 'h', 'k')
    L.append(('data-list', letter_ok and meta.get('list_sha256') == M3['list_sha256'], 'the data name the list'))
    L.append(('data-gate', meta.get('gate_wb5_sha256') == sha_file(gate), 'the data side recorded the gate\'s SHA-256'))
    rng_ok = bool(len(pairs)) and all(bool(np.all((pairs[:, j] >= 0) & (pairs[:, j] < m)))
                                      for j, m in enumerate((4, 4, 20, 6)))
    try:
        csv_idx = np.array([[int(r[c]) for c in ('stratum', 'sbin', 'iv', 'ig')] for r in rows], np.int64).reshape(-1, 4)
    except (KeyError, ValueError, TypeError):
        csv_idx = np.zeros((0, 4), np.int64)
    rng_ok = rng_ok and len(csv_idx) == len(pairs) and all(
        bool(np.all((csv_idx[:, j] >= 0) & (csv_idx[:, j] < m))) for j, m in enumerate((4, 4, 20, 6)))
    rebuilt, rb2 = np.zeros_like(counts), np.zeros_like(counts)
    if rng_ok:
        np.add.at(rebuilt, (pairs[:, 0], pairs[:, 1], pairs[:, 2], pairs[:, 3]), 1)
        np.add.at(rb2, (csv_idx[:, 0], csv_idx[:, 1], csv_idx[:, 2], csv_idx[:, 3]), 1)
    L.append(('cells-in-range', rng_ok and np.array_equal(rebuilt, counts) and np.array_equal(rb2, counts),
              'every cell index within (4, 4, 20, 6), none negative; npz pairs and pairs file each rebuild the counts'))
    pid = [r.get('pair') for r in rows]
    if cls == 'real':
        sid = [frozenset((r.get('source_id1'), r.get('source_id2'))) for r in rows]
        ids_ok = None not in pid and len(set(pid)) == len(pid) and len(set(sid)) == len(sid) \
            and all(s in cand_ids() for s in sid)
        txt = 'pair ids unique; star pairs unique and every one in the candidate list'
    else:
        ids_ok = None not in pid and len(set(pid)) == len(pid)
        txt = 'pair ids unique (a stand-in has no star ids: list membership not tried in class rehearsal)'
    L.append(('pair-ids', ids_ok, txt))
    L.append(('close-bin', D.close_sha(counts) == M3['b1_close_sha256'] == REGISTERED['close'],
              'the close-bin counts are those of WB4\'s close-pair step (SHA-256)'))
    cqs = D.tables_counts(cfg, units)
    cq = cqs[units[0]]
    same = all(all(np.array_equal(np.asarray(c_[q]), np.asarray(cq[q])) for q in D.ALLQ) for c_ in cqs.values())
    lostc = {(q, b): int(cq[q][b]) - int(counts[q, b].sum()) for q in D.ALLQ for b in (1, 2, 3)}
    close_eq = all(int(counts[q, 0].sum()) == int(cq[q][0]) for q in D.ALLQ)
    lost = sum(lostc.values())
    cell_ok = all(v >= 0 for v in lostc.values()) and all(lostc[(q, b)] <= LOST_SHARE*int(cq[q][b])
                                                         for q in D.CLEAN for b in (1, 2, 3))
    L.append(('wide-lost', same and close_eq and cell_ok and lost <= LOST_MAX and int(meta.get('n_lost', -1)) == lost,
              f'wide pairs lost {lost} (at most {LOST_MAX}; at most {LOST_SHARE} of every clean stratum x wide bin); per '
              f'stratum and bin (tables, lost): ' + ', '.join(f'Q{q + 1} b{b} ({int(cq[q][b])}, {lostc[(q, b)]})'
                                                             for q in D.ALLQ for b in (1, 2, 3))))
    return L, dict(lost=lost, lost_cells=lostc)


def attempt_path(cls, tag):
    return os.path.join(DATA, 'dr4_wb5_read_attempt.txt' if cls == 'real' else f'dr4_wb5_read_rehearsal_{tag}_attempt.txt')


def record_paths(cls, tag):
    base = OUT['read'] if cls == 'real' else os.path.join(DATA, f'dr4_wb5_read_rehearsal_{tag}')
    return base + '.pkl', base + '.txt', base + '.pkl.sha256'


def fit_refs(M3, cfg, ctx, counts, Hq, h, r, d, a, lost):
    """the sky's wide-pair deviance and the 500 reference deviances of reading (h, r, d) under amplitude a (the stored
    ones with no pair lost; else the stored reference skies thinned to the read counts and refitted)"""
    st = M3['setting']
    tabs = tabs_of(cfg, h, r, D.DIRS[d][3])
    dv = float(wide_dev(Hq, tabs, ctx, cfg, a)[0])
    if lost:
        Hc = M3['CNT'][(h, r, d)][(st, a)]
        hi, ai = cfg['hs'].index(h), int(a)
        ref = wide_dev(thin_refs({q: Hc[q][:N_WDEV] for q in D.ALLQ}, counts, THIN_SEED + 100*hi + 10*d + ai),
                       tabs, ctx, cfg, a)
    else:
        ref = M3['REF'][(h, r, d)][(st, a, 0)]['wdev']
    return dv, np.asarray(ref, float)


def decide(Ts, Ss, Gs, fit, hs):
    """THE DECISION from the four readings' T, S, G (ordered by H0 table, then half) and fit(a) -> {h: [(D, refs) per
    half]}: the letter of the rule; for a letter the fit of its hypothesis only. A non-finite T, S, G, D or reference, or
    not exactly 500 references, gives NOT AVAILABLE (cell 0)"""
    letter = plain_letter(Ts, Ss, RULE, Gs)
    res = dict(letter=letter, fell=[], k=None, fit=None)
    if letter == NA or not is_letter(letter):
        res['outcome'], res['cell'] = outcome_of(letter, False)
        return res
    a = letter_hyp(letter)
    fits = fit(a)
    res['fit'] = {h: [(float(dv), int(np.size(ref))) for dv, ref in v] for h, v in fits.items()}
    good = all(len(v) == 2 for v in fits.values()) and set(fits) == set(hs) and all(
        np.isfinite(dv) and np.shape(ref) == (N_WDEV,) and np.all(np.isfinite(ref)) for v in fits.values() for dv, ref in v)
    if not good:
        res['outcome'], res['cell'] = outcome_of(NA, False)
        res['why_na'] = 'a non-finite deviance or reference, or not 500 references'
        return res
    res['k'] = {h: [wide_k(dv, ref) for dv, ref in v] for h, v in fits.items()}
    res['fell'] = wide_falls(res['k'])
    res['outcome'], res['cell'] = outcome_of(letter, bool(res['fell']))
    return res


class _GFail(Exception):
    pass


def read_G_or_nan(Hq, tabs, ctx):
    """G, or NaN where t_free refuses a non-finite RESULT (that one numerical failure only; anything else propagates)"""
    try:
        if os.environ.get('WB5_REHEARSE_NAN') == '1' and RUN_CLS['cls'] == 'rehearsal':
            raise _GFail()
        return read_G(Hq, tabs, ctx)
    except _GFail:
        return np.full(next(iter(Hq.values())).shape[0], np.nan)
    except SystemExit as e:
        if str(e.code).startswith('dr4_wb5_free.t_free: a non-finite result'):
            return np.full(next(iter(Hq.values())).shape[0], np.nan)
        raise


RUN_CLS = dict(cls=None)


def compute_read(cfg, ctx, M3, counts, lost):
    """the deciding numbers, in memory; nothing is printed or written here"""
    Hq = D.H_of(counts)
    rd = {}
    for (h, r) in units_of(cfg):
        for d in (0, 1):
            tabs = tabs_of(cfg, h, r, D.DIRS[d][3])
            x = read_TS(Hq, tabs, ctx)
            rd[(h, d)] = dict(T=float(x['T'][0]), Tclose=float(x['Tclose'][0]), S=float(x['S'][0]),
                              G=float(read_G_or_nan(Hq, tabs, ctx)[0]))
    keys = sorted(rd)
    Ts, Ss, Gs = [rd[k]['T'] for k in keys], [rd[k]['S'] for k in keys], [rd[k]['G'] for k in keys]

    def fit(a):
        return {h: [fit_refs(M3, cfg, ctx, counts, Hq, h, D.NESTED, d, a, lost) for d in (0, 1)] for h in cfg['hs']}
    R = decide(Ts, Ss, Gs, fit, cfg['hs'])
    Tf = np.asarray(Ts, float)
    R.update(reads=rd, rule=RULE, fact25=bool(np.all(np.isfinite(Tf)) and np.all(Tf >= T_DET)),
             refs=('thinned' if lost else 'stored'))
    return R


def record_text(R, head):
    L = list(head)
    o = R['outcome']
    L.append(f'LETTER (rule {R["rule"]}): {o}; CELL {R["cell"]:+d}'
             + (f' (the threshold letter {R["letter"]} fell: k <= {K_MAX} in both halves for H0 {R["fell"]})'
                if o == LETTER_FELL else '') + (f' ({R.get("why_na", "a non-finite T, S or G")})' if o == NA else ''))
    for (h, d), v in sorted(R['reads'].items()):
        kk = ''
        if R['k'] is not None:
            kk = f'; wide-pair fit of the letter\'s hypothesis: k {R["k"][h][d]} of {N_WDEV} (deviance {R["fit"][h][d][0]:.3f})'
        L.append(f'  H0 {h} {D.DIRS[d][1]}: T {v["T"]:+.4f}; T_close {v["Tclose"]:+.4f}; S {v["S"]:+.4f}; G {v["G"]:+.4f}{kk}')
    hyp = 'none (no threshold letter)' if not is_letter(R['letter']) else ('Newton' if letter_hyp(R['letter']) == 0 else 'the law')
    L.append(f'  binding: the wide-pair fit of the letter\'s hypothesis only: {hyp}. Reference deviances: '
             + ('the stored 500 (no pair lost)' if R['refs'] == 'stored' else
                f'the 500 stored reference skies thinned to the read counts per stratum and bin (without replacement, seeds '
                f'{THIN_SEED} + 100 i_H0 + 10 d + a) and refitted')
             + f'. T at or above 25 in all four: {"yes" if R["fact25"] else "no"} (a fact; it waives nothing; DETECTION_ON '
             f'{DETECTION_ON}). The other hypothesis\'s fit and the variant rules: in the second record (beside).')
    return L


def publish_record(base_pkl, R):
    """ONE authoritative record (text and results in one pickle), hashed in memory, published exclusively (the frozen
    publish_exclusive); the text and the hash file are derivatives rebuilt from it"""
    data = pickle.dumps(R)
    import hashlib
    psha = hashlib.sha256(data).hexdigest()
    tmp = f'{base_pkl}.partial{os.getpid()}'
    a = os.path.normpath(os.path.abspath(base_pkl))
    assert os.path.basename(a).startswith('dr4_wb5_read') and os.path.normcase(os.path.dirname(a)) == os.path.normcase(DATA)
    with open(tmp, 'xb') as fo:
        fo.write(data)
        fo.flush()
        os.fsync(fo.fileno())
    try:
        D.publish_exclusive(tmp, a)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    if sha_file(a) != psha:
        raise RuntimeError('the published record does not have the hash computed in memory')
    return psha


def derivatives(pkl, txt, shaf):
    """the text and the hash file, rebuilt from the authoritative record (written if absent, checked if present)"""
    R = pickle.load(open(pkl, 'rb'))
    body = '\n'.join(R['lines']) + '\n'
    hs = f'{sha_file(pkl)}  {os.path.basename(pkl)}\n'
    for p, b in ((txt, body), (shaf, hs)):
        if os.path.exists(p):
            if io.open(p, encoding='utf-8', newline='').read() != b:
                sys.exit(f'dr4_wb5_read: {rel(p)} differs from the authoritative record; nothing changed')
        else:
            wb5_write(p, b)
    return R


def read_mode(args, cls='real', npz=None, gate=None, tag=None, ident=None):
    RUN_CLS['cls'] = cls
    npz = os.path.abspath(npz or REAL_DATA)
    gate = gate or GATE
    ident = ident or OUT['identity']
    tag = tag or ''
    if RULE != 'V2G':
        sys.exit('dr4_wb5_read: the read accepts the rule V2G only (addition 3)')
    # 1. the gate, before anything else (no data file is opened if it fails)
    okg, why = gate_check(gate, cls, ident)
    if not okg:
        sys.exit(f'dr4_wb5_read: the gate does not open ({why}); no data file opened, nothing written')
    pkl, txt, shaf = record_paths(cls, tag)
    att = attempt_path(cls, tag)
    if os.path.exists(pkl):
        derivatives(pkl, txt, shaf)
        sys.exit(f'dr4_wb5_read: {rel(pkl)} exists; the read has its record (the first complete record holds; its '
                 'derivatives checked or rebuilt)')
    if os.path.exists(txt) or os.path.exists(shaf):
        sys.exit('dr4_wb5_read: a derivative exists without the authoritative record; refused')
    resume = bool(getattr(args, 'resume', False))
    if os.path.exists(att) and not resume:
        sys.exit(f'dr4_wb5_read: {rel(att)} exists: the read was attempted without a record; --resume runs it again')
    lock = att + '.lock'
    try:
        fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        sys.exit(f'dr4_wb5_read: {rel(lock)} exists: another attempt runs (or a stale lock: check, then remove it by hand)')
    os.write(fd, f'pid {os.getpid()} {stamp()}\n'.encode())
    os.close(fd)
    try:
        return _read_locked(args, cls, npz, gate, tag, pkl, txt, shaf, att, resume)
    finally:
        os.remove(lock)


def _read_locked(args, cls, npz, gate, tag, pkl, txt, shaf, att, resume):
    F.LINES.clear()
    M3, m3sha = load_m3()
    cfg, ctx = ctx_of(M3)
    # 2. the locks that need no sky
    L = locks_before(cls, M3, cfg)
    if cls == 'real' and os.path.normcase(npz) != os.path.normcase(REAL_DATA):
        sys.exit(f'dr4_wb5_read: the real read takes {rel(REAL_DATA)} only')
    okd, whyd, nsha = data_files_ok(npz, cls)
    L.append(('data-files', okd, whyd or 'the data file and its status file (DONE, class, the npz\'s SHA-256)'))
    head = [f'WB5 THE READ, THE DECIDING RECORD (class {cls}; rule {RULE}).',
            f'program calcs/dr4_wb5_read.py {PROG_SHA}; guard module calcs/dr4_wb5_free.py {FREE_SHA}; frozen library '
            f'calcs/dr4_wb4_decide.py {D.PROGRAM_SHA}; engine calcs/dr4_wb1_power_full.py {ENGINE_SHA}. {CLEAN_LINE}',
            f'reference ensemble data/dr4_wb4_decide_mark3.pkl {m3sha}; data '
            f'{os.path.basename(npz) if cls == "real" else "<stand-in>"} {nsha}; gate {sha_file(gate)} (PASS, read first)']
    for n_, ok, t_ in L:
        head.append(f'lock {n_}: {"PASS" if ok else "FAIL"}: {mask(t_)}')
    if not all(ok for _, ok, _ in L):
        print('\n'.join(mask(x) for x in head), flush=True)
        sys.exit('dr4_wb5_read: the locks do not open; no attempt is used, nothing written')
    # 3. the attempt file, before the sky's arrays are opened
    rec = [f'read attempt {stamp()}', f'program_sha256 {PROG_SHA}', f'data_sha256 {nsha}', f'mark3_sha256 {m3sha}',
           f'free_sha256 {FREE_SHA}', f'class {cls}', f'rule {RULE}']
    if os.path.exists(att):
        have = io.open(att, encoding='utf-8').read().split('\n')
        if any(l not in have for l in rec[1:]):
            sys.exit('dr4_wb5_read: --resume refused: the attempt file records other inputs')
        with io.open(att, 'a', encoding='utf-8', newline='\n') as fo:
            fo.write(f'resumed {stamp()}\n')
            fo.flush()
            os.fsync(fo.fileno())
    else:
        wb5_write(att, '\n'.join(rec) + '\n')
    try:
        if cls == 'rehearsal' and os.environ.get('WB5_REHEARSE_CRASH') == '1':
            raise RuntimeError('a crash injected after the attempt file (rehearsal only)')
        counts, pairs, rows, meta = load_data5(npz, cls)
        if meta['data_sha256'] != nsha:
            raise RuntimeError('the data file changed after the attempt file')
        L2, lostinfo = locks_data(cls, M3, cfg, counts, pairs, rows, meta, gate)
        if not all(ok for _, ok, _ in L2):
            raise RuntimeError('data locks failed: ' + ', '.join(n_ for n_, ok, _ in L2 if not ok))
        for n_, ok, t_ in L2:
            head.append(f'lock {n_}: PASS: {mask(t_)}')
        lost_ids = meta.get('lost_pairs') or []
        head.append(f'wide pairs lost at the fetch {lostinfo["lost"]}' + (f'; their pair ids {lost_ids}' if lost_ids else ''))
        jobs = meta.get('jobs')
        if jobs:
            head.append('archive jobs of the data (id, creation time): ' + json.dumps(jobs, sort_keys=True))
        R = compute_read(cfg, ctx, M3, counts, lostinfo['lost'])
        tables_ok()
        hist = [l for l in io.open(att, encoding='utf-8').read().split('\n') if l.startswith(('resumed', 'failed'))]
        lines = record_text(R, head) + [f'attempt file: {len(hist)} resume or failure lines' + (f': {hist}' if hist else ''),
                                        f'record complete {stamp()}']
        R.update(kind='wb5_read', cls=cls, lines=[mask(x) for x in lines],
                 meta={k: v for k, v in meta.items() if k != 'jobs'}, jobs=jobs,
                 inputs=dict(program=PROG_SHA, library=D.PROGRAM_SHA, engine=ENGINE_SHA, free=FREE_SHA, mark3=m3sha,
                             data=nsha, gate=sha_file(gate)), locks=L + L2, lost=lostinfo, attempt_history=hist)
        psha = publish_record(pkl, R)
    except BaseException as e:
        if os.path.exists(pkl):
            raise                       # the record is published; its derivatives are rebuilt by the same call
        with io.open(att, 'a', encoding='utf-8', newline='\n') as fo:
            fo.write(f'failed {stamp()} {type(e).__name__}\n')
            fo.flush()
            os.fsync(fo.fileno())
        print(f'THE READ DID NOT COMPLETE ({type(e).__name__}); one line appended to {rel(att)}; no record written; '
              f'nothing of the sky is printed. Resumable with --resume.', flush=True)
        if cls == 'rehearsal':                  # stand-ins only: the message helps the rehearsal; never in class real
            print(f'  (rehearsal: {mask(str(getattr(e, "code", e)))[:300]})', flush=True)
        sys.exit(1)
    R = derivatives(pkl, txt, shaf)
    print('\n'.join(R['lines']), flush=True)
    print(f'record {rel(pkl)} SHA-256 {psha}', flush=True)
    return R


# ------------------------------------------------------------ beside (the second record)
def beside_mode(args, cls='real', npz=None, tag=None):
    """section 4 of the spec, after the deciding record (read only: nothing of the first record is touched)"""
    npz = os.path.abspath(npz or REAL_DATA)
    pkl, txt, shaf = record_paths(cls, tag or '')
    if not (os.path.isfile(pkl) and os.path.isfile(shaf)):
        sys.exit('dr4_wb5_read: beside runs after the deciding record only')
    if io.open(shaf, encoding='utf-8').read().split()[0] != sha_file(pkl):
        sys.exit('dr4_wb5_read: the deciding record\'s pkl does not have its published SHA-256')
    R = pickle.load(open(pkl, 'rb'))
    M3, m3sha = load_m3()
    cfg, ctx = ctx_of(M3)
    st = M3['setting']
    counts, _, _, meta = load_data5(npz, cls)
    if meta['data_sha256'] != R['inputs']['data'] or m3sha != R['inputs']['mark3']:
        sys.exit('dr4_wb5_read: beside reads the data and the reference ensemble of the record only')
    nboot = args.nboot
    units = units_of(cfg)
    Hq = D.H_of(counts)
    o = [f'WB5 BESIDE, THE SECOND RECORD (class {cls}; binding nothing; after the deciding record, pkl {sha_file(pkl)}). '
         f'Machine clock {stamp()}. Rule in force {RULE}; outcome of the record {R["outcome"]}. Guard module {FREE_SHA}. {CLEAN_LINE}']
    tfree = FREE.t_free
    if os.environ.get('WB5_BESIDE_TEST_FAIL') == '1' and cls == 'rehearsal':
        raise RuntimeError('a failure injected in beside (rehearsal only)')
    reads, sets = {}, {}
    for (h, r) in units:
        for d in (0, 1):
            tabs = tabs_of(cfg, h, r, D.DIRS[d][3])
            x = read_TS(Hq, tabs, ctx)
            j = D.judge_sky(M3['REF'], cfg, ctx, st, h, r, d, x['T'][0], x['Tq'][0], x['T4'][0])
            reads[(h, r, d)] = j
            s0, s1 = D.stop_sets_sky(Hq, tabs, ctx['pairs'], ctx['lp'], ctx['box_idx'], ctx['axes'])
            sets[(h, r, d)] = (s0[0], s1[0])
            tf_ = ''
            if tfree is not None:
                try:
                    tf_ = (f'; G (offsets {G_OFFSETS}) {float(read_G(Hq, tabs, ctx)[0]):+.3f}; T_free with offsets -1, 0, +1 '
                           f'{float(tfree(Hq, tabs, ctx["pairs"], ctx["lp"], offsets=(-1, 0, 1))["T_free"][0]):+.3f}')
                except Exception as e:        # noqa: BLE001
                    tf_ = f'; T_free not computed ({type(e).__name__}: its signature is not the one assumed here)'
            o.append(f'  H0 {h} {D.DIRS[d][1]}: T {j["T"]:+.3f} (record {R["reads"][(h, d)]["T"]:+.3f}); T_q '
                     + '/'.join(f'{v:+.2f}' for v in j['Tq']) + f'; T_4 (all four strata) {j["T4"]:+.2f}; S '
                     f'{x["S"][0]:+.3f}; T_wide alone (the engine\'s Twide, NOT S) {x["Twide"][0]:+.3f}{tf_}; WB4 word '
                     f'{j["word"]} (p_N {j["pN"]:.4f}, p_L {j["pL"]:.4f}, q_L {j["qL"]:.4f}, q_N {j["qN"]:.4f}); '
                     f'posterior stop sets: Newton {sorted(map(str, s0[0]))}, law {sorted(map(str, s1[0]))}')
    lost = int(R['lost']['lost'])
    kk = {}
    for (h, r) in units:
        for d in (0, 1):
            for a in (0.0, 1.0):
                dv, ref = fit_refs(M3, cfg, ctx, counts, Hq, h, r, d, a, lost)
                kk[(h, d, a)] = (dv, wide_k(dv, ref) if np.isfinite(dv) and np.all(np.isfinite(ref)) else None)
    o.append('  wide-pair fit under BOTH hypotheses (only the letter\'s binds, in the deciding record): ' + '; '.join(
        f'H0 {h} {D.DIRS[d][1]} {"Newton" if a == 0 else "law"} k {kk[(h, d, a)][1]} (deviance {kk[(h, d, a)][0]:.3f})'
        for (h, d, a) in sorted(kk)))
    keys = sorted(R['reads'])
    Ts, Ss, Gs = ([R['reads'][k_][nm] for k_ in keys] for nm in ('T', 'S', 'G'))
    o.append('  letters of the variant rules before the fit (only ' + RULE + ' binds): '
             + ', '.join(f'{v} {plain_letter(Ts, Ss, v, Gs)}' for v in RULES))
    tw = D.test_word([v['word'] for v in reads.values()])
    tw_w = tw
    if tw in ('LIKE NEWTON', 'LIKE THE LAW'):
        a = 0.0 if tw == 'LIKE NEWTON' else 1.0
        if wide_falls({h: [kk[(h, d, a)][1] for d in (0, 1)] for h in cfg['hs']}):
            tw_w = 'LIKE NEITHER'
    rl = [dict(v, word=(v['word'] if tw_w == tw else 'LIKE NEITHER')) for v in reads.values()]
    cand, sig = D.candidate_form(rl, 'SUPPORT', 'sky'), D.candidate_form(rl, 'DETECTION', 'sky')
    stops = [(h, r, sorted(map(str, sets[(h, r, 0)][0] & sets[(h, r, 0)][1] & sets[(h, r, 1)][0] & sets[(h, r, 1)][1])))
             for (h, r) in units]
    stops = [s for s in stops if s[2]]
    sw, tside = [], []
    for (h, r) in units:
        for d in (0, 1):
            x = D.side_read(Hq, tabs_of(cfg, h, r, D.DIRS[d][3]), ctx['prs_side'], ctx['lp_side'])
            tside.append(float(x['T'][0]))
            sw.append(D.judge(x['T'][0], x['Tq'][0], x['T4'][0], [M3['REF'][(h, r, d)][('side', st, 0.0)]['T']],
                              [M3['REF'][(h, r, d)][('side', st, 1.0)]['T']])['word'])
    side_word = D.test_word(sw)
    rng = np.random.default_rng(D.SEED['boot'])
    cnt = dict(sup=0, lim=0, det=0, sgn_up=0, sgn_dn=0, SUPPORT_T=0, LIMIT_T=0, DETECTION_T=0)
    t1 = time.time()
    for b0 in range(0, nboot, 100):
        Hb = D.Hstack([D.boot_counts(counts, rng) for _ in range(min(100, nboot - b0))])
        rds, Tb, Sb, Gb = [], [], [], []
        for (h, r) in units:
            for d in (0, 1):
                y = read_TS(Hb, tabs_of(cfg, h, r, D.DIRS[d][3]), ctx)
                N, C, _, _ = D.refsets(M3['REF'], cfg, ctx, st, h, r, d)
                rds.append(D.judge_arr(y['T'], y['Tq'], y['T4'], N, C))
                Tb.append(y['T'])
                Sb.append(y['S'])
                Gb.append(read_G_or_nan(Hb, tabs_of(cfg, h, r, D.DIRS[d][3]), ctx))
        Tb, Sb, Gb = np.array(Tb), np.array(Sb), np.array(Gb)
        for k in range(Tb.shape[1]):
            L_ = plain_letter(Tb[:, k], Sb[:, k], RULE, Gb[:, k])
            cnt['sup'] += L_ == 'SUPPORT'
            cnt['lim'] += L_ == 'LIMIT'
        cnt['det'] += int(np.sum(np.all((Sb if RULE == 'V3' else Tb) >= T_DET, axis=0)))
        cj = D.conj_arr(rds)
        for k_ in ('sgn_up', 'sgn_dn', 'SUPPORT_T', 'LIMIT_T', 'DETECTION_T'):
            cnt[k_] += int(np.sum(cj[k_]))
    old = None
    for c_ in (cand, sig):
        if c_ and not stops and D.boot_form_holds(c_, cnt, nboot, 'C', 'sky') and side_word == D.letter_word(c_):
            old = c_ if old is None or c_ == 'DETECTION' else old
    o.append(f'  WB4 test word {tw}; after WB4\'s wide-bin rule on the word {tw_w}; WB4 candidate (SUPPORT in force) {cand}, '
             f'DETECTION alone {sig}; side reading (+-0.20) T ' + '/'.join(f'{x:+.2f}' for x in tside) + f', word {side_word} '
             f'({", ".join(sw)}); posterior stop sets common to both amplitudes and halves {stops if stops else "none"}')
    o.append(f'  bootstrap {nboot} stratified resamples (seed {D.SEED["boot"]}; {time.time() - t1:.0f} s): the threshold '
             f'letter of rule {RULE} before the fit: SUPPORT in {cnt["sup"]}, LIMIT in {cnt["lim"]}; threshold 25 in all '
             f'four {cnt["det"]}; WB4: T of the upward sign in every reading {cnt["sgn_up"]}, downward {cnt["sgn_dn"]}; '
             f'word and threshold SUPPORT {cnt["SUPPORT_T"]}, LIMIT {cnt["LIMIT_T"]}, DETECTION {cnt["DETECTION_T"]}')
    o.append(f'  WB4 letter by its full rule as far as computable without its gates (candidate, form C, side reading '
             f'binding, no stop): {old}')
    o.append(f'(b), (c) per clean stratum and bin: observed counts over the 20 velocity cells summed over angle: median '
             f'cell (first cell where the cumulative share reaches 0.5) and share in cells {UPPER_CELL}-19; beside the same '
             f'from Newton and from the law at the joint best node of the fit on all four bins (frozen profile_fit), per '
             f'reading. Bin 0 = the close bin (control).')

    def med_up(v):
        v = np.asarray(v, float)
        s = v.sum()
        if s <= 0:
            return -1, float('nan')
        return int(np.searchsorted(np.cumsum(v)/s, 0.5)), float(v[UPPER_CELL:].sum()/s)
    for (h, r) in units:
        for d in (0, 1):
            tabs = tabs_of(cfg, h, r, D.DIRS[d][3])
            Lw = [F.per_bin(Hq, t_) for t_ in tabs]
            pred = {}
            for a in (0.0, 1.0):
                ai = cfg['amps'].index(a)
                _, nds = D.profile_fit(Lw, ctx['pairs'], ai, (0, 1, 2, 3), (0, 1, 2, 3))
                nd = nds[0]
                ic, iw = ctx['pairs'][nd['p']]
                tab = tabs[nd['w']]
                for q in D.CLEAN:
                    fp, sq = nd['node'][q]
                    for b in range(4):
                        row = int(np.ravel_multi_index((ai, ic if b == 0 else iw, nd['ff'], fp, nd['kw'], sq, nd['ws']),
                                                       tab['dims']['sh']))
                        pred[(a, q, b)] = med_up(np.exp(tab['T'][q][0][row].reshape(4, 20, 6)[b]).sum(axis=1))
            for q in D.CLEAN:
                for b in range(4):
                    ob = med_up(counts[q, b].sum(axis=1))
                    o.append(f'  H0 {h} {D.DIRS[d][1]} Q{q + 1} bin {b}{" (close)" if b == 0 else ""} n '
                             f'{int(counts[q, b].sum())}: observed median {ob[0]}, upper share {ob[1]:.3f} | Newton '
                             f'{pred[(0.0, q, b)][0]}, {pred[(0.0, q, b)][1]:.3f} | law {pred[(1.0, q, b)][0]}, '
                             f'{pred[(1.0, q, b)][1]:.3f}')
    tables_ok()
    o = [mask(x) for x in o]
    base = OUT['beside'] if cls == 'real' else os.path.join(DATA, f'dr4_wb5_read_rehearsal_{tag}_beside')
    sha = wb5_write(base + '.txt', '\n'.join(o) + '\n')
    wb5_write(base + '.pkl', pickle.dumps(dict(lines=o, reads=reads, boot=cnt, stops=stops, side=sw, record=sha_file(pkl))))
    print('\n'.join(o), flush=True)
    print(f'written {rel(base + ".txt")} SHA-256 {sha}')


# ------------------------------------------------------------ rehearsal
def rehearse_mode(args):
    """stand-in skies (class rehearsal) in the data side's form (frozen write_rehearsal_data plus the WB5 meta keys and
    _lost.csv; loaded by the data side's own consumer), the real close bin in place of the drawn one; read and beside end
    to end; the boundary unit tests; an interruption and its resume; 5 wide pairs lost (thinned references); a sky with
    2 per cent of one clean stratum x bin lost (refused before the attempt)"""
    print(f'WB5 REHEARSAL. Machine clock {stamp()}. RULE {RULE}.', flush=True)
    st_ = selftest()
    print('unit tests of the rule: ' + '; '.join(f'{n} {"PASS" if ok else "FAIL"}' for n, ok in st_), flush=True)
    M3, m3sha = load_m3()
    B1, _ = D.load_input(B1_PATH, ('b1',), want_cls='real')
    cfg, ctx = ctx_of(M3)
    with np.load(B1_DATA, allow_pickle=False) as z:
        cB1 = np.asarray(z['counts']).astype(np.int64)
    tag0 = datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    T = os.path.join(args.work, f'rehearsal_{tag0}')
    os.makedirs(T, exist_ok=False)
    gate = os.path.join(T, 'rehearsal_gate_wb5.txt')
    ident = os.path.join(T, 'rehearsal_identity_record.txt')
    with open(ident, 'x', encoding='utf-8', newline='\n') as fo:
        fo.write('a stand-in identity record of the rehearsal\n')
    gl = ['kind: wb5', 'list: q', f'list_sha256: {M3["list_sha256"]}', f'manifest_sha256: {sha_file(MANIFEST_B1)}',
          'test: WB5', f'mark3_pkl_sha256: {m3sha}', f'close_counts_sha256: {M3["b1_close_sha256"]}',
          f'identity_record_sha256: {sha_file(ident)}'] + [f'{k_}: {v_}' for k_, v_ in gate_values().items()] \
        + [REAL_MARK, 'PASS']
    with open(gate, 'x', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(gl) + '\n')
    gsha = sha_file(gate)
    cases = [('N', 0, 5, None, 'Newton truth, 5 wide pairs removed (references thinned)'),
             ('CT1', 1, 0, 'crash', 'law truth; interrupted after the attempt file, then resumed'),
             ('CT1', 3, 0, 'reverse', 'law truth, wide velocity cells reversed (made to fail the wide-pair fit)'),
             ('N', 2, 0, 'toomany', 'Newton truth, 2 per cent of Q1 bin 2 removed (refused at the data locks, after the '
                                    'attempt file: no record, no number of the sky printed)'),
             ('N', 4, 0, 'nan', 'Newton truth; G made non-finite (injected): a COMPLETED record NOT AVAILABLE, cell 0'),
             ('N', 6, 0, 'nogate', 'Newton truth; the gate file absent: stops before any data file is opened')]
    rng = np.random.default_rng(REH_SEED)
    _, cq = D.unit_tables(cfg, cfg['hs'][0], D.NESTED)
    for which, k, nrem, special, label in cases:
        c, info = draw_sky(cfg, B1, which, k, REH_SEED + 1000*STRESS_TRUTHS.index(which) + k)
        c = c.copy()
        if special == 'reverse':
            c[:, 1:] = c[:, 1:, ::-1, :].copy()
        c[:, 0] = cB1[:, 0]
        removed = []
        if special == 'toomany':
            nrem = int(np.ceil(0.02*int(cq[0][2])))
        for _ in range(nrem):
            if special == 'toomany':
                nz = np.argwhere(c[0, 2] > 0)
                i_ = nz[rng.integers(len(nz))]
                c[0, 2, i_[0], i_[1]] -= 1
                removed.append((2, 0))
            else:
                nz = np.argwhere(c[:, 1:] > 0)
                i_ = nz[rng.integers(len(nz))]
                c[i_[0], 1 + i_[1], i_[2], i_[3]] -= 1
                removed.append((1 + int(i_[1]), int(i_[0])))
        idx = np.nonzero(c)
        pl = np.repeat(np.stack(idx, axis=1), c[idx], axis=0)
        tag = f'{tag0}_{which}{k}'
        prefix = os.path.join(T, f'stand_in_{which}{k}')
        D.write_rehearsal_data(T, c, pl, M3['list_sha256'], 'f', 'all', prefix=prefix,
                               gates={'mark2': os.path.join(DATA, 'dr4_wb1_gate_mark2.txt'), 'B1': GATE_B1_WB4})
        with np.load(prefix + '.npz', allow_pickle=False) as z:
            meta = json.loads(str(z['meta']))
            cc, pp = np.asarray(z['counts']), np.asarray(z['pairs'])
        lost_ids = [900000 + i for i in range(len(removed))]
        with open(prefix + '_lost.csv', 'x', encoding='utf-8', newline='\n') as fo:
            fo.write('pair,sep_bin,stratum\n' + ''.join(f'{p},{b},{q}\n' for p, (b, q) in zip(lost_ids, removed)))
        meta.update(lost_csv_sha256=sha_file(prefix + '_lost.csv'))
        meta.update(gate_wb5_sha256=gsha, n_lost=len(removed), n_wide_kept=int(sum(int(cq[q][b]) for q in D.ALLQ
                                                                                   for b in (1, 2, 3))),
                    lost_pairs=lost_ids, rv_counts={'stand-in': 0},
                    jobs={'stand-in': [{'job_id': 'none', 'creation_time': 'none'}]})
        os.remove(prefix + '.npz')
        np.savez(prefix + '.npz', counts=cc, pairs=pp, meta=np.array(json.dumps(meta, sort_keys=True)))
        stl = io.open(prefix + '_status.txt', encoding='utf-8').read().split('\n')
        stl = [l if not l.startswith('npz_sha256: ') else f'npz_sha256: {sha_file(prefix + ".npz")}' for l in stl if l]
        stl.append(f'lost_csv_sha256: {sha_file(prefix + "_lost.csv")}')
        stl.append('')
        os.remove(prefix + '_status.txt')
        with open(prefix + '_status.txt', 'x', encoding='utf-8', newline='\n') as fo:
            fo.write('\n'.join(stl))
        print(f'=== REHEARSAL {which} sky {k} ({label}; drawn from H0 {info["h"]} half {D.DIRS[info["d"]][2]}, offset '
              f'{info["applied"]:+.2f})', flush=True)
        try:
            if special == 'nogate':
                read_mode(args, cls='rehearsal', npz=prefix + '.npz', gate=os.path.join(T, 'rehearsal_gate_absent.txt'),
                          tag=tag, ident=ident)
            elif special == 'nan':
                os.environ['WB5_REHEARSE_NAN'] = '1'
                try:
                    read_mode(args, cls='rehearsal', npz=prefix + '.npz', gate=gate, tag=tag, ident=ident)
                finally:
                    os.environ.pop('WB5_REHEARSE_NAN')
            elif special == 'crash':
                os.environ['WB5_REHEARSE_CRASH'] = '1'
                try:
                    read_mode(args, cls='rehearsal', npz=prefix + '.npz', gate=gate, tag=tag, ident=ident)
                except SystemExit as e:
                    print(f'  interrupted read: exit {mask(e.code)}', flush=True)
                os.environ.pop('WB5_REHEARSE_CRASH')
                args.resume = True
                try:
                    read_mode(args, cls='rehearsal', npz=prefix + '.npz', gate=gate, tag=tag, ident=ident)
                finally:
                    args.resume = False
            else:
                read_mode(args, cls='rehearsal', npz=prefix + '.npz', gate=gate, tag=tag, ident=ident)
        except SystemExit as e:
            print(f'  read exit: {mask(e.code)}', flush=True)
            continue
        if special == 'nan':
            continue
        print(f'--- beside of {which} sky {k}', flush=True)
        if special == 'reverse':                  # a failing beside leaves the first record untouched
            os.environ['WB5_BESIDE_TEST_FAIL'] = '1'
            p0 = sha_file(record_paths('rehearsal', tag)[0])
            try:
                beside_mode(args, cls='rehearsal', npz=prefix + '.npz', tag=tag)
            except RuntimeError as e:
                print(f'  beside failed as injected ({e}); the deciding record unchanged: '
                      f'{sha_file(record_paths("rehearsal", tag)[0]) == p0}', flush=True)
            os.environ.pop('WB5_BESIDE_TEST_FAIL')
        beside_mode(args, cls='rehearsal', npz=prefix + '.npz', tag=tag)
    print('=== a second read of a recorded sky', flush=True)
    try:
        read_mode(args, cls='rehearsal', npz=os.path.join(T, 'stand_in_N0.npz'), gate=gate, tag=f'{tag0}_N0', ident=ident)
    except SystemExit as e:
        print(f'  refused: {mask(e.code)}', flush=True)


# ------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=('count', 'stress', 'identity', 'rehearse', 'read', 'beside'))
    ap.add_argument('sub', nargs='?')
    ap.add_argument('--resume', action='store_true')
    ap.add_argument('--nboot', type=int, default=N_BOOT)
    ap.add_argument('--truths')
    ap.add_argument('--k0', type=int, default=0)
    ap.add_argument('--k1', type=int, default=200)
    ap.add_argument('--chunk', type=int, default=25)
    ap.add_argument('--work', default=WORK['dir'], help='work directory (or WB5_READ_WORK); stress, rehearse, identity --trial')
    ap.add_argument('--no-gate', action='store_true')
    ap.add_argument('--trial', action='store_true', help='identity: write into --work only, never the record or the gate')
    args = ap.parse_args()
    if args.work:
        WORK['dir'] = os.path.abspath(args.work)
    elif args.mode in ('stress', 'rehearse') or (args.mode == 'identity' and args.trial):
        sys.exit('dr4_wb5_read: this mode needs a work directory: --work DIR or WB5_READ_WORK')
    if args.nboot != N_BOOT and args.mode != 'rehearse':
        sys.exit('dr4_wb5_read: --nboot other than 2,000 is for rehearsals only')
    if args.mode == 'count':
        count_mode(args)
    elif args.mode == 'identity':
        identity_mode(args)
    elif args.mode == 'stress':
        stress_combine(args) if args.sub == 'combine' else stress_part(args)
    elif args.mode == 'rehearse':
        rehearse_mode(args)
    elif args.mode == 'read':
        read_mode(args)
    else:
        beside_mode(args)


if __name__ == '__main__':
    main()
