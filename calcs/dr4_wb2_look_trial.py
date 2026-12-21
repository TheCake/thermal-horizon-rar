# -*- coding: utf-8 -*-
"""
The look after the stop of WB2 (DR4-WB2-RATES-LOOK.md, dated addition 2, question 6): would the mock skies of the
error rates have stopped on the longer companion-scale grid? Only the close-pair step of the gate's mock skies is run,
in three arms of 200 mock skies per registered truth (N, CT1, CT08; k = 0..199; the gate's seeds, rates_seeds):

  A (control): the registered configuration in full (six scale nodes, the four weights, the stored tables, the
    registered close-pair result as the source of the truths). The loop of dr4_wb2_decide.rates_part (L3156-3288) is
    followed line by line up to the status and the stop clauses. Its mock sky is drawn as the gate draws it: all four
    separation bins in one call of draw_rows (L3220), because draw_mocks (calcs/dr4_t3_read.py L829-841) draws stratum
    by stratum and bin by bin from one generator, so the close bin of strata 2 to 4 depends on the wide-bin draws of the
    strata before it: the close bin cannot be drawn alone with the same result. The mock wide-bin counts stay in memory,
    are used for nothing (H_of(c, bins=(0,)) keeps the close bin only, L3252) and are never printed or stored. This is
    a stated departure, in arm A only, from the sentence "neither drawn nor read" of addition 2.
    MARK A (fixed in addition 2): for all 600 skies the status (read or stop) and the stop clauses equal the gate's part
    records (data/dr4_wb2_decide_rates_<truth>_<k0>_<k1>.txt).
  B (bridge): six scale nodes, weight held at 0.20, H0 as the gate's; truth = one joint draw (rng of the mock seed,
    draw_joint) from this program's six-node posterior of the real close pairs at the truth's amplitude (close_posterior
    as dr4_wb2_look_fit.py calls it); rows of the close bin only (draw_rows with the wide-bin counts set to zero) from the
    stored tables of weight 0.20. The weight clause (w_stop) fires by construction on a one-node axis and is not read.
    MARK B (fixed in addition 2): the share of stopped skies pooled over the 600 within 0.08 of arm A's share counted
    without the weight clause.
  C (answer): nine scale nodes 0.25 ... 4.0 (stored six nodes joined with the new tables' 2.0, 2.8, 4.0, as
    dr4_wb2_look_fit.py joins them), weight held at 0.20; truths from the nine-node posterior; close-bin rows from the
    joined tables; the edge rule exactly as coded (edge_clauses_detail, STOP_KINDS, growth of the f_c box); w_stop not
    read. Reported: skies read per truth beside the line 160 of 200 with the exact 95 per cent binomial interval, stops
    per clause, per truth node of the companion scale and of the second width; one line per sky.

No word, no letter, no reference sky, no wide bin of a real pair. Imports dr4_wb2_decide (frozen) and calls only
functions that write no file (unit_tables, load_run_x, draw_joint, draw_rows, counts_of_H, H_of, per_bin, box_pairs,
axes_of, box_nodes, amp_posteriors, edge_clauses_detail, close_posterior, land, rates_truth, rates_seeds, cfg_of);
dr4_wb2_decide.PRINT['quiet'] = True. Output: data/dr4_wb2_look_trial.txt (refuses to overwrite).

Run from the repository root: py -X utf8 calcs/dr4_wb2_look_trial.py
"""
import sys
import os
sys.dont_write_bytecode = True
import csv
import gc
import hashlib
import io
import json
import pickle
import re
import time
from collections import Counter

ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb2_decide.py')), 'run from the repository root'
sys.path.insert(0, os.path.join(ROOT, 'calcs'))
T0 = time.time()
TEST = int(sys.argv[sys.argv.index('--test') + 1]) if '--test' in sys.argv else 0     # timing test: n skies per truth, no file

OUT = os.path.join('data', 'dr4_wb2_look_trial.txt')
if not TEST and os.path.exists(OUT):
    sys.exit(f'{OUT} exists; nothing is overwritten')

_bad_env = sorted(k for k in os.environ if re.match(r'^(WB1|WB2|T3|S4QG)', k))
if _bad_env:
    sys.exit(f'variables set in the environment: {_bad_env}; stop')


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def rp(p_):
    return p_.replace(os.sep, '/')


GATE1 = [os.path.join('data', x) for x in ('dr4_wb2_decide_b1_all.txt', 'dr4_wb2_decide_b1_all.pkl',
                                           'dr4_wb2_gate_B1.txt')]
G1_START = {f: sha(f) for f in GATE1}


def data_listing():
    d = os.path.join(ROOT, 'data')
    return {x: (os.path.getsize(os.path.join(d, x)), os.path.getmtime(os.path.join(d, x)))
            for x in os.listdir(d) if os.path.isfile(os.path.join(d, x))}


DATA0 = data_listing()

import dr4_wb2_decide as D            # noqa: E402  (import: writes nothing; checked by the data listing at the end)
import numpy as np                    # noqa: E402
from scipy.stats import beta as _beta  # noqa: E402

D.PRINT['quiet'] = True
F = D.F
ALLQ, CLEAN = D.ALLQ, D.CLEAN
PROGRAM_SHA = sha(os.path.abspath(__file__))
STAMP = time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())

KW6 = (0.25, 0.35, 0.5, 0.7, 1.0, 1.4)
KW_NEW = (1.4, 2.0, 2.8, 4.0)
KW9 = KW6 + KW_NEW[1:]
W = 0.20
POPS = (31, 202, 404, 101, 303, 505)
TRUTHS = [w_ for w_, _ in D.RATES_TRUTHS]          # N, CT1, CT08
NSKY = TEST or 200
LINE_160 = D.RATES_COMPLETE
MARK_B = 0.08

L, CHK = [], []


def p(s=''):
    s = str(s)
    L.append(s)
    print(s, flush=True)


def chk(name, ok, txt):
    CHK.append((name, bool(ok)))
    p(f'CHECK {name}: {txt} -> {"PASS" if ok else "FAIL"}')
    return ok


def cp95(k, n):
    """exact (Clopper-Pearson) 95 per cent interval of a binomial count k of n, as counts"""
    lo = 0.0 if k == 0 else float(_beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(_beta.ppf(0.975, k + 1, n - k))
    return lo*n, hi*n


p('WB2 LOOK, QUESTION 6: THE CLOSE-PAIR STEP OF THE GATE\'S MOCK SKIES ON SIX AND ON NINE COMPANION-SCALE NODES '
  '(DR4-WB2-RATES-LOOK.md, dated addition 2)')
p(f'program calcs/dr4_wb2_look_trial.py SHA-256 {PROGRAM_SHA}; run started {STAMP}' + (f'; TEST {TEST}' if TEST else ''))
p('gate-1 files at start: ' + '; '.join(f'{rp(f)} {G1_START[f]}' for f in GATE1))
p('stated departure (arm A only): the mock sky is drawn as the gate draws it, all four separation bins in one call of '
  'draw_rows, because the generator is shared across strata and bins (draw_mocks draws stratum by stratum, bin by bin) '
  'and the close bin cannot be drawn alone with the same result; the mock wide-bin counts stay in memory, are used for '
  'nothing and are neither printed nor stored. Arms B and C draw the close bin only.')
p('no real wide pair is read; no reference sky, word or letter is computed; the weight clause (w_stop) is not read in '
  'arms B and C (one weight node, it fires by construction).')

# ------------------------------------------------------------ the registered close-pair result and configuration
B1PKL = os.path.join('data', 'dr4_wb2_decide_b1_all.pkl')
with open(B1PKL, 'rb') as fi:
    B1R = pickle.load(fi)
cfg = D.cfg_of(D.REAL_LIST)                     # rates_step L5623: cfg_of(args.list) with the default list
diff_keys = sorted(k for k in set(cfg) | set(B1R['cfg']) if
                   (tuple(cfg[k]) if isinstance(cfg.get(k), (list, tuple)) else cfg.get(k))
                   != (tuple(B1R['cfg'][k]) if isinstance(B1R['cfg'].get(k), (list, tuple)) else B1R['cfg'].get(k)))
chk('config', B1R['ok'] and B1R['verdict'] == 'PASS' and not diff_keys and tuple(cfg['kwgrid']) == KW6
    and W in tuple(cfg['weights']),
    f'the gate\'s configuration cfg_of({D.REAL_LIST!r}) equals the registered close-pair step\'s on every key '
    f'(differing: {diff_keys}); b1 verdict {B1R["verdict"]}; weights {list(cfg["weights"])}; scales {list(cfg["kwgrid"])}; '
    f'amplitudes {list(cfg["amps"])}; widths {list(cfg["wsgrid"])}; box start ({D.FC_LO0:g}, {D.FC_HI0:g}); clean strata '
    f'{list(CLEAN)}; STOP_KINDS {list(D.STOP_KINDS)}; shares edge {D.EDGE_SHARE} weight {D.EDGE_W} stop {D.STOP_SHARE}')
h, r = cfg['hs'][0], D.NESTED                   # rates_part L3157
ws = list(cfg['weights'])                       # L3160
box_real = tuple(B1R['box'])

# ------------------------------------------------------------ the gate's part records (text), per sky
rx_truth = re.compile(r'^  rates (\S+) sky (\d+): truth drawn \(half ([AB])\): ')
rx_stopby = re.compile(r'^  rates (\S+) sky (\d+): stopped by (.*)$')
rx_stop = re.compile(r'^  rates (\S+) sky (\d+) \(offset [+-]\d\.\d\d\): stop; carried no further \(clauses (\[.*\])\)$')
rx_read = re.compile(r'^  rates (\S+) sky (\d+) \(offset [+-]\d\.\d\d, (?:A->B|B->A)\): T ')
REC = {w_: {} for w_ in TRUTHS}
REC_FILES = []
for w_ in TRUTHS:
    for k0 in range(0, 200, 25):
        fn = os.path.join('data', f'dr4_wb2_decide_rates_{w_}_{k0}_{k0 + 25}.txt')
        REC_FILES.append(fn)
        with io.open(fn, encoding='utf-8') as f:
            for ln in f:
                ln = ln.rstrip('\n')
                m = rx_truth.match(ln)
                if m and m.group(1) == w_:
                    REC[w_].setdefault(int(m.group(2)), {})['truth_line'] = ln
                    continue
                m = rx_stopby.match(ln)
                if m and m.group(1) == w_:
                    kinds_ = [x.split(' half ')[0] for x in m.group(3).split('; ')]
                    why_ = ['fc_grown_high'] if 'fc_high' in kinds_ else sorted(set(kinds_))
                    REC[w_].setdefault(int(m.group(2)), {}).update(stopby_line=ln, why=why_)
                    continue
                m = rx_stop.match(ln)
                if m and m.group(1) == w_:
                    REC[w_].setdefault(int(m.group(2)), {}).update(status='stop', kinds=m.group(3))
                    continue
                m = rx_read.match(ln)
                if m and m.group(1) == w_:
                    REC[w_].setdefault(int(m.group(2)), {}).update(status='read', why=[])
chk('records', all(sorted(REC[w_]) == list(range(200)) and all('status' in REC[w_][k] for k in range(200))
                   for w_ in TRUTHS),
    'the 24 part records hold one status for each of the 200 skies of N, CT1 and CT08: '
    + ', '.join(f'{w_} read {sum(1 for x in REC[w_].values() if x.get("status") == "read")} / stop '
                f'{sum(1 for x in REC[w_].values() if x.get("status") == "stop")}' for w_ in TRUTHS))

# ------------------------------------------------------------ real close pairs (as dr4_wb2_look_fit.py L129-167)
NPZ = os.path.join('data', 'dr4_wb1_data_B1.npz')
CSV = os.path.join('data', 'dr4_wb1_data_B1_pairs.csv')
STAT = os.path.join('data', 'dr4_wb1_data_B1_status.txt')
ADIR = 'data/dr4_wb1_pull_A_20261219T112642Z'
MAN = os.path.join(ADIR, 'kept_pairs.csv')
with io.open(MAN, encoding='utf-8') as fi:
    _first = fi.readline()
    assert _first.startswith('#'), 'kept_pairs.csv: first line'
    man = [r_['sep_bin'] for r_ in csv.DictReader(fi)]
n_close_man = sum(1 for s in man if s == '0')
with io.open(CSV, encoding='utf-8') as fi:
    rows = list(csv.DictReader(fi))
sb = [r_['sbin'] for r_ in rows]
ok_close = chk('pairs-close-only', len(rows) == n_close_man == 27379 and all(s == '0' for s in sb),
               f'manifest of pull A: {n_close_man} kept pairs in the close bin; the pairs csv holds {len(rows)} rows, all '
               f'of separation bin 0: {all(s == "0" for s in sb)} (needed 27379, all 0)')
if not ok_close:
    sys.exit('not the close bin only; stop before any cell is read')
cells_ = np.array([[int(r_['stratum']), int(r_['sbin']), int(r_['iv']), int(r_['ig'])] for r_ in rows], np.int64)
del rows
rebuilt = np.zeros((4, 4, 20, 6), np.int64)
np.add.at(rebuilt, (cells_[:, 0], cells_[:, 1], cells_[:, 2], cells_[:, 3]), 1)
with np.load(NPZ, allow_pickle=False) as z:
    counts = np.asarray(z['counts']).astype(np.int64)
    meta = json.loads(str(z['meta']))
st_ = dict(l_.split(': ', 1) for l_ in io.open(STAT, encoding='utf-8').read().split('\n')[1:] if ': ' in l_)
nsha, csha = sha(NPZ), sha(CSV)
chk('data-as-b1', st_.get('npz_sha256') == nsha and meta.get('pairs_csv_sha256') == csha == st_.get('pairs_csv_sha256')
    and B1R['inputs'].get('data') == nsha and B1R['inputs'].get('pairs_csv') == csha
    and np.array_equal(rebuilt, counts) and int(counts[:, 1:].sum()) == 0,
    'npz and pairs csv as the status file and the registered close-pair step name them; the pairs rebuild the counts; '
    f'pairs in other bins {int(counts[:, 1:].sum())}')
Hreal = D.H_of(counts, bins=(0,))

# ------------------------------------------------------------ the gate's tables (four weights, six scale nodes)
INPUTS = []
for w_ in ws:
    for p_ in POPS:
        f_ = D.files_of(cfg, D.tag_of(cfg, h, w_, r, p_), p_)
        for k_ in ('t9i', 'l9i'):
            INPUTS.append(f'{rp(f_[k_])} {os.path.getsize(f_[k_])} bytes')
t_ = time.time()
halves, cq = D.unit_tables(cfg, h, r)           # L3159
chk('tables-gate', D.checks_ok() and all(int(cq[q][0]) == int(counts[q, 0].sum()) for q in ALLQ),
    f'unit_tables: {len(ws)} weights x 2 halves read with the frozen program\'s own checks ({len(F.CHECKS)} of them, '
    f'failed {D.failed_checks()}); close-bin pair counts per stratum equal the data\'s; {time.time() - t_:.0f} s')
cfg6 = dict(cfg, weights=(W,))
cfg9 = dict(cfg, weights=(W,), kwgrid=KW9)


# ------------------------------------------------------------ the close-pair step of one mock sky (L3251-3276)
def close_step(Hc, halves_g, cfg_, drop_w):
    """Lw per half over the configuration's weights (L3253), the clauses on the start box (L3258-3269), status and
    stop clauses (L3270-3276). drop_w: the weight clause is not read (removed from the kinds and the details)."""
    ws_ = list(cfg_['weights'])
    Lw = {g: [F.per_bin(Hc, halves_g[g][w_], nread=len(cfg_['amps'])) for w_ in ws_] for g in ('A', 'B')}
    box = (D.FC_LO0, D.FC_HI0)
    detail = []

    def clauses_on(box, grown=False):
        pairs, lp = D.box_pairs(box, cfg_)
        axes = D.axes_of(cfg_, box)
        kinds = set()
        for g in ('A', 'B'):
            ps = [D.amp_posteriors(Lw[g], pairs, lp, cfg_['amps'].index(a), (0,), D.box_nodes(box, cfg_), axes)
                  for a in (0.0, 1.0)]
            fx = D.edge_clauses_detail({x: 0.5*(ps[0][x] + ps[1][x]) for x in ps[0]}, axes)
            if drop_w:
                fx = [x for x in fx if x['kind'] != 'w_stop']
            kinds |= {x['kind'] for x in fx}
            detail.extend(dict(x, half=g, grown_box=grown) for x in fx)
        return kinds
    kinds = clauses_on(box)
    status, why = 'read', []
    if kinds & set(D.STOP_KINDS):
        status, why = 'stop', sorted(kinds & set(D.STOP_KINDS))
    elif 'fc_high' in kinds or 'fc_low' in kinds:
        box = (0.0 if 'fc_low' in kinds else D.FC_LO0, 0.45 if 'fc_high' in kinds else D.FC_HI0)
        if 'fc_high' in clauses_on(box, grown=True):
            status, why = 'stop', ['fc_grown_high']
    sd = [x for x in detail if x['kind'] in why or (why == ['fc_grown_high'] and x['grown_box']
                                                     and x['kind'] == 'fc_high')]
    return dict(status=status, why=why, kinds=sorted(kinds), sd=sd)


def stopby_line(which, k, sd):
    """L3284-3286, verbatim"""
    return (f'  rates {which} sky {k}: stopped by ' + '; '.join(
        f'{x["kind"]} half {x["half"]}: {x["axis"]}{"" if x["stratum"] is None else " Q" + str(x["stratum"] + 1)} '
        f'{x["end"]} end ({x["value"]:g}) share {x["share"]:.3f}' for x in sd))


def truth_dict(cfg_, tr, kd_w):
    return dict(f_c=cfg_['fcgrid'][tr['ic']], f_w=cfg_['fcgrid'][tr['iw']], w=kd_w, ff=D.FF_VALUES[tr['ff']],
                kw=cfg_['kwgrid'][tr['kw']], ws=cfg_['wsgrid'][tr['ws']],
                fpm=[cfg_['fpmgrid'][tr['node'][q][0]] for q in ALLQ], sq=[D.SQ_VALUES[tr['node'][q][1]] for q in ALLQ])


def truth_line(which, k, g0, t_):
    """L3229-3234 for a registered truth, verbatim"""
    return (f'  rates {which} sky {k}: truth drawn (half {g0}): f_c {t_["f_c"]:g}, f_w {t_["f_w"]:g}, weight {t_["w"]:g}'
            + f', far-star {t_["ff"]:g}, scale {t_["kw"]:g}, second width {t_["ws"]:g}; noise factors '
            + '/'.join(f'{x:g}' for x in t_['fpm']) + '; spreads ' + '/'.join(f'{x:g}' for x in t_['sq']))


def run_arm(arm, post_of, halves_draw, cfg_, drop_w, close_only):
    """one arm: per truth, per k, the gate's seed, one joint draw, the rows, the close-pair step"""
    res = {}
    for which in TRUTHS:
        a_true, _ = D.rates_truth(which, 0)                         # L3156
        res[which] = []
        for k in range(NSKY):
            _, delta = D.rates_truth(which, k)                      # L3181
            d0 = k % 2                                              # L3182
            g0 = D.DIRS[d0][2]                                      # L3183
            mseed, _, _, _ = D.rates_seeds(which, k)                # L3184
            rng = np.random.default_rng(mseed)                      # L3188
            nd = D.draw_joint(post_of[(g0, a_true)], rng, 1)[0]     # L3189
            tr = dict(a=cfg_['amps'].index(a_true), ic=nd['ic'], iw=D.land(cfg_, nd['ic'], delta), ff=nd['ff'],
                      kw=nd['kw'], ws=nd['ws'], node={q: nd['node'][q] for q in ALLQ})   # L3190
            kd = nd['k']
            if close_only:
                c0 = {q: np.array([cq[q][0], 0, 0, 0], dtype=cq[q].dtype) for q in ALLQ}
                H, oka = D.draw_rows(halves_draw[g0][W], tr, c0, rng, 1)
            else:
                H, oka = D.draw_rows(halves_draw[g0][ws[kd]], tr, cq, rng, 1)            # L3220
            c = D.counts_of_H(H, 0)                                 # L3251
            del H
            Hc = D.H_of(c, bins=(0,))                               # L3252
            ncl = int(c[:, 0].sum())
            del c
            st = close_step(Hc, halves_draw, cfg_, drop_w)
            x = dict(which=which, k=k, g0=g0, delta=delta, ok=oka and ncl == int(sum(cq[q][0] for q in ALLQ)),
                     tr=dict(ic=tr['ic'], k=kd, ff=tr['ff'], kw=tr['kw'], ws=tr['ws'], node=dict(tr['node'])),
                     t=truth_dict(cfg_, tr, cfg_['weights'][kd]), **st)
            if arm == 'A' and 'w_stop' in st['kinds']:
                x['nw'] = close_step(Hc, halves_draw, cfg_, True)   # arm A counted without the weight clause
            elif arm == 'A':
                x['nw'] = dict(status=st['status'], why=st['why'])
            res[which].append(x)
        print(f'  arm {arm} {which}: {NSKY} skies, {time.time() - T0:.0f} s', flush=True)
    return res


# ------------------------------------------------------------ arm A
p('')
p('ARM A (control): the registered configuration in full')
tA = time.time()
postA = {(g, a): B1R['posterior'][(h, r, g, a)] for g in ('A', 'B') for a in cfg['truth_amps']}
RA = run_arm('A', postA, halves, cfg, False, False)
tA = time.time() - tA
diffs, n_same, n_lines_same, n_stopby_same, n_stopby = [], 0, 0, 0, 0
for which in TRUTHS:
    for x in RA[which]:
        rec = REC[which][x['k']]
        same = x['status'] == rec['status'] and list(x['why']) == list(rec['why'])
        n_same += same
        if not same:
            diffs.append((which, x['k'], (x['status'], x['why'], x['kinds']), (rec['status'], rec['why'], rec.get('kinds'))))
        n_lines_same += truth_line(which, x['k'], x['g0'], x['t']) == rec.get('truth_line')
        if x['status'] == 'stop' and rec['status'] == 'stop':
            n_stopby += 1
            n_stopby_same += stopby_line(which, x['k'], x['sd']) == rec.get('stopby_line')
NA = len(TRUTHS)*NSKY
MARK_A_OK = chk('MARK-A', n_same == NA and all(x['ok'] for w_ in TRUTHS for x in RA[w_]),
                f'{n_same} of {NA} skies have the gate\'s status and stop clauses (mark: {NA} of {NA}); every drawn sky '
                'holds every bin of the tables and the registered close-bin count')
p(f'information: the truth line (L3229-3234) equals the record\'s, character for character, in {n_lines_same} of {NA} '
  f'skies; the "stopped by" line (L3284-3286, clauses, halves, ends and shares to three decimals) in {n_stopby_same} of '
  f'{n_stopby} skies stopped in both')
for d_ in diffs[:3]:
    p(f'  DIFFERS: {d_[0]} sky {d_[1]}: here {d_[2]}; record {d_[3]}')
p(f'arm A run time {tA:.0f} s')


def tally(R, key='status', whykey='why', sub=None):
    out_ = {}
    for which in TRUTHS:
        xs = [(x[sub] if sub else x) for x in R[which]]
        out_[which] = dict(read=sum(1 for x in xs if x[key] == 'read'), stop=sum(1 for x in xs if x[key] == 'stop'),
                           cl=Counter(c_ for x in xs for c_ in x[whykey]))
    return out_


TA, TAnw = tally(RA), tally(RA, sub='nw')
for which in TRUTHS:
    p(f'  {which}: read {TA[which]["read"]} / stop {TA[which]["stop"]} (clauses {dict(TA[which]["cl"])}); without the '
      f'weight clause read {TAnw[which]["read"]} / stop {TAnw[which]["stop"]} (clauses {dict(TAnw[which]["cl"])})')
shareA_nw = sum(TAnw[w_]['stop'] for w_ in TRUTHS)/NA
p(f'arm A pooled share stopped: {sum(TA[w_]["stop"] for w_ in TRUTHS)/NA:.4f} with the weight clause, {shareA_nw:.4f} '
  'without it')

# ------------------------------------------------------------ arm B: six nodes, weight 0.20 held
p('')
p(f'ARM B (bridge): six scale nodes, weight {W} held, H0 {h/10:g}; truths from this program\'s six-node posterior')
box_b = box_real
pairsR, _ = D.box_pairs(box_b, cfg6)
halves6 = {g: {W: halves[g][W]} for g in ('A', 'B')}
post6 = {}
cmax = 0.0
kR = ws.index(W)
for g in ('A', 'B'):
    Lw = [F.per_bin(Hreal, halves6[g][W], nread=len(cfg['amps']))]
    for a in cfg['truth_amps']:
        post6[(g, a)] = D.close_posterior(Lw, cfg6, cfg['amps'].index(a), box_b, pairsR, None)
        for ic in D.box_nodes(box_b, cfg):
            sR = B1R['posterior'][(h, r, g, a)]['nodes'][(ic, kR)]['shared']
            sL = post6[(g, a)]['nodes'][(ic, 0)]['shared']
            fin = np.isfinite(sR) & np.isfinite(sL)
            cmax = max(cmax, float(np.max(np.abs(sR[fin] - sL[fin]))) if fin.any() else 0.0)
    del Lw
chk('posterior-6', cmax <= 1e-9, f'the six-node posterior of (far-star, scale, width) given f_c at weight {W} equals the '
    f'registered step\'s at that weight: largest |difference| {cmax:.3e} (mark 1e-9); box {box_b}')
tB = time.time()
RB = run_arm('B', post6, halves6, cfg6, True, True)
tB = time.time() - tB
TB = tally(RB)
shareB = sum(TB[w_]['stop'] for w_ in TRUTHS)/NA
for which in TRUTHS:
    p(f'  {which}: read {TB[which]["read"]} / stop {TB[which]["stop"]} (clauses {dict(TB[which]["cl"])})')
MARK_B_OK = chk('MARK-B', abs(shareB - shareA_nw) <= MARK_B,
                f'pooled share stopped in arm B {shareB:.4f} against arm A without the weight clause {shareA_nw:.4f}: '
                f'difference {shareB - shareA_nw:+.4f} (mark: within {MARK_B})')
eq_all = sum(1 for w_ in TRUTHS for xa, xb in zip(RA[w_], RB[w_])
             if (xa['tr']['ic'], xa['tr']['ff'], xa['tr']['kw'], xa['tr']['ws'], xa['tr']['node'])
             == (xb['tr']['ic'], xb['tr']['ff'], xb['tr']['kw'], xb['tr']['ws'], xb['tr']['node']))
eq_w = sum(1 for w_ in TRUTHS for xa, xb in zip(RA[w_], RB[w_])
           if ws[xa['tr']['k']] == W and (xa['tr']['ic'], xa['tr']['ff'], xa['tr']['kw'], xa['tr']['ws'], xa['tr']['node'])
           == (xb['tr']['ic'], xb['tr']['ff'], xb['tr']['kw'], xb['tr']['ws'], xb['tr']['node']))
nA_w = sum(1 for w_ in TRUTHS for xa in RA[w_] if ws[xa['tr']['k']] == W)
p(f'information: the drawn truth of arm B equals arm A\'s (f_c, far-star, scale, width, every stratum\'s factor and spread) '
  f'in {eq_all} of {NA} skies; arm A drew the weight {W} in {nA_w} skies, of which {eq_w} have the same truth in B')
same_st = sum(1 for w_ in TRUTHS for xa, xb in zip(RA[w_], RB[w_]) if xa['nw']['status'] == xb['status'])
p(f'information: the same status as arm A without the weight clause in {same_st} of {NA} skies (the close rows differ: '
  'B draws the close bin alone)')
p(f'arm B run time {tB:.0f} s')
gc.collect()


# ------------------------------------------------------------ arm C: nine nodes (the join of dr4_wb2_look_fit.py L185-235)
def new_files(p_):
    t = f'wb2xq{h}w20rnp{p_}'
    return t, os.path.join('data', f'stage9i_tables_t3{t}_{p_}_BE.npz'), os.path.join('data', f'stage9i_lpp_t3{t}_{p_}_BE.npy')


def old_files(p_):
    t = D.tag_of(cfg, h, W, 'n', p_)
    f = D.files_of(cfg, t, p_)
    return t, f['t9i'], f['l9i']


def arith(m):
    """the arithmetic of dr4_wb2_decide.load_run_x (L519-535) on one stratum's stacked array, verbatim
    (copied from dr4_wb2_look_fit.py L196-210)"""
    d = m.shape[:7]
    nb, nc = m.shape[7], m.shape[8]*m.shape[9]
    dims = dict(sh=d, nb=nb, nc=nc, nv=m.shape[8], ng=m.shape[9])
    m = np.ascontiguousarray(m.reshape(-1, nb, nc))
    bad = np.isnan(m)
    assert np.all(bad.all(axis=2) | (~bad).all(axis=2)), 'partial NaN bin'
    sk = bad.all(axis=2)
    if sk.any():
        sys.exit('missing bins (no probabilities); stop')
    m[bad] = 0.0
    ps = np.exp(m).sum(axis=2)
    pb = bool(np.isposinf(m).any() or float(np.max(np.abs(ps - 1.0))) > 1e-9)
    return (m.reshape(m.shape[0], nb*nc), sk), dims, pb


def load_joined(p_):
    """the nine-node table of population p_ (copied from dr4_wb2_look_fit.py L213-235, join=True)"""
    _, t9o, l9o = old_files(p_)
    with np.load(t9o, allow_pickle=True) as z:
        ag = [float(x) for x in z['A_FINE']]
        LNPI = np.asarray(z['LNPI'], float)
        D2 = np.asarray(z['D2'])
        fpm = tuple(float(x) for x in z['FPM'])
    S = np.load(l9o, mmap_mode='r')
    N = np.load(new_files(p_)[2], mmap_mode='r')
    src = [ag.index(a) for a in cfg['amps']]
    T, dims, pbad = {}, None, []
    for q in ALLQ:
        m = np.stack([np.concatenate([np.asarray(S[i, q], dtype=float), np.asarray(N[i, q, :, :, :, 1:], dtype=float)],
                                     axis=3) for i in src])
        T[q], dims, pb = arith(m)
        if pb:
            pbad.append(q)
        del m
    return dict(T=T, dims=dims, LNPI=LNPI, D2=D2, fpm=fpm), pbad


# free the gate's tables of the other weights before the nine-node tables are read
for g in ('A', 'B'):
    for w_ in ws:
        if w_ != W:
            halves[g][w_] = None
D.TABLE_CACHE.clear()
gc.collect()
p('')
p(f'ARM C (answer): nine scale nodes {list(KW9)}, weight {W} held, H0 {h/10:g}; truths from this program\'s nine-node '
  'posterior; close-bin rows from the joined tables')
for p_ in POPS:
    _, t9n, l9n = new_files(p_)
    for f_ in (t9n, l9n):
        INPUTS.append(f'{rp(f_)} {os.path.getsize(f_)} bytes SHA-256 {sha(f_)}')
halves9 = {}
for g, mem in (('A', F.HALF_A6), ('B', F.HALF_B6)):
    runs = []
    for p_ in mem:
        r_, pb_ = load_joined(p_)
        chk(f'probs-joined-{p_}', not pb_, 'nine-node table: probabilities finite, summing to 1 per row, stratum and bin')
        c_ = {q: np.asarray(r_['D2'][q]).reshape(4, -1).sum(axis=1).astype(np.int64) for q in ALLQ}
        if not all(np.array_equal(c_[q], cq[q]) for q in ALLQ):
            sys.exit('pair counts differ from the gate\'s tables; stop')
        runs.append(r_)
    halves9[g] = {W: F.avg_runs(runs)}
    del runs
    gc.collect()
dj = 0.0
for g in ('A', 'B'):
    for q in ALLQ:
        sh9 = halves9[g][W]['dims']['sh']
        sh6 = halves6[g][W]['dims']['sh']
        M9 = halves9[g][W]['T'][q][0].reshape(sh9 + (-1,))[:, :, :, :, :6]
        M6 = halves6[g][W]['T'][q][0].reshape(sh6 + (-1,))
        dj = max(dj, float(np.max(np.abs(M9 - M6))))
        del M9, M6
chk('join-first-six', dj == 0.0, f'the averaged nine-node tables on their first six scale nodes equal the gate\'s averaged '
    f'six-node tables at weight {W}: largest |difference| {dj:.3e} (mark 0, bit for bit)')
for g in ('A', 'B'):
    halves[g][W] = None
del halves6
gc.collect()
post9 = {}
for g in ('A', 'B'):
    Lw = [F.per_bin(Hreal, halves9[g][W], nread=len(cfg['amps']))]
    for a in cfg['truth_amps']:
        post9[(g, a)] = D.close_posterior(Lw, cfg9, cfg['amps'].index(a), box_b, pairsR, None)
    del Lw
kwm = {}
for (g, a), pst in post9.items():
    m_ = np.zeros(len(KW9))
    for key, pr in pst['pjoint'].items():
        P = np.exp(pst['nodes'][key]['shared'])
        m_ += pr*P.sum(axis=(0, 2))/P.sum()
    kwm[(g, a)] = m_
p('the truth posteriors\' companion-scale marginals (nine nodes; compare data/dr4_wb2_look_fit_long.txt): '
  + '; '.join(f'half {g} law {a:g} ' + '/'.join(f'{x:.3f}' for x in kwm[(g, a)]) for (g, a) in sorted(kwm)))
tC = time.time()
RC = run_arm('C', post9, halves9, cfg9, True, True)
tC = time.time() - tC
TC = tally(RC)

p('')
p(f'ARM C RESULT: skies that go on to be read, per truth, of {NSKY}, beside the gate\'s line {LINE_160} of 200 '
  '(exact 95 per cent binomial interval)')
for which in TRUTHS:
    n_ = TC[which]['read']
    lo, hi = cp95(n_, NSKY)
    p(f'  {which}: read {n_} of {NSKY} (95 per cent interval {lo:.1f} to {hi:.1f}); stopped {TC[which]["stop"]}; '
      f'{"at or above" if n_ >= LINE_160 else "below"} the line {LINE_160}; gate (six nodes, four weights) read '
      f'{TA[which]["read"]}')
p('stops per clause (a sky stopped by two clauses counts under both):')
allcl = ['kw_stop', 'ws_stop', 'sq_stop', 'w_stop', 'fc_grown_high']
for which in TRUTHS:
    p(f'  {which}: ' + ', '.join(f'{c_} {TC[which]["cl"].get(c_, 0)}' for c_ in allcl))
p('every clause that fired on the start box, any half, read or stopped sky (count of skies; w_stop not read):')
for which in TRUTHS:
    p(f'  {which}: ' + str(dict(Counter(c_ for x in RC[which] for c_ in x['kinds']))))
p('stops by the truth node of the companion scale (stopped / skies with that node):')
for which in TRUTHS:
    p(f'  {which}: ' + ', '.join(f'{v:g}: {sum(1 for x in RC[which] if x["t"]["kw"] == v and x["status"] == "stop")}/'
                                f'{sum(1 for x in RC[which] if x["t"]["kw"] == v)}' for v in KW9))
p('stops by the truth node of the second width (stopped / skies with that node):')
for which in TRUTHS:
    p(f'  {which}: ' + ', '.join(f'{v:g}: {sum(1 for x in RC[which] if x["t"]["ws"] == v and x["status"] == "stop")}/'
                                f'{sum(1 for x in RC[which] if x["t"]["ws"] == v)}' for v in cfg['wsgrid']))
p('stopped skies by clause and end (count of skies; the half that fired; median share on the end):')
for which in TRUTHS:
    grp = {}
    for x in RC[which]:
        for d_ in x['sd']:
            key = (d_['kind'], d_['axis'], d_['end'], d_['value'])
            grp.setdefault(key, []).append(d_['share'])
    p(f'  {which}: ' + ('; '.join(f'{k_[0]} {k_[1]} {k_[2]} end ({k_[3]:g}) {len(v_)} half-fires, median share '
                                  f'{float(np.median(v_)):.3f}' for k_, v_ in sorted(grp.items())) or 'none'))
p(f'arm C run time {tC:.0f} s')
p('')
p('one line per mock sky of arm C: truth, k, half, truth scale, truth second width, status, stop clauses, every clause '
  'that fired on the start box')
for which in TRUTHS:
    for x in RC[which]:
        p(f'  C {which} {x["k"]} {x["g0"]} kw {x["t"]["kw"]:g} ws {x["t"]["ws"]:g} {x["status"]} '
          f'[{",".join(x["why"])}] [{",".join(x["kinds"])}]')

if not MARK_A_OK:
    p('')
    p('MARK A FAILED: arm C is shown and NOT read as an answer.')
elif not MARK_B_OK:
    p('')
    p('MARK B FAILED: arm C is shown with that said beside it.')

# ------------------------------------------------------------ end
G1_END = {f: sha(f) for f in GATE1}
DATA1 = data_listing()
changed = sorted(x for x in DATA0 if DATA1.get(x) != DATA0[x])
added = sorted(x for x in DATA1 if x not in DATA0)
p('')
chk('gate1-unchanged', G1_END == G1_START, 'the three gate-1 files hash the same at the end: '
    + '; '.join(f'{rp(f)} {G1_END[f]}' for f in GATE1))
chk('no-file-written', not changed and not added, f'data/: no file changed ({changed[:3]}) and none added ({added[:3]}) '
    'before the output of this program')
chk('frozen-checks', D.checks_ok(), f'the frozen program\'s own checks during this run: {len(F.CHECKS)}, failed '
    f'{D.failed_checks()}')
p('inputs: ' + '; '.join(f'{rp(f_)} SHA-256 {sha(f_)}' for f_ in (NPZ, CSV, STAT, B1PKL, MAN))
  + '; the decision program calcs/dr4_wb2_decide.py SHA-256 ' + D.PROGRAM_SHA)
p('part records: ' + '; '.join(f'{rp(f_)} {sha(f_)[:16]}' for f_ in REC_FILES))
for x in INPUTS:
    p('  table ' + x)
p(f'run ended {time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime())}; run time {time.time() - T0:.0f} s')
p(f'checks: {sum(1 for _, ok in CHK if ok)} of {len(CHK)} PASS'
  + ('' if all(ok for _, ok in CHK) else f'; FAILED: {[n_ for n_, ok in CHK if not ok]}'))
if TEST:
    print('TEST run: nothing written')
    sys.exit(0)
txt = '\n'.join(L) + '\n'
assert ROOT not in txt and ROOT.replace('\\', '/') not in txt and 'private' not in txt, 'a local path in the output'
with io.open(OUT, 'x', encoding='utf-8', newline='\n') as fo:
    fo.write(txt)
print(f'written: {rp(OUT)}')
