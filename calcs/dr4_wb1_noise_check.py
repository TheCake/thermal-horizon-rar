"""
WB1 forecast: is the assumed velocity noise like the noise DR4 showed?

    py -X utf8 calcs/dr4_wb1_noise_check.py   ->  data/dr4_wb1_noise_check.txt

No GPU, no network, no archive. Mock-sky forecast bookkeeping only; moves no
credence.

WHAT IS COMPARED. In the fit scripts (calcs/stage9i_finealpha.py, eval_block_two,
L654-670) the model's observed velocity carries, per axis, the noise
sqrt((f_pm * sigma_O)^2 + ws^2) [km/s], with sigma_O the per-axis velocity error
of the loader (calcs/dr4_t3_loader.py _sig_c, L68-74) and ws the "second noise
width". The same expression is used by the DR4 fits of the development set and
by the forecast, so the two are comparable once sigma_O is known for each:
  - real: sigma_O = the DR4 formal errors of the 14,070 development pairs
    (calcs/dr4_t3_build.py, sig_O of build(); pairs matched with T3_MATCH=src,
    pull B), f_pm and ws from the stored DR4 clean-strata tables of the round
    whose noise grid ends at 23.1 (calcs/dr4_t3_cfg_read_dw.json: 12 table sets,
    options n, 0, 1 x families simple, BE x realizations 31, 101), read as the
    joint fit of the clean quartiles with the companion fraction pinned
    (the marginalization of dr4_t3_read.fpm_mean_strata, keeping ws);
  - forecast: sigma_O = the forecast DR4 error of the 27,007 candidates
    (calcs/dr4_wb1_model.py forecast_sig_O: EDR3 errors times the G-bin
    DR4/EDR3 ratios of calcs/dr4_t3b_sample.py), taken here from the candidate
    list's column sigv_dr4size_forecast_kms divided by sqrt(2); f_pm and ws =
    the truth nodes of the forecast read (data/dr4_wb1_power.txt), settings
    "as EDR3" and "pessimistic".
Of the candidates this script reads only identifiers, separations and error
columns (no proper motion, parallax or velocity).

FOUR CAUTIONS.
 (1) The DR4 fits had the second width on two nodes only (0 and 0.045 km/s);
     at the preferred companion fraction most of the posterior sits on the top
     node 0.045, so the real noise floor may be higher than this grid shows.
 (2) The "as EDR3" factors of the forecast were fitted against EDR3 errors
     (T3_SIGO=scale:1 in calcs/stage4ql.sh) and applied as truths against the
     forecast DR4 errors (T3_SIGO=table in calcs/dr4_wb1.sh), about 0.32 of the
     EDR3 errors: the same factor means a smaller absolute noise there.
 (3) The DR4 fits were made with the fit scripts before the read-time
     correction of stage 4QK and on velocities without the axis-turn
     correction of stage 4QB; the forecast tables carry both.
 (4) The strata differ: quartiles of the pair maximum of the DR4 ruwe for the
     development set, of the EDR3 ruwe for the candidates (the candidates'
     ruwe is not read here, so their forecast errors are not split by stratum).
"""
import csv
import io
import json
import math
import os
import re
import sys

import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)
os.environ.setdefault('T3_MATCH', 'src')
os.environ.setdefault('T3_VEL', 'pull')
import dr4_t3_loader as LDR    # noqa: E402
import dr4_t3_read as R        # noqa: E402

OUTF = 'data/dr4_wb1_noise_check.txt'
CAND = 'data/dr4_t3b_sample_candidates.csv'
POWER = 'data/dr4_wb1_power.txt'
CFG = 'calcs/dr4_t3_cfg_read_dw.json'
FTAB = 'data/stage9i_tables_t3wb1f674w15p31_31_BE.npz'   # one forecast table
N_DEV = 14070
N_CAND = 27007
WS_DR4 = (0.0, 0.045)           # stage9i_finealpha.py L266 (the DR4 rounds)
WS_F = (0.0, 0.045, 0.10, 0.20)  # stage4qg_run.py WS_JOINT (forecast tables)
FC_CENTRAL = 0.20               # the forecast's central companion fraction
WS_ASDR4 = 0.045
SBINS = LDR.SBINS
CHK = []
L_ = []


def P(s=''):
    print(s, flush=True)
    L_.append(s)


def check(name, ok, detail):
    CHK.append((name, bool(ok)))
    P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} -- {detail}")


def med(x):
    return float(np.median(x)) if len(x) else float('nan')


def blab(bi):
    return f'{SBINS[bi][0]}-{SBINS[bi][1]} kAU' if bi < len(SBINS) else 'all'


P('WB1 forecast: the assumed velocity noise against the noise of the DR4 fits '
  'of the development set')
P('Mock-sky forecast bookkeeping; no letter, moves no credence. Units: km/s '
  'per axis. Cautions: see the header of calcs/dr4_wb1_noise_check.py.')
P()

# ---------------------------------------------------------------- dev set
from astropy.io import fits  # noqa: E402
d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
L = LDR.t3_load('dr4', 'table', d=d)
rows = np.where(L['ok'])[0]
s_d = np.asarray(L['s_d'], float)
sigD = np.asarray(L['sig_O'], float)
qual = np.asarray(L['qual'], float)
check('dev-count', len(rows) == N_DEV and sigD.size == N_DEV,
      f'development pairs kept by the DR4 build: {len(rows)} (expected {N_DEV}); '
      f'quality statistic {L.get("stat")}')
qs_ = np.percentile(qual, [25, 50, 75])          # dr4_t3_loader.t3_strata
QM = [qual <= qs_[0], (qual > qs_[0]) & (qual <= qs_[1]),
      (qual > qs_[1]) & (qual <= qs_[2]), qual > qs_[2]]
BD = [(s_d >= b[0]) & (s_d < b[1]) for b in SBINS]

# the forecast formula on the development pairs (their EDR3 columns)
import dr4_wb1_model as WM     # noqa: E402  (WB1_SAMPLE unset: edr3 mode)
import dr4_road_counts as RC   # noqa: E402
fac = WM.forecast_factors(d)
plx = 0.5*(d['parallax1'] + d['parallax2'])
sigF_dev = np.asarray(LDR._sig_c(plx, WM.Scaled(d, fac)), float)[rows]
sv_dev = np.asarray(RC.sigv_of(d, fac=fac), float)[rows]

# ---------------------------------------------------------------- candidates
ids, cs, csv_sv, csv_err, crow = [], [], [], [], []
with io.open(CAND, encoding='utf-8') as f:
    lines = [ln for ln in f if not ln.startswith('#')]
for r in csv.DictReader(lines):
    crow.append(int(r['catalogue_row']))
    ids.append((int(r['source_id1']), int(r['source_id2'])))
    cs.append(float(r['sep_AU'])/1e3)
    csv_sv.append(float(r['sigv_dr4size_forecast_kms']))
    csv_err.append([float(r[k]) for k in ('pmra_error1', 'pmdec_error1',
                                          'pmra_error2', 'pmdec_error2')])
crow, cs = np.array(crow), np.array(cs)
csv_err = np.array(csv_err)
sigF_c = np.array(csv_sv)/math.sqrt(2.0)
BC = [(cs >= b[0]) & (cs < b[1]) for b in SBINS]

P('FORECAST ERROR OF THE CANDIDATES = THE sigma_O OF THE FORECAST TABLES')
P('  The forecast tables take sigma_O = _sig_c(pair parallax, EDR3 errors x '
  'G-bin ratios) (dr4_wb1_model.forecast_sig_O); the candidate list writes '
  'sigv_of(fac) (dr4_road_counts.sigv_of with the same factors). The two '
  'expressions are compared on the development pairs (whose data are free to '
  'use); on the candidates only error columns are compared.')
rel = np.abs(sv_dev/math.sqrt(2.0) - sigF_dev)/sigF_dev
check('sigO-expression', np.nanmax(rel) < 1e-12,
      f'on the {N_DEV} development pairs sigv_of(fac)/sqrt(2) equals '
      f'_sig_c(forecast errors): largest relative difference {np.nanmax(rel):.2e} '
      f'(mark 1e-12)')
cat_err = np.column_stack([np.asarray(d[k], float)[crow] for k in
                           ('pmra_error1', 'pmdec_error1', 'pmra_error2',
                            'pmdec_error2')])
derr = np.max(np.abs(cat_err - csv_err))
check('cand-errors', len(crow) == N_CAND and derr < 1e-5,
      f'{len(crow)} candidates (expected {N_CAND}); the four EDR3 proper-motion '
      f'error columns of the list equal the catalogue rows the forecast uses: '
      f'largest difference {derr:.2e} mas/yr (mark 1e-5, the list prints 5 '
      f'decimals)')
sid = np.column_stack([np.asarray(d['source_id1'], np.int64)[crow],
                       np.asarray(d['source_id2'], np.int64)[crow]])
check('cand-ids', np.array_equal(sid, np.array(ids, np.int64)),
      'candidate identifiers equal the catalogue rows named in the list')
P()

# ---------------------------------------------------------------- truth nodes
P('FORECAST TRUTH NODES (data/dr4_wb1_power.txt)')
ft = np.load(FTAB, allow_pickle=True)
FG_F = [float(v) for v in ft['FPM']]
check('fcast-grid', FG_F == [1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0]
      and ft['STD'].shape[-1] == len(WS_F),
      f'f_pm nodes stored in {FTAB}: {FG_F}; second-width axis length '
      f'{ft["STD"].shape[-1]} (grid {list(WS_F)})')
ptxt = io.open(POWER, encoding='utf-8').read().split('\n')
NODE_RE = re.compile(r"^  nodes 'as EDR3', amplitude (\d): .* WS index (\d); "
                     r"Q1 FPM index (\d) SQ index \d, Q2 FPM index (\d) SQ index "
                     r"\d, Q3 FPM index (\d) SQ index \d, Q4 FPM index (\d)")
SET_RE = re.compile(r"^  setting (as EDR3|pessimistic), amplitude (\d): FF \d, "
                    r"KW \d, WS (\d); Q1 FPM (\d) SQ \d, Q2 FPM (\d) SQ \d, Q3 "
                    r"FPM (\d) SQ \d, Q4 FPM (\d)")
named, used = {}, []
for s in ptxt:
    m = NODE_RE.match(s)
    if m:
        named[int(m.group(1))] = tuple(int(m.group(i)) for i in range(2, 7))
    m = SET_RE.match(s)
    if m:
        used.append((m.group(1), int(m.group(2)),
                     tuple(int(m.group(i)) for i in range(3, 8))))
TRUTH = {}
good = len(named) == 2 and len(used) >= 8
for st, a, v in used:
    if st == 'as EDR3':
        exp = named[a]
    else:
        exp = tuple(min(x + 1, (len(WS_F) if i == 0 else len(FG_F)) - 1)
                    for i, x in enumerate(named[a]))
    good = good and v == exp
    TRUTH.setdefault((st, a), v)
    good = good and TRUTH[(st, a)] == v
check('truth-nodes', good,
      f"{len(used)} setting lines against the two 'nodes as EDR3' lines "
      f"(pessimistic = one node higher in WS and every FPM, top kept)")
for (st, a), v in sorted(TRUTH.items()):
    P(f"  {st:11s} {'Newton' if a == 0 else 'law   '}: ws {WS_F[v[0]]}; "
      + ', '.join(f'Q{q + 1} f_pm {FG_F[v[1 + q]]}' for q in range(4)))
P()

# ---------------------------------------------------------------- errors
P('FORMAL ERRORS (medians): development pairs by DR4 quality quartile, '
  'candidates by separation bin (all strata)')
P('  stratum  bin           N   DR4 error  forecast formula  formula/DR4 '
  '(median per pair, 16-84%) | candidates N  forecast error  cand/dev-DR4')
ratio_ok = []
for q in range(4):
    for bi in range(len(SBINS) + 1):
        m = QM[q] & (BD[bi] if bi < len(SBINS) else True)
        mc = BC[bi] if bi < len(SBINS) else np.ones(len(cs), bool)
        rr = sigF_dev[m]/sigD[m]
        if q < 3:
            ratio_ok.append(med(rr))
        P(f'  Q{q + 1}  {blab(bi):>12} {int(m.sum()):6d}  {med(sigD[m]):.5f}  '
          f'{med(sigF_dev[m]):.5f}  {med(rr):.3f} ({np.percentile(rr, 16):.2f}-'
          f'{np.percentile(rr, 84):.2f}) | {int(mc.sum()):6d}  '
          f'{med(sigF_c[mc]):.5f}  {med(sigF_c[mc])/med(sigD[m]):.2f}')
check('formula-vs-DR4', all(0.95 <= x <= 1.05 for x in ratio_ok),
      f'forecast formula over the real DR4 error on the development pairs of '
      f'the clean quartiles, median per stratum and bin: {min(ratio_ok):.3f} to '
      f'{max(ratio_ok):.3f} (mark 0.95-1.05)')
P(f'  all development pairs: formula/DR4 {med(sigF_dev/sigD):.3f}; candidates\' '
  f'forecast error over the development DR4 error (medians) '
  f'{med(sigF_c)/med(sigD):.2f}')
P()

# ---------------------------------------------------------------- DR4 fits
cfg = json.load(io.open(CFG, encoding='utf-8'))
FCG = [float(v) for v in cfg['fcomp_grid']]
clean = list(cfg['clean'])


def post_fws(B, fi, strata, fsub):
    """joint clean fit, companion fraction pinned at fi, flat over the
    amplitude (dr4_t3_read.fpm_mean_strata) keeping the shared ws axis
    -> {q: (FPM, WS) posterior weights}"""
    T = B[:, :, :, fi][:, :, :, :, fsub]
    nc = len(fsub)*T.shape[6]
    Lq = {qi: R.lse_cells(T[:, :, qi], (3, 5), nc) for qi in strata}
    out = {}
    for qi in strata:
        oth = 0.0
        for qj in strata:
            if qj != qi:
                oth = oth + Lq[qj]
        M = logsumexp(T[:, :, qi], axis=5)            # (B,A,FF,FPM,KW,WS)
        J = (oth[:, :, :, None] if np.ndim(oth) else oth) + M
        lz = logsumexp(J, axis=(1, 2, 4))             # (B, FPM, WS)
        out[qi] = np.exp(lz - logsumexp(lz, axis=(1, 2), keepdims=True))[0]
    return out


RES = {}     # (set, fi) -> dict(mf {q}, pws, lnz)
ident = 0.0
FPM_D = None
for opt in cfg['options']:
    for law in cfg['laws']:
        for seed in cfg['seeds']:
            ALL, _, _, _, _, _, fpm = R.load_option(cfg, opt, law, seed)
            assert ALL.shape[-1] == len(WS_DR4), ALL.shape
            FPM_D = np.asarray(fpm, float)
            B = ALL[None]
            fsub = list(range(len(fpm)))
            for fi in range(len(FCG)):
                pw = post_fws(B, fi, clean, fsub)
                ref = R.fpm_mean_strata(B, fi, clean, fsub, fpm)
                mf = {}
                for q in clean:
                    mf[q] = float((pw[q].sum(axis=1)*FPM_D).sum())
                    ident = max(ident, abs(mf[q] - float(ref[q][0])))
                RES[((opt, law, seed), fi)] = dict(
                    mf=mf, pws=float(pw[clean[0]][:, 1].sum()),
                    lnz=float(logsumexp(R.lnz_strata(B, fi, clean, fsub)[0])))
SETS = sorted({k[0] for k in RES})
check('fpm-identity', ident < 1e-9 and len(SETS) == 12,
      f'posterior mean f_pm from the (f_pm, ws) posterior equals '
      f'dr4_t3_read.fpm_mean_strata on {len(SETS)} table sets x {len(FCG)} '
      f'fractions x 3 quartiles: largest difference {ident:.1e}')
P()
P(f'DR4 FITS OF THE DEVELOPMENT SET, noise grid ending at {FPM_D[-1]:g} '
  f'({CFG}); joint fit of the clean quartiles, companion fraction pinned at each '
  f'grid value; over the {len(SETS)} table sets: posterior mean f_pm per '
  f'quartile, mean [smallest, largest]; share of the posterior on ws = 0.045 '
  f'(shared by the quartiles); lnZ minus the set\'s best fraction, median '
  f'[smallest, largest]; sets preferring the fraction')
best = {s: max(range(len(FCG)), key=lambda fi: RES[(s, fi)]['lnz']) for s in SETS}
for fi, fc in enumerate(FCG):
    dl = [RES[(s, fi)]['lnz'] - RES[(s, best[s])]['lnz'] for s in SETS]
    pw = [RES[(s, fi)]['pws'] for s in SETS]
    txt = '  '.join(
        f"Q{q + 1} {np.mean([RES[(s, fi)]['mf'][q] for s in SETS]):.2f} "
        f"[{min(RES[(s, fi)]['mf'][q] for s in SETS):.2f}, "
        f"{max(RES[(s, fi)]['mf'][q] for s in SETS):.2f}]" for q in clean)
    P(f'  fraction {fc:4.2f}: {txt} | ws=0.045 share {np.mean(pw):.3f} '
      f'[{min(pw):.3f}, {max(pw):.3f}] | lnZ {med(dl):+.2f} [{min(dl):+.2f}, '
      f'{max(dl):+.2f}] | preferred in {sum(1 for s in SETS if best[s] == fi)} '
      f'of {len(SETS)}')
fb = [FCG[best[s]] for s in SETS]
srt = sorted(set(fb))
P(f'  preferred fraction: {", ".join(f"{v:g} in {fb.count(v)} of {len(SETS)}" for v in srt)}')
P()

# ---------------------------------------------------------------- AS DR4
P('THE NOISE SETTING "AS DR4" (rule fixed before the run): '
  'per clean quartile, x = [DR4 posterior mean f_pm at companion fraction 0.20, '
  'joint clean fit, mean over the table sets] x [median DR4 error of the '
  'development pairs of the quartile] / [median forecast error of all '
  'candidates]; node = the grid node nearest to x in logarithm; ws = 0.045; '
  'the same nodes for Newton and the law')
if not any(abs(v - FC_CENTRAL) < 1e-9 for v in FCG):
    lo = max([v for v in FCG if v < FC_CENTRAL], default=None)
    hi = min([v for v in FCG if v > FC_CENTRAL], default=None)
    P(f'  the DR4 fits hold no node at {FC_CENTRAL}; nearest fractions {lo} and '
      f'{hi}; no interpolation, no setting')
else:
    fi20 = next(i for i, v in enumerate(FCG) if abs(v - FC_CENTRAL) < 1e-9)
    sF = med(sigF_c)
    GRIDS = (('forecast grid', FG_F), ('grid with 8.4', FG_F + [8.4]))
    for q in clean:
        mf = float(np.mean([RES[(s, fi20)]['mf'][q] for s in SETS]))
        sD = med(sigD[QM[q]])
        x = mf*sD/sF
        s = (f'  Q{q + 1}: f_pm {mf:.4f} x DR4 error {sD:.6f} / forecast error '
             f'{sF:.6f} = {x:.4f}')
        for nm, g in GRIDS:
            k = int(np.argmin(np.abs(np.log(np.array(g)) - math.log(x))))
            flag = (' TOP NODE' if k == len(g) - 1 else
                    ' BOTTOM NODE' if k == 0 else '')
            s += f' | {nm}: {g[k]}{flag}'
        P(s)
    P(f'  ws = {WS_ASDR4} (DR4 posterior share on 0.045 at fraction 0.20: '
      f'{np.mean([RES[(s, fi20)]["pws"] for s in SETS]):.3f})')
    ASDR4 = {}
    for q in clean:
        mf = float(np.mean([RES[(s, fi20)]['mf'][q] for s in SETS]))
        x = mf*med(sigD[QM[q]])/sF
        ASDR4[q] = FG_F[int(np.argmin(np.abs(np.log(np.array(FG_F))
                                             - math.log(x))))]
    P()
    P('TOTAL NOISE PER AXIS, sqrt((f_pm x error)^2 + ws^2), km/s (median errors: '
      'the development pairs\' DR4 error of the quartile for the DR4 columns, '
      'the candidates\' forecast error for the forecast columns)')
    fi10 = next(i for i, v in enumerate(FCG) if abs(v - 0.10) < 1e-9)

    def tot(f, e, ws):
        return math.sqrt((f*e)**2 + ws**2)
    hdr = ('DR4@0.10 ws.045', 'DR4@0.20 ws.045', 'DR4@0.20 ws0',
           'asEDR3 N', 'asEDR3 law', 'pess N', 'pess law', 'AS DR4')
    P('  quartile | ' + ' | '.join(hdr) + ' || DR4@0.10 over: '
      + ', '.join(hdr[3:]))
    for q in clean:
        sD = med(sigD[QM[q]])
        f10 = float(np.mean([RES[(s, fi10)]['mf'][q] for s in SETS]))
        f20 = float(np.mean([RES[(s, fi20)]['mf'][q] for s in SETS]))
        cols = [tot(f10, sD, 0.045), tot(f20, sD, 0.045), tot(f20, sD, 0.0)]
        for key in (('as EDR3', 0), ('as EDR3', 1), ('pessimistic', 0),
                    ('pessimistic', 1)):
            v = TRUTH[key]
            cols.append(tot(FG_F[v[1 + q]], sF, WS_F[v[0]]))
        cols.append(tot(ASDR4[q], sF, WS_ASDR4))
        P(f'  Q{q + 1} | ' + ' | '.join(f'{c:.5f}' for c in cols) + ' || '
          + ', '.join(f'{cols[0]/c:.2f}' for c in cols[3:]))
    P('  The DR4 totals take ws = 0.045 although that node is the top of a '
      'two-node grid (0, 0.045) in the DR4 fits.')
P()
nf = sum(1 for _, ok in CHK if not ok)
P(f'checks: {len(CHK) - nf} PASS, {nf} FAIL ({", ".join(n for n, ok in CHK if not ok) or "none"})')
with io.open(OUTF, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(L_) + '\n')
print('written', OUTF)
