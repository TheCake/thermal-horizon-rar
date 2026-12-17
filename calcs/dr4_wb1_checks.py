"""WB1 identity and data-side checks (design note
private/t3_prep/wb1_build_design_1217.md). Writes nothing but its own text
output data/dr4_wb1_checks_<mode>.txt (refuses to overwrite).

Modes (repository root):
  py -X utf8 calcs/dr4_wb1_checks.py source
      S1 every WB1 switch at its default: the transformed sources equal
         those of calcs/stage4qk_run.py build() (both scripts, read-time fix
         on and off); S2 every switch: compiles, and undoing its own
         replacements gives the 4QK source back; refusals. No GPU.
  py -X utf8 calcs/dr4_wb1_checks.py dry
      the transformed 9I, candidate mode, depth dev, run on the CPU up to
      the first model function (the integrator is NOT loaded: its exec is
      replaced by run = None; no GPU), once with stand-in a and once with b;
      D1-D9 on what the script built: the candidate mask, the blind, the
      forecast sigma_O against the list, the strata, the pools, the depth
      stand-in, and that the two stand-ins differ ONLY in the data side.
  py -X utf8 calcs/dr4_wb1_checks.py identity TAG
      after one GPU run of 9I under WB1_NODES=0,1 on the EDR3 clean strata,
      population 31, BE, weight 0.15 (calcs/dr4_wb1.sh identity): its
      tables at nodes 0 and 1 against the stage 4QK run c20j0bkp15 (node 0
      from 9I, node 1.0 from 9J index 3), bit for bit.
  py -X utf8 calcs/dr4_wb1_checks.py standin TAG_A TAG_B
      after two GPU runs in candidate mode with stand-ins a and b: the per-bin
      model log-probabilities equal bit for bit (the tables do not depend on
      the data side), the data histograms differ.
"""
import io
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)

L_ = []
RES = []


def P(s=''):
    print(s, flush=True)
    L_.append(s)


def chk(name, ok, detail=''):
    RES.append((name, bool(ok)))
    P(f"{name} {'PASS' if ok else 'FAIL'}: {detail}")


def write(mode):
    out = f'data/dr4_wb1_checks_{mode}.txt'
    if os.path.exists(out):
        out = out[:-4] + time.strftime('_%Y%m%dT%H%M%SZ', time.gmtime()) \
            + '.txt'
    nf = sum(1 for _, c in RES if not c)
    P(f"\n{len(RES)} checks, {len(RES) - nf} PASS, {nf} FAIL")
    io.open(out, 'w', encoding='utf-8', newline='\n').write(
        '\n'.join(L_) + '\n')
    print(f"written {out}")


def mode_source():
    import contextlib
    import dr4_wb1_run as R
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            R.check()
        ok = True
    except AssertionError as ex:
        ok = False
        buf.write(f'AssertionError {ex}')
    for ln in buf.getvalue().splitlines():
        P('  ' + ln)
    chk('S1+S2', ok, 'dr4_wb1_run.check(): defaults equal stage 4QK; every '
        'switch compiles and undoes to the 4QK source; refusals hold')


DRY_ENV = dict(T3MODE='two', T3_TOBS='5.28', T3_DT='1.43', T3_RHO='nested',
               T3_FPMSEL='3.0', T3_SIGO='table', T3_ETAWR='1.05,0.15',
               T3_TAG='wb1dry', T3_CELLS='31:BE', T3_PHASE='1',
               WB1_NODES='0,1', WB1_SAMPLE='cand', WB1_DEPTH='dev')
INTEGRATOR = ("exec(src.split('# ---------- validation')[0], ns)\n"
              "run = ns['run']\n")
STOP_AT = "def lse_cells(T, axes, ncells):\n"


def dry_globals(standin):
    """the transformed 9I executed on the CPU up to STOP_AT; -> globals"""
    import importlib
    for k in list(os.environ):
        if k.startswith('WB1_') or k.startswith('T3') or k.startswith('S4QG'):
            del os.environ[k]
    os.environ.update(DRY_ENV)
    os.environ['WB1_STANDIN'] = standin
    for m in ('dr4_wb1_model', 'dr4_wb1_run', 'stage4qg_depth'):
        sys.modules.pop(m, None)
    import dr4_wb1_run as R
    importlib.reload(R)
    src, fpmx = R.build(R.S9I, False)
    assert src.count(INTEGRATOR) == 1 and src.count(STOP_AT) == 1
    src = src.replace(INTEGRATOR, "run = None  # WB1 dry: no integrator\n")
    src = src.replace(STOP_AT, "raise SystemExit('WB1 dry stop')\n"
                      + STOP_AT)
    os.environ['T3_FPMX'] = fpmx
    g = {'__name__': '__wb1dry__', '__file__': R.S9I}
    t0 = time.time()
    try:
        exec(compile(src, R.S9I, 'exec'), g)
    except SystemExit as ex:
        assert str(ex) == 'WB1 dry stop', ex
    P(f"  dry run of 9I (stand-in {standin}): {time.time() - t0:.0f} s")
    return g


def mode_dry():
    import csv
    ga = dry_globals('a')
    M = sys.modules['dr4_wb1_model']
    st_a = dict(M.STATE)
    dqa = sys.modules['stage4qg_depth']
    n_pools = len(dqa.POOLS)
    qd = np.array(dqa.STATE.get('q'))
    gb = dry_globals('b')
    ok = ga['ok']
    chk('D1', int(ok.sum()) == 27007 and not np.any(ok & st_a['ok_paper1'])
        and int(st_a['ok_paper1'].sum()) == 14071,
        f"candidates {int(ok.sum())} (27,007 listed), disjoint from Paper "
        f"1's {int(st_a['ok_paper1'].sum())} pairs")
    nb = [int(np.sum((ga['s_d'] >= b[0]) & (ga['s_d'] < b[1])))
          for b in ga['SBINS']]
    P(f"  candidates per separation bin {nb}")
    d = ga['d']
    blind_ok = all(np.all(d[c] == 0.0) for c in M.PM_COLS
                   if c in d.columns.names) and \
        all(np.all(np.isnan(d[c])) for c in M.RV_COLS
            if c in d.columns.names)
    chk('D2', blind_ok and type(d).__name__ == 'Blind',
        'the script\'s catalogue is the blind view: proper motions 0, '
        'radial velocities NaN, every row')
    v, gm = M.STANDIN_VAL['a']
    chk('D3', np.all(ga['vt_d'] == v) and np.all(ga['gam_d'] == gm)
        and np.all(gb['vt_d'] == M.STANDIN_VAL['b'][0]),
        'the data side is the stand-in (a: 1.0, 45 deg; b: 0.5, 15 deg)')
    # forecast sigma_O against the list's sigv_dr4size_forecast_kms
    with io.open(M.CAND_CSV, encoding='utf-8') as f:
        rows = list(csv.DictReader([ln for ln in f
                                    if not ln.startswith('#')]))
    crow = np.array([int(r['catalogue_row']) for r in rows])
    sv = np.array([float(r['sigv_dr4size_forecast_kms']) for r in rows])
    se = np.array([float(r['sigv_edr3_kms']) for r in rows])
    order = np.argsort(crow)
    sig_O = st_a['sig_O']
    rel = np.abs(np.sqrt(2.0)*sig_O - sv[order])/sv[order]
    rel_s = np.abs(np.sqrt(2.0)*ga['sig_ok'] - se[order])/se[order]
    chk('D4', rel.max() < 1e-4 and rel_s.max() < 1e-4,
        f"sqrt(2) sigma_O vs the list's forecast statistic: largest relative "
        f"difference {rel.max():.2e}; sqrt(2) sigma_S vs its EDR3 statistic "
        f"{rel_s.max():.2e} (bar 1e-4, the list's printed digits)")
    P(f"  sigma_O / sigma_S: median {np.median(sig_O/ga['sig_ok']):.3f}; "
      f"sigma_O median {np.median(sig_O):.4f} km/s")
    ru = ga['ruwe']
    qn = [int(m.sum()) for m in ga['QMASKS']]
    chk('D5', np.all(np.isfinite(ru)) and sum(qn) == 27007,
        f"strata from EDR3 ruwe (pair maximum), all finite; quartile sizes "
        f"{qn}; edges {np.round(ga['qs_'], 4).tolist()}")
    S, SO = ga['STRATA'], ga['STRATA_O']
    pools_ok = all(len(S[q][1][b]) == len(SO[q][b]) for q in range(4)
                   for b in range(4)) and \
        all(np.array_equal(SO[q][b], sig_O[(ga['s_d'] >= ga['SBINS'][b][0])
                                          & (ga['s_d'] < ga['SBINS'][b][1])
                                          & ga['QMASKS'][q]])
            for q in range(4) for b in range(4))
    chk('D6', pools_ok and ga['T3']['rho'] == 'nested'
        and not ga['T3']['ident'],
        f"sigma_O pools per stratum and bin are the forecast errors of the "
        f"same pairs, same order; rho nested (rho_one "
        f"{ga['T3']['rho_one']}); off the identity point")
    chk('D7', n_pools == 5 and qd is not None and np.all(np.isfinite(qd))
        and qd.size == 27007,
        f"depth dev: {n_pools} pool sets registered (4 strata + all), "
        f"q finite for every candidate; q median {np.median(qd):.3e}")
    same = []
    for nm in ('ok', 's_d', 'Mtot_d', 'sig_ok', 'ruwe'):
        same.append(np.array_equal(ga[nm], gb[nm]))
    for q in range(4):
        for b in range(4):
            same.append(np.array_equal(ga['STRATA'][q][1][b],
                                       gb['STRATA'][q][1][b]))
            same.append(np.array_equal(ga['STRATA_O'][q][b],
                                       gb['STRATA_O'][q][b]))
            same.append(np.array_equal(ga['STRATA'][q][2][b],
                                       gb['STRATA'][q][2][b]))
            same.append(np.array_equal(ga['STRATA'][q][3][b],
                                       gb['STRATA'][q][3][b]))
    qb = np.array(sys.modules['stage4qg_depth'].STATE.get('q'))
    differ = not all(np.array_equal(ga['STRATA'][q][0][b],
                                    gb['STRATA'][q][0][b])
                     for q in range(4) for b in range(4))
    chk('D8', all(same) and differ and np.array_equal(qd, qb),
        'stand-ins a and b: mask, separations, masses, sigma_S, ruwe, every '
        'pool (S, O), both acceptance templates and the depth stand-in '
        'equal; the data histograms differ')
    src = sys.modules['dr4_wb1_run'].build(
        sys.modules['dr4_wb1_run'].S9I, False)[0]
    chk('D9', np.array_equal(ga['LNY_U'], gb['LNY_U'])
        and ga['A_FINE'].tolist() == [0.0, 1.0]
        and src.count("AI_TRUE = 0" + chr(10)) == 1,
        f"node list {ga['A_FINE'].tolist()}, synthetic truth index 0 in "
        f"the transformed source")


def _lpp(stage, tag, seed=31, law='BE'):
    return np.load(f'data/stage{stage}_lpp_t3{tag}_{seed}_{law}.npy',
                   mmap_mode='r')


def mode_identity(tag):
    """the nodes the run holds (0 and/or 1.0) against c20j0bkp15: node 0
    from its 9I tables, node 1.0 from its 9J tables (index 3)"""
    ref = 'c20j0bkp15'
    zi = np.load(f'data/stage9i_tables_t3{ref}_31_BE.npz')
    zj = np.load(f'data/stage9j_tables_t3{ref}_31_BE.npz')
    zw = np.load(f'data/stage9i_tables_t3{tag}_31_BE.npz')
    nodes = zw['A_FINE'].tolist()
    chk('I1', nodes in ([0.0], [1.0], [0.0, 1.0]) and float(zj['A_EXT'][3]) == 1.0,
        f"nodes of {tag}: {nodes}; 9J reference node 1.0 at index 3")
    li, lj, lw = _lpp('9i', ref), _lpp('9j', ref), _lpp('9i', tag)
    for k, al in enumerate(nodes):
        R, Rs, ix = ((li, zi['STD'], 0) if al == 0.0
                     else (lj, zj['STDX'], 3))
        e = np.array_equal(lw[k], R[ix], equal_nan=True)
        chk(f'I2[{al}]', e, f'per-bin model log-probabilities at node {al} '
            f'equal those of {ref} bit for bit (shape {lw[k].shape})')
        chk(f'I3[{al}]', np.array_equal(zw['STD'][k], Rs[ix]),
            f'summed table STD at node {al} equal')
    chk('I5', np.array_equal(zw['D2'], zi['D2'])
        and np.array_equal(zw['FPM'], zi['FPM'])
        and float(zw['wr']) == float(zi['wr']) == 0.15,
        'data histograms, noise grid and weight equal')


def mode_standin(ta, tb):
    la, lb = _lpp('9i', ta), _lpp('9i', tb)
    chk('T1', np.array_equal(la, lb, equal_nan=True),
        f'per-bin model log-probabilities of {ta} and {tb} equal bit for '
        f'bit: the model tables do not depend on the data side')
    za = np.load(f'data/stage9i_tables_t3{ta}_31_BE.npz')
    zb = np.load(f'data/stage9i_tables_t3{tb}_31_BE.npz')
    chk('T2', not np.array_equal(za['D2'], zb['D2'])
        and not np.array_equal(za['STD'], zb['STD']),
        'the data histograms and the summed tables differ (the stand-in '
        'acted)')


def main():
    a = sys.argv[1:]
    P(f"dr4_wb1_checks {' '.join(a)}, "
      f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}; no DR4 file, "
      f"no velocity of a candidate pair")
    if a == ['source']:
        mode_source()
    elif a == ['dry']:
        mode_dry()
    elif len(a) == 2 and a[0] == 'identity':
        mode_identity(a[1])
    elif len(a) == 3 and a[0] == 'standin':
        mode_standin(a[1], a[2])
    else:
        raise SystemExit(__doc__)
    write(a[0])
    if any(not c for _, c in RES):
        sys.exit(1)


if __name__ == '__main__':
    main()
