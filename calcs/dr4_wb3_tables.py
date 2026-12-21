"""Test WB3: the model tables at H0 = 73.0 on the full grid of seven
companion-scale nodes by six second-width nodes, for the six populations of
WB1's set q at eccentricity weight 0.20, built directly under the NEW tag
wb3q730w20rnp<P>.

Modelled on calcs/dr4_wb2_look_tables.py and calcs/dr4_wb2_look_tables_ws.py
(neither is changed): a thin layer over the frozen wrappers, which are
imported and not changed.
  - the source of calcs/stage9i_finealpha.py is WB1's RR.build() for the
    stored twin table wb1q730w20rnp<P> (H0 = 73.0), then TWO pieces of text
    are replaced, each asserted to occur exactly once:
      "KW_GRID = np.array([0.25, 0.35, 0.5, 0.7, 1.0, 1.4])"
          -> "KW_GRID = np.array([0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0])"
      "WS2_GRID = np.array([0.0, 0.045, 0.10, 0.20])"
          -> "WS2_GRID = np.array([0.0, 0.045, 0.1, 0.2, 0.3, 0.45])"
    The unified diff of the twin's source and this one is printed and must be
    exactly those two lines (else FAIL, nothing is run);
  - the configuration is RR.real_env() of the twin plus WB1R_ERR=real,
    WB1R_QUAL=dr4, WB1R_KEEP=pull and WB1R_ADIR = WB1's pull A directory, set
    by this program itself; every module of calcs/ is imported again after
    that, so the model reads depth 'dev' (checked) and the boost table of
    H0 = 73.0 (checked: WB1_TABLE = data/efe_boost_be_h730.npy);
  - the build refuses if any output of the tag exists, or if an output path
    equals one of a stored table (the twin, every registered class, the
    tables of the look and the merged tables of WB3 at H0 = 67.4).

--check <P> (after the build): the new table against the stored twin
wb1q730w20rnp<P> on the sub-grid it shares with it (scale 0.5, 0.7, 1.0, 1.4
= new index 0..3 = stored index 2..5 on axis 5; widths 0, 0.045, 0.1, 0.2 =
index 0..3 on axis 7 in both): largest absolute difference of the per-bin
log-probabilities at most 1e-9 with NaN cells alike, the same for the
summed tables STD and SYN, the other stored arrays equal, the shapes, the
probabilities of every bin summing to 1, the grids and the boost table as
the build's console and output print them, and the SHA-256 of the two
files. For P = 31 it also shows that the check can fail: the same sub-grid
against the stored H0 = 67.4 twin wb1q674w20rnp31 must NOT pass, and the
sub-grid taken one scale node off (new index 1..4) must NOT pass either.

Usage (repository root):
  py -X utf8 calcs/dr4_wb3_tables.py --plan <P>    every check, the
      configuration line, the diff and the source's SHA-256; runs nothing
  py -X utf8 calcs/dr4_wb3_tables.py --build <P>   the build of one table
  py -X utf8 calcs/dr4_wb3_tables.py --check <P>   the checks of a built table
P in 31 101 202 303 404 505.
"""
import difflib
import hashlib
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

POPS = ('31', '101', '202', '303', '404', '505')
H0 = '730'
KW_NEW = '0.5,0.7,1.0,1.4,2.0,2.8,4.0'
WS_OLD = "WS2_GRID = np.array([0.0, 0.045, 0.10, 0.20])\n"
WS_NEW = "WS2_GRID = np.array([0.0, 0.045, 0.1, 0.2, 0.3, 0.45])\n"
WS_NEW_S = '0.0,0.045,0.1,0.2,0.3,0.45'
PREFIX = 'wb3q730w20rnp'
TABLE_H = 'data/efe_boost_be_h730.npy'
ADIR = 'data/dr4_wb1_pull_A_20261219T112642Z'      # = dr4_wb2_tables_queue.ADIR (asserted)
ENV_PREFIXES = ('T3', 'WB1_', 'WB1R_', 'S4QG', 'SEL_LEGACY', 'ADAPT')
MARK = 1e-9
# the shared sub-grid: (new index, stored index) on the scale axis (5) and
# the width axis (7) of the arrays (A, Q, f, y, p, KW, SQ, WS[, bins])
KW_SUB = (slice(0, 4), slice(2, 6))
WS_SUB = (slice(0, 4), slice(0, 4))
KW_STORED = (0.25, 0.35, 0.5, 0.7, 1.0, 1.4)
WS_STORED = (0.0, 0.045, 0.10, 0.20)


def tags(p):
    assert p in POPS, f'population {p!r} not in {POPS}'
    return PREFIX + p, f'wb1q{H0}w20rnp' + p


def console_of(tag):
    return f'data/dr4_wb3_tables_console_{tag}.txt'


def set_env(p):
    """clear the caller's run variables and set the twin's configuration
    (as calcs/dr4_wb2_look_tables.py set_env, with this program's tags)"""
    tag, twin = tags(p)
    for k in [k for k in os.environ if k.startswith(ENV_PREFIXES)]:
        del os.environ[k]
    os.environ.update(WB1_SAMPLE='cand', WB1_LIST='v4', WB1R_ERR='real',
                      WB1R_QUAL='dr4', WB1R_KEEP='pull', WB1R_ADIR=ADIR)
    import dr4_wb1_real_run as RR
    import dr4_wb1_real as W
    e = RR.real_env(twin, W.GRID_Q)
    os.environ.update(e)
    os.environ['T3_TAG'] = tag
    # forget every module of calcs/ imported above, so that each is imported
    # again under the configuration just set (dr4_wb1_model reads WB1_DEPTH)
    here = os.path.normcase(HERE)
    for nm in [nm for nm, m in list(sys.modules.items())
               if os.path.normcase(os.path.dirname(os.path.abspath(
                   getattr(m, '__file__', None) or os.devnull))) == here]:
        del sys.modules[nm]
    return tag, twin, e


def ws_in(src):
    m = re.findall(r'^WS2_GRID = np\.array\(\[([^\]]*)\]\)$', src, re.M)
    assert len(m) == 1, f'WS2_GRID lines: {len(m)}'
    return ','.join(x.strip() for x in m[0].split(','))


def plan_or_build(p, plan):
    tag, twin, e_set = set_env(p)
    import dr4_wb1_real_run as RR
    import dr4_wb1_real as W
    import dr4_wb2_tables_queue as Q2
    import dr4_wb1_real_queue as Q
    from stage4qg_run import outputs_of
    R = RR.R
    path = R.S9I
    fails = []

    def chk(ok, what):
        print(f'check: {what} -> {"PASS" if ok else "FAIL"}', flush=True)
        if not ok:
            fails.append(what)

    import dr4_wb1_model as MD
    chk(MD.DEPTH == e_set['WB1_DEPTH'] == 'dev' and MD.CAND,
        f'the model module was imported under the configuration (depth {MD.DEPTH!r})')
    chk(ADIR == Q2.ADIR, f'pull A directory {ADIR} = the WB2 tables queue\'s')
    chk(not W.IDENTITY and not W.REHEARSE, 'real mode (not identity, not rehearsal)')
    chk(W.GATE == W.REAL_GATE, f'gate file {W.GATE}')
    ok, why = W.gate_status(W.ADIR)
    chk(ok, f'gate of pull A reads PASS ({why or "ok"})')
    e = R.env()
    chk(e['WB1_TABLE'] == TABLE_H == e_set['WB1_TABLE'] and os.path.exists(e['WB1_TABLE']),
        f'boost table {e["WB1_TABLE"]} is the one of H0 = 73.0 and exists')
    chk(e_set['T3_ETAWR'] == '1.05,0.20' and e_set['T3_CELLS'] == f'{p}:BE'
        and e_set['T3_RHO'] == 'nested',
        f'eccentricity weight 0.20, cells {e_set["T3_CELLS"]}, rho {e_set["T3_RHO"]}')
    chk(not tag.startswith(Q.KW6_CLASSES + Q2.KW6_CLASSES),
        f'tag {tag} is outside the classes of the registered queues '
        f'{Q.KW6_CLASSES + Q2.KW6_CLASSES}')
    exist = [f for f in outputs_of(path, tag) if os.path.exists(f)]
    chk(not exist, f'no output of tag {tag} exists ({exist[:1]})')
    mine = {os.path.normcase(os.path.abspath(f)) for f in Q.files_of(tag, p)}
    mine |= {os.path.normcase(os.path.abspath(f)) for f in outputs_of(path, tag)}
    stored = set()
    for t_ in [twin] + [f'{x}q{h}w{w}rnp{pp}' for x in ('wb1', 'wb2', 'wb2x', 'wb2y')
                        for h in ('674', '730')
                        for w in ('10', '15', '20', '25', '30') for pp in POPS] \
            + [f'wb3q674w20rnp{pp}' for pp in POPS]:
        stored |= {os.path.normcase(os.path.abspath(f)) for f in Q.files_of(t_, p)}
        stored |= {os.path.normcase(os.path.abspath(f)) for f in outputs_of(path, t_)}
    chk(not (mine & stored), 'output paths differ from every stored table\'s')
    # the sources
    src_twin, fpmx_t = RR.build(path, False, e=e, tag=twin)
    kw_old = f"KW_GRID = np.array([{Q.KW6.replace(',', ', ')}])\n"
    kw_new = f"KW_GRID = np.array([{KW_NEW.replace(',', ', ')}])\n"
    chk(kw_old == RR.R3_NEW and src_twin.count(kw_old) == 1,
        'the twin\'s source holds its six-node KW_GRID line once')
    chk(src_twin.count(WS_OLD) == 1,
        'the twin\'s source holds its four-node WS2_GRID line once')
    src = src_twin.replace(kw_old, kw_new).replace(WS_OLD, WS_NEW)
    compile(src, path, 'exec')
    chk(RR.kw_in(src) == KW_NEW and RR.kw_in(src_twin) == Q.KW6,
        f'scale grids: twin {RR.kw_in(src_twin)}, new {RR.kw_in(src)}')
    chk(ws_in(src) == WS_NEW_S and ws_in(src_twin) == '0.0,0.045,0.10,0.20',
        f'width grids: twin {ws_in(src_twin)}, new {ws_in(src)}')
    diff = list(difflib.unified_diff(src_twin.splitlines(True), src.splitlines(True),
                                     'twin ' + twin, 'new ' + tag, n=0))
    print('diff (twin -> new):', flush=True)
    sys.stdout.write(''.join(diff))
    body = [x for x in diff if not x.startswith(('---', '+++', '@@'))]
    chk(body == ['-' + kw_old, '+' + kw_new, '-' + WS_OLD, '+' + WS_NEW],
        'the diff is the two node lists only')
    os.environ['T3_FPMX'] = fpmx_t
    have = {k: v for k, v in os.environ.items()
            if k.startswith(('T3', 'WB1_', 'S4QG', 'SEL_LEGACY', 'ADAPT')) and k != 'T3_TAG'}
    want = dict(e_set, T3_FPMX=fpmx_t)
    chk(have == want, 'configuration = the twin\'s (RR.real_env) + T3_FPMX')
    sha = hashlib.sha256(src.encode('utf-8')).hexdigest()
    sha_t = hashlib.sha256(src_twin.encode('utf-8')).hexdigest()
    print(f"dr4_wb3_tables: {path}, tag {tag}, twin {twin}, WB1R_ERR={W.ERR}, "
          f"WB1R_QUAL={W.QUAL}, WB1R_KEEP={W.KEEP}, WB1R_ADIR={W.ADIR!r}, "
          f"T3_FPMX={fpmx_t!r}, KW_GRID={RR.kw_in(src)!r}, WS2_GRID={ws_in(src)!r}, "
          + ', '.join(f'{k}={e[k]!r}' for k in R.WB1_KEYS)
          + f", T3_ETAWR={os.environ['T3_ETAWR']}, T3_CELLS={os.environ['T3_CELLS']}, "
          f"T3_SEEDX={os.environ.get('T3_SEEDX', '(unset)')}", flush=True)
    print(f'source SHA-256: new {sha}; twin {sha_t}', flush=True)
    if fails:
        raise SystemExit(f'dr4_wb3_tables: {len(fails)} check(s) FAILED: '
                         + '; '.join(fails) + '. Nothing is run.')
    if plan:
        print(f'PLAN {tag}: all checks PASS; nothing run', flush=True)
        return
    sys.argv = [path]
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    exec(compile(src, path, 'exec'), {'__name__': '__main__', '__file__': path})


# ------------------------------------------------------------ --check
def sha256(f):
    h = hashlib.sha256()
    with open(f, 'rb') as fi:
        for b in iter(lambda: fi.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()


def files(tag, p):
    return (f'data/stage9i_finealpha_t3{tag}.txt', f'data/stage9i_tables_t3{tag}_{p}_BE.npz',
            f'data/stage9i_lpp_t3{tag}_{p}_BE.npy')


def compare(N, S, kw_n, ws_n, kw_s, ws_s, lpp):
    """largest |N - S| on the sub-grid (finite cells), NaN cells alike, cells compared;
    the arrays are (A, Q, f, y, p, KW, SQ, WS[, bins]); read one (A, Q) slice at a time"""
    import numpy as np
    dmax, nan_same, ncell, nfin = 0.0, True, 0, 0
    for i in range(S.shape[0]):
        for q in range(S.shape[1]):
            a_ = np.asarray(N[i, q, :, :, :, kw_n, :, ws_n], dtype=float)
            b_ = np.asarray(S[i, q, :, :, :, kw_s, :, ws_s], dtype=float)
            assert a_.shape == b_.shape, (a_.shape, b_.shape)
            na, nb = np.isnan(a_), np.isnan(b_)
            nan_same &= bool(np.array_equal(na, nb))
            fin = ~na & ~nb
            ncell += int(a_.size)
            nfin += int(fin.sum())
            if fin.any():
                dmax = max(dmax, float(np.max(np.abs(a_[fin] - b_[fin]))))
            del a_, b_
    return dmax, nan_same, ncell, nfin


def check(p):
    import numpy as np
    tag, twin = tags(p)
    fails = []

    def chk(ok, what):
        print(f'check: {what} -> {"PASS" if ok else "FAIL"}', flush=True)
        if not ok:
            fails.append(what)

    txt_n, npz_n, npy_n = files(tag, p)
    txt_s, npz_s, npy_s = files(twin, p)
    for f_ in (txt_n, npz_n, npy_n, txt_s, npz_s, npy_s):
        assert os.path.exists(f_), f'missing {f_}'
    # what the build printed: the wrapper's configuration line, the builder's
    # boost table, its gate line and the shape of the table it wrote
    con = open(console_of(tag), encoding='utf-8', errors='replace').read()
    out = open(txt_n, encoding='utf-8', errors='replace').read()
    cfg = [x for x in con.splitlines() if x.startswith('dr4_wb3_tables: ')]
    chk(len(cfg) == 1 and f"KW_GRID='{KW_NEW}'" in cfg[0] and f"WS2_GRID='{WS_NEW_S}'" in cfg[0]
        and f"WB1_TABLE='{TABLE_H}'" in cfg[0] and f'tag {tag}, twin {twin},' in cfg[0]
        and 'T3_ETAWR=1.05,0.20,' in cfg[0],
        f'console configuration line: scale {KW_NEW}, widths {WS_NEW_S}, {TABLE_H}, weight 0.20, twin {twin}')
    chk(con.count('check: ') > 0 and 'FAIL' not in ''.join(x for x in con.splitlines() if x.startswith('check: ')),
        'every check of the build\'s console reads PASS')
    chk(f'BE table {TABLE_H};' in out and 'efe_boost_be_h674' not in out,
        f'the builder\'s output names the boost table {TABLE_H} (and not the one of 67.4)')
    chk('ALL PASS' in out and 'G9I-2 synthetic census (counts == ND, 3 strata) -> PASS' in out,
        'the builder\'s gate line reads ALL PASS and G9I-2 PASS')
    with np.load(npz_n, allow_pickle=True) as zn, np.load(npz_s, allow_pickle=True) as zs:
        same = {k: bool(np.array_equal(np.asarray(zn[k]), np.asarray(zs[k])))
                for k in ('A_FINE', 'LNPI', 'FPM', 'SQ', 'D2', 'synD2', 'eta', 'wr')}
        chk(all(same.values()) and set(zn.files) == set(zs.files),
            f'stored arrays equal to the twin\'s: {same}; keys {sorted(zn.files)}')
        stdn, stds = np.asarray(zn['STD']), np.asarray(zs['STD'])
        synn, syns = np.asarray(zn['SYN']), np.asarray(zs['SYN'])
    shp_ok = (stdn.shape[:5] == stds.shape[:5] and stdn.shape[6] == stds.shape[6]
              and stdn.shape[5] == 7 and stdn.shape[7] == 6 and stds.shape[5] == 6 and stds.shape[7] == 4)
    for nm, a_, b_ in (('STD', stdn, stds), ('SYN', synn, syns)):
        d, ns, nc, nf = compare(a_, b_, KW_SUB[0], WS_SUB[0], KW_SUB[1], WS_SUB[1], False)
        chk(d <= MARK and ns, f'{nm} sub-grid: largest |difference| {d:.3e} over {nf} of {nc} cells '
            f'(mark {MARK:g}); NaN cells alike {ns}')
    N = np.load(npy_n, mmap_mode='r')
    S = np.load(npy_s, mmap_mode='r')
    shp_ok &= (N.shape[:5] == S.shape[:5] and N.shape[6] == S.shape[6] and N.shape[8:] == S.shape[8:]
               and N.shape[5] == 7 and N.shape[7] == 6 and S.shape[5] == 6 and S.shape[7] == 4
               and N.dtype == np.float64 and os.path.getsize(npy_n) == N.offset + N.nbytes)
    chk(shp_ok and f'shape {tuple(N.shape)}' in out,
        f'shapes: new lpp {tuple(N.shape)}, twin lpp {tuple(S.shape)}, new STD {stdn.shape} '
        f'(scale axis 5: 7 nodes, width axis 7: 6 nodes; the shape printed by the builder)')
    print(f'sub-grid: scale {list(KW_STORED[KW_SUB[1]])} (new index 0..3 = twin index 2..5), '
          f'widths {list(WS_STORED[WS_SUB[1]])} (index 0..3 in both)', flush=True)
    d, ns, nc, nf = compare(N, S, KW_SUB[0], WS_SUB[0], KW_SUB[1], WS_SUB[1], True)
    chk(d <= MARK and ns, f'lpp sub-grid against {twin}: largest |difference| {d:.3e} over {nf} finite of '
        f'{nc} cells (mark {MARK:g}); NaN cells alike {ns}')
    # every bin's probabilities sum to 1 (NaN bins are whole)
    pmax, partial = 0.0, False
    for i in range(N.shape[0]):
        for q in range(N.shape[1]):
            m = np.asarray(N[i, q], dtype=float)
            m = m.reshape(-1, m.shape[-2] * m.shape[-1])
            bad = np.isnan(m)
            partial |= not bool(np.all(bad.all(axis=1) | (~bad).all(axis=1)))
            ok_ = ~bad.all(axis=1)
            pmax = max(pmax, float(np.max(np.abs(np.exp(m[ok_]).sum(axis=1) - 1.0))))
            del m, bad
    chk(pmax <= MARK and not partial,
        f'every bin\'s probabilities sum to 1: largest |sum - 1| {pmax:.3e}; partial NaN bins: {partial}')
    res = dict(dmax=d)
    if p == '31':
        print('the check can fail (population 31 only):', flush=True)
        t674 = f'wb1q674w20rnp{p}'
        _, npz_h, npy_h = files(t674, p)
        H = np.load(npy_h, mmap_mode='r')
        dh, nsh, nch, nfh = compare(N, H, KW_SUB[0], WS_SUB[0], KW_SUB[1], WS_SUB[1], True)
        chk(not (dh <= MARK and nsh),
            f'the same sub-grid against the H0 = 67.4 twin {t674} does NOT pass: largest |difference| '
            f'{dh:.3e} over {nfh} finite of {nch} cells; NaN cells alike {nsh}')
        dk, nsk, nck, nfk = compare(N, S, slice(1, 5), WS_SUB[0], KW_SUB[1], WS_SUB[1], True)
        chk(not (dk <= MARK and nsk),
            f'the sub-grid one scale node off (new index 1..4 against twin 2..5) does NOT pass: largest '
            f'|difference| {dk:.3e}; NaN cells alike {nsk}')
        del H
    del N, S
    for f_ in (npz_n, npy_n):
        print(f'SHA-256 {f_} {os.path.getsize(f_)} bytes {sha256(f_)}', flush=True)
    for f_ in (npz_s, npy_s):
        print(f'SHA-256 {f_} (stored twin) {os.path.getsize(f_)} bytes {sha256(f_)}', flush=True)
    if fails:
        raise SystemExit(f'CHECK {tag}: {len(fails)} check(s) FAILED: ' + '; '.join(fails))
    print(f'CHECK {tag}: all checks PASS', flush=True)


def main():
    a = sys.argv[1:]
    assert len(a) == 2 and a[0] in ('--plan', '--build', '--check') and a[1] in POPS, __doc__
    if a[0] == '--check':
        check(a[1])
    else:
        plan_or_build(a[1], a[0] == '--plan')


if __name__ == '__main__':
    main()
