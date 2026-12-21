"""Successor test WB4: the model tables of WB3 (seven companion-scale nodes by
six second-width nodes, eccentricity weight 0.20, the six populations of WB1's
set q, H0 = 67.4 and 73.0) with the noise-factor axis lengthened by two nodes,
23.1 and 32.3 (the upper nodes step by a factor 1.4: 8.4, 11.8, 16.5, 23.1,
32.3), built under the NEW tag wb4q<H>w20rnp<P>.

The method is the one of calcs/dr4_wb3_tables.py (not changed; this program
is a thin layer over the frozen wrappers, which are imported and not changed):
  - the source of calcs/stage9i_finealpha.py is WB1's RR.build() for the
    stored twin table wb1q<H>w20rnp<P>, then the same TWO pieces of text as
    in WB3's tables are replaced, each asserted to occur exactly once:
      "KW_GRID = np.array([0.25, 0.35, 0.5, 0.7, 1.0, 1.4])"
          -> "KW_GRID = np.array([0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0])"
      "WS2_GRID = np.array([0.0, 0.045, 0.10, 0.20])"
          -> "WS2_GRID = np.array([0.0, 0.045, 0.1, 0.2, 0.3, 0.45])"
    The unified diff of the twin's source and this one is printed and must be
    exactly those two lines (else FAIL, nothing is run);
  - the configuration is RR.real_env() of the twin plus WB1R_ERR=real,
    WB1R_QUAL=dr4, WB1R_KEEP=pull and WB1R_ADIR = WB1's pull A directory;
    T3_FPMX, which the builder appends to its FPM_GRID (stage9i_finealpha.py
    L103-104 and L561-562), is the twin's '4.2,6.0,8.4,11.8,16.5' followed by
    '23.1,32.3'. The configuration must differ from the twin's ONLY in
    T3_FPMX (checked), and the factor grid that results (the source's
    FPM_GRID line, 0.9 first, then T3_FPMX) must be the fourteen nodes
    0.9 1.2 1.5 1.8 2.1 2.4 3.0 4.2 6.0 8.4 11.8 16.5 23.1 32.3 (checked);
  - the build refuses if any output of the tag exists, or if an output path
    equals one of a stored table (the twin, every registered class, the tables
    of the WB2 look and WB3's tables at both H0);
  - after the build, in the same process: the node lists KW and WS are written
    into the small file (npz), every other array unchanged (read back and
    compared; the built file is kept beside it as ...BE.built.npz), and the
    stored FPM must be the fourteen nodes.

--check <H> <P> (after the build): the new table against the stored WB3 table
wb3q<H>w20rnp<P> on the twelve shared factor nodes (index 0..11 of the factor
axis, which is found from the stored shapes: 14 nodes here, 12 there; all
seven scale nodes by six widths): largest absolute difference of the per-bin
log-probabilities at most 1e-9 over every finite cell with NaN cells alike;
the same for the summed tables STD and SYN; KW, WS and FPM stored; the other
stored arrays equal; shapes; every bin's probabilities summing to 1; the
console and output lines; SHA-256 of the two files. For H 730, P 31 it shows
that the check can fail: against the stored table of the other H0
(wb3q674w20rnp31) and with the factor axis shifted by one node. The record is
written to data/dr4_wb4_tables_check_<H>_<P>.txt (never overwritten: a
further run gets the suffix _run<k>).

Usage (repository root):
  py -X utf8 calcs/dr4_wb4_tables.py --plan <H> <P>    every check, the
      configuration line, the diff and the source's SHA-256; runs nothing
  py -X utf8 calcs/dr4_wb4_tables.py --build <H> <P>   the build of one table
  py -X utf8 calcs/dr4_wb4_tables.py --check <H> <P>   the checks of a built table
  py -X utf8 calcs/dr4_wb4_tables.py --stamp <H> <P>   recovery only: the stamp of KW and WS,
      if the build's process ended before it (it refuses a file already stamped)
H in 674 730; P in 31 101 202 303 404 505.
"""
import difflib
import hashlib
import io
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

POPS = ('31', '101', '202', '303', '404', '505')
H0S = ('674', '730')
KW_NEW = '0.5,0.7,1.0,1.4,2.0,2.8,4.0'
KW_VAL = (0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0)
WS_OLD = "WS2_GRID = np.array([0.0, 0.045, 0.10, 0.20])\n"
WS_NEW = "WS2_GRID = np.array([0.0, 0.045, 0.1, 0.2, 0.3, 0.45])\n"
WS_NEW_S = '0.0,0.045,0.1,0.2,0.3,0.45'
WS_VAL = (0.0, 0.045, 0.1, 0.2, 0.3, 0.45)
FPMX_TWIN = '4.2,6.0,8.4,11.8,16.5'
FPMX_NEW = '4.2,6.0,8.4,11.8,16.5,23.1,32.3'
FPM_LOW = (0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0)          # the source's FPM_GRID line (WB1_FPMLOW 0.9 first)
FPM14 = FPM_LOW + (4.2, 6.0, 8.4, 11.8, 16.5, 23.1, 32.3)
FPM12 = FPM14[:12]
NSHARE = 12
ADIR = 'data/dr4_wb1_pull_A_20261219T112642Z'      # = dr4_wb2_tables_queue.ADIR (asserted)
ENV_PREFIXES = ('T3', 'WB1_', 'WB1R_', 'S4QG', 'SEL_LEGACY', 'ADAPT')
MARK = 1e-9


def table_of(h):
    return f'data/efe_boost_be_h{h}.npy'


def tags(h, p):
    assert h in H0S, f'H0 {h!r} not in {H0S}'
    assert p in POPS, f'population {p!r} not in {POPS}'
    return f'wb4q{h}w20rnp{p}', f'wb1q{h}w20rnp{p}', f'wb3q{h}w20rnp{p}'


def console_of(tag):
    return f'data/dr4_wb4_tables_console_{tag}.txt'


def set_env(h, p):
    """clear the caller's run variables and set the twin's configuration
    (as calcs/dr4_wb3_tables.py set_env, with this program's tags)"""
    tag, twin, _ = tags(h, p)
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


def fpm_in(src):
    m = re.findall(r'^FPM_GRID = np\.array\(\[([^\]]*)\]\)$', src, re.M)
    assert len(m) == 1, f'FPM_GRID lines: {len(m)}'
    return tuple(float(x) for x in m[0].split(','))


def files(tag, p):
    return (f'data/stage9i_finealpha_t3{tag}.txt', f'data/stage9i_tables_t3{tag}_{p}_BE.npz',
            f'data/stage9i_lpp_t3{tag}_{p}_BE.npy')


def plan_or_build(h, p, plan):
    tag, twin, e_set = set_env(h, p)
    import dr4_wb1_real_run as RR
    import dr4_wb1_real as W
    import dr4_wb2_tables_queue as Q2
    import dr4_wb1_real_queue as Q
    from stage4qg_run import outputs_of
    R = RR.R
    path = R.S9I
    fails = []
    table_h = table_of(h)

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
    chk(e['WB1_TABLE'] == table_h == e_set['WB1_TABLE'] and os.path.exists(e['WB1_TABLE']),
        f'boost table {e["WB1_TABLE"]} is the one of H0 = {h[:2]}.{h[2:]} and exists')
    chk(e_set['T3_ETAWR'] == '1.05,0.20' and e_set['T3_CELLS'] == f'{p}:BE'
        and e_set['T3_RHO'] == 'nested',
        f'eccentricity weight 0.20, cells {e_set["T3_CELLS"]}, rho {e_set["T3_RHO"]}')
    chk(not tag.startswith(Q.KW6_CLASSES + Q2.KW6_CLASSES),
        f'tag {tag} is outside the classes of the registered queues '
        f'{Q.KW6_CLASSES + Q2.KW6_CLASSES}')
    exist = [f for f in outputs_of(path, tag) if os.path.exists(f)]
    exist += [f for f in files(tag, p) if os.path.exists(f) and f not in exist]
    chk(not exist, f'no output of tag {tag} exists ({exist[:1]})')
    mine = {os.path.normcase(os.path.abspath(f)) for f in Q.files_of(tag, p)}
    mine |= {os.path.normcase(os.path.abspath(f)) for f in outputs_of(path, tag)}
    mine |= {os.path.normcase(os.path.abspath(f)) for f in files(tag, p)}
    stored = set()
    for t_ in [twin] + [f'{x}q{hh}w{w}rnp{pp}' for x in ('wb1', 'wb2', 'wb2x', 'wb2y', 'wb3')
                        for hh in H0S
                        for w in ('10', '15', '20', '25', '30') for pp in POPS]:
        stored |= {os.path.normcase(os.path.abspath(f)) for f in Q.files_of(t_, p)}
        stored |= {os.path.normcase(os.path.abspath(f)) for f in outputs_of(path, t_)}
        stored |= {os.path.normcase(os.path.abspath(f)) for f in files(t_, p)}
    chk(not (mine & stored), 'output paths differ from every stored table\'s')
    # the sources
    src_twin, fpmx_t = RR.build(path, False, e=e, tag=twin)
    chk(fpmx_t == FPMX_TWIN == e_set['WB1_FPMX'],
        f'the twin\'s factor extension T3_FPMX {fpmx_t!r} = {FPMX_TWIN!r}')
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
    # the factor grid: the source's FPM_GRID line (the same in both sources)
    # followed by T3_FPMX (stage9i_finealpha.py L561-562)
    fl_t, fl_n = fpm_in(src_twin), fpm_in(src)
    grid_t = fl_t + tuple(float(x) for x in fpmx_t.split(','))
    grid_n = fl_n + tuple(float(x) for x in FPMX_NEW.split(','))
    chk(fl_t == fl_n == FPM_LOW and grid_t == FPM12 and grid_n == FPM14 and grid_n[:NSHARE] == grid_t,
        f'factor grids: twin {list(grid_t)} ({len(grid_t)} nodes), new {list(grid_n)} ({len(grid_n)} nodes)')
    os.environ['T3_FPMX'] = FPMX_NEW
    have = {k: v for k, v in os.environ.items()
            if k.startswith(('T3', 'WB1_', 'S4QG', 'SEL_LEGACY', 'ADAPT')) and k != 'T3_TAG'}
    want_twin = dict(e_set, T3_FPMX=fpmx_t)
    dk = sorted(k for k in set(have) | set(want_twin) if have.get(k) != want_twin.get(k))
    chk(dk == ['T3_FPMX'] and have['T3_FPMX'] == FPMX_NEW,
        f'configuration differs from the twin\'s (RR.real_env + T3_FPMX {fpmx_t!r}) only in {dk} '
        f'(new T3_FPMX {have.get("T3_FPMX")!r})')
    sha = hashlib.sha256(src.encode('utf-8')).hexdigest()
    sha_t = hashlib.sha256(src_twin.encode('utf-8')).hexdigest()
    print(f"dr4_wb4_tables: {path}, tag {tag}, twin {twin}, WB1R_ERR={W.ERR}, "
          f"WB1R_QUAL={W.QUAL}, WB1R_KEEP={W.KEEP}, WB1R_ADIR={W.ADIR!r}, "
          f"T3_FPMX={os.environ['T3_FPMX']!r} (twin {fpmx_t!r}), KW_GRID={RR.kw_in(src)!r}, "
          f"WS2_GRID={ws_in(src)!r}, FPM grid={','.join(repr(x) for x in grid_n)}, "
          + ', '.join(f'{k}={e[k]!r}' for k in R.WB1_KEYS)
          + f", T3_ETAWR={os.environ['T3_ETAWR']}, T3_CELLS={os.environ['T3_CELLS']}, "
          f"T3_SEEDX={os.environ.get('T3_SEEDX', '(unset)')}", flush=True)
    print(f'source SHA-256: new {sha}; twin {sha_t}', flush=True)
    if fails:
        raise SystemExit(f'dr4_wb4_tables: {len(fails)} check(s) FAILED: '
                         + '; '.join(fails) + '. Nothing is run.')
    if plan:
        print(f'PLAN {tag}: all checks PASS; nothing run', flush=True)
        return
    sys.argv = [path]
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    exec(compile(src, path, 'exec'), {'__name__': '__main__', '__file__': path})
    stamp(h, p)


# ------------------------------------------------------------ the stamp
def same(a, b):
    import numpy as np
    a, b = np.asarray(a), np.asarray(b)
    if a.dtype != b.dtype or a.shape != b.shape:
        return False
    if a.dtype == object:
        return all(same(x, y) for x, y in zip(a.ravel(), b.ravel()))
    if a.dtype.kind in 'fc':
        return bool(np.array_equal(a, b, equal_nan=True))
    return bool(np.array_equal(a, b))


def stamp(h, p):
    """write KW and WS into the small file (as calcs/dr4_wb3_stamp730.py
    does): every stored array unchanged (read back), the built file kept as
    ...BE.built.npz, the large file untouched"""
    import numpy as np
    tag, _, _ = tags(h, p)
    _, zf, lf = files(tag, p)
    bf = zf[:-4] + '.built.npz'
    tmp = zf[:-4] + '.stamp.partial.npz'
    assert os.path.isfile(zf) and os.path.isfile(lf), f'STAMP {tag}: {zf} or {lf} absent'
    assert not os.path.exists(bf) and not os.path.exists(tmp), f'STAMP {tag}: {bf} or {tmp} exists'
    s_z, s_l = sha256(zf), sha256(lf)
    with np.load(zf, allow_pickle=True) as z:
        old = {k: z[k] for k in z.files}
    lsh = tuple(np.load(lf, mmap_mode='r').shape)
    std = tuple(old['STD'].shape)
    ok_in = ('KW' not in old and 'WS' not in old
             and tuple(float(x) for x in old['FPM']) == FPM14
             and std[4] == len(FPM14) and std[5] == len(KW_VAL) and std[7] == len(WS_VAL)
             and lsh[4] == len(FPM14) and lsh[5] == len(KW_VAL) and lsh[7] == len(WS_VAL))
    print(f'STAMP {tag}: keys {sorted(old)}; FPM {[float(x) for x in old["FPM"]]}; STD {std}; lpp {lsh} '
          f'-> {"PASS" if ok_in else "FAIL"}', flush=True)
    if not ok_in:
        raise SystemExit(f'STAMP {tag}: the built small file is not as expected; nothing written')
    out = dict(old)
    out['KW'] = np.array(KW_VAL)
    out['WS'] = np.array(WS_VAL)
    np.savez(tmp, **out)
    with np.load(tmp, allow_pickle=True) as z:
        new = {k: z[k] for k in z.files}
    eq = [k for k in old if k in new and same(old[k], new[k])]
    ok = (sorted(new) == sorted(list(old) + ['KW', 'WS']) and len(eq) == len(old)
          and tuple(float(x) for x in new['KW']) == KW_VAL and tuple(float(x) for x in new['WS']) == WS_VAL)
    print(f'STAMP {tag}: read back: {len(eq)} of {len(old)} earlier arrays equal; KW {[float(x) for x in new["KW"]]}; '
          f'WS {[float(x) for x in new["WS"]]} -> {"PASS" if ok else "FAIL"}', flush=True)
    if not ok:
        os.remove(tmp)
        raise SystemExit(f'STAMP {tag}: read-back FAILED; the built file is left in place')
    os.replace(zf, bf)
    os.replace(tmp, zf)
    ok2 = sha256(bf) == s_z and sha256(lf) == s_l and os.path.isfile(zf)
    print(f'STAMP {tag}: built small file SHA-256 {s_z} ({bf}); new small file SHA-256 {sha256(zf)} ({zf}); '
          f'large file SHA-256 {s_l} ({lf}) unchanged -> {"PASS" if ok2 else "FAIL"}', flush=True)
    if not ok2:
        raise SystemExit(f'STAMP {tag}: placement FAILED')
    print(f'STAMP {tag}: all PASS', flush=True)


# ------------------------------------------------------------ --check
def sha256(f):
    h = hashlib.sha256()
    with open(f, 'rb') as fi:
        for b in iter(lambda: fi.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()


def fpm_axis(sn, ss):
    """the factor axis: the one axis where the new shape has 14 and the
    stored one 12; every other axis equal"""
    d = [i for i in range(max(len(sn), len(ss))) if i >= len(sn) or i >= len(ss) or sn[i] != ss[i]]
    assert len(sn) == len(ss) and len(d) == 1 and sn[d[0]] == len(FPM14) and ss[d[0]] == NSHARE, \
        f'factor axis not found: new {sn}, stored {ss}'
    return d[0]


def compare(N, S, ax, sl_n, sl_s):
    """largest |N - S| with the factor axis `ax` sliced (sl_n in N, sl_s in
    S), finite cells; NaN cells alike; cells compared; one (A, Q) slice at a
    time"""
    import numpy as np
    assert ax >= 2
    dmax, nan_same, ncell, nfin = 0.0, True, 0, 0
    for i in range(S.shape[0]):
        for q in range(S.shape[1]):
            ixn = (i, q) + (slice(None),) * (ax - 2) + (sl_n,)
            ixs = (i, q) + (slice(None),) * (ax - 2) + (sl_s,)
            a_ = np.asarray(N[ixn], dtype=float)
            b_ = np.asarray(S[ixs], dtype=float)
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


def record_path(h, p):
    base = f'data/dr4_wb4_tables_check_{h}_{p}'
    f, k = base + '.txt', 1
    while os.path.exists(f):
        k += 1
        f = f'{base}_run{k}.txt'
    return f


def check(h, p):
    import numpy as np
    tag, twin, ref = tags(h, p)
    table_h = table_of(h)
    other = [x for x in H0S if x != h][0]
    rec_f = record_path(h, p)
    L = []
    fails = []

    def out(s):
        L.append(s)
        print(s, flush=True)

    def chk(ok, what):
        out(f'check: {what} -> {"PASS" if ok else "FAIL"}')
        if not ok:
            fails.append(what)

    out(f'dr4_wb4_tables --check {h} {p}: new table {tag} against the stored WB3 table {ref} on the {NSHARE} shared '
        f'factor nodes; program SHA-256 {sha256(os.path.join("calcs", "dr4_wb4_tables.py"))}')
    txt_n, npz_n, npy_n = files(tag, p)
    _, npz_s, npy_s = files(ref, p)
    for f_ in (txt_n, npz_n, npy_n, npz_s, npy_s, console_of(tag)):
        assert os.path.exists(f_), f'missing {f_}'
    con = open(console_of(tag), encoding='utf-8', errors='replace').read()
    outt = open(txt_n, encoding='utf-8', errors='replace').read()
    cfg = [x for x in con.splitlines() if x.startswith('dr4_wb4_tables: ')]
    grid_s = ','.join(repr(x) for x in FPM14)
    chk(len(cfg) == 1 and f"KW_GRID='{KW_NEW}'" in cfg[0] and f"WS2_GRID='{WS_NEW_S}'" in cfg[0]
        and f"T3_FPMX='{FPMX_NEW}' (twin '{FPMX_TWIN}')" in cfg[0] and f'FPM grid={grid_s},' in cfg[0]
        and f"WB1_TABLE='{table_h}'" in cfg[0] and f'tag {tag}, twin {twin},' in cfg[0]
        and 'T3_ETAWR=1.05,0.20,' in cfg[0],
        f'console configuration line: scale {KW_NEW}, widths {WS_NEW_S}, T3_FPMX {FPMX_NEW}, {table_h}, '
        f'weight 0.20, twin {twin}')
    chk(con.count('check: ') > 0 and 'FAIL' not in ''.join(x for x in con.splitlines() if x.startswith('check: ')),
        'every check of the build\'s console reads PASS')
    gl = '[' + ', '.join(repr(x) for x in FPM14) + ']'
    chk(f'fpm grid={gl},' in con, f'the builder printed the factor grid {gl}')
    chk(f'STAMP {tag}: all PASS' in con and 'FAIL' not in ''.join(x for x in con.splitlines() if x.startswith('STAMP')),
        'the stamp of KW and WS after the build reads all PASS in the console')
    chk(f'BE table {table_h};' in outt and f'efe_boost_be_h{other}' not in outt,
        f'the builder\'s output names the boost table {table_h} (and not the one of the other H0)')
    chk('ALL PASS' in outt and 'G9I-2 synthetic census (counts == ND, 3 strata) -> PASS' in outt,
        'the builder\'s gate line reads ALL PASS and G9I-2 PASS')
    with np.load(npz_n, allow_pickle=True) as zn, np.load(npz_s, allow_pickle=True) as zs:
        keys_ok = set(zn.files) == set(zs.files) and {'KW', 'WS', 'FPM'} <= set(zn.files)
        eqk = {k: same(zn[k], zs[k]) for k in ('A_FINE', 'LNPI', 'SQ', 'D2', 'synD2', 'eta', 'wr', 'KW', 'WS')}
        fpm_n = tuple(float(x) for x in zn['FPM'])
        fpm_s = tuple(float(x) for x in zs['FPM'])
        kw_n = tuple(float(x) for x in zn['KW']) if 'KW' in zn.files else None
        ws_n = tuple(float(x) for x in zn['WS']) if 'WS' in zn.files else None
        stdn, stds = np.asarray(zn['STD']), np.asarray(zs['STD'])
        synn, syns = np.asarray(zn['SYN']), np.asarray(zs['SYN'])
    chk(keys_ok and all(eqk.values()), f'stored arrays equal to {ref}\'s: {eqk}; keys equal {keys_ok}')
    chk(kw_n == KW_VAL and ws_n == WS_VAL, f'stored KW {kw_n}, WS {ws_n}')
    chk(fpm_n == FPM14 and fpm_s == FPM12 and fpm_n[:NSHARE] == fpm_s,
        f'stored FPM: new {list(fpm_n)} ({len(fpm_n)}), {ref} {list(fpm_s)} ({len(fpm_s)})')
    axd = fpm_axis(stdn.shape, stds.shape)
    shp_ok = (fpm_axis(synn.shape, syns.shape) == axd and stdn.shape[5] == 7 and stdn.shape[7] == 6)
    for nm, a_, b_ in (('STD', stdn, stds), ('SYN', synn, syns)):
        d, ns, nc, nf = compare(a_, b_, axd, slice(0, NSHARE), slice(0, NSHARE))
        chk(d <= MARK and ns, f'{nm} on the shared factor nodes (axis {axd}, index 0..11): largest |difference| '
            f'{d:.3e} over {nf} of {nc} cells (mark {MARK:g}); NaN cells alike {ns}')
    N = np.load(npy_n, mmap_mode='r')
    S = np.load(npy_s, mmap_mode='r')
    ax = fpm_axis(N.shape, S.shape)
    shp_ok &= (ax == axd and N.shape[5] == 7 and N.shape[7] == 6 and N.dtype == np.float64
               and os.path.getsize(npy_n) == N.offset + N.nbytes)
    chk(shp_ok and f'shape {tuple(N.shape)}' in outt,
        f'shapes: new lpp {tuple(N.shape)}, {ref} lpp {tuple(S.shape)}, new STD {stdn.shape}, {ref} STD {stds.shape} '
        f'(factor axis {ax}: 14 against 12; scale axis 5: 7; width axis 7: 6; the shape printed by the builder)')
    d, ns, nc, nf = compare(N, S, ax, slice(0, NSHARE), slice(0, NSHARE))
    chk(d <= MARK and ns, f'lpp on the shared factor nodes against {ref}: largest |difference| {d:.3e} over {nf} '
        f'finite of {nc} cells (mark {MARK:g}); NaN cells alike {ns}')
    # the two new nodes: finite cells present
    nfin_new = 0
    for i in range(N.shape[0]):
        for q in range(N.shape[1]):
            ixn = (i, q) + (slice(None),) * (ax - 2) + (slice(NSHARE, None),)
            nfin_new += int(np.isfinite(np.asarray(N[ixn], dtype=float)).sum())
    chk(nfin_new > 0, f'the two new factor nodes hold {nfin_new} finite cells')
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
    if h == '730' and p == '31':
        out('the check can fail (H 730, population 31 only):')
        t_o = f'wb3q{other}w20rnp{p}'
        _, _, npy_o = files(t_o, p)
        H = np.load(npy_o, mmap_mode='r')
        dh, nsh, nch, nfh = compare(N, H, ax, slice(0, NSHARE), slice(0, NSHARE))
        chk(not (dh <= MARK and nsh),
            f'the shared nodes against the stored table of the other H0 {t_o} do NOT pass: largest |difference| '
            f'{dh:.3e} over {nfh} finite of {nch} cells; NaN cells alike {nsh}')
        dk, nsk, nck, nfk = compare(N, S, ax, slice(1, NSHARE + 1), slice(0, NSHARE))
        chk(not (dk <= MARK and nsk),
            f'the factor axis shifted by one node (new index 1..12 against {ref} 0..11) does NOT pass: largest '
            f'|difference| {dk:.3e}; NaN cells alike {nsk}')
        del H
    del N, S
    for f_ in (npz_n, npy_n):
        out(f'SHA-256 {f_} {os.path.getsize(f_)} bytes {sha256(f_)}')
    for f_ in (npz_s, npy_s):
        out(f'SHA-256 {f_} (stored WB3 table) {os.path.getsize(f_)} bytes {sha256(f_)}')
    if fails:
        out(f'CHECK {tag}: {len(fails)} check(s) FAILED: ' + '; '.join(fails))
    else:
        out(f'CHECK {tag}: all checks PASS')
    with io.open(rec_f, 'x', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(L) + '\n')
    print(f'record: {rec_f}', flush=True)
    if fails:
        raise SystemExit(1)


def main():
    a = sys.argv[1:]
    assert len(a) == 3 and a[0] in ('--plan', '--build', '--check', '--stamp') and a[1] in H0S \
        and a[2] in POPS, __doc__
    if a[0] == '--check':
        check(a[1], a[2])
    elif a[0] == '--stamp':
        # recovery only: the stamp that --build runs after the builder, if
        # that process ended before it (refuses a stamped file)
        stamp(a[1], a[2])
    else:
        plan_or_build(a[1], a[2], a[0] == '--plan')


if __name__ == '__main__':
    main()
