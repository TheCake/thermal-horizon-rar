"""Successor test WB4: the EXTENSION tables. Only the noise-factor nodes
16.5, 23.1 and 32.3 are built (16.5 = the top node of WB3's tables, the
overlap; 23.1 and 32.3 new), under the tag wb4xq<H>w20rnp<P>; the join program
calcs/dr4_wb4_join.py then appends the nodes 23.1 and 32.3 to the stored WB3
table wb3q<H>w20rnp<P>. The full build of the fourteen nodes
(calcs/dr4_wb4_tables.py) is the fallback.

The method is the one of calcs/dr4_wb3_tables.py and calcs/dr4_wb4_tables.py
(neither changed; helpers are imported from the latter):
  - the source of calcs/stage9i_finealpha.py is WB1's RR.build() for the
    stored twin table wb1q<H>w20rnp<P>, then THREE pieces of text are
    replaced, each asserted to occur exactly once:
      "KW_GRID = np.array([0.25, 0.35, 0.5, 0.7, 1.0, 1.4])"
          -> "KW_GRID = np.array([0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0])"
      "WS2_GRID = np.array([0.0, 0.045, 0.10, 0.20])"
          -> "WS2_GRID = np.array([0.0, 0.045, 0.1, 0.2, 0.3, 0.45])"
      "FPM_GRID = np.array([0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0])"
          -> "FPM_GRID = np.array([16.5])"
    and T3_FPMX = '23.1,32.3', so that the builder's factor grid
    FPM_G9 = concatenate([FPM_GRID, T3_FPMX]) (stage9i_finealpha.py L562) is
    exactly [16.5, 23.1, 32.3] (checked, in that order). The readers of
    FPM_GRID in the built source: L567 NFPM0 = len(FPM_GRID) and the legacy
    and identity-point paths (eval_block_g, L923, L959, L962, L988, L995-997),
    none of which runs here (T3MODE=two with T3_ETAWR given: T3_LG False);
    the selection-side inflation is the fixed T3_FPMSEL 3.0 and the synthetic
    truth names its factor by value (2.1 / 1.8), so neither depends on the
    grid. Nothing sorts or de-duplicates the grid.
  - the configuration is the twin's (RR.real_env + WB1R_*), differing ONLY in
    T3_FPMX (checked);
  - refuses if any output of the tag exists or an output path equals a stored
    table's; after the build, KW and WS are stamped into the small file
    (every other array unchanged, read back) and FPM must be the three nodes.

--check <H> <P>: the extension's node 16.5 (factor index 0) against the stored
WB3 table wb3q<H>w20rnp<P> at factor index 11: largest |difference| of the
per-bin log-probabilities at most 1e-9 over every finite cell, NaN cells
alike; the same for STD and SYN; A_FINE, LNPI, SQ, D2, synD2, eta, wr, KW, WS
equal; shapes; every bin's probabilities sum to 1; for H 730, P 31 also that
the check can fail (against node 11.8 = WB3 index 10, and against the table of
the other H0). Record data/dr4_wb4_tables_x_check_<H>_<P>.txt (never
overwritten).

Usage (repository root):
  py -X utf8 calcs/dr4_wb4_tables_x.py --plan|--build|--check|--stamp <H> <P>
"""
import difflib
import hashlib
import io
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import dr4_wb4_tables as T                                     # noqa: E402

FPM_OLD = "FPM_GRID = np.array([0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0])\n"
FPM_NEW = "FPM_GRID = np.array([16.5])\n"
FPMX_X = '23.1,32.3'
FPM3 = (16.5, 23.1, 32.3)
OVER_X, OVER_S = 0, 11            # node 16.5: extension index 0 = WB3 index 11
MARK = 1e-9


def tags(h, p):
    _, twin, ref = T.tags(h, p)
    return f'wb4xq{h}w20rnp{p}', twin, ref


def console_of(tag):
    return f'data/dr4_wb4_tables_x_console_{tag}.txt'


def plan_or_build(h, p, plan):
    tag, twin, ref = tags(h, p)
    tag_s, twin_s, e_set = T.set_env(h, p)          # the twin's configuration
    assert twin_s == twin
    os.environ['T3_TAG'] = tag
    import dr4_wb1_real_run as RR
    import dr4_wb1_real as W
    import dr4_wb2_tables_queue as Q2
    import dr4_wb1_real_queue as Q
    from stage4qg_run import outputs_of
    R = RR.R
    path = R.S9I
    fails = []
    table_h = T.table_of(h)

    def chk(ok, what):
        print(f'check: {what} -> {"PASS" if ok else "FAIL"}', flush=True)
        if not ok:
            fails.append(what)

    import dr4_wb1_model as MD
    chk(MD.DEPTH == e_set['WB1_DEPTH'] == 'dev' and MD.CAND,
        f'the model module was imported under the configuration (depth {MD.DEPTH!r})')
    chk(T.ADIR == Q2.ADIR, f'pull A directory {T.ADIR} = the WB2 tables queue\'s')
    chk(not W.IDENTITY and not W.REHEARSE, 'real mode (not identity, not rehearsal)')
    chk(W.GATE == W.REAL_GATE, f'gate file {W.GATE}')
    ok, why = W.gate_status(W.ADIR)
    chk(ok, f'gate of pull A reads PASS ({why or "ok"})')
    e = R.env()
    chk(e['WB1_TABLE'] == table_h == e_set['WB1_TABLE'] and os.path.exists(e['WB1_TABLE']),
        f'boost table {e["WB1_TABLE"]} is the one of H0 = {h[:2]}.{h[2:]} and exists')
    chk(e_set['T3_ETAWR'] == '1.05,0.20' and e_set['T3_CELLS'] == f'{p}:BE'
        and e_set['T3_RHO'] == 'nested' and e_set['T3_FPMSEL'] == '3.0',
        f'eccentricity weight 0.20, cells {e_set["T3_CELLS"]}, rho {e_set["T3_RHO"]}, '
        f'selection-side factor {e_set["T3_FPMSEL"]}')
    chk(not tag.startswith(Q.KW6_CLASSES + Q2.KW6_CLASSES),
        f'tag {tag} is outside the classes of the registered queues')
    exist = [f for f in list(outputs_of(path, tag)) + list(T.files(tag, p)) if os.path.exists(f)]
    chk(not exist, f'no output of tag {tag} exists ({exist[:1]})')
    mine = {os.path.normcase(os.path.abspath(f)) for f in Q.files_of(tag, p)}
    mine |= {os.path.normcase(os.path.abspath(f)) for f in outputs_of(path, tag)}
    mine |= {os.path.normcase(os.path.abspath(f)) for f in T.files(tag, p)}
    stored = set()
    for t_ in [twin] + [f'{x}q{hh}w{w}rnp{pp}' for x in ('wb1', 'wb2', 'wb2x', 'wb2y', 'wb3', 'wb4')
                        for hh in T.H0S
                        for w in ('10', '15', '20', '25', '30') for pp in T.POPS]:
        stored |= {os.path.normcase(os.path.abspath(f)) for f in Q.files_of(t_, p)}
        stored |= {os.path.normcase(os.path.abspath(f)) for f in outputs_of(path, t_)}
        stored |= {os.path.normcase(os.path.abspath(f)) for f in T.files(t_, p)}
    chk(not (mine & stored), 'output paths differ from every stored table\'s')
    src_twin, fpmx_t = RR.build(path, False, e=e, tag=twin)
    chk(fpmx_t == T.FPMX_TWIN == e_set['WB1_FPMX'], f'the twin\'s T3_FPMX {fpmx_t!r}')
    kw_old = f"KW_GRID = np.array([{Q.KW6.replace(',', ', ')}])\n"
    kw_new = f"KW_GRID = np.array([{T.KW_NEW.replace(',', ', ')}])\n"
    chk(kw_old == RR.R3_NEW and src_twin.count(kw_old) == 1, 'the twin\'s source holds its KW_GRID line once')
    chk(src_twin.count(T.WS_OLD) == 1, 'the twin\'s source holds its WS2_GRID line once')
    chk(src_twin.count(FPM_OLD) == 1 and src_twin.count('FPM_GRID = ') == 1,
        'the twin\'s source holds its FPM_GRID line (0.9 first) once, and no other assignment of FPM_GRID')
    src = src_twin.replace(kw_old, kw_new).replace(T.WS_OLD, T.WS_NEW).replace(FPM_OLD, FPM_NEW)
    compile(src, path, 'exec')
    chk(RR.kw_in(src) == T.KW_NEW and T.ws_in(src) == T.WS_NEW_S,
        f'grids: scale {RR.kw_in(src)}, widths {T.ws_in(src)}')
    diff = list(difflib.unified_diff(src_twin.splitlines(True), src.splitlines(True),
                                     'twin ' + twin, 'new ' + tag, n=0))
    print('diff (twin -> new):', flush=True)
    sys.stdout.write(''.join(diff))
    body = [x for x in diff if not x.startswith(('---', '+++', '@@'))]
    want_body = sorted(['-' + kw_old, '+' + kw_new, '-' + T.WS_OLD, '+' + T.WS_NEW, '-' + FPM_OLD, '+' + FPM_NEW])
    chk(sorted(body) == want_body and len(body) == 6, 'the diff is the three node lists only')
    grid = T.fpm_in(src) + tuple(float(x) for x in FPMX_X.split(','))
    chk(grid == FPM3, f'factor grid of the build (FPM_GRID line, then T3_FPMX): {list(grid)}')
    os.environ['T3_FPMX'] = FPMX_X
    have = {k: v for k, v in os.environ.items()
            if k.startswith(('T3', 'WB1_', 'S4QG', 'SEL_LEGACY', 'ADAPT')) and k != 'T3_TAG'}
    want_twin = dict(e_set, T3_FPMX=fpmx_t)
    dk = sorted(k for k in set(have) | set(want_twin) if have.get(k) != want_twin.get(k))
    chk(dk == ['T3_FPMX'] and have['T3_FPMX'] == FPMX_X,
        f'configuration differs from the twin\'s only in {dk} (new T3_FPMX {have.get("T3_FPMX")!r})')
    sha = hashlib.sha256(src.encode('utf-8')).hexdigest()
    sha_t = hashlib.sha256(src_twin.encode('utf-8')).hexdigest()
    print(f"dr4_wb4_tables_x: {path}, tag {tag}, twin {twin}, WB1R_ERR={W.ERR}, "
          f"WB1R_QUAL={W.QUAL}, WB1R_KEEP={W.KEEP}, WB1R_ADIR={W.ADIR!r}, "
          f"T3_FPMX={os.environ['T3_FPMX']!r} (twin {fpmx_t!r}), KW_GRID={RR.kw_in(src)!r}, "
          f"WS2_GRID={T.ws_in(src)!r}, FPM grid={','.join(repr(x) for x in grid)}, "
          + ', '.join(f'{k}={e[k]!r}' for k in R.WB1_KEYS)
          + f", T3_ETAWR={os.environ['T3_ETAWR']}, T3_CELLS={os.environ['T3_CELLS']}, "
          f"T3_SEEDX={os.environ.get('T3_SEEDX', '(unset)')}", flush=True)
    print(f'source SHA-256: new {sha}; twin {sha_t}', flush=True)
    if fails:
        raise SystemExit(f'dr4_wb4_tables_x: {len(fails)} check(s) FAILED: ' + '; '.join(fails)
                         + '. Nothing is run.')
    if plan:
        print(f'PLAN {tag}: all checks PASS; nothing run', flush=True)
        return
    sys.argv = [path]
    sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
    exec(compile(src, path, 'exec'), {'__name__': '__main__', '__file__': path})
    stamp(h, p)


def stamp(h, p):
    import numpy as np
    tag, _, _ = tags(h, p)
    _, zf, lf = T.files(tag, p)
    bf = zf[:-4] + '.built.npz'
    tmp = zf[:-4] + '.stamp.partial.npz'
    assert os.path.isfile(zf) and os.path.isfile(lf), f'STAMP {tag}: {zf} or {lf} absent'
    assert not os.path.exists(bf) and not os.path.exists(tmp), f'STAMP {tag}: {bf} or {tmp} exists'
    s_z, s_l = T.sha256(zf), T.sha256(lf)
    with np.load(zf, allow_pickle=True) as z:
        old = {k: z[k] for k in z.files}
    lsh = tuple(np.load(lf, mmap_mode='r').shape)
    std = tuple(old['STD'].shape)
    ok_in = ('KW' not in old and 'WS' not in old
             and tuple(float(x) for x in old['FPM']) == FPM3
             and std[4] == 3 and std[5] == len(T.KW_VAL) and std[7] == len(T.WS_VAL)
             and lsh[4] == 3 and lsh[5] == len(T.KW_VAL) and lsh[7] == len(T.WS_VAL))
    print(f'STAMP {tag}: keys {sorted(old)}; FPM {[float(x) for x in old["FPM"]]}; STD {std}; lpp {lsh} '
          f'-> {"PASS" if ok_in else "FAIL"}', flush=True)
    if not ok_in:
        raise SystemExit(f'STAMP {tag}: the built small file is not as expected; nothing written')
    out = dict(old)
    out['KW'] = np.array(T.KW_VAL)
    out['WS'] = np.array(T.WS_VAL)
    np.savez(tmp, **out)
    with np.load(tmp, allow_pickle=True) as z:
        new = {k: z[k] for k in z.files}
    eq = [k for k in old if k in new and T.same(old[k], new[k])]
    ok = (sorted(new) == sorted(list(old) + ['KW', 'WS']) and len(eq) == len(old)
          and tuple(float(x) for x in new['KW']) == T.KW_VAL and tuple(float(x) for x in new['WS']) == T.WS_VAL)
    print(f'STAMP {tag}: read back: {len(eq)} of {len(old)} earlier arrays equal; KW {[float(x) for x in new["KW"]]}; '
          f'WS {[float(x) for x in new["WS"]]} -> {"PASS" if ok else "FAIL"}', flush=True)
    if not ok:
        os.remove(tmp)
        raise SystemExit(f'STAMP {tag}: read-back FAILED; the built file is left in place')
    os.replace(zf, bf)
    os.replace(tmp, zf)
    ok2 = T.sha256(bf) == s_z and T.sha256(lf) == s_l and os.path.isfile(zf)
    print(f'STAMP {tag}: built small file SHA-256 {s_z} ({bf}); new small file SHA-256 {T.sha256(zf)} ({zf}); '
          f'large file SHA-256 {s_l} ({lf}) unchanged -> {"PASS" if ok2 else "FAIL"}', flush=True)
    if not ok2:
        raise SystemExit(f'STAMP {tag}: placement FAILED')
    print(f'STAMP {tag}: all PASS', flush=True)


def cmp_node(N, S, ix_n, ix_s, ax=4):
    """largest |N[..., ix_n, ...] - S[..., ix_s, ...]| on the factor axis ax,
    finite cells; NaN cells alike; one (A, Q) slice at a time"""
    import numpy as np
    dmax, nan_same, ncell, nfin = 0.0, True, 0, 0
    for i in range(S.shape[0]):
        for q in range(S.shape[1]):
            a_ = np.asarray(N[(i, q) + (slice(None),) * (ax - 2) + (ix_n,)], dtype=float)
            b_ = np.asarray(S[(i, q) + (slice(None),) * (ax - 2) + (ix_s,)], dtype=float)
            assert a_.shape == b_.shape, (a_.shape, b_.shape)
            na, nb = np.isnan(a_), np.isnan(b_)
            nan_same &= bool(np.array_equal(na, nb))
            fin = ~na & ~nb
            ncell += int(a_.size)
            nfin += int(fin.sum())
            if fin.any():
                dmax = max(dmax, float(np.max(np.abs(a_[fin] - b_[fin]))))
    return dmax, nan_same, ncell, nfin


def prob_sums(N):
    import numpy as np
    pmax, partial = 0.0, False
    for i in range(N.shape[0]):
        for q in range(N.shape[1]):
            m = np.asarray(N[i, q], dtype=float)
            m = m.reshape(-1, m.shape[-2] * m.shape[-1])
            bad = np.isnan(m)
            partial |= not bool(np.all(bad.all(axis=1) | (~bad).all(axis=1)))
            ok_ = ~bad.all(axis=1)
            pmax = max(pmax, float(np.max(np.abs(np.exp(m[ok_]).sum(axis=1) - 1.0))))
    return pmax, partial


def record_path(h, p):
    base = f'data/dr4_wb4_tables_x_check_{h}_{p}'
    f, k = base + '.txt', 1
    while os.path.exists(f):
        k += 1
        f = f'{base}_run{k}.txt'
    return f


def check(h, p):
    import numpy as np
    tag, twin, ref = tags(h, p)
    table_h = T.table_of(h)
    other = [x for x in T.H0S if x != h][0]
    rec_f = record_path(h, p)
    L, fails = [], []

    def out(s):
        L.append(s)
        print(s, flush=True)

    def chk(ok, what):
        out(f'check: {what} -> {"PASS" if ok else "FAIL"}')
        if not ok:
            fails.append(what)

    out(f'dr4_wb4_tables_x --check {h} {p}: extension {tag}, node 16.5 (index {OVER_X}) against the stored WB3 '
        f'table {ref} (index {OVER_S}); program SHA-256 {T.sha256(os.path.join("calcs", "dr4_wb4_tables_x.py"))}')
    txt_n, npz_n, npy_n = T.files(tag, p)
    _, npz_s, npy_s = T.files(ref, p)
    for f_ in (txt_n, npz_n, npy_n, npz_s, npy_s, console_of(tag)):
        assert os.path.exists(f_), f'missing {f_}'
    con = open(console_of(tag), encoding='utf-8', errors='replace').read()
    outt = open(txt_n, encoding='utf-8', errors='replace').read()
    cfg = [x for x in con.splitlines() if x.startswith('dr4_wb4_tables_x: ')]
    chk(len(cfg) == 1 and f"KW_GRID='{T.KW_NEW}'" in cfg[0] and f"WS2_GRID='{T.WS_NEW_S}'" in cfg[0]
        and f"T3_FPMX='{FPMX_X}' (twin '{T.FPMX_TWIN}')" in cfg[0] and 'FPM grid=16.5,23.1,32.3,' in cfg[0]
        and f"WB1_TABLE='{table_h}'" in cfg[0] and f'tag {tag}, twin {twin},' in cfg[0]
        and 'T3_ETAWR=1.05,0.20,' in cfg[0], 'console configuration line')
    chk(con.count('check: ') > 0 and 'FAIL' not in ''.join(x for x in con.splitlines() if x.startswith('check: ')),
        'every check of the build\'s console reads PASS')
    chk('fpm grid=[16.5, 23.1, 32.3],' in con, 'the builder printed the factor grid [16.5, 23.1, 32.3]')
    chk(f'STAMP {tag}: all PASS' in con, 'the stamp of KW and WS reads all PASS in the console')
    chk(f'BE table {table_h};' in outt and f'efe_boost_be_h{other}' not in outt,
        f'the builder\'s output names the boost table {table_h}')
    chk('ALL PASS' in outt and 'G9I-2 synthetic census (counts == ND, 3 strata) -> PASS' in outt,
        'the builder\'s gate line reads ALL PASS and G9I-2 PASS')
    with np.load(npz_n, allow_pickle=True) as zn, np.load(npz_s, allow_pickle=True) as zs:
        eqk = {k: T.same(zn[k], zs[k]) for k in ('A_FINE', 'LNPI', 'SQ', 'D2', 'synD2', 'eta', 'wr', 'KW', 'WS')}
        keys_ok = set(zn.files) == set(zs.files)
        fpm_n = tuple(float(x) for x in zn['FPM'])
        fpm_s = tuple(float(x) for x in zs['FPM'])
        stdn, stds = np.asarray(zn['STD']), np.asarray(zs['STD'])
        synn, syns = np.asarray(zn['SYN']), np.asarray(zs['SYN'])
    chk(keys_ok and all(eqk.values()), f'stored arrays equal to {ref}\'s: {eqk}; keys equal {keys_ok}')
    chk(fpm_n == FPM3 and fpm_s == T.FPM12 and fpm_n[OVER_X] == fpm_s[OVER_S],
        f'stored FPM: extension {list(fpm_n)}, {ref} {list(fpm_s)}')
    for nm, a_, b_ in (('STD', stdn, stds), ('SYN', synn, syns)):
        sh_ok = a_.shape[4] == 3 and b_.shape[4] == 12 and a_.shape[:4] == b_.shape[:4] and a_.shape[5:] == b_.shape[5:]
        d, ns, nc, nf = cmp_node(a_, b_, OVER_X, OVER_S)
        chk(sh_ok and d <= MARK and ns, f'{nm} at node 16.5: largest |difference| {d:.3e} over {nf} of {nc} cells '
            f'(mark {MARK:g}); NaN cells alike {ns}; shapes {a_.shape} / {b_.shape}')
    N = np.load(npy_n, mmap_mode='r')
    S = np.load(npy_s, mmap_mode='r')
    sh_ok = (N.shape[4] == 3 and S.shape[4] == 12 and N.shape[:4] == S.shape[:4] and N.shape[5:] == S.shape[5:]
             and N.dtype == np.float64 and os.path.getsize(npy_n) == N.offset + N.nbytes)
    chk(sh_ok and f'shape {tuple(N.shape)}' in outt, f'shapes: extension lpp {tuple(N.shape)}, {ref} {tuple(S.shape)}')
    d, ns, nc, nf = cmp_node(N, S, OVER_X, OVER_S)
    chk(d <= MARK and ns, f'lpp at node 16.5 against {ref}: largest |difference| {d:.3e} over {nf} finite of {nc} '
        f'cells (mark {MARK:g}); NaN cells alike {ns}')
    pmax, partial = prob_sums(N)
    chk(pmax <= MARK and not partial, f'every bin\'s probabilities sum to 1: largest |sum - 1| {pmax:.3e}; '
        f'partial NaN bins {partial}')
    if h == '730' and p == '31':
        out('the check can fail (H 730, population 31 only):')
        dk, nsk, _, _ = cmp_node(N, S, OVER_X, OVER_S - 1)
        chk(not (dk <= MARK and nsk), f'node 16.5 against {ref} node 11.8 (index 10) does NOT pass: largest '
            f'|difference| {dk:.3e}; NaN cells alike {nsk}')
        _, _, npy_o = T.files(f'wb3q{other}w20rnp{p}', p)
        Ho = np.load(npy_o, mmap_mode='r')
        dh, nsh, _, _ = cmp_node(N, Ho, OVER_X, OVER_S)
        chk(not (dh <= MARK and nsh), f'node 16.5 against the other H0 wb3q{other}w20rnp{p} does NOT pass: '
            f'largest |difference| {dh:.3e}; NaN cells alike {nsh}')
        del Ho
    del N, S
    for f_ in (npz_n, npy_n):
        out(f'SHA-256 {f_} {os.path.getsize(f_)} bytes {T.sha256(f_)}')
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
    assert len(a) == 3 and a[0] in ('--plan', '--build', '--check', '--stamp') and a[1] in T.H0S \
        and a[2] in T.POPS, __doc__
    if a[0] == '--check':
        check(a[1], a[2])
    elif a[0] == '--stamp':
        stamp(a[1], a[2])
    else:
        plan_or_build(a[1], a[2], a[0] == '--plan')


if __name__ == '__main__':
    main()
