# -*- coding: utf-8 -*-
"""
WB4: the tables wb4q<H>w20rnp<P> (weight 0.20, nested rho, P = 31, 101, 202, 303, 404, 505; H0 67.4 and 73.0) on the
fourteen noise-factor nodes 0.9 1.2 1.5 1.8 2.1 2.4 3.0 4.2 6.0 8.4 11.8 16.5 23.1 32.3, the seven companion-scale nodes
0.5 ... 4.0 and the six second widths 0 ... 0.45. Modelled on calcs/dr4_wb3_join.py (not changed). Axis order of every
log-probability array (.npy) and of STD and SYN: (amplitude, stratum, f_c, far-star, NOISE FACTOR (axis 4), companion
scale (5), spread, second width (7)[, bin, v, angle]).

  join674 / join730   MERGED per population from two stored sets, never edited (read with mmap):
              wb3q<H>w20rnp<P>   the WB3 table, factor nodes 0.9 ... 16.5 (twelve): fills factor index 0..11
              wb4xq<H>w20rnp<P>  the extension (calcs/dr4_wb4_tables_x.py), factor nodes 16.5, 23.1, 32.3: its nodes
                                 23.1 and 32.3 fill index 12, 13; its node 16.5 is the overlap check against the first
            written as data/stage9i_tables_t3wb4q<H>w20rnp<P>_<P>_BE.npz (the WB3 table's keys, STD and SYN merged the
            same way, FPM the fourteen nodes, KW and WS) and data/stage9i_lpp_t3wb4q<H>w20rnp<P>_<P>_BE.npy. Refuses
            unless every extension's console reads 'STAMP <tag>: all PASS' and its check record
            data/dr4_wb4_tables_x_check_<H>_<P>.txt ends in 'all checks PASS', no output exists, no process of the
            extension builder is alive (checked by the caller), and C: holds the six tables with 8 GB to spare.
  list      the SHA-256 list data/dr4_wb4_tables.sha256 of the 24 files (both H0, six populations, .npz and .npy, the
            format of data/dr4_wb3_tables.sha256), written only when both join records end in VERDICT: PASS.
Checks (marks fixed here, before any run), each printed with its numbers: the overlap (extension at 16.5 against the
WB3 table at 16.5, lpp, STD and SYN) to 1e-9 with the same NaN cells; on the written file read back, the first twelve
factor nodes equal the WB3 table EXACTLY (largest |difference| 0, NaN cells alike) and the last two equal the
extension's nodes 23.1, 32.3 exactly; the shapes; every bin either all NaN or none and exp(lpp) summing to 1 within
1e-9 over (v, angle); the stored arrays (A_FINE, LNPI, D2, SQ, synD2, eta, wr, KW, WS) equal across the two sources
and in the written file; FPM, KW, WS stored; SHA-256 of the two written files. Records data/dr4_wb4_join_674.txt,
data/dr4_wb4_join_730.txt, data/dr4_wb4_tables_list.txt; nothing is overwritten.
Run from the repository root: py -X utf8 calcs/dr4_wb4_join.py join674 | join730 | list
"""
import sys
import os
sys.dont_write_bytecode = True
import datetime
import hashlib
import shutil
import time
import numpy as np

POPS = (31, 101, 202, 303, 404, 505)
FPM12 = (0.9, 1.2, 1.5, 1.8, 2.1, 2.4, 3.0, 4.2, 6.0, 8.4, 11.8, 16.5)
FPM3 = (16.5, 23.1, 32.3)
FPM14 = FPM12 + FPM3[1:]
KW = (0.5, 0.7, 1.0, 1.4, 2.0, 2.8, 4.0)
WS = (0.0, 0.045, 0.1, 0.2, 0.3, 0.45)
AX = 4
MARK = 1e-9
META = ('A_FINE', 'LNPI', 'D2', 'SQ', 'synD2', 'eta', 'wr', 'KW', 'WS')
ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb4_join.py')), 'run from the repository root'
OUT = dict(join674='data/dr4_wb4_join_674.txt', join730='data/dr4_wb4_join_730.txt',
           list='data/dr4_wb4_tables_list.txt')
SHA_LIST = 'data/dr4_wb4_tables.sha256'
LINES, CHK = [], []


def files(tag, p):
    return f'data/stage9i_tables_t3{tag}_{p}_BE.npz', f'data/stage9i_lpp_t3{tag}_{p}_BE.npy'


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def p(s=''):
    LINES.append(s)
    print(s, flush=True)


def chk(name, ok, txt):
    CHK.append((name, bool(ok)))
    p(f'CHECK {name}: {txt} -> {"PASS" if ok else "FAIL"}')


def cmp(a, b):
    """largest |a - b| over cells finite in both, and whether the NaN cells are the same"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    assert a.shape == b.shape, (a.shape, b.shape)
    na, nb = np.isnan(a), np.isnan(b)
    same = bool(np.array_equal(na, nb))
    fin = ~na & ~nb
    d = float(np.max(np.abs(a[fin] - b[fin]))) if fin.any() else 0.0
    return d, same


def probs(m):
    """m: one (amplitude, stratum) block (..., bins, v, angle) -> (largest |sum - 1|, partial-NaN bins, rows all NaN)"""
    m = np.asarray(m, float)
    sh = m.shape
    x = m.reshape(-1, sh[-2]*sh[-1])
    bad = np.isnan(x)
    partial = int(np.sum(bad.any(axis=1) & ~bad.all(axis=1)))
    ok = ~bad.any(axis=1)
    s = np.exp(x[ok]).sum(axis=1)
    return (float(np.max(np.abs(s - 1.0))) if ok.any() else 0.0), partial, int(np.sum(bad.all(axis=1)))


def same(a, b):
    a, b = np.asarray(a), np.asarray(b)
    if a.dtype != b.dtype or a.shape != b.shape:
        return False
    if a.dtype.kind in 'fc':
        return bool(np.array_equal(a, b, equal_nan=True))
    return bool(np.array_equal(a, b))


def write_record(name):
    path = OUT[name]
    if os.path.exists(path):
        sys.exit(f'{path} exists; nothing is overwritten')
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    print(f'written {path}', flush=True)


def head(title):
    p(title)
    p(f'program calcs/dr4_wb4_join.py SHA-256 {sha(os.path.join(ROOT, "calcs", "dr4_wb4_join.py"))}; run '
      + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC'))
    p('axis order (lpp): amplitude, stratum, f_c, far-star, noise factor (4), companion scale (5), spread, second width '
      '(7), bin, v, angle; STD and SYN: the first eight')
    p(f'grid: noise factor {list(FPM14)}; companion scale {list(KW)}; second width {list(WS)} km/s; mark {MARK:g}')


def ext_ready(h, p_):
    tX = f'wb4xq{h}w20rnp{p_}'
    con = f'data/dr4_wb4_tables_x_console_{tX}.txt'
    rec = f'data/dr4_wb4_tables_x_check_{h}_{p_}.txt'
    if not (os.path.isfile(con) and os.path.isfile(rec) and all(os.path.isfile(f) for f in files(tX, p_))):
        return False, 'console, check record or table files absent'
    c = open(con, encoding='utf-8', errors='replace').read()
    r = [ln for ln in open(rec, encoding='utf-8').read().splitlines() if ln.strip()]
    ok = f'STAMP {tX}: all PASS' in c and bool(r) and r[-1] == f'CHECK {tX}: all checks PASS'
    return ok, f'stamp line {f"STAMP {tX}: all PASS" in c}; check record last line {r[-1:]}'


def ix(a, k):
    """index tuple: k on the factor axis of an array whose first axes are (amplitude, stratum, ...)"""
    return (slice(None),) * AX + (k,)


def join_pop(h, p_):
    tS, tX, tN = f'wb3q{h}w20rnp{p_}', f'wb4xq{h}w20rnp{p_}', f'wb4q{h}w20rnp{p_}'
    (zS_, lS_), (zX_, lX_), (zN_, lN_) = (files(t, p_) for t in (tS, tX, tN))
    for f_ in (zN_, lN_, lN_ + '.partial', zN_ + '.partial.npz'):
        if os.path.exists(f_):
            sys.exit(f'{f_} exists; nothing is overwritten')
    zS, zX = (np.load(f_, allow_pickle=True) for f_ in (zS_, zX_))
    meq = {k: same(zS[k], zX[k]) for k in META}
    fS, fX = tuple(float(x) for x in zS['FPM']), tuple(float(x) for x in zX['FPM'])
    chk(f'meta-{tN}', all(meq.values()) and set(zS.files) == set(zX.files) and fS == FPM12 and fX == FPM3
        and tuple(zS['KW']) == KW and tuple(zS['WS']) == WS,
        f'{tS} and {tX}: {meq}; keys alike {set(zS.files) == set(zX.files)}; FPM {list(fS)} / {list(fX)}')
    S, X = (np.load(f_, mmap_mode='r') for f_ in (lS_, lX_))
    ok = (S.shape[AX] == 12 and X.shape[AX] == 3 and S.shape[:AX] == X.shape[:AX] and S.shape[AX + 1:] == X.shape[AX + 1:]
          and S.shape[5] == 7 and S.shape[7] == 6 and zS['STD'].shape[AX] == 12 and zX['STD'].shape[AX] == 3
          and zS['SYN'].shape[AX] == 12 and zX['SYN'].shape[AX] == 3)
    chk(f'shapes-{tN}', ok, f'lpp {S.shape} / {X.shape}; STD {zS["STD"].shape} / {zX["STD"].shape}; SYN '
        f'{zS["SYN"].shape} / {zX["SYN"].shape} (factor axis {AX}: 12 and 3)')
    if not ok:
        return
    shape = S.shape[:AX] + (14,) + S.shape[AX + 1:]
    tmp = lN_ + '.partial'
    N = np.lib.format.open_memmap(tmp, mode='w+', dtype=np.float64, shape=shape)
    dO, sO = 0.0, True
    for i in range(S.shape[0]):
        for q in range(S.shape[1]):
            s_ = np.asarray(S[i, q], dtype=np.float64)
            x_ = np.asarray(X[i, q], dtype=np.float64)
            blk = np.concatenate([s_, x_[ix(x_, slice(1, 3))[2:]]], axis=AX - 2)
            d, s = cmp(x_[ix(x_, 0)[2:]], s_[ix(s_, 11)[2:]])
            dO, sO = max(dO, d), sO and s
            N[i, q] = blk
            del blk, s_, x_
    N.flush()
    del N
    chk(f'overlap-lpp-{tN}', dO <= MARK and sO, f'{tX} at 16.5 against {tS} at 16.5 (lpp): largest |difference| '
        f'{dO:.3e}; NaN alike {sO}')
    if os.path.exists(lN_):
        sys.exit(f'{lN_} appeared meanwhile')
    os.replace(tmp, lN_)
    out = {k: zS[k] for k in zS.files if k not in ('STD', 'SYN', 'FPM')}
    for k in ('STD', 'SYN'):
        a, x = np.asarray(zS[k]), np.asarray(zX[k])
        d, s = cmp(x[ix(x, 0)], a[ix(a, 11)])
        chk(f'overlap-{k}-{tN}', d <= MARK and s, f'{tX} at 16.5 against {tS} at 16.5 ({k}): largest |difference| '
            f'{d:.3e}; NaN alike {s}')
        out[k] = np.concatenate([a, x[ix(x, slice(1, 3))]], axis=AX)
    out['FPM'] = np.array(FPM14)
    tmpz = zN_ + '.partial.npz'
    np.savez(tmpz, **out)
    if os.path.exists(zN_):
        sys.exit(f'{zN_} appeared meanwhile')
    os.replace(tmpz, zN_)
    # read back
    N = np.load(lN_, mmap_mode='r')
    d12, s12, d2, s2, pmax, partial, allnan = 0.0, True, 0.0, True, 0.0, 0, 0
    for i in range(S.shape[0]):
        for q in range(S.shape[1]):
            n_ = np.asarray(N[i, q], dtype=np.float64)
            s_ = np.asarray(S[i, q], dtype=np.float64)
            x_ = np.asarray(X[i, q], dtype=np.float64)
            d, s = cmp(n_[ix(n_, slice(0, 12))[2:]], s_); d12, s12 = max(d12, d), s12 and s
            d, s = cmp(n_[ix(n_, slice(12, 14))[2:]], x_[ix(x_, slice(1, 3))[2:]]); d2, s2 = max(d2, d), s2 and s
            pm, pa, an = probs(n_)
            pmax, partial, allnan = max(pmax, pm), partial + pa, allnan + an
            del n_, s_, x_
    chk(f'first12-{tN}', d12 == 0.0 and s12, f'written lpp, factor index 0..11 against {tS}: largest |difference| '
        f'{d12:.3e} (must be 0); NaN alike {s12}')
    chk(f'last2-{tN}', d2 == 0.0 and s2, f'written lpp, factor index 12, 13 against {tX} index 1, 2 (23.1, 32.3): '
        f'largest |difference| {d2:.3e} (must be 0); NaN alike {s2}')
    chk(f'probs-{tN}', pmax <= MARK and partial == 0, f'exp(lpp) sums to 1 over (v, angle): largest |sum - 1| '
        f'{pmax:.3e}; bins partly NaN {partial}; bins all NaN {allnan}')
    with np.load(zN_, allow_pickle=True) as z:
        mw = {k: same(z[k], zS[k]) for k in META}
        st = {}
        for k in ('STD', 'SYN'):
            a, x, m = np.asarray(zS[k]), np.asarray(zX[k]), np.asarray(z[k])
            da, sa = cmp(m[ix(m, slice(0, 12))], a)
            dx, sx = cmp(m[ix(m, slice(12, 14))], x[ix(x, slice(1, 3))])
            st[k] = (da, dx, sa and sx)
        ok = (all(mw.values()) and tuple(float(x) for x in z['FPM']) == FPM14 and tuple(z['KW']) == KW
              and tuple(z['WS']) == WS and set(z.files) == set(zS.files)
              and all(v[0] == 0.0 and v[1] == 0.0 and v[2] for v in st.values())
              and all(z[k].shape == zS[k].shape[:AX] + (14,) + zS[k].shape[AX + 1:] for k in ('STD', 'SYN'))
              and tuple(np.load(lN_, mmap_mode='r').shape) == shape)
    chk(f'written-{tN}', ok, f'{zN_}: arrays equal to {tS}\'s {mw}; FPM 14 nodes, KW, WS stored; STD / SYN (first 12 '
        f'against {tS}, last 2 against {tX}; |difference|, |difference|, NaN alike) {st}; lpp shape {shape}')
    for z in (zS, zX):
        z.close()
    del N, S, X
    p(f'  {lN_} SHA-256 {sha(lN_)}; {zN_} SHA-256 {sha(zN_)}')


def last_pass(path):
    if not os.path.isfile(path):
        return False
    t = [ln for ln in open(path, encoding='utf-8').read().splitlines() if ln.strip()]
    return bool(t) and t[-1].startswith('VERDICT: PASS')


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else ''
    if mode not in OUT:
        sys.exit('usage: py -X utf8 calcs/dr4_wb4_join.py join674 | join730 | list')
    if os.path.exists(OUT[mode]):
        sys.exit(f'{OUT[mode]} exists; nothing is overwritten')
    t0 = time.time()
    if mode in ('join674', 'join730'):
        h = mode[4:]
        rd = [(p_,) + ext_ready(h, p_) for p_ in POPS]
        if not all(x[1] for x in rd):
            sys.exit(f'{mode} refuses: an extension is not complete: ' + '; '.join(f'{p_}: {w}' for p_, ok, w in rd if not ok))
        need = sum(os.path.getsize(files(f'wb3q{h}w20rnp{p_}', p_)[1]) * 14 / 12 for p_ in POPS) + 8e9
        free = shutil.disk_usage(ROOT).free
        if free < need:
            sys.exit(f'{mode} refuses: {free/1e9:.1f} GB free on the drive of the repository, {need/1e9:.1f} GB needed')
        head(f'WB4 TABLES, H0 {h[:2]}.{h[2:]}: MERGED FROM wb3q{h} (factor 0.9 ... 16.5) AND wb4xq{h} (23.1, 32.3) '
             f'UNDER wb4q{h}w20rnp<P>')
        p(f'free on the drive {free/1e9:.1f} GB; needed {need/1e9:.1f} GB')
        for p_, _, w in rd:
            p(f'  extension, population {p_}: complete ({w})')
        for p_ in POPS:
            join_pop(h, p_)
    else:
        head('WB4 TABLES: THE SHA-256 LIST OF THE TWELVE TABLES (both H0, six populations)')
        ok = last_pass(OUT['join674']) and last_pass(OUT['join730'])
        chk('records', ok, f'{OUT["join674"]} and {OUT["join730"]} end in VERDICT: PASS')
        if ok:
            if os.path.exists(SHA_LIST):
                sys.exit(f'{SHA_LIST} exists; nothing is overwritten')
            fl = [f for h in (674, 730) for p_ in POPS for f in files(f'wb4q{h}w20rnp{p_}', p_)]
            txt = ''.join(f'{sha(f)}  {f}\n' for f in fl)
            with open(SHA_LIST, 'w', encoding='utf-8', newline='\n') as f:
                f.write(txt)
            p(f'{SHA_LIST}: {len(fl)} files; its SHA-256 {sha(SHA_LIST)}')
    n_ok = sum(ok for _, ok in CHK)
    p(f'checks: {n_ok} of {len(CHK)} PASS; run time {time.time() - t0:.0f} s')
    p(f'VERDICT: {"PASS" if CHK and n_ok == len(CHK) else "FAIL"}')
    write_record(mode)
    sys.exit(0 if CHK and n_ok == len(CHK) else 1)


if __name__ == '__main__':
    main()
