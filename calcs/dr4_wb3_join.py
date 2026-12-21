# -*- coding: utf-8 -*-
"""
WB3: the tables of the decision program calcs/dr4_wb3_decide.py, under the tag wb3q<H>w20rnp<P> (weight 0.20, nested
rho, the six populations P = 31, 101, 202, 303, 404, 505). Axis order of every log-probability array (.npy) and of the
arrays STD and SYN of the .npz, checked by shape: (amplitude, stratum, f_c, far-star, noise factor, COMPANION SCALE (axis
5), spread, SECOND WIDTH (axis 7)[, bin, v, angle]).

  join674   H0 67.4: MERGED per population from three stored sets, never edited (read with mmap):
              wb1q674w20rnp<P>  companion scale 0.25 ... 1.4 (six nodes) x widths 0, 0.045, 0.1, 0.2: its scale nodes
                                0.5, 0.7, 1.0, 1.4 fill scale 0.5 ... 1.4 at widths 0 ... 0.2
              wb2xq674w20rnp<P> scale 1.4, 2.0, 2.8, 4.0 x widths 0 ... 0.2: its nodes 2.0, 2.8, 4.0 fill those
                                (its node 1.4 is a check against the first set)
              wb2yq674w20rnp<P> all seven scale nodes x widths 0.2, 0.3, 0.45: its widths 0.3 and 0.45 fill those (its
                                width 0.2 is a check against the merged slice)
            written as data/stage9i_tables_t3wb3q674w20rnp<P>_<P>_BE.npz (the first set's keys, STD and SYN merged the
            same way, plus KW and WS) and data/stage9i_lpp_t3wb3q674w20rnp<P>_<P>_BE.npy. Refuses to start unless the
            six consoles of the wb2y builder end with its 'saved:' line, both its files exist for every population, and
            no process of that builder is alive (checked by the caller; this program reads the consoles and files).
  check730  H0 73.0: the tables wb3q730w20rnp<P> built in full by calcs/dr4_wb3_tables.py are CHECKED, not joined: KW
            stored and equal to KW3, WS equal to WS3 where stored, axis lengths, the sub-grid scale 0.5 ... 1.4 x widths
            0 ... 0.2 against the stored wb1q730w20rnp<P>, probabilities summing to 1, metadata equal.
  list      the SHA-256 list data/dr4_wb3_tables.sha256 of the 24 files (both H0, six populations, .npz and .npy),
            written only when the records of join674 and check730 end in PASS. The decision program reads this list in
            place of the queue-log gate.
Checks (marks fixed here, before any run): every slice taken from a source equals that source to 1e-9 (absolute, on the
written file, read back) with the same NaN cells; every overlap (scale 1.4 of the second set, width 0.2 of the third)
equals the merged value to 1e-9 with the same NaN cells; every bin of every row either all NaN or none; probabilities
exp(lpp) summing to 1 within 1e-9 over (v, angle) in every row, stratum and bin; the metadata (amplitude nodes, priors,
pair counts, noise factors, spreads, eta, wr) equal across sources. Records data/dr4_wb3_join_674.txt,
data/dr4_wb3_join_check730.txt, data/dr4_wb3_tables_list.txt; nothing is overwritten.
Run from the repository root: py -X utf8 calcs/dr4_wb3_join.py join674 | check730 | list
"""
import sys
import os
sys.dont_write_bytecode = True
import datetime
import hashlib
import time
import numpy as np

KW3 = '0.5,0.7,1.0,1.4,2.0,2.8,4.0'
WS3 = '0.0,0.045,0.10,0.20,0.30,0.45'
KW = tuple(float(x) for x in KW3.split(','))
WS = tuple(float(x) for x in WS3.split(','))
POPS = (31, 101, 202, 303, 404, 505)
KW_OLD = (0.25, 0.35, 0.5, 0.7, 1.0, 1.4)
WS_OLD = (0.0, 0.045, 0.10, 0.20)
KW_X = (1.4, 2.0, 2.8, 4.0)
WS_Y = (0.20, 0.30, 0.45)
MARK = 1e-9
META = ('A_FINE', 'LNPI', 'D2', 'FPM', 'SQ', 'synD2')
ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb3_join.py')), 'run from the repository root'
OUT = dict(join674='data/dr4_wb3_join_674.txt', check730='data/dr4_wb3_join_check730.txt',
           list='data/dr4_wb3_tables_list.txt')
SHA_LIST = 'data/dr4_wb3_tables.sha256'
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


def idx(grid, vals):
    g = [round(x, 9) for x in grid]
    return [g.index(round(v, 9)) for v in vals]


def cmp(a, b):
    """largest |a - b| over cells finite in both, and whether the NaN cells are the same"""
    a, b = np.asarray(a, float), np.asarray(b, float)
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


def write_record(name):
    path = OUT[name]
    if os.path.exists(path):
        sys.exit(f'{path} exists; nothing is overwritten')
    with open(path, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    print(f'written {path}', flush=True)


def head(title):
    p(title)
    p(f'program calcs/dr4_wb3_join.py SHA-256 {sha(os.path.join(ROOT, "calcs", "dr4_wb3_join.py"))}; run '
      + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC'))
    p('axis order (lpp): amplitude, stratum, f_c, far-star, noise factor, companion scale (5), spread, second width (7), '
      'bin, v, angle; STD and SYN: the first eight')
    p(f'grid: companion scale {list(KW)}; second width {list(WS)} km/s; mark {MARK:g}')


def builder_done(p_):
    """the wb2y builder's console ends with its 'saved:' line and both its files exist"""
    c = f'data/dr4_wb2_look_tables_console_wb2yq674w20rnp{p_}.txt'
    if not os.path.isfile(c):
        return False, 'console absent'
    last = [ln for ln in open(c, encoding='utf-8', errors='replace').read().splitlines() if ln.strip()][-1:]
    want = f'saved: data/stage9i_finealpha_t3wb2yq674w20rnp{p_}.txt'
    ok = last == [want] and all(os.path.isfile(f) for f in files(f'wb2yq674w20rnp{p_}', p_))
    return ok, f'last line {last[:1]}'


def meta_equal(zs, keys=META):
    bad = []
    for k in keys:
        v0 = np.asarray(zs[0][k])
        for z in zs[1:]:
            if not np.array_equal(v0, np.asarray(z[k])):
                bad.append(k)
    e = {(float(z['eta']), float(z['wr'])) for z in zs}
    return (not bad and e == {(1.05, 0.2)}), f'keys differing {sorted(set(bad))}; (eta, wr) {sorted(e)}'


def join_pop(p_):
    tS, tX, tY, tN = (f'wb1q674w20rnp{p_}', f'wb2xq674w20rnp{p_}', f'wb2yq674w20rnp{p_}', f'wb3q674w20rnp{p_}')
    (zS_, lS_), (zX_, lX_), (zY_, lY_), (zN_, lN_) = (files(t, p_) for t in (tS, tX, tY, tN))
    for f_ in (zN_, lN_):
        if os.path.exists(f_):
            sys.exit(f'{f_} exists; nothing is overwritten')
    zS, zX, zY = (np.load(f_, allow_pickle=True) for f_ in (zS_, zX_, zY_))
    ok, why = meta_equal([zS, zX, zY])
    chk(f'meta-{tN}', ok, f'{tS}, {tX}, {tY}: amplitude nodes, priors, pair counts, noise factors, spreads, eta / wr equal ({why})')
    S, X, Y = (np.load(f_, mmap_mode='r') for f_ in (lS_, lX_, lY_))
    shp = (S.shape[5], S.shape[7], X.shape[5], X.shape[7], Y.shape[5], Y.shape[7])
    ok = (shp == (6, 4, 4, 4, 7, 3) and S.shape[:5] == X.shape[:5] == Y.shape[:5] and S.shape[8:] == X.shape[8:] == Y.shape[8:]
          and zS['STD'].shape[5] == 6 and zX['STD'].shape[5] == 4 and zY['STD'].shape[5] == 7 and zY['STD'].shape[7] == 3)
    chk(f'shapes-{tN}', ok, f'(scale, width) nodes of the three sources {shp} (need (6, 4, 4, 4, 7, 3)); lpp {S.shape} / {X.shape} / {Y.shape}')
    if not ok:
        return
    kS, kX = idx(KW_OLD, KW[:4]), idx(KW_X, KW[4:])            # scale nodes taken from the first and second sets
    kX14, kS14 = idx(KW_X, (1.4,))[0], idx(KW_OLD, (1.4,))[0]
    wY, wY02 = idx(WS_Y, WS[4:]), idx(WS_Y, (0.20,))[0]
    shape = S.shape[:5] + (len(KW),) + S.shape[6:7] + (len(WS),) + S.shape[8:]
    tmp = lN_ + '.partial'
    N = np.lib.format.open_memmap(tmp, mode='w+', dtype=np.float64, shape=shape)
    for i in range(S.shape[0]):
        for q in range(S.shape[1]):
            blk = np.empty(shape[2:], dtype=np.float64)
            s_ = np.asarray(S[i, q], dtype=np.float64)
            x_ = np.asarray(X[i, q], dtype=np.float64)
            y_ = np.asarray(Y[i, q], dtype=np.float64)
            blk[:, :, :, 0:4, :, 0:4] = s_[:, :, :, kS][:, :, :, :, :, 0:4]
            blk[:, :, :, 4:7, :, 0:4] = x_[:, :, :, kX][:, :, :, :, :, 0:4]
            blk[:, :, :, :, :, 4:6] = y_[:, :, :, :, :, wY]
            N[i, q] = blk
            del blk, s_, x_, y_
    N.flush()
    del N
    os.replace(tmp, lN_) if not os.path.exists(lN_) else sys.exit(f'{lN_} appeared meanwhile')
    # the npz: the first set's keys; STD and SYN merged the same way (axes 5 and 7); KW and WS stored
    out = {k: zS[k] for k in zS.files if k not in ('STD', 'SYN')}
    for k in ('STD', 'SYN'):
        a, x, y = np.asarray(zS[k]), np.asarray(zX[k]), np.asarray(zY[k])
        m = np.empty(a.shape[:5] + (len(KW),) + a.shape[6:7] + (len(WS),), dtype=a.dtype)
        m[:, :, :, :, :, 0:4, :, 0:4] = a[:, :, :, :, :, kS][..., 0:4]
        m[:, :, :, :, :, 4:7, :, 0:4] = x[:, :, :, :, :, kX][..., 0:4]
        m[..., 4:6] = y[..., wY]
        d1, s1 = cmp(x[:, :, :, :, :, kX14][..., 0:4], a[:, :, :, :, :, kS14][..., 0:4])
        d2, s2 = cmp(y[..., wY02], m[..., 3])
        chk(f'{k}-overlap-{tN}', d1 <= MARK and d2 <= MARK and s1 and s2,
            f'{k}: second set at scale 1.4 against the first {d1:.2e}, third set at width 0.2 against the merged {d2:.2e}; NaN alike {s1 and s2}')
        out[k] = m
    out['KW'] = np.array(KW)
    out['WS'] = np.array(WS)
    tmpz = zN_ + '.partial.npz'
    np.savez(tmpz, **out)
    os.replace(tmpz, zN_) if not os.path.exists(zN_) else sys.exit(f'{zN_} appeared meanwhile')
    for z in (zS, zX, zY):
        z.close()
    # read back and check against every source
    N = np.load(lN_, mmap_mode='r')
    dS = dX = dY = dX14 = dY02 = 0.0
    nanS = nanX = nanY = nan14 = nan02 = True
    pmax, partial, allnan = 0.0, 0, 0
    for i in range(S.shape[0]):
        for q in range(S.shape[1]):
            n_ = np.asarray(N[i, q], dtype=np.float64)
            s_ = np.asarray(S[i, q], dtype=np.float64)
            x_ = np.asarray(X[i, q], dtype=np.float64)
            y_ = np.asarray(Y[i, q], dtype=np.float64)
            d, s = cmp(n_[:, :, :, 0:4, :, 0:4], s_[:, :, :, kS][:, :, :, :, :, 0:4]); dS, nanS = max(dS, d), nanS and s
            d, s = cmp(n_[:, :, :, 4:7, :, 0:4], x_[:, :, :, kX][:, :, :, :, :, 0:4]); dX, nanX = max(dX, d), nanX and s
            d, s = cmp(n_[:, :, :, :, :, 4:6], y_[:, :, :, :, :, wY]); dY, nanY = max(dY, d), nanY and s
            d, s = cmp(x_[:, :, :, kX14, :, :], s_[:, :, :, kS14, :, :]); dX14, nan14 = max(dX14, d), nan14 and s
            d, s = cmp(y_[:, :, :, :, :, wY02], n_[:, :, :, :, :, 3]); dY02, nan02 = max(dY02, d), nan02 and s
            pm, pa, an = probs(n_)
            pmax, partial, allnan = max(pmax, pm), partial + pa, allnan + an
            del n_, s_, x_, y_
    chk(f'slice-first-{tN}', dS <= MARK and nanS, f'scale 0.5-1.4 x widths 0-0.2 against {tS}: largest |difference| {dS:.2e}; NaN alike {nanS}')
    chk(f'slice-second-{tN}', dX <= MARK and nanX, f'scale 2.0-4.0 x widths 0-0.2 against {tX}: largest |difference| {dX:.2e}; NaN alike {nanX}')
    chk(f'slice-third-{tN}', dY <= MARK and nanY, f'all scales x widths 0.3, 0.45 against {tY}: largest |difference| {dY:.2e}; NaN alike {nanY}')
    chk(f'overlap-1.4-{tN}', dX14 <= MARK and nan14, f'{tX} at scale 1.4 against {tS} at 1.4 (every width): {dX14:.2e}; NaN alike {nan14}')
    chk(f'overlap-0.2-{tN}', dY02 <= MARK and nan02, f'{tY} at width 0.2 against the merged slice at 0.2 (seven scale nodes): {dY02:.2e}; NaN alike {nan02}')
    chk(f'probs-{tN}', pmax <= MARK and partial == 0, f'exp(lpp) sums to 1 over (v, angle): largest |sum - 1| {pmax:.2e}; '
        f'bins partly NaN {partial}; bins all NaN {allnan}')
    with np.load(zN_, allow_pickle=True) as z:
        ok = (tuple(z['KW']) == KW and tuple(z['WS']) == WS and z['STD'].shape[5] == 7 and z['STD'].shape[7] == 6
              and tuple(np.load(lN_, mmap_mode='r').shape) == shape)
    chk(f'written-{tN}', ok, f'{zN_}: KW {list(KW)}, WS {list(WS)} stored; STD (scale, width) nodes (7, 6); lpp shape {shape}')
    p(f'  {lN_} SHA-256 {sha(lN_)}; {zN_} SHA-256 {sha(zN_)}')


def check_pop730(p_):
    tN, tS = f'wb3q730w20rnp{p_}', f'wb1q730w20rnp{p_}'
    (zN_, lN_), (zS_, lS_) = files(tN, p_), files(tS, p_)
    if not all(os.path.isfile(f) for f in (zN_, lN_)):
        chk(f'present-{tN}', False, f'{zN_} / {lN_} absent')
        return
    zN, zS = np.load(zN_, allow_pickle=True), np.load(zS_, allow_pickle=True)
    ok, why = meta_equal([zS, zN])
    chk(f'meta-{tN}', ok, f'against {tS}: {why}')
    kw_ok = 'KW' in zN.files and len(zN['KW']) == len(KW) and np.allclose(zN['KW'], KW, atol=1e-12, rtol=0)
    ws_ok = 'WS' not in zN.files or (len(zN['WS']) == len(WS) and np.allclose(zN['WS'], WS, atol=1e-12, rtol=0))
    chk(f'kw-{tN}', kw_ok and ws_ok, f'KW stored {list(zN["KW"]) if "KW" in zN.files else "ABSENT"} (need {list(KW)}); WS '
        f'{list(zN["WS"]) if "WS" in zN.files else "not stored (axis length checked)"}')
    N, S = np.load(lN_, mmap_mode='r'), np.load(lS_, mmap_mode='r')
    ok = (N.shape[5] == 7 and N.shape[7] == 6 and N.shape[:5] == S.shape[:5] and N.shape[8:] == S.shape[8:]
          and zN['STD'].shape[5] == 7 and zN['STD'].shape[7] == 6)
    chk(f'shape-{tN}', ok, f'lpp {N.shape}, stored {S.shape}; STD {zN["STD"].shape}')
    if not ok:
        return
    kS = idx(KW_OLD, KW[:4])
    d0, s0, pmax, partial = 0.0, True, 0.0, 0
    for i in range(N.shape[0]):
        for q in range(N.shape[1]):
            n_ = np.asarray(N[i, q], dtype=np.float64)
            s_ = np.asarray(S[i, q], dtype=np.float64)
            d, s = cmp(n_[:, :, :, 0:4, :, 0:4], s_[:, :, :, kS][:, :, :, :, :, 0:4])
            d0, s0 = max(d0, d), s0 and s
            pm, pa, _ = probs(n_)
            pmax, partial = max(pmax, pm), partial + pa
            del n_, s_
    chk(f'subgrid-{tN}', d0 <= MARK and s0, f'scale 0.5-1.4 x widths 0-0.2 against {tS}: largest |difference| {d0:.2e}; NaN alike {s0}')
    chk(f'probs-{tN}', pmax <= MARK and partial == 0, f'largest |sum - 1| {pmax:.2e}; bins partly NaN {partial}')
    p(f'  {lN_} SHA-256 {sha(lN_)}; {zN_} SHA-256 {sha(zN_)}')


def last_pass(path):
    if not os.path.isfile(path):
        return False
    t = [ln for ln in open(path, encoding='utf-8').read().splitlines() if ln.strip()]
    return bool(t) and t[-1].startswith('VERDICT: PASS')


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else ''
    if mode not in OUT:
        sys.exit('usage: py -X utf8 calcs/dr4_wb3_join.py join674 | check730 | list')
    if os.path.exists(OUT[mode]):
        sys.exit(f'{OUT[mode]} exists; nothing is overwritten')
    t0 = time.time()
    if mode == 'join674':
        bd = [(p_,) + builder_done(p_) for p_ in POPS]
        if not all(x[1] for x in bd):
            sys.exit('join674 refuses: the wb2y builder is not complete: ' + '; '.join(f'{p_}: {w}' for p_, ok, w in bd if not ok))
        head('WB3 TABLES, H0 67.4: MERGED FROM THREE STORED SETS (wb1q, wb2xq, wb2yq) UNDER wb3q674w20rnp<P>')
        for p_, _, w in bd:
            p(f'  wb2y builder, population {p_}: complete ({w})')
        for p_ in POPS:
            join_pop(p_)
    elif mode == 'check730':
        head('WB3 TABLES, H0 73.0: THE BUILT TABLES wb3q730w20rnp<P> CHECKED (not joined)')
        for p_ in POPS:
            check_pop730(p_)
    else:
        head('WB3 TABLES: THE SHA-256 LIST OF THE TWELVE TABLES (both H0, six populations)')
        ok = last_pass(OUT['join674']) and last_pass(OUT['check730'])
        chk('records', ok, f'{OUT["join674"]} and {OUT["check730"]} end in VERDICT: PASS')
        if ok:
            if os.path.exists(SHA_LIST):
                sys.exit(f'{SHA_LIST} exists; nothing is overwritten')
            fl = [f for h in (674, 730) for p_ in POPS for f in files(f'wb3q{h}w20rnp{p_}', p_)]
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
