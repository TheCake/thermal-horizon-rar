# -*- coding: utf-8 -*-
"""
STEP L OF THE OPEN READ (DR4-OPEN-READ.md, "Step L: a law"): what the law predicts for the quantity of step R
(the median of ln v~ per separation bin, relative to the close bin), read from the existing model tables of WB5.

Tables: H0 67.4, eccentricity weight 0.20, the half that the reading "H0 674 A->B" fits with. That reading uses
D.DIRS[0][3] = 'B' (calcs/dr4_wb1_power_full.py:766 DIRS = ((0, 'A->B', 'A', 'B'), ...); calcs/dr4_wb5_look.py:147-148
half = D.DIRS[d][3]; tabs = R5.tabs_of(cfg, h, r, half)), and half B is the average of populations (101, 303, 505)
(calcs/dr4_wb1_power_full.py:93 HALF_B6), averaged as probabilities per cell (avg_runs, dr4_wb1_power_full.py:366-399,
called by dr4_wb4_decide.py:643). File names: data/stage9i_lpp_t3wb4q674w20rnp{p}_{p}_BE.npy (data/dr4_wb4_tables.sha256).

Nodes: the joint best nodes printed in data/dr4_wb5_look.txt for "H0 674 A->B" (Newton and the law, all bins). Every
axis of the table has a printed best node (profile fit, a maximum over the grid: dr4_wb4_decide.py:1182 profile_fit);
none is marginalised. Bin 0 is read at the close companion share fc_c, bins 1-3 at the wide share fc_w
(dr4_wb5_look.py:161).

No sky data are read except the cell counts of data/dr4_wb5_data_all.npz (key 'counts' only), used as weights for the
pooled strata and for the check against the look's expected counts.

The frozen programs are not imported (importing dr4_wb1_power_full runs os.chdir through stage4qi_read, its L216, and
dr4_wb4_decide installs gates at import): the small pieces used are copied with their source named.
Reader 1: numpy memory map, direct index on the eleven axes. Reader 2: raw seek in the .npy file at the row offset
computed as the look computes it (np.ravel_multi_index over the first seven axes, then reshape (4, 20, 6)), averaged
with a verbatim copy of avg_runs' arithmetic. The two must agree.

Run: py -X utf8 calcs/dr4_wx_law.py [--force]
Writes: data/dr4_wx_law.txt (refused if it exists, unless --force).
"""
import os
import sys
import hashlib
import datetime
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, 'data')
OUT = os.path.join(DATA, 'dr4_wx_law.txt')
LOOK = os.path.join(DATA, 'dr4_wb5_look.txt')
COUNTS = os.path.join(DATA, 'dr4_wb5_data_all.npz')
TLIST = os.path.join(DATA, 'dr4_wb4_tables.sha256')
POPS = (101, 303, 505)                       # half B: calcs/dr4_wb1_power_full.py:93 HALF_B6
TAG = 't3wb4q674w20rnp{p}_{p}_BE'

# copied: calcs/dr4_t3_loader.py:44-45 (cell edges of the scaled velocity; separation bins in kAU)
SBINS = [(0.2, 2), (2, 6), (6, 20), (20, 50)]
VE = np.logspace(np.log10(0.02), np.log10(6.0), 21)
# copied: calcs/dr4_wb1_power_full.py:96 (wrapper order, NOT sorted) and dr4_wb4_decide.py:199-200
FC_FINE = (0.0, 0.10, 0.20, 0.35, 0.50, 0.70, 0.05, 0.15, 0.25, 0.30, 0.40, 0.45)
FF_VALUES = (0.05, 0.10)
SQ_VALUES = (0.0, 0.1, 0.2, 0.3)
CLEAN = (0, 1)
AMPS = (0.0, 0.8, 1.0)
V_FAST = 1.7

LINES = []
FAILS = []


def say(s=''):
    assert '\u2014' not in s and '\u2013' not in s
    s.encode('ascii')
    LINES.append(s)
    print(s, flush=True)


def check(name, ok, detail):
    say(f'check {name}: {"PASS" if ok else "FAIL"}: {detail}')
    if not ok:
        FAILS.append(name)


def sha_file(p, bs=1 << 24):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        while True:
            b = f.read(bs)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def rel(p):
    return os.path.relpath(p, ROOT).replace('\\', '/')


# ------------------------------------------------------------------ nodes from the look's record
def parse_nodes():
    txt = open(LOOK, encoding='utf-8').read()
    out = {}
    for nm in ('Newton', 'law'):
        m = re.search(r'H0 674 A->B ' + nm + r'\s+all bins: (.*)', txt)
        line = m.group(1)
        g = lambda k: float(re.search(r'(?:^|; )' + k + r' ([0-9.]+)', line).group(1))
        nd = dict(w=g('w'), fc_c=g('fc_c'), fc_w=g('fc_w'), ff=g('ff'), kw=g('kw'), ws=g('ws'))
        for q in CLEAN:
            mq = re.search(rf'Q{q + 1} fpm ([0-9.]+) \[\d+\] sq ([0-9.]+)', line)
            nd[f'fpm{q}'], nd[f'sq{q}'] = float(mq.group(1)), float(mq.group(2))
        nd['line'] = line
        out[nm] = nd
    return out


def idx(grid, v):
    i = [k for k, x in enumerate(grid) if abs(float(x) - v) < 1e-9]
    assert len(i) == 1, (grid, v)
    return i[0]


# ------------------------------------------------------------------ readers
def npy_header(path):
    with open(path, 'rb') as f:
        ver = np.lib.format.read_magic(f)
        rd = {(1, 0): np.lib.format.read_array_header_1_0, (2, 0): np.lib.format.read_array_header_2_0}[ver]
        shape, fortran, dtype = rd(f)
        off = f.tell()
    return shape, fortran, dtype, off


def read1(lpp, ai, q, ic, iff, ifp, ikw, isq, iws):
    """reader 1: memory map, direct index -> (4 bins, 20, 6) ln p"""
    return np.array(lpp[ai, q, ic, iff, ifp, ikw, isq, iws], dtype=float)


def read2(path, hdr, ai, q, ic, iff, ifp, ikw, isq, iws):
    """reader 2: raw seek. Row as dr4_wb5_look.py:161-163 (ravel_multi_index over the first seven axes of the
    (amp, ...) block of one stratum, then (4, 20, 6)); the stratum block layout as dr4_wb4_decide.py:598-602."""
    shape, fortran, dtype, off = hdr
    assert not fortran and dtype == np.float64
    sh7 = (shape[0],) + tuple(shape[2:8])          # (A, FC, FF, FPM, KW, SQ, WS) for one stratum
    row = int(np.ravel_multi_index((ai, ic, iff, ifp, ikw, isq, iws), sh7))
    nrow = 4*20*6
    # flat element index of lpp[ai, q, ic, iff, ifp, ikw, isq, iws, 0, 0, 0]
    per_q = int(np.prod(shape[2:]))
    per_a = shape[1]*per_q
    inner = row - ai*int(np.prod(sh7[1:]))         # row within the amplitude block
    elem = ai*per_a + q*per_q + inner*nrow
    with open(path, 'rb') as f:
        f.seek(off + 8*elem)
        b = f.read(8*nrow)
    return np.frombuffer(b, dtype='<f8').reshape(4, 20, 6).astype(float)


def avg_runs_copy(ms):
    """verbatim arithmetic of calcs/dr4_wb1_power_full.py:378-387 (avg_runs) on a list of ln p arrays"""
    n = len(ms)
    mx = ms[0].copy()
    for m in ms[1:]:
        np.fmax(mx, m, out=mx)
    with np.errstate(invalid='ignore', over='ignore'):
        s = (1.0/n)*np.exp(ms[0] - mx)
        for m in ms[1:]:
            s = s + (1.0/n)*np.exp(m - mx)
        v = mx + np.log(s)
    v[np.isneginf(mx)] = -np.inf
    return v


# ------------------------------------------------------------------ percentiles
LNE = np.log(VE)


def pct(pv, p):
    """ln v~ at cumulative probability p, CDF linear in ln v~ within a cell"""
    C = np.concatenate([[0.0], np.cumsum(pv)])
    C = C/C[-1]
    i = int(np.searchsorted(C, p, side='left')) - 1
    i = min(max(i, 0), 19)
    while pv[i] <= 0 and i < 19:
        i += 1
    return LNE[i] + (p - C[i])/(C[i + 1] - C[i])*(LNE[i + 1] - LNE[i])


def share_above(pv, v):
    C = np.concatenate([[0.0], np.cumsum(pv)])
    C = C/C[-1]
    x = np.log(v)
    i = int(np.searchsorted(LNE, x, side='right')) - 1
    cdf = C[i] + (x - LNE[i])/(LNE[i + 1] - LNE[i])*(C[i + 1] - C[i])
    return 1.0 - cdf


def stats(pv):
    return dict(m=pct(pv, 0.5), p25=pct(pv, 0.25), p75=pct(pv, 0.75), p90=pct(pv, 0.90),
                fast=share_above(pv, V_FAST), first=pv[0]/pv.sum(), last=pv[-1]/pv.sum())


def main():
    force = '--force' in sys.argv[1:]
    if os.path.exists(OUT) and not force:
        sys.exit('dr4_wx_law: data/dr4_wx_law.txt exists; use --force to overwrite')
    t0 = datetime.datetime.now(datetime.timezone.utc)
    say('STEP L OF THE OPEN READ (DR4-OPEN-READ.md, "Step L: a law"): the law\'s prediction for the median of ln v~ per '
        'separation bin,')
    say('  read from the model tables of WB5 (H0 67.4, weight 0.20, half B = the tables of the reading H0 674 A->B).')
    say(f'program {rel(os.path.abspath(__file__))} sha256 {sha_file(os.path.abspath(__file__))}')
    say(f'started {t0.strftime("%Y-%m-%dT%H:%M:%SZ")} (UTC, read from the clock)')

    # tables and their published hashes
    pub = {}
    for ln in open(TLIST, encoding='utf-8'):
        if ln.strip():
            h, f = ln.split()
            pub[f] = h
    files = {p: os.path.join(DATA, f'stage9i_lpp_{TAG.format(p=p)}.npy') for p in POPS}
    npzs = {p: os.path.join(DATA, f'stage9i_tables_{TAG.format(p=p)}.npz') for p in POPS}
    for p in POPS:
        for f in (files[p], npzs[p]):
            h = sha_file(f)
            ok = pub.get(rel(f)) == h
            say(f'input {rel(f)} sha256 {h}')
            check(f'hash {os.path.basename(f)}', ok, 'equals the line of data/dr4_wb4_tables.sha256')
    for f in (LOOK, COUNTS):
        say(f'input {rel(f)} sha256 {sha_file(f)}')

    # grids from the table's own npz (all three must agree)
    grids = None
    for p in POPS:
        with np.load(npzs[p], allow_pickle=False) as z:
            g = dict(A=tuple(float(x) for x in z['A_FINE']), FPM=tuple(float(x) for x in z['FPM']),
                     SQ=tuple(float(x) for x in z['SQ']), KW=tuple(float(x) for x in z['KW']),
                     WS=tuple(float(x) for x in z['WS']), eta=float(z['eta']), wr=float(z['wr']),
                     nfc=len(z['LNPI']))
        grids = grids or g
        check(f'grids p{p}', g == grids and g['nfc'] == len(FC_FINE) and g['SQ'] == SQ_VALUES and g['wr'] == 0.2,
              f'A {g["A"]} FPM {g["FPM"]} SQ {g["SQ"]} KW {g["KW"]} WS {g["WS"]} eta {g["eta"]} wr {g["wr"]} '
              f'n_fc {g["nfc"]}')
    hdr = {p: npy_header(files[p]) for p in POPS}
    for p in POPS:
        check(f'shape p{p}', tuple(hdr[p][0]) == (3, 4, 12, 2, 14, 7, 4, 6, 4, 20, 6) and hdr[p][2] == np.float64,
              f'{tuple(hdr[p][0])} {hdr[p][2]} offset {hdr[p][3]}')
    say('velocity cell edges VE (copied from calcs/dr4_t3_loader.py:45; the look prints the same, its lines 16-17): '
        + ' '.join(f'{x:.3f}' for x in VE))
    look_txt = open(LOOK, encoding='utf-8').read()
    ve_look = [float(x) for x in re.findall(r'\d+:(\d\.\d{3})', '\n'.join(look_txt.split('\n')[15:17]))]
    check('edges', len(ve_look) == 21 and np.allclose(ve_look, VE, atol=6e-4), 'VE equals the edges the look prints')

    # nodes
    NODES = parse_nodes()
    say('')
    say('NODES (data/dr4_wb5_look.txt, "H0 674 A->B ... all bins"; every axis has a printed node, none marginalised; '
        'weight axis: one value, 0.20)')
    IDX = {}
    for nm, nd in NODES.items():
        say(f'  {nm:6s}: {nd["line"]}')
        IDX[nm] = dict(ic=idx(FC_FINE, nd['fc_c']), iw=idx(FC_FINE, nd['fc_w']), iff=idx(FF_VALUES, nd['ff']),
                       ikw=idx(grids['KW'], nd['kw']), iws=idx(grids['WS'], nd['ws']),
                       fp={q: idx(grids['FPM'], nd[f'fpm{q}']) for q in CLEAN},
                       sq={q: idx(SQ_VALUES, nd[f'sq{q}']) for q in CLEAN})
        assert abs(nd['w'] - 0.2) < 1e-12
        say(f'          indices: {dict((k, v) for k, v in IDX[nm].items())}')

    # counts (the only sky input): per stratum and bin, summed over cells
    with np.load(COUNTS, allow_pickle=False) as z:
        counts = np.asarray(z['counts'])
    assert counts.shape == (4, 4, 20, 6)
    NQB = counts.sum(axis=(2, 3))
    say('pair counts per stratum and bin (data/dr4_wb5_data_all.npz, counts summed over cells): '
        + '; '.join(f'Q{q + 1} ' + ' '.join(str(int(NQB[q, b])) for b in range(4)) for q in CLEAN))

    # ---------------------------------------------------------------- read: one table file at a time
    # LP1[(node, a, q)] = list over populations of (4, 20, 6) ln p (reader 1); LP2 the same through reader 2
    LP1, LP2 = {}, {}
    for p in POPS:
        lpp = np.load(files[p], mmap_mode='r')
        for nm in NODES:
            I = IDX[nm]
            for a in AMPS:
                ai = idx(grids['A'], a)
                for q in CLEAN:
                    blk = []
                    blk2 = []
                    for b, ifc in ((0, I['ic']), (1, I['iw'])):
                        x1 = read1(lpp, ai, q, ifc, I['iff'], I['fp'][q], I['ikw'], I['sq'][q], I['iws'])
                        x2 = read2(files[p], hdr[p], ai, q, ifc, I['iff'], I['fp'][q], I['ikw'], I['sq'][q], I['iws'])
                        blk.append(x1)
                        blk2.append(x2)
                    # bin 0 from the close-share row, bins 1-3 from the wide-share row
                    r1 = np.concatenate([blk[0][:1], blk[1][1:]])
                    r2 = np.concatenate([blk2[0][:1], blk2[1][1:]])
                    LP1.setdefault((nm, a, q), []).append(r1)
                    LP2.setdefault((nm, a, q), []).append(r2)
        del lpp
    say('')
    say('CHECKS')
    # average: reader 1 plainly as the mean of probabilities; reader 2 through the copy of avg_runs
    P = {}
    dmax = 0.0
    raw = []
    for k in LP1:
        p1 = np.mean([np.exp(x) for x in LP1[k]], axis=0)
        v2 = avg_runs_copy(LP2[k])
        dmax = max(dmax, float(np.max(np.abs(np.log(p1) - v2))))
        for b in range(4):
            s = float(p1[b].sum())
            raw.append(s)
        P[k] = p1
    check('readers', dmax < 1e-12, f'reader 1 (memory map, mean of p) against reader 2 (raw seek, copy of avg_runs): '
          f'largest |difference of ln p| {dmax:.2e}')
    rs = np.array(raw)
    check('sums', float(np.max(np.abs(rs - 1))) < 1e-9, f'raw sum of p over the 120 cells per (node, amplitude, '
          f'stratum, bin), {len(rs)} rows: min {rs.min():.15f} max {rs.max():.15f}; normalised before use')
    for k in P:
        P[k] = P[k]/P[k].sum(axis=(1, 2), keepdims=True)

    # expected counts in 0.815-1.442 (cells 13, 14), clean strata, wide bins, each hypothesis at its own node
    look_exp = {}
    m = re.search(r'\| 0\.815 to 1\.442 \| ([0-9,]+) \| ([0-9,.]+) \| ([0-9,.]+) \|',
                  open(os.path.join(ROOT, 'DR4-WB5-LOOK.md'), encoding='utf-8').read())
    look_exp['Newton'], look_exp['law'] = float(m.group(2).replace(',', '')), float(m.group(3).replace(',', ''))
    for nm, a in (('Newton', 0.0), ('law', 1.0)):
        e = sum(float(NQB[q, b]*P[(nm, a, q)][b, 13:15, :].sum()) for q in CLEAN for b in (1, 2, 3))
        check(f'expected {nm}', abs(e - look_exp[nm]) <= 0.5,
              f'cells 13-14 (0.815-1.442), Q1+Q2, bins 1-3, amplitude {a:g} at its own node: {e:.2f} against '
              f'{look_exp[nm]} (DR4-WB5-LOOK.md table, from data/dr4_wb5_look.txt)')
    # per-cell expected counts against the look's full table for one (stratum, bin): Q1 bin 2, Newton
    blk = re.search(r'-- Q1 bin 2 N (\d+):.*?\n((?:   v .*\n){20})', look_txt)
    ev = [float(l.split()[3]) for l in blk.group(2).strip('\n').split('\n')]
    mine = NQB[0, 2]*P[('Newton', 0.0, 0)][2].sum(axis=1)
    dd = float(np.max(np.abs(mine - np.array(ev))))
    check('expected Q1 bin 2 cells', dd <= 0.006, f'20 velocity cells, Newton at its node, against the look\'s full '
          f'table (printed to 0.01): largest difference {dd:.4f}')
    if FAILS:
        say(f'STOPPED: checks failed: {FAILS}')
        finish(t0)
        sys.exit(1)

    # ---------------------------------------------------------------- statistics
    say('')
    say('PER CASE: m = median of ln v~ (CDF linear in ln v~ within a cell), p25, p75, p90 (ln v~), share above v~ 1.7, '
        'share in the first cell')
    say('  (v~ < 0.027, clipped values) and in the last cell (v~ > 4.511, clipped). Cell edges VE; percentiles inside a '
        'clipped edge cell are interpolated as if the cell were filled evenly.')
    ST = {}
    w_pool = {b: NQB[list(CLEAN), b].astype(float) for b in range(4)}
    for nm in NODES:
        for a in AMPS:
            for q in list(CLEAN) + ['pool']:
                for b in range(4):
                    if q == 'pool':
                        pv = sum(w_pool[b][j]*P[(nm, a, qq)][b].sum(axis=1) for j, qq in enumerate(CLEAN))
                        pv = pv/pv.sum()
                    else:
                        pv = P[(nm, a, q)][b].sum(axis=1)
                    ST[(nm, a, q, b)] = stats(pv)
    for nm in NODES:
        say(f'-- node set {"(1) Newton" if nm == "Newton" else "(2) the law"}\'s best node')
        for q in list(CLEAN) + ['pool']:
            qn = 'Q1+Q2 pooled (mixture weighted by sky counts)' if q == 'pool' else f'Q{q + 1}'
            for a in AMPS:
                for b in range(4):
                    s = ST[(nm, a, q, b)]
                    say(f'  {qn:7s} amp {a:3.1f} bin {b} ({SBINS[b][0]:g}-{SBINS[b][1]:g} kAU): m {s["m"]:+.5f} '
                        f'(v~ {np.exp(s["m"]):.4f}) p25 {s["p25"]:+.5f} p75 {s["p75"]:+.5f} p90 {s["p90"]:+.5f} '
                        f'>1.7 {s["fast"]:.4f} first {s["first"]:.4f} last {s["last"]:.5f}')

    say('')
    say('GAMMA_LAW(bin, amplitude) = exp[(m_amp - m_0)_bin - (m_amp - m_0)_bin0], all amplitudes at the same node; '
        'wide bins 1-3; Newton = 1 by construction')
    for key, lab in (('m', 'median'), ('p75', 'percentile 75')):
        say(f'-- from the {lab}')
        for nm in NODES:
            for q in list(CLEAN) + ['pool']:
                qn = 'pooled' if q == 'pool' else f'Q{q + 1}'
                parts = []
                for a in (0.8, 1.0):
                    d0 = ST[(nm, a, q, 0)][key] - ST[(nm, 0.0, q, 0)][key]
                    gs = [np.exp((ST[(nm, a, q, b)][key] - ST[(nm, 0.0, q, b)][key]) - d0) for b in (1, 2, 3)]
                    parts.append(f'amp {a:g}: ' + ' '.join(f'b{b} {g_:.4f}' for b, g_ in zip((1, 2, 3), gs)))
                say(f'  node {nm:6s} {qn:6s} ' + ' | '.join(parts))
    say('-- for comparison: the pooled gamma as the count-weighted mean over Q1, Q2 of the per-stratum ln gamma '
        '(median)')
    for nm in NODES:
        parts = []
        for a in (0.8, 1.0):
            gs = []
            for b in (1, 2, 3):
                lg = []
                for q in CLEAN:
                    d0 = ST[(nm, a, q, 0)]['m'] - ST[(nm, 0.0, q, 0)]['m']
                    lg.append((ST[(nm, a, q, b)]['m'] - ST[(nm, 0.0, q, b)]['m']) - d0)
                gs.append(np.exp(np.average(lg, weights=w_pool[b])))
            parts.append(f'amp {a:g}: ' + ' '.join(f'b{b} {g_:.4f}' for b, g_ in zip((1, 2, 3), gs)))
        say(f'  node {nm:6s} weighted ' + ' | '.join(parts))

    say('')
    say('NEWTON TABLE\'S OWN MEDIAN per bin at node set (1) (amplitude 0), for a later cross-check against an '
        'independent simulation:')
    for q in list(CLEAN) + ['pool']:
        qn = 'pooled' if q == 'pool' else f'Q{q + 1}'
        say(f'  {qn:6s} ' + '; '.join(f'bin {b}: m {ST[("Newton", 0.0, q, b)]["m"]:+.5f} v~ '
                                      f'{np.exp(ST[("Newton", 0.0, q, b)]["m"]):.4f}' for b in range(4)))
    finish(t0)


def finish(t0):
    t1 = datetime.datetime.now(datetime.timezone.utc)
    say('')
    say(f'checks failed: {FAILS if FAILS else "none"}; finished {t1.strftime("%Y-%m-%dT%H:%M:%SZ")} '
        f'({(t1 - t0).total_seconds():.0f} s)')
    tmp = OUT + f'.partial{os.getpid()}'
    with open(tmp, 'w', encoding='ascii', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    os.replace(tmp, OUT)


if __name__ == '__main__':
    main()
