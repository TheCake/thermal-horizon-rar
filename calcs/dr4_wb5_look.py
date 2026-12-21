# -*- coding: utf-8 -*-
"""
A LOOK AT THE WIDE PAIRS AFTER THE READ OF WB5 (the plan DR4-WB5-LOOK.md, section "What is computed"; a description of
data already read: no letter, no cell, nothing fitted anew).

For each of the four readings (H0 table 674 / 730, half A->B / B->A), in the clean strata (Q1, Q2), each hypothesis
(Newton = amplitude 0, the law = amplitude 1) is taken at its own joint best node of the fit on all four bins, by the
frozen profile_fit of calcs/dr4_wb4_decide.py (the node at which WB5's deviances are computed). At that node the table
row gives ln p per cell (conditional within stratum and bin), from which:
  1. observed counts, expected counts N p under each hypothesis, and the contribution n (ln p_law - ln p_Newton) of each
     cell to the difference of log likelihood (law minus Newton), for the 20 velocity cells (summed over angle) and the
     6 angle cells (summed over velocity), per clean stratum and separation bin (bin 0 = close pairs, 1-3 wide);
  2. totals by bin and stratum; the best nodes in physical values, beside the best nodes of the close pairs alone
     (stored in data/dr4_wb4_decide_b1_all.pkl, bestnode);
  3. under Newton's best node, the cells where |observed - expected| > 2 sqrt(expected).
Identity checks first (the program stops if one fails): (i) -2 (sum n ln p - saturated) over the wide bins and clean
strata reproduces the deviances printed in data/dr4_wb5_beside.txt to 1e-3, and the frozen deviance() itself; (ii) the
observed counts per stratum and bin equal those of the read's record (lock wide-lost line) and of the beside record
(close bin); (iii) the expected counts sum to the observed total in every stratum and bin.

The frozen programs are imported as libraries only (calcs/dr4_wb5_read.py, and through it calcs/dr4_wb4_decide.py and
calcs/dr4_wb1_power_full.py); none of their command lines is run. The one file written: data/dr4_wb5_look.txt (new).
Run: py -X utf8 calcs/dr4_wb5_look.py
"""
import os
import sys
import io
import re
import pickle
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv = sys.argv
sys.argv = [os.path.join(HERE, 'dr4_wb5_read.py')]
import dr4_wb5_read as R5                # noqa: E402  the frozen read program, as a library (its main() never runs)
sys.argv = _argv
import numpy as np                       # noqa: E402

D, F = R5.D, R5.F
ROOT, DATA = R5.ROOT, R5.DATA
OUT_PATH = os.path.join(DATA, 'dr4_wb5_look.txt')
READ_TXT = os.path.join(DATA, 'dr4_wb5_read.txt')
READ_PKL = os.path.join(DATA, 'dr4_wb5_read.pkl')
BESIDE_TXT = os.path.join(DATA, 'dr4_wb5_beside.txt')
B1_PKL = os.path.join(DATA, 'dr4_wb4_decide_b1_all.pkl')
TOL_DEV = 1e-3
LINES = []
FAILS = []


def say(s=''):
    s = R5.mask(s)
    assert len(s) < 200, f'line of {len(s)} characters: {s[:80]}'
    assert '\u2014' not in s and '\u2013' not in s
    LINES.append(s)
    print(s, flush=True)


def check(name, ok, detail):
    say(f'check {name}: {"PASS" if ok else "FAIL"}: {detail}')
    if not ok:
        FAILS.append(name)


def write_out(text):
    """the one writer: data/dr4_wb5_look.txt only, new (never overwritten)"""
    a = os.path.normcase(os.path.normpath(os.path.abspath(OUT_PATH)))
    assert a == os.path.normcase(os.path.join(os.path.abspath(DATA), 'dr4_wb5_look.txt')), 'not the one name written'
    tmp = OUT_PATH + f'.partial{os.getpid()}'
    with open(tmp, 'xb') as fo:
        fo.write(text.encode('utf-8'))
        fo.flush()
        os.fsync(fo.fileno())
    os.rename(tmp, OUT_PATH)             # refuses an existing destination on Windows
    return R5.sha_file(OUT_PATH)


def rank_of(vals):
    """node index -> rank by value (grids such as fcgrid are not sorted by value)"""
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    return {i: k for k, i in enumerate(order)}


def main():
    if os.path.exists(OUT_PATH):
        sys.exit('dr4_wb5_look: data/dr4_wb5_look.txt exists; never overwritten')
    t0 = time.time()
    shaf = io.open(READ_PKL + '.sha256', encoding='utf-8').read().split()[0]
    if R5.sha_file(READ_PKL) != shaf:
        sys.exit('dr4_wb5_look: the read record pkl does not have its published SHA-256')
    REC = pickle.load(open(READ_PKL, 'rb'))
    M3, m3sha = R5.load_m3()
    cfg, ctx = R5.ctx_of(M3)
    counts, _, _, meta = R5.load_data5(os.path.abspath(R5.REAL_DATA), 'real')
    if meta['data_sha256'] != REC['inputs']['data'] or m3sha != REC['inputs']['mark3']:
        sys.exit('dr4_wb5_look: the data or the reference ensemble are not those of the read record')
    import dr4_t3_loader as LDR          # already loaded by the data side's consumer; the cell edges VE, GE, SBINS
    b1sha = io.open(B1_PKL + '.sha256', encoding='utf-8').read().split()[0]
    B1 = pickle.load(open(B1_PKL, 'rb')) if R5.sha_file(B1_PKL) == b1sha else None
    units = R5.units_of(cfg)
    Hq = D.H_of(counts)
    CL = tuple(D.CLEAN)
    grid = dict(fc=list(cfg['fcgrid']), fpm=list(cfg['fpmgrid']), kw=list(cfg['kwgrid']), ws=list(cfg['wsgrid']),
                w=list(cfg['weights']), ff=list(D.FF_VALUES), sq=list(D.SQ_VALUES))
    rk = {k: rank_of(v) for k, v in grid.items()}

    say('WB5 LOOK (plan DR4-WB5-LOOK.md, "What is computed"; a description of data already read: no letter, no cell, '
        'nothing fitted anew; the record of WB5 stands)')
    say(f'program calcs/dr4_wb5_look.py {R5.sha_file(os.path.abspath(__file__))}; started {R5.stamp()}')
    for nm, p in (('frozen read program', os.path.join(HERE, 'dr4_wb5_read.py')),
                  ('frozen library', os.path.join(HERE, 'dr4_wb4_decide.py')),
                  ('engine', os.path.join(HERE, 'dr4_wb1_power_full.py')),
                  ('configuration', R5.CFG_PATH), ('table list', R5.TABLES_LIST),
                  ('reference ensemble', R5.M3_PATH), ('data', os.path.abspath(R5.REAL_DATA)),
                  ('read record pkl', READ_PKL), ('read record txt', READ_TXT), ('beside record txt', BESIDE_TXT),
                  ('close-pair result', B1_PKL)):
        say(f'input {nm} {R5.rel(p)} {R5.sha_file(p)}')
    say(f'close-pair result usable (published SHA-256): {B1 is not None}')
    say('velocity cells: edges of the scaled velocity (VE of calcs/dr4_t3_loader.py; cell i = [VE[i], VE[i+1]), the last '
        'closed; speeds clipped to 0.021-5.9):')
    say('  ' + ' '.join(f'{i}:{LDR.VE[i]:.3f}' for i in range(10)))
    say('  ' + ' '.join(f'{i}:{LDR.VE[i]:.3f}' for i in range(10, 21)))
    say('angle cells: edges in degrees ' + ' '.join(f'{x:g}' for x in LDR.GE) + '; separation bins (SBINS of the loader, '
        'bin 0 = close) ' + ', '.join(f'{b}: {lo:g}-{hi:g}' for b, (lo, hi) in enumerate(LDR.SBINS)))

    # ---------------------------------------------------------------- the records' numbers
    btxt = io.open(BESIDE_TXT, encoding='utf-8').read()
    devp = {(int(h), dr, nm): float(v) for h, dr, nm, v in
            re.findall(r'H0 (\d+) (A->B|B->A) (Newton|law) k \d+ \(deviance ([0-9.]+)\)', btxt)}
    rtxt = io.open(READ_TXT, encoding='utf-8').read()
    wl = {(int(q) - 1, int(b)): int(n) for q, b, n in re.findall(r'Q(\d) b(\d) \((\d+), 0\)', rtxt)}
    cl = {(int(q) - 1, 0): int(n) for q, n in re.findall(r'H0 674 A->B Q(\d) bin 0 \(close\) n (\d+)', btxt)}

    # ---------------------------------------------------------------- the computation
    say('')
    say('IDENTITY CHECKS (the program stops before any table if one fails)')
    obs_ok = all(int(counts[q, b].sum()) == wl[(q, b)] for q in range(4) for b in (1, 2, 3)) and len(wl) == 12 \
        and all(int(counts[q, 0].sum()) == cl[(q, 0)] for q in CL) and len(cl) == len(CL)
    check('ii observed counts', obs_ok, 'per clean stratum and bin (record in brackets); Q3, Q4 wide bins compared too')
    for q in CL:
        say('  ' + ', '.join(f'Q{q + 1} b{b} {int(counts[q, b].sum())} ({wl.get((q, b), cl.get((q, b)))})' for b in range(4)))
    RES = {}
    sat_w = float(D.saturated(Hq, (1, 2, 3))[0])
    for (h, r) in units:
        for d in (0, 1):
            half = D.DIRS[d][3]
            tabs = R5.tabs_of(cfg, h, r, half)
            Lw = [F.per_bin(Hq, t_) for t_ in tabs]
            for a in (0.0, 1.0):
                ai = cfg['amps'].index(a)
                Ldev, nds = D.profile_fit(Lw, ctx['pairs'], ai, (0, 1, 2, 3), (1, 2, 3))
                dvf, _ = D.deviance(Hq, Lw, ctx['pairs'], ai, (0, 1, 2, 3), (1, 2, 3))
                nd = nds[0]
                ic, iw = ctx['pairs'][nd['p']]
                tab = tabs[nd['w']]
                lnp = {}
                for q in CL:
                    fp, sq = nd['node'][q]
                    for b in range(4):
                        row = int(np.ravel_multi_index((ai, ic if b == 0 else iw, nd['ff'], fp, nd['kw'], sq, nd['ws']),
                                                       tab['dims']['sh']))
                        lnp[(q, b)] = np.asarray(tab['T'][q][0][row], float).reshape(4, 20, 6)[b].copy()
                RES[(h, d, a)] = dict(nd=nd, lnp=lnp, Ldev=float(Ldev[0]), dvf=float(dvf[0]))
            del Lw
    say('check i, per reading and hypothesis: the deviance from the per-cell sum, -2 (sum n ln p - saturated) over the wide '
        'bins (clean strata), beside the frozen deviance() and the beside record')
    for (h, r) in units:
        for d in (0, 1):
            for a in (0.0, 1.0):
                X = RES[(h, d, a)]
                L = 0.0
                for q in CL:
                    for b in (1, 2, 3):
                        n = counts[q, b].astype(float)
                        L += float(np.sum(np.where(n > 0, n*X['lnp'][(q, b)], 0.0)))
                dv = -2.0*(L - sat_w)
                X['dev'] = dv
                nm = 'Newton' if a == 0 else 'law'
                pr = devp.get((h, D.DIRS[d][1], nm))
                ok = pr is not None and abs(dv - pr) <= TOL_DEV and abs(dv - X['dvf']) <= 1e-6
                check(f'i H0 {h} {D.DIRS[d][1]} {nm}', ok, f'per-cell {dv:.6f}; frozen deviance() {X["dvf"]:.6f}; '
                      f'record {pr}; difference to the record {dv - pr if pr is not None else float("nan"):+.6f}')
    mx = 0.0
    for X in RES.values():
        for (q, b), v in X['lnp'].items():
            mx = max(mx, abs(float(np.exp(v).sum()) - 1.0))
    check('iii expected sums', mx < 1e-9, f'largest |sum of p - 1| over every stratum, bin, reading and hypothesis '
          f'{mx:.2e} (so N p sums to N to {mx:.1e} N); expected counts are N p unrenormalised')
    if FAILS:
        say(f'STOPPED: identity checks failed: {FAILS}; no table printed')
        write_out('\n'.join(LINES) + '\n')
        sys.exit(1)

    # ---------------------------------------------------------------- the best nodes
    say('')
    say('BEST NODES (joint best node of the fit on all four bins, frozen profile_fit; flat, ties to the first). Axes: '
        'weight w, companion share close fc_c and wide fc_w, far-field share ff,')
    say('  companion scale kw, second width ws (km/s); per stratum noise factor fpm and spread sq. In brackets: the node '
        'rank by value on the axis')

    def node_line(nd, qs, wide=True):
        ic, iw = ctx['pairs'][nd['p']]
        s = (f'w {grid["w"][nd["w"]]:g}; fc_c {grid["fc"][ic]:g} [{rk["fc"][ic]}]'
             + (f'; fc_w {grid["fc"][iw]:g} [{rk["fc"][iw]}]' if wide else '')
             + f'; ff {grid["ff"][nd["ff"]]:g} [{rk["ff"][nd["ff"]]}]; kw {grid["kw"][nd["kw"]]:g} [{rk["kw"][nd["kw"]]}]; '
             f'ws {grid["ws"][nd["ws"]]:g} [{rk["ws"][nd["ws"]]}]; ')
        s += '; '.join(f'Q{q + 1} fpm {grid["fpm"][nd["node"][q][0]]:g} [{rk["fpm"][nd["node"][q][0]]}] sq '
                       f'{grid["sq"][nd["node"][q][1]]:g}' for q in qs)
        return s

    def ranks(nd):
        ic, iw = ctx['pairs'][nd['p']]
        v = dict(w=nd['w'], fc_c=rk['fc'][ic], fc_w=rk['fc'][iw], ff=rk['ff'][nd['ff']], kw=rk['kw'][nd['kw']],
                 ws=rk['ws'][nd['ws']])
        for q in CL:
            v[f'Q{q + 1} fpm'] = rk['fpm'][nd['node'][q][0]]
            v[f'Q{q + 1} sq'] = rk['sq'][nd['node'][q][1]]
        return v
    b1pairs = None
    if B1 is not None and tuple(B1['box']) == tuple(M3['box']) and tuple(B1['cfg']['fcgrid']) == tuple(cfg['fcgrid']):
        b1pairs, _ = D.box_pairs(B1['box'], B1['cfg'])
        if [tuple(x) for x in b1pairs] != [tuple(x) for x in ctx['pairs']]:
            b1pairs = None
    for (h, r) in units:
        for d in (0, 1):
            for a in (0.0, 1.0):
                nm = 'Newton' if a == 0 else 'law'
                say(f'  H0 {h} {D.DIRS[d][1]} {nm:6s} all bins: ' + node_line(RES[(h, d, a)]['nd'], CL))
                if b1pairs is not None and (h, 'n', D.DIRS[d][3], a) in B1['bestnode']:
                    say(f'  H0 {h} {D.DIRS[d][1]} {nm:6s} close only (b1, half {D.DIRS[d][3]}): '
                        + node_line(B1['bestnode'][(h, 'n', D.DIRS[d][3], a)], CL, wide=False))
            rn, rl = ranks(RES[(h, d, 0.0)]['nd']), ranks(RES[(h, d, 1.0)]['nd'])
            far = {k: rl[k] - rn[k] for k in rn if abs(rl[k] - rn[k]) > 1}
            say(f'  H0 {h} {D.DIRS[d][1]}: axes on which law and Newton differ by more than one node (law minus Newton, '
                f'in ranks): {far if far else "none"}; differ by one node: '
                f'{ {k: rl[k] - rn[k] for k in rn if abs(rl[k] - rn[k]) == 1} or "none"}')
    if b1pairs is None:
        say('  close-only best nodes not printed (stored result unusable or another box / pair list)')

    # ---------------------------------------------------------------- the tables
    def contrib(h, d):
        """per clean stratum and bin: obs (20, 6), expected N p under Newton and the law, contribution n dlnp"""
        out_ = {}
        for q in CL:
            for b in range(4):
                n = counts[q, b].astype(float)
                N = n.sum()
                pN, pL = (np.exp(RES[(h, d, a)]['lnp'][(q, b)]) for a in (0.0, 1.0))
                dl = RES[(h, d, 1.0)]['lnp'][(q, b)] - RES[(h, d, 0.0)]['lnp'][(q, b)]
                c = np.where(n > 0, n*dl, 0.0)
                out_[(q, b)] = dict(n=n, eN=N*pN, eL=N*pL, c=c)
        return out_
    C = {(h, d): contrib(h, d) for (h, r) in units for d in (0, 1)}
    # cross-check: the total of the contributions over every clean bin equals the difference of the fits' Ldev(all bins)
    for (h, d), Cx in C.items():
        tot = sum(float(v['c'].sum()) for v in Cx.values())
        wide = sum(float(v['c'].sum()) for (q, b), v in Cx.items() if b > 0)
        dvw = -(RES[(h, d, 1.0)]['dev'] - RES[(h, d, 0.0)]['dev'])/2.0
        check(f'i-b H0 {h} {D.DIRS[d][1]} wide total', abs(wide - dvw) < 1e-6,
              f'sum of wide contributions {wide:+.4f} = -(dev law - dev Newton)/2 {dvw:+.4f}; all four bins {tot:+.4f}')
    if FAILS:
        say(f'STOPPED: identity checks failed: {FAILS}')
        write_out('\n'.join(LINES) + '\n')
        sys.exit(1)

    h0, d0 = 674, 0
    say('')
    say(f'FULL TABLES, reading H0 {h0} {D.DIRS[d0][1]}. Columns: cell, observed, expected Newton, expected law, '
        'contribution n (ln p_law - ln p_Newton) (negative = favours Newton), obs-Newton, obs-law')
    for q in CL:
        for b in range(4):
            x = C[(h0, d0)][(q, b)]
            say(f'-- Q{q + 1} bin {b}{" (close)" if b == 0 else ""} N {int(x["n"].sum())}: contribution total '
                f'{x["c"].sum():+.3f}')
            for lab, ax, ncell in (('v', 1, 20), ('angle', 0, 6)):
                o_, eN, eL, c_ = (x[k].sum(axis=ax) for k in ('n', 'eN', 'eL', 'c'))
                for i in range(ncell):
                    say(f'   {lab} {i:2d}: {int(o_[i]):5d} {eN[i]:9.2f} {eL[i]:9.2f} {c_[i]:+8.3f}   {o_[i] - eN[i]:+8.2f} '
                        f'{o_[i] - eL[i]:+8.2f}')

    say('')
    say('TOTALS by bin and stratum (law minus Newton, n dlnp summed), every reading; then the three velocity cells of '
        'largest |contribution| per stratum and bin (cell: contribution, obs, exp N, exp L)')
    for (h, r) in units:
        for d in (0, 1):
            Cx = C[(h, d)]
            say(f'  H0 {h} {D.DIRS[d][1]}: ' + '; '.join(
                f'Q{q + 1} ' + ' '.join(f'b{b} {Cx[(q, b)]["c"].sum():+.2f}' for b in range(4)) for q in CL)
                + f'; total all bins {sum(v["c"].sum() for v in Cx.values()):+.2f}, wide '
                f'{sum(v["c"].sum() for (q, b), v in Cx.items() if b > 0):+.2f}')
            if (h, d) == (h0, d0):
                continue
            for q in CL:
                for b in range(4):
                    x = Cx[(q, b)]
                    cv, o_, eN, eL = (x[k].sum(axis=1) for k in ('c', 'n', 'eN', 'eL'))
                    top = np.argsort(-np.abs(cv))[:3]
                    say(f'    Q{q + 1} b{b}: ' + '; '.join(f'v{i} {cv[i]:+.2f} ({int(o_[i])}, {eN[i]:.1f}, {eL[i]:.1f})'
                                                         for i in top))

    say('')
    say('NEWTON AS A DESCRIPTION OF FIT (part 3): velocity and angle cells of the clean strata where |observed - expected '
        'under Newton\'s best node| > 2 sqrt(expected)')
    for (h, r) in units:
        for d in (0, 1):
            hits = []
            for q in CL:
                for b in range(4):
                    x = C[(h, d)][(q, b)]
                    for lab, ax, ncell in (('v', 1, 20), ('a', 0, 6)):
                        o_, eN = x['n'].sum(axis=ax), x['eN'].sum(axis=ax)
                        for i in range(ncell):
                            if abs(o_[i] - eN[i]) > 2.0*np.sqrt(eN[i]):
                                hits.append(f'Q{q + 1} b{b} {lab}{i} {int(o_[i])} vs {eN[i]:.1f} '
                                            f'({(o_[i] - eN[i])/np.sqrt(eN[i]):+.1f} sd)')
            say(f'  H0 {h} {D.DIRS[d][1]}: {len(hits)} of {2*4*26} cells')
            for k in range(0, len(hits), 4):
                say('    ' + '; '.join(hits[k:k + 4]))

    say('')
    say('SUM (law minus Newton; negative favours Newton). Shares are of the total over all four bins of the clean strata')
    for (h, r) in units:
        for d in (0, 1):
            Cx = C[(h, d)]
            tot = sum(float(v['c'].sum()) for v in Cx.values())
            byb = [sum(float(Cx[(q, b)]['c'].sum()) for q in CL) for b in range(4)]
            wide = sum(byb[1:])
            lo = sum(float(Cx[(q, b)]['c'][:10].sum()) for q in CL for b in (1, 2, 3))
            hi = sum(float(Cx[(q, b)]['c'][10:].sum()) for q in CL for b in (1, 2, 3))
            say(f'  H0 {h} {D.DIRS[d][1]}: total {tot:+.2f}; close {byb[0]:+.2f} ({byb[0]/tot:.3f}); wide b1 {byb[1]:+.2f} '
                f'({byb[1]/tot:.3f}), b2 {byb[2]:+.2f} ({byb[2]/tot:.3f}), b3 {byb[3]:+.2f} ({byb[3]/tot:.3f}); wide v0-9 '
                f'{lo:+.2f} ({lo/tot:.3f}), v10-19 {hi:+.2f} ({hi/tot:.3f})')
            items = [((q, b, v), float(Cx[(q, b)]['c'][v].sum())) for q in CL for b in (1, 2, 3) for v in range(20)]
            items.sort(key=lambda t: t[1] if wide < 0 else -t[1])
            acc, k = 0.0, 0
            for k, (_, val) in enumerate(items, 1):
                acc += val
                if abs(acc) >= abs(wide)/2.0 and np.sign(acc) == np.sign(wide):
                    break
            say(f'    concentration (120 velocity cells = 2 strata x 3 wide bins x 20): {k} cells hold half of the wide '
                f'{wide:+.2f}: ' + ', '.join(f'Q{q + 1}b{b}v{v} {val:+.2f}' for (q, b, v), val in items[:k]))
            v20 = np.array([sum(float(Cx[(q, b)]['c'][v].sum()) for q in CL for b in (1, 2, 3)) for v in range(20)])
            order = np.argsort(v20) if wide < 0 else np.argsort(-v20)
            acc, k = 0.0, 0
            for k, i in enumerate(order, 1):
                acc += v20[i]
                if abs(acc) >= abs(wide)/2.0 and np.sign(acc) == np.sign(wide):
                    break
            say('    summed over the wide bins and clean strata, per velocity cell: ' + ' '.join(
                f'{i}:{v20[i]:+.1f}' for i in range(10)))
            say('      ' + ' '.join(f'{i}:{v20[i]:+.1f}' for i in range(10, 20)))
            say(f'    {k} of these 20 cells hold half: {[int(i) for i in order[:k]]}; positive cells (favouring the law) '
                f'sum {v20[v20 > 0].sum():+.2f}, negative {v20[v20 < 0].sum():+.2f}')
            ang = np.array([sum(float(Cx[(q, b)]['c'][:, g].sum()) for q in CL for b in (1, 2, 3)) for g in range(6)])
            say(f'    per angle cell (wide bins, clean strata): ' + ' '.join(f'{g}:{ang[g]:+.1f}' for g in range(6)))
    R5.tables_ok()
    say('')
    say(f'checks of the frozen module after loading the tables: none failed; run time {time.time() - t0:.0f} s; finished '
        f'{R5.stamp()}')
    sha = write_out('\n'.join(LINES) + '\n')
    print(f'written data/dr4_wb5_look.txt SHA-256 {sha}')


if __name__ == '__main__':
    main()
