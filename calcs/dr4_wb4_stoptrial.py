# -*- coding: utf-8 -*-
"""
WB4, A TRIAL (NOT A GATE) OF THE EDGE AND STOP CLAUSES, to be run by the main session before the registration of WB4 is
frozen, once the wb4 tables and their list data/dr4_wb4_tables.sha256 exist. It has no verdict of its own: beside each
number it prints the reading the main session fixed beforehand, and OUTSIDE where a number falls outside it.
Everything goes through calcs/dr4_wb4_decide.py, imported (its loader, tables-list gate, b1, posteriors, stop sets,
reference skies); no arithmetic of it is copied here. Seed base 3,600,000,000 (power mark 3's base and the offsets the
program adds to it), outside every registered range (WB1 to WB4 lie below 2.2e9).
  (a) the real close pairs (data/dr4_wb1_data_B1.npz with its pairs file, as gate 1 reads them): b1 run in process
      (in process, class real as the data side requires; it writes nothing; its own posteriors and box); then for both H0, rho nested and both halves the posterior of the
      edge rule (the two read amplitudes averaged, as b1's edge pass) and on it the share on EVERY end node that a
      clause of the stop at the read (stop_set) uses: factor top and spread top of each clean stratum, second width top,
      companion scale low and high, the f_c box low (only where it is above 0) and high; the weight axis of one node is
      not read. Per axis the best node (largest marginal share) and its distance in nodes to each end a clause reads.
      Reading fixed beforehand: every end share below 0.05; every best node at least two nodes from such an end.
  (b) both H0, both directions, the truths 0 and 1: the first 200 mock real skies as power mark 3 draws them (the
      central truth's reference run of 2,000 skies per case, ref_unit_dir with power mark 3's N, of which the first 200
      are the mock real skies; the other truths and the amplitude 0.8 are not drawn), their stop sets read in every
      unit (stop_sets_sky, the loop of mark3_reach_unit) and counted as power mark 3 counts them (a sky stops if in
      any unit the same clause fires under both amplitudes): the one-direction stop share per case and the count per
      clause. Reading fixed beforehand: every stop share at most 0.12 (the registered line of power mark 3: 0.20).
Record data/dr4_<tag>_stoptrial.txt (tag wb4, or wb4id with WB4_AS_WB3=1 on WB3's tables), never overwritten, with
the hashes of the programs, of the configuration and of the table list. Memory: both H0 tables held at once.
Run from the repository root:  py -X utf8 calcs/dr4_wb4_stoptrial.py            (WB4 tables)
                               WB4_AS_WB3=1 py -X utf8 calcs/dr4_wb4_stoptrial.py   (WB3 tables, a test of this program)
"""
import sys
import os
sys.dont_write_bytecode = True
import argparse
import collections
import ctypes
import hashlib
import time

ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb4_stoptrial.py')), 'run from the repository root'
TRIAL_BASE = 3_600_000_000
END_LINE, DIST_LINE, STOP_LINE = 0.05, 2, 0.12
NSTOP = 200
DATA, PAIRS = 'data/dr4_wb1_data_B1.npz', 'data/dr4_wb1_data_B1_pairs.csv'
LINES = []
T0 = time.time()


def p(s=''):
    LINES.append(s)
    print(s, flush=True)


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def free_gb():
    class MS(ctypes.Structure):
        _fields_ = [('dwLength', ctypes.c_ulong), ('dwMemoryLoad', ctypes.c_ulong), ('ullTotalPhys', ctypes.c_ulonglong),
                    ('ullAvailPhys', ctypes.c_ulonglong), ('ullTotalPageFile', ctypes.c_ulonglong),
                    ('ullAvailPageFile', ctypes.c_ulonglong), ('ullTotalVirtual', ctypes.c_ulonglong),
                    ('ullAvailVirtual', ctypes.c_ulonglong), ('ullAvailExtendedVirtual', ctypes.c_ulonglong)]
    m = MS()
    m.dwLength = ctypes.sizeof(MS)
    ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
    return m.ullAvailPhys / 2**30


def mark(ok):
    return '' if ok else '  OUTSIDE'


_argv = sys.argv
sys.argv = [_argv[0]]
sys.path.insert(0, os.path.join(ROOT, 'calcs'))
import dr4_wb4_decide as D          # noqa: E402
sys.argv = _argv
import numpy as np                  # noqa: E402

OUTP = os.path.join(ROOT, 'data', f'dr4_{D.TAG2}_stoptrial.txt')


def part_a(cfg, res):
    box = tuple(res['box'])
    bi = D.box_nodes(box, cfg)
    pairs, lp = D.box_pairs(box, cfg)
    axes = D.axes_of(cfg, box)
    ws = list(cfg['weights'])
    Hc = D.H_of(D_counts, bins=(0,))
    p(f'(a) THE REAL CLOSE PAIRS: the edge rule\'s posterior (amplitudes 0 and 1 averaged) on the box {box}; end shares '
      f'(reading: below {END_LINE}) and the distance in nodes from the best node to each end a clause of stop_set reads '
      f'(reading: at least {DIST_LINE})')
    n_out = 0
    for h in cfg['hs']:
        halves, _ = D.unit_tables(cfg, h, D.NESTED)
        for g in ('A', 'B'):
            Lw = [D.F.per_bin(Hc, halves[g][w], nread=len(cfg['amps'])) for w in ws]
            ps = [D.amp_posteriors(Lw, pairs, lp, cfg['amps'].index(a), (0,), bi, axes) for a in (0.0, 1.0)]
            post = {k: 0.5*(ps[0][k] + ps[1][k]) for k in ps[0]}
            p(f'  H0 {h} r {D.NESTED} half {g}:')
            rows = []
            for q in D.CLEAN:
                rows.append((f'noise factor Q{q + 1}', axes['fpm'], post[f'fpm{q}'][0], ('high',)))
                rows.append((f'spread Q{q + 1}', axes['sq'], post[f'sq{q}'][0], ('high',)))
            rows.append(('second width', axes['ws'], post['ws'][0], ('high',)))
            rows.append(('companion scale', axes['kw'], post['kw'][0], ('low', 'high')))
            fce = ('high',) if axes['fc'][D.ends(axes['fc'])[0]] <= 1e-9 else ('low', 'high')
            rows.append(('f_c box', axes['fc'], post['fc'][0], fce))
            if len(axes['w']) > 1:
                rows.append(('eccentricity weight', axes['w'], post['w'][0], ('low', 'high')))
            for nm, vals, m, which in rows:
                v = [float(x) for x in vals]
                order = list(np.argsort(v))                 # node order by value (ends by value, as the program)
                rank = {i: order.index(i) for i in range(len(v))}
                ib = int(np.argmax(m))
                lo, hi = D.ends(v)
                parts = []
                for e in which:
                    ie = hi if e == 'high' else lo
                    sh = float(m[ie])
                    dist = abs(rank[ib] - rank[ie])
                    ok1, ok2 = sh < END_LINE, dist >= DIST_LINE
                    n_out += (not ok1) + (not ok2)
                    parts.append(f'{e} end {v[ie]:g}: share {sh:.3f}{mark(ok1)}, best node {dist} nodes away{mark(ok2)}')
                p(f'    {nm} ({len(v)} nodes {v[lo]:g} .. {v[hi]:g}): best node {v[ib]:g} (share {float(m[ib]):.3f}); '
                  + '; '.join(parts))
    p(f'  (a) numbers outside the reading: {n_out}')
    return n_out


def part_b(cfg, res):
    ctx = D.context(cfg, 'mark3', B1=res, box=res['box'])
    st = ctx['line']
    ctx['setting_truths'] = {st: 'central'}        # the central truth (delta 0) only: the mock real skies are its first skies
    cfgb = dict(cfg, truth_amps=(0.0, 1.0))
    base = D.SEED['mark3']
    nref = D.NREF['mark3']
    units = [(h, D.NESTED) for h in cfg['hs']]
    p(f'(b) THE FIRST {NSTOP} MOCK REAL SKIES OF POWER MARK 3 per H0, direction and truth (0, 1): drawn by ref_unit_dir as '
      f'power mark 3 draws them (N {nref} per case, seed base {base:,}, truth {ctx["truths"][0]["name"]}), read in '
      f'every unit {units} by stop_sets_sky; a sky stops if in some unit the same clause fires under both amplitudes. '
      f'Reading: every one-direction stop share at most {STOP_LINE} (the registered line {D.STOP_MOCK_SHARE})')
    CNT = {}
    for h in cfg['hs']:
        for d in (0, 1):
            t1 = time.time()
            _, CNT[(h, D.NESTED, d)] = D.ref_unit_dir(cfgb, h, D.NESTED, d, ctx, ctx['settings'], nref, base,
                                                      wdev=False, mockcount=NSTOP)
            p(f'  drawn: H0 {h} {D.DIRS[d][1]}, truths 0 and 1, {nref} skies each, in {time.time() - t1:.0f} s')
    SETS = {}
    for (h, r) in units:
        halves, _ = D.unit_tables(cfg, h, r)
        for d in (0, 1):
            tabs = [halves[D.DIRS[d][3]][w] for w in cfg['weights']]
            for sh in cfg['hs']:
                for a in (0.0, 1.0):
                    Hc = CNT[(sh, D.NESTED, d)][(st, a)]
                    nm = min(NSTOP, Hc[0].shape[0])
                    Hq = {q: Hc[q][:nm].astype(float) for q in D.ALLQ}
                    for s0 in range(0, nm, 100):
                        sub = {q: Hq[q][s0:s0 + 100] for q in D.ALLQ}
                        s_a0, s_a1 = D.stop_sets_sky(sub, tabs, ctx['pairs'], ctx['lp'], ctx['box_idx'], ctx['axes'])
                        for kk in range(len(s_a0)):
                            SETS[(h, r, d, sh, a, s0 + kk)] = s_a0[kk] & s_a1[kk]
    n_out = 0
    for sh in cfg['hs']:
        for d in (0, 1):
            for a in (0.0, 1.0):
                nm = min(NSTOP, CNT[(sh, D.NESTED, d)][(st, a)][0].shape[0])
                cl = collections.Counter()
                nstop = 0
                for k in range(nm):
                    fired = set().union(*[SETS[(h, r, d, sh, a, k)] for (h, r) in units])
                    nstop += bool(fired)
                    for c in fired:
                        cl[f'{c[0]}{"" if c[1] is None else f" Q{c[1] + 1}"} {c[2]}'] += 1
                share = nstop / nm
                ok = share <= STOP_LINE
                n_out += not ok
                p(f'  sky of H0 {sh}, {D.DIRS[d][1]}, truth {a:g}: stopped {nstop} of {nm}, share {share:.3f}{mark(ok)}; '
                  f'by clause (a sky under each clause that fires) {dict(sorted(cl.items())) or "none"}')
    p(f'  (b) numbers outside the reading: {n_out}')
    return n_out


def main():
    global D_counts
    if len(sys.argv) != 1:
        sys.exit('usage: py -X utf8 calcs/dr4_wb4_stoptrial.py   (no arguments; WB4_AS_WB3=1 for WB3\'s tables)')
    if os.path.exists(OUTP):
        sys.exit(f'{os.path.relpath(OUTP, ROOT)} exists; nothing is overwritten')
    need = 10 + (30 if len(D.FPM_REAL) == 12 else 35)
    fg = free_gb()
    if fg < need:
        sys.exit(f'free memory {fg:.1f} GB, below the {need} GB this trial needs (both H0 tables + 10 GB to spare)')
    D.SEED['mark3'] = TRIAL_BASE                   # the only base the trial uses (b1's goodness of fit, the mock skies)
    # the data side refuses the real close pairs to another class (as calcs/dr4_wb3_smoke.py and dr4_wb3_timing.py did):
    # class real in process; nothing here writes through the program (only this trial's own record is written)
    D.RUN.update(cls='real')
    D.PRINT['quiet'] = True
    p(f'WB4 STOP-CLAUSE TRIAL (not a gate; no verdict). Machine clock {time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime())}. '
      f'Mode {D.TEST} ({"IDENTITY: WB3 tables, WB3 configuration" if D.WB4_ID else "WB4"}); free memory at start {fg:.1f} GB.')
    p(f'programs: calcs/dr4_wb4_decide.py {sha(os.path.join(ROOT, "calcs", "dr4_wb4_decide.py"))}; calcs/dr4_wb4_stoptrial.py '
      f'{sha(os.path.join(ROOT, "calcs", "dr4_wb4_stoptrial.py"))}; reader calcs/dr4_wb1_power_full.py '
      f'{sha(os.path.join(ROOT, "calcs", "dr4_wb1_power_full.py"))}')
    p(f'configuration {os.path.relpath(D.CFG2_PATH, ROOT).replace(os.sep, "/")} {D.CFG2_SHA}; table list '
      f'{os.path.relpath(D.TABLES_SHA_LIST, ROOT).replace(os.sep, "/")} '
      f'{sha(D.TABLES_SHA_LIST) if os.path.isfile(D.TABLES_SHA_LIST) else "ABSENT"}')
    p(f'seed base of the trial: power mark 3 {D.SEED["mark3"]:,} (b1\'s goodness of fit adds {D.GOF_OFFSET:,}); the others unused')
    args = argparse.Namespace(list='q', alias=False, set='', tables_root=None, hs=None, units='all', data=DATA,
                              pairs=PAIRS, mark2=None, ngof=D.N_GOF)
    cfg = D.cfg_args(args)
    p(f'grids: noise factors {list(cfg["fpmgrid"])}; companion scale {list(cfg["kwgrid"])}; second width '
      f'{list(cfg["wsgrid"])}; weights {list(cfg["weights"])}; H0 {list(cfg["hs"])}; units {list(cfg["rs"])}')
    counts, _, meta = D.load_data(DATA, PAIRS)
    D_counts = counts
    t1 = time.time()
    res = D.b1(args, counts=counts, meta=meta, cfg=cfg)
    p(f'b1 in process ({time.time() - t1:.0f} s; the tables-list gate and the loader of the program): verdict {res["verdict"]}, '
      f'box {res["box"]}, grown {res["grown"]}, stops {res["stops"]}')
    p('  b1 lines of the edge rule: ' + ' | '.join(x.strip() for x in D.F.LINES if 'edge rule' in x or 'EDGE CLAUSE' in x))
    nb = None
    na = part_a(cfg, res)
    if res['posterior']:
        nb = part_b(cfg, res)
    else:
        p('(b) NOT RUN: b1 holds no posterior (it stopped before the fit), so no mock sky can be drawn as power mark 3 draws it')
    p(f'numbers outside the reading: (a) {na}, (b) {nb if nb is not None else "not run"}. The trial has no verdict.')
    p(f'run time {time.time() - T0:.0f} s; failed checks of the program during the run: {D.failed_checks() or "none"}')
    with open(OUTP, 'x', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    print(f'written {os.path.relpath(OUTP, ROOT)}')


if __name__ == '__main__':
    main()
