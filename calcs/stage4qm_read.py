# -*- coding: utf-8 -*-
"""
Stage 4QM, the read (plan calcs/stage4qm_spec.md, commit 258004d, section
"What is read, and the line (fixed now)"). Stored EDR3 tables only; no fit;
no GPU; no DR4 file; moves no credence. NO AMPLITUDE POSTERIOR OF THE REAL
SKY IS COMPUTED FOR PRINTING OR PRINTED (the plan): the only quantities taken
from the joint are evidences (logsumexp over every axis including the
amplitude) and the evidence of amplitude node 0 alone.

THE TWELVE RUNS (corrected read time; four wobble nodes 0.25, 0.35, 0.5,
0.7; joint noise grid; depth term off):
  weight 0.10 (stage 4QM): c20j0skp10 c20j0sk101p10 c20j0bkp10 c20j0bk101p10
  weight 0.15 (stage 4QK): c20j0skp15 c20j0sk101p15 c20j0bkp15 c20j0bk101p15
  weight 0.20 (stage 4QM): c20j0skp20 c20j0sk101p20 c20j0bkp20 c20j0bk101p20
A run is read only if its files exist, its stored (eta, wr) are (1.05, w) in
9I and 9J, its wobble axis has 4 nodes, and its queue log (data/stage4qk.log
for 0.15, data/stage4qm.log for 0.10 and 0.20; the rule ck_result of the
queues: the last line containing " <check> check <tag> ") has a PASS line for
W0 and, for I0, a PASS line or one saying "I0 NO REFERENCE". If any of the
twelve is not readable the reader stops, names it and writes nothing (the
line needs all twelve).

THE EVIDENCE (line W1 of calcs/stage4qh_read.py on these tables). Real-sky
table of a run or a combination: calcs/stage4qi_read.py load_single,
real_table (corrected velocities, T3_ROT=1); two populations combined cell by
cell with stage4qi_read.avg_n (the mean of the two probabilities per
stratum, nuisance row and cell). J = ER.joint (Q1-Q3 jointly, FPM and SQ per
stratum, FC FF KW WS shared, the measured companion prior LNPI, flat over
every node: the reads of stage 4QI). lnZ = logsumexp of J over every axis,
the amplitude included (flat over its 13 nodes; the constant ln 13 is left
out as ln n_KW is subtracted: lnZ = totJ - ln n_KW, the definition of stage
4QH, so the stand-in can reproduce its printed numbers). lnZ0 = the same over
amplitude node 0 alone (the Newtonian model). Per separation bin: lnZ_b =
G2.lnz_bins (the combiner of calcs/stage4qg_split.py on that bin alone,
every nuisance and the amplitude marginalized) minus ln n_KW, as stage 4QH's
calcs/stage4qh_extra.py item (c); the per-bin tables are built from the same
matrices as EX.build does.

THE LINE (plan, word for word), per law on the combination of 31 and 101:
  BRACKETED AT 0.15: the evidence at 0.15 exceeds that at 0.10 and at 0.20
    in both laws.
  LOWER: 0.10 has the highest evidence in at least one law and 0.20 in none.
  HIGHER: 0.20 has the highest evidence in at least one law and 0.10 in none.
  MIXED: one law is highest at 0.10 and the other at 0.20.
  (An exact tie that makes none apply prints "NO WORD (a tie)".)

CHECKS: gates per run (files, wr, kw, W0, I0); SB (the per-bin tables sum
over the bins to the full table, 1e-9, every table read); in the stand-in
also SI (every evidence difference between the weights exactly 0) and
REF-old (lnZ of c20j0ske10 / c20j0bke10 alone reproduces the lnZ printed for
k10s / k10b in data/stage4qh_read.txt to every printed digit).

Usage, from the repository root:
  py -X utf8 calcs/stage4qm_read.py
      the twelve runs; writes data/stage4qm_read.txt (never overwritten)
  py -X utf8 calcs/stage4qm_read.py standin <output path>
      TEST: the stage 4QK runs in the place of all three weights (so every
      difference must be 0 exactly), plus the old-table reproduction; the
      queue-log gates are not applied; the output must be a new file outside
      the repository.
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '2')          # modest CPU use
import datetime
import gc
import io
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
T0 = time.time()
PLAN = 'calcs/stage4qm_spec.md (commit 258004d)'
QLOGS = {0.10: os.path.join(ROOT, 'data', 'stage4qm.log'),
         0.15: os.path.join(ROOT, 'data', 'stage4qk.log'),
         0.20: os.path.join(ROOT, 'data', 'stage4qm.log')}
HREAD = os.path.join(ROOT, 'data', 'stage4qh_read.txt')
OUT_REAL = os.path.join(ROOT, 'data', 'stage4qm_read.txt')
WGRID = (0.10, 0.15, 0.20)
POPS = (31, 101)
ETA = 1.05
OLD_REF = {'simple': ('c20j0ske10', 'k10s'), 'BE': ('c20j0bke10', 'k10b')}
TOL = 1e-9

LINES = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    LINES.append(str(s))


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


def tag_of(law, pop, w):
    s = 's' if law == 'simple' else 'b'
    return f"c20j0{s}k{'' if pop == 31 else pop}p{int(round(w*100)):02d}"


def ck_result(path, name, tag):
    """the rule ck_result of calcs/stage4qk.sh / calcs/stage4qm.sh ->
    (PASS|NOREF|FAIL|none, line)"""
    if not os.path.exists(path):
        return 'none', ''
    key = f" {name} check {tag} "
    hit = [l for l in io.open(path, encoding='utf-8', errors='replace')
           .read().split('\n') if key in l]
    if not hit:
        return 'none', ''
    l = hit[-1]
    if ': PASS' in l:
        return 'PASS', l
    if ': I0 NO REFERENCE' in l:
        return 'NOREF', l
    return 'FAIL', l


# ------------------------------------------------------------ arguments
args = sys.argv[1:]
if not args:
    STANDIN = False
    OUTP = OUT_REAL
elif len(args) == 2 and args[0] == 'standin':
    STANDIN = True
    OUTP = os.path.abspath(args[1])
    if OUTP.lower() == OUT_REAL.lower() or \
            OUTP.lower().startswith(ROOT.lower() + os.sep):
        sys.exit('stage 4QM read: the stand-in mode never writes '
                 'data/stage4qm_read.txt and writes outside the repository only')
else:
    sys.exit('usage: py -X utf8 calcs/stage4qm_read.py  |  '
             'py -X utf8 calcs/stage4qm_read.py standin <output path>')
if os.path.exists(OUTP):
    sys.exit('stage 4QM read: the output exists and is not overwritten: ' + OUTP)

import numpy as np                       # noqa: E402
from scipy.special import logsumexp      # noqa: E402
import stage4qi_read as QI               # noqa: E402  (T3_ROT=1, chdir to the root)
import stage4qg_split as SP              # noqa: E402
import stage4qf_edges_read as ER         # noqa: E402
import dr4_t3_read as R                  # noqa: E402
from dr4_t3_loader import NV, NG         # noqa: E402

G2 = QI.G2
NB, SBN, CLEAN = G2.NB, G2.SBN, QI.CLEAN
NKW = len(QI.KW_I)
LSE = R.C11B['lse_cells']


def run_tag(law, pop, w):
    """the tag read at weight w (stand-in: the 4QK run at every weight)"""
    return tag_of(law, pop, 0.15 if STANDIN else w)


# ------------------------------------------------------------ gates
def gate(law, pop, w, tag, logs=True):
    f = G2.files31(tag, law, 'data', seed=pop)
    miss = [x for x in f.values() if not os.path.exists(os.path.join(ROOT, x))]
    lab = f'{law} {pop} w {w:.2f} (tag {tag})'
    check(f'files-{tag}', not miss, f'{lab}: files ' + (
        'present' if not miss else 'ABSENT: ' + ', '.join(miss)))
    if miss:
        return None
    ew = G2.etawr(f)
    wneed = 0.15 if STANDIN and logs else w
    ok1 = all(e == ETA and x == wneed for e, x in ew)
    check(f'wr-{tag}', ok1, f'{lab}: stored (eta, wr) of 9I and 9J {ew[0]} '
          f'and {ew[1]}; needed ({ETA:g}, {wneed:g})')
    n9i, n9j = G2.kw_axis_len(f)
    ok2 = n9i == n9j == NKW
    check(f'kw-{tag}', ok2, f'{lab}: wobble axis length 9I {n9i}, 9J {n9j}; '
          f'needed {NKW} ({QI.KW_I})')
    ok3 = True
    if logs and not STANDIN:
        ql = QLOGS[round(w, 2)]
        for ck in ('W0', 'I0'):
            st, _ = ck_result(ql, ck, tag)
            good = st == 'PASS' or (ck == 'I0' and st == 'NOREF')
            check(f'{ck}-{tag}', good,
                  f'{lab}: check {ck} in {os.path.relpath(ql, ROOT)}: {st}'
                  + (' (I0 NO REFERENCE: read, by the plan)' if st == 'NOREF' else ''))
            ok3 &= good
    elif logs:
        out(f'  {lab}: STAND-IN, the queue-log gates W0 and I0 are not applied')
    return f if (ok1 and ok2 and ok3) else None


# ------------------------------------------------------------ evidences
def tables(T, Hfull):
    """-> (ALL, ALLb): the real sky's table and its per-separation-bin
    tables (the products of EX.build), clean strata"""
    shp = T['shp']
    sub = (shp[0],) + shp[2:]
    ALL = np.zeros(shp)
    ALLb = np.zeros(shp + (NB,))
    wd = NV*NG
    for q in CLEAN:
        m, h = T['mats'][q], Hfull[q]
        assert m.shape[1] == NB*wd, (m.shape, NB, wd)
        ALL[:, q] = (m @ h).reshape(sub)
        for b in range(NB):
            ALLb[:, q, ..., b] = (m[:, b*wd:(b + 1)*wd] @
                                  h[b*wd:(b + 1)*wd]).reshape(sub)
    return ALL, ALLb


def evid(name, T, Hfull):
    """-> dict(lnZ, lnZ0, lzb[NB]); no amplitude posterior is formed"""
    ALL, ALLb = tables(T, Hfull)
    d = float(np.max(np.abs(ALLb.sum(axis=-1) - ALL)))
    check(f'SB-{name}', d <= TOL, f'{name}: the per-bin tables sum over the '
          f'bins to the full table: largest |difference| {d:.2e} (bar {TOL:g})')
    J = ER.joint(ALL, T['LNPI'], LSE)                 # (A, FC, FF, KW, WS)
    assert J.shape[0] == len(T['gS']) and float(T['gS'][0]) == 0.0
    lnZ = float(logsumexp(J)) - float(np.log(NKW))
    lnZ0 = float(logsumexp(J[0])) - float(np.log(NKW))
    del J
    lzb = G2.lnz_bins(SP, ALLb, T['LNPI']) - float(np.log(NKW))
    del ALL, ALLb
    return dict(lnZ=lnZ, lnZ0=lnZ0, lzb=np.asarray(lzb, float))


def load(law, pop, tag, f):
    T = QI.load_single(dict(law=law, pop=pop, tag=tag, f=f, w=0.15, id=tag,
                            lab=tag))
    T.pop('ALLs')
    T.pop('D2')
    return T


def parse_h_w1(law):
    """stage 4QH, line W1 on the old tables (population 31, KW 0.7/1/1.4):
    the printed 'neighbours 0.10 lower by X, 0.20 lower by Y'"""
    txt = io.open(HREAD, encoding='utf-8').read()
    m = re.search(rf'W1 \[{law}\]: largest lnZ at w 0\.15; neighbours 0\.10 '
                  r'lower by ([\d.]+), 0\.20 lower by ([\d.]+)', txt)
    return (float(m.group(1)), float(m.group(2))) if m else None


def parse_h_lnz(key):
    txt = io.open(HREAD, encoding='utf-8').read()
    m = re.search(rf'  RUN {key} \(.*?; lnZ (-?[\d.]+)\n', txt)
    return m.group(1) if m else None


# ------------------------------------------------------------ main
def main():
    now = datetime.datetime.now(datetime.timezone.utc)
    loc = datetime.datetime.now().astimezone()
    su = now.strftime('%Y-%m-%d %H:%M:%S')
    sl = loc.strftime('%H:%M:%S %Z')
    out(f'STAGE 4QM, the read (plan {PLAN}, "What is read, and the line (fixed '
        f'now)"). Script calcs/stage4qm_read.py. Machine clock {su} UTC ({sl} '
        f'local).')
    out('Stored EDR3 tables only; no fit; no GPU; no DR4 file; moves no '
        'credence. No amplitude posterior of the real sky is formed or printed '
        '(the plan): only evidences.')
    out('lnZ = logsumexp of the joint of the clean strata over every axis, the '
        'amplitude flat over its 13 nodes, minus ln n_KW (n_KW = 4); lnZ0 = the '
        'same at amplitude node 0 alone (the Newtonian model); lnZ_b = each '
        'separation bin alone (G2.lnz_bins, every nuisance and the amplitude '
        'marginalized), minus ln n_KW. Constants common to all runs are left '
        'out: only differences between weights within one law and one '
        'population (or combination) mean anything.')
    if STANDIN:
        out('STAND-IN: TEST OF THE PATH ONLY. The stage 4QK runs (weight 0.15) '
            'are read in the place of all three weights; every difference '
            'between weights must be exactly 0; nothing here is a result of '
            'stage 4QM.')
    out('Runs: ' + '; '.join(f'w {w:.2f}: ' + ', '.join(
        run_tag(law, p, w) for law in QI.FAMS for p in POPS) for w in WGRID) + '.')
    out('')

    # ---------------------------------------- gates
    out('GATES')
    F = {}
    for w in WGRID:
        for law in QI.FAMS:
            for p in POPS:
                F[(law, p, w)] = gate(law, p, w, run_tag(law, p, w))
    bad = [k for k, v in F.items() if v is None]
    if bad:
        out('not readable: ' + ', '.join(f'{l} {p} w {w:.2f}' for l, p, w in bad))
        print('stage 4QM read: a run is not readable; stopped, nothing written',
              flush=True)
        sys.exit(1)
    out('')

    # ---------------------------------------- the data
    pp = R.pairs({'source': 'edr3'})
    assert R.rot_on() and bool(pp['L']['rot']), 'T3_ROT not in effect'
    assert pp['same'], 'per-pair cells do not rebuild the loader histogram'
    _, H0q = R.boot_hists(pp, 1, [0, 1, 2, 3], identity=True)
    Hfull = {q: np.asarray(H0q[q][0], float) for q in range(4)}
    out(f"pairs {pp['n']} (corrected velocities, T3_ROT=1)")
    out('')

    V = {}          # (law, who, w) -> evid; who = 31 | 101 | 'pair'
    SK = {}
    for law in QI.FAMS:
        for w in WGRID:
            t1 = time.time()
            T = {p: load(law, p, run_tag(law, p, w), F[(law, p, w)]) for p in POPS}
            for p in POPS:
                V[(law, p, w)] = evid(f'{law}-{p}-w{w:.2f}', T[p], Hfull)
            C, sk = QI.avg_n([T[31], T[101]])
            del T
            gc.collect()
            V[(law, 'pair', w)] = evid(f'{law}-pair-w{w:.2f}', C, Hfull)
            SK[(law, w)] = sk
            del C
            gc.collect()
            out(f'  {law} w {w:.2f} read ({time.time() - t1:.0f} s); pair '
                f"{{31, 101}}: (row, stratum, bin) entries {sk['entries']}, "
                f"skipped in some but not all {sk['some']}, in all {sk['all']}")
    out('')

    # ---------------------------------------- the line
    out('THE LINE (plan): per law, lnZ of the combination of populations 31 '
        'and 101 (cell by cell) at each weight')
    top = {}
    for law in QI.FAMS:
        lz = {w: V[(law, 'pair', w)]['lnZ'] for w in WGRID}
        mx = max(lz.values())
        out(f'  [{law}] ' + '; '.join(
            f'w {w:.2f}: lnZ {lz[w]:.5f} ({lz[w] - mx:+.5f})' for w in WGRID))
        hi = [w for w in WGRID if all(lz[w] > lz[x] for x in WGRID if x != w)]
        top[law] = hi[0] if hi else None
        out(f'    highest: ' + (f'w {top[law]:.2f}' if hi else 'a tie at the top')
            + f'; 0.15 minus 0.10 {lz[0.15] - lz[0.10]:+.5f}, 0.15 minus 0.20 '
            f'{lz[0.15] - lz[0.20]:+.5f}')
    tops = list(top.values())
    if all(t == 0.15 for t in tops):
        word = 'BRACKETED AT 0.15'
    elif 0.10 in tops and 0.20 in tops:
        word = 'MIXED'
    elif 0.10 in tops:
        word = 'LOWER'
    elif 0.20 in tops:
        word = 'HIGHER'
    else:
        word = 'NO WORD (a tie)'
    out(f'THE LINE: {word}' + (' [STAND-IN: all weights are the same tables; '
                                'counts for nothing]' if STANDIN else ''))
    out('')

    # ---------------------------------------- without a line
    hw1 = {law: parse_h_w1(law) for law in QI.FAMS}
    out('PRINTED WITHOUT A LINE')
    out('  (a) lnZ per population and combination, relative to w 0.15; the '
        'Newtonian model alone (lnZ0, amplitude node 0) beside it')
    for law in QI.FAMS:
        for who in POPS + ('pair',):
            nm = f'population {who}' if who != 'pair' else 'pair {31, 101}'
            z15, n15 = V[(law, who, 0.15)]['lnZ'], V[(law, who, 0.15)]['lnZ0']
            out(f'    [{law}] {nm}: lnZ ' + '; '.join(
                f"w {w:.2f} {V[(law, who, w)]['lnZ']:.5f} "
                f"({V[(law, who, w)]['lnZ'] - z15:+.5f})" for w in WGRID)
                + ' | lnZ0 ' + '; '.join(
                f"w {w:.2f} {V[(law, who, w)]['lnZ0']:.5f} "
                f"({V[(law, who, w)]['lnZ0'] - n15:+.5f})" for w in WGRID))
        h = hw1[law]
        out(f'    [{law}] stage 4QH on the OLD tables (population 31, wobble '
            f'nodes 0.7/1/1.4, data/stage4qh_read.txt line W1): '
            + (f'0.10 lower than 0.15 by {h[0]:.5f}, 0.20 lower by {h[1]:.5f}'
               if h else 'not found'))
    out('')
    out('  (b) per separation bin: lnZ_b relative to w 0.15 (the preferred '
        'weight of the bin in brackets)')
    for law in QI.FAMS:
        for who in POPS + ('pair',):
            nm = f'population {who}' if who != 'pair' else 'pair {31, 101}'
            out(f'    [{law}] {nm}')
            for b in range(NB):
                zz = {w: float(V[(law, who, w)]['lzb'][b]) for w in WGRID}
                pb = max(WGRID, key=lambda w: zz[w])
                out(f'      {SBN[b]:>6} kAU: ' + '; '.join(
                    f'w {w:.2f} {zz[w] - zz[0.15]:+.5f}' for w in WGRID)
                    + f'  (largest at {pb:.2f}; lnZ_b at 0.15 {zz[0.15]:.5f})')
    out('')

    # ---------------------------------------- stand-in identities
    if STANDIN:
        out('STAND-IN IDENTITIES')
        dm = 0.0
        for law in QI.FAMS:
            for who in POPS + ('pair',):
                a = V[(law, who, 0.15)]
                for w in WGRID:
                    b = V[(law, who, w)]
                    dm = max(dm, abs(b['lnZ'] - a['lnZ']), abs(b['lnZ0'] - a['lnZ0']),
                             float(np.max(np.abs(b['lzb'] - a['lzb']))))
        check('SI-zero', dm == 0.0, f'every difference between the weights '
              f'(lnZ, lnZ0, lnZ_b; both laws; 31, 101, pair) with the same '
              f'tables at every weight: largest |difference| {dm:.2e} (must be 0 '
              f'exactly)')
        out('  REF-old: the old tables of population 31 (stage 4QH, wobble '
            'factor free at 0.10) against the stage 4QI runs at 0.15')
        for law in QI.FAMS:
            tg, key = OLD_REF[law]
            f10 = gate(law, 31, 0.10, tg, logs=False)
            t15 = QI.tag_of(law, 31)
            f15 = gate(law, 31, 0.15, t15, logs=False)
            if f10 is None or f15 is None:
                check(f'REF-old-{law}', False, 'old tables not readable')
                continue
            v10 = evid(f'{law}-31-old-w0.10', load(law, 31, tg, f10), Hfull)
            gc.collect()
            v15 = evid(f'{law}-31-old-w0.15', load(law, 31, t15, f15), Hfull)
            gc.collect()
            pr = parse_h_lnz(key)
            mine = f"{v10['lnZ']:.5f}"
            check(f'REF-old-{law}', pr is not None and mine == pr,
                  f'{tg} alone: lnZ here {mine}; data/stage4qh_read.txt '
                  f'(RUN {key}) {pr}')
            out(f'    [{law}] old tables, population 31: lnZ w 0.10 ({tg}) '
                f"{v10['lnZ']:.5f}, w 0.15 ({t15}) {v15['lnZ']:.5f}; 0.15 minus "
                f"0.10 {v15['lnZ'] - v10['lnZ']:+.5f} (not printed by stage 4QH "
                f"or 4QI: 4QH's W1 scan used the three-node wobble grid); lnZ0 "
                f"{v10['lnZ0']:.5f}, {v15['lnZ0']:.5f}")
        out('')

    # ---------------------------------------- statements
    out('THE PLAN\'S STATEMENTS (calcs/stage4qm_spec.md, "My statements, before '
        'the runs"):')
    out(f'  "BRACKETED AT 0.15: 0.75. LOWER 0.10, HIGHER 0.10, MIXED 0.05": came '
        f'out {word}' + (' [STAND-IN]' if STANDIN else ''))
    parts, within = [], True
    for law in QI.FAMS:
        h = hw1[law]
        z = {w: V[(law, 31, w)]['lnZ'] for w in WGRID}
        d10, d20 = z[0.15] - z[0.10], z[0.15] - z[0.20]
        if h is None:
            within = False
            parts.append(f'{law}: stage 4QH numbers not found')
            continue
        r10, r20 = abs(d10 - h[0])/h[0], abs(d20 - h[1])/h[1]
        within &= r10 <= 0.30 and r20 <= 0.30
        parts.append(f'{law}: 0.10 lower by {d10:.5f} (4QH {h[0]:.5f}, off by '
                     f'{100*r10:.1f} per cent), 0.20 lower by {d20:.5f} (4QH '
                     f'{h[1]:.5f}, off by {100*r20:.1f} per cent)')
    out('  "The evidence differences between the weights within 30 per cent of '
        'those of stage 4QH: 0.60" (read here on population 31, as stage 4QH; '
        f'all four within): {"yes" if within else "no"} (' + '; '.join(parts) + ')'
        + (' [STAND-IN]' if STANDIN else ''))
    out('')
    npass = sum(ok for _, ok in CHECKS)
    out(f'run time {time.time() - T0:.0f} s')
    out(f'checks: {npass} of {len(CHECKS)} PASS'
        + ('' if npass == len(CHECKS) else ' (failed: ' + ', '.join(
            n for n, ok in CHECKS if not ok) + ')'))
    with io.open(OUTP, 'x', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(LINES) + '\n')


if __name__ == '__main__':
    main()
