# -*- coding: utf-8 -*-
"""
WB1, STRESS TRUTHS OUTSIDE THE MODEL (trial class only; no pass line). A driver of the decision
program calcs/dr4_wb1_decide.py, which it IMPORTS UNCHANGED (as calcs/dr4_wb1_test4_rates.py imports
its program). Every step a mock sky goes through is a function of the program, called in the order
of its `rates_part`: the close-pair fit and the edge rule (amp_posteriors, edge_clauses, the growth of
the f_c box), the close-pair posterior (close_posterior, profile_fit), the reference skies
(ref_unit_dir), the words (judge_sky, conjunctions), the second reading with the wider box (side_read,
judge); added after it, with the program's functions, the wide-bin comparison of the read in the
sky's one direction (ref_unit_dir with its wide-bin reference, deviance, wide_rule). No function of
the program is wrapped. This file adds only the DRAWING of the mock sky and the bookkeeping.

The drawing. A sky of the program's `rates` is one call of the reader's draw_truth on one row of the
centre weight's table. A truth outside the model is the sum of two calls of the same function on rows
of the same unit and half, the pair counts of every stratum and separation bin split exactly between
them (nothing is drawn that a table does not hold):
  f, g, h   Newton, the law at 1, the law at 0.8: each clean stratum half at its node of "as DR4" and
            half at the node two above (the fourth stratum at its node): a sky whose noise is on no node;
  i, j      Newton, the law at 1: every clean stratum at the top node of the noise grid of the set;
  k         Newton: the close bin from the table of eccentricity weight 0.20, the wide bins from 0.10;
  l, m      the law at 1 and at 0.8: the close bin from 0.10, the wide bins from 0.20;
  n, o      Newton, the law at 1: second width 0.045 in Q1 and Q2, 0.10 in Q3 and Q4;
every other value at the centre of a mock sky of `rates` (f_c = f_w = 0.20: offset 0, weight 0.15
unless stated, the other nuisances at "as DR4"). The program's own stress truths N+20, CT1-20 and
CT08-20 are drawn exactly as `rates` draws them (its rates_seeds, rates_truth, setting), for any range
of skies: the first 50 again (so that the wide-bin stage exists for them), and 50 to 199 (the
extension of ruling P1, run only when asked).

One direction per sky (k % 2), the second reading for every sky, as `rates` does it for stress truths.
Four counts per letter, named so that they cannot be mixed up:
  "as the trial counts it"                        the conjunction on the sky, as `rates` counts it;
  "with the second reading (upper count)"         that, and the word with the wider box is the letter's
                                                  word: an UPPER count for the registered rule, the one
                                                  the line "more than 5 of 50" is judged on;
  "after the wide-bin comparison in one direction" the word turned LIKE NEITHER where p < 0.01 in the
                                                  sky's ONE direction; the registered rule needs p < 0.01
                                                  in BOTH directions, so this removes MORE letters than
                                                  the registered rule would;
  "after the wide-bin comparison in one direction and the second reading (lower count)".
The wide-bin reference holds min(500, the reference size) = 200 skies here; the read's holds 500.

  py -X utf8 calcs/dr4_wb1_decide_stress.py gate --list h
  py -X utf8 calcs/dr4_wb1_decide_stress.py part <truth> <k0> <k1> --list h     (k1 <= 50: the main set)
  py -X utf8 calcs/dr4_wb1_decide_stress.py combine --list h
  py -X utf8 calcs/dr4_wb1_decide_stress.py check-main --list h                 (exit 0 once the main set is combined)
  py -X utf8 calcs/dr4_wb1_decide_stress.py part <N+20|CT1-20|CT08-20> <k0> <k1> --list h --ext   (50 <= k0)
  py -X utf8 calcs/dr4_wb1_decide_stress.py combine --list h --ext
The gate computes the first two skies of N+20 through the program's rates_part (into this driver's
own work directory, never the trial's) and through this driver's loop with the plain draw, and
requires them equal field for field; every part refuses without it, an extension part also without
the main set's combine. A combine refuses unless the gate passed and every part of its set is present
exactly once and complete (the main set: skies 0 to 49 of every truth; the extension: 50 to 199 of the
three). It writes data/dr4_wb1_decide_trial_stress_<list>.txt (the extension: ..._ext.txt), after the
program's guard_write, created exclusively, with no local path in it.
"""
import argparse
import hashlib
import io
import json
import os
import pickle
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import dr4_wb1_decide as D                                     # noqa: E402  (unchanged)
import numpy as np                                             # noqa: E402

F = D.F
CLEAN, ALLQ, DIRS = D.CLEAN, D.ALLQ, D.DIRS
SELF_SHA = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()
PROG_SHA = D.PROGRAM_SHA

SEED_STRESS = 20261225                       # this driver's own seed constant (truths f to o)
MOCK_OFFSET, REF_OFFSET = 60_000_000, 70_000_000
NEW = ('f', 'g', 'h', 'i', 'j', 'k', 'l', 'm', 'n', 'o')
TRUTHS = dict(
    f=dict(a=0.0, kind='mixed'), g=dict(a=1.0, kind='mixed'), h=dict(a=0.8, kind='mixed'),
    i=dict(a=0.0, kind='top'), j=dict(a=1.0, kind='top'),
    k=dict(a=0.0, kind='weights', close=0.20, wide=0.10), l=dict(a=1.0, kind='weights', close=0.10, wide=0.20),
    m=dict(a=0.8, kind='weights', close=0.10, wide=0.20),
    n=dict(a=0.0, kind='widths', ws=(0.045, 0.045, 0.10, 0.10)), o=dict(a=1.0, kind='widths', ws=(0.045, 0.045, 0.10, 0.10)),
    **{w: dict(a=D.RATES_AMP[w], kind='rates') for w in ('N+20', 'CT1-20', 'CT08-20')})
TEXT = dict(
    mixed='each clean stratum half at its node of "as DR4", half two nodes above; the fourth at its node',
    top='every clean stratum at the top node of the noise grid; the fourth at its node of "as DR4"',
    weights='eccentricity weight {close:g} in the close bin, {wide:g} in the wide bins',
    widths='second width 0.045 in Q1 and Q2, 0.10 in Q3 and Q4',
    rates='the program\'s stress truth, drawn exactly as `rates` draws it')
RATES_FIELDS = ('k', 'delta', 'd', 'status', 'stopped_by', 'word', 'side_word', 'T', 'gof', 'gof_stop',
                'DETECTION', 'SUPPORT', 'LIMIT')
LET = ('DETECTION', 'SUPPORT', 'LIMIT')


def out(s=''):
    D.out(s)


def mask(s):
    """no local path in what is written: the repository root reads <repo>, any other absolute path
    <path>"""
    for v in sorted({ROOT, ROOT.replace('\\', '/')}, key=len, reverse=True):
        s = re.sub(re.escape(v), lambda m: '<repo>', s, flags=re.I)
    return re.sub(r'[A-Za-z]:[\\/][^\s\'";,)]*', '<path>', s)


def stress_seeds(which, k):
    """the seeds of a sky of a truth f to o: two mock pieces and the base of its reference skies"""
    wi = NEW.index(which)
    mock = [SEED_STRESS + MOCK_OFFSET + 10*(1000*wi + k) + j for j in (0, 1)]
    base = SEED_STRESS + REF_OFFSET + 20_000*(200*wi + k)
    return mock, base


def seed_check():
    seen, dup = {}, []
    for w in NEW:
        for k in range(200):
            m, b = stress_seeds(w, k)
            for s in m + [D.seed_case(b, 0, D.NESTED, 0, k % 2, a, it) for a in (0.0, 1.0, 0.8) for it in range(3)]:
                if s in seen:
                    dup.append((w, k, s, seen[s]))
                seen[s] = (w, k)
    return dup


# ------------------------------------------------------------ the drawing (this driver's own)
def draw_rates(cfg, ctx, halves, cq, centre, which, k):
    """a sky of the program's stress truth `which`, exactly as rates_part draws it"""
    a_true, delta = D.rates_truth(which, k)
    nd_true = F.setting_nodes(cfg, ctx['nodes'], D.RATES_SETTING[which], a_true)[0]
    mseed, base, _, gofseeds = D.rates_seeds(which, k)
    iw = D.land(cfg, centre['ic'], delta)
    tr = dict(a=cfg['amps'].index(a_true), ic=centre['ic'], iw=iw, **nd_true)
    H, _, _, _ = F.draw_truth(halves[DIRS[k % 2][2]][F.W_CENTRE], tr, cq, mseed, 1)
    return D.counts_of_H(H, 0), delta, base, gofseeds


def pieces_of(cfg, ctx, halves, cq, centre, which, k):
    """-> [(table, truth row, counts per stratum and bin)] whose sum is the sky of truth `which`"""
    T = TRUTHS[which]
    g0 = DIRS[k % 2][2]
    nd = F.setting_nodes(cfg, ctx['nodes'], 'as DR4', T['a'])[0]
    tr0 = dict(a=cfg['amps'].index(T['a']), ic=centre['ic'], iw=centre['ic'], **nd)       # offset 0
    wtab = {w: halves[g0][w] for w in cfg['weights']}
    tc = wtab[F.W_CENTRE]
    zero = {q: np.zeros_like(cq[q]) for q in ALLQ}
    top = len(cfg['fpmgrid']) - 1
    if T['kind'] == 'mixed':
        if any(nd['node'][q][0] + 2 > top for q in CLEAN):
            sys.exit(f'dr4_wb1_decide_stress: truth {which}: a clean stratum has no node two above its node of "as DR4" '
                     'on this grid; nothing drawn')
        up = {q: ((nd['node'][q][0] + 2, nd['node'][q][1]) if q in CLEAN else nd['node'][q]) for q in ALLQ}
        cA = {q: (cq[q] - cq[q]//2) if q in CLEAN else cq[q] for q in ALLQ}
        cB = {q: (cq[q]//2) if q in CLEAN else zero[q] for q in ALLQ}
        return [(tc, tr0, cA), (tc, dict(tr0, node=up), cB)]
    if T['kind'] == 'top':
        node = {q: ((top, nd['node'][q][1]) if q in CLEAN else nd['node'][q]) for q in ALLQ}
        return [(tc, dict(tr0, node=node), cq)]
    if T['kind'] == 'weights':
        cA = {q: np.array([cq[q][0], 0, 0, 0], dtype=cq[q].dtype) for q in ALLQ}
        cB = {q: np.array([0, cq[q][1], cq[q][2], cq[q][3]], dtype=cq[q].dtype) for q in ALLQ}
        return [(wtab[T['close']], tr0, cA), (wtab[T['wide']], tr0, cB)]
    if T['kind'] == 'widths':
        wsg = list(cfg['wsgrid'])
        out_ = []
        for v in sorted(set(T['ws'])):
            cv = {q: (cq[q] if T['ws'][q] == v else zero[q]) for q in ALLQ}
            out_.append((tc, dict(tr0, ws=wsg.index(v)), cv))
        return out_
    sys.exit(f'dr4_wb1_decide_stress: no drawing for {which}')


def draw_variant(cfg, ctx, halves, cq, centre, which, k):
    seeds, base = stress_seeds(which, k)
    H = None
    for j, (tab, tr, cc) in enumerate(pieces_of(cfg, ctx, halves, cq, centre, which, k)):
        Hj, lost, dp, ok = F.draw_truth(tab, tr, cc, seeds[j], 1)
        if lost or not ok:
            D.check(f'stress-draw-{which}-{k}-{j}', False, f'lost {lost}, counts {ok}')
        H = Hj if H is None else {q: H[q] + Hj[q] for q in ALLQ}
    c = D.counts_of_H(H, 0)
    want = np.array([[int(cq[q][b]) for b in range(4)] for q in ALLQ])
    got = c.reshape(4, 4, -1).sum(axis=2)
    if not np.array_equal(got, want):
        D.check(f'stress-counts-{which}-{k}', False, 'the summed sky does not hold the counts of the tables')
    return c, 0.0, base, None


# ------------------------------------------------------------ one sky, as rates_part, plus the wide-bin stage
def sky_through(args, cfg, ctx, halves, h, r, centre, label, k, c, delta, base, gofseeds, stress=True):
    """the lines of rates_part after its draw, call for call (L2687-2760 of the program at de885294), with
    ref_unit_dir asked for its wide-bin reference too (which draws nothing more), then the wide-bin
    comparison of the read in the sky's one direction, and the letters at the three stages"""
    d0 = k % 2
    g0, rd0 = DIRS[d0][2], DIRS[d0][3]
    ws = list(cfg['weights'])
    Hc = D.H_of(c, bins=(0,))
    Lw = {g: [F.per_bin(Hc, halves[g][w], nread=len(cfg['amps'])) for w in ws] for g in ('A', 'B')}
    box = (D.FC_LO0, D.FC_HI0)

    def clauses_on(box):
        pairs, lp = D.box_pairs(box, cfg)
        axes = D.axes_of(cfg, box)
        kinds = set()
        for g in ('A', 'B'):
            ps = [D.amp_posteriors(Lw[g], pairs, lp, cfg['amps'].index(a), (0,), D.box_nodes(box, cfg), axes)
                  for a in (0.0, 1.0)]
            kinds |= {kk for kk, _ in D.edge_clauses({x: 0.5*(ps[0][x] + ps[1][x]) for x in ps[0]}, axes)}
        return kinds
    kinds = clauses_on(box)
    status, why = 'read', []
    if kinds & set(D.STOP_KINDS):
        status, why = 'stop', sorted(kinds & set(D.STOP_KINDS))
    elif 'fc_high' in kinds or 'fc_low' in kinds:
        box = (0.0 if 'fc_low' in kinds else D.FC_LO0, 0.45 if 'fc_high' in kinds else D.FC_HI0)
        if 'fc_high' in clauses_on(box):
            status, why = 'stop', ['fc_grown_high']
    none3 = {L: False for L in LET}
    if status != 'read':
        out(f'  stress {label} sky {k}: {status} (clauses {sorted(kinds)})')
        return dict(k=k, delta=delta, d=d0, status=status, stopped_by=why, word=None, side_word=None, gof=None,
                    gof_stop=None, T=None, DETECTION=False, SUPPORT=False, LIMIT=False, wide_p=None,
                    word_wide=None, L_side=dict(none3), L_wide=dict(none3), L_bound=dict(none3))
    pairs, lp = D.box_pairs(box, cfg)
    B1 = dict(posterior={}, bestnode={})
    for g in ('A', 'B'):
        for a in cfg['truth_amps']:
            ai = cfg['amps'].index(a)
            B1['posterior'][(h, r, g, a)] = D.close_posterior(Lw[g], cfg, ai, box, pairs,
                                                              D.asdr4_fpm_nodes(cfg, ctx['nodes']))
            B1['bestnode'][(h, r, g, a)] = D.profile_fit(Lw[g], pairs, ai, (0,), (0,))[1][0]
    ctx2 = dict(ctx, b1=B1, pairs=pairs, lp=lp, box=box, box_idx=D.box_nodes(box, cfg),
                axes=D.axes_of(cfg, box), truths=D.delta_truths())
    side = stress or k < D.RATES_SIDE_N
    prs_side, lp_side = D.box_pairs(box, cfg, D.DELTAS_SIDE)
    REFk, CNTk = D.ref_unit_dir(cfg, h, r, d0, ctx2, ('after B1',), args.nref, base, wdev=True,
                                mockcount=args.nref if side else 0)
    tabs = [halves[rd0][w] for w in ws]
    x = F.read_sky_set(D.H_of(c), tabs, pairs, lp, tcw=False)
    j0 = D.judge_sky({(h, r, d0): REFk}, cfg, ctx2, 'after B1', h, r, d0, x['T'][0], x['Tq'][0], x['T4'][0])
    sw = None
    if side:
        xs = F.read_sky_set(D.H_of(c), tabs, prs_side, lp_side, tcw=False)
        Tc = [D.side_read(CNTk[('after B1', a)], tabs, prs_side, lp_side)['T'] for a in (0.0, 1.0)]
        sw = D.judge(xs['T'][0], xs['Tq'][0], xs['T4'][0], [Tc[0]], [Tc[1]])['word']
    gof, gof_stop = None, None
    if not stress and k < D.RATES_GOF_N:
        gof = {}
        for j_, a in enumerate((0.0, 1.0)):
            ai = cfg['amps'].index(a)
            Lr = [F.per_bin(Hc, halves[rd0][w], nread=len(cfg['amps'])) for w in ws]
            dreal, _ = D.deviance(Hc, Lr, pairs, ai, (0,), (0,))
            nd = B1['bestnode'][(h, r, g0, a)]
            trg = dict(a=ai, ic=pairs[nd['p']][0], iw=pairs[nd['p']][0], ff=nd['ff'], kw=nd['kw'], ws=nd['ws'],
                       node=nd['node'])
            cq0 = {q: np.array([int(c[q, 0].sum()), 0, 0, 0]) for q in ALLQ}
            Hg, _, _, _ = F.draw_truth(halves[g0][ws[nd['w']]], trg, cq0, gofseeds[j_], args.ngof)
            devs = []
            for s0 in range(0, args.ngof, 100):
                sub = {q: Hg[q][s0:s0 + 100] for q in ALLQ}
                Ls = [F.per_bin(sub, halves[rd0][w], nread=len(cfg['amps'])) for w in ws]
                dv, _ = D.deviance(sub, Ls, pairs, ai, (0,), (0,))
                devs.append(dv)
            gof[a] = float(np.mean(np.concatenate(devs) >= dreal[0]))
        gof_stop = any(p_ < D.WIDE_P for p_ in gof.values())
    cj = D.conjunctions([j0])
    wd = j0['word']
    # the wide-bin comparison of the read (its rule, in the sky's one direction)
    wide_p, wd_wide = None, wd
    if wd in ('LIKE NEWTON', 'LIKE THE LAW'):
        a = 0.0 if wd == 'LIKE NEWTON' else 1.0
        Hq = D.H_of(c)
        Lr = [F.per_bin(Hq, halves[rd0][w]) for w in ws]
        dv, _ = D.deviance(Hq, Lr, pairs, cfg['amps'].index(a), (0, 1, 2, 3), (1, 2, 3))
        ref = REFk[('after B1', a, 0)]['wdev']
        wide_p = float(np.mean(ref >= dv[0]))
        if D.wide_rule({(h, r): [wide_p]}):
            wd_wide = 'LIKE NEITHER'
    cw = D.conjunctions([dict(j0, word=wd_wide)])
    L_side = {L: bool(cj[L]) and sw == D.letter_word(L) for L in LET}
    L_wide = {L: bool(cw[L]) for L in LET}
    L_bound = {L: L_wide[L] and sw == D.letter_word(L) for L in LET}
    out(f'  stress {label} sky {k} ({DIRS[d0][1]}): T {j0["T"]:+.2f}; {wd}; wide-bin p in one direction '
        + (f'{wide_p:.3f}' if wide_p is not None else '-') + f' -> {wd_wide}; with the wider box {sw}; letters '
        '(as the trial / with the second reading / after the wide-bin comparison in one direction / both) '
        + ', '.join(f'{L} {bool(cj[L])}/{L_side[L]}/{L_wide[L]}/{L_bound[L]}' for L in LET))
    return dict(k=k, delta=delta, d=d0, status='read', stopped_by=[], word=wd, side_word=sw, T=[j0['T']],
                gof=gof, gof_stop=gof_stop, **{L: cj[L] for L in LET}, wide_p=wide_p, word_wide=wd_wide,
                L_side=L_side, L_wide=L_wide, L_bound=L_bound)


# ------------------------------------------------------------ steps
STAGES = (('as the trial counts it', lambda x, L: bool(x[L])),
          ('with the second reading (upper count)', lambda x, L: x['L_side'][L]),
          ('after the wide-bin comparison in one direction', lambda x, L: x['L_wide'][L]),
          ('after the wide-bin comparison in one direction and the second reading (lower count)',
           lambda x, L: x['L_bound'][L]))
WIDE_NOTE = ('the wide-bin comparison here fires at p < 0.01 in the sky\'s ONE direction; the registered rule needs '
             'p < 0.01 in BOTH directions, so this stage removes MORE letters than the registered rule would: its '
             'wrong-letter counts are LOWER counts. Its reference holds 200 skies (the read\'s 500).')
MAIN_K, EXT_K = (0, 50), (50, 200)
EXT_TRUTHS = ('N+20', 'CT1-20', 'CT08-20')


def check_path(p, what):
    """never a real-class name, never the work directory or an output of the running trial (rates)"""
    a = os.path.normcase(os.path.abspath(p))
    if D.is_real_name(p):
        sys.exit(f'dr4_wb1_decide_stress: the {what} has a real-class name; refused')
    if os.path.basename(a).startswith(os.path.normcase(D.PREFIX['trial'] + 'rates')) or any(
            os.path.normcase(D.PREFIX['trial'] + 'rates') in part_ for part_ in a.split(os.sep)):
        sys.exit(f'dr4_wb1_decide_stress: the {what} lies in the running trial\'s names; refused')


def setup(args, ext=None):
    D.RUN['cls'] = 'trial'
    cfg = D.cfg_of(args.list, args.alias)
    if args.hs:
        cfg['hs'] = tuple(int(x) for x in args.hs.split(','))
    h, r = cfg['hs'][0], D.NESTED
    D.gate_queue(cfg, (D.NESTED,))                 # as rates_step: the queue log of the fits is complete
    th = D.tables_hash(cfg, [(h, r)])
    ident = hashlib.sha256(json.dumps([args.list, bool(args.alias), list(cfg['hs']), SELF_SHA, PROG_SHA, args.nref,
                                       args.ngof, th]).encode('utf-8')).hexdigest()[:16]
    root = args.work or D.DATA_DIR
    work = os.path.join(root, f'{D.PREFIX["trial"]}stress_work_{ident}')
    work_ext = os.path.join(root, f'{D.PREFIX["trial"]}stress_ext_work_{ident}')
    for w_ in (work, work_ext):
        check_path(w_, 'work directory')
        os.makedirs(w_, exist_ok=True)
    ctx = D.context(cfg, 'rates')
    halves, cq = D.unit_tables(cfg, h, r)
    centre = D.box_truths((D.FC_LO0, D.FC_HI0), cfg, cfg['weights'])[0]
    return cfg, h, r, work, work_ext, ctx, halves, cq, centre, th


def put(path, obj):
    """a work file, created exclusively (an existing one is never replaced)"""
    tmp = f'{path}.partial{os.getpid()}'
    with open(tmp, 'wb') as fo:
        pickle.dump(obj, fo)
        fo.flush()
        os.fsync(fo.fileno())
    try:
        D.publish_exclusive(tmp, path)
    except FileExistsError:
        os.remove(tmp)
        sys.exit(f'dr4_wb1_decide_stress: {os.path.basename(path)} exists; nothing written')


def header_lines(cfg, ctx, centre, h, args):
    L = [f'driver_sha256: {SELF_SHA}', f'program_sha256 (calcs/dr4_wb1_decide.py, imported unchanged): {PROG_SHA}',
         f'table set {cfg["list"]}{" (aliased)" if cfg.get("alias_r") else ""}; one unit: H0 {h}, rho nested; '
         f'noise grid {list(cfg["fpmgrid"])}; second widths {list(cfg["wsgrid"])}; weights {list(cfg["weights"])}',
         'NOISE SETTINGS on this grid (the reader\'s setting_nodes; "as DR4" is amplitude-independent):']
    for st in ('as DR4', 'as EDR3', 'pessimistic'):
        for a in (0.0, 1.0):
            nd, notes = F.setting_nodes(cfg, ctx['nodes'], st, a)
            L.append(f'  {st}, amplitude {a:g}: ' + ', '.join(f'Q{q + 1} {cfg["fpmgrid"][nd["node"][q][0]]:g} '
                                                              f'(spread {D.SQ_VALUES[nd["node"][q][1]]:g})' for q in ALLQ)
                     + f'; second width {F.WS_GRID[nd["ws"]]:g}; far-star fraction {D.FF_VALUES[nd["ff"]]:g}; '
                     f'companion motion scale {D.KW_VALUES[nd["kw"]]:g}' + (f' [{"; ".join(notes)}]' if notes else ''))
    L.append(f'CENTRAL VALUES OF A MOCK SKY: f_c {cfg["fcgrid"][centre["ic"]]:g}, f_w = f_c + offset (offset 0 for '
             f'f to o; N+20 +0.20, CT1-20 and CT08-20 -0.20, landing by the program\'s rule), eccentricity weight '
             f'{F.W_CENTRE:g} unless stated, the other nuisances at "as DR4"; one direction per sky (k % 2: even A->B, '
             f'odd B->A); reference skies {args.nref} a side from the close-pair posterior "as DR4"; the wide-bin '
             f'reference {min(D.N_WDEV, args.nref)} skies (the read: {D.N_WDEV})')
    L.append('THE FOUR COUNTS PER LETTER: "as the trial counts it"; "with the second reading (upper count)" (the count '
             'the line "more than 5 of 50" is judged on); "after the wide-bin comparison in one direction"; "after the '
             'wide-bin comparison in one direction and the second reading (lower count)". NOTE: ' + WIDE_NOTE)
    L.append('TRUTHS:')
    for w, T in TRUTHS.items():
        L.append(f'  {w}: amplitude {T["a"]:g}; ' + TEXT[T['kind']].format(**T))
    return L


def gate_ok(work):
    g = os.path.join(work, 'gate.pkl')
    if not os.path.isfile(g):
        return None
    G = pickle.load(open(g, 'rb'))
    return G if G.get('ok') and G.get('self_sha') == SELF_SHA and G.get('prog_sha') == PROG_SHA else None


def gate(args):
    cfg, h, r, work, work_ext, ctx, halves, cq, centre, th = setup(args)
    p = os.path.join(work, 'gate.pkl')
    if os.path.exists(p):
        sys.exit('dr4_wb1_decide_stress: the gate has run in this work directory; nothing written')
    dup = seed_check()
    out(f'seeds of the truths f to o: ' + ('every one distinct' if not dup else f'DUPLICATES {dup[:3]}'))
    t0 = time.time()
    R_prog = D.rates_part(args, cfg, 'N+20', 0, 2)
    R_drv = []
    for k in (0, 1):
        c, delta, base, gofs = draw_rates(cfg, ctx, halves, cq, centre, 'N+20', k)
        R_drv.append(sky_through(args, cfg, ctx, halves, h, r, centre, 'N+20', k, c, delta, base, gofs))
    diff = [(x['k'], f) for x, y in zip(R_prog, R_drv) for f in RATES_FIELDS if repr(x.get(f)) != repr(y.get(f))]
    ok = len(R_prog) == len(R_drv) == 2 and not diff and not dup and D.checks_ok()
    out(f'IDENTITY GATE: the first two skies of N+20 through the program\'s rates_part and through this driver\'s '
        f'loop with the plain draw: {"EQUAL in every field" if not diff else f"DIFFER {diff}"} '
        f'({len(RATES_FIELDS)} fields: {", ".join(RATES_FIELDS)}); {time.time() - t0:.0f} s -> {"PASS" if ok else "FAIL"}')
    put(p, dict(ok=ok, prog=R_prog, drv=R_drv, header=header_lines(cfg, ctx, centre, h, args), self_sha=SELF_SHA,
                prog_sha=PROG_SHA, tables=th, list=cfg['list']))
    # the driver's skies 0 and 1 of N+20 are also its first part of that truth (a')
    put(os.path.join(work, 'part_N+20_0_2.pkl'), dict(truth='N+20', k0=0, k1=2, res=R_drv, self_sha=SELF_SHA))
    if not ok:
        sys.exit(1)


def part(args):
    which, k0, k1 = args.sub[0], int(args.sub[1]), int(args.sub[2])
    lo, hi = EXT_K if args.ext else MAIN_K
    if which not in TRUTHS or not lo <= k0 < k1 <= hi or (args.ext and which not in EXT_TRUTHS):
        sys.exit(f'dr4_wb1_decide_stress: no truth {which} or range {k0}..{k1} in the {"extension" if args.ext else "main set"}')
    cfg, h, r, work, work_ext, ctx, halves, cq, centre, th = setup(args)
    if gate_ok(work) is None:
        sys.exit('dr4_wb1_decide_stress: the identity gate has not passed in this work directory')
    if args.ext and not os.path.isfile(os.path.join(work, 'combined.ok')):
        sys.exit('dr4_wb1_decide_stress: an extension part waits for the main set\'s combine')
    if TRUTHS[which]['a'] not in cfg['truth_amps']:
        sys.exit(f'dr4_wb1_decide_stress: amplitude {TRUTHS[which]["a"]:g} is not in these tables')
    p = os.path.join(work_ext if args.ext else work, f'part_{which}_{k0}_{k1}.pkl')
    if os.path.exists(p):
        sys.exit(f'dr4_wb1_decide_stress: {os.path.basename(p)} exists; nothing written')
    res = []
    for k in range(k0, k1):
        if TRUTHS[which]['kind'] == 'rates':
            c, delta, base, gofs = draw_rates(cfg, ctx, halves, cq, centre, which, k)
        else:
            c, delta, base, gofs = draw_variant(cfg, ctx, halves, cq, centre, which, k)
        res.append(sky_through(args, cfg, ctx, halves, h, r, centre, which, k, c, delta, base, gofs))
    if not D.checks_ok():
        sys.exit(f'dr4_wb1_decide_stress: failed checks {D.failed_checks()}; nothing written')
    put(p, dict(truth=which, k0=k0, k1=k1, res=res, self_sha=SELF_SHA))
    print(f'part {which} {k0}..{k1}: {len(res)} skies', flush=True)


def report_truth(w, v, lines):
    a = TRUTHS[w]['a']
    right = ('LIMIT',) if a == 0.0 else ('DETECTION', 'SUPPORT')
    wrong = ('DETECTION', 'SUPPORT') if a == 0.0 else ('LIMIT',)
    n = len(v)
    st = sum(x['status'] == 'read' for x in v)
    by = {}
    for x in v:
        for kk in x['stopped_by']:
            by[kk] = by.get(kk, 0) + 1
    words = {k: sum(x['word'] == k for x in v) for k in ('LIKE THE LAW', 'LIKE NEWTON', 'LIKE NEITHER', 'UNDECIDED')}
    neither = sum(x['word'] in ('LIKE NEWTON', 'LIKE THE LAW') and x['word_wide'] == 'LIKE NEITHER' for x in v)
    lines.append(f'  {w} (amplitude {a:g}): {n} skies (k {v[0]["k"]}..{v[-1]["k"]}); completed {st}, '
                 f'stopped by the edge rule {n - st} (by clause ' + (', '.join(f'{k} {c}' for k, c in sorted(by.items())) or 'none')
                 + '); words ' + ', '.join(f'{k} {c}' for k, c in words.items())
                 + f'; the wide-bin comparison in one direction (stricter than the registered rule in both directions) '
                 f'answers LIKE NEITHER on {neither} of the {words["LIKE THE LAW"] + words["LIKE NEWTON"]} skies with a '
                 'word of a hypothesis; the second reading\'s word: '
                 + ', '.join(f'{k} {sum(x["side_word"] == k for x in v)}' for k in words))
    for nm, fn in STAGES:
        cnt = {L: sum(fn(x, L) for x in v) for L in LET}
        lost = sum(not any(fn(x, L) for L in right) for x in v)
        wr = sum(any(fn(x, L) for L in wrong) for x in v)
        lines.append(f'    letters {nm}: ' + ', '.join(f'{L} {cnt[L]}' for L in LET)
                     + f'; the right letter ({"/".join(right)}) lost on {lost} of {n}; a wrong letter ({"/".join(wrong)}) '
                     f'on {wr} of {n}' + (' [one-direction wide-bin stage: a LOWER count for the wrong letter]'
                                          if 'wide-bin' in nm else ''))


def collect(workdir, truths, lo, hi):
    """every part of the set exactly once and complete, of this driver; -> {truth: sorted skies} or exit"""
    parts = {}
    for fn in sorted(os.listdir(workdir)):
        if fn.startswith('part_') and fn.endswith('.pkl'):
            x = pickle.load(open(os.path.join(workdir, fn), 'rb'))
            if x.get('self_sha') != SELF_SHA:
                sys.exit(f'dr4_wb1_decide_stress: {fn} was written by another driver; nothing written')
            parts.setdefault(x['truth'], []).append(x)
    res, bad = {}, []
    for w in truths:
        v = sorted((s for p in parts.get(w, []) for s in p['res']), key=lambda s: s['k'])
        ks = [s['k'] for s in v]
        span = sorted(k for p in parts.get(w, []) for k in range(p['k0'], p['k1']))
        if ks != list(range(lo, hi)) or span != ks:
            bad.append((w, len(ks)))
        res[w] = v
    extra = [w for w in parts if w not in truths]
    if bad or extra:
        sys.exit(f'dr4_wb1_decide_stress: the set is not complete exactly once (skies {lo} to {hi - 1}): {bad}; '
                 f'parts of other truths {extra}; nothing written')
    return res


def write_out(args, cfg, lines, suffix):
    body = mask('\n'.join(lines) + '\n')
    outp = args.out or os.path.join(D.DATA_DIR, f'{D.PREFIX["trial"]}stress_{cfg["list"]}{suffix}.txt')
    check_path(outp, 'output')
    D.guard_write(outp)
    tmp = f'{outp}.partial{os.getpid()}'
    with open(tmp, 'wb') as fo:
        fo.write(body.encode('utf-8'))
        fo.flush()
        os.fsync(fo.fileno())
    try:
        D.publish_exclusive(tmp, outp)
    except FileExistsError:
        os.remove(tmp)
        sys.exit(f'dr4_wb1_decide_stress: {os.path.basename(outp)} exists; nothing written')
    print(body, flush=True)
    print(f'written {D.rel(outp)}; SHA-256 {hashlib.sha256(body.encode("utf-8")).hexdigest()}', flush=True)


def combine(args):
    cfg, h, r, work, work_ext, ctx, halves, cq, centre, th = setup(args)
    G = gate_ok(work)
    if G is None:
        sys.exit('dr4_wb1_decide_stress: the identity gate did not pass (or is of another driver); nothing written')
    main_truths = [w for w in TRUTHS if TRUTHS[w]['a'] in cfg['truth_amps']]
    lines = ['WB1 STRESS TRUTHS OUTSIDE THE MODEL (trial class; no pass line). calcs/dr4_wb1_decide_stress.py'
             + (', THE EXTENSION (skies 50 to 199)' if args.ext else ''), f'machine clock {D.stamp()}'] + G['header']
    lines.append('IDENTITY GATE: PASS (the first two skies of N+20 through the program\'s rates_part and through this '
                 'driver\'s loop with the plain draw, equal in every field of rates)')
    lines.append('PER TRUTH (every sky in the denominator; four counts per letter; one direction per sky):')
    if not args.ext:
        R = collect(work, main_truths, *MAIN_K)
        for w in main_truths:
            report_truth(w, R[w], lines)
        write_out(args, cfg, lines, '')
        put(os.path.join(work, 'combined.ok'), dict(self_sha=SELF_SHA))
    else:
        R0 = collect(work, main_truths, *MAIN_K)
        R1 = collect(work_ext, [w for w in EXT_TRUTHS if w in main_truths], *EXT_K)
        for w in R1:
            report_truth(w, R0[w] + R1[w], lines)
        write_out(args, cfg, lines, '_ext')


def check_main(args):
    cfg, h, r, work, work_ext, ctx, halves, cq, centre, th = setup(args)
    if gate_ok(work) is None or not os.path.isfile(os.path.join(work, 'combined.ok')):
        sys.exit('dr4_wb1_decide_stress: the main set is not combined')
    print('the main set is combined', flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['gate', 'part', 'combine', 'check-main'])
    ap.add_argument('sub', nargs='*')
    ap.add_argument('--list', default='h')
    ap.add_argument('--alias', action='store_true')
    ap.add_argument('--hs', default=None)
    ap.add_argument('--ext', action='store_true')
    ap.add_argument('--nref', type=int, default=D.NREF['rates'])
    ap.add_argument('--ngof', type=int, default=D.N_GOF)
    ap.add_argument('--work', default=None, help='a test only: the directory that holds the work directories')
    ap.add_argument('--out', default=None, help='a test only: the combined output')
    ap.add_argument('--test-skies', dest='test_skies', type=int, default=None,
                    help='a test only (with --work): the main set is skies 0..n-1, the extension n..2n-1')
    args = ap.parse_args()
    if args.test_skies:
        if not args.work or args.test_skies < 3:
            sys.exit('dr4_wb1_decide_stress: --test-skies (at least 3) only with --work (a test)')
        global MAIN_K, EXT_K
        MAIN_K, EXT_K = (0, args.test_skies), (args.test_skies, 2*args.test_skies)
    if args.list == D.REAL_LIST:
        sys.exit('dr4_wb1_decide_stress: never on the real table set')
    if (args.nref != D.NREF['rates'] or args.ngof != D.N_GOF) and not args.work:
        sys.exit('dr4_wb1_decide_stress: other sizes only with --work (a test)')
    out(f'WB1 STRESS DRIVER, {args.mode} {" ".join(args.sub)}{" --ext" if args.ext else ""}; driver SHA-256 {SELF_SHA}; '
        f'program {PROG_SHA}; class trial; clock {D.stamp()}')
    {'gate': gate, 'part': part, 'combine': combine, 'check-main': check_main}[args.mode](args)


if __name__ == '__main__':
    main()
