# -*- coding: utf-8 -*-
"""
WB1: why power mark 3 stopped on the forecast tables, read from STORED results only.

    py -X utf8 calcs/dr4_wb1_mark3_anatomy.py --stored <T> [--rates <rates work directory>] [--kw-ends]

<T> holds the stored results of the full-size trial: the mark 3 result file (dr4_wb1_decide_rehearsal_mark3.pkl), its
work directory (the reference and reach parts), the result of the close-pair step (dr4_wb1_decide_rehearsal_b1_all.pkl).
The rates work directory holds the parts of the error-rate trial (default: the one under data/). The rule functions are
those of calcs/dr4_wb1_decide.py, imported unchanged; nothing is drawn or read anew, and no table is loaded, except with
--kw-ends: then the mock skies of the error-rate trial are drawn again exactly as the trial drew them (its seeds) and the
close-pair posterior of the companion motion scale is computed on each, with the tables of the one unit the trial reads
(H0 67.4, rho nested; about 7 GB).
Output: data/dr4_wb1_mark3_anatomy.txt (no absolute local path: the stored directory reads <T>).
"""
import argparse
import glob
import hashlib
import io
import os
import pickle
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import dr4_wb1_decide as D                                   # noqa: E402  (unchanged)
import numpy as np                                           # noqa: E402

SELF_SHA = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()
OUT = []
DN = {0: 'A->B', 1: 'B->A'}
LAW, NEWT = 'LIKE THE LAW', 'LIKE NEWTON'


def out(s=''):
    OUT.append(str(s))
    print(s, flush=True)


def q_(q):
    return '' if q is None else f' Q{q + 1}'


AXIS = dict(kw='the companion motion scale', fpm='the noise factor', sq='the velocity-scale spread', ws='the second width',
            w='the eccentricity weight', fc='the close-bin companion fraction')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--stored', required=True)
    ap.add_argument('--rates', default=None)
    ap.add_argument('--out', default=os.path.join(D.DATA_DIR, 'dr4_wb1_mark3_anatomy.txt'))
    ap.add_argument('--kw-ends', dest='kw_ends', action='store_true')
    args = ap.parse_args()
    T = os.path.abspath(args.stored)
    work = glob.glob(os.path.join(T, 'dr4_wb1_decide_rehearsal_work_*'))
    rates = args.rates or glob.glob(os.path.join(D.DATA_DIR, 'dr4_wb1_decide_trial_rates_work_*'))[0]
    if len(work) != 1:
        sys.exit('dr4_wb1_mark3_anatomy: exactly one mark 3 work directory is needed in the stored directory')
    work = work[0]
    m3p = os.path.join(T, 'dr4_wb1_decide_rehearsal_mark3.pkl')
    b1p = os.path.join(T, 'dr4_wb1_decide_rehearsal_b1_all.pkl')
    M3 = pickle.load(open(m3p, 'rb'))
    D.SW.update(M3['switches'])
    cfg, st, REF = M3['cfg'], M3['setting'], M3['REF']
    ctx = dict(truths=M3['truths'], setting_truths={st: 'all'})
    units = [(h, r) for h in cfg['hs'] for r in cfg['rs']]
    BOOTR, SETS = {}, {}
    for (h, r) in units:
        for d in (0, 1):
            x = pickle.load(open(os.path.join(work, f'reach_h{h}_r{r}_d{d}.pkl'), 'rb'))
            BOOTR[(h, r, d)], SETS[(h, r, d)] = x['data']
    B1 = pickle.load(open(b1p, 'rb'))
    NB = M3['inputs'].get('nmockboot', 200)
    NS = M3['inputs'].get('nmockstop', 200)
    out('WB1: WHY POWER MARK 3 STOPPED ON THE FORECAST TABLES, READ FROM STORED RESULTS ONLY')
    out(f'script calcs/dr4_wb1_mark3_anatomy.py, SHA-256 {SELF_SHA}; program calcs/dr4_wb1_decide.py (imported for its '
        f'rule functions) {D.PROGRAM_SHA}')
    out(f'mark 3 result <T>/dr4_wb1_decide_rehearsal_mark3.pkl, SHA-256 {D.sha256_file(m3p)}; its verdict {M3["verdict"]}; '
        f'program that wrote it {M3.get("program")}')
    out(f'close-pair step result <T>/dr4_wb1_decide_rehearsal_b1_all.pkl, SHA-256 {D.sha256_file(b1p)}')
    out(f'table set {cfg["list"]}; units {", ".join(f"H0 {h} rho {r}" for h, r in units)}; mock skies with stored resamples '
        f'{NB} per case (100 resamples each), with stored stop sets {NS} per case')
    out('WHAT IS STORED: per mock sky, its 100 resamples read in all six units, and its posterior stop sets in all six '
        'units; the mock sky ITSELF only in its own unit (rho nested): its reads in the other five units were made when '
        'mark 3 was combined and not kept. Every condition "on the sky" below is therefore read in its own unit only, and '
        'every reach below is an UPPER value of the reach with the sky read in all six units. The error-rate trial keeps, '
        'per sky, only the names of the clauses of the edge rule that fired.')

    # ------------------------------------------------------------ 1
    out('\n1. THE STOP AT THE READ ON THE MOCK REAL SKIES (an axis end in the stop sets under BOTH amplitudes, in any unit; '
        'each mock sky is read in its one direction)')
    P1 = {}
    for sh in cfg['hs']:
        for a in (0.0, 1.0):
            for d in (0, 1):
                fire, el, el0, el1 = 0, {}, {}, {}
                for k in range(NS):
                    any_ = False
                    for (h, r) in units:
                        s0, s1 = SETS[(h, r, d)][(sh, a, k)]
                        for e in s0 & s1:
                            el[(h, r) + e] = el.get((h, r) + e, 0) + 1
                            any_ = True
                        for e in s0:
                            el0[e] = el0.get(e, 0) + 1
                        for e in s1:
                            el1[e] = el1.get(e, 0) + 1
                    fire += any_
                P1[(sh, a, d)] = fire/NS
                top = sorted(el.items(), key=lambda kv: -kv[1])[:8]
                out(f'  boost table H0 {sh}, truth amplitude {a:g}, {DN[d]}: fires on {fire} of {NS} ({fire/NS:.3f}); by unit, '
                    'axis, stratum and end: ' + '; '.join(f'H0 {k_[0]} rho {k_[1]}: {AXIS[k_[2]]}{q_(k_[3])} {k_[4]} end {c}'
                                                          for k_, c in top))
                out('      in the stop set under amplitude 0 alone (sky-unit pairs of 1,200): ' + ', '.join(
                    f'{AXIS[e[0]]}{q_(e[1])} {e[2]} {c}' for e, c in sorted(el0.items(), key=lambda kv: -kv[1])[:6])
                    + '; under amplitude 1 alone: ' + ', '.join(
                    f'{AXIS[e[0]]}{q_(e[1])} {e[2]} {c}' for e, c in sorted(el1.items(), key=lambda kv: -kv[1])[:6]))
            p0, p1 = P1[(sh, a, 0)], P1[(sh, a, 1)]
            out(f'  H0 {sh}, truth {a:g}: the read of the same sky in both directions is not stored; it fires in both on at '
                f'most {min(p0, p1):.3f} (the smaller direction), on {p0*p1:.3f} if the two directions fired independently')
    out('  the companion motion scale: nodes ' + ', '.join(f'{x:g}' for x in D.KW_VALUES) + '; the top node is '
        f'{D.KW_VALUES[-1]:g}. The truths of the mock skies are drawn from the close-pair posterior of the half that draws '
        'them; its share on each node (conditioned on the noise "as DR4"), per half and amplitude, and the best node of the '
        'close-pair fit:')
    for (h, r) in units:
        for g in ('A', 'B'):
            for a in (0.0, 1.0):
                cp = B1['posterior'][(h, r, g, a)]
                kw_m = np.zeros(len(D.KW_VALUES))
                for key, pj in cp['pjoint'].items():
                    if pj:
                        kw_m += pj*np.exp(cp['nodes'][key]['shared']).sum(axis=(0, 2))
                nd = B1['bestnode'][(h, r, g, a)]
                out(f'    H0 {h} rho {r} half {g}, amplitude {a:g}: posterior shares ' + '/'.join(f'{x:.2f}' for x in kw_m)
                    + f'; best node {D.KW_VALUES[nd["kw"]]:g}')

    # ------------------------------------------------------------ per-sky arrays
    def sky_arrays(sh, d, a, k):
        W, TT, UQ, DQ = [], [], [], []
        for (h, r) in units:
            Tr, Tq, T4 = BOOTR[(h, r, d)][(sh, a, k)]
            drop = (a, k) if (h, r) == (sh, D.NESTED) else None
            N, C, _, _ = D.refsets(REF, cfg, ctx, st, h, r, d, drop=drop)
            j = D.judge_arr(Tr, Tq, T4, N, C)
            W.append(j['word'])
            TT.append(j['T'])
            UQ.append(np.all(j['Tq'] > 0, axis=1) & (j['T4'] > 0))
            DQ.append(np.all(j['Tq'] < 0, axis=1) & (j['T4'] < 0))
        x = REF[(sh, D.NESTED, d)][(st, a, 0)]
        N, C, Ca, nt = D.refsets(REF, cfg, ctx, st, sh, D.NESTED, d)
        self_in = ('N', 0) if a == 0.0 else ('CT', Ca.index(a)*nt)
        js = D.judge_arr(x['T'][k:k + 1], x['Tq'][k:k + 1], x['T4'][k:k + 1], N, C, self_in=self_in)
        return dict(W=np.array(W, dtype=object), T=np.array(TT), sw=js['word'][0], sT=float(js['T'][0]),
                    sup=bool(np.all(js['Tq'][0] > 0) and js['T4'][0] > 0), sdn=bool(np.all(js['Tq'][0] < 0) and js['T4'][0] < 0),
                    stop=any(bool(SETS[(h, r, d)][(sh, a, k)][0] & SETS[(h, r, d)][(sh, a, k)][1]) for (h, r) in units))
    ARR = {(sh, d, a): [sky_arrays(sh, d, a, k) for k in range(NB)] for sh in cfg['hs'] for d in (0, 1) for a in (0.0, 1.0)}

    # ------------------------------------------------------------ 3
    out(f'\n2. THE REACH, STEP BY STEP (the first {NB} mock skies of each case; cumulative shares; the steps on the sky are '
        'read in its own unit, the steps in the resamples in all six reads)')
    for up, a, thr, nm in ((True, 1.0, D.T_SUP, f'the upward letter with threshold {D.T_SUP:g} (SUPPORT) on skies of the law at 1'),
                           (True, 1.0, D.T_DET, f'the upward letter with threshold {D.T_DET:g} (DETECTION) on skies of the law at 1'),
                           (False, 0.0, D.T_LIM, f'LIMIT (threshold {D.T_LIM:g}) on Newtonian skies')):
        out(f'  {nm}:')
        wd = LAW if up else NEWT
        for sh in cfg['hs']:
            for d in (0, 1):
                S = ARR[(sh, d, a)]
                alive = np.ones(NB, bool)
                steps = []
                c1 = np.array([s['sw'] == wd for s in S]); alive &= c1; steps.append(('the word on the sky', alive.mean()))
                c2 = np.array([((s['sT'] if up else -s['sT']) >= thr) for s in S]); alive &= c2
                steps.append((f'{"T" if up else "-T"} >= {thr:g} on the sky', alive.mean()))
                c3 = np.array([(s['sup'] if up else s['sdn']) for s in S]); alive &= c3; steps.append(('the sign clauses on the sky', alive.mean()))
                c4 = np.array([not s['stop'] for s in S]); alive &= c4; steps.append(('not stopped', alive.mean()))
                c5 = np.array([np.sum(np.all(s['W'] == wd, axis=0)) >= 95 for s in S]); alive &= c5
                steps.append(('the word in every read in at least 95 of 100 resamples', alive.mean()))
                c6 = np.array([np.sum(np.all(s['W'] == wd, axis=0) & np.all((s['T'] if up else -s['T']) >= thr, axis=0)) >= 95
                               for s in S]); alive &= c6
                steps.append(('the word and the threshold in every read in at least 95 of 100', alive.mean()))
                out(f'    H0 {sh} {DN[d]}: ' + ' -> '.join(f'{n_} {v:.3f}' for n_, v in steps)
                    + f'; each alone: the word in 95 of 100 {c5.mean():.3f}, the word and the threshold in 95 of 100 '
                    f'{c6.mean():.3f}, stopped {1 - c4.mean():.3f}')
    out('  T on the sky and in the resamples (quartiles 25/50/75 per cent):')
    for sh in cfg['hs']:
        for d in (0, 1):
            L_, N_ = ARR[(sh, d, 1.0)], ARR[(sh, d, 0.0)]
            qf = lambda v: '/'.join(f'{x:+.1f}' for x in np.percentile(v, [25, 50, 75]))
            out(f'    H0 {sh} {DN[d]}: skies of the law at 1: T on the sky (its own unit) {qf([s["sT"] for s in L_])}, the '
                f'smallest T over the six reads (median over the resamples) {qf([np.median(np.min(s["T"], axis=0)) for s in L_])}; '
                f'Newtonian skies: T on the sky {qf([s["sT"] for s in N_])}, the largest T over the six reads '
                f'{qf([np.median(np.max(s["T"], axis=0)) for s in N_])}; the median bootstrap standard deviation of T per '
                f'read {np.median([np.median(np.std(s["T"], axis=1)) for s in L_ + N_]):.1f}')

    # ------------------------------------------------------------ 4
    out('\n3. ALTERNATIVE FORMS OF THE RULE ON THE SAME STORED SKIES AND RESAMPLES (UPPER values: the sky is read in its own '
        'unit only; minimum to maximum over the two boost tables and the two directions). The right letter: the upward '
        'letter on skies of the law at 1, LIMIT on Newtonian skies; the wrong letter: the same rule on the skies of the other '
        'truth. Every form also requires the word, the threshold and the sign clauses on the sky.')

    def crit(s, up, thr, share, form):
        wd = LAW if up else NEWT
        sgn = s['T'] if up else -s['T']
        wall = np.all(s['W'] == wd, axis=0)
        sky = s['sw'] == wd and ((s['sT'] if up else -s['sT']) >= thr) and (s['sup'] if up else s['sdn'])
        if form == 'wt':
            rs = np.sum(wall & np.all(sgn >= thr, axis=0)) >= share
        elif form == 'w':
            rs = np.sum(wall) >= share
        else:
            rs = np.sum(np.all(sgn > 0, axis=0)) >= share
        return sky and bool(rs)
    FN = {'wt': 'the word and the threshold in every read in', 'w': 'the word in every read in (the threshold on the sky only)',
          'sgn': 'T of the letter\'s sign in every read in (the threshold on the sky only)'}
    for form, shares in (('wt', (95, 90, 80, 68, 50)), ('w', (95,)), ('sgn', (95,))):
        for share in shares:
            for up, thrs in ((True, (10, 5)), (False, (10, 25, 40))):
                for thr in thrs:
                    for withstop in (True, False):
                        right, wrong = [], []
                        for sh in cfg['hs']:
                            for d in (0, 1):
                                for a_, lst in ((1.0 if up else 0.0, right), (0.0 if up else 1.0, wrong)):
                                    lst.append(np.mean([crit(s, up, thr, share, form) and (not s['stop'] if withstop else True)
                                                        for s in ARR[(sh, d, a_)]]))
                        rule = form == 'wt' and share == 95 and thr == 10 and withstop
                        out(f'  {"[THE RULE AS IT STANDS] " if rule else ""}{FN[form]} at least {share} of 100 resamples; '
                            f'{"the upward letter" if up else "LIMIT"} with threshold {thr}; the stop at the read '
                            f'{"counted" if withstop else "not counted"}: reach {min(right):.3f} to {max(right):.3f}; the '
                            f'wrong letter {min(wrong):.3f} to {max(wrong):.3f}')
    out('  the rule as it stands, as mark 3 printed it (the sky read in all six units; the stop at the read judged apart): '
        + '; '.join(f'{nm} {M3["rw"][nm]["lo"]:.3f} to {M3["rw"][nm]["hi"]:.3f}' for nm in ('DETECTION', 'SUPPORT', 'LIMIT')))
    out('  the law at 0.8: no resamples are stored (mark 3 resamples the truths 0 and 1 only)')

    # ------------------------------------------------------------ 2
    out('\n4. THE STOP OF THE EDGE RULE AT THE COMPANION MOTION SCALE IN THE ERROR-RATE TRIAL (one unit, H0 67.4, rho '
        'nested; even sky index: A->B, odd: B->A)')
    parts = {}
    for p in sorted(glob.glob(os.path.join(rates, 'rates_*.pkl'))):
        x = pickle.load(open(p, 'rb'))
        parts.setdefault(x['which'], []).extend(x['res'])
    for w in D.RATES_ALL:
        v = sorted(parts.get(w, []), key=lambda s: s['k'])
        kws = [s for s in v if 'kw_stop' in (s.get('stopped_by') or [])]
        ev = sum(s['k'] % 2 == 0 for s in kws)
        byoff = {}
        for s in kws:
            byoff[round(s['delta'], 2)] = byoff.get(round(s['delta'], 2), 0) + 1
        out(f'  {w}: {len(v)} skies; stopped there {len(kws)} (A->B {ev}, B->A {len(kws) - ev}); by the offset of the '
            'wide-bin companion fraction ' + ', '.join(f'{k_:+.2f} {c}' for k_, c in sorted(byoff.items()))
            + '; other clauses that stopped skies: ' + (', '.join(sorted({c for s in v for c in (s.get('stopped_by') or [])
                                                                          if c != 'kw_stop'})) or 'none'))
    if args.kw_ends:
        kw_ends(parts)
    else:
        out('  which end fired and the posterior share on it: not stored; computed only with --kw-ends (the trial\'s skies '
            'drawn again with its seeds; the tables of one unit loaded)')
    body = '\n'.join(OUT) + '\n'
    for v_, tag in sorted({(T, '<T>'), (T.replace('\\', '/'), '<T>'), (ROOT, '<repo>'), (ROOT.replace('\\', '/'), '<repo>')},
                          key=lambda x: -len(x[0])):
        body = re.sub(re.escape(v_), lambda m: tag, body, flags=re.I)
    if re.search(r'[A-Za-z]:[\\/]', body):
        sys.exit('dr4_wb1_mark3_anatomy: an absolute path is left in the output; nothing written')
    io.open(args.out, 'w', encoding='utf-8', newline='\n').write(body)
    print(f'written {D.rel(args.out)}; SHA-256 {hashlib.sha256(body.encode("utf-8")).hexdigest()}', flush=True)


def kw_ends(parts):
    """the trial's skies drawn again exactly as rates_part draws them; the posterior of the companion motion scale per half
    (the two read amplitudes averaged, as the edge rule reads it) on the registered box; checked against the clauses the
    trial stored"""
    D.RUN['cls'] = 'trial'
    cfg = D.cfg_of('h')
    h, r = cfg['hs'][0], D.NESTED
    ctx = D.context(cfg, 'rates')
    halves, cq = D.unit_tables(cfg, h, r)
    centre = D.box_truths((D.FC_LO0, D.FC_HI0), cfg, cfg['weights'])[0]
    ws = list(cfg['weights'])
    box = (D.FC_LO0, D.FC_HI0)
    pairs, lp = D.box_pairs(box, cfg)
    axes = D.axes_of(cfg, box)
    k_lo, k_hi = D.ends(axes['kw'])
    agree, n_all = 0, 0
    for w in D.RATES_ALL:
        a_true, _ = D.rates_truth(w, 0)
        nd_true = D.F.setting_nodes(cfg, ctx['nodes'], D.RATES_SETTING[w], a_true)[0]
        rows = []
        for s in sorted(parts.get(w, []), key=lambda s: s['k']):
            k = s['k']
            _, delta = D.rates_truth(w, k)
            tr = dict(a=cfg['amps'].index(a_true), ic=centre['ic'], iw=D.land(cfg, centre['ic'], delta), **nd_true)
            H, _, _, _ = D.F.draw_truth(halves[D.DIRS[k % 2][2]][D.F.W_CENTRE], tr, cq, D.rates_seeds(w, k)[0], 1)
            Hc = D.H_of(D.counts_of_H(H, 0), bins=(0,))
            sh_ = {}
            fired = False
            for g in ('A', 'B'):
                Lw = [D.F.per_bin(Hc, halves[g][x], nread=len(cfg['amps'])) for x in ws]
                ps = [D.amp_posteriors(Lw, pairs, lp, cfg['amps'].index(a), (0,), D.box_nodes(box, cfg), axes) for a in (0.0, 1.0)]
                kw = 0.5*(ps[0]['kw'][0] + ps[1]['kw'][0])
                sh_[g] = (float(kw[k_lo]), float(kw[k_hi]))
                fired |= sh_[g][0] > D.STOP_SHARE or sh_[g][1] > D.STOP_SHARE
            stored = 'kw_stop' in (s.get('stopped_by') or [])
            agree += fired == stored
            n_all += 1
            rows.append((k, stored, sh_))
        stop_ = [x for x in rows if x[1]]
        go_ = [x for x in rows if not x[1]]

        def end_of(x):
            lo = max(x[2]['A'][0], x[2]['B'][0])
            hi = max(x[2]['A'][1], x[2]['B'][1])
            return ('low', lo) if lo > hi else ('high', hi)
        ends_ = [end_of(x) for x in stop_]
        bins = lambda v: (sum(0.5 < y <= 0.6 for y in v), sum(0.6 < y <= 0.8 for y in v), sum(y > 0.8 for y in v))
        hi_s = [y for e, y in ends_ if e == 'high']
        lo_s = [y for e, y in ends_ if e == 'low']
        go_max = [max(x[2]['A'][0], x[2]['A'][1], x[2]['B'][0], x[2]['B'][1]) for x in go_]
        out(f'  {w}: stopped {len(stop_)}: at the high end ({D.KW_VALUES[-1]:g}) {len(hi_s)} (share 0.5-0.6 / 0.6-0.8 / above '
            f'0.8: {"/".join(map(str, bins(hi_s)))}), at the low end ({D.KW_VALUES[0]:g}) {len(lo_s)} '
            f'({"/".join(map(str, bins(lo_s)))}); by direction, high end A->B '
            f'{sum(1 for x, (e, _) in zip(stop_, ends_) if e == "high" and x[0] % 2 == 0)}, B->A '
            f'{sum(1 for x, (e, _) in zip(stop_, ends_) if e == "high" and x[0] % 2 == 1)}; the skies not stopped '
            f'({len(go_)}): the larger share on an end of either half, quartiles '
            + ('/'.join(f'{x:.2f}' for x in np.percentile(go_max, [25, 50, 75])) if go_max else '-')
            + f', above 0.4: {sum(y > 0.4 for y in go_max)}')
    out(f'  check: the stop recomputed here agrees with the clauses the trial stored on {agree} of {n_all} skies')


if __name__ == '__main__':
    main()
