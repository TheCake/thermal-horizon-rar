# -*- coding: utf-8 -*-
"""
THE STATISTIC OF WB5 AT SHARES OF VERY ECCENTRIC ORBITS BELOW 0.10, BY CONTINUATION OF THE STORED TABLES.

The plan is the last dated addition of 2026-12-24 of DR4-WB5-LOOK.md ("shares below 0.10 by continuing the tables").
This is a description of data already read, made after the registered T is known: it names no letter, fills no cell and
changes no record. No simulated sky is drawn, so no number has a rate of wrong outcomes. A continued table is not a built
one: tables built at shares of 0 and 0.05 remain the proper check, and what is read here is quoted with the word
"continuation".

The method. A stored table holds, per node, stratum and separation bin (a block), the log probability of each of the 120
cells (20 of velocity, 6 of angle); each block sums to 1. For one population and one H0
  P_hat = sum_k c_k exp(table_k), the coefficients c_k summing to 1;
  cells of P_hat below the smallest value that the tables combined hold in the same block are set to that value;
  the block is normalised again and its logarithm takes the place of a stored table.
After that everything is the frozen path: avg_runs over the three populations of the half, per_bin, and the sums of
calcs/dr4_ws_sens.py (T, S, G with two nodes, ln Z per hypothesis, best nodes). Continued tables live in memory only.

The frozen programs and calcs/dr4_ws_sens.py are imported as libraries; no mode and no writer of theirs is called.

Modes:
  py -X utf8 calcs/dr4_ws_low.py gates   the stored values again, then gates g0 to g3 -> data/dr4_ws_low_gates.txt
  py -X utf8 calcs/dr4_ws_low.py run     once: the gates again, then variants L1 to L4 -> data/dr4_ws_low.txt
"""
import io
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
_argv = sys.argv
sys.argv = [os.path.join(HERE, 'dr4_ws_sens.py')]
import dr4_ws_sens as S                  # noqa: E402  as a library: its modes run only under its own name
sys.argv = _argv
import numpy as np                       # noqa: E402

R5, D, F = S.R5, S.D, S.F
say, rname, READINGS, Failed = S.say, S.rname, S.READINGS, S.Failed
GRID = S.G_SHARED
SENS_TXT = os.path.join(S.DATA, 'dr4_ws_sens.txt')
OUT_GATES = os.path.join(S.DATA, 'dr4_ws_low_gates.txt')
OUT_RUN = os.path.join(S.DATA, 'dr4_ws_low.txt')
V1_TOL = 1e-6
PRINTED = 0.5e-4                         # half a unit of the last printed decimal of the record
TOO_COARSE = 10.0

# name -> (coefficients by stored share, the stored target or None)
GATES = {
    'g0': [('0.5 P(0.10) + 0.5 P(0.20)', {0.10: 0.5, 0.20: 0.5}, 0.15)],
    'g1': [('2 P(0.15) - P(0.20)', {0.15: 2.0, 0.20: -1.0}, 0.10),
           ('2 P(0.20) - P(0.25)', {0.20: 2.0, 0.25: -1.0}, 0.15)],
    'g2': [('3 P(0.20) - 2 P(0.25)', {0.20: 3.0, 0.25: -2.0}, 0.10)],
    'g3': [('1.5 P(0.15) - 0.5 P(0.25)', {0.15: 1.5, 0.25: -0.5}, 0.10)],
}
FORMS = {
    (1, 0.05): ('2 P(0.10) - P(0.15)', {0.10: 2.0, 0.15: -1.0}),
    (1, 0.0): ('3 P(0.10) - 2 P(0.15)', {0.10: 3.0, 0.15: -2.0}),
    (2, 0.05): ('1.5 P(0.10) - 0.5 P(0.20)', {0.10: 1.5, 0.20: -0.5}),
    (2, 0.0): ('2 P(0.10) - P(0.20)', {0.10: 2.0, 0.20: -1.0}),
}
SIX = (0.0, 0.05) + S.SHARES
BEYOND, NOT_BEYOND, UNDECIDED = 'beyond the thresholds', 'not beyond the thresholds', 'not decided by this method'


def write_text(path, text, overwrite):
    """the one writer of this program: its two own names only; to a temporary name, then renamed"""
    assert (path == OUT_GATES and overwrite) or (path == OUT_RUN and not overwrite), 'not a name this program writes'
    tmp = f'{path}.partial{os.getpid()}'
    with open(tmp, 'xb') as fo:
        fo.write(text.encode('ascii'))
        fo.flush()
        os.fsync(fo.fileno())
    if overwrite:
        os.replace(tmp, path)
    else:
        os.rename(tmp, path)             # refuses an existing destination on Windows


# ------------------------------------------------------------ stored and continued tables
def load_cut(X, share, h, p):
    """one stored table of the first two tests through the frozen load_run_x (its checks by value, the sum to 1 of every
    block among them), cut by value to amplitudes 0 and 1 and to the shared grid"""
    G = S.G_FIRST
    cfg = dict(X.cfg, fpmgrid=G['fpm'], kwgrid=G['kw'], wsgrid=G['ws'], weights=(share,))
    tag = f'{S.TAG_SET[share]}{h}w{int(round(share*100)):02d}rnp{p}'
    r = D.load_run_x(cfg, tag, p, share)
    R5.tables_ok()
    S.LOADED[tag] = 2
    for q in F.ALLQ:
        if not np.array_equal(np.asarray(r['D2'][q]).reshape(4, -1).sum(axis=1).astype(np.int64),
                              X.counts[q].reshape(4, -1).sum(axis=1)):
            raise Failed(f'{tag}: its pair counts per stratum and bin are not those of the data')
    if X.lnpi is None:
        X.lnpi = r['LNPI']
    if not np.array_equal(r['LNPI'], X.lnpi):
        raise Failed(f'{tag}: its companion nodes are not those of the other tables')
    assert G['fpm'] == GRID['fpm'] and G['ws'] == GRID['ws']      # only the companion motion factor is cut
    ik = []
    for v in GRID['kw']:
        hit = [i for i, x in enumerate(G['kw']) if abs(x - v) < 1e-12]
        assert len(hit) == 1
        ik.append(hit[0])
    assert [G['kw'][i] for i in ik] == list(GRID['kw'])
    sh, nb, nc = tuple(r['dims']['sh']), r['dims']['nb'], r['dims']['nc']
    want = (3, len(X.fc), 2, len(G['fpm']), len(G['kw']), len(D.SQ_VALUES), len(G['ws']))
    if sh != want or (nb, nc) != (4, 120) or tuple(X.cfg['amps'][:2]) != (0.0, 1.0):
        raise Failed(f'{tag}: axes {sh}, {nb} bins of {nc} cells, not those named in this program')
    new = (2,) + sh[1:4] + (len(ik),) + sh[5:]
    T = {}
    for q in F.ALLQ:
        m, sk = r['T'][q]
        if not np.all(np.isfinite(m)) or sk.any():
            raise Failed(f'{tag}: a log probability that is not finite, or a skipped bin')
        T[q] = (np.ascontiguousarray(np.take(m.reshape(sh + (nb*nc,))[:2], ik, axis=4)).reshape(-1, nb*nc),
                np.zeros((int(np.prod(new)), nb), dtype=bool))
        r['T'][q] = None
    return dict(T=T, dims=dict(r['dims'], sh=new), LNPI=r['LNPI'], D2=r['D2'], fpm=r['fpm'])


def continue_table(X, runs, coef):
    """P_hat of the plan for one population and one H0; runs {share: stored table}. -> a table of the stored form and
    (floored entries, entries, floored entries that hold pairs of the sky in the clean strata, all such entries).
    An entry is one cell of one block; rows of amplitudes 0 and 1 on the shared grid"""
    assert abs(sum(coef.values()) - 1.0) < 1e-12 and set(coef) == set(runs)
    r0 = next(iter(runs.values()))
    nb, nc = r0['dims']['nb'], r0['dims']['nc']
    T, n = {}, np.zeros(4, dtype=np.int64)
    for q in F.ALLQ:
        P, low = 0.0, None
        for w, c in coef.items():
            e = np.exp(runs[w]['T'][q][0]).reshape(-1, nb, nc)
            lo = e.min(axis=2, keepdims=True)
            low = lo if low is None else np.minimum(low, lo)
            P = P + c*e
        del e
        fl = P < low
        P = np.where(fl, low, P)
        P /= P.sum(axis=2, keepdims=True)
        n[0] += np.count_nonzero(fl)
        n[1] += fl.size
        if q in F.CLEAN:
            has = np.asarray(X.counts[q]).reshape(nb, nc) > 0
            n[2] += np.count_nonzero(fl & has[None])
            n[3] += fl.shape[0]*np.count_nonzero(has)
        T[q] = (np.log(P).reshape(-1, nb*nc), np.zeros((P.shape[0], nb), dtype=bool))
        if not np.all(np.isfinite(T[q][0])):
            raise Failed('a continued table with a value that is not finite')
    return dict(T=T, dims=dict(r0['dims']), LNPI=r0['LNPI'], D2=r0['D2'], fpm=r0['fpm']), n


def make_L(X, coef, h, d):
    """the per-bin log likelihood of the sky for one reading, from a stored table ({share: 1}) or a continued one. The
    stored tables of one population are freed before the next; the three tables that the frozen average needs are held"""
    mem = dict(A=F.HALF_A6, B=F.HALF_B6)[D.DIRS[d][3]]
    tabs, n = [], np.zeros(4, dtype=np.int64)
    for p in mem:
        runs = {w: load_cut(X, w, h, p) for w in coef}
        if len(coef) == 1:
            assert list(coef.values()) == [1.0]
            tabs.append(next(iter(runs.values())))
        else:
            t, k = continue_table(X, runs, coef)
            tabs.append(t)
            n += k
        del runs
    tab = F.avg_runs(tabs)
    del tabs
    L = F.per_bin(X.Hq, tab)
    want = (1, 4, 2, len(X.fc), 2, len(GRID['fpm']), len(GRID['kw']), len(D.SQ_VALUES), len(GRID['ws']))
    if any(L[q].shape != want or not np.all(np.isfinite(L[q])) for q in F.ALLQ):
        raise Failed('the per-bin log likelihood has another shape or is not finite')
    return L, n


def join(parts):
    """one array per separation bin, close bin outward -> one array (splice of calcs/dr4_ws_sens.py, one share per bin)"""
    assert len(parts) == 4
    res = {}
    for q in parts[0]:
        res[q] = parts[0][q].copy()
        for b in range(1, 4):
            assert parts[b][q].shape == res[q].shape
            res[q][:, b] = parts[b][q][:, b]
    return res


def say_floor(n4):
    for r in READINGS:
        n = n4[r]
        say(f'    {rname(*r)}: floored cells {n[0]} of {n[1]} ({n[0]/n[1]:.2%}); holding pairs of the sky in the clean '
            f'strata {n[2]} of {n[3]} ({n[2]/n[3]:.2%})')


# ------------------------------------------------------------ the gates
def v1_record():
    """T, S, G and the two ln Z of V1 as printed in data/dr4_ws_sens.txt"""
    txt = io.open(SENS_TXT, encoding='utf-8').read()
    f = r'([-+]?[0-9.]+)'
    rec = {}
    for w in S.SHARES:
        head = f'\nV1 share {w:.2f} in every bin, shared grid\n'
        if txt.count(head) != 1:
            raise Failed(f'V1 at {w:.2f} is not once in data/dr4_ws_sens.txt')
        part = txt.split(head)[1].split('\n\n')[0]
        for h, dr, *v in re.findall(rf'^  H0 (\d+) (A->B|B->A): T {f}; S {f}; G \(two nodes\) {f}; ln Z Newton {f}, law {f}$',
                                    part, re.M):
            rec[(w, int(h), 0 if dr == 'A->B' else 1)] = np.array([float(x) for x in v])
    if len(rec) != 16:
        raise Failed('the sixteen lines of V1 were not found in data/dr4_ws_sens.txt')
    return rec


def five(v):
    return np.array([v['T'], v['S'], v['G'], v['z'][0], v['z'][1]], dtype=float)


def gates(X):
    """V1 again, then g0 to g3. -> the stored arrays {(share, reading)} and the errors e1, e2, e3"""
    rec = v1_record()
    L0, V = {}, {}
    worst_p = worst_l = 0.0
    say('')
    say('THE STORED VALUES AGAIN (V1 of data/dr4_ws_sens.txt: one share in every bin, shared grid)')
    say('two comparisons of T, S, G and both ln Z: with the record, which has four decimals (line: half a unit of the last, '
        f'plus {V1_TOL:g}), and with the unrounded')
    say(f'values of the path of calcs/dr4_ws_sens.py, computed here from the same files (line {V1_TOL:g})')
    for w in S.SHARES:
        for r in READINGS:
            L0[(w, r)], _ = make_L(X, {w: 1.0}, *r)
            v = V[(w, r)] = S.stats([L0[(w, r)]], X.pairs, X.lp)
            old = S.stats([S.cut(S.load_L(X, S.TAG_SET[w], w, S.G_FIRST, *r), S.G_FIRST, GRID)], X.pairs, X.lp)
            a = float(np.max(np.abs(five(v) - rec[(w,) + r])))
            b = float(np.max(np.abs(five(v) - five(old))))
            if not (np.isfinite(a) and np.isfinite(b)):
                raise Failed('a value of V1 that is not finite')
            worst_p, worst_l = max(worst_p, a), max(worst_l, b)
            say(f'  share {w:.2f} {rname(*r)}: T {v["T"]:+.4f}; S {v["S"]:+.4f}; G {v["G"]:+.4f}; largest difference from the '
                f'record {a:.1e}, from the older path {b:.1e}')
    ok = worst_p <= PRINTED + V1_TOL and worst_l <= V1_TOL
    say(f'V1 REPRODUCED: {"PASS" if ok else "FAIL"} (largest difference from the record {worst_p:.2e}, from the older path '
        f'{worst_l:.2e})')
    if not ok:
        raise Failed('the stored values of V1 are not reproduced')
    say('')
    say('THE GATES: T, S, G of the table formed from others, minus those of the stored table at the target share')
    err = {}
    for g, items in GATES.items():
        for words, coef, target in items:
            say(f'  {g}: {words} against the stored {target:.2f}')
            n4 = {}
            for r in READINGS:
                L, n4[r] = make_L(X, coef, *r)
                v, t = S.stats([L], X.pairs, X.lp), V[(target, r)]
                dv = [float(v[k] - t[k]) for k in 'TSG']
                if not np.all(np.isfinite(dv)):
                    raise Failed(f'{g}: a difference that is not finite')
                err[g] = max([err.get(g, 0.0)] + [abs(x) for x in dv])
                say(f'    {rname(*r)}: T {v["T"]:+.4f} ({dv[0]:+.4f}); S {v["S"]:+.4f} ({dv[1]:+.4f}); G {v["G"]:+.4f} '
                    f'({dv[2]:+.4f})')
            say_floor(n4)
    say('')
    say(f'g0 (between two stored shares, no continuation; not an error of a form): largest absolute difference {err["g0"]:.4f}')
    e = {'e1': err['g1'], 'e2': err['g2'], 'e3': err['g3']}
    for k, words in (('e1', 'form 1, one step (share 0.05)'), ('e2', 'form 1, two steps (share 0)'),
                     ('e3', 'form 2 (share 0.05; at share 0 the larger of e2 and e3 is used)')):
        say(f'{k} = {e[k]:.4f}, {words}: {"TOO COARSE" if e[k] > TOO_COARSE else "not too coarse"} (line {TOO_COARSE:g})')
    say(f'form 2 at share 0: error {max(e["e2"], e["e3"]):.4f}: '
        f'{"TOO COARSE" if max(e["e2"], e["e3"]) > TOO_COARSE else "not too coarse"}')
    if min(e.values()) > TOO_COARSE:
        say('all forms are too coarse: nothing is read at all and the tables have to be built')
    return L0, e


# ------------------------------------------------------------ the variants
def error_of(form, shares, e):
    """the error of a variant: the largest of the errors of the continued tables in it"""
    m = {(1, 0.05): e['e1'], (1, 0.0): e['e2'], (2, 0.05): e['e3'], (2, 0.0): max(e['e2'], e['e3'])}
    return max(m[(form, w)] for w in shares if w < 0.10)


def sentence(res, e):
    """one of the three sentences of the plan; None where the form is too coarse"""
    if e > TOO_COARSE:
        return None
    v = list(res.values())
    if all(x['T'] + e <= S.T_MAX and x['S'] + e < 0 and x['G'] + e <= S.G_MAX for x in v):
        return BEYOND
    if any(x['T'] - e > S.T_MAX or x['S'] - e >= 0 or x['G'] - e > S.G_MAX for x in v):
        return NOT_BEYOND
    return UNDECIDED


def variant(X, name, make, share_text):
    """one variant in the four readings; make(reading) -> list of arrays, share_text one text per array"""
    say('')
    say(name)
    res = {}
    for r in READINGS:
        Ls = make(r)
        assert len(Ls) == len(share_text)
        v = res[r] = S.stats(Ls, X.pairs, X.lp)
        say(f'  {rname(*r)}: T {v["T"]:+.4f}; S {v["S"]:+.4f}; G (two nodes) {v["G"]:+.4f}; ln Z Newton {v["z"][0]:.4f}, '
            f'law {v["z"][1]:.4f}')
        for ai in (0, 1):
            nd = D.profile_fit(Ls, X.pairs, ai, S.ALLB, S.ALLB)[1][0]
            rest = S.node_text(dict(nd, w=0), X, GRID, [(0.0, 0.0)]).split('; ', 1)[1]      # its share text is replaced
            say(f'    best {S.HYP[ai]}: share {share_text[nd["w"]]}; ' + rest)
    say(f'  thresholds (T <= -10, S < 0, G <= -5) met in all four readings, no error allowed for: '
        f'{"yes" if all(S.met(v) for v in res.values()) else "NO"}')
    return res


def variants(X, L0, e):
    LF = {}
    say('')
    say('THE CONTINUED TABLES')
    for (form, w), (words, coef) in FORMS.items():
        say(f'  form {form}, share {w:g}: {words}')
        n4 = {}
        for r in READINGS:
            LF[(form, w, r)], n4[r] = make_L(X, coef, *r)
        say_floor(n4)

    def L(form, w, r):
        return L0[(w, r)] if w >= 0.10 else LF[(form, w, r)]
    say('')
    say('Newton = amplitude 0, law = amplitude 1; T = ln Z law - ln Z Newton, negative favours Newton. Best nodes as in '
        'data/dr4_ws_sens.txt; * = an end of its grid.')
    plan = [(f'L1 share {w:g} in every bin', (w,)*4) for w in (0.05, 0.0)]
    plan += [(f'L2 share {c:.2f} in the close bin (stored), {w:g} in the wide bins', (c, w, w, w))
             for c in (0.10, 0.15, 0.20) for w in (0.05, 0.0)]
    l3 = [(0.10, 0.10, 0.0, 0.0), (0.10, 0.10, 0.05, 0.0)]
    plan += [(f'L3 {name} set, bin by bin from the close bin outward: ' + ', '.join(f'{w:g}' for w in ws), ws)
             for name, ws in zip(('first', 'second'), l3)]
    got, by_form = {}, {1: {}, 2: {}}
    for form in (1, 2):
        for name, ws in plan:
            text = f'{ws[0]:g} in every bin' if len(set(ws)) == 1 else 'by bin ' + ' '.join(f'{w:g}' for w in ws)
            res = variant(X, f'{name}; form {form}', lambda r, ws=ws, form=form: [join([L(form, w, r) for w in ws])], [text])
            er = error_of(form, ws, e)
            got[(name, form)] = (sentence(res, er), er)
            if len(set(ws)) == 1:
                by_form[form][f'{ws[0]:.2f}'] = res
        name = 'L4 flat average of the evidence over the six shares 0, 0.05, 0.10, 0.15, 0.20, 0.25'
        res = variant(X, f'{name}; form {form}', lambda r, form=form: [L(form, w, r) for w in SIX],
                      [f'{w:g}{"*" if w in (SIX[0], SIX[-1]) else ""}' for w in SIX])
        er = error_of(form, SIX, e)
        got[(name, form)] = (sentence(res, er), er)
        six = {f'{w:.2f}': (by_form[form][f'{w:.2f}'] if w < 0.10 else
                            {r: S.stats([L0[(w, r)]], X.pairs, X.lp) for r in READINGS}) for w in SIX}
        S.say_preferred(f'WHICH OF THE SIX SHARES EACH HYPOTHESIS PREFERS (one share for all bins); form {form}. No measurement '
                        'of the share', six)

    say('')
    say('THE READING FIXED IN THE PLAN (a variant is read only if both forms give the same sentence)')
    names = [n for n, _ in plan] + [name]
    final = {}
    for n in names:
        for form in (1, 2):
            s, er = got[(n, form)]
            say(f'  {n}; form {form}: ' + (s if s else 'the form is too coarse, not read') + f' (error {er:.4f})')
        a, b = got[(n, 1)][0], got[(n, 2)][0]
        final[n] = None if a is None or b is None else a if a == b else 'the forms disagree'
        say('    -> ' + (final[n] or 'nothing is read (a form is too coarse)'))
    main = [n for n in names if n.startswith(('L1', 'L2', 'L3 first'))]
    assert len(main) == 9
    bad = [n for n in main if final[n] == NOT_BEYOND]
    say('  the whole (L1 at 0.05 and 0, the six of L2, the first set of L3; the second set of L3 and L4 are not part of it):')
    if min(e.values()) > TOO_COARSE:
        say('  all forms are too coarse: nothing is read at all and the tables have to be built')
    elif all(final[n] == BEYOND for n in main):
        say('  by continuation of the tables the three numbers stay beyond their thresholds down to a share of 0')
    elif bad:
        say('  by continuation of the tables the outcome of the rule depends on the share below 0.10: ' + '; '.join(bad))
    else:
        say('  not decided; the tables have to be built')


# ------------------------------------------------------------ the modes
def say_head(X, title):
    say(title)
    say('plan: DR4-WB5-LOOK.md, dated addition of 2026-12-24, 05:29 UTC; a description of data already read: no letter, no cell')
    say('no simulated sky is drawn, so no number has a rate of wrong outcomes; a continued table is not a built one')
    say(f'started {R5.stamp()}')
    for nm in ('dr4_ws_low.py', 'dr4_ws_sens.py', 'dr4_wb5_read.py', 'dr4_wb5_free.py', 'dr4_wb4_decide.py',
               'dr4_wb1_power_full.py'):
        say(f'program calcs/{nm} SHA-256 {R5.sha_file(os.path.join(HERE, nm))}')
    say(f'data {R5.rel(R5.REAL_DATA)} SHA-256 {X.data_sha}')
    say(f'record data/dr4_ws_sens.txt SHA-256 {R5.sha_file(SENS_TXT)}')


CAUGHT = (Failed, SystemExit, RuntimeError, AssertionError, OSError, MemoryError)


def gates_mode():
    ok = False
    try:
        X = S.setup()
        say_head(X, 'GATES of the continuation of the tables below a share of 0.10: stored tables only; no new share is computed')
        gates(X)
        say('')
        S.say_guard()
        S.say_tables()
        ok = True
    except CAUGHT as x:
        say(f'STOPPED: FAIL: {type(x).__name__}: {x}'.encode('ascii', 'replace').decode())
    S.end_line()
    say(f'RESULT: {"PASS" if ok else "FAIL"}')
    write_text(OUT_GATES, '\n'.join(S.LINES) + '\n', overwrite=True)
    sys.exit(0 if ok else 1)


def run_mode():
    if os.path.exists(OUT_RUN):
        sys.exit('dr4_ws_low: data/dr4_ws_low.txt exists; the run is made once and never overwritten')
    S.ECHO['on'] = False                 # nothing is shown before the record is complete
    try:
        X = S.setup()
        say_head(X, 'THE STATISTIC OF WB5 AT SHARES BELOW 0.10, BY CONTINUATION OF THE TABLES')
        L0, e = gates(X)
    except CAUGHT as x:
        print('\n'.join(S.LINES))
        sys.exit(f'dr4_ws_low: the gates were not completed ({R5.mask(x)}); no variant is computed, nothing is written')
    variants(X, L0, e)
    say('')
    S.say_guard()
    S.say_tables()
    S.end_line()
    text = '\n'.join(S.LINES) + '\n'
    write_text(OUT_RUN, text, overwrite=False)
    print(text)
    print(f'written data/dr4_ws_low.txt SHA-256 {R5.sha_file(OUT_RUN)}')


if __name__ == '__main__':
    if sys.argv[1:] == ['gates']:
        gates_mode()
    elif sys.argv[1:] == ['run']:
        run_mode()
    else:
        sys.exit('usage: py -X utf8 calcs/dr4_ws_low.py gates | run')
