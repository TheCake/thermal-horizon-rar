"""WB5: T_free, the statistic of WB4 with the wide bins' noise node free to differ from the close bin's by one node.

The engine (calcs/dr4_wb1_power_full.py, evidences L450 with marg_q L434) builds T = lnZ(1) - lnZ(0) so:
  Lw[k][q] = per-bin log-likelihood of stratum q at table k (one table per weight), axes
  (B, NB, A, FC, FF, FPM, KW, SQ, WS). For each companion pair p = (ic, iw) and stratum q:
      X_q(p) = sum over the close bin of L at FC = ic  +  sum over the wide bins 1-3 of L at FC = iw,
  both at the SAME (FF, FPM, KW, SQ, WS) node; then logsumexp of X_q over (FPM, SQ) (flat, unnormalised): each
  stratum's noise factor FPM and spread SQ are marginalised per stratum and shared by its close and wide bins.
  The sum over the clean strata (F.CLEAN, set by the frozen decide module from its configuration) is added to the
  log prior lp of the pair, then logsumexp over (table k, pair P, FF, KW, WS): those axes are shared by all strata.
  T uses the clean strata; Tq one clean stratum each; T4 all four strata (the non-clean stratum 3 by the same
  per-stratum marginalisation over (FPM, SQ)).

T_free changes ONE thing, per clean stratum: inside X_q the wide bins are taken at FPM node (i + o) while the close bin
is at node i, with o over the offsets (default -1, 0, +1); offsets that leave the grid are dropped and the kept ones get
flat weight 1/n_i (n_i = number kept at node i):
      X_q^free(i, sq) = C_q(i, sq) + log( (1/n_i) sum_{o kept} exp W_q(i + o, sq) )
then logsumexp over (i, sq) as the engine does. SQ stays shared between the close and wide bins; FF, KW, WS, the pair
and the table stay shared by all strata; the non-clean strata (T4 only) are marginalised exactly as the engine does
(no free offset). With offsets = (0,) every quantity equals the engine's (mode `identity` checks it to 1e-9).

Modes:
  py -X utf8 calcs/dr4_wb5_free.py identity
  py -X utf8 calcs/dr4_wb5_free.py count --part I --nparts N --nper 200 --workdir DIR
  py -X utf8 calcs/dr4_wb5_free.py combine --nparts N --nper 200 --workdir DIR
Nothing is fetched; the frozen programs are imported as libraries only."""
import os
import sys
import time
import json
import pickle
import hashlib
import argparse

for _k in ('WB4_AS_WB3', 'WB4_CFG'):
    if os.environ.get(_k):
        sys.exit(f'dr4_wb5_free: {_k} is set in the environment; the frozen module would honour it at import; refused')

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
CWD0 = os.getcwd()
_argv = sys.argv
sys.argv = [_argv[0]]
import dr4_wb4_decide as D               # noqa: E402  (note: importing the frozen module may change the working directory)
sys.argv = _argv
os.chdir(CWD0)
import numpy as np                       # noqa: E402
from scipy.special import logsumexp      # noqa: E402

F = D.F
D.PRINT['quiet'] = True
MARK3 = os.path.join(ROOT, 'data', 'dr4_wb4_decide_mark3.pkl')
B1PKL = os.path.join(ROOT, 'data', 'dr4_wb4_decide_b1_all.pkl')
OUT_COUNT = os.path.join(ROOT, 'data', 'dr4_wb5_free_count.txt')
# fresh seed base: the frozen program's bases after WB4's raise lie in [1.02e9, 1.2e9) (marks, boot) and
# [2.02e9, 2.2e9) (rates); this one is above both and below 2**32
SEED_FREE = 3_021_261_224
ST = 'after B1'
TRUTHS = (('N', 0.0, 0), ('CT1', 1.0, 0), ('N-noise+1', 0.0, +1), ('CT1-noise-1', 1.0, -1))


def say(s=''):
    print(s, flush=True)


def guard(path):
    b = os.path.basename(path)
    for n in (1, 2, 3, 4):
        assert not b.startswith(f'dr4_wb{n}'), f'refused to write {b}: a frozen name'
    return path


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fi:
        for blk in iter(lambda: fi.read(1 << 22), b''):
            h.update(blk)
    return h.hexdigest()


def relp(p):
    return os.path.relpath(os.path.abspath(p), ROOT).replace(os.sep, '/')


# ------------------------------------------------------------ the statistic
def _wide_free(W, offsets, nf):
    """W (B, A, FF, FPM, KW, SQ, WS) -> the same shape: at node i, log of the flat mean of exp W over i + o kept"""
    out = np.empty_like(W)
    for i in range(nf):
        js = [i + o for o in offsets if 0 <= i + o < nf]
        out[:, :, :, i] = logsumexp(W[:, :, :, js], axis=3) - np.log(len(js))
    return out


def marg_free(Lq, pairs, offsets, free):
    """(B, NB, A, FC, FF, FPM, KW, SQ, WS) -> (B, A, P, FF, KW, WS); engine marg_q with all bins when not free"""
    cb, wb = list(F.CLOSE_BINS), list(F.WIDE_BINS)
    nf = Lq.shape[5]
    res = []
    for ic, iw in pairs:
        C = Lq[:, :, :, ic][:, cb].sum(axis=1)
        W = Lq[:, :, :, iw][:, wb].sum(axis=1)
        if free:
            W = _wide_free(W, offsets, nf)
        res.append(logsumexp(C + W, axis=(3, 5)))
    return np.stack(res, axis=2)


def evidences_free(Lw, pairs, lp, offsets):
    clean, allq = tuple(F.CLEAN), tuple(F.ALLQ)
    cache = {}

    def mq(k, q):
        if (k, q) not in cache:
            cache[(k, q)] = marg_free(Lw[k][q], pairs, offsets, q in clean)
        return cache[(k, q)]

    def lnz(qs):
        S = []
        for k in range(len(Lw)):
            tot = lp[None, None, :, None, None, None]
            for q in qs:
                tot = tot + mq(k, q)
            S.append(tot)
        S = np.stack(S, axis=1)
        z = logsumexp(S, axis=(1, 3, 4, 5, 6))
        return z[:, 1] - z[:, 0]
    return dict(T_free=lnz(clean), Tq_free=np.stack([lnz((q,)) for q in clean], axis=1), T4_free=lnz(allq))


def t_free(Hq, tabs, pairs, lp, offsets=(-1, 0, 1), chunk=100):
    """counts {q: (B, 480)} read with the tables `tabs` (one per weight) and the pairs / log prior of the box ->
    dict(T_free (B,), Tq_free (B, n_clean), T4_free (B,)); see the module docstring.
    Refuses (SystemExit, plain message): an offset set that leaves any noise node without an offset inside the grid,
    non-finite counts, input tables with a non-finite log probability, a non-finite result."""
    offsets = tuple(int(o) for o in offsets)
    for t in tabs:
        nf = t['dims']['sh'][3]
        bad = [i for i in range(nf) if not any(0 <= i + o < nf for o in offsets)]
        if not offsets or bad:
            sys.exit(f'dr4_wb5_free.t_free: offsets {offsets} leave noise node(s) {bad} of {nf} without a valid offset; refused')
        key = id(t)
        if key not in TAB_OK:
            nfin = {q: int((~np.isfinite(t['T'][q][0])).sum()) for q in t['T']}
            if any(nfin.values()):
                sys.exit(f'dr4_wb5_free.t_free: input table has non-finite log probabilities (per stratum {nfin}); '
                         'refused (no zero-cell handling here)')
            TAB_OK[key] = t
    if not all(np.all(np.isfinite(Hq[q])) for q in Hq):
        sys.exit('dr4_wb5_free.t_free: non-finite counts; refused')
    B = next(iter(Hq.values())).shape[0]
    parts = []
    for s in range(0, B, chunk):
        sub = {q: Hq[q][s:s + chunk] for q in Hq}
        Lw = [F.per_bin(sub, t) for t in tabs]
        parts.append(evidences_free(Lw, pairs, lp, offsets))
        del Lw
    res = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    if not all(np.all(np.isfinite(v)) for v in res.values()):
        sys.exit('dr4_wb5_free.t_free: a non-finite result; refused')
    return res


TAB_OK = {}          # tables already checked finite in this process (kept referenced so that id() stays unique)


def brute_T(Hq, tabs, pairs, lp, offsets):
    """independent loop version on a few skies: explicit loops over sky, amplitude, table, pair, stratum, node, spread
    and offset (np.logaddexp accumulation), arrays only over (FF, KW, WS)"""
    clean = tuple(F.CLEAN)
    B = next(iter(Hq.values())).shape[0]
    Lw = [F.per_bin(Hq, t) for t in tabs]
    out = np.zeros(B)
    for b in range(B):
        z = []
        for a in (0, 1):
            acc = -np.inf
            for k in range(len(Lw)):
                for p, (ic, iw) in enumerate(pairs):
                    tot = lp[p]
                    for q in clean:
                        L = Lw[k][q][b]                      # (NB, A, FC, FF, FPM, KW, SQ, WS)
                        nf, nsq = L.shape[4], L.shape[6]
                        sq_acc = -np.inf
                        for i in range(nf):
                            for s in range(nsq):
                                c = sum(L[cbin, a, ic, :, i, :, s, :] for cbin in F.CLOSE_BINS)
                                kept = [i + o for o in offsets if 0 <= i + o < nf]
                                w = -np.inf
                                for j in kept:
                                    w = np.logaddexp(w, sum(L[wbin, a, iw, :, j, :, s, :] for wbin in F.WIDE_BINS))
                                w = w - np.log(len(kept))
                                sq_acc = np.logaddexp(sq_acc, c + w)
                        tot = tot + sq_acc
                    acc = np.logaddexp(acc, logsumexp(tot))
            z.append(acc)
        out[b] = z[1] - z[0]
    return out


# ------------------------------------------------------------ setup
def setup():
    M = pickle.load(open(MARK3, 'rb'))
    cfg = M['cfg']
    pairs, lp = D.box_pairs(M['box'], cfg)
    return M, cfg, pairs, lp


def tabs_of(cfg, h, half):
    halves, cq = D.unit_tables(cfg, h, D.NESTED)
    return [halves[half][w] for w in cfg['weights']], halves, cq


def identity():
    t0 = time.time()
    M, cfg, pairs, lp = setup()
    say(f'IDENTITY: clean strata {tuple(F.CLEAN)}, close bins {F.CLOSE_BINS}, wide bins {F.WIDE_BINS}; box {M["box"]}, '
        f'{len(pairs)} pairs; FPM grid {len(cfg["fpmgrid"])} nodes; weights {cfg["weights"]}')
    worst_eng, worst_free, n = 0.0, 0.0, 0
    worst_ref = 0.0
    keep = None
    nonfinite = False
    for h in cfg['hs']:
        for d in (0, 1):
            tabs, _, _ = tabs_of(cfg, h, F.DIRS[d][3])
            for a in (0.0, 1.0):
                Hc = M['CNT'][(h, D.NESTED, d)][(ST, a)]
                Hq = {q: Hc[q][:6].astype(float) for q in D.ALLQ}
                x = F.read_sky_set(Hq, tabs, pairs, lp, tcw=False)
                y = t_free(Hq, tabs, pairs, lp, offsets=(0,))
                ref = M['REF'][(h, D.NESTED, d)][(ST, a, 0)]
                vals = [y['T_free'], y['Tq_free'], y['T4_free'], x['T'], x['Tq'], x['T4'], ref['T'][:6], ref['Tq'][:6]]
                if not all(np.all(np.isfinite(v)) for v in vals):
                    say(f'  H0 {h} dir {F.DIRS[d][1]} a {a:g}: a NON-FINITE value among the compared ones: FAIL')
                    nonfinite = True
                e1 = max(np.abs(y['T_free'] - x['T']).max(), np.abs(y['Tq_free'] - x['Tq']).max(),
                         np.abs(y['T4_free'] - x['T4']).max())
                e0 = max(np.abs(x['T'] - ref['T'][:6]).max(), np.abs(x['Tq'] - ref['Tq'][:6]).max())
                worst_free, worst_ref, n = max(worst_free, e1), max(worst_ref, e0), n + 6
                say(f'  H0 {h} dir {F.DIRS[d][1]} a {a:g}: 6 stored mock skies; |T_free(offsets 0) - engine| max {e1:.2e}; '
                    f'|engine - stored REF| max {e0:.2e}; T ' + ' '.join(f'{v:+.2f}' for v in x['T']))
                if keep is None:
                    keep = (Hq, tabs)
    ok = (not nonfinite) and bool(worst_free <= 1e-9) and n >= 40
    say(f'IDENTITY GATE: {n} skies, every compared value finite: {not nonfinite}; max |T_free(offsets=(0,)) - engine T| '
        f'(T, Tq, T4) {worst_free:.3e} (line 1e-9): {"PASS" if ok else "FAIL"}; engine vs stored REF max {worst_ref:.3e}')
    # brute force on 2 skies
    Hq, tabs = keep
    H2 = {q: Hq[q][:2] for q in Hq}
    for offs in ((0,), (-1, 0, 1), (-2, -1, 0, 1, 2)):
        bt = brute_T(H2, tabs, pairs, lp, offs)
        vt = t_free(H2, tabs, pairs, lp, offsets=offs)['T_free']
        fin = bool(np.all(np.isfinite(bt)) and np.all(np.isfinite(vt)))
        e = float(np.abs(bt - vt).max())
        good = fin and e <= 1e-9
        say(f'BRUTE FORCE offsets {offs}: loop ' + ' '.join(f'{v:+.6f}' for v in bt) + '; vectorised '
            + ' '.join(f'{v:+.6f}' for v in vt) + f'; finite {fin}; max diff {e:.2e} ({"PASS" if good else "FAIL"})')
        ok = ok and good
    # the refusal of an offset set that leaves a node without a valid offset
    try:
        t_free(H2, tabs, pairs, lp, offsets=(20,))
        say('REFUSAL CHECK offsets (20,): NOT refused: FAIL')
        ok = False
    except SystemExit as ex:
        say(f'REFUSAL CHECK offsets (20,): refused ("{str(ex)[:70]}..."): PASS')
    say(f'identity mode {"PASS" if ok else "FAIL"} in {time.time() - t0:.0f} s')
    return ok


# ------------------------------------------------------------ count
def draw_sky(cfg, B1, name, a, shift, k):
    """one sky: the truth is one joint draw of the real close-pair posterior (b1) of the drawing half at amplitude a,
    as rates_part draws it; delta 0 (wide companion node = land(ic, 0)); the close bin drawn from that truth, the wide
    bins from the same truth with each CLEAN stratum's noise node moved by `shift` (clipped at the grid ends).
    Drawing unit: H0 hs[(k // 2) % 2], direction k % 2 (half DIRS[d][2] drawn, DIRS[d][3] read). Seed
    SEED_FREE + 100_000 * (amplitude code) + k: a noise truth shares the posterior draw and close bin of its central
    truth (paired)."""
    hd = cfg['hs'][(k // 2) % 2]
    d0 = k % 2
    g0 = F.DIRS[d0][2]
    halves, cq = D.unit_tables(cfg, hd, D.NESTED)
    ws = list(cfg['weights'])
    seed = SEED_FREE + 100_000*int(a) + k
    rng = np.random.default_rng(seed)
    nd = D.draw_joint(B1['posterior'][(hd, D.NESTED, g0, a)], rng, 1)[0]
    tr = dict(a=cfg['amps'].index(a), ic=nd['ic'], iw=D.land(cfg, nd['ic'], 0.0), ff=nd['ff'], kw=nd['kw'],
              ws=nd['ws'], node={q: nd['node'][q] for q in D.ALLQ})
    fg = len(cfg['fpmgrid'])
    want = {q: tr['node'][q][0] + shift for q in F.CLEAN}
    clipped = any(not 0 <= v < fg for v in want.values())
    trw = dict(tr, node={q: ((min(max(want[q], 0), fg - 1) if q in F.CLEAN else tr['node'][q][0]), tr['node'][q][1])
                         for q in D.ALLQ})
    c0 = {q: np.array([cq[q][0], 0, 0, 0], dtype=cq[q].dtype) for q in D.ALLQ}
    c1 = {q: np.array([0, cq[q][1], cq[q][2], cq[q][3]], dtype=cq[q].dtype) for q in D.ALLQ}
    Ha, oka = D.draw_rows(halves[g0][ws[nd['k']]], tr, c0, rng, 1)
    Hb, okb = D.draw_rows(halves[g0][ws[nd['k']]], trw, c1, rng, 1)
    H = {q: Ha[q] + Hb[q] for q in D.ALLQ}
    info = dict(k=k, seed=seed, hd=hd, d=d0, clipped=clipped, ok=bool(oka and okb),
                fpm=[cfg['fpmgrid'][tr['node'][q][0]] for q in D.ALLQ],
                fpm_wide=[cfg['fpmgrid'][trw['node'][q][0]] for q in D.ALLQ])
    return H, info


def read_both(cfg, H, d, pairs, lp):
    """the sky read in both H0 units with the other half's tables: {h: (T, T_free, Tq, Tq_free)}"""
    res = {}
    for h in cfg['hs']:
        tabs, _, _ = tabs_of(cfg, h, F.DIRS[d][3])
        x = F.read_sky_set(H, tabs, pairs, lp, tcw=False)
        y = t_free(H, tabs, pairs, lp)
        res[h] = dict(T=x['T'], T_free=y['T_free'], Tq=x['Tq'], Tq_free=y['Tq_free'])
    return res


def count_part(part, nparts, nper, workdir):
    M, cfg, pairs, lp = setup()
    B1 = pickle.load(open(B1PKL, 'rb'))
    assert B1['kind'] == 'b1' and B1['verdict'] == 'PASS' and tuple(B1['box']) == tuple(M['box'])
    ks = [k for k in range(nper) if k % nparts == part]
    rows = []
    t0 = time.time()
    for name, a, shift in TRUTHS:
        for k in ks:
            H, info = draw_sky(cfg, B1, name, a, shift, k)
            r = read_both(cfg, {q: H[q].astype(float) for q in D.ALLQ}, info['d'], pairs, lp)
            rows.append(dict(truth=name, **info, read={h: {kk: np.asarray(v)[0].tolist() if np.ndim(v) > 1 else
                                                         float(np.asarray(v)[0]) for kk, v in r[h].items()}
                                                     for h in r}))
        say(f'part {part}: truth {name} {len(ks)} skies, {time.time() - t0:.0f} s')
    os.makedirs(workdir, exist_ok=True)
    p = guard(os.path.join(workdir, f'dr4_wb5_free_part{part}of{nparts}_n{nper}.pkl'))
    with open(p, 'wb') as fo:
        pickle.dump(dict(rows=rows, part=part, nparts=nparts, nper=nper, seed=SEED_FREE, time=time.time() - t0), fo)
    say(f'part {part} written ({len(rows)} rows) in {time.time() - t0:.0f} s')


def combine(nparts, nper, workdir):
    rows, tsum = [], 0.0
    for part in range(nparts):
        x = pickle.load(open(os.path.join(workdir, f'dr4_wb5_free_part{part}of{nparts}_n{nper}.pkl'), 'rb'))
        rows += x['rows']
        tsum = max(tsum, x['time'])
    M, cfg, pairs, lp = setup()
    hs = cfg['hs']
    L = []
    L.append('WB5 T_free count (calcs/dr4_wb5_free.py count/combine). Mock skies only; no archive call.')
    L.append(f'statistic: T as the engine (calcs/dr4_wb1_power_full.py evidences); T_free: per clean stratum {tuple(F.CLEAN)} '
             'the wide bins at FPM node i+o, o in (-1, 0, +1) kept inside the grid, flat weights; SQ, FF, KW, WS, pair, '
             'table as the engine')
    L.append(f'box {M["box"]}, {len(pairs)} pairs; weights {cfg["weights"]}; FPM grid {list(cfg["fpmgrid"])}')
    L.append(f'seed base {SEED_FREE}; sky k of a truth of amplitude a: seed base + 100000*a + k; drawing unit H0 '
             f'hs[(k//2)%2] of {list(hs)}, direction k%2; each sky read in both H0 units with the other half\'s tables')
    L.append(f'skies per truth {nper}; {nparts} parts; longest part {tsum:.0f} s')
    L.append('truths: one joint draw of the real close-pair posterior (data/dr4_wb4_decide_b1_all.pkl) at the amplitude, '
             'delta 0; N-noise+1 / CT1-noise-1: the wide bins drawn with each clean stratum\'s noise node +1 / -1 '
             '(clipped at the grid end), the close bin from the unshifted truth (rates_part\'s c0/c1 split)')
    L.append('')
    hdr = (f'{"truth":<13}{"n":>5}{"clip":>5}' + ''.join(f'{"medT_" + str(h):>10}{"medTf_" + str(h):>11}' for h in hs)
           + f'{"T>=10":>7}{"&Tf>0":>7}{"&Tf>=5":>8}{"T<=-10":>8}{"&Tf<0":>7}{"&Tf<=-5":>9}')
    L.append(hdr)
    summ = {}
    for name, a, shift in TRUTHS:
        rs = [r for r in rows if r['truth'] == name]
        n = len(rs)
        T = {h: np.array([r['read'][h]['T'] for r in rs]) for h in hs}
        Tf = {h: np.array([r['read'][h]['T_free'] for r in rs]) for h in hs}
        up = np.all([T[h] >= 10 for h in hs], axis=0)
        dn = np.all([T[h] <= -10 for h in hs], axis=0)
        upf0 = up & np.all([Tf[h] > 0 for h in hs], axis=0)
        upf5 = up & np.all([Tf[h] >= 5 for h in hs], axis=0)
        dnf0 = dn & np.all([Tf[h] < 0 for h in hs], axis=0)
        dnf5 = dn & np.all([Tf[h] <= -5 for h in hs], axis=0)
        clip = sum(r['clipped'] for r in rs)
        bad = sum(not r['ok'] for r in rs)
        s = dict(n=n, clip=clip, bad=bad, up=int(up.sum()), upf0=int(upf0.sum()), upf5=int(upf5.sum()),
                 dn=int(dn.sum()), dnf0=int(dnf0.sum()), dnf5=int(dnf5.sum()),
                 med={h: (float(np.median(T[h])), float(np.median(Tf[h]))) for h in hs})
        summ[name] = s
        L.append(f'{name:<13}{n:>5}{clip:>5}' + ''.join(f'{s["med"][h][0]:>+10.2f}{s["med"][h][1]:>+11.2f}' for h in hs)
                 + f'{s["up"]:>7}{s["upf0"]:>7}{s["upf5"]:>8}{s["dn"]:>8}{s["dnf0"]:>7}{s["dnf5"]:>9}')
        if bad:
            L.append(f'  WARNING {name}: {bad} skies with a drawn row missing a bin')
    L.append('')
    L.append('columns: counts of skies; T>=10 / T<=-10 in BOTH H0 readings; &Tf>0 / &Tf<0: and T_free of that sign in both; '
             '&Tf>=5 / &Tf<=-5: and T_free beyond 5 in both. clip: skies where a clean stratum\'s shifted node hit the grid end.')
    L.append('')
    L.append('SHA-256 of the inputs:')
    files = [os.path.join(HERE, 'dr4_wb5_free.py'), os.path.join(HERE, 'dr4_wb4_decide.py'),
             os.path.join(HERE, 'dr4_wb1_power_full.py'), os.path.join(HERE, 'dr4_t3_read.py'), MARK3, B1PKL]
    for f in files:
        L.append(f'  {sha(f)}  {relp(f)}')
    units = [(h, D.NESTED) for h in hs]
    for f in D.table_files(cfg, units):
        L.append(f'  {D.table_sha(f)}  {relp(os.path.join(ROOT, f))}')
    txt = D.mask_paths('\n'.join(L)) + '\n'
    with open(guard(OUT_COUNT), 'w', encoding='utf-8', newline='\n') as fo:
        fo.write(txt)
    with open(guard(os.path.join(workdir, 'dr4_wb5_free_count_summary.json')), 'w') as fo:
        json.dump({k: dict(v, med={str(h): m for h, m in v['med'].items()}) for k, v in summ.items()}, fo, indent=1)
    print(txt)


# ------------------------------------------------------------ count2 (SPEC_ADD3: guard G, rule V2G)
OUT_COUNT2 = os.path.join(ROOT, 'data', 'dr4_wb5_free_count2.txt')
SEED_FREE2 = 4_021_261_225       # used by no earlier count (count 1: 3,021,261,224 + up to 100,199; stress: 7,020,261,223 up)
G_OFFS = (-2, -1, 0, 1, 2)
TRUTHS2 = (('N', 0.0, 'none'), ('CT1', 1.0, 'none'), ('N-wl', 0.0, 'loud'), ('CT1-wl', 1.0, 'loud'),
           ('N-noise+1', 0.0, 'noise+1'), ('CT1-noise-1', 1.0, 'noise-1'))


def draw_sky2(cfg, B1, a, kind, k):
    """as draw_sky (same drawing unit and direction rule), seed SEED_FREE2 + 100_000 * a + k (paired across the truths
    of one amplitude); the wide bins: 'none' the truth itself, 'noise+1'/'noise-1' each clean stratum's noise node
    moved by one (clipped), 'loud' as rates_part() of calcs/dr4_wb4_decide.py builds RATES_WIDTH_KIND 'loud' (its
    else branch: want = [ws + 1] + [node + 2 for clean]; trw = dict(tr, ws=min(ws + 1, nws - 1), node = clean
    min(node + 2, fg - 1), others unchanged)); close bin from tr, wide bins from trw, one generator (c0/c1 split)"""
    hd = cfg['hs'][(k // 2) % 2]
    d0 = k % 2
    g0 = F.DIRS[d0][2]
    halves, cq = D.unit_tables(cfg, hd, D.NESTED)
    ws = list(cfg['weights'])
    seed = SEED_FREE2 + 100_000*int(a) + k
    rng = np.random.default_rng(seed)
    nd = D.draw_joint(B1['posterior'][(hd, D.NESTED, g0, a)], rng, 1)[0]
    tr = dict(a=cfg['amps'].index(a), ic=nd['ic'], iw=D.land(cfg, nd['ic'], 0.0), ff=nd['ff'], kw=nd['kw'],
              ws=nd['ws'], node={q: nd['node'][q] for q in D.ALLQ})
    fg, nws = len(cfg['fpmgrid']), len(cfg['wsgrid'])
    CL = D.CLEAN
    if kind == 'loud':
        want = [tr['ws'] + 1] + [tr['node'][q][0] + 2 for q in CL]
        clamped = want[0] >= nws or any(x >= fg for x in want[1:])
        trw = dict(tr, ws=min(tr['ws'] + 1, nws - 1),
                   node={q: ((min(tr['node'][q][0] + 2, fg - 1) if q in CL else tr['node'][q][0]),
                             tr['node'][q][1]) for q in D.ALLQ})
    elif kind in ('noise+1', 'noise-1'):
        sh = 1 if kind == 'noise+1' else -1
        want = {q: tr['node'][q][0] + sh for q in CL}
        clamped = any(not 0 <= v < fg for v in want.values())
        trw = dict(tr, node={q: ((min(max(want[q], 0), fg - 1) if q in CL else tr['node'][q][0]), tr['node'][q][1])
                             for q in D.ALLQ})
    else:
        trw, clamped = tr, False
    c0 = {q: np.array([cq[q][0], 0, 0, 0], dtype=cq[q].dtype) for q in D.ALLQ}
    c1 = {q: np.array([0, cq[q][1], cq[q][2], cq[q][3]], dtype=cq[q].dtype) for q in D.ALLQ}
    Ha, oka = D.draw_rows(halves[g0][ws[nd['k']]], tr, c0, rng, 1)
    Hb, okb = D.draw_rows(halves[g0][ws[nd['k']]], trw, c1, rng, 1)
    H = {q: Ha[q] + Hb[q] for q in D.ALLQ}
    return H, dict(k=k, seed=seed, hd=hd, d=d0, clipped=bool(clamped), ok=bool(oka and okb))


def read2(cfg, H, d, pairs, lp):
    res = {}
    for h in cfg['hs']:
        tabs, _, _ = tabs_of(cfg, h, F.DIRS[d][3])
        x = F.read_sky_set(H, tabs, pairs, lp, tcw=True)          # Tclose = lnZ(1) - lnZ(0) of the close bin alone
        g = t_free(H, tabs, pairs, lp, offsets=G_OFFS)
        res[h] = dict(T=float(x['T'][0]), Tclose=float(x['Tclose'][0]), S=float(x['T'][0] - x['Tclose'][0]),
                      G=float(g['T_free'][0]))
    return res


def count2_part(part, nparts, nper, workdir):
    M, cfg, pairs, lp = setup()
    B1 = pickle.load(open(B1PKL, 'rb'))
    assert B1['kind'] == 'b1' and B1['verdict'] == 'PASS' and tuple(B1['box']) == tuple(M['box'])
    ks = [k for k in range(nper) if k % nparts == part]
    rows, t0 = [], time.time()
    for name, a, kind in TRUTHS2:
        for k in ks:
            H, info = draw_sky2(cfg, B1, a, kind, k)
            rows.append(dict(truth=name, **info, read=read2(cfg, {q: H[q].astype(float) for q in D.ALLQ},
                                                            info['d'], pairs, lp)))
        say(f'part {part}: truth {name} {len(ks)} skies, {time.time() - t0:.0f} s')
    os.makedirs(workdir, exist_ok=True)
    p = guard(os.path.join(workdir, f'dr4_wb5_free2_part{part}of{nparts}_n{nper}.pkl'))
    with open(p, 'wb') as fo:
        pickle.dump(dict(rows=rows, part=part, nparts=nparts, nper=nper, seed=SEED_FREE2, time=time.time() - t0), fo)
    say(f'part {part} written ({len(rows)} rows) in {time.time() - t0:.0f} s')


def combine2(nparts, nper, workdir, identity_line, out_path=None):
    rows, tmax = [], 0.0
    for part in range(nparts):
        x = pickle.load(open(os.path.join(workdir, f'dr4_wb5_free2_part{part}of{nparts}_n{nper}.pkl'), 'rb'))
        rows += x['rows']
        tmax = max(tmax, x['time'])
    M, cfg, pairs, lp = setup()
    hs = cfg['hs']
    L = ['WB5 count 2 (calcs/dr4_wb5_free.py count2/combine2; WB5 spec addition 3). Mock skies only; no archive call.',
         identity_line,
         f'guard G: T_free with offsets {G_OFFS} (flat over those inside the 14-node grid), per clean stratum {tuple(F.CLEAN)}',
         'T_close: the engine\'s lnZ(1) - lnZ(0) of the clean strata with the close bin alone (evidences, tcw); S = T - T_close',
         'V2: SUPPORT if T >= 10 and S > 0 in both H0 readings; LIMIT if T <= -10 and S < 0 in both. '
         'V2G: V2 and G >= 5 in both (SUPPORT) / G <= -5 in both (LIMIT)',
         f'seed base {SEED_FREE2}; sky k of amplitude a: base + 100000*a + k (paired across the truths of one amplitude); '
         f'drawing unit H0 hs[(k//2)%2] of {list(hs)}, direction k%2; read in both H0 units with the other half\'s tables',
         f'box {M["box"]}, {len(pairs)} pairs; skies per truth {nper}; {nparts} parts; longest part {tmax:.0f} s',
         'wide bins: N-wl/CT1-wl as rates_part() kind loud (clean noise node +2, second width +1, clipped); '
         'noise+1/-1: clean noise node +-1 (clipped); close bin always from the unshifted truth', '']
    # input check before any line is evaluated: exactly nper unique sky indices per truth with the registered seeds,
    # finite T, S and G in every reading, no failed draw
    chk = []
    for name, a, kind in TRUTHS2:
        rs = [r for r in rows if r['truth'] == name]
        ks = sorted(r['k'] for r in rs)
        seeds_ok = all(r['seed'] == SEED_FREE2 + 100_000*int(a) + r['k'] for r in rs)
        fin = all(np.isfinite(r['read'][h][f]) for r in rs for h in hs for f in ('T', 'S', 'G'))
        drawn = all(r['ok'] for r in rs)
        good = ks == list(range(nper)) and seeds_ok and fin and drawn
        chk.append(good)
        L.append(f'INPUT CHECK {name}: {len(rs)} skies, indices 0..{nper - 1} each once {ks == list(range(nper))}, '
                 f'seeds as registered {seeds_ok}, T/S/G finite {fin}, no failed draw {drawn}: {"OK" if good else "FAILED"}')
    if not all(chk):
        for x in L:
            print(x)
        sys.exit('dr4_wb5_free combine2: the input check failed; no line evaluated, nothing written')
    L.append('')
    L.append(f'{"truth":<13}{"n":>4}{"clip":>5}' + ''.join(f'{"T_" + str(h):>8}{"S_" + str(h):>8}{"G_" + str(h):>8}' for h in hs)
             + f'{"V2:SUP":>8}{"LIM":>5}{"none":>6}{"V2G:SUP":>9}{"LIM":>5}{"none":>6}{"wrongV2":>9}{"wrongV2G":>10}')
    S_ = {}
    for name, a, kind in TRUTHS2:
        rs = [r for r in rows if r['truth'] == name]
        n = len(rs)
        g = {f: {h: np.array([r['read'][h][f] for r in rs]) for h in hs} for f in ('T', 'S', 'G')}
        sup = np.all([(g['T'][h] >= 10) & (g['S'][h] > 0) for h in hs], axis=0)
        lim = np.all([(g['T'][h] <= -10) & (g['S'][h] < 0) for h in hs], axis=0)
        supg = sup & np.all([g['G'][h] >= 5 for h in hs], axis=0)
        limg = lim & np.all([g['G'][h] <= -5 for h in hs], axis=0)
        wrong = int(sup.sum()) if a == 0.0 else int(lim.sum())
        wrongg = int(supg.sum()) if a == 0.0 else int(limg.sum())
        right, rightg = (int(lim.sum()), int(limg.sum())) if a == 0.0 else (int(sup.sum()), int(supg.sum()))
        S_[name] = dict(n=n, wrong=wrong, wrongg=wrongg, right=right, rightg=rightg, bad=sum(not r['ok'] for r in rs))
        L.append(f'{name:<13}{n:>4}{sum(r["clipped"] for r in rs):>5}'
                 + ''.join(f'{np.median(g["T"][h]):>+8.2f}{np.median(g["S"][h]):>+8.2f}{np.median(g["G"][h]):>+8.2f}' for h in hs)
                 + f'{int(sup.sum()):>8}{int(lim.sum()):>5}{int(n - sup.sum() - lim.sum()):>6}'
                 + f'{int(supg.sum()):>9}{int(limg.sum()):>5}{int(n - supg.sum() - limg.sum()):>6}{wrong:>9}{wrongg:>10}')
        if S_[name]['bad']:
            L.append(f'  WARNING {name}: {S_[name]["bad"]} skies with a drawn row missing a bin')
    L.append('')
    l1 = all(v['wrongg'] <= 10 for v in S_.values())
    L.append('LINE 1 (wrong letters under V2G at most 10 of 200 in every counted truth): '
             + ', '.join(f'{k} {v["wrongg"]}' for k, v in S_.items()) + f' -> {"PASS" if l1 else "FAIL"}')
    l2 = all(S_[k]['right'] - S_[k]['rightg'] <= 20 for k in ('N', 'CT1'))
    L.append('LINE 2 (right letter on N and CT1 under V2G at most 20 skies below V2 on the same skies): '
             + ', '.join(f'{k} V2 {S_[k]["right"]} V2G {S_[k]["rightg"]} (loss {S_[k]["right"] - S_[k]["rightg"]})'
                         for k in ('N', 'CT1')) + f' -> {"PASS" if l2 else "FAIL"}')
    L.append('')
    L.append('SHA-256 of the inputs:')
    for f in [os.path.join(HERE, 'dr4_wb5_free.py'), os.path.join(HERE, 'dr4_wb4_decide.py'),
              os.path.join(HERE, 'dr4_wb1_power_full.py'), os.path.join(HERE, 'dr4_t3_read.py'), MARK3, B1PKL]:
        L.append(f'  {sha(f)}  {relp(f)}')
    for f in D.table_files(cfg, [(h, D.NESTED) for h in hs]):
        L.append(f'  {D.table_sha(f)}  {relp(os.path.join(ROOT, f))}')
    txt = D.mask_paths('\n'.join(L)) + '\n'
    with open(guard(out_path or OUT_COUNT2), 'w', encoding='utf-8', newline='\n') as fo:
        fo.write(txt)
    print(txt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=('identity', 'count', 'combine', 'count2', 'combine2'))
    ap.add_argument('--out', default=None)
    ap.add_argument('--identity-line', default='identity: see data/dr4_wb5_free_identity2.txt')
    ap.add_argument('--part', type=int, default=0)
    ap.add_argument('--nparts', type=int, default=1)
    ap.add_argument('--nper', type=int, default=200)
    ap.add_argument('--workdir', default=os.path.join(ROOT, 'data', 'dr4_wb5_free_work'))
    a = ap.parse_args()
    if a.mode == 'identity':
        sys.exit(0 if identity() else 1)
    if a.mode == 'count':
        count_part(a.part, a.nparts, a.nper, a.workdir)
    elif a.mode == 'count2':
        count2_part(a.part, a.nparts, a.nper, a.workdir)
    elif a.mode == 'combine2':
        combine2(a.nparts, a.nper, a.workdir, a.identity_line, a.out)
    else:
        combine(a.nparts, a.nper, a.workdir)


if __name__ == '__main__':
    main()
