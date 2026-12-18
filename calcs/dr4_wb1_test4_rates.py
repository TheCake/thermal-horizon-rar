# -*- coding: utf-8 -*-
"""
WB1, TEST 4: the rates of the three outcome words on mock skies, on the tables
of a named list (h: the full configuration, twelve options = six units x two
halves; f: the reduced stand-in tables, four options, for a small test).
Description only: Test 4 moves no cell in this test (PREREG-DR4-WB1.md,
Section 11). Trial class only; no real-class name is read or written.

The reading rule is calcs/dr4_wb1_test4.py itself, imported unchanged: the
expectation (all_units: the close-pair posterior, the log-linear and the flat
ln v shares), the per-pair values and their check (pairs_from_cells,
pairs_check, counts_of), the tails and the word (word_of_sky). Nothing of its
arithmetic is copied here; this file only draws the mock skies and counts.

Mock skies: per boost table (H0 67.4 and 73.0) a central truth (f_c 0.20,
f_w 0.20, eccentricity weight 0.15) under Newton (amplitude 0) and under the
law at its predicted strength (amplitude 1), drawn from half A of the table
set with the error correlation 'nested', with the noise "as DR4": per
stratum the noise factor 1.2 / 0.9 / 3.0 / 3.0 (list h; 1.2 / 1.2 / 3.0 / 3.0
on the reduced grid of list f, which has no node 0.9) and the second width
0.045 km/s; the far-star fraction, the companion motion scale and the
per-stratum velocity-scale spread drawn at random per sky. Pair counts per
stratum and bin: those stored with the tables (the stand-in data side of the
candidate list). Every mock pair gets exact values; the speed inside a cell
of the band's region follows one of three densities (flat in ln v; falling
as exp(-4x); a monotone cubic through the truth's own cell probabilities).

MODES (run from the repository root)
  py -X utf8 calcs/dr4_wb1_test4_rates.py skies <list f|h> <nsky> <outdir>
  py -X utf8 calcs/dr4_wb1_test4_rates.py part <list> <k> <n> <outdir>
  py -X utf8 calcs/dr4_wb1_test4_rates.py combine <list> <outdir>
  skies: the mock skies (nsky per truth), outdir/skies.npz. part k of n: the
  expectations of every sky under the units given to part k (units dealt in
  turn), outdir/part_<k>_of_<n>.npz. combine: the words and their rates;
  list h writes data/dr4_wb1_test4_rates_h.txt (never overwritten), list f
  writes outdir/dr4_wb1_test4_rates_f.txt. The outdir must exist, be outside
  data/ or carry 'trial' or 'rates' in its name.
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '1'
import hashlib
import io
import json
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import numpy as np                                            # noqa: E402
import dr4_wb1_test4 as T4                                    # noqa: E402  (unchanged)

SEED = 20261241                      # this driver's own seed constant
LISTS = ('f', 'h')                   # trial lists only; q (real) is refused
ASDR4 = {'h': (1.2, 0.9, 3.0, 3.0), 'f': (1.2, 1.2, 3.0, 3.0)}
WS_ASDR4 = 0.045
WS_GRID = (0.0, 0.045, 0.10, 0.20)
VARS = (T4.THE, ('close', 'lnv'))
T0 = time.time()
SELF_SHA = hashlib.sha256(open(os.path.abspath(__file__), 'rb').read()).hexdigest()
T4_SHA = hashlib.sha256(open(os.path.abspath(T4.__file__), 'rb').read()).hexdigest()
OUT_H = os.path.join(ROOT, 'data', 'dr4_wb1_test4_rates_h.txt')


def die(msg):
    print(f'dr4_wb1_test4_rates: {msg}; nothing written')
    sys.exit(3)


def check_outdir(d):
    d = os.path.abspath(d)
    if not os.path.isdir(d):
        die('the output directory does not exist')
    datad = os.path.normcase(os.path.join(ROOT, 'data'))
    nd = os.path.normcase(d)
    if (nd == datad or nd.startswith(datad + os.sep)) and not any(w in os.path.basename(d) for w in ('trial', 'rates')):
        die('an output directory in data/ must carry trial or rates in its name')
    if any(os.path.normcase(os.path.abspath(p)).startswith(nd + os.sep)
           for p in list(T4.REAL_NAMES.values()) + list(T4.GATES.values())):
        die('the output directory holds real-class names')
    return d


def cfg_of(lst):
    if lst not in LISTS:
        die(f'list {lst!r}: trial lists only ({LISTS})')
    return dict(T4.CFG[lst])


def units(cfg):
    return [(h, r) for h in cfg['hs'] for r in cfg['rs']]


def gate(cfg):
    """list h: the queue-log gate of the forecast set (the program's own gate_queue)"""
    if cfg['qlog'] is not None:
        bad = T4.gate_queue(cfg)
        if bad:
            die(f'queue log of list {cfg["list"]}: {len(bad)} table ids missing or failed, e.g. {bad[:3]}')


def head(mode, lst):
    return [f'WB1 TEST 4 RATES (calcs/dr4_wb1_test4_rates.py {mode}, list {lst}; description only, Test 4 moves '
            f'no cell, PREREG-DR4-WB1.md, Section 11)',
            f'driver_sha256: {SELF_SHA}', f'program_sha256 (calcs/dr4_wb1_test4.py, imported): {T4_SHA}',
            f'seed: {SEED}']


# ------------------------------------------------------------ skies
def skies(lst, nsky, outdir):
    cfg = cfg_of(lst)
    gate(cfg)
    outp = os.path.join(outdir, 'skies.npz')
    if os.path.exists(outp):
        die(f'{os.path.basename(outp)} exists')
    cq, why = T4.stored_counts(cfg)
    if cq is None:
        die(why)
    T4.USE_CACHE[0] = False
    rng = np.random.default_rng(SEED)
    truths = [(674, 0, 'Newton'), (674, 1, 'law'), (730, 0, 'Newton'), (730, 1, 'law')]
    H_all, NB_all, lab = [], [], []
    for h, ai, name in truths:
        tA = T4.load_half(cfg, h, 0.15, 'n', T4.HALVES[0][1])
        sh, na = tA['sh'], len(tA['amps'])
        fc = list(tA['fcgrid'])
        fpm = list(tA['fpm'])
        ic = fc.index(0.20)
        fpq = [fpm.index(v) for v in ASDR4[lst]]
        wsi = WS_GRID.index(WS_ASDR4)
        for k in range(nsky):
            ff, kw = rng.integers(0, sh[1]), rng.integers(0, sh[3])
            one, pw = {}, {}
            for q in T4.ALLQ:
                sq = rng.integers(0, sh[4])
                row = int(np.ravel_multi_index((ai, ic, ff, fpq[q], kw, sq, wsi), (na,) + sh))
                p = np.exp(tA['T'][q][row]).reshape(T4.NB, T4.NC)
                p = p/p.sum(axis=1, keepdims=True)
                pw[q] = p
                one[q] = np.concatenate([rng.multinomial(int(cq[q][b]), p[b]) for b in range(T4.NB)]).astype(float)
            nbd = []
            for dn in T4.DENSITIES:
                d = T4.pairs_from_cells(rng, one, dn, Pw=pw)
                if T4.pairs_check(d):
                    die('a mock pair does not recompute its cell')
                Hc, _, _, nb, _, _ = T4.counts_of(d)
                if not all(np.array_equal(Hc[q][0], one[q]) for q in T4.ALLQ):
                    die('the per-pair histogram differs from the drawn cells')
                nbd.append(nb)
            H_all.append(np.stack([one[q] for q in T4.ALLQ]))
            NB_all.append(nbd)
            lab.append(f'{name} H{h}')
        del tA
    np.savez(outp, H=np.array(H_all), nb=np.array(NB_all, dtype=np.int64), labels=np.array(lab),
             densities=np.array(T4.DENSITIES), nsky=nsky, lst=lst, seed=SEED)
    print(f'skies: {len(lab)} mock skies ({nsky} per truth) -> {os.path.basename(outp)}; '
          f'{time.time() - T0:.0f} s')


# ------------------------------------------------------------ part
def part(lst, k, n, outdir):
    cfg = cfg_of(lst)
    gate(cfg)
    if not (1 <= k <= n):
        die('part k of n: 1 <= k <= n')
    outp = os.path.join(outdir, f'part_{k}_of_{n}.npz')
    if os.path.exists(outp):
        die(f'{os.path.basename(outp)} exists')
    with np.load(os.path.join(outdir, 'skies.npz')) as z:
        if str(z['lst']) != lst or int(z['seed']) != SEED:
            die('skies.npz is of another list or seed')
        H = z['H']
    S = H.shape[0]
    Hq = {q: H[:, q, :] for q in T4.ALLQ}
    Nq = {q: Hq[q].reshape(S, T4.NB, T4.NC).sum(axis=2) for q in T4.ALLQ}
    mine = units(cfg)[k - 1::n]
    T4.USE_CACHE[0] = False
    save, meta = {}, {}
    for h, r in mine:
        E, _, mt, g8, paths = T4.all_units(dict(cfg, hs=(h,), rs=(r,)), Hq, Nq, None)
        for key, res in E.items():
            for var in VARS:
                for ai in range(len(mt[key][2])):
                    save[f'{key[0]}|{key[1]}|{var[0]}|{var[1]}|{ai}'] = res[var + (ai,)][0]
            meta[f'{key[0]}|{key[1]}'] = dict(dev=float(mt[key][0]), amps=list(mt[key][2]), nan=bool(mt[key][3]),
                                             g8=float(max(g8)))
        print(f'part {k}/{n}: unit H{h} r{r} done; {time.time() - T0:.0f} s', flush=True)
    np.savez(outp, meta=np.array(json.dumps(meta)), **{f'e{i}': v for i, v in enumerate(save.values())},
             keys=np.array(list(save.keys())))
    print(f'part {k}/{n}: {len(mine)} units, {len(save)} arrays -> {os.path.basename(outp)}; '
          f'{time.time() - T0:.0f} s')


# ------------------------------------------------------------ combine
def combine(lst, outdir):
    cfg = cfg_of(lst)
    outp = OUT_H if lst == 'h' else os.path.join(outdir, f'dr4_wb1_test4_rates_{lst}.txt')
    if os.path.exists(outp):
        die(f'{T4.rel(outp)} exists')
    with np.load(os.path.join(outdir, 'skies.npz')) as z:
        nb, labels, nsky = z['nb'], [str(x) for x in z['labels']], int(z['nsky'])
        dens = [str(x) for x in z['densities']]
    E, meta = {}, {}
    for f_ in sorted(os.listdir(outdir)):
        if f_.startswith('part_') and f_.endswith('.npz'):
            with np.load(os.path.join(outdir, f_)) as z:
                meta.update(json.loads(str(z['meta'])))
                for i, key in enumerate(z['keys']):
                    u, hn, nu, ru, ai = str(key).split('|')
                    E.setdefault((u, hn), {})[(nu, ru, int(ai))] = (z[f'e{i}'], None)
    want = [(f'H{h} r{r}', hn) for h, r in units(cfg) for hn, _ in T4.HALVES]
    if sorted(E) != sorted(want):
        die(f'options present {sorted(E)}, needed {sorted(want)}')
    E = {key: E[key] for key in want}                      # a fixed order of the options
    L = head('combine', lst)
    L.append(f'options: {len(E)} = {len(units(cfg))} units (boost table H0 x error-correlation option) x 2 halves; '
             f'mock skies {len(labels)} ({nsky} per truth); densities {dens}')
    bad = [k for k, m in meta.items() if not (m['dev'] < 1e-9 and not m['nan'] and m['g8'] < 1e-9)]
    L.append(f'checks: probabilities sum to 1 and marg_q equals the close-bin sum in every option: '
             f'{"PASS" if not bad else "FAIL " + str(bad)}')
    S = len(labels)
    rates = {}
    for var in VARS:
        for di, dn in enumerate(dens):
            for t in sorted(set(labels), key=labels.index):
                idx = [s for s in range(S) if labels[s] == t]
                cnt = {w: 0 for w in T4.WORDS}
                for s in idx:
                    n = int(nb[s, di])
                    cnt[T4.word_of_sky(E, E, var, s, n, n)[0]] += 1
                rates[(var, dn, t)] = {w: c/len(idx) for w, c in cnt.items()}
    for var in VARS:
        L.append('')
        L.append(f'{"THE TEST: close-pair posterior, log-linear shares" if var == T4.THE else "beside: close-pair posterior, flat ln v shares"}'
                 f' -- supporting / silent / contradicting')
        for dn in dens:
            for t in sorted(set(labels), key=labels.index):
                r_ = rates[(var, dn, t)]
                L.append(f'  density {dn:<6} truth {t:<12}: {r_["supporting"]:.3f} / {r_["silent"]:.3f} / '
                         f'{r_["contradicting"]:.3f}')
    law = [t for t in sorted(set(labels), key=labels.index) if t.startswith('law')]
    newt = [t for t in sorted(set(labels), key=labels.index) if t.startswith('Newton')]
    L.append('')
    L.append('QUOTED LINE: contradicting under the law (log-linear), per density and boost table: '
             + '; '.join(f'{dn} ' + ' / '.join(f'{rates[(T4.THE, dn, t)]["contradicting"]:.3f}' for t in law)
                         for dn in dens)
             + ' (H0 67.4 / 73.0); under Newton '
             + '; '.join(f'{dn} ' + ' / '.join(f'{rates[(T4.THE, dn, t)]["contradicting"]:.3f}' for t in newt)
                         for dn in dens)
             + f'; supporting under the law {min(rates[(T4.THE, dn, t)]["supporting"] for dn in dens for t in law):.3f}'
             f' to {max(rates[(T4.THE, dn, t)]["supporting"] for dn in dens for t in law):.3f}'
             f'; false support under Newton up to {max(rates[(T4.THE, dn, t)]["supporting"] for dn in dens for t in newt):.3f}')
    L.append(f'binomial standard error of a share near 0.15: {np.sqrt(0.1275/nsky):.3f}; wall {time.time() - T0:.0f} s')
    body = '\n'.join(L) + '\n'
    with io.open(outp, 'x', encoding='utf-8', newline='\n') as f:
        f.write(body)
    print(body)
    print(f'written {T4.rel(outp)}; SHA-256 {hashlib.sha256(body.encode("utf-8")).hexdigest()}')


def main():
    a = sys.argv[1:]
    if len(a) == 4 and a[0] == 'skies':
        skies(a[1], int(a[2]), check_outdir(a[3]))
    elif len(a) == 5 and a[0] == 'part':
        part(a[1], int(a[2]), int(a[3]), check_outdir(a[4]))
    elif len(a) == 3 and a[0] == 'combine':
        combine(a[1], check_outdir(a[2]))
    else:
        print('usage: py -X utf8 calcs/dr4_wb1_test4_rates.py skies <f|h> <nsky> <outdir> | part <f|h> <k> <n> '
              '<outdir> | combine <f|h> <outdir>')
        sys.exit(3)


if __name__ == '__main__':
    main()
