# -*- coding: utf-8 -*-
"""
Stage 4QH, W6: prints from the stored tables (calcs/stage4qh_spec.md, the
dated addition "2026-12-16 10:25 UTC", section "### W6"; items a, b, c, d; no
lines; no GPU; EDR3 only; no DR4 table; moves no credence).

THE TABLES. The data histograms are the corrected ones (pair velocities with
the turn of the axes removed, T3_ROT=1): a child process of this script runs
the functions of calcs/dr4_t3_read.py that the leg of
calcs/stage4qf_edges_read.py composes (R.pairs, R.boot_hists identity=True),
once with T3_ROT=1 ('on') and once without ('off'), and saves the per-quartile
histograms. The model log-probabilities are the stored ones
(data/stage9{i,j}_lpp_t3<tag>_<seed>_<law>.npy, 9I then 9J along the
amplitude, NaN = a separation bin the fitter skipped, set to 0 as
R.strata_mats does). Tables: lnL[A, Q, FC, FF, FPM, KW, SQ, WS] = histogram of
stratum Q times the log-probabilities (R.strata_from_hist), and per
separation bin the same product restricted to that bin's cells. Checks: the
'off' rebuild equals the stored tables (STD, STDX) of every run (1e-9); the
per-bin tables sum to the full one (1e-9).

THE COMBINER is ER.joint of calcs/stage4qf_edges_read.py (that of
calcs/stage4qh_read.py: Q1-Q3 jointly, FPM and SQ per stratum, FC FF KW WS
shared, the measured companion prior LNPI, flat over every node).

(a) per run: c(a) = lzA(a) - lzA(0), lzA(a) = logsumexp of the joint over
    every axis but the amplitude (minus ln n_KW, which cancels): the logarithm
    of the marginal likelihood of the clean strata at each of the thirteen
    amplitude nodes relative to amplitude 0; c(0.5) = -E (check against the E
    printed in the committed reads: R0, R2 data/stage4qg_read_all.txt; R6,
    R7, R8 data/stage4qg_read2.txt; R4, R5 data/stage4qg_read_r45.txt). The
    best nuisance node at each amplitude: the node of the largest summand of
    the joint (log-likelihood of Q1-Q3 plus the companion prior LNPI; the
    other priors are flat), with FPM and SQ per stratum; the profile value =
    that largest summand relative to amplitude 0; beside it the largest
    log-likelihood without the companion prior (relative to amplitude 0).
    Roughness: root mean square of the second difference of c over the
    nodes 0 to 0.6 (five second differences).
(b) two model populations combined (R0 with R4, R2 with R5 at w 0.30; R6 with
    p101s, R7 with p101b at w 0.10): per stratum, model cell and nuisance row
    p = (exp(lp31) + exp(lp101)) / 2, taken as m + ln(0.5 e^(lp31-m) +
    0.5 e^(lp101-m)), m = the larger (so that a population averaged with
    itself returns its own values bit for bit). A separation bin that is
    NaN (skipped) in EITHER population at a row is skipped (NaN -> 0) in the
    average at that row; the number of (row, stratum, bin) entries skipped in
    one population only and in both is printed. The real sky is read with the
    averaged tables through the same combiner: E, E10 (FC node 0.10), A, the
    amplitude posterior, the share on zero, the curve of (a) and its
    roughness, beside the two single-population reads. The two populations
    must have the same LNPI and grids (asserted). Check: a population
    averaged with itself returns that population's read (bar 1e-12; printed
    whether exact).
(c) per separation bin and weight (population 31, both families, every
    weight read; not the wobble-free runs): lnZ_b = logsumexp of the
    combiner of calcs/stage4qg_split.py restricted to that bin
    (G2.lnz_bins: every nuisance of that bin and the amplitude marginalized)
    minus ln n_KW; as a table bins x weights relative to the largest in each
    row, and the weight each bin prefers. Check: lnZ_b of R0, R2, R6, R7 and
    the differences R6 - R0, R7 - R2 equal data/stage4qg_read2.txt to every
    printed digit.
(d) bin 6-20 kAU, w 0.10 and 0.30, population 31, both families (R6, R7, R0,
    R2): with every nuisance at the best node of amplitude 0 of item (a)
    (the shared fit over all four bins; FPM, SQ per stratum), per cell of
    scaled speed and angle group the change lnL(a) - lnL(0), a = 0.3 and
    0.5, summed over Q1-Q3: count of the cell times the change of its stored
    log-probability. Positive = the cell favours the amplitude. Printed per
    angle group over the velocity bins, with the observed counts (Q1-Q3
    summed, corrected) and the three largest positive and negative cells.
    Check: the sum over cells equals the difference of the per-bin tables at
    those two nodes (1e-9).
Anything whose runs are absent prints "pending". A run of stage 4QH is read
only if its checks pass (the gate of calcs/stage4qh_read.py, imported);
R4, R5 (check H1) and R8 (check K0) by the queue log data/stage4qg.log, the
rule of calcs/stage4qg_read2.py.

run from the repository root:
  py -X utf8 calcs/stage4qh_extra.py
writes data/stage4qh_extra.txt; an existing output is never overwritten (env
S4QH_EXTRA_OUT=<path> for another name; S4QH_QLOG=<path> replaces
data/stage4qh.log for a test, only with the output outside data/)
"""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_k, '2')          # modest CPU use
import datetime
import io
import json
import re
import subprocess
import sys
import tempfile
import time

import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import stage4qh_read as H             # noqa: E402  (definitions only)
import stage4qg_read2 as G2           # noqa: E402

TOL = 1e-9
ETA = 1.05
FPM_J, WS_J, FCN, SBN, CLEAN, NB = (G2.FPM_J, G2.WS_J, G2.FCN, G2.SBN,
                                    G2.CLEAN, G2.NB)
QLOG_G = 'data/stage4qg.log'
READ2 = 'data/stage4qg_read2.txt'
READ_ALL = 'data/stage4qg_read_all.txt'
READ_R45 = 'data/stage4qg_read_r45.txt'
# runs not in calcs/stage4qh_read.py: (id, alias, family, tag, cell, weight,
# kind, checks in data/stage4qg.log, KW nodes)
EXTRA_RUNS = [('p30s', 'R4', 'simple', 'c20j0s101', 101, 0.30, 'g', ('H1',),
               list(H.KW_STD)),
              ('p30b', 'R5', 'BE', 'c20j0b101', 101, 0.30, 'g', ('H1',),
               list(H.KW_STD)),
              ('k30s', 'R8', 'simple', 'c20j0sk', 31, 0.30, 'g', ('K0',),
               list(G2.KW_NODES['c20j0sk']))]
# (b): (weight, family, population 31 id, population 101 id)
PAIRS_B = [(0.30, 'simple', 'w30s', 'p30s'), (0.30, 'BE', 'w30b', 'p30b'),
           (0.10, 'simple', 'w10s', 'p101s'), (0.10, 'BE', 'w10b', 'p101b')]
# (a) check: alias -> committed read
ECHK = {'R0': READ_ALL, 'R2': READ_ALL, 'R6': READ2, 'R7': READ2, 'R8': READ2,
        'R4': READ_R45, 'R5': READ_R45}
BIN_D = 2                                  # 6-20 kAU
lines = []
CHECKS = []


def out(s=''):
    print(s, flush=True)
    lines.append(s)


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f"{name} {'PASS' if ok else 'FAIL'}: {txt}")


# ------------------------------------------------------------ child: a leg
def leg(state, store):
    """the corrected ('on') or uncorrected ('off') per-quartile histograms,
    by the functions the leg of calcs/stage4qf_edges_read.py composes"""
    if state == 'on':
        os.environ['T3_ROT'] = '1'
    else:
        os.environ.pop('T3_ROT', None)
    os.chdir(ROOT)
    import dr4_t3_read as R
    assert R.rot_on() == (state == 'on')
    pp = R.pairs({'source': 'edr3'})
    assert pp['same'], 'per-pair cells do not rebuild the loader histogram'
    assert bool(pp['L']['rot']) == (state == 'on')
    _, H0q = R.boot_hists(pp, 1, [0, 1, 2, 3], identity=True)
    np.savez(store, n=pp['n'], **{f'H{q}': H0q[q][0] for q in range(4)})


def run_leg(state, tmp):
    store = os.path.join(tmp, f'hist_{state}.npz')
    env = dict(os.environ)
    env.pop('T3_ROT', None)
    r = subprocess.run([sys.executable, '-X', 'utf8', os.path.abspath(__file__),
                        '--leg', state, store], env=env, cwd=ROOT)
    if r.returncode != 0:
        sys.exit(f"stage 4QH extra: the leg '{state}' did not finish")
    with np.load(store) as z:
        return int(z['n']), {q: np.asarray(z[f'H{q}'], float) for q in range(4)}


# ------------------------------------------------------------ gates
def gate_g(c):
    """R4, R5, R8: stored (eta, wr), KW axis length, the queue-log check of
    data/stage4qg.log (rule of calcs/stage4qg_read2.py)"""
    f, rid, tag = c['f'], c['id'], c['tag']
    ew = G2.etawr(f)
    ok1 = all(e == ETA and w == c['w'] for e, w in ew)
    check(f"iii-wr-{rid}", ok1,
          f"{H.label(c)} (tag {tag}): stored (eta, wr) of the 9I and 9J tables "
          f"{ew[0]} and {ew[1]}; needed ({ETA:g}, {c['w']:g})")
    n9i, n9j = G2.kw_axis_len(f)
    ok2 = n9i == n9j == len(c['kw'])
    check(f"iii-kw-{rid}", ok2,
          f"{H.label(c)}: stored KW axis length 9I {n9i}, 9J {n9j}; nodes used "
          f"{c['kw']} (constants; the tables store no KW grid)")
    ok3 = True
    for ck in c['checks']:
        st, l = G2.log_status(QLOG_G, ck, tag)
        good = st == 'PASS'
        ok3 &= good
        check(f"iii-{ck}-{rid}", good,
              f"{H.label(c)}: check {ck} of tag {tag} in {QLOG_G}: {st}"
              + (f" (last matching line: {l.strip()[:200]})" if l else
                 " (no line names both)"))
    return bool(ok1 and ok2 and ok3)


# ------------------------------------------------------------ tables
def lp_getter(f):
    """q -> the stored log-probabilities of stratum q, 9I then 9J along the
    amplitude: (A, FC, FF, FPM, KW, SQ, WS, NB, NV, NG) float64"""
    def get(q):
        a = np.load(f['l9i'], mmap_mode='r')
        b = np.load(f['l9j'], mmap_mode='r')
        return np.concatenate([np.asarray(a[:, q], dtype=float),
                               np.asarray(b[:, q], dtype=float)], axis=0)
    return get


def avg_getter(g1, g2, stat):
    """q -> the log of the mean of the two populations' probabilities; a bin
    NaN in either is NaN; stat counts (row, stratum, bin) entries"""
    def get(q):
        m1, m2 = g1(q), g2(q)
        assert m1.shape == m2.shape, (m1.shape, m2.shape)
        n1, n2 = np.isnan(m1), np.isnan(m2)
        mx = np.fmax(m1, m2)
        with np.errstate(invalid='ignore', over='ignore'):
            v = mx + np.log(0.5*np.exp(m1 - mx) + 0.5*np.exp(m2 - mx))
        v[np.isneginf(mx) & ~(n1 | n2)] = -np.inf
        v[n1 | n2] = np.nan
        b1 = n1.all(axis=(-1, -2))
        b2 = n2.all(axis=(-1, -2))
        stat['one'] += int((b1 ^ b2).sum())
        stat['both'] += int((b1 & b2).sum())
        stat['entries'] += int(b1.size)
        del m1, m2, n1, n2, mx
        return v
    return get


def build(get, shp, Hs, perbin):
    """lnL tables from the histograms Hs {name: {q: (nb,)}} and the
    log-probabilities get(q); -> {name: dict(ALL[, ALLb])}, skipped bins"""
    from dr4_t3_loader import NV, NG
    w = NV*NG
    res = {}
    for name in Hs:
        res[name] = dict(ALL=np.zeros(shp))
        if perbin.get(name):
            res[name]['ALLb'] = np.zeros(shp + (NB,))
    nskip = 0
    for q in range(shp[1]):
        m = get(q)
        assert m.shape == (shp[0],) + shp[2:] + (NB, NV, NG), m.shape
        bad = np.isnan(m).reshape(-1, NB, w)
        assert np.all(bad.all(axis=2) | (~bad).all(axis=2)), \
            'a NaN that does not fill a whole separation bin'
        nskip += int(bad.all(axis=2).sum())
        del bad
        mm = m.reshape(-1, NB*w)
        mm[np.isnan(mm)] = 0.0
        del m
        sub = (shp[0],) + shp[2:]
        for name, Hq in Hs.items():
            h = Hq[q]
            res[name]['ALL'][:, q] = (mm @ h).reshape(sub)
            if perbin.get(name):
                for b in range(NB):
                    res[name]['ALLb'][:, q, ..., b] = (
                        mm[:, b*w:(b + 1)*w] @ h[b*w:(b + 1)*w]).reshape(sub)
        del mm
    return res, nskip


# ------------------------------------------------------------ read
def readout(ALL, LNPI, agrid, nkw, lse):
    """the combiner ER.joint and what items (a) and (b) print"""
    import stage4qf_edges_read as ER
    J = ER.joint(ALL, LNPI, lse)                    # (A, FC, FF, KW, WS)
    lza = logsumexp(J, axis=(1, 2, 3, 4)) - float(np.log(nkw))
    i0 = int(np.argmin(np.abs(agrid)))
    i5 = int(np.argmin(np.abs(agrid - 0.5)))
    assert agrid[i0] == 0.0 and abs(agrid[i5] - 0.5) < 1e-12
    curve = lza - lza[i0]
    pa = np.exp(lza - logsumexp(lza))
    l10 = logsumexp(J[:, 1], axis=(1, 2, 3))
    assert FCN[1] == 0.10
    i6 = [i for i in range(len(agrid)) if agrid[i] <= 0.6 + 1e-12]
    assert [round(float(agrid[i]), 6) for i in i6] == \
        [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6], agrid
    c6 = curve[i6]
    d2 = c6[:-2] - 2*c6[1:-1] + c6[2:]
    # best node and profile per amplitude
    na, nq, nfc, nff, nfpm, nk, nsq, nws = ALL.shape
    best, prof, plik = [], [], []
    for ai in range(na):
        Ms, Is = [], []
        for q in CLEAN:
            T = ALL[ai, q].transpose(0, 1, 3, 5, 2, 4).reshape(
                nfc, nff, nk, nws, nfpm*nsq)
            Ms.append(T.max(axis=-1))
            Is.append(T.argmax(axis=-1))
        L = sum(Ms)
        S = LNPI[:, None, None, None] + L
        ib = np.unravel_index(int(np.argmax(S)), S.shape)
        node = dict(fc=int(ib[0]), ff=int(ib[1]), kw=int(ib[2]), ws=int(ib[3]))
        for j, q in enumerate(CLEAN):
            fi, si = divmod(int(Is[j][ib]), nsq)
            node[f'fpm{q}'], node[f'sq{q}'] = fi, si
        best.append(node)
        prof.append(float(S[ib]))
        plik.append(float(L.max()))
    prof = np.array(prof) - prof[i0]
    plik = np.array(plik) - plik[i0]
    return dict(J=J, curve=curve, pa=pa, p0=float(pa[i0]),
                E=-float(curve[i5]), E10=-float(l10[i5] - l10[i0]),
                A=float(np.sum(pa*agrid)), rough=float(np.sqrt(np.mean(d2**2))),
                d2=d2, best=best, prof=prof, plik=plik, i0=i0, agrid=agrid)


def node_txt(n, kw):
    return (f"FC {FCN[n['fc']]:g}, FF index {n['ff']}, KW {kw[n['kw']]:g}, WS "
            f"{WS_J[n['ws']]:g}; FPM/SQ index Q1 {FPM_J[n['fpm0']]:g}/"
            f"{n['sq0']}, Q2 {FPM_J[n['fpm1']]:g}/{n['sq1']}, Q3 "
            f"{FPM_J[n['fpm2']]:g}/{n['sq2']}")


def print_curve(rd, kw, indent='    '):
    ag = rd['agrid']
    out(f"{indent}E {rd['E']:.5f}; E10 {rd['E10']:.5f}; A {rd['A']:.6f}; share "
        f"on 0 {rd['p0']:.4f}; roughness (rms of the second difference of the "
        f"marginal curve over 0-0.6) {rd['rough']:.5f}")
    out(f"{indent}second differences over 0.1-0.5: "
        + ', '.join(f"{x:+.5f}" for x in rd['d2']))
    out(f"{indent}amplitude posterior: {G2.fmt(rd['pa'], ag)}")
    out(f"{indent}node: marginal c(a) | profile with prior | profile of the "
        f"likelihood alone | best nuisance node (by the summand with prior)")
    for i in range(len(ag)):
        out(f"{indent}  {float(ag[i]):.1f}: {rd['curve'][i]:+11.5f} | "
            f"{rd['prof'][i]:+11.5f} | {rd['plik'][i]:+11.5f} | "
            f"{node_txt(rd['best'][i], kw)}")


def parse_lzb(path):
    """{R: [lnZ_b x4]} and {'R6-R0': [x4]} as printed strings"""
    txt = io.open(os.path.join(ROOT, path), encoding='utf-8').read().split('\n')
    absb, diff, cur, curd = {}, {}, None, None
    for l in txt:
        m = re.match(r'^  (R\d) \(', l)
        if m:
            cur = m.group(1)
        m = re.search(r'per separation bin lnZ_b (.*)$', l)
        if m and cur:
            absb[cur] = re.findall(r'\S+ (-?\d+\.\d+)(?:,|$)', m.group(1))
        m = re.match(r'^  (R\d) minus (R\d): ', l)
        if m:
            curd = f"{m.group(1)}-{m.group(2)}"
            continue
        m = re.match(r'^    per separation bin \(each bin alone.*?\): (.*)$', l)
        if m and curd:
            diff[curd] = re.findall(r'\S+ ([+-]\d+\.\d+)(?:,|$)', m.group(1))
            curd = None
    return absb, diff


# ------------------------------------------------------------ main
def main():
    for k in ('T3_SRC', 'T3_MATCH', 'T3_VEL', 'T3_PULLDIR', 'T3_ROT',
              'S4QE_STRATA', 'S4QE_STRATA_DIR', 'S4QE_OUT', 'S4QF_OUT',
              'S4QF_EDGES_STANDIN', 'S4QG_STANDIN'):
        if k in os.environ:
            sys.exit(f"stage 4QH extra: unset {k} and run again")
    outp = (os.environ.get('S4QH_EXTRA_OUT', '') or 'data/stage4qh_extra.txt'
            ).replace('\\', '/')
    outabs = outp if os.path.isabs(outp) else os.path.join(ROOT, outp)
    if os.path.exists(outabs):
        sys.exit("stage 4QH extra: the output exists and is not overwritten; "
                 "name a new output with env S4QH_EXTRA_OUT")
    qlog_h = os.environ.get('S4QH_QLOG', '') or H.QLOG_H
    if qlog_h != H.QLOG_H:
        assert not os.path.abspath(outabs).lower().startswith(
            os.path.join(ROOT, 'data').lower()), 'S4QH_QLOG needs a test output'
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    t0 = time.time()
    os.chdir(ROOT)
    import dr4_t3_read as R               # no pairs are loaded in this process
    import stage4qf_edges_read as ER
    import stage4qg_split as SP
    from dr4_t3_loader import VE, GE, NV, NG, SBINS
    lse = R.C11B['lse_cells']
    H.out, H.check = out, check           # the imported gate prints here

    out(f"STAGE 4QH, W6: prints from the stored tables (plan "
        f"calcs/stage4qh_spec.md, addition 2026-12-16 10:25 UTC, items a-d; no "
        f"lines). Script calcs/stage4qh_extra.py. Run {stamp}. Stored tables "
        f"only; EDR3 only; no DR4 table; no GPU; moves no credence."
        + ("" if qlog_h == H.QLOG_H else
           f" TEST READ (queue log of stage 4QH replaced by {H.show(qlog_h)})."))
    out("Tables: the corrected data histograms (T3_ROT=1, the functions of "
        "calcs/dr4_t3_read.py the leg of calcs/stage4qf_edges_read.py "
        "composes) times the stored log-probabilities (9I then 9J; NaN bins "
        "set to 0); per separation bin the same product on that bin's cells. "
        "Combiner: ER.joint (Q1-Q3 jointly, FPM and SQ per stratum, FC FF KW "
        "WS shared, measured companion prior LNPI, flat over every node).")
    out("(a) c(a) = lzA(a) - lzA(0), lzA = logsumexp of the joint over every "
        "axis but the amplitude: log marginal likelihood of the clean strata "
        "relative to amplitude 0 (c(0.5) = -E). Profile = the largest summand "
        "of the joint at that amplitude (log-likelihood of Q1-Q3 plus LNPI), "
        "relative to amplitude 0; beside it the largest log-likelihood alone. "
        "Best node = the node of the largest summand with prior: FC value, FF "
        "index (unbound share), KW value, WS (km/s); per stratum FPM value / "
        "SQ index. Roughness = rms of the five second differences of c over "
        "0-0.6.")
    out("(b) model probability averaged over populations 31 and 101 per "
        "stratum, cell and nuisance row before the logarithm (m + ln(0.5 "
        "e^(lp1-m) + 0.5 e^(lp2-m)), m the larger); a separation bin skipped "
        "(NaN) in either population at a row is skipped in the average at "
        "that row. (c) lnZ_b = logsumexp of the combiner of "
        "calcs/stage4qg_split.py on that bin alone (G2.lnz_bins), minus ln "
        "n_KW. (d) bin 6-20 kAU, nuisances at the best node of amplitude 0 of "
        "(a): per cell, count x (lp(a) - lp(0)) summed over Q1-Q3; positive = "
        "the cell favours the amplitude.")
    kws = G2.kw_default_from_source()
    check('kw-source', kws == H.KW_STD,
          f"the KW grid of calcs/stage9i_finealpha.py {kws} equals {H.KW_STD}")

    # ------------------------------------------------ runs and gates
    specs = [(rid, al, law, tag, seed, w, kind, cks, H.kw_of(rid))
             for rid, al, law, tag, seed, w, kind, cks in H.RUNS] + EXTRA_RUNS
    cells, absent, held = [], [], []
    for rid, alias, law, tag, seed, w, kind, cks, kw in specs:
        f = G2.files31(tag, law, 'data', seed=seed)
        c = dict(key=rid, id=rid, alias=alias, law=law, tag=tag, seed=seed,
                 w=w, kind=kind, checks=cks, f=f, kw=kw)
        if not all(os.path.exists(p) for p in f.values()):
            absent.append(H.label(c))
            continue
        ok = gate_g(c) if kind == 'g' else H.gate(c, qlog_h)
        (cells if ok else held).append(c if ok else H.label(c))
    out("runs read: " + ', '.join(f"{H.label(c)} ({c['law']} {c['seed']}, w "
                                  f"{c['w']:.2f}, tag {c['tag']})"
                                  for c in cells)
        + "; files absent (pending): " + (', '.join(absent) or 'none')
        + "; held by a failed check: " + (', '.join(held) or 'none'))
    byid = {c['id']: c for c in cells}
    out('')

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
        assert not os.path.abspath(tmp).lower().startswith(ROOT.lower())
        n_on, Hon = run_leg('on', tmp)
        n_off, Hoff = run_leg('off', tmp)
    assert n_on == n_off == 14071, (n_on, n_off)
    out(f"pairs {n_on}; corrected histograms of Q1-Q4 hold "
        + ', '.join(f"{int(Hon[q].sum())}" for q in range(4)) + " pairs")

    # ------------------------------------------------ build every run
    vals = {}
    dq, dsb, nskips = 0.0, 0.0, {}
    for c in cells:
        sc = ER.scfg(c['f'])
        ALLs, gS, LNPI = R.load_strata(sc, c['seed'], c['law'])
        res, nsk = build(lp_getter(c['f']), ALLs.shape,
                         {'on': Hon, 'off': Hoff}, {'on': True})
        nskips[c['id']] = nsk
        dq = max(dq, float(np.max(np.abs(res['off']['ALL'] - ALLs))))
        dsb = max(dsb, float(np.max(np.abs(res['on']['ALLb'].sum(axis=-1)
                                           - res['on']['ALL']))))
        ag = np.asarray(gS, float)
        rd = readout(res['on']['ALL'], LNPI, ag, len(c['kw']), lse)
        rd['lzb'] = G2.lnz_bins(SP, res['on']['ALLb'], LNPI) - \
            float(np.log(len(c['kw'])))
        rd['lzb_raw'] = rd['lzb'] + float(np.log(len(c['kw'])))
        rd['totJ'] = float(logsumexp(rd['J']))
        rd['ALLb'] = res['on']['ALLb']
        rd['LNPI'] = np.asarray(LNPI)
        rd['shape'] = ALLs.shape
        del rd['J']
        vals[c['id']] = rd
        del res, ALLs
    if cells:
        check('Q01', dq <= TOL,
              f"switch off, the rebuilt tables equal the stored tables (STD, "
              f"STDX) of every run read: largest |difference| {dq:.2e} (bar "
              f"{TOL:g}; {len(cells)} runs)")
        check('SB', dsb <= TOL,
              f"the per-bin tables sum over the four separation bins to the "
              f"full table, every run: largest |difference| {dsb:.2e} (bar "
              f"{TOL:g})")
        out("separation bins skipped (NaN) in the stored log-probabilities, "
            "(row, stratum, bin) entries: " + ', '.join(
                f"{H.label(byid[k])} {v}" for k, v in nskips.items()))

    # ------------------------------------------------ check of (a)
    for alias, src in ECHK.items():
        c = next((x for x in cells if x['alias'] == alias), None)
        if c is None:
            out(f"a-E-{alias}: pending (run not read)")
            continue
        com, _ = G2.parse_read(src)
        theirs = com.get(alias, {}).get('E')
        mine = f"{vals[c['id']]['E']:.5f}"
        check(f"a-E-{alias}", mine == theirs,
              f"{alias}: -c(0.5) here {mine}; E printed in {src} {theirs}")
    out('')

    # ------------------------------------------------ (a)
    out("(a) PER RUN: the marginal curve, the profile and the best nuisance "
        "node at each amplitude node")
    for rid, alias, law, tag, seed, w, kind, cks, kw in specs:
        if rid not in vals:
            out(f"  {rid}{' = ' + alias if alias else ''} (tag {tag}): pending")
            continue
        c = byid[rid]
        out(f"  {H.label(c)} ({law} {seed}, w {w:.2f}, KW "
            + '/'.join(f'{x:g}' for x in kw) + f", tag {tag})")
        print_curve(vals[rid], kw)
    out("  roughness per run: " + ', '.join(
        f"{H.label(byid[k])} {vals[k]['rough']:.5f}" for k in vals))
    out('')

    # ------------------------------------------------ (b)
    out("(b) THE TWO MODEL POPULATIONS COMBINED (probabilities averaged before "
        "the logarithm)")
    selfdone = set()
    for w, law, i31, i101 in PAIRS_B:
        if i31 not in vals or i101 not in vals:
            out(f"  w {w:.2f} {law} ({i31} with {i101}): pending ("
                + ', '.join(i for i in (i31, i101) if i not in vals)
                + " not read)")
            continue
        c1, c2 = byid[i31], byid[i101]
        v1, v2 = vals[i31], vals[i101]
        assert np.array_equal(v1['LNPI'], v2['LNPI'])
        assert np.array_equal(v1['agrid'], v2['agrid'])
        assert v1['shape'] == v2['shape'] and c1['kw'] == c2['kw']
        stat = dict(one=0, both=0, entries=0)
        res, nsk = build(avg_getter(lp_getter(c1['f']), lp_getter(c2['f']),
                                    stat), v1['shape'], {'on': Hon}, {})
        rd = readout(res['on']['ALL'], v1['LNPI'], v1['agrid'], len(c1['kw']),
                     lse)
        del res
        out(f"  w {w:.2f} {law}: {H.label(c1)} with {H.label(c2)}; "
            f"(row, stratum, bin) entries {stat['entries']}: skipped in one "
            f"population only {stat['one']}, in both {stat['both']} (all "
            f"skipped in the average)")
        out(f"    COMBINED: E {rd['E']:.5f}; E10 {rd['E10']:.5f}; A "
            f"{rd['A']:.6f}; share on 0 {rd['p0']:.4f}; roughness "
            f"{rd['rough']:.5f}")
        for nm, v in ((H.label(c1), v1), (H.label(c2), v2)):
            out(f"    {nm} alone: E {v['E']:.5f}; E10 {v['E10']:.5f}; A "
                f"{v['A']:.6f}; share on 0 {v['p0']:.4f}; roughness "
                f"{v['rough']:.5f}")
        out(f"    combined, in full:")
        print_curve(rd, c1['kw'], indent='      ')
        if i31 not in selfdone:
            selfdone.add(i31)
            st2 = dict(one=0, both=0, entries=0)
            g = lp_getter(c1['f'])
            res, _ = build(avg_getter(g, g, st2), v1['shape'], {'on': Hon}, {})
            rs = readout(res['on']['ALL'], v1['LNPI'], v1['agrid'],
                         len(c1['kw']), lse)
            del res
            d = max(abs(rs['E'] - v1['E']), abs(rs['E10'] - v1['E10']),
                    abs(rs['A'] - v1['A']),
                    float(np.max(np.abs(rs['pa'] - v1['pa']))),
                    float(np.max(np.abs(rs['curve'] - v1['curve']))),
                    float(np.max(np.abs(rs['prof'] - v1['prof']))))
            check(f"b-self-{i31}", d <= 1e-12,
                  f"{H.label(c1)} averaged with itself returns its own read "
                  f"(E, E10, A, amplitude posterior, curve, profile): largest "
                  f"|difference| {d:.2e} (bar 1e-12; "
                  f"{'exact' if d == 0 else 'not bit-exact'})")
    out('')

    # ------------------------------------------------ (c)
    out("(c) PER SEPARATION BIN AND WEIGHT: lnZ_b of each bin alone (every "
        "nuisance and the amplitude marginalized), population 31, relative to "
        "the largest in each row")
    absb, diffb = parse_lzb(READ2)
    for al in ('R0', 'R2', 'R6', 'R7'):
        c = next((x for x in cells if x['alias'] == al), None)
        if c is None:
            out(f"c-abs-{al}: pending")
            continue
        mine = [f"{x:.5f}" for x in vals[c['id']]['lzb_raw']]
        check(f"c-abs-{al}", mine == absb.get(al),
              f"{al}: lnZ_b here {', '.join(mine)}; {READ2} "
              f"{', '.join(absb.get(al) or ['absent'])}")
    for a, b in (('R6', 'R0'), ('R7', 'R2')):
        ca = next((x for x in cells if x['alias'] == a), None)
        cb = next((x for x in cells if x['alias'] == b), None)
        if ca is None or cb is None:
            out(f"c-diff-{a}-{b}: pending")
            continue
        d = vals[ca['id']]['lzb'] - vals[cb['id']]['lzb']
        mine = [f"{x:+.5f}" for x in d]
        check(f"c-diff-{a}-{b}", mine == diffb.get(f"{a}-{b}"),
              f"{a} minus {b} per bin here {', '.join(mine)}; {READ2} "
              f"{', '.join(diffb.get(f'{a}-{b}') or ['absent'])}")
    for law in H.FAMS:
        have = {}
        for c in cells:
            if c['law'] == law and c['seed'] == 31 and c['kw'] == H.KW_STD:
                have[round(c['w'], 2)] = c['id']
        ws = [w for w in H.WGRID if round(w, 2) in have]
        out(f"  [{law}] weights read: "
            + ', '.join(f"{w:.2f} ({have[round(w, 2)]})" for w in ws)
            + "; pending: " + (', '.join(f"{w:.2f}" for w in H.WGRID
                                         if round(w, 2) not in have) or 'none'))
        if not ws:
            continue
        out("    bin kAU   | " + ' | '.join(f"w {w:.2f}" for w in ws)
            + " | preferred")
        rows = [(SBN[b], np.array([vals[have[round(w, 2)]]['lzb'][b]
                                   for w in ws])) for b in range(NB)]
        rows.append(('all bins', np.array(
            [vals[have[round(w, 2)]]['totJ']
             - float(np.log(len(H.KW_STD))) for w in ws])))
        for nm, r in rows:
            rel = r - r.max()
            out(f"    {nm:9s} | " + ' | '.join(f"{x:+9.5f}" for x in rel)
                + f" | {ws[int(np.argmax(r))]:.2f} (largest lnZ_b "
                f"{r.max():.5f})")
    out('')

    # ------------------------------------------------ (d)
    out(f"(d) BIN {SBN[BIN_D]} kAU: lnL(a) - lnL(0) per cell, Q1-Q3 summed, "
        f"nuisances at the best node of amplitude 0 of (a)")
    out(f"  scaled-speed bin edges (VE of calcs/dr4_t3_loader.py, {NV} bins; "
        f"speeds clipped to 0.021-5.9): " + ', '.join(f"{x:.4f}" for x in VE))
    out(f"  angle groups (GE, degrees, {NG} groups): " + ', '.join(
        f"{GE[g]:g}-{GE[g + 1]:g}" for g in range(NG)))
    assert tuple(SBINS[BIN_D]) == (6, 20)
    w_ = NV*NG
    for law in H.FAMS:
        for w in (0.10, 0.30):
            c = next((x for x in cells if x['law'] == law and x['seed'] == 31
                      and round(x['w'], 2) == w and x['kw'] == H.KW_STD), None)
            if c is None:
                out(f"  [{law} w {w:.2f}]: pending")
                continue
            v = vals[c['id']]
            ag = v['agrid']
            n0 = v['best'][v['i0']]
            ia = {x: int(np.argmin(np.abs(ag - x))) for x in (0.0, 0.3, 0.5)}
            assert all(abs(ag[ia[x]] - x) < 1e-12 for x in ia)
            assert all(ia[x] < 7 for x in ia)       # all in the 9I table
            l9i = np.load(c['f']['l9i'], mmap_mode='r')
            cnt = np.zeros((NV, NG))
            dl = {0.3: np.zeros((NV, NG)), 0.5: np.zeros((NV, NG))}
            tab = {0.3: 0.0, 0.5: 0.0}
            for q in CLEAN:
                h = Hon[q][BIN_D*w_:(BIN_D + 1)*w_].reshape(NV, NG)
                cnt += h
                idx = (n0['fc'], n0['ff'], n0[f'fpm{q}'], n0['kw'],
                       n0[f'sq{q}'], n0['ws'], BIN_D)
                lp0 = np.asarray(l9i[(ia[0.0], q) + idx], float)
                lp0 = np.where(np.isnan(lp0), 0.0, lp0)
                for x in (0.3, 0.5):
                    lpx = np.asarray(l9i[(ia[x], q) + idx], float)
                    lpx = np.where(np.isnan(lpx), 0.0, lpx)
                    dl[x] += h*(lpx - lp0)
                    tab[x] += float(v['ALLb'][(ia[x], q) + idx] -
                                    v['ALLb'][(ia[0.0], q) + idx])
            out(f"  [{law} w {w:.2f}] {H.label(c)}: node of amplitude 0: "
                f"{node_txt(n0, c['kw'])}")
            for x in (0.3, 0.5):
                d = abs(float(dl[x].sum()) - tab[x])
                check(f"d-sum-{c['id']}-{x:g}", d <= TOL,
                      f"{H.label(c)}: the cells sum to {float(dl[x].sum()):+.6f}"
                      f"; the per-bin tables give {tab[x]:+.6f}; |difference| "
                      f"{d:.2e} (bar {TOL:g})")
            out(f"    observed counts (Q1-Q3), per angle group over the {NV} "
                f"velocity bins (total {int(cnt.sum())}):")
            for g in range(NG):
                out(f"      {GE[g]:g}-{GE[g + 1]:g}: " + ' '.join(
                    f"{int(x):4d}" for x in cnt[:, g]))
            for x in (0.3, 0.5):
                D = dl[x]
                out(f"    lnL({x:g}) - lnL(0) per cell, per angle group over the "
                    f"velocity bins (total {D.sum():+.5f}):")
                for g in range(NG):
                    out(f"      {GE[g]:g}-{GE[g + 1]:g}: " + ' '.join(
                        f"{y:+.3f}" for y in D[:, g])
                        + f"  (group sum {D[:, g].sum():+.4f})")
                out("      velocity-bin sums: " + ' '.join(
                    f"{y:+.3f}" for y in D.sum(axis=1)))
                order = np.argsort(D.ravel())
                for lab, ids in (('largest positive', order[::-1][:3]),
                                 ('largest negative', order[:3])):
                    out(f"      {lab}: " + '; '.join(
                        f"v {VE[i // NG]:.4f}-{VE[i // NG + 1]:.4f}, angle "
                        f"{GE[i % NG]:g}-{GE[i % NG + 1]:g}: {D.ravel()[i]:+.5f}"
                        f" (count {int(cnt.ravel()[i])})" for i in ids))
    out('')

    nbad = [n for n, ok in CHECKS if not ok]
    out(f"done ({(time.time() - t0) / 60:.1f} min)")
    out(f"checks: {len(CHECKS) - len(nbad)} of {len(CHECKS)} PASS"
        + (f"; FAILED: {', '.join(nbad)}" if nbad else ''))
    with io.open(outabs, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write('\n'.join(lines) + '\n')
    print(f"saved: {H.show(outp)}")
    sys.exit(1 if nbad else 0)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--leg':
        sys.path.insert(0, HERE)
        leg(sys.argv[2], sys.argv[3])
    else:
        main()
