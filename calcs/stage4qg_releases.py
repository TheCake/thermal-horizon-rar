# -*- coding: utf-8 -*-
"""
Stage 4QG, Part U: the same pairs in the two releases (plan
calcs/stage4qg_spec.md, addition 2026-12-16 07:37 UTC, "Part U"). CPU only,
stored pulls only, no archive query.

Pairs: the clean strata Q1-Q3 of the stage 4QG fits (t3_strata of
t3_load('edr3', 'scale:1'), T3_ROT=1) for which both stars have a DR4
proper motion in the stored pulls (t3_load('dr4', 'table') with
T3_MATCH=src, the build of the descriptive read; data/dr4_t3_pull).

Per pair: the relative velocity (star 2 minus star 1, two components, km/s)
from the EDR3 proper motions (catalogue) and from the DR4 proper motions
(pull B, as joined by calcs/dr4_t3_build.py build(), returned in L['rows']),
both with the turn of the east/north triad removed (the loader's own
_triad_turn, evaluated with the proper motions of each release), both with
the perspective term of the loader and both converted with the SAME pair
parallax (the catalogue's EDR3 mean parallax, plxv of the paper's EDR3
velocities). d = EDR3 minus DR4.

Formal errors per pair and component (km/s): sE = 4.74047/plx *
sqrt(err1^2 + err2^2) with the EDR3 errors (catalogue), sD the same with the
DR4 errors (pull A, L['rows']). Nested: sE^2 - sD^2 floored at 0; independent:
sE^2 + sD^2.

Per separation bin, pooled over Q1-Q3: S_d = 1.4826 MAD of d (two
components pooled); S_f = the same statistic of draws from the formal errors
(1000 draws; mean over draws); X = sqrt(S_d^2 - S_f^2), 0 if negative, with
the 16th-84th percentile over 1000 resamplings of the pairs (each resampling
recomputes S_d and S_f, the latter from 100 draws on the resampled errors).
Lines on the two bins below 6 kAU (W = 0.20, 0.10 km/s). Forms no statistic
of the amplitude; moves no credence.

Run from anywhere: py -X utf8 calcs/stage4qg_releases.py
Output data/stage4qg_releases.txt (never overwritten; env S4QG_REL_OUT names
another file).
"""
import contextlib
import datetime
import io
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

SEED_SF = 20261216      # S_f draws
SEED_BOOT = 20261217    # resamplings of the pairs
SEED_SYN = 20261218     # synthetic control
NDRAW, NBOOT, NDRAW_BOOT = 1000, 1000, 100
W_LINE = {0: 0.20, 1: 0.10}          # km/s, bins 0.2-2 and 2-6 kAU
SBN = ('0.2-2', '2-6', '6-20', '20-50')
WANT = {0: (2203, 835, 399, 81), 1: (2372, 736, 356, 54),
        2: (2635, 602, 242, 38)}     # data/stage4qg_split.txt item (iv)
K = 4.74047

_LINES = []


def out(s=''):
    print(s, flush=True)
    _LINES.append(s)


def smad(x):
    """1.4826 times the median absolute deviation (from the median)"""
    x = np.asarray(x, dtype=np.float64).ravel()
    return 1.4826*np.median(np.abs(x - np.median(x)))


def smad_draws(sig, ndraw, rng, chunk=50):
    """S_f: mean over ndraw draws of smad(N(0, sig)); sig = flat array of
    per pair-component standard deviations"""
    sig = np.asarray(sig, dtype=np.float64).ravel()
    vals = []
    left = ndraw
    while left > 0:
        c = min(chunk, left)
        z = rng.standard_normal((c, sig.size))*sig
        med = np.median(z, axis=1, keepdims=True)
        vals.append(1.4826*np.median(np.abs(z - med), axis=1))
        left -= c
    return float(np.mean(np.concatenate(vals)))


def xval(sd, sf):
    v = sd*sd - sf*sf
    return float(np.sqrt(v)) if v > 0 else 0.0


def jobs_header():
    """the archive jobs of the pulls read here (pull A = parts A1 and A2,
    pull B = parts B), from data/dr4_t3_jobs.json"""
    j = json.load(open(os.path.join(ROOT, 'data', 'dr4_t3_jobs.json'),
                       encoding='utf-8'))
    rows = []
    for x in j:
        nm = x.get('name') or ''
        if (nm.startswith('pullA1_part') or nm.startswith('pullA2_part')
                or nm.startswith('pullB_part')) and x.get('phase') == 'COMPLETED':
            rows.append(f"  {nm}: job {x['job_id']}, created "
                        f"{x['creation_time']}, rows {x.get('result_rows')}")
        if nm in ('pullA', 'pullB') and x.get('job_id') is None:
            rows.append(f"  {nm}: stacked {x.get('stacked_utc')} from "
                        f"{len(x.get('stacked_from') or [])} parts -> "
                        f"{x.get('result_file')}, rows {x.get('result_rows')}")
    return rows


def velocities(d, rows, dp, plx):
    """relative velocity (2 minus 1), km/s, two components, with the triad
    turn removed (loader's _triad_turn with the proper motions dp) and the
    loader's perspective term; rows = catalogue rows; plx = pair parallax of
    the conversion (EDR3). The expressions are those of
    calcs/dr4_t3_loader.py _arrays() (L152-L186), evaluated on the rows."""
    import dr4_t3_loader as LDR
    c = lambda n: d[n][rows]                               # noqa: E731
    sep = c('sep_AU')
    dec_m = np.deg2rad(0.5*(c('dec1')+c('dec2')))
    dra = (c('ra2')-c('ra1')+180.0) % 360.0 - 180.0
    sx_ = dra*np.cos(dec_m); sy_ = c('dec2')-c('dec1')
    sn_ = np.maximum(np.hypot(sx_, sy_), 1e-12)
    sux_, suy_ = sx_/sn_, sy_/sn_
    cn = list(d.columns.names)

    def pick(*names):
        for n in names:
            if n in cn:
                return np.asarray(d[n][rows], dtype=np.float64)
        raise KeyError(names)
    r1_ = pick('radial_velocity1', 'dr2_radial_velocity1', 'rv1')
    r2_ = pick('radial_velocity2', 'dr2_radial_velocity2', 'rv2')
    try:
        er1_ = pick('radial_velocity_error1', 'dr2_radial_velocity_error1')
        er2_ = pick('radial_velocity_error2', 'dr2_radial_velocity_error2')
    except KeyError:
        er1_ = np.full(len(r1_), 2.0); er2_ = np.full(len(r2_), 2.0)
    h1_, h2_ = np.isfinite(r1_), np.isfinite(r2_)
    w1_ = np.where(h1_, 1.0/np.maximum(er1_, 0.5)**2, 0.0)
    w2_ = np.where(h2_, 1.0/np.maximum(er2_, 0.5)**2, 0.0)
    rvs_ = (np.where(h1_, r1_, 0.0)*w1_ + np.where(h2_, r2_, 0.0)*w2_) \
        / np.maximum(w1_+w2_, 1e-12)
    th_ = sep/(2.06265e8/plx)
    pmcor_ = rvs_*th_*plx/K
    dsub = {n: c(n) for n in ('ra1', 'dec1', 'ra2', 'dec2')}
    psub = {n: dp[n][rows] for n in ('pmra1', 'pmra2', 'pmdec1', 'pmdec2')}
    spx, spy = LDR._triad_turn(dsub, psub)
    vx_ = psub['pmra2']-psub['pmra1'] - spx + pmcor_*sux_
    vy_ = psub['pmdec2']-psub['pmdec1'] - spy + pmcor_*suy_
    return (K/plx)*vx_, (K/plx)*vy_


def main():
    for k in ('T3_SRC', 'T3_VEL', 'T3_PULLDIR', 'T3_QMEM', 'T3_PLX'):
        if k in os.environ:
            sys.exit(f"stage 4QG releases: unset {k} and run again")
    outp = (os.environ.get('S4QG_REL_OUT', '') or 'data/stage4qg_releases.txt'
            ).replace('\\', '/')
    outabs = outp if os.path.isabs(outp) else os.path.join(ROOT, outp)
    if os.path.exists(outabs):
        sys.exit(f"stage 4QG releases: {outp} exists and is not overwritten; "
                 f"name a new output with env S4QG_REL_OUT")
    os.environ['T3_ROT'] = '1'
    os.environ['T3_MATCH'] = 'src'
    os.chdir(ROOT)
    sys.path.insert(0, HERE)
    from astropy.io import fits
    import dr4_t3_loader as LDR
    from dr4_t3_loader import t3_load, t3_strata, SBINS
    t0 = time.time()
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
        '%Y-%m-%d %H:%M:%S UTC')
    npass, nchk = 0, 0

    def check(tag, ok, txt):
        nonlocal npass, nchk
        nchk += 1
        npass += bool(ok)
        out(f"CHECK {tag}: {'PASS' if ok else 'FAIL'}: {txt}")
        return ok

    out("STAGE 4QG, PART U: the same pairs in the two releases (plan "
        "calcs/stage4qg_spec.md, addition 2026-12-16 07:37 UTC, Part U). "
        f"Run {stamp}. Script calcs/stage4qg_releases.py. CPU only; stored "
        "pulls only, no archive query; reads no pair that had not been read "
        "(the 14,070 pairs of the descriptive read). Forms no statistic of "
        "the amplitude, fires no letter, moves no credence.")
    out("DR4 pulls read (data/dr4_t3_pull/pullA.vot, pullB.vot, through "
        "calcs/dr4_t3_build.py read_pulls/build, T3_MATCH=src, the rule of "
        "the descriptive read). Archive jobs (data/dr4_t3_jobs.json):")
    for r in jobs_header():
        out(r)
    out("Velocities: relative velocity star 2 minus star 1, two components "
        "(east, north), km/s; axis turn removed (T3_ROT=1, loader "
        "_triad_turn with each release's proper motions); loader's "
        "perspective term; both releases converted with the catalogue's EDR3 "
        "pair parallax (the paper's EDR3 velocities; T3_PLX unset). d = EDR3 "
        "minus DR4. Formal errors per component: 4.74047/plx*sqrt(e1^2+e2^2), "
        "EDR3 errors from the catalogue, DR4 errors from pull A; nested = "
        "EDR3^2 - DR4^2 (floored at 0), independent = EDR3^2 + DR4^2.")
    out(f"Seeds: S_f draws {SEED_SF} ({NDRAW} draws), resamplings "
        f"{SEED_BOOT} ({NBOOT}, S_f inside each from {NDRAW_BOOT} draws), "
        f"synthetic control {SEED_SYN}.")
    out()

    d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
    LE = t3_load('edr3', 'scale:1', d=d)
    assert LE['rot'] is True
    Q = t3_strata(LE)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        LD = t3_load('dr4', 'table', d=d)
    assert LD['rot'] is True and LD['vel_source'] == 'pull'
    out("DR4 build report (as printed by calcs/dr4_t3_build.py build()):")
    for l in buf.getvalue().splitlines():
        out("  | " + l)
    out()

    okE = LE['ok']
    rowsE = np.nonzero(okE)[0]                    # catalogue rows, kept order
    s_d = LE['s_d']
    sbin = np.full(len(rowsE), -1)
    for i, b in enumerate(SBINS):
        sbin[(s_d >= b[0]) & (s_d < b[1])] = i
    qidx = np.full(len(rowsE), -1)
    for q in range(4):
        qidx[Q['qmasks'][q]] = q

    # ---- check 1: pair counts
    got = {q: tuple(int(np.sum((qidx == q) & (sbin == i))) for i in range(4))
           for q in range(3)}
    c1 = check('1', got == WANT,
               f"pairs per clean stratum and separation bin {got} equal "
               f"data/stage4qg_split.txt item (iv) {WANT}")

    # ---- EDR3 velocities (my construction) and check 2
    plx = 0.5*(d['parallax1'][rowsE]+d['parallax2'][rowsE])
    assert np.array_equal(plx, LDR._arrays(d, vel=False)['plxv'][rowsE])
    vEx, vEy = velocities(d, rowsE, d, plx)
    norm = 0.9417*np.sqrt(LE['Mtot_d']/LE['s_d'])
    vtE = np.hypot(vEx, vEy)/norm
    relE = np.max(np.abs(vtE - LE['vt_d'])/LE['vt_d'])
    c2 = check('2', relE < 1e-9,
               f"EDR3 velocities formed here reproduce the loader's corrected "
               f"vt_d (t3_load('edr3'), T3_ROT=1) for all {len(rowsE)} pairs: "
               f"largest relative difference {relE:.2e} (pass < 1e-9)")

    # ---- DR4 velocities and check 4
    okD = LD['ok']
    rowsD = np.nonzero(okD)[0]
    rws = LD['rows']
    plxD = 0.5*(d['parallax1'][rowsD]+d['parallax2'][rowsD])
    vDx_d, vDy_d = velocities(d, rowsD, rws, plxD)
    normD = 0.9417*np.sqrt(LD['Mtot_d']/LD['s_d'])
    vtD = np.hypot(vDx_d, vDy_d)/normD
    relD = np.max(np.abs(vtD - LD['vt_d'])/LD['vt_d'])
    c4 = check('4', relD < 1e-9,
               f"DR4 velocities formed here reproduce the DR4 vt_d of the "
               f"descriptive read (calcs/dr4_t3_read.py pairs(): t3_load('dr4', "
               f"'table'), here with T3_MATCH=src and T3_ROT=1, EDR3 pair "
               f"parallax) for all {len(rowsD)} pairs: largest relative "
               f"difference {relD:.2e} (pass < 1e-9)")

    # ---- map DR4 onto the EDR3 order; lost pairs
    pos = {int(r): j for j, r in enumerate(rowsD)}
    jD = np.array([pos.get(int(r), -1) for r in rowsE])
    clean = qidx >= 0
    clean &= qidx <= 2
    inD = jD >= 0
    pmD = np.full((len(rowsE), 4), np.nan)
    erD = np.full((len(rowsE), 4), np.nan)
    for k, nm in enumerate(('pmra1', 'pmra2', 'pmdec1', 'pmdec2')):
        pmD[inD, k] = np.asarray(rws[nm][rowsE[inD]], dtype=np.float64)
    for k, nm in enumerate(('pmra_error1', 'pmra_error2', 'pmdec_error1',
                            'pmdec_error2')):
        erD[inD, k] = np.asarray(rws[nm][rowsE[inD]], dtype=np.float64)
    goodD = inD & np.all(np.isfinite(pmD), 1) & np.all(np.abs(pmD) < 1e10, 1) \
        & np.all(np.isfinite(erD), 1) & np.all(erD < 1e10, 1) & np.all(erD > 0, 1)
    use = clean & goodD
    out()
    out(f"Pairs of the clean strata Q1-Q3: {int(clean.sum())}; not kept by "
        f"the DR4 build: {int(np.sum(clean & ~inD))}; kept but a DR4 proper "
        f"motion or error missing, null-like (>= 1e10) or not positive: "
        f"{int(np.sum(clean & inD & ~goodD))}; used: {int(use.sum())}")

    vDx = np.full(len(rowsE), np.nan); vDy = np.full(len(rowsE), np.nan)
    vDx[inD] = vDx_d[jD[inD]]; vDy[inD] = vDy_d[jD[inD]]
    dx, dy = vEx - vDx, vEy - vDy
    eE = lambda a, b: np.asarray(d[a][rowsE], np.float64)**2 + \
        np.asarray(d[b][rowsE], np.float64)**2      # noqa: E731
    sc2 = (K/plx)**2
    vE_x = sc2*eE('pmra_error1', 'pmra_error2')
    vE_y = sc2*eE('pmdec_error1', 'pmdec_error2')
    vD_x = sc2*(erD[:, 0]**2 + erD[:, 1]**2)
    vD_y = sc2*(erD[:, 2]**2 + erD[:, 3]**2)
    nest_x, nest_y = vE_x - vD_x, vE_y - vD_y
    out(f"Units: median DR4/EDR3 proper-motion error ratio over the used "
        f"pairs, pmra {np.median(erD[use,0]/np.asarray(d['pmra_error1'][rowsE[use]],np.float64)):.3f}, "
        f"pmdec {np.median(erD[use,2]/np.asarray(d['pmdec_error1'][rowsE[use]],np.float64)):.3f} "
        f"(both in mas/yr); median |d| component {np.median(np.abs(np.r_[dx[use],dy[use]])):.4f} km/s")
    SN = np.c_[np.sqrt(np.maximum(nest_x, 0)), np.sqrt(np.maximum(nest_y, 0))]
    SI = np.c_[np.sqrt(vE_x + vD_x), np.sqrt(vE_y + vD_y)]
    D = np.c_[dx, dy]
    out()

    # ---- check 3: synthetic control
    rng = np.random.default_rng(SEED_SF)
    SF = {}
    for i in range(4):
        m = use & (sbin == i)
        SF[i] = (smad_draws(SN[m], NDRAW, rng), smad_draws(SI[m], NDRAW, rng))
    rs = np.random.default_rng(SEED_SYN)
    syn = []
    ok3 = True
    for i in (0, 1):
        m = use & (sbin == i)
        n = int(m.sum())
        z1 = rs.standard_normal((n, 2))*np.sqrt(SN[m]**2 + 0.10**2)
        z0 = rs.standard_normal((n, 2))*SN[m]
        x1, x0 = xval(smad(z1), SF[i][0]), xval(smad(z0), SF[i][0])
        ok3 &= abs(x1 - 0.10) <= 0.010 and x0 <= 0.02
        syn.append(f"{SBN[i]} kAU: added 0.10 -> X {x1:.4f}; none -> X {x0:.4f}")
    c3 = check('3', ok3, "synthetic control, d replaced by draws from the "
               "nested formal errors (plus 0.10 km/s per component, or none): "
               + "; ".join(syn) + " (pass: 0.090-0.110 and <= 0.02)")
    if not (c1 and c2 and c3 and c4):
        out("A check failed: no line is applied.")
        finish(outabs, outp, npass, nchk, t0)
        return

    # ---- per bin table
    out()
    out("PER SEPARATION BIN, pooled over Q1-Q3 (km/s; S_d and S_f are "
        "1.4826 MAD of the two components pooled):")
    rb = np.random.default_rng(SEED_BOOT)
    X = {}
    for i in range(4):
        m = use & (sbin == i)
        n = int(m.sum())
        lost = int(np.sum(clean & (sbin == i) & ~goodD))
        sd = smad(D[m])
        sfn, sfi = SF[i]
        x = xval(sd, sfn)
        xi = xval(sd, sfi)
        Dm, SNm = D[m], SN[m]
        xb = np.empty(NBOOT)
        for b in range(NBOOT):
            ii = rb.integers(0, n, n)
            xb[b] = xval(smad(Dm[ii]), smad_draws(SNm[ii], NDRAW_BOOT, rb))
        lo, hi = np.percentile(xb, [16, 84])
        X[i] = (x, lo, hi)
        fl_c = int(np.sum(nest_x[m] < 0) + np.sum(nest_y[m] < 0))
        fl_p = int(np.sum((nest_x[m] < 0) | (nest_y[m] < 0)))
        out(f"  {SBN[i]} kAU: pairs used {n}, lost {lost}; S_d {sd:.4f}; "
            f"S_f nested {sfn:.4f}, independent {sfi:.4f}; X {x:.4f} "
            f"(16-84%: {lo:.4f}-{hi:.4f}); X with S_f independent {xi:.4f} "
            f"(no line); median formal error of d: nested {np.median(SNm):.4f}, "
            f"independent {np.median(SI[m]):.4f}; nested variance floored at "
            f"0 in {fl_c} pair-components ({fl_p} pairs)")
        sq = []
        for q in range(3):
            mq = m & (qidx == q)
            sq.append(f"Q{q+1} {smad(D[mq]):.4f} ({int(mq.sum())} pairs)")
        out(f"      S_d per stratum: " + "; ".join(sq))
    out()

    # ---- lines
    x0, x1 = X[0][0], X[1][0]
    r0, r1 = x0/W_LINE[0], x1/W_LINE[1]
    if r0 >= 0.6 and r1 >= 0.6:
        word = 'CHANGES BETWEEN THE RELEASES'
    elif r0 <= 0.3 and r1 <= 0.3:
        word = 'THE SAME IN BOTH RELEASES'
    else:
        word = 'BETWEEN'
    out(f"LINES (bins below 6 kAU): X/W = {x0:.4f}/0.20 = {r0:.3f} (0.2-2 kAU), "
        f"{x1:.4f}/0.10 = {r1:.3f} (2-6 kAU); CHANGES if both >= 0.6, THE SAME "
        f"if both <= 0.3, else BETWEEN.")
    out(f"OUTCOME: {word}")
    out()

    # ---- prints without a line
    out("PRINTED WITHOUT A LINE")
    out(f"  X above 6 kAU: 6-20 kAU {X[2][0]:.4f} (16-84%: {X[2][1]:.4f}-"
        f"{X[2][2]:.4f}); 20-50 kAU {X[3][0]:.4f} (16-84%: {X[3][1]:.4f}-"
        f"{X[3][2]:.4f})")
    rsp = np.random.default_rng(SEED_SF + 100)
    dist = 1000.0/plx                                  # pc
    ang = np.asarray(d['sep_AU'][rowsE], np.float64)*plx/1000.0   # arcsec
    gmin = np.minimum(np.asarray(d['phot_g_mean_mag1'][rowsE], np.float64),
                      np.asarray(d['phot_g_mean_mag2'][rowsE], np.float64))

    def thirds(v, label, unit):
        out(f"  X by thirds of {label} (within each bin; edges in {unit}):")
        for i in range(4):
            m = use & (sbin == i)
            e = np.percentile(v[m], [100/3, 200/3])
            parts = []
            for k, (a, b) in enumerate(((-np.inf, e[0]), (e[0], e[1]),
                                        (e[1], np.inf))):
                mk = m & (v > a) & (v <= b) if k else m & (v <= b)
                sd = smad(D[mk]); sf = smad_draws(SN[mk], NDRAW, rsp)
                parts.append(f"{xval(sd, sf):.4f} (S_d {sd:.4f}, S_f {sf:.4f}, "
                             f"{int(mk.sum())})")
            out(f"    {SBN[i]} kAU (edges {e[0]:.3g}, {e[1]:.3g}): "
                + "; ".join(parts))
    thirds(dist, 'distance', 'pc')
    thirds(ang, 'angular separation', 'arcsec')
    out("  X for pairs with a star brighter than G = 13 (EDR3 G) against the "
        "rest:")
    for i in range(4):
        m = use & (sbin == i)
        parts = []
        for nm, mk in (('bright', m & (gmin < 13)), ('rest', m & ~(gmin < 13))):
            if mk.sum() < 3:
                parts.append(f"{nm}: {int(mk.sum())} pairs")
                continue
            sd = smad(D[mk]); sf = smad_draws(SN[mk], NDRAW, rsp)
            parts.append(f"{nm} {xval(sd, sf):.4f} (S_d {sd:.4f}, S_f "
                         f"{sf:.4f}, {int(mk.sum())})")
        out(f"    {SBN[i]} kAU: " + "; ".join(parts))
    out("  share of pairs with |d| above five times its formal error (per "
        "component; a pair counts if either component does; nested error 0 "
        "counts as exceeded when d is not 0):")
    for i in range(4):
        m = use & (sbin == i)
        sN = np.mean(np.any(np.abs(D[m]) > 5*SN[m], 1))
        sI = np.mean(np.any(np.abs(D[m]) > 5*SI[m], 1))
        cN = np.mean(np.abs(D[m]) > 5*SN[m])
        cI = np.mean(np.abs(D[m]) > 5*SI[m])
        out(f"    {SBN[i]} kAU: pairs nested {sN:.4f}, independent {sI:.4f}; "
            f"components nested {cN:.4f}, independent {cI:.4f}")
    finish(outabs, outp, npass, nchk, t0)


def finish(outabs, outp, npass, nchk, t0):
    out()
    out(f"done ({(time.time()-t0)/60:.1f} min)")
    out(f"checks: {npass} of {nchk} PASS")
    with open(outabs, 'x', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(_LINES) + '\n')
    print(f"written {outp}")


if __name__ == '__main__':
    main()
