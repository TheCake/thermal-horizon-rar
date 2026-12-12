"""seed_gas_pressure.py: gas or slowness, and the pressure term on the response side (Test A)

PAPER4-SEED.md Part B Addendum 4, eighth dated note. Intuition-grade: moves no credence.

The loading, the two classes, the likelihood and the dial estimator are the lines of
calcs/stage8y_pressure.py itself, executed up to its checks and not copied (sample of 149,
38 gas-dominated and 111 disk-dominated galaxies, free a0, disk factor and scatter, grid of
lambda from -2 to 1.5, c1 = lambda/2).

A1  the dial of the disk-dominated galaxies in the speed bands of the gas-dominated ones
A2  the pressure term p of the gas in two forms:
      pull side (August):   the observed acceleration becomes (V^2 + ...)/R
      response side (new):  the model becomes nu(g_e/a0) g_e with g_e = g_N - p
    and two shapes: flat, p = k sigma^2/R (sigma = 10 km/s); exponential disk,
    p = sigma^2/R_g with R_g half the largest radius of the galaxy

usage, from the repository root:
    py -X utf8 calcs/seed_gas_pressure.py data/seed_gas_pressure.txt
"""
import datetime
import math
import os
import sys

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
KFLAT = (0.0, 0.5, 1.0, 1.5, 2.0, 3.0)
SEXP = (0.0, 8.0, 10.0, 12.0, 15.0)
HOLD, FLOOR = 0.95, 0.05
AUG_FLAT = {0.0: -1.309, 0.5: -1.236, 1.0: -1.169, 1.5: -1.106, 2.0: -1.040, 3.0: -0.925}
AUG_EXP = {0.0: -1.309, 8.0: -1.324, 10.0: -1.334, 12.0: -1.346, 15.0: -1.371}
AUG_DD = (1.337, 1.177, 1.258)          # zero dose; flat k = 2; exponential sigma = 10
AUG_HALVES = (-2.000, -0.904)           # gas-dominated slow, fast
MARK_A1 = 0.5
NB_A1, NB_A2, SEED = 200, 100, 1212

LINES, CHECKS = [], []


def out(s=''):
    print(s, flush=True)
    LINES.append(s)


def check(name, ok, detail):
    CHECKS.append(bool(ok))
    out(f"  CHECK {'pass' if ok else 'FAIL'}: {name} ({detail})")


def august():
    """the August engine: stage8y_pressure.py up to its checks, executed in its own namespace"""
    src = open(os.path.join(HERE, 'stage8y_pressure.py'), encoding='utf-8').read()
    ns = {'__name__': 'august'}
    exec(compile(src[:src.index('# ---------------- gates')], 'stage8y_pressure.py', 'exec'), ns)
    return ns


def m2ll_resp(E, th, lam, cat, lab, svec, ninst, lg, psub):
    """m2ll_fast of the August engine with the pressure term taken from the Newtonian pull"""
    la0, f, s_int = th
    if not (-10.6 < la0 < -9.4) or not (0.3 <= f <= 2.5): return 1e12
    if not (1e-3 <= s_int < 0.4): return 1e12
    a0 = 10**la0
    gN = E['g_gas'] + f*E['g_dsk'] + E['g_bul']
    ge = np.maximum(gN - psub, FLOOR*gN)
    nv = E['nu_lam'](ge/a0, lam)
    if np.min(nv) <= 0.05: return 1e12
    gm = ge*nv
    v = E['sig2'] + s_int*s_int
    a = lg - np.log10(gm)
    ac, vc_ = a[cat], v[cat]
    iv = 1.0/vc_
    Siv = np.bincount(lab, weights=iv, minlength=ninst)
    Sa = np.bincount(lab, weights=ac*iv, minlength=ninst)
    Saa = np.bincount(lab, weights=ac*ac*iv, minlength=ninst)
    Slv = np.bincount(lab, weights=np.log(vc_), minlength=ninst)
    s2 = svec*svec
    on = svec > 1e-4
    res = np.where(on, Saa - Sa*Sa/(Siv + 1.0/np.maximum(s2, 1e-30)) + Slv + np.log(1.0 + s2*Siv), Saa + Slv)
    return float(np.sum(res))


def like(E, psub):
    if psub is None:
        return E['m2ll_fast']
    return lambda th, lam, cat, lab, svec, ninst, lg: m2ll_resp(E, th, lam, cat, lab, svec, ninst, lg, psub)


def dial(E, gals, lg, psub=None, la0=None):
    """the August estimator lam_hat_fast, with the likelihood it calls exchanged when psub is given;
    with la0 the acceleration scale is held at that value (the first parameter is then idle)"""
    inst = E['make_instance'](gals)
    old = E['m2ll_fast']
    f0 = like(E, psub)
    E['m2ll_fast'] = f0 if la0 is None else (lambda th, *a: f0([la0, th[1], th[2]], *a))
    try:
        lh, lo, hi = E['lam_hat_fast'](inst, lg)
    finally:
        E['m2ll_fast'] = old
    return lh, ('  at the lower edge' if lo else '  at the upper edge' if hi else '')


def la0_at(E, gals, lg, lam, psub=None):
    """the fitted log10 a0 at a given lambda, from the engine's standard start"""
    cat, lab, svec, ninst = E['make_instance'](gals)
    f = like(E, psub)
    b = minimize(lambda t: f(t, lam, cat, lab, svec, ninst, lg), [math.log10(E['A0_FID']), 1.0, 0.08],
                 method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-6, fatol=1e-7))
    return float(b.x[0])


def boot(E, gals, lg, psub, n, rng):
    res = []
    for _ in range(n):
        draw = rng.integers(0, len(gals), size=len(gals))
        res.append(dial(E, [gals[j] for j in draw], lg, psub)[0])
    return np.percentile(res, [5, 50, 95])


def held(E, gals, psub):
    idx = np.concatenate([E['GIDX'][g] for g in gals])
    g1 = (E['g_gas'] + E['g_dsk'] + E['g_bul'])[idx]
    return float(np.mean(psub[idx] > HOLD*g1))


def describe(E, tag, gals):
    idx = np.concatenate([E['GIDX'][g] for g in gals])
    v = np.median([E['VMET'][g] for g in gals])
    gs = np.median([E['gdfrac'][g] for g in gals])
    return f"{tag}: {len(gals)} galaxies, {len(idx)} points, median speed {v:.0f} km/s, median gas share {gs:.2f}"


def block_a1(E, rng):
    out("A1  GAS OR SLOWNESS: the disk-dominated galaxies in the speed bands of the gas-dominated ones")
    lg0, vthr = E['LGOBS0'], E['VTHR']
    vmax = max(E['VMET'][g] for g in E['GD_LIST'])
    sets = (('gas-dominated, slow', E['gd_slow']), ('gas-dominated, fast', E['gd_fast']),
            ('disk-dominated, slow', [g for g in E['DD_LIST'] if E['VMET'][g] <= vthr]),
            ('disk-dominated, fast', [g for g in E['DD_LIST'] if vthr < E['VMET'][g] <= vmax]))
    out(f"  bands: slow V <= {vthr:.1f} km/s, fast up to {vmax:.0f} km/s; "
        f"{sum(E['VMET'][g] > vmax for g in E['DD_LIST'])} disk-dominated galaxies are faster and are in neither band")
    res = {}
    for tag, gals in sets:
        out('  ' + describe(E, tag, gals))
        if len(gals) < 6:
            out("    fewer than 6 galaxies, no fit")
            res[tag] = None
            continue
        lh, edge = dial(E, gals, lg0)
        q = boot(E, gals, lg0, None, NB_A1, rng)
        res[tag] = lh
        out(f"    lambda = {lh:+.3f}{edge}; {NB_A1} draws of galaxies: 5th {q[0]:+.3f}, median {q[1]:+.3f}, 95th {q[2]:+.3f}")
    check('the gas-dominated halves as in August (-2.000 at the edge, -0.904)',
          abs(res['gas-dominated, slow'] - AUG_HALVES[0]) <= 0.002 and abs(res['gas-dominated, fast'] - AUG_HALVES[1]) <= 0.002,
          f"{res['gas-dominated, slow']:+.3f}, {res['gas-dominated, fast']:+.3f}")
    x = res['disk-dominated, slow']
    v = ('UNDECIDED (fewer than 6 slow disk-dominated galaxies)' if x is None else
         'SLOWNESS' if x <= -MARK_A1 else 'GAS' if x >= MARK_A1 else 'UNDECIDED')
    out(f"  VERDICT A1: {v}; forecasts of the note: SLOWNESS 0.35, GAS 0.25, UNDECIDED 0.40")
    out()


def block_a2(E, rng):
    out("A2  THE PRESSURE TERM ON THE PULL SIDE (August) AND ON THE RESPONSE SIDE (new)")
    GD, DD, lg0 = E['GD_LIST'], E['DD_LIST'], E['LGOBS0']
    rk, kpc, v2 = E['rkpc'], E['KPC'], E['vobs2']
    rg = np.empty_like(rk)
    for g in np.unique(E['gal_id']):
        rg[E['GIDX'][g]] = 0.5*rk[E['GIDX'][g]].max()
    q = np.percentile([rg[E['GIDX'][g]][0] for g in GD + DD], [10, 50, 90])
    check('R_g as in 9C (10th, 50th, 90th percentile 2.1, 6.2, 23.0 kpc)',
          abs(q[0] - 2.1) < 0.06 and abs(q[1] - 6.2) < 0.06 and abs(q[2] - 23.0) < 0.06, f"{q[0]:.1f}, {q[1]:.1f}, {q[2]:.1f}")
    zero = np.zeros_like(rk)
    cat, lab, svec, ninst = E['make_instance'](GD)
    pr = np.random.default_rng(7)
    dmax = 0.0
    for _ in range(12):
        th = [-10.5 + pr.random(), 0.4 + 2.0*pr.random(), 0.01 + 0.29*pr.random()]
        lam = -2.0 + 3.5*pr.random()
        dmax = max(dmax, abs(m2ll_resp(E, th, lam, cat, lab, svec, ninst, lg0, zero) - E['m2ll_fast'](th, lam, cat, lab, svec, ninst, lg0)))
    check('the new likelihood with a zero term equals the old one', dmax <= 1e-9, f"12 probes, largest difference {dmax:.1e}")
    dd0 = dial(E, DD, lg0)[0]
    check('zero dose, disk-dominated, as in August (+1.337)', abs(dd0 - AUG_DD[0]) <= 0.002, f"{dd0:+.3f}")

    def table(title, doses, name, pull_lg, term, aug, dd_aug):
        out(f"  {title}")
        out(f"    {name:>6}  pull side: GD      DD   | response side: GD      DD     gap   | log a0 GD, DD (response) | held GD, DD")
        ok, got = True, {}
        for d in doses:
            lgp, ps = pull_lg(d), term(d)
            gp, ep = dial(E, GD, lgp)
            dp = dial(E, DD, lgp)[0]
            gr, er = dial(E, GD, lg0, ps)
            dr, ed = dial(E, DD, lg0, ps)
            ag = la0_at(E, GD, lg0, round(float(np.clip(gr, -2.0, 1.5)) / 0.25) * 0.25, ps)
            ad = la0_at(E, DD, lg0, round(float(np.clip(dr, -2.0, 1.5)) / 0.25) * 0.25, ps)
            ok = ok and abs(gp - aug[d]) <= 0.002
            if d in dd_aug:
                ok = ok and abs(dp - dd_aug[d]) <= 0.002
            got[d] = (gr, dr, held(E, GD, ps), er)
            out(f"    {d:6.1f}  {gp:+.3f}{'*' if ep else ' '} {dp:+.3f}        | {gr:+.3f}{'*' if er else ' '} {dr:+.3f}{'*' if ed else ' '} {dr - gr:+.3f} | "
                f"{ag:+.3f}, {ad:+.3f}          | {held(E, GD, ps):.3f}, {held(E, DD, ps):.3f}")
        out("    (* at an edge of the grid of lambda; log a0 at the grid point nearest to the dial)")
        return ok, got

    okf, flat = table("flat shape, p = k sigma^2/R, sigma = 10 km/s", KFLAT, 'k',
                      lambda k: E['lg_of_k'](k), lambda k: 100.0*k/rk*kpc, AUG_FLAT, {0.0: AUG_DD[0], 2.0: AUG_DD[1]})
    check('the August curve in the usual form is reproduced, flat shape', okf, 'to 0.002 at every k, DD at k = 0 and 2')
    oke, expo = table("exponential disk, p = sigma^2/R_g, R_g half the largest radius", SEXP, 'sigma',
                      lambda s: np.log10((v2 + s*s*rk/rg)/rk*kpc), lambda s: s*s/rg*kpc, AUG_EXP, {0.0: AUG_DD[0], 10.0: AUG_DD[2]})
    check('the August curve in the usual form is reproduced, exponential shape', oke, 'to 0.002 at every sigma, DD at 0 and 10')

    out("  halves and bootstrap on the response side (no mark)")
    for tag, ps in (('flat, k = 2', 100.0*2.0/rk*kpc), ('exponential, sigma = 10', 100.0/rg*kpc)):
        sl, es = dial(E, E['gd_slow'], lg0, ps)
        fs, ef = dial(E, E['gd_fast'], lg0, ps)
        qb = boot(E, GD, lg0, ps, NB_A2, rng)
        out(f"    {tag}: gas-dominated slow {sl:+.3f}{es}, fast {fs:+.3f}{ef}; {NB_A2} draws of the class: "
            f"5th {qb[0]:+.3f}, median {qb[1]:+.3f}, 95th {qb[2]:+.3f}")

    reach = [k for k in KFLAT if 0 < k <= 2.0 and flat[k][0] >= 0.0]
    vf = 'REACHES' if reach else 'OUT OF REACH' if flat[3.0][0] < 0.0 else 'BETWEEN'
    x = expo[10.0][0]
    ve = 'NEUTRALIZED' if x >= 0.0 else 'PARTIAL' if x > -1.0 else 'OUT OF REACH'
    hold_ok = (not reach or flat[reach[0]][2] <= 0.10) and expo[10.0][2] <= 0.10
    if vf == 'OUT OF REACH' or ve == 'OUT OF REACH':
        v = 'FAILS'
    elif vf == 'REACHES' and ve in ('NEUTRALIZED', 'PARTIAL') and hold_ok:
        v = 'ALIVE'
    else:
        v = 'UNDECIDED'
    out(f"  marks: flat shape {vf} (lambda_GD {flat[2.0][0]:+.3f} at k = 2, {flat[3.0][0]:+.3f} at k = 3); "
        f"exponential shape at sigma = 10 {ve} ({x:+.3f})")
    out(f"  VERDICT A2: reading (b) {v}; forecasts of the note: ALIVE 0.05, UNDECIDED 0.15, FAILS 0.80")
    out()


def block_added(E):
    out("ADDED AFTER THE FIRST RUN (no mark): the disk-dominated galaxies faster than the fast band")
    vmax = max(E['VMET'][g] for g in E['GD_LIST'])
    gals = [g for g in E['DD_LIST'] if E['VMET'][g] > vmax]
    out('  ' + describe(E, f'disk-dominated, V > {vmax:.0f} km/s', gals))
    lh, edge = dial(E, gals, E['LGOBS0'])
    q = boot(E, gals, E['LGOBS0'], None, NB_A1, np.random.default_rng(SEED + 1))
    out(f"    lambda = {lh:+.3f}{edge}; {NB_A1} draws of galaxies: 5th {q[0]:+.3f}, median {q[1]:+.3f}, 95th {q[2]:+.3f}")
    out()


def block_fixed(E):
    out("ADDED AFTER THE FIRST RUN (no mark), on a diagnostic of the second computation: the instrument fits a0")
    out("freely for each set; the same dials with a0 held at 1.2e-10 m/s2")
    lg0, vthr, la = E['LGOBS0'], E['VTHR'], math.log10(E['A0_FID'])
    vmax = max(E['VMET'][g] for g in E['GD_LIST'])
    GD, DD = E['GD_LIST'], E['DD_LIST']
    sets = (('gas-dominated, all', GD), ('disk-dominated, all', DD),
            ('gas-dominated, slow', E['gd_slow']), ('disk-dominated, slow', [g for g in DD if E['VMET'][g] <= vthr]),
            ('gas-dominated, 66 to 163', E['gd_fast']), ('disk-dominated, 66 to 163', [g for g in DD if vthr < E['VMET'][g] <= vmax]),
            ('disk-dominated, above 163', [g for g in DD if E['VMET'][g] > vmax]))
    out("    set                           a0 free: lambda, fitted a0 (1e-10 m/s2) | a0 held: lambda")
    for tag, gals in sets:
        lf, ef = dial(E, gals, lg0)
        a0 = 10.0 ** la0_at(E, gals, lg0, round(float(np.clip(lf, -2.0, 1.5)) / 0.25) * 0.25) / 1e-10
        lx, ex = dial(E, gals, lg0, None, la)
        out(f"    {tag:28s}  {lf:+.3f}{'*' if ef else ' '}  {a0:5.2f}                         | {lx:+.3f}{'*' if ex else ' '}")
    rk, kpc = E['rkpc'], E['KPC']
    rg = np.empty_like(rk)
    for g in np.unique(E['gal_id']):
        rg[E['GIDX'][g]] = 0.5*rk[E['GIDX'][g]].max()
    out("  the response side with a0 held at 1.2e-10 m/s2: lambda of the gas-dominated, of the disk-dominated class")
    for tag, ps in (('zero dose', None), ('flat, k = 1', 100.0/rk*kpc), ('flat, k = 2', 200.0/rk*kpc), ('exponential, sigma = 10', 100.0/rg*kpc)):
        g_, eg = dial(E, GD, lg0, ps, la)
        d_, ed = dial(E, DD, lg0, ps, la)
        out(f"    {tag:24s} {g_:+.3f}{'*' if eg else ' '} {d_:+.3f}{'*' if ed else ' '}")
    out("    (* at an edge of the grid of lambda)")
    out()


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    E = august()
    out()
    out(f"seed_gas_pressure.py, run {stamp}")
    out("gas or slowness, and the pressure term on the response side; PAPER4-SEED.md Part B Addendum 4, eighth dated note; intuition-grade")
    out(f"sample {len(E['GD_LIST']) + len(E['DD_LIST'])} galaxies: {len(E['GD_LIST'])} gas-dominated (GD), {len(E['DD_LIST'])} disk-dominated (DD); "
        f"dial lambda, c1 = lambda/2")
    lh0 = dial(E, E['GD_LIST'], E['LGOBS0'])[0]
    check('zero dose, gas-dominated, as in August (-1.309)', abs(lh0 + 1.309) <= 0.002, f"{lh0:+.3f}")
    out()
    rng = np.random.default_rng(SEED)
    block_a1(E, rng)
    block_a2(E, rng)
    block_added(E)
    block_fixed(E)
    nfail = sum(not c for c in CHECKS)
    out(f"checks: {len(CHECKS) - nfail} of {len(CHECKS)} passed")
    if len(sys.argv) > 1:
        with open(sys.argv[1], 'w', encoding='utf-8', newline='\n') as f:
            f.write('\n'.join(LINES) + '\n')
    return 1 if nfail else 0


if __name__ == '__main__':
    sys.exit(main())
