"""Host-pull check of PAPER4-SEED.md, Part B Addendum 4 and its dated note (2026-12-11).

One question to two published tables: does the share f of the standard recipe's
residual effect that is seen in a system fall with the pull of its host?

    f = (Gamma_obs - 1)/(Gamma_std - 1),   x_h = sqrt(g_h/a0),   g_h = V^2/D

Class C: Galactic globular clusters (H. Baumgardt's catalogue of fundamental
parameters). Class D: Milky Way dwarf galaxies (Local Volume Database, A. Pace).
Quantities, samples, pass marks and forecasts are those of the addendum and were
public before this script was written. Intuition-grade: moves no credence.

Usage (the tables are outside data, hence -I):
    py -I -X utf8 calcs/seed_hostgate.py <dwarf_mw.csv> <combined_table.txt> <output> [<orbits_table.txt>]

With the orbit table the pericentre door of the second dated note is added
(downloaded 2026-12-11 18:07:18 UTC, after that note was public):
    https://people.smp.uq.edu.au/HolgerBaumgardt/globular/orbits_table.txt
        sha256 c95a085586e11e29a655a69fb9c31116072f774209ce561c11c92de1ede4bda3

Sources, downloaded 2026-12-11 17:47:38 UTC:
    https://raw.githubusercontent.com/apace7/local_volume_database/main/data/dwarf_mw.csv
        sha256 e1869e62549bd52d2cb19972c1102d046f6655f1b6a838aa6005ecc9d157a2e0
    https://people.smp.uq.edu.au/HolgerBaumgardt/globular/combined_table.txt
        sha256 783099d2ed825991b41d0c5f0c08d4ddf462b3b64e69984988aabd155c9ed7cc
"""
import csv
import hashlib
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.stats import spearmanr

G = 4.300917e-3                    # pc (km/s)^2 / Msun
A0 = 1.2e-10 / 3.240779e-11        # a0 in (km/s)^2 / pc
MV_SUN = 4.83
MYR = 0.9778                       # pc/(km/s) in Myr
V_HOST = (200.0, 170.0, 230.0)     # km/s; first is the adopted value
UPS_D = (2.0, 1.0, 3.0)            # dwarfs, Msun/Lsun in V; first is adopted
SHA = {'dwarf': 'e1869e62549bd52d2cb19972c1102d046f6655f1b6a838aa6005ecc9d157a2e0',
       'clust': '783099d2ed825991b41d0c5f0c08d4ddf462b3b64e69984988aabd155c9ed7cc',
       'orbit': 'c95a085586e11e29a655a69fb9c31116072f774209ce561c11c92de1ede4bda3'}
R_PERI_MIN = 30.0                  # kpc, sample P of the second dated note
BRIGHT = ('leo_1', 'leo_2', 'fornax_1', 'sculptor_1', 'carina_1', 'draco_1', 'ursa_minor_1', 'sextans_1')
OUT = []
CHECKS = []


def text(s=''):
    OUT.append(s)
    print(s)


def check(name, ok, detail):
    CHECKS.append(bool(ok))
    text(f"  CHECK {'PASS' if ok else 'FAILED'}: {name} ({detail})")


def nu(y):
    return -1.0 / np.expm1(-np.sqrt(y))


def kk(y):
    """dln nu / dln y."""
    x = np.sqrt(y)
    return -0.5 * x / np.expm1(x)


def y_ext(gh):
    """Newtonian equivalent of the observed host pull, both in units of a0."""
    return brentq(lambda y: nu(y) * y - gh, 1e-30, 1e8, xtol=1e-300, rtol=1e-14)


def gam_1d(yi, ye):
    return (nu(yi + ye) * (yi + ye) - nu(ye) * ye) / yi


def gam_avg(yi, ye):
    yt = np.hypot(yi, ye)
    return nu(yt) * (1.0 + kk(yt) / 3.0 * (ye / yt) ** 2)


FORMS = (('one-dimensional', gam_1d), ('angle-averaged', gam_avg))


def host(d_kpc, v):
    gh = v * v / (d_kpc * 1000.0) / A0
    return gh, y_ext(gh)


def num(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return np.nan
    return v if np.isfinite(v) else np.nan


def sha256(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


# ---------------------------------------------------------------- clusters

def load_clusters(path):
    rows, skipped = [], 0
    for line in open(path, encoding='utf-8', errors='replace'):
        if line.startswith('#') or not line.strip():
            continue
        t = line.split()
        r = dict(name=t[0])
        try:
            r.update(rgc=float(t[5]), nrv=int(float(t[7])), mass=float(t[9]), ml=float(t[13]),
                     dml=float(t[14]), rhm=float(t[17]))
        except (ValueError, IndexError):
            skipped += 1
            continue
        if min(r['rgc'], r['mass'], r['ml'], r['rhm']) > 0:
            rows.append(r)
        else:
            skipped += 1
    return rows, skipped


def cluster_gamma(rows, form, v, ups):
    g = []
    for r in rows:
        mstar = ups * r['mass'] / r['ml']
        yi = G * (mstar / 2.0) / r['rhm'] ** 2 / A0
        gh, ye = host(r['rgc'], v)
        g.append((yi, gh, form(yi, ye)))
    return np.array(g)


def cluster_class(rows, form, v, ups_fixed=None):
    """Calibrate the stellar mass-to-light ratio inside the table, then form f."""
    ml = np.array([r['ml'] for r in rows])
    dml = np.array([r['dml'] for r in rows])
    nrv = np.array([r['nrv'] for r in rows])
    dyn = dml > 0                   # rows with zero error carry an assumed value (1.80), not a dynamical one
    ups = 2.0
    for _ in range(50):
        gam = cluster_gamma(rows, form, v, ups)[:, 2]
        new = float(np.median(ml[(gam < 1.05) & dyn]))
        if abs(new - ups) < 1e-9:
            break
        ups = new
    else:
        raise RuntimeError('calibration of the stellar mass-to-light ratio did not converge')
    cal = ml[(gam < 1.05) & dyn]
    band = np.percentile(cal, [16, 84])
    if ups_fixed is not None:
        ups = ups_fixed
    g = cluster_gamma(rows, form, v, ups)
    low = g[:, 2] >= 1.5
    good = low & dyn & (dml / ml < 0.5) & (nrv >= 10)
    f = (ml / ups - 1.0) / (g[:, 2] - 1.0)
    se = (dml / ups) / (g[:, 2] - 1.0)
    return dict(ups=ups, band=band, ncal=len(cal), g=g, low=low, good=good, f=f, se=se)


def wmean(f, se):
    w = 1.0 / se ** 2
    return float(np.sum(w * f) / np.sum(w)), float(1.0 / np.sqrt(np.sum(w)))


def verdict_c(m, s):
    if m >= 0.4 and m - 2 * s > 0:
        return 'HOLD'
    if m + 2 * s < 0.4:
        return 'FAIL'
    return 'UNDECIDED'


# ------------------------------------------------------------------ dwarfs

def load_dwarfs(path):
    return list(csv.DictReader(open(path, encoding='utf-8')))


def dwarf_class(rows, form, v, ups, rcol):
    out = []
    for r in rows:
        sig, em, ep = num(r['vlos_sigma']), num(r['vlos_sigma_em']), num(r['vlos_sigma_ep'])
        ul = num(r['vlos_sigma_ul'])
        mv, d, rh = num(r['M_V']), num(r['distance_gc']), num(r[rcol])
        if not (sig > 0 and np.isnan(ul) and np.isfinite(mv) and d > 0 and rh > 0):
            continue
        mstar = ups * 10 ** (-0.4 * (mv - MV_SUN))
        r3 = 4.0 / 3.0 * rh
        g_obs = 6.0 * sig ** 2 * r3 / (G * mstar)
        errs = [e for e in (em, ep) if np.isfinite(e)]
        err = float(np.mean(errs)) if errs else np.nan
        g_se = g_obs * 2.0 * err / sig
        yi = G * (mstar / 2.0) / r3 ** 2 / A0
        gh, ye = host(d, v)
        g_std = form(yi, ye)
        out.append(dict(key=r['key'], conf=r.get('confirmed_galaxy', ''), d=d, rh=rh, sig=sig, r3=r3, mv=mv,
                        mstar=mstar, tc=r3 / sig * MYR,
                        yi=yi, xh=np.sqrt(gh), g_obs=g_obs, g_se=g_se, g_std=g_std,
                        f=(g_obs - 1.0) / (g_std - 1.0), fse=g_se / (g_std - 1.0)))
    return out


def dwarf_stats(d):
    f = np.array([r['f'] for r in d])
    xh = np.array([r['xh'] for r in d])
    rho, p = spearmanr(xh, f)
    o = np.argsort(xh)
    k = len(o) // 3
    med = [float(np.median(f[o[:k]])), float(np.median(f[o[k:len(o) - k]])), float(np.median(f[o[len(o) - k:]]))]
    xm = [float(np.median(xh[o[:k]])), float(np.median(xh[o[k:len(o) - k]])), float(np.median(xh[o[len(o) - k:]]))]
    if rho > 0 and p < 0.05:
        v = 'FAIL'
    elif med[2] < med[0]:
        v = 'HOLD-compatible'
    else:
        v = 'UNDECIDED'
    return dict(n=len(f), rho=float(rho), p=float(p), med=med, xm=xm, medall=float(np.median(f)), verdict=v)


# -------------------------------------------------------------------- main

def main():
    p_dw, p_cl, p_out = sys.argv[1:4]
    text('Host-pull check of PAPER4-SEED.md, Part B Addendum 4 (calcs/seed_hostgate.py)')
    text('f = share of the standard recipe\'s residual effect that is seen; x_h = sqrt(host pull / a0)')
    text('')
    text('Checks')
    check('dwarf table is the downloaded file', sha256(p_dw) == SHA['dwarf'], 'sha256')
    check('cluster table is the downloaded file', sha256(p_cl) == SHA['clust'], 'sha256')
    for name, form in FORMS:
        ye = y_ext(1e-9)
        d = abs(form(1e-4, ye) / nu(1e-4) - 1.0)
        check(f'{name}: no host, deep limit equals nu(y_i)', d < 1e-5, f'{d:.1e}, mark 1e-5')
        d = abs(form(100.0, y_ext(0.1)) - 1.0)
        check(f'{name}: Newtonian limit', d < 1e-3, f'{d:.1e}, mark 1e-3')
    ye = y_ext(1.8)
    d = abs(nu(ye) * ye - 1.8)
    check('host solve reproduces the pull', d < 1e-10, f'{d:.1e}, mark 1e-10')
    lim1, lim3 = nu(ye) * (1 + kk(ye)), nu(ye) * (1 + kk(ye) / 3)
    d1, d3 = abs(gam_1d(1e-6, ye) - lim1), abs(gam_avg(1e-6, ye) - lim3)
    check('one-dimensional form, host-dominated limit nu_e(1 + K_e)', d1 < 1e-4, f'{d1:.1e}, mark 1e-4; value {lim1:.4f}')
    check('angle-averaged form, host-dominated limit nu_e(1 + K_e/3)', d3 < 1e-4, f'{d3:.1e}, mark 1e-4; value {lim3:.4f}')

    dw = load_dwarfs(p_dw)
    cl, skipped = load_clusters(p_cl)
    text(f'  dwarf table rows {len(dw)}; cluster table rows read {len(cl)}, skipped {skipped}')

    # which radius does the database's own Wolf mass use?
    best = None
    for rcol in ('rhalf_sph_physical', 'rhalf_physical'):
        dd = []
        for r in dw:
            sig, rh, mw = num(r['vlos_sigma']), num(r[rcol]), num(r['mass_dynamical_wolf'])
            if sig > 0 and rh > 0 and np.isfinite(mw) and np.isnan(num(r['vlos_sigma_ul'])):
                mine = 4.0 * sig ** 2 * rh / G
                dd.append(abs(np.log10(mine) - (mw if mw < 30 else np.log10(mw))))
        m = float(np.median(dd)) if dd else np.nan
        text(f'  database Wolf mass against 4 sigma^2 R/G with {rcol}: median |dex| {m:.4f} over {len(dd)}')
        if best is None or m < best[1]:
            best = (rcol, m)
    rcol = best[0]
    check('one radius column reproduces the database Wolf mass', best[1] < 0.02, f'{rcol}, {best[1]:.4f} dex, mark 0.02')
    dd = []
    for r in dw:
        mv, ms = num(r['M_V']), num(r['mass_stellar'])
        if np.isfinite(mv) and np.isfinite(ms):
            dd.append(abs(np.log10(2.0 * 10 ** (-0.4 * (mv - MV_SUN))) - (ms if ms < 30 else np.log10(ms))))
    m = float(np.median(dd))
    check('database stellar mass is 2 Msun per Lsun of V light', m < 0.02, f'median {m:.4f} dex over {len(dd)}, mark 0.02')

    results, classes = {}, {}
    for fname, form in FORMS:
        text('')
        text('=' * 100)
        text(f'Standard recipe in its {fname} form')
        text('=' * 100)

        # ---- class C
        c = cluster_class(cl, form, V_HOST[0])
        text('')
        text(f'Class C, star clusters (V = {V_HOST[0]:.0f} km/s). Stellar mass-to-light ratio from {c["ncal"]} clusters the recipe')
        text(f'calls Newtonian: median {c["ups"]:.3f}, 16th to 84th percentile {c["band"][0]:.2f} to {c["band"][1]:.2f}.')
        text(f'Clusters with Gamma_std >= 1.5: {int(c["low"].sum())}; of these with relative M/L error < 0.5 (and not zero) and N_RV >= 10: {int(c["good"].sum())}')
        text(f'  {"cluster":<12}{"R_GC":>7}{"r_hm":>7}{"N_RV":>6}{"M/L":>7}{"err":>6}{"y_i":>9}{"x_h":>7}{"G_std":>7}{"G_obs":>7}{"f":>8}{"se":>7}  used')
        for i in np.argsort(-c['g'][:, 2]):
            if not c['low'][i]:
                continue
            r = cl[i]
            text(f'  {r["name"]:<12}{r["rgc"]:>7.1f}{r["rhm"]:>7.1f}{r["nrv"]:>6d}{r["ml"]:>7.2f}{r["dml"]:>6.2f}'
                 f'{c["g"][i, 0]:>9.4f}{np.sqrt(c["g"][i, 1]):>7.3f}{c["g"][i, 2]:>7.2f}{r["ml"] / c["ups"]:>7.2f}'
                 f'{c["f"][i]:>8.2f}{c["se"][i]:>7.2f}  {"yes" if c["good"][i] else "no"}')
        cres = {}
        if c['good'].sum() >= 1:
            m, s = wmean(c['f'][c['good']], c['se'][c['good']])
            cres = dict(n=int(c['good'].sum()), mean=m, se=s, verdict=verdict_c(m, s))
            xh = np.sqrt(c['g'][c['good'], 1])
            text(f'  inverse-variance mean f = {m:.3f} +- {s:.3f} over {cres["n"]} clusters -> {cres["verdict"]}')
            text(f'  (pass marks: HOLD mean >= 0.4 and mean - 2 se > 0; FAIL mean + 2 se < 0.4)')
            text(f'  host pull of these clusters: x_h {xh.min():.2f} to {xh.max():.2f}; exp(-x_h) {np.exp(-xh.max()):.2f} to {np.exp(-xh.min()):.2f}, '
                 f'exp(-2 x_h) {np.exp(-2 * xh.max()):.2f} to {np.exp(-2 * xh.min()):.2f}')
            text('  sensitivity:')
            for v in V_HOST[1:]:
                cc = cluster_class(cl, form, v)
                if cc['good'].sum():
                    mm, ss = wmean(cc['f'][cc['good']], cc['se'][cc['good']])
                    text(f'    V = {v:.0f} km/s: {int(cc["good"].sum())} clusters, mean f = {mm:.3f} +- {ss:.3f} -> {verdict_c(mm, ss)}')
            for u in c['band']:
                cc = cluster_class(cl, form, V_HOST[0], ups_fixed=float(u))
                if cc['good'].sum():
                    mm, ss = wmean(cc['f'][cc['good']], cc['se'][cc['good']])
                    text(f'    stellar M/L = {u:.2f}: {int(cc["good"].sum())} clusters, mean f = {mm:.3f} +- {ss:.3f} -> {verdict_c(mm, ss)}')
        else:
            cres = dict(n=0, mean=np.nan, se=np.nan, verdict='UNDECIDED')
            text('  no cluster passes the cuts -> UNDECIDED')

        # ---- class D
        d = dwarf_class(dw, form, V_HOST[0], UPS_D[0], rcol)
        st = dwarf_stats(d)
        text('')
        text(f'Class D, Milky Way dwarf galaxies with a measured dispersion (V = {V_HOST[0]:.0f} km/s, M/L = {UPS_D[0]:.0f}, radius {rcol}): {st["n"]}')
        text(f'  {"key":<22}{"D_GC":>7}{"R_h":>7}{"sigma":>7}{"y_i":>9}{"x_h":>7}{"G_std":>8}{"G_obs":>9}{"f":>9}{"se":>8}')
        for r in sorted(d, key=lambda r: r['xh']):
            text(f'  {r["key"]:<22}{r["d"]:>7.1f}{r["rh"]:>7.0f}{r["sig"]:>7.1f}{r["yi"]:>9.4f}{r["xh"]:>7.3f}{r["g_std"]:>8.2f}'
                 f'{r["g_obs"]:>9.1f}{r["f"]:>9.2f}{r["fse"]:>8.2f}')
        text(f'  Spearman rho(f, x_h) = {st["rho"]:+.3f}, p = {st["p"]:.4f}; median f = {st["medall"]:.2f}')
        text(f'  thirds of x_h (median x_h {st["xm"][0]:.2f}, {st["xm"][1]:.2f}, {st["xm"][2]:.2f}): median f {st["med"][0]:.2f}, {st["med"][1]:.2f}, {st["med"][2]:.2f} -> {st["verdict"]}')
        text('  (pass marks: FAIL rho > 0 with p < 0.05; HOLD-compatible upper third below lower third)')
        text('  sensitivity and variant:')
        for v in V_HOST[1:]:
            s2 = dwarf_stats(dwarf_class(dw, form, v, UPS_D[0], rcol))
            text(f'    V = {v:.0f} km/s: rho {s2["rho"]:+.3f}, p {s2["p"]:.4f}, thirds {s2["med"][0]:.2f}, {s2["med"][1]:.2f}, {s2["med"][2]:.2f} -> {s2["verdict"]}')
        for u in UPS_D[1:]:
            s2 = dwarf_stats(dwarf_class(dw, form, V_HOST[0], u, rcol))
            text(f'    M/L = {u:.0f}: rho {s2["rho"]:+.3f}, p {s2["p"]:.4f}, median f {s2["medall"]:.2f}, thirds {s2["med"][0]:.2f}, {s2["med"][1]:.2f}, {s2["med"][2]:.2f} -> {s2["verdict"]}')
        dv = [r for r in d if str(r['conf']).strip() in ('1', '1.0', 'True') and not any(k in r['key'] for k in ('lmc', 'smc', 'sagittarius'))]
        if len(dv) >= 6:
            s2 = dwarf_stats(dv)
            text(f'    confirmed galaxies without the Magellanic Clouds and Sagittarius ({s2["n"]}): rho {s2["rho"]:+.3f}, p {s2["p"]:.4f}, '
                 f'median f {s2["medall"]:.2f}, thirds {s2["med"][0]:.2f}, {s2["med"][1]:.2f}, {s2["med"][2]:.2f} -> {s2["verdict"]}')
        results[fname] = (cres, st)
        classes[fname] = c

        # ---- added after the first run (descriptive, not in the addendum): the two kinds side by side
        gi = np.where(c['good'])[0]
        if len(gi):
            cr = np.array([cl[i]['rhm'] for i in gi])
            cx = np.sqrt(c['g'][gi, 1])
            cgo = np.array([cl[i]['ml'] / c['ups'] for i in gi])
            cms = np.array([c['ups'] * cl[i]['mass'] / cl[i]['ml'] for i in gi])
            ct = np.array([cl[i]['rhm'] / np.sqrt(G * cl[i]['mass'] / (6.0 * cl[i]['rhm'])) * MYR for i in gi])
            m = [r for r in d if cr.min() <= r['r3'] <= cr.max() and cx.min() <= r['xh'] <= cx.max()]
            text('')
            text('Added after the first run, descriptive (not in the addendum): the two kinds of object side by side')
            text(f'  clusters used ({len(gi)}): 3D half radius {cr.min():.0f} to {cr.max():.0f} pc, x_h {cx.min():.2f} to {cx.max():.2f}, '
                 f'stellar mass median {np.median(cms):.2e} Msun,')
            text(f'    crossing time r/sigma median {np.median(ct):.0f} Myr ({ct.min():.0f} to {ct.max():.0f}); '
                 f'Gamma_obs {cgo.min():.2f} to {cgo.max():.2f}, median {np.median(cgo):.2f}')
            if m:
                go = np.array([r['g_obs'] for r in m])
                text(f'  dwarfs inside the same ranges of radius and x_h ({len(m)}: {", ".join(r["key"] for r in m)}):')
                text(f'    stellar mass median {np.median([r["mstar"] for r in m]):.2e} Msun, crossing time median {np.median([r["tc"] for r in m]):.0f} Myr; '
                     f'Gamma_obs {go.min():.0f} to {go.max():.0f}, median {np.median(go):.0f}')
            # added after a fresh read of code and claims: what the dwarf statements rest on
            sure = [r for r in d if r['g_se'] > 0 and r['g_obs'] / r['g_se'] > 2.0]
            ms = [r for r in m if r in sure]
            text(f'    of these, with Gamma_obs above 2 of its own errors: {", ".join(r["key"] for r in ms) or "none"}')
            few = [r for r in sure if r['mstar'] < np.median(cms)]
            if few:
                go = np.array([r['g_obs'] for r in few])
                text(f'  dwarfs with less stellar mass than the clusters\' median and Gamma_obs above 2 of its own errors: {len(few)}, '
                     f'Gamma_obs {go.min():.0f} to {go.max():.0f}')
            bright = [r for r in d if r['key'] in BRIGHT]
            if bright:
                text(f'  the {len(bright)} bright dwarfs ({", ".join(r["key"] for r in bright)}):')
                text(f'    D_GC {min(r["d"] for r in bright):.0f} to {max(r["d"] for r in bright):.0f} kpc, stellar mass '
                     f'{min(r["mstar"] for r in bright):.1e} to {max(r["mstar"] for r in bright):.1e} Msun, crossing time '
                     f'{min(r["tc"] for r in bright):.0f} to {max(r["tc"] for r in bright):.0f} Myr, Gamma_obs '
                     f'{min(r["g_obs"] for r in bright):.1f} to {max(r["g_obs"] for r in bright):.1f}, Gamma_std '
                     f'{min(r["g_std"] for r in bright):.1f} to {max(r["g_std"] for r in bright):.1f}')
                text(f'    clusters used: R_GC {min(cl[i]["rgc"] for i in gi):.0f} to {max(cl[i]["rgc"] for i in gi):.0f} kpc, '
                     f'Gamma_std {c["g"][gi, 2].min():.1f} to {c["g"][gi, 2].max():.1f}')
            xs = np.array([r['xh'] for r in d])
            r1, p1 = spearmanr(xs, [r['g_obs'] for r in d])
            r2, p2 = spearmanr([r['mv'] for r in d], [r['d'] for r in d])
            r3, p3 = spearmanr([r['mv'] for r in d], [r['f'] for r in d])
            text(f'  dwarfs, Spearman: Gamma_obs with x_h {r1:+.2f} (p {p1:.3f}); M_V with D_GC {r2:+.2f} (p {p2:.3f}); M_V with f {r3:+.2f} (p {p3:.4f})')
            # mean stellar density inside the 3D half radius, Msun/pc^3 (an outside reader's candidate variable);
            # the Magellanic Clouds rotate, the dispersion estimator does not apply to them
            vol = lambda r: 4.0 / 3.0 * np.pi * r ** 3
            cd = sorted((cms[k] / 2.0 / vol(cr[k]), cl[i]['name'], cgo[k]) for k, i in enumerate(gi))
            dd = sorted(((r['mstar'] / 2.0 / vol(r['r3']), r['key'], r['g_obs']) for r in d if r['key'] not in ('lmc', 'smc')), reverse=True)
            mc = [(r['mstar'] / 2.0 / vol(r['r3']), r['key'], r['g_obs']) for r in d if r['key'] in ('lmc', 'smc')]
            text(f'  mean stellar density inside the half radius: clusters {cd[0][0]:.4f} to {cd[-1][0]:.2f} Msun/pc3, '
                 f'dwarfs without the Magellanic Clouds {dd[-1][0]:.5f} to {dd[0][0]:.4f}')
            text('    least dense clusters: ' + '; '.join(f'{n} {x:.4f} (Gamma_obs {g:.2f})' for x, n, g in cd[:4]))
            text('    densest dwarfs: ' + '; '.join(f'{n} {x:.4f} (Gamma_obs {g:.1f})' for x, n, g in dd[:4]))
            text('    Magellanic Clouds (rotating; estimator not valid): ' + '; '.join(f'{n} {x:.4f} (Gamma_obs {g:.1f})' for x, n, g in mc))
            ta = np.array([r['tc'] for r in d])
            text(f'  all {len(d)} dwarfs: crossing time median {np.median(ta):.0f} Myr ({ta.min():.0f} to {ta.max():.0f}), '
                 f'stellar mass median {np.median([r["mstar"] for r in d]):.2e} Msun')

    # ---- reading rule and forecasts
    text('')
    text('=' * 100)
    text('Reading rule of the addendum (a class whose verdicts differ between the two forms is UNDECIDED)')
    text('=' * 100)
    cv = {results[n][0]['verdict'] for n, _ in FORMS}
    dv = {results[n][1]['verdict'] for n, _ in FORMS}
    c_fin = cv.pop() if len(cv) == 1 else 'UNDECIDED'
    d_fin = dv.pop() if len(dv) == 1 else 'UNDECIDED'
    if c_fin == 'HOLD' and d_fin != 'FAIL':
        overall = 'candidate 1 HOLDS as the single reason'
    elif c_fin == 'FAIL':
        overall = 'candidate 1 FAILS as the single reason'
    else:
        overall = 'UNDECIDED'
    text(f'  class C: {c_fin}; class D: {d_fin}; overall: {overall}')
    text('  local anchors from the record, not measured here: cleanest wide pairs f <= 0.20 (0.40 in two side readings);')
    text('  Cassini quadrupole f <= 0.19 to 0.25; both at the Sun, where the measured pull is 1.8 a0 (233 km/s at 8.2 kpc,')
    text('  not the V = 200 km/s adopted for the halo): x_h = 1.34, exp(-x_h) = 0.26, exp(-2 x_h) = 0.07')
    text('')
    text('Forecasts of the addendum')
    for n, _ in FORMS:
        cres, st = results[n]
        text(f'  {n}: class C {cres["verdict"]} (forecast FAIL 0.50, UNDECIDED 0.40, HOLD 0.10); clusters passing the cuts {cres["n"]} '
             f'(at least 3: 0.65 -> {"hit" if cres["n"] >= 3 else "missed"}); dwarfs rho > 0 with p < 0.05 (0.60) -> '
             f'{"hit" if st["rho"] > 0 and st["p"] < 0.05 else "missed"}; median f of the dwarfs above 1 (0.75) -> {"hit" if st["medall"] > 1 else "missed"}')
    # ---- pericentre door (second dated note)
    if len(sys.argv) > 4:
        p_or = sys.argv[4]
        text('')
        text('=' * 100)
        text('Pericentre door (second dated note): do far clusters that never come near the Galaxy show the effect?')
        text('=' * 100)
        check('orbit table is the downloaded file', sha256(p_or) == SHA['orbit'], 'sha256')
        orb = {}
        for line in open(p_or, encoding='utf-8', errors='replace'):
            t = line.split()
            if line.startswith('#') or len(t) < 31:
                continue
            try:
                orb[t[0]] = (float(t[27]), float(t[28]), float(t[29]))
            except ValueError:
                continue
        doors = []
        for fname, _ in FORMS:
            c = classes[fname]
            gi = [i for i in np.where(c['good'])[0] if cl[i]['name'] in orb]
            miss = [cl[i]['name'] for i in np.where(c['good'])[0] if cl[i]['name'] not in orb]
            text('')
            text(f'{fname} form: {len(gi)} of the clusters used have an orbit' + (f' (none for {", ".join(miss)})' if miss else ''))
            text(f'  {"cluster":<16}{"R_GC":>7}{"R_per":>7}{"err":>6}{"R_apo":>7}{"x_per":>7}{"f":>8}{"se":>7}  in P')
            xp, ff, ss, inp = [], [], [], []
            for i in sorted(gi, key=lambda i: -orb[cl[i]['name']][0]):
                rp, drp, ra = orb[cl[i]['name']]
                x = np.sqrt(V_HOST[0] ** 2 / (rp * 1000.0) / A0)
                xp.append(x), ff.append(c['f'][i]), ss.append(c['se'][i]), inp.append(rp >= R_PERI_MIN)
                text(f'  {cl[i]["name"]:<16}{cl[i]["rgc"]:>7.1f}{rp:>7.1f}{drp:>6.1f}{ra:>7.1f}{x:>7.2f}{c["f"][i]:>8.2f}{c["se"][i]:>7.2f}  {"yes" if rp >= R_PERI_MIN else "no"}')
            xp, ff, ss, inp = np.array(xp), np.array(ff), np.array(ss), np.array(inp)
            n_p = int(inp.sum())
            if n_p >= 1:
                m, s = wmean(ff[inp], ss[inp])
                door = 'CLOSED' if n_p >= 3 and m + 2 * s < 0.3 else 'OPEN'
                text(f'  sample P (R_per >= {R_PERI_MIN:.0f} kpc): {n_p} clusters, mean f = {m:.3f} +- {s:.3f}, mean + 2 se = {m + 2 * s:.3f}')
            else:
                door = 'OPEN'
                text(f'  sample P (R_per >= {R_PERI_MIN:.0f} kpc): no cluster')
            rho, p = spearmanr(xp, ff)
            text(f'  Spearman rho(f, x_per) over the {len(ff)} clusters: {rho:+.2f} (p {p:.3f}); the door predicts a negative one')
            doors.append((door, n_p))
        final = 'CLOSED' if all(d == 'CLOSED' for d, _ in doors) else 'OPEN'
        text('')
        text(f'  DOOR {final} (marks: CLOSED needs at least 3 clusters in P and mean + 2 se < 0.3 under both forms)')
        text(f'  forecasts: at least 3 clusters in P (0.55) -> {"hit" if all(n >= 3 for _, n in doors) else "missed"}; '
             f'DOOR CLOSED (0.45) -> {"hit" if final == "CLOSED" else "missed"}')

    text('')
    nfail = len(CHECKS) - sum(CHECKS)
    text(f'Checks: {sum(CHECKS)} of {len(CHECKS)} passed' + ('' if nfail == 0 else f'; {nfail} FAILED'))
    open(p_out, 'w', encoding='utf-8', newline='\n').write('\n'.join(OUT) + '\n')
    sys.exit(0 if nfail == 0 else 1)


if __name__ == '__main__':
    main()
