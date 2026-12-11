"""The boundary flavor: PAPER4-SEED.md, Part B Addendum 4, sixth dated note (2026-12-11).

Do dwarfs that are isolated today (farther than 300 kpc from both the Milky Way
and M31) sit on today's equation, s = a0*/a0 = 1, while satellites need more?

    Gamma_obs = nu(y_i/s),  baryons = 2.0 Msun/Lsun in stars + 1.33 * M_HI

Tables: the Local Volume Database (A. Pace), dwarf_mw.csv (as in
calcs/seed_hostgate.py) and
https://raw.githubusercontent.com/apace7/local_volume_database/main/data/dwarf_local_field.csv
(downloaded 2026-12-11 21:22:38 UTC, after the note was public; sha256
7abace136de17ca141443913e50eaa8d72615b11ccdedc6e8f9b3afd39aa94ab).
Sample, marks and forecasts are those of the note. Intuition-grade.

Usage (both tables are downloads, hence -I; run from the repository root):
    py -I -X utf8 calcs/seed_boundary.py <dwarf_mw.csv> <dwarf_local_field.csv> <output>
"""
import datetime
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


WH = module('seed_whichh')
HG = WH.HG
G, A0, MV_SUN, num = HG.G, HG.A0, HG.MV_SUN, HG.num

D_ISO = 300.0                  # kpc, from both large galaxies
TODAY = (0.7, 1.4)
UPS, RCOL = 2.0, 'rhalf_sph_physical'

LINES, CHECKS = [], []


def out(s=''):
    print(s)
    LINES.append(s)


def check(name, ok, detail):
    CHECKS.append(bool(ok))
    out(f"  CHECK {'pass' if ok else 'FAIL'}: {name} ({detail})")


def rows_of(raw, gas=True):
    """the expressions of seed_hostgate.dwarf_class, with the HI mass added to the baryons"""
    res = []
    for r in raw:
        sig, em, ep = num(r['vlos_sigma']), num(r['vlos_sigma_em']), num(r['vlos_sigma_ep'])
        ul = num(r['vlos_sigma_ul'])
        mv, d, rh = num(r['M_V']), num(r['distance_gc']), num(r[RCOL])
        if not (sig > 0 and np.isnan(ul) and np.isfinite(mv) and d > 0 and rh > 0):
            continue
        mstar = UPS * 10 ** (-0.4 * (mv - MV_SUN))
        lhi, lhi_ul = num(r.get('mass_HI', '')), num(r.get('mass_HI_ul', ''))
        mgas = 1.33 * 10 ** lhi if (gas and np.isfinite(lhi) and np.isnan(lhi_ul)) else 0.0
        mbar = mstar + mgas
        r3 = 4.0 / 3.0 * rh
        g_obs = 6.0 * sig ** 2 * r3 / (G * mbar)
        errs = [e for e in (em, ep) if np.isfinite(e)]
        err = float(np.mean(errs)) if errs else np.nan
        g_se = g_obs * 2.0 * err / sig
        yi = G * (mbar / 2.0) / r3 ** 2 / A0
        s = WH.s_iso(g_obs, yi)
        res.append(dict(key=r['key'], d=d, dm31=num(r['distance_m31']), mv=mv, sig=sig, gasfrac=mgas / mstar,
                        g_obs=g_obs, g_se=g_se, yi=yi, s=s,
                        lo=WH.s_iso(g_obs - g_se, yi) if np.isfinite(g_se) else np.nan,
                        hi=WH.s_iso(g_obs + g_se, yi) if np.isfinite(g_se) else np.nan,
                        w=bool(np.isfinite(g_se) and (g_obs - 1.0) > 2.0 * g_se)))
    return res


def verdict(iso_w, sat_w):
    if len(iso_w) < 4:
        return 'UNDECIDED (fewer than 4 isolated dwarfs in W)', 0, np.nan, np.nan, 0
    at = [r for r in iso_w if r['lo'] <= TODAY[1] and r['hi'] >= TODAY[0]]
    lo_mv, hi_mv = min(r['mv'] for r in iso_w), max(r['mv'] for r in iso_w)
    comp = [r for r in sat_w if lo_mv <= r['mv'] <= hi_mv]
    med_i = float(np.median([r['s'] for r in iso_w]))
    med_s = float(np.median([r['s'] for r in comp])) if comp else np.nan
    if len(at) >= 0.75 * len(iso_w) and med_s >= 2.0 * med_i:
        v = 'HOLDS'
    elif len(at) < 0.5 * len(iso_w):
        v = 'FAILS'
    else:
        v = 'UNDECIDED'
    return v, len(at), med_i, med_s, len(comp)


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    out(f"seed_boundary.py, run {stamp}")
    out("the boundary flavor; PAPER4-SEED.md Part B Addendum 4, sixth dated note; intuition-grade")
    out()
    raw_mw = HG.load_dwarfs(sys.argv[1])
    raw_lf = HG.load_dwarfs(sys.argv[2])
    ref = {r['key']: r for r in HG.dwarf_class(raw_mw, HG.gam_avg, WH.V_HOST, UPS, RCOL)}
    mine = {r['key']: r for r in rows_of(raw_mw, gas=False)}
    dmax = max(max(abs(mine[k]['g_obs'] / ref[k]['g_obs'] - 1.0), abs(mine[k]['yi'] / ref[k]['yi'] - 1.0)) for k in ref)
    check('without gas the expressions reproduce calcs/seed_hostgate.py on the Milky Way table',
          set(mine) == set(ref) and dmax < 1e-12, f"{len(ref)} dwarfs, largest relative difference {dmax:.1e}")
    check('needed s of Draco as in data/seed_whichh.txt', abs(mine['draco_1']['s'] - 15.31) < 0.005, f"{mine['draco_1']['s']:.3f}")
    seen, allrows = set(), []
    for r in rows_of(raw_mw) + rows_of(raw_lf):
        if r['key'] not in seen:
            seen.add(r['key'])
            allrows.append(r)
    iso = [r for r in allrows if r['d'] > D_ISO and r['dm31'] > D_ISO]
    sat = [r for r in rows_of(raw_mw) if r['d'] <= D_ISO]
    iso_w, sat_w = [r for r in iso if r['w']], [r for r in sat if r['w']]
    check('Eridanus II is among the isolated dwarfs', any(r['key'] == 'eridanus_2' for r in iso),
          f"{len(iso)} isolated with a dispersion, {len(iso_w)} in W; {len(sat)} satellites, {len(sat_w)} in W")
    b, a = np.polyfit([r['mv'] for r in sat_w if r['s'] > 0], [np.log10(r['s']) for r in sat_w if r['s'] > 0], 1)
    out()
    out(f"satellites in W: log10 s = {a:.2f} + {b:.3f} M_V (the line a common halo scale would give both groups)")
    out()
    out("ISOLATED DWARFS (farther than 300 kpc from the Milky Way and from M31), ordered by M_V")
    for r in sorted(iso, key=lambda r: r['mv']):
        at = r['lo'] <= TODAY[1] and r['hi'] >= TODAY[0] if r['w'] else False
        res = np.log10(r['s']) - (a + b * r['mv']) if r['s'] > 0 else np.nan
        out(f"  {r['key']:<16s} d {r['d']:5.0f} / {r['dm31']:5.0f} kpc  M_V {r['mv']:6.1f}  sigma {r['sig']:5.1f}  gas/stars {r['gasfrac']:5.2f}  "
            f"Gamma_obs {r['g_obs']:7.1f} +- {r['g_se']:6.1f}  s {r['s']:7.2f} ({r['lo']:.2f} to {r['hi']:.2f})  "
            f"{'W' if r['w'] else '-'}  {'at today' if at else ('no' if r['w'] else '')}  vs satellite line {res:+.2f} dex")
    out()
    v, nat, med_i, med_s, ncomp = verdict(iso_w, sat_w)
    out(f"ALL isolated in W: {len(iso_w)}; at today's value {nat}; median s {med_i:.2f}; satellites of the same M_V range "
        f"({ncomp}): median s {med_s:.2f}  ->  the flavor {v}")
    poor = [r for r in iso_w if r['gasfrac'] < 1.0]
    vp, natp, med_ip, med_sp, ncp = verdict(poor, sat_w)
    out(f"gas-poor isolated in W (no mark): {len(poor)}; at today's value {natp}; median s {med_ip:.2f}; satellites ({ncp}): "
        f"median s {med_sp:.2f}; the marks would say {vp}")
    res = [np.log10(r['s']) - (a + b * r['mv']) for r in iso_w if r['s'] > 0]
    out(f"isolated in W against the satellite line (no mark): median {np.median(res):+.2f} dex, {sum(x < 0 for x in res)} of "
        f"{len(res)} below it")
    lo_mv, hi_mv = min(r['mv'] for r in iso_w), max(r['mv'] for r in iso_w)
    comp = [r for r in sat_w if lo_mv <= r['mv'] <= hi_mv]
    out(f"median M_V (added after the first run): isolated in W {np.median([r['mv'] for r in iso_w]):.1f}, the satellites compared "
        f"{np.median([r['mv'] for r in comp]):.1f}; the satellite line at the isolated median gives s = "
        f"{10 ** (a + b * np.median([r['mv'] for r in iso_w])):.2f}, at the satellites' median {10 ** (a + b * np.median([r['mv'] for r in comp])):.2f}")
    out()
    out(f"VERDICT: the boundary flavor {v}; forecasts of the note: HOLDS 0.2, UNDECIDED 0.45, FAILS 0.35")
    nfail = CHECKS.count(False)
    out(f"checks: {len(CHECKS) - nfail} of {len(CHECKS)} passed")
    with open(sys.argv[3], 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    sys.exit(0 if nfail == 0 else 1)


if __name__ == '__main__':
    main()
