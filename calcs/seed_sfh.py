"""The birth register against the stars: PAPER4-SEED.md, Part B Addendum 4, fifth dated note (2026-12-11).

Needed s = a0*/a0 of the bright dwarfs (calcs/seed_whichh.py, isolated form)
against s_pred = H(z)/H0 at the lookback time tau90 by which 90 per cent of
their stellar mass had formed.

Source of tau90: Weisz, Dolphin, Skillman et al. 2015, "The Star Formation
Histories of Local Group Dwarf Galaxies III. Characterizing Quenching in
Low-Mass Galaxies", arXiv:1503.05195, Table 1, column 8, log(tau90/yr) with
(random, total) upper and lower uncertainties. The rows are parsed from the
paper's own TeX source (https://arxiv.org/e-print/1503.05195, file ms.tex,
sha256 below), not typed in. tau50 is not tabulated there; the cumulative
histories of the 2014 paper sit in the CDS archive (J/ApJ/789/147), which
answered "Page unavailable" on the evening of the run, so the tau50 read of
the note is NOT made here. Sample, marks and forecasts are those of the note,
public before any star-formation history was looked up. Intuition-grade.

Usage (both inputs are downloads, hence -I; run from the repository root):
    py -I -X utf8 calcs/seed_sfh.py <dwarf_mw.csv> <ms.tex> <output>
"""
import datetime
import hashlib
import importlib.util
import os
import re
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))


def module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


WH = module('seed_whichh')
HG = WH.HG

TEX_SHA = '0dcfad1568b48e1cd8a07a234f68ccfb71af7c01f61f12117ef1eede6aba4383'
H0 = 67.4                                   # km/s/Mpc, the note's value
T_H = 977.8 / H0                            # 1/H0 in Gyr
Z_CAP = 20.0
# name as written in the source table -> key of the dwarf table
BRIGHT = (('Fornax', 'fornax_1'), ('Leo~{\\sc I}', 'leo_1'), ('Sculptor', 'sculptor_1'),
          ('Leo~{\\sc II}', 'leo_2'), ('Carina', 'carina_1'), ('Sextans', 'sextans_1'),
          ('Ursa~Minor', 'ursa_minor_1'), ('Draco', 'draco_1'))
OTHERS = (('Canes~Venatici {\\sc I}', 'canes_venatici_1'), ('Canes~Venatici {\\sc II}', 'canes_venatici_2'),
          ('Hercules', 'hercules_1'), ('Leo~{\\sc IV}', 'leo_4'), ('Sagittarius', 'sagittarius_1'))
ROW = re.compile(r'([\d.]+)\$\^\{\+([\d.]+),([\d.]+)\}_\{-([\d.]+),([\d.]+)\}\$')

LINES, CHECKS = [], []


def out(s=''):
    print(s)
    LINES.append(s)


def check(name, ok, detail):
    CHECKS.append(bool(ok))
    out(f"  CHECK {'pass' if ok else 'FAIL'}: {name} ({detail})")


def lookback(z):
    return T_H * quad(lambda x: 1.0 / ((1.0 + x) * WH.hz(x)), 0.0, z)[0]


T_CAP = lookback(Z_CAP)


def z_of_t(t):
    if t >= T_CAP:
        return Z_CAP
    if t <= 0:
        return 0.0
    return brentq(lambda z: lookback(z) - t, 0.0, Z_CAP)


def read_tau90(path):
    """name -> (log tau90, +random, +total, -random, -total), from the table rows of the TeX source"""
    tab = {}
    for line in open(path, encoding='utf-8', errors='replace'):
        cells = line.split('&')
        if len(cells) != 8:
            continue
        m = ROW.search(cells[7])
        if m:
            tab[cells[0].strip()] = tuple(float(x) for x in m.groups())
    return tab


def table(pairs, tab, d, ups_label, mark):
    rows = []
    for name, key in pairs:
        r = [q for q in d if q['key'] == key]
        if name not in tab or not r:
            out(f"    {key:<18s} not in the source table" if name not in tab else f"    {key:<18s} not in the dwarf sample")
            continue
        r = r[0]
        lt, up_r, up_t, lo_r, lo_t = tab[name]
        t, t_lo, t_hi = 10 ** (lt - 9), 10 ** (lt - lo_t - 9), 10 ** (lt + up_t - 9)
        sp, sp_lo, sp_hi = (WH.hz(z_of_t(x)) for x in (t, t_lo, t_hi))
        s = WH.s_iso(r['g_obs'], r['yi'])
        s_lo, s_hi = WH.s_iso(r['g_obs'] - r['g_se'], r['yi']), WH.s_iso(r['g_obs'] + r['g_se'], r['yi'])
        agree = s_lo <= sp_hi and s_hi >= sp_lo
        rows.append(dict(key=key, mv=r['mv'], s=s, sp=sp, agree=agree))
        out(f"    {key:<18s} log tau90 {lt:5.2f} (+{up_r},{up_t} -{lo_r},{lo_t})  tau90 {t:5.2f} Gyr ({t_lo:.2f} to {t_hi:.2f})"
            f"  z {z_of_t(t):4.2f}  s_pred {sp:5.2f} ({sp_lo:.2f} to {sp_hi:.2f})  needed {s:6.2f} ({s_lo:.2f} to {s_hi:.2f})"
            f"  {'AGREES' if agree else 'no'}")
    n, na = len(rows), sum(r['agree'] for r in rows)
    rho, p = spearmanr([r['s'] for r in rows], [r['sp'] for r in rows])
    rmv, pmv = spearmanr([r['s'] for r in rows], [r['mv'] for r in rows])
    if na >= 0.75 * n and rho >= 0.6:
        v = 'HOLDS'
    elif na < 0.5 * n:
        v = 'FAILS'
    else:
        v = 'UNDECIDED'
    out(f"  {ups_label}: {n} dwarfs with data, {na} agree; Spearman of needed with predicted s {rho:+.2f} (p = {p:.3f}); "
        f"of needed s with M_V {rmv:+.2f} (p = {pmv:.3f})" + (f"  ->  the lead {v}" if mark else f"  (no mark; the marks would say {v})"))
    return v


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    out(f"seed_sfh.py, run {stamp}")
    out("the birth register against the stars; PAPER4-SEED.md Part B Addendum 4, fifth dated note; intuition-grade")
    out()
    sha = hashlib.sha256(open(sys.argv[2], 'rb').read()).hexdigest()
    check('the TeX source is the file read on 2026-12-11', sha == TEX_SHA, sha[:16])
    age = lookback(1e5)
    check('age of this cosmology is near 13.8 Gyr', 13.7 < age < 13.9, f"{age:.3f} Gyr")
    check('lookback time inverts', abs(z_of_t(lookback(2.0)) - 2.0) < 1e-8, f"z = {z_of_t(lookback(2.0)):.10f}")
    tab = read_tau90(sys.argv[2])
    check('the source table has 38 rows with a tau90 (39 in the first run: my miscount) and Carina reads 9.46 +0.0,0.11 -0.1,0.12',
          len(tab) == 38 and tab.get('Carina') == (9.46, 0.0, 0.11, 0.1, 0.12), f"{len(tab)} rows, Carina {tab.get('Carina')}")
    raw = HG.load_dwarfs(sys.argv[1])
    d2 = HG.dwarf_class(raw, HG.gam_avg, WH.V_HOST, 2.0, WH.RCOL)
    s_draco = [WH.s_iso(r['g_obs'], r['yi']) for r in d2 if r['key'] == 'draco_1'][0]
    check('needed s of Draco as in data/seed_whichh.txt', abs(s_draco - 15.31) < 0.005, f"{s_draco:.3f}")
    out()
    out(f"TAU90, the time by which 90 per cent of the stellar mass had formed (total uncertainties; cap z = {Z_CAP:.0f} at "
        f"{T_CAP:.2f} Gyr)")
    out("  the eight bright dwarfs, 2.0 Msun/Lsun (the note's test):")
    v = table(BRIGHT, tab, d2, 'verdict line', True)
    out()
    out("  the same at 1.0 Msun/Lsun:")
    table(BRIGHT, tab, HG.dwarf_class(raw, HG.gam_avg, WH.V_HOST, 1.0, WH.RCOL), 'at 1.0 Msun/Lsun', False)
    out()
    out("  other dwarfs present in both tables, 2.0 Msun/Lsun (not in the note, descriptive):")
    table(OTHERS, tab, d2, 'others', False)
    out()
    out("TAU50: NOT RUN. The source of tau90 does not tabulate it, and the archive that holds the cumulative")
    out("  histories of the 2014 paper (CDS, J/ApJ/789/147) answered 'Page unavailable' on the evening of the run.")
    out()
    out(f"VERDICT on tau90: the lead {v}; forecasts of the note for tau90: FAILS 0.4, UNDECIDED 0.45, HOLDS 0.15")
    nfail = CHECKS.count(False)
    out(f"checks: {len(CHECKS) - nfail} of {len(CHECKS)} passed")
    with open(sys.argv[3], 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    sys.exit(0 if nfail == 0 else 1)


if __name__ == '__main__':
    main()
