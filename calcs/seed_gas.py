"""seed_gas.py: the numbers of the eighth note, and the faint dwarfs that hold gas (Test B)

PAPER4-SEED.md Part B Addendum 4, eighth dated note. Intuition-grade: moves no credence.

N  arithmetic of the note, no table: the horizon temperature of a0, the weight of a pressure
   term on the pull side and on the response side, the noise accelerations of turbulent gas
B  dwarfs fainter than M_V = -12.5 that hold gas, with a stellar velocity dispersion, in the
   three tables of the Local Volume Database (Pace 2024), estimator of calcs/seed_boundary.py:
     PRESENT BARYONS  s_all (gas counted) near 1
     GAS-BLIND        s_stars (stars alone) on the gas-free satellites' line of the sixth outcome

tables (each in its own directory):
    https://raw.githubusercontent.com/apace7/local_volume_database/main/data/dwarf_mw.csv
    https://raw.githubusercontent.com/apace7/local_volume_database/main/data/dwarf_local_field.csv
    https://raw.githubusercontent.com/apace7/local_volume_database/main/data/dwarf_m31.csv
usage:
    py -I -X utf8 calcs/seed_gas.py <dwarf_mw.csv> <dwarf_local_field.csv> <dwarf_m31.csv> data/seed_gas.txt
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


SB = module('seed_boundary')
HG = SB.HG

SAT_LINE = (2.62, 0.231)          # log10 s = a + b M_V, satellites in W, data/seed_boundary.txt
MV_LIM, GAS_MIN = -12.5, 0.1
TODAY = (0.7, 1.4)
D_ISO = 300.0
LEO_T = (1.76, 5.5)               # s with gas (data/seed_boundary.txt), stars alone (data/seed_expansion.txt)
HBAR, C_SI, K_B, A0_SI = 1.054571817e-34, 2.99792458e8, 1.380649e-23, 1.2e-10
A0_KPC = A0_SI / 3.240779e-14     # (km/s)^2 / kpc

LINES, CHECKS = [], []


def out(s=''):
    print(s)
    LINES.append(s)


def check(name, ok, detail):
    CHECKS.append(bool(ok))
    out(f"  CHECK {'pass' if ok else 'FAIL'}: {name} ({detail})")


def nu(y):
    return 1.0 / (1.0 - np.exp(-np.sqrt(y)))


def block_n():
    out("N  ARITHMETIC OF THE NOTE (no table)")
    t = HBAR * A0_SI / (2.0 * np.pi * C_SI * K_B)
    out(f"  horizon temperature of a0, hbar a0 / (2 pi c k): {t:.2e} K; gas at 1e4 K is hotter by a factor {1e4 / t:.1e}")
    out("  a pressure term p = epsilon g_N: change of g_obs/g_N on the pull side (-epsilon) and on the response side")
    out("      y   epsilon   pull side   response side   ratio   1/(2 sqrt y) + 1/2")
    for y in (0.01, 0.03, 0.1):
        for eps in (0.1, 0.3, 0.5):
            mi = nu(y * (1.0 - eps)) * (1.0 - eps) - nu(y)
            out(f"   {y:5.2f}   {eps:4.1f}     {-eps:+.2f}        {mi:+.2f}         {mi / -eps:4.1f}       {1.0 / (2.0 * np.sqrt(y)) + 0.5:4.1f}")
    h, dmax = 1e-6, 0.0
    for y in (0.01, 0.03, 0.1):
        w = (nu(y * (1.0 + h)) * (1.0 + h) - nu(y * (1.0 - h)) * (1.0 - h)) / (2.0 * h) / 1.0
        dmax = max(dmax, abs(w / (1.0 / (2.0 * np.sqrt(y)) + 0.5) - 1.0))
    check('first-order weight d(nu g)/dg against 1/(2 sqrt y) + 1/2', dmax < 0.03, f"largest relative difference {dmax:.3f} at y = 0.01 to 0.1")
    out("  epsilon per unit k, (sigma/V_N)^2: " + ', '.join(f"sigma {s} V_N {v}: {(s / v) ** 2:.2f}" for s in (8, 10) for v in (15, 20, 30)))
    out("  turbulent accelerations sigma^2/L, 10 km/s at 100 pc with sigma ~ L^(1/3):")
    for L in (1000.0, 100.0, 10.0, 1.0):
        v = 10.0 * (L / 100.0) ** (1.0 / 3.0)
        out(f"    L = {L:6.0f} pc: sigma {v:5.2f} km/s, {v * v / (L / 1000.0) / A0_KPC:.2f} a0")
    out(f"  the pressure term of an exponential disk, sigma = 10 km/s, R_g = 6.2 kpc: {100.0 / 6.2 / A0_KPC:.4f} a0")
    out()


def table(path):
    raw = HG.load_dwarfs(path)
    both, lim = {}, {r['key']: HG.num(r.get('mass_HI_ul', '')) for r in raw}
    for g, s in zip(SB.rows_of(raw, gas=True), SB.rows_of(raw, gas=False)):
        assert g['key'] == s['key']
        mstar = SB.UPS * 10 ** (-0.4 * (g['mv'] - SB.MV_SUN))
        g['gas_limit'] = 1.33 * 10 ** lim[g['key']] / mstar if np.isfinite(lim[g['key']]) else np.nan
        both[g['key']] = (g, s)
    return both


def block_b(paths):
    out("B  THE FAINT DWARFS THAT HOLD GAS")
    rows = {}
    for p in paths:
        t = table(p)
        out(f"  {os.path.basename(p)}: {len(t)} dwarfs with a dispersion")
        for k, v in t.items():
            rows.setdefault(k, v)
    lt = rows['leo_t']
    check('Leo T as in the earlier outputs (1.76 with gas, 5.5 stars alone)',
          abs(lt[0]['s'] - LEO_T[0]) < 0.005 and abs(lt[1]['s'] - LEO_T[1]) < 0.06, f"{lt[0]['s']:.2f}, {lt[1]['s']:.2f}")
    a, b = SAT_LINE
    hold = sorted((v for v in rows.values() if v[0]['gasfrac'] >= GAS_MIN and np.isfinite(v[0]['lo']) and np.isfinite(v[1]['lo'])),
                  key=lambda v: v[0]['mv'])
    samp = [v for v in hold if v[0]['mv'] > MV_LIM]
    out(f"  dwarfs that hold gas (1.33 M_HI at least {GAS_MIN} of the stars) with a dispersion and its error: {len(hold)}; "
        f"fainter than M_V = {MV_LIM}: {len(samp)}")
    out("  key                 M_V   gas/stars  d_MW  d_M31 |  s_all (range)        | s_stars (range)       line  1+gas | reading")
    n_eq = n_p = n_l = n_dec = n_on = 0
    for g, s in hold:
        line, pres = 10.0 ** (a + b * g['mv']), 1.0 + g['gasfrac']
        at_eq = g['lo'] <= TODAY[1] and g['hi'] >= TODAY[0]
        on_line = s['lo'] <= 2.0 * line and s['hi'] >= 0.5 * line
        dec = abs(np.log10(pres / line)) > np.log10(2.0)
        tag = ('equation and line' if at_eq and on_line else 'equation only' if at_eq else 'line only' if on_line else 'neither')
        inn = g['mv'] > MV_LIM
        if inn:
            n_eq += at_eq
            n_on += on_line
            n_dec += dec
            n_p += dec and at_eq and not on_line
            n_l += dec and on_line and not at_eq
        out(f"  {g['key']:18s} {g['mv']:6.1f}  {g['gasfrac']:6.2f}   {g['d']:5.0f}  {g['dm31']:5.0f} | {g['s']:6.2f} ({g['lo']:5.2f} to {g['hi']:5.2f}) | "
            f"{s['s']:6.2f} ({s['lo']:5.2f} to {s['hi']:5.2f}) {line:5.2f}  {pres:5.2f} | "
            f"{tag}{', DECISIVE' if dec else ''}{'' if inn else '  [brighter than the limit, not in the test]'}")
    n = len(samp)
    if n < 4 or n_dec == 0:
        v = f"UNDECIDED ({'fewer than 4 dwarfs' if n < 4 else 'no decisive dwarf'})"
    elif n_eq >= 0.75 * n and n_p > n_l:
        v = 'PRESENT BARYONS'
    elif n_eq < 0.5 * n and n_l > n_p:
        v = 'GAS-BLIND'
    else:
        v = 'UNDECIDED'
    out(f"  in the test: {n}; at the equation with gas counted: {n_eq}; decisive: {n_dec}, of which equation only {n_p}, line only {n_l}")
    out(f"  on the line with the stars alone: {n_on} of {n} (line added after the first run)")
    if samp:
        out(f"  medians in the test: s_all {np.median([g['s'] for g, s in samp]):.2f}, s_stars {np.median([s['s'] for g, s in samp]):.2f}, "
            f"line at their M_V {np.median([10.0 ** (a + b * g['mv']) for g, s in samp]):.2f}, 1 + gas/stars {np.median([1.0 + g['gasfrac'] for g, s in samp]):.2f}")
    out(f"  VERDICT B: {v}; forecasts of the note: UNDECIDED 0.70, PRESENT BARYONS 0.10, GAS-BLIND 0.20")
    out()
    out("  without a mark: gas-free dwarfs (below the gas limit) in the same range of M_V, farther than 300 kpc from both large galaxies")
    if samp:
        lo_mv, hi_mv = min(g['mv'] for g, s in samp), max(g['mv'] for g, s in samp)
        free = sorted((v for v in rows.values() if v[0]['gasfrac'] < GAS_MIN and lo_mv <= v[0]['mv'] <= hi_mv
                       and v[0]['d'] > D_ISO and v[0]['dm31'] > D_ISO and np.isfinite(v[1]['lo'])), key=lambda v: v[0]['mv'])
        for g, s in free:
            line = 10.0 ** (a + b * g['mv'])
            lim = f"; HI is an upper limit that allows gas/stars up to {g['gas_limit']:.2f} (added after the first run)" if np.isfinite(g['gas_limit']) else ''
            out(f"  {g['key']:18s} {g['mv']:6.1f}  {g['gasfrac']:6.2f}   {g['d']:5.0f}  {g['dm31']:5.0f} | s_stars {s['s']:6.2f} ({s['lo']:5.2f} to {s['hi']:5.2f}), line {line:5.2f}{lim}")
        if free:
            out(f"  {len(free)} such dwarfs, median s_stars {np.median([s['s'] for g, s in free]):.2f}; the gas-holding dwarfs of the test: "
                f"median s_stars {np.median([s['s'] for g, s in samp]):.2f}, median s_all {np.median([g['s'] for g, s in samp]):.2f}")
    out()


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    out(f"seed_gas.py, run {stamp}")
    out("the numbers of the note and the faint dwarfs that hold gas; PAPER4-SEED.md Part B Addendum 4, eighth dated note; intuition-grade")
    out()
    block_n()
    block_b(sys.argv[1:4])
    nfail = sum(not c for c in CHECKS)
    out(f"checks: {len(CHECKS) - nfail} of {len(CHECKS)} passed")
    with open(sys.argv[4], 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    return 1 if nfail else 0


if __name__ == '__main__':
    sys.exit(main())
