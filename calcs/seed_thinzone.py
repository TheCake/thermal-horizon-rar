"""Thinness door of PAPER4-SEED.md, Part B Addendum 4, third dated note (2026-12-11).

One question to the SPARC rotation curves: does a switch on mean density (the
line near 0.04 Msun/pc3 where loose clusters and dwarfs meet in
data/seed_hostgate.txt) hold in galaxy disks?

    f = (Gamma_obs - 1)/(nu(y) - 1),   y = g_bar/a0,   rho_enc = 3 g_bar/(4 pi G R)

Version A (the place): points with y <= 0.5 and rho_enc >= rho_c.
Version B (the object): points with y <= 0.5 beyond R_half in galaxies whose
mean density inside R_half is >= rho_c.
Quantities, zones, pass marks and forecasts are those of the note and were
public before this script was written. Selection and the baryonic velocity are
copied from calcs/sparc_rar_fit.py. Intuition-grade: moves no credence.

Usage:
    py -X utf8 calcs/seed_thinzone.py <output>
"""
import datetime
import glob
import os
import sys

import numpy as np

G = 4.300917e-3                  # pc (km/s)^2 / Msun
A0 = 1.2e-10 / 3.240779e-11      # (km/s)^2 / pc
RHO_C = (0.04, 0.02, 0.08)       # Msun/pc3: verdict value, then the two printed beside it
UPS = ((0.5, 0.7), (0.35, 0.49), (0.7, 0.98))   # disk, bulge
YCAP = (0.5, 0.3, 1.0)
MARK = 0.4
NBOOT, SEED = 2000, 20261211
REF_GAL, REF_PTS = 153, 2700     # printed by calcs/sparc_rar_fit.py on the same files

LINES, CHECKS = [], []


def out(s=''):
    print(s)
    LINES.append(s)


def check(name, ok, detail):
    CHECKS.append(bool(ok))
    out(f"  CHECK {'pass' if ok else 'FAIL'}: {name} ({detail})")


def nu(y):
    return -1.0 / np.expm1(-np.sqrt(y))


def load(ud, ub):
    """per galaxy: the points that pass the cuts, and the whole baryonic profile"""
    meta = {}
    with open('data/sparc/SPARC_Lelli2016c.mrt') as f:
        lines = f.readlines()
    start = max(i for i, l in enumerate(lines) if set(l.strip()) <= set('- ')) + 1
    for l in lines[start:]:
        t = l.split()
        if len(t) < 18:
            continue
        try:
            meta[t[0]] = (float(t[5]), int(t[17]))
        except ValueError:
            continue
    gals = []
    for path in sorted(glob.glob('data/sparc/rotmod/**/*_rotmod.dat', recursive=True)):
        name = os.path.basename(path).replace('_rotmod.dat', '')
        inc, q = meta.get(name, (0, 3))
        if inc < 30 or q > 2:
            continue
        pts, prof = [], []
        for l in open(path):
            if l.startswith('#'):
                continue
            t = l.split()
            if len(t) < 6:
                continue
            R, Vo, eV, Vg, Vd, Vb = map(float, t[:6])
            vb2 = Vg*abs(Vg) + ud*Vd*abs(Vd) + ub*Vb*Vb
            if R > 0 and vb2 > 0:
                prof.append((R, vb2))
            if R <= 0 or Vo <= 0 or eV/Vo > 0.10:
                continue
            if vb2 <= 0:
                continue
            pts.append((R, Vo, vb2))
        g = {'name': name, 'n': len(pts)}
        if pts:
            R, Vo, vb2 = np.array(pts).T
            Rpc = R * 1000.0
            gbar = vb2 / Rpc
            g['R'], g['y'] = R, gbar / A0
            g['gam'] = Vo * Vo / vb2
            g['f'] = (g['gam'] - 1.0) / (nu(g['y']) - 1.0)
            g['rho'] = 3.0 * gbar / (4.0 * np.pi * G * Rpc)
        g['rho_obj'], g['rhalf'] = np.nan, np.nan
        if len(prof) >= 5:
            Rp, v2 = np.array(prof).T
            m = v2 * Rp * 1000.0 / G
            half = 0.5 * m[-1]
            i = int(np.argmax(m >= half))
            r0, m0 = (0.0, 0.0) if i == 0 else (Rp[i - 1], m[i - 1])
            rh = r0 + (half - m0) / (m[i] - m0) * (Rp[i] - r0)
            g['rhalf'] = rh
            g['rho_obj'] = 3.0 * half / (4.0 * np.pi * (rh * 1000.0) ** 3)
        gals.append(g)
    return gals


def zone(gals, pick):
    """list of (name, f array) for the galaxies with points picked"""
    z = []
    for g in gals:
        if g['n'] == 0:
            continue
        m = pick(g)
        if m.any():
            z.append((g['name'], g['f'][m], g['y'][m], g['R'][m], g['rho'][m], g['gam'][m]))
    return z


def stat(z):
    if not z:
        return dict(ng=0, npt=0, med=np.nan, lo=np.nan, hi=np.nan, verdict='UNDECIDED (empty zone)')
    fs = [a[1] for a in z]
    med = float(np.median(np.concatenate(fs)))
    rng = np.random.default_rng(SEED)
    ng = len(fs)
    bs = [np.median(np.concatenate([fs[j] for j in rng.integers(0, ng, ng)])) for _ in range(NBOOT)]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    npt = sum(len(a) for a in fs)
    if hi < MARK:
        v = 'HOLDS'
    elif lo > MARK and ng >= 5 and npt >= 15:
        v = 'FAILS'
    else:
        v = 'UNDECIDED'
    return dict(ng=ng, npt=npt, med=med, lo=float(lo), hi=float(hi), verdict=v)


def pick_a(rc, yc, dense=True):
    return lambda g: (g['y'] <= yc) & ((g['rho'] >= rc) if dense else (g['rho'] < rc))


def pick_b(rc, yc, dense=True):
    def p(g):
        if not np.isfinite(g['rho_obj']) or (g['rho_obj'] >= rc) != dense:
            return np.zeros(g['n'], bool)
        return (g['y'] <= yc) & (g['R'] > g['rhalf'])
    return p


def line(tag, s, mark=True):
    out(f"  {tag:<44s} {s['ng']:3d} galaxies {s['npt']:4d} points   median f {s['med']:6.3f}"
        f"   95% [{s['lo']:6.3f}, {s['hi']:6.3f}]   {s['verdict'] if mark else '(comparison, no mark)'}")


def describe(z, extra=None):
    cat = [np.concatenate([a[k] for a in z]) for k in (2, 3, 4, 5)]
    out(f"    medians in the zone: y {np.median(cat[0]):.3f}, R {np.median(cat[1]):.2f} kpc, "
        f"rho_enc {np.median(cat[2]):.3f} Msun/pc3, Gamma_obs {np.median(cat[3]):.2f}, "
        f"nu(y) {np.median(nu(cat[0])):.2f}")
    out(f"    ranges: R {cat[1].min():.2f} to {cat[1].max():.2f} kpc, rho_enc {cat[2].min():.4f} to "
        f"{cat[2].max():.4f}, y {cat[0].min():.3f} to {cat[0].max():.3f}")
    # added after the first run, descriptive: the zone galaxy by galaxy
    gm = np.array([np.median(a[1]) for a in z])
    out(f"    per galaxy (added after the first run): median of the galaxies' medians {np.median(gm):.2f}; "
        f"{int((gm < MARK).sum())} of {len(gm)} galaxies below {MARK}")
    for a in sorted(z, key=lambda a: -len(a[1]))[:12]:
        e = '' if extra is None else f", rho_obj {extra[a[0]][0]:.3f}, R_half {extra[a[0]][1]:.2f} kpc"
        out(f"      {a[0]:<12s} {len(a[1]):3d} points, median f {np.median(a[1]):6.2f}{e}")


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    out(f"seed_thinzone.py, run {stamp}")
    out("thinness door of PAPER4-SEED.md Part B Addendum 4, third dated note; intuition-grade")
    out()
    base = load(*UPS[0])
    npts = sum(g['n'] for g in base)
    out(f"galaxies kept {len(base)}, points {npts}")
    check('loader matches calcs/sparc_rar_fit.py', len(base) == REF_GAL and npts == REF_PTS,
          f"{len(base)} and {npts} against {REF_GAL} and {REF_PTS}")
    check('nu at small y is 1/sqrt(y) + 1/2', abs(nu(1e-8) - (1e4 + 0.5)) < 1e-3, f"{nu(1e-8):.4f}")
    mtest, rtest = 2.39e4, 20.0
    rho_pt = 3.0 * (G * mtest / rtest**2) / (4.0 * np.pi * G * rtest)
    check('rho_enc of a point mass is its mass over the sphere',
          abs(rho_pt / (mtest / (4.0 / 3.0 * np.pi * rtest**3)) - 1.0) < 1e-12, f"{rho_pt:.4f} Msun/pc3")
    allf = np.concatenate([g['f'][g['y'] <= 0.5] for g in base if g['n']])
    check('galaxy relation holds for the bulk at y <= 0.5 (median f in 0.7 to 1.3)',
          0.7 <= np.median(allf) <= 1.3, f"median f {np.median(allf):.3f} over {len(allf)} points")
    za = zone(base, pick_a(RHO_C[0], YCAP[0]))
    zt = zone(base, pick_a(RHO_C[0], YCAP[0], dense=False))
    check('dense and thin points make up the y <= 0.5 set',
          sum(len(a[1]) for a in za) + sum(len(a[1]) for a in zt) == len(allf),
          f"{sum(len(a[1]) for a in za)} + {sum(len(a[1]) for a in zt)} = {len(allf)}")
    bound = 3.0 * A0 / (4.0 * np.pi * G * RHO_C[0]) / 1000.0
    if za:
        rmax = max(float((a[3] / a[2]).max()) for a in za)
        check('zone A lies inside R <= y times the bound', rmax <= bound * (1 + 1e-12),
              f"max R/y {rmax:.3f} kpc, bound {bound:.3f} kpc")
    out()
    out(f"VERSION A, the place (verdict line: rho_c {RHO_C[0]}, disk {UPS[0][0]}, bulge {UPS[0][1]}, y <= {YCAP[0]})")
    sa = stat(za)
    line('zone A, dense points', sa)
    if za:
        describe(za)
        # added after the first run, descriptive: where a sphere of cluster size and the zone's density sits in y
        rmed = float(np.median(np.concatenate([a[4] for a in za])))
        ysph = [4.0 * np.pi * G * rmed * r / (3.0 * A0) for r in (11.0, 39.0)]
        out(f"    a sphere of 11 to 39 pc at the zone's median density sits at y {ysph[0]:.4f} to {ysph[1]:.4f} "
            f"(added after the first run)")
    line('thin points at the same y cap', stat(zt), mark=False)
    out()
    out("VERSION B, the object (same verdict settings)")
    extra = {g['name']: (g['rho_obj'], g['rhalf']) for g in base}
    nd = sum(1 for g in base if np.isfinite(g['rho_obj']) and g['rho_obj'] >= RHO_C[0])
    nprof = sum(1 for g in base if np.isfinite(g['rho_obj']))
    out(f"  galaxies with a profile of at least 5 points: {nprof}; of these dense as objects: {nd}")
    zb = zone(base, pick_b(RHO_C[0], YCAP[0]))
    sb = stat(zb)
    line('zone B, outer points of dense objects', sb)
    if zb:
        describe(zb, extra)
        nthin = int(sum((a[4] < RHO_C[0]).sum() for a in zb))
        out(f"    of these points, thin as places: {nthin} of {sb['npt']} (added after the first run)")
    line('outer points of thin objects', stat(zone(base, pick_b(RHO_C[0], YCAP[0], dense=False))), mark=False)
    out()
    out("PRINTED BESIDE THE VERDICT (the note gives these no mark; the label shows what the marks would say)")
    for rc in RHO_C[1:]:
        line(f"A, rho_c {rc}", stat(zone(base, pick_a(rc, YCAP[0]))))
        line(f"B, rho_c {rc}", stat(zone(base, pick_b(rc, YCAP[0]))))
    for yc in YCAP[1:]:
        line(f"A, y <= {yc}", stat(zone(base, pick_a(RHO_C[0], yc))))
        line(f"B, y <= {yc}", stat(zone(base, pick_b(RHO_C[0], yc))))
    for ud, ub in UPS[1:]:
        alt = load(ud, ub)
        line(f"A, disk {ud}, bulge {ub}", stat(zone(alt, pick_a(RHO_C[0], YCAP[0]))))
        line(f"B, disk {ud}, bulge {ub}", stat(zone(alt, pick_b(RHO_C[0], YCAP[0]))))
    out()
    out(f"VERDICT, version A (the place): the density switch {sa['verdict']} in galaxy disks")
    out(f"VERDICT, version B (the object): the density switch {sb['verdict']} in galaxy disks")
    out("forecasts of the note: A FAILS 0.75 (UNDECIDED 0.2); B FAILS 0.85")
    nfail = CHECKS.count(False)
    out(f"checks: {len(CHECKS) - nfail} of {len(CHECKS)} passed")
    with open(sys.argv[1], 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    sys.exit(0 if nfail == 0 else 1)


if __name__ == '__main__':
    main()
