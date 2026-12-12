"""The expansion in the equation: PAPER4-SEED.md, Part B Addendum 4, seventh dated note (2026-12-12).

Arithmetic for the author's question "could the cause also be us not understanding
the expansion, and is something in plain sight connected to our equation?". No table
is read; every input is a constant written below. Nothing here carries a mark.

    A  the stretch at the place, H0^2 r, against a0
    B  the Hubble sphere as one system: y = pi * Omega_b(z)
    C  three properties of the expansion that the H of a0 = c H/(2 pi) could be
    D  the equation written with two horizons and with two speeds
    E  the edge of the Local Group by radial infall (rough)
    F  the luminosity at which the dwarfs begin to exceed the equation, as a speed

Usage (run from the repository root):
    py -X utf8 calcs/seed_expansion.py <output>
"""
import datetime
import importlib.util
import os
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))


def module(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


WH = module('seed_whichh')
HG = WH.HG
G, A0, MYR = HG.G, HG.A0, HG.MYR
OM, ORAD, OL = WH.OM, WH.ORAD, WH.OL

C_KMS = 299792.458
H0 = 67.4                           # km/s/Mpc, as in calcs/seed_sfh.py
H0_LADDER = 73.0                    # km/s/Mpc, the distance-ladder value (from memory; two lines use it)
OB = 0.02237 / 0.674 ** 2           # baryons today (Planck 2018 value, from memory)
A0_SI = 1.2e-10                     # m/s^2
PF_H0, PF_ERR = 65.4, 5.0           # km/s/Mpc, the anchored arm of papers/paperF_hubble_meter.md (statistical error)
ALCOCK = (0.78, 0.15, 0.33, 1.44)   # exponent of (1+z), its error and the window: arXiv:2609.38796, abstract
MPC_M, PC_M, AU_M = 3.0856776e22, 3.0856776e16, 1.495978707e11
G_SI, MSUN_KG = 6.6743e-11, 1.98841e30
# block E, rough: baryons of the Milky Way plus M31 and the outside pull on the Local Group in
# units of a0 are from memory; the observed zero-velocity radius is that of Karachentsev et al.
# 2009 (arXiv:0811.4610, abstract: 0.96 +- 0.03 Mpc; arXiv:1709.09420 has 0.91 +- 0.05)
M_LG = (1.5e11, 2.0e11, 2.5e11)
G_OUT = (0.02, 0.03)
R0_OBS = 0.96                       # Mpc
RGRID = np.logspace(0.0, 7.5, 6001)  # pc
U_END = 1.0e-3
# block F: the satellites' line and the Leo T row (Gamma_obs, s, gas/stars) as printed in data/seed_boundary.txt
SAT_LINE = (2.62, 0.231)            # log10 s = a + b M_V
LEO_T = (13.3, 1.76, 1.99)
K_B, M_P, MU, T_GAS = 1.380649e-23, 1.67262192e-27, 0.6, 1.0e4

LINES, CHECKS = [], []


def out(s=''):
    print(s)
    LINES.append(s)


def check(name, ok, detail):
    CHECKS.append(bool(ok))
    out(f"  CHECK {'pass' if ok else 'FAIL'}: {name} ({detail})")


def h_si(h0):
    return h0 * 1.0e3 / MPC_M


def a0_of(h0):
    return C_KMS * 1.0e3 * h_si(h0) / (2.0 * np.pi)


def ob_z(z):
    return OB * (1 + z) ** 3 / WH.hz(z) ** 2


def q_of(z):
    """deceleration parameter"""
    return (OM * (1 + z) ** 3 / 2.0 + ORAD * (1 + z) ** 4 - OL) / WH.hz(z) ** 2


def block_a():
    h, q0 = h_si(H0), q_of(0.0)
    out("A. THE STRETCH AT THE PLACE: H0^2 r against a0 = 1.2e-10 m/s^2")
    out(f"   (H0 = {H0}; free particles in today's flow drift apart at -q0 H0^2 r, q0 = {q0:.3f})")
    for label, r in (('wide pair, 7 kAU', 7.0e3 * AU_M), ('loose cluster, 20 pc', 20.0 * PC_M),
                     ('dwarf, 300 pc', 300.0 * PC_M), ('galaxy disk, 10 kpc', 1.0e4 * PC_M),
                     ('group, 1 Mpc', MPC_M)):
        s = h * h * r
        out(f"  {label:<22s} H0^2 r = {s:.2e} m/s^2 = {s / A0_SI:.1e} of a0;  -q0 H0^2 r = {-q0 * s:.2e}")
    out(f"  H0^2 r reaches c H0/(2 pi) = {a0_of(H0):.3e} m/s^2 only at r = c/(2 pi H0) = {C_KMS / (2.0 * np.pi * H0):.0f} Mpc")
    out()


def block_b():
    h = h_si(H0)
    c = C_KMS * 1.0e3
    rho_b = OB * 3.0 * h * h / (8.0 * np.pi * G_SI)
    g_bar = 4.0 * np.pi * G_SI / 3.0 * rho_b * c / h
    out("B. THE HUBBLE SPHERE AS ONE SYSTEM: Newtonian pull of the baryons at r = c/H, over a0 = c H/(2 pi)")
    check("y of the Hubble sphere equals pi Omega_b", abs(g_bar / a0_of(H0) / (np.pi * OB) - 1.0) < 1e-12,
          f"direct {g_bar / a0_of(H0):.6f}, pi Omega_b {np.pi * OB:.6f}")
    out("   z       Omega_b(z)   y = pi Omega_b(z)   nu(y)   y if a0 had stayed at today's c H0/(2 pi)")
    for z in (0, 1, 2, 10, 100, 1090):
        y = np.pi * ob_z(z)
        out(f"  {z:<7g} {ob_z(z):9.4f} {y:14.3f} {HG.nu(y):11.2f} {y * WH.hz(z):16.3g}")
    out(f"  the standard budget asks for matter/baryons = {OM / OB:.2f} and critical/baryons = {1.0 / OB:.1f} today")
    out("  with all the matter of the standard budget, y = pi Omega_m(z): " + ', '.join(
        f"{np.pi * OM * (1 + z) ** 3 / WH.hz(z) ** 2:.2f} (nu {HG.nu(np.pi * OM * (1 + z) ** 3 / WH.hz(z) ** 2):.2f}) at z = {z}" for z in (0, 2, 10)))
    out(f"  a sphere of radius r inside the flow has y = pi Omega_b r H/c: {np.pi * OB * 100.0 * H0 / C_KMS:.4f} at r = 100 Mpc today")
    out()


def block_c():
    k0 = (1.0 - q_of(0.0)) / 2.0
    out("C. WHICH PROPERTY OF THE EXPANSION: a0(z)/a0(0) if a0 follows the rate H, the constant part, or the")
    out("   temperature of the apparent horizon (H/2 pi)(1 - q)/2")
    z, dz = 1.0, 1e-5
    dlnh = (np.log(WH.hz(z + dz)) - np.log(WH.hz(z - dz))) / (2.0 * dz)
    check("(1 - q)/2 = 1 + Hdot/(2 H^2), by a numerical derivative of H at z = 1",
          abs((1.0 - (1 + z) * dlnh / 2.0) / ((1.0 - q_of(z)) / 2.0) - 1.0) < 1e-6,
          f"{1.0 - (1 + z) * dlnh / 2.0:.6f} against {(1.0 - q_of(z)) / 2.0:.6f}")
    out("   z        rate   constant   horizon temperature    (1 - q)/2")
    for z in (0, 0.5, 1, 1.5, 2, 2.5, 5, 10, 1090, 1e6):
        e, k = WH.hz(z), (1.0 - q_of(z)) / 2.0
        out(f"  {z:<8g} {e:6.4g} {1.0:8.2f} {e * k / k0:14.4g} {k:16.4f}")
    for h0 in (H0, H0_LADDER):
        a = a0_of(h0) / 1e-10
        out(f"  today, H0 = {h0}: rate {a:.2f}, constant part {a * np.sqrt(OL):.2f}, horizon temperature {a * k0:.2f} "
            f"(e-10 m/s^2; galaxies give 1.20 +- 0.02 +- 0.24)")
    out(f"  the program's own meter (papers/paperF_hubble_meter.md) reads H0 = {PF_H0} +- {PF_ERR} if a0 follows the rate; the same a0")
    out(f"  means H0 = {PF_H0 / np.sqrt(OL):.1f} +- {PF_ERR / np.sqrt(OL):.1f} under the constant part and "
        f"{PF_H0 / k0:.1f} +- {PF_ERR / k0:.1f} under the horizon temperature;")
    for h0 in (H0, H0_LADDER):
        out(f"  distance from H0 = {h0} in units of that error: " + ', '.join(
            f"{name} {abs(PF_H0 / k - h0) / (PF_ERR / k):.1f}" for name, k in (('rate', 1.0), ('constant part', np.sqrt(OL)), ('horizon temperature', k0))))
    g_fit, g_err, z1, z2 = ALCOCK

    def expo(f):
        return np.log(f(z2) / f(z1)) / np.log((1 + z2) / (1 + z1))
    g_rate, g_temp = expo(WH.hz), expo(lambda z: WH.hz(z) * (1.0 - q_of(z)))
    out(f"  effective exponent of (1+z) over {z1} < z < {z2}: rate {g_rate:.2f}, constant part 0.00, horizon temperature {g_temp:.2f};")
    out(f"  Alcock 2026 (arXiv:2609.38796, a re-fit of the MUSE-DARK bins) has {g_fit} +- {g_err}: distances "
        f"{abs(g_rate - g_fit) / g_err:.1f}, {g_fit / g_err:.1f} and {abs(g_temp - g_fit) / g_err:.1f} of that error")
    out("  the record (PREDICTIONS.md, P3 annotations): MUSE-DARK III reads a0(z) = 1.00 + 1.59 z (e-10) over")
    out("  0.33 < z < 1.44, that is 2.59 at z = 1; its own other fit has 1.20 in place of 1.59, that is 2.20")
    out()


def block_d():
    c, h = C_KMS * 1.0e3, h_si(H0)
    out("D. THE SAME EQUATION WITH TWO HORIZONS AND WITH TWO SPEEDS (a0 = c H0/(2 pi), H0 = 67.4)")
    for m in (1.0, 6.0e10):
        gm = G_SI * m * MSUN_KG
        r_m, r_s, r_h = np.sqrt(gm / a0_of(H0)), 2.0 * gm / c ** 2, c / h
        check(f"r_M^2 = pi r_s R_H for {m:g} Msun", abs(r_m ** 2 / (np.pi * r_s * r_h) - 1.0) < 1e-12,
              f"r_M = {r_m / AU_M:.4g} AU = {r_m / PC_M:.4g} pc, r_s = {r_s:.4g} m, R_H = {r_h / MPC_M:.0f} Mpc")
    r = 1.0e4 * PC_M
    out(f"  the Hubble speed across 10 kpc is H0 r = {H0 * 0.01:.3f} km/s; sqrt(c H0 r/(2 pi)) = {np.sqrt(a0_of(H0) * r) / 1.0e3:.0f} km/s "
        f"({np.sqrt(A0_SI * r) / 1.0e3:.0f} km/s with a0 = 1.2e-10)")
    out()


def age():
    """age of the flow, pc/(km/s)"""
    gyr = 977.8 / H0 * quad(lambda x: 1.0 / ((1.0 + x) * WH.hz(x)), 0.0, np.inf)[0]
    return gyr * 1.0e3 / MYR, gyr


def potential(gfun):
    gr = np.array([gfun(r) * r for r in RGRID])
    return np.concatenate(([0.0], np.cumsum(0.5 * (gr[1:] + gr[:-1]) * np.diff(np.log(RGRID)))))


def fall_time(rm, phi, gfun):
    """time from r = 0 to the turnaround radius rm on a radial orbit, pc/(km/s);
    r = rm (1 - u^2), and below u = U_END the integrand is its limit sqrt(2 rm/g(rm))"""
    lg = np.log(RGRID)
    pm = np.interp(np.log(rm), lg, phi)

    def f(u):
        r = max(rm * (1.0 - u * u), RGRID[0])
        return 2.0 * rm * u / np.sqrt(2.0 * (pm - np.interp(np.log(r), lg, phi)))
    return U_END * np.sqrt(2.0 * rm / gfun(rm)) + quad(f, U_END, 1.0, limit=200)[0]


def static_radius(gfun):
    """the grid radius below the first one at which the net pull is no longer inward"""
    for i, r in enumerate(RGRID):
        if gfun(r) <= 0.0:
            return RGRID[i - 1]
    return RGRID[-1]


def turnaround(gfun, t0):
    phi = potential(gfun)
    return brentq(lambda rm: fall_time(rm, phi, gfun) - t0, 1.0e4, min(2.0e7, 0.999 * static_radius(gfun)), rtol=1e-8)


def pulls(m, lam):
    """the pull on a shell around m Msun: Newton, the equation alone, the equation with an outside pull"""
    out_term = OL * (H0 * 1.0e-6) ** 2 if lam else 0.0      # (km/s)^2/pc^2

    def newton(r):
        return G * m / r ** 2 - out_term * r

    def alone(r):
        return G * m / r ** 2 * HG.nu(G * m / r ** 2 / A0) - out_term * r

    def pulled(ge):
        ye = HG.y_ext(ge)
        return lambda r: G * m / r ** 2 * HG.gam_avg(G * m / r ** 2 / A0, ye) - out_term * r
    return newton, alone, pulled


def newton_mass(r, t0, lam):
    """the Newtonian mass whose shell turns around at r today"""
    if not lam:
        return np.pi ** 2 * r ** 3 / (8.0 * G * t0 ** 2)
    return 10.0 ** brentq(lambda lm: turnaround(pulls(10.0 ** lm, True)[0], t0) - r, 10.0, 14.5, xtol=1e-5)


def block_e():
    t0, gyr = age()
    out("E. THE EDGE OF THE LOCAL GROUP (rough, no mark): a shell that left r = 0 at the start and turns around today")
    out(f"   (age {gyr:.2f} Gyr; a0 held at 1.2e-10; baryon masses and the outside pull are from memory; observed radius")
    out(f"   {R0_OBS} Mpc, arXiv:0811.4610; share f = (observed/baryons - 1)/(equation/baryons - 1), each side as the")
    out("   Newtonian mass that turns around at that radius; shares in the order alone, 0.02 a0, 0.03 a0)")
    for lam in (False, True):
        m_obs = newton_mass(R0_OBS * 1.0e6, t0, lam)
        out(f"  {'with the outward term Omega_Lambda H0^2 r' if lam else 'without a cosmological constant'}: "
            f"the observed radius is a Newtonian mass of {m_obs:.2e} Msun")
        out("   baryons    Newton   equation alone   outside pull 0.02 a0   0.03 a0   (Mpc)   observed over baryons   share f")
        for m in M_LG:
            newton, alone, pulled = pulls(m, lam)
            r_n, r_a = turnaround(newton, t0), turnaround(alone, t0)
            r_e = [turnaround(pulled(ge), t0) for ge in G_OUT]
            shares = ', '.join(f"{(m_obs / m - 1.0) / (newton_mass(x, t0, lam) / m - 1.0):.2f}" for x in [r_a] + r_e)
            out(f"  {m:8.1e} {r_n / 1e6:8.2f} {r_a / 1e6:12.2f} {r_e[0] / 1e6:18.2f} {r_e[1] / 1e6:12.2f} {m_obs / m:22.1f}           {shares}")
            if m == M_LG[1] and not lam:
                r_cf = (8.0 * G * m * t0 ** 2 / np.pi ** 2) ** (1.0 / 3.0)
                r_deep = (G * m * A0) ** 0.25 * t0 / np.sqrt(np.pi / 2.0)
                check("Newtonian turnaround against (8 G M t^2/pi^2)^(1/3)", abs(r_n / r_cf - 1.0) < 5e-3,
                      f"{r_n / 1e6:.4f} against {r_cf / 1e6:.4f} Mpc")
                check("equation alone against the deep-limit closed form V_f t/sqrt(pi/2)", 0.0 < r_a / r_deep - 1.0 < 0.05,
                      f"{r_a / 1e6:.4f} against {r_deep / 1e6:.4f} Mpc")
        m = M_LG[1]
        need = brentq(lambda ge: turnaround(pulls(m, lam)[2](ge), t0) - R0_OBS * 1.0e6, 0.03, 1.0, xtol=1e-4)
        out(f"  for {m:.1e} Msun the equation meets the observed radius at an outside pull of {need:.2f} a0")
    out("  (arXiv:0811.4610 reads its radius as (1.9 +- 0.2)e12 Msun, with Omega_m = 0.24)")
    out()


def block_f():
    a, b = SAT_LINE
    mv = -a / b
    out("F. WHERE THE DWARFS BEGIN TO EXCEED THE EQUATION, AS A SPEED (a reading by an outside reader, after the fact, no mark)")
    out(f"  the satellites' line of data/seed_boundary.txt, log10 s = {a} + {b} M_V, crosses s = 1 at M_V = {mv:.2f}")
    for ups in (1.0, 2.0, 3.0):
        m = ups * 10 ** (-0.4 * (mv - HG.MV_SUN))
        out(f"  stars at {ups} Msun/Lsun: {m:.2e} Msun; the equation's flat speed (G M a0)^(1/4) = {(G * m * A0) ** 0.25:.1f} km/s")
    v2 = K_B * T_GAS / (MU * M_P)
    out(f"  gas at {T_GAS:.0e} K with mean particle mass {MU} m_p: sound speed sqrt(k T/(mu m_p)) = {np.sqrt(v2) / 1e3:.1f} km/s; "
        f"circular speed of a well of that virial temperature, sqrt(2 k T/(mu m_p)) = {np.sqrt(2.0 * v2) / 1e3:.1f} km/s")
    gam, s_gas, ratio = LEO_T
    y = s_gas * np.log1p(-1.0 / gam) ** 2
    out(f"  Leo T (data/seed_boundary.txt: gas/stars {ratio}, Gamma_obs {gam}): s = {s_gas} with its gas counted, "
        f"{WH.s_iso(gam * (1.0 + ratio), y / (1.0 + ratio)):.1f} with the stars alone (from the printed values); "
        f"the line at its M_V = -8.0 gives {10 ** (a + b * -8.0):.1f}")
    out()


def main():
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
    out(f"seed_expansion.py, run {stamp}")
    out("the expansion in the equation; PAPER4-SEED.md Part B Addendum 4, seventh dated note; arithmetic, no mark")
    out()
    block_a()
    block_b()
    block_c()
    block_d()
    block_e()
    block_f()
    nfail = CHECKS.count(False)
    out(f"checks: {len(CHECKS) - nfail} of {len(CHECKS)} passed")
    with open(sys.argv[1], 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    sys.exit(0 if nfail == 0 else 1)


if __name__ == '__main__':
    main()
