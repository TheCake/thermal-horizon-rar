"""corr29_light.py: how strongly does the metric printed in Cadoni and Tuveri (2019) bend light? (correction 29)

The paper (Phys. Rev. D 100, 024029, arXiv 1904.11835), in its section "General relativity uplifting and
effective fluid description", prints the metric of a point mass m_B:

    ds^2 = -f e^Gamma dt^2 + dr^2 / f + r^2 dOmega^2,
    f = 1 - 2 G m_B / (c^2 r),   Gamma' = f^-1 (2 G m_B / (c^2 r^2)) n(r_M / r),
    n(x) = 1 / (e^x - 1),   r_M = sqrt(G m_B / a0).

The extra pull, G m_B n / r^2, stands in the time part only; the space part is that of the baryons alone.
The authors do not treat lensing ("We have not addressed this important point in this paper"). This program
does, for the metric as printed. It says nothing about other relativistic completions of the same law.

Exact bending angle of a null geodesic in ds^2 = -A dt^2 + B dr^2 + r^2 dOmega^2 with closest approach r0:

    alpha = 2 * int_{r0}^{inf} sqrt(B) dr / ( r sqrt( (r/r0)^2 A(r0)/A(r) - 1 ) ) - pi,

and with r0 / r = sin(th):  alpha = 2 * int_0^{pi/2} sqrt(B) cos(th) dth / sqrt( A(r0)/A - sin^2(th) ) - pi.

Three metrics are integrated with the same code (mpmath, 30 digits):
  N  baryons only (Schwarzschild):              A = f,           B = 1 / f
  P  the printed metric:                        A = f e^Gamma,   B = 1 / f
  H  the same pull made by mass (a halo):       (ln A)' = 2 G m_tot / (c^2 r^2 f_tot), B = 1 / f_tot,
                                                m_tot = m_B (1 + n), f_tot = 1 - 2 G m_tot / (c^2 r)
The quantity asked for is  (alpha_P - alpha_N) / (alpha_H - alpha_N): the extra deflection of the printed
metric over the extra deflection that the same extra acceleration would give if it were due to mass.

Checks, with their pass lines fixed here before the run:
  C1  Schwarzschild: exact angle over the first-order 4 G m_B / (c^2 r0), within 1e-5 of 1 in every row;
  C2  halo: exact extra angle over the first-order line-of-sight integral of the extra pull, within 1e-5 of 1;
  C3  a flat rotation curve v in closed form: time part only (A = r^(2 v^2/c^2), B = 1) gives pi v^2 / c^2,
      and the isothermal sphere 2 pi v^2 / c^2, each within 1e-4, at v = 200 and 1000 km/s;
  C4  the result does not depend on the scale a0: the rows at the de Sitter scale give the same ratio as
      the rows at the registered scale, within 1e-6.
The result itself (the ratio in every row) is printed, with its largest departure from 1/2.

    py -X utf8 calcs/corr29_light.py > data/corr29_light.txt        (about five minutes)

Exit code 1 if a check fails.
"""
import io
import math
import sys

from mpmath import mp, mpf, quad, expm1, log, sqrt, sin, cos, pi, linspace

mp.dps = 30

C_LIGHT = mpf('299792458')
MPC = mpf('3.0856775814913673e22')
KPC = MPC / 1000
GMSUN = mpf('1.32712440018e20')              # m3/s2
A0_REG = C_LIGHT * mpf('67.4') * 1000 / MPC / (2 * pi)          # c H0 / 2 pi at H0 = 67.4 km/s/Mpc
A0_DS = A0_REG * sqrt(mpf('0.685'))                             # the de Sitter scale, Omega_Lambda = 0.685


def n_occ(x):
    return 1 / expm1(x)


def run(mB_msun, r0_over_rM, a0):
    GM = GMSUN * mB_msun
    rM = sqrt(GM / a0)
    eps = 2 * GM / (C_LIGHT * C_LIGHT * rM)        # = 2 v_flat^2 / c^2
    r0 = r0_over_rM * rM
    s0 = rM / r0                                   # s = rM / r ; r0 / r = s / s0

    def dGam_P(s):                                 # Gamma(r0) - Gamma(r)
        return eps * quad(lambda t: n_occ(t) / (1 - eps * t), [s0, s])

    def dlnA_H(s):                                 # ln A(r0) - ln A(r) for the mass halo
        return eps * quad(lambda t: (1 + n_occ(t)) / (1 - eps * t * (1 + n_occ(t))), [s0, s])

    def alpha(kind):
        def integrand(th):
            u = sin(th)
            s = s0 * u
            if kind == 'N':
                f0 = 1 - eps * s0
                f = 1 - eps * s
                d = log(f0) - log(f)
                B = 1 / f
            elif kind == 'P':
                f0 = 1 - eps * s0
                f = 1 - eps * s
                d = log(f0) - log(f) + dGam_P(s)
                B = 1 / f
            else:
                d = dlnA_H(s)
                B = 1 / (1 - eps * s * (1 + n_occ(s)))
            den = expm1(d) + cos(th) ** 2          # A(r0)/A - sin^2 = (A(r0)/A - 1) + cos^2
            return sqrt(B) * cos(th) / sqrt(den)
        return 2 * quad(integrand, linspace(0, pi / 2, 9)) - pi

    aN, aP, aH = alpha('N'), alpha('P'), alpha('H')
    b = r0

    def g_extra_perp(z):                           # first order, straight line at impact parameter b
        r = sqrt(b * b + z * z)
        return GM / r ** 2 * n_occ(rM / r) * b / r

    extraH1 = 2 / (C_LIGHT * C_LIGHT) * 2 * quad(g_extra_perp, [0, b, 10 * b, 1000 * b, mp.inf])
    aN1 = 4 * GM / (C_LIGHT * C_LIGHT * b)
    v2 = sqrt(GM * a0)
    return dict(rM_kpc=rM / KPC, vflat=sqrt(v2) / 1000, aN=aN, aP=aP, aH=aH, ratio=(aP - aN) / (aH - aN),
                c1=aN / aN1, c2=(aH - aN) / extraH1, far=(aP - aN) / (pi * v2 / (C_LIGHT * C_LIGHT)))


def main():
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', newline='\n')
    P = print
    fails = []

    def chk(name, ok, detail):
        P('  %s  %s: %s' % ('PASS' if ok else 'FAIL', name, detail))
        if not ok:
            fails.append(name)

    P('Bending of light in the metric printed in arXiv 1904.11835 (point mass; exact geodesic integral, 30 digits)')
    P('registered scale a0 = %.4e m/s2 (c H0 / 2 pi, H0 = 67.4); de Sitter scale a0 = %.4e m/s2 (Omega_Lambda = 0.685)'
      % (float(A0_REG), float(A0_DS)))
    P()
    head = ('%10s%8s%9s%8s%12s%12s%12s%13s%14s%16s%20s' % (
        'm_B Msun', 'r0/r_M', 'r_M kpc', 'v_flat', 'alpha_N', 'alpha_P', 'alpha_H', '(P-N)/(H-N)', 'N: exact/1st',
        'H-N: exact/1st', '(P-N)/(pi v^2/c^2)'))
    res = {}
    for label, a0 in (('registered scale', A0_REG), ('de Sitter scale', A0_DS)):
        P('Rows at the %s' % label)
        P(head)
        masses = (mpf('1e11'), mpf('1e9')) if a0 is A0_REG else (mpf('1e11'),)
        xs = (mpf('0.3'), mpf(1), mpf(3), mpf(10), mpf(30)) if a0 is A0_REG else (mpf('0.3'), mpf(3), mpf(30))
        for mB in masses:
            for x in xs:
                r = run(mB, x, a0)
                res[(label, float(mB), float(x))] = r
                P('%10.1e%8.1f%9.2f%8.1f%12.4e%12.4e%12.4e%13.6f%14.6f%16.6f%20.4f' % (
                    float(mB), float(x), float(r['rM_kpc']), float(r['vflat']), float(r['aN']), float(r['aP']),
                    float(r['aH']), float(r['ratio']), float(r['c1']), float(r['c2']), float(r['far'])))
        P()
    P('Columns: alpha in radians, r0 the closest approach, r_M the radius where the Newtonian pull equals a0, v_flat in')
    P('km/s. (P-N)/(H-N): extra deflection of the printed metric over that of a mass giving the same extra pull.')
    P('Last column: the printed metric\'s extra deflection over pi v_flat^2/c^2; a mass halo with a flat curve gives')
    P('2 pi v_flat^2/c^2, so the column tends to 1 far out if the factor is one half.')
    P()

    P('The same for a flat rotation curve v, in closed form')
    P('  time part only: A = r^(2 v^2/c^2), B = 1; mass (isothermal sphere): A = r^(2 w/(1 - 2 w)), B = 1/(1 - 2 w), w = v^2/c^2')
    toy = []
    for v_kms in (200, 1000):
        w = (mpf(v_kms) * 1000 / C_LIGHT) ** 2

        def alpha_toy(pw, B):
            def integrand(th):
                u = sin(th)
                den = expm1(2 * pw * log(u)) + cos(th) ** 2
                return sqrt(B) * cos(th) / sqrt(den)
            return 2 * quad(integrand, linspace(0, pi / 2, 9)) - pi
        aT = alpha_toy(w, mpf(1))
        aS = alpha_toy(w / (1 - 2 * w), 1 / (1 - 2 * w))
        toy.append((aT / (pi * w), aS / (2 * pi * w)))
        P('  v = %4d km/s: time part only %.6e = %.6f pi v^2/c^2; mass %.6e = %.6f * 2 pi v^2/c^2; quotient %.6f' % (
            v_kms, float(aT), float(aT / (pi * w)), float(aS), float(aS / (2 * pi * w)), float(aT / aS)))
    P()

    P('Checks (pass lines fixed in the head of the program)')
    c1 = max(abs(r['c1'] - 1) for r in res.values())
    c2 = max(abs(r['c2'] - 1) for r in res.values())
    c3 = max(max(abs(a - 1), abs(b - 1)) for a, b in toy)
    chk('C1', c1 < mpf('1e-5'), 'Schwarzschild exact over first order, largest departure from 1: %.1e (line 1e-5)' % float(c1))
    chk('C2', c2 < mpf('1e-5'), 'halo extra angle exact over first order, largest departure from 1: %.1e (line 1e-5)' % float(c2))
    chk('C3', c3 < mpf('1e-4'), 'flat curve in closed form, largest departure from pi v^2/c^2 and 2 pi v^2/c^2: %.1e (line 1e-4)' % float(c3))
    c4 = max(abs(res[('de Sitter scale', 1e11, x)]['ratio'] - res[('registered scale', 1e11, x)]['ratio']) for x in (0.3, 3.0, 30.0))
    chk('C4', c4 < mpf('1e-6'), 'ratio at the de Sitter scale minus ratio at the registered scale, largest: %.1e (line 1e-6)' % float(c4))
    P()
    dev = max(abs(r['ratio'] - mpf('0.5')) for r in res.values())
    P('RESULT: in all %d rows the printed metric gives %.6f to %.6f of the extra deflection that the same extra' % (
        len(res), float(min(r['ratio'] for r in res.values())), float(max(r['ratio'] for r in res.values()))))
    P('acceleration would give if it were due to mass; largest departure from 1/2: %.1e.' % float(dev))
    P()

    P('What an analysis of lensing that takes the bending to come from mass would then read (first order):')
    P('light answers g_N (1 + n/2) where orbits answer g_N (1 + n), n = 1/(exp(sqrt(g_N/a0)) - 1).')
    P('  %10s %14s %14s %18s %16s' % ('g_N / a0', 'orbits, g/g_N', 'light, g/g_N', 'pull, light/orbits', 'speed, the same'))
    for y in (10.0, 1.0, 0.1, 0.01, 0.001, 1e-5):
        nn = 1.0 / math.expm1(math.sqrt(y))
        kin = 1.0 + nn
        lens = 1.0 + nn / 2.0
        P('  %10g %14.3f %14.3f %18.3f %16.3f' % (y, kin, lens, lens / kin, math.sqrt(lens / kin)))
    P('  limit where the extra pull dominates: pull 1/2, speed sqrt(1/2) = %.4f of the speed that orbits give.' % math.sqrt(0.5))
    P()
    P('CHECKS: %s' % ('PASS' if not fails else 'FAIL %s' % fails))
    sys.exit(0 if not fails else 1)


if __name__ == '__main__':
    main()
