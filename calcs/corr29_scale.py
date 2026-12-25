"""corr29_scale.py: the scale at today's expansion rate and the de Sitter scale, side by side (correction 29).

The registered tests of wide pairs compared Newton with the law

    g = nu(y) g_N,   y = g_N / a0,   nu(y) = 1 / (1 - exp(-sqrt(y))),   a0 = c H0 / (2 pi),

for H0 = 67.4 and 73.0 km/s/Mpc. The function is the fitting function of McGaugh, Lelli and Schombert
(2016). Cadoni and Tuveri (2019, Phys. Rev. D 100, 024029, arXiv 1904.11835) recover it with a0 = H / (2 pi),
and their derivation defines the rate by "L = sqrt(3 / Lambda)" and "H = 1 / L" (units with c = 1): the
constant de Sitter rate, H_dS = c sqrt(Lambda / 3) = H0 sqrt(Omega_Lambda). The paper prints no value of
H / (2 pi), and its introduction uses the same letter for the current value of the Hubble constant. The
numbers below are this program's evaluation, not numbers of that paper:

    de Sitter scale   a0 = c H0 sqrt(Omega_Lambda) / (2 pi).

For the registered scales and for the de Sitter scale this program prints
  - a0;
  - the boost of the Galaxy's field at the Sun, nu_e = total field / Newtonian part, with the observed
    field V^2 / R (V = 233 km/s, R = 8.2 kpc) read as the TOTAL field, as in the registered tests;
  - the extra pull at the Sun, total minus Newtonian;
  - the direction-averaged factor on the circular speed of a wide pair far out, sqrt(nu_e (1 + K_e / 3)),
    in the quasi-linear formulation (the "analytic plateau" of data/dr4_boost_tables.txt);
  - the fitted scales printed in Table 3 of papers/paper2_rar_coefficients.md against both scales;
  - the first expression of the 2019 paper beside the law, as functions.

It first checks itself against numbers printed in data/dr4_boost_tables.txt. No data are read and nothing
is fitted. No test was made at the de Sitter scale: these are properties of the formula.

    py -X utf8 calcs/corr29_scale.py > data/corr29_scale.txt

Exit code 1 if a check fails.
"""
import io
import math
import sys

OMEGA_L = 0.685          # dark-energy share at H0 = 67.4 (flat, matter 0.315)
OMEGA_M_674 = 0.315

# Fitted scales as printed in Table 3 of papers/paper2_rar_coefficients.md (1e-10 m/s2). Typed from that table.
P2_TABLE3 = [
    ('row 1, SPARC screening fit (flat M/L)', 1.05, '+- 0.10'),
    ('row 2, joint SPARC + lensing', 1.00, '+- 0.09'),
    ('row 3, hierarchical fit, occupation function', 1.054, 'profile error 0.008 to 0.010 dex'),
    ('row 3, hierarchical fit, geometric-mean variant', 1.059, 'profile error 0.008 to 0.010 dex'),
    ('row 3, hierarchical fit, quarter-coefficient function', 1.081, 'profile error 0.008 to 0.010 dex'),
    ('row 3, hierarchical fit, p = 0.65 tail variant', 1.134, 'profile error 0.008 to 0.010 dex'),
]
P2_SPREAD_DEX = 0.03     # "the spread across functions, 0.03 dex" (same table, row 3)


class Law:
    """The law, written out here."""
    C = 299792458.0                  # m/s
    MPC = 3.0856775814913673e22      # m
    KPC = MPC / 1.0e3                # m

    @staticmethod
    def a0_of_H(H_kms_mpc):
        return Law.C * H_kms_mpc * 1.0e3 / Law.MPC / (2.0 * math.pi)

    @staticmethod
    def nu(y):
        return 1.0 / (-math.expm1(-math.sqrt(y)))

    @staticmethod
    def dlnnu_dlny(y):
        s = math.sqrt(y)
        return -(s / 2.0) / math.expm1(s)

    @staticmethod
    def y_newton_from_total(y_total):
        lo, hi = 1.0e-12, 1.0e12
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if Law.nu(mid) * mid < y_total:
                lo = mid
            else:
                hi = mid
        return math.sqrt(lo * hi)

    @staticmethod
    def pair_speed_factor_far(g_total_ext, a0):
        ye = Law.y_newton_from_total(g_total_ext / a0)
        return math.sqrt(Law.nu(ye) * (1.0 + Law.dlnnu_dlny(ye) / 3.0))


def row(law, g_sun, a0):
    y_tot = g_sun / a0
    y_n = law.y_newton_from_total(y_tot)
    return dict(a0=a0, y_tot=y_tot, y_n=y_n, nu_e=law.nu(y_n), k_e=law.dlnnu_dlny(y_n),
                fac=law.pair_speed_factor_far(g_sun, a0), extra=y_tot - y_n)


def report(law, law_label):
    """Print everything with the functions of `law`; return True if every check passes."""
    print('The scale at today\'s expansion rate and the de Sitter scale (no data read, nothing fitted)')
    print('law: %s' % law_label)
    print()

    g_sun = (233.0e3) ** 2 / (8.2 * law.KPC)
    a674 = law.a0_of_H(67.4)
    a730 = law.a0_of_H(73.0)
    r674 = row(law, g_sun, a674)
    r730 = row(law, g_sun, a730)
    ok = []

    def chk(name, got, want, tol):
        good = abs(got - want) <= tol
        ok.append(good)
        print('  %-72s got %-10.6g want %-9.6g tol %-6.1g %s' % (name, got, want, tol, 'PASS' if good else 'FAIL'))

    print('Checks against numbers printed in data/dr4_boost_tables.txt (its sections 2 and 3)')
    chk('Sun field V^2/R, 1e-10 m/s2 (printed there: 2.145593)', g_sun * 1e10, 2.145593, 5e-6)
    chk('a0 at H0 = 67.4, 1e-10 m/s2 (printed there: 1.042198)', a674 * 1e10, 1.042198, 5e-6)
    chk('a0 at H0 = 73.0, 1e-10 m/s2 (printed there: 1.128790)', a730 * 1e10, 1.128790, 5e-6)
    chk('g / a0 at H0 = 67.4 (printed there: 2.05872)', r674['y_tot'], 2.05872, 5e-5)
    chk('g / a0 at H0 = 73.0 (printed there: 1.90079)', r730['y_tot'], 1.90079, 5e-5)
    chk('Newtonian part e_N / a0 at H0 = 67.4 (printed there: 1.43817)', r674['y_n'], 1.43817, 5e-5)
    chk('Newtonian part e_N / a0 at H0 = 73.0 (printed there: 1.29043)', r730['y_n'], 1.29043, 5e-5)
    chk('far factor on a pair\'s speed at H0 = 67.4 (printed there, analytic: 1.1437)', r674['fac'], 1.1437, 5e-5)
    chk('far factor on a pair\'s speed at H0 = 73.0 (printed there, analytic: 1.1581)', r730['fac'], 1.1581, 5e-5)
    chk('the same to three decimals at 67.4 (quoted as 1.144)', round(r674['fac'], 3), 1.144, 1e-9)
    chk('the same to three decimals at 73.0 (quoted as 1.158)', round(r730['fac'], 3), 1.158, 1e-9)
    all_ok = all(ok)
    print('RESULT of the checks: %s' % ('PASS' if all_ok else 'FAIL'))
    print()

    s = math.sqrt(OMEGA_L)
    ol_730 = 1.0 - OMEGA_M_674 * (67.4 / 73.0) ** 2      # the same physical matter density at H0 = 73.0
    cases = [
        ('today\'s rate, H0 = 67.4 (registered): c H0 / 2 pi', a674),
        ('today\'s rate, H0 = 73.0 (registered): c H0 / 2 pi', a730),
        ('de Sitter, H0 = 67.4, Omega_Lambda = 0.685: c H0 sqrt(Omega_Lambda) / 2 pi', a674 * s),
        ('de Sitter, the rounded value 0.863e-10', 0.863e-10),
        ('de Sitter, H0 = 73.0, Omega_Lambda = 0.685', a730 * s),
        ('de Sitter, H0 = 73.0, Omega_Lambda = %.4f (matter density as at 67.4)' % ol_730, a730 * math.sqrt(ol_730)),
    ]
    print('sqrt(Omega_Lambda) = %.4f for Omega_Lambda = %.3f; 1 / sqrt(Omega_Lambda) = %.4f' % (s, OMEGA_L, 1.0 / s))
    print()
    print('%-76s %9s %8s %8s %8s %10s %12s %8s' % ('scale', 'a0 e-10', 'g/a0', 'e_N/a0', 'nu_e', 'extra/a0', 'extra e-10', 'factor'))
    rows = []
    for name, a0 in cases:
        r = row(law, g_sun, a0)
        rows.append(r)
        print('%-76s %9.4f %8.4f %8.4f %8.4f %10.4f %12.4f %8.4f' % (
            name, a0 * 1e10, r['y_tot'], r['y_n'], r['nu_e'], r['extra'], r['extra'] * a0 * 1e10, r['fac']))
    print()
    print('Columns: a0 in 1e-10 m/s2; g/a0 the observed (total) field of the Galaxy at the Sun over a0; e_N/a0 its')
    print('Newtonian part; nu_e = boost of that field at the Sun (total over Newtonian); extra = total minus')
    print('Newtonian, in a0 and in 1e-10 m/s2; factor = direction-averaged factor on the circular speed of a wide')
    print('pair far out, sqrt(nu_e (1 + K_e / 3)).')
    print()

    p, q = rows[2], rows[4]
    print('In short (Omega_Lambda = 0.685):')
    print('  %-52s %12s %12s' % ('', 'H0 = 67.4', 'H0 = 73.0'))
    print('  %-52s %12.3f %12.3f' % ('scale at today\'s rate (registered), 1e-10 m/s2', a674 * 1e10, a730 * 1e10))
    print('  %-52s %12.3f %12.3f' % ('de Sitter scale, 1e-10 m/s2', p['a0'] * 1e10, q['a0'] * 1e10))
    print('  %-52s %12.3f %12.3f' % ('far factor on a pair\'s speed, registered', r674['fac'], r730['fac']))
    print('  %-52s %12.3f %12.3f' % ('far factor on a pair\'s speed, de Sitter scale', p['fac'], q['fac']))
    print('  %-52s %12.1f %12.1f' % ('its excess over 1 in per cent, registered', (r674['fac'] - 1) * 100, (r730['fac'] - 1) * 100))
    print('  %-52s %12.1f %12.1f' % ('its excess over 1 in per cent, de Sitter scale', (p['fac'] - 1) * 100, (q['fac'] - 1) * 100))
    print('  %-52s %12.3f %12.3f' % ('boost of the Galaxy\'s field at the Sun, registered', r674['nu_e'], r730['nu_e']))
    print('  %-52s %12.3f %12.3f' % ('boost of the Galaxy\'s field at the Sun, de Sitter', p['nu_e'], q['nu_e']))
    print('  with the rounded value 0.863e-10: factor %.3f, boost %.3f' % (rows[3]['fac'], rows[3]['nu_e']))
    print('  at H0 = 73.0 with the matter density held: scale %.3fe-10, factor %.3f, boost %.3f' % (
        rows[5]['a0'] * 1e10, rows[5]['fac'], rows[5]['nu_e']))
    print('  a Hubble meter that reads 65.4 with today\'s rate reads %.1f with the de Sitter rate (factor %.4f)' % (65.4 / s, 1.0 / s))
    print()

    print('The fitted scales printed in Table 3 of papers/paper2_rar_coefficients.md, against both scales')
    print('(ratio of the fitted value to the scale, and the same in dex; the errors are those of the table):')
    print('  %-54s %7s %17s %17s %17s %17s' % ('fit', 'value', 'today, 67.4', 'today, 73.0', 'de Sitter, 67.4', 'de Sitter, 73.0'))
    for name, val, err in P2_TABLE3:
        cells = []
        for a in (a674, a730, p['a0'], q['a0']):
            ratio = val / (a * 1e10)
            cells.append('%6.3f (%+.3f dex)' % (ratio, math.log10(ratio)))
        print('  %-54s %7.3f %17s %17s %17s %17s   %s' % (name, val, cells[0], cells[1], cells[2], cells[3], err))
    occ = 1.054
    d674 = math.log10(occ / (p['a0'] * 1e10))
    print('  the occupation fit, 1.054, against the de Sitter scale at H0 = 67.4: %.1f per cent high, %.3f dex,' % (
        (occ / (p['a0'] * 1e10) - 1) * 100, d674))
    print('  that is %.1f times the spread across functions (%.2f dex) and %.1f to %.1f of its profile errors;' % (
        d674 / P2_SPREAD_DEX, P2_SPREAD_DEX, d674 / 0.010, d674 / 0.008))
    print('  against the scale at today\'s rate (67.4) it is %.1f per cent high, %.3f dex.' % (
        (occ / (a674 * 1e10) - 1) * 100, math.log10(occ / (a674 * 1e10))))
    d730 = math.log10(occ / (q['a0'] * 1e10))
    print('  against the de Sitter scale at H0 = 73.0 it is %.1f per cent high, %.3f dex, %.1f times the spread.' % (
        (occ / (q['a0'] * 1e10) - 1) * 100, d730, d730 / P2_SPREAD_DEX))
    hier = [v for nme, v, _ in P2_TABLE3 if nme.startswith('row 3')]
    print('  the four hierarchical fits against the de Sitter scale at H0 = 67.4: %.2f to %.2f per cent high.' % (
        (min(hier) / (p['a0'] * 1e10) - 1) * 100, (max(hier) / (p['a0'] * 1e10) - 1) * 100))
    print('  the flat fit, 1.05 +- 0.10: %+.1f errors from today\'s scale and %+.1f from the de Sitter scale (67.4).' % (
        (1.05 - a674 * 1e10) / 0.10, (1.05 - p['a0'] * 1e10) / 0.10))
    print()

    print('The first expression of the 2019 paper beside the law, both with H = 2 pi a0 (y = a_B / a0):')
    print('  first derivation: extra / a_B = 2 pi / (exp(2 pi sqrt(a_B / H)) - 1) = 2 pi / (exp(sqrt(2 pi y)) - 1)')
    print('  the law:          extra / a_B = 1 / (exp(sqrt(y)) - 1)')
    print('  %10s %16s %12s %10s' % ('y', 'first expression', 'the law', 'ratio'))
    for y in (100.0, 10.0, 1.0, 0.1, 0.01, 1.0e-4, 1.0e-8):
        e1 = 2.0 * math.pi / math.expm1(math.sqrt(2.0 * math.pi * y))
        e2 = 1.0 / math.expm1(math.sqrt(y))
        print('  %10g %16.6g %12.6g %10.4f' % (y, 1.0 + e1, 1.0 + e2, e1 / e2))
    print('  (columns two and three: total over Newtonian pull; ratio: of the two extra pulls. Far below the scale')
    print('  the ratio tends to sqrt(2 pi) = %.4f: the first expression has the low-acceleration scale 2 pi a0 = c H.' % math.sqrt(2.0 * math.pi))
    print('  No single scale turns one function into the other.)')
    print()
    print('These are properties of the formula in the quasi-linear form with the Sun\'s field read as total.')
    print('They are not a result of any test: no registered test was made at the de Sitter scale.')
    return all_ok


if __name__ == '__main__':
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', newline='\n')
    sys.exit(0 if report(Law, 'written out in this file') else 1)
