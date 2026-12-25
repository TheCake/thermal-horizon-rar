"""corr29_lensing.py: flat speeds from weak lensing over flat speeds from kinematics (correction 29).

Source of every measured number: Table 2, "Baryonic Tully-Fisher Data", of Mistele, McGaugh, Lelli, Schombert
and Li (2024), arXiv 2406.09685. The table lists, in blocks, the flat circular speed from weak lensing in four
bins of baryonic mass (whole sample, late types, early types; radii below 300 and below 1000 kpc) and the
binned kinematic relation of Lelli et al. (2019). The rows are typed below with their block and row. No file
is read.

What is formed. For each lensing bin the kinematic speed at the same baryonic mass is taken by straight-line
interpolation of log speed in log mass between the two neighbouring kinematic rows. The ratio is lensing
speed over that kinematic speed. Its statistical error is the printed error of the lensing speed over the
kinematic speed; a second column adds the printed errors of the two kinematic rows. The four ratios are
averaged with inverse-variance weights. The table's note adopts 0.1 dex as a systematic uncertainty of the
mass-to-light ratio; a common shift of the lensing masses by 0.1 dex moves the kinematic speed at that mass
by a factor 10^(0.1/4) (relation of slope 1/4), which is printed as a second, common error.

Masses. The authors multiply the stellar masses of their early-type lenses by 1.4 (their section "Data").
By the lens counts of the same section the early types are 74 per cent of the heaviest bin and 39, 24 and
7 per cent of the three lighter ones. The whole-sample block is the one used here; the blocks by type and
the block to 1000 kpc are printed beside it.

What it is compared with. calcs/corr29_light.py shows that the metric printed in Cadoni and Tuveri (2019)
bends light with half of the extra deflection that the same extra pull would give if it were due to mass.
An analysis that takes the bending to come from mass then reads the pull g_N (1 + n/2) where orbits answer
g_N (1 + n), n = 1 / (exp(sqrt(g_N / a0)) - 1). For a point mass M the speed read from lensing at radius R,
over the asymptotic flat speed (G M a0)^(1/4), is sqrt(x (1 + n(x) / 2)) with x = r_M / R and
r_M = sqrt(G M / a0); it tends to sqrt(1/2) = 0.7071 where the extra pull dominates and is larger at smaller
radii. Both are printed for the masses of the four bins and the radii 50 to 300 kpc that the lensing speeds
average over. This is our calculation for the printed metric; the 2019 paper does not treat lensing.

Checks, with their pass lines fixed here before the run:
  K1  the interpolation returns each kinematic row's own speed at its own mass (difference below 1e-9);
  K2  lensing speeds set to 1 and to sqrt(1/2) times the interpolated kinematic speeds return mean ratios of
      1 and 0.7071 (difference below 1e-12);
  K3  the weighted mean formed a second way (as the minimum of chi-square on a grid of step 1e-5) agrees
      with the first within 1e-5;
  K4  the model column tends to sqrt(1/2): at R = 1e6 r_M it differs from it by less than 1e-3.

    py -X utf8 calcs/corr29_lensing.py > data/corr29_lensing.txt

Exit code 1 if a check fails.
"""
import io
import math
import sys

# ---- Table 2 of arXiv 2406.09685, typed. (log10 of baryonic mass in solar masses, V_flat in km/s, its statistical error)
LENS = {
    'All (R < 300 kpc), rows 1 to 4': [(10.10, 137.3, 11.5), (10.66, 182.1, 10.8), (10.96, 204.7, 8.2), (11.29, 260.2, 6.2)],
    'LTG (R < 300 kpc), rows 1 to 4': [(10.08, 137.4, 11.9), (10.66, 180.1, 13.6), (10.95, 200.5, 11.9), (11.23, 236.1, 15.9)],
    'ETG (R < 300 kpc), rows 1 to 3': [(10.68, 197.4, 17.7), (10.97, 211.0, 11.3), (11.30, 266.5, 6.7)],
    'All (R < 1000 kpc), rows 1 to 4': [(10.11, 135.8, 9.6), (10.66, 175.3, 9.3), (10.96, 211.0, 6.6), (11.29, 259.4, 5.1)],
}
MAIN = 'All (R < 300 kpc), rows 1 to 4'
# block "Kinematic", rows 1 to 8: (log10 mass, its error, V_flat, its error)
KIN = [(8.69, 0.06, 54.2, 1.0), (9.25, 0.04, 77.9, 1.1), (9.67, 0.08, 89.1, 1.3), (10.00, 0.05, 121.7, 1.8),
       (10.46, 0.05, 160.7, 1.7), (10.72, 0.09, 186.6, 3.3), (11.03, 0.05, 219.3, 1.8), (11.34, 0.10, 271.0, 6.4)]

MASS_SYS_DEX = 0.1          # the table's note: "we adopt 0.1 dex as a systematic uncertainty in M*/L"
SLOPE = 0.25                # speed against mass, used for the common mass error
HALF = math.sqrt(0.5)

G = 6.67430e-11             # m3 kg-1 s-2
MSUN = 1.98841e30           # kg
KPC = 3.0856775814913673e19  # m
C_LIGHT = 299792458.0
MPC = 3.0856775814913673e22
A0_REG = C_LIGHT * 67.4e3 / MPC / (2.0 * math.pi)      # c H0 / 2 pi at H0 = 67.4
A0_FIT = 1.2e-10                                        # the fitted scale of the kinematic relation (McGaugh et al. 2016)


def kin_at(logm):
    """Kinematic speed at a mass, and its error from the two neighbouring rows (taken as independent)."""
    for (m1, _, v1, e1), (m2, _, v2, e2) in zip(KIN[:-1], KIN[1:]):
        if m1 <= logm <= m2:
            t = (logm - m1) / (m2 - m1)
            lv = (1 - t) * math.log10(v1) + t * math.log10(v2)
            rel = math.hypot((1 - t) * e1 / v1, t * e2 / v2)
            return 10 ** lv, rel, math.log10(v2 / v1) / (m2 - m1)
    raise ValueError('mass outside the kinematic rows: %r' % logm)


def ratios(rows):
    out = []
    for logm, v, e in rows:
        k, relk, slope = kin_at(logm)
        r = v / k
        out.append(dict(logm=logm, v=v, e=e, k=k, r=r, e_stat=e / k, e_stat2=r * math.hypot(e / v, relk), slope=slope))
    return out


def wmean(vals, errs):
    w = [1.0 / e ** 2 for e in errs]
    return sum(wi * v for wi, v in zip(w, vals)) / sum(w), sum(w) ** -0.5


def model(logm, R_kpc, a0):
    """Printed metric: (speed from lensing at R) over (asymptotic flat speed), and over the orbital speed at R."""
    gm = G * MSUN * 10 ** logm
    r_m = math.sqrt(gm / a0)
    x = r_m / (R_kpc * KPC)
    n = 1.0 / math.expm1(x)
    return math.sqrt(x * (1.0 + n / 2.0)), math.sqrt((1.0 + n / 2.0) / (1.0 + n)), r_m / KPC


def main():
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', newline='\n')
    P = print
    fails = []

    def chk(name, ok, detail):
        P('  %s  %s: %s' % ('PASS' if ok else 'FAIL', name, detail))
        if not ok:
            fails.append(name)

    P('Flat speed from weak lensing over flat speed from kinematics, from Table 2 of arXiv 2406.09685')
    P('(Mistele, McGaugh, Lelli, Schombert and Li 2024); rows typed in this program, no file read')
    P()
    P('Checks (pass lines fixed in the head of the program)')
    k1 = max(abs(kin_at(m)[0] - v) for m, _, v, _ in KIN)
    chk('K1', k1 < 1e-9, 'interpolation at each kinematic row returns its speed, largest difference %.1e km/s (line 1e-9)' % k1)
    base = LENS[MAIN]
    one = ratios([(m, kin_at(m)[0], e) for m, _, e in base])
    half = ratios([(m, HALF * kin_at(m)[0], e) for m, _, e in base])
    m1 = wmean([d['r'] for d in one], [d['e_stat'] for d in one])[0]
    mh = wmean([d['r'] for d in half], [d['e_stat'] for d in half])[0]
    chk('K2', abs(m1 - 1.0) < 1e-12 and abs(mh - HALF) < 1e-12,
        'made-up lensing speeds at 1 and sqrt(1/2) of the kinematic ones return %.12f and %.12f (line 1e-12)' % (m1, mh))
    rr = ratios(base)
    mean, err = wmean([d['r'] for d in rr], [d['e_stat'] for d in rr])
    grid = [0.9 + 1e-5 * i for i in range(20001)]
    chi = [sum(((d['r'] - g) / d['e_stat']) ** 2 for d in rr) for g in grid]
    mean2 = grid[chi.index(min(chi))]
    chk('K3', abs(mean - mean2) < 1e-5 + 1e-12, 'weighted mean %.5f, minimum of chi-square on a grid %.5f (line 1e-5)' % (mean, mean2))
    far = model(11.0, 1.0e6 * model(11.0, 1.0, A0_REG)[2], A0_REG)[0]
    chk('K4', abs(far - HALF) < 1e-3, 'model column at R = 1e6 r_M: %.5f against sqrt(1/2) = %.5f (line 1e-3)' % (far, HALF))
    P()

    def block(name, show=True):
        rs = ratios(LENS[name])
        mn, er = wmean([d['r'] for d in rs], [d['e_stat'] for d in rs])
        mn2, er2 = wmean([d['r'] for d in rs], [d['e_stat2'] for d in rs])
        sysm = mn * (10 ** (MASS_SYS_DEX * SLOPE) - 1.0)
        if show:
            P('Block "%s"' % name)
            P('  %7s %9s %7s %12s %8s %9s %12s %12s %12s' % ('log M', 'V lens', 'error', 'V kinematic', 'ratio', 'stat', 'stat + kin', 'mass 0.1 dex', 'local slope'))
            for d in rs:
                P('  %7.2f %9.1f %7.1f %12.1f %8.3f %9.3f %12.3f %12.3f %12.3f' % (
                    d['logm'], d['v'], d['e'], d['k'], d['r'], d['e_stat'], d['e_stat2'],
                    d['r'] * (10 ** (MASS_SYS_DEX * SLOPE) - 1.0), d['slope']))
        return rs, mn, er, mn2, er2, sysm

    rs, mn, er, mn2, er2, sysm = block(MAIN)
    comb = math.hypot(er, sysm)
    P('  weighted mean %.3f +- %.3f (statistical, lensing errors) +- %.3f (a common 0.1 dex of mass)' % (mn, er, sysm))
    P('  with the errors of the kinematic rows added: %.3f +- %.3f (statistical)' % (mn2, er2))
    P('  distance of the mean from sqrt(1/2) = %.4f: %.1f statistical errors, %.1f with the mass error added in quadrature' % (
        HALF, (mn - HALF) / er, (mn - HALF) / comb))
    P('  a common shift of the lensing masses that would bring the mean to sqrt(1/2): %.2f dex (slope 1/4)' % (
        math.log10(mn / HALF) / SLOPE))
    P('  columns: "stat" = lensing error over the kinematic speed; "stat + kin" adds the errors of the two kinematic')
    P('  rows; "local slope" = slope of the kinematic rows between which the mass lies (the common error uses 1/4).')
    P()

    P('Beside it (same reduction, other blocks of the table; the early types carry the mass factor 1.4)')
    for name in LENS:
        if name == MAIN:
            continue
        _, m_, e_, m2_, e2_, s_ = block(name, show=False)
        P('  %-34s mean %.3f +- %.3f (statistical) +- %.3f (mass); from sqrt(1/2): %.1f combined errors' % (
            name, m_, e_, s_, (m_ - HALF) / math.hypot(e_, s_)))
    P()

    P('What the printed metric of the 2019 paper would give at these masses and radii (our calculation, point mass):')
    P('speed read from lensing at radius R over the asymptotic flat speed (G M a0)^(1/4), and in brackets over the')
    P('speed of orbits at the same radius; both tend to sqrt(1/2) = %.4f where the extra pull dominates.' % HALF)
    worst = {}
    for label, a0 in (('a0 = c H0 / 2 pi, H0 = 67.4 (%.3fe-10 m/s2)' % (A0_REG * 1e10), A0_REG),
                      ('a0 = 1.2e-10 m/s2 (the fitted scale of the kinematic relation)', A0_FIT)):
        P('  %s' % label)
        P('  %7s %9s %18s %18s %18s %12s' % ('log M', 'r_M kpc', 'R = 50 kpc', 'R = 100 kpc', 'R = 300 kpc', 'measured'))
        for d in rs:
            cells = []
            for R in (50.0, 100.0, 300.0):
                b, a, r_m = model(d['logm'], R, a0)
                cells.append('%6.3f (%5.3f)' % (b, a))
                worst[(label, d['logm'])] = max(worst.get((label, d['logm']), 0.0), b)
            P('  %7.2f %9.2f %18s %18s %18s %12.3f' % (d['logm'], r_m, cells[0], cells[1], cells[2], d['r']))
    P()
    top = max(worst.values())
    low = min(model(d['logm'], 300.0, a0)[0] for d in rs for a0 in (A0_REG, A0_FIT))
    P('  over the four bins, 50 to 300 kpc and both scales the printed metric gives %.2f to %.2f (first number of each cell).' % (low, top))
    P('  Each bin against the LARGEST value the printed metric gives for it (R = 50 kpc), with a0 = c H0 / 2 pi:')
    lab = [k for k in worst if k[0].startswith('a0 = c H0')]
    pulls = []
    for d in rs:
        w = worst[(lab[0][0], d['logm'])]
        sig = math.hypot(d['e_stat'], d['r'] * (10 ** (MASS_SYS_DEX * SLOPE) - 1.0))
        pulls.append((d['r'] - w) / sig)
        P('    log M %.2f: measured %.3f, printed metric at most %.3f, difference %.1f errors (statistical and mass in quadrature)' % (
            d['logm'], d['r'], w, pulls[-1]))
    wts = [1.0 / d['e_stat'] ** 2 for d in rs]
    wavg = sum(wi * worst[(lab[0][0], d['logm'])] for wi, d in zip(wts, rs)) / sum(wts)
    P('    with the same weights as the mean: measured %.3f, printed metric at most %.3f, difference %.1f combined errors' % (
        mn, wavg, (mn - wavg) / comb))
    P()
    P('RESULT: lensing over kinematic flat speed %.2f +- %.2f (statistical) +- %.2f (a common 0.1 dex of mass);' % (mn, er, sysm))
    P('the printed metric needs %.2f in the limit where the extra pull dominates and at most %.2f at these radii.' % (HALF, top))
    P('The comparison takes the published masses as they stand and one reduction of one table.')
    P()
    P('CHECKS: %s' % ('PASS' if not fails else 'FAIL %s' % fails))
    sys.exit(0 if not fails else 1)


if __name__ == '__main__':
    main()
