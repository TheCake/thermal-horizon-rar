# -*- coding: utf-8 -*-
"""dr4_t0_accel.py -- the acceleration solution of Gaia DR4 (a ten-parameter fit, type
"JerkColour" in the papers) written as code, with its checks: second block of the
efficiency emulator of Test 0.

Model and EDR3 side only: no DR4 table is read and no network request is made.

What it is for.  Test 0 will count the DR4 companion labels on the 28,142 stars of
the frozen sample, and it needs to know which companions DR4 could label at all.
We found no such number for stellar companions in the DR4 papers (DR4-T0-PAPERS.md,
Section 3), so it has to come from our own emulation of the released criteria.  For
the companions that carry 69% of the model's wobble variance (periods above 5.5 yr,
separations below 0.2 arcsec; data/dr4_t0_signal.txt) the label DR4 can give is the
acceleration solution.  This file holds that fit and its acceptance criteria as
functions.  Most of the choices that the papers leave open are options here.  Three
are not options yet.  The first is taking the excess noise and the weights from a
six-parameter fit of the same observations (the procedure of aa62345, p. 15, read
literally); it is owed with a regression against the present mode on stars for which
neither mode finds excess noise (here: the scaling 'excess' equal to 1) or rejects an
observation, where the two must give the same numbers.  The second is a limit of 5%
on what is discarded as outliers in an acceleration solution: the data model of
nss_acceleration_astro says that "up to 5% of these transits" may have been discarded
(we read: of the CCD observations that its entry counts) and gives no rule for the 5%
(the same sentence stood in the data model of DR3; see DR4-T0-READING.md, addition of
2026-12-03, item 3).  The outlier rule of this script rejects whole transits.  The
counting rule says whether such an option is computed.  The third is the published
column astrometric_sigma5d_max.  Its five-dimensional form (with the time coverage T
inside its scaling, for which, in our reading, the sources give 5.28 and 5.49076 yr)
is not computed here.
For ten-parameter solutions the data model gives the column as the longest principal
axis of the nine-dimensional error ellipsoid, which this script computes with two
scalings of its own, neither of them the printed one (see solve()).  The first and
the third are owed before the counting rule.

What it does NOT do.  It is not run on the model's companions and it prints no
detection efficiency.  The reason is the plan that was made public before the release
(DR4.md, Section 9A.3): "The census is not read as a rate unless the detection
efficiency over the wobble-relevant (q, P) window exceeds a floor. The numbers of that
window, the floor, the list of DR4 flags that count as a companion, the efficiency
correction and the conversion to the model's axis are fixed in a separate registration,
the counting rule."  A floor chosen with the efficiency in hand would be no test, so
our own working note (DR4-T0-READING.md, Section 12.2, note 10) sets the order: the
emulation as code and the floor as a number first, any efficiency after.  The counting
rule (PREREG-DR4-T0.md) is not written yet; population() below refuses to run until
that file exists.  This file does not fix the values of its options either: the
counting rule says which are computed.  What runs here are checks of the machinery
whose pass conditions were written into this file before its first run: identity with an independent
package where the two overlap, algebraic identities, single stars against the
precision DR4 publishes, single stars with noise only, injected accelerations, and
three hand-built cases.

Sources (paper numbers as in DR4-T0-PAPERS.md; Doc = the DR4 documentation):
  * the model, the constants TA = 1.5 yr and TB = 2.0 yr, the significance (the larger
    of the acceleration and the jerk significance), the comparison of solutions:
    216, pp. 3-4 and Appendix B; Doc 11.2.3, 11.2.4.2;
  * the fit was made by the astrometric solution on unbinned data with its own error
    model and outlier handling (216, p. 4); what it delivered: Doc 4.4.9.  This script
    fits the means of the transits, with the statistics evaluated on the means or on
    the single observations (option 'scale'), and by default it rejects no outliers
    (option 'outlier'; the rule of the astrometric solution is one of its values).
    It puts no excess noise of a source into the weights of the fit; for the delivery
    criteria of the astrometric solution it scales the covariance by max(1, chi2/nu)
    on the CCD observations (the scaling 'excess');
  * that error model: aa62345, pp. 13-15 and equation C.17 (p. 45); 62 CCDs in the
    astrometric field, nine per transit and eight in CCD row 4 (p. 9); the data span
    and its gaps (p. 4, read from calcs/dr4_t0_scans.py so that the two scripts share
    one list); the scatter of the residuals per CCD observation as a function of G:
    its Fig. A.1, read by calcs/dr4_papers_curves.py;
  * the weight function of the outlier handling: Lindegren et al. (2012, A&A 538,
    A78), its equation 66 as aa62345 (p. 15) cites it; that paper is not in the
    folder of DR4 papers and was read at ar5iv.labs.arxiv.org/html/1112.4139 on
    2026-12-03 (the constants are checked below by the continuity they are said to
    give);
  * the precision of single stars: Doc 4.6, Table 4.7 (page read 2026-12-03).

What is not emulated in this block: the image criteria (multi-peak and blended
transits, the harmonic amplitude of the image fit), the scaling of transit
uncertainties that the binary pipeline applies to 2.5% of its sources, the
"efficiency" criterion of Doc 11.2.3, the colour term other than by one constant
along-scan column, and everything about other solution types.

The fit and the forecast scans need healpy (no Windows wheel), and the identity
checks need gaiamock 1.0.0, so the script is run inside Linux:
  python -I calcs/dr4_t0_accel.py [directory of the scanning-law files]
Output: data/dr4_t0_accel.txt.  Exit status 1 if a check fails.
"""
import ast, io, math, os, re, sys
import numpy as np
from astropy.io import fits
import healpy as hp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
SCAN = os.path.join(os.path.expanduser('~'), '.gaiamock', 'healpix_scans')
OUT = 'data/dr4_t0_accel.txt'
RULE = 'PREREG-DR4-T0.md'
LINES = []
def P(s=''):
    print(s, flush=True); LINES.append(str(s))

# ---------------------------------------------------------------------------------------
# time spans (shared with calcs/dr4_t0_scans.py: its list of gaps is read from its text)
# ---------------------------------------------------------------------------------------
def _gaps():
    src = io.open(os.path.join(HERE, 'dr4_t0_scans.py'), encoding='utf-8').read()
    g = np.array(ast.literal_eval(re.search(r'^GAPS = (\[.*?\])\s*$', src, re.S | re.M).group(1)), dtype=float)
    assert g.shape == (51, 2) and np.all(g[:, 1] > g[:, 0]) and np.all(g[1:, 0] >= g[:-1, 1])
    return g
def rev2jd(r):                        # equation 2 of aa62345
    return 2457023.75 + (np.asarray(r, dtype=float) - 1717.6256)/4.0
EDGES = rev2jd(_gaps()).ravel()       # b0, e0, b1, e1, ...: odd position of searchsorted = inside a gap
def in_gap(t, edges=EDGES):
    return (np.searchsorted(edges, t, side='right') % 2) == 1
JD_AGIS0, JD_END = float(rev2jd(1389.11)), float(rev2jd(9100.29))     # aa62345, p. 4
JD_NSS0 = 2456991.4814814813                                          # 216, p. 11
JD_REF = 2451545.0 + 17.5*365.25                                      # J2017.5
TA, TB = 1.5, 2.0                                                     # yr; 216, p. 4
WINDOWS = {'W528': (JD_AGIS0, JD_END), 'W514': (JD_NSS0, JD_END)}
TCOL = 'ObservationTimeAtBarycentre[BarycentricJulianDateInTCB]'

def nvp(t):
    return 0 if t.size == 0 else 1 + int((np.diff(t) >= 4.0).sum())

# ---------------------------------------------------------------------------------------
# the frozen sample (cut ladder of calcs/dr4_t0_sample.py, as copied in calcs/dr4_t0_scans.py)
# ---------------------------------------------------------------------------------------
def load_sample():
    d = fits.open('data/edr3_binaries.fits.gz', memmap=False)[1].data
    plx1, plx2 = d['parallax1'], d['parallax2']
    eplx1, eplx2 = d['parallax_error1'], d['parallax_error2']
    sep, Rch = d['sep_AU'], d['R_chance_align']
    G1m, G2m = d['phot_g_mean_mag1'], d['phot_g_mean_mag2']
    plx = 0.5*(plx1+plx2)
    MG1 = G1m+5*np.log10(np.maximum(plx1, 1e-6))-10
    MG2 = G2m+5*np.log10(np.maximum(plx2, 1e-6))-10
    sigv = 4.74047/plx*np.sqrt(d['pmra_error1']**2+d['pmdec_error1']**2
                               + d['pmra_error2']**2+d['pmdec_error2']**2)
    ok = (Rch < 0.01) & (plx1 > 5) & (plx2 > 5) \
       & (plx1/np.maximum(eplx1, 1e-6) > 20) & (plx2/np.maximum(eplx2, 1e-6) > 20) \
       & (np.abs(plx1-plx2) < 3*np.hypot(eplx1, eplx2)) \
       & (sep > 200) & (sep < 50000) \
       & (MG1 > 2.6) & (MG1 < 14.2) & (MG2 > 2.6) & (MG2 < 14.2) & (sigv < 0.03)
    assert int(ok.sum()) == 14071
    def both(name, dtype=float):
        return np.concatenate([np.asarray(d[name + '1'])[ok], np.asarray(d[name + '2'])[ok]]).astype(dtype)
    S = dict(ids=both('source_id', np.int64), ra=both('ra'), dec=both('dec'), gmag=both('phot_g_mean_mag'),
             plx=both('parallax'), pmra=both('pmra'), pmdec=both('pmdec'))
    ref = np.genfromtxt('data/dr4_t0_ids.csv', delimiter=',', names=True, dtype=None, encoding='utf-8')
    assert np.array_equal(S['ids'], np.concatenate([ref['source_id1'], ref['source_id2']]).astype(np.int64))
    assert all(np.isfinite(S[k]).all() for k in ('ra', 'dec', 'gmag', 'plx', 'pmra', 'pmdec'))
    S['pix'] = hp.ang2pix(64, np.radians(90.0 - S['dec']), np.radians(S['ra']), nest=False)
    return S

# ---------------------------------------------------------------------------------------
# forecast scans of one sky position
# ---------------------------------------------------------------------------------------
_SC, _EP = {}, {}
def scans(p):
    """All forecast transits of pixel p in time order: Julian Date, scan angle, parallax factor, CCD row."""
    if p not in _SC:
        tab = fits.getdata(os.path.join(SCAN, 'healpix_64_%d.fits' % p), 1)
        t = np.asarray(tab[TCOL], dtype=float)
        o = np.argsort(t, kind='stable')
        _SC[p] = (t[o], np.asarray(tab['scanAngle[rad]'], dtype=float)[o],
                  np.asarray(tab['parallaxFactorAlongScan'], dtype=float)[o],
                  np.asarray(tab['CcdRow[1-7]'], dtype=int)[o])
    return _SC[p]

def epochs(p, window='W528', gaps=True):
    """The transits of pixel p inside a window (the listed gaps removed if gaps is true)."""
    key = (int(p), window, gaps)
    if key not in _EP:
        t, psi, pf, row = scans(int(p))
        a, b = WINDOWS[window]
        m = (t >= a) & (t <= b)
        if gaps:
            m &= ~in_gap(t)
        jd = t[m]
        _EP[key] = dict(jd=jd, t=(jd - JD_REF)/365.25, psi=psi[m], pf=pf[m], row=row[m], in514=jd >= JD_NSS0)
    return _EP[key]

def subset(ep, m):
    return {k: v[m] for k, v in ep.items()}

# ---------------------------------------------------------------------------------------
# noise per CCD observation and CCDs per transit
# ---------------------------------------------------------------------------------------
# gaiamock 1.0.0, al_uncertainty_per_ccd_interp (EDR3 values; used for the identity checks only)
GM_G = [4, 5, 6, 7, 8.2, 8.4, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20]
GM_S = [0.4, 0.35, 0.15, 0.17, 0.23, 0.13, 0.13, 0.135, 0.125, 0.13, 0.15, 0.23, 0.36, 0.63, 1.05, 2.05, 4.1]
_CUR = {}
def _curves():
    if not _CUR:
        a = np.genfromtxt('data/dr4_papers_curves.csv', delimiter=',', names=True)
        ok = np.isfinite(a['rse_ccd_mas'])
        _CUR.update(G=a['G'][ok], rse=a['rse_ccd_mas'][ok], formal=a['formal_ccd_mas'][ok])
    return _CUR
def sigma_ccd(G, curve='dr4_rse'):
    """Along-scan scatter of one CCD observation (mas) at magnitude G."""
    if curve == 'gm_edr3':
        return np.interp(G, GM_G, GM_S)
    c = _curves()
    if curve == 'dr4_rse':            # robust scatter of the residuals of the DR4 solution (aa62345, Fig. A.1)
        return np.interp(G, c['G'], c['rse'])
    if curve == 'dr4_formal':         # the image centroid's formal uncertainty alone (same figure)
        return np.interp(G, c['G'], c['formal'])
    raise ValueError(curve)
def n_ccd(row, mode='af'):
    """CCD observations per transit: nine, eight in CCD row 4 (aa62345, p. 9), or a fixed number."""
    if mode == 'af':
        return np.where(np.asarray(row) == 4, 8.0, 9.0)
    return np.full(np.shape(row), float(mode))

# ---------------------------------------------------------------------------------------
# signals
# ---------------------------------------------------------------------------------------
def single_star(ep, plx, pmra, pmdec, dra=0.0, ddec=0.0):
    s, c = np.sin(ep['psi']), np.cos(ep['psi'])
    return (dra + pmra*ep['t'])*s + (ddec + pmdec*ep['t'])*c + plx*ep['pf']

def kepler_E(M, ecc):
    """Eccentric anomaly.  Newton's method on [0, pi] from E = pi, where the function is convex, so the
    iteration decreases monotonically to the root; the other half period by symmetry."""
    M = np.mod(np.asarray(M, dtype=float), 2*np.pi)
    hi = M > np.pi
    Mr = np.where(hi, 2*np.pi - M, M)
    E = np.full_like(Mr, np.pi)
    for _ in range(200):
        dE = (E - ecc*np.sin(E) - Mr)/(1.0 - ecc*np.cos(E))
        E = E - dE
        if np.max(np.abs(dE)) < 1e-14:
            break
    return np.where(hi, 2*np.pi - E, E)

def orbit_al(t_yr, psi, period_d, tp_d, ecc, Omega, inc, omega, a0):
    """Along-scan displacement (mas) of the photocentre on an orbit of angular semi-major axis a0 (mas);
    period and periastron time in days, the time in years from J2017.5 (the conventions of gaiamock's
    predict_astrometry_binary_in_terms_of_a0)."""
    E = kepler_E(2*np.pi/period_d*(np.asarray(t_yr)*365.25 - tp_d), ecc)
    A = a0*(np.cos(omega)*np.cos(Omega) - np.sin(omega)*np.sin(Omega)*np.cos(inc))
    B = a0*(np.cos(omega)*np.sin(Omega) + np.sin(omega)*np.cos(Omega)*np.cos(inc))
    F = -a0*(np.sin(omega)*np.cos(Omega) + np.cos(omega)*np.sin(Omega)*np.cos(inc))
    G = -a0*(np.sin(omega)*np.sin(Omega) - np.cos(omega)*np.cos(Omega)*np.cos(inc))
    X, Y = np.cos(E) - ecc, np.sqrt(1.0 - ecc*ecc)*np.sin(E)
    x, y = B*X + G*Y, A*X + F*Y
    return y*np.cos(psi) + x*np.sin(psi)

# ---------------------------------------------------------------------------------------
# the fit
# ---------------------------------------------------------------------------------------
def design(ep, npar=9, form='dr4', pc=True):
    """Columns: position (alpha*, delta), parallax, proper motion, acceleration, jerk, [constant].
    form 'dr4': equation 4 of 216 with TA and TB; form 'taylor': plain powers of time."""
    t, s, c = ep['t'], np.sin(ep['psi']), np.cos(ep['psi'])
    cols = [s, c, ep['pf'], t*s, t*c]
    if npar >= 7:
        q = 0.5*(t*t - TA*TA) if form == 'dr4' else 0.5*t*t
        cols += [q*s, q*c]
    if npar >= 9:
        k = (t*t - TB*TB)*t/6.0 if form == 'dr4' else t**3/6.0
        cols += [k*s, k*c]
    if pc:                            # stand-in for the colour term: one constant along-scan column
        cols.append(np.ones_like(t))
    return np.column_stack(cols)

def wls(A, Y, sig):
    """Weighted least squares by QR: coefficients for every column of Y, and the covariance."""
    w = 1.0/sig
    Q, R = np.linalg.qr(A*w[:, None])
    Ri = np.linalg.solve(R, np.eye(R.shape[0]))
    return Ri @ (Q.T @ (Y*w[:, None])), Ri @ Ri.T

def f2(chi2, nu):
    """The goodness of fit of the DR4 data model ('gof' of nss_acceleration_astro)."""
    return np.sqrt(4.5*nu)*((chi2/nu)**(1.0/3.0) + 2.0/(9.0*nu) - 1.0)

def quad2(p, C):
    """Squared significance of a two-vector with covariance C (the expression of 216, p. 4)."""
    return (p[0]**2*C[1, 1] + p[1]**2*C[0, 0] - 2*p[0]*p[1]*C[0, 1])/(C[0, 0]*C[1, 1] - C[0, 1]**2)

def lindegren_w(z):
    """Downweighting factor of Lindegren et al. (2012), equation 66."""
    z = np.abs(z); t = z - 2.0
    return np.where(z <= 2.0, 1.0, np.where(z < 3.0, 1.0 - 1.773735*t*t + 1.141615*t**3, np.exp(-z/3.0)))
# "the numerical constants have been chosen to make a smooth transition at |z|=3": value and slope
assert abs(float(lindegren_w(3.0 - 1e-12)) - math.exp(-1.0)) < 2e-6
assert abs((-2*1.773735 + 3*1.141615) + math.exp(-1.0)/3.0) < 2e-6
W_CUT = 0.2                           # aa62345, p. 15: weights below 0.2 become 0 (|z| > 3 ln 5 = 4.83)

def agis_outliers(A, y, st, n, kw=1.0, itmax=200):
    """Outlier handling of the astrometric solution, emulated on transit means (st: scatter of one CCD
    observation; n: CCD observations per transit).  Iterate: fit with weights w/(st^2 + eps^2); excess
    noise eps from Q = nu (the condition as aa62345, p. 13, describes it), where nu counts the observations with
    w >= 0.2 minus the parameters; new weights from the residuals over sqrt(st^2 + eps^2).  Then the
    weights become 1 or 0 at 0.2.  Approximations: the residual of a transit mean stands for the residuals
    of its CCD observations in the weights, and their scatter inside a transit enters Q by its expectation."""
    k = A.shape[1]
    w, v = np.ones(len(y)), st*st
    for it in range(itmax):
        coef, _ = wls(A, y[:, None], np.sqrt(v/(n*np.maximum(w, 1e-12))))
        R = y - A @ coef[:, 0]
        nu = (n*(w >= W_CUT)).sum() - k
        v_new = max(st*st, float((w*(n*R*R + (n - 1.0)*st*st*kw*kw)).sum()/nu))
        w_new = lindegren_w(R/math.sqrt(v_new))
        done = np.max(np.abs(w_new - w)) < 1e-10 and abs(v_new - v) < 1e-12*v
        w, v = w_new, v_new
        if done:
            break
    return w >= W_CUT, v - st*st, it + 1

# The options.  Each key names a choice that the papers leave open or that our forecast cannot settle;
# the counting rule lists which values are computed.  The first value is the one used below.
#   curve       'dr4_rse' | 'dr4_formal' | 'gm_edr3'   scatter of one CCD observation, as the fit assumes it
#   nccd        'af' | a number                         CCD observations per transit
#   k_transit   real noise of a transit mean in units of the assumed one (correlated excess: aa62345, p. 14).
#               It acts only with expected=True, where the noise enters chi2 by its mean.  Noise that is
#               drawn has to be drawn with the factor by the caller, and solve() refuses another value
#               than 1 there.
#   k_within    real scatter inside a transit in units of the assumed one.  If the total scatter of a CCD
#               observation is held at the assumed one, the two factors go as a pair (see the lines 'for
#               the rule' of section 4)
#   pc          True | False                            the constant column standing in for the colour term
#   form        'dr4' | 'taylor'                        with or without TA, TB (the same fit: check 3)
#   scale       how the covariance is scaled before the significances: 'binned' = so that the goodness of fit
#               on transit means becomes 0 (the data model's wording); 'binned_floor' = the same, never
#               below 1; 'ccd', 'ccd_floor' = the same on CCD observations; 'excess' = by the excess noise
#               of the astrometric solution, max(1, chi2/nu) on CCD observations; 'none'
#   signif      'max' | 'jerk'                          216 and Doc 11.2.4.2: the larger of s7 and s9;
#                                                       the data model's wording read on the jerk alone
#   gof         'binned' | 'ccd'                        on which data the goodness of fit is evaluated
#   evalwin     'W514' | 'fit'                          transits on which chi2 is re-evaluated: those of the
#                                                       binary pipeline (from 29 November 2014) or all fitted
#   outlier     'none' | 'agis'                         see agis_outliers
#   plx_ceiling 0.5 | sqrt(0.5)                         mas; Doc 11.2.3 against 216, Appendix B
#   within      'expected' | 'drawn'                    the chi2 inside the transits: its mean, or drawn
OPT0 = dict(curve='dr4_rse', nccd='af', k_transit=1.0, k_within=1.0, pc=True, form='dr4', scale='binned',
            signif='max', gof='binned', evalwin='W514', outlier='none', plx_ceiling=0.5, within='expected')

def solve(ep, y, gmag, opt=None, npar=9, expected=False, rng=None, keep=None):
    """Fit npar astrometric parameters (5, 7 or 9, plus the constant column if opt['pc']) to along-scan
    transit means y (mas; one column per realisation) on the fit window, and evaluate the statistics.
    expected=True: y carries no noise, and chi2 gets the mean contribution of the noise added.
    keep: transits to use (thinning).  Returns a dictionary; per-realisation entries are arrays."""
    o = dict(OPT0)
    if opt:
        assert set(opt) <= set(OPT0), set(opt) - set(OPT0)
        o.update(opt)
    assert expected or o['k_transit'] == 1.0, "k_transit acts only with expected=True: draw the noise with the factor"
    y = np.asarray(y, dtype=float)
    one = y.ndim == 1
    Y = y[:, None] if one else y
    K = Y.shape[1]
    n = n_ccd(ep['row'], o['nccd'])
    st = float(sigma_ccd(gmag, o['curve']))
    sig = st/np.sqrt(n)                               # of a transit mean, as the fit assumes it
    A = design(ep, npar, o['form'], o['pc'])
    k = A.shape[1]
    use = np.ones(len(sig), dtype=bool) if keep is None else np.asarray(keep, dtype=bool).copy()
    nrej = 0
    if o['outlier'] == 'agis':
        assert one, "the outlier emulation takes one realisation at a time"
        good, _, _ = agis_outliers(A[use], Y[use, 0], st, n[use], o['k_within'])
        nrej = int((~good).sum())
        use[np.flatnonzero(use)[~good]] = False
    coef, cov = wls(A[use], Y[use], sig[use])
    z = (Y - A @ coef)/sig[:, None]
    ev = (use & ep['in514']) if o['evalwin'] == 'W514' else use
    Nf, Ne = int(use.sum()), int(ev.sum())
    of, oe = float(n[use].sum()), float(n[ev].sum())
    c2f, c2e = (z[use]**2).sum(0), (z[ev]**2).sum(0)
    if expected:
        c2f = c2f + o['k_transit']**2*(Nf - k)
        c2e = c2e + o['k_transit']**2*(Ne - k)
    if o['within'] == 'expected':
        we, wf = o['k_within']**2*(oe - Ne), o['k_within']**2*(of - Nf)
    else:
        we = o['k_within']**2*rng.chisquare(oe - Ne, K)
        wf = we + (o['k_within']**2*rng.chisquare((of - Nf) - (oe - Ne), K) if (of - Nf) > (oe - Ne) else 0.0)
    nub, nuu, nuf = Ne - k, oe - k, of - k
    c2u, c2uf = c2e + we, c2f + wf                    # on CCD observations: evaluation window, fit window
    wh = lambda nu: (1.0 - 2.0/(9.0*nu))**3
    sc = {'none': np.ones(K), 'binned': c2e/nub/wh(nub), 'ccd': c2u/nuu/wh(nuu),
          'excess': np.maximum(1.0, c2uf/nuf)}
    sc['binned_floor'], sc['ccd_floor'] = np.maximum(1.0, sc['binned']), np.maximum(1.0, sc['ccd'])
    S, Sx = sc[o['scale']], sc['excess']
    r = dict(coef=coef, cov=cov, scales=sc, chi2_b=c2e, nu_b=nub, chi2_u=c2u, nu_u=nuu, chi2_fit=c2f,
             n_fit=Nf, n_eval=Ne, gof_b=f2(c2e, nub), gof_u=f2(c2u, nuu), vp=nvp(ep['jd'][use]), nrej=nrej,
             use=use, bic=c2e + k*math.log(Ne), plx=coef[2], plx_err=np.sqrt(cov[2, 2]*S))
    r['gof'] = r['gof_b'] if o['gof'] == 'binned' else r['gof_u']
    if npar >= 7:
        r['s7_raw2'] = quad2(coef[5:7], cov[5:7, 5:7])
    if npar >= 9:
        r['s9_raw2'] = quad2(coef[7:9], cov[7:9, 7:9])
        r['s7'], r['s9'] = np.sqrt(r['s7_raw2']/S), np.sqrt(r['s9_raw2']/S)
        r['signif'] = np.maximum(r['s7'], r['s9']) if o['signif'] == 'max' else r['s9']
        # what the astrometric solution delivered (Doc 4.4.9).  For ten-parameter solutions the data model
        # (gaia_source, nss_acceleration_astro) gives astrometric_sigma5d_max as the longest principal axis
        # of the nine-dimensional error ellipsoid, the quantity of the criterion below.  The scaling it
        # prints, S = diag(1, 1, sin 45 deg, T/2, T/2) with T the time coverage, is that of the
        # five-parameter matrix; none is printed for the acceleration and jerk dimensions.  Neither value
        # here is that formula: 'raw' takes the parameters in mas and years, 'scaled' multiplies each by
        # the largest displacement its column produces on the fitted transits.  The printed S for the
        # first five dimensions is owed as an option before the counting rule.
        C9, D = cov[:9, :9], np.abs(A[use][:, :9]).max(0)
        r['ell_raw'] = math.sqrt(np.linalg.eigvalsh(C9)[-1])*np.sqrt(Sx)
        r['ell_scaled'] = math.sqrt(np.linalg.eigvalsh(C9*np.outer(D, D))[-1])*np.sqrt(Sx)
        base = (coef[2] > 0.5) & (gmag < 18) & (np.maximum(r['s7_raw2'], r['s9_raw2'])/Sx > 9.0) \
            & (r['vp'] > 11) & (coef[2]/np.sqrt(cov[2, 2]*Sx) > 20.0)
        r['deliver_raw'], r['deliver_scaled'] = base & (r['ell_raw'] < 100.0), base & (r['ell_scaled'] < 100.0)
        # the criteria of the binary pipeline (Doc 11.2.3, 11.2.4.2; 216, Appendix B)
        r['valid'] = (Ne > 11) & (r['gof'] < 25.0) & (r['plx']/r['plx_err'] > 20.0) & (r['signif'] > 5.0) \
            & (nub >= 20) & ((r['plx_err'] < o['plx_ceiling']) | (gmag >= 18))
    if one:
        for key, v in list(r.items()):
            if key == 'coef':
                r[key] = v[:, 0]
            elif key == 'scales':
                r[key] = {a: float(b[0]) for a, b in v.items()}
            elif isinstance(v, np.ndarray) and v.shape == (1,):
                r[key] = v[0].item()
    return r

def jerk_colour(ep, y, gmag, opt=None, **kw):
    """The acceleration solution of DR4: nine astrometric parameters and the colour term."""
    return solve(ep, y, gmag, opt, npar=9, **kw)

def population(*args, **kwargs):
    """The run on the model's companions.  Not before the counting rule is public (see the docstring)."""
    if not os.path.exists(os.path.join(ROOT, RULE)):
        raise RuntimeError("no efficiency before the counting rule: %s does not exist" % RULE)
    raise NotImplementedError("to be written with the counting rule, from the options it lists")

# ---------------------------------------------------------------------------------------
# the checks
# ---------------------------------------------------------------------------------------
# Doc 4.6, Table 4.7 (six-parameter solutions).  First column: all sources with 9 <= G <= 12.
T47_G = np.array([10.5, 13, 14, 15, 16, 17, 18, 19, 20, 21])
T47_PLX = np.array([0.0084, 0.0086, 0.0123, 0.0188, 0.0301, 0.0503, 0.089, 0.171, 0.372, 1.956])   # median, mas
T47_VP = np.array([39.6, 39.0, 38.6, 38.4, 37.9, 37.4, 36.9, 35.3, 31.6, 12.7])                    # mean, used
T47_N = np.array([85.3, 83.1, 82.5, 82.3, 81.3, 80.2, 79.0, 74.3, 64.1, 16.9])                     # mean transits used
T47_NOBS = 748                        # mean number of good along-scan observations, first column

CHECKS = []
def check(name, ok, text):
    CHECKS.append((name, bool(ok)))
    P("  [%s] check %s: %s" % ('pass' if ok else 'FAIL', name, text))

def main():
    global SCAN
    if len(sys.argv) > 1:
        SCAN = sys.argv[1]
    SEED = 20261203
    P("dr4_t0_accel.py -- the DR4 acceleration fit as code, and its checks; model and EDR3 side only, "
      "no DR4 table read")
    P("NOT computed here: a detection efficiency, or anything on the model's companions.  The plan that was made public")
    P("before the release has the floor which the efficiency must exceed fixed in the counting rule (DR4.md, Section")
    P("9A.3), and our working note 10 (DR4-T0-READING.md, Section 12.2) puts the code and the floor before any")
    P("efficiency.  The counting rule is not written yet.  This output does not fix the values of the options either:")
    P("the counting rule says which are computed.")
    S = load_sample()
    ids, ra, dec, gmag, plx, pmra, pmdec, pix = (S[k] for k in ('ids', 'ra', 'dec', 'gmag', 'plx', 'pmra', 'pmdec', 'pix'))
    N = ids.size
    P(f"stars: {N} (ids equal to data/dr4_t0_ids.csv); fit window {JD_AGIS0:.4f} to {JD_END:.4f} "
      f"({(JD_END - JD_AGIS0)/365.25:.2f} yr), listed gaps removed; reference epoch J2017.5; TA = {TA}, TB = {TB} yr")
    P("default options: " + ", ".join("%s=%s" % kv for kv in OPT0.items()))
    P("pass conditions were written into the script before its first run (our statement: the script enters the")
    P("repository together with this output, so the repository cannot show it); a failure is printed as a failure.")
    P("history: the first run (2026-12-03) stopped inside check 2, because the call to gaiamock used a keyword of a")
    P("later source version than the installed 1.0.0; the call was corrected to the installed switch.  No condition")
    P("was changed, and checks 2 to 9 had not been evaluated before the correction.  The first complete run printed")
    P("the checks, the block 'for information' of section 4 and the first sentences of its lines 'for the rule' (the")
    P("unit-weight error and the two factors 1.09 and 1.65).  Lines marked 'added after the first complete run' were")
    P("added once 4b and 4c had failed.  Four fresh readers then read this output, one after the other.  After each")
    P("the wording of several lines was made more exact (the failed bins are named; the first block's comparison with")
    P("EDR3 is given for both variants of its forecast, with its column, its direction and the sizes of its faint")
    P("bins; the two scatter factors are given in both units and are said not to be limits; check 7c names its")
    P("option; the reason why no efficiency is computed names the plan; after the fourth read: what the comparison")
    P("with EDR3 shows is said of the ratio to the forecast, what the 42 s averages limit is said more narrowly, and")
    P("the subject of one sentence of aa62345, p. 14, is given).  Passages marked 'added after the second read',")
    P("'added after the third read' and 'added after the fourth read' were added after those reads.  None of the")
    P("additions changes a check.  No number that was printed before has changed and no condition has changed; the")
    P("script was run again each time to print the lines.")
    import gaiamock
    cf = gaiamock.read_in_C_functions()

    # ---- 1. the loader and the orbit against gaiamock; the counts against the first block ----
    P()
    P("1. Inputs: the scan loader and the orbit signal against gaiamock 1.0.0, the counts against data/dr4_t0_scans.csv")
    r1 = np.random.default_rng([SEED, 1])
    bad = 0
    for i in r1.choice(N, 200, replace=False):
        tab = gaiamock.get_gost_one_position(ra[i], dec[i], 'dr4')
        tg = np.asarray(tab[TCOL], dtype=float)
        o = np.argsort(tg, kind='stable')
        t, psi, pf, row = scans(pix[i])
        m = (t > 2456891.5) & (t < 2458868.5)
        bad += not (np.array_equal(tg[o], t[m]) and np.array_equal(np.asarray(tab['scanAngle[rad]'], dtype=float)[o], psi[m])
                    and np.array_equal(np.asarray(tab['parallaxFactorAlongScan'], dtype=float)[o], pf[m]))
    check('1a', bad == 0, f"200 random stars, gaiamock's own time span: times, scan angles and parallax factors "
          f"identical for {200 - bad} of 200 (condition: all)")
    worst, wcase = 0.0, None
    for j in range(200):
        i = int(r1.integers(N))
        per = 10**r1.uniform(math.log10(30.0), math.log10(36525.0)); tp = r1.uniform(0, per)
        ecc, Om, om = r1.uniform(0, 0.9), r1.uniform(0, 2*np.pi), r1.uniform(0, 2*np.pi)
        inc, a0 = math.acos(r1.uniform(-1, 1)), 10**r1.uniform(-1, 2)
        out = []
        for a in (0.0, a0):
            np.random.seed(1000 + j)
            out.append(gaiamock.predict_astrometry_binary_in_terms_of_a0(
                ra[i], dec[i], 0.0, 0.0, 0.0, per, tp, ecc, Om, inc, om, a, gmag[i], 'dr4', cf))
        assert np.array_equal(out[0][0], out[1][0])
        d = np.max(np.abs((np.asarray(out[1][3]) - np.asarray(out[0][3]))
                          - orbit_al(np.asarray(out[1][0]), np.asarray(out[1][1]), per, tp, ecc, Om, inc, om, a0)))
        if d > worst:
            worst, wcase = d, (per, ecc, a0)
    check('1b', worst <= 1e-9, f"200 random orbits (30 d to 100 yr, e < 0.9, 0.1 to 100 mas): largest difference "
          f"of the along-scan signal {worst:.1e} mas, at P = {wcase[0]:.0f} d, e = {wcase[1]:.2f}, a0 = {wcase[2]:.1f} mas "
          f"(condition: 1e-9 mas)")
    ref = np.genfromtxt('data/dr4_t0_scans.csv', delimiter=',', names=True, dtype=None, encoding='utf-8')
    assert np.array_equal(ref['source_id'].astype(np.int64), ids) and np.array_equal(ref['pixel'], pix)
    cnt = np.zeros((N, 4), dtype=int)
    for i in range(N):
        ep = epochs(pix[i])
        cnt[i] = len(ep['jd']), nvp(ep['jd']), int(ep['in514'].sum()), nvp(ep['jd'][ep['in514']])
    same = [int((cnt[:, a] == ref[c]).sum()) for a, c in enumerate(('W528_n_gaps', 'W528_vp_gaps', 'W514_n_gaps', 'W514_vp_gaps'))]
    check('1c', all(v == N for v in same), "transits and visibility periods of every star, both time spans, equal "
          "to the first block's table for %d / %d / %d / %d of %d stars (condition: all)" % (*same, N))
    FBAR = float(cnt[:, 0].mean())

    # ---- 2. the fit against gaiamock at the identity point ----
    P()
    P("2. The fit against gaiamock's five-, seven- and nine-parameter fits at the point where the two agree by")
    P("   construction (plain powers of time, 8 CCD observations per transit, gaiamock's EDR3 noise, no constant column),")
    P("   with the statistics evaluated both ways gaiamock offers ('ccd' and 'binned' in our option names)")
    r2 = np.random.default_rng([SEED, 2])
    ID = dict(curve='gm_edr3', nccd=8, form='taylor', pc=False, evalwin='fit', within='expected')
    worst = {}
    def rel(a, b, kind):
        a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
        if kind == 'vec':
            return float(np.max(np.abs(a - b))/np.max(np.abs(b)))
        if kind == 'gof':
            return float(abs(a - b)/max(1.0, abs(b)))
        return float(abs(a - b)/abs(b))
    def note(key, v):
        worst[key] = max(worst.get(key, 0.0), v)
    for j, i in enumerate(r2.choice(N, 200, replace=False)):
        ep = epochs(pix[i])
        sg = float(sigma_ccd(gmag[i], 'gm_edr3'))/math.sqrt(8.0)
        y = single_star(ep, plx[i], pmra[i], pmdec[i]) + sg*r2.standard_normal(len(ep['t']))
        if j % 2:                     # half of the cases with an orbit, so that the fits are not all good
            per = 10**r2.uniform(2.0, 4.3)
            y = y + orbit_al(ep['t'], ep['psi'], per, r2.uniform(0, per), r2.uniform(0, 0.8), r2.uniform(0, 6.28),
                             math.acos(r2.uniform(-1, 1)), r2.uniform(0, 6.28), 10**r2.uniform(-1.3, 0.7))
        err = np.full(len(y), sg)
        # gaiamock's switch: binned=True takes the data as transit means and predicts the statistics of the
        # CCD observations behind them (our 'ccd'); binned=False evaluates them on the data as given (our 'binned')
        MODES = ((True, 'ccd', 'chi2_u', 'nu_u', 'gof_u'), (False, 'binned', 'chi2_b', 'nu_b', 'gof_b'))
        m5 = solve(ep, y, gmag[i], ID, npar=5)
        o5 = [0, 3, 1, 4, 2]
        for bn, sk2, ck, nk, gk in MODES:
            ru, mu, smu = gaiamock.check_ruwe(ep['t'], ep['psi'], ep['pf'], y, err, binned=bn)
            note('5 %s: unit-weight error' % sk2, rel(math.sqrt(m5[ck]/m5[nk]), ru, 'sc'))
            note('5 %s: parameters' % sk2, rel(m5['coef'][o5], mu, 'vec'))
            note('5 %s: uncertainties' % sk2, rel(np.sqrt(np.diag(m5['cov'])*m5['scales'][sk2])[o5], smu, 'vec'))
        for npar, fn, od, sk in ((7, gaiamock.check_7par, [0, 3, 5, 1, 4, 6, 2], 's7_raw2'),
                                 (9, gaiamock.check_9par, [0, 3, 5, 7, 1, 4, 6, 8, 2], 's9_raw2')):
            mm = solve(ep, y, gmag[i], ID, npar=npar)
            for bn, sk2, ck, nk, gk in MODES:
                stat = sk2
                F2, s, mu, smu = fn(ep['t'], ep['psi'], ep['pf'], y, err, binned=bn)
                note('%d %s: goodness of fit' % (npar, stat), rel(mm[gk], F2, 'gof'))
                note('%d %s: significance' % (npar, stat), rel(math.sqrt(mm[sk]/mm['scales'][sk2]), s, 'sc'))
                note('%d %s: parameters' % (npar, stat), rel(mm['coef'][od], mu, 'vec'))
                note('%d %s: uncertainties' % (npar, stat), rel(np.sqrt(np.diag(mm['cov'])*mm['scales'][sk2])[od], smu, 'vec'))
    for key in sorted(worst):
        P(f"     {key:28s} largest relative difference {worst[key]:.1e}")
    check('2', max(worst.values()) < 1e-8, f"200 stars, half with an orbit: largest relative difference of all "
          f"{len(worst)} quantities {max(worst.values()):.1e} (condition: below 1e-8)")

    # ---- 3. the two forms of the model are the same fit ----
    P()
    P("3. The model with TA and TB against plain powers of time (500 stars, ten parameters, noise and an acceleration)")
    r3 = np.random.default_rng([SEED, 3])
    w3, cr = {}, []
    for i in r3.choice(N, 500, replace=False):
        ep = epochs(pix[i]); t = ep['t']; s, c = np.sin(ep['psi']), np.cos(ep['psi'])
        sg = float(sigma_ccd(gmag[i]))/np.sqrt(n_ccd(ep['row']))
        g, jk = r3.uniform(-5, 5, 2), r3.uniform(-2, 2, 2)
        y = single_star(ep, plx[i], pmra[i], pmdec[i]) + 0.5*t*t*(g[0]*s + g[1]*c) + t**3/6.0*(jk[0]*s + jk[1]*c) \
            + sg*r3.standard_normal(len(t))
        a = solve(ep, y, gmag[i], dict(form='dr4', evalwin='fit'))
        b = solve(ep, y, gmag[i], dict(form='taylor', evalwin='fit'))
        for key, va, vb in (('chi2', a['chi2_b'], b['chi2_b']), ('s7', a['s7'], b['s7']), ('s9', a['s9'], b['s9']),
                            ('parallax', a['plx'], b['plx']), ('parallax uncertainty', a['plx_err'], b['plx_err'])):
            w3[key] = max(w3.get(key, 0.0), abs(va - vb)/abs(vb))
        ca, cb = a['coef'], b['coef']
        for key, va, vb in (('acceleration', ca[5:7], cb[5:7]), ('jerk', ca[7:9], cb[7:9]),
                            ('proper motion, mapped', ca[3:5] - ca[7:9]*TB*TB/6.0, cb[3:5]),
                            ('position, mapped', ca[0:2] - ca[5:7]*TA*TA/2.0, cb[0:2])):
            w3[key] = max(w3.get(key, 0.0), float(np.max(np.abs(va - vb))/np.max(np.abs(vb))))
        cor = lambda C, p, q: abs(C[p, q])/math.sqrt(C[p, p]*C[q, q])
        cr.append([cor(b['cov'], 0, 5), cor(a['cov'], 0, 5), cor(b['cov'], 3, 7), cor(a['cov'], 3, 7)])
    cr = np.median(np.array(cr), axis=0)
    for key in sorted(w3):
        P(f"     {key:28s} largest relative difference {w3[key]:.1e}")
    check('3', max(w3.values()) < 1e-9, f"largest relative difference {max(w3.values()):.1e} (condition: below 1e-9), "
          f"with proper motion and position mapped by mu - jerk TB^2/6 and position - acceleration TA^2/2")
    P(f"     what the constants do (median |correlation| over the 500 stars): position with acceleration "
      f"{cr[0]:.2f} without TA, {cr[1]:.2f} with; proper motion with jerk {cr[2]:.2f} without TB, {cr[3]:.2f} with")

    # ---- 4. single stars against the precision DR4 publishes ----
    P()
    P("4. Single stars against Table 4.7 of the documentation (forecast scans of each star, the scatter of Fig. A.1,")
    P("   five astrometric parameters): the median parallax uncertainty, the mean transits and visibility periods")
    pk = np.minimum(1.0, np.interp(gmag, np.r_[12.0, T47_G[1:]], T47_N)/FBAR)     # keep probability, variant 't47'
    r4 = np.random.default_rng([SEED, 4])
    q = {k: np.zeros(N) for k in ('p5', 'p6', 'p5t', 'ntt', 'vpt', 'sg', 'sj', 'er', 'es')}
    def covar(A, sg):
        R = np.linalg.qr(A/sg[:, None], mode='r')
        Ri = np.linalg.solve(R, np.eye(R.shape[0]))
        return Ri @ Ri.T
    for i in range(N):
        ep = epochs(pix[i])
        sg = float(sigma_ccd(gmag[i]))/np.sqrt(n_ccd(ep['row']))
        q['p5'][i] = math.sqrt(covar(design(ep, 5, 'dr4', False), sg)[2, 2])
        q['p6'][i] = math.sqrt(covar(design(ep, 5, 'dr4', True), sg)[2, 2])
        A = design(ep, 9, 'dr4', True); C = covar(A, sg)
        q['sg'][i], q['sj'][i] = math.sqrt(0.5*(C[5, 5] + C[6, 6])), math.sqrt(0.5*(C[7, 7] + C[8, 8]))
        D = np.abs(A[:, :9]).max(0)
        q['er'][i] = math.sqrt(np.linalg.eigvalsh(C[:9, :9])[-1])
        q['es'][i] = math.sqrt(np.linalg.eigvalsh(C[:9, :9]*np.outer(D, D))[-1])
        kp = r4.random(len(sg)) < pk[i]
        q['ntt'][i], q['vpt'][i] = kp.sum(), nvp(ep['jd'][kp])
        q['p5t'][i] = math.sqrt(covar(design(subset(ep, kp), 5, 'dr4', False), sg[kp])[2, 2]) if kp.sum() > 8 else np.nan
    geo = q['p5']/sigma_ccd(gmag)                     # the parallax uncertainty per unit scatter of one CCD observation
    c = _curves()
    rse_912 = float(np.mean(c['rse'][(c['G'] > 8.95) & (c['G'] < 12.05)]))
    P("     G bin        stars   median parallax uncertainty (mas)      transits (mean)          visibility periods (mean)")
    P("                           ours    table   ratio                 ours   table  ratio      ours   table  ratio")
    okp, okn, okv, rows, nbin = True, True, True, [], 0
    rowb = []                             # the table column of each printed row
    outn, outv = [], []                   # the bins outside the 10% of 4b and 4c, for the wording of the two lines only
    for b in range(10):
        sel = (gmag >= 9) & (gmag <= 12) if b == 0 else (np.abs(gmag - T47_G[b]) <= 0.5)
        ns = int(sel.sum())
        if ns == 0:
            continue
        rp, rn, rv = np.median(q['p5'][sel])/T47_PLX[b], cnt[sel, 0].mean()/T47_N[b], cnt[sel, 1].mean()/T47_VP[b]
        used = ns >= 200
        if used:
            nbin += 1
            okp &= 0.75 <= rp <= 1.33; okn &= abs(rn - 1) <= 0.10; okv &= abs(rv - 1) <= 0.10
            gl = '9 to 12' if b == 0 else '%d' % T47_G[b]
            if abs(rn - 1) > 0.10:
                outn.append('%s (%.3f)' % (gl, rn))
            if abs(rv - 1) > 0.10:
                outv.append('%s (%.3f)' % (gl, rv))
        lab = ' 9 to 12 ' if b == 0 else '%2d +- 0.5' % T47_G[b]
        P(f"     {lab}  {ns:6d}   {np.median(q['p5'][sel]):.4f}  {T47_PLX[b]:.4f}  {rp:5.2f}                "
          f"{cnt[sel, 0].mean():6.1f}  {T47_N[b]:5.1f}  {rn:5.2f}     {cnt[sel, 1].mean():5.1f}   {T47_VP[b]:4.1f}  {rv:5.2f}"
          + ("" if used else "   (fewer than 200 stars: not part of the check)"))
        gcol = rse_912 if b == 0 else float(sigma_ccd(T47_G[b]))
        rowb.append(b)
        rows.append((lab, ns, np.median(q['p6'][sel])/T47_PLX[b], np.median(geo)*gcol/T47_PLX[b],
                     np.nanmedian(q['p5t'][sel])/T47_PLX[b], q['ntt'][sel].mean()/T47_N[b], q['vpt'][sel].mean()/T47_VP[b],
                     np.median(q['sg'][sel]), np.median(q['sj'][sel])))
    P(f"     stars in no bin (G below 9 or between 12 and 12.5): {int(((gmag < 9) | ((gmag > 12) & (gmag < 12.5))).sum())}")
    check('4a', okp, f"median parallax uncertainty over the table's within 0.75 to 1.33 in every bin of at least 200 stars ({nbin} bins)")
    check('4b', okn, "mean forecast transits within 10% of the table's mean transits used, same bins"
          + ("; outside at G = " + ", ".join(outn) if outn else ""))
    check('4c', okv, "mean forecast visibility periods within 10% of the table's, same bins"
          + ("; outside at G = " + ", ".join(outv) if outv else ""))
    # added after the first complete run: the forecast averaged over the whole sky (the pixel centres are an
    # equal-area grid, so the plain mean is the mean over the sky), to set beside the table's all-sky means
    have, sky = set(_SC), np.zeros((12*64*64, 2))
    for p in range(12*64*64):
        t = scans(p)[0]
        t = t[(t >= JD_AGIS0) & (t <= JD_END)]
        t = t[~in_gap(t)]
        sky[p] = len(t), nvp(t)
        if p not in have:
            del _SC[p]
    P("     added after the first complete run (it changes no check).  A likely reason for the two failures, looked at")
    P("     after the run: the table averages the sources of a magnitude over the whole sky, the 'ours' columns")
    P("     average the frozen stars of the bin where they are on the sky, so 4b and 4c do not compare like with")
    P("     like.  The forecast depends on the position on the sky alone, so its rise with magnitude in the 'ours'")
    P("     column says that the fainter stars of the sample sit where there are more scans; why was not examined.")
    P("     The table also counts the transits that the solution used, the forecast those outside the listed gaps.")
    P(f"     Mean forecast over the whole sky (all {len(sky)} positions of the equal-area grid): "
      f"{sky[:, 0].mean():.1f} transits,")
    P(f"     {sky[:, 1].mean():.1f} visibility periods; over the frozen sample: {FBAR:.1f} and {cnt[:, 1].mean():.1f}.  "
      "The table's means over the all-sky forecast:")
    P("       G           " + "".join("%7s" % (' 9-12' if b == 0 else '%d' % T47_G[b]) for b in range(10)))
    P("       transits    " + "".join("%7.2f" % (T47_N[b]/sky[:, 0].mean()) for b in range(10)))
    P("       vis. periods" + "".join("%7.2f" % (T47_VP[b]/sky[:, 1].mean()) for b in range(10)))
    # the first block's comparison with EDR3, read from its output: two variants of the forecast (the first keeps
    # the first weeks of the mission, the second removes every listed gap), five magnitude bins each
    e3 = re.findall(r'^  G +\d+ to +\d+: +(\d+) stars; median astrometric_matched_transits / forecast = ([\d.]+)',
                    io.open('data/dr4_t0_scans.txt', encoding='utf-8').read(), re.M)
    assert len(e3) == 10 and [a for a, _ in e3[:5]] == [a for a, _ in e3[5:]], e3
    e3n, e3k, e3r = [int(a) for a, _ in e3[:5]], [float(b) for _, b in e3[:5]], [float(b) for _, b in e3[5:]]
    P("     This comparison is not exact either: the table weights the sky by where its sources are, the all-sky mean")
    P("     weights every position equally.  For the frozen stars themselves the first block compared the forecast with")
    P("     the EDR3 counts star by star, in the time span of EDR3 (data/dr4_t0_scans.txt, read here): the median of")
    P("     EDR3's astrometric_matched_transits over the forecast, in that block's five magnitude bins (G up to 11, 11")
    P(f"     to 13, 13 to 15, 15 to 17, above 17; {', '.join('%d' % a for a in e3n)} stars), is")
    P(f"     {', '.join('%.3f' % a for a in e3k)} if the forecast keeps the first weeks of the mission, which the DR4")
    P(f"     solution leaves out and EDR3 may have used, and {', '.join('%.3f' % a for a in e3r)} if it removes them.")
    nofall = all(b >= a for s in (e3k, e3r) for a, b in zip(s, s[1:]))
    P(f"     Both ratios are higher in the faintest bin than in the brightest, by {e3k[-1] - e3k[0]:.3f} and {e3r[-1] - e3r[0]:.3f}, and "
      + ("neither falls from" if nofall else "not in every step from"))
    P(f"     one bin to the next (the faintest bin holds {e3n[-1]} stars): for these stars, in EDR3, the counts do not fall")
    P("     towards the faint end relative to the forecast.  (The DR4 data model defines the column of that name as the")
    P("     transits with observations used in the astrometric solution; the EDR3 definition was not read again.)")
    P("     The failures stand as printed.")
    P("     for information (not part of the check), ratios to the table.  The bins of the check are one magnitude")
    P("     wide, the table's columns from G = 13 on are slices of 0.1 mag or less on either side of the bin centre.")
    P("     Second column: every star of the sample, its noise set to the table's magnitude (first row: to the mean")
    P("     of the residual curve between G = 9 and 12), which removes that difference.")
    P(f"     Thinned: each transit kept with probability (the table's mean transits at the star's magnitude) / {FBAR:.1f}.")
    P("     G bin        parallax uncertainty with    ... with every star's scans    with thinned transits:")
    P("                  the constant column          at the table's magnitude       parallax unc.   transits   vis. periods")
    for lab, ns, a, b_, c_, d_, e_, f_, g_ in rows:
        P(f"     {lab}      {a:5.2f}                        {b_:5.2f}                          {c_:5.2f}          {d_:5.2f}      {e_:5.2f}")
    P(f"     added after the second read (it changes no check).  The second column uses the scans of our own stars, {FBAR:.1f}")
    P(f"     transits in the mean, where the table's columns have {T47_N[rowb].min():.1f} to {T47_N[rowb].max():.1f}.  Multiplied by the square root of the")
    P("     ratio of the two counts (a rough correction for the smaller number of transits, not a fit), the second")
    P("     column reads:")
    P("       " + "  ".join("%.2f" % (r_[3]*math.sqrt(FBAR/T47_N[j])) for j, r_ in zip(rowb, rows)))
    P("     single-star precision of the ten-parameter fit (median over the bin, per coordinate; a precision, not a threshold):")
    for lab, ns, a, b_, c_, d_, e_, f_, g_ in rows:
        P(f"     {lab}      acceleration {f_:.4f} mas/yr^2      jerk {g_:.4f} mas/yr^3")
    P(f"     largest semi-axis of the nine-parameter error ellipsoid over all stars: {q['er'].max():.3f} (parameters in mas "
      f"and years), {q['es'].max():.3f} mas (scaled); the delivery limit is 100 mas")
    P("     added after the fourth read (it changes no check).  For ten-parameter solutions the data model (gaia_source,")
    P("     nss_acceleration_astro) gives the column astrometric_sigma5d_max as the longest principal axis of the")
    P("     nine-dimensional error ellipsoid.  The scaling it prints, S = diag(1, 1, sin 45 deg, T/2, T/2) with T the")
    P("     time coverage, is that of the five-parameter matrix; none is printed for acceleration and jerk.  Neither")
    P("     value of the line above is that formula; both scalings are ours.")
    z0, nu0 = 3.5, T47_NOBS - 6
    u0 = (1.0 - 2.0/(9.0*nu0) + z0/math.sqrt(4.5*nu0))**1.5
    ktr = math.sqrt(1 + 9*(u0*u0 - 1))
    P("     for the rule (our arithmetic on printed numbers): aa62345 (p. 44) puts the peak of the unscaled goodness of fit near")
    P(f"     3.5 for 10 < G < 11; with {nu0} degrees of freedom (the 748 observations of Table 4.7's column G = 9 to 12, less 6")
    P(f"     parameters) that is a unit-weight error of {u0:.3f}: the residuals scatter by that factor more than the formal")
    P("     uncertainty that the solution gave an observation (centroiding uncertainty and calibration excess noise).  In")
    P("     units of the formal uncertainty of a transit mean (that of an observation over the square root of nine) a")
    P(f"     transit mean scatters by {u0:.2f} if the excess is independent between CCD observations")
    P(f"     and by {ktr:.2f} if it is common to the nine of a transit.  The default noise of this script is the residual curve,")
    P(f"     which already holds the excess: in its units the two cases are 1.00 and {ktr/u0:.2f}.  They hold for 10 < G < 11")
    P("     and are not limits on k_transit: they take everything inside the formal uncertainty as independent between")
    P("     CCD observations, which aa62345 (p. 14) calls a good approximation for the centroiding errors and not so")
    P("     good for the calibration errors.")
    P("     added after the second read (it changes no check; our arithmetic on the two curves of Fig. A.1).  The case at")
    P("     the other end: if everything in the residual curve beyond the centroiding uncertainty were common to the nine")
    P("     observations of a transit, a transit mean would scatter by sqrt(9 - 8 (centroiding / residual)^2) in units")
    P("     of the default noise.  This is a limiting case, not an estimate:")
    gcase = np.arange(10, 19)
    P("       G            " + "".join("%6d" % g for g in gcase))
    P("       factor       " + "".join("%6.2f" % math.sqrt(9.0 - 8.0*(float(sigma_ccd(g, 'dr4_formal'))/float(sigma_ccd(g)))**2)
                                        for g in gcase))
    kwl = [float(sigma_ccd(g, 'dr4_formal'))/float(sigma_ccd(g)) for g in gcase]
    uw = lambda nu: (1.0 - 2.0/(9.0*nu) + z0/math.sqrt(4.5*nu))**1.5
    res10, res11 = float(sigma_ccd(10.0)), float(sigma_ccd(11.0))
    cen10, cen11 = float(sigma_ccd(10.0, 'dr4_formal')), float(sigma_ccd(11.0, 'dr4_formal'))
    cal = lambda res, cen: 1e3*math.sqrt((res/u0)**2 - cen**2)        # microarcsec
    com = lambda res: 1e3*res*math.sqrt(1.0 - 1.0/(u0*u0))
    P("     added after the third read (it changes no check; our arithmetic).  Each case holds the total scatter of a CCD")
    P("     observation at the residual curve, so it fixes two factors and not one.  With a part i that is independent")
    P("     between the observations and a part common to the nine of a transit, i^2 + common^2 = residual^2:")
    P("     k_within = i / residual and k_transit = sqrt(9 - 8 k_within^2).  The two cases above are the pairs")
    P(f"     (k_transit, k_within) = (1.00, 1.00) and ({ktr/u0:.2f}, {1.0/u0:.2f}).  The limiting case has, for the same G,")
    P("       k_within     " + "".join("%6.2f" % a for a in kwl))
    P("     added after the fourth read (it changes no check).  The printed pairs satisfy the relation before rounding,")
    P(f"     not at two decimals.  To three decimals k_within is {1.0/u0:.3f} in the case {ktr/u0:.2f}, and in the limiting case")
    P("       k_within     " + "".join("%7.3f" % a for a in kwl))
    P("       k_transit    " + "".join("%7.3f" % math.sqrt(9.0 - 8.0*a*a) for a in kwl))
    P(f"     A transit in CCD row 4 has eight observations: sqrt(8 - 7 k_within^2), {math.sqrt(8.0 - 7.0*kwl[0]**2):.2f} at G = 10 in the")
    P("     limiting case.  An error that is added to the assumed noise and is common to a transit raises k_transit and")
    P("     leaves k_within at 1; the cases here do not add anything, they divide the residual curve.  solve() applies")
    P("     k_transit only where the noise enters chi2 by its mean (expected=True) and refuses another value than 1")
    P("     where the noise is drawn.")
    P(f"     The {nu0} degrees of freedom come from the table's column G = 9 to 12 (its mean number of observations, less")
    P(f"     6), the peak 3.5 is for 10 < G < 11: with 600 or 900 degrees of freedom the unit-weight error would be {uw(600.0):.3f}")
    P(f"     or {uw(900.0):.3f}.  To take the peak over sources as the factor by which the residuals scatter is our assumption.")
    P(f"     Implied by it: the formal uncertainty of an observation is the residual curve over {u0:.3f}, and the calibration")
    P(f"     excess noise, the part of it beyond the centroiding uncertainty, is {cal(res10, cen10):.0f} microarcsec at G = 10 and {cal(res11, cen11):.0f} at")
    P("     G = 11.  aa62345 (p. 14) gives the calibration excess noise as generally between 50 and 100 microarcsec for")
    P("     G = 6 to 16.")
    P(f"     The part common to a transit would be {com(res10):.0f} and {com(res11):.0f} microarcsec at G = 10 and 11 in the case {ktr/u0:.2f}, and")
    P(f"     {1e3*math.sqrt(res10**2 - cen10**2):.0f} microarcsec at G = 10 in the limiting case.  aa62345 (p. 38) averages the residuals of the")
    P("     primary solution in time bins of 42 s and finds a scatter of 4.4 and 5.0 microarcsec in the two fields of")
    P("     view (formal: about 3.2; 2577 residuals per bin in the mean).  Our reading: an error of tens of microarcsec")
    P("     that is common to a transit cannot be shared by all the sources that cross a field of view in the same")
    P("     42 s.  It could be particular to the source or to its transit, or shared by a part of those sources (one")
    P("     CCD row, one gate or magnitude class), which an average over all of them limits less.  That narrows the")
    P("     cases; it does not exclude them.")
    P("     The documentation (Doc 4.6.2) says that the formal uncertainties of the astrometric parameters are generally")
    P("     underestimated by a factor usually in the range 1.05 to 1.3.  If that factor came from k_transit alone,")
    P("     with transits independent of each other, k_transit would be about 1.05 to 1.3 (the default noise gives the")
    P(f"     table's parallax uncertainties within a few per cent: second column above); {ktr/u0:.2f} and the limiting case lie")
    P("     above that range.  The step is ours: the documentation's factor is on parameters, and errors that are")
    P("     correlated between transits raise it without k_transit.  aa62345 (p. 14) says that the errors are")
    P("     correlated; that they are common to the nine observations of a transit is our case and not its statement.")
    P("     Where the same page explains how the source excess noise and the calibration excess noise are told apart,")
    P("     it says that the calibration excess noise typically varies from one CCD observation to the next.  That")
    P("     sentence is about the value given to an observation; what it means for the errors is our inference.")

    # ---- 5. single stars with noise only ----
    P()
    P("5. Single stars with noise only (2,000 stars, 100 realisations each, ten-parameter fit; chi2 on all fitted transits)")
    stars5 = np.random.default_rng([SEED, 5]).choice(N, 2000, replace=False)
    def null_run(sub, pc):
        rng, rng2 = np.random.default_rng([SEED, 5, sub, int(pc)]), np.random.default_rng([SEED, 55, sub, int(pc)])
        acc = dict(gof=[], gofw=[], s7=[], s9=[], sb=[], nu=[], valid=0, deliv=0, alt={})
        for i in stars5:
            ep = epochs(pix[i])
            sg = float(sigma_ccd(gmag[i]))/np.sqrt(n_ccd(ep['row']))
            Y = single_star(ep, plx[i], pmra[i], pmdec[i])[:, None] + sg[:, None]*rng.standard_normal((len(sg), 100))
            r = solve(ep, Y, gmag[i], dict(evalwin='fit', pc=pc, scale='none'))
            acc['gof'].append(r['gof_b']); acc['s7'].append(r['s7_raw2']); acc['s9'].append(r['s9_raw2'])
            acc['sb'].append(r['scales']['binned']); acc['nu'].append(np.full(100, r['nu_b']))
            v = solve(ep, Y, gmag[i], dict(pc=pc, within='drawn'), rng=rng2)       # the default options
            acc['gofw'].append(v['gof_b']); acc['valid'] += int(v['valid'].sum())
            acc['deliv'] += int((v['deliver_raw'] & v['deliver_scaled']).sum())
            for mode in ('binned_floor', 'ccd', 'ccd_floor', 'excess'):
                a = acc['alt'].setdefault(mode, [0, 0, 0, 0])
                for kk, (key, cth) in enumerate((('s7_raw2', 2), ('s7_raw2', 3), ('s9_raw2', 2), ('s9_raw2', 3))):
                    a[kk] += int((v[key]/v['scales'][mode] > cth*cth).sum())
        for key in ('gof', 'gofw', 's7', 's9', 'sb', 'nu'):
            acc[key] = np.concatenate(acc[key])
        return acc
    runs = {(sub, pc): null_run(sub, pc) for sub in (0, 1) for pc in (True, False)}
    def tails(a):
        out = {}
        for nm, key in (('acceleration', 's7'), ('jerk', 's9')):
            for cth in (2, 3):
                out[(nm, cth, 'none')] = float((a[key] > cth*cth).mean())
                out[(nm, cth, 'binned')] = float((a[key]/a['sb'] > cth*cth).mean())
        return out
    ok5, n5 = True, 200000
    for pc in (True, False):
        a = runs[(0, pc)]
        tl = tails(a)
        m, sd = float(a['gof'].mean()), float(a['gof'].std())
        okf = abs(m) <= 0.02 and abs(sd - 1) <= 0.02
        ok5 &= okf
        P(f"   {'with' if pc else 'without'} the constant column: goodness of fit mean {m:+.4f}, standard deviation {sd:.4f} "
          f"(conditions: within 0.02 of 0 and of 1: {'met' if okf else 'NOT met'})")
        nu = a['nu']
        for (nm, cth, mode), f in sorted(tl.items()):
            th = math.exp(-cth*cth/2.0) if mode == 'none' else float(np.mean((1.0 + cth*cth/(nu*(1 - 2/(9*nu))**3))**(-nu/2.0)))
            dev = (f - th)/math.sqrt(th*(1 - th)/n5)
            ok5 &= abs(dev) <= 4.0
            P(f"     share with {nm} significance above {cth}, covariance scaling '{mode}': {100*f:.3f}% against {100*th:.3f}% "
              f"expected ({dev:+.1f} sigma)")
    check('5', ok5, "goodness of fit and the eight tail shares of each variant against theory (conditions: 0.02; 4 statistical sigma)")
    P("     for information, same stars and noise, default options (chi2 on the transits of the binary pipeline's span, the")
    P("     chi2 inside the transits drawn):")
    for pc in (True, False):
        a = runs[(0, pc)]
        P(f"     {'with' if pc else 'without'} the constant column: goodness of fit mean {a['gofw'].mean():+.4f}, standard deviation "
          f"{a['gofw'].std():.4f}; noise-only cases that meet every criterion of the binary pipeline: {a['valid']} of {n5}; "
          f"that meet the delivery criteria of the astrometric solution: {a['deliv']} ({100*a['deliv']/n5:.2f}%)")
        for mode, v in a['alt'].items():
            P(f"       scaling '{mode}': acceleration above 2 / 3: {100*v[0]/n5:.3f}% / {100*v[1]/n5:.3f}%; "
              f"jerk above 2 / 3: {100*v[2]/n5:.3f}% / {100*v[3]/n5:.3f}%")

    # ---- 6. injected acceleration and jerk ----
    P()
    P("6. Injected acceleration and jerk, built from plain powers of time and recovered with the model of DR4 (500 stars)")
    r6 = np.random.default_rng([SEED, 6])
    w6, pulls = 0.0, []
    for i in r6.choice(N, 500, replace=False):
        ep = epochs(pix[i]); t = ep['t']; s, c = np.sin(ep['psi']), np.cos(ep['psi'])
        p0, mu, g, jk = r6.uniform(-1, 1, 2), r6.uniform(-300, 300, 2), r6.uniform(-5, 5, 2), r6.uniform(-2, 2, 2)
        px, c0 = r6.uniform(5, 100), r6.uniform(-0.5, 0.5)
        y = (p0[0] + mu[0]*t + 0.5*g[0]*t*t + jk[0]*t**3/6.0)*s + (p0[1] + mu[1]*t + 0.5*g[1]*t*t + jk[1]*t**3/6.0)*c \
            + px*ep['pf'] + c0
        truth = np.r_[p0 + g*TA*TA/2.0, px, mu + jk*TB*TB/6.0, g, jk, c0]
        r = jerk_colour(ep, y, gmag[i], dict(evalwin='fit'))
        w6 = max(w6, float(np.max(np.abs(r['coef'] - truth))))
        sg = float(sigma_ccd(gmag[i]))/np.sqrt(n_ccd(ep['row']))
        rr = jerk_colour(ep, y[:, None] + sg[:, None]*r6.standard_normal((len(sg), 100)), gmag[i], dict(evalwin='fit'))
        sel = [5, 6, 7, 8, 2]
        pulls.append((rr['coef'][sel] - truth[sel, None])/np.sqrt(np.diag(rr['cov'])[sel])[:, None])
    pulls = np.concatenate(pulls, axis=1)
    pm_, ps_ = pulls.mean(1), pulls.std(1)
    lim = 4.0/math.sqrt(pulls.shape[1])
    check('6a', w6 <= 1e-9, f"without noise: largest difference between fitted and injected parameters {w6:.1e} "
          f"(mas and years; condition: 1e-9)")
    check('6b', bool(np.all(np.abs(pm_) <= lim) and np.all(np.abs(ps_ - 1) <= 0.02)),
          "with noise (100 realisations each), (fitted - injected) / uncertainty for the two accelerations, the two jerks and "
          "the parallax: means " + " ".join("%+.4f" % v for v in pm_) + "; standard deviations " + " ".join("%.4f" % v for v in ps_)
          + f" (conditions: means within {lim:.4f}, standard deviations within 2% of 1)")

    # ---- 7. three hand-built cases ----
    P()
    P("7. Three hand-built cases on test stars brighter than G = 13 (outcomes written into the script before the run,")
    P("   by our statement; these are single cases chosen by hand, not the model's companions)")
    r7 = np.random.default_rng([SEED, 7])
    br = np.flatnonzero(gmag < 13)
    test = r7.choice(br, min(300, br.size), replace=False)
    g_exp = 100.0*(2*np.pi/200.0)**2
    a_ok, a_min, a_dev, a_fail = 0, np.inf, 0.0, []
    b_ok, b_min = 0, np.inf
    c_ok, c_dev, c_it = 0, 0.0, 0
    for i in test:
        ep = epochs(pix[i]); base = single_star(ep, plx[i], pmra[i], pmdec[i])
        # (a) a circular face-on orbit of 200 yr and 100 mas: a steady acceleration of 0.0987 mas/yr^2
        r = jerk_colour(ep, base + orbit_al(ep['t'], ep['psi'], 200*365.25, 0.0, 0.0, 0.0, 0.0, 0.0, 100.0), gmag[i], expected=True)
        gfit = float(np.hypot(r['coef'][5], r['coef'][6]))
        good = abs(gfit/g_exp - 1) <= 0.02 and r['valid'] and r['deliver_raw'] and r['deliver_scaled']
        a_ok += good; a_min = min(a_min, r['s7']); a_dev = max(a_dev, abs(gfit/g_exp - 1))
        if not good:
            a_fail.append((r['s7'], r['signif'], r['n_eval']))
        # (b) the same with 3 yr and 5 mas: no acceleration model can follow it
        r = jerk_colour(ep, base + orbit_al(ep['t'], ep['psi'], 3*365.25, 0.0, 0.0, 0.0, 0.0, 0.0, 5.0), gmag[i], expected=True)
        b_ok += (r['gof'] > 25.0) and not r['valid']; b_min = min(b_min, r['gof'])
        # (c) a single star with noise and one transit displaced by ten times the scatter of a CCD observation
        st = float(sigma_ccd(gmag[i])); sg = st/np.sqrt(n_ccd(ep['row']))
        y = base + sg*r7.standard_normal(len(sg))
        jbad = int(r7.integers(len(sg)))
        y[jbad] += 10.0*st
        r = jerk_colour(ep, y, gmag[i], dict(outlier='agis'))
        keep = np.ones(len(sg), dtype=bool); keep[jbad] = False
        A = design(ep, 9, 'dr4', True)
        refc = np.linalg.lstsq(A[keep]/sg[keep, None], y[keep]/sg[keep], rcond=None)[0]
        dev = float(np.max(np.abs(r['coef'] - refc)))
        c_ok += (r['nrej'] == 1) and (not r['use'][jbad]) and dev <= 1e-9
        c_dev = max(c_dev, dev) if r['nrej'] == 1 and not r['use'][jbad] else c_dev
    nt = len(test)
    check('7a', a_ok == nt, f"orbit of 200 yr, 100 mas, no noise drawn: fitted acceleration within 2% of {g_exp:.4f} mas/yr^2 and the "
          f"solution accepted on {a_ok} of {nt} test stars (condition: all); largest deviation of the acceleration "
          f"{100*a_dev:.2f}%, smallest acceleration significance {a_min:.1f}")
    if a_fail:
        P("       not accepted: " + "; ".join("s7 %.1f, significance %.1f, %d transits" % f for f in a_fail[:8])
          + (" ..." if len(a_fail) > 8 else ""))
    check('7b', b_ok == nt, f"orbit of 3 yr, 5 mas: goodness of fit above 25 and no accepted solution on {b_ok} of {nt} test stars "
          f"(condition: all); smallest goodness of fit {b_min:.0f}")
    check('7c', c_ok == nt, f"one displaced transit: the outlier handling removes that transit and no other, and the parameters equal "
          f"those of a fit without it, on {c_ok} of {nt} test stars (condition: all); largest parameter difference {c_dev:.1e}"
          " (run with outlier=agis; the default options reject no outliers)")

    # ---- 8. a second set of noise ----
    P()
    P("8. The noise-only run repeated with other random numbers")
    ok8, worst8 = True, 0.0
    for pc in (True, False):
        ta, tb = tails(runs[(0, pc)]), tails(runs[(1, pc)])
        for key in ta:
            d = (ta[key] - tb[key])/math.sqrt((ta[key]*(1 - ta[key]) + tb[key]*(1 - tb[key]))/n5)
            worst8 = max(worst8, abs(d))
        ga, gb = runs[(0, pc)]['gof'], runs[(1, pc)]['gof']
        d = (ga.mean() - gb.mean())/math.sqrt((ga.var() + gb.var())/n5)
        worst8 = max(worst8, abs(d))
    ok8 = worst8 <= 4.0
    check('8', ok8, f"the 16 tail shares and the two mean goodness-of-fit values differ between the two runs by at most "
          f"{worst8:.1f} sigma of their difference (condition: 4)")

    # ---- 9. the run on the model's companions is locked ----
    P()
    try:
        population()
        locked = False
    except RuntimeError:
        locked = True
    except NotImplementedError:
        locked = os.path.exists(os.path.join(ROOT, RULE))
    check('9', locked, "population() refuses to run while the counting rule does not exist")

    P()
    npass = sum(ok for _, ok in CHECKS)
    P(f"checks passed: {npass} of {len(CHECKS)}" + ("" if npass == len(CHECKS) else
      "; FAILED: " + ", ".join(nm for nm, ok in CHECKS if not ok)))
    io.open(OUT, 'w', encoding='utf-8', newline='\n').write("\n".join(LINES) + "\n")
    print("saved:", OUT)
    return 0 if npass == len(CHECKS) else 1

if __name__ == '__main__':
    sys.exit(main())
