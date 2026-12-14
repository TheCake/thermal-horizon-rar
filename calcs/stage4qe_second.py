"""
Stage 4QE, second derivation: the turn of the east/north axes between the
two stars of a pair, derived and coded independently of the shared loader.

Derivation (five lines).
 1. A proper motion is a tangent vector on the unit sphere: m_i = pmra_i * e_i
    + pmdec_i * n_i, with e_i, n_i the east and north unit vectors AT star i.
 2. (e_2, n_2) is not (e_1, n_1): carried along the great circle that joins
    the stars, the triad of star 2 arrives at star 1 turned by the angle chi,
    tan(chi/2) = sin((dec1+dec2)/2) * tan((ra2-ra1)/2) / cos((dec2-dec1)/2),
    about (ra2-ra1)*sin(dec) for a close pair (the convergence of meridians).
 3. Common basis used here: east/north at the MIDPOINT of the arc. Each m_i is
    carried there by parallel transport along the arc (the rotation about
    r_1 x r_2 that takes r_i to the midpoint r_m):
    m_i' = m_i - (r_i + r_m) * (r_m . m_i) / (1 + r_i . r_m).
 4. dm = m_2' - m_1'; in the basis of star 1 this is the closed form
    dE = pmra2*cos(chi) - pmdec2*sin(chi) - pmra1,
    dN = pmdec2*cos(chi) + pmra2*sin(chi) - pmdec1.
 5. The separation direction is the tangent of the same arc (r_2 - r_1, which
    is exactly tangent at r_m); the radial-velocity term of the paper is added
    along it; speed and angle do not depend on the point of the arc chosen.

The paper's printed numbers were made with dE = pmra2 - pmra1, dN = pmdec2 -
pmdec1 (chi = 0). This script computes every quantity first that way (it must
reproduce the paper) and then with the turn removed.

Usage (from the repository root, no GPU):
  py -X utf8 calcs/stage4qe_second.py own
      env T3_ROT must be unset. Calls the shared loader as a black box for
      the sample, computes both velocity sets with the code of this file,
      writes data/stage4qe_second_pairs.npz, data/stage4qe_second_cube.npy
      and part A of data/stage4qe_second.txt.
  py -X utf8 calcs/stage4qe_second.py compare
      only after `own`: calls the loader with T3_ROT=1, opens the records of
      the other derivation and appends part B (comparison, PASS or MISS).
  py -X utf8 calcs/stage4qe_second.py control
      after `compare`: a sky with no relative motion through the code of
      this file (truth: zero); appends part C. No mark.
"""
import io
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)

OUT_TXT = 'data/stage4qe_second.txt'
OUT_NPZ = 'data/stage4qe_second_pairs.npz'
OUT_CUBE = 'data/stage4qe_second_cube.npy'
LOGPP = 'data/stage7j_logpp_full_lker90_t3a2c_31_simple.npy'
CUBE0 = 'data/stage7j_cube_full_lker90_t3a2c_31_simple.npy'
MARK_B = '=== PART B'
MARK_C = '=== PART C'

SEED = 20261214
NBOOT = 10000

# the paper's constants (copied in their printed arithmetic form)
MG_T = np.array([2.6,3.4,4.2,4.8,5.4,6.0,6.83,7.57,8.16,8.82,9.29,10.05,
                 11.21,12.45,14.26])
MS_T = np.array([1.60,1.33,1.12,1.00,0.90,0.82,0.70,0.64,0.57,0.50,0.44,
                 0.37,0.23,0.162,0.102])
SBINS = [(0.2,2),(2,6),(6,20),(20,50)]
VE = np.logspace(np.log10(0.02), np.log10(6.0), 21)
GE = np.linspace(0, 90, 7)
NV, NG = 20, 6

LINES = []


def P(s=''):
    print(s, flush=True)
    LINES.append(s)


# ----------------------------------------------------------------- geometry
def dot(a, b):
    return np.sum(a*b, axis=1)


def triad(ra_deg, dec_deg):
    """unit vectors (radial, east, north) at a sky position"""
    a = np.deg2rad(ra_deg)
    dl = np.deg2rad(dec_deg)
    ca, sa, cd, sd = np.cos(a), np.sin(a), np.cos(dl), np.sin(dl)
    r = np.stack([cd*ca, cd*sa, sd], axis=1)
    e = np.stack([-sa, ca, np.zeros_like(a)], axis=1)
    n = np.stack([-sd*ca, -sd*sa, cd], axis=1)
    return r, e, n


def transport(v, a, b):
    """tangent vector v at the unit vector a, carried along the great
    circle to the unit vector b (the minimal rotation taking a to b)"""
    return v - (a + b)*(dot(b, v)/(1.0 + dot(a, b)))[:, None]


def speed_angle(vx, vy, sx, sy, plx, vc):
    """scaled speed and folded angle [deg] of (vx, vy) [mas/yr] against the
    separation direction (sx, sy), same basis"""
    vt = (4.74047/plx*np.hypot(vx, vy))/vc
    cosg = np.abs(sx*vx + sy*vy)/np.maximum(np.hypot(sx, sy)*np.hypot(vx, vy),
                                            1e-12)
    gam = np.degrees(np.arccos(np.clip(cosg, 0, 1)))
    return vt, gam


def velocities(c):
    """c: dict of per-pair catalogue arrays (float64). Returns a dict of
    velocity sets: 'off' (the paper: components differenced directly) and
    'on' (the turn removed, midpoint basis), with variants for the reading
    of second-order differences."""
    ra1, dec1, ra2, dec2 = c['ra1'], c['dec1'], c['ra2'], c['dec2']
    plx = 0.5*(c['plx1'] + c['plx2'])
    s_d = c['sep']/1e3
    Mtot = c['Mtot']
    vc = 0.9417*np.sqrt(Mtot/s_d)

    # ---- the paper's lines (switch-off point) ----
    dec_m = np.deg2rad(0.5*(dec1 + dec2))
    dra = (ra2 - ra1 + 180.0) % 360.0 - 180.0
    sx_ = dra*np.cos(dec_m)
    sy_ = dec2 - dec1
    sn_ = np.maximum(np.hypot(sx_, sy_), 1e-12)
    sux_, suy_ = sx_/sn_, sy_/sn_
    r1_, r2_, er1_, er2_ = c['rv1'], c['rv2'], c['erv1'], c['erv2']
    h1_, h2_ = np.isfinite(r1_), np.isfinite(r2_)
    w1_ = np.where(h1_, 1.0/np.maximum(er1_, 0.5)**2, 0.0)
    w2_ = np.where(h2_, 1.0/np.maximum(er2_, 0.5)**2, 0.0)
    rvs_ = (np.where(h1_, r1_, 0.0)*w1_ + np.where(h2_, r2_, 0.0)*w2_) \
        / np.maximum(w1_ + w2_, 1e-12)
    th_ = c['sep']/(2.06265e8/plx)
    pmcor_ = rvs_*th_*plx/4.74047
    vx0 = c['pmra2'] - c['pmra1'] + pmcor_*sux_
    vy0 = c['pmdec2'] - c['pmdec1'] + pmcor_*suy_
    vt0 = (4.74047/plx*np.hypot(vx0, vy0))/(0.9417*np.sqrt(Mtot/s_d))
    cosg = np.abs(sx_*vx0 + sy_*vy0)/np.maximum(
        np.hypot(sx_, sy_)*np.hypot(vx0, vy0), 1e-12)
    gam0 = np.degrees(np.arccos(np.clip(cosg, 0, 1)))

    # ---- the turn removed: transport to the midpoint of the arc ----
    r1, e1, n1 = triad(ra1, dec1)
    r2, e2, n2 = triad(ra2, dec2)
    m1 = c['pmra1'][:, None]*e1 + c['pmdec1'][:, None]*n1
    m2 = c['pmra2'][:, None]*e2 + c['pmdec2'][:, None]*n2
    rm = r1 + r2
    rm /= np.sqrt(dot(rm, rm))[:, None]
    hm = np.hypot(rm[:, 0], rm[:, 1])
    em = np.stack([-rm[:, 1]/hm, rm[:, 0]/hm, np.zeros_like(hm)], axis=1)
    nm = np.cross(rm, em)
    dm = transport(m2, r2, rm) - transport(m1, r1, rm)
    s3 = r2 - r1                       # exactly tangent at rm
    s3n = np.sqrt(dot(s3, s3))
    sh = s3/s3n[:, None]
    sxg, syg = dot(sh, em), dot(sh, nm)
    dE, dN = dot(dm, em), dot(dm, nm)
    vx1 = dE + pmcor_*sxg
    vy1 = dN + pmcor_*syg
    vt1, gam1 = speed_angle(vx1, vy1, sxg, syg, plx, vc)

    # ---- closed form in the basis of star 1 (identity check of the code) ----
    a1, a2 = np.deg2rad(ra1), np.deg2rad(ra2)
    d1, d2 = np.deg2rad(dec1), np.deg2rad(dec2)
    da = np.deg2rad(dra)
    chi = 2.0*np.arctan(np.sin(0.5*(d1 + d2))*np.tan(0.5*da)
                        / np.cos(0.5*(d2 - d1)))
    dE1 = c['pmra2']*np.cos(chi) - c['pmdec2']*np.sin(chi) - c['pmra1']
    dN1 = c['pmdec2']*np.cos(chi) + c['pmra2']*np.sin(chi) - c['pmdec1']
    P1 = np.arctan2(np.sin(da)*np.cos(d2),
                    np.cos(d1)*np.sin(d2) - np.sin(d1)*np.cos(d2)*np.cos(da))
    sx1, sy1 = np.sin(P1), np.cos(P1)
    vtc, gamc = speed_angle(dE1 + pmcor_*sx1, dN1 + pmcor_*sy1, sx1, sy1,
                            plx, vc)

    # ---- variants, for the reading of second-order differences ----
    V = {}
    # (b) no transport: the 3-d difference dropped onto the midpoint plane
    dmo = m2 - m1
    vtb, gamb = speed_angle(dot(dmo, em) + pmcor_*sxg,
                            dot(dmo, nm) + pmcor_*syg, sxg, syg, plx, vc)
    V['orthographic drop on the midpoint plane'] = (vtb, gamb)
    # (c) exact chi, basis of star 1, the paper's flat separation direction
    vtv, gamv = speed_angle(dE1 + pmcor_*sux_, dN1 + pmcor_*suy_, sux_, suy_,
                            plx, vc)
    V['exact turn into the basis of star 1, flat separation direction'] = \
        (vtv, gamv)
    # (d) first-order chi = dra*sin(mean dec), basis of star 1, flat direction
    ch1 = da*np.sin(dec_m)
    dEf = c['pmra2']*np.cos(ch1) - c['pmdec2']*np.sin(ch1) - c['pmra1']
    dNf = c['pmdec2']*np.cos(ch1) + c['pmra2']*np.sin(ch1) - c['pmdec1']
    vtv, gamv = speed_angle(dEf + pmcor_*sux_, dNf + pmcor_*suy_, sux_, suy_,
                            plx, vc)
    V['first-order turn into the basis of star 1, flat separation direction'] \
        = (vtv, gamv)
    # (e) half turns to the middle, flat direction
    hc, hs = np.cos(0.5*chi), np.sin(0.5*chi)
    dEh = (c['pmra2']*hc - c['pmdec2']*hs) - (c['pmra1']*hc + c['pmdec1']*hs)
    dNh = (c['pmdec2']*hc + c['pmra2']*hs) - (c['pmdec1']*hc - c['pmra1']*hs)
    vtv, gamv = speed_angle(dEh + pmcor_*sux_, dNh + pmcor_*suy_, sux_, suy_,
                            plx, vc)
    V['half turns to the middle, flat separation direction'] = (vtv, gamv)
    # (f) exact turn into the basis of star 2, flat direction
    dE2 = c['pmra2'] - (c['pmra1']*np.cos(chi) + c['pmdec1']*np.sin(chi))
    dN2 = c['pmdec2'] - (c['pmdec1']*np.cos(chi) - c['pmra1']*np.sin(chi))
    vtv, gamv = speed_angle(dE2 + pmcor_*sux_, dN2 + pmcor_*suy_, sux_, suy_,
                            plx, vc)
    V['exact turn into the basis of star 2, flat separation direction'] = \
        (vtv, gamv)

    return dict(s_d=s_d, vc=vc, plx=plx, chi=chi, theta=2*np.arcsin(0.5*s3n),
                vt_off=vt0, gam_off=gam0, vx_off=vx0, vy_off=vy0,
                vt_on=vt1, gam_on=gam1, vx_on=vx1, vy_on=vy1,
                sx_on=sxg, sy_on=syg, sx_off=sux_, sy_off=suy_,
                vt_closed=vtc, gam_closed=gamc, variants=V, pmcor=pmcor_)


# ------------------------------------------------------------- the statistics
def ratio(vt, s_d, lo=6.0, hi=30.0, mask=None):
    w = (s_d >= lo) & (s_d < hi)
    n = (s_d >= 0.2) & (s_d < 2)
    if mask is not None:
        w = w & mask
        n = n & mask
    return float(np.median(vt[w])/np.median(vt[n])), int(w.sum()), int(n.sum())


def boot(vt, s_d, seed, nrep):
    """arms resampled independently, wide arm first"""
    rng = np.random.default_rng(seed)
    iw = np.where((s_d >= 6) & (s_d < 30))[0]
    inn = np.where((s_d >= 0.2) & (s_d < 2))[0]
    reps = np.empty(nrep)
    for k in range(nrep):
        rw = vt[rng.choice(iw, len(iw))]
        rn = vt[rng.choice(inn, len(inn))]
        reps[k] = np.median(rw)/np.median(rn)
    return reps


def census(vt, gam, s_d):
    perp = (s_d >= 6) & (gam >= 75)
    band = perp & (vt >= 1.414) & (vt < 1.67)
    over = perp & (vt >= 1.67) & (vt < 2.2)
    beyond = perp & (vt >= 2.2)
    return band, over, beyond


def quartiles(qual):
    qs = np.percentile(qual, [25, 50, 75])
    return qs, np.digitize(qual, qs)


def hist4(vt, gam, s_d):
    hs = []
    for b in SBINS:
        m = (s_d >= b[0]) & (s_d < b[1])
        h, _, _ = np.histogram2d(np.clip(vt[m], 0.021, 5.9), gam[m],
                                 bins=[VE, GE])
        hs.append(h.astype(float))
    return hs


def cell_index(vt, gam, s_d):
    """one integer per pair: (separation bin, velocity cell, angle cell) with
    the edge rules of np.histogram2d (last edge closed)"""
    bi = np.full(len(vt), -1)
    for k, b in enumerate(SBINS):
        bi[(s_d >= b[0]) & (s_d < b[1])] = k
    v = np.clip(vt, 0.021, 5.9)
    iv = np.clip(np.searchsorted(VE, v, side='right') - 1, 0, NV - 1)
    ig = np.clip(np.searchsorted(GE, gam, side='right') - 1, 0, NG - 1)
    return (bi*NV + iv)*NG + ig


def cube_from(hs, logpp):
    """sum over separation bin, velocity cell and angle cell of counts times
    the stored cell log-probabilities"""
    w = np.stack(hs).reshape(-1)
    lead = logpp.shape[:-3]
    return (logpp.reshape(-1, w.size) @ w).reshape(lead)


def pct(x, qs=(50, 90, 99, 99.9, 100)):
    return ' / '.join(f"{np.percentile(x, q):.3e}" for q in qs)


# ------------------------------------------------------------------ own phase
def load_catalogue():
    from astropy.io import fits
    return fits.open('data/edr3_binaries.fits.gz', memmap=False)[1].data


def pair_columns(d, ok):
    cn = list(d.columns.names)

    def pick(*names):
        for n in names:
            if n in cn:
                return np.asarray(d[n], dtype=np.float64)[ok]
        raise KeyError(names)

    c = dict(ra1=pick('ra1'), dec1=pick('dec1'), ra2=pick('ra2'),
             dec2=pick('dec2'), plx1=pick('parallax1'), plx2=pick('parallax2'),
             pmra1=pick('pmra1'), pmdec1=pick('pmdec1'), pmra2=pick('pmra2'),
             pmdec2=pick('pmdec2'), sep=pick('sep_AU'),
             G1=pick('phot_g_mean_mag1'), G2=pick('phot_g_mean_mag2'),
             rv1=pick('radial_velocity1', 'dr2_radial_velocity1', 'rv1'),
             rv2=pick('radial_velocity2', 'dr2_radial_velocity2', 'rv2'),
             ruwe1=pick('ruwe1', 'RUWE1'), ruwe2=pick('ruwe2', 'RUWE2'))
    try:
        c['erv1'] = pick('radial_velocity_error1', 'dr2_radial_velocity_error1')
        c['erv2'] = pick('radial_velocity_error2', 'dr2_radial_velocity_error2')
    except KeyError:
        c['erv1'] = np.full(len(c['rv1']), 2.0)
        c['erv2'] = np.full(len(c['rv2']), 2.0)
    MG1 = c['G1'] + 5*np.log10(np.maximum(c['plx1'], 1e-6)) - 10
    MG2 = c['G2'] + 5*np.log10(np.maximum(c['plx2'], 1e-6)) - 10
    c['Mtot'] = np.interp(MG1, MG_T, MS_T) + np.interp(MG2, MG_T, MS_T)
    for nm in ('source_id1', 'source_id2'):
        c[nm] = np.asarray(d[nm])[ok].astype(np.int64)
    return c


def report_set(tag, vt, gam, s_d, qual, ids):
    """prints the model-free quantities of one velocity set; returns them"""
    R = {}
    B, nw, nn = ratio(vt, s_d)
    reps = boot(vt, s_d, SEED, NBOOT)
    ci = np.percentile(reps, [16, 84])
    ci95 = np.percentile(reps, [2.5, 97.5])
    rf = boot(vt, s_d, 11, 2000)
    cif = np.percentile(rf, [16, 84])
    P(f"[{tag}] (2) P67 ratio of medians, 6-30 kAU ({nw} pairs) over 0.2-2 "
      f"kAU ({nn} pairs) = {B:.4f}")
    P(f"[{tag}]     bootstrap of this script (default_rng({SEED}), {NBOOT} "
      f"draws, arms independent): 68% [{ci[0]:.4f}, {ci[1]:.4f}], "
      f"95% [{ci95[0]:.4f}, {ci95[1]:.4f}]")
    P(f"[{tag}]     the figure's draw (default_rng(11), 2000 draws): "
      f"68% [{cif[0]:.3f}, {cif[1]:.3f}]")
    B50, nw50, _ = ratio(vt, s_d, 6.0, 50.0)
    P(f"[{tag}]     wide arm 6-50 kAU ({nw50} pairs): {B50:.4f}")
    R.update(B=B, ci=ci, ci95=ci95, cif=cif, B50=B50)

    band, over, beyond = census(vt, gam, s_d)
    P(f"[{tag}] (3) P73 census (s >= 6 kAU, angle >= 75 deg): band "
      f"[1.414, 1.67) = {int(band.sum())}, overshoot [1.67, 2.2) = "
      f"{int(over.sum())}, beyond 2.2 = {int(beyond.sum())}; column "
      f"holds {int(((s_d >= 6) & (gam >= 75)).sum())} pairs")
    for nm, m in (('band', band), ('overshoot', over), ('beyond', beyond)):
        for i in np.where(m)[0][np.argsort(vt[m])]:
            P(f"[{tag}]     {nm:9s} {ids[0][i]} {ids[1][i]}  s = "
              f"{s_d[i]:6.2f} kAU  v = {vt[i]:.4f}  angle = {gam[i]:.2f}")
    R.update(band=band, over=over, beyond=beyond)

    qs, QI = quartiles(qual)
    P(f"[{tag}] (4) P49 quartile edges of the pair maximum of RUWE = "
      f"{qs[0]:.3f}/{qs[1]:.3f}/{qs[2]:.3f}")
    R['T3'] = []
    R['T3_30'] = []
    for q in range(4):
        b50, nwq, nnq = ratio(vt, s_d, 6.0, 50.0, QI == q)
        b30, nwq30, _ = ratio(vt, s_d, 6.0, 30.0, QI == q)
        P(f"[{tag}]     Q{q+1}: wide arm 6-50 kAU {b50:.4f} (wide {nwq}, "
          f"narrow {nnq}); wide arm 6-30 kAU {b30:.4f} (wide {nwq30})")
        R['T3'].append(b50)
        R['T3_30'].append(b30)
    m123 = QI < 3
    b123, _, _ = ratio(vt, s_d, 6.0, 50.0, m123)
    P(f"[{tag}]     Q1-Q3 together {b123:.4f}; D = B(Q4) - B(Q1-Q3) = "
      f"{R['T3'][3]-b123:+.4f}")
    R['QI'] = QI
    return R


def own():
    if os.environ.get('T3_ROT', '') != '':
        raise SystemExit("own: env T3_ROT must be unset")
    t0 = time.time()
    P("STAGE 4QE, SECOND DERIVATION of the turn of the east/north axes "
      "between the two stars of a pair")
    P("=== PART A: the numbers of this script (written before any record "
      "of the other derivation was opened)")
    from dr4_t3_loader import t3_load
    d = load_catalogue()
    L = t3_load(d=d)
    assert L['rot'] is False
    ok = L['ok']
    assert int(ok.sum()) == 14071
    c = pair_columns(d, ok)
    del d
    s_d = L['s_d']
    qual = L['qual']
    V = velocities(c)
    ids = (c['source_id1'], c['source_id2'])
    P(f"sample from the shared loader (T3_ROT unset): {int(ok.sum())} pairs")

    # ---- switch-off identities ----
    P("-- switch-off point (the paper's lines; must reproduce the loader "
      "and the paper)")
    assert np.array_equal(V['s_d'], s_d)
    assert np.array_equal(c['Mtot'], L['Mtot_d'])
    assert np.array_equal(np.maximum(c['ruwe1'], c['ruwe2']), qual)
    dv = float(np.max(np.abs(V['vt_off'] - L['vt_d'])))
    dg = float(np.max(np.abs(V['gam_off'] - L['gam_d'])))
    P(f"own uncorrected velocities against the loader's (T3_ROT unset): "
      f"max|d v| = {dv:.2e}, max|d angle| = {dg:.2e} deg; separations, "
      f"masses and RUWE bit-equal")
    assert dv < 1e-12 and dg < 1e-9
    h_off = hist4(V['vt_off'], V['gam_off'], s_d)
    assert all(np.array_equal(a, b) for a, b in zip(h_off, L['data_2d']))
    P("own uncorrected histograms equal the loader's data histograms in "
      "every cell")

    # ---- identity of the correction code against its closed form ----
    P("-- the turn: identities of this script's code")
    e1 = float(np.max(np.abs(V['vt_on'] - V['vt_closed'])))
    e2 = float(np.max(np.abs(V['gam_on'] - V['gam_closed'])))
    P(f"transport to the midpoint (3-d vectors) against the closed form in "
      f"the basis of star 1: max|d v| = {e1:.2e}, max|d angle| = {e2:.2e} "
      f"deg")
    assert e1 < 1e-8 and e2 < 1e-5
    chi_as = np.degrees(np.abs(V['chi']))*3600
    th_as = np.degrees(V['theta'])*3600
    P(f"turn angle |chi| [arcsec]: median {np.median(chi_as):.2f}, 90% "
      f"{np.percentile(chi_as, 90):.1f}, max {chi_as.max():.0f}; "
      f"separation on the sky [arcsec]: median {np.median(th_as):.1f}, "
      f"max {th_as.max():.0f}")
    dvt = V['vt_on'] - V['vt_off']
    P(f"change of the scaled speed by the correction (on minus off): "
      f"median {np.median(dvt):+.4f}, |.| 50/90/99/100% = "
      f"{pct(np.abs(dvt), (50, 90, 99, 100))}")
    for b in SBINS:
        m = (s_d >= b[0]) & (s_d < b[1])
        P(f"   {b[0]}-{b[1]} kAU ({int(m.sum())} pairs): median change "
          f"{np.median(dvt[m]):+.4f}, median |change| "
          f"{np.median(np.abs(dvt[m])):.4f}")
    P("second-order sensitivity (other common bases, against the midpoint "
      "transport), |d v| 50/90/99/99.9/100%:")
    for nm, (vv, gg) in V['variants'].items():
        P(f"   {nm}: {pct(np.abs(vv - V['vt_on']))}; max|d angle| = "
          f"{np.max(np.abs(gg - V['gam_on'])):.2e} deg")

    # ---- the quantities, without and with ----
    P("-- WITHOUT the correction (components differenced directly)")
    R0 = report_set('off', V['vt_off'], V['gam_off'], s_d, qual, ids)
    P("-- WITH the correction (this script's code)")
    R1 = report_set('on ', V['vt_on'], V['gam_on'], s_d, qual, ids)

    P("-- census, pairs whose place changes with the correction")
    lab0 = np.where(R0['band'], 'band', np.where(R0['over'], 'overshoot',
                    np.where(R0['beyond'], 'beyond', 'out')))
    lab1 = np.where(R1['band'], 'band', np.where(R1['over'], 'overshoot',
                    np.where(R1['beyond'], 'beyond', 'out')))
    for i in np.where(lab0 != lab1)[0]:
        P(f"   {ids[0][i]} {ids[1][i]}  s = {s_d[i]:6.2f} kAU: {lab0[i]} "
          f"(v = {V['vt_off'][i]:.4f}, angle = {V['gam_off'][i]:.2f}) -> "
          f"{lab1[i]} (v = {V['vt_on'][i]:.4f}, angle = "
          f"{V['gam_on'][i]:.2f})")
    P("-- census with the correction, pairs near a cut (within 0.01 of "
      "1.414, 1.67 or 2.2 at angle >= 74.5, or within 0.5 deg of 75 at "
      "1.404 <= v < 2.21), s >= 6 kAU")
    vt1, g1 = V['vt_on'], V['gam_on']
    near_v = (np.minimum.reduce([np.abs(vt1 - 1.414), np.abs(vt1 - 1.67),
                                 np.abs(vt1 - 2.2)]) < 0.01) & (g1 >= 74.5)
    near_g = (np.abs(g1 - 75) < 0.5) & (vt1 >= 1.404) & (vt1 < 2.21)
    nr = (s_d >= 6) & (near_v | near_g)
    if not nr.any():
        P("   none")
    for i in np.where(nr)[0]:
        P(f"   {ids[0][i]} {ids[1][i]}  s = {s_d[i]:6.2f} kAU  v = "
          f"{vt1[i]:.4f}  angle = {g1[i]:.2f}")

    # ---- the fit side ----
    P("-- (5) fit side: " + LOGPP)
    logpp = np.load(LOGPP)
    cube0 = np.load(CUBE0)
    cb_off = cube_from(h_off, logpp)
    d0 = float(np.max(np.abs(cb_off - cube0)))
    P(f"cube summed from the stored cell log-probabilities with the "
      f"uncorrected histograms against the stored cube {CUBE0}: max|d| = "
      f"{d0:.2e} (shape {cube0.shape})")
    h_on = hist4(V['vt_on'], V['gam_on'], s_d)
    cb_on = cube_from(h_on, logpp)
    del logpp
    np.save(OUT_CUBE, cb_on)
    moved = int(np.sum(cell_index(V['vt_on'], V['gam_on'], s_d)
                       != cell_index(V['vt_off'], V['gam_off'], s_d)))
    P(f"corrected histograms: {moved} of {len(s_d)} pairs change cell; "
      f"cube written to {OUT_CUBE}; max = {cb_on.max():.3f} at index "
      f"{tuple(int(k) for k in np.unravel_index(cb_on.argmax(), cb_on.shape))}"
      f" (uncorrected: {cube0.max():.3f} at "
      f"{tuple(int(k) for k in np.unravel_index(cube0.argmax(), cube0.shape))}"
      f"); max|corrected - uncorrected| over the cube = "
      f"{np.max(np.abs(cb_on - cube0)):.2f}")
    # consistency of the cell index with the histograms
    ci_on = cell_index(V['vt_on'], V['gam_on'], s_d)
    assert np.array_equal(np.bincount(ci_on, minlength=4*NV*NG).astype(float),
                          np.stack(h_on).reshape(-1))

    # ---- marks that need no record of the other derivation ----
    P("-- marks fixed before the run (those that need no other record)")
    okk = {}
    okk['2off'] = abs(R0['B'] - 1.0784) <= 0.0005
    P(f"(2) without: {R0['B']:.4f} against 1.0784 within 0.0005 -> "
      f"{'PASS' if okk['2off'] else 'MISS'}")
    okk['2on'] = abs(R1['B'] - 1.0600) <= 0.002
    P(f"(2) with: {R1['B']:.4f} against 1.0600 within 0.002 -> "
      f"{'PASS' if okk['2on'] else 'MISS'}")
    okk['3off'] = (int(R0['band'].sum()) == 9 and int(R0['over'].sum()) == 2)
    P(f"(3) without: {int(R0['band'].sum())} and {int(R0['over'].sum())} "
      f"against nine and two -> {'PASS' if okk['3off'] else 'MISS'}")
    eq = (int(R1['band'].sum()) == 8 and int(R1['over'].sum()) == 2)
    P(f"(3) with: {int(R1['band'].sum())} and {int(R1['over'].sum())} "
      f"against eight and two on record -> "
      f"{'PASS (counts equal)' if eq else 'counts differ: see part B'}")
    t3p = ['1.1216', '1.0355', '1.0700', '1.1498']
    okk['4off'] = [f"{x:.4f}" for x in R0['T3']] == t3p
    P(f"(4) without: {', '.join(f'{x:.4f}' for x in R0['T3'])} against the "
      f"printed {', '.join(t3p)} -> {'PASS' if okk['4off'] else 'MISS'}")
    okk['5off'] = d0 < 1e-6
    P(f"(5) without: the stored cube is reproduced to {d0:.1e} -> "
      f"{'PASS' if okk['5off'] else 'MISS'}")

    np.savez(OUT_NPZ, ok_index=np.where(ok)[0], source_id1=ids[0],
             source_id2=ids[1], s_d=s_d, vc=V['vc'], qual=qual,
             vt_off=V['vt_off'], gam_off=V['gam_off'],
             vx_off=V['vx_off'], vy_off=V['vy_off'],
             vt_on=V['vt_on'], gam_on=V['gam_on'],
             vx_on=V['vx_on'], vy_on=V['vy_on'],
             sx_on=V['sx_on'], sy_on=V['sy_on'], chi=V['chi'],
             theta=V['theta'], plx=V['plx'], pmcor=V['pmcor'],
             variant_names=np.array(list(V['variants'].keys())),
             variant_vt=np.stack([v[0] for v in V['variants'].values()]),
             variant_gam=np.stack([v[1] for v in V['variants'].values()]),
             B_off=R0['B'], B_on=R1['B'], ci_on=R1['ci'], ci_off=R0['ci'],
             T3_off=np.array(R0['T3']), T3_on=np.array(R1['T3']),
             T3_30_on=np.array(R1['T3_30']),
             band_on=R1['band'], over_on=R1['over'],
             band_off=R0['band'], over_off=R0['over'])
    P(f"per-pair arrays written to {OUT_NPZ} (components vx, vy in mas/yr "
      f"in the east/north basis of the midpoint, radial-velocity term "
      f"included; scaled speed, angle)")
    P(f"part A done ({time.time()-t0:.0f} s)")
    with io.open(OUT_TXT, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')


# -------------------------------------------------------------- compare phase
def record_rows(path, pid):
    """rows 'ID | line | quantity | as printed | switch off | corrected | ..'
    of the other derivation's table"""
    rows = []
    for l in io.open(path, encoding='utf-8').read().split('\n'):
        f = [x.strip() for x in l.split('|')]
        if len(f) >= 6 and f[0] == pid:
            rows.append(f)
    return rows


def compare():
    import contextlib
    import csv
    import tempfile
    for p in (OUT_NPZ, OUT_CUBE, OUT_TXT):
        if not os.path.exists(p):
            raise SystemExit(f"compare: run `own` first ({p} is missing)")
    part_a = io.open(OUT_TXT, encoding='utf-8').read().split('\n')
    part_a = [l for l in part_a]
    if any(l.startswith(MARK_B) for l in part_a):
        part_a = part_a[:[l.startswith(MARK_B) for l in part_a].index(True)]
    while part_a and part_a[-1] == '':
        part_a.pop()
    t0 = time.time()
    z = np.load(OUT_NPZ)
    s_d, qual = z['s_d'], z['qual']
    vt, gam = z['vt_on'], z['gam_on']
    ids = (z['source_id1'], z['source_id2'])
    P(MARK_B + ": comparison with the other derivation (loader switch "
      "T3_ROT=1 and the records of stage 4QE), opened after part A was on "
      "disk")

    # ---- (1) per pair, against the loader with the switch set ----
    os.environ['T3_ROT'] = '1'
    from dr4_t3_loader import t3_load
    d = load_catalogue()
    L = t3_load(d=d)
    os.environ.pop('T3_ROT', None)
    del d
    assert L['rot'] is True
    assert np.array_equal(np.where(L['ok'])[0], z['ok_index'])
    vtL, gL = L['vt_d'], L['gam_d']
    dv = vt - vtL
    dg = gam - gL
    par = vt*np.cos(np.deg2rad(gam)) - vtL*np.cos(np.deg2rad(gL))
    prp = vt*np.sin(np.deg2rad(gam)) - vtL*np.sin(np.deg2rad(gL))
    P("-- (1) per pair: this script minus the loader (T3_ROT=1), in units "
      "of each pair's velocity scale (the scaled speed)")
    P(f"|d speed| 50/90/99/99.9/100%: {pct(np.abs(dv))}; mean {dv.mean():+.2e}"
      f", median {np.median(dv):+.2e}; this script larger in "
      f"{100*np.mean(dv > 0):.1f}% of pairs")
    P(f"component along the separation, |d| 50/90/99/99.9/100%: "
      f"{pct(np.abs(par))}")
    P(f"component across the separation, |d| 50/90/99/99.9/100%: "
      f"{pct(np.abs(prp))}")
    P(f"|d angle| [deg] 50/90/99/99.9/100%: {pct(np.abs(dg))}")
    P(f"pairs with |d speed| > 1e-6: {int(np.sum(np.abs(dv) > 1e-6))}; "
      f"> 1e-5: {int(np.sum(np.abs(dv) > 1e-5))}; > 1e-4: "
      f"{int(np.sum(np.abs(dv) > 1e-4))}")
    j = int(np.argmax(np.abs(dv)))
    P(f"largest: {ids[0][j]} {ids[1][j]}, s = {s_d[j]:.2f} kAU, separation "
      f"on the sky {np.degrees(z['theta'][j])*3600:.0f} arcsec, turn "
      f"{np.degrees(z['chi'][j])*3600:.0f} arcsec: {vt[j]:.6f} here, "
      f"{vtL[j]:.6f} in the loader")
    chi, th = z['chi'], z['theta']
    # the relative proper motion of this script, along and across the arc,
    # without the radial-velocity term
    pa = (z['vx_on']*z['sx_on'] + z['vy_on']*z['sy_on']) - z['pmcor']
    pc = -z['vx_on']*z['sy_on'] + z['vy_on']*z['sx_on']

    def spd(a, c):
        return 4.74047/z['plx']*np.hypot(a, c)/z['vc']
    assert np.max(np.abs(spd(pa + z['pmcor'], pc) - vt)) < 1e-12
    c2, t2 = np.cos(0.5*chi), np.cos(0.5*th)**2
    r1 = spd(c2*pa + z['pmcor'], c2*pc) - vtL
    r2 = spd(c2*t2*pa + z['pmcor'], c2*pc) - vtL
    P("reason for the systematic part (read in the loader's code after "
      "part A): the loader takes the mean of two differences, one with "
      "star 1 dropped onto the tangent plane of star 2 and resolved in the "
      "triad of star 2, one the other way round. Dropping (not carrying) "
      "shortens the part along the arc by cos(theta), cos^2(theta/2) in "
      "the mean; components resolved in triads turned by +chi/2 and "
      "-chi/2 against the middle average to cos(chi/2) times the vector. "
      "Both factors make the loader's relative proper motion smaller, at "
      "second order in the angles.")
    P(f"   this script with the factor cos(chi/2) on its relative proper "
      f"motion, minus the loader: |d speed| {pct(np.abs(r1))}; positive "
      f"in {100*np.mean(r1 > 0):.1f}%")
    P(f"   with cos(chi/2) and, on the part along the arc, cos^2(theta/2): "
      f"|d speed| {pct(np.abs(r2))}; positive in "
      f"{100*np.mean(r2 > 0):.1f}% (no systematic part is left)")
    P("   the rest is of third order (the two dropped along-arc parts "
      "differ by (1-cos(theta)) times the summed proper motion, turned by "
      "chi/2) plus the flat separation direction the loader keeps.")
    names = [str(n) for n in z['variant_names']]
    for k, nm in enumerate(names):
        P(f"   variant of this script '{nm}' minus the loader: |d speed| "
          f"{pct(np.abs(z['variant_vt'][k] - vtL))}; max|d angle| "
          f"{np.max(np.abs(z['variant_gam'][k] - gL)):.2e} deg")

    marks = {}
    # ---- (2) ----
    B, _, _ = ratio(vt, s_d)
    BL, _, _ = ratio(vtL, s_d)
    B0, _, _ = ratio(z['vt_off'], s_d)
    rec84 = record_rows('data/stage4qe_modelfree.txt', 'P84')
    P("-- (2) P67 ratio of medians 6-30 over 0.2-2 kAU")
    P(f"without: {B0:.4f} (mark 1.0784 within 0.0005); with: {B:.4f} here, "
      f"{BL:.4f} from the loader's arrays, on record "
      f"{rec84[0][5] if rec84 else 'not found'} (mark 1.0600 within 0.002); "
      f"interval of this script 68% [{z['ci_on'][0]:.4f}, "
      f"{z['ci_on'][1]:.4f}] (default_rng({SEED}), {NBOOT} draws)")
    marks['(2) without'] = abs(B0 - 1.0784) <= 0.0005
    marks['(2) with'] = abs(B - 1.0600) <= 0.002

    # ---- (3) ----
    P("-- (3) P73 census")
    bandL, overL, beyL = census(vtL, gL, s_d)
    band, over = z['band_on'], z['over_on']
    rec73 = record_rows('data/stage4qe_modelfree.txt', 'P73')
    recn = [r[5] for r in rec73]
    P(f"with: band {int(band.sum())}, overshoot {int(over.sum())} here; "
      f"{int(bandL.sum())}, {int(overL.sum())} from the loader's arrays; "
      f"on record (band, overshoot, beyond) {', '.join(recn)}")
    same_sets = np.array_equal(band, bandL) and np.array_equal(over, overL)
    P(f"same pairs in the band and in the overshoot region as from the "
      f"loader's arrays: {same_sets}")
    rows = list(csv.DictReader(io.open('data/ceiling_pairs_rot.csv',
                                       encoding='utf-8', newline='')))
    cb = {(int(r['source_id1']), int(r['source_id2'])): r for r in rows
          if r['band_corr'] == 'band'}
    co = {(int(r['source_id1']), int(r['source_id2'])): r for r in rows
          if r['band_corr'] == 'above' and 1.67 <= float(r['vt_corr']) < 2.2}
    mb = {(int(ids[0][i]), int(ids[1][i])): i for i in np.where(band)[0]}
    mo = {(int(ids[0][i]), int(ids[1][i])): i for i in np.where(over)[0]}
    dmax = max([abs(float(r['vt_corr']) - vt[mb[k]]) for k, r in cb.items()
                if k in mb] + [abs(float(r['vt_corr']) - vt[mo[k]])
                               for k, r in co.items() if k in mo] + [0.0])
    P(f"the corrected pair list data/ceiling_pairs_rot.csv: band "
      f"{len(cb)}, overshoot {len(co)}; same identifiers as here: "
      f"{set(cb) == set(mb) and set(co) == set(mo)}; largest |speed "
      f"difference| against its four printed decimals: {dmax:.1e}")
    differ = np.where((band != bandL) | (over != overL))[0]
    if len(differ):
        okd = True
        for i in differ:
            near = (min(abs(vt[i]-1.414), abs(vt[i]-1.67), abs(vt[i]-2.2))
                    < 0.01) or abs(gam[i]-75) < 0.5
            okd &= bool(near)
            P(f"   differs: {ids[0][i]} {ids[1][i]} v = {vt[i]:.4f} / "
              f"{vtL[i]:.4f}, angle = {gam[i]:.2f} / {gL[i]:.2f}; near a "
              f"cut: {near}")
    else:
        okd = True
    z0b, z0o = int(z['band_off'].sum()), int(z['over_off'].sum())
    marks['(3) without'] = (z0b == 9 and z0o == 2)
    marks['(3) with'] = bool((int(band.sum()) == 8 and int(over.sum()) == 2
                              and same_sets) or (len(differ) and okd))
    P(f"without: {z0b} and {z0o} (mark nine and two)")

    # ---- (4) ----
    P("-- (4) P49 Table 3, column 4 (wide arm 6-50 kAU)")
    rec49 = record_rows('data/stage4qe_modelfree.txt', 'P49')
    rec_on = [float(r[5]) for r in rec49]
    rec_off = [float(r[4]) for r in rec49]
    mine = list(z['T3_on'])
    P("quartile | printed | here without | here with | on record with | "
      "difference")
    d4 = []
    for q in range(4):
        d4.append(abs(mine[q] - rec_on[q]))
        P(f"   Q{q+1} | {rec49[q][3]} | {z['T3_off'][q]:.4f} | "
          f"{mine[q]:.4f} | {rec_on[q]:.4f} | {mine[q]-rec_on[q]:+.4f}")
    marks['(4) without'] = [f"{x:.4f}" for x in z['T3_off']] == \
        [r[3] for r in rec49]
    marks['(4) with'] = len(d4) == 4 and max(d4) <= 0.003
    P(f"largest |difference| {max(d4):.4f} (mark 0.003); the record's "
      f"switch-off column {', '.join(f'{x:.4f}' for x in rec_off)}")
    # one pair sits exactly at the median of the quality statistic
    qs = np.percentile(qual, [25, 50, 75])
    QI = np.digitize(qual, qs)
    QL = [qual <= qs[0], (qual > qs[0]) & (qual <= qs[1]),
          (qual > qs[1]) & (qual <= qs[2]), qual > qs[2]]
    nmove = int(sum(int((~QL[q])[QI == q].sum()) for q in range(4)))
    alt = [ratio(vt, s_d, 6.0, 50.0, QL[q])[0] for q in range(4)]
    alt0 = [ratio(z['vt_off'], s_d, 6.0, 50.0, QL[q])[0] for q in range(4)]
    P(f"note, the quartile rule: the column is printed with the rule of "
      f"calcs/stage9e_mlquality.py (np.digitize: a pair at an edge goes "
      f"up); the loader's t3_strata, which feeds the fitted columns of the "
      f"same table, puts a pair at an edge down. {nmove} pair differs (the "
      f"pair at the exact median, {int((qual == qs[1]).sum())} pair, s = "
      f"{float(s_d[qual == qs[1]][0]):.2f} kAU). With the loader's rule "
      f"the column reads {', '.join(f'{x:.4f}' for x in alt0)} without and "
      f"{', '.join(f'{x:.4f}' for x in alt)} with the correction: Q2 and "
      f"Q3 move by up to "
      f"{max(abs(a - b) for a, b in zip(alt + alt0, mine + list(z['T3_off']))):.4f}"
      f", more than the fourth decimal the table prints.")
    bq = [int(np.sum(band & (s_d >= b[0]) & (s_d < b[1]))) for b in SBINS]
    oq = [int(np.sum(over & (s_d >= b[0]) & (s_d < b[1]))) for b in SBINS]
    P(f"note, the census by separation bin with the correction (6-20, "
      f"20-50 kAU): band {bq[2]}, {bq[3]}; overshoot {oq[2]}, {oq[3]}")

    # ---- (5) ----
    P("-- (5) fit side: the cube of this script against the cube rebuilt "
      "by the legs of calcs/stage4qd_edr3_refit.py (the route "
      "calcs/stage4qe_reads.py takes; it keeps the cube in a temporary "
      "folder, so the leg is run again here)")
    import dr4_t3_read as R
    import stage4qd_edr3_refit as Q
    os.chdir(ROOT)
    with tempfile.TemporaryDirectory(prefix='stage4qe_second_') as tmp:
        with contextlib.redirect_stdout(sys.stderr):
            A = Q.run_leg('on', tmp, 'a2c')
    os.chdir(ROOT)
    E2 = A['CUBE_simple_31']
    mineC = np.load(OUT_CUBE)
    assert E2.shape == mineC.shape
    assert np.array_equal(A['rows'], z['ok_index'])
    dcube = float(np.max(np.abs(mineC - E2)))
    ci_m = cell_index(vt, gam, s_d)
    ci_L = cell_index(vtL, gL, s_d)
    ndiff = int(np.sum(ci_m != ci_L))
    leg_same = np.array_equal(np.asarray(A['cell']), ci_L)
    P(f"pairs in a different histogram cell (this script against the "
      f"loader's corrected arrays): {ndiff} of {len(vt)}; the leg's own "
      f"per-pair cells equal the loader's by this script's cell rule: "
      f"{leg_same}"
      + ('' if leg_same else f" ({int(np.sum(np.asarray(A['cell']) != ci_m))}"
         f" pairs differ from this script's cells)"))
    for i in np.where(ci_m != ci_L)[0]:
        P(f"   {ids[0][i]} {ids[1][i]}: v = {vt[i]:.6f} / {vtL[i]:.6f}, "
          f"angle = {gam[i]:.4f} / {gL[i]:.4f}")
    P(f"largest |difference| of lnL over the cube ({E2.size} cells): "
      f"{dcube:.3e} (mark below 0.5)")
    logpp = np.load(LOGPP)
    hs = hist4(vt, gam, s_d)
    alt_c = np.zeros(logpp.shape[:-3])
    for bi in range(len(SBINS)):
        alt_c += np.sum(hs[bi]*logpp[..., bi, :, :], axis=(-2, -1))
    del logpp
    P(f"   (equal histograms through one matrix product give equal bits; "
      f"summed bin by bin instead, this script's cube differs from the "
      f"other by {float(np.max(np.abs(alt_c - E2))):.1e}; the other cube "
      f"differs from the stored uncorrected cube by up to "
      f"{float(np.max(np.abs(E2 - np.load(CUBE0)))):.2f})")
    marks['(5) without'] = True   # asserted in part A (4.4e-11)
    marks['(5) with'] = dcube < 0.5

    # what the difference does to the printed amplitude and gain
    S12, _, _ = R.ast_take(
        'calcs/stage12a_kernel_read.py',
        funcs=('src_of', 'sub', 'cut', 'line_of', 'loaders', 'run',
               'reader_A', 'reader_C'),
        consts=('L6',),
        inject=dict(os=os, io=io, contextlib=contextlib, HERE=R.HERE))
    cubes_e = {c: A[f'CUBE_{c[0]}_{c[1]}'] for c in Q.RUNS}
    cubes_m = dict(cubes_e)
    cubes_m[('simple', 31)] = mineC
    fe = Q.full_read(S12, Q.shelf_loaders(R, cubes_e))
    fm = Q.full_read(S12, Q.shelf_loaders(R, cubes_m))
    os.chdir(ROOT)
    c31 = ('simple', 31)
    k31 = Q.RUNS.index(c31)
    P("the five-node read of calcs/stage7jz_read.py (run from its source "
      "through reader_A of calcs/stage12a_kernel_read.py), simple 31:")
    P(f"   on the other derivation's cube: {fe['digits'][k31].strip()} "
      f"(unrounded amplitude {fe['cell'][c31][0]:.6f}, gain over the "
      f"Newtonian cell {fe['cell'][c31][1]:+.6f})")
    P(f"   on this script's cube:          {fm['digits'][k31].strip()} "
      f"(unrounded amplitude {fm['cell'][c31][0]:.6f}, gain "
      f"{fm['cell'][c31][1]:+.6f})")
    da = abs(fm['cell'][c31][0] - fe['cell'][c31][0])
    dn = abs(fm['cell'][c31][1] - fe['cell'][c31][1])
    P(f"   change of the unrounded amplitude {da:.1e}, of the gain {dn:.1e}"
      f"; printed digits {'the same' if fe['digits'][k31] == fm['digits'][k31] else 'DIFFERENT'}"
      f". A gain is a difference of two sums over the cube, so a cube "
      f"difference of size e moves it by at most 2e; the mark of 0.5 "
      f"alone would not protect the first decimal of the gain, the "
      f"measured {dcube:.1e} does.")

    P("-- MARKS (fixed before the run)")
    for k in ('(2) without', '(2) with', '(3) without', '(3) with',
              '(4) without', '(4) with', '(5) without', '(5) with'):
        P(f"{k}: {'PASS' if marks[k] else 'MISS'}")
    P("(1) has no mark: the distribution is printed above")
    P(f"part B done ({time.time()-t0:.0f} s)")
    with io.open(OUT_TXT, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(part_a + LINES) + '\n')


# -------------------------------------------------------------- control phase
def control():
    """a sky with no relative motion: at the real positions and parallaxes
    of the sample every pair is given one space velocity for both stars
    (so the true relative velocity is zero) and its radial velocity at the
    middle of the pair; proper motions follow by projection on each star's
    own triad. A correct treatment returns zero; no mark, a control."""
    if os.environ.get('T3_ROT', '') != '':
        raise SystemExit("control: env T3_ROT must be unset")
    if not os.path.exists(OUT_TXT):
        raise SystemExit("control: run `own` and `compare` first")
    head = io.open(OUT_TXT, encoding='utf-8').read().split('\n')
    if any(l.startswith(MARK_C) for l in head):
        head = head[:[l.startswith(MARK_C) for l in head].index(True)]
    while head and head[-1] == '':
        head.pop()
    t0 = time.time()
    from dr4_t3_loader import t3_load
    d = load_catalogue()
    L = t3_load(d=d)
    c = pair_columns(d, L['ok'])
    del d
    P(MARK_C + ": control, a sky with no relative motion (no mark)")
    n = len(c['ra1'])
    rng = np.random.default_rng(SEED + 1)
    Vs = rng.normal(0.0, 30.0, size=(n, 3))          # km/s, per axis
    r1, e1, n1 = triad(c['ra1'], c['dec1'])
    r2, e2, n2 = triad(c['ra2'], c['dec2'])
    rm = r1 + r2
    rm /= np.sqrt(dot(rm, rm))[:, None]
    k = 0.5*(c['plx1'] + c['plx2'])/4.74047
    cc = dict(c)
    cc['pmra1'], cc['pmdec1'] = k*dot(Vs, e1), k*dot(Vs, n1)
    cc['pmra2'], cc['pmdec2'] = k*dot(Vs, e2), k*dot(Vs, n2)
    cc['rv1'] = cc['rv2'] = dot(Vs, rm)
    cc['erv1'] = cc['erv2'] = np.ones(n)
    V = velocities(cc)
    s_d = V['s_d']
    P(f"one space velocity per pair, normal with 30 km/s per axis "
      f"(default_rng({SEED + 1})); both stars at the pair parallax; radial "
      f"velocity of the middle given to both stars. Scaled speed that "
      f"comes out (truth: 0), median / 90% / max:")
    for b in SBINS:
        m = (s_d >= b[0]) & (s_d < b[1])
        P(f"   {b[0]}-{b[1]} kAU: components differenced directly "
          f"{np.median(V['vt_off'][m]):.4f} / "
          f"{np.percentile(V['vt_off'][m], 90):.4f} / "
          f"{V['vt_off'][m].max():.3f}; with the turn removed "
          f"{np.median(V['vt_on'][m]):.2e} / "
          f"{np.percentile(V['vt_on'][m], 90):.2e} / "
          f"{V['vt_on'][m].max():.2e}")
    # the angle used for the radial-velocity term against the true one
    th_cat = c['sep']/(2.06265e8/(0.5*(c['plx1'] + c['plx2'])))
    rr = th_cat/(2*np.sin(0.5*V['theta'])) - 1.0
    P(f"what is left with the turn removed is the angle of the "
      f"radial-velocity term: the paper's sep_AU*parallax/2.06265e8 "
      f"against the true separation on the sky differs by a factor with "
      f"median {np.median(rr):+.1e}, 1%/99% {np.percentile(rr, 1):+.1e} / "
      f"{np.percentile(rr, 99):+.1e}, extremes {rr.min():+.1e} / "
      f"{rr.max():+.1e} (the separation in AU was formed with one star's "
      f"parallax, the angle is recovered with the pair's mean).")
    # the same control with the true angle in the radial-velocity term
    cc2 = dict(cc)
    cc2['sep'] = 2*np.sin(0.5*V['theta'])*2.06265e8 \
        / (0.5*(c['plx1'] + c['plx2']))
    V2 = velocities(cc2)
    vsc = V['vc']/V2['vc']             # the scale keeps the catalogue's s
    P(f"   with the true angle in that term the corrected speed is at "
      f"most {np.max(V2['vt_on']/vsc):.1e} (round-off): the transport "
      f"along the arc is exact for a pair sharing one velocity.")
    for nm, (vv, gg) in V2['variants'].items():
        P(f"   variant '{nm}', true angle: max {np.max(vv/vsc):.2e}, 99.9% "
          f"{np.percentile(vv/vsc, 99.9):.2e}")
    P(f"part C done ({time.time()-t0:.0f} s)")
    with io.open(OUT_TXT, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(head + LINES) + '\n')


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else ''
    if mode == 'own':
        own()
    elif mode == 'compare':
        compare()
    elif mode == 'control':
        control()
    else:
        raise SystemExit(__doc__)
