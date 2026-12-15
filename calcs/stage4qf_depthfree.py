"""
STAGE 4QF, Part B (plan: calcs/stage4qf_spec.md, Part B, lines fixed there):
the component of the pair velocity that is free of the depth term.
EDR3 catalogue only (data/edr3_binaries.fits.gz), the 14,071 pairs of Paper 1.
CPU only. No DR4 table is read.

Two invocations, run from the repo root:
  py -X utf8 calcs/stage4qf_depthfree.py forecast
      identity checks; the systemic direction; isotropy of the close pairs;
      D_inj (the depth term injected into the close-pair template with the
      wide pairs' own geometry, the method of calcs/stage4qc_geometry.py);
      the bootstrap error of D from the sample size alone (close-pair
      template resampled at the wide bin's size). Reads no component of the
      wide pairs' relative velocity. Writes data/stage4qf_depthfree_forecast.txt
      and stops.
  py -X utf8 calcs/stage4qf_depthfree.py read
      refuses to run without the forecast file. R_par, R_perp, D on the real
      pairs with a paired bootstrap (2,000 draws, seed 12), the same on the
      pairs with a usable radial velocity, per-bin medians, and the plan's
      lines applied mechanically. Writes data/stage4qf_depthfree.txt.

Neither invocation overwrites an existing output file.
"""
import datetime
import os
import re
import sys
import time

import numpy as np
from scipy.special import beta as Bfun  # noqa: F401  (kept for parity with 4QC)

for _k in ('T3_SRC', 'T3_VEL', 'T3_PULLDIR', 'T3_PLX'):
    if _k in os.environ:
        sys.exit(f"stage 4QF part B is EDR3 only: unset {_k} and run again")

MODE = sys.argv[1] if len(sys.argv) > 1 else ''
if MODE not in ('forecast', 'read'):
    sys.exit("usage: py -X utf8 calcs/stage4qf_depthfree.py forecast|read")

OUT_F = 'data/stage4qf_depthfree_forecast.txt'
OUT_R = 'data/stage4qf_depthfree.txt'
OUT = OUT_F if MODE == 'forecast' else OUT_R
if os.path.exists(OUT):
    sys.exit(f"{OUT} exists; this script never overwrites a stored output")
if MODE == 'read' and not os.path.exists(OUT_F):
    sys.exit(f"read refuses to run: the forecast file {OUT_F} does not exist")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from astropy.io import fits  # noqa: E402
import dr4_t3_loader as LDR  # noqa: E402

# settings of stage 4QC (calcs/stage4qc_geometry.py L52-55, L361-362)
V0_CEIL, CS_CEIL = 2.106, 2.0
K = 400
NREP = 200
BETA0, RMAX0 = 1.6, 200.0
SETTINGS = [(1.6, 200.0), (1.6, 100.0), (1.6, 300.0), (2.5, 100.0),
            (2.5, 300.0)]
NB = 2000
CLOSE = (0.2, 2.0)
WIDE = (6.0, 30.0)
FILL = 1e19
lines = []
T0 = time.time()


def out(s=''):
    print(s, flush=True)
    lines.append(s)


def load(d, rot):
    """t3_load with T3_ROT set or unset (as calcs/stage4qc_geometry.py)"""
    old = os.environ.get('T3_ROT')
    if rot:
        os.environ['T3_ROT'] = '1'
    else:
        os.environ.pop('T3_ROT', None)
    try:
        return LDR.t3_load('edr3', 'scale:1', d=d)
    finally:
        if old is None:
            os.environ.pop('T3_ROT', None)
        else:
            os.environ['T3_ROT'] = old


def triad(ra, de):
    """east (p) and north (q) unit vectors at (ra, dec) [deg]; same
    expressions as dr4_t3_loader._triad_turn"""
    a, b = np.deg2rad(ra), np.deg2rad(de)
    p = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], 1)
    q = np.stack([-np.sin(b)*np.cos(a), -np.sin(b)*np.sin(a), np.cos(b)], 1)
    return p, q


def sample_zeta(inc_min, k, beta, rng):
    """copied verbatim from calcs/stage4qc_geometry.py L155-172:
    zeta = cot(inc) >= 0, p(inc) ~ sin(inc)^beta on (inc_min, pi/2]."""
    n = inc_min.size
    res = np.empty((n, k))
    todo = np.ones((n, k), bool)
    lo = np.broadcast_to(inc_min[:, None], (n, k))
    while todo.any():
        nt = int(todo.sum())
        l_ = lo[todo]
        inc = l_ + (0.5*np.pi - l_)*rng.random(nt)
        acc = rng.random(nt) < np.sin(inc)**beta
        idx = np.flatnonzero(todo)[acc]
        res.flat[idx] = 1.0/np.tan(inc[acc])
        todo.flat[idx] = False
    return res


stamp = datetime.datetime.now(datetime.timezone.utc).strftime(
    '%Y-%m-%d %H:%M:%S UTC')
d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
L0 = load(d, False)
L1 = load(d, True)
ok = L1['ok']
assert np.array_equal(ok, L0['ok']) and L1['rot'] is True
f8all = lambda k_: np.asarray(d[k_], dtype=np.float64)  # noqa: E731
cn = list(d.columns.names)
rvcol = [n for n in ('radial_velocity1', 'dr2_radial_velocity1', 'rv1')
         if n in cn][0]


# ---------------------------------------------------------------- own path
def own(rot):
    """own code path for the relative velocity (all rows, mas/yr), the
    loader's expressions written out; returns per kept pair: vx, vy, the
    systemic proper motion (ax, ay) in the same frame, the separation unit
    vector (sux, suy), plx, s [kAU], Mtot, v_c."""
    plx1, plx2 = f8all('parallax1'), f8all('parallax2')
    plx = 0.5*(plx1 + plx2)
    pa1, pd1 = f8all('pmra1'), f8all('pmdec1')
    pa2, pd2 = f8all('pmra2'), f8all('pmdec2')
    ra1, de1, ra2, de2 = (f8all('ra1'), f8all('dec1'), f8all('ra2'),
                          f8all('dec2'))
    G1m, G2m = f8all('phot_g_mean_mag1'), f8all('phot_g_mean_mag2')
    MG1 = G1m + 5*np.log10(np.maximum(plx1, 1e-6)) - 10
    MG2 = G2m + 5*np.log10(np.maximum(plx2, 1e-6)) - 10
    sep = f8all('sep_AU')
    dec_m = np.deg2rad(0.5*(de1 + de2))
    dra = (ra2 - ra1 + 180.0) % 360.0 - 180.0
    sx, sy = dra*np.cos(dec_m), de2 - de1
    sn = np.maximum(np.hypot(sx, sy), 1e-12)
    sux, suy = sx/sn, sy/sn
    r1 = f8all(rvcol)
    r2 = f8all(rvcol[:-1] + '2')
    ecol = rvcol.replace('velocity', 'velocity_error')
    try:
        er1, er2 = f8all(ecol), f8all(ecol[:-1] + '2')
    except KeyError:
        er1 = np.full(r1.size, 2.0); er2 = np.full(r2.size, 2.0)
    h1, h2 = np.isfinite(r1), np.isfinite(r2)
    w1 = np.where(h1, 1.0/np.maximum(er1, 0.5)**2, 0.0)
    w2 = np.where(h2, 1.0/np.maximum(er2, 0.5)**2, 0.0)
    rvs = (np.where(h1, r1, 0.0)*w1 + np.where(h2, r2, 0.0)*w2) \
        / np.maximum(w1 + w2, 1e-12)
    th = sep/(2.06265e8/plx)
    pmcor = rvs*th*plx/4.74047
    p1, q1 = triad(ra1, de1)
    p2, q2 = triad(ra2, de2)
    V1 = pa1[:, None]*p1 + pd1[:, None]*q1
    V2 = pa2[:, None]*p2 + pd2[:, None]*q2
    if rot:
        # star 1 carried into star 2's axes and star 2 into star 1's; the
        # loader's difference is the mean of the two differences
        a1in2, d1in2 = np.sum(V1*p2, 1), np.sum(V1*q2, 1)
        a2in1, d2in1 = np.sum(V2*p1, 1), np.sum(V2*q1, 1)
        spx = 0.5*((a1in2 - pa1) + (pa2 - a2in1))
        spy = 0.5*((d1in2 - pd1) + (pd2 - d2in1))
        vx = pa2 - pa1 - spx + pmcor*sux
        vy = pd2 - pd1 - spy + pmcor*suy
        # systemic: the mean of the two stars in the same two frames
        ax = 0.5*(0.5*(pa2 + a1in2) + 0.5*(a2in1 + pa1))
        ay = 0.5*(0.5*(pd2 + d1in2) + 0.5*(d2in1 + pd1))
    else:
        vx = pa2 - pa1 + pmcor*sux
        vy = pd2 - pd1 + pmcor*suy
        ax, ay = 0.5*(pa1 + pa2), 0.5*(pd1 + pd2)
    us1 = np.isfinite(r1) & (np.abs(r1) < FILL)
    us2 = np.isfinite(r2) & (np.abs(r2) < FILL)
    k = ok
    s = sep[k]/1e3
    M = np.interp(MG1[k], LDR.MG_T, LDR.MS_T) + np.interp(MG2[k], LDR.MG_T,
                                                         LDR.MS_T)
    vc = 0.9417*np.sqrt(M/s)
    return dict(vx=vx[k], vy=vy[k], ax=ax[k], ay=ay[k], sux=sux[k],
                suy=suy[k], plx=plx[k], s=s, M=M, vc=vc, th=th[k],
                hasrv=(us1 | us2)[k], rvsys_raw=(r1[k], r2[k], er1[k],
                                                 er2[k], us1[k], us2[k]),
                pa=(pa1[k], pa2[k]), pd=(pd1[k], pd2[k]),
                nfill=int(((np.abs(r1) >= FILL) & np.isfinite(r1))[k].sum()
                          + ((np.abs(r2) >= FILL) & np.isfinite(r2))[k].sum()),
                nnan=int((~np.isfinite(r1))[k].sum()
                         + (~np.isfinite(r2))[k].sum()))


O0, O1 = own(False), own(True)
s = O1['s']
CL = (s >= CLOSE[0]) & (s < CLOSE[1])
WD = (s >= WIDE[0]) & (s < WIDE[1])

out("STAGE 4QF PART B: the component of the pair velocity that is free of the "
    "depth term")
out(f"(plan calcs/stage4qf_spec.md, Part B). Invocation: {MODE}. Run {stamp}. "
    "EDR3 catalogue only; no DR4 table read.")
out("")
out("DEFINITIONS (enough to recompute R_par and R_perp from the loader's "
    "arrays)")
out("- Pairs: the 14,071 kept pairs of Paper 1, mask t3_load('edr3', "
    "'scale:1')['ok'] of calcs/dr4_t3_loader.py.")
out("  close = projected separation s_d in [0.2, 2) kAU; wide = [6, 30) kAU "
    "(t3_load()['s_d'], kAU).")
out("- Relative velocity (star 2 minus star 1), mas/yr, as in "
    "dr4_t3_loader._arrays with T3_ROT=1:")
out("  vx = pmra2 - pmra1 - spx + pmcor*sux,  vy = pmdec2 - pmdec1 - spy + "
    "pmcor*suy,")
out("  (spx, spy) = dr4_t3_loader._triad_turn(d, d) = the mean of [star 1 "
    "carried into star 2's east/north axes] and")
out("  [star 2 carried into star 1's], i.e. the difference is the mean of the "
    "difference taken in star 2's axes and in star 1's;")
out("  pmcor = rvs*theta*plx/4.74047 along the separation unit vector (sux, "
    "suy) (the radial-velocity term; rvs = error-weighted")
out(f"  mean of the catalogue columns {rvcol[:-1]}1/2, as in the loader; "
    "where no star has one the term is zero).")
out("  These arrays are internal to _arrays() (vx_, vy_) and are NOT returned "
    "by t3_load(); this script rebuilds them and checks")
out("  its scaled speed against t3_load()['vt_d'] to 1e-12.")
out("- Systemic proper motion (ax, ay): the mean of the two stars' proper "
    "motions expressed in the same two frames:")
out("  ax = 0.5*[0.5*(pmra2 + V1.p2) + 0.5*(V2.p1 + pmra1)], ay likewise with "
    "q (Vi = star i's proper motion as a 3-vector,")
out("  p/q = east/north unit vectors at the other star). u_hat = (ax, ay)/|(ax,"
    " ay)|; perp_hat = (-u_y, u_x) (u_hat turned by 90 deg;")
out("  its sign does not matter, only absolute values enter). Components are "
    "in (east, north) = (pmra, pmdec) order.")
out("- Components: v_par = vx*u_x + vy*u_y, v_perp = -vx*u_y + vy*u_x (mas/yr)."
    " Scaled as in Paper 1: x_scaled =")
out("  (4.74047/plx * x) / (0.9417*sqrt(Mtot/s_d)), plx = mean of parallax1, "
    "parallax2 (catalogue), Mtot = t3_load()['Mtot_d'],")
out("  s_d in kAU. So hypot(par, perp) scaled = t3_load()['vt_d'] (checked).")
out("- R_par = median|par_scaled|(wide) / median|par_scaled|(close); R_perp "
    "likewise; D = R_par - R_perp.")
out("- Usable radial velocity (subset): either star with a finite catalogue "
    f"value of |RV| < {FILL:.0e} (fill value 1e20 = missing), as stage 4QC.")
out("- Loader names: function dr4_t3_loader.t3_load (and _arrays inside it); "
    "returned arrays: ok, s_d (separation, kAU),")
out("  Mtot_d, vt_d (scaled speed), sig_S; the catalogue columns pmra1, "
    "pmdec1, pmra2, pmdec2 (proper motions), parallax1,")
out("  parallax2 (parallax), ra1, dec1, ra2, dec2; scale velocity v_c = "
    "0.9417*sqrt(Mtot_d/s_d) km/s; the corrected components")
out("  vx_, vy_ and the radial-velocity weights are local to _arrays(); no "
    "radial-velocity flag is returned by the loader.")
out(f"- Radial-velocity column used: {rvcol[:-1]}1/2; over the kept pairs "
    f"{O1['nfill']} star values carry the fill 1e20 and {O1['nnan']} are NaN.")
out("")

# ---------------------------------------------------------------- identity
out("(1) IDENTITY")
ID_OK = True
for nm, O, L, mark in (('T3_ROT unset', O0, L0, '1.0784'),
                       ('T3_ROT = 1', O1, L1, '1.0600')):
    f = 4.74047/O['plx']/O['vc']
    vt = f*np.hypot(O['vx'], O['vy'])
    dv = float(np.max(np.abs(vt - L['vt_d'])))
    dm = float(np.max(np.abs(O['M'] - L['Mtot_d'])))
    r = float(np.median(vt[WD])/np.median(vt[CL]))
    good = dv <= 1e-12 and dm == 0.0 and f"{r:.4f}" == mark
    ID_OK &= good
    out(f"  {nm}: largest |own scaled speed - loader vt_d| {dv:.1e} (mark "
        f"1e-12); |Mtot - Mtot_d| {dm:.1e}; ratio of medians 6-30/0.2-2 kAU "
        f"{r:.4f} (mark {mark}) -> {'PASS' if good else 'FAIL'}")
    assert good, "identity failed"

# ---------------------------------------------------------------- split
F = 4.74047/O1['plx']/O1['vc']
amod = np.hypot(O1['ax'], O1['ay'])
ux, uy = O1['ax']/amod, O1['ay']/amod
PAR = F*(O1['vx']*ux + O1['vy']*uy)
PER = F*(-O1['vx']*uy + O1['vy']*ux)
if MODE == 'forecast':
    # the forecast reads no component of the wide pairs
    PAR = np.where(CL, PAR, np.nan)
    PER = np.where(CL, PER, np.nan)
chk = CL if MODE == 'forecast' else np.ones(s.size, bool)
dsp = float(np.max(np.abs(np.hypot(PAR[chk], PER[chk]) - L1['vt_d'][chk])))
out(f"  split: largest |hypot(par, perp) - vt_d| over the "
    f"{'close' if MODE == 'forecast' else 'kept'} pairs {dsp:.1e} (mark 1e-12)"
    f" -> {'PASS' if dsp <= 1e-12 else 'FAIL'}")
assert dsp <= 1e-12
mu_plain = 0.5*np.hypot(O1['pa'][0] + O1['pa'][1], O1['pd'][0] + O1['pd'][1])
out(f"  systemic: median |common-frame mean| {np.median(amod):.3f} mas/yr; "
    f"largest relative difference from the plain mean (4QC's mu) "
    f"{np.max(np.abs(amod/mu_plain - 1)):.1e}")
out(f"  pairs: close {int(CL.sum())}, wide {int(WD.sum())}; with a usable "
    f"radial velocity: close {int((CL & O1['hasrv']).sum())}, wide "
    f"{int((WD & O1['hasrv']).sum())}")


def boot_ratio_pair(a, b, rng, n=NB):
    """paired bootstrap of median(a)/median(b) over the same pairs"""
    idx = rng.integers(0, a.size, (n, a.size))
    return np.median(a[idx], 1)/np.median(b[idx], 1)


def pct(x, q=(2.5, 16, 84, 97.5)):
    return np.percentile(x, q)


# ---------------------------------------------------------------- isotropy
out("")
out("(3) ISOTROPY OF THE CLOSE PAIRS (0.2-2 kAU), paired bootstrap 2,000, "
    "seed 2")
rng2 = np.random.default_rng(2)
aP, aQ = np.abs(PAR[CL]), np.abs(PER[CL])
ri = boot_ratio_pair(aP, aQ, rng2)
q = pct(ri)
out(f"  median |par| {np.median(aP):.4f}, median |perp| {np.median(aQ):.4f}, "
    f"ratio {np.median(aP)/np.median(aQ):.4f} (68% {q[1]:.4f}-{q[2]:.4f}; 95% "
    f"{q[0]:.4f}-{q[3]:.4f})")

if MODE == 'forecast':
    # ------------------------------------------------------------ injection
    out("")
    out("(4) D_inj: the depth term injected into the close-pair template "
        "(method of calcs/stage4qc_geometry.py, Part 2)")
    out("  template: the signed scaled (par, perp) of the close pairs, each "
        "with an independent random sign; for every wide pair")
    out(f"  (6-30 kAU) K = {K} template draws; depth term -zeta*kappa added "
        "along u_hat with a random sign (zeta symmetric),")
    out("  zeta = cot(inc), p(inc) ~ sin(inc)^beta truncated at the 3-D "
        "separation r_max (sample_zeta copied verbatim from 4QC);")
    out("  kappa = (4.74047/plx*mu)*theta/v_c with 4QC's expressions (mu = "
        "0.5*hypot(pmra1+pmra2, pmdec1+pmdec2), theta =")
    out("  sep_AU*plx/2.06265e8); case 'both' adds, for wide pairs without a "
        "usable RV, rv*theta/v_c along the separation unit")
    out("  vector (its own angle to u_hat), rv drawn from the pool of usable "
        "systemic RVs (4QC's weighted mean); draws above")
    out(f"  the selection ceiling ({V0_CEIL}/sqrt(s) + {CS_CEIL}*sig_S)/v_c on "
        "the full speed dropped (as 4QC).")
    out(f"  R_par(inj) = median|par| of kept draws / median|par| of the "
        f"template; likewise perp; D per repetition, {NREP} repetitions.")
    f8 = lambda k_: f8all(k_)[ok]  # noqa: E731
    plx = 0.5*(f8('parallax1') + f8('parallax2'))
    mu = 0.5*np.hypot(f8('pmra1') + f8('pmra2'), f8('pmdec1') + f8('pmdec2'))
    theta = f8('sep_AU')*plx/2.06265e8
    vc = 0.9417*np.sqrt(L1['Mtot_d']/L1['s_d'])
    kgeo = (4.74047/plx*mu)*theta/vc
    r1, r2, e1, e2, us1, us2 = O1['rvsys_raw']
    hasrv = us1 | us2
    w1 = np.where(us1, 1.0/np.maximum(np.where(us1, e1, 1.0), 0.5)**2, 0.0)
    w2 = np.where(us2, 1.0/np.maximum(np.where(us2, e2, 1.0), 0.5)**2, 0.0)
    rvsys = (np.where(us1, r1, 0.0)*w1 + np.where(us2, r2, 0.0)*w2) \
        / np.maximum(w1 + w2, 1e-300)
    rvpool = rvsys[hasrv]
    ceil_u = (V0_CEIL/np.sqrt(s) + CS_CEIL*L1['sig_S'])/vc
    # angle of the separation unit vector to u_hat (geometry only)
    cpsi = O1['sux']*ux + O1['suy']*uy
    spsi = -O1['sux']*uy + O1['suy']*ux

    def make_inject(tmask, wmask):
        tp, tq = PAR[tmask], PER[tmask]
        mp, mq = float(np.median(np.abs(tp))), float(np.median(np.abs(tq)))
        wi = np.flatnonzero(wmask)
        kg, th_, vc_, cu = kgeo[wi], theta[wi], vc[wi], ceil_u[wi]
        s_i, nrv = s[wi], ~hasrv[wi]
        cp, sp = cpsi[wi], spsi[wi]
        N = wi.size

        def inject(depth, rv, beta, rmax, rng, ceiling=True):
            j = rng.integers(0, tp.size, (N, K))
            sg1 = rng.integers(0, 2, (N, K))*2 - 1
            sg2 = rng.integers(0, 2, (N, K))*2 - 1
            vp = tp[j]*sg1
            vq = tq[j]*sg2
            if depth:
                imin = np.arcsin(np.minimum(s_i/rmax, 1.0))
                z = sample_zeta(imin, K, beta, rng)*kg[:, None]
                sg3 = rng.integers(0, 2, (N, K))*2 - 1
                vp = vp - z*sg3
            if rv:
                nr = int(nrv.sum())
                rvd = rvpool[rng.integers(0, rvpool.size, (nr, K))]
                c_ = rvd*(th_[nrv]/vc_[nrv])[:, None]
                vp[nrv] += c_*cp[nrv][:, None]
                vq[nrv] += c_*sp[nrv][:, None]
            keep = np.hypot(vp, vq) <= cu[:, None] if ceiling else \
                np.ones(vp.shape, bool)
            Rp = float(np.median(np.abs(vp[keep])))/mp
            Rq = float(np.median(np.abs(vq[keep])))/mq
            return Rp, Rq, Rp - Rq, 1.0 - float(keep.mean())

        def run(depth, rv, beta=BETA0, rmax=RMAX0, seed=6, ceiling=True):
            rng = np.random.default_rng(seed)
            return np.array([inject(depth, rv, beta, rmax, rng, ceiling)
                             for _ in range(NREP)])
        return run, N

    run, NW = make_inject(CL, WD)
    t1 = time.time()
    Roff = run(False, False, seed=5)
    Roff_nc = run(False, False, seed=5, ceiling=False)
    off_ok = True
    for lab, R in (('ceiling on (4QC method)', Roff),
                   ('ceiling off', Roff_nc)):
        Dm, Ds = float(np.median(R[:, 2])), float(np.std(R[:, 2]))
        g = abs(Dm) <= 2*Ds
        off_ok &= g
        out(f"  injection off, {lab}: R_par {np.median(R[:, 0]):.4f}, R_perp "
            f"{np.median(R[:, 1]):.4f}, D {Dm:+.4f} (Monte Carlo sd of one "
            f"repetition {Ds:.4f}; mark |D| <= 2 sd) -> "
            f"{'PASS' if g else 'FAIL'}")
    out(f"    ({time.time() - t1:.0f} s)")
    res = {}
    out("  setting (beta, r_max kAU) | case        | R_par   R_perp  D "
        "(16% / 50% / 84% over repetitions) | dropped")
    for bt, rmx in SETTINGS:
        for case, dp_, rv_ in (('depth only', True, False),
                               ('both', True, True)):
            t1 = time.time()
            R = run(dp_, rv_, beta=bt, rmax=rmx,
                    seed=6 if (bt, rmx) == (BETA0, RMAX0) else 7)
            p = np.percentile(R[:, 2], [16, 50, 84])
            res[(bt, rmx, case)] = float(p[1])
            out(f"  ({bt}, {rmx:.0f}){' ':16s}| {case:11s} | "
                f"{np.median(R[:, 0]):.4f}  {np.median(R[:, 1]):.4f}  "
                f"{p[0]:+.4f} / {p[1]:+.4f} / {p[2]:+.4f}            | "
                f"{np.median(R[:, 3]):.4f}   ({time.time() - t1:.0f} s)")
    DINJ = res[(BETA0, RMAX0, 'both')]
    out(f"  PRIMARY D_inj (declared here, before the read: case 'both', the "
        f"main setting of 4QC, beta {BETA0}, r_max {RMAX0:.0f}) = {DINJ:.4f}")

    # subset with a usable radial velocity: depth only
    runS, NWS = make_inject(CL & O1['hasrv'], WD & O1['hasrv'])
    RS = runS(True, False, seed=9)
    DINJ_S = float(np.median(RS[:, 2]))
    out(f"  subset with a usable RV (template = close pairs with RV, wide "
        f"pairs with RV, {NWS}), depth only, beta {BETA0}, r_max "
        f"{RMAX0:.0f}: D_inj = {DINJ_S:.4f} (description)")

    # ------------------------------------------------------------ power
    out("")
    out(f"(5) BOOTSTRAP ERROR OF D FROM THE SAMPLE SIZE ALONE: pseudo-wide = "
        f"close template resampled at the wide size ({NW}),")
    out(f"    close = close template resampled at its own size "
        f"({int(CL.sum())}); {NB} draws, seed 8; no wide component read.")
    rng8 = np.random.default_rng(8)

    def sigmaD(tmask, nw, rng):
        aP_, aQ_ = np.abs(PAR[tmask]), np.abs(PER[tmask])
        n = aP_.size
        Ds = np.empty(NB)
        for b in range(NB):
            iw = rng.integers(0, n, nw)
            ic = rng.integers(0, n, n)
            Ds[b] = (np.median(aP_[iw])/np.median(aP_[ic])
                     - np.median(aQ_[iw])/np.median(aQ_[ic]))
        return float(np.std(Ds)), pct(Ds)
    SD, qd = sigmaD(CL, NW, rng8)
    SD_S, qds = sigmaD(CL & O1['hasrv'], NWS, rng8)
    out(f"  sigma_D = {SD:.4f} (95% of the null spread {qd[0]:+.4f} to "
        f"{qd[3]:+.4f}); 1.5*sigma_D = {1.5*SD:.4f}")
    out(f"  subset with a usable RV: sigma_D = {SD_S:.4f} (description)")
    PL = DINJ < 1.5*SD
    out("")
    out(f"POWER-LIMITED condition (plan): D_inj {DINJ:.4f} < 1.5*sigma_D "
        f"{1.5*SD:.4f} ? -> {'YES: POWER-LIMITED' if PL else 'NO'}")
    out(f"MACHINE: DINJ={DINJ:.6f} SIGMAD={SD:.6f} POWERLIMITED={int(PL)} "
        f"DINJ_RV={DINJ_S:.6f} SIGMAD_RV={SD_S:.6f}")
    out(f"checks: identity PASS, split PASS, injection off "
        f"{'PASS' if off_ok else 'FAIL'}")
    out(f"runtime {time.time() - T0:.0f} s. The forecast stops here; the "
        "wide-pair statistic is read by the invocation 'read'.")
else:
    ftxt = open(OUT_F, encoding='utf-8').read()
    m = re.search(r"^MACHINE: DINJ=(\S+) SIGMAD=(\S+) POWERLIMITED=(\d) "
                  r"DINJ_RV=(\S+) SIGMAD_RV=(\S+)$", ftxt, re.M)
    if m is None:
        sys.exit("forecast file has no MACHINE line")
    DINJ, SD, PL = float(m.group(1)), float(m.group(2)), m.group(3) == '1'
    DINJ_S = float(m.group(4))
    out("")
    out(f"FROM THE FORECAST ({OUT_F}): D_inj {DINJ:.4f}, sigma_D {SD:.4f}, "
        f"POWER-LIMITED {'yes' if PL else 'no'}; subset D_inj {DINJ_S:.4f}")
    rng12 = np.random.default_rng(12)

    def readR(cm, wm, rng):
        cP, cQ = np.abs(PAR[cm]), np.abs(PER[cm])
        wP, wQ = np.abs(PAR[wm]), np.abs(PER[wm])
        vt = L1['vt_d']
        cV, wV = vt[cm], vt[wm]
        Rp = np.median(wP)/np.median(cP)
        Rq = np.median(wQ)/np.median(cQ)
        Rv = np.median(wV)/np.median(cV)
        bs = np.empty((NB, 4))
        for b in range(NB):
            ic = rng.integers(0, cP.size, cP.size)
            iw = rng.integers(0, wP.size, wP.size)
            bp = np.median(wP[iw])/np.median(cP[ic])
            bq = np.median(wQ[iw])/np.median(cQ[ic])
            bv = np.median(wV[iw])/np.median(cV[ic])
            bs[b] = (bp, bq, bp - bq, bv)
        return (Rp, Rq, Rp - Rq, Rv), bs

    def show(title, est, bs):
        out(title)
        for i, nm in enumerate(('R_par ', 'R_perp', 'D     ', 'R_full')):
            q_ = pct(bs[:, i])
            out(f"  {nm} {est[i]:+.4f}  68% {q_[1]:+.4f} to {q_[2]:+.4f}  "
                f"95% {q_[0]:+.4f} to {q_[3]:+.4f}")
        return pct(bs[:, 2])

    out("")
    est, bs = readR(CL, WD, rng12)
    qD = show(f"ALL PAIRS (close {int(CL.sum())}, wide {int(WD.sum())}); "
              f"paired bootstrap over pairs, {NB} draws, seed 12 (wide and "
              "close resampled separately, both components from the same "
              "draw)", est, bs)
    out(f"  description: R_perp {est[1]:.4f} beside the full vector "
        f"{est[3]:.4f} (stage 4QE 1.060)")
    hr = O1['hasrv']
    estS, bsS = readR(CL & hr, WD & hr, rng12)
    out("")
    show(f"PAIRS WITH A USABLE RADIAL VELOCITY (close "
         f"{int((CL & hr).sum())}, wide {int((WD & hr).sum())}); description, "
         f"subset D_inj (depth only) {DINJ_S:.4f}", estS, bsS)

    out("")
    out("PER SEPARATION BIN: median |par| and |perp| (scaled), bootstrap 2,000 "
        "(seed 12 stream), 68% and 95%")
    for lo, hi in LDR.SBINS:
        mb = (s >= lo) & (s < hi)
        aP_, aQ_ = np.abs(PAR[mb]), np.abs(PER[mb])
        idx = rng12.integers(0, aP_.size, (NB, aP_.size))
        bp, bq = np.median(aP_[idx], 1), np.median(aQ_[idx], 1)
        p_, q_ = pct(bp), pct(bq)
        out(f"  {lo:>4}-{hi:<4} kAU  n {int(mb.sum()):5d}  par "
            f"{np.median(aP_):.4f} ({p_[1]:.4f}-{p_[2]:.4f}; {p_[0]:.4f}-"
            f"{p_[3]:.4f})  perp {np.median(aQ_):.4f} ({q_[1]:.4f}-"
            f"{q_[2]:.4f}; {q_[0]:.4f}-{q_[3]:.4f})")

    # ------------------------------------------------------------ lines
    D = est[2]
    lo95, hi95 = qD[0], qD[3]
    shows = (lo95 > 0 or hi95 < 0) and D >= 0.5*DINJ
    nodepth = hi95 < DINJ
    if shows:
        verdict = 'DEPTH SHOWS'
    elif nodepth:
        verdict = 'NO DEPTH AT THE PREDICTED SIZE'
    else:
        verdict = 'UNDECIDED'
    out("")
    out("THE PLAN'S LINES (applied in the order the plan lists them):")
    out(f"  DEPTH SHOWS needs the 95% interval of D ({lo95:+.4f} to "
        f"{hi95:+.4f}) to exclude 0 and D {D:+.4f} >= D_inj/2 "
        f"{0.5*DINJ:.4f}: {'yes' if shows else 'no'}")
    out(f"  NO DEPTH AT THE PREDICTED SIZE needs the 95% interval of D below "
        f"D_inj {DINJ:.4f}: {'yes' if nodepth else 'no'}")
    if shows and nodepth:
        out("  (both conditions hold; the first listed is printed)")
    out("")
    out(("POWER-LIMITED; " if PL else "") + verdict)
    out(f"runtime {time.time() - T0:.0f} s")

with open(OUT, 'w', encoding='utf-8', newline='\n') as fh:
    fh.write('\n'.join(lines) + '\n')
