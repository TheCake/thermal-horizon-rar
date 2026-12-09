"""
DR4 Test 3, block A: the shared pair loader (calcs/dr4_t3_spec_A.md,
section 2; T3_SKELETON.md C1); block C: the DR4 source
(calcs/dr4_t3_spec_C.md).

t3_load() is the ONE ingestion point that the full-sample fitter
(calcs/stage7j_marginal.py, T3MODE=two), block B (the stratified chain)
and the DR4 table builder (calcs/dr4_t3_build.py) share. It returns the
frozen mask, the data velocities, the selection-side errors sigma_S
(EDR3), the observation-side errors sigma_O and the quality statistic.

Both sources run the same function _arrays(), whose body is the inline
loader block of calcs/stage7j_marginal.py (lines 433-508 at HEAD
1924bb1), copied BIT-VERBATIM (constants in their arithmetic form, same
operation order), so the EDR3 arrays are bit-identical to that block
(gate A8, hashes; gate C0 after the move into _arrays).

source='edr3': sigma_O is built from sigma_S by the rule `sigo`
('scale:<k>' -> sigma_O = k*sigma_S, for tests and mocks).
source='dr4' (only with sigo='table'): the catalogue plus the pulled DR4
rows in the directory of env T3_PULLDIR (default data/dr4_t3_pull),
through calcs/dr4_t3_build.py build(): the frozen mask narrowed to the
kept pairs, the DR4 proper motions in the velocities (pull B), sigma_O =
the sig_c expression evaluated with the DR4 errors, the quality
statistic from the DR4 rows; every other quantity keeps its EDR3 value.
Without pull B there are two cases, set by env T3_VEL: 'pull' (default)
-> the velocities, angles and data histograms are None (has_vel False);
'edr3' -> they are computed from the catalogue's own EDR3 proper motions
(vel_source 'edr3', a marked stand-in for the mock gates; never mixed
with a pull B, which then raises).

Velocity units of the pools: km/s (sig_c is 4.74047/plx * mas/yr), as
in the inline block; the fitter divides by 4.74047.
"""
import os

import numpy as np

# copied verbatim from calcs/stage7j_marginal.py (the inline block)
MG_T = np.array([2.6,3.4,4.2,4.8,5.4,6.0,6.83,7.57,8.16,8.82,9.29,10.05,
                 11.21,12.45,14.26])
MS_T = np.array([1.60,1.33,1.12,1.00,0.90,0.82,0.70,0.64,0.57,0.50,0.44,
                 0.37,0.23,0.162,0.102])
SBINS = [(0.2,2),(2,6),(6,20),(20,50)]
VE = np.logspace(np.log10(0.02), np.log10(6.0), 21)
GE = np.linspace(0, 90, 7)
NV, NG = 20, 6
CATALOGUE = 'data/edr3_binaries.fits.gz'
PULLDIR = 'data/dr4_t3_pull'


class SourceError(ValueError, NotImplementedError):
    """A source / sigma_O rule combination that does not exist. It is a
    ValueError; it is also a NotImplementedError so that the older check
    of stage7j_marginal.py (gate A8: 'table' with source 'edr3' raises
    NotImplementedError) keeps holding."""


def _sigo_from(sigo, sig_S):
    """sigma_O by rule. 'scale:<k>' -> k*sigma_S (k=1 is an exact copy
    of the values)."""
    if sigo.startswith('scale:'):
        k = float(sigo.split(':', 1)[1])
        return k*sig_S
    raise ValueError(f"T3_SIGO: unknown rule {sigo!r}")


def _sig_c(plx, e):
    """per-row per-axis velocity error [km/s] from the four proper-motion
    errors in the mapping `e` (the three lines of the verbatim block)"""
    e_vx = np.sqrt(e['pmra_error1']**2+e['pmra_error2']**2)
    e_vy = np.sqrt(e['pmdec_error1']**2+e['pmdec_error2']**2)
    sig_c = ((4.74047/plx)*np.sqrt(0.5*(e_vx**2+e_vy**2)))
    return sig_c


def _rot_switch():
    """env T3_ROT: unset or '' -> False; '1' -> True; anything else raises"""
    rot = os.environ.get('T3_ROT', '')
    if rot not in ('', '1'):
        raise ValueError(f"T3_ROT: unknown {rot!r}")
    return rot == '1'


def _triad_turn(d, dp):
    """the spurious (2 minus 1) proper-motion components [mas/yr] of a
    co-moving pair from the turn of the local east/north triad between the
    two positions; exact and symmetric (mean of star 1 seen in star 2's
    triad and star 2 seen in star 1's), first order dalpha*sin(dec)*
    (pmdec, -pmra). Positions from the catalogue d, proper motions from dp
    (the same ones that enter the difference). All rows, float64."""
    f8 = lambda a: np.asarray(a, dtype=np.float64)  # noqa: E731
    pa1, pd1 = f8(dp['pmra1']), f8(dp['pmdec1'])
    pa2, pd2 = f8(dp['pmra2']), f8(dp['pmdec2'])

    def triad(ra, de):
        a, b = np.deg2rad(f8(ra)), np.deg2rad(f8(de))
        p = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], 1)
        q = np.stack([-np.sin(b)*np.cos(a), -np.sin(b)*np.sin(a),
                      np.cos(b)], 1)
        return p, q
    p1, q1 = triad(d['ra1'], d['dec1'])
    p2, q2 = triad(d['ra2'], d['dec2'])
    V1 = pa1[:, None]*p1 + pd1[:, None]*q1
    V2 = pa2[:, None]*p2 + pd2[:, None]*q2
    s12x = np.sum(V1*p2, 1) - pa1; s12y = np.sum(V1*q2, 1) - pd1
    s21x = pa2 - np.sum(V2*p1, 1); s21y = pd2 - np.sum(V2*q1, 1)
    return 0.5*(s12x + s21x), 0.5*(s12y + s21y)


def _arrays(d, extra_mask=None, keep=None, pm=None, vel=True, px=None):
    """The verbatim block. d = the catalogue (cuts, separations, masses,
    radial velocities, directions, sig_c all from it); extra_mask and
    keep are AND-ed after the cuts; pm = mapping with pmra1, pmra2,
    pmdec1, pmdec2 over all catalogue rows used for the velocities (None
    = the catalogue's own); vel=False skips velocities, angles and data
    histograms (returned as None). px = mapping with parallax1,
    parallax2 over all catalogue rows (env T3_PLX=dr4 in the build; None
    = the catalogue's): its pair parallax replaces the catalogue's at the
    kept rows in the velocity scale of vt_d and in the parallax factor
    of the perspective term; returned as `plxv` (the build scales sigma_O
    with it). NOT switched: the cuts, MG1/MG2 and the masses, the angle
    th_ (sep_AU converted with the catalogue's pair parallax), s_d
    (sep_AU as stored: how to rescale it is open, see the build) and
    sig_c (sigma_S, EDR3, the selection side; the fit scripts assert it
    equal to their inline block).
    Env T3_ROT (read here, at call time): unset or '' = off (the verbatim
    block); '1' = subtract the turn of the east/north triad between the
    two sky positions from the proper-motion difference (_triad_turn)."""
    rot = _rot_switch()
    dp = d if pm is None else pm
    vt_d = gam_d = None
    # ---- verbatim block (stage7j_marginal.py L434-L508) ----
    plx1,plx2 = d['parallax1'],d['parallax2']
    eplx1,eplx2 = d['parallax_error1'],d['parallax_error2']
    sep,Rch = d['sep_AU'],d['R_chance_align']
    G1m,G2m = d['phot_g_mean_mag1'],d['phot_g_mean_mag2']
    plx = 0.5*(plx1+plx2)
    MG1 = G1m+5*np.log10(np.maximum(plx1,1e-6))-10
    MG2 = G2m+5*np.log10(np.maximum(plx2,1e-6))-10
    sigv = 4.74047/plx*np.sqrt(d['pmra_error1']**2+d['pmdec_error1']**2
                               +d['pmra_error2']**2+d['pmdec_error2']**2)
    ok = (Rch<0.01)&(plx1>5)&(plx2>5)&(plx1/np.maximum(eplx1,1e-6)>20) \
       &(plx2/np.maximum(eplx2,1e-6)>20)&(np.abs(plx1-plx2)<3*np.hypot(eplx1,eplx2)) \
       &(sep>200)&(sep<50000)&(MG1>2.6)&(MG1<14.2)&(MG2>2.6)&(MG2<14.2)&(sigv<0.03)
    if extra_mask is not None:
        ok = ok & extra_mask
    if keep is not None:
        ok = ok & keep
    Mtot_d = np.interp(MG1[ok],MG_T,MS_T)+np.interp(MG2[ok],MG_T,MS_T)
    s_d = sep[ok]/1e3
    dec_m = np.deg2rad(0.5*(d['dec1']+d['dec2']))
    dra = (d['ra2']-d['ra1']+180.0) % 360.0 - 180.0
    sx_ = dra*np.cos(dec_m); sy_ = d['dec2']-d['dec1']
    sn_ = np.maximum(np.hypot(sx_, sy_), 1e-12)
    sux_, suy_ = sx_/sn_, sy_/sn_
    _cn = list(d.columns.names)
    def _pick(*names):
        for n in names:
            if n in _cn: return np.asarray(d[n], dtype=np.float64)
        raise KeyError(names)
    r1_ = _pick('radial_velocity1', 'dr2_radial_velocity1', 'rv1')
    r2_ = _pick('radial_velocity2', 'dr2_radial_velocity2', 'rv2')
    try:
        er1_ = _pick('radial_velocity_error1', 'dr2_radial_velocity_error1')
        er2_ = _pick('radial_velocity_error2', 'dr2_radial_velocity_error2')
    except KeyError:
        er1_ = np.full(len(r1_), 2.0); er2_ = np.full(len(r2_), 2.0)
    h1_, h2_ = np.isfinite(r1_), np.isfinite(r2_)
    w1_ = np.where(h1_, 1.0/np.maximum(er1_, 0.5)**2, 0.0)
    w2_ = np.where(h2_, 1.0/np.maximum(er2_, 0.5)**2, 0.0)
    rvs_ = (np.where(h1_, r1_, 0.0)*w1_ + np.where(h2_, r2_, 0.0)*w2_) \
           / np.maximum(w1_+w2_, 1e-12)
    # T3_PLX=dr4: the pair parallax after the cuts (px None -> plx itself)
    plxv = plx if px is None else \
        np.where(ok, 0.5*(px['parallax1']+px['parallax2']), plx)
    th_ = sep/(2.06265e8/plx)
    pmcor_ = rvs_*th_*plxv/4.74047
    if vel:
        if not rot:
            vx_ = dp['pmra2']-dp['pmra1'] + pmcor_*sux_
            vy_ = dp['pmdec2']-dp['pmdec1'] + pmcor_*suy_
        else:
            spx, spy = _triad_turn(d, dp)
            vx_ = dp['pmra2']-dp['pmra1'] - spx + pmcor_*sux_
            vy_ = dp['pmdec2']-dp['pmdec1'] - spy + pmcor_*suy_
        vt_d = (4.74047/plxv[ok]*np.hypot(vx_[ok], vy_[ok]))/(0.9417*np.sqrt(Mtot_d/s_d))
        cosg = np.abs(sx_*vx_+sy_*vy_)/np.maximum(np.hypot(sx_,sy_)*np.hypot(vx_,vy_),
                                                  1e-12)
        gam_d = np.degrees(np.arccos(np.clip(cosg, 0, 1)))[ok]
    sig_c = _sig_c(plx, d)
    data_2d, noise_pool = ([] if vel else None), []
    for b in SBINS:
        m = (s_d>=b[0])&(s_d<b[1])
        if vel:
            h,_,_ = np.histogram2d(np.clip(vt_d[m],0.021,5.9), gam_d[m], bins=[VE, GE])
            data_2d.append(h.astype(float))
        noise_pool.append(sig_c[ok][m])
    # ---- end of the verbatim block ----
    return dict(ok=ok, s_d=s_d, Mtot_d=Mtot_d, vt_d=vt_d, gam_d=gam_d,
                sig_c=sig_c, data_2d=data_2d, noise_pool=noise_pool,
                plx=plx, plxv=plxv, pick=_pick, rot=rot)


def _assemble(A, sig_O, qual):
    """the t3_load() dict from _arrays() output A, sigma_O of the kept
    pairs and the quality statistic"""
    s_d = A['s_d']
    sig_S = A['sig_c'][A['ok']]
    noise_pool_O = []
    for b in SBINS:
        m = (s_d>=b[0])&(s_d<b[1])
        noise_pool_O.append(sig_O[m])
    return dict(ok=A['ok'], s_d=s_d, Mtot_d=A['Mtot_d'], vt_d=A['vt_d'],
                gam_d=A['gam_d'], sig_c=A['sig_c'], sig_S=sig_S,
                sig_O=sig_O, qual=qual, data_2d=A['data_2d'],
                noise_pool=A['noise_pool'], noise_pool_O=noise_pool_O,
                rot=A['rot'])


def t3_load(source='edr3', sigo='scale:1', d=None, extra_mask=None):
    """Return a dict with
      ok        frozen boolean mask over catalogue rows (14,071 True for
                EDR3; for DR4 the frozen pairs that the build keeps)
      s_d       projected separation [kAU] of the kept pairs
      Mtot_d    total mass [Msun] from the mass-magnitude table
      vt_d      normalized data velocity (4R convention, 6G formulas)
      gam_d     angle between velocity and separation [deg]
      sig_c     per-row per-axis velocity error [km/s] (all rows, EDR3)
      sig_S     sig_c[ok] (selection side, EDR3)
      sig_O     observation-side error [km/s] of the same pairs
      qual      quality statistic of the pair (pair maximum of ruwe)
      data_2d   list of 4 (NV, NG) data histograms (SBINS)
      noise_pool, noise_pool_O   per-bin pools of sig_S / sig_O,
                same pair order (one index picks the pair (S, O))
      rot       True if env T3_ROT=1: the turn of the east/north triad
                between the two stars was removed from the velocities
    and for source='dr4' also `lost` (the lost-pair report of the build),
    `has_vel` (False without pull B and T3_VEL=pull: vt_d, gam_d, data_2d
    None) and `vel_source` ('pull', 'edr3' with T3_VEL=edr3, or None).
    `d` = an already opened catalogue table (FITS_rec), to avoid a
    second 1.4 GB read; `extra_mask` = optional sample mask AND-ed
    after the cuts (strict/cook samples; EDR3 only, not used by Test 3)."""
    if source not in ('edr3', 'dr4'):
        raise ValueError(f"source: unknown {source!r}")
    if source == 'dr4' and sigo != 'table':
        raise ValueError("source='dr4' takes sigo='table' only")
    if source == 'edr3' and sigo == 'table':
        raise SourceError("sigo='table' needs source='dr4'")
    if source == 'dr4' and extra_mask is not None:
        raise ValueError("source='dr4': extra_mask is not supported")
    if d is None:
        from astropy.io import fits
        d = fits.open(CATALOGUE, memmap=False)[1].data
    if source == 'dr4':
        from dr4_t3_build import build, read_pulls
        return build(d, read_pulls(os.environ.get('T3_PULLDIR', PULLDIR)))
    A = _arrays(d, extra_mask=extra_mask)
    ok, _pick = A['ok'], A['pick']
    sig_O = _sigo_from(sigo, A['sig_c'][ok])
    qual = np.maximum(_pick('ruwe1', 'RUWE1'), _pick('ruwe2', 'RUWE2'))[ok]
    return _assemble(A, sig_O, qual)


def t3_strata(L):
    """Block B1 (calcs/dr4_t3_spec_B1.md): the quality strata of the
    stratified chain (calcs/stage9i_finealpha.py, calcs/stage9j_stdext.py)
    from a t3_load() result L. EDR3 mode: today's RUWE-quartile rule and
    the data/pool part of build_stratum, copied BIT-VERBATIM from
    stage9i_finealpha.py (L377-L385 and L122-L130 at HEAD 1924bb1); the
    acceptance templates (UNI/FLY times the selection ceiling) stay in
    the scripts (they carry the scripts' ceiling constants). Returns
      qmasks   4 boolean masks over the kept pairs (Q1..Q4)
      D2       per stratum, list of 4 (NV, NG) data histograms (SBINS);
               None when L has no velocities
      PLs      per stratum, per-bin pools of sigma_S
      PLOs     per stratum, per-bin pools of sigma_O (same pair order as
               PLs: one pick index = one pair (sigma_S, sigma_O))"""
    s_d, vt_d, gam_d = L['s_d'], L['vt_d'], L['gam_d']
    sig_ok, sig_O = L['sig_S'], L['sig_O']
    vel = vt_d is not None
    # ---- verbatim (stage9i_finealpha.py L377-L384) ----
    ruwe = L['qual']
    qs_ = np.percentile(ruwe, [25, 50, 75])
    QMASKS = [ruwe <= qs_[0],
              (ruwe > qs_[0]) & (ruwe <= qs_[1]),
              (ruwe > qs_[1]) & (ruwe <= qs_[2]),
              ruwe > qs_[2]]
    D2s, PLss, PLOs = [], [], []
    for pm in QMASKS:
        D2, PLs, PLO = [], [], []
        for b in SBINS:
            # ---- verbatim (build_stratum, L125-L129) ----
            m = (s_d>=b[0])&(s_d<b[1])&pm
            if vel:
                h,_,_ = np.histogram2d(np.clip(vt_d[m],0.021,5.9), gam_d[m],
                                       bins=[VE, GE])
                D2.append(h.astype(float))
            PLs.append(sig_ok[m])
            PLO.append(sig_O[m])
        D2s.append(D2); PLss.append(PLs); PLOs.append(PLO)
    return dict(qmasks=QMASKS, D2=(D2s if vel else None), PLs=PLss,
                PLOs=PLOs)
