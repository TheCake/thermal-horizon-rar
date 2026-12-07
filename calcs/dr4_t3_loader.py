"""
DR4 Test 3, block A: the shared pair loader (calcs/dr4_t3_spec_A.md,
section 2; T3_SKELETON.md C1).

t3_load() is the ONE ingestion point that the full-sample fitter
(calcs/stage7j_marginal.py, T3MODE=two), block B (the stratified chain)
and the later DR4 table builder share. It returns the frozen mask, the
data velocities, the selection-side errors sigma_S (EDR3), the
observation-side errors sigma_O and the quality statistic.

source='edr3': every array is computed with the expressions of the
inline loader block of calcs/stage7j_marginal.py (lines 433-508 at
HEAD 1924bb1), copied BIT-VERBATIM (constants in their arithmetic form,
same operation order), so the arrays are bit-identical to that block
(gate A8, hashes). sigma_O is then built from sigma_S by the rule
`sigo` ('scale:<k>' -> sigma_O = k*sigma_S, for tests and mocks).
source='dr4' / sigo='table': the DR4 pair table does not exist yet
(no DR4 table may be read before the registrations of Tests 3 and 4
are public): NotImplementedError.

Velocity units of the pools: km/s (sig_c is 4.74047/plx * mas/yr), as
in the inline block; the fitter divides by 4.74047.
"""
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


def _sigo_from(sigo, sig_S):
    """sigma_O by rule. 'scale:<k>' -> k*sigma_S (k=1 is an exact copy
    of the values); 'table' -> NotImplementedError (DR4 table)."""
    if sigo.startswith('scale:'):
        k = float(sigo.split(':', 1)[1])
        return k*sig_S
    if sigo == 'table':
        raise NotImplementedError(
            "T3_SIGO=table: the DR4 pair table is not built yet (no DR4 "
            "table is read before the Test 3/4 registrations are public)")
    raise ValueError(f"T3_SIGO: unknown rule {sigo!r}")


def t3_load(source='edr3', sigo='scale:1', d=None, extra_mask=None):
    """Return a dict with
      ok        frozen boolean mask over catalogue rows (14,071 True)
      s_d       projected separation [kAU] of the kept pairs
      Mtot_d    total mass [Msun] from the mass-magnitude table
      vt_d      normalized data velocity (4R convention, 6G formulas)
      gam_d     angle between velocity and separation [deg]
      sig_c     per-row per-axis velocity error [km/s] (all rows)
      sig_S     sig_c[ok] (selection side, EDR3)
      sig_O     observation-side error [km/s] of the same pairs
      qual      pair maximum of ruwe (the quality statistic)
      data_2d   list of 4 (NV, NG) data histograms (SBINS)
      noise_pool, noise_pool_O   per-bin pools of sig_S / sig_O,
                same pair order (one index picks the pair (S, O))
    `d` = an already opened catalogue table (FITS_rec), to avoid a
    second 1.4 GB read; `extra_mask` = optional sample mask AND-ed
    after the cuts (strict/cook samples; not used by Test 3)."""
    if source == 'dr4':
        raise NotImplementedError("source='dr4': the DR4 pair table is "
                                  "not built yet")
    assert source == 'edr3', source
    if d is None:
        from astropy.io import fits
        d = fits.open(CATALOGUE, memmap=False)[1].data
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
    th_ = sep/(2.06265e8/plx)
    pmcor_ = rvs_*th_*plx/4.74047
    vx_ = d['pmra2']-d['pmra1'] + pmcor_*sux_
    vy_ = d['pmdec2']-d['pmdec1'] + pmcor_*suy_
    vt_d = (4.74047/plx[ok]*np.hypot(vx_[ok], vy_[ok]))/(0.9417*np.sqrt(Mtot_d/s_d))
    e_vx = np.sqrt(d['pmra_error1']**2+d['pmra_error2']**2)
    e_vy = np.sqrt(d['pmdec_error1']**2+d['pmdec_error2']**2)
    cosg = np.abs(sx_*vx_+sy_*vy_)/np.maximum(np.hypot(sx_,sy_)*np.hypot(vx_,vy_),
                                              1e-12)
    gam_d = np.degrees(np.arccos(np.clip(cosg, 0, 1)))[ok]
    sig_c = ((4.74047/plx)*np.sqrt(0.5*(e_vx**2+e_vy**2)))
    data_2d, noise_pool = [], []
    for b in SBINS:
        m = (s_d>=b[0])&(s_d<b[1])
        h,_,_ = np.histogram2d(np.clip(vt_d[m],0.021,5.9), gam_d[m], bins=[VE, GE])
        data_2d.append(h.astype(float))
        noise_pool.append(sig_c[ok][m])
    # ---- end of the verbatim block ----
    sig_S = sig_c[ok]
    sig_O = _sigo_from(sigo, sig_S)
    noise_pool_O = []
    for b in SBINS:
        m = (s_d>=b[0])&(s_d<b[1])
        noise_pool_O.append(sig_O[m])
    qual = np.maximum(_pick('ruwe1', 'RUWE1'), _pick('ruwe2', 'RUWE2'))[ok]
    return dict(ok=ok, s_d=s_d, Mtot_d=Mtot_d, vt_d=vt_d, gam_d=gam_d,
                sig_c=sig_c, sig_S=sig_S, sig_O=sig_O, qual=qual,
                data_2d=data_2d, noise_pool=noise_pool,
                noise_pool_O=noise_pool_O)


def t3_strata(L):
    """Block B1 (calcs/dr4_t3_spec_B1.md): the quality strata of the
    stratified chain (calcs/stage9i_finealpha.py, calcs/stage9j_stdext.py)
    from a t3_load() result L. EDR3 mode: today's RUWE-quartile rule and
    the data/pool part of build_stratum, copied BIT-VERBATIM from
    stage9i_finealpha.py (L377-L385 and L122-L130 at HEAD 1924bb1); the
    acceptance templates (UNI/FLY times the selection ceiling) stay in
    the scripts (they carry the scripts' ceiling constants). Returns
      qmasks   4 boolean masks over the kept pairs (Q1..Q4)
      D2       per stratum, list of 4 (NV, NG) data histograms (SBINS)
      PLs      per stratum, per-bin pools of sigma_S
      PLOs     per stratum, per-bin pools of sigma_O (same pair order as
               PLs: one pick index = one pair (sigma_S, sigma_O))"""
    s_d, vt_d, gam_d = L['s_d'], L['vt_d'], L['gam_d']
    sig_ok, sig_O = L['sig_S'], L['sig_O']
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
            h,_,_ = np.histogram2d(np.clip(vt_d[m],0.021,5.9), gam_d[m],
                                   bins=[VE, GE])
            D2.append(h.astype(float))
            PLs.append(sig_ok[m])
            PLO.append(sig_O[m])
        D2s.append(D2); PLss.append(PLs); PLOs.append(PLO)
    return dict(qmasks=QMASKS, D2=D2s, PLs=PLss, PLOs=PLOs)
