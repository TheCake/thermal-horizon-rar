"""STAGE 11G -- the matched-convention census (correction #24).

Pre-registration: PREREG-FIX24.md (commit 1017cfb, BEFORE this file).
Defect: stage7kb_census.py's band_mu sums the model expectation over all
four separation bins (0.2-2, 2-6, 6-20, 20-50 kAU; N_data 9950/2684/1223/
214) while the observed census (data/ceiling_pairs.csv; Paper 1 Section 8)
counts pairs at s >= 6 kAU only. This stage recomputes every census
quantity under ONE stated convention -- PRIMARY: the model restricted to
the census's own range (bins 6-20 and 20-50 kAU); CO-READ: the data counted
at all separations against the unchanged all-bin expectation -- using the
7kb head verbatim (populations, kernel, cube reads, selection ceiling).
Nothing in stage7kb_census.py is edited; its output file is never opened
(the head's OUT path is redirected before exec).

Statistics S1-S7, gates G24-1..4 and the letter grammar are those of the
pre-registration; see it for the clause each gate vetoes.

Run from the repository root:  py -X utf8 calcs/stage11g_censusmatched.py
Output: data/stage11g_censusmatched.txt
"""
import io, os, re, sys, time, csv
import numpy as np
from math import lgamma, exp, log
from scipy.stats import poisson

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(HERE))

# Stage 4QE (2026-12-14, Paper 1 recomputed on corrected pair velocities).
# T3_ROT is the switch of the shared loader calcs/dr4_t3_loader.py (unset =
# the velocities of the data block below; '1' = the turn of the east/north
# axes between the two stars removed). S11G_TAG renames the output (naming
# only; unset = the name as it was). With T3_ROT unset the script computes
# what it did, line for line. With T3_ROT=1 the tag must start with 'rot'
# (and only then may it). Then (i) every line of the stage is still printed
# as it was: its data side, its gate G24-2, the labels P(>=9) and P(<=2) and
# the letter still refer to the counts before the correction, (9, 2); (ii)
# lines that start with "4QE" give the counts on the shared loader's
# corrected velocities and the probabilities of those counts at the landed
# cell; (iii) the cells are chosen on the older-rule cubes fitted on
# corrected velocities, the files
# data/stage7j_cube_full_photow3_t3<tag>_<seed>_<law>.npy. The model side
# reads no pair velocity, so at a cell that has not moved its expectations
# are those of the stored output.
_rot_raw = os.environ.get('T3_ROT', '')
assert _rot_raw in ('', '1'), f'T3_ROT: unknown {_rot_raw!r}'
T3ROT = (_rot_raw == '1')
S11G_TAG = os.environ.get('S11G_TAG', '')
assert S11G_TAG == '' or (S11G_TAG.isalnum() and S11G_TAG.islower()), S11G_TAG
assert T3ROT == S11G_TAG.startswith('rot'), \
    'T3_ROT=1 needs S11G_TAG starting with rot; such a tag needs T3_ROT=1'


def _cube4qe(seed, law):
    """T3_ROT=1 only: the older-rule cube fitted on corrected velocities"""
    assert T3ROT
    return np.load(f'data/stage7j_cube_full_photow3_t3{S11G_TAG}_'
                   f'{seed}_{law}.npy')

OUTPATH = (f'data/stage11g_censusmatched_{S11G_TAG}.txt' if S11G_TAG
           else 'data/stage11g_censusmatched.txt')
OUT = io.open(OUTPATH, 'w', encoding='utf-8')
def P(s=''):
    print(s, flush=True); OUT.write(str(s) + '\n'); OUT.flush()

# ---- the 7kb head, verbatim, with its own output redirected -------------
src = io.open('calcs/stage7kb_census.py', encoding='utf-8').read()
OLD = "OUT = 'data/stage7kb_census.txt'"
assert OLD in src, 'the 7kb OUT line changed; re-check the redirect'
scratch_out = os.path.abspath('data/stage11g_7kbhead_scratch.txt').replace('\\', '/')
src = src.replace(OLD, "OUT = r'" + scratch_out + "'")
ns = {}
exec(src.split('\nt0 = time.time()')[0], ns)
try:
    os.remove(scratch_out)
except OSError:
    pass
build_pop, e_of, run, vp_c = ns['build_pop'], ns['e_of'], ns['run'], ns['vp_c']
A_GRID, E_GRID, WR_GRID = ns['A_GRID'], ns['E_GRID'], ns['WR_GRID']
FCOMP_GRID, FPM_GRID, KW_GRID, SQ_GRID = ns['FCOMP_GRID'], ns['FPM_GRID'], ns['KW_GRID'], ns['SQ_GRID']
prior_eta, LNPI = ns['prior_eta'], ns['LNPI']
SBINS, NDATA, POOLS = ns['SBINS'], ns['NDATA'], ns['POOLS']
V0_CEIL, CS_CEIL = ns['V0_CEIL'], ns['CS_CEIL']
TAB_S, TAB_B, LNY0, DLNY, A0_CAN = ns['TAB_S'], ns['TAB_B'], ns['LNY0'], ns['DLNY'], ns['A0_CAN']
NOBS, NHI = int(ns['NOBS']), int(ns['NHI'])
MATCHED = [2, 3]          # the census's own bins: 6-20 and 20-50 kAU

P(f"STAGE 11G -- matched-convention census (correction #24) -- {time.strftime('%Y-%m-%d %H:%M')}")
P(f"pre-registration PREREG-FIX24.md; 7kb head exec'd verbatim; V0_CEIL {V0_CEIL} CS_CEIL {CS_CEIL}")
P(f"N_data per bin {NDATA}; matched bins {[SBINS[i] for i in MATCHED]} "
  f"(N_data {sum(NDATA[i] for i in MATCHED)}); observed census (9, 2) read as ({NOBS}, {NHI})")

# ---- per-bin expectation (band_mu's loop, returning the pieces) ---------
def band_mu_perbin(p, o, fcm, kw, fpm, sq):
    ef, e2, los = p['ef'], p['e2'], p['los']
    s3 = o[:, 0, None]*ef + o[:, 1, None]*e2
    v3 = o[:, 2, None]*ef + o[:, 3, None]*e2
    ssky = s3 - los*np.sum(s3*los, axis=1, keepdims=True)
    vsky = v3 - los*np.sum(v3*los, axis=1, keepdims=True)
    smag = np.linalg.norm(ssky, axis=1)
    b1 = ssky/np.maximum(smag[:, None], 1e-12)
    b2 = np.cross(los, b1)
    b2 /= np.maximum(np.linalg.norm(b2, axis=1, keepdims=True), 1e-12)
    vpar = np.sum(vsky*b1, axis=1)
    vper = np.sum(vsky*b2, axis=1)
    s_kau = smag/1e3
    out = []
    for bi, b in enumerate(SBINS):
        idx = np.where((s_kau >= b[0]) & (s_kau < b[1]))[0]
        if len(idx) < 500:
            out.append((0.0, 0.0)); continue
        vc = 2*np.pi*np.sqrt(p['M_s'][idx]/smag[idx])
        sg0 = POOLS[bi][p['pick'][bi][idx] % len(POOLS[bi])]/4.74047
        cvp = np.zeros(len(idx)); cvq = np.zeros(len(idx)); mh_tot = np.zeros(len(idx))
        for k in (1, 2):
            c = p['comp'][k]
            act = c['uc'][idx] < fcm
            mh_tot += act*c['mh'][idx]
            cvp += act*c['w'][idx]*c['wd'][idx, 0]
            cvq += act*c['w'][idx]*c['wd'][idx, 1]
        boost = np.sqrt(1 + mh_tot/p['M_s'][idx])
        vp_n = (vpar[idx] + kw*cvp)*boost + p['gn1'][idx]*sg0*fpm
        vq_n = (vper[idx] + kw*cvq)*boost + p['gn2'][idx]*sg0*fpm
        vmag = np.hypot(vp_n, vq_n)
        keep = vmag*4.74047 <= (V0_CEIL/np.sqrt(s_kau[idx]) + CS_CEIL*sg0*4.74047)
        vtn = (vmag/vc)[keep]
        gmn = np.degrees(np.arccos(np.clip(np.abs(vp_n[keep])/np.maximum(vmag[keep], 1e-12), 0, 1)))
        vts = vtn*np.exp(sq*p['gs'][idx][keep])
        nk = max(int(keep.sum()), 1)
        inb = float(np.sum((gmn >= 75) & (vts >= 1.414) & (vts < 1.67)))
        inh = float(np.sum((gmn >= 75) & (vts >= 1.67) & (vts < 2.2)))
        out.append((NDATA[bi]*inb/nk, NDATA[bi]*inh/nk))
    return out

def totals(perbin, bins):
    return (sum(perbin[i][0] for i in bins), sum(perbin[i][1] for i in bins))

# ---- Poisson arithmetic, two ways (G24-3) --------------------------------
def lpmf(k, mu):
    if mu <= 0:
        return 0.0 if k == 0 else -np.inf
    return k*log(mu) - mu - lgamma(k+1)
def p_ge(k, mu):            # P(N >= k): the upper tail summed DIRECTLY (amendment A2;
    mu = max(mu, 1e-300)    # 1 - lower sum lost digits by cancellation on ~1e-8 tails)
    tot, i = 0.0, k
    while True:
        term = exp(lpmf(i, mu))
        tot += term
        if (i > k + 10 and term < 1e-300) or i > k + 100000:
            break
        if i > max(k, mu) + 60 and term < 1e-18*tot:
            break
        i += 1
    return max(0.0, min(1.0, tot))
def p_le(k, mu):
    mu = max(mu, 1e-300)
    return max(0.0, min(1.0, sum(exp(lpmf(i, mu)) for i in range(k+1))))
def p_joint_pmf(nb, nh, mub, muh):
    """P of a configuration at least as improbable as (nb, nh) under
    independent Poissons: sum of pmf(i, j) over cells with pmf <= pmf(nb, nh)."""
    mub, muh = max(mub, 1e-300), max(muh, 1e-300)
    imax = int(max(60, 12*mub + nb + 10)); jmax = int(max(60, 12*muh + nh + 10))
    lb = np.array([lpmf(i, mub) for i in range(imax)])
    lh = np.array([lpmf(j, muh) for j in range(jmax)])
    grid = lb[:, None] + lh[None, :]
    obs = lpmf(nb, mub) + lpmf(nh, muh)
    return float(np.exp(grid[grid <= obs + 1e-12]).sum())
G3_FAILS = []
def chk(name, a, b):
    rel = abs(a-b)/max(abs(a), abs(b), 1e-300)
    if rel > 1e-9 and abs(a-b) > 1e-15:      # A2: absolute floor for tails that underflow
        G3_FAILS.append((name, a, b))

def stats_line(tag, mub, muh, legacy=False):
    pe, pe2 = float(poisson.sf(NOBS-1, max(mub, 1e-300))), p_ge(NOBS, mub)
    pd, pd2 = float(poisson.cdf(NOBS, max(mub, 1e-300))), p_le(NOBS, mub)
    pc, pc2 = float(poisson.cdf(NHI, max(muh, 1e-300))), p_le(NHI, muh)
    chk(tag+' P_excess', pe, pe2); chk(tag+' P_deficit', pd, pd2); chk(tag+' P_cliff', pc, pc2)
    pj = p_joint_pmf(NOBS, NHI, mub, muh)
    s = (f"{tag:<46} mu_band {mub:6.2f} mu_hi {muh:6.2f} | P_excess=P(>=9) {pe:.3e} "
         f"P_deficit=P(<=9) {pd:.3e} P_cliff=P(<=2) {pc:.3e} | P_pmf(9,2) {pj:.3e}")
    if legacy:
        s += f" | legacy 11d product P(>=9)*P(<=2) {pe*pc:.3e}"
    return s, pe, pd, pc, pj

# ---- data side (S4): the paper1_figures loader, verbatim replica ---------
from astropy.io import fits
d = fits.open('data/edr3_binaries.fits.gz', memmap=False)[1].data
plx1, plx2 = d['parallax1'], d['parallax2']
eplx1, eplx2 = d['parallax_error1'], d['parallax_error2']
sep, Rch = d['sep_AU'], d['R_chance_align']
G1m, G2m = d['phot_g_mean_mag1'], d['phot_g_mean_mag2']
plx = 0.5*(plx1+plx2)
MG1 = G1m+5*np.log10(np.maximum(plx1, 1e-6))-10
MG2 = G2m+5*np.log10(np.maximum(plx2, 1e-6))-10
sigv = 4.74047/plx*np.sqrt(d['pmra_error1']**2+d['pmdec_error1']**2 + d['pmra_error2']**2+d['pmdec_error2']**2)
ok = (Rch < 0.01) & (plx1 > 5) & (plx2 > 5) \
   & (plx1/np.maximum(eplx1, 1e-6) > 20) & (plx2/np.maximum(eplx2, 1e-6) > 20) \
   & (np.abs(plx1-plx2) < 3*np.hypot(eplx1, eplx2)) \
   & (sep > 200) & (sep < 50000) \
   & (MG1 > 2.6) & (MG1 < 14.2) & (MG2 > 2.6) & (MG2 < 14.2) & (sigv < 0.03)
MG_T = np.array([2.6,3.4,4.2,4.8,5.4,6.0,6.83,7.57,8.16,8.82,9.29,10.05,11.21,12.45,14.26])
MS_T = np.array([1.60,1.33,1.12,1.00,0.90,0.82,0.70,0.64,0.57,0.50,0.44,0.37,0.23,0.162,0.102])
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
rvs_ = (np.where(h1_, r1_, 0.0)*w1_ + np.where(h2_, r2_, 0.0)*w2_) / np.maximum(w1_+w2_, 1e-12)
th_ = sep/(2.06265e8/plx)
pmcor_ = rvs_*th_*plx/4.74047
vx_ = d['pmra2']-d['pmra1'] + pmcor_*sux_
vy_ = d['pmdec2']-d['pmdec1'] + pmcor_*suy_
vt_d = (4.74047/plx[ok]*np.hypot(vx_[ok], vy_[ok]))/(0.9417*np.sqrt(Mtot_d/s_d))
cosg = np.abs(sx_*vx_+sy_*vy_)/np.maximum(np.hypot(sx_,sy_)*np.hypot(vx_,vy_), 1e-12)
gam_d = np.degrees(np.arccos(np.clip(cosg, 0, 1)))[ok]
assert int(ok.sum()) == 14071
perp = gam_d >= 75
data_bins = []
for b in SBINS:
    m = (s_d >= b[0]) & (s_d < b[1]) & perp
    data_bins.append((int(np.sum(m & (vt_d >= 1.414) & (vt_d < 1.67))),
                      int(np.sum(m & (vt_d >= 1.67) & (vt_d < 2.2)))))
nb_m, nh_m = totals(data_bins, MATCHED)
nb_all, nh_all = totals(data_bins, range(4))
rows = list(csv.DictReader(io.open('data/ceiling_pairs.csv', encoding='utf-8', newline='')))
csv_band = sum(1 for r in rows if r['band_corr'] == 'band')
csv_over = sum(1 for r in rows if r['band_corr'] == 'above' and 1.67 <= float(r['vt_corr']) < 2.2)
csv_min_s = min(float(r['s_kAU']) for r in rows)
P("\nS4 DATA SIDE (paper1_figures loader, perspective-corrected; gamma >= 75):")
for b, (nb, nh) in zip(SBINS, data_bins):
    P(f"  bin {b[0]:>4}-{b[1]:<3} kAU: band {nb:3d}  overshoot {nh:3d}")
P(f"  s >= 6 kAU (census range): band {nb_m}, overshoot {nh_m}   | all separations: band {nb_all}, overshoot {nh_all}")
P(f"  ceiling_pairs.csv: band rows {csv_band}, overshoot rows {csv_over}, minimum s {csv_min_s:.2f} kAU")
G2 = (nb_m == 9 and nh_m == 2 and csv_band == 9 and csv_over == 2
      and sum(x[0] for x in data_bins) == nb_all and sum(x[1] for x in data_bins) == nh_all)
P(f"G24-2 DATA: {'PASS' if G2 else 'FAIL'}")

# ---- the G24-1 identity reference (amendment A1, 2026-10-30) --------------
# Run 1 fired G24-1 against data/stage7kb_census.txt (|d| 0.22-0.38): that
# archive was written 2026-10-11 13:58, before the per-axis-sigma wave of
# 20:37 (CS 1.4142 -> 2.0). The head exec'd here is the CS = 2.0 code, whose
# archived landed-cell output is stage11d (2026-10-13); the reference is the
# stage11d landed lines, bar unchanged. The pre-A8 7kb values are printed as
# a labelled co-read.
t11d = io.open('data/stage11d_censuscurve.txt', encoding='utf-8').read()
ref = re.findall(r"fcomp=0\.20 landed fpm3\.0 sq0\.1 kw1\.0: mu_band=\s*([\d.]+) mu_hi=\s*([\d.]+)", t11d)
assert len(ref) == 2, ref
REF = {31: (float(ref[0][0]), float(ref[0][1])), 101: (float(ref[1][0]), float(ref[1][1]))}
P(f"\nG24-1 reference (A1): stage11d landed-cell all-bin totals, CS = 2.0 head: {REF}")
t7kb = io.open('data/stage7kb_census.txt', encoding='utf-8').read()
old = re.findall(r"newton-best  \(fpm=3\.0, sq=0\.1\): mu_band = ([\d.]+), P\(>=9\) = [\dEe.+-]+ -> \S+  \[overshoot mu = ([\d.]+)", t7kb)
P(f"  co-read: the pre-A8 (CS 1.4142) 7kb archive of 2026-10-11 13:58 printed {old} -- the Paper 1 0.18 figures 30.4/29.1/20/19")

ROT4QE = None
if T3ROT:      # stage 4QE; see the note at the top
    from dr4_t3_loader import t3_load

    def _bins4qe(v, g):
        """the lines of the data block above (band and overshoot pairs per
        separation bin at angles of 75 degrees or more) on velocities v and
        angles g"""
        pp_ = g >= 75
        out_ = []
        for b in SBINS:
            m = (s_d >= b[0]) & (s_d < b[1]) & pp_
            out_.append((int(np.sum(m & (v >= 1.414) & (v < 1.67))),
                         int(np.sum(m & (v >= 1.67) & (v < 2.2)))))
        return out_

    assert _bins4qe(vt_d, gam_d) == data_bins, \
        'the copy of the data block does not reproduce it'
    _rot_env = os.environ.pop('T3_ROT')
    _L0 = t3_load('edr3', 'scale:1', d=d)
    os.environ['T3_ROT'] = _rot_env
    assert _L0['rot'] is False and np.array_equal(_L0['ok'], ok) \
        and all(np.array_equal(_L0[k_], v_) for k_, v_ in (
            ('s_d', s_d), ('Mtot_d', Mtot_d), ('vt_d', vt_d),
            ('gam_d', gam_d))), \
        'the shared loader (switch off) is not the data block'
    _LR = t3_load('edr3', 'scale:1', d=d)
    assert _LR['rot'] is True and np.array_equal(_LR['ok'], ok) \
        and all(np.array_equal(_LR[k_], v_) for k_, v_ in (
            ('s_d', s_d), ('Mtot_d', Mtot_d))) \
        and all(np.array_equal(a_, b_) for a_, b_ in zip(
            _LR['noise_pool'], _L0['noise_pool'])), \
        'T3_ROT=1 changed an array that holds no pair velocity'
    _nmv = int(np.count_nonzero((_LR['vt_d'] != vt_d)
                                | (_LR['gam_d'] != gam_d)))
    assert _nmv > 0, 'T3_ROT=1 moved no pair: the switch did not act'
    _bins_r = _bins4qe(_LR['vt_d'], _LR['gam_d'])
    _rows_r = list(csv.DictReader(io.open('data/ceiling_pairs_rot.csv',
                                          encoding='utf-8', newline='')))
    _csv_r = (sum(1 for r in _rows_r if r['band_corr'] == 'band'),
              sum(1 for r in _rows_r if r['band_corr'] == 'above'
                  and 1.67 <= float(r['vt_corr']) < 2.2))
    ROT4QE = dict(m=totals(_bins_r, MATCHED), all=totals(_bins_r, range(4)))
    for _s in (31, 101):
        for _l in ('simple', 'BE'):
            assert np.array_equal(
                np.load(f'data/stage7j_cubeoff_full_photow3_t3{S11G_TAG}_'
                        f'{_s}_{_l}.npy'),
                np.load(f'data/stage7j_cube_full_photow3_{_s}_{_l}.npy')), \
                f'switch-off cube of the corrected fit differs: {_s} {_l}'
    P(f"4QE T3_ROT=1 (outputs tagged {S11G_TAG}): the shared loader with "
      f"the switch off equals the data block bit for bit (mask, "
      f"separations, masses, velocities, angles); with the switch on the "
      f"mask, separations, masses and noise pools are unchanged and {_nmv} "
      f"of {len(vt_d)} pairs differ in velocity or angle.")
    P("4QE data side on corrected velocities (same lines): "
      + "; ".join(f"bin {b[0]}-{b[1]} kAU band {x[0]} overshoot {x[1]}"
                  for b, x in zip(SBINS, _bins_r))
      + f"; s >= 6 kAU band {ROT4QE['m'][0]}, overshoot {ROT4QE['m'][1]}; "
      f"all separations band {ROT4QE['all'][0]}, overshoot "
      f"{ROT4QE['all'][1]}; data/ceiling_pairs_rot.csv: band rows "
      f"{_csv_r[0]}, overshoot rows {_csv_r[1]} -> "
      f"{'the list agrees' if _csv_r == ROT4QE['m'] else 'THE LIST DIFFERS'}")
    P(f"4QE cells below: from data/stage7j_cube_full_photow3_t3{S11G_TAG}_"
      f"<seed>_<law>.npy (older transfer rule, corrected velocities); the "
      f"switch-off cubes of that fit equal the stored cubes in every bit. "
      f"Every other line is the stage's own and refers to the counts "
      f"before the correction, ({NOBS}, {NHI}).")

# ---- the model matrix --------------------------------------------------------
t0 = time.time()
G1_OK, letter_in = True, {}
LEGS_FN = lambda kw_l, fpm_l, sq_l: [('fpm1.5 sq0 kw0.7', 0.7, 1.5, 0.0),
                                      ('fpm1.8 sq0.1 kw0.7', 0.7, 1.8, 0.1),
                                      ('fpm3.0 sq0.1 kw1.0', 1.0, 3.0, 0.1),
                                      (f'landed fpm{fpm_l} sq{sq_l} kw{kw_l}', kw_l, fpm_l, sq_l)]
for seed in (31, 101):
    P(f"\n================= seed {seed} =================")
    p = build_pop(seed)
    cw = np.load(f'data/stage7j_cube_full_photow3_{seed}_simple.npy')
    if T3ROT:      # stage 4QE, T3_ROT=1 only
        cw = _cube4qe(seed, 'simple')
    cbs = cw + prior_eta.reshape((1, 2, 1, 1, 1, 1, 1, 1, 1)) + LNPI.reshape((1, 1, 1, -1, 1, 1, 1, 1, 1))
    bx = np.unravel_index(np.nanargmax(cbs[0]), cbs[0].shape)
    ei, wi, fi, ci, yi, pi, ki, si = bx
    eta, wr = E_GRID[ei], WR_GRID[wi]
    fcm, fpm = FCOMP_GRID[fi], FPM_GRID[pi]
    kw, sq = KW_GRID[ki], SQ_GRID[si]
    P(f"landed Newton-best cell: eta {eta} wr {wr} fcomp {fcm} fpm {fpm} kw {kw} sq {sq}")
    e_s = e_of(p, eta, wr)
    o_n = run(p['a_s'], e_s, p['psi0'], p['f_ip'], p['M_s'], p['uph'], 8, 2500, 1)
    P(f"  (population + kernel {time.time()-t0:.0f} s)")

    # S1 landed cell
    pb = band_mu_perbin(p, o_n, fcm, kw, fpm, sq)
    mu_all, muh_all = totals(pb, range(4)); mu_m, muh_m = totals(pb, MATCHED)
    P("S1 landed cell, per bin (mu_band, mu_hi): " + "  ".join(f"[{b[0]}-{b[1]}: {x[0]:.2f}, {x[1]:.2f}]" for b, x in zip(SBINS, pb)))
    d1 = abs(mu_all-REF[seed][0]); d2 = abs(muh_all-REF[seed][1])
    g1 = d1 <= 0.02 and d2 <= 0.02
    G1_OK &= g1
    P(f"  all-bin totals {mu_all:.2f} / {muh_all:.2f} vs committed {REF[seed][0]:.2f} / {REF[seed][1]:.2f} -> G24-1 IDENTITY {'PASS' if g1 else 'FAIL'} (|d| {d1:.3f}, {d2:.3f})")
    P(f"  narrow-bin share of the all-bin expectation: band {(mu_all-mu_m)/mu_all*100:.1f}%, overshoot {(muh_all-muh_m)/muh_all*100:.1f}%")
    s_, pe, pd, pc, pj = stats_line("  MATCHED s>=6 (PRIMARY) landed", mu_m, muh_m)
    P(s_)
    s_a, pea, pda, pca, pja = stats_line("  all-bin (legacy convention) landed", mu_all, muh_all, legacy=True)
    P(s_a + f"  [data at all s: {nb_all}, {nh_all}; P(>= {nb_all}) {float(poisson.sf(nb_all-1, mu_all)):.3e}, P(>= {nh_all}) {float(poisson.sf(nh_all-1, muh_all)):.3e}]")
    letter_in[(seed, 'landed')] = (pe, pc, pj)
    if T3ROT:      # stage 4QE: the corrected counts at the same expectations
        (_nb, _nh), (_na, _ha) = ROT4QE['m'], ROT4QE['all']
        P(f"  4QE seed {seed}: landed matched expectation {mu_m:.4f} / "
          f"{muh_m:.4f}; counts on corrected velocities ({_nb}, {_nh}): "
          f"P(>= {_nb}) {float(poisson.sf(_nb-1, mu_m)):.3e}, P(<= {_nh}) "
          f"{float(poisson.cdf(_nh, muh_m)):.3e}; all separations "
          f"{mu_all:.4f} / {muh_all:.4f} against ({_na}, {_ha}): "
          f"P(>= {_na}) {float(poisson.sf(_na-1, mu_all)):.3e}, "
          f"P(>= {_ha}) {float(poisson.sf(_ha-1, muh_all)):.3e}")
    # S7 separation trend
    P("S7 per-bin data/model band ratio at the landed cell: " + "  ".join(
        f"[{b[0]}-{b[1]}: {x[0]}/{m[0]:.2f}]" for b, x, m in zip(SBINS, data_bins, pb)))

    # S2 companion ladder
    P("S2 companion ladder (matched s>=6; the stage11d legs; '*' = landed-noise leg):")
    legs = LEGS_FN(kw, fpm, sq)
    for fc in (0.00, 0.10, 0.20, 0.35, 0.50):
        best_legacy = -1.0
        for tag, k_, pm_, sq_ in legs:
            pbx = band_mu_perbin(p, o_n, fc, k_, pm_, sq_)
            mb, mh = totals(pbx, MATCHED); mba, mha = totals(pbx, range(4))
            s_, pe_, pd_, pc_, pj_ = stats_line(f"  fcomp {fc:.2f} {tag:<26}" + ('*' if tag.startswith('landed') else ' '), mb, mh)
            P(s_ + f"  [all-bin {mba:.2f}/{mha:.2f}]")
            best_legacy = max(best_legacy, float(poisson.sf(NOBS-1, max(mba, 1e-300))*poisson.cdf(NHI, max(mha, 1e-300))))
            if tag.startswith('landed'):
                letter_in[(seed, 'fc', fc)] = (pe_, pc_, pj_)
        P(f"  fcomp {fc:.2f} legacy 11d statistic (all-bin, max over legs of P(>=9)*P(<=2)): {best_legacy:.3e}  [co-read only]")

    # S6 formal-noise reference
    for fcx, lab in ((fcm, 'landed fcomp'), (0.0, 'no companions')):
        pbx = band_mu_perbin(p, o_n, fcx, kw, 1.0, 0.0)
        mb, mh = totals(pbx, MATCHED); mba, mha = totals(pbx, range(4))
        P(f"S6 formal noise (fpm 1, sq 0), {lab:<14}: matched mu_band {mb:.3f} mu_hi {mh:.3f} | all-bin {mba:.3f} / {mha:.3f}")

    # S3 boost cells
    P("S3 boost cells (matched s>=6):")
    for law, TAB in (('simple', TAB_S), ('BE', TAB_B)):
        cwl = np.load(f'data/stage7j_cube_full_photow3_{seed}_{law}.npy')
        if globals().get('T3ROT'):   # stage 4QE, T3_ROT=1 only (absent and
            # skipped where other scripts execute these lines from source)
            cwl = _cube4qe(seed, law)
        cb = cwl + prior_eta.reshape((1, 2, 1, 1, 1, 1, 1, 1, 1)) + LNPI.reshape((1, 1, 1, -1, 1, 1, 1, 1, 1))
        cells = []
        bxa = np.unravel_index(np.nanargmax(cb), cb.shape)
        cells.append(('PROF', bxa))
        for ai in (1, 2):                  # alpha 0.5, 1.0
            for fi_ in (1, 3):             # fcomp 0.10, 0.35
                sl = cb[ai, :, :, fi_, :, :, :, :, :]
                sub = np.unravel_index(np.nanargmax(sl), sl.shape)
                cells.append((f'pinned a={A_GRID[ai]} fc={FCOMP_GRID[fi_]}',
                              (ai, sub[0], sub[1], fi_, sub[2], sub[3], sub[4], sub[5], sub[6])))
        for tag, ix in cells:
            al = A_GRID[ix[0]]; eta_, wr_ = E_GRID[ix[1]], WR_GRID[ix[2]]
            fcm_, fpm_ = FCOMP_GRID[ix[3]], FPM_GRID[ix[6]]
            kw_, sq_ = KW_GRID[ix[7]], SQ_GRID[ix[8]]
            e_b = e_of(p, eta_, wr_)
            tab_a = 1.0 + al*(TAB-1.0)
            vp = vp_c(p, e_b, tab_a)
            o_b = run(p['a_s'], e_b, p['psi0'], p['f_ip'], p['M_s'], p['uph'], 8, 2500, 5,
                      a0=A0_CAN, tab=tab_a, lny0=LNY0, dlny=DLNY, vp=vp)
            pbx = band_mu_perbin(p, o_b, fcm_, kw_, fpm_, sq_)
            mb, mh = totals(pbx, MATCHED); mba, mha = totals(pbx, range(4))
            s_, pe_, pd_, pc_, pj_ = stats_line(f"  {law:<6} {tag:<22} (a={al}, fc={fcm_}, fpm={fpm_}, kw={kw_}, sq={sq_})", mb, mh)
            P(s_ + f"  [all-bin {mba:.2f}/{mha:.2f}]")
    P(f"  (seed {seed} done at {time.time()-t0:.0f} s)")

# ---- G24-3 / G24-4 ---------------------------------------------------------------
P("\nGATES")
P(f"G24-1 IDENTITY: {'PASS' if G1_OK else 'FAIL'}")
P(f"G24-2 DATA: {'PASS' if G2 else 'FAIL'}")
P(f"G24-3 ARITHMETIC (two-way P agreement 1e-9): {'PASS' if not G3_FAILS else 'FAIL ' + str(G3_FAILS[:3])}")
pj_self = p_joint_pmf(NOBS, NHI, float(NOBS), float(NHI))
g4 = abs(pj_self - 1.0) <= 1e-9
for seed in (31, 101):
    pe, pc, pj = letter_in[(seed, 'landed')]
    g4 &= (pe*pc - 1e-12 <= pj <= 1.0 + 1e-12)
P(f"G24-4 JOINT: P_pmf at mu=(9,2) = {pj_self:.12f}; landed P_pmf within [P_excess*P_cliff, 1] both seeds -> {'PASS' if g4 else 'FAIL'}")

# ---- letter --------------------------------------------------------------------
P("\nLETTER (PREREG-FIX24 Section 5; descriptive; preview disclosed there)")
pe_s = [letter_in[(s, 'landed')][0] for s in (31, 101)]
pc_s = [letter_in[(s, 'landed')][1] for s in (31, 101)]
if min(pe_s) > 0.10:
    main = 'M-NULL'
elif max(pe_s) <= 0.01:
    main = 'M-EXCESS'
elif max(pe_s) <= 0.10 and min(pe_s) > 0.01:
    main = 'M-LEAN'
else:
    main = 'M-SPLIT (seeds straddle a boundary; quote both)'
term = '+TERMINATION' if max(pc_s) <= 0.01 else 'termination unremarkable: the (band, cliff) pair statement, the self-defending reading and the 2026-07-27 relocation are RETRACTED as computed'
pe10 = [letter_in[(s, 'fc', 0.10)][0] for s in (31, 101)]
pe35 = [letter_in[(s, 'fc', 0.35)][0] for s in (31, 101)]
direction = ('COMPANION-CONDITIONAL, DIRECTION INVERTED relative to draft 0.18 (fewer companions -> larger excess)'
             if all(a < b for a, b in zip(pe10, pe35)) else
             'COMPANION-CONDITIONAL, SAME DIRECTION as draft 0.18' if all(a > b for a, b in zip(pe10, pe35)) else
             'companion direction seed-dependent (quote both)')
P(f"  landed matched P_excess = {pe_s[0]:.3f} / {pe_s[1]:.3f};  P_cliff = {pc_s[0]:.3f} / {pc_s[1]:.3f}")
P(f"  P_excess at fcomp 0.10 = {pe10[0]:.3e} / {pe10[1]:.3e};  at 0.35 = {pe35[0]:.3e} / {pe35[1]:.3e}")
P(f"  LETTER: {main}; {term}; {direction}")
vetoed = (not G1_OK) or (not G2)
P(f"  gates: {'ALL PASS -- letter stands' if (G1_OK and G2 and not G3_FAILS and g4) else 'FAILURE(S) above -- see the veto clauses in PREREG-FIX24 Section 4'}")
if vetoed:
    P("  !! G24-1 or G24-2 FAILED: the letter is VETOED by the pre-registration; do not quote it.")
P(f"\ndone ({(time.time()-t0)/60:.1f} min)")
OUT.close()
