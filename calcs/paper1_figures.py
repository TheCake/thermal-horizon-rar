"""PAPER 1 FIGURES (draft 0.18 rebuild -- the corrected world).  Every
plotted number is either computed from the catalog in this script,
recomputed from committed npz tables/cubes, or parsed from a committed
stage output; the provenance dump (data/paper1_figs.txt) lists all of
them.  In-script gates regress the computed values against the record
before any figure is written.

0.18 changes (corrections #22/#23, PREREG-FIX2223.md, round 54):
  - all parse targets re-anchored to the REBUILT stage outputs
    (7K-a/7K-b/7L/9J/7J-g under the construction-cut selection window
    and the pericenter-adaptive integrator);
  - Fig 3b is the amplitude-companion trade panel (fcomp pinned at
    0.10/0.20/0.35; recomputed from the photow3 cubes, regressed
    against the round-54 verification table);
  - Fig 4 of the text (file fig6_phantom) is the before/after window
    design: the width-free velocity-only vs joint-2D amplitudes under
    the pre-correction window (archived 7J-g read, pulled via git) and
    the corrected window;
  - Fig 5 of the text (file fig4_census) carries the three-world inset
    plus the companion-fraction census curve line (stage11d);
  - Fig 2b re-annotated as the withdrawn-calibrator audit record
    (flat-prior mean 2.00, injected-truth return band);
  - explicit utf-8 encodings on every file read (round-10 RISK-4).
The figure files retain their generation-order names: Figures 4, 5, 6
of the text are figs/fig6_phantom, figs/fig4_census, figs/fig5_medians.
Outputs: papers/figs/fig{1..6}*.png/.pdf
"""
import io, math, os, re, csv, subprocess
import numpy as np
# correction #22 (PREREG-FIX2223.md): the model-side selection ceiling is
# the EBRH21 construction cut -- circular 5-Msun form (measured catalog
# edge 2.106 km/s kAU^0.5) + 2*sigma per axis (A8/H4: the sig pool
# carries the 0.5 factor in code and IS the per-axis sigma).
# SEL_LEGACY=1 restores the retired escape form (identity gate only).
import os as _os_sel
V0_CEIL = 2.978 if _os_sel.environ.get('SEL_LEGACY') == '1' else 2.106
CS_CEIL = 2.8284 if _os_sel.environ.get('SEL_LEGACY') == '1' else 2.0
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(HERE))
# ---- stage 4QE (2026-12-14): switches for the corrected edition ------
# With every switch unset this script is the build of draft 0.21: the
# same lines run, the same files are written under the same names.
#   T3_ROT=1  the pair velocities come from calcs/dr4_t3_loader.py with
#             the turn of the east/north axes between the two stars of a
#             pair removed, and every fit quantity comes from tables and
#             cubes on those velocities (helpers and their checks:
#             calcs/stage4qe_figures.py, class Corrected). A panel whose
#             corrected input does not exist yet is not drawn; the file
#             then carries the suffix _waiting. Needs P1F_OUT.
#   P1F_OUT   directory for the figures and for the provenance text
#             (paper1_figs.txt in that directory; unset: papers/figs and
#             data/paper1_figs.txt as before)
#   P1F_GPU=0 no GPU is used: the model curves of Figure 1 are left out
#   P1F_QTAG  tag of the refit queue's outputs (default rot4qe)
#   P1F_7KA, P1F_7L, P1F_11G  with T3_ROT=1 only: model-side texts to
#             read in place of the stored ones (after a rerun at a cell
#             that moved)
import sys
T3ROT = os.environ.pop('T3_ROT', '')
if T3ROT not in ('', '1'):
    raise SystemExit(f"T3_ROT: unknown {T3ROT!r}")
T3ROT = (T3ROT == '1')
FIGDIR = (os.environ.get('P1F_OUT') or 'papers/figs').replace('\\', '/')
PROV = ('data/paper1_figs.txt' if FIGDIR == 'papers/figs'
        else f'{FIGDIR}/paper1_figs.txt')
USE_GPU = os.environ.get('P1F_GPU', '1') != '0'
QTAG = os.environ.get('P1F_QTAG') or 'rot4qe'
F11G, F7KA, F7L = ('data/stage11g_censusmatched.txt',
                   'data/stage7ka_median.txt', 'data/stage7l_step.txt')
if T3ROT:
    if FIGDIR == 'papers/figs':
        raise SystemExit("T3_ROT=1: set P1F_OUT to a directory of its own; "
                         "the figures and the provenance text of draft 0.21 "
                         "are not overwritten")
    F11G = os.environ.get('P1F_11G') or F11G
    F7KA = os.environ.get('P1F_7KA') or F7KA
    F7L = os.environ.get('P1F_7L') or F7L
def SFX(complete):
    """file-name suffix of a figure that is not complete"""
    return '' if complete else '_waiting'
os.makedirs(FIGDIR, exist_ok=True)
L_ = []
def P(s):
    print(s, flush=True)
    L_.append(s)

def openr(p):
    return io.open(p, encoding='utf-8', errors='replace').read()

P("PAPER 1 FIGURES - provenance-gated build (0.18)")
if T3ROT or FIGDIR != 'papers/figs' or not USE_GPU:
    P(f"4QE switches: T3_ROT {'= 1' if T3ROT else 'unset'}; figures to "
      f"{FIGDIR}; GPU {'used' if USE_GPU else 'not used'}")

# ---------------- catalog loader (verbatim 9F construction) ---------
from astropy.io import fits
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
MG_T = np.array([2.6,3.4,4.2,4.8,5.4,6.0,6.83,7.57,8.16,8.82,9.29,10.05,
                 11.21,12.45,14.26])
MS_T = np.array([1.60,1.33,1.12,1.00,0.90,0.82,0.70,0.64,0.57,0.50,0.44,
                 0.37,0.23,0.162,0.102])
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
sig_ok = sig_c[ok]
vc_ok = 0.9417*np.sqrt(Mtot_d/s_d)
P(f"catalog: N = {int(ok.sum())} pairs (expect 14071)")
assert int(ok.sum()) == 14071

# ---------------- Table 1: the sequential cut ladder ----------------
cuts = [
    ("catalog rows", np.ones(len(sep), dtype=bool)),
    ("chance-alignment R < 0.01", Rch < 0.01),
    ("both parallaxes > 5 mas", (plx1 > 5) & (plx2 > 5)),
    ("parallax S/N > 20 (both)",
     (plx1/np.maximum(eplx1, 1e-6) > 20)
     & (plx2/np.maximum(eplx2, 1e-6) > 20)),
    ("parallax consistency < 3 sigma",
     np.abs(plx1-plx2) < 3*np.hypot(eplx1, eplx2)),
    ("separation 200 AU - 50 kAU", (sep > 200) & (sep < 50000)),
    ("main sequence (both, 2.6 < M_G < 14.2)",
     (MG1 > 2.6) & (MG1 < 14.2) & (MG2 > 2.6) & (MG2 < 14.2)),
    ("velocity precision < 0.03 km/s", sigv < 0.03),
]
mrun = np.ones(len(sep), dtype=bool)
P("cut ladder (sequential):")
for nm, m in cuts:
    mrun &= m
    P(f"  {nm}: {int(mrun.sum())}")
assert int(mrun.sum()) == 14071

SBINS = [(0.2,2),(2,6),(6,20),(20,50)]
VE = np.logspace(np.log10(0.02), np.log10(6.0), 21)
GE = np.linspace(0, 90, 7)
NV, NG = 20, 6
vcen = np.sqrt(VE[:-1]*VE[1:]); gcen = 0.5*(GE[:-1]+GE[1:])

# ---------------- anchor statistic + gate ---------------------------
mask_n = (s_d >= 0.2) & (s_d < 2)
mask_w = (s_d >= 6) & (s_d < 30)
B_all = float(np.median(vt_d[mask_w])/np.median(vt_d[mask_n]))
rngb = np.random.default_rng(11)
reps = []
iw = np.where(mask_w)[0]; inn = np.where(mask_n)[0]
for _ in range(2000):
    rw = vt_d[rngb.choice(iw, len(iw))]
    rn = vt_d[rngb.choice(inn, len(inn))]
    reps.append(np.median(rw)/np.median(rn))
ci = np.percentile(reps, [16, 84])
g1 = abs(B_all - 1.0779) <= 0.002
P(f"G-F1 anchor regression: B(all) = {B_all:.4f} vs 9E printed 1.0779 "
  f"-> {'PASS' if g1 else 'FAIL'}; 68% CI [{ci[0]:.3f}, {ci[1]:.3f}]")

# ---------------- census selection + gate ---------------------------
perp = (s_d >= 6) & (gam_d >= 75)
vtp = vt_d[perp]
n_band = int(np.sum((vtp >= 1.414) & (vtp < 1.67)))
n_over = int(np.sum((vtp >= 1.67) & (vtp < 2.2)))
# the all-separation data counts (gamma >= 75 only), for the retired-convention line
vt_all = vt_d[gam_d >= 75]
nb_all_s = int(np.sum((vt_all >= 1.414) & (vt_all < 1.67)))
nh_all_s = int(np.sum((vt_all >= 1.67) & (vt_all < 2.2)))
rows = list(csv.DictReader(io.open('data/ceiling_pairs.csv',
                                   encoding='utf-8', newline='')))
c_band = sum(1 for r in rows if r['band_corr'] == 'band')
c_over = sum(1 for r in rows if r['band_corr'] == 'above'
             and 1.67 <= float(r['vt_corr']) < 2.2)
g2 = (n_band == 9 and n_over == 2 and c_band == 9 and c_over == 2)
P(f"G-F2 census regression: loader band/over = {n_band}/{n_over}; "
  f"CSV = {c_band}/{c_over}; record = 9/2 -> {'PASS' if g2 else 'FAIL'}")

# ---------------- parse committed stage outputs (rebuilt world) -----
# correction #24 (PREREG-FIX24.md, 2026-10-30): the census expectations are
# read from stage11g (model restricted to the census's own separation
# range, s >= 6 kAU); the 7kb/11d all-separation expectations are RETIRED
# for this figure and appear only as the labelled legacy co-read.

# ---- stage 4QE: the corrected pair velocities (T3_ROT=1 only) -------
# Everything above this line ran on the velocities of the inline block,
# so gates G-F1 and G-F2 above are the switch-off point inside this run
# (the block above is left as it was: calcs/stage4qe_modelfree.py
# executes it from this file's text). The corrected velocities come from
# calcs/dr4_t3_loader.py; the anchor and census lines above are then
# executed a second time, from this file's own text, on those arrays.
OFF = {}       # with T3_ROT=1: the values of the uncorrected velocities
C4 = None
if T3ROT:
    sys.path.insert(0, HERE)
    import stage4qe_figures as S4F
    C4 = S4F.Corrected(P, QTAG)
    OFF.update(vt_d=vt_d, gam_d=gam_d, B_all=B_all, ci=ci, n_band=n_band,
               n_over=n_over, vtp=vtp, nb_all_s=nb_all_s, nh_all_s=nh_all_s)
    vt_d, gam_d = C4.velocities(d, dict(
        ok=ok, s_d=s_d, Mtot_d=Mtot_d, vt_d=vt_d, gam_d=gam_d, sig_ok=sig_ok))
    exec(C4.own('mask_n = (s_d >= 0.2)', 'g1 = abs(B_all'))
    g1 = g1 and C4.gate_anchor(OFF, B_all, ci)
    exec(C4.own('perp = (s_d >= 6)', 'rows = list(csv.DictReader('))
    exec(C4.own('rows = list(csv.DictReader(', 'g2 = (n_band == 9',
                swap=("'data/ceiling_pairs.csv'",
                      "'data/ceiling_pairs_rot.csv'")))
    g2 = g2 and C4.gate_census(OFF, n_band, n_over, c_band, c_over,
                               nb_all_s, nh_all_s)
t11g = openr(F11G)
nb_m = [(float(a), float(b), float(pe), float(pc)) for a, b, pe, pc in re.findall(
    r"MATCHED s>=6 \(PRIMARY\) landed\s+mu_band\s+([\d.]+) mu_hi\s+([\d.]+) \| "
    r"P_excess=P\(>=9\) ([\dEe.+-]+) P_deficit=P\(<=9\) [\dEe.+-]+ "
    r"P_cliff=P\(<=2\) ([\dEe.+-]+)", t11g)]
nb_all = [(float(a), float(b)) for a, b in re.findall(
    r"all-bin \(legacy convention\) landed\s+mu_band\s+([\d.]+) mu_hi\s+([\d.]+)", t11g)]
lad = {}   # (fcomp) -> list over seeds of (mu_band, mu_hi, P_excess) at the landed-noise leg
for fv, a, b, pe in re.findall(
        r"fcomp (0\.\d\d) landed fpm[\d.]+ sq[\d.]+ kw[\d.]+\s*\*\s+mu_band\s+([\d.]+) "
        r"mu_hi\s+([\d.]+) \| P_excess=P\(>=9\) ([\dEe.+-]+)", t11g):
    lad.setdefault(float(fv), []).append((float(a), float(b), float(pe)))
boost = {}  # (law, alpha, fcomp) -> list over seeds of (mu_band, mu_hi)
for law, al, fv, a, b in re.findall(
        r"(simple|BE)\s+pinned a=([\d.]+) fc=([\d.]+)\s+\(a=[\d.]+, fc=[\d.]+, fpm=[\d.]+, "
        r"kw=[\d.]+, sq=[\d.]+\) mu_band\s+([\d.]+) mu_hi\s+([\d.]+)", t11g):
    boost.setdefault((law, float(al), float(fv)), []).append((float(a), float(b)))
letter = re.search(r"LETTER: (M-[A-Z]+)", t11g).group(1)
g6 = (len(nb_m) == 2 and len(nb_all) == 2 and set(lad) == {0.0, 0.1, 0.2, 0.35, 0.5}
      and all(len(v) == 2 for v in lad.values()) and len(boost) == 8
      and all(len(v) == 2 for v in boost.values()))
P(f"G-F6 stage11g parse (matched census; letter {letter}): landed matched = "
  f"{[(a, b) for a, b, _, _ in nb_m]}, all-bin = {nb_all} -> {'PASS' if g6 else 'FAIL'}")
assert g6

t7ka = openr(F7KA)
Rn = [float(x) for x in re.findall(
    r"newton       alpha=0\.0 .*?: R = [\d.]+ nat / ([\d.]+) reweighted",
    t7ka)]
prof_ka = re.findall(
    r"prof-(simple|BE)\s+alpha=([\d.]+) .*?: R = [\d.]+ nat / ([\d.]+) "
    r"reweighted", t7ka)
Rboost = [float(r) for _, a, r in prof_ka if float(a) > 0]
cellm = re.search(r"newton       alpha=0\.0 eta=([\d.]+) wr=([\d.]+) "
                  r"fcomp=([\d.]+) fpm=([\d.]+) kw=([\d.]+) sq=([\d.]+)",
                  t7ka)
ETA0, WR0, FC_C, FPM_C, KW_C, SQ_C = (float(cellm.group(i))
                                      for i in range(1, 7))
assert len(Rn) == 2 and len(Rboost) >= 2
P(f"parsed 7K-a: forward newton R = {Rn}; boosted (alpha>0) R = "
  f"{Rboost} (of {len(prof_ka)} profiled rows); cell eta={ETA0} "
  f"wr={WR0} fcomp={FC_C} fpm={FPM_C} kw={KW_C} sq={SQ_C}")

t7l = openr(F7L)
mstep = re.search(r"data step .* = ([\d.]+) \(68% CI ([\d.]+)-([\d.]+)",
                  t7l)
step_d = (float(mstep.group(1)), float(mstep.group(2)),
          float(mstep.group(3)))
step_nb = [float(x) for x in re.findall(
    r"newton-best  alpha=[\d.]+: step = ([\d.]+)", t7l)]
step_boost = [float(s) for _, a, s in re.findall(
    r"boost-(simple|BE)\s+alpha=([\d.]+): step = ([\d.]+)", t7l)
    if float(a) > 0]
assert len(step_nb) == 2 and len(step_boost) >= 2
P(f"parsed 7L: data step = {step_d}; newton steps = {step_nb}; "
  f"boosted (alpha>0) steps = {step_boost}")
if T3ROT:      # the observed step is a data number: the model-free record
    OFF['step_d'] = step_d
    step_d = C4.step(step_d)

t9j = openr('data/stage9j_stdext.txt')
qa = re.findall(r"Q([1-4])-alone full: a_marg = ([\d.]+)", t9j)
dose = np.array([float(v) for _, v in qa]).reshape(4, 4)  # rows =
# (simple 31, BE 31, simple 101, BE 101) in file order; cols = Q1..Q4
mdrop_t = [float(x) for x in re.findall(
    r"M-DROP full: a_marg = ([\d.]+)", t9j)]  # same row order
assert len(mdrop_t) == 4
P(f"parsed 9J dose rows x Q: {dose.tolist()}")
P(f"parsed 9J M-DROP targets: {mdrop_t}")

t9l = openr('data/stage9l_fpmmeter.txt')
mq = re.findall(r"\[seed (\d+)\] Q([1-4]) narrow: .*E\[fpm\] = ([\d.]+)",
                t9l)
meter = {}
for sd, q, v in mq:
    meter.setdefault(int(sd), {})[int(q)] = float(v)
P(f"parsed 9L meter (withdrawn calibrator, audit record): {meter}")
if T3ROT:      # Figure 2b: the meter of the queue's run, parsed as above
    OFF['meter'] = meter
    t9l = C4.meter_text()
    if t9l is None:
        meter = None
    else:
        exec(C4.own('mq = re.findall(', 'P(f"parsed 9L meter'))
        P(f"4QE parsed 9L meter on corrected velocities: {meter}")

# ---------------- Fig 3a recompute (shared combiner, rebuilt tables)
A5 = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
E_GRID = np.array([1.05, 1.3])
prior_eta = -0.5*((E_GRID-1.3)/0.3)**2
NC_STD = 6*4; NC_SHR = 2*3*2
def lse_cells(T, axes, ncells):
    return logsumexp(T, axis=axes) - math.log(ncells)
def marg13(STDF, LNPIv, strata):
    lnZ = np.zeros(13)
    for ai in range(13):
        S = LNPIv[:, None, None, None].copy()
        for qi in strata:
            S = S + lse_cells(STDF[ai, qi], (2, 4), NC_STD)
        lnZ[ai] = logsumexp(S) - math.log(NC_SHR)
    return lnZ
ORDER4 = [('simple', 31), ('BE', 31), ('simple', 101), ('BE', 101)]
posts = {}
g3 = True
for i4, (law, seed) in enumerate(ORDER4):
    z9i = np.load(f'data/stage9i_tables_{seed}_{law}.npz')
    z9j = np.load(f'data/stage9j_tables_{seed}_{law}.npz')
    STDF = np.concatenate([z9i['STD'], z9j['STDX']], axis=0)
    A13 = np.concatenate([z9i['A_FINE'], np.arange(0.7, 1.21, 0.1)])
    zd = marg13(STDF, z9i['LNPI'], [0, 1, 2])
    w = np.exp(zd - logsumexp(zd))
    posts[(law, seed)] = (A13, w)
    am = float(np.sum(w*A13))
    g3 &= abs(am - mdrop_t[i4]) <= 0.002
    P(f"  recomputed M-DROP a_marg [{law} {seed}] = {am:.3f} "
      f"(9J printed {mdrop_t[i4]:.3f})")
P(f"G-F3 9J M-DROP lineage (4 values, <=0.002) -> "
  f"{'PASS' if g3 else 'FAIL'}")
if T3ROT:      # Figures 2a and 3a from the corrected strata tables
    OFF.update(dose=dose, posts=posts)
    dose, posts, _g3c = C4.strata(dose, posts, marg13, ORDER4)
    g3 = g3 and _g3c

# ---------------- Fig 3b recompute (fcomp-pinned, photow3 cubes) ----
# grammar lifted verbatim from calcs/round54_gb.py GB-3 (round-verified)
def refine(x, y):
    i = int(np.nanargmax(y)); v = x[i]
    if 0 < i < len(x)-1:
        c2, c1, _ = np.polyfit(x[i-1:i+2], y[i-1:i+2], 2)
        if c2 < 0:
            v = -c1/(2*c2)
    return v
FIDX = {0.10: 1, 0.20: 2, 0.35: 3}
pin = {}
D2cur = {}
for law, seed in ORDER4:
    c6 = np.load(f'data/stage7j_cube_full_photow3_{seed}_{law}.npy')
    cb = c6 + prior_eta.reshape((1, 2, 1, 1, 1, 1, 1, 1, 1))
    gmax = float(np.nanmax(cb))
    D2cur[(law, seed)] = gmax - float(np.nanmax(cb[:, :, :, 3:4]))
    for fv, fi in FIDX.items():
        sl = cb[:, :, :, fi:fi+1]
        m0 = np.nanmax(sl)
        ex = np.exp(np.nan_to_num(sl-m0, nan=-np.inf))
        lm = np.log(np.maximum(
            ex.sum(axis=tuple(range(1, sl.ndim))), 1e-300)) + m0
        pin[(law, seed, fv)] = (refine(A5, lm), float(lm.max()-lm[0]))
# comparator: round54_gb.txt GB-3 was printed from the pre-A8 cubes
# (sigma allowance 1.4142 per axis); the cubes on disk are the adopted
# CS = 2.0 set, and A8 sanctioned the rebuild at measured impact
# |d alpha| <= 0.04, |d lnL| <= 1.5 with no re-verdict.  The gate
# therefore binds the CURRENT recompute to the committed comparator
# within that sanctioned band; the current values are the operative
# ones (quoted by the paper and plotted below).
tgb = openr('data/round54_gb.txt')
gb3 = re.findall(
    r"\[(simple|BE) (\d+)\] f=0\.10: a=([\d.]+)/([+-][\d.]+)\s+"
    r"f=0\.20: a=([\d.]+)/([+-][\d.]+)\s+f=0\.35: a=([\d.]+)/([+-][\d.]+)"
    r"\s+D2\(0\.35\) = ([+-][\d.]+)", tgb)
assert len(gb3) == 4
g4 = True
for law, sd, a1, d1, a2, d2, a3, d3, d2c in gb3:
    seed = int(sd)
    for fv, at, dt in ((0.10, a1, d1), (0.20, a2, d2), (0.35, a3, d3)):
        av, dv = pin[(law, seed, fv)]
        g4 &= abs(av - float(at)) <= 0.05 and abs(dv - float(dt)) <= 1.5
    # D2 is a DIFFERENCE of two cell maxima (global minus the 0.35
    # slice), so the per-cell sanctioned band propagates to 2 x 1.5.
    g4 &= abs(D2cur[(law, seed)] - float(d2c)) <= 3.0
P("operative fcomp-pinned table (CS = 2.0 cubes): " + "; ".join(
    f"[{l} {s}] " + " ".join(f"{fv:.2f}:{pin[(l, s, fv)][0]:.2f}/"
                             f"{pin[(l, s, fv)][1]:+.1f}"
                             for fv in (0.10, 0.20, 0.35))
    + f" D2(0.35)={D2cur[(l, s)]:+.1f}"
    for l, s in ORDER4))
P(f"G-F4 fcomp-pinned vs round-54 comparator within the A8-sanctioned "
  f"rebuild band (12 cells + D2, a<=0.05, dN<=1.5) -> "
  f"{'PASS' if g4 else 'FAIL'}")
if T3ROT:      # Figure 3b from the older-rule cubes on corrected velocities
    OFF.update(pin=pin, D2cur=D2cur)
    pin, D2cur = C4.pinned(pin, D2cur, ORDER4)   # None while the queue runs

# ---------------- Fig 4 parse: corrected + archived 7J-g reads ------
RX_JG = re.compile(r"\[(simple|BE) (\d+) (2D|vt) (sqfree|sq0)\] "
                   r"a_marg=([\d.]+) dN=([+-]?[\d.]+)")
def parse_jg(txt):
    out = {}
    for lw_, sd, ch, cfg, am, dn in RX_JG.findall(txt):
        out[(lw_, int(sd), ch, cfg)] = (float(am), float(dn))
    return out
jg_new = parse_jg(openr('data/stage7jg_read.txt'))
assert len(jg_new) == 16, jg_new
def garch(path):
    h = subprocess.run(['git', 'rev-list', '-1', '1b123f6^', '--', path],
                       capture_output=True, check=True).stdout \
        .decode().strip()
    raw = subprocess.run(['git', 'show', f'{h}:{path}'],
                         capture_output=True, check=True).stdout
    return raw.decode('utf-8', errors='replace'), h
arch_txt, arch_h = garch('data/stage7jg_read.txt')
jg_old = parse_jg(arch_txt)
assert len(jg_old) == 16, jg_old
P(f"parsed 7J-g: corrected = data/stage7jg_read.txt (16 rows); "
  f"pre-correction = git archive @ {arch_h[:9]} (16 rows)")
def jg_mean(jg, ch, cfg):
    return float(np.mean([jg[(l, s, ch, cfg)][0]
                          for l, s in ORDER4]))
old_gap = jg_mean(jg_old, 'vt', 'sq0') - jg_mean(jg_old, '2D', 'sq0')
new_gap = jg_mean(jg_new, 'vt', 'sq0') - jg_mean(jg_new, '2D', 'sq0')
g5 = (old_gap >= 0.15) and (abs(new_gap) <= 0.10)
P(f"G-F5 phantom structure: archived vt-minus-2D (sq0 mean) = "
  f"{old_gap:+.3f} (phantom, bar >= +0.15); corrected = {new_gap:+.3f} "
  f"(agreement, bar |.| <= 0.10) -> {'PASS' if g5 else 'FAIL'}")
MODEL_7K = MODEL_11G = CELL_KNOWN = True   # the model-side texts stand
if T3ROT:      # Figure 4, right pair: the 7J-g reader on the new cubes
    OFF.update(jg_new=jg_new, new_gap=new_gap)
    _tjg = C4.phantom()                    # None while the queue runs
    jg_new = parse_jg(_tjg) if _tjg is not None else None
    if jg_new is not None:
        assert len(jg_new) == 16, jg_new
        new_gap = jg_mean(jg_new, 'vt', 'sq0') - jg_mean(jg_new, '2D', 'sq0')
        P(f"4QE Figure 4 on corrected velocities: velocity-only minus joint "
          f"(sq0 mean) = {new_gap:+.3f}; the bar of G-F5 for agreement "
          f"(|.| <= 0.10) {'holds' if abs(new_gap) <= 0.10 else 'DOES NOT HOLD'}"
          f" (reported, not a gate)")
    # the cells at which the model side (7K-a, 7L, 11G, Figure 1) is evaluated
    _cl = C4.cells(t7ka, t7l, t11g)
    CELL_KNOWN, MODEL_7K, MODEL_11G = _cl['known'], _cl['m7k'], _cl['m11g']
    if CELL_KNOWN:
        ETA0, WR0, FC_C, FPM_C, KW_C, SQ_C = _cl['fig1']

if not (g1 and g2 and g3 and g4 and g5) or (C4 is not None and not C4.ok):
    P("GATES FAILED - STOP, no figures written")
    if C4 is not None:
        C4.finish(FIGDIR)
    with io.open(PROV, 'w', encoding='utf-8') as f:
        f.write("\n".join(L_)+"\n")
    raise SystemExit(1)

# ================= FIGURES ==========================================
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9,
                     'figure.dpi': 150})
labels = ['simple, r31', 'occupation, r31', 'simple, r101',
          'occupation, r101']
mk = ['o', 's', '^', 'v']

# ---- Fig 2: the dose curve + the withdrawn-calibrator record -------
fig, ax = plt.subplots(1, 2, figsize=(8.2, 3.2))
for i in range(4):
    ax[0].plot([1, 2, 3, 4], dose[i], marker=mk[i], lw=1,
               label=labels[i])
ax[0].set_xticks([1, 2, 3, 4])
ax[0].set_xticklabels(['Q1\n(cleanest)', 'Q2', 'Q3', 'Q4\n(worst)'])
ax[0].set_xlabel('RUWE quartile')
ax[0].set_ylabel(r'marginalized boost amplitude $\alpha$')
ax[0].axhline(0.5, color='k', ls=':', lw=0.8)
ax[0].text(1.02, 0.52, 'excluded on the clean strata', fontsize=7)
ax[0].legend(fontsize=6.5, loc='upper left')
ax[0].set_title('(a) fitted amplitude by astrometric quality')
ax[1].axhspan(1.89, 2.13, color='0.88')
ax[1].axhline(2.00, color='k', ls=':', lw=0.8)
for sd, m_ in (((31, 'o'), (101, 's')) if meter is not None else ()):
    ax[1].plot([1, 2, 3, 4], [meter[sd][q] for q in (1, 2, 3, 4)],
               marker=m_, lw=1, label=f'realization {sd}')
ax[1].text(1.02, 2.015, 'flat-prior mean (2.00)', fontsize=7)
ax[1].text(1.02, 1.905, 'returns from injected truths 1.0-2.4',
           fontsize=7, color='0.35')
ax[1].set_xticks([1, 2, 3, 4])
ax[1].set_xticklabels(['Q1', 'Q2', 'Q3', 'Q4'])
ax[1].set_xlabel('RUWE quartile')
ax[1].set_ylabel(r'$E[f_{\rm pm}]$ (0.2-2 kAU bin)')
ax[1].set_ylim(1.75, 2.5)
if meter is not None:
    ax[1].legend(fontsize=6.5, loc='upper right')
else:
    S4F.waiting_note(ax[1], 'points not drawn:\nwaiting for the meter on\n'
                     'corrected velocities', y=0.80)
ax[1].set_title('(b) narrow-bin diagnostic (withdrawn calibrator)')
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(f'{FIGDIR}/fig2_dosecurve{SFX(meter is not None)}.{ext}')
plt.close(fig)
P("fig2 written (panel b re-annotated as the Section 4.1 audit record)")

# ---- Fig 3: posterior + the amplitude-companion trade --------------
fig, ax = plt.subplots(1, 2, figsize=(8.2, 3.2))
for i, (lw_, sd) in enumerate(ORDER4):
    A13, w = posts[(lw_, sd)]
    ax[0].plot(A13, w, marker=mk[i], ms=3, lw=1, label=labels[i])
ax[0].axvspan(0.5, 1.2, color='0.9')
ax[0].text(0.52, ax[0].get_ylim()[1]*0.9, 'excluded', fontsize=7)
ax[0].set_xlabel(r'$\alpha$')
ax[0].set_ylabel('posterior weight (clean strata)')
ax[0].legend(fontsize=6.5)
ax[0].set_title('(a) clean-strata posterior, measured companion prior')
FPINS = [0.10, 0.20, 0.35]
for i, (lw_, sd) in enumerate(ORDER4 if pin is not None else ()):
    ys = [pin[(lw_, sd, fv)][0] for fv in FPINS]
    ax[1].plot(np.arange(3) + (i-1.5)*0.05, ys, marker=mk[i], ms=4,
               lw=1, label=labels[i])
if pin is not None:
    d10 = [pin[(l, s, 0.10)][1] for l, s in ORDER4]
    ax[1].text(0.06, 0.62, f'+{min(d10):.0f} to +{max(d10):.0f} lnL\n'
               'over Newton', fontsize=7)
    ax[1].text(1.72, 0.045, r'$\alpha = 0$ exactly', fontsize=7)
else:
    S4F.waiting_note(ax[1], 'points not drawn:\nwaiting for the older-rule\n'
                     'fits on corrected velocities')
ax[1].set_xticks(np.arange(3))
# (with T3_ROT=1 the last node carries the name the text gives it: 0.35
# is the face-value photometric rate; the measured fraction is 0.29-0.32)
ax[1].set_xticklabels(['0.10\n(one step below)', '0.20\n(fitted)',
                       '0.35\n(face-value)' if T3ROT else
                       '0.35\n(measured)'], fontsize=7)
ax[1].set_xlabel('companion fraction (pinned)')
ax[1].set_ylabel(r'marginalized $\alpha$ (full sample)')
ax[1].set_ylim(-0.05, 1.0)
if pin is not None:
    ax[1].legend(fontsize=6.5, loc='upper right')
ax[1].set_title('(b) the amplitude-companion trade (Section 6.1)')
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(f'{FIGDIR}/fig3_priorfamily{SFX(pin is not None)}.{ext}')
plt.close(fig)
P("fig3 written (panel b = the fcomp-pinned trade)")

# ---- Fig 5 of the text: the census column (file fig4_census) -------
fig, ax = plt.subplots(figsize=(5.4, 3.4))
be = np.arange(1.0, 2.45, 0.06)
ax.hist(vtp[(vtp >= 1.0) & (vtp < 2.45)], bins=be, color='0.55',
        edgecolor='k', lw=0.4)
ax.axvspan(1.414, 1.67, color='tab:orange', alpha=0.18)
ax.axvspan(1.67, 2.2, color='tab:red', alpha=0.10)
ax.axvline(1.414, color='k', ls='--', lw=0.9)
ax.axvline(1.65, color='k', ls='-', lw=0.9)
ax.text(1.42, ax.get_ylim()[1]*0.92,
        f'forbidden band\nobs {n_band}', fontsize=7)
ax.text(1.70, ax.get_ylim()[1]*0.92,
        f'overshoot\nobs {n_over}', fontsize=7)
def rng2(vals):
    def r(lo, hi):
        return (f"{lo:.0f}" if f"{lo:.0f}" == f"{hi:.0f}"
                else f"{lo:.0f}-{hi:.0f}")
    return (f"({r(min(v[0] for v in vals), max(v[0] for v in vals))}, "
            f"{r(min(v[1] for v in vals), max(v[1] for v in vals))})")
def rng1(vals):
    lo, hi = min(vals), max(vals)
    return f"{lo:.1f}" if f"{lo:.1f}" == f"{hi:.1f}" else f"{lo:.1f}-{hi:.1f}"
def pair1(vals):
    return f"({rng1([v[0] for v in vals])}, {rng1([v[1] for v in vals])})"
nb_m2 = [(a, b) for a, b, _, _ in nb_m]
def rng3(vals):
    lo, hi = min(vals), max(vals)
    return f"{lo:.3f}" if f"{lo:.3f}" == f"{hi:.3f}" else f"{lo:.3f}-{hi:.3f}"
pex = rng3([pe for _, _, pe, _ in nb_m]); pcl = rng3([pc for _, _, _, pc in nb_m])
b05 = {fv: boost[('simple', 0.5, fv)] + boost[('BE', 0.5, fv)] for fv in (0.1, 0.35)}
OBS_T, PGE_T, PLE_T = '(9, 2)', 'P(>=9)', 'P(<=2)'
NEWT_T = pair1(nb_m2)
if T3ROT:      # the observed counts and the tail that belongs to them
    OBS_T, PGE_T, PLE_T, pex = C4.census_labels(OFF, n_band, n_over, nb_m,
                                                rng3, pex)
    # the expectations of the fitted Newton cell rounded once from the
    # unrounded values in the 4QE lines of the stage 11G text (the two
    # decimals parsed above would be rounded a second time)
    NEWT_T = C4.newton_cell(t11g, nb_m, nb_all, lad, b05, NEWT_T, pex, pcl,
                            rng2(nb_all), n_band, n_over)
txt = ("expected (band, overshoot) at s >= 6 kAU,\n"
       f"the census's own range; observed {OBS_T}:\n"
       f"  fitted Newton cell: {NEWT_T}\n"
       f"    {PGE_T} = {pex};  {PLE_T} = {pcl}\n"
       f"  Newton at companion fraction 0.10: {pair1([(a, b) for a, b, _ in lad[0.1]])}\n"
       f"  Newton at 0.35: {pair1([(a, b) for a, b, _ in lad[0.35]])}\n"
       f"  boosted alpha = 0.5 at 0.10: {pair1(b05[0.1])}; at 0.35: {pair1(b05[0.35])}\n"
       f"retired all-separation convention (0.18):\n"
       f"  model {rng2(nb_all)} vs data at all s ({nb_all_s}, {nh_all_s})")
# (with T3_ROT=1 the box sits higher: at 0.62 it hid the top of a bar)
ax.text(0.985, 0.80 if T3ROT else 0.62, txt, transform=ax.transAxes,
        fontsize=6.0, ha='right', va='top',
        bbox=dict(fc='white', ec='0.6', lw=0.5))
ax.set_xlabel(r'$\tilde{v}$ (perpendicular column: '
              r'$s \geq 6$ kAU, $\gamma \geq 75^\circ$)')
ax.set_ylabel('pairs')
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(f'{FIGDIR}/fig4_census{SFX(MODEL_11G)}.{ext}')
plt.close(fig)
P("fig4_census written (Figure 5 of the text; inset = matched-convention "
  "expectations from stage11g: fitted Newton cell, the companion ladder, "
  "boosted alpha = 0.5, and the retired all-separation line)")

# ---- Fig 6 of the text: the median forest (file fig5_medians) ------
fig, ax = plt.subplots(figsize=(6.4, 3.4))
rows5 = [
    ('observed anchor ratio (this work)', B_all, ci[0], ci[1], 'k'),
    ('forward model: fitted Newton cell', np.mean(Rn), min(Rn),
     max(Rn), 'tab:blue'),
    ('forward model: boosted cells', np.mean(Rboost), min(Rboost),
     max(Rboost), 'tab:red'),
    ('Cookson selection: observed step', step_d[0], step_d[1],
     step_d[2], 'k'),
    ('Cookson selection: fitted Newton cell', np.mean(step_nb),
     min(step_nb), max(step_nb), 'tab:blue'),
    ('Cookson selection: boosted cells',
     np.mean(step_boost), min(step_boost), max(step_boost), 'tab:red'),
]
ys = np.arange(len(rows5))[::-1]
for y, (lab, v, lo, hi, c) in zip(ys, rows5):
    ax.errorbar([v], [y], xerr=[[max(v-lo, 0)], [max(hi-v, 0)]],
                fmt='o', ms=4, color=c, capsize=2, lw=1)
    ax.text(0.865, y+0.18, lab, fontsize=7)
ax.axvline(1.0, color='0.6', ls=':', lw=0.8)
ax.set_yticks([])
ax.set_xlabel('median velocity ratio (wide / anchor)')
ax.set_xlim(0.86, 1.22)
ax.set_ylim(-0.6, len(rows5)-0.1)
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(f'{FIGDIR}/fig5_medians{SFX(MODEL_7K)}.{ext}')
plt.close(fig)
P("fig5_medians written (Figure 6 of the text; boosted rows pool the "
  "alpha > 0 profiled cells only)")

# ---- Fig 4 of the text: before/after window (file fig6_phantom) ----
# (with T3_ROT=1 the right pair comes from the older-rule cubes on
# corrected velocities; while they do not exist the figure is not drawn)
if jg_new is not None:
    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    configs = [(jg_old, 'vt', 'velocity-only\n(pre-correction\nwindow)'),
               (jg_old, '2D', 'joint 2D\n(pre-correction\nwindow)'),
               (jg_new, 'vt', 'velocity-only\n(corrected\nwindow)'),
               (jg_new, '2D', 'joint 2D\n(corrected\nwindow)')]
    for i, (lw_, sd) in enumerate(ORDER4):
        ysv = [src[(lw_, sd, ch, 'sq0')][0] for src, ch, _ in configs]
        ax.plot(np.arange(4) + (i-1.5)*0.07, ysv, mk[i], ms=5,
                label=labels[i])
    ax.axvline(1.5, color='0.75', lw=0.8)
    ax.annotate('', xy=(1.08, jg_mean(jg_old, '2D', 'sq0')+0.03),
                xytext=(0.42, jg_mean(jg_old, 'vt', 'sq0')),
                arrowprops=dict(arrowstyle='->', lw=1, color='0.3'))
    ax.text(0.30, 0.56, 'the direction channel\nvetoes the phantom',
            fontsize=7, color='0.25')
    ax.text(2.52, 0.18, 'corrected window:\nchannels agree', fontsize=7,
            color='0.25')
    ax.set_xticks(np.arange(4))
    ax.set_xticklabels([c[2] for c in configs], fontsize=7)
    ax.set_ylabel(r'fitted amplitude $\alpha$ (width-free configuration)')
    ax.axhline(0, color='0.7', lw=0.6)
    ax.set_ylim(-0.05, 1.0)
    ax.legend(fontsize=6.5, loc='upper left')
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig(f'{FIGDIR}/fig6_phantom.{ext}')
    plt.close(fig)
    P("fig6_phantom written (Figure 4 of the text; the before/after "
      "window design, archived leg @ " + arch_h[:9] + ")")
else:
    P("4QE fig6_phantom NOT written (Figure 4 of the text): its right pair "
      "waits for the older-rule fits on corrected velocities")

# ---- Fig 1: data vs the two 7K-a worlds (GPU) ----------------------
# the model curves are drawn only with the GPU and, with T3_ROT=1, only
# once the cell is known on the corrected older-rule cubes
FIG1_MODEL = USE_GPU and CELL_KNOWN
if FIG1_MODEL:
    P("fig1: building model overlays (GPU, corrected integrator)...")
    src = io.open('calcs/stage2b_population.py', encoding='utf-8').read()
    ns = {}
    exec(src.split('# ---------- validation')[0], ns)
    run = ns['run']
else:
    P("4QE fig1: the model curves are NOT built ("
      + ("no GPU in this run" if not USE_GPU else "")
      + ("; " if not USE_GPU and not CELL_KNOWN else "")
      + ("the cell waits for the older-rule fits on corrected velocities"
         if not CELL_KNOWN else "") + "); data histograms only")
GM = 4*np.pi**2; A0_CAN = 7.99e-7
def load_tab(path):
    t = np.load(path); y, b = t[0][::-1], t[1][::-1]
    lny = np.log(y); lny_u = np.linspace(lny[0], lny[-1], 512)
    return lny_u, np.interp(lny_u, lny, b)
LNY_U, TAB_S = load_tab('data/efe_boost_simple_g1p2.npy')
LNY0, DLNY = LNY_U[0], LNY_U[1]-LNY_U[0]
SC2 = (np.array([0.63, 3.46, 11.0, 31.6])/31.6)**2
FLY = np.zeros((NV, NG))
for i in range(NV):
    for j in range(NG):
        FLY[i,j] = (1.0 if (0.5 <= vcen[i] <= 3.0) else 0.0) \
                   * max(30.0-gcen[j], 0.0)
FLY /= max(FLY.sum(), 1e-12)
UNI = np.ones((NV, NG))/(NV*NG)
def build_stratum(pm):
    D2, PLs, UB, FB = [], [], [], []
    for b in SBINS:
        m = (s_d>=b[0])&(s_d<b[1])&pm
        h,_,_ = np.histogram2d(np.clip(vt_d[m],0.021,5.9), gam_d[m],
                               bins=[VE, GE])
        D2.append(h.astype(float))
        PLs.append(sig_ok[m])
        cutp = V0_CEIL/np.sqrt(s_d[m]) + CS_CEIL*sig_ok[m]
        acc = np.array([(vcen[i]*vc_ok[m] <= cutp).mean()
                        if m.sum() else 0.0 for i in range(NV)])
        for tpl, store in ((UNI, UB), (FLY, FB)):
            t = tpl*acc[:,None]
            store.append(t/max(t.sum(), 1e-12))
    ND = [int(h.sum()) for h in D2]
    return D2, PLs, UB, FB, ND
data_2d, noise_pool, UNI_B, FLY_B, NDATA = build_stratum(
    np.ones(len(s_d), dtype=bool))
if T3ROT:      # the histograms drawn are those of the corrected tables' pairs
    C4.hist_check(data_2d)
N = 500_000
FFLY_GRID = np.array([0.05, 0.10]); FC0 = 0.10
KW_GRID = np.array([0.7, 1.0, 1.4])
def build_pop(seed):
    rng = np.random.default_rng(seed)
    p = {}
    u = rng.random(N); lo, hi, g = 0.15, 60.0, -0.6
    p['a_s']  = ((lo**g+u*(hi**g-lo**g))**(1/g))*1e3
    p['u_e']  = rng.random(N)
    p['psi0'] = rng.random(N)*2*np.pi
    nrm = rng.normal(size=(N,3)); nrm /= np.linalg.norm(nrm,axis=1,keepdims=True)
    p['f_ip'] = np.sqrt(np.clip(1-nrm[:,0]**2,0,1))
    p['M_s']  = 0.6+1.8*rng.random(N)
    p['uph']  = rng.random(N)
    xhat = np.zeros((N,3)); xhat[:,0]=1
    ef = xhat-nrm*nrm[:,[0]]
    ef /= np.maximum(np.linalg.norm(ef,axis=1,keepdims=True),1e-12)
    p['ef'] = ef; p['e2'] = np.cross(nrm,ef)
    los = rng.normal(size=(N,3)); los /= np.linalg.norm(los,axis=1,keepdims=True)
    p['los'] = los
    p['u_mix'] = rng.random(N)
    p['pick'] = [rng.integers(0, max(len(noise_pool[bi]),1), N)
                 for bi in range(len(SBINS))]
    p['gn1'], p['gn2'] = rng.normal(size=N), rng.normal(size=N)
    M_h = 0.5*p['M_s']
    p['comp'] = {}
    for k in (1, 2):
        u_q = rng.random(N)
        q = 0.1+0.9*u_q
        logP = rng.normal(5.03, 2.28, N)
        P_yr = 10**logP/365.25
        a_in = (M_h*(1+q)*P_yr**2)**(1/3)
        valid = (a_in < 130.0) & (a_in < p['a_s']/5.0)
        v_orb = 29.78*np.sqrt(M_h*(1+q)/np.maximum(a_in,1e-3))
        u_ = np.pi*2.83/np.maximum(P_yr, 1e-9)
        S = np.where(u_ < 1e-2, 1.0 - u_*u_/10.0,
                     3.0*(np.sin(u_) - u_*np.cos(u_))
                     / np.maximum(u_, 1e-300)**3)
        MGp = np.interp(-np.clip(M_h, MS_T[-1], MS_T[0]), -MS_T, MG_T)
        MGs = np.interp(-np.clip(q*M_h, MS_T[-1], MS_T[0]), -MS_T, MG_T)
        l_ = 10**(-0.4*(MGs-MGp))
        wfac = np.abs(q/(1+q) - l_/(1+l_))
        w = wfac*v_orb*S/4.74047*valid
        wd = rng.normal(size=(N,3)); wd /= np.linalg.norm(wd,axis=1,keepdims=True)
        p['comp'][k] = dict(w=w, wd=wd, uc=rng.random(N),
                            mh=q*M_h*valid, P=P_yr)
    p['gs'] = rng.normal(size=N)
    return p
def e_of_x(p, eta, wr):
    al = np.interp(np.log10(p['a_s']), np.log10([100,500,1000,50000]),
                   [0.6, 1.0, eta, eta])
    e_pow = 0.95*p['u_e']**(1/(1+al))
    erf = 0.95
    e_rad = erf+(0.995-erf)*p['u_e']
    return np.where(p['u_mix'] < wr, e_rad, e_pow)
def vp_c(p, e_s, tab_a):
    a_s, M_s = p['a_s'], p['M_s']
    rp, ra = a_s*(1-e_s), a_s*(1+e_s)
    xg, wg = np.polynomial.legendre.leggauss(32)
    lo_, hi_ = np.log(rp), np.log(ra)
    lr = 0.5*(hi_-lo_)[:,None]*xg[None,:] + 0.5*(hi_+lo_)[:,None]
    r = np.exp(lr)
    gN = GM*M_s[:,None]/r**2
    bst = np.interp(np.log(gN/A0_CAN), LNY_U, tab_a, right=1.0)
    dPhi = np.sum(wg[None,:]*bst*gN*r, axis=1)*0.5*(hi_-lo_)
    return np.sqrt(np.maximum(2*dPhi/(1-(rp/ra)**2), 0))
def project(p, o):
    ef, e2, los = p['ef'], p['e2'], p['los']
    s3 = o[:,0,None]*ef+o[:,1,None]*e2
    v3 = o[:,2,None]*ef+o[:,3,None]*e2
    ssky = s3-los*np.sum(s3*los,axis=1,keepdims=True)
    vsky = v3-los*np.sum(v3*los,axis=1,keepdims=True)
    smag = np.linalg.norm(ssky,axis=1)
    b1 = ssky/np.maximum(smag[:,None],1e-12)
    b2 = np.cross(los, b1)
    b2 /= np.maximum(np.linalg.norm(b2,axis=1,keepdims=True),1e-12)
    vpar = np.sum(vsky*b1,axis=1)
    vper = np.sum(vsky*b2,axis=1)
    return smag, vpar, vper
def pp_at_cell(p, prj, fcm, ff, fpm, kwv, sqv):
    smag, vpar, vper = prj
    s_kau = smag/1e3
    pps = []
    for bi, b in enumerate(SBINS):
        idx = np.where((s_kau>=b[0])&(s_kau<b[1]))[0]
        vc = 2*np.pi*np.sqrt(p['M_s'][idx]/smag[idx])
        sg0 = noise_pool[bi][p['pick'][bi][idx] % len(noise_pool[bi])]/4.74047
        g1_i, g2_i = p['gn1'][idx], p['gn2'][idx]
        sk_i = s_kau[idx]
        gk_full = p['gs'][idx]
        cvp = np.zeros(len(idx)); cvq = np.zeros(len(idx))
        mh_tot = np.zeros(len(idx))
        for k in (1, 2):
            c = p['comp'][k]
            act = c['uc'][idx] < fcm
            mh_tot += act*c['mh'][idx]
            cvp += act*c['w'][idx]*c['wd'][idx,0]
            cvq += act*c['w'][idx]*c['wd'][idx,1]
        boost = np.sqrt(1+mh_tot/p['M_s'][idx])
        vp_a = vpar[idx] + kwv*cvp
        vq_a = vper[idx] + kwv*cvq
        vp_n = vp_a*boost + g1_i*sg0*fpm
        vq_n = vq_a*boost + g2_i*sg0*fpm
        vmag = np.hypot(vp_n, vq_n)
        keep = vmag*4.74047 <= (V0_CEIL/np.sqrt(sk_i)
                                + CS_CEIL*sg0*4.74047)
        vtn = (vmag/vc)[keep]
        gmn = np.degrees(np.arccos(np.clip(
            np.abs(vp_n[keep])/np.maximum(vmag[keep], 1e-12), 0, 1)))
        gk = gk_full[keep]
        vts = vtn*np.exp(sqv*gk)
        h,_,_ = np.histogram2d(np.clip(vts,0.021,5.9), gmn,
                               bins=[VE, GE])
        p0 = np.maximum(h/max(h.sum(),1), 1e-5)
        p0 /= p0.sum()
        wch = min(FC0*SC2[bi], 0.5)
        wfl = min(ff*SC2[bi], 0.5)
        wtot = min(wch+wfl, 0.6)
        mixc = (wch*UNI_B[bi] + wfl*FLY_B[bi])/(wch+wfl)
        pp = (1-wtot)*p0 + wtot*mixc
        pps.append(pp)
    return pps
pps = {}
if FIG1_MODEL:
    pf = build_pop(31)
    e_f = e_of_x(pf, ETA0, WR0)
for lab, al in ((('newton', 0.0), ('boost', 0.5)) if FIG1_MODEL else ()):
    tab_a = 1.0 + al*(TAB_S-1.0)
    vp_f = vp_c(pf, e_f, tab_a)
    o_f = run(pf['a_s'], e_f, pf['psi0'], pf['f_ip'], pf['M_s'],
              pf['uph'], 8, 2500, 5, a0=A0_CAN, tab=tab_a,
              lny0=LNY0, dlny=DLNY, vp=vp_f)
    prj = project(pf, o_f)
    pps[lab] = pp_at_cell(pf, prj, FC_C, 0.05, FPM_C, KW_C, SQ_C)
    P(f"  {lab} overlay done")
fig, ax = plt.subplots(2, 4, figsize=(10.2, 4.6))
for bi, b in enumerate(SBINS):
    nd = data_2d[bi].sum()
    dv = data_2d[bi].sum(axis=1)
    dg = data_2d[bi].sum(axis=0)
    ax[0, bi].step(vcen, dv, where='mid', color='k', lw=1,
                   label='data')
    ax[1, bi].step(gcen, dg, where='mid', color='k', lw=1)
    for lab, c in ((('newton', 'tab:blue'), ('boost', 'tab:red'))
                   if FIG1_MODEL else ()):
        mv = pps[lab][bi].sum(axis=1)*nd
        mg = pps[lab][bi].sum(axis=0)*nd
        ax[0, bi].plot(vcen, mv, color=c, lw=1,
                       label=('fitted Newton cell' if lab == 'newton'
                              else r'boosted cell ($\alpha=0.5$)'))
        ax[1, bi].plot(gcen, mg, color=c, lw=1)
    ax[0, bi].set_xscale('log')
    ax[0, bi].set_title(f'{b[0]}-{b[1]} kAU')
    ax[0, bi].set_xlabel(r'$\tilde{v}$')
    ax[1, bi].set_xlabel(r'$\gamma$ (deg)')
    if bi == 0:
        ax[0, bi].set_ylabel('pairs')
        ax[1, bi].set_ylabel('pairs')
        ax[0, bi].legend(fontsize=6)
if not FIG1_MODEL:
    ax[1, 0].text(0.97, 0.92, 'model curves not drawn (waiting)',
                  transform=ax[1, 0].transAxes, ha='right', fontsize=6,
                  color='0.4')
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(f'{FIGDIR}/fig1_vgamma{SFX(FIG1_MODEL)}.{ext}')
plt.close(fig)
if FIG1_MODEL:
    P("fig1 written (overlays at the 7K-a printed cell, realization 31, "
      "simple family, corrected window + integrator; ffly = 0.05 disclosed)")
if T3ROT and FIG1_MODEL:
    P(f"4QE fig1: with T3_ROT=1 the cell of the overlays is the Newton-best "
      f"cell of the older-rule cube on corrected velocities: eta={ETA0} "
      f"wr={WR0} fcomp={FC_C} fpm={FPM_C} kw={KW_C} sq={SQ_C}")
if C4 is not None:
    C4.finish(FIGDIR)

with io.open(PROV, 'w', encoding='utf-8') as f:
    f.write("\n".join(L_)+"\n")
print("\nsaved: " + PROV)
