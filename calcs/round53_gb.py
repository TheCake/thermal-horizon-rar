"""
ROUND 53 -- GB (post-report verification half).

Re-computes every load-bearing NEW number in REVIEW-ROUND53-OPUS.md
with my own implementations and seeds before adoption (standing
memory rule: verify reviewer math). Numbers his report shares with
the committed diagnostics (D2/D3/D7/D8/D9/D10 values, EDGE leg-A
decomposition, polar cells, conditional p's) are already
double-computed and are not repeated here.

  GB-1  the H2 load-bearer: pull-level axis-scan spread vs per-axis
        exchangeability spread (his 0.0775 vs 0.0736 leg A, ratio
        1.053; leg R 0.0629 vs 0.0678, 0.927)
  GB-2  dipole-coherence predictions (his -0.0242/+0.0369 leg A,
        |dn| 0.445; leg F +0.0494/+0.1280, 1.016; leg R
        +0.0055/+0.0666, 0.651)
  GB-3  the Sculptor/censoring ladder (his 0.0312 -> 0.0449 ->
        0.0385 -> 0.0631 -> 0.1098 -> 0.1436; contrast invariance
        under IVW blocking, +0.1880 exact)
  GB-4  leg-R provenance decomposition (his +0.1484 / +0.1586 /
        +0.1471 / mix -0.00751)
  GB-5  leg-F Zhou contrast +0.1553 (53/18) + the three CMB
        contrasts (-0.1236 / -0.0997 / -0.0833)
  GB-6  EDGE decompositions legs F and R (his 16 EDGE 0.3095 ->
        0.2355; 25 EDGE 0.2911 -> 0.2340)
  GB-7  the Clopper-Pearson / MC-interval construction
        ([0.0051, 0.0324]; x3 [0.015, 0.097]) + 1 - 0.95^11 = 0.43
  GB-8  u-unidentifiability spot (minus-half refit from u = 0
        start: la0 stable, u ~ 0)
  GB-9  git forensics: A4 text + run-3 record + stage script in ONE
        commit (e3172a3); the 24-vs-14 printed-test count

-> data/round53_gb.txt
"""
import csv, math, os, re, subprocess, sys
import numpy as np
from scipy.stats import beta as _beta

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)

OUT = []
def P(s=""):
    print(s, flush=True)
    OUT.append(s)

def save():
    with open('data/round53_gb.txt', 'w', encoding='utf-8') as f:
        f.write("\n".join(OUT) + "\n")

P("ROUND 53 GB -- reviewer-number verification (own code, own seeds)")
P("")
fails = []
def chk(name, cond, msg):
    P(f"  {name}: {msg} -> {'CONFIRMED' if cond else 'MISMATCH'}")
    if not cond: fails.append(name)

D2R = math.pi/180
def nvec(l, b):
    return np.array([math.cos(b*D2R)*math.cos(l*D2R),
                     math.cos(b*D2R)*math.sin(l*D2R),
                     math.sin(b*D2R)])
ZHOU = nvec(175.5, -6.5); CMB = nvec(264.02, 48.25)

ROWS = {}
with open('data/stage10z_map.csv') as f:
    for r in csv.DictReader(l for l in f if not l.startswith('#')):
        ROWS.setdefault(r['leg'], []).append(
            (r['sparc_name'], float(r['l_deg']), float(r['b_deg']),
             float(r['D_mpc']), float(r['pull_dex']),
             float(r['sigma_dex']), r['flags']))

def leg_arrays(tag):
    rs = ROWS[tag]
    nm = [r[0] for r in rs]
    X = np.vstack([nvec(r[1], r[2]) for r in rs])
    d = np.array([r[4] for r in rs])
    s = np.array([r[5] for r in rs])
    fl = [r[6] for r in rs]
    return nm, X, d, s, fl

def spop(d, s):
    lo, hi = 0.0, 2.0
    for _ in range(60):
        mid = 0.5*(lo + hi)
        w = 1.0/(s*s + mid*mid)
        mu = np.sum(w*d)/np.sum(w)
        if np.sum(w*(d - mu)**2) > len(d) - 1:
            lo = mid
        else:
            hi = mid
    return 0.5*(lo + hi)

def ivw_contrast(d, w, mask_minus):
    return (float(np.sum(w[~mask_minus]*d[~mask_minus])
                  / np.sum(w[~mask_minus]))
            - float(np.sum(w[mask_minus]*d[mask_minus])
                    / np.sum(w[mask_minus])))

# ---------------- GB-1: axis-scan vs exchangeability spread ---------
P("-- GB-1 pull-level null spreads (H2's load-bearer) --")
rng = np.random.default_rng(818181)
for tag, exp_scan, exp_exch, expr in (('A', 0.0775, 0.0736, 1.053),
                                      ('R', 0.0629, 0.0678, 0.927)):
    nm, X, d, s, fl = leg_arrays(tag)
    w = 1.0/s**2
    # 1000 admissible axes (min-side >= 8), IVW contrast per axis
    cs = []
    while len(cs) < 1000:
        z = rng.uniform(-1, 1); ph = rng.uniform(0, 2*math.pi)
        ax = np.array([math.sqrt(1-z*z)*math.cos(ph),
                       math.sqrt(1-z*z)*math.sin(ph), z])
        m = (X @ ax) <= 0
        if min(m.sum(), (~m).sum()) < 8:
            continue
        cs.append(ivw_contrast(d, w, m))
    sd_scan = float(np.std(cs))
    # exchangeability spread at 50 of those axes, 2000 perms each
    # (UMa = the D=18.00 block, frozen when it cannot fit the
    # minority; permute the rest)
    isuma = np.array([abs(r[3] - 18.0) < 1e-6 for r in ROWS[tag]])
    idxfree = np.where(~isuma)[0]
    sds = []
    for k in range(50):
        z = rng.uniform(-1, 1); ph = rng.uniform(0, 2*math.pi)
        ax = np.array([math.sqrt(1-z*z)*math.cos(ph),
                       math.sqrt(1-z*z)*math.sin(ph), z])
        m0 = (X @ ax) <= 0
        nmin = int(min(m0.sum(), (~m0).sum()))
        if nmin < 8:
            continue
        minority_is_neg = m0.sum() <= (~m0).sum()
        vals = np.empty(2000)
        mask = np.zeros(len(d), bool)
        for i in range(2000):
            pick = rng.choice(idxfree, size=nmin, replace=False)
            mask[:] = False; mask[pick] = True
            vals[i] = ivw_contrast(d, w, mask)
        sds.append(float(np.std(vals)))
    sd_exch = float(np.mean(sds))
    ratio = sd_scan/sd_exch
    chk(f'GB-1{tag}',
        abs(sd_scan - exp_scan) <= 0.006
        and abs(sd_exch - exp_exch) <= 0.006
        and abs(ratio - expr) <= 0.12,
        f"leg {tag}: scan SD {sd_scan:.4f} (rev {exp_scan}), exch SD "
        f"{sd_exch:.4f} (rev {exp_exch}), ratio {ratio:.3f} "
        f"(rev {expr})")

# ---------------- GB-2: dipole-coherence predictions ----------------
P(""); P("-- GB-2 dipole-coherence (contrast predicted by the "
        "cell's own fitted dipole) --")
def units_of(tag):
    nm, X, d, s, fl = leg_arrays(tag)
    isuma = np.array([abs(r[3] - 18.0) < 1e-6 for r in ROWS[tag]])
    du, su, Xu = [], [], []
    for i in range(len(d)):
        if isuma[i]:
            continue
        du.append(d[i]); su.append(s[i]); Xu.append(X[i])
    if isuma.any():
        wU = 1.0/s[isuma]**2
        du.append(float(np.sum(wU*d[isuma])/np.sum(wU)))
        su.append(math.sqrt(1.0/np.sum(wU)))
        Xu.append((wU[:, None]*X[isuma]).sum(0)/np.sum(wU))
    return np.array(du), np.array(su), np.vstack(Xu)

EXP2 = {'A': (-0.0242, 0.0369, 0.445, ZHOU),
        'F': (0.0494, 0.1280, 1.016, ZHOU),
        'R': (0.0055, 0.0666, 0.651, ZHOU)}
for tag, (e_sp, e_ivw, e_dn, ax) in EXP2.items():
    nm, X, d, s, fl = leg_arrays(tag)
    w2 = 1.0/s**2
    m = (X @ ax) <= 0
    for wtag, expv, wts, du, Xu in (
            ('s_pop-unit', e_sp, None, None, None),
            ('IVW-galaxy', e_ivw, w2, d, X)):
        if wtag == 's_pop-unit':
            du_, su_, Xu_ = units_of(tag)
            sp = spop(du_, su_)
            wts_ = 1.0/(su_*su_ + sp*sp)
            du, Xu, wts = du_, Xu_, wts_
        Xd = np.column_stack([np.ones(len(du)), Xu])
        beta, *_ = np.linalg.lstsq(Xd*np.sqrt(wts)[:, None],
                                   du*np.sqrt(wts), rcond=None)
        A = beta[1:]
        npl = (X[~m]*w2[~m, None]).sum(0)/np.sum(w2[~m])
        nmi = (X[m]*w2[m, None]).sum(0)/np.sum(w2[m])
        pred = float(A @ (npl - nmi))
        dn = float(np.linalg.norm(npl - nmi))
        ok = abs(pred - expv) <= 0.012
        if wtag == 's_pop-unit':
            okdn = abs(dn - e_dn) <= 0.02
            chk(f'GB-2{tag}dn', okdn, f"leg {tag} |dn|(IVW) = "
                f"{dn:.3f} (rev {e_dn})")
        chk(f'GB-2{tag}{wtag[:3]}', ok,
            f"leg {tag} pred[{wtag}] = {pred:+.4f} (rev {expv:+.4f})")

# ---------------- GB-3: the Sculptor/censoring ladder ---------------
P(""); P("-- GB-3 the leg-A blocking/censoring ladder (own seed "
        "919191, 4000 perms/row) --")
nm, X, d, s, fl = leg_arrays('A')
w2 = 1.0/s**2
isuma = np.array([abs(r[3] - 18.0) < 1e-6 for r in ROWS['A']])
m = (X @ ZHOU) <= 0
SCU = {'NGC0055', 'NGC7793', 'UGCA442'}
EDGEM = np.array(['EDGE' in f for f in fl])
iscu = np.array([n in SCU for n in nm])
i5907 = np.array([n == 'NGC5907' for n in nm])

def ladder_p(keep, blocks, seed, nperm=4000):
    """exchangeability p of the IVW Zhou contrast on the kept set,
    with 'blocks' = list of boolean masks (each moves as one unit);
    singletons = everything else non-UMa; UMa frozen (cannot fit the
    minority)."""
    kd, kw, km = d[keep], w2[keep], m[keep]
    kuma = isuma[keep]
    kblocks = []
    used = kuma.copy()
    for b in blocks:
        bb = b[keep] & ~kuma
        if bb.sum() >= 2:
            kblocks.append(np.where(bb)[0])
            used |= bb
    singles = np.where(~used)[0]
    units = [[i] for i in singles] + [list(b) for b in kblocks]
    unit_min = [all(km[i] for i in u) for u in units]
    n_min_units = sum(unit_min)
    c_sky = ivw_contrast(kd, kw, km)
    rngl = np.random.default_rng(seed)
    nex = 0
    for _ in range(nperm):
        pick = rngl.choice(len(units), size=n_min_units,
                           replace=False)
        mask = np.zeros(len(kd), bool)
        for j in pick:
            mask[units[j]] = True
        if abs(ivw_contrast(kd, kw, mask)) >= abs(c_sky):
            nex += 1
    return c_sky, (1 + nex)/(1 + nperm)

allk = np.ones(len(d), bool)
rows3 = [
    ('baseline (prereg blocking)', allk, [], 0.0312),
    ('Sculptor-3 blocked', allk, [iscu], 0.0449),
    ('2 EDGE-censored dropped', allk & ~(EDGEM & m), [], 0.0385),
    ('Sculptor blocked + EDGE dropped', allk & ~(EDGEM & m), [iscu],
     0.0631),
    ('NGC5907 dropped', allk & ~i5907, [], 0.1098),
    ('Sculptor blocked + NGC5907 dropped', allk & ~i5907, [iscu],
     0.1436)]
for lab, keep, blocks, expp in rows3:
    c, p = ladder_p(keep, blocks, 919191)
    tol = 3*math.sqrt(max(expp*(1-expp), 1e-4)/4000) + 0.004
    chk(f'GB-3[{lab[:18]}]', abs(p - expp) <= tol,
        f"{lab}: contrast {c:+.4f}, p = {p:.4f} (rev {expp}, "
        f"tol {tol:.4f})")
cb, _ = ladder_p(allk, [iscu], 1)
chk('GB-3inv', abs(cb - ivw_contrast(d, w2, m)) < 1e-12,
    f"IVW contrast invariant under Sculptor blocking "
    f"({cb:+.4f} vs {ivw_contrast(d, w2, m):+.4f})")

# ---------------- GB-4: leg-R provenance decomposition --------------
P(""); P("-- GB-4 leg-R provenance decomposition --")
nmR, XR, dR, sR, flR = leg_arrays('R')
FNAMES = {r[0] for r in ROWS['F']}
isF = np.array([n in FNAMES for n in nmR])
w2R = 1.0/sR**2
mR = (XR @ ZHOU) <= 0
cA = ivw_contrast(dR[~isF], w2R[~isF], mR[~isF])
cF = ivw_contrast(dR[isF], w2R[isF], mR[isF])
dcen = dR.copy()
for sel in (isF, ~isF):
    mu = float(np.sum(w2R[sel]*dR[sel])/np.sum(w2R[sel]))
    dcen[sel] = dR[sel] - mu
c0 = ivw_contrast(dcen, w2R, mR)
call = ivw_contrast(dR, w2R, mR)
mix = call - c0
chk('GB-4A', abs(cA - 0.1484) <= 0.003,
    f"A-members contrast {cA:+.4f} (rev +0.1484)")
chk('GB-4F', abs(cF - 0.1586) <= 0.003,
    f"F-members contrast {cF:+.4f} (rev +0.1586)")
chk('GB-4z', abs(c0 - 0.1471) <= 0.003,
    f"zero-points-removed contrast {c0:+.4f} (rev +0.1471)")
chk('GB-4mix', abs(mix - (-0.00751)) <= 0.004,
    f"mix contribution {mix:+.5f} (rev -0.00751)")

# ---------------- GB-5: leg-F contrast + CMB family -----------------
P(""); P("-- GB-5 leg-F Zhou contrast + the CMB contrasts --")
nmF, XF, dF, sF, flF = leg_arrays('F')
w2F = 1.0/sF**2
mF = (XF @ ZHOU) <= 0
cFz = ivw_contrast(dF, w2F, mF)
chk('GB-5F', abs(cFz - 0.1553) <= 0.003 and int(mF.sum()) == 18,
    f"leg F Zhou contrast {cFz:+.4f} ({int((~mF).sum())}/"
    f"{int(mF.sum())}) (rev +0.1553, 53/18)")
for tag, exp in (('A', -0.1236), ('F', -0.0997), ('R', -0.0833)):
    nm_, X_, d_, s_, _ = leg_arrays(tag)
    m_ = (X_ @ CMB) <= 0
    c_ = ivw_contrast(d_, 1.0/s_**2, m_)
    chk(f'GB-5cmb{tag}', abs(c_ - exp) <= 0.003,
        f"leg {tag} CMB contrast {c_:+.4f} (rev {exp:+.4f})")

# ---------------- GB-6: EDGE decompositions F and R -----------------
P(""); P("-- GB-6 EDGE decompositions (legs F, R) --")
for tag, nE, sdall, sdno in (('F', 16, 0.3095, 0.2355),
                             ('R', 25, 0.2911, 0.2340)):
    nm_, X_, d_, s_, fl_ = leg_arrays(tag)
    e_ = np.array(['EDGE' in f for f in fl_])
    chk(f'GB-6{tag}',
        int(e_.sum()) == nE and abs(float(d_.std()) - sdall) <= 0.0005
        and abs(float(d_[~e_].std()) - sdno) <= 0.0005,
        f"leg {tag}: {int(e_.sum())} EDGE (rev {nE}); SD "
        f"{d_.std():.4f} -> {d_[~e_].std():.4f} (rev {sdall} -> "
        f"{sdno})")

# ---------------- GB-7: interval arithmetic -------------------------
P(""); P("-- GB-7 Clopper-Pearson / family arithmetic --")
lo = _beta.ppf(0.025, 1, 200)
hi = _beta.ppf(0.975, 2, 199)
p_lo, p_hi = (1 + 200*lo)/201, (1 + 200*hi)/201
chk('GB-7cp', abs(lo - 0.0001) <= 2e-4 and abs(hi - 0.0275) <= 0.002
    and abs(3*p_lo - 0.015) <= 0.002 and abs(3*p_hi - 0.097) <= 0.005,
    f"rate CI [{lo:.4f}, {hi:.4f}]; implied p_rot "
    f"[{p_lo:.4f}, {p_hi:.4f}]; x3 [{3*p_lo:.3f}, {3*p_hi:.3f}] "
    f"(rev [0.015, 0.097])")
chk('GB-7fam', abs((1 - 0.95**11) - 0.4312) <= 0.002,
    f"1 - 0.95^11 = {1-0.95**11:.4f} (rev 0.43)")

# ---------------- GB-8: u-unidentifiability spot --------------------
P(""); P("-- GB-8 u-unidentifiability in the leg-A minority half --")
SRCZ = open(os.path.join(HERE, 'stage10z_dipole.py'),
            encoding='utf-8').read()
cutz = SRCZ.index("if MODE == 'gates':")
NS = {'__name__': 'stage10z_defs',
      '__file__': os.path.join(HERE, 'stage10z_dipole.py')}
_argv = sys.argv
sys.argv = ['stage10z_dipole.py', 'sky']
exec(compile(SRCZ[:cutz], 'stage10z_defs', 'exec'), NS)
sys.argv = _argv
NS['OUTFILE'] = 'data/round53_gb_execguard.txt'
W = NS['W']; LEGA = NS['LEGA']
build_sub, fit_deep, nu_be = NS['build_sub'], NS['fit_deep'], NS['nu_be']
hemi_split = NS['hemi_split']
parent = fit_deep(build_sub(W, list(LEGA)), nu_be)
plus, minus = hemi_split(LEGA, NS['AXES']['Zhou17'])
subm = build_sub(W, list(minus))
f1 = fit_deep(subm, nu_be, th0=list(parent.x))
th0b = list(parent.x); th0b[3] = 0.0
f2 = fit_deep(subm, nu_be, th0=th0b)
chk('GB-8', abs(f1.x[3]) <= 1e-4 and abs(f2.x[3]) <= 1e-4
    and abs(f1.x[0] - f2.x[0]) <= 1e-5,
    f"minus-half u = {f1.x[3]:+.6f} / {f2.x[3]:+.6f} (two starts); "
    f"la0 gap {abs(f1.x[0]-f2.x[0]):.1e} (rev: u ~ +-1e-6, la0 "
    f"stable 3.6e-7)")

# ---------------- GB-9: git forensics + test count ------------------
P(""); P("-- GB-9 A4 same-commit flag + the printed-test count --")
show = subprocess.run(['git', 'show', '--stat', '--format=%H %ci',
                       'e3172a3'], capture_output=True, text=True
                      ).stdout
hasA4 = 'PREREG-DIPOLE-10Z.md' in show
hasG3 = 'data/stage10z_gates.txt' in show
hasSc = 'calcs/stage10z_dipole.py' in show
chk('GB-9git', hasA4 and hasG3 and hasSc,
    f"e3172a3 touches prereg(A4) = {hasA4}, gates.txt(run 3) = "
    f"{hasG3}, stage script = {hasSc} (rev: all in one commit)")
SKY = open('data/stage10z_skyread.txt', encoding='utf-8').read()
nproj = len(re.findall(r"axis \S+\s*: A\.d =", SKY))
chk('GB-9count', nproj == 15,
    f"printed projections = {nproj} (registered 6; rev 15)")

P("")
P(f"GB: {'ALL REVIEWER NUMBERS CONFIRMED' if not fails else 'MISMATCHES: ' + ', '.join(fails)}")
save()
sys.exit(1 if fails else 0)
