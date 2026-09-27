"""
STAGE 10Z -- POST-SKY PRE-ROUND DIAGNOSTICS (round-53 input).

STATUS: POST-HOC. Everything in this file was designed AFTER the sky
read (commit 7f044be) and BEFORE the review round, exactly as announced
in the post-sky report: these are the named pre-round diagnostics for
the hemisphere-layer hot cell (leg A Zhou axis Delta_la0 = +0.1490 at
p_rot = 0.0100; leg R +0.2106 at 0.0199) and the branch-grammar
arbitration. Nothing here edits the stage outputs, the letter print,
or the prereg. The round weighs these; they carry no letter authority
of their own.

  D0  wiring regression: parents + pulls reproduce the committed
      sky read (parse-compare, never retype)
  D1  pull-predicted hemisphere contrast at fixed axes (ZERO fits) --
      does the +0.149 live in the pulls, or in the per-half co-moving
      globals (f, s_int, u) that only the refit layer frees?
  D2  seeded null-axis regeneration (uniform_axes 200 @ 4343, exact
      re-run) with per-axis (Delta, split) logging -> split-balance-
      CONDITIONED p at the Zhou axis + conditioned replication level
  D3  fixed-axis jackknife (drop-one) influence lists at the Zhou axis
  D4  fixed-axis world nulls at the Zhou axis: licensed ISO world and
      a dispersion-MATCHED ISO world (single joint noise inflation
      kappa = sky pull SD / world-realized pull SD; post-hoc
      calibration, labeled)
  D5  per-half fitted globals at the Zhou axis
  D6  minority-hemisphere rosters

-> data/stage10z_diag.txt
"""
import csv, math, os, re, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)

# ---------------- inherit the stage's own definitions ----------------
# exec of calcs/stage10z_dipole.py truncated ahead of its first mode
# block: identical engine, coords, pull/hemi/mock machinery -- nothing
# re-typed.  argv is faked to 'sky' for the MODE assert only; OUTFILE
# is immediately re-pointed so no stage output can be touched.
SRCZ = open(os.path.join(HERE, 'stage10z_dipole.py'),
            encoding='utf-8').read()
cutz = SRCZ.index("if MODE == 'gates':")
NS = {'__name__': 'stage10z_defs',
      '__file__': os.path.join(HERE, 'stage10z_dipole.py')}
_argv = sys.argv
sys.argv = ['stage10z_dipole.py', 'sky']
exec(compile(SRCZ[:cutz], 'stage10z_defs', 'exec'), NS)
sys.argv = _argv
NS['OUTFILE'] = 'data/stage10z_diag_execguard.txt'   # never written

W = NS['W']; LEGA = NS['LEGA']; FLOW = NS['FLOW']; LEGR = NS['LEGR']
NAME = NS['NAME']; DMPC = NS['DMPC']; ISUMA = NS['ISUMA']
NPOS = NS['NPOS']; AXES = NS['AXES']; COORD = NS['COORD']
build_sub, fit_deep, nu_be = NS['build_sub'], NS['fit_deep'], NS['nu_be']
h0_of_a0 = NS['h0_of_a0']
pull_profile, leg_arrays = NS['pull_profile'], NS['leg_arrays']
s_pop_of = NS['s_pop_of']
hemi_split, hemi_tasks = NS['hemi_split'], NS['hemi_tasks']
uniform_axes, mock_sub = NS['uniform_axes'], NS['mock_sub']
S_INT_SKY, RHO_SKY = NS['S_INT_SKY'], NS['RHO_SKY']

from fitpool import run_tasks
assert 'GATE PASS' in open('data/fitpool_gate.txt', encoding='utf-8').read()

OUT = []
def P(s=""):
    print(s, flush=True)
    OUT.append(s)

def save():
    with open('data/stage10z_diag.txt', 'w', encoding='utf-8') as f:
        f.write("\n".join(OUT) + "\n")

t00 = time.time()
SKY = open('data/stage10z_skyread.txt', encoding='utf-8').read()

P("STAGE 10Z PRE-ROUND DIAGNOSTICS (post-hoc, round-53 input; "
  "announced pre-round)")
P("designed AFTER the sky read 7f044be; no letter authority; the "
  "round arbitrates")
P("")

# ================= D0: wiring regression ============================
P("-- D0 wiring regression vs the committed sky read --")
def parse1(pat):
    m = re.search(pat, SKY)
    assert m, pat
    return m

mA = parse1(r"parent leg A: la0 (\S+) \(H0-equiv \S+\) f (\S+) "
            r"s_int (\S+) u (\S+)")
mR = parse1(r"parent leg R: la0 (\S+) \(H0-equiv \S+\) f (\S+) "
            r"s_int (\S+) u (\S+)")
bA = fit_deep(build_sub(W, list(LEGA)), nu_be)
bR = fit_deep(build_sub(W, list(LEGR)), nu_be)
d0ok = True
for tag, b, m in (('A', bA, mA), ('R', bR, mR)):
    dl = abs(b.x[0] - float(m.group(1)))
    ok = dl <= 5e-4
    d0ok &= ok
    P(f"  parent {tag}: la0 {b.x[0]:+.5f} vs printed {m.group(1)} "
      f"(d = {dl:.1e}) -> {'PASS' if ok else 'FAIL'}")
thA, thR = tuple(bA.x), tuple(bR.x)

# sky pulls, cross-checked against the committed map (ALL rows)
MAPP = {}
with open('data/stage10z_map.csv') as f:
    for row in csv.DictReader(l for l in f if not l.startswith('#')):
        MAPP[(row['sparc_name'], row['leg'])] = (float(row['pull_dex']),
                                                 float(row['sigma_dex']),
                                                 row['flags'])
PULLS, NPTS = {}, {}
for tag, leg, th in (('A', LEGA, thA), ('R', LEGR, thR)):
    sub = leg_arrays(leg)
    PULLS[tag] = {}
    NPTS[tag] = {g: len(sub['gpts'][k]) for k, g in enumerate(leg)}
    nbad = 0
    for k, g in enumerate(leg):
        pull, sig, flags, _ = pull_profile(sub, k, th)
        PULLS[tag][g] = (pull, sig, flags)
        mp = MAPP[(NAME[g], tag)]
        if abs(pull - mp[0]) > 6e-5 or abs(sig - mp[1]) > 6e-5:
            nbad += 1
    ok = nbad == 0
    d0ok &= ok
    P(f"  pulls leg {tag}: {len(leg)} recomputed vs map.csv, "
      f"mismatches = {nbad} -> {'PASS' if ok else 'FAIL'}")
if not d0ok:
    P("STOP: D0 failed"); save(); sys.exit(1)
P(f"D0: PASS [{time.time()-t00:.0f}s]")

# ================= D1: pull-predicted contrast (0 fits) =============
P(""); P("-- D1 pull-predicted hemisphere contrast (zero fits) --")
P("   (weighted mean pull difference plus-minus at the fixed axis;")
P("    the refit layer ALSO frees f/s_int/u per half -- any gap")
P("    between these rows and the refit Delta lives in those globals)")
mzA = parse1(r"A axis Zhou17: Delta_la0 = (\S+) \((\d+)/(\d+)\); "
             r"H0-equiv \S+ vs \S+ [^;]+; p_rot = (\S+) "
             r"\(null SD (\S+)\)")
mcA = parse1(r"A axis CMB: Delta_la0 = (\S+) \((\d+)/(\d+)\); "
             r"H0-equiv \S+ vs \S+ [^;]+; p_rot = (\S+) "
             r"\(null SD (\S+)\)")
mzR = parse1(r"R axis Zhou17: Delta_la0 = (\S+) \((\d+)/(\d+)\); "
             r"H0-equiv \S+ vs \S+ [^;]+; p_rot = (\S+) "
             r"\(null SD (\S+)\)")
REFIT = {('A', 'Zhou17'): float(mzA.group(1)),
         ('A', 'CMB'):    float(mcA.group(1)),
         ('R', 'Zhou17'): float(mzR.group(1))}
for tag, leg in (('A', LEGA), ('R', LEGR)):
    d = np.array([PULLS[tag][g][0] for g in leg])
    s = np.array([PULLS[tag][g][1] for g in leg])
    sp = s_pop_of(PULLS[tag])
    for ax in ('Zhou17', 'CMB', 'Chang18'):
        plus, minus = hemi_split(leg, AXES[ax])
        ip = np.array([leg.index(g) for g in plus])
        im = np.array([leg.index(g) for g in minus])
        for wtag, w in (('1/sig^2', 1.0/s**2),
                        (f'1/(sig^2+s_pop^2), s_pop={sp:.3f}',
                         1.0/(s*s + sp*sp))):
            mp = float(np.sum(w[ip]*d[ip])/np.sum(w[ip]))
            mm = float(np.sum(w[im]*d[im])/np.sum(w[im]))
            se = math.sqrt(1.0/np.sum(w[ip]) + 1.0/np.sum(w[im]))
            ref = REFIT.get((tag, ax))
            P(f"  leg {tag} axis {ax:7s} [{wtag}]: pull-pred "
              f"Delta = {mp-mm:+.4f} +- {se:.4f}"
              + (f"   (refit printed {ref:+.4f})" if ref is not None
                 else "   (no refit row in the stage)"))

# ================= D2: seeded null regeneration =====================
P(""); P("-- D2 null-axis regeneration with (Delta, split) logging --")
P("   exact re-run: uniform_axes(200, 4343, leg), th0 = parent, "
  "same engine/pool")

def regen(tag, leg, bx, skyaxes):
    axs, red = uniform_axes(200, 4343, leg)
    all_axes = [AXES[a] for a in skyaxes] + axs
    tasks, subs, meta = hemi_tasks(leg, all_axes, bx, f'D2{tag}')
    P(f"  leg {tag}: {len(tasks)} fits ({red} redraws) ...")
    res = run_tasks(tasks, subs, tag=f'd2{tag}', log=lambda s: None)
    rows = []
    for m in meta:
        if m is None:
            rows.append(None); continue
        kp, km, npl, nmi = m
        rows.append((res[kp]['x'], res[km]['x'], npl, nmi))
    return rows, len(skyaxes)

rowsA, nskyA = regen('A', LEGA, bA.x, ['CMB', 'Zhou17'])
rowsR, nskyR = regen('R', LEGR, bR.x, ['Zhou17'])
P(f"  [regen done, {(time.time()-t00)/60:.1f} min]")

def d2read(tag, rows, nsky, skynames, printed):
    nullrows = [r for r in rows[nsky:] if r is not None]
    dN = np.array([r[0][0] - r[1][0] for r in nullrows])
    nmin = np.array([min(r[2], r[3]) for r in nullrows])
    out = {}
    for i, a in enumerate(skynames):
        xp, xm, npl, nmi = rows[i]
        dsky = xp[0] - xm[0]
        exp_d, exp_p = printed[(tag, a)]
        p = (1 + int(np.sum(np.abs(dN) >= abs(dsky))))/(1 + len(dN))
        okd = abs(dsky - exp_d) <= 5e-4
        okp = abs(p - exp_p) <= 5e-4
        P(f"  leg {tag} axis {a}: Delta = {dsky:+.4f} "
          f"(printed {exp_d:+.4f} -> {'PASS' if okd else 'FAIL'}); "
          f"p_rot = {p:.4f} (printed {exp_p:.4f} -> "
          f"{'PASS' if okp else 'FAIL'})")
        out[a] = (dsky, (xp, xm, npl, nmi))
    return dN, nmin, out

PRINTED = {('A', 'Zhou17'): (float(mzA.group(1)), float(mzA.group(4))),
           ('A', 'CMB'):    (float(mcA.group(1)), float(mcA.group(4))),
           ('R', 'Zhou17'): (float(mzR.group(1)), float(mzR.group(4)))}
dNA, nminA, skyA = d2read('A', rowsA, nskyA, ['CMB', 'Zhou17'], PRINTED)
dNR, nminR, skyR = d2read('R', rowsR, nskyR, ['Zhou17'], PRINTED)

def spearman(x, y):
    rx = np.argsort(np.argsort(x)).astype(float)
    ry = np.argsort(np.argsort(y)).astype(float)
    rx -= rx.mean(); ry -= ry.mean()
    return float(np.sum(rx*ry)/math.sqrt(np.sum(rx*rx)*np.sum(ry*ry)))

def d2cond(tag, dN, nmin, dsky, nmin_sky, lvl=False):
    P(f"  leg {tag}: null |Delta| vs split imbalance: Spearman "
      f"rho(|D|, n_min) = {spearman(np.abs(dN), nmin):+.3f} "
      f"(negative = fatter tails at unbalanced splits)")
    P(f"    n_min distribution over the 200 null axes: min "
      f"{nmin.min()}, 5th {np.percentile(nmin,5):.0f}, med "
      f"{np.median(nmin):.0f}, max {nmin.max()}  "
      f"(sky split n_min = {nmin_sky})")
    bins = [(f"n_min <= {b}", nmin <= b) for b in
            ([15, 20, 25] if tag == 'A' else [35, 45, 55])]
    order = np.argsort(np.abs(nmin - nmin_sky))
    sel50 = np.zeros(len(dN), bool); sel50[order[:50]] = True
    bins.append(("nearest-50 in n_min", sel50))
    for lab, sel in bins:
        n = int(sel.sum())
        if n == 0:
            P(f"    {lab}: 0 null axes -- unconditionable"); continue
        k = int(np.sum(np.abs(dN[sel]) >= abs(dsky)))
        pc = (1 + k)/(1 + n)
        P(f"    {lab}: {n} axes, null SD {dN[sel].std():.4f}, "
          f"exceedances {k} -> conditional p = {pc:.4f}")
    if lvl:
        lev = np.abs(2*(10**dN - 1)/(10**dN + 1))
        lsky = abs(2*(10**dsky - 1)/(10**dsky + 1))
        P(f"    replication-level convention: sky level {lsky:.3f}; "
          f"null 95th unconditional {np.percentile(lev,95):.3f}; "
          f"null 95th within n_min<=45 "
          f"{np.percentile(lev[nmin <= 45], 95) if np.sum(nmin<=45) else float('nan'):.3f}; "
          f"within nearest-50 "
          f"{np.percentile(lev[sel50], 95):.3f}")

d2cond('A', dNA, nminA, skyA['Zhou17'][0], 11)
d2cond('R', dNR, nminR, skyR['Zhou17'][0], 29, lvl=True)

P("  full null table (axis-index Delta n_plus n_minus), leg A then R:")
for tag, rows, nsky in (('A', rowsA, nskyA), ('R', rowsR, nskyR)):
    line = []
    j = 0
    for r in rows[nsky:]:
        if r is None:
            continue
        line.append(f"{j}:{r[0][0]-r[1][0]:+.4f}/{r[2]}/{r[3]}")
        j += 1
        if len(line) == 5:
            P(f"    {tag} " + "  ".join(line)); line = []
    if line:
        P(f"    {tag} " + "  ".join(line))

# ================= D3: fixed-axis jackknife =========================
P(""); P("-- D3 jackknife at the Zhou axis (drop-one, refit the "
        "touched half) --")
def jack(tag, leg, bx, skyrow):
    dsky, (xp, xm, npl, nmi) = skyrow
    plus, minus = hemi_split(leg, AXES['Zhou17'])
    tasks, subs = [], {}
    for g in leg:
        half = ([h for h in plus if h != g] if g in plus
                else [h for h in minus if h != g])
        key = f'J{tag}{g}'
        subs[key] = build_sub(W, half)
        tasks.append(dict(key=key, sub=key, member='BE',
                          kind='fit_deep', th0=list(bx)))
    res = run_tasks(tasks, subs, tag=f'd3{tag}', log=lambda s: None)
    dj = {}
    for g in leg:
        la = res[f'J{tag}{g}']['x'][0]
        dj[g] = (la - xm[0]) if g in plus else (xp[0] - la)
    arr = np.array([dj[g] for g in leg])
    n = len(leg)
    se_j = math.sqrt((n - 1)/n*np.sum((arr - arr.mean())**2))
    P(f"  leg {tag}: Delta = {dsky:+.4f}; jackknife SE = {se_j:.4f} "
      f"(rotation-null SD printed "
      f"{PRINTED[(tag,'Zhou17')][0]*0 + float((mzA if tag=='A' else mzR).group(5)):.4f})")
    infl = sorted(leg, key=lambda g: -abs(dj[g] - dsky))
    P(f"    top influences (drop-one Delta shift):")
    for g in infl[:12]:
        side = '+' if g in plus else '-'
        P(f"      {NAME[g]:14s} side {side}  D_(-g) = {dj[g]:+.4f}  "
          f"shift {dj[g]-dsky:+.4f}")
    mshift = max(abs(dj[g] - dsky) for g in leg)
    P(f"    max |shift| = {mshift:.4f} = {100*mshift/abs(dsky):.0f}% "
      f"of Delta; sign flips under any single drop: "
      f"{sum(1 for g in leg if (dj[g] < 0) != (dsky < 0))}")
    return dj

djA = jack('A', LEGA, bA.x, skyA['Zhou17'])
djR = jack('R', LEGR, bR.x, skyR['Zhou17'])
P(f"  [jackknife done, {(time.time()-t00)/60:.1f} min]")

# ================= D4: fixed-axis world nulls =======================
P(""); P("-- D4 fixed-axis world nulls at the Zhou axis --")
P("   licensed ISO world (C11 tier 1.7) and a dispersion-MATCHED "
  "world:")
P("   kappa scales BOTH noise legs (within-curve e and voff) jointly;")
P("   kappa is a POST-HOC calibration to the sky's measured pull SD")

def kmock(leg, th, rng, tier, kappa, la0_field=None):
    la0s, f, s_int_par, u = th
    sub = build_sub(W, list(leg))
    lg = sub['lg'].copy()
    for k, g in enumerate(leg):
        mm = sub['gpts'][k]
        gN = sub['gg'][mm] + f*sub['gd'][mm] + sub['gb'][mm]
        la0g = la0s + (0.0 if la0_field is None else la0_field[g])
        base = (np.log10(gN*nu_be(gN/10**la0g))
                + u*sub['isuma_pt'][mm])
        sig = np.sqrt(sub['s2'][mm] + S_INT_SKY**2)
        zg = rng.normal()
        zi = rng.normal(size=len(mm))
        e = sig*(math.sqrt(RHO_SKY)*zg + math.sqrt(1 - RHO_SKY)*zi)
        voff = rng.normal(0, tier*sub['sv'][k])
        lg[mm] = base + kappa*e + kappa*voff
    out = dict(sub)
    out['lg'] = lg
    return out

# identity gate: kappa = 1 reproduces mock_sub bit-for-bit
r1 = np.random.default_rng(777); r2 = np.random.default_rng(777)
a_ = mock_sub(LEGA, thA, r1, tier=1.7)
b_ = kmock(LEGA, thA, r2, 1.7, 1.0)
idok = bool(np.array_equal(a_['lg'], b_['lg']))
P(f"  kmock identity gate (kappa=1 vs mock_sub, same stream): "
  f"{'PASS' if idok else 'FAIL'}")
if not idok:
    P("STOP: D4 identity gate failed"); save(); sys.exit(1)

msky = re.search(r"leg A: pull SD (\S+) dex", SKY)
mwld = re.search(r"trap-#34: sky pull SD \S+ vs world-realized A-ISO (\S+)", SKY)
skySD_A = float(msky.group(1)); wldSD_A = float(mwld.group(1))
kapA = skySD_A/wldSD_A
mskyR = re.search(r"leg R: pull SD (\S+) dex", SKY)
skySD_R = float(mskyR.group(1))

# leg-R pilot: realized pull SD of its OWN licensed world (the stage
# only ran ISO worlds for A and F)
rngP = np.random.default_rng(7375)
sds = []
for rep in range(20):
    ms = kmock(LEGR, thR, rngP, 1.7, 1.0)
    pl = [pull_profile(ms, k, thR)[0] for k in range(len(LEGR))]
    sds.append(float(np.std(pl)))
wldSD_R = float(np.median(sds))
kapR = skySD_R/wldSD_R
P(f"  kappa(A) = {skySD_A:.4f}/{wldSD_A:.4f} = {kapA:.3f} (from the "
  f"stage's own trap-#34 row)")
P(f"  kappa(R) = {skySD_R:.4f}/{wldSD_R:.4f} = {kapR:.3f} (R-world "
  f"pilot, 20 reps, seed 7375)  [{(time.time()-t00)/60:.1f} min]")

def fixed_axis_null(tag, leg, th, bx, kappa, seed, dsky, label):
    rng = np.random.default_rng(seed)
    plus, minus = hemi_split(leg, AXES['Zhou17'])
    idx = {g: k for k, g in enumerate(leg)}
    tasks, subs = [], {}
    for rep in range(200):
        ms = kmock(leg, th, rng, 1.7, kappa)
        for half, sfx in ((plus, 'p'), (minus, 'm')):
            s2 = build_sub(W, list(half))
            parts = [ms['lg'][ms['gpts'][idx[g]]] for g in half]
            s2 = dict(s2); s2['lg'] = np.concatenate(parts)
            key = f'W{tag}{label}{rep}{sfx}'
            subs[key] = s2
            tasks.append(dict(key=key, sub=key, member='BE',
                              kind='fit_deep', th0=list(bx)))
    res = run_tasks(tasks, subs, tag=f'd4{tag}{label}',
                    log=lambda s: None)
    dw = np.array([res[f'W{tag}{label}{r}p']['x'][0]
                   - res[f'W{tag}{label}{r}m']['x'][0]
                   for r in range(200)])
    k2 = int(np.sum(np.abs(dw) >= abs(dsky)))
    k1 = int(np.sum(dw >= dsky))
    P(f"  leg {tag} {label}: world Delta mean {dw.mean():+.4f} SD "
      f"{dw.std():.4f}; P(|D_world| >= |{dsky:+.4f}|) = "
      f"{(1+k2)/201:.4f} (two-sided), P(D >= sky) = {(1+k1)/201:.4f} "
      f"[{(time.time()-t00)/60:.1f} min]")
    return dw

dsA = skyA['Zhou17'][0]; dsR = skyR['Zhou17'][0]
dwA1 = fixed_axis_null('A', LEGA, thA, bA.x, 1.0, 7373, dsA,
                       'ISO-licensed  (kappa=1.000)')
dwA2 = fixed_axis_null('A', LEGA, thA, bA.x, kapA, 7374, dsA,
                       f'ISO-matched   (kappa={kapA:.3f})')
dwR1 = fixed_axis_null('R', LEGR, thR, bR.x, 1.0, 7376, dsR,
                       'ISO-licensed  (kappa=1.000)')
dwR2 = fixed_axis_null('R', LEGR, thR, bR.x, kapR, 7377, dsR,
                       f'ISO-matched   (kappa={kapR:.3f})')

# matched-world realized pull SD sanity (leg A, 10 reps)
rngS = np.random.default_rng(7378)
sds2 = []
for rep in range(10):
    ms = kmock(LEGA, thA, rngS, 1.7, kapA)
    pl = [pull_profile(ms, k, thA)[0] for k in range(len(LEGA))]
    sds2.append(float(np.std(pl)))
P(f"  matched-world sanity: realized pull SD med "
  f"{float(np.median(sds2)):.4f} vs sky {skySD_A:.4f} (leg A, 10 reps)")

# ================= D5: per-half globals =============================
P(""); P("-- D5 per-half fitted globals at the Zhou axis --")
for tag, skyrow, parent in (('A', skyA['Zhou17'], bA),
                            ('R', skyR['Zhou17'], bR)):
    dsky, (xp, xm, npl, nmi) = skyrow
    P(f"  leg {tag} parent : la0 {parent.x[0]:+.5f} f {parent.x[1]:.3f} "
      f"s_int {parent.x[2]:.4f} u {parent.x[3]:+.4f}")
    P(f"  leg {tag} plus({npl:3d}): la0 {xp[0]:+.5f} f {xp[1]:.3f} "
      f"s_int {xp[2]:.4f} u {xp[3]:+.4f}")
    P(f"  leg {tag} minus({nmi:3d}): la0 {xm[0]:+.5f} f {xm[1]:.3f} "
      f"s_int {xm[2]:.4f} u {xm[3]:+.4f}")

# ================= D6: minority rosters =============================
P(""); P("-- D6 minority-hemisphere rosters (Zhou axis) --")
for tag, leg in (('A', LEGA), ('R', LEGR)):
    plus, minus = hemi_split(leg, AXES['Zhou17'])
    P(f"  leg {tag} minority ({len(minus)}):")
    for g in sorted(minus, key=lambda g: NAME[g]):
        pull, sig, flags = PULLS[tag][g]
        P(f"    {NAME[g]:14s} l {COORD[NAME[g]][0]:6.1f} b "
          f"{COORD[NAME[g]][1]:+6.1f} D {DMPC[g]:6.2f} npts "
          f"{NPTS[tag][g]:2d} pull {pull:+.4f} sig {sig:.4f} "
          f"{'|'.join(flags) if flags else '-'}"
          + ("  [UMa]" if ISUMA[g] else ""))

# ================= summary ==========================================
P(""); P("== DIAGNOSTIC SUMMARY (round input; no letter authority) ==")
P(f"[done, {(time.time()-t00)/60:.1f} min]")
save()
