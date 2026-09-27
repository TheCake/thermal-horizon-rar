"""
ROUND 53 -- GA (blind half), protocol execution #19.

Written and committed BEFORE the round-53 report exists (prereg SS11
order: "letter -> blind GA half committed pre-report -> fresh review
session"). Verifies the STAGE's load-bearing sky numbers by
INDEPENDENT implementation paths -- own WLS, own permutation stream,
own start battery, own arithmetic -- from the committed artifacts
(data/stage10z_map.csv, data/stage10z_skyread.txt); the engine is
inherited only where a fit is intrinsically the engine's (GA-3/GA-6).

  GA-1  map-only re-derivation of the three free dipoles (own WLS,
        own UMa aggregation per prereg A3-i text, own s_pop)
  GA-2  own-stream permutation p (2000 perms, seed 424242, own
        stratification for leg R)
  GA-3  dispersed-start battery on the four Zhou-axis half fits
        (does any half have a better optimum than the th0=parent
        fit that produced the printed Deltas?)
  GA-4  replication-level arithmetic + independent 95th percentile
        from the D2-regenerated null table (parse of
        data/stage10z_diag.txt)
  GA-5  mechanical SS8 grammar evaluation from the printed p values,
        under three family accountings (x1 / x3 / fold-x11) -- the
        branch-arbitration input
  GA-6  Part-0 regression spot (seed 11, OLD config) vs the printed
        and archived values

-> data/round53_ga.txt
"""
import csv, math, os, re, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)

OUT = []
def P(s=""):
    print(s, flush=True)
    OUT.append(s)

def save():
    with open('data/round53_ga.txt', 'w', encoding='utf-8') as f:
        f.write("\n".join(OUT) + "\n")

t00 = time.time()
SKY = open('data/stage10z_skyread.txt', encoding='utf-8').read()
P("ROUND 53 GA (blind half; committed pre-report; protocol #19)")
P("")
fails = []

# ---------- shared raw inputs (artifacts, not machinery) ------------
D2R = math.pi/180
def nvec(l, b):
    return np.array([math.cos(b*D2R)*math.cos(l*D2R),
                     math.cos(b*D2R)*math.sin(l*D2R),
                     math.sin(b*D2R)])
AXES = {'CMB': nvec(264.02, 48.25), 'Zhou17': nvec(175.5, -6.5),
        'Chang18': nvec(171.3, -15.4), 'Migkas': nvec(280.0, -15.0),
        'CF4flow': nvec(298.0, -8.0)}

ROWS = []
with open('data/stage10z_map.csv') as f:
    for r in csv.DictReader(l for l in f if not l.startswith('#')):
        ROWS.append(r)
LEGROWS = {t: [r for r in ROWS if r['leg'] == t] for t in 'AFR'}
FLOWNAMES = {r['sparc_name'] for r in LEGROWS['F']}

# UMa membership: engine fact (fd == 4), fetched minimally
SRCZ = open(os.path.join(HERE, 'stage10z_dipole.py'),
            encoding='utf-8').read()
cutz = SRCZ.index("if MODE == 'gates':")
NS = {'__name__': 'stage10z_defs',
      '__file__': os.path.join(HERE, 'stage10z_dipole.py')}
_argv = sys.argv
sys.argv = ['stage10z_dipole.py', 'sky']
exec(compile(SRCZ[:cutz], 'stage10z_defs', 'exec'), NS)
sys.argv = _argv
NS['OUTFILE'] = 'data/round53_ga_execguard.txt'
UMANAMES = {NS['NAME'][g] for g in NS['LEGR'] if NS['ISUMA'][g]}

# ---------- GA-1: own-code dipoles ----------------------------------
P("-- GA-1 map-only dipole re-derivation (own WLS + own aggregation) --")
def own_units(rows):
    """A3-i per the prereg text: UMa -> one unit (inverse-variance
    mean pull; design row = inverse-variance-weighted mean of member
    unit vectors); singletons otherwise."""
    d, s, X, strat = [], [], [], []
    uma = []
    for r in rows:
        v = nvec(float(r['l_deg']), float(r['b_deg']))
        rec = (float(r['pull_dex']), float(r['sigma_dex']), v,
               1 if r['sparc_name'] in FLOWNAMES else 0)
        if r['sparc_name'] in UMANAMES:
            uma.append(rec)
        else:
            d.append(rec[0]); s.append(rec[1]); X.append(rec[2])
            strat.append(rec[3])
    if uma:
        w = np.array([1.0/u[1]**2 for u in uma])
        d.append(float(np.sum(w*[u[0] for u in uma])/np.sum(w)))
        s.append(math.sqrt(1.0/np.sum(w)))
        X.append(np.sum([wi*u[2] for wi, u in zip(w, uma)],
                        axis=0)/np.sum(w))
        strat.append(0)
    return (np.array(d), np.array(s), np.vstack(X), np.array(strat))

def own_spop(d, s):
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

def own_fit(d, w, X):
    Xd = np.column_stack([np.ones(len(d)), X])
    beta, *_ = np.linalg.lstsq(Xd*np.sqrt(w)[:, None],
                               d*np.sqrt(w), rcond=None)
    return beta

EXP = {}
for tag in 'AFR':
    m = re.search(rf"leg {tag}: \|A\| = (\S+) dex toward \(l,b\) = "
                  rf"\((\S+), (\S+)\); p_perm = (\S+)  \((\d+) units",
                  SKY)
    EXP[tag] = [float(x) for x in m.groups()[:4]] + [int(m.group(5))]
UNITS = {}
for tag in 'AFR':
    d, s, X, strat = own_units(LEGROWS[tag])
    sp = own_spop(d, s)
    w = 1.0/(s*s + sp*sp)
    beta = own_fit(d, w, X)
    A = beta[1:]
    amp = float(np.linalg.norm(A))
    l_ = math.degrees(math.atan2(A[1], A[0])) % 360
    b_ = math.degrees(math.asin(A[2]/amp))
    ea, el, eb, ep, en = EXP[tag]
    ok = (abs(amp - ea) <= 5e-4 and len(d) == en
          and abs(l_ - el) <= 0.3 and abs(b_ - eb) <= 0.3)
    if not ok: fails.append(f'GA-1{tag}')
    P(f"  leg {tag}: |A| = {amp:.4f} toward ({l_:.1f}, {b_:.1f}), "
      f"{len(d)} units, s_pop {sp:.4f}  vs printed ({ea:.4f}, "
      f"({el:.1f}, {eb:.1f}), {en}) -> {'PASS' if ok else 'FAIL'}")
    UNITS[tag] = (d, s, X, strat, w, amp)

# ---------- GA-2: own-stream permutation p --------------------------
P(""); P("-- GA-2 own-stream permutation p (2000 perms, seed 424242) --")
rng = np.random.default_rng(424242)
for tag in 'AFR':
    d, s, X, strat, w, amp = UNITS[tag]
    n = len(d)
    idx0 = np.where(strat == 0)[0]; idx1 = np.where(strat == 1)[0]
    cnt = 0
    for _ in range(2000):
        if tag == 'R':
            perm = np.arange(n)
            perm[idx0] = idx0[rng.permutation(len(idx0))]
            perm[idx1] = idx1[rng.permutation(len(idx1))]
        else:
            perm = rng.permutation(n)
        b = own_fit(d[perm], w[perm], X)
        if float(np.linalg.norm(b[1:])) >= amp:
            cnt += 1
    p = (1 + cnt)/2001
    ep = EXP[tag][3]
    band = 3*math.sqrt(max(ep*(1 - ep), 1e-4)/2000) + 1e-3
    ok = abs(p - ep) <= band
    if not ok: fails.append(f'GA-2{tag}')
    P(f"  leg {tag}: p_own = {p:.4f} vs printed {ep:.4f} "
      f"(3-sigma band {band:.4f}) -> {'PASS' if ok else 'FAIL'}")

# ---------- GA-3: dispersed-start battery on the half fits ----------
P(""); P("-- GA-3 start battery on the Zhou-axis half fits --")
W = NS['W']; LEGA = NS['LEGA']; LEGR = NS['LEGR']
build_sub, fit_deep, nu_be = NS['build_sub'], NS['fit_deep'], NS['nu_be']
hemi_split = NS['hemi_split']
mz = {}
for tag, leg in (('A', LEGA), ('R', LEGR)):
    m = re.search(rf"{tag} axis Zhou17: Delta_la0 = (\S+) "
                  rf"\((\d+)/(\d+)\)", SKY)
    mz[tag] = float(m.group(1))
    parent = fit_deep(build_sub(W, list(leg)), nu_be)
    plus, minus = hemi_split(leg, AXES['Zhou17'])
    halves = {}
    for lab, half in (('plus', plus), ('minus', minus)):
        sub = build_sub(W, list(half))
        x0 = parent.x
        starts = [list(x0),
                  [x0[0]+0.3, x0[1], x0[2], x0[3]],
                  [x0[0]-0.3, x0[1], x0[2], x0[3]],
                  [x0[0], min(x0[1]*1.3, 2.4), x0[2], x0[3]],
                  [x0[0], max(x0[1]/1.3, 0.35), x0[2], x0[3]],
                  [x0[0], x0[1], min(x0[2]*2 + 0.01, 0.35), x0[3]]]
        fits = [fit_deep(sub, nu_be, th0=st) for st in starts]
        funs = [f.fun for f in fits]
        best = fits[int(np.argmin(funs))]
        base = fits[0]
        halves[lab] = (base, best, max(funs) - min(funs))
        gap = base.fun - best.fun
        # bar corrected 2026-09-28 after run 1 (preserved as
        # data/round53_ga_r1.txt): 1e-6 lnL was BELOW fit_deep's own
        # termination scatter (run-1 gaps 3e-6..3e-5 with Delta
        # unchanged to 4 decimals = verifier bar mis-set, trap #23);
        # corrected bar = 1e-3 lnL (noise grade) PLUS the assertion
        # that actually matters: the best-start la0 may not move the
        # half's la0 beyond print precision (5e-4).
        dla = abs(base.x[0] - best.x[0])
        ok = gap <= 1e-3 and dla <= 5e-4
        if not ok: fails.append(f'GA-3{tag}{lab}')
        P(f"  leg {tag} {lab:5s}: parent-start fun {base.fun:.4f}; "
          f"best-of-6 fun {best.fun:.4f}; gap {gap:.2e}; "
          f"|d la0| = {dla:.2e} -> "
          f"{'PASS (no materially better optimum)' if ok else 'FAIL'}")
    dz = halves['plus'][0].x[0] - halves['minus'][0].x[0]
    ok = abs(dz - mz[tag]) <= 5e-4
    if not ok: fails.append(f'GA-3{tag}D')
    P(f"  leg {tag}: Delta from battery baseline = {dz:+.4f} vs "
      f"printed {mz[tag]:+.4f} -> {'PASS' if ok else 'FAIL'}")

# ---------- GA-4: replication-level arithmetic ----------------------
P(""); P("-- GA-4 replication-level arithmetic + independent 95th --")
lvl = abs(2*(10**mz['R'] - 1)/(10**mz['R'] + 1))
mrep = re.search(r"our level at their axis = (\S+) \(their claim",
                 SKY)
m95 = re.search(r"random-axis-null 95th pct = (\S+)", SKY)
ok = abs(lvl - float(mrep.group(1))) <= 5e-4
if not ok: fails.append('GA-4a')
P(f"  level(Delta = {mz['R']:+.4f}) = {lvl:.3f} vs printed "
  f"{mrep.group(1)} -> {'PASS' if ok else 'FAIL'}")
try:
    DIAG = open('data/stage10z_diag.txt', encoding='utf-8').read()
    dvals = [float(t.split(':')[1].split('/')[0])
             for ln in DIAG.splitlines()
             if ln.strip().startswith('R ') and ':' in ln
             for t in ln.split()[1:]]
    if len(dvals) >= 190:
        lev = np.abs(2*(10**np.array(dvals) - 1)/(10**np.array(dvals) + 1))
        p95 = float(np.percentile(lev, 95))
        ok = abs(p95 - float(m95.group(1))) <= 0.004
        if not ok: fails.append('GA-4b')
        P(f"  own 95th from the D2-regenerated R null ({len(dvals)} "
          f"axes) = {p95:.3f} vs printed {m95.group(1)} -> "
          f"{'PASS' if ok else 'FAIL'}")
    else:
        P(f"  D2 null table too short ({len(dvals)}) -- GA-4b N/A")
        fails.append('GA-4b-NA')
except FileNotFoundError:
    P("  data/stage10z_diag.txt absent -- GA-4b N/A (run diag first)")
    fails.append('GA-4b-NA')

# ---------- GA-5: mechanical SS8 grammar evaluation ------------------
P(""); P("-- GA-5 SS8 letter grammar, mechanical, from printed p's --")
pA, pF = EXP['A'][3], EXP['F'][3]
mq = re.search(r"leg F q=-1: .* p_perm = (\S+)", SKY)
pq = float(mq.group(1))
hemi = {'A-CMB': 0.0, 'A-Zhou': 0.0, 'R-Zhou': 0.0}
for key, pat in (('A-CMB', r"A axis CMB: .* p_rot = (\S+)"),
                 ('A-Zhou', r"A axis Zhou17: .* p_rot = (\S+)"),
                 ('R-Zhou', r"R axis Zhou17: .* p_rot = (\S+)")):
    hemi[key] = float(re.search(pat, SKY).group(1))
projp = {}
for tag in 'AF':
    blk = re.search(rf"leg {tag}: \|A\|.*?(?=\n  leg |\nprofile)",
                    SKY, re.S).group(0)
    for ax in ('CMB', 'Zhou17', 'Chang18', 'Migkas', 'CF4flow'):
        m = re.search(rf"axis {ax}\s*: A\.d = \S+  p = (\S+)", blk)
        projp[f'{tag}-{ax}'] = float(m.group(1))
# registered co-read family (SS6): 6 projections (CMB/Chang/Migkas x
# legs A,F) + 2 filters = the stated x8. Zhou17/CF4flow projections
# were PRINTED but are not in the registered family.
fam8 = [projp['A-CMB'], projp['A-Chang18'], projp['A-Migkas'],
        projp['F-CMB'], projp['F-Chang18'], projp['F-Migkas'],
        pq, EXP['A'][3]*0 + float(re.search(
            r"leg A q=\+1: .* p_perm = (\S+)", SKY).group(1))]
P(f"  primaries: p_A(A) = {pA}, p_A(F) = {pF} (both >= 0.05)")
P(f"  x8 family (registered projections + filters): min p = "
  f"{min(fam8):.4f} -> x8 = {8*min(fam8):.3f} "
  f"({'survives' if 8*min(fam8) < 0.05 else 'none survive'})")
P(f"  hemisphere sub-family (A-CMB {hemi['A-CMB']}, A-Zhou "
  f"{hemi['A-Zhou']}, R-Zhou {hemi['R-Zhou']}):")
for lab, mult in (('x1 (pre-named single axis)', 1),
                  ('x3 (hemisphere sub-family)', 3),
                  ('x11 (fold ALL co-reads; contradicts the '
                   'prereg x8 label)', 11)):
    pz = hemi['A-Zhou']*mult
    P(f"    {lab}: A-Zhou -> {pz:.3f} "
      f"({'SURVIVES 0.05' if pz < 0.05 else 'does not survive'})")
surv_any = hemi['A-Zhou']*3 < 0.05
b1 = pF <= 0.005 and pA >= 0.05
b2 = pA <= 0.005
b3 = pA >= 0.05 and pF >= 0.05 and not surv_any
branch = ('Z-FLOW-IMPRINT' if b1 else 'Z-ANISO-CANDIDATE' if b2
          else 'Z-ISO-FLOOR' if b3 else 'Z-MIXED')
mpr = re.search(r"letter branch: (\S+)", SKY)
P(f"  grammar evaluation (x3 accounting): {branch}; under x1 also "
  f"{'Z-MIXED' if hemi['A-Zhou']*1 < 0.05 else 'Z-ISO-FLOOR'}; "
  f"under the x11 fold it would read Z-ISO-FLOOR")
ok = branch == 'Z-MIXED' and mpr.group(1) == 'Z-ISO-FLOOR'
if not ok: fails.append('GA-5')
P(f"  stage printed '{mpr.group(1)}'; registered grammar (x1 or x3) "
  f"evaluates to '{branch}' -> the disclosed defect is CONFIRMED "
  f"mechanically -> {'PASS' if ok else 'FAIL'}")

# ---------- GA-6: Part-0 regression spot -----------------------------
P(""); P("-- GA-6 Part-0 regression spot (seed 11, OLD config) --")
PART0 = open('data/stage10z_part0.txt', encoding='utf-8').read()
m = re.search(r"seed 11: (\S+)  \(archived (\S+)\)", PART0)
printed11, arch11 = float(m.group(1)), float(m.group(2))
h0_of_a0 = NS['h0_of_a0']
a0_of_h0 = NS['a0_of_h0']
legA82 = [int(g) for g in W['legA']]
gN1 = W['gg'] + 1.0*W['gd'] + W['gb']
rng6 = np.random.default_rng(1000*11 + 73)
a0t = a0_of_h0(73.0)
base = np.log10(gN1*nu_be(gN1/a0t))
mock_full = base + rng6.normal(0, np.sqrt(W['sig2'] + 0.08**2))
voff = [rng6.normal(0, W['sigv'][g]) for g in legA82]
bm = fit_deep(build_sub(W, list(legA82), lg_src=mock_full.copy(),
                        dlg_per_occ=voff), nu_be)
e11 = 100*(h0_of_a0(10**bm.x[0]) - 73.0)/73.0
ok = abs(e11 - printed11) <= 0.02
if not ok: fails.append('GA-6')
P(f"  seed 11 recomputed: {e11:+.2f} vs printed {printed11:+.2f} "
  f"(archived {arch11:+.2f}) -> {'PASS' if ok else 'FAIL'}")

P("")
P(f"GA: {'ALL OK' if not fails else 'FAILURES: ' + ', '.join(fails)} "
  f"[{(time.time()-t00)/60:.1f} min]")
save()
sys.exit(1 if fails else 0)
