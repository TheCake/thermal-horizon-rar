"""
STAGE 10Z -- THE a0 DIPOLE / HEMISPHERE INSTRUMENT (first execution)
              + Part 0 = the R50-C11 sky-matched injection arm.

Pre-registration: PREREG-DIPOLE-10Z.md (committed 1bd7a59; amendments
A1 = rigid-rotation nulls d50d033, A2 = gate operationalizations
41a32cc -- both pre-gates, pre-quote).

Modes:
  py calcs/stage10z_dipole.py gates   -> data/stage10z_gates.txt
  py calcs/stage10z_dipole.py part0   -> data/stage10z_part0.txt
  py calcs/stage10z_dipole.py sky     -> data/stage10z_skyread.txt
                                          + data/stage10z_map.csv

Engine = exec-inheritance of calcs/stage10u_nuform.py truncated at
its G10U-2 marker (the 10V/10W route): W78, LEGA, FLOW, SP,
build_sub, fit_hier, fit_deep, FAMS, h0_of_a0 -- bit-verbatim.

W-FLOW sign convention (documented per prereg): SPARC flow distances
are D_cz = cz/73. A residual LOS bulk-flow component +v (extra
recession) makes D_cz OVERestimate D_true; the catalog-frame lgobs
is lower by log10(D_cz/D_true) under pin-3 (one power: g_obs = V^2/R
with R = theta*D; g_bar surface-photometric, D-free at this order).
The injection writes lgobs_mock = model(true) - log10(1 + v/(H0*D)),
v = 419 km/s * (n.dhat_CF4), on leg F only.
"""
import csv, math, os, sys, time
import numpy as np
from scipy.optimize import minimize_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)

MODE = sys.argv[1] if len(sys.argv) > 1 else 'gates'
assert MODE in ('gates', 'part0', 'sky')
OUTFILE = {'gates': 'data/stage10z_gates.txt',
           'part0': 'data/stage10z_part0.txt',
           'sky':   'data/stage10z_skyread.txt'}[MODE]

# ---------------- engine inheritance (10V route) --------------------
SRC = open(os.path.join(HERE, 'stage10u_nuform.py'),
           encoding='utf-8').read()
cut = SRC.index("# ================= G10U-2: member identity")
NS = {'__name__': 'stage10u_trunc',
      '__file__': os.path.join(HERE, 'stage10u_nuform.py')}
_argv = sys.argv
sys.argv = ['stage10u_nuform.py', 'gates']
exec(compile(SRC[:cut], 'stage10u_trunc', 'exec'), NS)
sys.argv = _argv

W = NS['W78']; SP = NS['SP']; FAMS = NS['FAMS']
build_sub, fit_deep = NS['build_sub'], NS['fit_deep']
nu_be = NS['nu_be']
h0_of_a0 = NS['h0_of_a0']
S_ML, U_PRIOR = NS['S_ML'], NS['U_PRIOR']
LEGA = [int(g) for g in NS['LEGA']]
FLOW = [int(g) for g in W['flow']]
LEGR = sorted(set(LEGA) | set(FLOW))
NAME = {int(g): W['names'][int(g)] for g in LEGR}
DMPC = {int(g): SP['dist'][int(g)][0] for g in LEGR}
ISUMA = {int(g): (W['fd'][int(g)] == 4) for g in LEGR}

_A0REF = 1.2e-10
_H0REF = h0_of_a0(_A0REF)
def a0_of_h0(h):                       # the lock is linear: a0 ~ H0
    return _A0REF*h/_H0REF

Lst = []
def P(s=""):
    print(s, flush=True)
    Lst.append(s)

def save():
    with open(OUTFILE, 'w', encoding='utf-8') as f:
        f.write("\n".join(Lst) + "\n")

t00 = time.time()
P(f"STAGE 10Z DIPOLE -- mode = {MODE}   (prereg 1bd7a59 + A1 + A2)")
P(f"legs: A={len(LEGA)}  F={len(FLOW)}  R={len(LEGR)}")

# ---------------- coordinates ---------------------------------------
COORD = {}
with open('data/sparc_coords.csv') as f:
    for row in csv.DictReader(l for l in f if not l.startswith('#')):
        COORD[row['sparc_name']] = (float(row['l_deg']),
                                    float(row['b_deg']), row['src'])
D2R = math.pi/180
def nvec(l, b):
    return np.array([math.cos(b*D2R)*math.cos(l*D2R),
                     math.cos(b*D2R)*math.sin(l*D2R),
                     math.sin(b*D2R)])
NPOS = {g: nvec(*COORD[NAME[g]][:2]) for g in LEGR}

AXES = {'CMB':    nvec(264.02, 48.25),
        'Zhou17': nvec(175.5, -6.5),
        'Chang18': nvec(171.3, -15.4),
        'Migkas': nvec(280.0, -15.0),
        'CF4flow': nvec(298.0, -8.0)}

# ---------------- parent fits ---------------------------------------
def parent_fit(leg, tag):
    t0 = time.time()
    b = fit_deep(build_sub(W, list(leg)), nu_be)
    h0 = h0_of_a0(10**b.x[0])
    P(f"parent {tag}: la0 {b.x[0]:+.5f} (H0-equiv {h0:.2f}) f {b.x[1]:.3f} "
      f"s_int {b.x[2]:.4f} u {b.x[3]:+.4f}  fun {b.fun:.2f} "
      f"[{time.time()-t0:.0f}s]")
    return b

# ---------------- the pull machinery (Part 2) -----------------------
def leg_arrays(leg):
    sub = build_sub(W, list(leg))
    return sub

def pull_profile(sub, k, th, ngrid=25, span=0.5):
    """Per-galaxy la0 profile pull at frozen globals th = (la0*, f,
    s_int, u). Inner-profiles (dv_k, dml_k) exactly as fit_hier does
    (closed-form dv, bounded dml, 3 alternation rounds). Returns
    (pull, sigma, flags, obj_curve)."""
    la0s, f, s_int, u = th
    mm = sub['gpts'][k]
    lg = sub['lg'][mm]
    gg, gd, gb = sub['gg'][mm], sub['gd'][mm], sub['gb'][mm]
    s2 = sub['s2'][mm]
    sv = sub['sv'][k]
    uoff = u*sub['isuma_g'][k]
    se2 = s2 + s_int*s_int
    wpt = 1.0/se2
    logdet = float(np.sum(np.log(se2)))

    grid = la0s + np.linspace(-span, span, ngrid)
    objs = np.empty(ngrid)
    dml_at = np.empty(ngrid)
    for i, la0 in enumerate(grid):
        a0 = 10**la0
        # A3-iii: COLD-START per grid point (dml = 0, dv closed-form),
        # then alternate to convergence -- no cross-point hysteresis.
        dml, dv = 0.0, 0.0
        prev = None
        for _ in range(25):
            fc = f*math.exp(dml)
            gN = gg + fc*gd + gb
            r0 = lg - np.log10(gN*nu_be(gN/a0)) - uoff
            dv = float(np.sum(wpt*r0)/(np.sum(wpt) + 1.0/sv**2))
            def od(dl):
                fc2 = f*math.exp(dl)
                gN2 = gg + fc2*gd + gb
                rr = (lg - np.log10(gN2*nu_be(gN2/a0)) - dv - uoff)
                return float(np.sum(rr*rr*wpt)) + dl*dl/(S_ML*S_ML)
            dml = minimize_scalar(od, bounds=(-0.7, 0.7),
                                  method='bounded').x
            fc = f*math.exp(dml)
            gN = gg + fc*gd + gb
            rr = lg - np.log10(gN*nu_be(gN/a0)) - dv - uoff
            cur = (float(np.sum(rr*rr*wpt))
                   + dml*dml/(S_ML*S_ML) + dv*dv/sv**2)
            if prev is not None and abs(prev - cur) <= 1e-9:
                prev = cur
                break
            prev = cur
        objs[i] = prev + logdet
        dml_at[i] = dml
    i0 = int(np.argmin(objs))
    flags = []
    if i0 in (0, ngrid - 1):
        flags.append('EDGE')
        pull = grid[i0] - la0s
        sigma = span    # uninformative-wide placeholder, flagged
    else:
        y0, y1, y2 = objs[i0 - 1], objs[i0], objs[i0 + 1]
        h = grid[1] - grid[0]
        denom = (y0 - 2*y1 + y2)
        dx = 0.5*(y0 - y2)/denom*h if denom > 0 else 0.0
        curv = denom/h**2
        pull = grid[i0] + dx - la0s
        sigma = math.sqrt(2.0/curv) if curv > 0 else span
        if i0 <= 2 or i0 >= ngrid - 3:
            flags.append('ONESIDE')
    if abs(dml_at[i0]) >= 0.699:
        flags.append('DMLPIN')
    return pull, sigma, flags, objs

def leg_pulls(leg, th, tag):
    sub = leg_arrays(leg)
    out = {}
    t0 = time.time()
    for k, g in enumerate(leg):
        pull, sig, flags, _ = pull_profile(sub, k, th)
        out[g] = (pull, sig, flags)
        if (k + 1) % 25 == 0:
            P(f"    ... pulls {tag} {k+1}/{len(leg)} "
              f"[{time.time()-t0:.0f}s]")
    return out

def s_pop_of(pulls):
    d = np.array([pulls[g][0] for g in pulls])
    s = np.array([pulls[g][1] for g in pulls])
    lo, hi = 0.0, 2.0
    for _ in range(60):
        mid = 0.5*(lo + hi)
        w = 1.0/(s*s + mid*mid)
        mu = np.sum(w*d)/np.sum(w)
        chi2 = np.sum(w*(d - mu)**2)
        if chi2 > len(d) - 1:
            lo = mid
        else:
            hi = mid
    return 0.5*(lo + hi)

# ---------------- the dipole statistic (A3: unit permutation) ------
def dipole_fit(d, wts, nmat):
    X = np.column_stack([np.ones(len(d)), nmat])
    XtW = X.T*wts
    beta = np.linalg.solve(XtW @ X, XtW @ d)
    return beta          # [m0, Ax, Ay, Az]

def units_of(leg, pulls, qprof=None):
    """A3-i aggregation: UMa members -> ONE unit (inverse-variance
    mean pull; DESIGN row = the exact weighted mean of member design
    vectors, which is the model-true aggregation; the unit's
    'position' for prints/splits is that row normalized). Everything
    else is a singleton unit. Returns (d_u, s_u, X_u, strat_u) with
    strat_u in {0 = anchored/other, 1 = flow} for leg-R stratified
    permutation."""
    def xvec(g):
        v = NPOS[g]
        if qprof is not None:
            v = v*(DMPC[g]/50.0)**qprof
        return v
    uma = [g for g in leg if ISUMA[g]]
    rows_d, rows_s, rows_x, rows_t = [], [], [], []
    flowset = set(FLOW)
    for g in leg:
        if ISUMA[g]:
            continue
        rows_d.append(pulls[g][0])
        rows_s.append(pulls[g][1])
        rows_x.append(xvec(g))
        rows_t.append(1 if g in flowset else 0)
    if len(uma) >= 2:
        w = np.array([1.0/pulls[g][1]**2 for g in uma])
        dd = np.array([pulls[g][0] for g in uma])
        X = np.vstack([xvec(g) for g in uma])
        rows_d.append(float(np.sum(w*dd)/np.sum(w)))
        rows_s.append(math.sqrt(1.0/np.sum(w)))
        rows_x.append((w[:, None]*X).sum(0)/np.sum(w))
        rows_t.append(0)
    elif len(uma) == 1:
        g = uma[0]
        rows_d.append(pulls[g][0]); rows_s.append(pulls[g][1])
        rows_x.append(xvec(g)); rows_t.append(0)
    return (np.array(rows_d), np.array(rows_s), np.vstack(rows_x),
            np.array(rows_t))

def spop_units(d, s):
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

def dipole_battery(leg, pulls, nperm, seed, tag, axes=('CMB', 'Zhou17',
                   'Chang18', 'Migkas', 'CF4flow'), quiet=False,
                   qprof=None, stratified=False):
    """|A| + fixed-axis projections; null = A3 unit permutation of
    (pull, sigma) pairs across position slots (within provenance
    strata when stratified)."""
    d, s, X, strat = units_of(leg, pulls, qprof)
    sp = spop_units(d, s)
    wts = 1.0/(s*s + sp*sp)
    beta = dipole_fit(d, wts, X)
    A = beta[1:]
    amp = float(np.linalg.norm(A))
    rng = np.random.default_rng(seed)
    idx0 = np.where(strat == 0)[0]
    idx1 = np.where(strat == 1)[0]
    null_amp = np.empty(nperm)
    null_proj = {ax: np.empty(nperm) for ax in axes}
    for i in range(nperm):
        perm = np.arange(len(d))
        if stratified and len(idx1):
            perm[idx0] = idx0[rng.permutation(len(idx0))]
            perm[idx1] = idx1[rng.permutation(len(idx1))]
        else:
            perm = rng.permutation(len(d))
        b = dipole_fit(d[perm], wts[perm], X)
        null_amp[i] = np.linalg.norm(b[1:])
        for ax in axes:
            null_proj[ax][i] = float(b[1:] @ AXES[ax])
    pA = (1 + int(np.sum(null_amp >= amp)))/(1 + nperm)
    res = dict(A=A, amp=amp, pA=pA, s_pop=sp, nunit=len(d),
               null95=float(np.percentile(null_amp, 95)),
               nullmed=float(np.median(null_amp)))
    if not quiet:
        l = math.degrees(math.atan2(A[1], A[0])) % 360
        b_ = math.degrees(math.asin(A[2]/amp)) if amp > 0 else 0.0
        P(f"  {tag}{'' if qprof is None else f' q={qprof:+d}'}: "
          f"|A| = {amp:.4f} dex toward (l,b) = ({l:.1f}, {b_:.1f}); "
          f"p_perm = {pA:.4f}  ({len(d)} units; null med "
          f"{res['nullmed']:.4f} / 95th {res['null95']:.4f}; s_pop "
          f"{sp:.4f})")
        for ax in axes:
            pr = float(A @ AXES[ax])
            pp = (1 + int(np.sum(np.abs(null_proj[ax])
                                 >= abs(pr))))/(1 + nperm)
            P(f"    axis {ax:8s}: A.d = {pr:+.4f}  p = {pp:.4f}")
    res['null_proj'] = {ax: null_proj[ax] for ax in axes}
    res['proj'] = {ax: float(A @ AXES[ax]) for ax in axes}
    return res

# ---------------- hemisphere machinery ------------------------------
def hemi_split(leg, axis):
    plus = [g for g in leg if float(NPOS[g] @ axis) > 0]
    minus = [g for g in leg if float(NPOS[g] @ axis) <= 0]
    return plus, minus

def hemi_tasks(leg, axes_list, th0, tagbase):
    """Build fitpool tasks for a list of split axes; returns (tasks,
    subs, meta)."""
    tasks, subs, meta = [], {}, []
    for j, ax in enumerate(axes_list):
        plus, minus = hemi_split(leg, ax)
        if min(len(plus), len(minus)) < 8:
            meta.append(None)
            continue
        kp, km = f"{tagbase}{j}p", f"{tagbase}{j}m"
        subs[kp] = build_sub(W, plus)
        subs[km] = build_sub(W, minus)
        tasks += [dict(key=kp, sub=kp, member='BE', kind='fit_deep',
                       th0=list(th0)),
                  dict(key=km, sub=km, member='BE', kind='fit_deep',
                       th0=list(th0))]
        meta.append((kp, km, len(plus), len(minus)))
    return tasks, subs, meta

def uniform_axes(n, seed, leg):
    rng = np.random.default_rng(seed)
    out, redraws = [], 0
    while len(out) < n:
        z = rng.uniform(-1, 1)
        ph = rng.uniform(0, 2*math.pi)
        r = math.sqrt(1 - z*z)
        ax = np.array([r*math.cos(ph), r*math.sin(ph), z])
        plus, minus = hemi_split(leg, ax)
        if min(len(plus), len(minus)) >= 8:
            out.append(ax)
        else:
            redraws += 1
    return out, redraws

# ---------------- mock generator (worlds + gates) -------------------
S_INT_SKY = 0.0324
RHO_SKY = 0.62

def mock_sub(leg, th, rng, tier=1.7, la0_field=None, dist_err=None):
    """Shape-true mock of a leg at parent globals th: lgobs
    regenerated from the model at per-galaxy la0* + field, plus
    C11-model noise (s_int sky-fitted, within-curve rho, voff at
    tier x sv). dist_err: dict g -> delta (v/(H0 D)) applied as
    lgobs -= log10(1+delta) (pin-3, one power)."""
    la0s, f, s_int_par, u = th
    sub = build_sub(W, list(leg))
    lg = sub['lg'].copy()
    for k, g in enumerate(leg):
        mm = sub['gpts'][k]
        gN = sub['gg'][mm] + f*sub['gd'][mm] + sub['gb'][mm]
        la0g = la0s + (0.0 if la0_field is None else la0_field[g])
        base = np.log10(gN*nu_be(gN/10**la0g)) + u*sub['isuma_pt'][mm]
        sig = np.sqrt(sub['s2'][mm] + S_INT_SKY**2)
        zg = rng.normal()
        zi = rng.normal(size=len(mm))
        e = sig*(math.sqrt(RHO_SKY)*zg + math.sqrt(1 - RHO_SKY)*zi)
        voff = rng.normal(0, tier*sub['sv'][k])
        x = base + e + voff
        if dist_err is not None and g in dist_err:
            x = x - math.log10(1.0 + dist_err[g])
        lg[mm] = x
    out = dict(sub)
    out['lg'] = lg
    return out

# =====================================================================
if MODE == 'gates':
    P(""); P("-- GZ-1 engine identity --")
    bA = parent_fit(LEGA, 'leg A')
    h0A = h0_of_a0(10**bA.x[0])
    g1a = abs(h0A - 65.36) <= 0.05
    P(f"GZ-1a leg A vs archived 65.36: d = {h0A-65.36:+.3f} -> "
      f"{'PASS' if g1a else 'FAIL'}")
    bF_cold = parent_fit(FLOW, 'leg F cold')
    bF_warm = fit_deep(build_sub(W, list(FLOW)), nu_be,
                       th0=list(bF_cold.x))
    dFw = abs(h0_of_a0(10**bF_warm.x[0]) - h0_of_a0(10**bF_cold.x[0]))
    g1b = dFw <= 0.2
    P(f"GZ-1b leg F cold=warm: d = {dFw:.4f} km/s/Mpc -> "
      f"{'PASS' if g1b else 'FAIL'}  (A2-i operationalization)")
    bR = parent_fit(LEGR, 'leg R')

    P(""); P("-- GZ-2 coordinates (A2-ii + A3-ii: refs FETCHED at "
            "gate time, third route first) --")
    n_ok = sum(1 for g in LEGR if NAME[g] in COORD)
    P(f"census: {n_ok}/{len(LEGR)} leg members in the CSV; "
      f"single-route rows are census-flagged (header)")
    g2 = n_ok == len(LEGR)
    import urllib.request as _ur
    import urllib.parse as _up
    from fetch_sparc_coords import candidates as _cands
    def live_ref(nm):
        for bk in ('V', 'S', 'N'):
            for c in _cands(nm):
                url = ('https://cds.unistra.fr/cgi-bin/nph-sesame/'
                       '-op/%s?%s' % (bk, _up.quote(c)))
                try:
                    with _ur.urlopen(url, timeout=30) as r:
                        txt = r.read().decode('utf-8', 'replace')
                    for ln in txt.splitlines():
                        if ln.startswith('%J '):
                            t = ln.split()
                            return float(t[1]), float(t[2]), bk, c
                except Exception:
                    pass
                time.sleep(0.15)
        return None
    SPOT = ['NGC3198', 'UGC07524', 'ESO444-G084',
            'F568-3',           # NED-only row (join-integrity grade)
            'D631-7',           # NED-only row (join-integrity grade)
            'NGC3953']          # UMa member
    P("spot-checks (6, class-spanning, live refs, < 120 arcsec "
      "per A4 -- extended-galaxy centroid conventions):")
    rows2 = {}
    with open('data/sparc_coords.csv') as f:
        for r in csv.DictReader(l for l in f if not l.startswith('#')):
            if r['sparc_name'] in SPOT:
                rows2[r['sparc_name']] = r
    for nm in SPOT:
        row = rows2[nm]
        ref = live_ref(nm)
        if ref is None:
            g2 = False
            P(f"  {nm:12s} REF-FETCH FAILED -> FAIL")
            continue
        ra_ref, de_ref, bk, cand = ref
        dra = (float(row['ra_deg']) - ra_ref)*math.cos(de_ref*D2R)
        dde = float(row['dec_deg']) - de_ref
        sep = math.hypot(dra, dde)*3600
        ok = sep < 120          # A4
        g2 &= ok
        grade = ('third-DB' if bk == 'V' else
                 ('same-DB join-integrity' if
                  (bk == 'N') == (row['src'] == 'ned') else 'cross-DB'))
        P(f"  {nm:12s} sep = {sep:6.1f} arcsec (csv {row['src']}, ref "
          f"{bk}:{cand!r}, {grade}) -> {'PASS' if ok else 'FAIL'}")
    P(f"GZ-2: {'PASS' if g2 else 'FAIL'}")

    P(""); P("-- GZ-3 pull machinery (self-world + injections, A2-iii) --")
    th = tuple(bA.x)
    subA = leg_arrays(LEGA)
    # (a) self-world: regenerate one galaxy's lgobs at the parent model
    rng0 = np.random.default_rng(99)
    order = sorted(range(len(LEGA)),
                   key=lambda k: len(subA['gpts'][k]))
    test_ks = [order[0], order[len(order)//4], order[len(order)//2],
               order[3*len(order)//4], order[-1]]
    g3 = True
    for k in test_ks:
        mm = subA['gpts'][k]
        gN = subA['gg'][mm] + th[1]*subA['gd'][mm] + subA['gb'][mm]
        sub2 = dict(subA)
        lg2 = subA['lg'].copy()
        lg2[mm] = (np.log10(gN*nu_be(gN/10**th[0]))
                   + th[3]*subA['isuma_pt'][mm])
        sub2['lg'] = lg2
        pull, sig, flags, _ = pull_profile(sub2, k, th)
        ok = abs(pull) <= 0.005
        g3 &= ok
        P(f"  self-world {NAME[LEGA[k]]:12s} ({len(mm):2d} pts): pull "
          f"{pull:+.5f} -> {'PASS' if ok else 'FAIL'}")
    # (b) shape-true injected offsets, 12 galaxies spanning depth+npts
    inj_ks = order[::max(1, len(order)//12)][:12]
    for off in (+0.05, -0.05, +0.15):
        nfail = 0
        for k in inj_ks:
            mm = subA['gpts'][k]
            gN = subA['gg'][mm] + th[1]*subA['gd'][mm] + subA['gb'][mm]
            sub2 = dict(subA)
            lg2 = subA['lg'].copy()
            lg2[mm] = (np.log10(gN*nu_be(gN/10**(th[0] + off)))
                       + th[3]*subA['isuma_pt'][mm])
            sub2['lg'] = lg2
            pull, sig, flags, _ = pull_profile(sub2, k, th)
            bar = max(0.2*abs(off), sig)
            if abs(pull - off) > bar:
                nfail += 1
                P(f"    MISS {NAME[LEGA[k]]} off {off:+.2f}: rec "
                  f"{pull:+.4f} sig {sig:.4f}")
        ok = nfail == 0
        g3 &= ok
        P(f"  inject {off:+.2f} dex on 12: "
          f"{'PASS' if ok else f'FAIL ({nfail})'}")
    P(f"GZ-3: {'PASS' if g3 else 'FAIL'}")

    P(""); P("-- GZ-4 dipole wiring (synthetic; A3 unit-permutation "
            "null) --")
    rng4 = np.random.default_rng(11)
    sig0 = 0.10
    g4 = True
    for amp in (0.05, 0.15):
        miss = 0
        for _ in range(25):
            z = rng4.uniform(-1, 1); ph = rng4.uniform(0, 2*math.pi)
            r = math.sqrt(1 - z*z)
            dh = np.array([r*math.cos(ph), r*math.sin(ph), z])
            pl = {g: (amp*float(NPOS[g] @ dh)
                      + rng4.normal(0, sig0), sig0, []) for g in LEGA}
            d, s, X, _ = units_of(LEGA, pl)
            wts = 1.0/(s*s)
            beta = dipole_fit(d, wts, X)
            Xd = np.column_stack([np.ones(len(d)), X])
            cov = np.linalg.inv((Xd.T*wts) @ Xd)
            se = math.sqrt(max(np.diag(cov)[1:]))
            rec = float(beta[1:] @ dh)
            if abs(rec - amp) > 3*se:
                miss += 1
        ok = miss <= 2      # ~3-sigma bar over 25 draws
        g4 &= ok
        P(f"  planted |A|={amp:.2f}: recovered within 3 SE in "
          f"{25-miss}/25 -> {'PASS' if ok else 'FAIL'}")
    # null p uniformity on 200 iso draws (200 unit-perms each)
    ps = []
    for i in range(200):
        pl = {g: (rng4.normal(0, sig0), sig0, []) for g in LEGA}
        r = dipole_battery(LEGA, pl, 200, 500 + i, 'iso', axes=(),
                           quiet=True)
        ps.append(r['pA'])
    ps = np.sort(ps)
    ks = float(np.max(np.abs(ps - (np.arange(1, 201) - 0.5)/200)))
    ksp = 2*math.exp(-2*200*ks*ks)        # asymptotic 2-sided
    ok = ksp >= 0.10
    g4 &= ok
    P(f"  iso null p-uniformity: KS D = {ks:.4f}, p ~ {ksp:.3f} -> "
      f"{'PASS' if ok else 'FAIL'}")
    P(f"GZ-4: {'PASS' if g4 else 'FAIL'}")

    P(""); P("-- GZ-5 hemisphere wiring --")
    subfull = build_sub(W, list(LEGA))
    b1 = fit_deep(subfull, nu_be, th0=list(bA.x))
    b2 = fit_deep(build_sub(W, list(LEGA)), nu_be, th0=list(bA.x))
    g5 = (b1.x == b2.x).all() and b1.fun == b2.fun
    P(f"  duplicated-leg determinism: fun d = {b1.fun-b2.fun:.2e}, "
      f"x equal = {bool((b1.x == b2.x).all())} -> "
      f"{'PASS' if g5 else 'FAIL'}")

    P(""); P("-- GZ-7 pool certificate --")
    cert = open('data/fitpool_gate.txt', encoding='utf-8').read()
    g7 = 'GATE PASS' in cert
    P(f"  data/fitpool_gate.txt: {'GATE PASS found' if g7 else 'NO PASS'}")
    if g7:
        from fitpool import run_tasks
        tk = [dict(key='spot0', sub='s', member='BE', kind='fit_deep',
                   th0=list(bA.x)),
              dict(key='spot1', sub='s', member='BE', kind='fit_deep',
                   th0=list(bA.x))]
        res = run_tasks(tk, {'s': subfull}, nworkers=2, tag='gz7',
                        log=lambda s: None)
        ser = fit_deep(subfull, nu_be, th0=list(bA.x))
        d0 = abs(res['spot0']['fun'] - ser.fun)
        ok = d0 == 0.0 and res['spot0'] == res['spot1']
        g7 &= ok
        P(f"  2-task spot re-check: |fun pool-serial| = {d0:.2e}, "
          f"workers agree = {res['spot0'] == res['spot1']} -> "
          f"{'PASS' if ok else 'FAIL'}")
    P(f"GZ-7: {'PASS' if g7 else 'SERIAL FALLBACK'}")

    P("")
    P("GZ-6 (path equivalence) and GZ-8 (Part-0 dependency) are "
      "evaluated in sky mode BEFORE any sky statistic (prereg SS11 "
      "order); their bars are unchanged.")
    allg = g1a and g1b and g2 and g3 and g4 and g5
    P(f"GATES: GZ-1 {'PASS' if (g1a and g1b) else 'FAIL'}  "
      f"GZ-2 {'PASS' if g2 else 'FAIL'}  GZ-3 {'PASS' if g3 else 'FAIL'}  "
      f"GZ-4 {'PASS' if g4 else 'FAIL'}  GZ-5 {'PASS' if g5 else 'FAIL'}  "
      f"GZ-7 {'PASS' if g7 else 'SERIAL'}")
    P(f"{'ALL GATES GREEN' if allg else 'STOP: a gate failed'} "
      f"[{(time.time()-t00)/60:.1f} min]")
    save()
    sys.exit(0 if allg else 1)

# =====================================================================
if MODE == 'part0':
    P(""); P("-- PART 0: R50-C11, the sky-matched injection arm --")
    legA82 = [int(g) for g in W['legA']]
    gN1 = W['gg'] + 1.0*W['gd'] + W['gb']
    ARCH73 = [-3.49, -4.08, +3.24, +0.26, +3.44, +2.21, -0.33, -6.57]
    SEEDS = (11, 23, 42, 101, 202, 303, 404, 505)

    P("regression cell (OLD config: s_int 0.08, rho 0, c=1.0, "
      "truth 73, 10T streams):")
    mock_full = np.empty_like(W['lgobs'])
    errs = []
    for seed in SEEDS:
        rng = np.random.default_rng(1000*seed + 73)
        a0t = a0_of_h0(73.0)
        base = np.log10(gN1*nu_be(gN1/a0t))
        mock_full[:] = base + rng.normal(0, np.sqrt(W['sig2'] + 0.08**2))
        voff = [rng.normal(0, W['sigv'][g]) for g in legA82]
        bm = fit_deep(build_sub(W, list(legA82), lg_src=mock_full.copy(),
                                dlg_per_occ=voff), nu_be)
        e = 100*(h0_of_a0(10**bm.x[0]) - 73.0)/73.0
        errs.append(e)
        P(f"  seed {seed}: {e:+.2f}  (archived "
          f"{ARCH73[SEEDS.index(seed)]:+.2f})  [{time.time()-t00:.0f}s]")
    dmean = np.mean(errs) - np.mean(ARCH73)
    reg_ok = abs(dmean) <= 0.10
    P(f"regression: mean {np.mean(errs):+.3f} vs archived "
      f"{np.mean(ARCH73):+.3f}; d = {dmean:+.3f} pp -> "
      f"{'PASS' if reg_ok else 'FAIL'}")
    if not reg_ok:
        P("STOP: regression cell failed (engine drift)")
        save(); sys.exit(1)

    P("")
    P("the sky-matched map (s_int 0.0324, rho 0.62, tiers x truths, "
      "8 seeds each):")
    gal_of_pt = W['gal_id']
    ngal_all = int(gal_of_pt.max()) + 1
    results = {}
    for c in (1.0, 1.7, 2.5):
        for h0t in (62.0, 73.0, 85.0):
            a0t = a0_of_h0(h0t)
            base = np.log10(gN1*nu_be(gN1/a0t))
            sig = np.sqrt(W['sig2'] + S_INT_SKY**2)
            errs = []
            for seed in SEEDS:
                rng = np.random.default_rng(1000*seed + int(h0t)
                                            + int(100*c))
                zg = rng.normal(size=ngal_all)
                zi = rng.normal(size=len(base))
                e = sig*(math.sqrt(RHO_SKY)*zg[gal_of_pt]
                         + math.sqrt(1 - RHO_SKY)*zi)
                voff = [rng.normal(0, c*W['sigv'][g]) for g in legA82]
                bm = fit_deep(build_sub(W, list(legA82),
                                        lg_src=(base + e).copy(),
                                        dlg_per_occ=voff), nu_be)
                errs.append(100*(h0_of_a0(10**bm.x[0]) - h0t)/h0t)
            errs = np.array(errs)
            se = errs.std(ddof=1)/math.sqrt(len(errs))
            results[(c, h0t)] = (errs.mean(), 2*se, errs.std(ddof=1))
            P(f"  tier {c:.1f} truth {h0t:3.0f}: bias {errs.mean():+.2f} "
              f"+- {2*se:.2f} (2SE), SD {errs.std(ddof=1):.2f} %  "
              f"[{(time.time()-t00)/60:.1f} min]")
    P("")
    P("C11 DELIVERABLE (quote wherever 'injection-validated' is used "
      "of this meter):")
    P("  tier | truth 62 | truth 73 | truth 85   (bias +- 2SE / SD, %)")
    for c in (1.0, 1.7, 2.5):
        row = "  %.1f " % c
        for h0t in (62.0, 73.0, 85.0):
            m, s2e, sd = results[(c, h0t)]
            row += "| %+0.2f+-%.2f / %.2f " % (m, s2e, sd)
        P(row)
    viol = []
    for h0t in (62.0, 73.0):
        m, s2e, sd = results[(1.7, h0t)]
        if abs(m) > max(1.0, s2e):
            viol.append(h0t)
    if viol:
        P(f"VALIDITY CLAUSE FIRED at tier 1.7, truths {viol}: the 10T "
          f"validity-domain wording gains a dated tier-qualified "
          f"annotation (no number changes).")
    else:
        P("validity clause: NOT fired at tier 1.7 (truths 62/73 inside "
          "max(1%, 2SE)) -- the 62-75 domain survives sky-matched noise.")
    P(f"[part 0 done, {(time.time()-t00)/60:.1f} min]")
    save()
    sys.exit(0)

# =====================================================================
# MODE == 'sky'
P(""); P("== SKY MODE (order: GZ-8 check, census, Part 4 worlds, ==")
P("==           Part 2 pulls, Part 3 statistics, letter)       ==")

# ---- GZ-8: Part-0 dependency ---------------------------------------
g8 = os.path.exists('data/stage10z_part0.txt') and \
     'C11 DELIVERABLE' in open('data/stage10z_part0.txt',
                               encoding='utf-8').read()
P(f"GZ-8 Part-0 dependency: {'PASS' if g8 else 'FAIL -- power rows UNLICENSED'}")

# ---- parents --------------------------------------------------------
P(""); P("-- parents --")
bA = parent_fit(LEGA, 'leg A')
bF = parent_fit(FLOW, 'leg F')
bR = parent_fit(LEGR, 'leg R')
thA, thF, thR = tuple(bA.x), tuple(bF.x), tuple(bR.x)

# ---- Part 1: census -------------------------------------------------
P(""); P("-- Part 1 census --")
for tag, leg in (('A', LEGA), ('F', FLOW), ('R', LEGR)):
    ns_ = np.vstack([NPOS[g] for g in leg])
    mom = float(np.linalg.norm(ns_.mean(axis=0)))
    single = [NAME[g] for g in leg if COORD[NAME[g]][2] != 'both']
    P(f"leg {tag}: N={len(leg)}  |<n>| = {mom:.3f}  single-route = "
      f"{len(single)} ({', '.join(single) if len(single) <= 22 else 'list in CSV'})")
    for ax in ('CMB', 'Zhou17', 'Chang18', 'Migkas', 'CF4flow'):
        pl, mi = hemi_split(leg, AXES[ax])
        P(f"    axis {ax:8s}: {len(pl)}/{len(mi)}")
uma = [g for g in LEGA if ISUMA[g]]
P(f"UMa block: {len(uma)} members (positions move rigidly under the "
  f"A1 rotation null by construction)")

# ---- Part 4: worlds + power (BEFORE any sky pull) --------------------
P(""); P("-- Part 4 worlds/power (C11-licensed tier 1.7; A3 "
        "granularity 400 unit-perms/rep) --")
NREP = 200
NROTREP = 400
rngW = np.random.default_rng(3131)

def world_battery(leg, th, field_fn, tag, dist_fn=None, nrep=NREP):
    det005, det05, amps, sds = 0, 0, [], []
    t0 = time.time()
    for rep in range(nrep):
        fld = field_fn(rep) if field_fn else None
        der = dist_fn(rep) if dist_fn else None
        sub = mock_sub(leg, th, rngW, tier=1.7, la0_field=fld,
                       dist_err=der)
        pl = {}
        for k, g in enumerate(leg):
            pull, sig, flags, _ = pull_profile(sub, k, th)
            pl[g] = (pull, sig, flags)
        r = dipole_battery(leg, pl, NROTREP, 3131*1000 + rep, tag,
                           axes=(), quiet=True)
        rank = int(round(r['pA']*(1 + NROTREP))) - 1
        if rank <= 2:
            det005 += 1
        if r['pA'] <= 0.05:
            det05 += 1
        amps.append(r['amp'])
        sds.append(np.std([pl[g][0] for g in leg]))
        if (rep + 1) % 50 == 0:
            P(f"    ... {tag} {rep+1}/{nrep} "
              f"[{(time.time()-t0)/60:.1f} min]")
    P(f"  {tag}: P(p<=0.005) = {det005/nrep:.3f}  P(p<=0.05) = "
      f"{det05/nrep:.3f}  |A| med {np.median(amps):.4f}  pull SD "
      f"{np.median(sds):.4f} (trap-#34 row)")
    return dict(d005=det005/nrep, d05=det05/nrep,
                amp=float(np.median(amps)), sd=float(np.median(sds)))

W4 = {}
W4['ISO_A'] = world_battery(LEGA, thA, None, 'W-ISO leg A')
step = math.log10((2 + 0.37)/(2 - 0.37))/2     # Zhou level 0.37
W4['ZHOU_A'] = world_battery(
    LEGA, thA,
    lambda rep: {g: (+step if float(NPOS[g] @ AXES['Zhou17']) > 0
                     else -step) for g in LEGA}, 'W-ZHOU leg A')
camp = math.log10(math.e)*0.25                 # Chang dipole 0.25
W4['CHANG_A'] = world_battery(
    LEGA, thA,
    lambda rep: {g: camp*float(NPOS[g] @ AXES['Chang18'])
                 for g in LEGA}, 'W-CHANG leg A')
def flow_field(rep):
    return None
def flow_dist(rep):
    return {g: 419.0*float(NPOS[g] @ AXES['CF4flow'])/(73.0*DMPC[g])
            for g in FLOW}
W4['FLOW_F'] = world_battery(FLOW, thF, None, 'W-FLOW leg F',
                             dist_fn=flow_dist)
W4['ISO_F'] = world_battery(FLOW, thF, None, 'W-ISO leg F')
rngV = np.random.default_rng(31313)
def void_field(amp):
    def f(rep):
        z = rngV.uniform(-1, 1); ph = rngV.uniform(0, 2*math.pi)
        r = math.sqrt(1 - z*z)
        dh = np.array([r*math.cos(ph), r*math.sin(ph), z])
        return {g: amp*(DMPC[g]/50.0)*float(NPOS[g] @ dh) for g in LEGA}
    return f
W4['VOID_A_lo'] = world_battery(LEGA, thA, void_field(0.01),
                                'W-VOID leg A amp 0.01', nrep=100)
W4['VOID_A_hi'] = world_battery(LEGA, thA, void_field(0.05),
                                'W-VOID leg A amp 0.05', nrep=100)

P(""); P("  min-detectable-amplitude scan (Chang-shape, leg A, "
        "100 reps/point, p<=0.005 bar):")
MDA = {}
for amp in (0.02, 0.04, 0.06, 0.08, 0.11, 0.16):
    r = world_battery(
        LEGA, thA,
        lambda rep, a=amp: {g: a*float(NPOS[g] @ AXES['Chang18'])
                            for g in LEGA},
        f'  scan amp {amp:.2f}', nrep=100)
    MDA[amp] = r['d005']

# trap-#35: P(fire | own world) per branch
p_aniso_fire = W4['CHANG_A']['d005']
p_flow_fire = W4['FLOW_F']['d005']
P("")
P(f"trap-#35 branch power: P(Z-ANISO fires | W-CHANG) = "
  f"{p_aniso_fire:.3f}; P(Z-FLOW-IMPRINT fires | W-FLOW) = "
  f"{p_flow_fire:.3f}")
DEMOTED = []
if p_aniso_fire < 0.5:
    DEMOTED.append('Z-ANISO-CANDIDATE')
if p_flow_fire < 0.5:
    DEMOTED.append('Z-FLOW-IMPRINT')
P(f"demotion rule: {DEMOTED if DEMOTED else 'no branch demoted'}")

# ---- GZ-6: path equivalence (full-refit spots vs pull prediction) ---
P(""); P("-- GZ-6 path equivalence (10 W-ZHOU spot injections, "
        "hemisphere refits vs pull prediction) --")
try:
    from fitpool import run_tasks
    HAVE_POOL = 'GATE PASS' in open('data/fitpool_gate.txt',
                                    encoding='utf-8').read()
except Exception:
    HAVE_POOL = False
spot_pred, spot_refit = [], []
rngS = np.random.default_rng(6161)
tasksS, subsS = [], {}
plusZ, minusZ = hemi_split(LEGA, AXES['Zhou17'])
for j in range(10):
    fld = {g: (+step if float(NPOS[g] @ AXES['Zhou17']) > 0 else -step)
           for g in LEGA}
    sub = mock_sub(LEGA, thA, rngS, tier=1.7, la0_field=fld)
    pl = {}
    for k, g in enumerate(LEGA):
        pull, sig, flags, _ = pull_profile(sub, k, thA)
        pl[g] = (pull, sig)
    wp = np.array([1/(pl[g][1]**2) for g in plusZ])
    wm = np.array([1/(pl[g][1]**2) for g in minusZ])
    dp = np.array([pl[g][0] for g in plusZ])
    dm = np.array([pl[g][0] for g in minusZ])
    spot_pred.append(float(np.sum(wp*dp)/np.sum(wp)
                           - np.sum(wm*dm)/np.sum(wm)))
    # full-refit legs on the same mock
    lgmap = sub['lg']
    for half, nmk in ((plusZ, f's{j}p'), (minusZ, f's{j}m')):
        s2 = build_sub(W, list(half))
        # transplant the mock lgobs point-blocks
        idx = {g: k for k, g in enumerate(LEGA)}
        parts = [lgmap[sub['gpts'][idx[g]]] for g in half]
        s2 = dict(s2); s2['lg'] = np.concatenate(parts)
        subsS[nmk] = s2
        tasksS.append(dict(key=nmk, sub=nmk, member='BE',
                           kind='fit_deep', th0=list(bA.x)))
if HAVE_POOL:
    resS = run_tasks(tasksS, subsS, tag='gz6', log=P)
else:
    resS = {t['key']: {'fun': None, 'x': list(fit_deep(
        subsS[t['sub']], nu_be, th0=list(t['th0'])).x)}
        for t in tasksS}
for j in range(10):
    spot_refit.append(resS[f's{j}p']['x'][0] - resS[f's{j}m']['x'][0])
spot_pred = np.array(spot_pred); spot_refit = np.array(spot_refit)
slope = float(np.sum(spot_pred*spot_refit)/np.sum(spot_pred**2))
g6 = 0.75 <= slope <= 1.25
P(f"GZ-6: refit-vs-pull slope = {slope:.3f} (10 spots) -> "
  f"{'PASS' if g6 else 'FAIL -- power claims ride full-refit rows only'}")

# ---- Part 2: the pull map (SKY) --------------------------------------
P(""); P("-- Part 2: sky pulls --")
PULLS = {}
for tag, leg, th in (('A', LEGA, thA), ('F', FLOW, thF),
                     ('R', LEGR, thR)):
    P(f"  leg {tag}:")
    PULLS[tag] = leg_pulls(leg, th, tag)
    d = np.array([PULLS[tag][g][0] for g in leg])
    s = np.array([PULLS[tag][g][1] for g in leg])
    sp = s_pop_of(PULLS[tag])
    nfl = sum(1 for g in leg if PULLS[tag][g][2])
    P(f"  leg {tag}: pull SD {np.std(d):.4f} dex, med sigma_g "
      f"{np.median(s):.4f}, s_pop {sp:.4f}, flagged {nfl}/{len(leg)}")
    P(f"  trap-#34: sky pull SD {np.std(d):.4f} vs world-realized "
      f"{'A' if tag != 'F' else 'F'}-ISO {W4['ISO_' + ('A' if tag != 'F' else 'F')]['sd']:.4f}")
with open('data/stage10z_map.csv', 'w', newline='') as f:
    f.write('# stage 10Z per-galaxy la0 pulls at frozen parent '
            'globals; prereg 1bd7a59\n')
    w = csv.writer(f)
    w.writerow(['sparc_name', 'leg', 'l_deg', 'b_deg', 'D_mpc',
                'pull_dex', 'sigma_dex', 'flags'])
    for tag, leg in (('A', LEGA), ('F', FLOW), ('R', LEGR)):
        for g in leg:
            pull, sig, flags = PULLS[tag][g]
            l_, b_, _ = COORD[NAME[g]]
            w.writerow([NAME[g], tag, '%.4f' % l_, '%.4f' % b_,
                        '%.2f' % DMPC[g], '%+.5f' % pull,
                        '%.5f' % sig, '|'.join(flags)])
P("  map written: data/stage10z_map.csv")

# ---- Part 3: the registered statistics -------------------------------
P(""); P("-- Part 3: statistics (A3 unit-permutation nulls; "
        "hemispheres: random axes) --")
NROT = 10000
P("PRIMARY free-direction dipole (Bonferroni x3 across legs):")
RES = {}
RES['A'] = dipole_battery(LEGA, PULLS['A'], NROT, 2727, 'leg A')
RES['F'] = dipole_battery(FLOW, PULLS['F'], NROT, 2727, 'leg F')
RES['R'] = dipole_battery(LEGR, PULLS['R'], NROT, 2727, 'leg R',
                          stratified=True)
P("")
P("profile filters (co-reads):")
RES['F_qm1'] = dipole_battery(FLOW, PULLS['F'], NROT, 2727,
                              'leg F', axes=(), qprof=-1)
RES['A_qp1'] = dipole_battery(LEGA, PULLS['A'], NROT, 2727,
                              'leg A', axes=(), qprof=+1)
P("")
P("UMa diagnostics (A1 supplementary, not letter-bearing):")
nouma = [g for g in LEGA if not ISUMA[g]]
RES['A_noUMa'] = dipole_battery(nouma, {g: PULLS['A'][g]
                                        for g in nouma},
                                NROT, 2727, 'leg A drop-UMa', axes=())

# hemisphere refits
P(""); P("hemisphere refits (null = 200 random axes, min-side >= 8):")
def hemi_battery(leg, th0x, skyaxes, tag):
    axs, redraws = uniform_axes(200, 4343, leg)
    all_axes = [AXES[a] for a in skyaxes] + axs
    tasks, subs, meta = hemi_tasks(leg, all_axes, th0x, tag)
    P(f"  {tag}: {len(tasks)} fits ({redraws} redraws) ...")
    if HAVE_POOL:
        res = run_tasks(tasks, subs, tag=f'hemi{tag}', log=P)
    else:
        res = {t['key']: {'x': list(fit_deep(subs[t['sub']], nu_be,
                                             th0=list(t['th0'])).x)}
               for t in tasks}
    deltas = []
    for m in meta:
        if m is None:
            deltas.append(None)
            continue
        kp, km, npl, nmi = m
        deltas.append(res[kp]['x'][0] - res[km]['x'][0])
    sky = {}
    for i, a in enumerate(skyaxes):
        dsky = deltas[i]
        null = np.array([d for d in deltas[len(skyaxes):]
                         if d is not None])
        p = (1 + int(np.sum(np.abs(null) >= abs(dsky))))/(1 + len(null))
        kp, km, npl, nmi = meta[i]
        h0p = h0_of_a0(10**res[kp]['x'][0])
        h0m = h0_of_a0(10**res[km]['x'][0])
        P(f"  {tag} axis {a}: Delta_la0 = {dsky:+.4f} ({npl}/{nmi}); "
          f"H0-equiv {h0p:.1f} vs {h0m:.1f} (subset diagnostics, NOT "
          f"meter readings); p_rot = {p:.4f} (null SD "
          f"{null.std():.4f})")
        sky[a] = (dsky, p, null)
    return sky

HEMI_A = hemi_battery(LEGA, bA.x, ['CMB', 'Zhou17'], 'A')
HEMI_R = hemi_battery(LEGR, bR.x, ['Zhou17'], 'R')

# replication read (leg R at the Zhou axis, their convention)
P(""); P("replication read (leg R at Zhou axis, their "
        "(max-min)/mean convention):")
dR, pR, nullR = HEMI_R['Zhou17']
lvl = abs(2*(10**dR - 1)/(10**dR + 1))
lvl_null95 = float(np.percentile(
    np.abs(2*(10**nullR - 1)/(10**nullR + 1)), 95))
lvl_sig = float(np.std(np.abs(2*(10**nullR - 1)/(10**nullR + 1))))
P(f"  our level at their axis = {lvl:.3f} (their claim 0.37 +- 0.04); "
  f"random-axis-null 95th pct = {lvl_null95:.3f}")
if lvl + 2*lvl_sig < 0.29:
    P("  -> 'not reproduced at face value at leg-R grade' "
      "(pre-registered arithmetic)")
if pR >= 0.05:
    P("  -> 'consistent with isotropy at leg-R grade'")
maxlvl_null = None  # free-direction max: E[max] from the dipole null
P(f"  order-statistic re-grade: our leg-R free-direction dipole "
  f"|A| = {RES['R']['amp']:.4f} vs permutation-null median "
  f"{RES['R']['nullmed']:.4f} / 95th {RES['R']['null95']:.4f}")

# ---- letter -----------------------------------------------------------
P(""); P("-- LETTER (SS8; demotions applied: "
        f"{DEMOTED if DEMOTED else 'none'}) --")
pA_A, pA_F = RES['A']['pA'], RES['F']['pA']
fired = None
if (pA_F <= 0.005 and 'Z-FLOW-IMPRINT' not in DEMOTED
        and pA_A >= 0.05):
    fired = 'Z-FLOW-IMPRINT'
elif pA_A <= 0.005 and 'Z-ANISO-CANDIDATE' not in DEMOTED:
    fired = 'Z-ANISO-CANDIDATE (pending C5 co-requirement + '\
            'carrier drops -- computed below)'
elif pA_A >= 0.05 and pA_F >= 0.05:
    fired = 'Z-ISO-FLOOR'
else:
    fired = 'Z-MIXED'
P(f"letter branch: {fired}")
P(f"  leg A p_A = {pA_A:.4f}; leg F p_A = {pA_F:.4f}; leg R p_A = "
  f"{RES['R']['pA']:.4f} (Bonferroni x3: multiply by 3)")
P(f"  power floors (Chang-shape, leg A, p<=0.005): " +
  ", ".join(f"{a:.2f}->{MDA[a]:.2f}" for a in sorted(MDA)))
P(f"  W-ZHOU detection {W4['ZHOU_A']['d005']:.2f}, W-CHANG "
  f"{W4['CHANG_A']['d005']:.2f}, W-FLOW {W4['FLOW_F']['d005']:.2f}, "
  f"W-VOID lo/hi {W4['VOID_A_lo']['d005']:.2f}/"
  f"{W4['VOID_A_hi']['d005']:.2f}")
P(f"[sky mode done, {(time.time()-t00)/60:.1f} min; letter grammar "
  f"finalized in the verdict after C5/carrier computations if a "
  f"positive fired]")
save()
