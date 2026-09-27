"""
STAGE 10Z -- POST-SKY DIAGNOSTIC D7 (round-53 input, companion to
calcs/stage10z_diag.py; same post-hoc status, no letter authority).

D7 = the C5-style galaxy bootstrap of the hemisphere cell at the Zhou
axis (the registered C5 machinery -- 200 reps, UMa-blocked, seed 5151
-- applied to the surviving co-read, which as a co-read never carried
a registered C5 requirement of its own; the round asked-for read is
P_boot(Delta > 0) and the 5th percentile). Construction: within-half
unit resampling (the split axis is FIXED; each hemisphere's units --
UMa = one block, others singletons -- are resampled with replacement
within their hemisphere; both halves refit per rep).

D8 = the NAMED-AXIS label-permutation null (the outside reviewer's
demanded primary, and the prereg's own pre-A1 SS6 construction):
membership counts FROZEN at the sky split (67/11 leg A, 120/29 leg
R), minus-side labels drawn at random among non-UMa units (the UMa
block cannot fit the minority side, so it is frozen to plus --
disclosed), statistic = the full fit_deep refit Delta_la0. 400 reps,
seed 6363. Alongside: the pull-level named-axis permutation p at
10^4 perms under three weightings (1/sig^2, s_pop-robust,
unweighted), the polar-restriction contrast (|mu| > 0.3), and the
IVW drop-one of the top minority carrier -- the reviewer's own
numbers re-derived before adoption.

D9 = the SS6-promised order-statistic re-grade at pull-proxy grade
(the stage under-delivered it: the printed re-grade used the pull
dipole, not the hemisphere functional): under the unit-permutation
null, the MAX over a fixed 500-axis sky scan of the |IVW hemisphere
contrast|, converted to the (max-min)/mean level convention ->
E[max] and the 95th of the max, set against Zhou's 0.37 and our
fixed-axis levels. Pull-proxy grade licensed by GZ-6 (slope 0.982),
disclosed. Also here: the EDGE-censoring re-read of the trap-#34
overdispersion row (the reviewer's finding: the +29% is carried by
the grid-censored pulls).

D10 = the frozen-nuisance half profile (the reviewer's "fastest
knife" for the absorption reading): per half, the la0 profile at
FROZEN parent (f, s_int, u) = the sum of the per-galaxy profile
objective curves; Delta_frozen vs the free-refit Delta. If the free
refit inflates the contrast relative to frozen nuisances, the cell
is nuisance absorption; if not, not.

D11 = provenance x hemisphere cross-tab for leg A (fd codes as-is),
the operative UMa block roster vs the prereg SS16 box (the reviewer
found the box and the block disagree), and the named edge cases
(NGC3992, NGC3972, NGC4157, NGC4183).

D12 = fixed-axis hemisphere power rows the stage never had (the
reviewer's demand 5 at fixed-axis grade): P(|Delta_world| >=
|Delta_sky|) under W-ZHOU (level-0.37 step at the Zhou axis) at
kappa = 1 and kappa = matched, leg A, 200 reps each -- read with
D4's W-ISO rows to give the hemisphere cell its own detection/false-
alarm pair.

-> data/stage10z_boot.txt
"""
import math, os, re, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)

SRCZ = open(os.path.join(HERE, 'stage10z_dipole.py'),
            encoding='utf-8').read()
cutz = SRCZ.index("if MODE == 'gates':")
NS = {'__name__': 'stage10z_defs',
      '__file__': os.path.join(HERE, 'stage10z_dipole.py')}
_argv = sys.argv
sys.argv = ['stage10z_dipole.py', 'sky']
exec(compile(SRCZ[:cutz], 'stage10z_defs', 'exec'), NS)
sys.argv = _argv
NS['OUTFILE'] = 'data/stage10z_boot_execguard.txt'

W = NS['W']; LEGA = NS['LEGA']; LEGR = NS['LEGR']
NAME = NS['NAME']; ISUMA = NS['ISUMA']; AXES = NS['AXES']
build_sub, fit_deep, nu_be = NS['build_sub'], NS['fit_deep'], NS['nu_be']
hemi_split = NS['hemi_split']
from fitpool import run_tasks
assert 'GATE PASS' in open('data/fitpool_gate.txt', encoding='utf-8').read()

OUT = []
def P(s=""):
    print(s, flush=True)
    OUT.append(s)

t00 = time.time()
SKY = open('data/stage10z_skyread.txt', encoding='utf-8').read()

S_INT_SKY, RHO_SKY = NS['S_INT_SKY'], NS['RHO_SKY']
def kmock2(leg, th, rng, tier, kappa, la0_field=None):
    """kappa-scaled variant of the stage's mock_sub (same body; both
    noise legs scaled jointly); identity-gated below at kappa = 1."""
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

_thg = tuple(fit_deep(build_sub(W, list(LEGA)), nu_be).x)
_r1 = np.random.default_rng(778); _r2 = np.random.default_rng(778)
_a = NS['mock_sub'](LEGA, _thg, _r1, tier=1.7)
_b = kmock2(LEGA, _thg, _r2, 1.7, 1.0)
assert np.array_equal(_a['lg'], _b['lg']), 'kmock2 identity gate FAILED'

P("STAGE 10Z DIAGNOSTIC D7 -- hemisphere-cell galaxy bootstrap "
  "(post-hoc, round-53 input)")
P("C5 machinery: 200 reps, UMa-blocked, seed 5151; within-half unit "
  "resampling, split axis FIXED (Zhou)")
P("")

for tag, leg in (('A', LEGA), ('R', LEGR)):
    m = re.search(rf"{tag} axis Zhou17: Delta_la0 = (\S+) "
                  rf"\((\d+)/(\d+)\)", SKY)
    dsky = float(m.group(1))
    parent = fit_deep(build_sub(W, list(leg)), nu_be)
    plus, minus = hemi_split(leg, AXES['Zhou17'])
    def units(half):
        uma = [g for g in half if ISUMA[g]]
        singles = [[g] for g in half if not ISUMA[g]]
        return singles + ([uma] if uma else [])
    up, um = units(plus), units(minus)
    P(f"leg {tag}: split {len(plus)}/{len(minus)}; units "
      f"{len(up)}/{len(um)} (UMa block on the plus side: "
      f"{any(len(u) > 1 for u in up)})")
    rng = np.random.default_rng(5151)
    tasks, subs = [], {}
    for rep in range(200):
        for lab, uu in (('p', up), ('m', um)):
            draw = rng.integers(0, len(uu), size=len(uu))
            gals = [g for i in draw for g in uu[i]]
            key = f'B{tag}{rep}{lab}'
            subs[key] = build_sub(W, gals)
            tasks.append(dict(key=key, sub=key, member='BE',
                              kind='fit_deep', th0=list(parent.x)))
    res = run_tasks(tasks, subs, tag=f'd7{tag}', log=lambda s: None)
    db = np.array([res[f'B{tag}{r}p']['x'][0]
                   - res[f'B{tag}{r}m']['x'][0] for r in range(200)])
    psign = float(np.mean(db > 0))
    P(f"  Delta_sky = {dsky:+.4f}; boot mean {db.mean():+.4f}, "
      f"SD {db.std():.4f}")
    P(f"  percentiles: 5th {np.percentile(db,5):+.4f}  16th "
      f"{np.percentile(db,16):+.4f}  50th {np.percentile(db,50):+.4f}"
      f"  84th {np.percentile(db,84):+.4f}  95th "
      f"{np.percentile(db,95):+.4f}")
    P(f"  P_boot(Delta > 0) = {psign:.3f}  (C5-style sign bar for "
      f"ESTABLISHED-grade positives is >= 0.95)")
    P(f"  [{(time.time()-t00)/60:.1f} min]")
    P("")

# ================= D8: named-axis label-permutation null ===========
P("== D8 named-axis nulls (membership frozen; labels permuted) ==")
P("   (the outside reviewer's demanded primary; also the prereg's")
P("    own pre-A1 SS6 hemisphere null construction)")
pull_profile = NS['pull_profile']
leg_arrays = NS['leg_arrays']
s_pop_of = NS['s_pop_of']
NPOS = NS['NPOS']; NAME2 = NS['NAME']

for tag, leg in (('A', LEGA), ('R', LEGR)):
    m = re.search(rf"{tag} axis Zhou17: Delta_la0 = (\S+) "
                  rf"\((\d+)/(\d+)\)", SKY)
    dsky = float(m.group(1))
    parent = fit_deep(build_sub(W, list(leg)), nu_be)
    th = tuple(parent.x)
    plus, minus = hemi_split(leg, AXES['Zhou17'])
    nmi = len(minus)
    nonuma = [g for g in leg if not ISUMA[g]]
    P(f"leg {tag}: sky Delta {dsky:+.4f} ({len(plus)}/{nmi}); UMa "
      f"frozen to plus (block of 26 cannot fit minority {nmi})")

    # pull-level named-axis permutation (10^4 shared picks, three
    # weightings scored on the SAME picks)
    sub = leg_arrays(leg)
    pull, sig, flg, objsum = {}, {}, {}, {}
    for k, g in enumerate(leg):
        p_, s_, fl_, oc_ = pull_profile(sub, k, th)
        pull[g], sig[g], flg[g] = p_, s_, fl_
        objsum[g] = oc_
    sp = s_pop_of({g: (pull[g], sig[g], []) for g in leg})
    d = np.array([pull[g] for g in leg])
    ss = np.array([sig[g] for g in leg])
    isminus = np.array([g in set(minus) for g in leg])
    isuma_a = np.array([ISUMA[g] for g in leg])
    nonuma_idx = np.where(~isuma_a)[0]
    rngp = np.random.default_rng(6262)
    PICKS = [rngp.choice(nonuma_idx, size=nmi, replace=False)
             for _ in range(10000)]

    def contrast(w, mask):
        return float(np.sum(w[~mask]*d[~mask])/np.sum(w[~mask])
                     - np.sum(w[mask]*d[mask])/np.sum(w[mask]))

    for wtag, w in (('1/sig^2', 1.0/ss**2),
                    (f'robust 1/(sig^2+{sp:.3f}^2)',
                     1.0/(ss*ss + sp*sp)),
                    ('unweighted', np.ones(len(d)))):
        c_sky = contrast(w, isminus)
        nex = 0
        mask = np.zeros(len(d), bool)
        for pick in PICKS:
            mask[:] = False
            mask[pick] = True
            if abs(contrast(w, mask)) >= abs(c_sky):
                nex += 1
        pp = (1 + nex)/10001
        P(f"  pull-level [{wtag:28s}]: contrast {c_sky:+.4f}, "
          f"named-axis perm p = {pp:.4f}")

    # polar-restriction contrast + top-carrier drop (IVW weighting)
    mu = np.array([float(NPOS[g] @ AXES['Zhou17']) for g in leg])
    w2 = 1.0/ss**2
    c_full = contrast(w2, isminus)
    slp = (~isminus) & (mu > 0.3)
    slm = isminus & (mu < -0.3)
    if slm.sum() >= 1:
        cpol = (float(np.sum(w2[slp]*d[slp])/np.sum(w2[slp]))
                - float(np.sum(w2[slm]*d[slm])/np.sum(w2[slm])))
        P(f"  polar restriction |mu| > 0.3: {int(slp.sum())} vs "
          f"{int(slm.sum())} galaxies, IVW contrast {cpol:+.4f} "
          f"(full-split IVW {c_full:+.4f})")
    else:
        P(f"  polar restriction |mu| > 0.3: minority side has no "
          f"such member (full-split IVW {c_full:+.4f})")
    wsh = np.where(isminus, w2, 0.0)
    topg = leg[int(np.argmax(wsh))]
    keepw = np.where(np.array([g == topg for g in leg]), 0.0, w2)
    cdrop = (float(np.sum(w2[~isminus]*d[~isminus])
                   / np.sum(w2[~isminus]))
             - float(np.sum(keepw[isminus]*d[isminus])
                     / np.sum(keepw[isminus])))
    P(f"  top minority IVW carrier = {NAME2[topg]}; drop -> IVW "
      f"contrast {cdrop:+.4f}")

    # refit-grade label permutation (400 reps, membership frozen,
    # seed 6363; chunks of 100 reps to bound sub memory)
    rngl = np.random.default_rng(6363)
    picks = [list(rngl.choice(nonuma, size=nmi, replace=False))
             for _ in range(400)]
    resall = {}
    for lo in range(0, 400, 100):
        tasks, subs = [], {}
        for rep in range(lo, min(lo + 100, 400)):
            pset = set(picks[rep])
            pl_h = [g for g in leg if g not in pset]
            for lab, half in (('p', pl_h), ('m', picks[rep])):
                key = f'L{tag}{rep}{lab}'
                subs[key] = build_sub(W, list(half))
                tasks.append(dict(key=key, sub=key, member='BE',
                                  kind='fit_deep',
                                  th0=list(parent.x)))
        resall.update(run_tasks(tasks, subs, tag=f'd8{tag}{lo}',
                                log=lambda s: None))
    dl = np.array([resall[f'L{tag}{r}p']['x'][0]
                   - resall[f'L{tag}{r}m']['x'][0]
                   for r in range(400)])
    k2 = int(np.sum(np.abs(dl) >= abs(dsky)))
    P(f"  REFIT label-permutation null (seed 6363): mean "
      f"{dl.mean():+.4f} SD {dl.std():.4f}; two-sided p = "
      f"{(1+k2)/401:.4f} (exceedances {k2}/400)  "
      f"[{(time.time()-t00)/60:.1f} min]")

    # ---- D9: SS6 order-statistic re-grade, pull-proxy grade --------
    rngm = np.random.default_rng(6464)
    zax = []
    while len(zax) < 500:
        z = rngm.uniform(-1, 1); ph = rngm.uniform(0, 2*math.pi)
        r_ = math.sqrt(1 - z*z)
        ax = np.array([r_*math.cos(ph), r_*math.sin(ph), z])
        pl_, mi_ = hemi_split(leg, ax)
        if min(len(pl_), len(mi_)) >= 8:
            zax.append(ax)
    NM = np.vstack([NPOS[g] for g in leg])
    SIDE = np.vstack([NM @ ax > 0 for ax in zax])      # 500 x N
    w9 = 1.0/ss**2
    def maxlevel(dv):
        wp = SIDE @ (w9*dv); wtp = SIDE @ w9
        wm = (~SIDE) @ (w9*dv); wtm = (~SIDE) @ w9
        dd = wp/wtp - wm/wtm
        lv = np.abs(2*(10**dd - 1)/(10**dd + 1))
        return float(np.max(lv))
    mx_sky = maxlevel(d)
    mxs = np.empty(1000)
    for i in range(1000):
        dv = d.copy()
        perm = rngm.permutation(nonuma_idx)
        dv[nonuma_idx] = d[perm]
        mxs[i] = maxlevel(dv)
    P(f"  D9 SS6 max-over-axes re-grade (pull-proxy, 500-axis scan, "
      f"1000 unit-perms):")
    P(f"     sky max level = {mx_sky:.3f}; null E[max] = "
      f"{mxs.mean():.3f}, null 95th of max = "
      f"{np.percentile(mxs, 95):.3f}  (Zhou claim 0.37; single-axis "
      f"null 95th printed 0.355)")

    # ---- D10: frozen-nuisance half profile -------------------------
    grid = th[0] + np.linspace(-0.5, 0.5, 25)
    def half_frozen(half):
        tot = np.sum([objsum[g] for g in half], axis=0)
        i0 = int(np.argmin(tot))
        if i0 in (0, 24):
            return grid[i0], True
        y0, y1, y2 = tot[i0-1], tot[i0], tot[i0+1]
        h = grid[1] - grid[0]
        dx = 0.5*(y0 - y2)/(y0 - 2*y1 + y2)*h
        return grid[i0] + dx, False
    lp, ep = half_frozen(plus)
    lm, em = half_frozen(minus)
    P(f"  D10 frozen-nuisance half profile: Delta_frozen = "
      f"{lp-lm:+.4f}{' [EDGE]' if (ep or em) else ''} vs free-refit "
      f"{dsky:+.4f} (free/frozen ratio "
      f"{dsky/(lp-lm) if abs(lp-lm) > 1e-6 else float('inf'):.2f}; "
      f"> 1 would mean the free nuisances INFLATE the contrast)")

    # ---- D12: fixed-axis hemisphere power rows (leg A only) --------
    if tag == 'A':
        mstep = math.log10((2 + 0.37)/(2 - 0.37))/2
        fld = {g: (+mstep if float(NPOS[g] @ AXES['Zhou17']) > 0
                   else -mstep) for g in leg}
        kaps = [1.0]
        try:
            DIAG1 = open('data/stage10z_diag.txt',
                         encoding='utf-8').read()
            mk = re.search(r"kappa\(A\) = \S+/\S+ = (\S+)", DIAG1)
            if mk:
                kaps.append(float(mk.group(1)))
        except FileNotFoundError:
            P("  D12 note: diag.txt absent, matched-kappa row skipped")
        idx = {g: k for k, g in enumerate(leg)}
        for kap in kaps:
            rngz = np.random.default_rng(7379 + int(100*kap))
            tasks, subs = [], {}
            for rep in range(200):
                ms = kmock2(leg, th, rngz, 1.7, kap, la0_field=fld)
                for lab, half in (('p', plus), ('m', minus)):
                    s2 = build_sub(W, list(half))
                    parts = [ms['lg'][ms['gpts'][idx[g]]]
                             for g in half]
                    s2 = dict(s2); s2['lg'] = np.concatenate(parts)
                    key = f'Z{tag}{int(100*kap)}_{rep}{lab}'
                    subs[key] = s2
                    tasks.append(dict(key=key, sub=key, member='BE',
                                      kind='fit_deep',
                                      th0=list(parent.x)))
            res12 = run_tasks(tasks, subs, tag=f'd12k{int(100*kap)}',
                              log=lambda s: None)
            dz = np.array([res12[f'Z{tag}{int(100*kap)}_{r}p']['x'][0]
                           - res12[f'Z{tag}{int(100*kap)}_{r}m']['x'][0]
                           for r in range(200)])
            kdet = int(np.sum(np.abs(dz) >= abs(dsky)))
            P(f"  D12 W-ZHOU fixed-axis hemisphere row (kappa = "
              f"{kap:.3f}): Delta mean {dz.mean():+.4f} SD "
              f"{dz.std():.4f}; P(|D| >= sky {dsky:+.4f}) = "
              f"{(1+kdet)/201:.4f}  (injected step gives field "
              f"Delta = {2*mstep:+.4f})  "
              f"[{(time.time()-t00)/60:.1f} min]")
    P("")

# ================= D11: provenance x hemisphere, UMa-block audit ====
P("== D11 leg-A provenance x hemisphere + UMa-block audit ==")
DMPC = NS['DMPC']; COORD = NS['COORD']
plusA, minusA = hemi_split(LEGA, AXES['Zhou17'])
fdvals = sorted({int(W['fd'][g]) for g in LEGA})
P("  fd code x Zhou side (fd = SPARC distance-method flag, printed "
  "as-is):")
for fv in fdvals:
    npl = sum(1 for g in plusA if int(W['fd'][g]) == fv)
    nmi = sum(1 for g in minusA if int(W['fd'][g]) == fv)
    P(f"    fd = {fv}: plus {npl:3d}  minus {nmi:2d}")
subA = leg_arrays(LEGA)
pullA, sigA = {}, {}
thA_ = tuple(fit_deep(build_sub(W, list(LEGA)), nu_be).x)
for k, g in enumerate(LEGA):
    p_, s_, fl_, _ = pull_profile(subA, k, thA_)
    pullA[g], sigA[g] = p_, s_
for lab, sel in (('all-78', LEGA),
                 ('non-UMa 52', [g for g in LEGA if not ISUMA[g]]),
                 ('non-UMa, fd!=1 (true-ladder candidate set IF '
                  'fd==1 marks the 11 reclassified; count above)',
                  [g for g in LEGA
                   if not ISUMA[g] and int(W['fd'][g]) != 1])):
    dd = np.array([pullA[g] for g in sel])
    ww = 1.0/np.array([sigA[g] for g in sel])**2
    ism = np.array([g in set(minusA) for g in sel])
    if ism.sum() and (~ism).sum():
        c = (float(np.sum(ww[~ism]*dd[~ism])/np.sum(ww[~ism]))
             - float(np.sum(ww[ism]*dd[ism])/np.sum(ww[ism])))
        P(f"  IVW Zhou contrast [{lab}]: {c:+.4f} "
          f"({int((~ism).sum())}/{int(ism.sum())})")
P("  operative UMa block (ISUMA = fd==4): "
  f"{sum(1 for g in LEGA if ISUMA[g])} members, D = "
  f"{sorted({round(DMPC[g],1) for g in LEGA if ISUMA[g]})}")
P("  prereg SS16 box audit (l 138.5-155.4, b 60.1-71.7) over leg A:")
inbox = [g for g in LEGA
         if 138.5 <= COORD[NAME[g]][0] <= 155.4
         and 60.1 <= COORD[NAME[g]][1] <= 71.7]
nb_in = sum(1 for g in inbox if ISUMA[g])
P(f"    in-box {len(inbox)} (of which ISUMA {nb_in}); ISUMA members "
  f"OUTSIDE the box: "
  f"{[NAME[g] for g in LEGA if ISUMA[g] and g not in inbox]}")
for nm in ('NGC3992', 'NGC3972', 'NGC4157', 'NGC4183', 'NGC4068',
           'UGC07151', 'UGC07323'):
    gs = [g for g in LEGA if NAME[g] == nm]
    if gs:
        g = gs[0]
        P(f"    {nm:9s}: fd = {int(W['fd'][g])}  D = {DMPC[g]:5.2f}  "
          f"l {COORD[nm][0]:6.1f} b {COORD[nm][1]:+5.1f}  ISUMA = "
          f"{ISUMA[g]}  side = "
          f"{'plus' if g in set(plusA) else 'minus'}")
    else:
        P(f"    {nm:9s}: not in leg A")

P("")
P("status: post-hoc diagnostic; the round weighs it; no letter "
  "authority")
with open('data/stage10z_boot.txt', 'w', encoding='utf-8') as f:
    f.write("\n".join(OUT) + "\n")
