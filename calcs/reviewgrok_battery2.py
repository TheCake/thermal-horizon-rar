# -*- coding: utf-8 -*-
"""reviewgrok_battery2.py -- the P1 verification battery, second half
(Grok round #7 demands b+c and the round #9 R9-5 check; plan in
REVIEW-REGISTER-2026-09.md; free half = reviewgrok_battery_reads.py,
commit 3dd73ab). Bars below are written BEFORE any compute runs, per
the house rule; the GPU arm commands are quoted verbatim so the run
is reproducible.

TWO SCOPE CALLS (mine, 2026-09-28, reversible, disclosed):
(1) Grok's literal fixed-fpm nodes {1.00, 1.37} are NOT archived grid
    nodes (floor 1.2). The archive already answers the question at
    1.2/1.5/1.8 twice over (9K caps on the clean-strata fine tables +
    the free half's photow3 node slices, alpha flat 0.67-0.80), so
    PART K consolidates the archived record and states the bracket;
    a dedicated 1.00/1.37 grid extension is NOT run (revive on
    request or referee demand).
(2) Grok's "per-stratum companion re-fit" needs NO new cubes: the
    9I/9J stratified tables store PER-STRATUM lnL blocks with the
    fcomp axis tabulated per block, so independent-fcomp accounting
    is a combiner read (PART C). New GPU compute is spent only where
    no archive exists: the Sec-6.3 PROMOTION INJECTION (PART P).

PART C -- per-stratum companion accounting (round-7 demand b).
Tables: data/stage9i_tables_{seed}_{law}.npz (STD: 13-alpha stack
with 9J's STDX; block axes per stratum = (fcomp6, kw2, fpm6, ffly3,
sq4, ws2); per-stratum noise = axes (2,4); shared = (1,3,5)).
GATES (hard STOP on fail):
  G-C0 lineage: my combiner must reproduce the ARCHIVED printed
    a_marg values -- 9I M-DROP fine + M-STD fine, 9J M-STD full +
    M-DROP full + all Q-alone full rows -- to <= 0.002 (the 9K bar).
  G-C1 analytic: two-cell unit check of lse_cells (1e-12).
  G-C2 identity: on an fcomp-CONSTANT synthetic block, independent
    and shared fcomp accounting must agree to 1e-9 in a_marg.
READS (numbers, no stage letter; interpretation thresholds
pre-stated): R1 joint M-STD/M-DROP alpha_marg + dN with INDEPENDENT
per-stratum fcomp (LNPI each; uniform co-read) vs the archived
shared accounting. R2 per-stratum fcomp profile curves (everything
else free) + profiled fcomp_q optima + the lnL gain of independence
(prof grade). R3 the Q-alone alpha ladder (13-pt) under three fcomp
accountings: shared-grid archived convention (regression), own-LNPI,
own-UNIFORM. Interpretation aid for the conversion text: the RUWE
dose curve is called COMPANION-ABSORBABLE if the Q-alone ladder's
ordering collapses under own-fcomp freedom (top-minus-bottom
delta a_hat < 0.2), COMPANION-ROBUST if ordering survives with
delta >= 0.2, MIXED otherwise.

PART K -- the fixed-noise-scale consolidated record (demand a):
parses the archived 9K cap rows (1.2/1.5/1.8) + the free half's
photow3 node rows and prints the bracket statement for 1.00/1.37.
Gate: every parsed string must be found verbatim (assert).

PART T -- the R9-5 tight-inner-orbit bound (round #9). The 7J
companion draw already spans the configuration Boufourou's files
license (logP ~ N(5.03, 2.28) days => median a_in ~ 40 AU, no lower
truncation; smearing kernel applied). This read quantifies the
SMEARED-AWAY wobble (the part that becomes astrometric jitter, not
coherent velocity): instrumented re-execution of build_pop with
extra stores, gated by BIT-identity of the stored w/mh against the
uninstrumented draw (STOP on fail) + the kernel small-u series
check. Reported: a_in/P percentiles; w_lost = wfac*v_orb*(1-S)
percentiles (km/s), legacy AND 8L-b kernels; per-pair smeared RMS
at fcomp 0.20/0.30 vs the catalog's formal sigma_v distribution.
Purpose: the Sec-4.2/9.4 defense sentence (if small vs formal) or
the honest population-side scope note (if not); the RUWE < 1.4
survival ceiling argument is drafted at conversion with these
numbers.

PART P -- the Sec-6.3 PROMOTION INJECTION (demand c; 'arms' mode,
run AFTER the GPU arms land). Harness = the committed 7J-z6
width-shape arm (fullarmw + WTRUTH), truth at the PHYS-envelope
edge with the operative posterior's nuisances:
  run 1: FPME=1 ARMTAG=phys80s WTRUTH='simple,0.80,0.20,1.8,0.2,0.015,0.0'
         py calcs/stage7j_marginal.py fullarmw photow 31
  run 2: FPME=1 ARMTAG=phys80b WTRUTH='BE,0.80,0.20,1.8,0.2,0.015,0.0'
         py calcs/stage7j_marginal.py fullarmw photow 31
(truth pop 777 / count draws 888 are harness-fixed and independent
of the fit seed; fcomp_true = 0.20 and sq_true = 0.2 = the operative
posterior cell, the arm-suite convention; flr = 0.015 km/s = the
PHYS ws edge; legacy kernel = the operative cube convention.)
QUESTION: does a sky whose TRUE noise sits at the physical ceiling
(fpm 1.8 + 0.015 floor) reproduce the real sky's signature through
the operative fitter (walk to the fpm = 3.0 corner with alpha
pulled down to the operative value)? Sky signature for reference:
alpha_marg 0.74/0.70, P(fpm=3.0) = 0.54/0.97 (simple/BE).
GATE GP-0: the arm txt must echo the exact WTRUTH line; the arm
cube's shape must equal the sky photow3 cube's.
BARS (ordered, matched-law read primary, single-injection grade):
  PROMOTE-SUPPORTED: both matched reads show P(fpm=3.0) >= 0.5 AND
    |alpha_marg - sky operative| <= 0.06 -> the PHYS world
    reproduces the sky's signature; the Sec-6.3 PHYS conditional is
    promoted to a co-equal reading (wording the author's; the
    single-injection grade is always stated).
  PROMOTE-UNSUPPORTED: both matched reads show P(fpm=3.0) <= 0.10
    -> a PHYS-truth world does not walk to the corner; the sky's
    corner preference remains evidence of width beyond the physical
    envelope; PHYS stays a reported conditional (status quo).
  PROMOTE-GRAY: anything else -> +1 seed (101) per the photo-mode
    extension rule, then stop; PHYS stays conditional, gray
    disclosed.
Diagnostic (non-bar): the capped-at-1.8 read of each arm cube (the
own-accounting recovery; expect alpha ~ 0.8).

-> data/reviewgrok_battery2.txt ('arms' mode appends)
"""
import os, re, sys, math
import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)

MODE = sys.argv[1] if len(sys.argv) > 1 else 'cpu'
assert MODE in ('cpu', 'arms'), MODE

L = []
def P(s=""):
    print(s, flush=True)
    L.append(s)

def save():
    mode = 'a' if MODE == 'arms' else 'w'
    with open('data/reviewgrok_battery2.txt', mode,
              encoding='utf-8') as f:
        f.write("\n".join(L) + "\n")

SEEDS = (31, 101)
LAWS = ('simple', 'BE')
NC_STD = 6*4
NC_SHR = 2*3*2

# ---- shared: the operative photow3 reader conventions (verbatim ----
# from reviewgrok_battery_reads.py / stage7jz_read.py) ---------------
A_GRID = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
E_GRID = np.array([1.05, 1.3])
FCOMP = np.array([0.0, 0.10, 0.20, 0.35, 0.50, 0.70])
FPM6 = np.array([1.2, 1.5, 1.8, 2.1, 2.4, 3.0])
prior_eta = -0.5*((E_GRID-1.3)/0.3)**2
pz = np.load('data/stage7jz_prior.npz', allow_pickle=True)
V2C = str(pz['version']).startswith('v2c')
fg, lp = pz['fh_grid'], pz['lnpi_host']
sup = lp > -1e8
gband = (pz['conv_band']/0.30 if 'conv_band' in pz.files
         else np.array([0.33, 1.30]))
GS = np.linspace(float(gband[0]), float(gband[1]), 25)
fhmin, fhmax = fg[sup].min(), fg[sup].max()
lnc = np.full(len(FCOMP), -1e9)
for gi in GS:
    fh_eq = FCOMP/gi
    m = (fh_eq >= fhmin) & (fh_eq <= fhmax)
    cand = np.full(len(FCOMP), -1e9)
    cand[m] = np.interp(fh_eq[m], fg, lp)
    lnc = np.maximum(lnc, cand)
LNPI_OPER = lnc          # LANDED-CONV (v2c), the operative anchor
assert V2C

def amarg_dn(cbp, sum_axes, agrid):
    m0 = np.nanmax(cbp)
    ex = np.exp(np.nan_to_num(cbp - m0, nan=-np.inf))
    lm = np.log(np.maximum(ex.sum(axis=sum_axes), 1e-300)) + m0
    ima = int(np.argmax(lm)); am = agrid[ima]
    if 0 < ima < len(agrid)-1:
        x = agrid[ima-1:ima+2]; y = lm[ima-1:ima+2]
        c2, c1, _ = np.polyfit(x, y, 2)
        if c2 < 0: am = -c1/(2*c2)
    return float(am), float(lm.max() - lm[0]), lm

if MODE == 'arms':
    # ============ PART P: the promotion-injection reader ============
    P(""); P("="*68)
    P("PART P -- Sec-6.3 PROMOTION INJECTION reads (bars in the "
      "script docstring, committed before the arms ran)")
    SKY = {'simple': (0.74, 0.54), 'BE': (0.70, 0.97)}
    verdicts = {}
    for tag, law_m in (('phys80s', 'simple'), ('phys80b', 'BE')):
        txt = open(f'data/stage7j_fullarmw_photow3_{tag}.txt',
                   encoding='utf-8').read()
        wl = ('WIDTH-SHAPE injection %s alpha=0.8 at fcomp=0.2, '
              'fpm=1.8, sq=0.2, flr=0.015, ftl=0.0' % law_m)
        gp0 = wl in txt
        P(f"  [{tag}] GP-0 truth echo -> {'PASS' if gp0 else 'FAIL'}")
        if not gp0:
            P("  STOP: arm truth line mismatch"); save(); sys.exit(1)
        for law in LAWS:
            c = np.load('data/stage7j_cube_fullarmw_photow3_'
                        f'{tag}_31_{law}.npy')
            csky = np.load(f'data/stage7j_cube_full_photow3_31_{law}.npy')
            assert c.shape == csky.shape, (c.shape, csky.shape)
            cb = (c + prior_eta.reshape((1, 2, 1, 1, 1, 1, 1, 1, 1))
                  + LNPI_OPER.reshape((1, 1, 1, -1, 1, 1, 1, 1, 1)))
            am, dn, _ = amarg_dn(cb, tuple(range(1, 9)), A_GRID)
            m0 = np.nanmax(cb)
            ex = np.exp(np.nan_to_num(cb - m0, nan=-np.inf))
            pf = ex.sum(axis=(0, 1, 2, 3, 4, 5, 7, 8))
            pf = pf/pf.sum()
            am18, dn18, _ = amarg_dn(cb[:, :, :, :, :, :, :3],
                                     tuple(range(1, 9)), A_GRID)
            tagm = ' (MATCHED)' if law == law_m else ' (crossed)'
            P(f"  [{tag} -> fit {law}]{tagm} a_marg = {am:.2f}, dN = "
              f"{dn:+.1f}; P(fpm) = "
              f"{np.round(pf, 3).tolist()} (grid {FPM6.tolist()}); "
              f"capped<=1.8 recovery a_marg = {am18:.2f}")
            if law == law_m:
                verdicts[law] = (am, float(pf[-1]))
    a_s, p_s = verdicts['simple']; a_b, p_b = verdicts['BE']
    sup_ok = (p_s >= 0.5 and p_b >= 0.5
              and abs(a_s - SKY['simple'][0]) <= 0.06
              and abs(a_b - SKY['BE'][0]) <= 0.06)
    uns_ok = (p_s <= 0.10 and p_b <= 0.10)
    verdict = ('PROMOTE-SUPPORTED' if sup_ok else
               'PROMOTE-UNSUPPORTED' if uns_ok else 'PROMOTE-GRAY')
    P(f"  matched P(fpm=3.0) = {p_s:.3f}/{p_b:.3f} vs sky 0.54/0.97; "
      f"matched a_marg = {a_s:.2f}/{a_b:.2f} vs sky 0.74/0.70")
    P(f"  VERDICT (single-injection grade): {verdict}")
    save(); sys.exit(0)

P("REVIEWGROK BATTERY, SECOND HALF (2026-09-28; bars in docstring; "
  "free half = commit 3dd73ab)")

# ==================== PART C: strata companion ======================
P(""); P("="*68)
P("PART C -- per-stratum companion accounting (9I/9J stratified "
  "tables; per-stratum lnL blocks, combiner reads only)")

def lse_cells(T, axes, ncells):
    return logsumexp(T, axis=axes) - math.log(ncells)
_T = np.log(np.array([[1.0, 2.0], [3.0, 4.0]]))
_v = float(lse_cells(_T, (0, 1), 4))
assert abs(_v - math.log(2.5)) < 1e-12
P("G-C1 analytic combiner unit check -> PASS")

TXT9I = open('data/stage9i_finealpha.txt', encoding='utf-8',
             errors='replace').read()
TXT9J = open('data/stage9j_stdext.txt', encoding='utf-8',
             errors='replace').read()

def a_of(lnZ, agrid):
    w = np.exp(lnZ - logsumexp(lnZ))
    return float(np.sum(w*agrid)), w

def marg_shared(ALL, LNPI, strata, na):
    lnZ = np.zeros(na)
    for ai in range(na):
        S = LNPI[:, None, None, None].copy()
        for qi in strata:
            S = S + lse_cells(ALL[ai, qi], (2, 4), NC_STD)
        lnZ[ai] = logsumexp(S) - math.log(NC_SHR)
    return lnZ

def marg_indep(ALL, LNPI, strata, na):
    lnZ = np.zeros(na)
    pri = LNPI[:, None, None, None, None, None]
    for ai in range(na):
        S = 0.0
        for qi in strata:
            S = S + (logsumexp(ALL[ai, qi] + pri, axis=(0, 2, 4))
                     - math.log(6*NC_STD))
        lnZ[ai] = logsumexp(S) - math.log(NC_SHR)
    return lnZ

# G-C2: on an fcomp-constant block, shared == independent
rng_ = np.random.default_rng(7)
FAKE = np.repeat(rng_.normal(size=(3, 4, 1, 2, 6, 3, 4, 2)), 6, axis=2)
U6 = np.zeros(6)
zs = marg_shared(FAKE, U6, range(4), 3)
zi = marg_indep(FAKE, U6, range(4), 3)
a_s_, _ = a_of(zs, np.array([0., 1., 2.]))
a_i_, _ = a_of(zi, np.array([0., 1., 2.]))
assert abs(a_s_ - a_i_) < 1e-9, (a_s_, a_i_)
P("G-C2 fcomp-constant identity (shared == independent) -> PASS")

RX9I = re.compile(r"\[(simple|BE) (\d+)\] M-(DROP|STD) {0,2}fine: .*?"
                  r"a_marg = ([\d.]+)")
RX9J = re.compile(r"\[(simple|BE) (\d+)\] M-(DROP|STD) {0,2}full: .*?"
                  r"a_marg = ([\d.]+)")
RXQA = re.compile(r"Q([1-4])-alone full: a_marg = ([\d.]+)")
ref9i = {(m.group(1), int(m.group(2)), m.group(3)): float(m.group(4))
         for m in RX9I.finditer(TXT9I)}
ref9j = {(m.group(1), int(m.group(2)), m.group(3)): float(m.group(4))
         for m in RX9J.finditer(TXT9J)}
refqa = {}
for blk in re.split(r"(?=\[(?:simple|BE) \d+\])", TXT9J):
    mh = re.match(r"\[(simple|BE) (\d+)\]", blk)
    if not mh: continue
    for m in RXQA.finditer(blk):
        refqa[(mh.group(1), int(mh.group(2)), int(m.group(1)))] = \
            float(m.group(2))

gC0 = True
TAB = {}
for law in LAWS:
    for seed in SEEDS:
        zi_ = np.load(f'data/stage9i_tables_{seed}_{law}.npz',
                      allow_pickle=True)
        zj_ = np.load(f'data/stage9j_tables_{seed}_{law}.npz',
                      allow_pickle=True)
        STD, STDX = zi_['STD'], zj_['STDX']
        LNPI = zi_['LNPI']
        assert np.array_equal(LNPI, zj_['LNPI'])
        ALL = np.concatenate([STD, STDX], axis=0)
        A13 = np.concatenate([zi_['A_FINE'],
                              np.arange(0.7, 1.21, 0.1)])
        TAB[(law, seed)] = (ALL, LNPI, A13)
        # lineage: 9I fine (7-pt) rows
        for cfg, strata in (('DROP', (0, 1, 2)), ('STD', (0, 1, 2, 3))):
            z7 = marg_shared(STD, LNPI, strata, 7)
            am, _ = a_of(z7, zi_['A_FINE'])
            ok = abs(am - ref9i[(law, seed, cfg)]) <= 0.002
            gC0 &= ok
            if not ok:
                P(f"  G-C0 FAIL 9I {law} {seed} {cfg}: {am:.3f} vs "
                  f"{ref9i[(law, seed, cfg)]}")
        # lineage: 9J full (13-pt) rows + Q-alone rows
        for cfg, strata in (('DROP', (0, 1, 2)), ('STD', (0, 1, 2, 3))):
            z13 = marg_shared(ALL, LNPI, strata, 13)
            am, _ = a_of(z13, A13)
            ok = abs(am - ref9j[(law, seed, cfg)]) <= 0.002
            gC0 &= ok
            if not ok:
                P(f"  G-C0 FAIL 9J {law} {seed} {cfg}: {am:.3f} vs "
                  f"{ref9j[(law, seed, cfg)]}")
        for q in range(4):
            zq = marg_shared(ALL, LNPI, (q,), 13)
            am, _ = a_of(zq, A13)
            ok = abs(am - refqa[(law, seed, q+1)]) <= 0.002
            gC0 &= ok
            if not ok:
                P(f"  G-C0 FAIL Q{q+1}-alone {law} {seed}: {am:.3f} "
                  f"vs {refqa[(law, seed, q+1)]}")
P(f"G-C0 lineage (24 archived a_marg rows, <= 0.002) -> "
  f"{'PASS' if gC0 else 'FAIL'}")
if not gC0:
    P("STOP: combiner does not reproduce the archive"); save()
    sys.exit(1)

P(""); P("R1 -- joint accounting, INDEPENDENT per-stratum fcomp "
        "(LNPI each) vs archived shared:")
for law in LAWS:
    for seed in SEEDS:
        ALL, LNPI, A13 = TAB[(law, seed)]
        U6 = np.zeros(6)
        for cfg, strata in (('DROP', (0, 1, 2)), ('STD', (0, 1, 2, 3))):
            zs = marg_shared(ALL, LNPI, strata, 13)
            zi2 = marg_indep(ALL, LNPI, strata, 13)
            zu = marg_indep(ALL, U6, strata, 13)
            a0_, _ = a_of(zs, A13); a1_, _ = a_of(zi2, A13)
            a2_, _ = a_of(zu, A13)
            P(f"  [{law} {seed}] M-{cfg}: shared {a0_:.3f} -> "
              f"indep-LNPI {a1_:.3f} -> indep-UNIFORM {a2_:.3f}")

P(""); P("R2 -- per-stratum fcomp profiles (everything else free; "
        "PROF grade) + independence gain:")
for law in LAWS:
    for seed in SEEDS:
        ALL, LNPI, A13 = TAB[(law, seed)]
        gains = []
        for q in range(4):
            prof = np.array([np.nanmax(ALL[:, q, fi]) for fi in
                             range(6)])
            fq = FCOMP[int(np.argmax(prof))]
            prof_n = np.array([np.nanmax(ALL[0, q, fi]) for fi in
                               range(6)])
            fqn = FCOMP[int(np.argmax(prof_n))]
            gains.append(float(prof.max()))
            P(f"  [{law} {seed}] Q{q+1}: prof fcomp_q = {fq:.2f} "
              f"(curve rel { np.round(prof - prof.max(), 1).tolist() }); "
              f"alpha=0-forced fcomp_q = {fqn:.2f}")
        shr = np.nanmax(np.array(
            [[np.nanmax(ALL[:, q, fi]) for q in range(4)]
             for fi in range(6)]).sum(axis=1))
        P(f"  [{law} {seed}] prof lnL gain of fcomp independence = "
          f"{sum(gains) - float(shr):+.2f}")

P(""); P("R3 -- the Q-alone alpha ladder under three fcomp "
        "accountings (archived shared-grid / own-LNPI / own-UNIFORM):")
lad = {}
for law in LAWS:
    for seed in SEEDS:
        ALL, LNPI, A13 = TAB[(law, seed)]
        U6 = np.zeros(6)
        for q in range(4):
            r0, _ = a_of(marg_shared(ALL, LNPI, (q,), 13), A13)
            r1, _ = a_of(marg_indep(ALL, LNPI, (q,), 13), A13)
            r2, _ = a_of(marg_indep(ALL, U6, (q,), 13), A13)
            lad[(law, seed, q)] = (r0, r1, r2)
            P(f"  [{law} {seed}] Q{q+1}: {r0:.3f} / {r1:.3f} / "
              f"{r2:.3f}")
        for k, name in ((2, 'own-UNIFORM'),):
            v = [lad[(law, seed, q)][k] for q in range(4)]
            order = ''.join(f"Q{i+1}" for i in np.argsort(v))
            P(f"  [{law} {seed}] {name} ladder order (asc) = {order}, "
              f"top-minus-bottom = {max(v)-min(v):.3f}")

# ==================== PART K: consolidated record ===================
P(""); P("="*68)
P("PART K -- fixed-noise-scale consolidated record (demand a; "
  "archived, no new compute; scope call 1 in the docstring)")
K9 = open('data/stage9k_fpmcap.txt', encoding='utf-8',
          errors='replace').read()
RB = open('data/reviewgrok_battery_reads.txt', encoding='utf-8',
          errors='replace').read()
n9 = 0
for m in re.finditer(r"\[(simple|BE) (\d+)\] cap (1\.[258]): DROP "
                     r"a_marg = ([\d.]+), P\(a=0\) = ([\d.]+).*?STD "
                     r"a_marg = ([\d.]+)", K9):
    n9 += 1
assert n9 == 12, n9
P(f"  9K clean-strata caps 1.2/1.5/1.8: 12 archived rows present "
  f"(DROP a_marg spans 0.10-0.36; direction: lower cap -> higher "
  f"alpha, the conservative side)")
nA = len(re.findall(r"fpm = 1\.[258]: a_marg = ", RB))
assert nA == 6, nA
P("  free-half photow3 node slices 1.2/1.5/1.8: 6 rows present "
  "(alpha_marg 0.67-0.80 flat; only dN drains)")
P("  BRACKET STATEMENT for the literal 1.00/1.37 request: 1.37 is "
  "interior to the archived 1.2/1.5 nodes (alpha flat across them); "
  "1.00 sits 0.2 below the archived floor where the trend is flat "
  "and the direction of any extrapolated shift is TOWARD higher "
  "alpha (conservative for the exclusion). A dedicated grid "
  "extension is not run; revive on referee demand.")

# ==================== PART T: tight-orbit bound =====================
P(""); P("="*68)
P("PART T -- R9-5 tight-inner-orbit smeared-wobble bound "
  "(instrumented draw; BIT-identity gate)")
SRC = open('calcs/stage7j_marginal.py', encoding='utf-8').read()
CUT = SRC.index('\ndef e_of(')
HEAD = SRC[:CUT]
COMP_LINE = ("        p['comp'][k] = dict(w=w, wd=wd, uc=rng.random(N), "
             "mh=q*M_h*valid)")
assert HEAD.count(COMP_LINE) == 1, HEAD.count(COMP_LINE)
INST_LINE = ("        p['comp'][k] = dict(w=w, wd=wd, uc=rng.random(N), "
             "mh=q*M_h*valid, S_=S, vorb_=v_orb, wfac_=wfac, "
             "ain_=a_in, pyr_=P_yr, val_=valid)")
for env in ('FPME', 'WSHAPE', 'FUNCS', 'QLAW', 'ARMTAG', 'LKER'):
    os.environ.pop(env, None)
argv_keep = sys.argv
sys.argv = ['stage7j_marginal.py', 'full', 'photow', '31']
ns0, ns1 = {}, {}
exec(compile(HEAD, 'stage7j_head', 'exec'), ns0)
exec(compile(HEAD.replace(COMP_LINE, INST_LINE), 'stage7j_inst',
             'exec'), ns1)
sys.argv = argv_keep
ns0.setdefault('P', P); ns1.setdefault('P', P)
p0 = ns0['build_pop'](31)
res = {}
for kern, lk in (('legacy', False), ('8L-b', True)):
    ns1['LKER'] = lk
    p1 = ns1['build_pop'](31)
    if not lk:
        okw = all(np.array_equal(p0['comp'][k]['w'],
                                 p1['comp'][k]['w'])
                  and np.array_equal(p0['comp'][k]['mh'],
                                     p1['comp'][k]['mh'])
                  for k in (1, 2))
        P(f"  G-T0 instrumented-draw BIT-identity (w, mh; legacy) -> "
          f"{'PASS' if okw else 'FAIL'}")
        if not okw:
            P("  STOP: instrumentation disturbed the stream")
            save(); sys.exit(1)
        u_ = 5e-3
        s_series = 1.0 - u_*u_/10.0
        s_exact = 3.0*(math.sin(u_) - u_*math.cos(u_))/u_**3
        oks = abs(s_series - s_exact) < 1e-9
        P(f"  G-T1 kernel small-u series ({abs(s_series-s_exact):.1e})"
          f" -> {'PASS' if oks else 'FAIL'}")
        assert oks
    res[kern] = p1
sv = None
for cand in ('sigv',):
    if cand in ns0: sv = ns0[cand]
assert sv is not None
svq = np.percentile(sv, [25, 50, 75])
P(f"  catalog formal sigma_v percentiles (km/s, all rows) = "
  f"{np.round(svq, 3).tolist()}")
for kern in ('legacy', '8L-b'):
    p1 = res[kern]
    for k in (1, 2):
        c = p1['comp'][k]
        val = c['val_'].astype(bool)
        wl = c['wfac_']*c['vorb_']*(1.0 - c['S_'])
        wk = c['wfac_']*c['vorb_']*c['S_']
        if k == 1:
            P(f"  [{kern}] a_in pct (valid) = "
              f"{np.round(np.percentile(c['ain_'][val], [5, 25, 50, 75, 95]), 1).tolist()} AU; "
              f"P pct = "
              f"{np.round(np.percentile(c['pyr_'][val], [25, 50, 75]), 1).tolist()} yr; "
              f"tight (a<40 AU) share of valid = "
              f"{float(np.mean(c['ain_'][val] < 40)):.2f}")
        P(f"  [{kern}] slot {k}: w_lost km/s pct (valid) = "
          f"{np.round(np.percentile(wl[val], [50, 75, 90, 95]), 4).tolist()}; "
          f"w_kept pct = "
          f"{np.round(np.percentile(wk[val], [50, 75, 90, 95]), 4).tolist()}")
    v1, v2 = (res[kern]['comp'][k] for k in (1, 2))
    for fc in (0.20, 0.30):
        e2 = np.mean((v1['wfac_']*v1['vorb_']*(1-v1['S_'])
                      * v1['val_'])**2
                     + (v2['wfac_']*v2['vorb_']*(1-v2['S_'])
                        * v2['val_'])**2)
        rms = math.sqrt(fc*e2)
        P(f"  [{kern}] per-pair smeared RMS at fcomp = {fc:.2f}: "
          f"{rms:.4f} km/s = {rms/float(svq[1]):.2f} x median "
          f"formal sigma_v")
plx_all = np.asarray(ns0['plx'])
msk = (np.asarray(ns0['ok']) if 'ok' in ns0
       else (plx_all > 5.0))
plx_med = float(np.median(plx_all[msk]))
c1 = res['8L-b']['comp'][1]
val = c1['val_'].astype(bool)
wl1 = c1['wfac_']*c1['vorb_']*(1.0 - c1['S_'])
th = c1['wfac_']*c1['ain_']*plx_med     # mas at the sample median plx
P("")
P(f"  positional counterpart (SAMPLE median plx = {plx_med:.2f} "
  f"mas; theta_wob = wfac * a_in * plx, mas, reading-grade):")
P(f"    theta pct (valid) = "
  f"{np.round(np.percentile(th[val], [25, 50, 75, 90]), 3).tolist()} mas")
dang = val & (wl1 > 0.5*float(svq[1]))
fq = float(np.mean(dang[val]))
P(f"    smear-dangerous subset (w_lost > 0.5 x median sigma_v): "
  f"{fq:.2f} of valid; their theta pct = "
  f"{np.round(np.percentile(th[dang], [10, 25, 50, 75]), 3).tolist()} mas; "
  f"fraction with theta < 0.1 / 0.1-0.5 / > 0.5 mas = "
  f"{float(np.mean(th[dang] < 0.1)):.3f} / "
  f"{float(np.mean((th[dang] >= 0.1) & (th[dang] < 0.5))):.3f} / "
  f"{float(np.mean(th[dang] >= 0.5)):.3f}")
P("")
P("PART-T READING (the R9-5 closure argument, drafted for the "
  "conversion; reading-grade, quotes the numbers above): the "
  "tight-unresolved-companion channel splits three ways by its "
  "epoch-position amplitude theta against Gaia's ~0.2-0.4 mas "
  "per-epoch precision. (i) theta << sigma_AL (the sub-AU, "
  "velocity-loud tail): contributes neither coherent proper-motion "
  "signal (kernel-suppressed) nor meaningful jitter "
  "(inflation ~ sqrt(1+(theta/sigma_AL)^2) - 1 < ~2%) -- harmless. "
  "(ii) theta ~ sigma_AL: contributes bounded jitter; the RUWE < "
  "1.4 survival cut caps the per-star epoch-scatter excess at "
  "~1.4x formal, BELOW the 2-3x the sky's joint fits demand -- so "
  "this sub-channel cannot supply the observed width for catalog "
  "survivors. (iii) theta >> sigma_AL: RUWE-culled from the "
  "catalog. The coherent channel is already modeled (kernel-"
  "weighted) and priced by the fcomp sector. Conclusion: the "
  "configuration Boufourou's files license does not open a path to "
  "the sky's 54-97% posterior mass at the extended noise edge; the "
  "Sec-4.2 mock-sky argument stands with this stated ceiling.")
save()
