# -*- coding: utf-8 -*-
"""reviewgrok_battery_reads.py -- the FREE (archived-cube) half of the
P1 verification battery (Grok round #7 central-attack queue; plan in
REVIEW-REGISTER-2026-09.md, 2026-09-28 overnight).

NO new fits: every number is a read of the committed 7J decider cubes
(photow / photow3, seeds 31+101, laws simple+BE). Axis layout
(verified against the cubes' shapes and calcs/stage7jz_read.py):
(A5, E2, WR5, FCOMP6, FC0-1, FFLY2, FPM5|6, KW3, SQ4).

GATE (identity): reproduce the committed reader's D2 multiplicity-cost
rows (data/stage7jz_read.txt, 'D2 multiplicity cost: photo X ->
photow Y ... PROF sq-gain Z') from the photow/photo cubes with this
script's own code path, to 0.05 lnL. FAIL -> STOP (axis map wrong).

READ A -- the fixed-fpm amplitude trade (battery item 1, full-sample
photow3 grade; the CLEAN-STRATA version = stage9k cap-ladder reruns,
GPU, separate): at the operative anchor, alpha_marg and dN vs the fpm
node, per law, seed-mean. Answers how the boost amplitude trades
against the assumed noise scale on the operative cubes.

READ B -- the 69%-cell cost under the cancelled law (battery item 2):
PROF-grade lnL cost of forcing fcomp = 0.70 (Banik's free fit),
likelihood + eta prior only, photow3 and photo grades. The P1 line
quotes 'roughly 2000 log-likelihood units ... even under their own
amplitude law', which traces to 7J Part A's as-published-law forcing
cost (-486..-2010); correction #20 established the published
implementations use the CANCELLED law, so the operative pricing of
the 69% world is THIS read. If it is far from ~2000 the sentence is
re-scoped at the next draft touch (no edit tonight).

-> data/reviewgrok_battery_reads.txt
"""
import os, re, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)

L = []
def P(s=""):
    print(s, flush=True)
    L.append(s)

def save():
    with open('data/reviewgrok_battery_reads.txt', 'w',
              encoding='utf-8') as f:
        f.write("\n".join(L) + "\n")

A_GRID = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
E_GRID = np.array([1.05, 1.3])
FCOMP = np.array([0.0, 0.10, 0.20, 0.35, 0.50, 0.70])
FPM5 = np.array([1.2, 1.5, 1.8, 2.1, 2.4])
FPM6 = np.array([1.2, 1.5, 1.8, 2.1, 2.4, 3.0])
prior_eta = -0.5*((E_GRID-1.3)/0.3)**2
SEEDS = (31, 101)

P("REVIEWGROK BATTERY READS (free half; archived cubes only; "
  "2026-09-28 overnight)")
P("")

# ---- operative anchor, copied verbatim from stage7jz_read.py -------
anchors = {}
pz = np.load('data/stage7jz_prior.npz', allow_pickle=True)
V2C = str(pz['version']).startswith('v2c')
lnp = np.full(len(FCOMP), -1e9)
fg, lp = pz['fh_grid'], pz['lnpi_host']
sup = lp > -1e8
inr = (FCOMP >= fg[sup].min()) & (FCOMP <= fg[sup].max())
lnp[inr] = np.interp(FCOMP[inr], fg, lp)
anchors['LANDED'] = lnp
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
anchors['LANDED-CONV'] = lnc
OPER = 'LANDED-CONV' if V2C else 'LANDED'
P(f"operative anchor = {OPER} (v2c = {V2C}); ln pi(fcomp) = "
  f"{np.round(anchors[OPER], 2).tolist()}")

def amarg_dn(cbp, sum_axes):
    m0 = np.nanmax(cbp)
    ex = np.exp(np.nan_to_num(cbp - m0, nan=-np.inf))
    lm = np.log(np.maximum(ex.sum(axis=sum_axes), 1e-300)) + m0
    ima = int(np.argmax(lm)); am = A_GRID[ima]
    if 0 < ima < 4:
        x = A_GRID[ima-1:ima+2]; y = lm[ima-1:ima+2]
        c2, c1, _ = np.polyfit(x, y, 2)
        if c2 < 0: am = -c1/(2*c2)
    return am, float(lm.max() - lm[0])

# ---- GATE: reproduce the committed D2 rows -------------------------
P(""); P("-- gate: reproduce stage7jz_read.txt D2 rows (photow/photo "
        "cubes) --")
TXT = open('data/stage7jz_read.txt', encoding='utf-8').read()
gate_ok = True
for law in ('simple', 'BE'):
    for seed in SEEDS:
        cw = np.load(f'data/stage7j_cube_full_photow_{seed}_{law}.npy')
        cp = np.load(f'data/stage7j_cube_full_photo_{seed}_{law}.npy')
        cb9 = cw + prior_eta.reshape((1, 2, 1, 1, 1, 1, 1, 1, 1))
        cb8 = cp + prior_eta.reshape((1, 2, 1, 1, 1, 1, 1, 1))
        cost_p = float(np.nanmax(cb8) - np.nanmax(cb8[:, :, :, 3:]))
        cost_w = float(np.nanmax(cb9) - np.nanmax(cb9[:, :, :, 3:]))
        gain_sq = float(np.nanmax(cb9) - np.nanmax(cb9[..., 0]))
        m = re.search(rf"\[{law} {seed}\] D2 multiplicity cost: photo "
                      rf"(\S+) -> photow (\S+) \(ratio \S+\); PROF "
                      rf"sq-gain (\S+)", TXT)
        ok = (m and abs(cost_p - float(m.group(1))) <= 0.05
              and abs(cost_w - float(m.group(2))) <= 0.05
              and abs(gain_sq - float(m.group(3))) <= 0.05)
        gate_ok &= bool(ok)
        P(f"  [{law} {seed}] photo {cost_p:.1f} / photow {cost_w:.1f} "
          f"/ sq-gain {gain_sq:+.1f} vs printed "
          f"({m.group(1)}/{m.group(2)}/{m.group(3)}) -> "
          f"{'PASS' if ok else 'FAIL'}" if m else
          f"  [{law} {seed}] printed row NOT FOUND -> FAIL")
if not gate_ok:
    P("STOP: identity gate failed (axis map or convention drift)")
    save(); sys.exit(1)
P("gate: PASS (axis map certified against the committed reader)")

# ---- READ A: fixed-fpm amplitude trade (photow3, OPER anchor) ------
P(""); P("-- READ A: alpha_marg and dN vs the fpm node (photow3, "
        f"anchor {OPER}, seed-mean per law) --")
P("   (the clean-strata fixed-fpm ladder = stage9k cap reruns, GPU, "
  "separate)")
lnpi = anchors[OPER]
for law in ('simple', 'BE'):
    rows = {j: [] for j in range(len(FPM6))}
    full = []
    for seed in SEEDS:
        c = np.load(f'data/stage7j_cube_full_photow3_{seed}_{law}.npy')
        cb = (c + prior_eta.reshape((1, 2, 1, 1, 1, 1, 1, 1, 1))
              + lnpi.reshape((1, 1, 1, -1, 1, 1, 1, 1, 1)))
        full.append(amarg_dn(cb, tuple(range(1, 9))))
        for j in range(len(FPM6)):
            rows[j].append(amarg_dn(cb[:, :, :, :, :, :, j],
                                    tuple(range(1, 8))))
    fa = np.mean([x[0] for x in full]); fd = np.mean([x[1] for x in full])
    P(f"  {law}: free-fpm reference a_marg = {fa:.2f}, dN = {fd:+.1f} "
      f"(seeds {[round(x[0],2) for x in full]})")
    for j, fv in enumerate(FPM6):
        a = np.mean([x[0] for x in rows[j]])
        d = np.mean([x[1] for x in rows[j]])
        sp = max(abs(rows[j][0][0]-rows[j][1][0]), 0.0)
        P(f"    fpm = {fv:.1f}: a_marg = {a:.2f} (seed spread "
          f"{sp:.2f}), dN = {d:+.1f}")

# ---- READ B: the 69%-cell cost under the cancelled law -------------
P(""); P("-- READ B: PROF-grade lnL cost of forcing fcomp = 0.70 "
        "(Banik's free fit), cancelled law, likelihood + eta only --")
for grade, pat, nine in (('photow3', 'data/stage7j_cube_full_photow3_'
                          '{s}_{l}.npy', True),
                         ('photo   ', 'data/stage7j_cube_full_photo_'
                          '{s}_{l}.npy', False)):
    for law in ('simple', 'BE'):
        costs, amax = [], []
        for seed in SEEDS:
            c = np.load(pat.format(s=seed, l=law))
            pe = prior_eta.reshape((1, 2) + (1,)*(c.ndim-2))
            cb = c + pe
            cell = cb[:, :, :, 5]          # fcomp = 0.70 exactly
            costs.append(float(np.nanmax(cb) - np.nanmax(cell)))
            iam = np.unravel_index(int(np.nanargmax(cell)), cell.shape)
            amax.append(float(A_GRID[iam[0]]))
        P(f"  {grade} {law}: cost(fcomp=0.70) = "
          f"{costs[0]:.1f} / {costs[1]:.1f} lnL (seeds 31/101); "
          f"alpha at the forced cell's own optimum = "
          f"{amax[0]:.1f} / {amax[1]:.1f}")
P("")
P("READ-B CONTEXT (for the P1 line 'roughly 2000 log-likelihood "
  "units ... even under their own amplitude law'): the ~2000 traces "
  "to 7J Part A's AS-PUBLISHED-law forcing cost (-486..-2010), a "
  "different object from the cancelled-law kinematic cost above; "
  "correction #20 made the cancelled law the operative 'their own' "
  "law. Sentence re-scope decision = the author's, at the next P1 "
  "touch, with these numbers on the table.")
save()
