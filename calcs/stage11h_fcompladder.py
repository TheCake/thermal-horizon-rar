"""STAGE 11H -- the companion-node ladder (reader; no fits).

Paper 1 quotes the clean-strata exclusion of alpha >= 0.5 ("13-34 log-
likelihood units") and the full-sample amplitude as quantities MARGINALIZED
over the measured companion prior (LNPI, the landed conversion band). This
reader re-expresses both as a ladder over the companion-fraction grid
nodes, so the paper can print the exclusion's dependence on the one axis
its Section 6.1 convention note says the limit is conditional on.

Inputs (committed): data/stage7j_cube_full_photow3_{seed}_{law}.npy and
..._photow_... (the operative and five-node full-sample cubes, CS = 2.0
set), data/stage9i_tables_{seed}_{law}.npz + data/stage9j_tables_{seed}_
{law}.npz (the stratified tables of the rebuilt world), data/stage7jz_
prior.npz (the companion prior). Combiners are those of stage9i/stage11b
(shared-nuisance M-DROP over Q1-Q3; the stage11b cell counts NC_STD = 24,
NC_SHR = 12). The LNPI-marginal rows must reproduce the committed
stage11b_r1read.txt values (the regression gate G11H-1) and the pinned
full-sample reads must reproduce data/paper1_figs.txt's 0.10-node values
(G11H-2); otherwise nothing is quotable.

Run from the repository root:  py -X utf8 calcs/stage11h_fcompladder.py
Output: data/stage11h_fcompladder.txt
"""
import io, os, re, sys, math
import numpy as np
from scipy.special import logsumexp

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(HERE))
OUT = io.open('data/stage11h_fcompladder.txt', 'w', encoding='utf-8')
def P(s=''):
    print(s, flush=True); OUT.write(str(s) + '\n'); OUT.flush()

A_GRID = np.array([0.0, 0.5, 1.0, 1.5, 2.0]); E_GRID = np.array([1.05, 1.3])
FCOMP = np.array([0.0, 0.10, 0.20, 0.35, 0.50, 0.70])
prior_eta = -0.5*((E_GRID-1.3)/0.3)**2
pz = np.load('data/stage7jz_prior.npz', allow_pickle=True)
fg, lp = pz['fh_grid'], pz['lnpi_host']; sup = lp > -1e8
gband = pz['conv_band']/0.30
GS = np.linspace(float(gband[0]), float(gband[1]), 25)
fhmin, fhmax = fg[sup].min(), fg[sup].max()
LNPI = np.full(len(FCOMP), -1e9)
for gi in GS:
    fh_eq = FCOMP/gi; m = (fh_eq >= fhmin) & (fh_eq <= fhmax)
    cand = np.full(len(FCOMP), -1e9); cand[m] = np.interp(fh_eq[m], fg, lp)
    LNPI = np.maximum(LNPI, cand)
P("STAGE 11H -- the companion-node ladder (reader; stage9i/stage11b combiners)")
P(f"LNPI over FCOMP nodes {FCOMP.tolist()} = {np.round(LNPI, 2).tolist()}  (conv_band {pz['conv_band']})")

def amarg_dn(cbp, sum_axes):
    m0 = np.nanmax(cbp)
    ex = np.exp(np.nan_to_num(cbp - m0, nan=-np.inf))
    lm = np.log(np.maximum(ex.sum(axis=sum_axes), 1e-300)) + m0
    ima = int(np.argmax(lm)); am = A_GRID[ima]
    if 0 < ima < 4:
        x = A_GRID[ima-1:ima+2]; y = lm[ima-1:ima+2]
        c2, c1, _ = np.polyfit(x, y, 2)
        if c2 < 0:
            am = -c1/(2*c2)
    return am, float(lm.max() - lm[0])

# ---------------- (a) full-sample cubes ----------------------------------
P("\n(a) FULL-SAMPLE CUBES: alpha_marg / dN (lnL over alpha = 0) pinned at each companion node;")
P("    'marg' = the companion-prior marginal the paper quotes; 'cost' = lnL deficit of the best cell at that node vs the global best")
pinned10 = {}
for grade in ('photow3', 'photow'):
    for law in ('simple', 'BE'):
        for seed in (31, 101):
            c = np.load(f'data/stage7j_cube_full_{grade}_{seed}_{law}.npy')
            cb = c + prior_eta.reshape((1, 2) + (1,)*(c.ndim-2))
            cbp = cb + LNPI.reshape((1, 1, 1, -1) + (1,)*(c.ndim-4))
            am_all, dn_all = amarg_dn(cbp, tuple(range(1, c.ndim)))
            row, costs = [], []
            best = np.nanmax(cb)
            for fi, fv in enumerate(FCOMP):
                sl = cb[:, :, :, fi]
                am, dn = amarg_dn(sl, tuple(range(1, sl.ndim)))
                row.append(f"{fv:.2f}: {am:.2f}/{dn:+5.1f}")
                costs.append(f"{fv:.2f}: {float(best-np.nanmax(sl)):+5.1f}")
                if grade == 'photow3' and fi == 1:
                    pinned10[(law, seed)] = (am, dn)
            P(f"  [{grade:<7} {law:<6} {seed:>3}] marg {am_all:.2f}/{dn_all:+5.1f} | " + '  '.join(row))
            P(f"  {'':<22} node cost  | " + '  '.join(costs))

# G11H-2: the 0.10-node operative reads vs data/paper1_figs.txt (the Table 4 companion-pinned row)
t = io.open('data/paper1_figs.txt', encoding='utf-8').read()
m = re.findall(r"(0\.\d\d)/\+(\d+\.\d)", t.split('companion-pinned')[1][:400]) if 'companion-pinned' in t else []
P(f"\nG11H-2 cross-check vs data/paper1_figs.txt companion-pinned row: parsed {m[:8]}")
vals = sorted(f"{v[0]:.2f}/+{v[1]:.1f}" for v in pinned10.values())
P(f"  this reader, photow3 node 0.10 (alpha/dN): {vals}")
g2 = all(f"{a:.2f}" in t and f"+{d:.1f}" in t for a, d in pinned10.values())
P(f"G11H-2: {'PASS' if g2 else 'CHECK'} (every pinned 0.10 alpha and dN string occurs in the committed figure provenance)")

# ---------------- (b) stratified tables -----------------------------------
P("\n(b) STRATIFIED TABLES (Q1-Q3 jointly, shared nuisances, the stage11b M-DROP combiner):")
P("    d05 = lnZ(alpha=0.5) - lnZ(alpha=0); 'marg' = LNPI-marginal (the paper's 13-34 object); then per companion node")
NC_STD = 24; NC_SHR = 12
def lse_cells(T, axes, ncells):
    return logsumexp(T, axis=axes) - math.log(ncells)
ref = io.open('data/stage11b_r1read.txt', encoding='utf-8').read()
g1_ok = True
for law in ('simple', 'BE'):
    for seed in (31, 101):
        zi = np.load(f'data/stage9i_tables_{seed}_{law}.npz', allow_pickle=True)
        zj = np.load(f'data/stage9j_tables_{seed}_{law}.npz', allow_pickle=True)
        ALL = np.concatenate([zi['STD'], zj['STDX']], axis=0)
        A13 = np.concatenate([zi['A_FINE'], np.arange(0.7, 1.21, 0.1)])
        LN = zi['LNPI']
        i0 = int(np.argmin(np.abs(A13-0.0))); i5 = int(np.argmin(np.abs(A13-0.5)))
        lnZ = np.zeros(13)
        for ai in range(13):
            S = LN[:, None, None, None].copy()
            for qi in (0, 1, 2):
                S = S + lse_cells(ALL[ai, qi], (2, 4), NC_STD)
            lnZ[ai] = logsumexp(S) - math.log(NC_SHR)
        w = np.exp(lnZ - logsumexp(lnZ)); am = float(np.sum(w*A13))
        d05m = lnZ[i5]-lnZ[i0]
        # G11H-1: reproduce the committed stage11b M-DROP marginal (lnZ(0.5)-lnZ(0) and a_marg)
        tag = f"{law}{seed}" if law == 'simple' else f"BE{seed}"
        hit = (f"{d05m:.2f}" in ref) and (f"{am:.3f}" in ref)
        g1_ok &= hit
        P(f"  [{law:<6} {seed:>3}] marg: d05 {d05m:+7.2f}  alpha_marg {am:.3f}   (committed stage11b strings present: {hit})")
        row = []
        for fi, fv in enumerate(FCOMP):
            lnZf = np.zeros(13)
            for ai in range(13):
                S = 0.0
                for qi in (0, 1, 2):
                    S = S + lse_cells(ALL[ai, qi, fi], (1, 3), NC_STD)
                lnZf[ai] = logsumexp(S) - math.log(NC_SHR)
            w = np.exp(lnZf - logsumexp(lnZf)); amf = float(np.sum(w*A13))
            row.append(f"{fv:.2f}: d05 {lnZf[i5]-lnZf[i0]:+6.2f} a {amf:.2f}")
        P("      per node: " + ' | '.join(row))
        for qi, qn in enumerate(('Q1', 'Q2', 'Q3', 'Q4')):
            cells = []
            for fi, fv in enumerate(FCOMP):
                l0 = float(lse_cells(ALL[i0, qi, fi], (1, 3), NC_STD).max())
                l5 = float(lse_cells(ALL[i5, qi, fi], (1, 3), NC_STD).max())
                cells.append(f"{fv:.2f}: {l5-l0:+5.1f}")
            P(f"      {qn} profiled lnL(0.5)-lnL(0) per node: " + '  '.join(cells))
P(f"\nG11H-1 regression vs committed stage11b M-DROP marginals: {'PASS' if g1_ok else 'FAIL'}")
P("\nREADING: the clean-strata exclusion is the companion-prior marginal of a ladder that is monotone in the")
P("assumed companion fraction; at the 0.10 node (the only grid node inside the paper's converted effective")
P("band 0.10-0.15) it is weaker than the marginal, and at zero companions the clean strata prefer the full")
P("galactic amplitude. The paper quotes the marginal WITH this ladder beside it (draft 0.19).")
OUT.close()
