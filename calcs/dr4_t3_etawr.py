# DR4 Test 3: (eta, w_rad) for the clean-strata runs, from full-sample cubes.
# The clean-strata scripts (calcs/stage9i_finealpha.py, calcs/stage9j_stdext.py)
# hold (eta, w_rad) at the full-sample maximum of cube + priors (stage9i, the
# block "c9 = np.load(...)"; expressions below copied from there). Off the
# identity point of the two-epoch mode they take the pair from T3_ETAWR; this
# script computes it from the tagged cubes of calcs/stage7j_marginal.py.
#
# Usage (repo root):
#   py -X utf8 calcs/dr4_t3_etawr.py
#       self-check only: the committed EDR3 cubes against data/stage8lb_read.txt
#   py -X utf8 calcs/dr4_t3_etawr.py "data/stage7j_cube_full_lker90_t3TAG_{seed}_{law}.npy" [out.txt]
#       self-check, then the pair per cell (seed, law) of the given cubes
import re, sys
import numpy as np

A_GRID5 = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
E_GRID  = np.array([1.05, 1.3])
WR_GRID = np.array([0.10, 0.20, 0.30, 0.40, 0.50])
FCOMP_GRID = np.array([0.0, 0.10, 0.20, 0.35, 0.50, 0.70])
SEEDS = (31, 101)
prior_eta = -0.5*((E_GRID-1.3)/0.3)**2

pz = np.load('data/stage7jz_prior.npz', allow_pickle=True)
fg, lp = pz['fh_grid'], pz['lnpi_host']
sup = lp > -1e8
gband = pz['conv_band']/0.30
GS = np.linspace(float(gband[0]), float(gband[1]), 25)
fhmin, fhmax = fg[sup].min(), fg[sup].max()
LNPI = np.full(len(FCOMP_GRID), -1e9)
for gi in GS:
    fh_eq = FCOMP_GRID/gi
    m = (fh_eq >= fhmin) & (fh_eq <= fhmax)
    cand = np.full(len(FCOMP_GRID), -1e9)
    cand[m] = np.interp(fh_eq[m], fg, lp)
    LNPI = np.maximum(LNPI, cand)

L = []
def P(s=""):
    print(s); L.append(s)

def cell_max(c9):
    assert c9.ndim == 9 and c9.shape[1:4] == (2, 5, 6), c9.shape
    pri = (prior_eta.reshape((1, 2) + (1,)*7)
           + LNPI.reshape((1, 1, 1, 6, 1, 1, 1, 1, 1)))
    bx = np.unravel_index(np.nanargmax(c9 + pri), c9.shape)
    return bx, E_GRID[bx[1]], WR_GRID[bx[2]]

# self-check: the committed EDR3 cubes give the maximum recorded in
# data/stage8lb_read.txt (the assertion stage9i makes in its legacy mode)
ship = {}
for ln in open('data/stage8lb_read.txt').read().splitlines():
    mm = re.match(r"\[(simple|BE) (\d+)\] MAP cell: alpha=([\d.]+), "
                  r"wr=([\d.]+), fcomp=([\d.]+), fpm=([\d.]+), "
                  r"kw=([\d.]+), sq=([\d.]+); CENSUS corrected-kernel: "
                  r"mu=\(([\d.]+), ([\d.]+)\)", ln)
    if mm:
        ship[(mm.group(1), int(mm.group(2)))] = dict(
            alpha=float(mm.group(3)), wr=float(mm.group(4)))
assert len(ship) == 4, ship
ok = True
for seed in SEEDS:
    for law in ('simple', 'BE'):
        c9 = np.load(f'data/stage7j_cube_full_lker_{seed}_{law}.npy')
        bx, eta, wr = cell_max(c9)
        sh = ship[(law, seed)]
        g = abs(A_GRID5[bx[0]]-sh['alpha']) < 1e-9 and abs(wr-sh['wr']) < 1e-9
        ok &= g
        P(f"self-check [{law} {seed}] committed EDR3 cube: alpha={A_GRID5[bx[0]]}, "
          f"eta={eta}, wr={wr} vs stage8lb alpha={sh['alpha']}, wr={sh['wr']} "
          f"-> {'PASS' if g else 'FAIL'}")
P(f"SELF-CHECK: {'PASS' if ok else 'FAIL'}")
if not ok:
    raise SystemExit(1)

if len(sys.argv) > 1:
    tmpl = sys.argv[1]
    P("")
    P(f"cubes: {tmpl}")
    groups = {}
    for seed in SEEDS:
        for law in ('simple', 'BE'):
            c9 = np.load(tmpl.format(seed=seed, law=law))
            bx, eta, wr = cell_max(c9)
            edge = bx[2] in (0, len(WR_GRID)-1)
            P(f"[{law} {seed}] shape {c9.shape}; maximum of cube + priors at index "
              f"{tuple(int(i) for i in bx)}: eta={eta}, wr={wr}, "
              f"fcomp={FCOMP_GRID[bx[3]]}"
              f"{' (w_rad at the grid edge)' if edge else ''}")
            groups.setdefault(f"{eta},{wr}", []).append(f"{seed}:{law}")
    P("")
    for k, cells in groups.items():
        P(f"T3_ETAWR={k} T3_CELLS={','.join(cells)}")
    if len(sys.argv) > 2:
        with open(sys.argv[2], 'w', encoding='utf-8') as f:
            f.write("\n".join(L) + "\n")
        print(f"saved: {sys.argv[2]}")
