# DR4 Test 3: a numerical check of the two-epoch wobble model, and the size
# of its circular-orbit approximation.
#
# The model (calcs/stage7j_marginal.py, T3MODE=two) gives a hidden
# companion two proper-motion contributions: w_S = w L(pi 2.83/P) at the
# EDR3 epoch and w_O = w L(pi 5.28/P) at the DR4 epoch, the second turned
# by psi = 2 pi DT / P, with the leakage L(u) = 3 (sin u - u cos u) / u^3
# of a circular orbit.  Here the same quantities are computed directly:
# Kepler orbits are sampled in time, a straight line is fitted to the
# photocentre in each window (2.83 yr centred on 0; 5.28 yr centred on
# DT = 1.43 yr), and the two fitted slopes are compared.
#   E1 (gate, circular orbits): summed squared slopes of both windows and
#      their correlation C agree with the model's formulas within 1%
#      (amplitudes) and 0.005 (C).  Pass marks fixed here before the run.
#   Eccentric orbits (uniform e in 0..0.9, and f(e) = 2e capped at 0.95):
#      the change of the amplitudes and of C, and what it is worth in
#      log-likelihood by the quadratic scaling of calcs/dr4_t3_dtspread.py.
# Population: as in calcs/dr4_t3_dtspread.py (same simplifications).
#
# Usage (repo root): py -X utf8 calcs/dr4_t3_ecc_check.py
# Output: data/dr4_t3_ecc_check.txt
import numpy as np

L_ = []
def P(s=""):
    print(s); L_.append(s)

def leak(u):
    return np.where(u < 1e-2, 1.0 - u*u/10.0,
                    3.0*(np.sin(u) - u*np.cos(u))/np.maximum(u, 1e-300)**3)

T_S, T_O, DT = 2.83, 5.28, 1.43
NT = 241                                  # samples per window
rng = np.random.default_rng(20261208)
N = 300_000
M_h = 0.5
q = 0.1 + 0.9*rng.random(N)
P_yr = 10**rng.normal(5.03, 2.28, N)/365.25
a_in = (M_h*(1+q)*P_yr**2)**(1/3)
# periods far below the windows carry no weight (L -> 0) and cost time
keep = (a_in < 130.0) & (P_yr > 0.05)
q, P_yr, a_in = q[keep], P_yr[keep], a_in[keep]
n = len(q)
l_ = q**3.5
wfac = np.abs(q/(1+q) - l_/(1+l_))
w = wfac*29.78*np.sqrt(M_h*(1+q)/a_in)    # km/s, circular photocentre speed
# random orientation: two orthonormal vectors in the orbital plane
A = rng.normal(size=(n, 3)); A /= np.linalg.norm(A, axis=1, keepdims=True)
B = rng.normal(size=(n, 3)); B -= (B*A).sum(1, keepdims=True)*A
B /= np.linalg.norm(B, axis=1, keepdims=True)
M0 = 2*np.pi*rng.random(n)

def kepler(M, e):
    E = M + e*np.sin(M)
    for _ in range(60):
        E = E - (E - e*np.sin(E) - M)/(1 - e*np.cos(E))
    return E

def slopes(e, tc, T):
    """least-squares slope of the photocentre track over [tc-T/2, tc+T/2];
    km/s, (n, 3)"""
    t = tc + np.linspace(-T/2, T/2, NT)
    tt = t - t.mean()
    den = float((tt*tt).sum())
    out = np.zeros((n, 3))
    CH = 20000
    for i0 in range(0, n, CH):
        s = slice(i0, i0+CH)
        M = M0[s, None] + 2*np.pi*t[None, :]/P_yr[s, None]
        ee = e[s, None]
        E = kepler(M, ee)
        x = a_in[s, None]*(np.cos(E) - ee)             # AU, in-plane
        y = a_in[s, None]*np.sqrt(1 - ee**2)*np.sin(E)
        sx = (x*tt).sum(1)/den; sy = (y*tt).sum(1)/den  # AU/yr
        out[s] = 4.74047*wfac[s, None]*(sx[:, None]*A[s] + sy[:, None]*B[s])
    return out

def stats(e):
    vS = slopes(e, 0.0, T_S); vO = slopes(e, DT, T_O)
    SS, OO = float((vS*vS).sum()), float((vO*vO).sum())
    return SS, OO, float((vS*vO).sum())/np.sqrt(SS*OO)

wS = w*leak(np.pi*T_S/P_yr); wO = w*leak(np.pi*T_O/P_yr)
mSS, mOO = float((wS**2).sum()), float((wO**2).sum())
def Cmod(dt):
    return float((wS*wO*np.cos(2*np.pi*dt/P_yr)).sum()/np.sqrt(mSS*mOO))
C0, C1 = Cmod(0.0), Cmod(DT)

P("DR4 Test 3: the two-epoch wobble model against fitted Kepler orbits")
P(f"companions: {n} (a_in < 130 AU, P > 0.05 yr); windows {T_S} yr at 0 and "
  f"{T_O} yr at DT = {DT} yr, {NT} samples each")
P(f"model: C(DT=0) = {C0:.4f}, C(DT={DT}) = {C1:.4f}")
SS, OO, C = stats(np.zeros(n))
rS, rO = SS/mSS, OO/mOO
e1 = abs(rS-1) <= 0.01 and abs(rO-1) <= 0.01 and abs(C-C1) <= 0.005
P(f"E1 circular orbits: summed squared slope / model, EDR3 window {rS:.4f}, "
  f"DR4 window {rO:.4f} (bar 1%); C = {C:.4f} against the model's {C1:.4f} "
  f"(bar 0.005) -> {'PASS' if e1 else 'FAIL'}")
for name, e in (("uniform e in 0..0.9", 0.9*rng.random(n)),
                ("f(e) = 2e, capped at 0.95",
                 np.minimum(np.sqrt(rng.random(n)), 0.95))):
    SSe, OOe, Ce = stats(e)
    r = (Ce - C1)/(C0 - C1)
    P(f"{name}: summed squared slope / circular model, EDR3 window "
      f"{SSe/mSS:.4f}, DR4 window {OOe/mOO:.4f}; C = {Ce:.4f}; shift of C in "
      f"units of the shift from DT = 0 to {DT}: {r:+.4f}; quadratic scaling "
      f"of 23.4 / 26.2 units: {23.4*r*r:.2f} / {26.2*r*r:.2f} units")
P("Reading: the amplitude ratios act like the wobble-scale parameter of the")
P("fit (grid 0.7, 1.0, 1.4); the shift of C is the part no fitted parameter")
P("absorbs.  The quadratic scaling is an order of magnitude.")
with open('data/dr4_t3_ecc_check.txt', 'w', encoding='utf-8') as f:
    f.write("\n".join(L_) + "\n")
if not e1:
    raise SystemExit(1)
