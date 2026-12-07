# DR4 Test 3: does the star-to-star spread of the epoch shift matter at the
# level of the population?  An order-of-magnitude estimate, not a fit.
#
# The two-epoch model turns a companion's velocity direction by
# psi = 2 pi DT / P between the EDR3 and the DR4 measurement, with one
# DT = 1.43 yr for every star.  calcs/dr4_t3_dtstar.py finds that the
# forecast shift of the mean observing epoch has that mean but an rms of
# 0.38 yr from star to star.  What enters the velocity histogram is the
# correlation between the selection-side and the observation-side wobble,
#   C(DT) = sum w_S w_O cos(2 pi DT / P) / sqrt(sum w_S^2 sum w_O^2),
# over the companion population.  This script compares C for DT = 0, for
# the single value 1.43 yr and for DT drawn per companion from the
# forecast per-pair values, and scales the measured sensitivity to DT = 0
# (data/dr4_t3_sens.txt, option F3) quadratically.
#
# Population: the period and mass-ratio laws of build_pop in
# calcs/stage9i_finealpha.py (log10 P/d ~ N(5.03, 2.28), q uniform in
# 0.1..1, a_in < 130 AU, leakage kernel).  Simplifications, stated: one
# primary mass (0.5 Msun), luminosity ratio q^3.5 in the photocentre
# factor, no cut a_in < a_s/5, no selection ceiling.
#
# Usage (repo root): py -X utf8 calcs/dr4_t3_dtspread.py
# Output: data/dr4_t3_dtspread.txt
import numpy as np

L_ = []
def P(s=""):
    print(s); L_.append(s)

def leak(u):
    return np.where(u < 1e-2, 1.0 - u*u/10.0,
                    3.0*(np.sin(u) - u*np.cos(u))/np.maximum(u, 1e-300)**3)

rng = np.random.default_rng(20261207)
N = 2_000_000
M_h = 0.5
q = 0.1 + 0.9*rng.random(N)
P_yr = 10**rng.normal(5.03, 2.28, N)/365.25
a_in = (M_h*(1+q)*P_yr**2)**(1/3)
valid = a_in < 130.0
v_orb = 29.78*np.sqrt(M_h*(1+q)/np.maximum(a_in, 1e-3))
l_ = q**3.5
wfac = np.abs(q/(1+q) - l_/(1+l_))
wS = wfac*v_orb*leak(np.pi*2.83/P_yr)*valid
wO = wfac*v_orb*leak(np.pi*5.28/P_yr)*valid

d = np.genfromtxt('data/dr4_t3_dtstar.csv', delimiter=',', names=True)
npair = len(d)//2
dt_pair = 0.5*(d['DT_star_yr'][:npair] + d['DT_star_yr'][npair:])
assert npair == 14071, npair

def C(dt):
    return float(np.sum(wS*wO*np.cos(2*np.pi*dt/P_yr))
                 / np.sqrt(np.sum(wS**2)*np.sum(wO**2)))

C0 = C(0.0)
C1 = C(1.43)
Cm = C(float(dt_pair.mean()))
Cp = C(rng.choice(dt_pair, N))
Clo, Chi = C(float(np.percentile(dt_pair, 16))), C(float(np.percentile(dt_pair, 84)))
P("DR4 Test 3: the spread of the epoch shift at population level (estimate)")
P(f"companions drawn: {N}, valid (a_in < 130 AU): {int(valid.sum())}")
P(f"per-pair forecast shift: mean {dt_pair.mean():.4f} yr, rms {dt_pair.std():.4f} yr, "
  f"p16 {np.percentile(dt_pair, 16):.3f}, p84 {np.percentile(dt_pair, 84):.3f}")
P(f"wobble correlation C between the two measurements:")
P(f"  DT = 0                    : {C0:.4f}")
P(f"  DT = 1.43 yr, one value   : {C1:.4f}")
P(f"  DT = sample mean, one value: {Cm:.4f}")
P(f"  DT per pair (forecast)    : {Cp:.4f}")
P(f"  DT = p16 / p84, one value : {Clo:.4f} / {Chi:.4f}")
r = (Cp - C1)/(C0 - C1)
rlo, rhi = (Clo - C1)/(C0 - C1), (Chi - C1)/(C0 - C1)
P(f"shift of C, per-pair against one value, in units of the shift from DT = 0 "
  f"to 1.43: {r:+.4f}")
P(f"the same for one value at p16 / p84: {rlo:+.4f} / {rhi:+.4f}")
for D in (23.4, 26.2):
    P(f"quadratic scaling of the measured sensitivity to DT = 0 ({D} units, "
      f"data/dr4_t3_sens.txt F3): per-pair spread {D*r*r:.2f} units; "
      f"one value at p16 {D*rlo*rlo:.2f}, at p84 {D*rhi*rhi:.2f}")
P("Reading: the quadratic scaling holds for small shifts only; the numbers are")
P("orders of magnitude.  The kernel's own baseline also varies from star to star")
P("(rms of the transit times 0.78 to 1.12 of uniform coverage, 5th to 95th")
P("percentile, data/dr4_t3_dtstar.txt); that is not included here.")
with open('data/dr4_t3_dtspread.txt', 'w', encoding='utf-8') as f:
    f.write("\n".join(L_) + "\n")
