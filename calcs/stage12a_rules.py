# -*- coding: utf-8 -*-
"""stage12a_rules.py -- 12A context: the two transfer rules as functions of
the companion's period (pre-registration PREREG-P1-TRANSFER.md, Section 1).

  older rule   S = min(1, P/17.8 yr)
  newer rule   L(u) = 3(sin u - u cos u)/u^3, u = pi*2.83 yr/P

Both expressions are copied from calcs/stage7j_marginal.py (the series
guard of the leakage curve included).  No data file is read.  The fitter
multiplies the rule into the amplitude of a wobble whose direction is drawn
at random, so where L is negative only its size matters; both are printed.

Usage:  py calcs/stage12a_rules.py   -> data/stage12a_rules.txt
"""
import io, os
import numpy as np

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUTP = 'data/stage12a_rules.txt'
LINES = []
def P(s=''):
    print(s, flush=True); LINES.append(str(s))

def older(P_yr):
    return np.minimum(1.0, P_yr/17.8)

def newer(P_yr):
    u_ = np.pi*2.83/np.maximum(P_yr, 1e-9)
    return np.where(u_ < 1e-2, 1.0 - u_*u_/10.0,
                    3.0*(np.sin(u_) - u_*np.cos(u_))
                    / np.maximum(u_, 1e-300)**3)

def flips(x, y):
    """the x at which y changes sign (linear interpolation on the grid)"""
    i = np.where(np.sign(y[1:]) != np.sign(y[:-1]))[0]
    return x[i] - y[i]*(x[i+1] - x[i])/(y[i+1] - y[i])

P("stage12a_rules.py: the two transfer rules against the period (no data read)")
P(f"2 pi x 2.83 yr = {2*np.pi*2.83:.3f} yr (the older rule's constant is 17.8)")
G = np.linspace(0.5, 60.0, 5950001)
L, S = newer(G), older(G)
P("periods between 0.5 and 60 yr at which L = S: "
  + ", ".join(f"{v:.2f}" for v in flips(G, L - S)) + " yr")
P("periods between 0.5 and 60 yr at which |L| = S: "
  + ", ".join(f"{v:.2f}" for v in flips(G, np.abs(L) - S)) + " yr")
P("zeros of L between 0.5 and 60 yr: "
  + ", ".join(f"{v:.2f}" for v in flips(G, L)) + " yr")
m = G >= 17.8
i = int(np.argmin((L - S)[m]))
P(f"above 17.8 yr L is below S by at most {-(L - S)[m][i]:.4f} "
  f"(at P = {G[m][i]:.2f} yr)")
P("")
P("   P [yr]       L        S      L/S")
for p in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 5.0, 10.0, 15.0, 18.0, 25.0, 40.0):
    l, s = float(newer(np.array(p))), float(older(np.array(p)))
    P(f"   {p:6.1f}  {l:+7.3f}  {s:7.3f}  {l/s:+7.3f}")
io.open(OUTP, 'w', encoding='utf-8', newline='\n').write("\n".join(LINES) + "\n")
print(f"saved: {OUTP}")
