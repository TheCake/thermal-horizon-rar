# -*- coding: utf-8 -*-
"""dr4_t0_window.py -- the (q, P) window of the model's companion wobble budget.

Model side only: no Gaia table of any release is read.  Input to the Test 0
counting rule (DR4.md Sections 4.4-4.5 and 9A.3), which needs "the numbers of
the wobble-relevant (q, P) window" fixed before any DR4 table is queried.

The companion draw below is copied expression for expression from
calcs/stage7j_marginal.py build_pop (lines 529-584 at commit 9b6b89b): the
separation draw, the system mass, the mass ratio (flat and the twin-t5
variant), the Raghavan log-normal period, the validity cut, the orbital
speed, both smearing kernels (the legacy S = min(1, P/17.8 yr), which
Paper 1's full-sample fits on the photow3 cubes run on, and the derived
proper-motion leakage kernel of stage 8L-b, T = 2.83 yr, which its
stratified fits run on), and the photocenter amplitude law.

Reported, for every (kernel, q-law) option:
  * the fraction of companion draws that are valid (unresolved in the model);
  * the period distribution of the valid draws by COUNT (the host-rate
    convention) and by WOBBLE VARIANCE w^2 and by |w| (the model-axis
    convention), as percentiles and as shares per period band;
  * the same for the mass ratio;
  * the share of draws whose kick 4.74047*w exceeds 0.05 / 0.1 / 0.2 km/s
    and where those sit in period.

Output: data/dr4_t0_window.txt
"""
import io, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "data", "dr4_t0_window.txt")
_buf = io.StringIO()
def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); _buf.write(s + "\n")

# mass - absolute-G table, verbatim from stage7j_marginal.py lines 445-448
MG_T = np.array([2.6,3.4,4.2,4.8,5.4,6.0,6.83,7.57,8.16,8.82,9.29,10.05,
                 11.21,12.45,14.26])
MS_T = np.array([1.60,1.33,1.12,1.00,0.90,0.82,0.70,0.64,0.57,0.50,0.44,
                 0.37,0.23,0.162,0.102])

N = 4_000_000
PBANDS = [0.0, 0.3, 1.0, 3.0, 5.5, 10.0, 30.0, 100.0, 300.0, 1000.0, 1e9]

def draw(seed, qlaw, lker):
    rng = np.random.default_rng(seed)
    u = rng.random(N); lo, hi, g = 0.15, 60.0, -0.6
    a_s = ((lo**g+u*(hi**g-lo**g))**(1/g))*1e3
    M_s = 0.6+1.8*rng.random(N)
    M_h = 0.5*M_s
    u_q = rng.random(N)
    if qlaw == 't5':
        s_ = 0.9/1.4
        q = np.where(u_q < s_, 0.1 + 0.8*(u_q/s_),
                     0.9 + 0.1*((u_q-s_)/(1.0-s_)))
    else:
        q = 0.1+0.9*u_q
    logP = rng.normal(5.03, 2.28, N)
    P_yr = 10**logP/365.25
    a_in = (M_h*(1+q)*P_yr**2)**(1/3)
    valid = (a_in < 130.0) & (a_in < a_s/5.0)
    v_orb = 29.78*np.sqrt(M_h*(1+q)/np.maximum(a_in,1e-3))
    if lker:
        u_ = np.pi*2.83/np.maximum(P_yr, 1e-9)
        S = np.where(u_ < 1e-2, 1.0 - u_*u_/10.0,
                     3.0*(np.sin(u_) - u_*np.cos(u_))
                     / np.maximum(u_, 1e-300)**3)
    else:
        S = np.minimum(1.0, P_yr/17.8)
    MGp = np.interp(-np.clip(M_h, MS_T[-1], MS_T[0]), -MS_T, MG_T)
    MGs = np.interp(-np.clip(q*M_h, MS_T[-1], MS_T[0]), -MS_T, MG_T)
    l_ = 10**(-0.4*(MGs-MGp))
    wfac = np.abs(q/(1+q) - l_/(1+l_))
    w = wfac*v_orb*S/4.74047*valid
    return dict(a_s=a_s, M_h=M_h, q=q, P_yr=P_yr, a_in=a_in, valid=valid,
                w=w, S=S, wfac=wfac, v_orb=v_orb)

def wpct(x, wt, qs):
    o = np.argsort(x); c = np.cumsum(wt[o]); c /= c[-1]
    return [float(x[o][np.searchsorted(c, q_)]) for q_ in qs]

def shares(P_yr, wt):
    tot = wt.sum()
    return [float(wt[(P_yr >= a) & (P_yr < b)].sum()/tot)
            for a, b in zip(PBANDS[:-1], PBANDS[1:])]

QS = [0.05, 0.16, 0.50, 0.84, 0.95]
P("dr4_t0_window.py -- model side only; no Gaia table read")
P(f"N = {N} companion draws per option; seeds 31 and 101 (the record's two population seeds)")
P("period bands (yr):", " | ".join(f"{a:g}-{b:g}" if b < 1e8 else f">{a:g}"
                                     for a, b in zip(PBANDS[:-1], PBANDS[1:])))
P()
for lker in (True, False):
    for qlaw in ('flat', 't5'):
        for seed in (31, 101):
            d = draw(seed, qlaw, lker)
            v = d['valid']; Pv = d['P_yr'][v]; wv = np.abs(d['w'][v])*4.74047
            qv = d['q'][v]
            tag = f"kernel={'leakage(T=2.83yr)' if lker else 'legacy(17.8yr)'} q={qlaw} seed={seed}"
            P("=" * 100); P(tag)
            P(f"  valid fraction of draws = {v.mean():.4f}"
              f"   (a_in<130 AU alone: {(d['a_in'] < 130.0).mean():.4f})")
            P(f"  kick 4.74047*w [km/s] over valid draws: median {np.median(wv):.4f},"
              f" mean {wv.mean():.4f}, rms {np.sqrt((wv**2).mean()):.4f},"
              f" 90th {np.percentile(wv, 90):.4f}, 99th {np.percentile(wv, 99):.4f}")
            for name, wt in (("COUNT ", np.ones_like(wv)), ("|w|   ", wv),
                             ("w^2   ", wv**2)):
                pc = wpct(Pv, wt, QS)
                sh = shares(Pv, wt)
                P(f"  {name} P[yr] pct 5/16/50/84/95 = "
                  + " / ".join(f"{x:.3g}" for x in pc))
                P(f"  {name} share per band      = "
                  + " | ".join(f"{x:.3f}" for x in sh))
                pq = wpct(qv, wt, QS)
                P(f"  {name} q     pct 5/16/50/84/95 = "
                  + " / ".join(f"{x:.3f}" for x in pq))
            for thr in (0.05, 0.1, 0.2):
                m = wv >= thr
                pc = wpct(Pv[m], np.ones(m.sum()), [0.05, 0.50, 0.95])
                P(f"  kick >= {thr:.2f} km/s: {m.mean():.4f} of valid draws"
                  f" ({m.sum()/N:.4f} of all draws);"
                  f" P[yr] 5/50/95 = " + " / ".join(f"{x:.3g}" for x in pc)
                  + f"; q 5/50/95 = "
                  + " / ".join(f"{x:.2f}" for x in wpct(qv[m], np.ones(m.sum()), [0.05, 0.5, 0.95])))
P()
P("END dr4_t0_window.py")
io.open(OUT, "w", encoding="utf-8", newline="\n").write(_buf.getvalue())
