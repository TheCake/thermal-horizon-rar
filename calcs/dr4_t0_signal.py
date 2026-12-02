# -*- coding: utf-8 -*-
"""dr4_t0_signal.py -- the model's companions as astrometric signals on the frozen sample.

Model and EDR3 side only: no DR4 table is read.  Input to the Test 0 counting
rule (DR4.md Sections 4.4-4.5 and 9A.3).

For every one of the 28,142 stars of the frozen sample (the 14,071-pair mask
of calcs/paper1_figures.py lines 57-71, the loader of calcs/dr4_t0_sample.py)
the script draws K companions from the model's companion population (the
draw of calcs/stage7j_marginal.py build_pop, as copied in
calcs/dr4_t0_window.py), with two documented substitutions: the host mass is
the star's own mass from the model's mass - absolute-G table (the model draws
it at random), and the outer separation in the validity cut is the star's own
pair separation.  It then expresses each valid companion as the quantities an
astrometric survey responds to, with no noise model and no detection rule:

  rho    = a_in / d                      angular semi-major axis      [arcsec]
  a0     = rho * |q/(1+q) - l/(1+l)|     photocentre semi-major axis  [mas]
  acc    = a0 * (2 pi / P)^2             photocentre acceleration     [mas/yr^2]
  dG     = G(companion) - G(host)        magnitude difference         [mag]

and reports where the model's wobble budget sits in those quantities, by
COUNT, by |w| and by w^2 (the three weightings of data/dr4_t0_window.txt).

Output: data/dr4_t0_signal.txt

The proper-motion transfer rule is the derived leakage curve (stage 8L-b,
T = 2.83 yr), the one Paper 1's stratified fits use.  Paper 1's full-sample
fits use the older rule S = min(1, P/17.8 yr):
  py calcs/dr4_t0_signal.py legacy   -> data/dr4_t0_signal_legacy.txt
The random streams do not depend on the rule, so both runs see the same
companions and differ only in the weights |w| and w^2.
"""
import io, os, sys
import numpy as np
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
KER = sys.argv[1] if len(sys.argv) > 1 else "leakage"
assert KER in ("leakage", "legacy"), KER
OUT = os.path.join(ROOT, "data", "dr4_t0_signal.txt" if KER == "leakage"
                   else "dr4_t0_signal_legacy.txt")
_buf = io.StringIO()
def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); _buf.write(s + "\n")

# mass - absolute-G table, verbatim from stage7j_marginal.py lines 445-448
MG_T = np.array([2.6,3.4,4.2,4.8,5.4,6.0,6.83,7.57,8.16,8.82,9.29,10.05,
                 11.21,12.45,14.26])
MS_T = np.array([1.60,1.33,1.12,1.00,0.90,0.82,0.70,0.64,0.57,0.50,0.44,
                 0.37,0.23,0.162,0.102])

d = fits.open('data/edr3_binaries.fits.gz', memmap=False)[1].data
plx1, plx2 = d['parallax1'], d['parallax2']
eplx1, eplx2 = d['parallax_error1'], d['parallax_error2']
sep, Rch = d['sep_AU'], d['R_chance_align']
G1m, G2m = d['phot_g_mean_mag1'], d['phot_g_mean_mag2']
plx = 0.5*(plx1+plx2)
MG1 = G1m+5*np.log10(np.maximum(plx1, 1e-6))-10
MG2 = G2m+5*np.log10(np.maximum(plx2, 1e-6))-10
sigv = 4.74047/plx*np.sqrt(d['pmra_error1']**2+d['pmdec_error1']**2
                           + d['pmra_error2']**2+d['pmdec_error2']**2)
ok = (Rch < 0.01) & (plx1 > 5) & (plx2 > 5) \
   & (plx1/np.maximum(eplx1, 1e-6) > 20) & (plx2/np.maximum(eplx2, 1e-6) > 20) \
   & (np.abs(plx1-plx2) < 3*np.hypot(eplx1, eplx2)) \
   & (sep > 200) & (sep < 50000) \
   & (MG1 > 2.6) & (MG1 < 14.2) & (MG2 > 2.6) & (MG2 < 14.2) & (sigv < 0.03)
n = int(ok.sum())
assert n == 14071

mg_star = np.concatenate([MG1[ok], MG2[ok]]).astype(float)       # 28,142
g_star = np.concatenate([G1m[ok], G2m[ok]]).astype(float)
dist = 1e3/np.concatenate([plx1[ok], plx2[ok]]).astype(float)    # pc
a_s = np.concatenate([sep[ok], sep[ok]]).astype(float)           # AU
M_star = np.interp(mg_star, MG_T, MS_T)

K = 200
NS = mg_star.size
P("dr4_t0_signal.py -- model and EDR3 side only; no DR4 table read")
P(f"stars: {NS}; companion draws per star: {K}; seeds 31 and 101")
P(f"host mass from the mass - absolute-G table: pct 5/50/95 = "
  + " / ".join(f"{x:.2f}" for x in np.percentile(M_star, [5, 50, 95])) + " Msun")

def draw(seed, qlaw):
    rng = np.random.default_rng(seed)
    sh = (NS, K)
    M_h = np.broadcast_to(M_star[:, None], sh)
    u_q = rng.random(sh)
    if qlaw == 't5':
        s_ = 0.9/1.4
        q = np.where(u_q < s_, 0.1 + 0.8*(u_q/s_),
                     0.9 + 0.1*((u_q-s_)/(1.0-s_)))
    else:
        q = 0.1+0.9*u_q
    logP = rng.normal(5.03, 2.28, sh)
    P_yr = 10**logP/365.25
    a_in = (M_h*(1+q)*P_yr**2)**(1/3)
    valid = (a_in < 130.0) & (a_in < a_s[:, None]/5.0)
    v_orb = 29.78*np.sqrt(M_h*(1+q)/np.maximum(a_in,1e-3))
    if KER == "leakage":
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
    kick = wfac*v_orb*S*valid                       # km/s
    rho = a_in/dist[:, None]                        # arcsec
    a0 = 1e3*rho*wfac                               # mas
    acc = a0*(2*np.pi/P_yr)**2                      # mas/yr^2
    dG = MGs-MGp
    gg = np.broadcast_to(g_star[:, None], sh)
    return dict(valid=valid, P_yr=P_yr, q=q, kick=kick, rho=rho, a0=a0,
                acc=acc, dG=dG, g=gg)

def shares(x, wt, edges):
    tot = wt.sum()
    return [float(wt[(x >= a) & (x < b)].sum()/tot)
            for a, b in zip(edges[:-1], edges[1:])]
def row(name, x, wt, edges, fmt="{:g}"):
    P(f"  {name:6s} share per band [" + ", ".join(fmt.format(e) for e in edges[:-1])
      + ", inf] = " + " | ".join(f"{s:.3f}" for s in shares(x, wt, edges)))

RHO = [0, 0.02, 0.05, 0.1, 0.2, 0.4, 1.0, 1e9]
A0 = [0, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 1e9]
ACC = [0, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 1e9]
PB = [0.0, 1.0, 3.0, 5.5, 10.0, 30.0, 100.0, 300.0, 1e9]
for qlaw in ('flat', 't5'):
    for seed in (31, 101):
        r = draw(seed, qlaw)
        v = r['valid']
        Pv, kv = r['P_yr'][v], r['kick'][v]
        rho, a0, acc, dG, gg = r['rho'][v], r['a0'][v], r['acc'][v], r['dG'][v], r['g'][v]
        P("=" * 100); P(f"q={qlaw} seed={seed}   " + ("(leakage kernel, T = 2.83 yr)"
          if KER == "leakage" else "(legacy rule, S = min(1, P/17.8 yr))"))
        P(f"  valid fraction of draws = {v.mean():.4f};"
          f" kick rms over valid draws = {np.sqrt((kv**2).mean()):.4f} km/s,"
          f" median {np.median(kv):.4f}")
        for name, wt in (("COUNT", np.ones_like(kv)), ("|w|", kv), ("w^2", kv**2)):
            P(f" weighting {name}:")
            row("rho\"", rho, wt, RHO)
            row("a0mas", a0, wt, A0)
            row("accel", acc, wt, ACC)
            row("P yr", Pv, wt, PB)
        # the three regimes an astrometric survey separates, by w^2 and by count of kicks >= 0.1
        for name, wt in (("w^2", kv**2), ("kick>=0.1 count", (kv >= 0.1).astype(float))):
            tot = wt.sum()
            short = Pv < 5.5
            mid = (Pv >= 5.5) & (rho < 0.2)
            wide = (Pv >= 5.5) & (rho >= 0.2)
            P(f" regimes by {name}: P < 5.5 yr {wt[short].sum()/tot:.3f} |"
              f" P >= 5.5 yr and rho < 0.2\" {wt[mid].sum()/tot:.3f} |"
              f" P >= 5.5 yr and rho >= 0.2\" {wt[wide].sum()/tot:.3f}")
            for lab, m in (("P < 5.5 yr", short), ("P >= 5.5, rho < 0.2\"", mid),
                           ("P >= 5.5, rho >= 0.2\"", wide)):
                if wt[m].sum() <= 0: continue
                w_ = wt[m]/wt[m].sum()
                def wq(x, qs):
                    o = np.argsort(x[m]); c = np.cumsum(w_[o])
                    return [float(x[m][o][min(np.searchsorted(c, q_), o.size-1)]) for q_ in qs]
                P(f"   {lab:24s}: a0 [mas] 16/50/84 = "
                  + " / ".join(f"{x:.3g}" for x in wq(a0, [0.16, 0.5, 0.84]))
                  + "; accel [mas/yr^2] 16/50/84 = "
                  + " / ".join(f"{x:.3g}" for x in wq(acc, [0.16, 0.5, 0.84]))
                  + "; rho [\"] 16/50/84 = "
                  + " / ".join(f"{x:.3g}" for x in wq(rho, [0.16, 0.5, 0.84]))
                  + "; dG 16/50/84 = "
                  + " / ".join(f"{x:.2f}" for x in wq(dG, [0.16, 0.5, 0.84]))
                  + "; host G 16/50/84 = "
                  + " / ".join(f"{x:.1f}" for x in wq(gg, [0.16, 0.5, 0.84])))
P()
P("END dr4_t0_signal.py")
io.open(OUT, "w", encoding="utf-8", newline="\n").write(_buf.getvalue())
