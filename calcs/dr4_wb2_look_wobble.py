"""The look after the stop of WB2, question 5 (DR4-WB2-RATES-LOOK.md): is the
hidden-companion wobble term of the forward model the proper-motion
perturbation that a straight-line fit to a photocentre path gives?

A description, no pass mark on the ratios. Independent brute force:
inner binaries drawn with the model's rules (calcs/stage9i_finealpha.py
L307-L325: q uniform 0.1-1, log10 P/d ~ N(5.03, 2.28), a_in < 130 AU and
a_in < a_s/5, a_s and M_s as in build_pop L289-L295, host mass M_h = M_s/2,
flux ratio from the mass-magnitude table L160-L163); for each, the
photocentre's sky path (components 0 and 1 of a 3D orbit with isotropic
orientation, as the model takes components 0 and 1 of its 3D direction)
is sampled densely and uniformly over a window W and a straight line is
fitted by least squares in each coordinate; the 2D slope is compared with
the model's wobble for the same system (model expression copied VERBATIM
from L313-L325 and L330-L334, because importing the module runs its
builder; its direction drawn as the model draws it, L335 and L346-L361).

Circular orbits (the model's assumption: v_orb is the circular speed) and,
separately, thermal eccentricities f(e) = 2e (clipped at 0.99).
Windows: 2.83 yr (selection side, L317), 5.28 yr (T_OBS of the DR4 runs,
calcs/dr4_wb1_real_run.py L128), 5.5 yr (66 months); the observation-side
vector at 5.28 yr centred DT = 1.43 yr later, minus the selection-side
vector (the pair of epochs the model uses), as the difference check.

Usage (repository root):  py -X utf8 calcs/dr4_wb2_look_wobble.py
Writes data/dr4_wb2_look_wobble.txt. CPU numpy only. Fixed seeds.
"""
import hashlib
import math
import os
import sys
import time

import numpy as np

OUT = 'data/dr4_wb2_look_wobble.txt'
GUARD = ['data/dr4_wb2_decide_b1_all.txt', 'data/dr4_wb2_decide_b1_all.pkl',
         'data/dr4_wb2_gate_B1.txt']
SEED = 20261221
NPAIR = int(os.environ.get('WOBBLE_SMOKE', '160000'))  # two slots each
NBOOT = 200
DT = 1.43
W_LIST = [2.83, 5.28, 5.5]
W_O = 5.28
P_SKIP_YR = 5.5/1000.0  # systems with P < W_max/1000 are not simulated
ELEM = 4_000_000        # samples per chunk

# ---- verbatim from calcs/stage9i_finealpha.py L160-L163 ----
MG_T = np.array([2.6,3.4,4.2,4.8,5.4,6.0,6.83,7.57,8.16,8.82,9.29,10.05,
                 11.21,12.45,14.26])
MS_T = np.array([1.60,1.33,1.12,1.00,0.90,0.82,0.70,0.64,0.57,0.50,0.44,
                 0.37,0.23,0.162,0.102])

LINES = []


def P(s=''):
    print(s, flush=True)
    LINES.append(s)


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def kernel(u_):
    # verbatim form of L318-L320 / L331-L333 (series-guarded, signed)
    return np.where(u_ < 1e-2, 1.0 - u_*u_/10.0,
                    3.0*(np.sin(u_) - u_*np.cos(u_))
                    / np.maximum(u_, 1e-300)**3)


def unit(v):
    return v/np.linalg.norm(v, axis=1, keepdims=True)


def draw(rng):
    """the model's companion rules (L289-L295, L307-L325), plus an
    orientation, a phase and two eccentricities for the brute force"""
    u = rng.random(NPAIR); lo, hi, g = 0.15, 60.0, -0.6
    a_s = ((lo**g+u*(hi**g-lo**g))**(1/g))*1e3
    M_s = 0.6+1.8*rng.random(NPAIR)
    M_h = 0.5*M_s
    S = {}
    for k in (1, 2):
        q = 0.1+0.9*rng.random(NPAIR)
        logP = rng.normal(5.03, 2.28, NPAIR)
        P_yr = 10**logP/365.25
        a_in = (M_h*(1+q)*P_yr**2)**(1/3)
        valid = (a_in < 130.0) & (a_in < a_s/5.0)
        v_orb = 29.78*np.sqrt(M_h*(1+q)/np.maximum(a_in, 1e-3))
        MGp = np.interp(-np.clip(M_h, MS_T[-1], MS_T[0]), -MS_T, MG_T)
        MGs = np.interp(-np.clip(q*M_h, MS_T[-1], MS_T[0]), -MS_T, MG_T)
        l_ = 10**(-0.4*(MGs-MGp))
        wfac = np.abs(q/(1+q) - l_/(1+l_))
        # model direction (L335) and its O-side turn (L356-L361)
        wd = unit(rng.normal(size=(NPAIR, 3)))
        r_ = rng.normal(size=(NPAIR, 3))
        r_ -= np.sum(r_*wd, axis=1, keepdims=True)*wd
        r_ = unit(r_)
        psi_ = 2*np.pi*DT/P_yr
        wdO = np.cos(psi_)[:, None]*wd + np.sin(psi_)[:, None]*r_
        # brute-force orientation: isotropic normal, random in-plane axis
        n = unit(rng.normal(size=(NPAIR, 3)))
        e1 = unit(np.cross(n, rng.normal(size=(NPAIR, 3))))
        e2 = np.cross(n, e1)
        M0 = rng.random(NPAIR)*2*np.pi
        ecc = np.minimum(np.sqrt(rng.random(NPAIR)), 0.99)
        S[k] = dict(q=q, logP=logP, P=P_yr, a=a_in, valid=valid, v_orb=v_orb,
                    wfac=wfac, wd=wd, wdO=wdO, Ph=e1, Qh=e2, M0=M0, ecc=ecc)
    return S


def model_w(c, W):
    # verbatim L317-L325 with 2.83 -> W (L330-L334 is the same form)
    u_ = np.pi*W/np.maximum(c['P'], 1e-9)
    S = kernel(u_)
    return c['wfac']*c['v_orb']*S/4.74047        # AU/yr, signed


def kepler(M, e):
    M = np.remainder(M + np.pi, 2*np.pi) - np.pi
    E = M + 0.85*e*np.sign(np.sin(M))
    for _ in range(40):
        f = E - e*np.sin(E) - M
        E = E - f/(1 - e*np.cos(E))
    res = np.max(np.abs(E - e*np.sin(E) - M)) if E.size else 0.0
    return E, res


KEPRES = [0.0]


def brute(a, Pyr, e, M0, Ph, Qh, W, tc):
    """least-squares slope (AU/yr) of x_c(t) = a[(cosE-e) Ph_c +
    sqrt(1-e^2) sinE Qh_c], c = 0, 1, sampled uniformly at n points over
    [tc - W/2, tc + W/2]; M = M0 + 2 pi t / P"""
    m = len(a)
    out = np.zeros((m, 2))
    need = np.maximum(1001, np.ceil(20*W/Pyr)).astype(np.int64)
    buckets = np.array([1001, 2001, 5001, 10001, 20001, 40001])
    assert need.max() <= buckets[-1], need.max()
    bi = np.searchsorted(buckets, need)
    for b in range(len(buckets)):
        idx = np.where(bi == b)[0]
        if len(idx) == 0:
            continue
        n = int(buckets[b])
        tau = np.linspace(-W/2, W/2, n)
        tau = tau - tau.mean()
        den = np.sum(tau*tau)
        rows = max(1, ELEM//n)
        for s in range(0, len(idx), rows):
            j = idx[s:s+rows]
            Mm = M0[j, None] + 2*np.pi*(tc + tau[None, :])/Pyr[j, None]
            ej = e[j, None]
            if np.all(e[j] == 0):
                E = Mm
            else:
                E, res = kepler(Mm, ej)
                KEPRES[0] = max(KEPRES[0], res)
            X = np.cos(E) - ej
            Y = np.sqrt(1 - ej*ej)*np.sin(E)
            for c in (0, 1):
                xc = a[j, None]*(X*Ph[j, c, None] + Y*Qh[j, c, None])
                xc = xc - xc.mean(axis=1, keepdims=True)
                out[j, c] = (xc @ tau)/den
    return out


def inst_vel(a, Pyr, e, M, Ph, Qh):
    """analytic instantaneous relative-orbit velocity (AU/yr), sky 0, 1"""
    E, _ = kepler(M, e)
    fac = 2*np.pi*a/Pyr/(1 - e*np.cos(E))
    vx = -np.sin(E)*fac
    vy = np.sqrt(1 - e*e)*np.cos(E)*fac
    return np.stack([vx*Ph[:, c] + vy*Qh[:, c] for c in (0, 1)], axis=1)


def rms(x):
    return math.sqrt(np.mean(x*x))


def boot_ratio(b, m, rng):
    """rms and median ratio brute/model with bootstrap sd (paired)"""
    n = len(b)
    r_rms = rms(b)/rms(m)
    r_med = np.median(b)/np.median(m)
    rr, rm = [], []
    b2, m2 = b*b, m*m
    for _ in range(NBOOT):
        i = rng.integers(0, n, n)
        rr.append(math.sqrt(b2[i].mean()/m2[i].mean()))
        rm.append(np.median(b[i])/np.median(m[i]))
    return r_rms, float(np.std(rr)), r_med, float(np.std(rm))


FACT = [('1', 1.0), ('sqrt2', math.sqrt(2)), ('1/sqrt2', 1/math.sqrt(2)),
        ('sqrt(2/3)', math.sqrt(2/3)), ('sqrt(3/2)', math.sqrt(1.5)),
        ('2', 2.0), ('pi/4', math.pi/4), ('4/pi', 4/math.pi)]


def compat(r, s):
    ok = [nm for nm, v in FACT if abs(r - v) <= 2*max(s, 1e-12)]
    near = min(FACT, key=lambda t: abs(r - t[1]))
    z = (r - near[1])/max(s, 1e-12)
    return (','.join(ok) if ok else 'none'), f"{near[0]} (z {z:+.1f})"


DEC = [(-99, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 99)]


def table(title, logP, b, m, rng):
    P(f"  {title}")
    P(f"    {'log10 P/d':>11} {'N':>7} {'rms brute':>11} {'rms model':>11}"
      f" {'rms ratio':>17} {'median ratio':>17}  within 2 sd / nearest")
    for lo, hi in [(-99, 99)] + DEC:
        s = (logP >= lo) & (logP < hi)
        if s.sum() < 50:
            continue
        rr, sr, rmd, smd = boot_ratio(b[s], m[s], rng)
        lab = 'all' if lo == -99 and hi == 99 else (
            f"<{hi}" if lo == -99 else (f">={lo}" if hi == 99 else f"{lo}-{hi}"))
        ok, near = compat(rr, sr)
        P(f"    {lab:>11} {int(s.sum()):>7} {rms(b[s])*4.74047:>11.4g} "
          f"{rms(m[s])*4.74047:>11.4g} {rr:>9.4f}+-{sr:<7.4f} "
          f"{rmd:>9.4f}+-{smd:<7.4f}  rms: {ok} / {near}")


def main():
    t0 = time.time()
    me = os.path.relpath(os.path.abspath(__file__)).replace(os.sep, '/')
    P("dr4_wb2_look_wobble: question 5 of DR4-WB2-RATES-LOOK.md, the wobble "
      "term against a brute-force straight-line fit")
    P(f"program {me} sha256 {sha(__file__)}")
    P(f"start UTC {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}")
    g0 = {f: sha(f) for f in GUARD}
    for f, h in g0.items():
        P(f"guard input {f} sha256 {h}")
    P(f"seed {SEED}; pairs {NPAIR} x 2 slots; bootstrap {NBOOT}; "
      f"windows {W_LIST} yr; O side {W_O} yr centred {DT} yr later; "
      f"thermal e = sqrt(U) clipped at 0.99")
    P("model expression copied verbatim from calcs/stage9i_finealpha.py "
      "L311-L325 (not imported: the module runs its builder on import)")
    P("units: speeds printed in km/s (AU/yr x 4.74047)")
    P()
    checks = []

    # ---- check 1: a known linear motion is recovered ----
    tau = np.linspace(-2.83/2, 2.83/2, 2001)
    x = 3.7 + 0.123456789*tau
    sl = np.sum((tau-tau.mean())*(x-x.mean()))/np.sum((tau-tau.mean())**2)
    d1 = abs(sl/0.123456789 - 1)
    checks.append(('C1 linear motion recovered by the least-squares slope '
                   '(rel. err < 1e-9)', d1, d1 < 1e-9))

    rng = np.random.default_rng(SEED)
    S = draw(rng)
    # ---- check 2: long-period limit = analytic instantaneous velocity ----
    c = S[1]
    m = 2000
    # (a smoke run at P = 1e5 W failed this mark for thermal orbits at
    # 2.4e-6: the finite-window curvature near pericentre of e ~ 0.99 orbits,
    # a physical term of order (W/P)^2 (1-e)^-3; the check of the code is
    # therefore made at P = 1e7 W, the mark kept)
    Pl = np.full(m, 1e7*5.5)
    al = (1.0*Pl**2)**(1/3)
    for nm, ee in (('circular', np.zeros(m)), ('thermal', c['ecc'][:m])):
        bb = brute(al, Pl, ee, c['M0'][:m], c['Ph'][:m], c['Qh'][:m], 5.5, 0.0)
        iv = inst_vel(al, Pl, ee, c['M0'][:m], c['Ph'][:m], c['Qh'][:m])
        d2 = float(np.max(np.linalg.norm(bb-iv, axis=1)
                          / np.maximum(np.linalg.norm(iv, axis=1), 1e-300)))
        checks.append((f'C2 long-period limit (P = 1e7 W), {nm}: brute force = '
                       f'instantaneous projected velocity (max rel. err < 1e-6)',
                       d2, d2 < 1e-6))

    # flatten valid systems of both slots
    keys = ['q', 'logP', 'P', 'a', 'v_orb', 'wfac', 'wd', 'wdO', 'Ph', 'Qh',
            'M0', 'ecc']
    sel = {k: [] for k in keys}
    slot = []
    pair = []
    for k in (1, 2):
        v = S[k]['valid'] & (S[k]['P'] >= P_SKIP_YR)
        for kk in keys:
            sel[kk].append(S[k][kk][v])
        slot.append(np.full(v.sum(), k)); pair.append(np.where(v)[0])
    A = {k: np.concatenate(v) for k, v in sel.items()}
    slot = np.concatenate(slot); pair = np.concatenate(pair)
    nval = sum(int(S[k]['valid'].sum()) for k in (1, 2))
    nskip = sum(int((S[k]['valid'] & (S[k]['P'] < P_SKIP_YR)).sum())
                for k in (1, 2))
    N = len(A['P'])
    P(f"valid companions (model rule L315): {nval} of {2*NPAIR}; simulated "
      f"{N}; not simulated (P < {P_SKIP_YR:.4g} yr = W_max/1000) {nskip}")
    # model rms of the skipped ones, largest window kernel bound
    sk = []
    for k in (1, 2):
        v = S[k]['valid'] & (S[k]['P'] < P_SKIP_YR)
        if v.any():
            sk.append(np.abs(model_w({kk: S[k][kk][v] for kk in S[k]}, 2.83)))
    skv = np.concatenate(sk) if sk else np.zeros(1)
    P(f"  model 3D wobble of the skipped systems at W = 2.83 yr: max "
      f"{skv.max()*4.74047:.3g} km/s, rms {rms(skv)*4.74047:.3g} km/s")
    P()

    brng = np.random.default_rng(SEED + 1)
    res = {}
    for ename in ('circular', 'thermal'):
        e = np.zeros(N) if ename == 'circular' else A['ecc']
        P(f"=== {ename} inner orbits ===")
        vecS = None
        for W in W_LIST:
            bt = time.time()
            b = brute(A['a'], A['P'], e, A['M0'], A['Ph'], A['Qh'], W, 0.0)
            b *= A['wfac'][:, None]
            w = model_w(A, W)
            mv = w[:, None]*A['wd'][:, :2]
            res[(ename, W)] = (b, mv)
            if W == 2.83:
                vecS = (b, mv)
            P(f" window W = {W} yr (brute force {time.time()-bt:.0f} s)")
            table('2D speed |slope| (brute) vs |w (wd_0, wd_1)| (model, its own '
                  'direction draw)', A['logP'],
                  np.linalg.norm(b, axis=1), np.linalg.norm(mv, axis=1), brng)
            if ename == 'circular':
                iv = inst_vel(A['a'], A['P'], e, A['M0'], A['Ph'], A['Qh'])
                al = (w*4.74047/(A['wfac']*A['v_orb']))[:, None] \
                    * A['wfac'][:, None]*iv
                d = np.linalg.norm(b - al, axis=1)
                r3 = rms(np.linalg.norm(b, axis=1))/rms(np.linalg.norm(al, axis=1))
                P(f"  aligned: model kernel S(u) x the system's own projected "
                  f"velocity at mid-window: rms ratio {r3:.6f}; max |diff| "
                  f"{d.max()*4.74047:.3g} km/s; rms diff {rms(d)*4.74047:.3g} km/s")
                checks.append((f'C3 circular, W = {W}: brute force = S(u) x '
                               f'instantaneous velocity (rms ratio within 2e-3 of 1)',
                               abs(r3-1), abs(r3-1) < 2e-3))
                # 29.78 against 2 pi x 4.74047
                vr = rms(A['wfac']*A['v_orb']) / rms(
                    A['wfac']*2*np.pi*A['a']/A['P']*4.74047)
                if W == 2.83:
                    P(f"  note: model v_orb (29.78 sqrt(M/a)) / (2 pi a/P x "
                      f"4.74047) = {vr:.6f}")
        # the O side: 5.28 yr centred DT later, minus the selection side
        bt = time.time()
        bO = brute(A['a'], A['P'], e, A['M0'], A['Ph'], A['Qh'], W_O, DT)
        bO *= A['wfac'][:, None]
        wO = model_w(A, W_O)
        mO = wO[:, None]*A['wdO'][:, :2]
        bS, mS = vecS
        P(f" O side ({W_O} yr centred {DT} yr later) minus S side (2.83 yr) "
          f"(brute force {time.time()-bt:.0f} s)")
        table('2D speed of the O side (brute vs model, wd_O turned by '
              '2 pi DT/P)', A['logP'], np.linalg.norm(bO, axis=1),
              np.linalg.norm(mO, axis=1), brng)
        table('2D |O - S| difference vector', A['logP'],
              np.linalg.norm(bO - bS, axis=1), np.linalg.norm(mO - mS, axis=1),
              brng)
        cb = np.sum(bO*bS, axis=1).sum()/math.sqrt((bO*bO).sum()*(bS*bS).sum())
        cm = np.sum(mO*mS, axis=1).sum()/math.sqrt((mO*mO).sum()*(mS*mS).sum())
        P(f"  correlation of the two epochs' vectors: brute {cb:.4f}, model "
          f"{cm:.4f}")
        # pair sums (both slots active, f_c = 1), W = 2.83
        b, mv = res[(ename, 2.83)]
        nb = np.zeros((NPAIR, 2)); nm_ = np.zeros((NPAIR, 2))
        np.add.at(nb, pair, b); np.add.at(nm_, pair, mv)
        has = np.zeros(NPAIR, bool); has[pair] = True
        lp = np.full(NPAIR, 99.0)   # decade not meaningful for sums
        P(f"  pair sums of both slots (every valid companion active), "
          f"W = 2.83 yr: {int(has.sum())} pairs")
        rr, sr, rmd, smd = boot_ratio(np.linalg.norm(nb[has], axis=1),
                                      np.linalg.norm(nm_[has], axis=1), brng)
        ok, near = compat(rr, sr)
        P(f"    rms ratio {rr:.4f} +- {sr:.4f}; median ratio {rmd:.4f} +- "
          f"{smd:.4f}; rms within 2 sd: {ok} / nearest {near}")
        P()
    checks.append(('C4 Kepler residual max |E - e sinE - M| < 1e-10',
                   KEPRES[0], KEPRES[0] < 1e-10))
    g1 = {f: sha(f) for f in GUARD}
    gok = g0 == g1
    checks.append(('C5 guard inputs unchanged from start to end', 0.0 if gok
                   else 1.0, gok))
    P("checks (pass marks fixed in the program before the run):")
    for nm, val, ok in checks:
        P(f"  {'PASS' if ok else 'FAIL'}  {nm}: value {val:.3g}")
    P(f"end UTC {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}; "
      f"wall {time.time()-t0:.0f} s")
    with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(LINES) + '\n')
    if not all(ok for _, _, ok in checks):
        sys.exit(1)


if __name__ == '__main__':
    main()
