"""Stage 4QK: the read time of each model orbit drawn uniformly over its OWN
radial period (plan draft private/t3_prep/stage4qk_plan_draft.md, to be
committed as calcs/stage4qk_spec.md).

The defect. The GPU kernel (calcs/stage2b_population.py L28
`double P = sqrt(a*a*a/M);`, L51 `nsteps = n_orbits*spo +
(long long)(uphase_[i]*spo)`) reads every orbit after (n_orbits + uph)
NEWTONIAN periods from pericentre, uph uniform in [0, 1)
(stage9i_finealpha.py L296, stage9j_stdext.py L280). Under the boosted
central force with the turning points fixed by vp_c (9I L376-386, 9J
L360-370) the radial period is P_rad = P_N / r with r > 1, so the read phase
is frac((8 + uph) r): a strip of width r - 1 is read twice.

The fix. For amplitude A > 0 the kernel receives, in place of uph,
    uph' = (ceil(8 r) + uph) / r - 8 ,   r = P_N / P_rad ,
so that the read phase is frac(ceil(8 r) + uph) = uph (up to the kernel's
truncation of uph' * spo to an integer number of steps): uniform. For A = 0
the very array uph is returned (the same object), so the amplitude-0 tables
stay bit-identical.

P_rad. The force is bst(ln y) G M / r^2, y = G M / (A0_CAN r^2), bst the
table tab_a = 1 + A (TAB - 1) on the uniform grid LNY_U, read as the kernel
reads it (stage2b_population.py L93-103: below the grid tab_a[0], above it
1.0, linear in between) and as vp_c reads it (np.interp(..., right=1.0)).
The potential difference between two radii is the EXACT integral of that
piecewise-linear force (closed form per grid segment, no quadrature):
with s = ln y, R0 = sqrt(G M / A0) and b_R the value above the grid (1.0),
    Phi(r2) - Phi(r1) = b_R G M (1/r1 - 1/r2) + (G M / (2 R0)) [Jx(s1) - Jx(s2)],
    Jx(s) = - int_s^inf (bst(s') - b_R) exp(s'/2) ds'  (zero above the grid);
the radial speed squared is written with the Newtonian part factored by
(r - rp), so that no large terms cancel near the turning points.
The orbit is the one the kernel integrates: pericentre rp = a (1 - e) with
the pericentre speed vp passed to the kernel (vp_c); the apocentre ra' is
the root of vp^2 (1 - rp^2/r^2) = 2 [Phi(r) - Phi(rp)] near a (1 + e)
(Newton steps; vp_c's own 32-point quadrature of the same integral differs
from the exact one only slightly). Then
    P_rad = 2 int_0^pi dtheta / h(theta),
    r(theta) = (rp + ra')/2 - (ra' - rp)/2 cos(theta),
    h = v_r / ((ra' - rp)/2 sin(theta)),
with NQ Gauss-Legendre nodes in theta (the end singularities removed by the
substitution). Orbits with e < E_MIN are computed at e = E_MIN with a vp
consistent with the exact potential (the period changes by order e^2 there);
they are counted.
"""
import math

import numpy as np

GM = 4*np.pi**2
A0_CAN = 7.99e-7
E_MIN = 3e-4         # 2e-3 in validation run 1 (data/stage4qk_validate_run1_console.txt): the clamp itself made check b fail (2.5e-4 at e = 0.001); 3e-4 keeps A = 0 at 1e-12 for e >= 3e-4
NQ = 64          # converged to 1e-8 against 1024 nodes on the real tables (tested 2026-12-16)
CHUNK = 20000
STATS = {}


class Force:
    """the piecewise-linear boost on s = ln y: tab[0] below the grid,
    `right` above it (the kernel's 1.0), linear in between. The potential is
    split into right * (Newtonian) + an extra part from (bst - right), whose
    integral Jx is zero above the grid (no cancellation against a large
    Newtonian term near pericentre)"""

    def __init__(self, lny, tab, right=1.0):
        s = np.asarray(lny, dtype=np.float64)
        b = np.asarray(tab, dtype=np.float64)
        assert s.ndim == 1 and s.shape == b.shape and len(s) >= 2
        d = np.diff(s)
        assert np.all(d > 0)
        self.s, self.b, self.right = s, b, float(right)
        self.s0, self.s1 = float(s[0]), float(s[-1])
        self.beta = np.diff(b)/d
        bx = b - self.right
        self.bx = bx
        # Jx(s) = -int_s^inf (bst - right) exp(s'/2) ds'; at the nodes
        e0, e1 = np.exp(s[:-1]/2), np.exp(s[1:]/2)
        inc = (e1*(2*bx[1:] - 4*self.beta) - e0*(2*bx[:-1] - 4*self.beta))
        self.Jn = -np.concatenate([np.cumsum(inc[::-1])[::-1], [0.0]])

    def bst(self, s):
        return np.interp(s, self.s, self.b, right=self.right)

    def Jx(self, s):
        s = np.asarray(s, dtype=np.float64)
        out = np.zeros_like(s)
        lo, hi = s <= self.s0, s >= self.s1
        mid = ~(lo | hi)
        out[lo] = self.Jn[0] - 2*self.bx[0]*(math.exp(self.s0/2)
                                              - np.exp(s[lo]/2))
        sm = s[mid]
        k = np.searchsorted(self.s, sm, side='right') - 1
        k = np.clip(k, 0, len(self.s) - 2)
        sk, bk, be = self.s[k], self.bx[k], self.beta[k]
        out[mid] = (self.Jn[k] + np.exp(sm/2)*(2*(bk + be*(sm - sk)) - 4*be)
                    - np.exp(sk/2)*(2*bk - 4*be))
        return out


def dphi(F, K, r1, r2):
    """Phi(r2) - Phi(r1) for G M = K (broadcasting)"""
    R0 = np.sqrt(K/A0_CAN)
    return (F.right*K*(r2 - r1)/(r1*r2)
            + (K/(2*R0))*(F.Jx(2*np.log(R0/r1)) - F.Jx(2*np.log(R0/r2))))


def vr2(F, K, rp, vp, r, ra=None):
    """radial speed squared at r on the orbit launched at rp with vp
    (pericentre speed, tangential). Written from the pericentre with the
    Newtonian part factored by (r - rp); with ra given (the apocentre, a
    root of the same expression) also written from the apocentre, factored
    by (ra - r), and the two blended with the weight (ra - r)/(ra - rp) on
    the pericentre form, so that near each turning point the form that does
    not cancel there carries the value"""
    R0 = np.sqrt(K/A0_CAN)
    jr = F.Jx(2*np.log(R0/r))
    c = K/(2*R0)
    vp_ = ((r - rp)*(vp*vp*(r + rp)/(r*r) - 2*F.right*K/(r*rp))
           - 2*c*(F.Jx(2*np.log(R0/rp)) - jr))
    if ra is None:
        return vp_
    L2 = (rp*vp)**2
    va_ = ((ra - r)*(2*F.right*K/(r*ra) - L2*(r + ra)/(ra*ra*r*r))
           + 2*c*(jr - F.Jx(2*np.log(R0/ra))))
    lam = (ra - r)/(ra - rp)
    return lam*vp_ + (1 - lam)*va_


def force(F, K, r):
    return F.bst(np.log(K/(A0_CAN*r*r)))*K/(r*r)


def vp_exact(F, K, rp, ra):
    return np.sqrt(np.maximum(2*dphi(F, K, rp, ra)/(1 - (rp/ra)**2), 0))


def apo(F, K, rp, vp, ra0, nit=30):
    """root ra' of vp^2 (1 - rp^2/r^2) - 2 [Phi(r) - Phi(rp)] = 0 near ra0;
    -> (ra', ok)"""
    r = ra0.copy()
    for _ in range(nit):
        f = vr2(F, K, rp, vp, r)
        fp = 2*vp*vp*rp*rp/r**3 - 2*force(F, K, r)
        good = fp < 0
        step = np.where(good, f/np.where(good, fp, -1.0), 0.0)
        rn = r - step
        rn = np.where(rn <= rp, 0.5*(r + rp), rn)
        rel = np.abs(rn - r)/r
        r = rn
        if np.all(rel < 1e-15):
            break
    f = vr2(F, K, rp, vp, r)
    fp = 2*vp*vp*rp*rp/r**3 - 2*force(F, K, r)
    # converged: the Newton step left is below 1e-10 of r, slope negative
    ok = (fp < 0) & (r > rp) & (np.abs(f/np.where(fp < 0, fp, -1.0))
                                 < 1e-10*r)
    return r, ok


_XG, _WG = np.polynomial.legendre.leggauss(NQ)


def _hinv(F, K, rp, ra, vp, th):
    """1/h at angles th (rows = orbits); v_r^2 clipped at 0, counted"""
    c, w = 0.5*(rp + ra), 0.5*(ra - rp)
    r = c[:, None] - w[:, None]*np.cos(th)
    v2 = vr2(F, K[:, None], rp[:, None], vp[:, None], r, ra[:, None])
    neg = v2 <= 0
    h = np.sqrt(np.where(neg, np.nan, v2))/(w[:, None]*np.sin(th))
    return 1.0/h, neg


def prad(a, e, M, vp, lny, tab, right=1.0, nq=None, want_orbit=False):
    """radial period (years) of the orbits the kernel integrates;
    -> (P_rad, info dict)"""
    global _XG, _WG
    if nq is not None and nq != len(_XG):
        xg, wg = np.polynomial.legendre.leggauss(nq)
    else:
        xg, wg = _XG, _WG
    F = Force(lny, tab, right)
    a = np.asarray(a, np.float64)
    e = np.asarray(e, np.float64)
    M = np.asarray(M, np.float64)
    vp = np.asarray(vp, np.float64)
    n = len(a)
    P = np.empty(n)
    RA = np.empty(n)
    RP = np.empty(n)
    VP = np.empty(n)
    nfail = nneg = nsmall = 0
    th = 0.5*np.pi*(xg + 1)
    wt = 0.5*np.pi*wg
    for i0 in range(0, n, CHUNK):
        sl = slice(i0, min(n, i0 + CHUNK))
        aa, ee, MM, vv = a[sl], e[sl], M[sl], vp[sl]
        K = GM*MM
        small = ee < E_MIN
        ec = np.where(small, E_MIN, ee)
        rp, ra0 = aa*(1 - ec), aa*(1 + ec)
        v = vv.copy()
        if small.any():
            v[small] = vp_exact(F, K[small], rp[small], ra0[small])
        ra, ok = apo(F, K, rp, v, ra0)
        ra = np.where(small, ra0, ra)
        ok = ok | small
        bad = ~ok
        if bad.any():
            # fall back to the fixed turning points with the exact vp
            v[bad] = vp_exact(F, K[bad], rp[bad], ra0[bad])
            ra[bad] = ra0[bad]
        hi, neg = _hinv(F, K, rp, ra, v, th[None, :])
        rowneg = neg.any(axis=1)
        if rowneg.any():
            hi[neg] = 0.0
        P[sl] = 2*np.sum(wt[None, :]*hi, axis=1)
        RA[sl], RP[sl], VP[sl] = ra, rp, v
        nfail += int(bad.sum())
        nneg += int(rowneg.sum())
        nsmall += int(small.sum())
    info = dict(n=n, apo_fallback=nfail, vr2_nonpositive=nneg,
                e_clamped=nsmall)
    if want_orbit:
        info.update(rp=RP, ra=RA, vp=VP, F=F)
    return P, info


def phase_of(r_obs, vr_sign, rp, ra, vp, M, F, P, nq=NQ):
    """radial phase (time since the last pericentre over P) of a point at
    radius r_obs on the orbit (rp, ra, vp); vr_sign >= 0: outbound"""
    xg, wg = np.polynomial.legendre.leggauss(nq)
    K = GM*np.asarray(M, np.float64)
    out = np.empty(len(r_obs))
    for i0 in range(0, len(r_obs), CHUNK):
        sl = slice(i0, min(len(r_obs), i0 + CHUNK))
        rr = np.clip(r_obs[sl], rp[sl], ra[sl])
        cth = (rp[sl] + ra[sl] - 2*rr)/(ra[sl] - rp[sl])
        thr = np.arccos(np.clip(cth, -1, 1))
        th = 0.5*thr[:, None]*(xg[None, :] + 1)
        wt = 0.5*thr[:, None]*wg[None, :]
        hi, neg = _hinv(F, K[sl], rp[sl], ra[sl], vp[sl], th)
        hi[neg] = 0.0
        t = np.sum(wt*hi, axis=1)
        f = t/P[sl]
        out[sl] = np.where(vr_sign[sl] >= 0, f, 1.0 - f)
    return np.mod(out, 1.0)


def read_uph(a, e, M, uph, vp, lny, tab_a, al, n_orbits=8, label=''):
    """the read-time argument for the kernel: uph itself at A = 0; else
    (ceil(n r) + uph)/r - n with r = P_N / P_rad"""
    if al == 0.0:
        STATS[label] = dict(al=0.0, unchanged=True)
        print(f"stage4qk_phase [{label}] amplitude 0: read time unchanged "
              f"(the same array)", flush=True)
        return uph
    a = np.asarray(a, np.float64)
    M = np.asarray(M, np.float64)
    PN = np.sqrt(a*a*a/M)
    Pr, info = prad(a, e, M, vp, lny, tab_a)
    r = PN/Pr
    assert np.all(np.isfinite(r)) and np.all(r > 0.5) and np.all(r < 2.0), \
        'stage4qk_phase: period ratio out of range'
    k = np.ceil(n_orbits*r)
    u2 = (k + np.asarray(uph, np.float64))/r - n_orbits
    assert np.all(u2 >= 0) and np.all(u2 < 2.0 + 1e-9), \
        'stage4qk_phase: read time out of range'
    q = np.percentile(r, [0, 50, 100])
    STATS[label] = dict(al=al, r=q, **info)
    print(f"stage4qk_phase [{label}] amplitude {al:g}: r = P_N/P_rad min "
          f"{q[0]:.6f} median {q[1]:.6f} max {q[2]:.6f}; median 8(r-1) "
          f"{8*(q[1]-1):.4f}; mean read time {np.mean(u2)+n_orbits:.4f} "
          f"Newtonian periods (old {np.mean(uph)+n_orbits:.4f}); apocentre "
          f"fallbacks {info['apo_fallback']}, nonpositive v_r^2 rows "
          f"{info['vr2_nonpositive']}, e clamped {info['e_clamped']} of "
          f"{info['n']}", flush=True)
    return u2
