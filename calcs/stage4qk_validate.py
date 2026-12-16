"""Stage 4QK, validation of the new piece (calcs/stage4qk_phase.py) BEFORE any
fit. Output data/stage4qk_validate.txt (refuses to overwrite). EDR3 is not
read; no fit; no DR4 file. GPU: part c only, 6 kernel calls of 20,000 orbits.

THRESHOLDS (written before the first run, 2026-12-16):
 a. A = 0 (tab = 1): |r - 1| <= 1e-10 for every orbit of population 31
    (500,000 orbits, eta 1.05, weight 0.15; vp from vp_c, the fit's own
    formula copied verbatim). Constant boost F (tab = F, and F also above the
    grid, so that the orbit is Keplerian with G M F everywhere; vp then from
    the exact potential, since vp_c's right=1.0 would not be a constant
    boost) for F = 1.2 and 1.5: |r - sqrt(F)| <= 1e-6 for every orbit.
 b. 200 orbits, e from 0.001 to 0.995 (half of them in the radial component
    0.95-0.995 of the fit's mixture), semimajor axis 150 AU to 60 kAU
    (log-uniform), total mass 0.6-2.4: P_rad of the quadrature against a
    direct CPU integration of the radial motion r'' = L^2/r^3 - bst K/r^2
    (scipy DOP853, rtol 1e-12, atol 1e-12 r_p; bst by np.interp with
    right=1.0 as in vp_c; launched at rp with vp from vp_c; period = time
    of the first return to pericentre, by the sign change of r' from - to
    +), at A = 0.3, 0.6, 1.0, both laws: max relative difference < 1e-4.
 c. GPU kernel (calcs/stage2b_population.py, exec'd as the fit scripts do),
    the first 20,000 orbits of population 31 (the first draws of build_pop
    copied verbatim; eta 1.05, weight 0.15), simple law, A = 0.3, 0.6, 1.0,
    8 orbits, 2500 steps per period, mode 5, the fit's a0 and table. The
    radial phase at the read is computed from the kernel's output (radius,
    sign of the radial velocity) by the quadrature (time since pericentre
    over P_rad).
    OLD read time (uph): PASS if (i) the measured phase equals the
      predicted frac((8 + floor(2500 uph)/2500) r) within 0.01 (circular
      distance) for at least 99 per cent of the orbits, and (ii) the share
      of reads inside the orbit's own twice-read strip [frac(8 r),
      frac(8 r) + r - 1) (mod 1) lies within 0.01 of the predicted mean
      of 2 (r - 1)/r and exceeds the uniform expectation, the mean of
      (r - 1), by at least 0.02.
    NEW read time (uph'): PASS if the Kolmogorov-Smirnov p against a
      uniform phase is above 0.01 AND the share within 0.1 of pericentre
      (phase < 0.1 or > 0.9) is 0.200 +- 0.010, at each A. Printed beside:
      the same statistics for the old read time, the own-strip share, the
      per-orbit agreement with the requested phase uph.
 d. (information, no line) the full population 31 at A = 0.3, 0.6, 1.0,
    1.2, both laws: time of read_uph, fallbacks, e clamped, r range;
    vp_c against the exact vp; the apocentre found against a (1 + e).

RUN 1 (2026-12-16 22:52 UTC, console kept as
data/stage4qk_validate_run1_console.txt; stopped by hand during part c to
keep the GPU test under the two minutes allowed, so no output file): a PASS
(6.8e-11, 7.5e-11, 6.0e-11); b FAIL (2.46e-4 > 1e-4, every case at the one
orbit with e = 0.001, which the module then computed at its clamp E_MIN =
2e-3); c at A = 0.3: old FAIL as written (the per-orbit agreement 1.0000 and
the strip share 0.0225 against 0.0241 predicted pass, but the excess over
uniform is 0.0098 < 0.02: most orbits of population 31 are at small
separations where r is close to 1), new PASS (KS p 0.939, pericentre share
0.1988). After run 1, E_MIN was lowered to 3e-4 in calcs/stage4qk_phase.py;
the thresholds above are unchanged. RUN 2 (S4QK_NO_GPU=1): parts a, b, d
only, the GPU allowance having been spent in run 1.

Run from the repository root:  py -X utf8 calcs/stage4qk_validate.py
"""
import datetime
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
os.chdir(ROOT)
import stage4qk_phase as S  # noqa: E402

OUTP = os.path.join(ROOT, 'data', 'stage4qk_validate.txt')
L_ = []
VERD = []


def P(s=''):
    print(s, flush=True)
    L_.append(s)


def verdict(name, ok, txt):
    VERD.append((name, bool(ok)))
    P(f"{name}: {'PASS' if ok else 'FAIL'} ({txt})")


# ---- verbatim from calcs/stage9i_finealpha.py (L135, L137-143, L289-303,
# L367-386); N = 500_000 (L255)
GM = 4*np.pi**2; A0_CAN = 7.99e-7


def load_tab(path):
    t = np.load(path); y, b = t[0][::-1], t[1][::-1]
    lny = np.log(y); lny_u = np.linspace(lny[0], lny[-1], 512)
    return lny_u, np.interp(lny_u, lny, b)


LNY_U, TAB_S = load_tab('data/efe_boost_simple_g1p2.npy')
_,     TAB_B = load_tab('data/efe_boost_be_g1p2.npy')
LNY0, DLNY = LNY_U[0], LNY_U[1]-LNY_U[0]
N = 500_000


def build_pop_head(seed):
    """the draws of build_pop up to u_mix, in its order (no other draw comes
    between them there)"""
    rng = np.random.default_rng(seed)
    p = {}
    u = rng.random(N); lo, hi, g = 0.15, 60.0, -0.6
    p['a_s']  = ((lo**g+u*(hi**g-lo**g))**(1/g))*1e3
    p['u_e']  = rng.random(N)
    p['psi0'] = rng.random(N)*2*np.pi
    nrm = rng.normal(size=(N,3)); nrm /= np.linalg.norm(nrm,axis=1,keepdims=True)
    p['f_ip'] = np.sqrt(np.clip(1-nrm[:,0]**2,0,1))
    p['M_s']  = 0.6+1.8*rng.random(N)
    p['uph']  = rng.random(N)
    los = rng.normal(size=(N,3)); los /= np.linalg.norm(los,axis=1,keepdims=True)
    p['los'] = los
    p['u_mix'] = rng.random(N)
    return p


def e_of_x(p, eta, wr):
    al = np.interp(np.log10(p['a_s']), np.log10([100,500,1000,50000]),
                   [0.6, 1.0, eta, eta])
    e_pow = 0.95*p['u_e']**(1/(1+al))
    # amendment-1 standard: BIT-VERBATIM marginal expression
    erf = 0.95
    e_rad = erf+(0.995-erf)*p['u_e']
    return np.where(p['u_mix'] < wr, e_rad, e_pow)


def vp_c(p, e_s, tab_a):
    a_s, M_s = p['a_s'], p['M_s']
    rp, ra = a_s*(1-e_s), a_s*(1+e_s)
    xg, wg = np.polynomial.legendre.leggauss(32)
    lo_, hi_ = np.log(rp), np.log(ra)
    lr = 0.5*(hi_-lo_)[:,None]*xg[None,:] + 0.5*(hi_+lo_)[:,None]
    r = np.exp(lr)
    gN = GM*M_s[:,None]/r**2
    bst = np.interp(np.log(gN/A0_CAN), LNY_U, tab_a, right=1.0)
    dPhi = np.sum(wg[None,:]*bst*gN*r, axis=1)*0.5*(hi_-lo_)
    return np.sqrt(np.maximum(2*dPhi/(1-(rp/ra)**2), 0))
# ---- end of the verbatim copies


def sub(p, n):
    return {k: v[:n] for k, v in p.items()}


def part_a(p, e):
    P('')
    P('==== a. r at A = 0 and at a constant boost')
    one = np.ones(512)
    vp = vp_c(p, e, one)
    t0 = time.time()
    Pr, info = S.prad(p['a_s'], e, p['M_s'], vp, LNY_U, one)
    r = np.sqrt(p['a_s']**3/p['M_s'])/Pr
    d = np.abs(r - 1)
    P(f"  A = 0, {N} orbits ({time.time()-t0:.1f} s): max |r - 1| {d.max():.3e} "
      f"(e there {e[d.argmax()]:.6f}, a {p['a_s'][d.argmax()]:.1f}); 99.9 pct "
      f"{np.percentile(d, 99.9):.3e}; {info}")
    verdict('a0', d.max() <= 1e-10, f'max |r - 1| {d.max():.3e}, bar 1e-10')
    for F in (1.2, 1.5):
        tab = np.full(512, F)
        Fo = S.Force(LNY_U, tab, right=F)
        K = GM*p['M_s']
        vp = S.vp_exact(Fo, K, p['a_s']*(1-np.maximum(e, S.E_MIN)),
                        p['a_s']*(1+np.maximum(e, S.E_MIN)))
        Pr, info = S.prad(p['a_s'], e, p['M_s'], vp, LNY_U, tab, right=F)
        r = np.sqrt(p['a_s']**3/p['M_s'])/Pr
        d = np.abs(r - math.sqrt(F))
        P(f"  F = {F}: max |r - sqrt(F)| {d.max():.3e}; {info}")
        verdict(f'aF{F}', d.max() <= 1e-6, f'max |r - sqrt F| {d.max():.3e}, bar 1e-6')


def direct_period(a, e, M, vp, tab):
    from scipy.integrate import solve_ivp
    K = GM*M
    rp = a*(1-e)
    L = rp*vp

    def rhs(t, y):
        r = y[0]
        g = np.interp(np.log(K/(r*r)/A0_CAN), LNY_U, tab, right=1.0)*K/(r*r)
        return [y[1], L*L/r**3 - g]

    def ev(t, y):
        return y[1]
    ev.direction = 1
    ev.terminal = True
    PN = math.sqrt(a**3/M)
    # leave pericentre first: start the event search after a tiny time
    t1 = 1e-6*PN
    s0 = solve_ivp(rhs, (0, t1), [rp, 0.0], method='DOP853', rtol=1e-12,
                   atol=[1e-12*rp, 1e-12*vp])
    y1 = s0.y[:, -1]
    sol = solve_ivp(rhs, (t1, 3*PN), y1, method='DOP853', rtol=1e-12,
                    atol=[1e-12*rp, 1e-12*vp], events=ev)
    if len(sol.t_events[0]) == 0:
        return float('nan')
    return float(sol.t_events[0][0])


def part_b():
    P('')
    P('==== b. quadrature against a direct CPU integration of the radial motion, 200 orbits')
    rng = np.random.default_rng(4161)
    n = 200
    a = np.exp(rng.uniform(np.log(150.0), np.log(60000.0), n))
    e = np.concatenate([np.exp(rng.uniform(np.log(1e-3), np.log(0.95), n//2)),
                        rng.uniform(0.95, 0.995, n - n//2)])
    e[0], e[1], e[2] = 1e-3, 0.995, 0.5
    M = 0.6 + 1.8*rng.random(n)
    p = dict(a_s=a, M_s=M)
    worst = 0.0
    for law, TAB in (('simple', TAB_S), ('BE', TAB_B)):
        for A in (0.3, 0.6, 1.0):
            tab = 1.0 + A*(TAB - 1.0)
            vp = vp_c(p, e, tab)
            t0 = time.time()
            Pq, info = S.prad(a, e, M, vp, LNY_U, tab)
            Pd = np.array([direct_period(a[i], e[i], M[i], vp[i], tab)
                           for i in range(n)])
            d = np.abs(Pq/Pd - 1)
            nn = int(np.isnan(d).sum())
            dm = float(np.nanmax(d)) if nn < n else float('nan')
            worst = max(worst, dm) if nn == 0 else float('nan')
            PN = np.sqrt(a**3/M)
            P(f"  [{law} A {A}] max rel diff {dm:.3e} (e {e[np.nanargmax(d)]:.4f}, a "
              f"{a[np.nanargmax(d)]:.0f}); median {np.nanmedian(d):.2e}; no period "
              f"found {nn}; r range {np.min(PN/Pq):.5f}-{np.max(PN/Pq):.5f}; {info}; "
              f"{time.time()-t0:.0f} s")
    verdict('b', np.isfinite(worst) and worst < 1e-4,
            f'largest relative difference over the six cases {worst:.3e}, bar 1e-4')


def kernel():
    src = open('calcs/stage2b_population.py').read()
    ns = {}
    exec(src.split('# ---------- validation')[0], ns)
    return ns['run']


def circ(x, y):
    d = np.mod(x - y, 1.0)
    return np.minimum(d, 1 - d)


def part_c(p, e):
    from scipy.stats import kstest
    P('')
    P('==== c. the GPU kernel: radial phase at the read, old and new read time '
      '(population 31, first 20,000 orbits, simple law)')
    run = kernel()
    n = 20000
    q = sub(p, n)
    eq = e[:n]
    for A in (0.3, 0.6, 1.0):
        tab = 1.0 + A*(TAB_S - 1.0)
        vp = vp_c(q, eq, tab)
        Pr, info = S.prad(q['a_s'], eq, q['M_s'], vp, LNY_U, tab, want_orbit=True)
        r = np.sqrt(q['a_s']**3/q['M_s'])/Pr
        u_new = S.read_uph(q['a_s'], eq, q['M_s'], q['uph'], vp, LNY_U, tab, A,
                           label=f'validate c A {A}')
        res = {}
        for lab, u in (('old', q['uph']), ('new', u_new)):
            t0 = time.time()
            o = run(q['a_s'], eq, q['psi0'], q['f_ip'], q['M_s'], u, 8, 2500, 5,
                    a0=A0_CAN, tab=tab, lny0=LNY0, dlny=DLNY, vp=vp)
            dt = time.time() - t0
            ro = np.hypot(o[:, 0], o[:, 1])
            sg = o[:, 0]*o[:, 2] + o[:, 1]*o[:, 3]
            ph = S.phase_of(ro, sg, info['rp'], info['ra'], info['vp'],
                            q['M_s'], info['F'], Pr)
            uq = np.floor(u*2500)/2500
            pred = np.mod((8 + uq)*r, 1.0)
            agree = float(np.mean(circ(ph, pred) < 0.01))
            st0 = np.mod(8*r, 1.0)
            instrip = np.mod(ph - st0, 1.0) < (r - 1)
            peri = float(np.mean((ph < 0.1) | (ph > 0.9)))
            ks = kstest(ph, 'uniform')
            rmax_rel = np.median(np.abs(o[:, 6]/info['ra'] - 1))
            res[lab] = dict(agree=agree, strip=float(np.mean(instrip)),
                            peri=peri, ksp=float(ks.pvalue), ksd=float(ks.statistic))
            P(f"  A {A} {lab}: kernel {dt:.1f} s; phase = predicted frac((8+uph)r) "
              f"within 0.01 for {agree:.4f}; own-strip share {res[lab]['strip']:.4f} "
              f"(uniform mean(r-1) {np.mean(r-1):.4f}, twice-read 2(r-1)/r "
              f"{np.mean(2*(r-1)/r):.4f}); within 0.1 of pericentre {peri:.4f}; KS D "
              f"{ks.statistic:.4f} p {ks.pvalue:.3g}; median |rmax/ra' - 1| {rmax_rel:.2e}")
            hist = np.histogram(ph, bins=10, range=(0, 1))[0]/n
            P(f"      phase deciles: {' '.join(f'{h:.4f}' for h in hist)}")
        o_, n_ = res['old'], res['new']
        ok_old = (o_['agree'] >= 0.99
                  and abs(o_['strip'] - np.mean(2*(r-1)/r)) <= 0.01
                  and o_['strip'] - np.mean(r-1) >= 0.02)
        verdict(f'c-old A {A}', ok_old,
                f"non-uniform as predicted: agreement {o_['agree']:.4f} (bar 0.99), "
                f"strip {o_['strip']:.4f} vs predicted {np.mean(2*(r-1)/r):.4f} "
                f"(bar 0.01) and uniform {np.mean(r-1):.4f} (excess bar 0.02)")
        ok_new = n_['ksp'] > 0.01 and abs(n_['peri'] - 0.200) <= 0.010
        verdict(f'c-new A {A}', ok_new,
                f"uniform: KS p {n_['ksp']:.3g} (bar 0.01), within 0.1 of pericentre "
                f"{n_['peri']:.4f} (bar 0.200 +- 0.010); old for comparison KS p "
                f"{o_['ksp']:.3g}, pericentre share {o_['peri']:.4f}")


def part_d(p, e):
    P('')
    P('==== d. (information) full population 31: time, fallbacks, range; vp_c '
      'against the exact vp; apocentre found against a (1 + e)')
    for law, TAB in (('simple', TAB_S), ('BE', TAB_B)):
        for A in (0.3, 0.6, 1.0, 1.2):
            tab = 1.0 + A*(TAB - 1.0)
            vp = vp_c(p, e, tab)
            t0 = time.time()
            Pr, info = S.prad(p['a_s'], e, p['M_s'], vp, LNY_U, tab, want_orbit=True)
            dt = time.time() - t0
            r = np.sqrt(p['a_s']**3/p['M_s'])/Pr
            Fo = info['F']
            ee = np.maximum(e, S.E_MIN)
            vx = S.vp_exact(Fo, GM*p['M_s'], p['a_s']*(1-ee), p['a_s']*(1+ee))
            dv = np.abs(vp/vx - 1)
            dra = np.abs(info['ra']/(p['a_s']*(1+ee)) - 1)
            P(f"  [{law} A {A}] {dt:.1f} s; r min {r.min():.6f} median {np.median(r):.6f} "
              f"max {r.max():.6f}; share with 8(r-1) > 0.05: {np.mean(8*(r-1) > 0.05):.3f}; "
              f"apocentre fallbacks {info['apo_fallback']}, nonpositive v_r^2 rows "
              f"{info['vr2_nonpositive']}, e clamped {info['e_clamped']}; |vp_c/vp_exact - 1| "
              f"max {dv.max():.2e} median {np.median(dv):.2e}; |ra'/a(1+e) - 1| max "
              f"{dra.max():.2e}")


def main():
    if os.path.exists(OUTP):
        raise SystemExit('output exists: ' + OUTP)
    P('STAGE 4QK, validation of the read time over the orbit\'s own radial period '
      '(calcs/stage4qk_phase.py). Script calcs/stage4qk_validate.py, run '
      + datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')
      + '. Thresholds in the script header, written before the run. No fit; no EDR3 '
      'or DR4 table; moves no credence.')
    p = build_pop_head(31)
    e = e_of_x(p, 1.05, 0.15)
    P(f"population 31 head rebuilt: a {p['a_s'].min():.1f}-{p['a_s'].max():.1f} AU, "
      f"radial share {np.mean(p['u_mix'] < 0.15):.4f}, e max {e.max():.4f}")
    part_a(p, e)
    part_b()
    if os.environ.get('S4QK_NO_GPU', '') == '1':
        P('')
        P('==== c. NOT RUN in this run (S4QK_NO_GPU=1; see run 1 in the script header)')
    else:
        part_c(p, e)
    part_d(p, e)
    P('')
    P('OVERALL: ' + ('PASS' if all(v for _, v in VERD) else 'FAIL') + ' ('
      + ', '.join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in VERD) + ')')
    with open(OUTP, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(L_) + '\n')


if __name__ == '__main__':
    main()
