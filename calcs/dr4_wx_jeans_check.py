"""Projected Jeans identity for bound Kepler pairs: check of Q = lam<u_par^2> + mu<u_perp^2> = 1.
u = v*sqrt(s/GM) with s the projected separation; GM = 1.  Plain numpy, CPU, fixed seeds.
nu(r) ~ r^-gamma, p(a) ~ a^-alpha, N(s) ~ s^-alpha, gamma = alpha + 2.
lam = (alpha+3)(alpha+1)/((alpha+2)k), mu = (alpha+3)/((alpha+2)k), k = I(alpha+1)/I(alpha),
I(p) = integral_0^pi sin^p.
"""
import time
import numpy as np
from scipy.special import gammaln
from scipy.optimize import brentq

T0 = time.time()
def I(p): return np.sqrt(np.pi)*np.exp(gammaln((p+1)/2)-gammaln(p/2+1))
def kfac(al): return I(al+1)/I(al)
def coef(al):
    mu = (al+3)/((al+2)*kfac(al))
    return (al+1)*mu, mu
def head(t): print(f"\n=== {t}   [{time.time()-T0:.0f} s]", flush=True)

def e_circ(n, r): return np.zeros(n)
def e_unif(n, r): return r.random(n)
def e_therm(n, r): return np.sqrt(r.random(n))
def e_25(n, r): return r.random(n)**(1/3.5)
def e_09(n, r): return np.full(n, .9)
def e_099(n, r): return np.full(n, .99)
def e_two(n, r):
    e = np.sqrt(r.random(n)); m = r.random(n) < .1
    e[m] = r.uniform(.95, .995, m.sum()); return e
FORMS = {"circular": e_circ, "uniform": e_unif, "thermal": e_therm, "e^2.5": e_25,
         "e=0.9": e_09, "e=0.99": e_099, "thermal+10%": e_two}
# forms never used to choose a statistic (hold-out)
def e_06(n, r): return np.full(n, .6)
def e_05(n, r): return r.random(n)**(1/1.5)
def e_mix(n, r):
    e = r.random(n); m = r.random(n) < .2; e[m] = r.uniform(.95, .995, m.sum()); return e
def e_low(n, r): return .5*np.sqrt(r.random(n))
HOLD = {"e=0.6": e_06, "e^0.5": e_05, "uniform+20%": e_mix, "thermal to 0.5": e_low}

MAXRES = 0.
def kepler(M, e):
    """E - e sin E = M, Newton with a bracket, M in [0, 2pi)."""
    global MAXRES
    sg = M > np.pi
    m = np.where(sg, 2*np.pi-M, M)
    lo = m.copy(); hi = np.minimum(m+e, np.pi)
    E = np.minimum(m+.85*e, hi)
    for _ in range(40):
        f = E-e*np.sin(E)-m
        res = np.abs(f).max()
        if res < 1e-12: break
        hi = np.where(f > 0, E, hi); lo = np.where(f <= 0, E, lo)
        En = E-f/(1-e*np.cos(E)+1e-300)
        E = np.where((En < lo) | (En > hi), .5*(lo+hi), En)
    MAXRES = max(MAXRES, res)
    return np.where(sg, 2*np.pi-E, E)

def powerlaw(n, al, lo, hi, r):
    x = r.random(n)
    if abs(al-1) < 1e-9: return lo*(hi/lo)**x
    q = 1-al
    return (lo**q+x*(hi**q-lo**q))**(1/q)
def broken(n, a1, a2, ab, lo, hi, r):
    f = lambda al, l, h: np.log(h/l) if abs(al-1) < 1e-9 else (h**(1-al)-l**(1-al))/(1-al)
    w1 = f(a1, lo, ab)*ab**a1; w2 = f(a2, ab, hi)*ab**a2
    m = r.random(n) < w1/(w1+w2)
    a = np.empty(n)
    a[m] = powerlaw(m.sum(), a1, lo, ab, r); a[~m] = powerlaw((~m).sum(), a2, ab, hi, r)
    return a

def project(a, e, E, r):
    ce, se = np.cos(E), np.sin(E); b = np.sqrt(1-e*e)
    x, y = a*(ce-e), a*b*se
    d = np.sqrt(1/a)/(1-e*ce)
    return orient(x, y, -d*se, d*b*ce, r)
def orient(x, y, vx, vy, r):
    n = len(x); w = r.random(n)*2*np.pi; ci = r.uniform(-1, 1, n)
    c, s_ = np.cos(w), np.sin(w)
    X, Y = x*c-y*s_, (x*s_+y*c)*ci
    VX, VY = vx*c-vy*s_, (vx*s_+vy*c)*ci
    s = np.hypot(X, Y)
    f = 1/np.sqrt(s)                    # sqrt(s)/s
    return s, (VX*X+VY*Y)*f, (VY*X-VX*Y)*f

def sim(n, afun, efun, wins, seed, chunk=1_000_000):
    """afun(n,rng)->a ; efun(n,rng) or efun(n,rng,a). Returns per window (s,u_par,u_perp)."""
    r = np.random.default_rng(seed); out = [[] for _ in wins]
    for _ in range(n//chunk):
        a = afun(chunk, r)
        e = efun(chunk, r, a) if getattr(efun, "needs_a", False) else efun(chunk, r)
        s, p, t = project(a, e, kepler(r.random(chunk)*2*np.pi, e), r)
        for j, (l, h) in enumerate(wins):
            m = (s >= l) & (s < h); out[j].append((s[m], p[m], t[m]))
    return [tuple(np.concatenate(c) for c in zip(*o)) for o in out]

def Q(p, t, al, sig=0., ex=0.):
    l, m = coef(al); x = l*p*p+m*t*t
    return x.mean()-(l+m)*sig*sig*(1+ex), x.std()/np.sqrt(len(x))
def medv(p, t): return np.median(np.hypot(p, t))
def alpha_loc(s, lo, hi):
    ml = np.log(s/lo).mean(); L = np.log(hi/lo)
    f = lambda q: (L/2 if abs(q) < 1e-7 else L/(1-np.exp(-q*L))-1/q)-ml    # density e^{q x}, q=1-alpha
    return 1-brentq(f, -30, 30)
def spread(v): v = np.asarray(v); return 100*(v.max()-v.min())/v.mean()

# ---------------------------------------------------------------- 1
head("1. COEFFICIENTS")
print(" alpha gamma      k     lambda      mu   lam+mu  dlnQ/dalpha at fixed moments (circ, thermal, radial)")
def PT(al, A):                          # A=<v_r^2>r/GM ; B from Jeans
    g = al+2; B = 1-(g-1)*A; k = kfac(al)
    return k*(A*g/(g+1)+B/(2*(g+1))), k*B/2
def dlnq(al, A):
    P, T = PT(al, A); h = 1e-4
    q = lambda x: coef(x)[0]*P+coef(x)[1]*T
    return (q(al+h)-q(al-h))/(2*h)
for al in (1., 1.3, 1.5, 1.6, 2.):
    l, m = coef(al)
    print(f"  {al:.1f}   {al+2:.1f}  {kfac(al):.6f} {l:.6f} {m:.6f} {l+m:.6f}   "
          + " ".join(f"{dlnq(al,A):+.3f}" for A in (0, 1/(al+3), 1/(al+1))))

# ---------------------------------------------------------------- 2
head("2. MONTE CARLO, a in [0.3, 3000] (4 decades), window s in [1,3]; 2e7 orbits per case")
print("(largest r of the smallest orbit is 0.6 < 1; upper end is 1000 x the window's top)")
print(" alpha form          pairs      Q       se     (Q-1)%  <u_par^2> <u_perp^2>  median u | scale-free check Q, se")
W = [(1., 3.)]; KEEP = {}; fail = 0
for ia, al in enumerate((1., 1.5, 2.)):
    meds = []
    for jf, (nm, ef) in enumerate(FORMS.items()):
        (s, p, t), = sim(20_000_000, lambda n, r: powerlaw(n, al, .3, 3000., r), ef, W, 1000+100*ia+jf)
        q, se = Q(p, t, al); md = medv(p, t); meds.append(md); fail += abs(q-1) > .005
        # infinite power law: a=1 orbits, weight s1^(alpha-1)
        r = np.random.default_rng(5000+100*ia+jf); e = ef(2_000_000, r)
        s1, p1, t1 = project(np.ones(2_000_000), e, kepler(r.random(2_000_000)*2*np.pi, e), r)
        l, m = coef(al); w = s1**(al-1); x = l*p1**2+m*t1**2; qq = (w*x).sum()/w.sum()
        sq = np.sqrt((w*w*(x-qq)**2).sum())/w.sum()
        print(f"  {al:.1f}  {nm:12s} {len(s):8d} {q:.5f} {se:.5f} {100*(q-1):+.3f}   {(p*p).mean():.4f}    {(t*t).mean():.4f}    {md:.4f}  | {qq:.5f} {sq:.5f}", flush=True)
        if al < 1.9: KEEP[al, nm] = (s, p, t)
    print(f"        spread of the median u over the seven forms: {spread(meds):.1f} %")
print(f"PASS MARK |Q-1|<0.5% in every case: {'PASS' if not fail else 'FAIL'} ({fail} of 21 outside); largest Kepler residual {MAXRES:.1e}")
for al in (1., 1.5):
    for jf, (nm, ef) in enumerate(HOLD.items()):
        KEEP[al, nm], = sim(8_000_000, lambda n, r: powerlaw(n, al, .3, 3000., r), ef, W, 7000+int(100*al)+jf)

# ---------------------------------------------------------------- 3i
head("3(i). BREAK in p(a), slope change 0.5 at 3 x sqrt(3) = 5.196 (3 x window centre); window [1,3]; 1e7 orbits")
print(" a1->a2     form         alpha_local  Q(local)-1 %   Q(inner slope)-1 %   se %")
for ib, (a1, a2) in enumerate(((1., 1.5), (1.5, 2.), (1.5, 1.))):
    for jf, nm in enumerate(("circular", "thermal", "thermal+10%", "e=0.99")):
        (s, p, t), = sim(10_000_000, lambda n, r: broken(n, a1, a2, 5.196, .3, 3000., r), FORMS[nm], W, 9000+10*ib+jf)
        al = alpha_loc(s, 1, 3); q, se = Q(p, t, al)
        print(f" {a1}->{a2}  {nm:12s}  {al:.3f}      {100*(q-1):+.2f}          {100*(Q(p,t,a1)[0]-1):+.2f}            {100*se:.2f}", flush=True)

# ---------------------------------------------------------------- 3ii
head("3(ii). f(e) DEPENDS ON a: thermal + 10% in [0.95,0.995] only for a<6; a in [0.2,2e4]; 3e7 orbits")
def e_dep(n, r, a):
    e = np.sqrt(r.random(n)); m = (r.random(n) < .1) & (a < 6)
    e[m] = r.uniform(.95, .995, m.sum()); return e
e_dep.needs_a = True
W3 = [(.5, 2.), (2., 6.), (6., 20.)]
for al in (1., 1.5):
    for nm, ef in (("thermal, no extra", e_therm), ("extra for a<6", e_dep)):
        o = sim(30_000_000, lambda n, r: powerlaw(n, al, .2, 2e4, r), ef, W3, 11000+int(10*al)+(ef is e_dep))
        qs = [Q(p, t, al) for s, p, t in o]; ql = [Q(p, t, alpha_loc(s, *w))[0] for (s, p, t), w in zip(o, W3)]
        md = [medv(p, t) for s, p, t in o]
        print(f" alpha {al} {nm:18s} Q: "+" ".join(f"{q:.4f}({se:.4f})" for q, se in qs)
              + f" | 6-20/0.5-2 {qs[2][0]/qs[0][0]:.4f}  6-20/2-6 {qs[2][0]/qs[1][0]:.4f}  2-6/0.5-2 {qs[1][0]/qs[0][0]:.4f}")
        print("        with the local slope "+" ".join(f"{x:.4f}" for x in ql)+f" | wide/close {ql[2]/ql[0]:.4f}"
              + f" || median u ratio 6-20/0.5-2 {md[2]/md[0]:.4f}, 2-6/0.5-2 {md[1]/md[0]:.4f}", flush=True)

# ---------------------------------------------------------------- 3iii
head("3(iii). NOISE per component (rms in circular speeds), subtracted variance wrong by +10/-10 %")
rg = np.random.default_rng(12345)
for al in (1., 1.5):
    s, p, t = KEEP[al, "thermal"]
    for sg in (.1, .2, .3):
        pn, tn = p+sg*rg.standard_normal(len(p)), t+sg*rg.standard_normal(len(p))
        print(f" alpha {al} rms {sg}: Q-1 % exact {100*(Q(pn,tn,al,sg)[0]-1):+.2f}, +10% {100*(Q(pn,tn,al,sg,.1)[0]-1):+.2f}, -10% {100*(Q(pn,tn,al,sg,-.1)[0]-1):+.2f}"
              f", not subtracted {100*(Q(pn,tn,al)[0]-1):+.1f}   (analytic 10% term {10*sum(coef(al))*sg*sg:.2f}; se {100*Q(pn,tn,al)[1]:.2f})")

# ---------------------------------------------------------------- 3iv
head("3(iv). HEAVY TAIL and TRIMMING")
print("Bound pairs obey u <= sqrt(2) = 1.414; largest noise-free u in the samples: "
      + f"{max(np.hypot(p,t).max() for (a,n),(s,p,t) in KEEP.items()):.5f}. A trim at 1.5 or 2.0 therefore removes nothing without noise.")
def noisy(p, t, sg, tail, rng):
    n = len(p); p = p+sg*rng.standard_normal(n); t = t+sg*rng.standard_normal(n)
    if tail:
        m = rng.random(n) < .05; k = m.sum()
        p[m] += tail*rng.standard_normal(k); t[m] += tail*rng.standard_normal(k)
    return p, t
def Qtrim(p, t, al, sg, cut):
    if cut is None: return Q(p, t, al, sg)
    m = np.hypot(p, t) < cut; return Q(p[m], t[m], al, sg)
CUTS = (None, 1.0, 1.2, 1.5, 2.0); names = list(FORMS)
print("tail A: 5% of pairs, 3D rms 0.5 (0.289 per component); tail B: 0.5 per component")
for al in (1., 1.5):
    print(f" alpha {al}, thermal: Q-1 in % by cut {CUTS}")
    for sg in (0., .15, .25):
        for lab, tl in (("no tail", 0), ("tail A", .5/np.sqrt(3)), ("tail B", .5)):
            r = np.random.default_rng(222); s, p, t = KEEP[al, "thermal"]; pn, tn = noisy(p, t, sg, tl, r)
            print(f"   noise {sg:4.2f} {lab:8s} "+" ".join(f"{100*(Qtrim(pn,tn,al,sg,c)[0]-1):+7.2f}" for c in CUTS))
    print("  spread over the seven forms (max-min, %), and Q-1 by form, no tail")
    for sg in (0., .15, .25):
        for c in CUTS:
            v = []
            for i, nm in enumerate(names):
                s, p, t = KEEP[al, nm]; pn, tn = noisy(p, t, sg, 0, np.random.default_rng(300+i)); v.append(Qtrim(pn, tn, al, sg, c)[0])
            print(f"   noise {sg:4.2f} cut {str(c):4s} spread {spread(v):6.2f}   "+" ".join(f"{n}:{100*(x-1):+.2f}" for n, x in zip(names, v)), flush=True)
    s, p, t = KEEP[al, "thermal"]; f = np.sqrt(1.1)
    print("  response of trimmed Q to GM x1.10 (thermal, true value +10): "+"; ".join(
        f"noise {sg} cut {c}: {100*(Qtrim(*noisy(p*f,t*f,sg,0,np.random.default_rng(5)),al,sg,c)[0]/Qtrim(*noisy(p,t,sg,0,np.random.default_rng(5)),al,sg,c)[0]-1):+.2f}"
        for sg in (.15, .25) for c in (1.5, 2.0)))

print("\n Statistics from quantiles: S = (1-c) q_x(u_par^2) + c q_x(u_perp^2); c chosen on the seven forms, then four hold-out forms")
QX = (.3, .4, .5, .6, .7, .8, .9); cg = np.linspace(-1, 2, 301)
for al in (1., 1.5):
    for sg in (0., .15):
        tab = {}
        for i, nm in enumerate(names+list(HOLD)):
            s, p, t = KEEP[al, nm]; pn, tn = noisy(p, t, sg, 0, np.random.default_rng(400+i))
            tab[nm] = (np.quantile(pn**2, QX), np.quantile(tn**2, QX), np.median(np.hypot(pn, tn)))
        A = np.array([tab[n][0] for n in names]); B = np.array([tab[n][1] for n in names])
        Ah = np.array([tab[n][0] for n in HOLD]); Bh = np.array([tab[n][1] for n in HOLD])
        print(f"  alpha {al} noise {sg}: median u spread {spread([tab[n][2] for n in names]):.1f} %")
        for j, x in enumerate(QX):
            lin = [spread((1-c)*A[:, j]+c*B[:, j]) if ((1-c)*A[:, j]+c*B[:, j]).min() > 0 else 1e9 for c in cg]
            c = cg[int(np.argmin(lin))]; S = (1-c)*A[:, j]+c*B[:, j]; Sh = (1-c)*Ah[:, j]+c*Bh[:, j]
            both = np.r_[S, Sh]
            real = S[[1, 2, 3, 6]]
            print(f"    q{x:.1f}: c={c:+.2f} spread {min(lin):6.1f} %  (four broad forms only {spread(real):5.1f} %; with hold-out forms {spread(both):6.1f} %)"
                  + (f"  par medians {np.round(A[:,j],3)} perp {np.round(B[:,j],3)}" if x == .5 and sg == 0 else ""))

# ---------------------------------------------------------------- 3v
head("3(v). GM x b FOR r>6 IN THE FORCE; orbits set by peri/apocentre a(1-+e); time weights by quadrature")
R0 = 6.
def phi(r, b): return np.where(r < R0, -1/r-(b-1)/R0, -b/r)
def boost(n, al, ef, win, b, seed, K=64, chunk=200_000):
    r = np.random.default_rng(seed); S, P, T, WW = [], [], [], []
    nod = (np.arange(K)+.5)*np.pi/K
    for _ in range(n//chunk):
        a = powerlaw(chunk, al, .49*win[0], 1000*win[1], r); e = np.clip(ef(chunk, r), 1e-3, None)
        rp, ra = a*(1-e), a*(1+e)
        L2 = 2*(phi(ra, b)-phi(rp, b))/(1/rp**2-1/ra**2); E2 = L2/rp**2+2*phi(rp, b)
        def dt(E, a, e, L2, E2):
            R = a*(1-e*np.cos(E)); v2 = np.maximum(E2-2*phi(R, b)-L2/R**2, 1e-300)
            return R, np.sqrt(v2), a*e*np.sin(E)/np.sqrt(v2)
        per = dt(nod[None, :], a[:, None], e[:, None], L2[:, None], E2[:, None])[2].mean(1)
        E = r.uniform(1e-4, np.pi-1e-4, chunk); R, vr, w = dt(E, a, e, L2, E2); w = w/per
        vr = np.where(r.random(chunk) < .5, vr, -vr)
        s, p, t = orient(R, np.zeros(chunk), vr, np.sqrt(L2)/R, r)
        m = (s >= win[0]) & (s < win[1]); S.append(s[m]); P.append(p[m]); T.append(t[m]); WW.append(w[m])
    return [np.concatenate(x) for x in (S, P, T, WW)]
def wq(o, al):
    s, p, t, w = o; l, m = coef(al); x = l*p*p+m*t*t; q = (w*x).sum()/w.sum()
    u = np.hypot(p, t); i = np.argsort(u); cw = np.cumsum(w[i])
    return q, np.sqrt((w*w*(x-q)**2).sum())/w.sum(), u[i][np.searchsorted(cw, cw[-1]/2)]
for al, nm, b in ((1.5, "thermal", 1.), (1.5, "e=0.9", 1.), (1.5, "uniform", 1.1), (1.5, "thermal", 1.1), (1.5, "e=0.9", 1.1),
                  (1.5, "thermal+10%", 1.1), (1., "thermal", 1.1)):
    o = [wq(boost(3_000_000, al, FORMS[nm], w, b, 13000+i), al) for i, w in enumerate(W3)]
    print(f" alpha {al} {nm:12s} b={b}: Q "+" ".join(f"{q:.4f}({se:.4f})" for q, se, _ in o)
          + f" | 6-20/0.5-2 {o[2][0]/o[0][0]:.4f}  6-20/2-6 {o[2][0]/o[1][0]:.4f} || median u 6-20/0.5-2 {o[2][2]/o[0][2]:.4f}", flush=True)

# ---------------------------------------------------------------- 4
head("4. REACH (alpha 1.5, thermal): standard error in %, 1500 resamples; slope free = alpha fitted to the same pairs")
al = 1.5; s, p, t = KEEP[al, "thermal"]; ag = np.linspace(0, 3, 301); L = np.log(3.)
mg = np.array([L/2 if abs(1-x) < 1e-7 else L/(1-np.exp(-(1-x)*L))-1/(1-x) for x in ag])     # decreasing in alpha
SE = {}
for N, sg in ((6500, .15), (3200, .25)):
    for lab, tl in (("no tail", 0), ("tail A", .5/np.sqrt(3)), ("tail B", .5)):
        for cut in (None, 2.0):
            r = np.random.default_rng(88); pn, tn = noisy(p, t, sg, tl, r); sn = s
            if cut: m = np.hypot(pn, tn) < cut; pn, tn, sn = pn[m], tn[m], s[m]
            q0, _ = Q(pn, tn, al, sg); l, mm = coef(al); an = 100*(l*pn**2+mm*tn**2).std()/np.sqrt(N)/q0
            v = []
            for _ in range(1500):
                i = r.integers(0, len(pn), N); ah = np.interp(-np.log(sn[i]).mean(), -mg, ag)
                v.append((Q(pn[i], tn[i], al, sg)[0], Q(pn[i], tn[i], ah, sg)[0], medv(pn[i], tn[i])))
            v = np.array(v); se = 100*v.std(0)/v.mean(0); SE[N, lab, cut] = se
            print(f" N={N} noise {sg} {lab:8s} trim {str(cut):4s}: Q-1 {100*(q0-1):+.2f} | se fixed slope {se[0]:.2f} (sd/sqrt N {an:.2f}), slope free {se[1]:.2f} | median u se {se[2]:.2f} (x2 = {2*se[2]:.2f} in GM)")
for lab, c in (("no tail", None), ("no tail", 2.0), ("tail A", 2.0)):
    x, y = SE[6500, lab, c], SE[3200, lab, c]
    print(f" ratio of the two samples, {lab}, trim {c}: se {np.hypot(x[0],y[0]):.2f} % in Q (slope free {np.hypot(x[1],y[1]):.2f}) = {np.hypot(x[0],y[0])/2:.2f} % in speed; ratio of medians {np.hypot(x[2],y[2]):.2f} % in speed")
c = sum(coef(1.5))
print(f" companions with a FIXED speed (5% of pairs, 3D rms 0.5 circular speeds at s=2): added to Q {100*c*.05*.25/3:+.2f} % at s=2, {100*c*.05*.25/3*6:+.2f} % at s=12 (analytic, no trim)")
print(f"\nDONE in {time.time()-T0:.0f} s; largest Kepler residual {MAXRES:.1e}")
