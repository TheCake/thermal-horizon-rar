"""WX looks, step X: the two releases side by side (DR4-OPEN-READ.md, fourth dated addition).
Descriptive; no test, no letter.

The read of calcs/dr4_wx_read.py (step R) repeated with the EDR3 proper
motions of the same pairs, plus two side tables. This program IMPORTS
calcs/dr4_wx_read.py and calcs/dr4_wx_common.py unchanged (their SHA-256
are asserted at start) and copies none of their model expressions.

Modes (repository root):
  py -X utf8 calcs/dr4_wx_e3.py selftest
        (a) identity gate of the EDR3 mode on synthetic pairs; (b) the
        loader's velocity builder applied to the DR4 motions reproduces the
        stored vt and gam; then the EDR3 vt and gam are formed and only the
        count of finite values is printed
  py -X utf8 calcs/dr4_wx_e3.py gates [--nsky 40] [--kfile F]
        simulated skies on the real pairs' properties, read in EDR3 mode
        (G2 Newtonian, G3 injected factor 1.05 / 1.10, G4 read with kE = 1,
        G5 95th percentile of Newtonian skies)
  py -X utf8 calcs/dr4_wx_e3.py mock [--loader wb5|p1] [--alpha a,b,c,d]
        part X3: the Newtonian reference's raw medians ingredient by
        ingredient (pair properties only)
  py -X utf8 calcs/dr4_wx_e3.py sky [--loader wb5|p1]
        parts X1 and X2 on the REAL velocities (main session only, once)
  py -X utf8 calcs/dr4_wx_e3.py skytest [--synthetic] [--loader wb5|p1]
        the identical code path of `sky` on ONE simulated sky (DR4 and EDR3
        velocities drawn jointly from the nested noise model)

EDR3 mode. dr4_wx_read.observe() returns the DR4 model vector
uO = orbit + depth + (random perspective term where no RV) + DR4 noise
(covariance k^2 C_D) and the raw EDR3 selection vector
uE = orbit + depth + (pfix where an RV exists, else the same random
perspective draw) + turn + DR4 noise + x, x of covariance kE^2 C_E - k^2 C_D
(positive part). The EDR3 OBSERVED (corrected) vector is the raw vector
with the turn removed and the actual perspective term removed where an RV
exists, uOE = uE - turn - where(has_rv, pfix, 0) = uO + x. It is formed here
WITHOUT subtraction: observe() is called twice with the same generator
state, once as it is (gives uE, the selection vector, bit for bit as in
dr4_wx_read) and once with turn and pfix set to zero in a copy of Q (its
second output is then orbit + depth + where(has_rv, 0, pers) + DR4 noise + x
= uO + x in observe's own arithmetic). The wrapper returns (uOE, uE) in
place of (uO, uE), so Ref, sim_sky and draw of dr4_wx_read work unchanged
in EDR3 mode while it is installed (context manager e3_mode()).

Real EDR3 velocities: the loader's own velocity builder
(dr4_wx_common._vel_block) is applied to the EDR3 proper motions, on the
same catalogue view (positions, parallaxes, magnitudes, radial velocities)
that load_pairs() passed to it; the view is captured by wrapping
_vel_block while load_pairs() runs. So the turn term is computed with the
EDR3 motions, the perspective term (which does not depend on the motions)
is the same, and parallax, masses and separation are the loader's.
"""
import argparse
import contextlib
import hashlib
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)

SHA_READ = 'aa5a2525c6da6aa8ee4e44074e2e53edc169c2a0d65d8e7e73b69ede2380ace2'
SHA_COMMON = '9d2aae6c52f46f9a0823794efbfcd80cfcf01730c7e354f708412fa0b75d758a'


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        h.update(f.read())
    return h.hexdigest()


_sr, _sc = sha256(os.path.join(HERE, 'dr4_wx_read.py')), sha256(os.path.join(HERE, 'dr4_wx_common.py'))
assert _sr == SHA_READ, f'calcs/dr4_wx_read.py SHA-256 {_sr} != {SHA_READ}'
assert _sc == SHA_COMMON, f'calcs/dr4_wx_common.py SHA-256 {_sc} != {SHA_COMMON}'

import dr4_wx_common as WXC   # noqa: E402
import dr4_wx_read as WXR     # noqa: E402

_ORIG_OBSERVE = WXR.observe
_ORIG_VEL_BLOCK = WXC._vel_block
ALPHA_DR4 = (1.6, 1.5, 1.3, 0.9)          # step E on DR4, per separation bin (data/dr4_wx_sky.txt L42-45)
DR4_SKY = os.path.join(ROOT, 'data', 'dr4_wx_sky.txt')
KFILE = os.path.join(ROOT, 'data', 'dr4_wx_factors_kke.txt')
EXCL = os.path.join(ROOT, 'data', 'dr4_wx_dflag_pairs.txt')   # the exclusion list of the DR4 read (variant exclude_listed)
S_EDGES = (0.2, 2.0, 6.0, 20.0, 50.0)
P1_NUM, P1_DEN = (6.0, 30.0), (0.2, 2.0)  # Paper 1's statistic: median v~ at 6-30 kAU over 0.2-2 kAU
GATE_TOL = 0.02


def utcnow():
    return time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())


# ------------------------------------------------------------------ EDR3 mode
def observe_e3(Q, B, idx, rng, kappa=1.0, vr_sig=35.0):
    """(uOE, uE): the EDR3 observed vector and the raw EDR3 selection vector,
    from two calls of dr4_wx_read.observe on the same generator state (see the
    module docstring). The generator ends in the state one call leaves."""
    st = rng.bit_generator.state
    _, uE = _ORIG_OBSERVE(Q, B, idx, rng, kappa, vr_sig)
    st_end = rng.bit_generator.state
    rng.bit_generator.state = st
    Q0 = dict(Q)
    Q0['turn'] = np.zeros_like(Q['turn'])
    Q0['pfix'] = np.zeros_like(Q['pfix'])
    _, uOE = _ORIG_OBSERVE(Q0, B, idx, rng, kappa, vr_sig)
    assert rng.bit_generator.state == st_end, 'observe_e3: generator states differ between the two calls'
    return uOE, uE


def observe_both(Q, B, idx, rng, kappa=1.0, vr_sig=35.0):
    """(uO, uOE, uE) from the same draws (for simulated skies with both releases)"""
    st = rng.bit_generator.state
    uO, uE = _ORIG_OBSERVE(Q, B, idx, rng, kappa, vr_sig)
    st_end = rng.bit_generator.state
    rng.bit_generator.state = st
    Q0 = dict(Q)
    Q0['turn'] = np.zeros_like(Q['turn'])
    Q0['pfix'] = np.zeros_like(Q['pfix'])
    _, uOE = _ORIG_OBSERVE(Q0, B, idx, rng, kappa, vr_sig)
    assert rng.bit_generator.state == st_end
    return uO, uOE, uE


@contextlib.contextmanager
def e3_mode():
    """while active, dr4_wx_read's Ref, sim_sky and draw see the EDR3 observed vector"""
    WXR.observe = observe_e3
    try:
        yield
    finally:
        WXR.observe = _ORIG_OBSERVE


@contextlib.contextmanager
def mode(e3):
    if e3:
        with e3_mode():
            yield
    else:
        yield


# ------------------------------------------------------------------ pairs
def load(loader, keep_velocities):
    """pair dict (velocities removed unless keep_velocities) and the captured
    arguments (view, pm, ok) of the loader's last _vel_block call"""
    cap = []

    def capture(d, pm, ok):
        cap.append((d, dict(pm), ok))
        return _ORIG_VEL_BLOCK(d, pm, ok)
    WXC._vel_block = capture
    try:
        if loader == 'wb5':
            P = WXC.load_pairs()
            src = 'calcs/dr4_wx_common.load_pairs()'
        else:
            if not os.path.exists(os.path.join(HERE, 'dr4_wx_p1pairs.py')):
                raise SystemExit('STOP: --loader p1 needs calcs/dr4_wx_p1pairs.py (load_pairs_p1), which is absent')
            import dr4_wx_p1pairs as P1
            P = P1.load_pairs_p1()
            src = 'calcs/dr4_wx_p1pairs.load_pairs_p1()'
    finally:
        WXC._vel_block = _ORIG_VEL_BLOCK
    vel = cap[-1] if (cap and loader == 'wb5') else None    # p1: velocities straight from its loader
    if not keep_velocities:
        for k in WXR.VEL_KEYS + P1_VEL_KEYS:
            P.pop(k, None)
    return P, src, vel


P1_VEL_KEYS = ('vt_e', 'gam_e', 'vt_rv4', 'gam_rv4')    # further measured velocities of the p1 loader


def build_velocities(vel, pm):
    """the loader's builder on the captured view with the proper motions pm
    (dict pmra1, pmdec1, pmra2, pmdec2); returns (vt, gam)"""
    d, _, ok = vel
    V = _ORIG_VEL_BLOCK(d, pm, ok)
    return V['vt'], V['gam']


def pm_of(P, rel):
    return {f'{m}{c}': np.asarray(P[f'{m}{c}_{rel}'], dtype=np.float64) for m in ('pmra', 'pmdec') for c in '12'}


def check_dr4_identity(P, vel, log):
    """the builder on the DR4 motions == P['vt'], P['gam'] (np.array_equal)"""
    if vel is None:
        log('  [FAIL] DR4 identity of the velocity builder: the loader never called _vel_block')
        return False
    vt, gam = build_velocities(vel, pm_of(P, 'd'))
    ok = (vt.shape == P['vt'].shape and np.array_equal(vt, P['vt']) and np.array_equal(gam, P['gam']))
    log(f'  [{"PASS" if ok else "FAIL"}] builder on the DR4 motions reproduces the loader\'s vt and gam '
        f'(np.array_equal), {len(vt)} pairs')
    if not ok and vt.shape == P['vt'].shape:
        cap_vt = _ORIG_VEL_BLOCK(*vel)['vt']
        log(f'         (builder on the captured DR4 motions == itself: {np.array_equal(cap_vt, vt)})')
    return ok


def edr3_velocities(P, vel):
    return build_velocities(vel, pm_of(P, 'e'))


def sep_bin(s):
    return np.clip(np.searchsorted(np.array(S_EDGES[1:4]), s, side='right'), 0, 3)


def prepare_p(P, log):
    """sbin present and in 0..3 (for the p1 loader: rebuilt from s_kau if absent)"""
    own = sep_bin(P['s_kau'])
    if 'sbin' not in P:
        P['sbin'] = own
        log('  sbin absent in the loader dict: built from s_kau (edges 2, 6, 20 kAU)')
    else:
        sb = np.asarray(P['sbin']).astype(int)
        log(f'  sbin of the loader == bins of s_kau (edges 2, 6, 20 kAU) for {int(np.sum(sb == own))} of {len(sb)} pairs')
        if sb.min() < 0 or sb.max() > 3:
            raise SystemExit('STOP: sbin outside 0..3')
    if 'flag_comp' not in P:
        P['flag_comp'] = np.zeros(len(P['pair']), bool)
        log('  flag_comp absent: set False for every pair')
    return P


def samples_for(P, loader):
    """wb5: the main sample of step R. p1: main (strata 0 and 1, > 4 arcsec,
    flag_comp False); q123 (strata 0, 1, 2, every angular separation, flags
    in: the composition of the recorded ratio 1.0600); all (14,070)"""
    out = {'main': WXR.main_mask(P)}
    if loader == 'p1':
        n = len(P['pair'])
        out['q123'] = np.isin(P['stratum'], (0, 1, 2))
        out['all'] = np.ones(n, bool)
    return out


def ref_hist(ref, rows, ia_s, comp):
    """pooled fine ln vt histogram of the reference for `rows` (each pair once,
    its eccentricity spec by its sbin: index ia_s[sbin] into ref_specs)"""
    specs = WXR.ref_specs()
    rows = np.asarray(rows)
    h = np.zeros(WXR.NB)
    for s in range(4):
        rr = rows[ref.sb[rows] == s]
        if len(rr) == 0:
            continue
        w, _ = ref.weights(specs[int(ia_s[s])], comp, rr)
        l = (ref.l1 if comp else ref.l0)[rr]
        h += np.bincount(WXR.fine_bin(l).ravel(), w.ravel(), WXR.NB)
    return h


def factors(path):
    k5, kE5 = WXR.read_factors(path)
    return k5, kE5


# ------------------------------------------------------------------ helpers on a Ref
def ref_median(ref, rows, spec, sel, groups_mask):
    """reference median v~ (exp of the median ln vt of the pooled, per-pair
    normalized reference draws) for each boolean mask over `rows`"""
    rows = np.asarray(rows)
    w = ref.ws[rows]*WXR.ecc_weight(ref.e[rows], spec, ref.sb[rows])
    if sel:
        w = w*ref.p0[rows]
    s = w.sum(1)
    good = s > 0
    w[good] /= s[good][:, None]
    w[~good] = 0.0
    lb = WXR.fine_bin(ref.l0[rows])
    out = []
    for m in groups_mask:
        if not np.any(m):
            out.append(np.nan)
            continue
        h = np.bincount(lb[m].ravel(), w[m].ravel(), WXR.NB)
        out.append(float(np.exp(WXR.hist_quantile(h[None], 0.5)[0])))
    return np.array(out), int(np.sum(~good))


def sep_masks(s):
    m = [(s >= S_EDGES[i]) & (s < S_EDGES[i + 1]) for i in range(4)]
    m.append((s >= P1_NUM[0]) & (s < P1_NUM[1]))
    m.append((s >= P1_DEN[0]) & (s < P1_DEN[1]))
    return m


# ------------------------------------------------------------------ selftest
def selftest(args, log):
    t0 = time.time()
    ok_all = True
    log('(a) identity gate of the EDR3 mode (synthetic pairs, synth_pairs seed 7; C_E := C_D, kE := k, so x = 0)')
    P = WXR.synth_pairs()
    P2 = dict(P)
    for c in '12':
        for k in ('epmra', 'epmdec', 'corr'):
            P2[f'{k}{c}_e'] = P[f'{k}{c}_d']
    B = WXR.bank(200_000, 101)
    k = WXR.k_from_theta(P2['theta_arcsec'], (1.05, 1.2, 1.1, 1.08, 1.06))
    r0 = WXR.Ref(P2, B, K=args.K_self, seed=303, k=k, kE=k)
    with e3_mode():
        r1 = WXR.Ref(P2, B, K=args.K_self, seed=303, k=k, kE=k)
    assert WXR.observe is _ORIG_OBSERVE
    for nm in ('l0', 'l1', 'c0', 'c1', 'p0', 'p1'):
        eq = np.array_equal(getattr(r0, nm), getattr(r1, nm))
        ok_all &= eq
        log(f'  [{"PASS" if eq else "FAIL"}] Ref.{nm} array-equal (N {r0.N}, K {r0.K})')
    log(f'  info: share of draws passing the selection {r0.p0.mean():.4f}')
    log('(a2) with the real form (C_E the EDR3 errors, kE = 1.45 > k): selection flags equal dr4_wx_read.Ref, '
        'velocities differ')
    r0 = WXR.Ref(P, B, K=args.K_self, seed=303, k=k, kE=1.45)
    with e3_mode():
        r1 = WXR.Ref(P, B, K=args.K_self, seed=303, k=k, kE=1.45)
    for nm in ('p0', 'p1'):
        eq = np.array_equal(getattr(r0, nm), getattr(r1, nm))
        ok_all &= eq
        log(f'  [{"PASS" if eq else "FAIL"}] Ref.{nm} array-equal')
    d = float(np.median(np.abs(r1.l0 - r0.l0)))
    okd = d > 0
    ok_all &= okd
    log(f'  [{"PASS" if okd else "FAIL"}] EDR3-mode ln vt differs from the DR4 one (median |difference| {d:.4f})')
    # direct check of uOE = uE - turn - where(has_rv, pfix, 0) to rounding
    Q = WXR.prep(P, k, 1.45)
    rng = np.random.default_rng(5)
    idx = rng.integers(0, len(B['e']), (Q['n'], 20))
    uO, uOE, uE = observe_both(Q, B, idx, np.random.default_rng(6))
    alt = uE.copy()
    alt[..., 0] -= Q['turn'][:, 0, None] + np.where(Q['has_rv'], Q['pfix'], 0.0)[:, None]
    alt[..., 1] -= Q['turn'][:, 1, None]
    dmax = float(np.max(np.abs(alt - uOE)))
    okc = dmax < 1e-12
    ok_all &= okc
    log(f'  [{"PASS" if okc else "FAIL"}] uOE == uE - turn - where(has_rv, pfix, 0) to rounding: max |diff| {dmax:.2e}')
    # the extra noise x = uOE - uO has covariance kE^2 C_E - k^2 C_D (positive part)
    xx = (uOE - uO)
    Cx = np.einsum('nki,nkj->nij', xx, xx)/xx.shape[1]
    X = (1.45**2)*Q['CE'] - (k*k)[:, None, None]*WXR.rot_to_sep(WXR.pm_cov(P, 'd'), P['pa_deg'])*((WXR.K474/P['plx'])/P['vc_kms'])[:, None, None]**2
    rr = float(np.sum(Cx[:, 0, 0] + Cx[:, 1, 1])/np.sum(np.clip(X[:, 0, 0], 0, None) + np.clip(X[:, 1, 1], 0, None)))
    okx = abs(rr - 1) < 0.01
    ok_all &= okx
    log(f'  [{"PASS" if okx else "FAIL"}] trace of the empirical covariance of uOE - uO / trace of kE^2 C_E - k^2 C_D: {rr:.4f} (within 0.01)')
    log(f'(a) done in {time.time() - t0:.1f} s')
    if not args.synthetic:
        log('(b) velocity builder on the real pairs')
        t1 = time.time()
        P, src, vel = load(args.loader, keep_velocities=True)
        log(f'  pairs: {src}; {len(P["pair"])} pairs (load {time.time() - t1:.1f} s)')
        okb = check_dr4_identity(P, vel, log)
        ok_all &= okb
        vtE, gamE = edr3_velocities(P, vel)
        nf = int(np.sum(np.isfinite(vtE) & np.isfinite(gamE)))
        log(f'  EDR3 vt and gam formed with the same builder: finite for {nf} of {len(vtE)} pairs (nothing else printed)')
        del vtE, gamE, P
    log(f'selftest {"PASS" if ok_all else "FAIL"} in {time.time() - t0:.1f} s')
    return ok_all


# ------------------------------------------------------------------ gates
def sim_sky_idx(Q, B, sampler, st, rng, M=4):
    """dr4_wx_read.sim_sky's loop (L443-466) returning also the indices of the
    pairs that never passed (checked array-equal against sim_sky on sky 0)"""
    N = Q['n']
    vt, gam = np.empty(N), np.empty(N)
    todo = np.arange(N)
    specs = [('a', a) for a in st['alpha']] if st.get('tab') is None else [('t', st['tab'])]*4
    kap_all = np.broadcast_to(np.asarray(st['kappa'], dtype=np.float64), (N,))
    for it in range(60):
        q = WXR.qsub(Q, todo)
        idx = sampler.sample(q['sb'], specs, M, rng)
        uO, uE = WXR.observe(q, B, idx, rng, kap_all[todo], st['vr_sig'])
        if st['comp'] > 0:
            kv = WXR.kicks(st['kick'], (len(todo), M), q['vc'], rng)*(rng.random((len(todo), M)) < st['comp'])[..., None]
            uO, uE = uO + kv, uE + kv
        ok = WXR.passes(q, uE) if st['sel'] else np.ones((len(todo), M), bool)
        anyok = ok.any(1)
        j = np.argmax(ok, 1)
        v, g = WXR.vt_gam(uO[np.arange(len(todo)), j])
        vt[todo], gam[todo] = v, g
        todo = todo[~anyok]
        if len(todo) == 0:
            break
    return vt, gam, todo


def gates(args, log):
    t0 = time.time()
    if args.synthetic:
        P, src = WXR.synth_pairs(), 'synthetic pairs (synth_pairs seed 7)'
    else:
        P, src, _ = load('wb5', keep_velocities=False)
    m = WXR.main_mask(P)
    Pm = WXR.subset(P, m)
    n = len(Pm['pair'])
    gb, sb = WXR.gbin_of(Pm), Pm['sbin'].astype(int)
    k5, kE5 = factors(args.kfile)
    km, kEm = WXR.k_from_theta(Pm['theta_arcsec'], k5), WXR.k_from_theta(Pm['theta_arcsec'], kE5)
    log(f'pairs: {src} (properties only); main sample {n}; separation bins ' +
        ', '.join(f'{WXR.S_NAMES[s]} {int(np.sum(sb == s))}' for s in range(4)))
    log(f'factor file {os.path.relpath(args.kfile, ROOT)} sha256 {sha256(args.kfile)}: k {k5}, kE {kE5}')
    log(f'truth: Newton (or x kappa outside the separation anchor), eccentricity index per bin {ALPHA_DR4} '
        '(step E on DR4), separation law 1.6, no companions, EDR3 noise at the measured kE, the catalogue cut; '
        f'{args.nsky} skies per truth')
    B_ref, B_tru = WXR.bank(1_000_000, 101), WXR.bank(1_000_000, 202)
    specs = WXR.ref_specs()
    with e3_mode():
        ref_m = WXR.Ref(Pm, B_ref, K=args.K, seed=303, k=km, kE=kEm)
        ref_f = WXR.Ref(Pm, B_ref, K=args.K, seed=303, k=km, kE=1.0)
    log(f'EDR3-mode references (K {args.K}): positive-part clips: kE measured {ref_m.nneg}, kE = 1 {ref_f.nneg}')
    T_m = WXR.Tables(ref_m, np.arange(n), specs)
    T_f = WXR.Tables(ref_f, np.arange(n), specs)
    log(f'pairs with no surviving reference draw (no kick): measured {T_m.lost[0].max()}, formal {T_f.lost[0].max()}')
    groups = WXR.merge_groups(np.bincount(gb, minlength=7))
    Q = WXR.prep(Pm, km, kEm)
    sampler = WXR.TruthSampler(B_tru, 1.6)
    log(f'setup {time.time() - t0:.1f} s')
    R = {}
    for name, kap, seed in (('null', 1.0, 6000), ('k1.05', 1.05, 6001), ('k1.10', 1.10, 6002)):
        t1 = time.time()
        st = dict(WXR.STD_TRUTH, k=km, kE=kEm, alpha=np.array(ALPHA_DR4), kappa=WXR.kappa_vec(gb, sb, 's', kap))
        rm, rf, lost = [], [], np.zeros(4, int)
        with e3_mode():
            for i in range(args.nsky):
                vt, gam, todo = sim_sky_idx(Q, B_tru, sampler, st, np.random.default_rng([seed, i]))
                if i == 0:
                    vt0, gam0, nl0 = WXR.sim_sky(Q, B_tru, sampler, st, np.random.default_rng([seed, i]))
                    same = np.array_equal(vt0, vt) and np.array_equal(gam0, gam) and nl0 == len(todo)
                    log(f'  [{"PASS" if same else "FAIL"}] sim_sky_idx == dr4_wx_read.sim_sky on sky 0 of {name} (array-equal)')
                lost += np.bincount(sb[todo], minlength=4)
                rm.append(WXR.estimate(T_m, np.log(vt), gam, sb, gb, groups))
                if name == 'null':
                    rf.append(WXR.estimate(T_f, np.log(vt), gam, sb, gb, groups))
        R[name], R[name + '_formal'] = rm, rf
        log(f'  skies {name}: {args.nsky}, seed {seed}, {time.time() - t1:.1f} s; simulated pairs that kept a draw FAILING the '
            f'cut (no draw passed in 60 rounds of 4): {lost.sum()} over {args.nsky} skies ({lost.sum()/args.nsky:.2f} per sky); '
            f'by separation bin 0.2-2/2-6/6-20/20-50 kAU: {"/".join(str(x) for x in lost)}')
    names = WXR.view_names('s', groups)
    allpass = True

    def med(name, view='s', key='gamma_c'):
        a = WXR.collect(R[name], view, key)
        return np.nanmedian(a, 0), np.nanpercentile(a, 16, 0), np.nanpercentile(a, 84, 0), a
    log('')
    log(f'GATE G2 (Newtonian skies, EDR3 noise at measured kE, read in EDR3 mode at measured kE): median gamma_ceiling '
        f'within {GATE_TOL} of 1 in each wide separation bin')
    mm, p16, p84, a_null = med('null')
    for i in range(1, 4):
        ok = abs(mm[i] - 1) <= GATE_TOL
        allpass &= ok
        log(f'  {names[i]:>10s}: {mm[i]:.4f} (16-84 {p16[i]:.4f}-{p84[i]:.4f})  {"PASS" if ok else "FAILED"}')
    mmm = med('null', key='gamma_m')[0]
    log('  info gamma_matched: ' + ', '.join(f'{names[i]} {mmm[i]:.4f}' for i in range(1, 4)))
    for view in ('g', 'p'):
        mg = med('null', view)[0]
        nv = WXR.view_names(view, groups)
        log(f'  info [{view} view] gamma_ceiling: ' + ', '.join(f'{nv[i]} {mg[i]:.4f}' for i in range(1, len(nv))))
    log('')
    log(f'GATE G3 (injected factor in the wide separation bins): median gamma_ceiling within {GATE_TOL} of the factor')
    for kap in (1.05, 1.10):
        mk, q16, q84, _ = med(f'k{kap:.2f}')
        for i in range(1, 4):
            ok = abs(mk[i] - kap) <= GATE_TOL
            allpass &= ok
            log(f'  factor {kap:.2f} {names[i]:>10s}: {mk[i]:.4f} (16-84 {q16[i]:.4f}-{q84[i]:.4f}) bias {mk[i] - kap:+.4f}  '
                f'{"PASS" if ok else "FAILED"}')
    log('')
    log('G4 (measurement, no pass mark): the same Newtonian skies read with kE = 1 (formal EDR3 errors) in place of the '
        'measured kE: median gamma_ceiling and its bias (read formal - 1); per-sky difference formal - measured')
    mf, f16, f84, a_f = med('null_formal')
    for i in range(1, 4):
        dd = a_f[:, i] - a_null[:, i]
        log(f'  {names[i]:>10s}: {mf[i]:.4f} (16-84 {f16[i]:.4f}-{f84[i]:.4f}) bias {mf[i] - 1:+.4f}; per sky formal - measured '
            f'median {np.median(dd):+.4f} (16-84 {np.percentile(dd, 16):+.4f} to {np.percentile(dd, 84):+.4f})')
    for view in ('g', 'p'):
        mg = med('null_formal', view)[0]
        nv = WXR.view_names(view, groups)
        log(f'  info [{view} view] read formal: ' + ', '.join(f'{nv[i]} {mg[i]:.4f}' for i in range(1, len(nv))))
    log('')
    log(f'G5, 95th percentile of Newtonian skies (measurement): gamma_ceiling over the {args.nsky} Newtonian skies '
        '(and of gamma_matched); share of the factor-1.05 / 1.10 skies above it')
    t95 = np.percentile(a_null, 95, 0)
    a_m = WXR.collect(R['null'], 's', 'gamma_m')
    for i in range(1, 4):
        sh = [float(np.mean(WXR.collect(R[f'k{kap:.2f}'], 's', 'gamma_c')[:, i] > t95[i])) for kap in (1.05, 1.10)]
        log(f'  {names[i]:>10s}: 95th ceiling {t95[i]:.4f}, matched {np.percentile(a_m[:, i], 95):.4f}; '
            f'share above: 1.05 {sh[0]:.2f}, 1.10 {sh[1]:.2f}')
    for view in ('g', 'p'):
        a = WXR.collect(R['null'], view, 'gamma_c')
        nv = WXR.view_names(view, groups)
        log(f'  info [{view} view] 95th ceiling: ' + ', '.join(f'{nv[i]} {np.percentile(a[:, i], 95):.4f}' for i in range(1, len(nv))))
    log('')
    log(f'GATES G2, G3: {"ALL PASS" if allpass else "NOT ALL PASS (see FAILED lines)"}; total {time.time() - t0:.1f} s')
    return allpass


# ------------------------------------------------------------------ mock (X3)
def mock(args, log, P=None, src=None, kfile=None, alphas=None):
    """X3 ladder. alphas: optional {sample: index per bin} (in `sky --loader p1`
    the index fitted on p1's own DR4 angles per sample). Returns {sample: {step: (medians[6], ratios, stat)}}"""
    t0 = time.time()
    if P is None:
        P, src, _ = load(args.loader, keep_velocities=False)
    P = prepare_p(P, log)
    alpha = np.array([float(x) for x in args.alpha.split(',')]) if args.alpha else np.array(ALPHA_DR4)
    k5, kE5 = factors(kfile or args.kfile)
    S = samples_for(P, args.loader)
    union = np.zeros(len(P['pair']), bool)
    for m in S.values():
        union |= m
    Pu = WXR.subset(P, union)
    km, kEm = WXR.k_from_theta(Pu['theta_arcsec'], k5), WXR.k_from_theta(Pu['theta_arcsec'], kE5)
    log(f'X3 MOCK (Newtonian reference only; no sky velocities). pairs: {src}; pairs in the union of the samples {union.sum()}')
    log(f'  factors: k {k5}, kE {kE5}; eccentricity index per bin for steps (ii)-(iv): '
        + (f'{[float(a) for a in alpha]}' if alphas is None else 'per sample, fitted on the DR4 angles (below)') + '; separation law 1.6; '
        f'K {args.K}, reference bank 101, draws seed 303')
    B = WXR.bank(1_000_000, 101)
    tiny = 1e-6
    builds = [('zero', False, dict(k=tiny, kE=tiny)), ('DR4', False, dict(k=km, kE=kEm)),
              ('EDR3 meas', True, dict(k=km, kE=kEm)), ('EDR3 formal', True, dict(k=km, kE=1.0))]
    if args.loader == 'p1':
        builds.append(('EDR3 x1.25', True, dict(k=km, kE=1.25*kEm)))   # earlier two-release measurement on these pairs
    refs = {}
    for nm, e3, kw in builds:
        t1 = time.time()
        with mode(e3):
            refs[nm] = WXR.Ref(Pu, B, K=args.K, seed=303, **kw)
        log(f'  reference "{nm}" ({"EDR3" if e3 else "DR4"} mode): built {time.time() - t1:.1f} s, positive-part clips {refs[nm].nneg}')
    one = ('a', np.ones(4))

    def make_steps(per):
        return [('(i) index 1.0, noise ~0, no cut', 'zero', one, False),
             ('(ii) index per bin, noise ~0, no cut', 'zero', per, False),
             ('(iii) + DR4 noise (k)', 'DR4', per, False),
             ('(iii) + EDR3 noise, measured kE', 'EDR3 meas', per, False),
             ('(iii) + EDR3 noise, formal kE=1', 'EDR3 formal', per, False),
             ('(iv) + cut, DR4 noise', 'DR4', per, True),
             ('(iv) + cut, EDR3 measured', 'EDR3 meas', per, True),
             ('(iv) + cut, EDR3 formal', 'EDR3 formal', per, True)] + (
            [('(iii) + EDR3 noise, kE x 1.25', 'EDR3 x1.25', per, False),
             ('(iv) + cut, EDR3 kE x 1.25', 'EDR3 x1.25', per, True)] if args.loader == 'p1' else [])
    out = {}
    for sname, msk in S.items():
        al = alpha if alphas is None else np.asarray(alphas[sname], dtype=np.float64)
        steps = make_steps(('a', al))
        rows = np.nonzero(msk[union])[0]
        s = Pu['s_kau'][rows]
        gm = sep_masks(s)
        log('')
        log(f'  sample "{sname}": {len(rows)} pairs; index per bin {[float(a) for a in al]}; per bin ' + ', '.join(
            f'{lab} {int(np.sum(g))}' for lab, g in zip(('0.2-2', '2-6', '6-20', '20-50', '6-30', '0.2-2(P1)'), gm)))
        log('    step                                   | median v~ 0.2-2  2-6    6-20   20-50 | ratio to 0.2-2: 2-6  6-20  20-50 | '
            '6-30/0.2-2 | moved by (6-20 ratio, 6-30 stat)')
        out[sname] = {}
        # each step is compared with the step it adds to: (ii) with (i), every (iii) with (ii), every (iv) with its own (iii)
        parent = {steps[1][0]: steps[0][0]}
        for j in (2, 3, 4):
            parent[steps[j][0]] = steps[1][0]
            parent[steps[j + 3][0]] = steps[j][0]
        if len(steps) > 8:
            parent[steps[8][0]] = steps[1][0]
            parent[steps[9][0]] = steps[8][0]
        for lab, rn, spec, sel in steps:
            mdn, lost = ref_median(refs[rn], rows, spec, sel, gm)
            rat = mdn[1:4]/mdn[0]
            stat = mdn[4]/mdn[5]
            out[sname][lab] = (mdn, rat, stat)
            pa = parent.get(lab)
            mv = '' if pa is None else (f'{rat[1] - out[sname][pa][1][1]:+.4f}, {stat - out[sname][pa][2]:+.4f} '
                                        f'(vs {pa.split(" ")[0]})')
            log(f'    {lab:38s} | {mdn[0]:.4f} {mdn[1]:.4f} {mdn[2]:.4f} {mdn[3]:.4f} | {rat[0]:.4f} {rat[1]:.4f} {rat[2]:.4f} | '
                f'{stat:.4f} | {mv}{"" if not lost else f" [pairs with no passing draw {lost}]"}')
    log('')
    log('READING "Paper 1\'s gap" (1.060 against 1.010-1.020): Newtonian raw ratio 6-30 over 0.2-2 kAU with the index per bin, '
        'EDR3 noise (measured kE; Paper 1 read EDR3 motions) and the cut: >= 1.04 "a matter of the reference"; < 1.03 '
        '"not closed by the reference"; between: neither')
    for sname in out:
        st = out[sname]['(iv) + cut, EDR3 measured'][2]
        verdict = ('a matter of the reference' if st >= 1.04 else 'not closed by the reference' if st < 1.03 else 'neither (1.03-1.04)')
        if args.loader == 'p1':
            note = (' (READING 4: the pairs concerned)' if sname in ('q123', 'all')
                    else ' (p1 main sample: not the composition of the paper\'s statistic; not the reading)')
        else:
            note = ' (WB5 pairs, NOT the pairs concerned; Paper 1\'s pairs need --loader p1)'
        log(f'  {sname}: {st:.4f} -> {verdict}{note}')
    log(f'X3 done in {time.time() - t0:.1f} s')
    return out


# ------------------------------------------------------------------ sky: X1, X2
def boot_median(x, nb, rng, chunk=250):
    n = len(x)
    out = []
    for c in range(0, nb, chunk):
        m = min(chunk, nb - c)
        out.append(np.median(x[rng.integers(0, n, (m, n))], 1))
    return np.concatenate(out)


def x1(P, vtE, log, nboot=2000, loader='wb5', simulated=False):
    log('')
    log('X1 (no model): median v~ with DR4 motions (D) and with EDR3 motions (E) of the same pairs; ratio to the close bin; '
        f'paired median of ln(v~_E/v~_D) with a {nboot}-resample interval [5th, 95th]; Paper 1\'s statistic '
        f'(median v~ 6-30 kAU over 0.2-2 kAU) for both releases with a 68 per cent resampling interval')
    vtD = P['vt']
    if loader == 'p1':
        samples = samples_for(P, 'p1')
    else:
        samples = {'main': WXR.main_mask(P),
                   'Q1 only': WXR.main_mask(P) & (P['stratum'] == 0),
                   'Q2 only': WXR.main_mask(P) & (P['stratum'] == 1),
                   'all strata (theta > 4, no flag)': WXR.main_mask(P, strata=(0, 1, 2, 3)),
                   'all pairs (no cut)': np.ones(len(vtD), bool)}
    res = {}
    for sname, m in samples.items():
        m = m & np.isfinite(vtE) & np.isfinite(vtD) & (vtE > 0) & (vtD > 0)
        rng = np.random.default_rng(777)
        log(f'  sample "{sname}": {int(m.sum())} pairs')
        sb = P['sbin'].astype(int)
        medD = np.array([np.median(vtD[m & (sb == s)]) if np.any(m & (sb == s)) else np.nan for s in range(4)])
        medE = np.array([np.median(vtE[m & (sb == s)]) if np.any(m & (sb == s)) else np.nan for s in range(4)])
        paired = {}
        for s in range(4):
            ms = m & (sb == s)
            n = int(ms.sum())
            if n == 0:
                continue
            lr = np.log(vtE[ms]/vtD[ms])
            pm_ = np.median(lr)
            bt = boot_median(lr, nboot, rng)
            paired[s] = (pm_, np.percentile(bt, 5), np.percentile(bt, 95))
            log(f'    {WXR.S_NAMES[s]:>20s} n {n:6d} | D {medD[s]:.4f} (ratio {medD[s]/medD[0]:.4f}) | E {medE[s]:.4f} '
                f'(ratio {medE[s]/medE[0]:.4f}) | median ln(E/D) {pm_:+.4f} [{np.percentile(bt, 5):+.4f}, {np.percentile(bt, 95):+.4f}]')
        s = P['s_kau']
        num = m & (s >= P1_NUM[0]) & (s < P1_NUM[1])
        den = m & (s >= P1_DEN[0]) & (s < P1_DEN[1])
        st = {}
        for rel, v in (('D', vtD), ('E', vtE)):
            r0 = np.median(v[num])/np.median(v[den])
            rngb = np.random.default_rng(778)
            b = boot_median(v[num], nboot, rngb)/boot_median(v[den], nboot, rngb)
            st[rel] = (r0, np.percentile(b, 16), np.percentile(b, 84))
        rngb = np.random.default_rng(779)
        iN, iD = np.nonzero(num)[0], np.nonzero(den)[0]
        rr = []
        for c in range(0, nboot, 250):
            mm = min(250, nboot - c)
            a = iN[rng.integers(0, len(iN), (mm, len(iN)))]
            b = iD[rngb.integers(0, len(iD), (mm, len(iD)))]
            rr.append((np.median(vtE[a], 1)/np.median(vtE[b], 1))/(np.median(vtD[a], 1)/np.median(vtD[b], 1)))
        rr = np.concatenate(rr)
        log(f'    statistic 6-30 over 0.2-2 kAU (n {int(num.sum())} / {int(den.sum())}): D {st["D"][0]:.4f} '
            f'(68%: {st["D"][1]:.4f}-{st["D"][2]:.4f}); E {st["E"][0]:.4f} ({st["E"][1]:.4f}-{st["E"][2]:.4f}); '
            f'E/D paired {st["E"][0]/st["D"][0]:.4f} (68%: {np.percentile(rr, 16):.4f}-{np.percentile(rr, 84):.4f})')
        res[sname] = dict(medD=medD, medE=medE, stat=st, paired=paired)
    if loader == 'p1':
        log('  IDENTITY of the recorded ratios (4 decimals; data/dr4_t3_rot_ratio.txt, data/dr4_t3_rot_ratio_edr3.txt via '
            'the p1 loader\'s gates)' + (' -- SIMULATED SKY: a FAIL here is expected, the line only exercises the code'
                                          if simulated else ''))
        for sname, rel, const in P1_RECORDED:
            v = res[sname]['stat'][rel][0]
            ok = round(float(v), 4) == const
            log(f'    [{"PASS" if ok else "FAIL"}] {rel} {sname}: {v:.4f} against recorded {const:.4f}')
    return res


P1_RECORDED = (('all', 'D', 1.0467), ('q123', 'D', 1.0600), ('all', 'E', 1.0601))


def wmedian(v, w):
    o = np.argsort(v, kind='stable')
    c = np.cumsum(w[o])
    return float(v[o][min(np.searchsorted(c, 0.5*c[-1]), len(v) - 1)]) if c[-1] > 0 else np.nan


def x1_expected(P, r1, samples, alphas, k5, kE5, log, K=40, seed=515, comp=0.10):
    """the Newtonian reference's EXPECTED paired median of ln(vt_E/vt_D) per
    separation bin: K draws per pair (bank 101, separation law 1.6, index per
    bin as fitted on the DR4 angles), both releases' vectors of each draw from
    observe_both (same orbit, same DR4 noise, EDR3 = DR4 + x), a draw kept if
    it passes the cut on its raw EDR3 vector; every pair weighted once; the
    median of the pooled per-draw ln ratio. Without companions and with a
    companion kick (main kick, the same on both releases) on a fixed share"""
    log('')
    log(f'X1 EXPECTED: the paired median of ln(vt_E/vt_D) that the Newtonian reference expects (K {K} draws per pair, '
        f'nested noise model, the cut, index per bin as fitted on the DR4 angles); without companions and with a companion '
        f'kick on a FIXED share {comp} (not matched); kE measured and kE = 1. Sky minus expected printed for both.')
    B = WXR.bank(1_000_000, 101)
    sampler = WXR.TruthSampler(B, 1.6)
    k_all = WXR.k_from_theta(P['theta_arcsec'], k5)
    kE_all = WXR.k_from_theta(P['theta_arcsec'], kE5)
    for sname, m in samples.items():
        rows = np.nonzero(m)[0]
        Ps = WXR.subset(P, m)
        al = alphas[sname]
        specs = [('a', float(a)) for a in al]
        exp = {}
        for lab, kE in (('meas', kE_all[rows]), ('formal', 1.0)):
            Q = WXR.prep(Ps, k_all[rows], kE)
            rng = np.random.default_rng(seed)
            idx = sampler.sample(Q['sb'], specs, K, rng)
            uO, uOE, uE = observe_both(Q, B, idx, rng)
            kv = WXR.kicks(WXR.KICK_MAIN, (Q['n'], K), Q['vc'], rng)*(rng.random((Q['n'], K)) < comp)[..., None]
            for cl, add in (('no comp', 0.0), ('comp', kv)):
                ok = WXR.passes(Q, uE + add).astype(float)
                w = ok/np.maximum(ok.sum(1, keepdims=True), 1)
                lr = np.log(np.hypot((uOE + add)[..., 0], (uOE + add)[..., 1])/np.hypot((uO + add)[..., 0], (uO + add)[..., 1]))
                exp[(lab, cl)] = [wmedian(lr[Q['sb'] == s].ravel(), w[Q['sb'] == s].ravel()) if np.any(Q['sb'] == s) else np.nan
                                  for s in range(4)]
            del uO, uOE, uE, kv
        log(f'  sample "{sname}" (index {[float(a) for a in al]}):')
        for s in range(4):
            sk = r1.get(sname, {}).get('paired', {}).get(s)
            if sk is None:
                continue
            e = {kk: v[s] for kk, v in exp.items()}
            log(f'    {WXR.S_NAMES[s]:>20s}: sky {sk[0]:+.4f} [{sk[1]:+.4f}, {sk[2]:+.4f}] | expected kE measured {e[("meas", "no comp")]:+.4f} '
                f'(with comp {e[("meas", "comp")]:+.4f}), kE = 1 {e[("formal", "no comp")]:+.4f} (with comp {e[("formal", "comp")]:+.4f}) | '
                f'sky minus expected: measured {sk[0] - e[("meas", "no comp")]:+.4f} (comp {sk[0] - e[("meas", "comp")]:+.4f}), '
                f'formal {sk[0] - e[("formal", "no comp")]:+.4f} (comp {sk[0] - e[("formal", "comp")]:+.4f})')


LINE_RE = re.compile(r'^\s*(.+?) n\s+(\d+) \| ceiling ([\d.]+) \(([\d.]+)-([\d.]+)\) \[([\d.]+), ([\d.]+)\] \| '
                     r'matched ([\d.]+) \(([\d.]+)-([\d.]+)\) \[([\d.]+), ([\d.]+)\]')


def parse_dr4_sky(path=DR4_SKY):
    """{view: {bin name: dict(n, c, c16, c84, c5, c95, m, ...)}} from the
    main tables of data/dr4_wx_sky.txt (parsed, never recomputed)"""
    heads = {'STEP R, main sample, bins of log10 g_N': 'g', 'STEP R, main sample, separation bins': 's',
             'STEP R, main sample, pooled': 'p'}
    out, cur = {}, None
    with open(path, encoding='ascii') as f:
        for ln in f:
            ln = ln.rstrip('\n')
            hit = [v for h, v in heads.items() if ln.startswith(h)]
            if hit:
                cur = hit[0]
                out[cur] = {}
                continue
            if cur is None:
                continue
            if not ln.strip():
                cur = None
                continue
            mt = LINE_RE.match(ln)
            if mt:
                g = mt.groups()
                v = [float(x) for x in g[2:]]
                out[cur][g[0].strip()] = dict(n=int(g[1]), c=v[0], c16=v[1], c84=v[2], c5=v[3], c95=v[4],
                                              m=v[5], m16=v[6], m84=v[7], m5=v[8], m95=v[9])
    return out


def compact_read(P, Pb_rows_main, ref, lnvt, gam, log, label, nboot, ia=None):
    """estimate + bootstrap on the main sample (views g, s, p)"""
    specs = WXR.ref_specs()
    rows = Pb_rows_main
    T = WXR.Tables(ref, rows, specs)
    groups = WXR.merge_groups(np.bincount(ref.gb[rows], minlength=7))
    kw = {} if ia is None else dict(ia_c=[T.ia(a) for a in ia], ia_m=[T.ia(a) for a in ia])
    e = WXR.estimate(T, lnvt[rows], gam[rows], ref.sb[rows], ref.gb[rows], groups, **kw)
    e['boot'] = WXR.bootstrap(ref, rows, e, lnvt[rows], ref.sb[rows], ref.gb[rows], nboot=nboot)
    log(f'  [{label}] pairs {len(rows)}; alpha ceiling ' + ', '.join(f'{WXR.ALPHAS[i] if i < len(WXR.ALPHAS) else i}' for i in e['ia_c'])
        + '; alpha matched ' + ', '.join(f'{WXR.ALPHAS[i] if i < len(WXR.ALPHAS) else i}' for i in e['ia_m']))
    return e


def est_to_dict(e):
    """an estimate with bootstrap in the parsed form of parse_dr4_sky"""
    out = {}
    for view in ('g', 's', 'p'):
        names = WXR.view_names(view, e['groups'])
        bt = e['boot'][view]
        out[view] = {names[i]: dict(n=int(e[view]['n'][i]), c=float(e[view]['gamma_c'][i]), c5=float(bt['c'][0][i]),
                                    c95=float(bt['c'][3][i]), m=float(e[view]['gamma_m'][i]), m5=float(bt['m'][0][i]),
                                    m95=float(bt['m'][3][i])) for i in range(len(names))}
    return out


def print_x2(e, dr4, log, label, dsrc='data/dr4_wx_sky.txt (parsed)'):
    log('')
    log(f'X2 TABLE [{label}]: gamma_ceiling and gamma_matched on EDR3 (16-84) [5th, 95th]; beside each, DR4 from '
        + dsrc)
    for view in ('g', 's', 'p'):
        names = WXR.view_names(view, e['groups'])
        bt = e['boot'][view]
        E = e[view]
        for i in range(len(names)):
            d = dr4.get(view, {}).get(names[i])
            dtxt = (f'DR4 ceiling {d["c"]:.4f} [{d["c5"]:.4f}, {d["c95"]:.4f}] matched {d["m"]:.4f} [{d["m5"]:.4f}, {d["m95"]:.4f}] n {d["n"]}'
                    if d else 'DR4: no bin of this name')
            log(f'  [{view}] {names[i]:>20s} n {E["n"][i]:6d} | EDR3 ceiling {WXR._iv(E["gamma_c"][i], bt["c"], i)} | '
                f'matched {WXR._iv(E["gamma_m"][i], bt["m"], i)} | f {E["f"][i]:.2f} | off {E["d_c"][i]:+.4f} {E["d_m"][i]:+.4f} || {dtxt}')


def x2(P, vtE, gamE, args, log, k5, kE5, exclude):
    dr4 = parse_dr4_sky()
    log('')
    log(f'X2: the read of step R on the EDR3 velocities in EDR3 mode. DR4 record {os.path.relpath(DR4_SKY, ROOT)} '
        f'sha256 {sha256(DR4_SKY)}; parsed bins: ' + ', '.join(f'{v} {len(dr4.get(v, {}))}' for v in ('g', 's', 'p')))
    PE = dict(P)
    PE['vt'], PE['gam'] = vtE, gamE
    log('')
    log('=== X2 MAIN: kE measured, eccentricity index refitted from the EDR3 angles; the complete table of '
        'dr4_wx_read.read_sky in EDR3 mode. LABEL: in this table the variants k_x0.8 and k_x1.25 are a DR4-PART FACTOR, '
        'NOT AN EDR3 NOISE CHECK (they move only the DR4 share of the EDR3 noise); the EDR3 noise sensitivity is the '
        'compact reads kE x 0.8 and kE x 1.25 below')
    with e3_mode():
        res = WXR.read_sky(PE, k5, log, nboot=args.nboot, K=args.K, label='EDR3 READ (kE measured)', kEfive=kE5,
                           exclude=exclude, nboot_var=args.nboot_var, nrefit=args.nrefit)
    em = res['main']
    print_x2(em, dr4, log, 'kE measured, index refitted')
    base = np.isin(P['stratum'], (0, 1))
    Pb = WXR.subset(PE, base)
    rmain = np.nonzero(WXR.main_mask(Pb))[0]
    kb = WXR.k_from_theta(Pb['theta_arcsec'], k5)
    kEb = WXR.k_from_theta(Pb['theta_arcsec'], kE5)
    B_ref = WXR.bank(1_000_000, 101)
    lnvt, gam = np.log(Pb['vt']), Pb['gam']
    log('')
    log('=== X2 FORMAL: kE = 1 (formal EDR3 errors), index refitted')
    with e3_mode():
        ref_f = WXR.Ref(Pb, B_ref, K=args.K, seed=303, k=kb, kE=1.0)
    log(f'  positive-part clips {ref_f.nneg}')
    ef = compact_read(Pb, rmain, ref_f, lnvt, gam, log, 'formal', args.nboot)
    print_x2(ef, dr4, log, 'kE = 1, index refitted')
    del ref_f
    log('')
    log(f'=== X2 HELD: kE measured, index held at {ALPHA_DR4}')
    with e3_mode():
        ref_m = WXR.Ref(Pb, B_ref, K=args.K, seed=303, k=kb, kE=kEb)
    eh = compact_read(Pb, rmain, ref_m, lnvt, gam, log, 'held', args.nboot, ia=ALPHA_DR4)
    print_x2(eh, dr4, log, 'kE measured, index held')
    del ref_m
    for fac in (0.8, 1.25):
        log('')
        log(f'=== X2 EDR3 NOISE SENSITIVITY: kE x {fac} (main sample), index refitted')
        with e3_mode():
            ref_v = WXR.Ref(Pb, B_ref, K=args.K, seed=303, k=kb, kE=fac*kEb)
        log(f'  positive-part clips {ref_v.nneg}')
        ev = compact_read(Pb, rmain, ref_v, lnvt, gam, log, f'kE x {fac}', args.nboot)
        print_x2(ev, dr4, log, f'kE x {fac}, index refitted')
        del ref_v
    return em, ef, eh, dr4


def gap_stat(P, ref, rows, vt, lnvt, ia_c, ia_m, nboot, seed):
    """the gap of the paper's statistic: R_sky = median v~ 6-30 kAU / median
    0.2-2 kAU of the sky; R_ref the same ratio of the reference medians (index
    per sbin as fitted, noise, cut; ceiling = no companions, matched = share
    matched to the tail of each group); gap = R_sky / R_ref; [5th, 95th] over
    resamples of the pairs WITH THE REFERENCE (and f) HELD FIXED"""
    rows = np.asarray(rows)
    s = P['s_kau'][rows]
    grp = [rows[(s >= P1_NUM[0]) & (s < P1_NUM[1])], rows[(s >= P1_DEN[0]) & (s < P1_DEN[1])]]
    mc, mm = [], []
    for g in grp:
        h0c = ref_hist(ref, g, ia_c, 0)
        h0m, h1m = ref_hist(ref, g, ia_m, 0), ref_hist(ref, g, ia_m, 1)
        tl = np.array([np.mean(lnvt[g] > WXR.LN_TAIL)])
        f = WXR.match_f(tl, WXR.tail_share(h0m[None]), WXR.tail_share(h1m[None]))
        mc.append(WXR.hist_quantile(h0c[None], 0.5)[0])
        mm.append(WXR.hist_quantile((1 - f)[:, None]*WXR.norm(h0m[None]) + f[:, None]*WXR.norm(h1m[None]), 0.5)[0])
    Rr_c, Rr_m = np.exp(mc[0] - mc[1]), np.exp(mm[0] - mm[1])
    Rs = np.median(vt[grp[0]])/np.median(vt[grp[1]])
    rng = np.random.default_rng(seed)
    b = boot_median(vt[grp[0]], nboot, rng)/boot_median(vt[grp[1]], nboot, rng)
    return dict(n=(len(grp[0]), len(grp[1])), Rs=Rs, Rr_c=Rr_c, Rr_m=Rr_m,
                gc=(Rs/Rr_c, np.percentile(b, 5)/Rr_c, np.percentile(b, 95)/Rr_c),
                gm=(Rs/Rr_m, np.percentile(b, 5)/Rr_m, np.percentile(b, 95)/Rr_m))


def alpha_txt(E):
    return '; '.join(f'{WXR.S_NAMES[s].split(" ")[0]} {E[s]["alpha"][0]:.1f} ({E[s]["alpha"][1]:.1f}-{E[s]["alpha"][2]:.1f})'
                     + (' GRID END' if E[s]['alpha'][5] else '') for s in range(4) if E[s])


def x2_p1(P, vtE, gamE, args, log, k5, kE5):
    """X2 on Paper 1's pairs in BOTH releases (no DR4 read of these pairs
    against this reference exists): compact reads per sample, DR4 mode
    (unchanged dr4_wx_read.Ref) and EDR3 mode (measured kE; main also kE = 1)"""
    log('')
    log('X2 ON PAPER 1\'S PAIRS, both releases. Noise factors k and kE from data/dr4_wx_factors_kke.txt by angular slice: '
        'they were measured on other pairs (the WB5 pairs), not on these. No exclusion list. Eccentricity index fitted per '
        'sample and per release from that release\'s angles.')
    n = len(P['pair'])
    km, kEm = WXR.k_from_theta(P['theta_arcsec'], k5), WXR.k_from_theta(P['theta_arcsec'], kE5)
    B_ref = WXR.bank(1_000_000, 101)
    t1 = time.time()
    refD = WXR.Ref(P, B_ref, K=args.K, seed=303, k=km, kE=kEm)
    with e3_mode():
        refE = WXR.Ref(P, B_ref, K=args.K, seed=303, k=km, kE=kEm)
        refF = WXR.Ref(P, B_ref, K=args.K, seed=303, k=km, kE=1.0)
        refV = {fac: WXR.Ref(P, B_ref, K=args.K, seed=303, k=km, kE=fac*kEm) for fac in (0.8, 1.25)}
    log(f'  references on all {n} pairs (K {args.K}) built in {time.time() - t1:.1f} s; positive-part clips: DR4 mode {refD.nneg}, '
        f'EDR3 measured {refE.nneg}, EDR3 formal {refF.nneg}, EDR3 kE x 0.8 {refV[0.8].nneg}, kE x 1.25 {refV[1.25].nneg}')
    lnD, lnE = np.log(P['vt']), np.log(vtE)
    S = samples_for(P, 'p1')
    eD, eE, alphas = {}, {}, {}
    ef = None
    specs = WXR.ref_specs()
    gaps = []
    for sname, msk in S.items():
        rows = np.nonzero(msk)[0]
        nb = args.nboot if sname == 'main' else max(1, args.nboot//2)
        log('')
        log(f'=== p1 sample "{sname}": {len(rows)} pairs; {nb} resamples')
        eD[sname] = compact_read(P, rows, refD, lnD, P['gam'], log, f'{sname} DR4 mode', nb)
        log(f'    DR4 index fitted (ceiling): {alpha_txt(eD[sname]["E_c"])}')
        log(f'    DR4 index fitted (matched): {alpha_txt(eD[sname]["E_m"])}')
        with e3_mode():
            eE[sname] = compact_read(P, rows, refE, lnE, gamE, log, f'{sname} EDR3 mode, kE measured', nb)
        log(f'    EDR3 index fitted (ceiling): {alpha_txt(eE[sname]["E_c"])}')
        log(f'    EDR3 index fitted (matched): {alpha_txt(eE[sname]["E_m"])}')
        alphas[sname] = [float(specs[i][1]) for i in eD[sname]['ia_c']]
        dd = est_to_dict(eD[sname])
        print_x2(eE[sname], dd, log, f'p1 {sname}, EDR3 kE measured, index refitted',
                 dsrc='p1\'s own DR4-mode read of this run (never WB5\'s record)')
        if sname == 'main':
            with e3_mode():
                ef = compact_read(P, rows, refF, lnE, gamE, log, 'main EDR3 mode, kE = 1', nb)
            log(f'    EDR3 formal index fitted (ceiling): {alpha_txt(ef["E_c"])}')
            print_x2(ef, dd, log, 'p1 main, EDR3 kE = 1, index refitted', dsrc='p1\'s own DR4-mode read of this run')
        ev = {}
        for fac in (0.8, 1.25):
            with e3_mode():
                ev[fac] = compact_read(P, rows, refV[fac], lnE, gamE, log, f'{sname} EDR3 mode, kE x {fac}', nb)
            log(f'    EDR3 kE x {fac} index fitted (ceiling): {alpha_txt(ev[fac]["E_c"])}')
            print_x2(ev[fac], dd, log, f'p1 {sname}, EDR3 kE x {fac} (noise sensitivity), index refitted',
                     dsrc='p1\'s own DR4-mode read of this run')
        for rel, ref, vt, ln, e in (('DR4', refD, P['vt'], lnD, eD[sname]), ('EDR3', refE, vtE, lnE, eE[sname]),
                                    ('EDR3 kE x 0.8', refV[0.8], vtE, lnE, ev[0.8]),
                                    ('EDR3 kE x 1.25', refV[1.25], vtE, lnE, ev[1.25])):
            g = gap_stat(P, ref, rows, vt, ln, e['ia_c'], e['ia_m'], nb, 991)
            gaps.append((sname, rel, g))
    log('')
    log('THE GAP OF THE PAPER\'S STATISTIC: R_sky = median v~ 6-30 kAU / median 0.2-2 kAU; R_ref = the same ratio in the '
        'Newtonian reference of that release (index per bin as fitted, noise, cut); gap = R_sky / R_ref, [5th, 95th] over '
        'resamples of the pairs with the reference held fixed (its own Monte Carlo and fit uncertainty not included). '
        'For orientation, the paper: 1.060 against a model 1.010 to 1.020.')
    for sname, rel, g in gaps:
        log(f'  {sname:>5s} {rel:>14s} (n {g["n"][0]} / {g["n"][1]}): R_sky {g["Rs"]:.4f} | R_ref ceiling {g["Rr_c"]:.4f}, '
            f'matched {g["Rr_m"]:.4f} | gap ceiling {g["gc"][0]:.4f} [{g["gc"][1]:.4f}, {g["gc"][2]:.4f}], '
            f'matched {g["gm"][0]:.4f} [{g["gm"][1]:.4f}, {g["gm"][2]:.4f}]')
    log('  X3 below uses, per sample, the index per bin fitted on p1\'s DR4 angles (ceiling fit): '
        + '; '.join(f'{k} {v}' for k, v in alphas.items()))
    del refD, refE, refF, refV
    return eD, eE, ef, alphas


PLAN_IV = {1: (0.947, 0.991), 2: (0.956, 1.015), 3: (0.879, 0.975)}   # DR4 5-95, published in the plan (DR4-OPEN-READ.md)


def readings(em, ef, dr4, log, mock_stat=None, loader='wb5', simulated=False, paired=None):
    """readings 1-3: wb5 decided with the PUBLISHED endpoints PLAN_IV (the
    record's four-decimal endpoints printed beside); p1 with p1's own
    DR4-mode interval. Reading 4: wb5 value printed, controls only if the
    paper's pairs are not run; p1: q123 and all (EDR3 measured noise) control"""
    log('')
    if simulated:
        log('FIXED READINGS EVALUATED ON A SIMULATED SKY (code path only; NOT a reading of the data; the DR4 numbers beside '
            'are ' + ('the real record\'s)' if loader == 'wb5' else 'the simulated sky\'s own DR4-mode read)'))
    if loader == 'p1':
        log('FIXED READINGS 1-3 on Paper 1\'s pairs: p1 main sample, EDR3 against p1\'s OWN DR4-mode 5-95 interval of this run '
            '(the plan\'s published endpoints belong to WB5); numbers = gamma_ceiling, separation bins')
    else:
        log('FIXED READINGS (written before the look; numbers = gamma_ceiling, separation bins, main sample); decided with the '
            'endpoints PUBLISHED in the plan; the record\'s four-decimal endpoints printed beside')
    names = WXR.view_names('s', em['groups'])
    gm, gf = em['s']['gamma_c'], ef['s']['gamma_c']
    d = dr4.get('s', {})

    def iv(i):
        rec = (d[names[i]]['c5'], d[names[i]]['c95'])
        return (PLAN_IV[i] if loader == 'wb5' else rec), rec
    i6 = 2
    (lo6, hi6), rec6 = iv(i6)
    c1 = gf[i6] - gm[i6] >= 0.03
    c2 = lo6 <= gm[i6] <= hi6
    lab = 'plan' if loader == 'wb5' else 'p1 own DR4'
    log(f'  1 "EDR3\'s errors made an excess": formal {gf[i6]:.4f} - measured {gm[i6]:.4f} = {gf[i6] - gm[i6]:+.4f} (>= 0.03: {c1}); '
        f'measured inside {lab} [{lo6:.3f}, {hi6:.3f}] (record [{rec6[0]:.4f}, {rec6[1]:.4f}]): {c2} -> {"MET" if (c1 and c2) else "NOT MET"}')
    inside = []
    above = []
    for i in range(1, 4):
        (lo, hi), rec = iv(i)
        inside.append(lo <= gm[i] <= hi)
        if gm[i] > hi:
            above.append(names[i])
        ptxt = ''
        if paired is not None and i in paired:
            pv = paired[i]
            ptxt = f'; X1 paired median ln(vt_E/vt_D) {pv[0]:+.4f} [{pv[1]:+.4f}, {pv[2]:+.4f}]'
        log(f'    {names[i]:>10s}: EDR3 measured {gm[i]:.4f}; {lab} 5-95 [{lo:.4f}, {hi:.4f}] (record [{rec[0]:.4f}, {rec[1]:.4f}]); '
            f'inside {inside[-1]}{ptxt}' + (' (descriptive: gate G3 failed in this bin)' if i == 3 else ''))
    log(f'  2 "the releases agree" (inside in each wide bin): {"MET" if all(inside) else "NOT MET"}')
    log(f'  3 "EDR3 reads faster beyond its measured noise" (above the upper end in a bin): '
        f'{"MET in " + ", ".join(above) if above else "NOT MET"}')
    if mock_stat is not None:
        if loader == 'p1':
            log('  READING 4 (Paper 1\'s gap): the controlling samples are q123 and all, with EDR3 measured noise')
        for sname, st in mock_stat.items():
            if loader == 'p1' and sname not in ('q123', 'all'):
                continue
            v = ('a matter of the reference' if st >= 1.04 else 'not closed by the reference' if st < 1.03 else 'undecided (1.03-1.04)')
            log(f'  4 Paper 1\'s gap, sample {sname}: X3 Newtonian raw ratio (index per bin from the DR4 angles, '
                f'EDR3 measured noise, cut) {st:.4f} -> {v}'
                + (' (CONTROLS)' if loader == 'p1' else ''))
        if loader != 'p1':
            log('    WB5 value: controls only if the paper\'s pairs are not run')


def sim_both(P, args, log, k5, kE5, seed=4242, comp=0.10):
    """ONE simulated sky with DR4 and EDR3 velocities drawn jointly from the
    nested model (same orbit, same DR4 noise; EDR3 = DR4 + x), conditional on
    the EDR3 selection (rejection, as dr4_wx_read.sim_sky)"""
    k = WXR.k_from_theta(P['theta_arcsec'], k5)
    kE = WXR.k_from_theta(P['theta_arcsec'], kE5)
    Q = WXR.prep(P, k, kE)
    Bt = WXR.bank(1_000_000, 202)
    sampler = WXR.TruthSampler(Bt, 1.6)
    rng = np.random.default_rng(seed)
    N = Q['n']
    vD, gD, vE, gE = (np.empty(N) for _ in range(4))
    todo = np.arange(N)
    specs = [('a', a) for a in ALPHA_DR4]
    for it in range(60):
        q = WXR.qsub(Q, todo)
        idx = sampler.sample(q['sb'], specs, 4, rng)
        uO, uOE, uE = observe_both(q, Bt, idx, rng)
        kv = WXR.kicks(WXR.KICK_MAIN, (len(todo), 4), q['vc'], rng)*(rng.random((len(todo), 4)) < comp)[..., None]
        uO, uOE, uE = uO + kv, uOE + kv, uE + kv
        ok = WXR.passes(q, uE)
        j = np.argmax(ok, 1)
        r = np.arange(len(todo))
        vD[todo], gD[todo] = WXR.vt_gam(uO[r, j])
        vE[todo], gE[todo] = WXR.vt_gam(uOE[r, j])
        todo = todo[~ok.any(1)]
        if len(todo) == 0:
            break
    log(f'SIMULATED SKY: Newton, index {ALPHA_DR4}, companions {comp} (main kick), k and kE of the factor file, seed {seed}; '
        f'never passing {len(todo)}')
    return vD, gD, vE, gE


def sky(args, log, simulated):
    t0 = time.time()
    k5, kE5 = factors(args.kfile)
    log(f'factor file {os.path.relpath(args.kfile, ROOT)} sha256 {sha256(args.kfile)}: k {k5}, kE {kE5}')
    exclude = WXR.read_exclude(args.exclude) if args.exclude else None
    if args.exclude:
        log(f'exclusion list {os.path.relpath(args.exclude, ROOT)} sha256 {sha256(args.exclude)}: {len(exclude)} ids')
    if simulated and args.synthetic:
        P, src, vel = WXR.synth_pairs(), 'synthetic pairs (synth_pairs seed 7)', None
    else:
        P, src, vel = load(args.loader, keep_velocities=not simulated)
    log(f'pairs: {src}; {len(P["pair"])} pairs')
    P = prepare_p(P, log)
    if simulated:
        P['vt'], P['gam'], vtE, gamE = sim_both(P, args, log, k5, kE5)
        log('SKYTEST: the real vt and gam are NOT loaded; DR4 and EDR3 velocities are simulated')
    elif args.loader == 'p1':
        vtE, gamE = np.asarray(P['vt_e'], dtype=np.float64), np.asarray(P['gam_e'], dtype=np.float64)
        nf = int(np.sum(np.isfinite(vtE) & np.isfinite(gamE)))
        log(f'p1: DR4 vt, gam and EDR3 vt_e, gam_e straight from the loader (catalogue DR2 radial velocities in the '
            f'perspective term); EDR3 finite for {nf} of {len(vtE)}')
        if nf != len(vtE):
            raise SystemExit('STOP: non-finite EDR3 velocities')
    else:
        if not check_dr4_identity(P, vel, log):
            raise SystemExit('STOP: the builder does not reproduce the DR4 velocities; EDR3 velocities not formed')
        vtE, gamE = edr3_velocities(P, vel)
        nf = int(np.sum(np.isfinite(vtE) & np.isfinite(gamE)))
        log(f'EDR3 vt and gam formed with the loader\'s builder; finite for {nf} of {len(vtE)}')
        if nf != len(vtE):
            raise SystemExit('STOP: non-finite EDR3 velocities')
    r1 = x1(P, vtE, log, nboot=args.nboot, loader=args.loader, simulated=simulated)
    args_m = argparse.Namespace(**vars(args))
    if args.loader == 'p1':
        eD, eE, ef, alphas = x2_p1(P, vtE, gamE, args, log, k5, kE5)
        S1 = samples_for(P, 'p1')
        x1_expected(P, r1, S1, alphas, k5, kE5, log)
        mo = mock(args_m, log, P=P, src=src, kfile=args.kfile, alphas=alphas)
        ms = {s: v['(iv) + cut, EDR3 measured'][2] for s, v in mo.items()}
        readings(eE['main'], ef, est_to_dict(eD['main']), log, ms, 'p1', simulated, r1['main']['paired'])
    else:
        mm = WXR.main_mask(P)
        S1 = {'main': mm, 'Q1 only': mm & (P['stratum'] == 0), 'Q2 only': mm & (P['stratum'] == 1)}
        x1_expected(P, r1, S1, {k: ALPHA_DR4 for k in S1}, k5, kE5, log)
        em, ef, eh, dr4 = x2(P, vtE, gamE, args, log, k5, kE5, exclude)
        mo = mock(args_m, log, P=P, src=src, kfile=args.kfile)
        ms = {s: v['(iv) + cut, EDR3 measured'][2] for s, v in mo.items()}
        readings(em, ef, dr4, log, ms, args.loader, simulated, r1['main']['paired'])
    log(f'{"SKYTEST" if simulated else "SKY"} done in {time.time() - t0:.1f} s')


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['selftest', 'gates', 'mock', 'sky', 'skytest'])
    ap.add_argument('--loader', choices=['wb5', 'p1'], default='wb5')
    ap.add_argument('--synthetic', action='store_true')
    ap.add_argument('--nsky', type=int, default=40)
    ap.add_argument('--K', type=int, default=200)
    ap.add_argument('--K_self', type=int, default=50)
    ap.add_argument('--kfile', default=KFILE)
    ap.add_argument('--exclude', default=None, help='pair ids for the variant exclude_listed; default for loader wb5: '
                    'data/dr4_wx_dflag_pairs.txt (as the DR4 read); none for p1 (other pair ids)')
    ap.add_argument('--alpha', default=None)
    ap.add_argument('--nboot', type=int, default=2000)
    ap.add_argument('--nboot_var', type=int, default=None)
    ap.add_argument('--nrefit', type=int, default=200)
    ap.add_argument('--out', default=None)
    args = ap.parse_args()
    if args.mode == 'sky' and args.synthetic:
        args.mode = 'skytest'
    if args.exclude is None and args.loader == 'wb5' and not args.synthetic and os.path.exists(EXCL):
        args.exclude = EXCL
    lines = []
    t_all = time.time()

    def log(s):
        print(s, flush=True)
        lines.append(s)
    log(f'dr4_wx_e3.py mode {args.mode} (loader {args.loader}); started {utcnow()} (UTC, from the clock)')
    log(f'program calcs/dr4_wx_e3.py SHA-256 {sha256(os.path.abspath(__file__))}')
    log(f'imported calcs/dr4_wx_read.py SHA-256 {_sr} (asserted)')
    log(f'imported calcs/dr4_wx_common.py SHA-256 {_sc} (asserted)')
    log('NOTE: in EDR3 mode the 20-50 kAU number is printed DESCRIPTIVELY: gate G3 at factor 1.10 FAILED there '
        '(1.10 read as 1.064, data/dr4_wx_e3_gates_n200.txt); a boost in that bin is under-read')
    if args.loader == 'p1':
        log('NOTE (p1): an earlier measurement of the two-release difference on these pairs (LEDGER.csv row bin-c28-releases, '
            'calcs/stage4qg_releases.py) gave 1.85, 1.92, 1.90, 1.77 times the nested formal width per separation bin '
            '(quartiles 1-3 pooled), larger than the factors 1.42-1.50 carried over from the WB5 clean pairs; hence the '
            'EDR3 variants kE x 1.25 (and x 0.8) on every p1 sample and the extra X3 line with kE x 1.25')
    tag = '' if args.loader == 'wb5' else '_p1'
    if args.mode == 'selftest':
        selftest(args, log)
        default = f'dr4_wx_e3_selftest{tag}.txt' if not args.synthetic else None
    elif args.mode == 'gates':
        gates(args, log)
        default = (f'dr4_wx_e3_gates_n{args.nsky}.txt' if not args.synthetic else None)
    elif args.mode == 'mock':
        mock(args, log)
        default = f'dr4_wx_e3_mock{tag}.txt'
    elif args.mode == 'skytest':
        sky(args, log, simulated=True)
        default = None if args.synthetic else f'dr4_wx_e3_skytest{tag}.txt'
    else:
        sky(args, log, simulated=False)
        default = f'dr4_wx_e3_sky{tag}.txt'
    log(f'finished {utcnow()}; total run time {time.time() - t_all:.1f} s')
    out = args.out or (os.path.join(ROOT, 'data', default) if default else None)
    if out:
        with open(out, 'w', encoding='ascii', newline='\n') as f:
            f.write('\n'.join(lines) + '\n')
        print(f'written {os.path.relpath(out, ROOT)}')


if __name__ == '__main__':
    main()
