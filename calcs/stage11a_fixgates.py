# -*- coding: utf-8 -*-
"""stage11a_fixgates.py -- identity + physics gates for corrections #22/#23
(PREREG-FIX2223.md, committed ea6f9ae BEFORE any fix code).

Modes:
  capture  PRE-EDIT. Records (a) the kernel reference batch through the
           committed stage2b RK4 (modes 1 and 0, spo=2500, n_orbits=8,
           the e-ladder incl. the broken regime -- identity must reproduce
           even the broken trajectories), and (b) the CPU data paths of
           stage7j_marginal and stage9i_finealpha (acceptance templates,
           noise pools, data vectors) -> data/stage11a_ref.npz.
  verify   POST-EDIT. G-ID-K (ADAPT=0 kernel bit-identity vs capture),
           G-ID-S (SEL_LEGACY=1 stage-path bit-identity vs capture),
           G-CONT (containment + edge saturation of the NEW ceiling on
           the 14,071 sample), G-EN (adaptive energy ladder), G-CONV
           (mode-5 BE-table law, adaptive 2500 vs adaptive 20000).

Output appends to data/stage11a_fixgates.txt. Any FAIL exits 1.
"""
import io, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
MODE = sys.argv[1] if len(sys.argv) > 1 else 'verify'
OUT = io.open('data/stage11a_fixgates.txt', 'a', encoding='utf-8')
def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s); OUT.write(s + '\n'); OUT.flush()

REF = 'data/stage11a_ref.npz'
fails = []
def gate(name, cond, msg=''):
    P(f'  {name}: {"PASS" if cond else "FAIL"} {msg}')
    if not cond: fails.append(name)

# ---- shared pieces --------------------------------------------------
def exec_stage2b():
    src = io.open('calcs/stage2b_population.py', encoding='utf-8').read()
    ns = {}
    exec(src.split('# ---------- validation')[0], ns)
    return ns

def kernel_batch(run, mode, tab=None, lny0=0.0, dlny=1.0, a0=None,
                 spo=2500):
    # A1 (2026-10-09): run-1 harness bug -- e was built 2046 long vs 2048
    # for the other arrays, so the kernel read two out-of-bounds e values
    # (undefined, allocation-layout-dependent); every array now shares
    # NE_ACT. Kernel reference rebuilt via the recapkernel mode from the
    # COMMITTED pre-edit stage2b source (git show HEAD:...).
    ELAD = [0.5, 0.9, 0.95, 0.97, 0.98, 0.995]
    per = 341
    NE = per * len(ELAD)
    rng = np.random.default_rng(424242)
    e = np.repeat(ELAD, per)
    a = np.full(NE, 1.0e4); M = np.full(NE, 1.2)
    psi0 = rng.random(NE) * 2 * np.pi
    fip = np.full(NE, 0.7)          # rotating-field path exercised
    uph = rng.random(NE)
    kw = {}
    if tab is not None:
        kw = dict(tab=tab, lny0=lny0, dlny=dlny)
    if a0 is not None:
        kw['a0'] = a0
    return e, a, M, run(a, e, psi0, fip, M, uph, 8, spo, mode, **kw)

def exec_split(path, argv):
    src = io.open(path, encoding='utf-8').read()
    head = src.split('\nN = 500_000')[0]
    old_argv = sys.argv
    sys.argv = argv
    ns = {}
    try:
        exec(compile(head, path, 'exec'), ns)
    finally:
        sys.argv = old_argv
    return ns

def stage_pack(ns):
    return dict(
        s_d=np.asarray(ns['s_d'], float),
        sig_ok=np.asarray(ns['sig_ok'], float),
        vc_ok=np.asarray(ns['vc_ok'], float),
        vt_d=np.asarray(ns['vt_d'], float),
        UNI_B=np.stack(ns['UNI_B']), FLY_B=np.stack(ns['FLY_B']))

ARGV_7J = ['stage7j_marginal.py', 'full', 'photow', '31']
ARGV_9I = ['stage9i_finealpha.py']

# ---- recapkernel: rebuild the kernel reference from the COMMITTED
# pre-edit stage2b (A1); the 7J/9I stage captures are kept unchanged ----
if MODE == 'recapkernel':
    import subprocess
    P('\n==== stage11a recapkernel (A1) ====', time.strftime('%Y-%m-%d %H:%M'))
    src = subprocess.run(
        ['git', 'show', 'HEAD:calcs/stage2b_population.py'],
        capture_output=True, text=True, encoding='utf-8', check=True).stdout
    assert 'int adapt' not in src, 'HEAD stage2b already edited -- wrong ref'
    ns = {}
    exec(src.split('# ---------- validation')[0], ns)
    e, a, M, o1 = kernel_batch(ns['run'], 1)
    _, _, _, o0 = kernel_batch(ns['run'], 0)
    old = dict(np.load(REF))
    old.update(ker_e=e, ker_o1=o1, ker_o0=o0)
    np.savez_compressed(REF, **old)
    P(f'  kernel ref rebuilt from committed source: N={len(e)}, modes 1+0')
    OUT.close(); sys.exit(0)

# ---- capture --------------------------------------------------------
if MODE == 'capture':
    P('\n==== stage11a capture (PRE-EDIT) ====', time.strftime('%Y-%m-%d %H:%M'))
    ns2b = exec_stage2b()
    e, a, M, o1 = kernel_batch(ns2b['run'], 1)
    _, _, _, o0 = kernel_batch(ns2b['run'], 0)
    P(f'  kernel ref: modes 1+0, N={len(e)}, spo=2500 x 8 orbits, fip=0.7')
    ns7 = exec_split('calcs/stage7j_marginal.py', ARGV_7J)
    p7 = stage_pack(ns7)
    P(f'  7J CPU path: n={len(p7["s_d"])} pairs, templates '
      f'{p7["UNI_B"].shape}')
    ns9 = exec_split('calcs/stage9i_finealpha.py', ARGV_9I)
    p9 = stage_pack(ns9)
    P(f'  9I CPU path: n={len(p9["s_d"])} pairs, templates '
      f'{p9["UNI_B"].shape}')
    np.savez_compressed(
        REF, ker_e=e, ker_o1=o1, ker_o0=o0,
        **{f'j7_{k}': v for k, v in p7.items()},
        **{f'i9_{k}': v for k, v in p9.items()})
    P(f'  saved {REF}')
    OUT.close(); sys.exit(0)

# ---- verify ---------------------------------------------------------
P('\n==== stage11a verify (POST-EDIT) ====', time.strftime('%Y-%m-%d %H:%M'))
R = np.load(REF)

# G-ID-K: legacy stepper bit-identity
os.environ['ADAPT'] = '0'
ns2b = exec_stage2b()
_, _, _, o1 = kernel_batch(ns2b['run'], 1)
_, _, _, o0 = kernel_batch(ns2b['run'], 0)
del os.environ['ADAPT']
for tag, new, old in (('mode1', o1, R['ker_o1']), ('mode0', o0, R['ker_o0'])):
    if np.array_equal(new, old):
        gate(f'G-ID-K[{tag}]', True, 'bit-exact')
    else:
        d = np.abs(new - old)
        rel = np.nanmax(d / np.maximum(np.abs(old), 1e-30))
        gate(f'G-ID-K[{tag}]', rel <= 1e-12,
             f'not bit-exact; max rel {rel:.2e} '
             f'({"PASS-DISCLOSED recompile jitter" if rel <= 1e-12 else "VETO"})')

# G-ID-S: legacy-constant stage paths bit-identical
os.environ['SEL_LEGACY'] = '1'
ns7 = exec_split('calcs/stage7j_marginal.py', ARGV_7J)
ns9 = exec_split('calcs/stage9i_finealpha.py', ARGV_9I)
del os.environ['SEL_LEGACY']
for tag, ns in (('7J', ns7), ('9I', ns9)):
    pk = stage_pack(ns)
    pre = 'j7_' if tag == '7J' else 'i9_'
    ok = all(np.array_equal(pk[k], R[pre + k]) for k in pk)
    gate(f'G-ID-S[{tag}]', ok, 'legacy env reproduces capture bit-exact')

# constants cross-check on every wave-1 edited file
WAVE1 = ['stage7j_marginal.py', 'stage9i_finealpha.py', 'stage9j_stdext.py',
         'stage7kb_census.py', 'stage7ka_median.py', 'stage8m_jointcensus.py',
         'stage7jz6_widthshape.py', 'paper1_figures.py']
badc = [f for f in WAVE1
        if not (lambda s: ('else 2.106' in s and 'else 2.0' in s
                           and '2.978/np.sqrt' not in s
                           and '2.8284*' not in s))(
            io.open(f'calcs/{f}', encoding='utf-8').read())]
gate('G-CONST', not badc, f'wave-1 constants uniform ({badc if badc else "8 files"})')

# G-CONT: containment + saturation of the NEW ceiling (data from capture)
ns7n = exec_split('calcs/stage7j_marginal.py', ARGV_7J)   # new defaults
V0, CS = ns7n['V0_CEIL'], ns7n['CS_CEIL']
P(f'  new constants in code: V0_CEIL={V0}, CS_CEIL={CS}')
s_d, sig_ok = R['j7_s_d'], R['j7_sig_ok']
dv = R['j7_vt_d'] * R['j7_vc_ok']
ceil_new = V0 / np.sqrt(s_d) + CS * sig_ok
viol = int(np.sum(dv > 1.015 * ceil_new))
edge = float(np.max((dv - CS * sig_ok) * np.sqrt(s_d)))
gate('G-CONT[contain]', viol == 0,
     f'{viol} of {len(s_d)} pairs outside 1.015x the new window')
gate('G-CONT[saturate]', 2.00 <= edge <= 2.14,
     f'max (dV - 2sig_proj)*sqrt(s) = {edge:.4f} (bar [2.00, 2.14])')

# G-CONT-PM (round-54 condition 5): the full-catalog PM-space statistic
# with POWER -- max over all rows of (dmu - c*sigma_proj) divided by the
# orbital term 0.4442100 * plx1^1.5 * theta^-0.5. The faithful convention
# must return ~1.000; the two wrong conventions must sit visibly off
# (the failing-value table is the gate's record).
from astropy.io import fits as _f2
with _f2.open('data/edr3_binaries.fits.gz', memmap=False) as _hd:
    _d = _hd[1].data
    _g = lambda n: np.asarray(_d[n], dtype=np.float64)
    _dra, _dde = _g('pmra1') - _g('pmra2'), _g('pmdec1') - _g('pmdec2')
    _dmu = np.hypot(_dra, _dde)
    _p1 = _g('parallax1')
    _th = _g('pairdistance') * 3600.0   # the catalog's own theta, arcsec
    _e1a, _e2a = _g('pmra_error1'), _g('pmra_error2')
    _e1d, _e2d = _g('pmdec_error1'), _g('pmdec_error2')
_sp = np.sqrt(np.maximum(_dra**2*(_e1a**2+_e2a**2)
                         + _dde**2*(_e1d**2+_e2d**2), 0)) \
    / np.maximum(_dmu, 1e-12)
_s2d = np.sqrt(_e1a**2+_e2a**2+_e1d**2+_e2d**2)
_orb = 0.4442100 * _p1**1.5 / np.sqrt(np.maximum(_th, 1e-12))
_okm = np.isfinite(_dmu+_orb+_sp) & (_orb > 0) & (_th > 0) & (_p1 > 0)
ROWS = [('faithful: (dmu - 2.0*sig_proj)/orb',
         float(np.nanmax(((_dmu - 2.0*_sp)/_orb)[_okm]))),
        ('wrong-1:  (dmu - 1.4142*sig_2D)/orb  [the retired CS]',
         float(np.nanmax(((_dmu - 1.4142*_s2d)/_orb)[_okm]))),
        ('wrong-2:  dmu/(sqrt2*orb) - escape form, no sigma',
         float(np.nanmax((_dmu/(np.sqrt(2.0)*_orb))[_okm])))]
for nm, v in ROWS:
    P(f'    {nm} = {v:.5f}')
gate('G-CONT-PM', abs(ROWS[0][1] - 1.0) <= 0.02
     and all(abs(v - 1.0) > 0.05 for _, v in ROWS[1:]),
     f'faithful {ROWS[0][1]:.5f} within 2%; wrong conventions '
     f'{ROWS[1][1]:.3f}/{ROWS[2][1]:.3f} visibly off (power shown)')
del _d, _dra, _dde, _dmu, _p1, _th, _e1a, _e2a, _e1d, _e2d, _sp, _s2d, _orb, _okm

# G-EN: adaptive energy ladder (Newton, exact invariant)
ns2b = exec_stage2b()      # ADAPT unset -> adaptive on
run = ns2b['run']; GM = 4.0 * np.pi**2
P('  G-EN ladder (adaptive, spo=2500, 8 orbits, Newton):')
eok = True
for ev in (0.5, 0.9, 0.95, 0.97, 0.98, 0.99, 0.995):
    NE = 2000
    rng = np.random.default_rng(777)
    a = np.full(NE, 1.0e4); M = np.full(NE, 1.2)
    psi0 = rng.random(NE) * 2 * np.pi
    fip = np.zeros(NE); uph = rng.random(NE)
    o = run(a, np.full(NE, ev), psi0, fip, M, uph, 8, 2500, 1)
    r = np.hypot(o[:, 0], o[:, 1])
    E = 0.5 * (o[:, 2]**2 + o[:, 3]**2) - GM * M / r
    E0 = -GM * M / (2 * a)
    rel = np.abs((E - E0) / E0)
    ub = int(np.sum(E >= 0))
    P(f'    e={ev:5.3f}: med {np.median(rel):.2e}  p99 '
      f'{np.percentile(rel, 99):.2e}  unbound {ub}')
    eok &= (np.median(rel) <= 1e-4 and np.percentile(rel, 99) <= 1e-4
            and ub == 0)
gate('G-EN', eok, 'median+p99 |dE/E| <= 1e-4, unbound = 0, through e=0.995')

# G-CONV: mode-5 BE-table law, adaptive 2500 vs adaptive 20000
raw = np.load('data/efe_boost_be_g1p2.npy')
lny, tab = (raw[0], raw[1]) if raw.ndim == 2 else (None, None)
if lny is None:
    gate('G-CONV', False, 'BE table shape unexpected -- resolve before R1')
else:
    A0C = 7.99e-7
    stats = []
    for spo in (2500, 20000):
        e, a, M, o = kernel_batch(run, 5, tab=tab, lny0=lny[0],
                                  dlny=lny[1] - lny[0], a0=A0C, spo=spo)
        vt = np.hypot(o[:, 2], o[:, 3]) / (2 * np.pi * np.sqrt(
            M / np.hypot(o[:, 0], o[:, 1])))
        stats.append((o[:, 6] / a, vt))
    dr = np.abs(np.median(stats[0][0]) - np.median(stats[1][0])) \
        / np.median(stats[1][0])
    qs0 = np.percentile(stats[0][1], [25, 50, 75])
    qs1 = np.percentile(stats[1][1], [25, 50, 75])
    dq = float(np.max(np.abs(qs0 - qs1) / qs1))
    gate('G-CONV', dr <= 0.005 and dq <= 0.005,
         f'med rmax/a rel {dr:.2e}; vtilde quartile max rel {dq:.2e}')

P(f'\nSTAGE11A VERIFY: {"ALL PASS" if not fails else "FAILED: " + str(fails)}')
OUT.close()
sys.exit(1 if fails else 0)
