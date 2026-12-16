"""Stage 4QH, W7 (calcs/stage4qh_spec.md, addition of 2026-12-16 10:25 UTC):
the fit's own integrator on the near-parabolic component, against the
analytic Kepler state at the same time.

Pieces taken VERBATIM (asserted source selection, nothing imported from a
fit script, which would start a fit):
  calcs/stage9i_finealpha.py  load_tab (L137-140), LNY_U/TAB_S/TAB_B/LNY0/DLNY
                              (L141-143), build_pop (L286-365), e_of_x
                              (L367-374), vp_c (L376-386), project (L388-400),
                              the run call (L877-883) and the import of run
                              (L131-134: stage2b_population.py executed up to
                              '# ---------- validation', as the fit does).
Amplitude 0: tab_a = 1.0 + al*(TAB-1.0) with al = 0.0 (fit L878).
Population: build_pop with this script's own seed (S4QH_KEP_SEED, default
20261216), N = S4QH_KEP_N (default 400,000; the fit uses 500,000), eta = 1.05
(the stage's T3_ETAWR), w_rad = 0.30 only to get >= 100,000 orbits of the
near-parabolic component (membership u_mix < wr is drawn independently of
every orbit property, so the component's orbits are drawn as the fit draws
them at any weight).
Time of the returned state: the kernel (stage2b_population.py L28-51) starts
each orbit at pericenter (angle psi0, speed vp) and takes
nsteps = n_orbits*spo + (long long)(uph*spo) steps of dt = P/spo with
P = sqrt(a^3/M) (yr; AU, Msun, GM = 4 pi^2): elapsed time t = nsteps*P/spo,
mean anomaly mod 2 pi = 2 pi * k/spo, k = trunc(uph*spo). The kernel's own
clock (out[4] = om_rot*t) is checked against this.
Output: data/stage4qh_kepler.txt (env S4QH_KEP_OUT; never overwritten).
"""
import os, sys, time, re
import numpy as np

OUT = os.environ.get('S4QH_KEP_OUT', 'data/stage4qh_kepler.txt')
assert not os.path.exists(OUT), f'{OUT} exists; never overwritten'
SEED = int(os.environ.get('S4QH_KEP_SEED', '20261216'))
NPOP = int(os.environ.get('S4QH_KEP_N', '400000'))
ETA, WR = 1.05, 0.30
NORB, SPO, NEWTON = 8, 2500, 5          # fit L880-881

L_ = []
def P(s=''):
    print(s, flush=True); L_.append(s)
CHECKS = []
def check(name, ok, detail=''):
    CHECKS.append((name, bool(ok)))
    P(f'  CHECK {name}: {"PASS" if ok else "FAIL"}  {detail}')

# ---------- verbatim source selection ----------
FIT = 'calcs/stage9i_finealpha.py'
fsrc = open(FIT, encoding='utf-8').read()
flines = fsrc.split('\n')

def block(first_line, head):
    """lines from first_line (1-based) whose text starts with head, up to
    the line before the next non-indented non-empty line"""
    i = first_line - 1
    assert flines[i].startswith(head), (first_line, flines[i])
    j = i + 1
    while j < len(flines) and (flines[j] == '' or flines[j][0] in ' \t#'):
        j += 1
    while flines[j-1].strip() == '':
        j -= 1
    return '\n'.join(flines[i:j]), (first_line, j)

# the import of run, fit L131-134
assert flines[130] == "src = open('calcs/stage2b_population.py').read()"
assert flines[132] == "exec(src.split('# ---------- validation')[0], ns)"
assert flines[133] == "run = ns['run']"
src = open('calcs/stage2b_population.py').read()
ns = {}
exec(src.split('# ---------- validation')[0], ns)
run = ns['run']
OM_ROT = ns['OM_ROT']
assert os.environ.get('ADAPT', '1') == '1', 'ADAPT must be unset (fit setting)'
assert os.environ.get('SEL_LEGACY') != '1'

g = {'np': np}
pieces = {}
for ln, head in ((137, 'def load_tab(path):'),
                 (286, 'def build_pop(seed):'),
                 (367, 'def e_of_x(p, eta, wr):'),
                 (376, 'def vp_c(p, e_s, tab_a):'),
                 (388, 'def project(p, o):')):
    txt, rng_ = block(ln, head)
    pieces[head] = rng_
    exec(txt, g)
# fit L135 and L141-143, verbatim lines
assert flines[134] == "GM = 4*np.pi**2; A0_CAN = 7.99e-7"
for k in (140, 141, 142):
    assert flines[k].startswith(('LNY_U, TAB_S', '_,     TAB_B', 'LNY0, DLNY')), flines[k]
exec('\n'.join([flines[134]] + flines[140:143]), g)
# stubs the population needs but that do not touch any orbit: the noise pool
# only sets the range of the integer 'pick' draws; T3 legacy (two=False);
# MS_T, MG_T (fit L160-163) only enter the companion slots
exec('\n'.join(flines[159:163]), g)
g['T3'] = dict(two=False)
g['SBINS'] = [(0.2,2),(2,6),(6,20),(20,50)]
g['noise_pool'] = [np.ones(1000)]*4
g['N'] = NPOP
build_pop, e_of_x, vp_c, project = (g['build_pop'], g['e_of_x'],
                                    g['vp_c'], g['project'])
GM, A0_CAN, LNY0, DLNY = g['GM'], g['A0_CAN'], g['LNY0'], g['DLNY']

P('Stage 4QH W7: the fit\'s integrator (stage2b_population.py kernel, as called by')
P('stage9i_finealpha.py L880-882) on the near-parabolic component, against the analytic')
P('Kepler state at the same time. Amplitude 0. Mark (calcs/stage4qh_spec.md W7): PASS if')
P('median relative error of separation and of speed < 0.01, share with error > 0.10 in')
P('either < 0.01, and D < 0.01 for scaled speed and sky-plane angle; FAIL otherwise.')
P(f'pieces taken verbatim from {FIT} (line ranges): ' +
  ', '.join(f'{h.split("(")[0][4:]} L{a}-{b}' for h, (a, b) in pieces.items())
  + ', L135, L141-143, L160-163, run via L131-134')
P(f'population: build_pop seed {SEED} (own), N {NPOP}; eta {ETA}, w_rad {WR}; '
  f'run(..., {NORB}, {SPO}, {NEWTON}, a0=A0_CAN, tab=tab_a, lny0, dlny, vp=vp_c)')
P()

# ---------- population and amplitude 0 ----------
t0 = time.time()
pf = build_pop(SEED)
e_f = e_of_x(pf, ETA, WR)
al = 0.0
tabs = {}
for law, TAB in (('simple', g['TAB_S']), ('BE', g['TAB_B'])):
    tabs[law] = 1.0 + al*(TAB-1.0)            # fit L878
check('tab_a == 1 exactly at amplitude 0 (both families)',
      all(np.all(t == 1.0) for t in tabs.values()) and
      np.array_equal(tabs['simple'], tabs['BE']),
      f'(len {len(tabs["simple"])}; the two families give the same run at 0)')
tab_a = tabs['simple']
vp_f = vp_c(pf, e_f, tab_a)                   # fit L879
o_f = run(pf['a_s'], e_f, pf['psi0'], pf['f_ip'],
          pf['M_s'], pf['uph'], 8, 2500, 5, a0=A0_CAN,
          tab=tab_a, lny0=LNY0, dlny=DLNY, vp=vp_f)   # fit L880-882
t_run = time.time() - t0
P(f'GPU run of {NPOP} orbits: {t_run:.1f} s wall (incl. population)')

a, e, M, psi = pf['a_s'], e_f, pf['M_s'], pf['psi0']
mu = GM*M
radial = pf['u_mix'] < WR
n_rad = int(radial.sum())
check('near-parabolic component: >= 100,000 orbits, e in [0.95, 0.995]',
      n_rad >= 100_000 and e[radial].min() >= 0.95 and e[radial].max() <= 0.995,
      f'(n {n_rad}, e {e[radial].min():.6f} to {e[radial].max():.6f})')
P(f'power-law part: n {int((~radial).sum())}, e {e[~radial].min():.4f} to '
  f'{e[~radial].max():.6f}')

# ---------- time of the returned state ----------
Pyr = np.sqrt(a*a*a/M)                        # kernel L28
k = (pf['uph']*SPO).astype(np.int64)          # (long long)(uph*spo), uph >= 0
nsteps = NORB*SPO + k
t_exp = nsteps*(Pyr/SPO)
t_ker = o_f[:, 4]/OM_ROT
dtt = np.abs(t_ker - t_exp)/Pyr
check('kernel clock out[4]/om_rot = nsteps*P/spo', dtt.max() < 1e-6,
      f'(max |diff|/P {dtt.max():.2e})')
Mmean = 2*np.pi*(k/SPO)                       # mean anomaly mod 2 pi

# ---------- analytic Kepler ----------
def kepler_state(a, e, mu, Mm, psi):
    E = Mm + 0.85*e*np.sign(np.sin(Mm))
    E = np.where(Mm == 0, 0.0, E)
    for _ in range(100):
        f = E - e*np.sin(E) - Mm
        E = E - f/(1 - e*np.cos(E))
    res = np.abs(E - e*np.sin(E) - Mm)
    nu = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
    r = a*(1 - e*np.cos(E))
    p_ = a*(1 - e*e)
    vr = np.sqrt(mu/p_)*e*np.sin(nu)
    vt = np.sqrt(mu/p_)*(1 + e*np.cos(nu))
    th = nu + psi
    x, y = r*np.cos(th), r*np.sin(th)
    vx = vr*np.cos(th) - vt*np.sin(th)
    vy = vr*np.sin(th) + vt*np.cos(th)
    return np.stack([x, y, vx, vy], axis=1), res

an, kres = kepler_state(a, e, mu, Mmean, psi)
check('Kepler solver residual < 1e-12', kres.max() < 1e-12,
      f'(max {kres.max():.2e})')
r_an = np.hypot(an[:, 0], an[:, 1]); v_an = np.hypot(an[:, 2], an[:, 3])
En_an = 0.5*v_an**2 - mu/r_an
h_an = an[:, 0]*an[:, 3] - an[:, 1]*an[:, 2]
dE = np.abs(En_an/(-mu/(2*a)) - 1)
dh = np.abs(h_an/np.sqrt(mu*a*(1-e*e)) - 1)
check('analytic states: energy and angular momentum = the orbit\'s to 1e-10',
      dE.max() < 1e-10 and dh.max() < 1e-10,
      f'(max rel {dE.max():.2e}, {dh.max():.2e})')
# the starting state of the kernel at k = 0 steps = pericenter: the solver
# at M = 0 must give r = a(1-e) and speed = Newtonian pericenter speed
an0, _ = kepler_state(a[:1000], e[:1000], mu[:1000], np.zeros(1000), psi[:1000])
vpN = np.sqrt(GM*M*(1.0+e)/(a*(1.0-e)))       # kernel L31-32 fallback form
d0 = max(np.abs(np.hypot(an0[:, 0], an0[:, 1])/(a[:1000]*(1-e[:1000])) - 1).max(),
         np.abs(np.hypot(an0[:, 2], an0[:, 3])/vpN[:1000] - 1).max())
check('analytic state at M = 0 is the kernel start (rp, Newtonian vp)', d0 < 1e-12,
      f'(max rel {d0:.2e})')
dvp = np.abs(vp_f/vpN - 1)
P(f'vp_c (32-node quadrature, amplitude 0) against Newtonian vp: max rel '
  f'{dvp.max():.2e}, near-parabolic {dvp[radial].max():.2e}')
P()

# ---------- model state ----------
r_mo = np.hypot(o_f[:, 0], o_f[:, 1]); v_mo = np.hypot(o_f[:, 2], o_f[:, 3])
En_mo = 0.5*v_mo**2 - mu/r_mo
unbound = En_mo >= 0
err_r = np.abs(r_mo/r_an - 1); err_v = np.abs(v_mo/v_an - 1)
dEmo = np.abs(En_mo/(-mu/(2*a)) - 1)

# projection of both states with the fit's own project (L388-400)
s_mo, vp_mo, vq_mo = project(pf, o_f)
s_an, vp_an, vq_an = project(pf, an)
def scaled(s, vpar, vper):
    # fit L411 (vc) and L439-445 (vmag/vc, angle), noise-free
    vc = 2*np.pi*np.sqrt(pf['M_s']/s)
    vmag = np.hypot(vpar, vper)
    gm = np.degrees(np.arccos(np.clip(np.abs(vpar)/np.maximum(vmag, 1e-12), 0, 1)))
    return vmag/vc, gm
vt_mo, gm_mo = scaled(s_mo, vp_mo, vq_mo)
vt_an, gm_an = scaled(s_an, vp_an, vq_an)

def ksD(x, y):
    x = np.sort(x); y = np.sort(y)
    z = np.concatenate([x, y])
    return float(np.max(np.abs(np.searchsorted(x, z, 'right')/len(x)
                               - np.searchsorted(y, z, 'right')/len(y))))

def stats(m, label):
    n = int(m.sum())
    med_r, med_v = np.median(err_r[m]), np.median(err_v[m])
    big = float(np.mean((err_r[m] > 0.10) | (err_v[m] > 0.10)))
    Dv = ksD(vt_mo[m], vt_an[m]); Dg = ksD(gm_mo[m], gm_an[m])
    sw = m & (s_mo/1e3 >= 0.2) & (s_mo/1e3 < 50)
    sa = m & (s_an/1e3 >= 0.2) & (s_an/1e3 < 50)
    Dv_w = ksD(vt_mo[sw], vt_an[sa]); Dg_w = ksD(gm_mo[sw], gm_an[sa])
    P(f'{label}: n {n}')
    P(f'  median rel error: separation {med_r:.3e}, speed {med_v:.3e}; '
      f'90th pct {np.percentile(err_r[m], 90):.3e}, {np.percentile(err_v[m], 90):.3e}; '
      f'max {err_r[m].max():.3e}, {err_v[m].max():.3e}')
    P(f'  share with error > 0.10 in either: {big:.5f}  '
      f'(> 0.01: {float(np.mean((err_r[m] > 0.01) | (err_v[m] > 0.01))):.5f})')
    P(f'  D scaled speed {Dv:.5f}, D sky-plane angle {Dg:.5f}  '
      f'(both states projected with the fit\'s project; within the fit\'s 0.2-50 kAU, '
      f'each by its own separation: {Dv_w:.5f}, {Dg_w:.5f})')
    P(f'  returned unbound: {int(unbound[m].sum())} ({float(unbound[m].mean()):.2e}); '
      f'median |rel energy error| {np.median(dEmo[m]):.2e}, max {dEmo[m].max():.2e}')
    return med_r, med_v, big, Dv, Dg

P('== near-parabolic component (e 0.95 to 0.995), the mark ==')
R = stats(radial, 'near-parabolic, all')
P()
P('== the same split in three eccentricity ranges ==')
for lo_, hi_ in ((0.95, 0.97), (0.97, 0.99), (0.99, 0.995)):
    stats(radial & (e >= lo_) & (e < hi_ if hi_ < 0.995 else e <= hi_),
          f'near-parabolic, e {lo_}-{hi_}')
P()
P('== control: the power-law part (e < 0.95) ==')
stats(~radial, 'power-law part')
P()

# extra: analytic orbit from the kernel's ACTUAL starting state (vp_c)
rp = a*(1-e)
a_eff = 1.0/(2.0/rp - vp_f**2/mu)
e_eff = 1.0 - rp/a_eff
P_eff = 2*np.pi*np.sqrt(a_eff**3/mu)
Meff = np.mod(2*np.pi*t_exp/P_eff, 2*np.pi)
an2, _ = kepler_state(a_eff, e_eff, mu, Meff, psi)
er2 = np.abs(np.hypot(o_f[:, 0], o_f[:, 1])/np.hypot(an2[:, 0], an2[:, 1]) - 1)
ev2 = np.abs(v_mo/np.hypot(an2[:, 2], an2[:, 3]) - 1)
P('extra: against the Kepler orbit of the kernel\'s actual start (vp from vp_c), '
  'near-parabolic:')
P(f'  median rel error separation {np.median(er2[radial]):.3e}, speed '
  f'{np.median(ev2[radial]):.3e}; share > 0.10 in either '
  f'{float(np.mean((er2[radial] > 0.10) | (ev2[radial] > 0.10))):.5f}')
P()

med_r, med_v, big, Dv, Dg = R
ok = (med_r < 0.01) and (med_v < 0.01) and (big < 0.01) and (Dv < 0.01) and (Dg < 0.01)
P(f'mark inputs: median {med_r:.3e} / {med_v:.3e} (< 0.01), share {big:.5f} (< 0.01), '
  f'D {Dv:.5f} / {Dg:.5f} (< 0.01)')
npass = sum(c[1] for c in CHECKS)
P(f'W7 mark: {"PASS" if ok else "FAIL"}; internal checks {npass} of {len(CHECKS)} passed')

with open(OUT, 'x', encoding='utf-8', newline='\n') as fh:
    fh.write('\n'.join(L_) + '\n')
