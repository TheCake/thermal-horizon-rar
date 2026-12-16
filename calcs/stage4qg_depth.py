"""Stage 4QG (calcs/stage4qg_spec.md, section "The model term"): the depth
term of the stratified forward model, as a helper of calcs/stage4qg_run.py.

The two stars of a pair lie at different distances while one distance is
used for both. With z = distance of star 2 minus distance of star 1, s the
projected separation and V the systemic tangential velocity, the relative
velocity computed with the one distance gets the added vector -(z/s) *
V*theta along the systemic proper motion (theta = s over the distance). In
units of the pair's velocity scale v_c this is -zeta*kappa, zeta = z/s,
kappa = V*theta/v_c.

The plan's term, for a simulated pair k matched to the real pair i that
gives its noise (same stratum, same separation bin, same pick index):
  zeta_k  = z_k / s_k             from the simulated orbit and orientation
  kappa_k = q_i * s_k^1.5         q_i = kappa_i / s_i^1.5 of the real pair
  psi_i   = angle from the separation vector to the systemic proper motion
            of the real pair
  added to the scaled relative velocity, in the frame (along the
  separation, across it):  -zeta_k * kappa_k * (cos psi_i, sin psi_i)
before the noise is added, and so before the selection and the histogram.
No free parameter.

NOT included (plan): the turn of the axes and the radial-velocity term
inside the model's selection step (the catalogue was cut on the plain
difference), and the radial-velocity term of the pairs without a catalogue
radial velocity.

Where things come from:
- the real pairs: the function own() of calcs/stage4qf_depthfree.py, taken
  from its source text and executed here unchanged (with its helper triad()
  and its three definitions FILL, f8all, rvcol). own(True) gives, for every
  kept pair, the systemic proper motion as the mean of the two stars in the
  common frame (ax, ay), the separation unit vector (sux, suy; star 2 minus
  star 1; east, north), the parallax, the angular separation th and the
  velocity scale vc.
- the simulated pairs: project() of the fit script forms the 3-D relative
  position s3 (star 2 minus star 1, the same convention as the relative
  velocity v3 = its time derivative) and removes its component along the
  line-of-sight unit vector los. That component, z = s3 . los, is what the
  replacement of project() returns as a fourth array. Convention: los points
  from the observer to the pair, so z > 0 = star 2 farther. Then b2 =
  los x b1 of project() is the direction reached from the separation
  direction b1 by a turn in the sense east -> north (east x north = outward),
  the sense in which psi is measured on the real sky.
- the match: the evaluator picks, for the simulated pairs idx of separation
  bin bi, the real pair pk_ = p['pick'][bi][idx] % len(PLs[bi]) of the pool
  PLs[bi] = sig_ok[m], m = (s_d in bin) & (stratum mask). register() builds
  q, cos psi, sin psi with the same m and checks sig_ok[m] against PLs[bi]
  element by element; depth() indexes them with the same pk_. No random
  number is drawn.
- units: at the point where the noise is added the evaluator's velocities
  are in AU/yr and v_c = 2 pi sqrt(M_s/smag) AU/yr is the simulated pair's
  velocity scale (the histogram is filled with speed / v_c). The added vector
  in AU/yr is therefore the scaled vector times v_c.

Switch S4QG_DEPTH_SCALE (default 1) multiplies the added vector; 0 gives the
term multiplied by zero (check G2).

Also here: the reduced grids of the checks (reduced_grid), used by
calcs/stage4qg_run.py with S4QG_REDUCED.
"""
import os

import numpy as np

SCALE = float(os.environ.get('S4QG_DEPTH_SCALE', '1'))
STATE = {}
POOLS = {}        # id(list of pools) -> (the list, [(q, cos psi, sin psi) per bin])
CAPTURE = None    # a list = every call of depth() appends its arrays (checks only)
DEPTHFREE = 'calcs/stage4qf_depthfree.py'

NOTE = [
    "STAGE 4QG: the depth term is ON in the forward model "
    f"(calcs/stage4qg_depth.py, factor {SCALE:g}): every simulated pair gets "
    "the added vector -zeta*kappa*(cos psi, sin psi) in units of its velocity "
    "scale, zeta from its own orbit, kappa and psi from the real pair that "
    "gives its noise.",
    "NOT included: the turn of the axes and the radial-velocity term inside "
    "the model's selection step (the catalogue was cut on the plain "
    "difference), and the radial-velocity term of the pairs without a "
    "catalogue radial velocity.",
    "",
]


def _piece(src, start, end):
    """the text of src from the one occurrence of start up to the one
    following occurrence of end (end not included)"""
    assert src.count(start) == 1, (start, src.count(start))
    a = src.index(start)
    b = src.index(end, a)
    return src[a:b]


def setup(d, ok, s_d, Mtot_d, sig_ok, SBINS):
    """the real pairs' q, cos psi, sin psi (kept pairs, catalogue order)"""
    import dr4_t3_loader as LDR
    src = open(DEPTHFREE, encoding='utf-8').read()
    ns = dict(np=np, d=d, ok=ok, LDR=LDR)
    for start, end in (
            ("FILL = 1e19\n", "lines = []"),
            ("f8all = lambda k_:", "\n\n\n# ----"),
            ("def triad(ra, de):\n", "\n\n\ndef sample_zeta("),
            ("def own(rot):\n", "\n\n\nO0, O1 = own(False), own(True)\n")):
        exec(_piece(src, start, end), ns)
    O1 = ns['own'](True)
    assert np.array_equal(O1['s'], s_d) and np.array_equal(O1['M'], Mtot_d), \
        'stage4qg_depth: own() is not on the kept pairs of the fit script'
    amod = np.hypot(O1['ax'], O1['ay'])          # systemic proper motion, mas/yr
    ux, uy = O1['ax']/amod, O1['ay']/amod
    # plan: kappa_i = (systemic tangential velocity * angular separation)
    #                 / (velocity scale), all three of the real pair
    kappa = (4.74047/O1['plx']*amod)*O1['th']/O1['vc']
    # plan: q_i = kappa_i / s_i^1.5 (s in kAU)
    q = kappa/s_d**1.5
    # plan: psi_i = the angle from the separation vector to the systemic
    # proper motion (turn in the sense east -> north)
    cpsi = O1['sux']*ux + O1['suy']*uy
    spsi = O1['sux']*uy - O1['suy']*ux
    for a_ in (kappa, q, cpsi, spsi):
        assert a_.shape == s_d.shape and np.all(np.isfinite(a_))
    STATE.clear()
    STATE.update(s_d=s_d, Mtot_d=Mtot_d, sig_ok=sig_ok, SBINS=list(SBINS),
                 kappa=kappa, q=q, cpsi=cpsi, spsi=spsi, amod=amod,
                 vc=O1['vc'], n=int(s_d.size))
    POOLS.clear()


def register(PLs, pm):
    """the pools of q, cos psi, sin psi that go with the noise pools PLs of
    the pairs pm (a stratum mask or all pairs): the same mask per separation
    bin as build_stratum() of the fit script, checked element by element"""
    s_d, sig_ok = STATE['s_d'], STATE['sig_ok']
    pools = []
    for bi, b in enumerate(STATE['SBINS']):
        m = (s_d >= b[0]) & (s_d < b[1]) & pm
        assert np.array_equal(sig_ok[m], PLs[bi]), \
            f'stage4qg_depth: pool {bi} is not sig_ok[m]'
        pools.append((STATE['q'][m], STATE['cpsi'][m], STATE['spsi'][m]))
    POOLS[id(PLs)] = (PLs, pools)


def depth(PLs, bi, pk_, z, s_au, vc):
    """the added vector (along the separation, across it) in AU/yr for the
    simulated pairs of separation bin bi matched to the real pairs pk_ of the
    pool PLs[bi]; z = line-of-sight offset [AU], s_au = projected separation
    [AU], vc = velocity scale of the simulated pair [AU/yr]"""
    ent = POOLS.get(id(PLs))
    assert ent is not None and ent[0] is PLs, \
        'stage4qg_depth: these noise pools were not registered'
    q, c, s = ent[1][bi]
    zeta = z/s_au                       # zeta_k = z_k / s_k
    kap = q[pk_]*(s_au/1e3)**1.5        # kappa_k = q_i * s_k^1.5 (s in kAU)
    ap = -zeta*kap*c[pk_]               # -zeta_k kappa_k cos psi_i (along)
    aq = -zeta*kap*s[pk_]               # -zeta_k kappa_k sin psi_i (across)
    if CAPTURE is not None:
        CAPTURE.append(dict(pools=id(PLs), bi=bi, zeta=zeta, kap=kap,
                            ap=ap, aq=aq))
    return SCALE*(ap*vc), SCALE*(aq*vc)


# ----------------------------------------------------------- replacements
I28 = ' '*28
I8 = ' '*8


def depth_reps(path):
    """the replacements that put the depth term into a fit script; the model
    functions touched (project, eval_block_two, eval_pp_cell_two) have the
    same text in both scripts"""
    n_unpack = {'calcs/stage9i_finealpha.py': 4,
                'calcs/stage9j_stdext.py': 3}[path]
    return [
        # 1. project(): also return z = s3 . los, the line-of-sight offset of
        #    star 2 from star 1 (plan: z_k "from the simulated orbit itself")
        ("    return smag, vpar, vper\n",
         "    zlos = np.sum(s3*los,axis=1)\n"
         "    return smag, vpar, vper, zlos\n",
         1, 'depth 1: project() returns the line-of-sight offset z as well'),
        # 2. every unpacking of the projection takes the fourth array
        ("    smag, vpar, vper = prj\n",
         "    smag, vpar, vper, zlos = prj\n",
         n_unpack, 'depth 2: the evaluators unpack z'),
        # 3. the real pairs' q, cos psi, sin psi in the order of the noise
        #    pools (plan: kappa and psi of the real pair i)
        ("STRATA = [build_stratum(mk) for mk in QMASKS]\n",
         "STRATA = [build_stratum(mk) for mk in QMASKS]\n"
         "import stage4qg_depth as _dq\n"
         "_dq.setup(d, ok, s_d, Mtot_d, sig_ok, SBINS)\n"
         "for _qi in range(4):\n"
         "    _dq.register(STRATA[_qi][1], QMASKS[_qi])\n"
         "_dq.register(noise_pool, ALLM)\n",
         1, 'depth 3: real-pair pools of q, cos psi, sin psi beside the '
            'noise pools'),
        # 4. the added vector of the simulated pairs of this separation bin,
        #    from the SAME real pair pk_ (plan: -zeta_k kappa_k (cos psi_i,
        #    sin psi_i) in units of the velocity scale; here times vc, AU/yr)
        (I8 + "sgO = PLOs[bi][pk_]/4.74047\n",
         I8 + "sgO = PLOs[bi][pk_]/4.74047\n"
         + I8 + "dpx_, dqx_ = _dq.depth(PLs, bi, pk_, zlos[idx], smag[idx], "
                "vc)\n",
         2, 'depth 4: the added vector, once per separation bin '
            '(eval_block_two and eval_pp_cell_two)'),
        # 5. eval_block_two, second noise width 0: added before the noise, to
        #    the selection vector and to the observed vector
        (I28 + "vp_n = vp_a*boost + g1_i*sg0*fs_\n"
         + I28 + "vq_n = vq_a*boost + g2_i*sg0*fs_\n"
         + I28 + "vp_nO = vp_aO*boost + d1_i*sgO*fpm\n"
         + I28 + "vq_nO = vq_aO*boost + d2_i*sgO*fpm\n",
         I28 + "vp_n = vp_a*boost + dpx_ + g1_i*sg0*fs_\n"
         + I28 + "vq_n = vq_a*boost + dqx_ + g2_i*sg0*fs_\n"
         + I28 + "vp_nO = vp_aO*boost + dpx_ + d1_i*sgO*fpm\n"
         + I28 + "vq_nO = vq_aO*boost + dqx_ + d2_i*sgO*fpm\n",
         1, 'depth 5: eval_block_two, branch ws == 0'),
        # 6. eval_block_two, second noise width > 0: the selection vector
        (I28 + "vp_n = vp_a*boost + g1_i*sig_eff\n"
         + I28 + "vq_n = vq_a*boost + g2_i*sig_eff\n"
         + I28 + "sig_effO = np.sqrt((sgO*fpm)**2\n",
         I28 + "vp_n = vp_a*boost + dpx_ + g1_i*sig_eff\n"
         + I28 + "vq_n = vq_a*boost + dqx_ + g2_i*sig_eff\n"
         + I28 + "sig_effO = np.sqrt((sgO*fpm)**2\n",
         1, 'depth 6: eval_block_two, branch ws > 0, selection vector'),
        # 7. eval_block_two, second noise width > 0: the observed vector
        (I28 + "vp_nO = vp_aO*boost + d1_i*sig_effO\n"
         + I28 + "vq_nO = vq_aO*boost + d2_i*sig_effO\n",
         I28 + "vp_nO = vp_aO*boost + dpx_ + d1_i*sig_effO\n"
         + I28 + "vq_nO = vq_aO*boost + dqx_ + d2_i*sig_effO\n",
         1, 'depth 7: eval_block_two, branch ws > 0, observed vector'),
        # 8. eval_pp_cell_two (the synthetic sky of the power test is drawn
        #    from the same model)
        (I8 + "fs_ = fpm if fsq is None else fsq\n"
         + I8 + "vp_n = vp_a*boost + g1_i*sg0*fs_\n"
         + I8 + "vq_n = vq_a*boost + g2_i*sg0*fs_\n"
         + I8 + "vp_nO = vp_aO*boost + d1_i*sgO*fpm\n"
         + I8 + "vq_nO = vq_aO*boost + d2_i*sgO*fpm\n",
         I8 + "fs_ = fpm if fsq is None else fsq\n"
         + I8 + "vp_n = vp_a*boost + dpx_ + g1_i*sg0*fs_\n"
         + I8 + "vq_n = vq_a*boost + dqx_ + g2_i*sg0*fs_\n"
         + I8 + "vp_nO = vp_aO*boost + dpx_ + d1_i*sgO*fpm\n"
         + I8 + "vq_nO = vq_aO*boost + dqx_ + d2_i*sgO*fpm\n",
         1, 'depth 8: eval_pp_cell_two'),
        # 9. the statement of what is and is not included, first lines of
        #    the text output
        ('t0 = time.time()\nP("9',
         't0 = time.time()\nfor _ln in _dq.NOTE:\n    P(_ln)\nP("9',
         1, 'depth 9: the statement of the term in the text output'),
    ]


# ---------------------------------------------------------- reduced grids
# Used only by the checks G2 to G5 (tags starting with c20jg).
#   g2    both fit scripts run from start to end on a small grid:
#         amplitudes 0.0 and 0.3 (9I; the synthetic sky stays at 0.3) and
#         0.7 and 1.2 (9J); FPM 1.2, 3.0 and, through T3_FPMX, 6.0; WS 0.0,
#         0.045, 0.20; every other axis as in the joint grid
#   diag  the joint grid; with T3GATES=1 the fit script stops after its
#         definitions and executes calcs/stage4qg_gates_body.py in place of
#         the gates of the DR4 chain (checks G3, G4, G5)
REDUCED_NAMES = ('g2', 'diag')
FPM_OLD = "FPM_GRID = np.array([1.2, 1.5, 1.8, 2.1, 2.4, 3.0])\n"
FPM_G2 = "FPM_GRID = np.array([1.2, 3.0])\n"
WS_G2 = "WS2_GRID = np.array([0.0, 0.045, 0.20])\n"
GATES_OLD = "exec(open('calcs/dr4_t3_gates_b.py', encoding='utf-8').read())\n"
GATES_NEW = ("exec(open('calcs/stage4qg_gates_body.py', "
             "encoding='utf-8').read())\n")


def reduced_grid(name, path):
    """-> (the WS2_GRID line, the T3_FPMX string, further replacements)"""
    from stage4qg_run import WS_JOINT, FPMX_JOINT
    assert name in REDUCED_NAMES, name
    if name == 'diag':
        return WS_JOINT, FPMX_JOINT, [
            (GATES_OLD, GATES_NEW, 1,
             'diag: the body executed with T3GATES=1')]
    extra = [(FPM_OLD, FPM_G2, 1, 'g2: noise factor')]
    if path == 'calcs/stage9i_finealpha.py':
        extra += [
            ("A_FINE = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])\n",
             "A_FINE = np.array([0.0, 0.3])\n", 1, 'g2: amplitudes of 9I'),
            ("AI_TRUE = 3\n", "AI_TRUE = 1\n", 1,
             'g2: index of the amplitude 0.3 of the synthetic sky'),
        ]
    else:
        extra += [
            ("A_EXT = np.array([0.7, 0.8, 0.9, 1.0, 1.1, 1.2])\n",
             "A_EXT = np.array([0.7, 1.2])\n", 1, 'g2: amplitudes of 9J'),
            ("A_FULL = np.concatenate([np.arange(0, 0.61, 0.1), A_EXT])\n",
             "A_FULL = np.concatenate([np.array([0.0, 0.3]), A_EXT])\n", 1,
             'g2: all amplitudes'),
            (' '*16 + "(7, 4, 6, ", ' '*16 + "(2, 4, 6, ", 1,
             'g2: expected shape of the 9I table'),
            (' '*12 + "STDX = np.zeros((6, 4, 6, ",
             ' '*12 + "STDX = np.zeros((len(A_EXT), 4, 6, ", 1,
             'g2: shape of the 9J table'),
            ("marg_config(STD9I, [0, 1, 2, 3], 7)",
             "marg_config(STD9I, [0, 1, 2, 3], 2)", 1, 'g2: 9I amplitudes'),
            ("marg_config(STD9I, [0, 1, 2], 7)",
             "marg_config(STD9I, [0, 1, 2], 2)", 1, 'g2: 9I amplitudes'),
            ("A7 = np.arange(0, 0.61, 0.1)\n",
             "A7 = np.array([0.0, 0.3])\n", 1, 'g2: 9I amplitudes'),
            ("marg_config(STDF, [0, 1, 2, 3], 13)",
             "marg_config(STDF, [0, 1, 2, 3], len(A_FULL))", 1,
             'g2: all amplitudes'),
            ("marg_config(STDF, [0, 1, 2], 13)",
             "marg_config(STDF, [0, 1, 2], len(A_FULL))", 1,
             'g2: all amplitudes'),
            ("lnq = np.zeros(13)\n", "lnq = np.zeros(len(A_FULL))\n", 1,
             'g2: all amplitudes'),
            ("for ai in range(13):\n", "for ai in range(len(A_FULL)):\n", 1,
             'g2: all amplitudes'),
        ]
    return WS_G2, '6.0', extra
