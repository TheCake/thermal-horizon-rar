# -*- coding: utf-8 -*-
# Stage 4QG (calcs/stage4qg_spec.md), checks G3, G4 and G5 of the depth term.
#
# This text is NOT run by itself. It is executed inside the namespace of
# calcs/stage9i_finealpha.py as transformed by calcs/stage4qg_run.py with
# S4QG_DEPTH=1, S4QG_REDUCED=diag and T3GATES=1: the fit script then stops
# after its definitions and executes this text in place of the gates of the
# DR4 chain. So every function used here (build_pop, e_of_x, vp_c, run,
# project, eval_block_two) is the one the runs of the stage use, with the
# depth term in it. Started by calcs/stage4qg_gates.sh. GPU, a few minutes.
# Writes data/stage4qg_gates_diag.txt (never overwritten).
#
# Everything below was fixed before the first run of this text.
#
# The Newtonian node: realization 31, simple family, eccentricity cell of
# tag c20 (T3_ETAWR), amplitude 0.0, orbits and projection by the calls of
# the main loop of the fit script.
#
# Nuisance node of each quality stratum: the node at which the table of run
# R0 of this stage (tag c20j0s, joint grid, depth term off) is largest at
# amplitude 0 for that stratum (plain maximum of the stored table over
# companion fraction, share of unbound pairs, FPM, wobble scale factor, SQ
# and WS). For information the same with the nodes of tag c20 (old grid).
#
# G3 (size). The scaled velocities that eval_block_two puts into its
# histogram (after noise and selection; recorded by a recording stand-in for
# np.histogram2d; values clipped to 0.021-5.9 as the evaluator clips them,
# which does not move a median) at the stratum's node, with the fourth
# separation bin cut to 20-30 kAU for this check (the matched real pairs stay
# those of the 20-50 pool). R = median over 6-30 kAU / median over 0.2-2 kAU,
# the kept simulated pairs of the four strata pooled, each kept pair
# counting once. Term on = factor 1, off = factor 0 (the same thing as the
# switch off, by check G2). Number: R_on/R_off - 1. PASS if it lies within
# 0.004 of +0.008. Information only: the same per stratum, with the nodes
# of tag c20, with the strata and separation ranges weighted by the numbers
# of real pairs, and the spread over five parts of the population.
#
# G4 (orientation). (a) The median of |zeta| = |z|/s over all 500,000
# simulated pairs of the Newtonian node: PASS needs it between 0.5 and 0.7
# (the orientations of the population are isotropic by construction, which
# gives 0.577). Information only: the same over the pairs inside the
# separation range of the fit (0.2-50 kAU) and per separation bin; a cut on
# projected separation removes pairs seen nearly along the line of sight,
# so these are expected to lie lower and are not part of the mark (fixed
# before the first run, on that reasoning alone).
# (b) The signed added component along the separation,
# -zeta*kappa*cos(psi) in units of the velocity scale, over the simulated
# pairs inside the separation range, for each stratum (its own matched real
# pairs): mean and Monte Carlo error (standard deviation over root n).
# PASS needs |mean| at most 3 errors in each of the four strata.
#
# G5 (real pairs). The medians of kappa of the real pairs as
# calcs/stage4qg_depth.py computes it, in the bins of x = s/(7.03 kAU *
# sqrt(Mtot)) of stage 4QC, [0.85, 1.5), [1.5, 3), [3, 10) (median
# separations near 9, 16, 30 kAU), against the three medians printed in
# data/stage4qc_geometry.txt (second table, "median kappa_geo"). PASS if
# each is within 10 percent.

_t0g = time.time()
assert T3['two'] and '_dq' in globals(), \
    'this text needs the depth term on (S4QG_DEPTH=1)'
assert _dq.SCALE == 1.0, 'S4QG_DEPTH_SCALE must be unset or 1 here'
_OUTP = os.environ.get('S4QG_DIAG_OUT', 'data/stage4qg_gates_diag.txt')
assert not os.path.exists(_OUTP), f'{_OUTP} exists; nothing is overwritten'
_GL = []


def _o(s=''):
    print(s, flush=True)
    _GL.append(s)


_SEED, _LAW = 31, 'simple'
_R0TAB = 'data/stage9i_tables_t3c20j0s_31_simple.npz'
_C20TAB = 'data/stage9i_tables_t3c20_31_simple.npz'
_ORIG = dict(FCOMP_GRID=FCOMP_GRID, FFLY_GRID=FFLY_GRID, KW_GRID=KW_GRID,
             WS2_GRID=WS2_GRID, SBINS=SBINS)
_SB30 = [(0.2, 2), (2, 6), (6, 20), (20, 30)]
_NSTR = 4

_o("STAGE 4QG, checks G3, G4, G5 of the depth term (plan calcs/stage4qg_spec.md;"
   " definitions at the head of calcs/stage4qg_gates_body.py)")
_o("run " + time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())
   + f"; realization {_SEED}, {_LAW} family, eta {T3['etawr'][0]}, "
     f"near-parabolic weight {T3['etawr'][1]}, amplitude 0.0 (Newtonian node)."
     " EDR3 only; no DR4 table read.")
_o("Not in the model term: the turn of the axes and the radial-velocity term "
   "inside the model's selection step (the catalogue was cut on the plain "
   "difference), and the radial-velocity term of the pairs without a "
   "catalogue radial velocity.")
_o("")

# ------------------------------------------- the population, Newtonian node
_pf = build_pop(_SEED)
_eta, _wr = T3['etawr']
_e_f = e_of_x(_pf, _eta, _wr)
_al = 0.0
_tab_a = 1.0 + _al*(TAB_S-1.0)
_vp_f = vp_c(_pf, _e_f, _tab_a)
_o_f = run(_pf['a_s'], _e_f, _pf['psi0'], _pf['f_ip'],
           _pf['M_s'], _pf['uph'], 8, 2500, 5, a0=A0_CAN,
           tab=_tab_a, lny0=LNY0, dlny=DLNY, vp=_vp_f)
_prj = project(_pf, _o_f)
assert len(_prj) == 4
_skau = _prj[0]/1e3
_inr = (_skau >= 0.2) & (_skau < 50.0)
_o(f"population: {len(_skau)} simulated pairs, {int(_inr.sum())} with projected "
   f"separation in 0.2-50 kAU ({(time.time()-_t0g)/60:.1f} min)")


def _nodes(path, nf, nw):
    """per stratum: the node where the stored table is largest at amplitude 0"""
    z = np.load(path)
    assert float(z['A_FINE'][0]) == 0.0
    assert np.array_equal(z['FPM'], FPM_G9[:nf]), (z['FPM'], FPM_G9)
    S0 = z['STD'][0]
    assert S0.shape == (4, len(_ORIG['FCOMP_GRID']), len(_ORIG['FFLY_GRID']),
                        nf, len(_ORIG['KW_GRID']), len(SQ_GRID), nw), S0.shape
    res = []
    for qi in range(_NSTR):
        fi, yi, pi, ki, si, wi = (int(v) for v in np.unravel_index(
            int(np.argmax(S0[qi])), S0[qi].shape))
        res.append(dict(fc=float(_ORIG['FCOMP_GRID'][fi]),
                        ff=float(_ORIG['FFLY_GRID'][yi]),
                        fpm=float(FPM_G9[pi]), kw=float(_ORIG['KW_GRID'][ki]),
                        sq=float(SQ_GRID[si]),
                        ws=float(_ORIG['WS2_GRID'][wi])))
    return res


def _kept(qi, nd, scale, sbins):
    """the scaled velocities eval_block_two puts into its histogram, one
    array per separation bin of sbins, at the one node nd, with the depth
    term multiplied by scale"""
    g = globals()
    rec = []
    h2 = np.histogram2d

    def _rec(x, y, bins=None):
        rec.append(np.array(x))
        return h2(x, y, bins=bins)
    g.update(FCOMP_GRID=np.array([nd['fc']]), FFLY_GRID=np.array([nd['ff']]),
             KW_GRID=np.array([nd['kw']]), WS2_GRID=np.array([nd['ws']]),
             SBINS=sbins)
    _dq.SCALE = scale
    np.histogram2d = _rec
    try:
        eval_block_two(_pf, _prj, STRATA[qi][0], STRATA[qi][1], STRATA_O[qi],
                       STRATA[qi][2], STRATA[qi][3], np.array([nd['fpm']]),
                       np.array([nd['sq']]), _t3_fs(qi))
    finally:
        np.histogram2d = h2
        _dq.SCALE = 1.0
        g.update(_ORIG)
    assert len(rec) == len(sbins), (len(rec), 'a separation bin was skipped')
    return rec


def _wmed(x, w):
    o = np.argsort(x)
    c = np.cumsum(w[o])
    return float(x[o][np.searchsorted(c, 0.5*c[-1])])


def _ndata(qi, lo, hi):
    return int(np.count_nonzero(QMASKS[qi] & (s_d >= lo) & (s_d < hi)))


def _g3(nodes, label):
    recs = {sc: [_kept(qi, nodes[qi], sc, _SB30) for qi in range(_NSTR)]
            for sc in (0.0, 1.0)}
    res = {}
    for sc in (0.0, 1.0):
        cl = np.concatenate([r[0] for r in recs[sc]])
        wd = np.concatenate([np.concatenate([r[2], r[3]]) for r in recs[sc]])
        res[sc] = (float(np.median(wd)/np.median(cl)), float(np.median(cl)),
                   float(np.median(wd)), cl.size, wd.size)
    val = res[1.0][0]/res[0.0][0] - 1.0
    _o(f"  {label}: pooled over the four strata")
    for sc, nm in ((0.0, 'term off (factor 0)'), (1.0, 'term on  (factor 1)')):
        r = res[sc]
        _o(f"    {nm}: median 0.2-2 kAU {r[1]:.5f} ({r[3]} kept pairs), "
           f"median 6-30 kAU {r[2]:.5f} ({r[4]} kept pairs), ratio {r[0]:.5f}")
    _o(f"    ratio on / ratio off - 1 = {val:+.5f}")
    # information: per stratum
    for qi in range(_NSTR):
        rr = []
        for sc in (0.0, 1.0):
            r = recs[sc][qi]
            rr.append(float(np.median(np.concatenate([r[2], r[3]]))
                            / np.median(r[0])))
        _o(f"    information, Q{qi+1} alone: ratio off {rr[0]:.5f}, on "
           f"{rr[1]:.5f}, on/off - 1 = {rr[1]/rr[0]-1:+.5f}")
    # information: strata and separation ranges weighted by the real pairs
    rw = []
    for sc in (0.0, 1.0):
        xc, wc, xw, ww = [], [], [], []
        for qi in range(_NSTR):
            r = recs[sc][qi]
            for arr, (lo, hi), xs, ws_ in ((r[0], (0.2, 2), xc, wc),
                                          (r[2], (6, 20), xw, ww),
                                          (r[3], (20, 30), xw, ww)):
                xs.append(arr)
                ws_.append(np.full(arr.size, _ndata(qi, lo, hi)/arr.size))
        rw.append(_wmed(np.concatenate(xw), np.concatenate(ww))
                  / _wmed(np.concatenate(xc), np.concatenate(wc)))
    _o(f"    information, weighted by the numbers of real pairs per stratum "
       f"and range (0.2-2; 6-20; 20-30 kAU): ratio off {rw[0]:.5f}, on "
       f"{rw[1]:.5f}, on/off - 1 = {rw[1]/rw[0]-1:+.5f}")
    # information: five parts of the population (the kept pairs are in the
    # order of the population; five contiguous parts of every array)
    parts = []
    for k in range(5):
        rk = []
        for sc in (0.0, 1.0):
            cl = np.concatenate([np.array_split(r[0], 5)[k]
                                 for r in recs[sc]])
            wd = np.concatenate([np.concatenate(
                [np.array_split(r[2], 5)[k], np.array_split(r[3], 5)[k]])
                for r in recs[sc]])
            rk.append(float(np.median(wd)/np.median(cl)))
        parts.append(rk[1]/rk[0] - 1.0)
    _o("    information, the same number on five parts of the population: "
       + ", ".join(f"{v:+.5f}" for v in parts)
       + f" (standard deviation {float(np.std(parts, ddof=1)):.5f}, so about "
         f"{float(np.std(parts, ddof=1))/5**0.5:.5f} on the whole)")
    return val


# ------------------------------------------------------------------- G3
_nodes_r0 = _nodes(_R0TAB, len(FPM_G9), len(_ORIG['WS2_GRID']))
_nodes_c20 = _nodes(_C20TAB, 6, 2)
_o("")
_o("G3 (size): ratio of medians of the scaled velocity, 6-30 kAU over 0.2-2 "
   "kAU, term on over off; mark +0.008 within 0.004")
for _nm, _nn in ((f"nodes of run R0 ({_R0TAB})", _nodes_r0),
                 (f"nodes of tag c20 ({_C20TAB}), information", _nodes_c20)):
    _o(f"  {_nm}:")
    for _qi in range(_NSTR):
        _n = _nn[_qi]
        _o(f"    Q{_qi+1}: companion fraction {_n['fc']}, unbound share "
           f"{_n['ff']}, FPM {_n['fpm']}, wobble scale factor {_n['kw']}, "
           f"SQ {_n['sq']}, WS {_n['ws']}")
_g3_val = _g3(_nodes_r0, "nodes of run R0 (the check)")
_g3_c20 = _g3(_nodes_c20, "nodes of tag c20 (information)")
_g3_ok = abs(_g3_val - 0.008) <= 0.004
_o(f"  ({(time.time()-_t0g)/60:.1f} min)")

# ------------------------------------------------------------------- G4
_o("")
_o("G4 (orientation)")
_dq.CAPTURE = []
for _qi in range(_NSTR):
    _kept(_qi, _nodes_r0[_qi], 1.0, _ORIG['SBINS'])
_cap = _dq.CAPTURE
_dq.CAPTURE = None
assert len(_cap) == 4*_NSTR, len(_cap)
_zeta_in = np.concatenate([c_['zeta'] for c_ in _cap[:4]])
assert _zeta_in.size == int(_inr.sum())
_mz_in = float(np.median(np.abs(_zeta_in)))
_mz_all = float(np.median(np.abs(_prj[3]/_prj[0])))
_g4a = (0.5 <= _mz_all <= 0.7)
_o(f"  (a) median |zeta| over all {len(_skau)} simulated pairs: {_mz_all:.4f} "
   f"(mark: between 0.5 and 0.7; 0.577 for isotropic orientations) -> "
   f"{'PASS' if _g4a else 'FAIL'}")
_o(f"      information: over the {_zeta_in.size} pairs in 0.2-50 kAU "
   f"{_mz_in:.4f}; by separation bin "
   + "; ".join(f"{b_[0]}-{b_[1]} kAU {float(np.median(np.abs(c_['zeta']))):.4f}"
               for b_, c_ in zip(_ORIG['SBINS'], _cap[:4]))
   + f"; share with z > 0 over the pairs in range "
     f"{float(np.mean(_zeta_in > 0)):.4f}")
_g4b = True
_tmax = 0.0
_apall = []
for _qi in range(_NSTR):
    _cs = _cap[4*_qi:4*_qi+4]
    assert all(c_['pools'] == id(STRATA[_qi][1]) for c_ in _cs)
    assert [c_['bi'] for c_ in _cs] == [0, 1, 2, 3]
    _ap = np.concatenate([c_['ap'] for c_ in _cs])
    _aq = np.concatenate([c_['aq'] for c_ in _cs])
    _apall.append(_ap)
    _m, _se = float(np.mean(_ap)), float(np.std(_ap, ddof=1)/np.sqrt(_ap.size))
    _mq, _seq = float(np.mean(_aq)), float(np.std(_aq, ddof=1)
                                           / np.sqrt(_aq.size))
    _t = abs(_m)/_se
    _tmax = max(_tmax, _t)
    _g4b &= (_t <= 3.0)
    _o(f"  (b) Q{_qi+1}: mean added component along the separation "
       f"{_m:+.3e}, Monte Carlo error {_se:.3e} ({_t:.2f} errors; mark at "
       f"most 3) -> {'PASS' if _t <= 3.0 else 'FAIL'}; across the separation "
       f"{_mq:+.3e} +- {_seq:.3e} (information)")
    _o("      size of the added vector in units of the velocity scale, "
       "median (84th percentile) by separation bin: "
       + "; ".join(f"{b_[0]}-{b_[1]} kAU {float(np.median(np.hypot(c_['ap'], c_['aq']))):.4f} "
                   f"({float(np.percentile(np.hypot(c_['ap'], c_['aq']), 84)):.4f})"
                   for b_, c_ in zip(_ORIG['SBINS'], _cs))
       + " (information)")
_apm = np.mean(np.array(_apall), axis=0)
_o(f"      four strata averaged pair by pair: mean {float(np.mean(_apm)):+.3e}"
   f", Monte Carlo error "
   f"{float(np.std(_apm, ddof=1)/np.sqrt(_apm.size)):.3e} (information)")
_g4_ok = _g4a and _g4b

# ------------------------------------------------------------------- G5
_o("")
_o("G5 (real pairs): medians of kappa as calcs/stage4qg_depth.py computes it, "
   "in the bins of x = s/(7.03 kAU*sqrt(Mtot)) of stage 4QC")
_ref = []
_in2 = False
for _ln in open('data/stage4qc_geometry.txt', encoding='utf-8').read().splitlines():
    if _ln.startswith("split at the bin's median kappa_geo"):
        _in2 = True
    _mm = re.match(r"\s+\[([\d.]+), ([\d.]+)\): (\d+) pairs, median "
                   r"kappa_geo ([\d.]+)", _ln)
    if _in2 and _mm:
        _ref.append((float(_mm.group(1)), float(_mm.group(2)),
                     int(_mm.group(3)), float(_mm.group(4))))
_ref = [r_ for r_ in _ref if r_[0] >= 0.85]
assert [r_[:2] for r_ in _ref] == [(0.85, 1.5), (1.5, 3.0), (3.0, 10.0)], _ref
_kap = _dq.STATE['kappa']
_x = s_d/(7.03*np.sqrt(Mtot_d))
_g5_ok = True
_g5_parts = []
for _lo, _hi, _n4, _k4 in _ref:
    _m = (_x >= _lo) & (_x < _hi)
    _md = float(np.median(_kap[_m]))
    _okb = abs(_md/_k4 - 1.0) <= 0.10
    _g5_ok &= _okb
    _g5_parts.append(f"{_md:.5f} vs {_k4}")
    _o(f"  x [{_lo}, {_hi}): {int(_m.sum())} pairs (4QC: {_n4}), median "
       f"separation {float(np.median(s_d[_m])):.2f} kAU, median kappa "
       f"{_md:.5f} against {_k4} (ratio {_md/_k4:.4f}; mark within 10 "
       f"percent) -> {'PASS' if _okb else 'FAIL'}")

_o("")
_o(f"G3 {'PASS' if _g3_ok else 'FAIL'}: ratio of medians 6-30 over 0.2-2 kAU, "
   f"term on over off, {_g3_val:+.5f} at the nodes of run R0 (mark +0.008 "
   f"within 0.004); at the nodes of tag c20 {_g3_c20:+.5f} (information)")
_o(f"G4 {'PASS' if _g4_ok else 'FAIL'}: median |zeta| {_mz_all:.4f} over all "
   f"simulated pairs (mark 0.5 to 0.7; {_mz_in:.4f} over the pairs in 0.2-50 "
   f"kAU, information); mean added component "
   f"along the separation at most {_tmax:.2f} Monte Carlo errors from zero "
   f"in the four strata (mark 3)")
_o(f"G5 {'PASS' if _g5_ok else 'FAIL'}: medians of the real pairs' kappa "
   + ", ".join(_g5_parts) + " of stage 4QC (mark within 10 percent)")
_o(f"({(time.time()-_t0g)/60:.1f} min)")
with open(_OUTP, 'w', encoding='utf-8') as _f:
    _f.write("\n".join(_GL) + "\n")
print(f"saved: {_OUTP}")
