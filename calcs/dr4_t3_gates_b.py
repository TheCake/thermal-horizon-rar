# DR4 Test 3, block B1 (calcs/dr4_t3_spec_B1.md s.3): gates B3, B4, B5,
# run IN-PROCESS inside calcs/stage9i_finealpha.py or calcs/stage9j_stdext.py
# (exec'd at module level when T3MODE=two and T3GATES=1; every name below
# is the host script's). Pass marks fixed in the spec: B3 kept counts per
# separation bin and stratum equal EXACTLY at >= 3 grid cells; B4 main-stream
# arrays identical (hashes); B5 loader arrays identical (hashes).
# Output: data/dr4_t3_gates_B_part_{9i|9j}.txt (read by
# calcs/dr4_t3_gates_b_cmp.py into data/dr4_t3_gates_B.txt).
# Command: T3MODE=two T3_TAG=gb T3_TOBS=2.83 T3_DT=0 T3_RHO=1 T3_SIGO=scale:1
#          T3GATES=1 py -X utf8 calcs/stage9i_finealpha.py   (same for 9j)
import hashlib as _hl

_SCR = '9i' if 'A_FINE' in globals() else '9j'
_GF = f'data/dr4_t3_gates_B_part_{_SCR}.txt'
_GL = []
def _rep(s):
    print(s, flush=True); _GL.append(s)

def _h(a):
    a = np.ascontiguousarray(a)
    return _hl.sha256(a.tobytes() + str(a.dtype).encode()
                      + str(a.shape).encode()).hexdigest()

def _cfg(tobs, dt, rho):
    T3.update(two=True, tobs=tobs, dt=dt, rho=rho)
    T3['rho_one'] = _t3_rho_one()

_rep(f"gates B3-B5 in calcs/stage{_SCR}_{'finealpha' if _SCR == '9i' else 'stdext'}.py "
     f"(T3GATES=1), {time.strftime('%Y-%m-%d %H:%M')}")

# ---- B5: loader (t3_load + t3_strata) vs the inline blocks, hashes ----
_ok5 = True
_pairs = [('qmask', _Q['qmasks'][qi], QMASKS[qi]) for qi in range(4)]
for qi in range(4):
    for bi in range(4):
        _pairs.append((f'D2[Q{qi+1},{bi}]', _Q['D2'][qi][bi], STRATA[qi][0][bi]))
        _pairs.append((f'PLs[Q{qi+1},{bi}]', _Q['PLs'][qi][bi], STRATA[qi][1][bi]))
for bi in range(4):
    _pairs.append((f'data_2d[{bi}]', _L['data_2d'][bi], data_2d[bi]))
    _pairs.append((f'noise_pool[{bi}]', _L['noise_pool'][bi], noise_pool[bi]))
for k_, v_ in (('ok', ok), ('s_d', s_d), ('vt_d', vt_d), ('gam_d', gam_d),
               ('sig_S', sig_ok), ('qual', ruwe)):
    _pairs.append((k_, _L[k_], v_))
_n5 = 0
for nm, a_, b_ in _pairs:
    e_ = (_h(a_) == _h(b_))
    _ok5 &= e_; _n5 += 1
    if not e_:
        _rep(f"   B5 mismatch: {nm}")
_rep(f"B5 loader vs inline (strata masks, pools, data histograms, base "
     f"arrays): {_n5} sha256 pairs, {'all identical' if _ok5 else 'MISMATCH'}"
     f"; e.g. Q1 mask {_h(QMASKS[0])[:16]}, D2[Q4,3] "
     f"{_h(STRATA[3][0][3])[:16]} -> {'PASS' if _ok5 else 'FAIL'}")

# ---- B4: main-stream arrays, two-mode (DT=1.43, rho=0.5) vs legacy ----
_seed = 31
T3['two'] = False
_pL = build_pop(_seed)
_cfg(2.83, 1.43, 0.5)
_pT = build_pop(_seed)
def _flat(p):
    out = {}
    for k_, v_ in p.items():
        if k_ == 'comp':
            for kk in (1, 2):
                for k2, v2 in v_[kk].items():
                    out[f'comp{kk}.{k2}'] = v2
        elif k_ == 'pick':
            for bi, v2 in enumerate(v_):
                out[f'pick{bi}'] = v2
        else:
            out[k_] = v_
    return out
_fL, _fT = _flat(_pL), _flat(_pT)
_new = sorted(set(_fT) - set(_fL))
_ok4 = set(_fL) <= set(_fT) and all(_h(_fL[k_]) == _h(_fT[k_]) for k_ in _fL)
_ok4 &= (_new == ['comp1.wO', 'comp1.wdO', 'comp2.wO', 'comp2.wdO', 'h1', 'h2'])
_rep(f"B4 main stream, seed {_seed}: {len(_fL)} legacy arrays hashed in the "
     f"two-epoch build (T_OBS=2.83, DT=1.43, rho=0.5) -> "
     f"{'identical' if _ok4 else 'DIFFERENT'}; arrays only in the two-epoch "
     f"build: {_new} -> {'PASS' if _ok4 else 'FAIL'}")
del _pL, _pT, _fL, _fT

# ---- B3: rho=0, T_OBS=2.83, DT=0: kept counts per s-bin and stratum ----
def _legacy_keep_count(p, prj, PLs, bi, fi, ki, pi, wi, FPM_G):
    # the LEGACY keep mask of one cell, re-typed verbatim from eval_block_g
    smag, vpar, vper = prj
    s_kau = smag/1e3
    b = SBINS[bi]
    idx = np.where((s_kau>=b[0])&(s_kau<b[1]))[0]
    if len(idx) < 500 or len(PLs[bi]) == 0: return None
    sg0 = PLs[bi][p['pick'][bi][idx] % len(PLs[bi])]/4.74047
    g1_i, g2_i = p['gn1'][idx], p['gn2'][idx]
    sk_i = s_kau[idx]
    fcm = FCOMP_GRID[fi]
    cvp = np.zeros(len(idx)); cvq = np.zeros(len(idx))
    mh_tot = np.zeros(len(idx))
    for k in (1, 2):
        c = p['comp'][k]
        act = c['uc'][idx] < fcm
        mh_tot += act*c['mh'][idx]
        cvp += act*c['w'][idx]*c['wd'][idx,0]
        cvq += act*c['w'][idx]*c['wd'][idx,1]
    boost = np.sqrt(1+mh_tot/p['M_s'][idx])
    kwv = KW_GRID[ki]; fpm = FPM_G[pi]; ws = WS2_GRID[wi]
    vp_a = vpar[idx] + kwv*cvp
    vq_a = vper[idx] + kwv*cvq
    if ws == 0.0:
        vp_n = vp_a*boost + g1_i*sg0*fpm
        vq_n = vq_a*boost + g2_i*sg0*fpm
    else:
        sig_eff = np.sqrt((sg0*fpm)**2
                          + (ws/4.74047)**2)
        vp_n = vp_a*boost + g1_i*sig_eff
        vq_n = vq_a*boost + g2_i*sig_eff
    vmag = np.hypot(vp_n, vq_n)
    keep = vmag*4.74047 <= (V0_CEIL/np.sqrt(sk_i)
                            + CS_CEIL*sg0*4.74047)
    return int(keep.sum())

_cfg(2.83, 0.0, 0.0)
assert not T3['rho_one']
_p3 = build_pop(_seed)
_c9 = np.load(f'data/stage7j_cube_full_lker_{_seed}_simple.npy')
_pri = (prior_eta.reshape((1, 2) + (1,)*7)
        + LNPI.reshape((1, 1, 1, 6, 1, 1, 1, 1, 1)))
_bx = np.unravel_index(np.nanargmax(_c9 + _pri), _c9.shape)
_eta, _wr = E_GRID[_bx[1]], WR_GRID[_bx[2]]
_al = 0.5
_tab = 1.0 + _al*(TAB_S-1.0)
_e3 = e_of_x(_p3, _eta, _wr)
_o3 = run(_p3['a_s'], _e3, _p3['psi0'], _p3['f_ip'], _p3['M_s'], _p3['uph'],
          8, 2500, 5, a0=A0_CAN, tab=_tab, lny0=LNY0, dlny=DLNY,
          vp=vp_c(_p3, _e3, _tab))
_prj3 = project(_p3, _o3)
_CELLS = [(0, 0, 0, 0), (3, 1, 3, 0), (5, 2, 5, 1), (2, 1, 4, 1)]   # (fi, ki, pi, wi)
_ok3 = True; _n3 = 0; _ex = []
for qi in range(4):
    _dg = {'cells': {(bi, *c_) for bi in range(4) for c_ in _CELLS}}
    eval_block_two(_p3, _prj3, STRATA[qi][0], STRATA[qi][1], STRATA_O[qi],
                   STRATA[qi][2], STRATA[qi][3], FPM_GRID, SQ_GRID, None,
                   diag=_dg)
    for bi in range(4):
        for c_ in _CELLS:
            kl = _legacy_keep_count(_p3, _prj3, STRATA[qi][1], bi, *c_,
                                    FPM_GRID)
            kt = _dg.get((bi, *c_))
            if kl is None and kt is None:
                continue
            _n3 += 1
            _ok3 &= (kl == kt)
            if len(_ex) < 3 and kl is not None:
                _ex.append(f"Q{qi+1} bin {bi} cell {c_}: {kt} vs {kl}")
            if kl != kt:
                _rep(f"   B3 mismatch Q{qi+1} bin {bi} cell {c_}: two {kt} "
                     f"vs legacy {kl}")
_rep(f"B3 rho=0, T_OBS=2.83, DT=0 (seed {_seed}, simple, alpha={_al}, "
     f"eta={_eta}, wr={_wr}): kept counts per s-bin and stratum at "
     f"{len(_CELLS)} grid cells (fi, ki, pi, wi) {_CELLS}: {_n3} comparisons "
     f"(two-epoch vs legacy re-typed), {'all equal' if _ok3 else 'UNEQUAL'}"
     f"; e.g. {'; '.join(_ex)} -> {'PASS' if _ok3 else 'FAIL'}")

with open(_GF, 'w', encoding='utf-8') as _f:
    _f.write("\n".join(_GL) + "\n")
print(f"saved: {_GF}")
