"""WB1 (the DR4 wide-binary test in preparation; design note
private/t3_prep/wb1_build_design_1217.md): helpers that calcs/dr4_wb1_run.py
inserts into calcs/stage9i_finealpha.py by source replacement. Nothing here
runs on its own except the CPU checks of calcs/dr4_wb1_checks.py.

Switches (environment), read at import:
  WB1_SAMPLE   'edr3' (default: Paper 1's 14,071 pairs, as today) | 'cand'
               (the candidate list data/dr4_t3b_sample_candidates.csv with
               forecast DR4 errors and a stand-in data side)
  WB1_STANDIN  'a' (default: every pair at scaled speed 1.0, angle 45 deg) |
               'b' (0.5, 15 deg); cand only
  WB1_DEPTH    'off' (default) | 'own' (the depth term of stage 4QG with the
               real pairs' own systemic proper motions; EDR3 sample only) |
               'dev' (the term with (q, cos psi, sin psi) of development
               pairs, drawn per candidate in the same separation bin)

THE BLIND. In cand mode the catalogue is wrapped at once (blind()): the
proper motions of both stars (pmra, pmdec, pm) read as 0.0 and every radial
velocity column as NaN, for every row. Error, parallax, position, magnitude
and ruwe columns are untouched. No velocity of any pair can be computed from
the wrapped table. The development pairs (Paper 1's rows, read before) are
the only rows whose proper motions are ever read, and only by depth 'dev',
from a slice that holds those rows alone.
"""
import csv
import io
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import dr4_t3_loader as LDR                                    # noqa: E402

SAMPLE = os.environ.get('WB1_SAMPLE', 'edr3')
STANDIN = os.environ.get('WB1_STANDIN', 'a')
DEPTH = os.environ.get('WB1_DEPTH', 'off')
assert SAMPLE in ('edr3', 'cand'), f'WB1_SAMPLE={SAMPLE!r}'
assert STANDIN in ('a', 'b'), f'WB1_STANDIN={STANDIN!r}'
assert DEPTH in ('off', 'own', 'dev'), f'WB1_DEPTH={DEPTH!r}'
CAND = (SAMPLE == 'cand')
assert not (CAND and DEPTH == 'own'), \
    'WB1_DEPTH=own reads the real pairs\' proper motions: not with WB1_SAMPLE=cand'
assert not (DEPTH == 'dev' and not CAND), \
    'WB1_DEPTH=dev is the stand-in for the candidates; on the EDR3 sample use own'

# WB1_LIST: the candidate lists this module knows; anything else is refused.
#   path, pair count, SHA-256 of the sorted lines 'source_id1,source_id2'
#   each ending in a newline (as the list's own header prints it), the distance limit in pc of its
#   selection rule (dr4_road_counts.loader_mask(far=...): 200 pc = both
#   parallaxes above 5 mas, 250 pc = above 4 mas)
LISTS = {
    'baseline': dict(path='data/dr4_t3b_sample_candidates.csv', n=27007,
                     sha='9f6b2fccf9fbb8c2d7bcbce64d6603a0a43eeb445ac41489219693b89e70057c',
                     far=200.0),
    'v4': dict(path='data/dr4_t3b_sample_candidates_v4.csv', n=38772,
               sha='df46c118e218d09a6bccd09747f1599ba088d0be91a8a65f7baef3a1acb1eae7',
               far=250.0),
}
LIST = os.environ.get('WB1_LIST', '') or 'baseline'
assert LIST in LISTS, f'WB1_LIST={LIST!r}: one of {sorted(LISTS)}'
CAND_CSV = LISTS[LIST]['path']
CAND_N = LISTS[LIST]['n']
CAND_SHA = LISTS[LIST]['sha']
CAND_FAR = LISTS[LIST]['far']
STANDIN_VAL = {'a': (1.0, 45.0), 'b': (0.5, 15.0)}
DEV_SEED = 20261217
PM_COLS = ('pmra1', 'pmra2', 'pmdec1', 'pmdec2', 'pm1', 'pm2')
RV_COLS = ('radial_velocity1', 'radial_velocity2', 'dr2_radial_velocity1',
           'dr2_radial_velocity2', 'rv1', 'rv2')
ERR = ('pmra_error', 'pmdec_error')
SBINS = LDR.SBINS
STATE = {}


class Blind:
    """the catalogue with the proper motions at 0 and radial velocities at
    NaN; columns and length as the catalogue (what the fit script and the
    loader use)"""

    def __init__(self, d):
        self._d, self.columns = d, d.columns
        n = len(d)
        self._r = {}
        for c in PM_COLS:
            if c in d.columns.names:
                self._r[c] = np.zeros(n, dtype=np.float64)
        for c in RV_COLS:
            if c in d.columns.names:
                self._r[c] = np.full(n, np.nan)

    def __getitem__(self, name):
        if name in self._r:
            return self._r[name]
        return self._d[name]

    def __len__(self):
        return len(self._d)


class Scaled:
    """a mapping that returns the four proper-motion errors times a factor
    per row (the forecast DR4 errors) and every other column unchanged"""

    def __init__(self, d, fac):
        self._d, self._f, self.columns = d, fac, d.columns

    def __getitem__(self, name):
        v = self._d[name]
        return v*self._f[name] if name in self._f else v

    def __len__(self):
        return len(self._d)


def blind(d):
    """cand mode: keep the unwrapped table for depth 'dev' only, return the
    blind view; edr3 mode: d itself"""
    if not CAND:
        return d
    STATE['orig'] = d
    b = Blind(d)
    STATE['blind'] = b
    return b


def read_candidates(path=CAND_CSV):
    rows, ids1, ids2 = [], [], []
    with io.open(path, encoding='utf-8') as f:
        lines = [ln for ln in f if not ln.startswith('#')]
    rd = csv.DictReader(lines)
    for r in rd:
        rows.append(int(r['catalogue_row']))
        ids1.append(int(r['source_id1']))
        ids2.append(int(r['source_id2']))
    return (np.array(rows, dtype=np.int64), np.array(ids1, dtype=np.int64),
            np.array(ids2, dtype=np.int64))


def forecast_factors(d):
    """per-row factors on the four proper-motion errors: the DR4/EDR3 ratio
    of each star's EDR3 G bin (calcs/dr4_t3b_sample.py RATIO, G_EDGES)"""
    import dr4_t3b_sample as SB
    fac = {}
    for i in '12':
        g = np.asarray(d['phot_g_mean_mag' + i], dtype=np.float64)
        kb = np.digitize(g, SB.G_EDGES[1:-1])
        for j, a in enumerate(ERR):
            use = np.array([r[j] for r in SB.RATIO])
            fac[a + i] = use[kb]
    return fac


def sample_ok(d, ok_paper1):
    """cand mode: the candidate mask over catalogue rows, with its checks
    (the blind view d; errors only)"""
    if not CAND:
        return ok_paper1
    import dr4_road_counts as RC
    rows, i1, i2 = read_candidates()
    assert rows.size == CAND_N, rows.size
    import hashlib
    srt = sorted(zip(i1.tolist(), i2.tolist()))
    sha = hashlib.sha256(''.join(f"{a},{b}" + chr(10) for a, b in srt)
                         .encode('ascii')).hexdigest()
    assert sha == CAND_SHA, f'WB1: {CAND_CSV} identifier SHA-256 {sha}'
    n = len(d)
    ok = np.zeros(n, dtype=bool)
    ok[rows] = True
    assert int(ok.sum()) == CAND_N, 'WB1: repeated catalogue rows'
    s1 = np.asarray(d['source_id1'], dtype=np.int64)[rows]
    s2 = np.asarray(d['source_id2'], dtype=np.int64)[rows]
    assert np.array_equal(s1, i1) and np.array_equal(s2, i2), \
        'WB1: candidate identifiers differ from the catalogue rows'
    assert not np.any(ok & ok_paper1), 'WB1: candidates overlap Paper 1'
    with np.errstate(all='ignore'):
        noprec = RC.loader_mask(d, far=CAND_FAR, zero=True)
        fac = forecast_factors(d)
        sp = RC.sigv_of(d, fac=fac)
    rule = noprec & ~ok_paper1 & (sp < RC.CUT)
    assert np.array_equal(rule, ok), \
        (f'WB1: the candidate list is not the forecast rule '
         f'({int(rule.sum())} by rule, {CAND_N} listed)')
    STATE['fac'] = fac
    STATE['ok'] = ok
    STATE['ok_paper1'] = ok_paper1
    return ok


def standin(n):
    v, g = STANDIN_VAL[STANDIN]
    return np.full(n, v), np.full(n, g)


def forecast_sig_O(d, ok):
    """sigma_O of the kept candidates: the loader's sig_c expression on the
    forecast errors (EDR3 errors times the G-bin ratios)"""
    fac = STATE['fac']
    plx = 0.5*(d['parallax1']+d['parallax2'])
    sig = LDR._sig_c(plx, Scaled(d, fac))
    return np.asarray(sig, dtype=np.float64)[ok]


def cand_load(d, ok, s_d, Mtot_d, vt_d, gam_d, sig_ok, ruwe, data_2d,
              noise_pool):
    """the t3_load() dict for the candidates (keys of loader._assemble)"""
    sig_O = forecast_sig_O(d, ok)
    pool_O = []
    for b in SBINS:
        m = (s_d >= b[0]) & (s_d < b[1])
        pool_O.append(sig_O[m])
    STATE['sig_O'] = sig_O
    return dict(ok=ok, s_d=s_d, Mtot_d=Mtot_d, vt_d=vt_d, gam_d=gam_d,
                sig_c=None, sig_S=sig_ok, sig_O=sig_O, qual=ruwe,
                data_2d=data_2d, noise_pool=noise_pool,
                noise_pool_O=pool_O, rot=False)


def dev_depth_arrays():
    """(q, cos psi, sin psi, s) of the development pairs (Paper 1's rows),
    by own() of calcs/stage4qf_depthfree.py on a slice holding those rows
    only, with the expressions of stage4qg_depth.setup()"""
    import stage4qg_depth as dm
    orig = STATE['orig']
    okp = STATE['ok_paper1']
    dd = orig[okp]                     # Paper 1's rows only
    src = open(dm.DEPTHFREE, encoding='utf-8').read()
    ns = dict(np=np, d=dd, ok=np.ones(len(dd), dtype=bool), LDR=LDR)
    for start, end in (
            ("FILL = 1e19\n", "lines = []"),
            ("f8all = lambda k_:", "\n\n\n# ----"),
            ("def triad(ra, de):\n", "\n\n\ndef sample_zeta("),
            ("def own(rot):\n", "\n\n\nO0, O1 = own(False), own(True)\n")):
        exec(dm._piece(src, start, end), ns)
    O1 = ns['own'](True)
    s = O1['s']
    amod = np.hypot(O1['ax'], O1['ay'])
    ux, uy = O1['ax']/amod, O1['ay']/amod
    kappa = (4.74047/O1['plx']*amod)*O1['th']/O1['vc']
    q = kappa/s**1.5
    cpsi = O1['sux']*ux + O1['suy']*uy
    spsi = O1['sux']*uy - O1['suy']*ux
    for a_ in (q, cpsi, spsi):
        assert np.all(np.isfinite(a_)), 'WB1: development depth arrays'
    return q, cpsi, spsi, s


def depth_setup(dq, d, ok, s_d, Mtot_d, sig_ok, sbins):
    """replaces stage4qg_depth.setup() in the fit script: 'own' = setup()
    itself; 'dev' = the state for the candidates with development draws"""
    if DEPTH == 'own':
        dq.setup(d, ok, s_d, Mtot_d, sig_ok, sbins)
        return
    assert DEPTH == 'dev' and CAND, DEPTH
    q0, c0, sp0, s0 = dev_depth_arrays()
    rng = np.random.default_rng(DEV_SEED)
    q = np.empty(s_d.size); c = np.empty(s_d.size); sn = np.empty(s_d.size)
    for b in sbins:
        m = (s_d >= b[0]) & (s_d < b[1])
        m0 = np.where((s0 >= b[0]) & (s0 < b[1]))[0]
        j = m0[rng.integers(0, m0.size, int(m.sum()))]
        q[m], c[m], sn[m] = q0[j], c0[j], sp0[j]
    dq.STATE.clear()
    dq.STATE.update(s_d=s_d, Mtot_d=Mtot_d, sig_ok=sig_ok, SBINS=list(sbins),
                    kappa=q*s_d**1.5, q=q, cpsi=c, spsi=sn, amod=None,
                    vc=None, n=int(s_d.size))
    dq.POOLS.clear()


def notes(nodes, ai_true, table):
    out = ["WB1 (calcs/dr4_wb1_run.py): "
           f"sample {SAMPLE}"
           + (f" ({CAND_CSV}, {CAND_N} pairs, "
              "sigma_O = forecast DR4 errors, proper motions and radial "
              "velocities of every catalogue row blinded)" if CAND else "")
           + f"; amplitude nodes {nodes}; synthetic truth at node index "
           f"{ai_true}; BE table {table}; depth {DEPTH}"]
    if CAND:
        v, g = STANDIN_VAL[STANDIN]
        out.append(f"WB1 STAND-IN DATA ({STANDIN}): every pair at scaled speed "
                   f"{v}, angle {g} deg. Every likelihood, read, verdict or "
                   "credence line below is of the stand-in and MEANS NOTHING; "
                   "only the per-bin model log-probabilities (lpp) are kept.")
    if DEPTH == 'dev':
        out.append("WB1 depth dev: the depth term's (q, cos psi, sin psi) "
                   "come from development pairs of the same separation bin "
                   f"(seed {DEV_SEED}), not from the candidates.")
    if 0.3 not in nodes:
        out.append("WB1: the script's synthetic sky (G9I-P, labelled truth "
                   "a=0.3) is drawn at the node above; its line is a check "
                   "of the machinery, not a power test.")
    out.append("")
    return out
