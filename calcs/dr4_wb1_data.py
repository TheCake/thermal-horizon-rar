"""WB1: the gate of pull A and the REAL DATA SIDE (PREREG-DR4-WB1.md, Sections 2
and 9). The only WB1 file that reads
proper motions or radial velocities of the candidates, and only in the two
unblinding modes, which need WB1_UNBLIND=1 and the gate files. The builder
of the tables (calcs/dr4_wb1_real.py, calcs/dr4_wb1_real_run.py) never
imports this file.

The kept pairs, their separation bins and their strata are those of the
manifest (PREREG-DR4-WB1.md, Section 2), kept_pairs.csv, which calcs/dr4_wb1_pull.py writes
into the pull A directory; this file takes them from there and from nowhere
else (dr4_wb1_real.read_kept), and recomputes the edges from the manifest's
own ruwe column as a check only.

Modes (repository root):
  gateA <dirA>
      pull A only (no motion). Writes data/dr4_wb1_gate_A.txt (refuses to
      overwrite), first line `kind: A`, then the lines calcs/dr4_wb1_pull.py
      gate_ok checks (list_sha256, manifest_sha256 = the directory's
      MANIFEST.sha256), last line PASS or FAIL. PASS needs all of: the
      directory's list.txt says `match: matchlocal`; the job record file
      holds jobs of that very directory (canonical path); kept_pairs.csv is
      byte for byte what the pull script's kept_pairs() gives from
      pullA.vot and counterparts.csv; its edges and strata check; at most 5%
      of the pairs lost overall and in each of 2-6, 6-20, 20-50 kAU.
      Gate kinds: `kind: A` (this file), `kind: B1` and `kind: mark3`
      (written by the decision program); every real mode reads the kind.
  unblind-B1 <dirA> <dirB1> [--resume]   (WB1_UNBLIND=1; gates A and mark2 PASS,
      PREREG-DR4-WB1.md, Section 2)
      the close pairs of the manifest -> data/dr4_wb1_data_B1.npz and
      data/dr4_wb1_data_B1_pairs.csv
  unblind-B2 <dirA> <dirB1> <dirB2> [--resume]  (WB1_UNBLIND=1; gates A, mark2, B1
      and data/dr4_wb1_gate_mark3.txt PASS, PREREG-DR4-WB1.md, Section 2)
      close pairs from B1, wide pairs from B2 -> data/dr4_wb1_data_all.npz
      and data/dr4_wb1_data_all_pairs.csv
  Both unblinding modes STOP unless the pulls return both stars of every
  kept pair of their bins with the manifest's DR4 identifiers and proper
  motions that are not missing (PREREG-DR4-WB1.md, Section 2), and unless the job record file
  holds jobs of every pull directory used. They take the gates at their
  fixed paths only and refuse any gate with the rehearsal marker.
  devplay <outdir>, devdata <outdir> <rot 0|1> <rv catalogue|dr4> <out.npz>
      the development set (the 14,070 pairs already read, Test 3's pulls in
      data/dr4_t3_pull) written in the formats of calcs/dr4_wb1_pull.py
      (kept_pairs.csv by its own kept_pairs()), with gate files of the play
      inside <outdir>, each carrying the rehearsal marker that every real
      mode refuses; then the data side on them (checks only)

Velocity rules (registration Section 2): AGIS rows (pull B holds
astro_pipeline = 3 rows only); the turn of the axes removed (rot, as
dr4_t3_loader T3_ROT=1); perspective term with the DR4 radial velocity of a
star where its value and error are finite, else the catalogue's (EDR3
catalogue, dr2_radial_velocity) where its value and error are finite and
not the 1e20 fill, else none (counts written); the EDR3 pair
parallax; no depth correction in the data (the model carries the depth
term). The arithmetic is that of dr4_t3_loader._arrays copied line for line,
with the cut expression replaced by the kept pairs.

Output of the unblinding modes (PREREG-DR4-WB1.md, Section 9, steps 5, 9 and 10): meta
keys META_KEYS (class, list = q, list_sha256, ...), both per-pair csv files
with a last column `class` and their SHA-256 in meta, the attempt file
<prefix>.attempt and the status file <prefix>_status.txt; load_data() is the
reference consumer. The data files:
  npz with exactly three arrays:
    counts  int64 (4, 4, 20, 6): per stratum, separation bin, speed cell and
            angle cell, the layout of the tables' 'D2'; for B1 only bin 0
            is filled
    pairs   int64 (n, 4): per pair its stratum, bin, speed cell and angle
            cell; it rebuilds `counts` exactly (asserted before writing)
    meta    str: JSON with the list and its SHA-256, the SHA-256 of each
            pull directory's MANIFEST.sha256 and of kept_pairs.csv, the
            strata edges, the radial-velocity rule and its counts, and the
            archive job ids and creation times of the pull directories used
            (data/dr4_wb1_jobs.jsonl)
  csv (unblind-B2 only, for the Test 4 program, PREREG-DR4-WB1.md, Section 11):
       <prefix>_test4.csv, one row per kept pair: q (stratum 1 to 4), sbin
       (0-3), iv, ig (the cells of the counts), vt (unclipped), gam_deg,
       s_kau, in_edr3 (0 for every pair of this sample); it holds
       velocities: written beside the other unblinded outputs, never
       committed; its SHA-256 is in `meta`
  csv: one line per pair, same order as `pairs`: pair (row of the list),
       catalogue row, source_id1, source_id2 (EDR3), stratum (0-3), sbin
       (0-3), iv (0-19), ig (0-5), q (ruwe_max), vt (scaled speed), gam
       (degrees)
Radial velocities: this rule differs from the older loader
(dr4_t3_loader._arrays), which took the catalogue's 1e20 fills as values; on
the development set 205 of 14,070 pairs change cell between the two
(data/dr4_wb1_real_checks.txt, b3). Said in `meta` and printed.
"""
import hashlib
import io
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import dr4_t3_loader as LDR                                    # noqa: E402

GATE_A = 'data/dr4_wb1_gate_A.txt'
GATE_B1 = 'data/dr4_wb1_gate_B1.txt'
GATE_MARK3 = 'data/dr4_wb1_gate_mark3.txt'
GATE_MARK2 = 'data/dr4_wb1_gate_mark2.txt'   # PREREG-DR4-WB1.md, Section 6 (the decision program writes it)
JOBS = 'data/dr4_wb1_jobs.jsonl'
REAL_PATHS = ('data/dr4_wb1_gate_A.txt', 'data/dr4_wb1_gate_mark2.txt',
              'data/dr4_wb1_gate_B1.txt',
              'data/dr4_wb1_gate_mark3.txt')
RV_NOTE = ("radial velocities: DR4 where value and error are finite, else "
           "the catalogue's dr2_radial_velocity with its 1e20 fill treated "
           "as none, else none; this differs from the older loader "
           "(dr4_t3_loader._arrays), which took the fills as values: on the "
           "development set 205 of 14,070 pairs change cell "
           "(data/dr4_wb1_real_checks.txt, b3)")
LOST_STOP = 0.05
REH_LETTERS = ('f', 'g', 'h', 'k')  # stand-in table sets of the rehearsal class (k: rulings Q); the real one is q
META_KEYS = ('class', 'list', 'list_sha256', 'candidate_list', 'which', 'rot',
             'kept_pairs_sha256', 'manifest_A', 'manifest_B1', 'manifest_B2',
             'gate_A_sha256', 'gate_mark2_sha256', 'gate_B1_sha256',
             'gate_mark3_sha256', 'jobs',
             'pairs_csv_sha256', 'test4_csv_sha256', 'program_sha256',
             'rv_rule', 'rv_counts', 'edges', 'n_pairs', 'marker')
DEV_IDS = 'data/dr4_t0_ids.csv'
T3_PULL = 'data/dr4_t3_pull'
SBINS, VE, GE, NV, NG = LDR.SBINS, LDR.VE, LDR.GE, LDR.NV, LDR.NG
PM_COLS = ('pmra1', 'pmra2', 'pmdec1', 'pmdec2', 'pm1', 'pm2')


def sha_ids(i1, i2):
    return hashlib.sha256(''.join(f"{a},{b}\n" for a, b in sorted(
        zip(i1.tolist(), i2.tolist()))).encode('ascii')).hexdigest()


class PmBlind:
    """the catalogue with its EDR3 proper motions at 0 (the data side takes
    DR4 motions from the pulls only); radial velocities may be replaced"""

    def __init__(self, d, repl=None):
        self._d, self.columns = d, d.columns
        self._r = {c: np.zeros(len(d)) for c in PM_COLS
                   if c in d.columns.names}
        self._r.update(repl or {})

    def __getitem__(self, k):
        return self._r[k] if k in self._r else self._d[k]

    def __len__(self):
        return len(self._d)


def velocities(d, keep, pm, rot):
    """dr4_t3_loader._arrays, velocity part, LINE FOR LINE, with the cut
    expression replaced by `keep`; d = catalogue view, pm = DR4 proper
    motions over all rows (NaN outside keep)"""
    dp = pm
    # ---- verbatim block (dr4_t3_loader._arrays) ----
    plx1,plx2 = d['parallax1'],d['parallax2']
    sep = d['sep_AU']
    G1m,G2m = d['phot_g_mean_mag1'],d['phot_g_mean_mag2']
    plx = 0.5*(plx1+plx2)
    MG1 = G1m+5*np.log10(np.maximum(plx1,1e-6))-10
    MG2 = G2m+5*np.log10(np.maximum(plx2,1e-6))-10
    ok = keep
    Mtot_d = np.interp(MG1[ok],LDR.MG_T,LDR.MS_T)+np.interp(MG2[ok],LDR.MG_T,LDR.MS_T)
    s_d = sep[ok]/1e3
    dec_m = np.deg2rad(0.5*(d['dec1']+d['dec2']))
    dra = (d['ra2']-d['ra1']+180.0) % 360.0 - 180.0
    sx_ = dra*np.cos(dec_m); sy_ = d['dec2']-d['dec1']
    sn_ = np.maximum(np.hypot(sx_, sy_), 1e-12)
    sux_, suy_ = sx_/sn_, sy_/sn_
    _cn = list(d.columns.names)
    def _pick(*names):
        for n in names:
            if n in _cn: return np.asarray(d[n], dtype=np.float64)
        raise KeyError(names)
    r1_ = _pick('radial_velocity1', 'dr2_radial_velocity1', 'rv1')
    r2_ = _pick('radial_velocity2', 'dr2_radial_velocity2', 'rv2')
    try:
        er1_ = _pick('radial_velocity_error1', 'dr2_radial_velocity_error1')
        er2_ = _pick('radial_velocity_error2', 'dr2_radial_velocity_error2')
    except KeyError:
        er1_ = np.full(len(r1_), 2.0); er2_ = np.full(len(r2_), 2.0)
    h1_, h2_ = np.isfinite(r1_), np.isfinite(r2_)
    w1_ = np.where(h1_, 1.0/np.maximum(er1_, 0.5)**2, 0.0)
    w2_ = np.where(h2_, 1.0/np.maximum(er2_, 0.5)**2, 0.0)
    rvs_ = (np.where(h1_, r1_, 0.0)*w1_ + np.where(h2_, r2_, 0.0)*w2_) \
           / np.maximum(w1_+w2_, 1e-12)
    plxv = plx
    th_ = sep/(2.06265e8/plx)
    pmcor_ = rvs_*th_*plxv/4.74047
    if not rot:
        vx_ = dp['pmra2']-dp['pmra1'] + pmcor_*sux_
        vy_ = dp['pmdec2']-dp['pmdec1'] + pmcor_*suy_
    else:
        spx, spy = LDR._triad_turn(d, dp)
        vx_ = dp['pmra2']-dp['pmra1'] - spx + pmcor_*sux_
        vy_ = dp['pmdec2']-dp['pmdec1'] - spy + pmcor_*suy_
    vt_d = (4.74047/plxv[ok]*np.hypot(vx_[ok], vy_[ok]))/(0.9417*np.sqrt(Mtot_d/s_d))
    cosg = np.abs(sx_*vx_+sy_*vy_)/np.maximum(np.hypot(sx_,sy_)*np.hypot(vx_,vy_),
                                              1e-12)
    gam_d = np.degrees(np.arccos(np.clip(cosg, 0, 1)))[ok]
    # ---- end of the verbatim block ----
    return dict(s_d=s_d, Mtot_d=Mtot_d, vt_d=vt_d, gam_d=gam_d,
                rvs=rvs_[ok])


def rv_view(d, rows, st_rows, B, rule):
    """the catalogue view for the perspective term: rule 'catalogue' = the
    catalogue's own radial velocities as the loader reads them; 'dr4' = DR4
    where the pull B row has a value and an error, else the catalogue's
    (a 1e20 fill counts as none). -> view, counts"""
    if rule == 'catalogue':
        return PmBlind(d), {}
    repl, cnt = {}, {}
    for c in '12':
        rv = np.asarray(d['dr2_radial_velocity' + c], dtype=np.float64).copy()
        er = np.asarray(d['dr2_radial_velocity_error' + c],
                        dtype=np.float64).copy()
        # the catalogue's value counts only with a finite value and error,
        # neither the 1e20 fill
        bad = ~np.isfinite(rv) | (np.abs(rv) >= 1e19) | ~np.isfinite(er) \
            | (np.abs(er) >= 1e19)
        rv[bad] = np.nan
        j = st_rows[c]
        v4 = np.asarray(B['radial_velocity'], dtype=np.float64)[j]
        e4 = np.asarray(B['radial_velocity_error'], dtype=np.float64)[j]
        has4 = np.isfinite(v4) & np.isfinite(e4)
        old = np.isfinite(rv[rows])
        rv[rows[has4]] = v4[has4]
        er[rows[has4]] = e4[has4]
        repl['dr2_radial_velocity' + c] = rv
        repl['dr2_radial_velocity_error' + c] = er
        cnt[f'star {c}: DR4'] = int(has4.sum())
        cnt[f'star {c}: catalogue only'] = int(np.sum(~has4 & old))
        cnt[f'star {c}: none'] = int(np.sum(~has4 & ~old))
    return PmBlind(d, repl), cnt


def cells(vt, gam):
    """speed and angle cells as np.histogram2d assigns them (right edge of
    the last cell included), on the clipped speed of build_stratum"""
    x = np.clip(vt, 0.021, 5.9)
    iv = np.searchsorted(VE, x, side='right') - 1
    iv[x == VE[-1]] = NV - 1
    ig = np.searchsorted(GE, gam, side='right') - 1
    ig[gam == GE[-1]] = NG - 1
    return iv, ig


def strata_D2(vt, gam, stratum, sbin):
    """build_stratum's histograms on the manifest's strata and bins"""
    D2 = np.zeros((4, 4, NV, NG))
    for qi in range(4):
        for bi in range(len(SBINS)):
            m = (stratum == qi) & (sbin == bi)
            h, _, _ = np.histogram2d(np.clip(vt[m], 0.021, 5.9), gam[m],
                                     bins=[VE, GE])
            D2[qi, bi] = h.astype(float)
    iv, ig = cells(vt, gam)
    chk = np.zeros_like(D2)
    np.add.at(chk, (stratum, sbin, iv, ig), 1)
    assert np.array_equal(chk, D2), 'per-pair cells do not sum to the counts'
    return D2, iv, ig


def data_side(d, rows, i1, i2, adir, bdirs, rot, rv, which):
    """the counts of the kept pairs of the manifest of `adir` from pull B
    rows. rows, i1, i2: the list (list order); bdirs: {'B1': dir, 'B2': dir
    or None}; which: 'B1' (close bin only) or 'all'. STOP (SystemExit)
    unless pull B returns both stars of every kept pair of its bins with the
    manifest's DR4 identifiers and proper motions that are not missing."""
    import dr4_wb1_real as W
    K = W.read_kept(adir)
    assert W.check_kept(K), 'the manifest edges or strata do not check'
    assert np.array_equal(i1[K['pair']], K['edr3_source_id1']) \
        and np.array_equal(i2[K['pair']], K['edr3_source_id2']), \
        'manifest: identifiers differ from the list'
    use = (K['sep_bin'] == 0) if which == 'B1' else \
        np.ones(len(K['pair']), dtype=bool)
    Bt = {k_: W.read_vot(os.path.join(dr, 'pullB.vot'))
          for k_, dr in bdirs.items() if dr}
    cols = ('pmra', 'pmdec', 'radial_velocity', 'radial_velocity_error')
    allB = {c: np.concatenate([np.asarray(Bt[k_][c], dtype=np.float64)
                               for k_ in sorted(Bt)]) for c in cols}
    allstar = np.concatenate([np.asarray(Bt[k_]['star'], dtype=np.int64)
                              for k_ in sorted(Bt)])
    allsid = np.concatenate([np.asarray(Bt[k_]['source_id'], dtype=np.int64)
                             for k_ in sorted(Bt)])
    key = {}
    for j, (s_, i_) in enumerate(zip(allstar, allsid)):
        if (int(s_), int(i_)) in key:
            raise SystemExit('STOP: pull B returned a star twice')
        key[(int(s_), int(i_))] = j
    k = np.nonzero(use)[0]
    jj, miss = {}, 0
    for c in '12':
        st = 2*K['pair'][k] + (0 if c == '1' else 1)
        j_ = np.array([key.get((int(s_), int(i_)), -1) for s_, i_ in
                       zip(st, K['source_id' + c][k])], dtype=np.int64)
        miss += int(np.sum(j_ < 0))
        jj[c] = j_
    if miss:
        raise SystemExit(f'STOP: pull B lacks {miss} stars of kept pairs with '
                         f'the manifest identifiers (repeat the pull once)')
    nmiss = sum(int(np.sum(W.missing(allB[nm][jj[c]])))
                for nm in ('pmra', 'pmdec') for c in '12')
    if nmiss:
        raise SystemExit(f'STOP: {nmiss} missing proper motions of kept '
                         f'pairs in pull B (repeat the pull once)')
    n = len(d)
    rows_u = rows[K['pair'][k]]
    keep = np.zeros(n, dtype=bool)
    keep[rows_u] = True
    pm = {}
    for nm in ('pmra', 'pmdec'):
        for c in '12':
            a = np.full(n, np.nan)
            a[rows_u] = allB[nm][jj[c]]
            pm[nm + c] = a
    view, rvcnt = rv_view(d, rows_u, jj, allB, rv)
    V = velocities(view, keep, pm, rot)
    order = np.argsort(rows_u)
    assert np.array_equal(rows_u[order], np.nonzero(keep)[0])
    ko = k[order]
    assert np.array_equal(W.sbin_of(V['s_d']), K['sep_bin'][ko]), \
        'bins differ from the manifest'
    D2, iv, ig = strata_D2(V['vt_d'], V['gam_d'], K['stratum'][ko],
                           K['sep_bin'][ko])
    return dict(D2=D2, stratum=K['stratum'][ko], sbin=K['sep_bin'][ko],
                iv=iv, ig=ig, q=K['ruwe_max'][ko], vt=V['vt_d'],
                gam=V['gam_d'], s_d=V['s_d'], pair=K['pair'][ko],
                row=rows_u[order], sid1=K['edr3_source_id1'][ko],
                sid2=K['edr3_source_id2'][ko], rv_counts=rvcnt, rvs=V['rvs'],
                n_used=len(k), n_kept=len(K['pair']), edges=K['edges'])


# ----------------------------------------------------------------- gate A
def kept_text(adir, i1, i2, s_kau):
    """kept_pairs.csv as the pull script's kept_pairs() gives it from the
    directory's pullA.vot and counterparts.csv (the writing lines of
    finish_A copied)"""
    from astropy.table import Table
    import dr4_wb1_pull as PULL
    import dr4_wb1_real as W
    t = Table.read(os.path.join(adir, 'pullA.vot'))
    star, e, sid = W.read_counterparts(adir)
    key = {(int(s_), int(i_)): j for j, (s_, i_) in enumerate(zip(
        np.asarray(t['star'], dtype=np.int64),
        np.asarray(t['source_id'], dtype=np.int64)))}
    cp = np.array([key[(int(k), int(x))] if x >= 0 else -1
                   for k, x in zip(star, sid)], dtype=np.int64)
    rows, edges, _ = PULL.kept_pairs(t, cp, PULL.ids_upload(i1, i2), s_kau)
    out = [f"# manifest (PREREG-DR4-WB1.md, Section 2): kept pairs; stratum edges (larger DR4 ruwe, "
           f"25/50/75th percentiles, linear) "
           f"{', '.join(repr(float(x)) for x in edges)}", PULL.KEPT_HEAD]
    out += [f"{r[0]},{r[1]},{r[2]},{r[3]},{r[4]},{r[5]},{r[6]!r},{r[7]}"
            for r in rows]
    return '\n'.join(out) + '\n'


def check_list(rows, i1, i2, list_sha, d):
    """the candidate list as read (rows, identifiers): the SHA-256 of its
    sorted identifier lines (as the pull script computes it) must be
    list_sha, and every catalogue_row must hold those two identifiers in the
    catalogue; SystemExit otherwise"""
    if sha_ids(i1, i2) != list_sha:
        raise SystemExit(f'the candidate list: its identifier SHA-256 '
                         f'{sha_ids(i1, i2)} is not {list_sha}')
    s1 = np.asarray(d['source_id1'], dtype=np.int64)[rows]
    s2 = np.asarray(d['source_id2'], dtype=np.int64)[rows]
    bad = int(np.sum((s1 != i1) | (s2 != i2)))
    if bad:
        raise SystemExit(f'the candidate list: {bad} catalogue rows do not hold '
                         f'the identifiers of the list')


def gate_A_lines(adir, rows, i1, i2, list_name, list_sha, d, rehearse,
                 jobs=JOBS, letter=None):
    """the lines of the gate of pull A (see the docstring); rehearse: the
    rehearsal marker is written and the match line and job records are not
    required. letter: the table-set letter of the line `list:` (the
    letter of the tables read): q in the real mode, a stand-in
    letter (f, g, h) in a rehearsal; list_name is the candidate list's name
    (line `candidate_list:`)"""
    import dr4_wb1_pull as PULL
    import dr4_wb1_real as W
    letter = letter or ('f' if rehearse else 'q')
    assert (letter in REH_LETTERS) if rehearse else letter == 'q', \
        f'table-set letter {letter!r} not allowed here'
    check_list(rows, i1, i2, list_sha, d)
    man, why = PULL.verify_manifest(adir)
    assert man is not None, why
    lt = io.open(os.path.join(adir, 'list.txt'), encoding='utf-8').read()
    assert f"list_sha256: {list_sha}" in lt.splitlines(), 'pull A of another list'
    s_kau = np.asarray(d['sep_AU'], dtype=np.float64)[rows]/1e3
    kept_file = io.open(os.path.join(adir, W.KEPT), encoding='utf-8',
                        newline='').read()
    same = kept_file == kept_text(adir, i1, i2, s_kau)
    K = W.read_kept(adir)
    kc = W.check_kept(K)
    idok = (np.array_equal(i1[K['pair']], K['edr3_source_id1'])
            and np.array_equal(i2[K['pair']], K['edr3_source_id2']))
    sb = W.sbin_of(s_kau)
    kept = np.zeros(len(rows), dtype=bool)
    kept[K['pair']] = True
    binok = np.array_equal(sb[K['pair']], K['sep_bin'])
    lost = ~kept
    ml = W.match_line(adir)
    nj = len(W.jobs_for([adir], jobs)[adir])
    L = ['kind: A']
    if rehearse:
        L.append(W.MARK)
    L += ["gate of pull A (calcs/dr4_wb1_data.py gateA)",
          f"list: {letter}", f"candidate_list: {list_name}",
          f"list_sha256: {list_sha}",
          f"manifest_sha256: {man}",
          f"kept_pairs_sha256: {W.sha_file(os.path.join(adir, W.KEPT))}",
          f"match: {ml}" + ('' if rehearse or ml == 'matchlocal'
                            else ' (NOT the local match)'),
          f"job records of this directory: {nj}"
          + ('' if rehearse or nj else ' (NONE)'),
          f"kept_pairs.csv equal to the pull script's kept_pairs() from "
          f"pullA.vot and counterparts.csv: {same}",
          f"pairs {len(rows)}; kept {int(kept.sum())}; lost {int(lost.sum())} "
          f"({lost.mean():.4f})",
          f"manifest checks (edges from its own ruwe column, strata, list "
          f"identifiers, bins from the catalogue separation): "
          f"{kc and idok and binok}"]
    fail = (lost.mean() > LOST_STOP) or not (kc and idok and binok and same)
    if not rehearse:
        fail = fail or ml != 'matchlocal' or nj == 0
    for k, b in enumerate(SBINS):
        m = sb == k
        fr = float(lost[m].mean()) if m.any() else 0.0
        L.append(f"lost in bin {k} ({b[0]:g} to {b[1]:g} kAU): "
                 f"{int(lost[m].sum())} of {int(m.sum())} ({fr:.4f})")
        if k > 0 and fr > LOST_STOP:
            fail = True
    L.append("strata_edges: " + ','.join(repr(float(x)) for x in K['edges']))
    L.append(f"lost-pair limit {LOST_STOP} overall and in each of 2-6, 6-20, "
             f"20-50 kAU")
    L.append('FAIL' if fail else 'PASS')
    return L


def write_gate(path, lines):
    """a gate file; a gate with the rehearsal marker is never written to a
    real gate path"""
    import dr4_wb1_real as W
    real = {W.canon(x) for x in REAL_PATHS}
    if W.MARK in lines:
        assert W.canon(path) not in real, \
            f'a rehearsal gate may not be written to {path}'
    write_new(path, lines)


def write_new(path, lines):
    with io.open(path, 'x', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')


def write_kept(adir, t, cp, up, s_kau):
    """kept_pairs.csv as calcs/dr4_wb1_pull.py finish_A writes it (its own
    kept_pairs(); the writing lines copied); for the plays of the checks"""
    import dr4_wb1_pull as PULL
    rows, edges, lostk = PULL.kept_pairs(t, cp, up, s_kau)
    with io.open(os.path.join(adir, PULL.KEPT), 'x', encoding='utf-8',
                 newline='\n') as f:
        f.write(f"# manifest (PREREG-DR4-WB1.md, Section 2): kept pairs; stratum edges (larger "
                f"DR4 ruwe, 25/50/75th percentiles, linear) "
                f"{', '.join(repr(float(x)) for x in edges)}\n")
        f.write(PULL.KEPT_HEAD + '\n')
        for r in rows:
            f.write(f"{r[0]},{r[1]},{r[2]},{r[3]},{r[4]},{r[5]},"
                    f"{r[6]!r},{r[7]}\n")
    return lostk


# ------------------------------------------------------------- dev play
def dev_list(d):
    import dr4_t3_build as B3
    okf = B3.frozen(d)
    rows = np.nonzero(okf)[0]
    ids = np.loadtxt(DEV_IDS, delimiter=',', skiprows=1, usecols=(1, 2),
                     dtype=np.int64)
    return rows, ids[:, 0], ids[:, 1], okf


def devplay(outdir, d):
    """Test 3's pulls of the 14,071 frozen pairs in the WB1 formats"""
    from astropy.table import Table
    import dr4_t3_build as B3
    import dr4_wb1_pull as PULL
    os.makedirs(outdir, exist_ok=False)
    rows, i1, i2, okf = dev_list(d)
    sha = sha_ids(i1, i2)
    up3 = B3.upload_table(d, okf)
    A = B3.read_pulls(T3_PULL)['A']
    Mt = B3.match(up3, A, out=lambda *a: None, rule='src')
    cp, rs = Mt['cp'].copy(), Mt['reason']
    cp[rs != ''] = -1
    up = PULL.ids_upload(i1, i2)
    sidA = np.asarray(A['source_id'], dtype=np.int64)
    adir = os.path.join(outdir, 'A')
    os.makedirs(adir)
    io.open(os.path.join(adir, 'list.txt'), 'w', encoding='utf-8',
            newline='\n').write(f"list: dev\nlist_sha256: {sha}\n"
                                f"match: STAND-IN devplay (Test 3 src)\n")
    with io.open(os.path.join(adir, 'counterparts.csv'), 'w',
                 encoding='utf-8', newline='\n') as f:
        f.write('pair,star,edr3_source_id,source_id,reason\n')
        for k in range(len(cp)):
            f.write(f"{k//2},{k},{up['source_id'][k]},"
                    f"{sidA[cp[k]] if cp[k] >= 0 else -1},{rs[k]}\n")
    t = Table.read(os.path.join(T3_PULL, 'pullA.vot'))
    t.remove_columns([c for c in ('ra', 'dec') if c in t.colnames])
    st = np.asarray(t['star'], dtype=np.int64)
    t['pair'] = st//2
    t['edr3_source_id'] = up['source_id'][st]
    t.write(os.path.join(adir, 'pullA.vot'), format='votable')
    s_kau = np.asarray(d['sep_AU'], dtype=np.float64)[rows]/1e3
    write_kept(adir, t, cp, up, s_kau)
    PULL.write_manifest(adir)
    # pulls B1, B2: Test 3's pull B with the radial velocities of pull C
    tb = Table.read(os.path.join(T3_PULL, 'pullB.vot'))
    tc = Table.read(os.path.join(T3_PULL, 'pullC.vot'))
    cidx = {int(s): j for j, s in enumerate(np.asarray(tc['source_id'],
                                                         dtype=np.int64))}
    jc = np.array([cidx[int(s)] for s in np.asarray(tb['source_id'],
                                                      dtype=np.int64)])
    tb['radial_velocity'] = tc['radial_velocity'][jc]
    tb['radial_velocity_error'] = tc['radial_velocity_error'][jc]
    good = cp >= 0
    for mode in ('B1', 'B2'):
        sel, shared, _, _ = PULL.b_pairs(mode, i1, i2, s_kau)
        okp = good[0::2] & good[1::2] & sel
        stars = set(np.concatenate([2*np.nonzero(okp)[0],
                                    2*np.nonzero(okp)[0] + 1]).tolist())
        m = np.array([int(s) in stars for s in np.asarray(tb['star'])])
        bd = os.path.join(outdir, mode)
        os.makedirs(bd)
        tb[m].write(os.path.join(bd, 'pullB.vot'), format='votable')
        write_new(os.path.join(bd, 'reconcile.txt'), ['stand-in (devplay)', 'COMPLETE'])
        PULL.write_manifest(bd)
    import dr4_wb1_real as W
    LA = gate_A_lines(adir, rows, i1, i2, 'dev', sha, d, rehearse=True)
    write_gate(os.path.join(outdir, 'gate_A.txt'), LA)
    man1, _ = PULL.verify_manifest(os.path.join(outdir, 'B1'))
    manA, _ = PULL.verify_manifest(adir)
    write_gate(os.path.join(outdir, 'gate_mark2.txt'),
               ["kind: mark2", W.MARK, "gate mark2 (devplay stand-in)", "list: f",
                f"list_sha256: {sha}", f"manifest_sha256: {manA}", "PASS"])
    for kind in ('B1', 'mark3'):
        write_gate(os.path.join(outdir, f'gate_{kind}.txt'),
                   [f"kind: {kind}", W.MARK,
                    f"gate {kind} (devplay stand-in)", "list: f", f"list_sha256: {sha}",
                    f"manifest_sha256: {man1}", "PASS"])
    return LA


# ---------------------------------------------------------------- modes
def catalogue():
    from astropy.io import fits
    return fits.open(LDR.CATALOGUE, memmap=False)[1].data


def write_test4(path, R, cls):
    """the per-pair csv of the Test 4 program (last column `class`); returns
    its SHA-256"""
    import dr4_wb1_real as W
    nl = chr(10)
    with io.open(path, 'x', encoding='utf-8', newline=nl) as f:
        f.write('q,sbin,iv,ig,vt,gam_deg,s_kau,in_edr3,class' + nl)
        for k in range(len(R['q'])):
            f.write(f"{R['stratum'][k] + 1},{R['sbin'][k]},{R['iv'][k]},"
                    f"{R['ig'][k]},{float(R['vt'][k])!r},{float(R['gam'][k])!r},"
                    f"{float(R['s_d'][k])!r},0,{cls}" + nl)
        f.flush()
        os.fsync(f.fileno())
    return W.sha_file(path)


def write_pairs(path, R, cls):
    """the per-pair csv of the decision program (bootstrap; last column
    `class`); returns its SHA-256"""
    import dr4_wb1_real as W
    with io.open(path, 'x', encoding='utf-8', newline='\n') as f:
        f.write('pair,catalogue_row,source_id1,source_id2,stratum,sbin,iv,'
                'ig,q,vt,gam,class\n')
        for k in range(len(R['q'])):
            f.write(f"{R['pair'][k]},{R['row'][k]},{R['sid1'][k]},"
                    f"{R['sid2'][k]},{R['stratum'][k]},{R['sbin'][k]},"
                    f"{R['iv'][k]},{R['ig'][k]},{float(R['q'][k])!r},"
                    f"{float(R['vt'][k])!r},{float(R['gam'][k])!r},{cls}\n")
        f.flush()
        os.fsync(f.fileno())
    return W.sha_file(path)


HEX64 = set('0123456789abcdef')


def _is_sha(x):
    return isinstance(x, str) and len(x) == 64 and set(x) <= HEX64


def need_keys(meta):
    """the keys a data file's meta must carry, by `which` and `class`; each
    present and not empty (PREREG-DR4-WB1.md, Section 9, step 10)"""
    k = ['class', 'list', 'list_sha256', 'candidate_list', 'which', 'rot',
         'kept_pairs_sha256', 'manifest_A', 'manifest_B1', 'gate_A_sha256',
         'gate_mark2_sha256', 'jobs', 'pairs_csv_sha256', 'program_sha256', 'rv_rule',
         'rv_counts', 'edges', 'n_pairs']
    if meta.get('which') == 'all':
        k += ['manifest_B2', 'gate_B1_sha256', 'gate_mark3_sha256',
              'test4_csv_sha256']
    if meta.get('class') == 'rehearsal':
        k += ['marker']
    return k


def meta_problems(meta):
    """-> list of problems (empty = a complete meta): a missing or empty key,
    a hash that is not 64 hex digits, a class or letter out of place, a
    marker on a real file or none on a rehearsal file"""
    import dr4_wb1_real as W
    bad = [f'missing {x}' for x in need_keys(meta)
           if meta.get(x) in (None, '', [], {})]
    for x in need_keys(meta):
        if (x.endswith('_sha256') or x.startswith('manifest_')) \
                and x in meta and not _is_sha(meta[x]):
            bad.append(f'{x} is not a SHA-256')
    c, L = meta.get('class'), meta.get('list')
    if c not in ('real', 'rehearsal'):
        bad.append(f'class {c!r}')
    if c == 'real' and (L != 'q' or 'marker' in meta):
        bad.append(f'a real file with list {L!r} or a marker')
    if c == 'rehearsal' and (L not in REH_LETTERS or meta.get('marker') != W.MARK):
        bad.append(f'a rehearsal file with list {L!r} or without the marker')
    if meta.get('which') not in ('B1', 'all'):
        bad.append(f"which {meta.get('which')!r}")
    if not meta.get('jobs') or (c == 'real' and not all(meta['jobs'].values())):
        bad.append('job records missing')
    extra = sorted(set(meta) - set(META_KEYS))
    if extra:
        bad.append(f'keys outside the data side\'s form: {extra}')
    return bad


def load_data(npz, consumer_class, pairs_csv=None, test4_csv=None):
    """the reference consumer of a data file (PREREG-DR4-WB1.md, Section 9, step 10): exactly
    the arrays counts, pairs, meta; meta complete (meta_problems); the
    file's class equal to the consumer's class (a real file is refused by a
    rehearsal consumer and the other way round); each per-pair file given
    re-hashed and compared with the meta, and its `class` column equal to the
    class. -> (counts, pairs, meta); SystemExit on any failure"""
    import json
    import dr4_wb1_real as W
    with np.load(npz, allow_pickle=False) as z:
        if sorted(z.files) != ['counts', 'meta', 'pairs']:
            raise SystemExit(f'{npz}: arrays {sorted(z.files)}')
        counts, pairs = z['counts'], z['pairs']
        meta = json.loads(str(z['meta']))
    bad = meta_problems(meta)
    if bad:
        raise SystemExit(f'{npz}: meta incomplete: {bad}')
    if meta['class'] != consumer_class:
        raise SystemExit(f"{npz}: a {meta['class']}-class file refused by a "
                         f"{consumer_class}-class consumer")
    for path, key in ((pairs_csv, 'pairs_csv_sha256'),
                      (test4_csv, 'test4_csv_sha256')):
        if path is None:
            continue
        if meta.get(key) is None or W.sha_file(path) != meta[key]:
            raise SystemExit(f'{path}: SHA-256 differs from meta {key}')
        cl = {ln.rsplit(',', 1)[1] for ln in io.open(
            path, encoding='utf-8').read().splitlines()[1:]}
        if cl != {consumer_class}:
            raise SystemExit(f'{path}: class column {sorted(cl)}')
    re_ = np.zeros_like(counts)
    np.add.at(re_, tuple(np.asarray(pairs).T), 1)
    if not np.array_equal(re_, counts) or len(pairs) != meta['n_pairs']:
        raise SystemExit(f'{npz}: pairs do not rebuild counts')
    return counts, pairs, meta


def save_npz_det(f, **arrays):
    """an npz whose bytes depend only on the arrays (a stored zip with fixed
    entry times), so that a resumed step can be compared byte for byte"""
    import zipfile
    with zipfile.ZipFile(f, 'w', zipfile.ZIP_STORED) as z:
        for k in sorted(arrays):
            b = io.BytesIO()
            np.lib.format.write_array(b, np.asanyarray(arrays[k]), allow_pickle=False)
            z.writestr(zipfile.ZipInfo(k + '.npy', date_time=(1980, 1, 1, 0, 0, 0)),
                       b.getvalue())


def write_data(prefix, R, meta, which, cls, names=None):
    """the two per-pair csv files first, then the npz whose meta names their
    SHA-256 (the npz's own SHA-256 is in the status file). cls is set by the
    mode (unblind: from `rehearse`), never by a flag; a real-class file only
    under the real names, a rehearsal-class file never there. Every meta key
    of the data side's form present and non-empty before anything is written."""
    import json
    import dr4_wb1_real as W
    real_name = os.path.basename(prefix) in REAL_PREFIXES
    assert cls in ('real', 'rehearsal') and (cls == 'real') == real_name, \
        f'class {cls!r} with output {prefix}'
    counts = R['D2'].astype(np.int64)
    assert np.array_equal(counts.astype(float), R['D2'])
    pairs = np.stack([R['stratum'], R['sbin'], R['iv'], R['ig']],
                     axis=1).astype(np.int64)
    chk = np.zeros_like(counts)
    np.add.at(chk, tuple(pairs.T), 1)
    assert np.array_equal(chk, counts), 'pairs do not rebuild the counts'
    if which == 'B1':
        assert counts[:, 1:].sum() == 0, 'B1: a wide bin is filled'
    meta = dict(meta, rv_rule=RV_NOTE, rv_counts=R['rv_counts'],
                edges=list(R['edges']), n_pairs=int(len(pairs)),
                which=which, program_sha256=W.sha_file(os.path.abspath(__file__)),
                pairs_csv_sha256='0'*64,
                **({'test4_csv_sha256': '0'*64} if which == 'all' else {}))
    bad = meta_problems(meta)
    assert not bad, f'meta incomplete before writing: {bad}'
    names = names or dict(npz=prefix + '.npz', pairs=prefix + '_pairs.csv',
                          test4=prefix + '_test4.csv')
    for p_ in names.values():
        assert not os.path.exists(p_), f'{p_} exists'
    meta['pairs_csv_sha256'] = write_pairs(names['pairs'], R, cls)
    if which == 'all':
        meta['test4_csv_sha256'] = write_test4(names['test4'], R, cls)
    assert not meta_problems(meta)
    with open(names['npz'], 'xb') as f:
        save_npz_det(f, counts=counts, pairs=pairs,
                     meta=np.array(json.dumps(meta, sort_keys=True)))
        f.flush()
        os.fsync(f.fileno())
    return meta


REAL_PREFIXES = ('dr4_wb1_data_B1', 'dr4_wb1_data_all')


def real_prefix(mode):
    return 'data/dr4_wb1_data_' + ('B1' if mode == 'unblind-B1' else 'all')


def write_status(path, lines):
    with io.open(path, 'x', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')


def publish_x(tmp, final):
    """exclusive publish: a hard link to the final name (refused if the name
    exists, on Windows as elsewhere), then the temporary name removed; a file
    is never overwritten"""
    os.link(tmp, final)
    os.remove(tmp)


def write_whole(path, lines):
    """a file written whole: a temporary file, flushed and synced, then
    published exclusively"""
    tmp = f'{path}.part-{os.getpid()}-{os.urandom(4).hex()}'
    with io.open(tmp, 'x', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')
        f.flush()
        os.fsync(f.fileno())
    publish_x(tmp, path)


def append_synced(path, line):
    """one line appended, flushed and synced; if the file's last line was
    torn (no newline), the newline comes first (an append, nothing rewritten)"""
    with open(path, 'rb') as f:
        f.seek(0, 2)
        torn = False
        if f.tell() > 0:
            f.seek(-1, 2)
            torn = f.read(1) != b'\n'
    with io.open(path, 'a', encoding='utf-8', newline='\n') as f:
        f.write(('\n' if torn else '') + line + '\n')
        f.flush()
        os.fsync(f.fileno())


ATT_END = 'record: complete'


def read_attempt(path):
    """the attempt record: -> (header dict, number of resumes) or (None, why).
    Whole means: first line 'attempt', then key: value lines, then exactly
    the line ATT_END, then only 'resumed: <UTC>' lines"""
    try:
        raw = io.open(path, encoding='utf-8').read()
    except (OSError, UnicodeDecodeError) as ex:
        return None, f'unreadable ({type(ex).__name__})'
    L = raw.split('\n')
    if not raw.endswith('\n'):
        L.append('')                                   # a last line without its newline
    if L[0] != 'attempt' or L.count(ATT_END) != 1:
        return None, 'not a whole attempt record'
    i = L.index(ATT_END)
    head, tail = L[1:i], [x for x in L[i + 1:] if x != '']
    full = [x for x in tail if is_resumed(x)]
    torn = [x for x in tail if not is_resumed(x) and is_resumed_part(x)]
    if any(': ' not in x for x in head) or len(full) + len(torn) != len(tail):
        return None, 'not a whole attempt record'
    h = dict(x.split(': ', 1) for x in head)
    if torn:
        h['_torn'] = torn        # torn `resumed:` lines: not counted, reported
    return h, len(full)


RESUMED = 'resumed: DDDD-DD-DDTDD:DD:DDZ'


def is_resumed(x):
    return len(x) == len(RESUMED) and is_resumed_part(x)


def is_resumed_part(x):
    """x is the form of a `resumed: <UTC>` line or a start of it (a line torn
    by an interruption during its append)"""
    return 0 < len(x) <= len(RESUMED) and all(
        (c.isdigit() if t == 'D' else c == t) for c, t in zip(x, RESUMED))


def pid_alive(pid):
    """True if a process with this id lives (Windows: OpenProcess and
    GetExitCodeProcess; never a signal, which on Windows would end it)"""
    try:
        pid = int(pid)
    except (TypeError, ValueError):
        return False
    if os.name == 'nt':
        import ctypes
        k32 = ctypes.windll.kernel32
        h = k32.OpenProcess(0x1000, False, pid)      # PROCESS_QUERY_LIMITED_INFORMATION
        if not h:
            return k32.GetLastError() == 5            # access denied: it exists
        code = ctypes.c_ulong()
        ok = k32.GetExitCodeProcess(h, ctypes.byref(code))
        k32.CloseHandle(h)
        return bool(ok) and code.value == 259         # STILL_ACTIVE
    try:
        os.kill(pid, 0)
        return True
    except OSError:
        return False


def proc_start(pid):
    """the creation time of a live process (Windows FILETIME, as an integer),
    None if it does not live or cannot be read"""
    try:
        pid = int(pid)
    except (TypeError, ValueError):
        return None
    if os.name != 'nt':
        try:
            return int(os.stat(f'/proc/{pid}').st_mtime_ns)
        except OSError:
            return None
    import ctypes
    k32 = ctypes.windll.kernel32
    h = k32.OpenProcess(0x1000, False, pid)
    if not h:
        return None
    c, e, k, u = (ctypes.c_ulonglong() for _ in range(4))
    ok = k32.GetProcessTimes(h, ctypes.byref(c), ctypes.byref(e), ctypes.byref(k), ctypes.byref(u))
    k32.CloseHandle(h)
    return int(c.value) if ok else None


def lock_holder_alive(text):
    """the holder recorded as '<pid> <start time>' lives: its process lives
    and has that start time (a reused process id with another start time is
    not the holder)"""
    parts = (text or '').split()
    if len(parts) != 2 or not pid_alive(parts[0]):
        return False
    st = proc_start(parts[0])
    return st is None or str(st) == parts[1]       # unreadable start: treated as the holder


def take_step_lock(prefix):
    """the step's own lock: the directory <prefix>.lock.d (atomic), the
    process id and its start time inside by a temporary name and a rename;
    held while that file is missing or its process lives with that start
    time; stale when that process is dead or a live process has its id with
    another start time (a reused id), the record read again just before the
    removal; the program decides, nothing is removed by hand. -> the lock directory;
    SystemExit if held (nothing written)"""
    lk = prefix + '.lock.d'
    for _ in range(2):
        try:
            os.mkdir(lk)
        except FileExistsError:
            pf = os.path.join(lk, 'pid')
            pid = io.open(pf).read().strip() if os.path.isfile(pf) else None
            if pid is None or lock_holder_alive(pid):
                raise SystemExit(f'{lk}: another call of this step is running (process '
                                 f'{pid or "being written"}); nothing written')
            again = io.open(pf).read().strip() if os.path.isfile(pf) else None
            if again != pid:
                raise SystemExit(f'{lk}: taken meanwhile; nothing written')
            os.remove(pf)
            os.rmdir(lk)
            continue
        tmp = os.path.join(lk, f'pid.tmp.{os.getpid()}')
        io.open(tmp, 'w').write(f'{os.getpid()} {proc_start(os.getpid())}')
        os.replace(tmp, os.path.join(lk, 'pid'))
        return lk
    raise SystemExit(f'{lk}: could not be taken; nothing written')


def release_step_lock(lk):
    pf = os.path.join(lk, 'pid')
    if os.path.isfile(pf) and io.open(pf).read().split()[:1] == [str(os.getpid())]:
        os.remove(pf)
        os.rmdir(lk)


INPUT_MODULES = ('dr4_road_counts.py', 'dr4_t3_build.py', 'dr4_t3_loader.py', 'dr4_t3_tap.py',
                 'dr4_t3b_sample.py', 'dr4_wb1_data.py', 'dr4_wb1_model.py', 'dr4_wb1_pull.py',
                 'dr4_wb1_real.py', 'stage4qg_depth.py')   # also those imported inside functions


class Killed(BaseException):
    """a simulated interruption (rehearsal class only, WB1_DATA_KILL_AT)"""


def kill_point(name, rehearse):
    if rehearse and os.environ.get('WB1_DATA_KILL_AT') == name:
        raise Killed(name)


def unblind(mode, adir, b1, b2, rows, i1, i2, list_name, list_sha, d,
            gates, prefix, rehearse, jobs=JOBS, letter=None, resume=False,
            catalogue_path=None):
    """the unblinding modes. Real (rehearse False): class real, letter q, the
    gates at their fixed paths with their kind lines and no rehearsal
    marker, job records of every pull directory used, outputs
    data/dr4_wb1_data_B1* or data/dr4_wb1_data_all*. Rehearsal (the checks and
    the chain rehearsal): class rehearsal, a stand-in letter (f, g, h), every
    gate with the marker, outputs named *rehearsal* outside those names.

    The lock (gates, manifests, list hash, job records, pull B complete)
    reads no velocity and writes nothing; a refusal there leaves no file.
    After the lock (PREREG-DR4-WB1.md, Section 9, and rulings of Section 12):
    the attempt file <prefix>.attempt is written whole (temporary file,
    flush, fsync, exclusive publish) with the record of the inputs (program,
    pull files, manifest, list, gates); every output is computed to a
    temporary name and then published exclusively (never overwritten); the
    status file <prefix>_status.txt with `status: DONE` is written LAST and
    is the only mark of a complete step (its `resumes:` line counts the
    resumes). An error of the program's own or a failed check writes
    <prefix>_status_FAILED_<k>.txt (k = the resumes so far), which no reader
    takes for the status; an interruption writes nothing. A second call
    refuses while the attempt file exists unless it says --resume; a resume
    needs a whole attempt record and no DONE, checks the inputs' hashes
    against the record, appends `resumed: <UTC>` (flush, fsync), computes
    everything again, publishes what is missing and requires every present
    output to be byte-identical to the new one. A damaged attempt record
    refuses for good: the test stops.

    Gates (PREREG-DR4-WB1.md, Section 2): unblind-B1 needs A and mark2 (the mark-2 gate names
    the list's SHA-256 and pull A's manifest); unblind-B2 needs A, mark2, B1
    and mark3 (B1 and mark3 name pull B1's manifest). No rebuild exists in
    this test (PREREG-DR4-WB1.md, Section 4): the real class writes list q only."""
    import datetime
    import dr4_wb1_pull as PULL
    import dr4_wb1_real as W
    cls = 'rehearsal' if rehearse else 'real'
    letter = letter or ('f' if rehearse else 'q')
    real = dict(A=GATE_A, mark2=GATE_MARK2, B1=GATE_B1, mark3=GATE_MARK3)
    if rehearse:
        assert letter in REH_LETTERS, f'rehearsal letter {letter!r}'
        assert all(W.canon(gates[k]) != W.canon(real[k]) for k in gates), \
            'rehearsal: a real gate path'
        assert 'rehearsal' in os.path.basename(prefix) and \
            not prefix.replace(os.sep, '/').startswith('data/dr4_wb1_data'), \
            'rehearsal: the output name must carry "rehearsal" and not be a real name'
    else:
        if letter != 'q':
            raise SystemExit('the real modes write list q only (no rebuild)')
        if gates != real:
            raise SystemExit('the real modes take the gates at their paths')
        if prefix != real_prefix(mode):
            raise SystemExit('real output name')
    if not _is_sha(list_sha):
        raise SystemExit(f'list SHA-256 {list_sha!r} is not a SHA-256')
    # ---- the lock: nothing written, no velocity read
    check_list(rows, i1, i2, list_sha, d)
    ok, why = W.gate_status(adir, gates['A'], rehearse, list_sha, jobs)
    if not ok:
        raise SystemExit(f'gate A: {why}')
    if f'list: {letter}' not in io.open(gates['A'], encoding='utf-8').read().splitlines():
        raise SystemExit(f'gate A: no line "list: {letter}"')
    manA, why = PULL.verify_manifest(adir)
    if manA is None:
        raise SystemExit(why)
    man1, why = PULL.verify_manifest(b1)
    if man1 is None:
        raise SystemExit(why)
    need_g = ['mark2', 'B1', 'mark3'] if mode == 'unblind-B2' else ['mark2']
    for k in need_g:
        g = gates.get(k)
        if not g or not os.path.isfile(g):
            raise SystemExit(f'gate {k}: {g} missing')
        if W.gate_kind(g) != k:
            raise SystemExit(f'gate {k}: {g} is of kind {W.gate_kind(g)!r}')
        ok, why = PULL.gate_ok(g, list_sha, manA if k == 'mark2' else man1, kind=k,
                               rehearsal=bool(rehearse))
        if not ok:
            raise SystemExit(f'gate {k}: {why}')
        if f'list: {letter}' not in io.open(g, encoding='utf-8').read().splitlines():
            raise SystemExit(f'gate {k}: no line "list: {letter}"')
        marked = W.MARK in io.open(g, encoding='utf-8').read().splitlines()
        if marked != rehearse:
            raise SystemExit(f'gate {k}: rehearsal marker '
                             f'{"missing" if rehearse else "present"}')
    meta = dict(**{'class': cls}, list=letter, list_sha256=list_sha,
                candidate_list=list_name, manifest_A=manA, manifest_B1=man1,
                rot=1, kept_pairs_sha256=W.sha_file(os.path.join(adir, W.KEPT)),
                gate_A_sha256=W.sha_file(gates['A']))
    if rehearse:
        meta['marker'] = W.MARK
    for k in need_g:
        meta[f'gate_{k}_sha256'] = W.sha_file(gates[k])
    if mode == 'unblind-B2':
        if not b2:
            raise SystemExit('unblind-B2 needs the pull B2 directory')
        man2, why = PULL.verify_manifest(b2)
        if man2 is None:
            raise SystemExit(why)
        meta['manifest_B2'] = man2
    J = W.jobs_for([x for x in (adir, b1, b2) if x], jobs)
    if not rehearse:
        none = [k for k, v in J.items() if not v]
        if none:
            raise SystemExit(f'no job records for {none} in {jobs}')
    # keyed by each directory's own name, not by the path as typed (the npz
    # bytes must not depend on the spelling of a path)
    meta['jobs'] = {os.path.basename(os.path.normpath(k)): v for k, v in J.items()}
    for bdir in [x for x in (b1, b2) if x]:
        rc_ = os.path.join(bdir, 'reconcile.txt')
        last = (io.open(rc_, encoding='utf-8').read().splitlines() or [''])[-1] \
            if os.path.isfile(rc_) else None
        if not os.path.isfile(os.path.join(bdir, 'pullB.vot')) or last != 'COMPLETE':
            raise SystemExit(f'{bdir}: pullB.vot missing or reconcile.txt not COMPLETE '
                             f'({last!r}); the attempt is not used')
    which = 'B1' if mode == 'unblind-B1' else 'all'
    att, stat = prefix + '.attempt', prefix + '_status.txt'
    outs = [('pairs', prefix + '_pairs.csv')] + (
        [('test4', prefix + '_test4.csv')] if which == 'all' else []) + [('npz', prefix + '.npz')]
    now = lambda: datetime.datetime.now(datetime.timezone.utc).strftime(  # noqa: E731
        '%Y-%m-%dT%H:%M:%SZ')
    head = [f'class: {cls}', f'list: {letter}', f'list_sha256: {list_sha}',
            f'mode: {mode}'] + ([W.MARK] if rehearse else [])
    # the record of the inputs (PREREG-DR4-WB1.md, Section 9, steps 5 and 9):
    # every file the step executes or reads: this program and every module it
    # imports from calcs/ (INPUT_MODULES), the catalogue (or 'none' for a
    # synthetic one), the job records of the pull directories used (their
    # content, not the whole jobs file, which later pulls append to), the pull
    # files (their manifests), the manifest, the list and the gates
    import json
    record = dict(cls=cls, list=letter, list_sha256=list_sha, mode=mode,
                  program_sha256=W.sha_file(os.path.abspath(__file__)),
                  **{f'module_{m_}': W.sha_file(os.path.join(HERE, m_)) for m_ in INPUT_MODULES},
                  catalogue_sha256=(W.sha_file(catalogue_path) if catalogue_path else 'none'),
                  job_records_sha256=hashlib.sha256(json.dumps(
                      meta['jobs'], sort_keys=True).encode('utf-8')).hexdigest(),
                  manifest_A=manA, manifest_B1=man1, manifest_B2=meta.get('manifest_B2', 'none'),
                  kept_pairs_sha256=meta['kept_pairs_sha256'],
                  **{f'gate_{k}_sha256': meta[f'gate_{k}_sha256'] for k in ['A'] + need_g})
    lk = take_step_lock(prefix)
    try:
        return _unblind_locked(mode, prefix, att, stat, outs, record, head, resume, rehearse,
                               cls, which, meta, d, rows, i1, i2, adir, b1, b2, now)
    finally:
        release_step_lock(lk)


def _unblind_locked(mode, prefix, att, stat, outs, record, head, resume, rehearse, cls,
                    which, meta, d, rows, i1, i2, adir, b1, b2, now):
    import dr4_wb1_real as W
    if os.path.exists(stat):
        raise SystemExit(f'{stat} exists: the step is complete (status DONE); nothing to do')
    if not resume:
        if os.path.exists(att) or any(os.path.exists(f) for _, f in outs):
            raise SystemExit(f'{att} or an output exists: an earlier call was interrupted or '
                             f'failed; call again with --resume (nothing written)')
        write_whole(att, ['attempt'] + [f'{k}: {v}' for k, v in record.items()]
                    + [f'started: {now()}', ATT_END])
        n_res = 0
    else:
        if not os.path.exists(att):
            raise SystemExit(f'--resume: no attempt file {att}; nothing to resume')
        rec, n_res = read_attempt(att)
        if rec is not None and rec.get('_torn'):
            print(f'{att}: a torn last line {rec["_torn"]!r} (not counted)')
        if rec is None:
            raise SystemExit(f'{att}: {n_res}; a damaged attempt record refuses for good: '
                             f'the test stops (PREREG-DR4-WB1.md, Section 12)')
        bad = sorted(k for k in record if rec.get(k) != str(record[k]))
        if bad:
            raise SystemExit(f'--resume: the inputs differ from the attempt record in {bad}; '
                             f'refused')
        append_synced(att, f'resumed: {now()}')
        n_res += 1
    kill_point('attempt', rehearse)
    part = f'.part-{os.getpid()}-{os.urandom(4).hex()}'      # unique to this call
    tmpn = {k: f + part for k, f in outs}
    try:
        R = data_side(d, rows, i1, i2, adir, {'B1': b1, 'B2': b2}, True,
                      'dr4', which)
        meta = write_data(prefix, R, meta, which, cls, names=dict(
            tmpn, **({} if which == 'all' else {'test4': prefix + '_test4.csv' + part})))
        for i_, (k, f) in enumerate(outs):
            if os.path.exists(f):
                same = io.open(f, 'rb').read() == io.open(tmpn[k], 'rb').read()
                os.remove(tmpn[k])
                if not same:
                    raise SystemExit(f'{f} exists and differs from the output computed now; '
                                     f'refused (nothing deleted, nothing overwritten)')
            else:
                publish_x(tmpn[k], f)
            if i_ == 0:
                kill_point('publish', rehearse)
        kill_point('beforedone', rehearse)
        rec_end, n_end = read_attempt(att)          # the resumes as the record stands now
        n_res = n_end if rec_end is not None else n_res
        files = [f'npz_sha256: {W.sha_file(prefix + ".npz")}',
                 f'pairs_csv_sha256: {meta["pairs_csv_sha256"]}'] + (
            [f'test4_csv_sha256: {meta["test4_csv_sha256"]}']
            if which == 'all' else [])
        write_whole(stat, ['status: DONE'] + head + files
                    + [f'resumes: {n_res}', f'ended: {now()}'])
    except (Exception, SystemExit) as ex:
        # an error of the program's own or a failed check: a FAILED status under
        # its own name (the readers read only <prefix>_status.txt, which only
        # DONE ever takes); an interruption writes nothing
        why = f'{type(ex).__name__}: {ex}'.replace('\n', ' ')[:300]
        for t_ in list(tmpn.values()) + [prefix + '_test4.csv' + part]:
            if os.path.exists(t_):
                os.remove(t_)                   # this call's own temporary outputs
        fs = f'{prefix}_status_FAILED_{n_res}.txt'
        if not os.path.exists(fs):
            write_whole(fs, [f'status: FAILED ({why})'] + head + [f'resumes: {n_res}',
                                                                  f'ended: {now()}'])
        raise
    print(f"{mode}: {len(R['q'])} pairs in the counts; {RV_NOTE}; counts "
          f"{R['rv_counts']} -> {prefix}.npz, {prefix}_pairs.csv; {stat}")
    return R


def main():
    os.chdir(ROOT)
    a = sys.argv[1:]
    if len(a) == 2 and a[0] == 'gateA':
        import dr4_wb1_model as M
        assert not os.path.exists(GATE_A), f'{GATE_A} exists'
        d = catalogue()
        rows, i1, i2 = M.read_candidates()
        L = gate_A_lines(a[1], rows, i1, i2, M.LIST, M.CAND_SHA, d,
                         rehearse=False)
        write_gate(GATE_A, L)
        print('\n'.join(L))
        return
    if len(a) == 2 and a[0] == 'devplay':
        print('\n'.join(devplay(a[1], catalogue())))
        return
    if len(a) == 5 and a[0] == 'devdata':
        import dr4_wb1_real as W
        if os.path.basename(a[4]).startswith('dr4_wb1_data') or \
                W.canon(os.path.dirname(a[4]) or '.') == W.canon('data'):
            raise SystemExit(f'devdata: {a[4]} is or may become a real name; refused')
        out, rot, rv, npz = a[1], a[2] == '1', a[3], a[4]
        d = catalogue()
        rows, i1, i2, _ = dev_list(d)
        R = data_side(d, rows, i1, i2, os.path.join(out, 'A'),
                      {'B1': os.path.join(out, 'B1'),
                       'B2': os.path.join(out, 'B2')}, rot, rv, 'all')
        with open(npz, 'xb') as f_:                # never over an existing file
            np.savez(f_, D2=R['D2'], vt=R['vt'], gam=R['gam'], s_d=R['s_d'],
                     q=R['q'], row=R['row'], rv_counts=str(R['rv_counts']))
        print(f"devdata: {R['n_used']} pairs used; rv {R['rv_counts']}")
        return
    if a and a[0] in ('unblind-B1', 'unblind-B2'):
        if os.environ.get('WB1_UNBLIND') != '1':
            raise SystemExit('the unblinding modes need WB1_UNBLIND=1')
        import dr4_wb1_model as M
        mode = a[0]
        resume = '--resume' in a
        a = [x for x in a if x != '--resume']
        assert len(a) == (3 if mode == 'unblind-B1' else 4), __doc__
        b2 = a[3] if mode == 'unblind-B2' else None
        rows, i1, i2 = M.read_candidates()
        unblind(mode, a[1], a[2], b2, rows, i1, i2, M.LIST, M.CAND_SHA,
                catalogue(), dict(A=GATE_A, mark2=GATE_MARK2, B1=GATE_B1,
                                  mark3=GATE_MARK3),
                real_prefix(mode), rehearse=False, resume=resume,
                catalogue_path=LDR.CATALOGUE)
        return
    raise SystemExit(__doc__)


if __name__ == '__main__':
    main()
