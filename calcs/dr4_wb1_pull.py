# -*- coding: utf-8 -*-
"""dr4_wb1_pull.py: the archive pulls of the DR4 test WB1 (pulls A, B1, B2
of the registration draft, Section 9 steps 6, 8 and 9) and the development
test of the server-side match. The DRY modes can be read and run before
anything is asked of the archive.

Environment, read ONCE at the start of the process (before any project
module is imported) and printed by every mode:
  WB1_LIST        baseline (default) | v4: the candidate list (table LISTS
                  of calcs/dr4_wb1_model.py)
  WB1_MATCH       matchlocal (default) | server: the match of pull A; the
                  server route refuses in real pulls (its devtest never
                  passed: aborted at the anonymous 60 s limit, 2026-12-17)
  WB1_PULL_GO     1 = real pulls allowed (with every other condition)
  WB1_DEVTEST_GO  1 = the real devtest allowed (with the working-tree check)

Modes (repository root):
  dry A | dry B1 | dry B2 | dry devtest   no network, no archive, no
      archive client; the ADQL, the columns, the upload shapes, the
      directory a real run would create, what it records; every guard line
      comes from running its test here (synthetic data for the tests of the
      record, reconciliation, gate and null code).
  dry-all          the dry modes for both lists and dry devtest
                   -> data/dr4_wb1_pull_dry.txt
  A                pull A (errors and quality columns, the match)
  B1 <dir A>       pull B1 (close bin)
  B2 <dir A> <dir B1>   pull B2 (the three wide bins)
  devtest          the server-side match on the 14,071 already-read pairs
                   of Test 3, compared with Test 3's stored counterparts
      Real modes refuse unless every condition printed holds:
        R1 WB1_PULL_GO=1 (devtest: WB1_DEVTEST_GO=1);
        R2 PREREG-DR4-WB1.md is a regular file, present in the tree of the
           local remote-tracking ref origin/main and equal to it (git, no
           network; origin/main is as fresh as the last fetch);
        R3 this script, its helper modules and the chosen list are regular
           files, tracked, and equal to HEAD (devtest: the same);
        R4 A: WB1_MATCH is matchlocal;
           B1: GATE_A ends in PASS and names the list SHA-256 and the
           MANIFEST SHA-256 of the pull A directory given;
           B2: the same for GATE_A, and GATE_B1 for the B1 directory given;
        R5 B1, B2: the pull directories given verify against their
           MANIFEST.sha256, and their counterparts belong to the chosen list.

THE MATCH. The counterpart rule of PREREG-DR4-T3T4.md Section 1 with its
dated addition A3 (a) (calcs/dr4_t3_build.py match(), T3_MATCH=src): EDR3
position moved from J2016.0 to J2017.5; a candidate is an AGIS row
(astro_pipeline = 3) within 60 mas (+0.01 mas, Test 3's tolerance) whose G
minus EDR3 G lies in [-0.25, +0.35] or whose G is null, and whose identifier
is in gaiadr4.gaia_source; exactly one candidate; six-parameter solution.
Not used: equal identifiers between releases (DR4-T0-READING.md Section 4)
and dr3_neighbourhood (the match-table trap).
  server (NOT USED; refused in real pulls): upload pair, star, EDR3
    source_id; the archive joins gaiadr3.gaia_source, moves the position
    with IVO_EPOCH_PROP_POS (DR4-DPACP-209, p. 3) and cone-matches. Its
    devtest of 2026-12-17 was aborted at the anonymous 60 s limit in all
    four attempts (3,000, 500, 500 and 20 rows; data/dr4_wb1_jobs.jsonl).
  matchlocal (the route; default): Test 3's match, its pull A texts and
    part size (ADQL_A1, ADQL_A2, 3,000 rows). NOT BLIND BY INFORMATION
    (PREREG-DR4-WB1.md, Section 2): during the match the catalogue's EDR3 columns ra, dec,
    pmra, pmdec and G of both stars are in memory (the whole columns); the
    positions moved to the DR4 epoch and the EDR3 G are uploaded; the
    archive returns identifiers, DR4 positions, epoch, errors and quality
    columns; the moved positions and the DR4 positions are dropped before
    pull A is written; nothing is printed but counts. The archive keeps an
    anonymous job's result for 24 hours at the job address the record
    names; it is not fetched again. A logged-in user would have a limit of
    120 minutes instead of 1 and could run the archive-side match; not used
    (no account in this program).
  Pull A writes the manifest of PREREG-DR4-WB1.md, Section 2 (kept_pairs.csv); pulls B1 and
  B2 upload its pairs of their bins and must return every one complete
  (both stars, the manifest's DR4 identifiers, motions not missing), else
  they exit with a failure; a second attempt is allowed once (R6, counted
  from the job record). B2 also needs GATE_MARK3 and GATE_RATES (the
  error rates on the real tables; PREREG-DR4-WB1.md, Section 9).

Acceleration solutions: gaia_source holds no proper motion for sources whose
adopted solution is not AGIS; every DR4 proper motion and parallax comes
from all_source_astrometry with astro_pipeline = 3; counterparts are counted
by astrometry_origin. Nulls: masked VOTable values and the 1e20 fill are
counted per column (null_count); tables are stored as returned.

Records: every archive job is appended to JOBS (one JSON line) the moment
the archive returns its id and creation time, before download, and again in
a finally clause with its end state; the SHA-256 of each table is taken right
after it is written. Every pull directory ends with MANIFEST.sha256.
"""
import os
import sys

ENV = {k: os.environ.get(k, '') for k in
       ('WB1_LIST', 'WB1_MATCH', 'WB1_PULL_GO', 'WB1_DEVTEST_GO')}

import csv                                                    # noqa: E402
import hashlib                                                # noqa: E402
import io                                                     # noqa: E402
import json                                                   # noqa: E402
import subprocess                                             # noqa: E402
import tempfile                                               # noqa: E402
import time                                                   # noqa: E402

import numpy as np                                            # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
os.chdir(ROOT)
sys.path.insert(0, HERE)
import dr4_t3_build as B                                      # noqa: E402
import dr4_wb1_model as M                                     # noqa: E402
from dr4_t3_loader import SBINS                               # noqa: E402

SCRIPT = 'calcs/dr4_wb1_pull.py'
HELPERS = ('calcs/dr4_t3_build.py', 'calcs/dr4_t3_loader.py',
           'calcs/dr4_t3_tap.py', 'calcs/dr4_wb1_model.py')
PREREG = 'PREREG-DR4-WB1.md'
JOBS = 'data/dr4_wb1_jobs.jsonl'
DRY_OUT = 'data/dr4_wb1_pull_dry.txt'
GATE_A = 'data/dr4_wb1_gate_A.txt'
GATE_B1 = 'data/dr4_wb1_gate_B1.txt'
GATE_MARK3 = 'data/dr4_wb1_gate_mark3.txt'  # after power mark 3 (PREREG-DR4-WB1.md, Section 9)
KEPT = 'kept_pairs.csv'                     # the manifest of PREREG-DR4-WB1.md, Section 2
MAX_B_ATTEMPTS = 2                          # a failed B pull: repeated once
GATE_MARK2 = 'data/dr4_wb1_gate_mark2.txt'  # after power mark 2 (PREREG-DR4-WB1.md, Section 9)
GATE_RATES = 'data/dr4_wb1_gate_rates.txt'  # error rates on the real tables
# the marker line of a rehearsal-class gate, as calcs/dr4_wb1_decide.py MARK
# writes it; a gate holding it is refused on every path of this script
REHEARSAL_MARK = 'rehearsal: STAND-IN (checks only; no real mode accepts it)'
GATE_KIND = {GATE_A: 'A', GATE_MARK2: 'mark2', GATE_B1: 'B1',
             GATE_MARK3: 'mark3', GATE_RATES: 'rates'}  # their first lines
DEVTEST_FILE = 'data/dr4_wb1_devtest.txt'
DEVTEST_MIN = 0.995
DEV_IDS = B.IDS                                   # data/dr4_t0_ids.csv
DEV_IDS_SHA = ('1d06e423bdb6e121e442bb53fd36d18db19c8cb8f5579b71bbdce46a9af97a'
               'c5')                              # PREREG-DR4-T3T4.md Sec. 1
DEV_CP = 'data/dr4_t3_pull/t3cp.csv'              # Test 3 counterparts (ids)
NROW = 3000
NROW_AS = 20      # parts of ADQL_AS1 (aborted at the 60 s limit at 3,000 and 500 rows, 2026-12-17)
EP_EDR3 = 2016.0
EP_DR4 = B.REF_EPOCH
R_CONE = B.R_MATCH_MAS + 0.01                     # Test 3's tolerance
CLOSE = SBINS[0]
WIDE = tuple(SBINS[1:])
LIST_COLS = ('source_id1', 'source_id2', 'sep_AU')   # read from the list
VALUE_WORDS = ('pmra', 'pmdec', 'pm1', 'pm2', 'radial_velocity', 'rv1',
               'rv2', 'vel')
VALUE_COLS = ('ra', 'dec', 'pmra', 'pmdec', 'pm', 'parallax',
              'radial_velocity', 'dr2_radial_velocity', 'rv',
              'angular_distance', 'dist', 'distance')
A_COLS = ('pair', 'star', 'edr3_source_id', 'source_id', 'ref_epoch',
          'astro_pipeline', 'astrometric_params', 'quality_flag',
          'pmra_error', 'pmdec_error', 'pmra_pmdec_corr', 'ruwe',
          'astrometric_gof_al', 'visibility_periods_used',
          'unreliable_astrometry', 'blended', 'phot_g_mean_mag',
          'astrometry_origin')
B_COLS = ('star', 'source_id', 'pmra', 'pmdec', 'parallax',
          'radial_velocity', 'radial_velocity_error')

# The server-side match in two statements (correction after attempts 1 and
# 2 of 2026-12-17: the single joined statement was aborted at the anonymous
# 60 s limit with 3,000 and with 500 rows, as Test 3's joined pull A was;
# Test 3 split it the same way, calcs/dr4_t3_build.py L91-122). The rule is
# unchanged: statement 1 is the cone around the propagated EDR3 position
# (no WHERE on astro_pipeline, as Test 3's ADQL_A1: with it the job is
# cancelled; rows with astro_pipeline other than 3 are dropped here and
# counted); statement 2 keeps, for the AGIS rows of statement 1, those whose
# identifier is in gaiadr4.gaia_source and whose G passes the window against
# the EDR3 G, inside the archive, and returns their G and astrometry_origin.
ADQL_AS1 = f"""SELECT u.pair, u.star, u.source_id AS edr3_source_id, a.source_id,
  a.ref_epoch, a.astro_pipeline, a.astrometric_params, a.quality_flag,
  a.pmra_error, a.pmdec_error, a.pmra_pmdec_corr, a.ruwe,
  a.astrometric_gof_al, a.visibility_periods_used,
  a.unreliable_astrometry, a.blended
FROM TAP_UPLOAD.wb1up AS u
JOIN gaiadr3.gaia_source AS e ON e.source_id = u.source_id
JOIN {B.T_AGIS} AS a
  ON 1 = CONTAINS(IVO_EPOCH_PROP_POS(e.ra, e.dec, e.parallax, e.pmra, e.pmdec,
                                     0, {EP_EDR3}, {EP_DR4}),
                  CIRCLE('ICRS', a.ra, a.dec, {R_CONE}/3600000.0))"""
ADQL_AS2 = f"""SELECT u.star, s.source_id, s.phot_g_mean_mag, s.astrometry_origin
FROM TAP_UPLOAD.wb1cand AS u
JOIN gaiadr3.gaia_source AS e ON e.source_id = u.edr3_source_id
JOIN {B.T_SRC} AS s ON s.source_id = u.source_id
WHERE (s.phot_g_mean_mag IS NULL
       OR (s.phot_g_mean_mag - e.phot_g_mean_mag >= {B.DG_LO}
           AND s.phot_g_mean_mag - e.phot_g_mean_mag <= {B.DG_HI}))"""
ADQL_AS = ADQL_AS1 + '\n\n' + ADQL_AS2          # the text whose SHA-256 is named
A1_COLS = tuple(c for c in A_COLS if c not in ('phot_g_mean_mag',
                                                'astrometry_origin'))
A2_COLS = ('star', 'source_id', 'phot_g_mean_mag', 'astrometry_origin')

# Pulls B1 and B2 as two statements on the same upload (2026-12-17, after
# the joined statements of the devtest were aborted at the 60 s limit):
# ADQL_BM is Test 3's pull B text itself (calcs/dr4_t3_build.py ADQL_B, run
# in parts of 3,000 rows in 4.8-13.2 s, data/dr4_t3_jobs.json); ADQL_BR is
# the radial velocity of the same identifiers from gaia_source by
# identifier, the form of Test 3's pull C (3,000 rows in 22.7-35.8 s).
ADQL_BM = B.ADQL_B
ADQL_BR = f"""SELECT u.star, s.source_id, s.radial_velocity, s.radial_velocity_error
FROM TAP_UPLOAD.t3cp AS u
JOIN {B.T_SRC} AS s ON s.source_id = u.source_id"""
ADQL_BW = ADQL_BM + '\n\n' + ADQL_BR        # both texts, for printing
BM_COLS = tuple(B.COLS_B)
BR_COLS = ('star', 'source_id', 'radial_velocity', 'radial_velocity_error')

OPEN = [
    "S1 IVO_EPOCH_PROP_POS: argument order, units and a POINT as the first "
    "argument of CONTAINS, and whether ADQL_AS finishes within the "
    "anonymous 60 s per job: untested until devtest.",
    "S2 the server-side G window takes the EDR3 G from gaiadr3.gaia_source "
    "under the EDR3 identifier; a star without EDR3 G has no candidate "
    "with a DR4 G (as in Test 3).",
    "S3 DEVTEST_MIN = 0.995 awaits confirmation.",
    "S4 the stored Test 3 counterparts (t3cp.csv) have no SHA-256 of their "
    "own on record (only per-part upload hashes in data/dr4_t3_jobs.json).",
    "S5 origin/main is as fresh as the last fetch; R2 cannot see a newer "
    "remote without the network.",
]

L_ = []


class Refused(SystemExit):
    pass


def need(cond, msg):
    """an explicit test (not an assert): exits with the message"""
    if not cond:
        raise Refused(f"REFUSED: {msg}")


def P(s=''):
    print(s, flush=True)
    L_.append(s)


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha_file(p):
    with open(p, 'rb') as f:
        return sha_bytes(f.read())


def sha_text(s):
    return sha_bytes(s.encode('utf-8'))


def regular(p):
    return os.path.isfile(p) and not os.path.islink(p)


def cols_of(adql):
    sel = adql.split('SELECT', 1)[1].split('\nFROM', 1)[0]
    out = []
    for c in sel.replace('\n', ' ').split(','):
        c = c.strip()
        out.append(c.split(' AS ')[-1].strip() if ' AS ' in c
                   else c.split('.')[-1])
    return out


def null_count(a):
    m = np.ma.getmaskarray(a) if isinstance(a, np.ma.MaskedArray) \
        else np.zeros(np.shape(a), dtype=bool)
    v = np.ma.filled(np.ma.asarray(a, dtype=np.float64), np.nan)
    fill = ~m & np.isfinite(v) & (np.abs(v) >= 1e19)
    return np.where(fill, np.nan, v), int(m.sum()), int(fill.sum())


# ------------------------------------------------------------- the list
def list_entry():
    name = ENV['WB1_LIST'] or 'baseline'
    need(name in M.LISTS, f"WB1_LIST={name!r}: one of {sorted(M.LISTS)}")
    return name, M.LISTS[name]


def list_header(path):
    with io.open(path, encoding='utf-8') as f:
        for ln in f:
            if not ln.startswith('#'):
                return ln.rstrip('\n').split(',')
    need(False, f"{path}: no header")


def header_ok(head):
    bad = [c for c in head if any(w in c.lower() for w in VALUE_WORDS)
           and not c.lower().endswith(('_error1', '_error2', '_error'))
           and not c.lower().startswith('sigv')]
    return bad


def read_list():
    """by named columns only: each line is read as text, the three fields
    of LIST_COLS are kept, nothing else; the header is checked first"""
    name, e = list_entry()
    path = e['path']
    need(regular(path), f"{path}: not a regular file")
    head = list_header(path)
    bad = header_ok(head)
    need(not bad, f"{path}: header holds value columns {bad}")
    j = [head.index(c) for c in LIST_COLS]
    s1, s2, sep = [], [], []
    with io.open(path, encoding='utf-8') as f:
        seen = False
        for ln in f:
            if ln.startswith('#'):
                continue
            if not seen:
                seen = True
                continue
            fl = ln.rstrip('\n').split(',')
            s1.append(int(fl[j[0]]))
            s2.append(int(fl[j[1]]))
            sep.append(float(fl[j[2]]))
            del fl
    s1, s2 = np.array(s1, dtype=np.int64), np.array(s2, dtype=np.int64)
    got = sha_text(''.join(f"{a},{b}\n" for a, b in
                           sorted(zip(s1.tolist(), s2.tolist()))))
    need(len(s1) == e['n'] and got == e['sha'],
         f"{path}: {len(s1)} pairs, identifier SHA-256 {got}; expected "
         f"{e['n']}, {e['sha']}")
    return name, e, path, head, s1, s2, np.array(sep)/1e3


def ids_upload(s1, s2):
    n = len(s1)
    sid = np.empty(2*n, dtype=np.int64)
    sid[0::2], sid[1::2] = s1, s2
    return dict(pair=np.repeat(np.arange(n, dtype=np.int64), 2),
                star=np.arange(2*n, dtype=np.int64), source_id=sid)


def in_bins(s_kau, bins):
    m = np.zeros(len(s_kau), dtype=bool)
    for lo, hi in bins:
        m |= (s_kau >= lo) & (s_kau < hi)
    return m


def b_pairs(mode, s1, s2, s_kau):
    """pairs of the pull and the close pairs set aside because a star of
    theirs is also in a wide pair (such stars are pulled at B2 only)"""
    close = in_bins(s_kau, [CLOSE])
    wide = in_bins(s_kau, list(WIDE))
    wstars = set(s1[wide].tolist()) | set(s2[wide].tolist())
    shared = close & np.array([a in wstars or b in wstars
                               for a, b in zip(s1.tolist(), s2.tolist())])
    sel = (close & ~shared) if mode == 'B1' else wide
    return sel, shared, close, wide


# ------------------------------------------------------ archive client
class RealNet:
    """the ESA archive, by the helper functions of calcs/dr4_t3_tap.py
    (their module globals are not used)"""

    def __init__(self):
        import dr4_t3_tap as T
        self.T = T

    def submit(self, query, vb, table):
        import urllib.request
        T = self.T
        fields = dict(REQUEST='doQuery', LANG='ADQL', FORMAT='votable_plain',
                      PHASE='RUN', QUERY=query,
                      UPLOAD=f'{table},param:{table}')
        body, ctype = T._multipart(fields, table, vb)
        xml, url = T._open(urllib.request.Request(
            T.TAP + '/async', data=body, headers={'Content-Type': ctype}))
        return url, T._uws(xml)

    def poll(self, url):
        import urllib.request
        return self.T._uws(self.T._open(urllib.request.Request(url))[0])

    def fetch(self, url):
        import urllib.request
        return self.T._open(urllib.request.Request(url + '/results/result'),
                            timeout=3600)[0]


def append_job(jobs, rec):
    with io.open(jobs, 'a', encoding='utf-8', newline='\n') as f:
        f.write(json.dumps(rec, sort_keys=True) + '\n')
        f.flush()
        os.fsync(f.fileno())


def votable_of(cols):
    from astropy.table import Table
    t = Table({k: np.asarray(v) for k, v in cols.items()})
    buf = io.BytesIO()
    t.write(buf, format='votable')
    return buf.getvalue()


def run_job(net, jobs, name, query, cols, table, out_path=None, d=None,
            poll_s=4, timeout_s=6*3600):
    """record first: the job id and creation time are appended to `jobs`
    as soon as the archive returns them, before any download; the end
    state is appended in a finally clause; a result is written to out_path
    (or kept in memory when out_path is None) and hashed right away"""
    vb = votable_of(cols)
    rec = dict(name=name, dir=d, query_sha256=sha_text(query), query=query,
               upload_table=table, upload_rows=int(len(next(iter(
                   cols.values())))), upload_votable_sha256=sha_bytes(vb),
               submitted_utc=time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime()))
    res = None
    t_sub = time.time()
    try:
        url, info = net.submit(query, vb, table)
        rec.update(job_url=url, job_id=info.get('jobId'),
                   creation_time=info.get('creationTime'),
                   phase=info.get('phase'), stage='submitted')
        append_job(jobs, rec)
        t0 = time.time()
        while info.get('phase') not in ('COMPLETED', 'ERROR', 'ABORTED'):
            if time.time() - t0 > timeout_s:
                break
            time.sleep(poll_s)
            info = net.poll(url)
        rec['phase'] = info.get('phase')
        rec.update(start_time=info.get('startTime'),
                   end_time=info.get('endTime'),
                   run_s=round(time.time() - t_sub, 1))
        if rec['phase'] == 'COMPLETED':
            res = net.fetch(url)
            rec['result_sha256'] = sha_bytes(res)
            if out_path:
                with open(out_path, 'xb') as f:
                    f.write(res)
                rec['result_file'] = out_path.replace('\\', '/')
                rec['result_file_sha256'] = sha_file(out_path)
    except Exception as ex:                      # recorded, then raised
        rec['error'] = f"{type(ex).__name__}: {ex}"[:1500]
        raise
    finally:
        rec['stage'] = 'end'
        rec['end_utc'] = time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())
        rec.setdefault('run_s', round(time.time() - t_sub, 1))
        append_job(jobs, rec)
    return rec, res


def run_parts(net, jobs, d, name, query, table, cols, keep_files=True):
    """the upload cut into NROW rows per job (NROW_AS for ADQL_AS);
    results stacked in upload order, column names in lower case; None
    (with a message) if a part did not complete"""
    nrow = NROW_AS if query == ADQL_AS1 else NROW
    from astropy.table import Table, vstack
    n = len(next(iter(cols.values())))
    pdir = os.path.join(d, 'parts')
    os.makedirs(pdir, exist_ok=True)
    got = []
    for i in range(-(-n//nrow)):
        sl = slice(i*nrow, (i + 1)*nrow)
        out = os.path.join(pdir, f'{name}_{i:03d}.vot') if keep_files else None
        rec, res = run_job(net, jobs, f'{name}_part_{i:03d}', query,
                           {k: v[sl] for k, v in cols.items()}, table,
                           out_path=out, d=d)
        if rec.get('phase') == 'ABORTED':     # once, as Test 3's first part
            print(f"{name}: part {i} ABORTED; asked once more")
            rec, res = run_job(net, jobs, f'{name}_part_{i:03d}_retry', query,
                               {k: v[sl] for k, v in cols.items()}, table,
                               out_path=out, d=d)
        if rec.get('phase') != 'COMPLETED':
            print(f"{name}: part {i} ended {rec.get('phase')}: "
                  f"{rec.get('error', '')}")
            return None
        got.append(Table.read(io.BytesIO(res), format='votable'))
    t = vstack(got, metadata_conflicts='silent')
    for c in t.colnames:
        if c != c.lower():
            t.rename_column(c, c.lower())
    return t


def take_cols(t, want, what):
    need(len(t) > 0, f"{what}: the archive returned no row")
    have = list(t.colnames)
    need(set(have) == set(want),
         f"{what}: returned columns differ: missing "
         f"{sorted(set(want) - set(have))}, extra {sorted(set(have) - set(want))}")
    return t[list(want)]


def write_table(t, path):
    t.write(path, format='votable')
    return sha_file(path)


def merge_AS(t1, t2):
    """statement 1 rows (cone) and statement 2 rows (gaia_source and the G
    window) -> the rows of A_COLS; returns (table, rows dropped for
    astro_pipeline other than 3)"""
    from astropy.table import MaskedColumn
    p3 = np.ma.filled(np.ma.asarray(t1['astro_pipeline']) == 3, False)
    n_other = int(np.sum(~p3))
    t1 = t1[p3]
    k1 = list(zip(np.asarray(t1['star'], dtype=np.int64).tolist(),
                  np.asarray(t1['source_id'], dtype=np.int64).tolist()))
    k2 = list(zip(np.asarray(t2['star'], dtype=np.int64).tolist(),
                  np.asarray(t2['source_id'], dtype=np.int64).tolist()))
    need(len(set(k2)) == len(k2), "statement 2: a row returned twice")
    s1 = set(k1)
    need(all(k in s1 for k in k2), "statement 2: a row not asked for")
    pos = {k: i for i, k in enumerate(k2)}
    keep = np.array([k in pos for k in k1], dtype=bool)
    idx = np.array([pos[k] for k, m in zip(k1, keep) if m], dtype=np.int64)
    t = t1[keep]
    for c in ('phot_g_mean_mag', 'astrometry_origin'):
        col = np.ma.asarray(t2[c])
        t[c] = MaskedColumn(np.asarray(col.data)[idx],
                            mask=np.ma.getmaskarray(col)[idx])
    return t[list(A_COLS)], n_other


def server_rows(net, jobs, d, name, up):
    """the server-side match: statement 1 on the upload, statement 2 on
    the AGIS rows it returned; None if a part did not complete"""
    t1 = run_parts(net, jobs, d, name + '1', ADQL_AS1, 'wb1up', up)
    if t1 is None:
        return None
    t1 = take_cols(t1, A1_COLS, 'server-side statement 1')
    p3 = np.ma.filled(np.ma.asarray(t1['astro_pipeline']) == 3, False)
    need(p3.any(), "server-side statement 1: no AGIS row")
    cand = dict(star=np.asarray(t1['star'], dtype=np.int64)[p3],
                edr3_source_id=np.asarray(t1['edr3_source_id'],
                                          dtype=np.int64)[p3],
                source_id=np.asarray(t1['source_id'], dtype=np.int64)[p3])
    t2 = run_parts(net, jobs, d, name + '2', ADQL_AS2, 'wb1cand', cand)
    if t2 is None:
        return None
    t2 = take_cols(t2, A2_COLS, 'server-side statement 2')
    t, n_other = merge_AS(t1, t2)
    print(f"{name}: statement 1 rows {len(t1)}, of them astro_pipeline "
          f"other than 3: {n_other}; statement 2 rows {len(t2)}")
    return t


def _merge_test():
    from astropy.table import Table
    t1 = Table({c: np.zeros(4, dtype=np.int64) for c in A1_COLS})
    t1['star'] = [0, 0, 1, 2]
    t1['source_id'] = [10, 11, 12, 13]
    t1['astro_pipeline'] = [3, 3, 3, 1]
    t2 = Table(dict(star=[0, 1], source_id=[11, 12], phot_g_mean_mag=[5.0, 6.0],
                    astrometry_origin=['x', 'y']))
    t, n_other = merge_AS(t1, t2)
    ok = (n_other == 1 and list(t['source_id']) == [11, 12]
          and list(t['phot_g_mean_mag']) == [5.0, 6.0]
          and list(t.colnames) == list(A_COLS))
    bad = Table(dict(star=[0], source_id=[99], phot_g_mean_mag=[5.0],
                     astrometry_origin=['x']))
    dup = Table(dict(star=[0, 0], source_id=[11, 11],
                     phot_g_mean_mag=[5.0, 5.0], astrometry_origin=['x', 'x']))
    return ok and _refuses(lambda: merge_AS(t1, bad))         and _refuses(lambda: merge_AS(t1, dup))


# ------------------------------------------------------ reconciliation
def match_server(A, up):
    """counterparts from the candidate rows of ADQL_AS, reconciled against
    the upload: a row naming a star not uploaded, or a pair or EDR3
    identifier other than the uploaded one, exits; a (star, source_id)
    row returned twice exits; stars without a row and with more than one
    candidate are counted"""
    nstar = len(up['star'])
    star = np.asarray(A['star'], dtype=np.int64)
    need(len(star) > 0, "pull A: no candidate row")
    need(np.all((star >= 0) & (star < nstar)),
         f"pull A: {int(np.sum((star < 0) | (star >= nstar)))} rows name a "
         f"star that was not uploaded")
    need(np.array_equal(np.asarray(A['pair'], dtype=np.int64),
                        up['pair'][star])
         and np.array_equal(np.asarray(A['edr3_source_id'], dtype=np.int64),
                            up['source_id'][star]),
         "pull A: a row's pair or EDR3 identifier differs from the upload")
    sid = np.asarray(A['source_id'], dtype=np.int64)
    full = np.unique(np.stack([star, sid], 1), axis=0)
    need(len(full) == len(star),
         f"pull A: {len(star) - len(full)} (star, source_id) rows returned "
         f"more than once")
    ep, nm, nf = null_count(A['ref_epoch'])
    need(np.all(ep == EP_DR4), f"pull A: ref_epoch differs from {EP_DR4} in "
         f"{int(np.sum(ep != EP_DR4))} rows")
    need(np.all(np.ma.filled(np.ma.asarray(A['astro_pipeline']) == 3, False)),
         "pull A: a row with astro_pipeline other than 3")
    ncand = np.bincount(star, minlength=nstar)
    cp = np.full(nstar, -1, dtype=np.int64)
    one = ncand[star] == 1
    cp[star[one]] = np.nonzero(one)[0]
    p6 = np.ma.filled(np.ma.asarray(A['astrometric_params']) == B.SIXPAR,
                      False)
    has95 = bool(p6.any())
    six = p6 if has95 else (~np.isnan(null_count(A['pmra_error'])[0])
                            & ~np.isnan(null_count(A['pmdec_error'])[0]))
    reason = np.full(nstar, '', dtype=object)
    reason[ncand == 0] = B.REASONS[0]
    reason[ncand > 1] = B.REASONS[1]
    hit = cp >= 0
    bad6 = np.zeros(nstar, dtype=bool)
    bad6[hit] = ~six[cp[hit]]
    reason[bad6] = B.REASONS[2]
    cp[bad6] = -1
    cnt = dict(uploaded=nstar, no_row=int(np.sum(ncand == 0)),
               several=int(np.sum(ncand > 1)), not_six=int(bad6.sum()),
               matched=int(np.sum(cp >= 0)), has95=has95)
    return cp, reason, cnt


def reconcile_B(t, up_star, up_sid):
    """B rows against the upload (the counterparts kept at pull A): counts
    of rows naming a star not uploaded, stars returned twice, rows whose
    DR4 identifier differs from pull A's, uploaded stars without a row and
    pairs with such a star. The caller writes all of them, then exits if
    any of the first three is not zero (bad_B)."""
    star = np.asarray(t['star'], dtype=np.int64)
    sid = np.asarray(t['source_id'], dtype=np.int64)
    pos = {int(s): i for i, s in enumerate(up_star)}
    unknown = sum(1 for s in star if int(s) not in pos)
    twice = len(star) - len(np.unique(star))
    differ = sum(1 for s, i in zip(star, sid)
                 if int(s) in pos and up_sid[pos[int(s)]] != i)
    got = set(star.tolist())
    miss = [int(s) for s in up_star if int(s) not in got]
    return dict(uploaded=len(up_star), returned=len(star), unknown=unknown,
                twice=twice, differ=differ, missing=len(miss),
                pairs_missing=len({s//2 for s in miss}))


def bad_B(rc):
    return bool(rc['unknown'] or rc['twice'] or rc['differ'])


def motions_missing(tm):
    """stars and pairs whose pmra or pmdec is null or the 1e20 fill"""
    st = np.asarray(tm['star'], dtype=np.int64)
    bad = ~np.isfinite(null_count(np.ma.asarray(tm['pmra']))[0]) \
        | ~np.isfinite(null_count(np.ma.asarray(tm['pmdec']))[0])
    return int(bad.sum()), len({int(s)//2 for s in st[bad]})


def merge_B(tm, tr):
    """the radial velocities onto the motion rows by star (masked where
    gaia_source returned no row or a null); columns B_COLS"""
    from astropy.table import MaskedColumn
    pos = {int(s): i for i, s in enumerate(np.asarray(tr['star']))}
    st = np.asarray(tm['star'], dtype=np.int64)
    has = np.array([int(s) in pos for s in st], dtype=bool)
    idx = np.array([pos.get(int(s), 0) for s in st], dtype=np.int64)
    t = tm.copy()
    for c in ('radial_velocity', 'radial_velocity_error'):
        col = np.ma.asarray(tr[c], dtype=np.float64)
        if len(col):
            v = np.asarray(col.data)[idx]
            m = np.ma.getmaskarray(col)[idx] | ~has
        else:
            v, m = np.zeros(len(st)), np.ones(len(st), dtype=bool)
        t[c] = MaskedColumn(v, mask=m)
    return t[list(B_COLS)]


# --------------------------------------------------------- directories
def write_manifest(d):
    out = []
    for r, _, fs in os.walk(d):
        for fn in sorted(fs):
            p = os.path.join(r, fn)
            if fn != 'MANIFEST.sha256':
                out.append(f"{sha_file(p)}  "
                           f"{os.path.relpath(p, d).replace(os.sep, '/')}")
    with io.open(os.path.join(d, 'MANIFEST.sha256'), 'w', encoding='utf-8',
                 newline='\n') as f:
        f.write('\n'.join(sorted(out, key=lambda s: s[66:])) + '\n')


def verify_manifest(d):
    """every listed file has its SHA-256, no unlisted file; returns the
    SHA-256 of the MANIFEST or None with the reason"""
    m = os.path.join(d, 'MANIFEST.sha256')
    if not (os.path.isdir(d) and not os.path.islink(d) and regular(m)):
        return None, f"{d}: no regular MANIFEST.sha256"
    listed = {}
    for ln in io.open(m, encoding='utf-8').read().splitlines():
        h, p = ln.split('  ', 1)
        listed[p] = h
    present = set()
    for r, _, fs in os.walk(d):
        for fn in fs:
            p = os.path.relpath(os.path.join(r, fn), d).replace(os.sep, '/')
            if p != 'MANIFEST.sha256':
                present.add(p)
    if present != set(listed):
        return None, (f"{d}: files differ from the manifest: "
                      f"{sorted(present ^ set(listed))[:5]}")
    for p, h in listed.items():
        q = os.path.join(d, p)
        if not regular(q) or sha_file(q) != h:
            return None, f"{d}: {p} differs from its manifest line"
    return sha_file(m), ''


def gate_ok(path, list_sha, man_sha, kind=None, rehearsal=False):
    """regular file; first line exactly 'kind: <K>' with K the kind that
    belongs to the gate asked for (GATE_KIND: A, mark2, B1, mark3, rates),
    so that a copy of one gate cannot pass as another; lines
    'list_sha256: <hex>' and 'manifest_sha256: <hex>' equal to the
    expected; the file ends in a newline and its last line is exactly PASS
    (no trailing blank line). rehearsal=False (the default, and the only
    value this script's real and dry paths use): a gate holding the
    rehearsal marker line is refused. rehearsal=True (a caller that states
    it is rehearsing): the marker line is REQUIRED, so a real gate is
    refused; neither class passes for the other."""
    kind = kind or GATE_KIND.get(path)
    if kind not in GATE_KIND.values():
        return False, f"{path}: no gate kind belongs to this name"
    if not regular(path):
        return False, f"{path}: not a regular file"
    raw = io.open(path, encoding='utf-8', newline='').read()
    lines = raw.split('\n')
    if lines[0] != f"kind: {kind}":
        return False, f"{path}: first line is not 'kind: {kind}'"
    if not raw.endswith('\n') or lines[-1] != '' or lines[-2] != 'PASS':
        return False, f"{path}: last line is not exactly PASS"
    if f"list_sha256: {list_sha}" not in lines:
        return False, f"{path}: does not name the list SHA-256 {list_sha}"
    if man_sha is None or f"manifest_sha256: {man_sha}" not in lines:
        return False, f"{path}: does not name the manifest SHA-256 {man_sha}"
    if rehearsal is not True and rehearsal is not False:
        return False, f"{path}: rehearsal flag must be True or False"
    if (REHEARSAL_MARK in lines) != rehearsal:   # the decision program's test
        return False, (f"{path}: rehearsal marker missing (rehearsal "
                       f"class)" if rehearsal else
                       f"{path}: rehearsal marker present")
    return True, ''


def devtest_ok(path):
    if not regular(path):
        return False, f"{path}: not a regular file"
    raw = io.open(path, encoding='utf-8', newline='').read()
    lines = raw.split('\n')
    if not raw.endswith('\n') or lines[-2] != 'PASS':
        return False, f"{path}: last line is not exactly PASS"
    if f"query_sha256: {sha_text(ADQL_AS)}" not in lines:
        return False, f"{path}: does not name the SHA-256 of ADQL_AS"
    return True, ''


def counterparts_of(adir, s1, s2, list_sha):
    """pull A's counterparts, checked to belong to the chosen list"""
    lt = io.open(os.path.join(adir, 'list.txt'), encoding='utf-8').read()
    need(f"list_sha256: {list_sha}" in lt.splitlines(),
         f"{adir}: pull A of another candidate list")
    with io.open(os.path.join(adir, 'counterparts.csv'),
                 encoding='utf-8') as f:
        r = list(csv.DictReader(f))
    up = ids_upload(s1, s2)
    need(len(r) == len(up['star']), f"{adir}: counterparts of {len(r)} stars"
         f", the list has {len(up['star'])}")
    e = np.array([int(x['edr3_source_id']) for x in r], dtype=np.int64)
    st = np.array([int(x['star']) for x in r], dtype=np.int64)
    need(np.array_equal(st, up['star']) and np.array_equal(e, up['source_id']),
         f"{adir}: counterparts not in the order and identifiers of the list")
    return np.array([int(x['source_id']) for x in r], dtype=np.int64)


# ------------------------------------------------------------ git
def _git(*a):
    return subprocess.run(['git', *a], capture_output=True,
                          text=True).returncode


def tree_ok(paths):
    out = []
    for p in paths:
        out.append((f"R3 {p}: regular, tracked, equal to HEAD",
                    regular(p) and _git('ls-files', '--error-unmatch', p) == 0
                    and _git('diff', '--quiet', 'HEAD', '--', p) == 0))
    return out


def conditions(mode, list_path=None, list_sha=None, adir=None, b1dir=None):
    c = []
    if mode == 'devtest':
        c.append(('R1 WB1_DEVTEST_GO=1', ENV['WB1_DEVTEST_GO'] == '1'))
        c += tree_ok((SCRIPT,) + HELPERS)
        c.append((f"{DEV_IDS} has the SHA-256 of PREREG-DR4-T3T4.md Section 1",
                  regular(DEV_IDS) and sha_file(DEV_IDS) == DEV_IDS_SHA))
        c.append((f"{DEVTEST_FILE} does not exist yet",
                  not os.path.exists(DEVTEST_FILE)))
        return c
    c.append(('R1 WB1_PULL_GO=1', ENV['WB1_PULL_GO'] == '1'))
    c.append((f"R2 {PREREG} regular, in the tree of origin/main and equal "
              f"to it (local remote-tracking ref)",
              regular(PREREG)
              and _git('rev-parse', '--verify', '--quiet', 'origin/main') == 0
              and _git('cat-file', '-e', f'origin/main:{PREREG}') == 0
              and _git('diff', '--quiet', 'origin/main', '--', PREREG) == 0))
    c += tree_ok((SCRIPT,) + HELPERS + (list_path,))
    match = ENV['WB1_MATCH'] or 'matchlocal'
    if mode == 'A':
        c.append((f"R4 WB1_MATCH is matchlocal (the server route never passed "
                  f"its devtest; now {match!r})", match == 'matchlocal'))
    if mode in ('B1', 'B2'):
        man, why = verify_manifest(adir) if adir else (None, 'no directory')
        man_a = man
        c.append((f"R5 pull A directory verifies against its manifest"
                  + (f" ({why})" if why else ''), man is not None))
        ok, why = gate_ok(GATE_A, list_sha, man)
        c.append((f"R4 {GATE_A}" + (f" ({why})" if why else ''), ok))
        ok, why = gate_ok(GATE_MARK2, list_sha, man)
        c.append((f"R4 {GATE_MARK2} (power mark 2; names the list and the "
                  f"pull A manifest)" + (f" ({why})" if why else ''), ok))
    if mode == 'B2':
        man, why = verify_manifest(b1dir) if b1dir else (None, 'no directory')
        c.append((f"R5 pull B1 directory verifies against its manifest"
                  + (f" ({why})" if why else ''), man is not None))
        ok, why = gate_ok(GATE_B1, list_sha, man)
        c.append((f"R4 {GATE_B1}" + (f" ({why})" if why else ''), ok))
        ok, why = gate_ok(GATE_MARK3, list_sha, man)
        c.append((f"R4 {GATE_MARK3} (power mark 3; names the list and the "
                  f"pull B1 manifest)" + (f" ({why})" if why else ''), ok))
        ok, why = gate_ok(GATE_RATES, list_sha, man_a)
        c.append((f"R4 {GATE_RATES} (error rates on the real tables; names "
                  f"the list and the pull A manifest)"
                  + (f" ({why})" if why else ''), ok))
    if mode in ('B1', 'B2'):
        n = prior_attempts(mode)
        c.append((f"R6 earlier {mode} attempts on record in {JOBS}: {n}; at "
                  f"most {MAX_B_ATTEMPTS} in all", n < MAX_B_ATTEMPTS))
    return c


def prior_attempts(mode, jobs=JOBS):
    """distinct pull directories in which a B pull of this mode submitted
    its first job (the job record is the attempt count)"""
    if not os.path.exists(jobs):
        return 0
    dirs = set()
    for s in io.open(jobs, encoding='utf-8'):
        j = json.loads(s)
        if str(j.get('name', '')).startswith(f'wb1{mode}m_part_000') \
                and j.get('stage') == 'submitted':
            dirs.add(j.get('dir'))
    return len(dirs)


def kept_pairs(t, cp, up, s_kau):
    """PREREG-DR4-WB1.md, Section 2: a pair is kept when both stars have a single counterpart
    by the rule of Test 3 (cp >= 0) and ruwe, pmra_error and pmdec_error
    of both counterparts are not missing (null or the 1e20 fill). Returns
    the rows of the manifest and the stratum edges: the 25th, 50th, 75th
    percentiles (linear interpolation) of the larger ruwe of the pair over
    the kept pairs; a value equal to an edge goes to the cleaner stratum.
    Bins [0.2, 2), [2, 6), [6, 20), [20, 50] kAU on the EDR3 separation."""
    npair = len(cp)//2
    ok = (cp[0::2] >= 0) & (cp[1::2] >= 0)
    vals = {}
    for c in ('ruwe', 'pmra_error', 'pmdec_error'):
        v = null_count(np.ma.asarray(t[c]))[0]
        per = np.full(len(cp), np.nan)
        per[cp >= 0] = v[cp[cp >= 0]]
        vals[c] = per
        ok &= np.isfinite(per[0::2]) & np.isfinite(per[1::2])
    sid = np.asarray(t['source_id'], dtype=np.int64)
    rmax = np.fmax(vals['ruwe'][0::2], vals['ruwe'][1::2])
    edges = np.percentile(rmax[ok], [25, 50, 75]) if ok.any() \
        else np.full(3, np.nan)
    stratum = np.sum(rmax[:, None] > edges[None, :], axis=1)
    sbin = np.full(npair, -1)
    for k, (a, b) in enumerate(SBINS):
        top = (s_kau <= b) if k == len(SBINS) - 1 else (s_kau < b)
        sbin[(s_kau >= a) & top] = k
    rows = []
    for p in np.nonzero(ok)[0]:
        rows.append((int(p), int(up['source_id'][2*p]),
                     int(up['source_id'][2*p + 1]), int(sid[cp[2*p]]),
                     int(sid[cp[2*p + 1]]), int(sbin[p]),
                     float(rmax[p]), int(stratum[p])))
    lost = dict(no_single_counterpart=int(np.sum((cp[0::2] < 0)
                                                 | (cp[1::2] < 0))),
                missing_ruwe_or_error=int(np.sum(((cp[0::2] >= 0)
                                                  & (cp[1::2] >= 0)) & ~ok)))
    return rows, edges, lost


KEPT_HEAD = ('pair,edr3_source_id1,edr3_source_id2,source_id1,source_id2,'
             'sep_bin,ruwe_max,stratum')


def read_kept(adir):
    with io.open(os.path.join(adir, KEPT), encoding='utf-8') as f:
        lines = [s for s in f.read().splitlines() if not s.startswith('#')]
    need(lines and lines[0] == KEPT_HEAD, f"{adir}/{KEPT}: header")
    out = []
    for s in lines[1:]:
        f = s.split(',')
        out.append((int(f[0]), int(f[1]), int(f[2]), int(f[3]), int(f[4]),
                    int(f[5])))
    return out


# ------------------------------------------ matchlocal (fallback)
def _move(ra, dec, pmra, pmdec):
    """ONE component's stars (dr4_t3_build.upload_table's expression)"""
    dt = EP_DR4 - EP_EDR3
    return (ra + pmra*dt/(3.6e6*np.cos(np.deg2rad(dec))),
            dec + pmdec*dt/3.6e6)


def local_upload(cat, rows):
    """in memory: moved positions per star; each component's motions are
    read, passed to _move and released before the next component"""
    n = len(rows)
    ra_t, dec_t, g = np.empty(2*n), np.empty(2*n), np.empty(2*n)
    for k, c in enumerate('12'):
        r, d = _move(np.asarray(cat['ra' + c][rows], np.float64),
                     np.asarray(cat['dec' + c][rows], np.float64),
                     np.asarray(cat['pmra' + c][rows], np.float64),
                     np.asarray(cat['pmdec' + c][rows], np.float64))
        ra_t[k::2], dec_t[k::2] = r, d
        g[k::2] = np.asarray(cat['phot_g_mean_mag' + c][rows], np.float64)
        del r, d
    return dict(star=np.arange(2*n, dtype=np.int64), ra_t=ra_t, dec_t=dec_t,
                g_edr3=g)


def matchlocal_A(net, d, rows, up_ids):
    from astropy.io import fits
    from astropy.table import MaskedColumn
    with fits.open(B.LDR.CATALOGUE, memmap=True) as h:
        up = local_upload(h[1].data, rows)
    need(np.array_equal(up['star'], up_ids['star']), "matchlocal: star order")
    t1 = run_parts(net, JOBS, d, 'wb1A1local', B.ADQL_A1, 't3up', up,
                   keep_files=False)
    if t1 is None:
        return None, None
    t1 = t1[np.ma.filled(np.ma.asarray(t1['astro_pipeline']) == 3, False)]
    need(len(t1) > 0, "matchlocal: no AGIS row")
    ids = np.unique(np.asarray(t1['source_id'], dtype=np.int64))
    t2 = run_parts(net, JOBS, d, 'wb1A2local', B.ADQL_A2, 't3id',
                   dict(source_id=ids))
    if t2 is None:
        return None, None
    s2 = np.asarray(t2['source_id'], dtype=np.int64)
    need(len(s2) > 0 and len(np.unique(s2)) == len(s2),
         "matchlocal: gaia_source rows empty or repeated")
    o = np.argsort(s2)
    sid = np.asarray(t1['source_id'], dtype=np.int64)
    j = np.clip(np.searchsorted(s2[o], sid), 0, len(s2) - 1)
    hit = s2[o][j] == sid
    for nm in ('phot_g_mean_mag', 'astrometry_origin'):
        c = t2[nm][o][j]
        t1[nm] = MaskedColumn(np.asarray(c), mask=~hit | np.ma.getmaskarray(c))
    A = {c: (np.ma.asarray(t1[c]) if hasattr(t1[c], 'mask')
             else np.asarray(t1[c])) for c in t1.colnames}
    Mt = B.match(up, A, rule='src')
    del up, A
    t1.remove_columns(['ra', 'dec'])
    t1['pair'] = up_ids['pair'][np.asarray(t1['star'], dtype=np.int64)]
    t1['edr3_source_id'] = up_ids['source_id'][np.asarray(t1['star'],
                                                          dtype=np.int64)]
    cnt = dict(uploaded=len(up_ids['star']),
               no_row=int(np.sum(Mt['reason'] == B.REASONS[0])),
               several=int(np.sum(Mt['reason'] == B.REASONS[1])),
               not_six=int(np.sum(Mt['reason'] == B.REASONS[2])),
               matched=int(np.sum(Mt['cp'] >= 0)), has95=Mt['has95'])
    return t1[list(A_COLS)], (Mt['cp'], Mt['reason'], cnt)


# ------------------------------------------------- tests of the code
class FakeNet:
    """a stand-in archive for the tests: returns a job id at once; the
    download can be made to fail; the result is a given VOTable"""

    def __init__(self, result=None, fail_fetch=False):
        self.result, self.fail = result, fail_fetch

    def submit(self, query, vb, table):
        return 'fake://job/1', dict(jobId='J1', creationTime='T0',
                                    phase='COMPLETED')

    def poll(self, url):
        return dict(jobId='J1', creationTime='T0', phase='COMPLETED')

    def fetch(self, url):
        if self.fail:
            raise IOError('download failed (test)')
        return self.result


def _refuses(f):
    try:
        f()
    except Refused:
        return True
    return False


def code_tests():
    """(text, holds) of every test that does not depend on the mode; run
    on synthetic data in a fresh temporary directory removed at the end"""
    out = []
    with tempfile.TemporaryDirectory(prefix='wb1pulltest_') as td:
        jobs = os.path.join(td, 'jobs.jsonl')
        raised = False
        try:
            run_job(FakeNet(fail_fetch=True), jobs, 'test', 'SELECT 1',
                    dict(star=np.arange(3)), 'x', poll_s=0)
        except IOError:
            raised = True
        recs = [json.loads(s) for s in io.open(jobs, encoding='utf-8')]
        ok = raised and len(recs) == 2 and recs[0]['stage'] == 'submitted' \
            and recs[0]['job_id'] == 'J1' and recs[0]['creation_time'] == 'T0' \
            and 'error' in recs[1] and recs[1]['stage'] == 'end'
        out.append(("records first: a job whose download fails is on record "
                    "with its id and creation time before the download, and "
                    "again with the error (try/finally)", ok))
        from astropy.table import Table
        buf = io.BytesIO()
        Table(dict(star=np.arange(2))).write(buf, format='votable')
        p = os.path.join(td, 'r.vot')
        rec, _ = run_job(FakeNet(result=buf.getvalue()), jobs, 'test2',
                         'SELECT 1', dict(star=np.arange(2)), 'x',
                         out_path=p, poll_s=0)
        out.append(("the SHA-256 of a written table is taken right after "
                    "it is written", rec.get('result_file_sha256')
                    == sha_file(p) == rec.get('result_sha256')))
        # gate files
        g = os.path.join(td, 'gate.txt')
        io.open(g, 'w', newline='\n').write(
            "kind: B1\nlist_sha256: aa\nmanifest_sha256: bb\nPASS\n")
        good = gate_ok(g, 'aa', 'bb', kind='B1')[0]
        bad1 = gate_ok(g, 'aa', 'cc', kind='B1')[0] \
            or gate_ok(g, 'zz', 'bb', kind='B1')[0]
        io.open(g, 'w', newline='\n').write(
            "kind: B1\nlist_sha256: aa\nmanifest_sha256: bb\nPASS\n\n")
        bad2 = gate_ok(g, 'aa', 'bb', kind='B1')[0]
        io.open(g, 'w', newline='\n').write(
            "kind: B1\nlist_sha256: aa\nmanifest_sha256: bb\nPASS \n")
        bad3 = gate_ok(g, 'aa', 'bb', kind='B1')[0]
        out.append(("gate files: accepted only with the list and manifest "
                    "SHA-256 named and a last line exactly PASS (wrong hash, "
                    "trailing blank line, 'PASS ' refused)",
                    good and not (bad1 or bad2 or bad3)))
        io.open(g, 'w', newline='\n').write(
            "kind: B1\nlist_sha256: aa\nmanifest_sha256: bb\nPASS\n")
        as_m3 = gate_ok(g, 'aa', 'bb', kind='mark3')[0]
        as_a = gate_ok(g, 'aa', 'bb', kind='A')[0]
        unknown = gate_ok(g, 'aa', 'bb')[1]
        io.open(g, 'w', newline='\n').write(
            "list_sha256: aa\nmanifest_sha256: bb\nPASS\n")
        nokind = gate_ok(g, 'aa', 'bb', kind='B1')[0]
        io.open(g, 'w', newline='\n').write(
            "x\nkind: mark3\nlist_sha256: aa\nmanifest_sha256: bb\nPASS\n")
        late = gate_ok(g, 'aa', 'bb', kind='mark3')[0]
        out.append(("gate kinds: a gate whose first line is 'kind: B1' is "
                    "refused when asked for as mark3 or as A; a gate without "
                    "the kind line, or with it below the first line, is "
                    "refused; a file name with no gate kind is refused",
                    not (as_m3 or as_a or nokind or late)
                    and unknown.endswith('no gate kind belongs to this name')))
        out.append((f"gate kinds by name: {GATE_A} -> A, {GATE_MARK2} -> "
                    f"mark2, {GATE_B1} -> B1, {GATE_MARK3} -> mark3, "
                    f"{GATE_RATES} -> rates (first line 'kind: <K>')",
                    GATE_KIND == {GATE_A: 'A', GATE_MARK2: 'mark2',
                                  GATE_B1: 'B1', GATE_MARK3: 'mark3',
                                  GATE_RATES: 'rates'}))
        io.open(g, 'w', newline='\n').write(
            "kind: mark3\nlist_sha256: aa\nmanifest_sha256: bb\nPASS\n")
        m3_as_r = gate_ok(g, 'aa', 'bb', kind='rates')[0]
        io.open(g, 'w', newline='\n').write(
            "kind: rates\nlist_sha256: aa\nmanifest_sha256: bb\nPASS\n")
        r_ok = gate_ok(g, 'aa', 'bb', kind='rates')[0]
        r_bad = gate_ok(g, 'aa', 'cc', kind='rates')[0] \
            or gate_ok(g, 'zz', 'bb', kind='rates')[0]
        mk = []
        for kd in ('A', 'mark2', 'B1', 'mark3', 'rates'):
            io.open(g, 'w', newline='\n').write(
                f"kind: {kd}\n{REHEARSAL_MARK}\nlist_sha256: aa\n"
                f"manifest_sha256: bb\nPASS\n")
            mk.append(gate_ok(g, 'aa', 'bb', kind=kd)[0])
            io.open(g, 'w', newline='\n').write(
                f"kind: {kd}\nlist_sha256: aa\nmanifest_sha256: bb\n"
                f"{REHEARSAL_MARK}\nPASS\n")
            mk.append(gate_ok(g, 'aa', 'bb', kind=kd)[0])
        out.append(("rehearsal gates: a gate of any kind (A, mark2, B1, mark3, "
                    "rates) holding the rehearsal marker line is refused, "
                    "though it names the list and the manifest asked for",
                    not any(mk)))
        # the four cases: real gate / rehearsal gate x strict / rehearsing
        four = {}
        for kd in ('A', 'mark2', 'B1', 'mark3', 'rates'):
            io.open(g, 'w', newline='\n').write(
                f"kind: {kd}\nlist_sha256: aa\nmanifest_sha256: bb\nPASS\n")
            real_strict = gate_ok(g, 'aa', 'bb', kind=kd)[0]
            real_reh = gate_ok(g, 'aa', 'bb', kind=kd, rehearsal=True)[0]
            io.open(g, 'w', newline='\n').write(
                f"kind: {kd}\n{REHEARSAL_MARK}\nlist_sha256: aa\n"
                f"manifest_sha256: bb\nPASS\n")
            reh_strict = gate_ok(g, 'aa', 'bb', kind=kd)[0]
            reh_reh = gate_ok(g, 'aa', 'bb', kind=kd, rehearsal=True)[0]
            reh_odd = gate_ok(g, 'aa', 'bb', kind=kd, rehearsal=1)[0]
            four[kd] = (real_strict, real_reh, reh_strict, reh_reh, reh_odd)
        out.append(("rehearsal flag, four cases for every kind: a real gate "
                    "passes strict (the default) and is refused rehearsing; "
                    "a rehearsal gate is refused strict and passes only when "
                    "the caller states rehearsal=True (a flag other than "
                    "True or False is refused)",
                    all(v == (True, False, False, True, False)
                        for v in four.values())))
        import inspect as _ins
        src = _ins.getsource(sys.modules[__name__])
        needle = 'gate' + '_ok('          # so that this line is not found
        calls = [ln for ln in src.splitlines()
                 if needle in ln and 'rehearsal=' in ln
                 and not ln.lstrip().startswith('def ')
                 and 'kind=kd' not in ln]
        out.append(("this script's own real and dry paths keep the strict "
                    "default: no call of gate_ok outside these tests passes "
                    "a rehearsal flag", calls == []))
        out.append(("gate kinds: a 'kind: mark3' gate is refused under the "
                    "rates name; a rates gate is accepted only naming the "
                    "list and the manifest asked for", r_ok and not m3_as_r
                    and not r_bad))
        io.open(g, 'w', newline='\n').write(
            "kind: A\nlist_sha256: aa\nmanifest_sha256: bb\nPASS\n")
        a_as_m2 = gate_ok(g, 'aa', 'bb', kind='mark2')[0]
        a_as_a = gate_ok(g, 'aa', 'bb', kind='A')[0]
        out.append(("gate kinds: a 'kind: A' gate is refused under the "
                    "mark-2 name (and accepted as A)",
                    a_as_a and not a_as_m2))
        # B1 needs gates A and mark2; B2 needs A, mark2, B1, mark3
        names = {m: [t for t, _ in conditions(m, SCRIPT, 'aa', adir=td,
                                              b1dir=td)] for m in ('B1', 'B2')}
        need_b1 = [any(t.startswith(f"R4 {gp}") for t in names['B1'])
                   for gp in (GATE_A, GATE_MARK2)]
        not_b1 = [any(t.startswith(f"R4 {gp}") for t in names['B1'])
                  for gp in (GATE_B1, GATE_MARK3, GATE_RATES)]
        need_b2 = [any(t.startswith(f"R4 {gp}") for t in names['B2'])
                   for gp in (GATE_A, GATE_MARK2, GATE_B1, GATE_MARK3,
                              GATE_RATES)]
        absent = gate_ok(os.path.join(td, 'no_gate.txt'), 'aa', 'bb',
                         kind='mark2')[0]
        absent_r = gate_ok(os.path.join(td, 'no_gate.txt'), 'aa', 'bb',
                           kind='rates')[0]
        out.append(("gates in order: B1 needs gates A and mark2, B2 needs A, "
                    "mark2, B1, mark3 and rates; an absent mark-2 gate fails, "
                    "so B1 is refused without it; an absent rates gate "
                    "fails, so B2 is refused without it",
                    all(need_b1) and not any(not_b1) and all(need_b2)
                    and not absent and not absent_r))
        # manifests
        md = os.path.join(td, 'pull')
        os.makedirs(md)
        io.open(os.path.join(md, 'a.txt'), 'w').write('x')
        write_manifest(md)
        h1, _ = verify_manifest(md)
        io.open(os.path.join(md, 'a.txt'), 'w').write('y')
        h2, _ = verify_manifest(md)
        io.open(os.path.join(md, 'a.txt'), 'w').write('x')
        io.open(os.path.join(md, 'b.txt'), 'w').write('z')
        h3, _ = verify_manifest(md)
        out.append(("manifest check: a changed file and an unlisted file are "
                    "both refused", h1 is not None and h2 is None
                    and h3 is None))
    # reconciliation of pull A
    up = ids_upload(np.array([11, 21], np.int64), np.array([12, 22], np.int64))

    def A_of(star, sid, pair=None, e=None):
        star = np.array(star, np.int64)
        return dict(star=star, source_id=np.array(sid, np.int64),
                    pair=up['pair'][star] if pair is None
                    else np.array(pair, np.int64),
                    edr3_source_id=up['source_id'][star] if e is None
                    else np.array(e, np.int64),
                    ref_epoch=np.full(len(star), EP_DR4),
                    astro_pipeline=np.full(len(star), 3),
                    astrometric_params=np.full(len(star), B.SIXPAR),
                    pmra_error=np.ones(len(star)),
                    pmdec_error=np.ones(len(star)))
    cp, rs, cnt = match_server(A_of([0, 1, 1, 3], [100, 101, 102, 103]), up)
    ok1 = cnt['no_row'] == 1 and cnt['several'] == 1 and cnt['matched'] == 2
    dup = _refuses(lambda: match_server(A_of([0, 0], [100, 100]), up))
    unk = _refuses(lambda: match_server(A_of([0, 7], [100, 101], pair=[0, 0],
                                             e=[11, 11]), up))
    oth = _refuses(lambda: match_server(A_of([0], [100], e=[99]), up))
    emp = _refuses(lambda: match_server(A_of([], []), up))
    out.append(("pull A reconciled against the upload: a missing star and a "
                "star with two candidates are counted; a repeated row, an "
                "unknown star, another EDR3 identifier and an empty result "
                "exit", ok1 and dup and unk and oth and emp))
    t = dict(star=np.array([0, 2]), source_id=np.array([100, 102]))
    c = reconcile_B(t, np.array([0, 1, 2]), np.array([100, 101, 102]))
    d2 = reconcile_B(dict(star=np.array([0, 0]),
                          source_id=np.array([100, 100])),
                     np.array([0]), np.array([100]))
    w2 = reconcile_B(dict(star=np.array([0]), source_id=np.array([555])),
                     np.array([0]), np.array([100]))
    u2 = reconcile_B(dict(star=np.array([9]), source_id=np.array([100])),
                     np.array([0]), np.array([100]))
    out.append(("pull B reconciled against pull A's counterparts: a missing "
                "star and its pair counted (reported); a star twice, another "
                "DR4 identifier or a star not uploaded is counted and stops "
                "the pull after the counts are written",
                c['missing'] == 1 and c['pairs_missing'] == 1
                and not bad_B(c) and d2['twice'] == 1 and bad_B(d2)
                and w2['differ'] == 1 and bad_B(w2)
                and u2['unknown'] == 1 and bad_B(u2)))
    from astropy.table import Table
    tm = Table(dict(star=[0, 1, 2], source_id=[10, 11, 12],
                    pmra=[1.0, 2.0, 3.0], pmdec=[1.0, 2.0, 3.0],
                    parallax=[5.0, 5.0, 5.0]))
    tr = Table(dict(star=[2, 0], source_id=[12, 10],
                    radial_velocity=[7.0, 8.0],
                    radial_velocity_error=[0.5, 0.6]))
    tb = merge_B(tm, tr)
    mk = np.ma.getmaskarray(np.ma.asarray(tb['radial_velocity']))
    out.append(("pull B merge: radial velocities attached by star, masked "
                "where gaia_source returned no row; columns B_COLS",
                list(tb.colnames) == list(B_COLS)
                and list(mk) == [False, True, False]
                and float(tb['radial_velocity'][0]) == 8.0
                and float(tb['radial_velocity'][2]) == 7.0))
    v, nm, nf = null_count(np.ma.MaskedArray(
        [1.0, 1e20, 2.0, -1e20, 3.0], mask=[False, False, True, False, False]))
    out.append((f"nulls: on [1, 1e20, masked, -1e20, 3] masked {nm}, fill "
                f"{nf}, finite {int(np.isfinite(v).sum())} (expected 1, 2, 2)",
                (nm, nf, int(np.isfinite(v).sum())) == (1, 2, 2)))
    # matchlocal: one component at a time; nothing written
    with tempfile.TemporaryDirectory(prefix='wb1pulltest_') as td:
        calls = []
        real_move = globals()['_move']

        def spy(ra, dec, pmra, pmdec):
            calls.append(len(ra))
            return real_move(ra, dec, pmra, pmdec)
        globals()['_move'] = spy
        cat = {f'{k}{c}': np.arange(4.0) + (10 if c == '2' else 0)
               for k in ('ra', 'dec', 'pmra', 'pmdec', 'phot_g_mean_mag')
               for c in '12'}
        cwd = os.getcwd()
        os.chdir(td)
        try:
            upl = local_upload(cat, np.array([1, 3]))
        finally:
            os.chdir(cwd)
            globals()['_move'] = real_move
        out.append(("matchlocal: positions moved one component at a time "
                    "(two calls of the per-component move, each with the "
                    "stars of one component) and nothing written to disk",
                    calls == [2, 2] and os.listdir(td) == []
                    and len(upl['ra_t']) == 4))
    c1, c2 = cols_of(ADQL_AS1), cols_of(ADQL_AS2)
    out.append((f"server-side pull A returns no position, offset, proper "
                f"motion, parallax or radial velocity value: its two "
                f"statements return A1_COLS ({len(c1)}) and A2_COLS "
                f"({len(c2)}), together A_COLS, none in the value list",
                c1 == list(A1_COLS) and c2 == list(A2_COLS)
                and set(c1) | set(c2) == set(A_COLS)
                and not (set(c1) | set(c2)) & set(VALUE_COLS)))
    out.append(("server-side merge: rows with astro_pipeline other than 3 "
                "dropped and counted; only rows that statement 2 returned "
                "kept, with its G and astrometry_origin; a statement-2 row "
                "absent from statement 1, or repeated, exits",
                _merge_test()))
    cm, cr = cols_of(ADQL_BM), cols_of(ADQL_BR)
    out.append(("pulls B take proper motions and parallax from "
                "all_source_astrometry with astro_pipeline = 3 (Test 3's "
                "pull B text, unchanged) and the radial velocity of the same "
                "identifiers from gaia_source; no proper motion or parallax "
                "from gaia_source in any text",
                cm == list(BM_COLS) and cr == list(BR_COLS)
                and set(cm) | set(cr) == set(B_COLS)
                and ADQL_BM == B.ADQL_B and 'a.pmra' in ADQL_BM
                and 'astro_pipeline = 3' in ADQL_BM
                and not any(f's.{c}' in q for q in (ADQL_AS, ADQL_BW,
                                                     B.ADQL_A1, B.ADQL_A2)
                            for c in ('pmra', 'pmdec', 'parallax'))))
    # PREREG-DR4-WB1.md, Section 2: the kept-pair manifest and the completeness of pulls B
    from astropy.table import Table as _T
    up4 = ids_upload(np.array([11, 21, 31, 41], np.int64),
                     np.array([12, 22, 32, 42], np.int64))
    ta = _T(dict(source_id=np.array([101, 102, 103, 104, 105, 106, 107]),
                 ruwe=np.ma.MaskedArray([1.0, 1.2, 1.1, 1.0, 1.3, 1.0, 1.5],
                                        mask=[0, 0, 0, 0, 0, 0, 0]),
                 pmra_error=np.array([.1, .1, .1, .1, 1e20, .1, .1]),
                 pmdec_error=np.array([.1, .1, .1, .1, .1, .1, .1])))
    cp4 = np.array([0, 1, 2, 3, 4, 5, 6, -1])
    rows, edges, lostk = kept_pairs(ta, cp4, up4,
                                    np.array([1.0, 3.0, 50.0, 10.0]))
    ok6 = ([r[0] for r in rows] == [0, 1] and lostk ==
           dict(no_single_counterpart=1, missing_ruwe_or_error=1)
           and [r[3] for r in rows] == [101, 103] and rows[0][5] == 0
           and rows[1][5] == 1 and [r[7] for r in rows] == [3, 0])
    out.append(("manifest (PREREG-DR4-WB1.md, Section 2): a pair is kept only with a single "
                "counterpart for both stars and ruwe and proper-motion "
                "errors not missing (a 1e20 fill counts as missing); "
                "identifiers, bin and stratum written", ok6))
    tmm = _T(dict(star=[0, 1, 2], pmra=np.array([1.0, 1e20, 2.0]),
                  pmdec=np.ma.MaskedArray([1.0, 1.0, 2.0],
                                          mask=[0, 0, 1])))
    with tempfile.TemporaryDirectory(prefix='wb1pulltest_') as td:
        jf = os.path.join(td, 'j.jsonl')
        for dd in ('x', 'x', 'y'):
            append_job(jf, dict(name='wb1B1m_part_000', stage='submitted',
                                dir=dd))
        append_job(jf, dict(name='wb1B2m_part_000', stage='submitted',
                            dir='z'))
        na = prior_attempts('B1', jf)
    out.append(("pulls B: motions that are null or 1e20 are counted and stop "
                "the pull; earlier attempts are counted from the job record "
                "(a third attempt is refused)",
                motions_missing(tmm) == (2, 2) and na == 2
                and not na < MAX_B_ATTEMPTS))
    return out


# ---------------------------------------------------------------- dry
def _q(s):
    P('    ' + s.replace('\n', '\n    '))


def print_env():
    P("  environment (read once at the start): " + ', '.join(
        f"{k}={v!r}" for k, v in ENV.items()))


def dry(mode, tests):
    stamp = time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())
    P()
    if mode == 'devtest':
        P("=== DRY devtest (list-independent): no network, no archive; "
          f"{DEV_CP} is not opened in dry mode")
        print_env()
        P("  statement (upload wb1up from data/dr4_t0_ids.csv):")
        _q(ADQL_AS)
        P(f"  query SHA-256 (named in {DEVTEST_FILE}): {sha_text(ADQL_AS)}")
        P(f"  upload: 28,142 rows x pair, star, source_id; "
          f"{-(-28142//NROW_AS)} jobs of {NROW_AS} rows; compared with {DEV_CP} "
          f"(28,141 stars by data/dr4_t3_jobs.json, the 14,070 pairs Test 3 "
          f"kept): the share of these pairs whose two DR4 identifiers equal "
          f"the server-side counterparts; pass mark DEVTEST_MIN = "
          f"{DEVTEST_MIN}; result -> {DEVTEST_FILE} (and a directory "
          f"data/dr4_wb1_devtest_{stamp}/)")
        P("  real-mode conditions now:")
        for t, ok in conditions('devtest'):
            P(f"    {ok}  {t}")
        return
    name, e, path, head, s1, s2, s_kau = read_list()
    n = len(s1)
    match = ENV['WB1_MATCH'] or 'matchlocal'
    P(f"=== DRY {mode}, list {name}: {path} ({n:,} pairs, identifier "
      f"SHA-256 {e['sha'][:16]}..., checked; file SHA-256 "
      f"{sha_file(path)[:16]}...); no network, no archive")
    print_env()
    P(f"  the list's columns (header only): {', '.join(head)}; read: "
      f"{', '.join(LIST_COLS)}; value columns in the header: "
      f"{header_ok(head) or 'none'}")
    if mode == 'A':
        P(f"  match: {match}" + (" -- a blind by procedure, not by "
                                  "information" if match == 'matchlocal'
                                  else " -- REFUSED in real pulls"))
        P("  route matchlocal (Test 3's pull A, calcs/dr4_t3_build.py "
          "ADQL_A1 then ADQL_A2, texts imported):")
        P(f"  statement 1 (upload t3up from memory: star, ra_t, dec_t, "
          f"g_edr3; {2*n:,} rows; {-(-2*n//NROW)} jobs of {NROW} rows):")
        _q(B.ADQL_A1)
        P("  statement 2 (upload t3id: the unique identifiers of the "
          "statement-1 rows with astro_pipeline 3; jobs of "
          f"{NROW} rows):")
        _q(B.ADQL_A2)
        P("  the match in memory (dr4_t3_build.match, rule src). NOT BLIND "
          "BY INFORMATION (PREREG-DR4-WB1.md, Section 2): in memory during the match are the "
          "catalogue's EDR3 columns ra, dec, pmra, pmdec and G of both stars "
          "(the whole columns); uploaded are the positions moved to the DR4 "
          "epoch and the EDR3 G; the archive returns identifiers, DR4 "
          "positions, epoch, errors and quality columns; the moved positions "
          "and the DR4 positions are dropped before pull A is written, and "
          "statement-1 results are never written to disk; nothing is "
          "printed but counts. The archive keeps an anonymous job's result "
          "for 24 hours at the job address the record names; it is not "
          "fetched again.")
        P(f"  written also: {KEPT}, the manifest of PREREG-DR4-WB1.md, Section 2 (pair, EDR3 "
          f"and DR4 identifiers of both stars, separation bin, larger DR4 "
          f"ruwe, stratum; the stratum edges in its first line): kept = "
          f"both stars with a single counterpart and ruwe and proper-motion "
          f"errors not missing (null or 1e20)")
        P("  server route (kept in the code, refused in real pulls; its "
          "devtest was aborted at the 60 s limit):")
        _q(ADQL_AS)
        P("  written: pullA.vot, counterparts.csv (pair, star, "
          "edr3_source_id, source_id, reason), list.txt (list name and "
          "SHA-256, match), reconcile.txt (uploaded, no row, several "
          "candidates, not six-parameter, matched; lost pairs per bin), "
          "nulls.txt")
    else:
        sel, shared, close, wide = b_pairs(mode, s1, s2, s_kau)
        P(f"  two statements on the same upload t3cp (star, DR4 source_id "
          f"of pull A's counterparts), jobs of {NROW} rows each:")
        _q(ADQL_BM)
        _q(ADQL_BR)
        P(f"  columns asked: {', '.join(cols_of(ADQL_BM))}; then "
          f"{', '.join(cols_of(ADQL_BR))}; merged by star into "
          f"{', '.join(B_COLS)}")
        P(f"  pairs: close {int(close.sum()):,}, wide {int(wide.sum()):,}; "
          f"close pairs with a star also in a wide pair (pulled at B2 only, "
          f"from identifiers): {int(shared.sum())}; pairs of {mode}: "
          f"{int(sel.sum()):,}; upload at most {2*int(sel.sum()):,} rows "
          f"(both stars matched), at most {-(-2*int(sel.sum())//NROW)} jobs")
        P(f"  uploaded: the kept pairs of {KEPT} (PREREG-DR4-WB1.md, Section 2) in the bins of "
          f"{mode}; every one must come back with both stars, the "
          f"manifest's DR4 identifiers and pmra, pmdec not missing (null or "
          f"1e20), else the counts are written and the pull exits with a "
          f"failure; at most {MAX_B_ATTEMPTS} attempts, counted from the "
          f"job record (R6)"
          + (f"; needs also {GATE_MARK3} and {GATE_RATES} "
             f"(PREREG-DR4-WB1.md, Section 9)" if mode == 'B2'
             else ''))
        P("  written: t3cp.csv, pullB.vot, reconcile.txt (attempt number, "
          "uploaded, returned, unknown, twice, other identifier, missing "
          "stars and pairs, motions missing; last line COMPLETE or "
          "INCOMPLETE), nulls.txt (with radial_velocity and its error)")
    P(f"  a real pull would create data/dr4_wb1_pull_{mode}_<UTC stamp>/ "
      f"(now data/dr4_wb1_pull_{mode}_{stamp}/; refused if it exists), "
      f"parts/, MANIFEST.sha256 last; every job appended to {JOBS} when "
      f"submitted and at its end")
    P("  guards (each line from running its test):")
    for t, ok in tests:
        P(f"    {'HOLDS' if ok else 'FAILS'}  {t}")
    if mode in ('B1', 'B2'):
        sel, shared, close, wide = b_pairs(mode, s1, s2, s_kau)
        ok = not np.any(sel & (in_bins(s_kau, list(WIDE)) if mode == 'B1'
                               else in_bins(s_kau, [CLOSE])))
        P(f"    {'HOLDS' if ok else 'FAILS'}  pull {mode} holds only pairs "
          f"of its bins (edges from dr4_t3_loader.SBINS)")
    P("  real-mode conditions now (a real run refuses on any False):")
    for t, ok in conditions(mode, path, e['sha'],
                            adir='(none given in dry mode)' if mode != 'A'
                            else None,
                            b1dir='(none given in dry mode)'
                            if mode == 'B2' else None):
        P(f"    {ok}  {t}")


# --------------------------------------------------------------- real
def refuse_unless(cs):
    for t, ok in cs:
        print(f"  {ok}  {t}")
    need(all(ok for _, ok in cs), '; '.join(t for t, ok in cs if not ok))


def write_text(p, lines):
    with io.open(p, 'x', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(lines) + '\n')


def finish_A(d, t, cp, reason, cnt, up, s_kau=None):
    write_table(t, os.path.join(d, 'pullA.vot'))
    sid = np.asarray(t['source_id'], dtype=np.int64)
    with io.open(os.path.join(d, 'counterparts.csv'), 'x', encoding='utf-8',
                 newline='\n') as f:
        f.write('pair,star,edr3_source_id,source_id,reason\n')
        for k in range(len(up['star'])):
            f.write(f"{up['pair'][k]},{k},{up['source_id'][k]},"
                    f"{sid[cp[k]] if cp[k] >= 0 else -1},{reason[k]}\n")
    lost = (cp[0::2] < 0) | (cp[1::2] < 0)
    lines = [f"{k}: {v}" for k, v in cnt.items()]
    lines.append(f"lost pairs: {int(lost.sum())} of {len(lost)}")
    if s_kau is not None:
        lines.append("lost pairs per bin: " + ', '.join(
            f"{a:g}-{b:g} {int(np.sum(lost & (s_kau >= a) & (s_kau < b)))}"
            for a, b in SBINS))
    if s_kau is not None:
        rows, edges, lostk = kept_pairs(t, cp, up, s_kau)
        with io.open(os.path.join(d, KEPT), 'x', encoding='utf-8',
                     newline='\n') as f:
            f.write(f"# manifest (PREREG-DR4-WB1.md, Section 2): kept pairs; stratum edges (larger "
                    f"DR4 ruwe, 25/50/75th percentiles, linear) "
                    f"{', '.join(repr(float(x)) for x in edges)}\n")
            f.write(KEPT_HEAD + '\n')
            for r in rows:
                f.write(f"{r[0]},{r[1]},{r[2]},{r[3]},{r[4]},{r[5]},"
                        f"{r[6]!r},{r[7]}\n")
        lines.append(f"kept pairs (PREREG-DR4-WB1.md, Section 2): {len(rows)}; lost "
                     f"{lostk}; per bin "
                     + ', '.join(f"{a:g}-{b:g} "
                                 f"{sum(1 for r in rows if r[5] == k)}"
                                 for k, (a, b) in enumerate(SBINS)))
    write_text(os.path.join(d, 'reconcile.txt'), lines)
    nul = []
    for c in t.colnames:
        a = np.ma.asarray(t[c])
        if a.dtype.kind in 'fiu':
            _, nm, nf = null_count(a)
            nul.append(f"{c}\tmasked {nm}\t1e20 {nf}")
    orig = np.asarray(np.ma.filled(np.ma.asarray(t['astrometry_origin'])
                                   .astype(str), 'null'))
    u, c = np.unique(orig[cp[cp >= 0]], return_counts=True)
    nul.append(f"counterparts by astrometry_origin: "
               f"{dict(zip(u.tolist(), c.tolist()))}")
    write_text(os.path.join(d, 'nulls.txt'), nul)
    return sid


def real_devtest(tests):
    refuse_unless(conditions('devtest'))
    need(all(ok for _, ok in tests), "a code test fails")
    d = f"data/dr4_wb1_devtest_{time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())}"
    os.makedirs(d, exist_ok=False)
    ids = np.loadtxt(DEV_IDS, delimiter=',', skiprows=1, usecols=(1, 2),
                     dtype=np.int64)
    with io.open(DEV_CP, encoding='utf-8') as f:
        r = list(csv.DictReader(f))
    need(set(r[0]) == {'star', 'source_id'}, f"{DEV_CP}: not ids only")
    cpd = {int(x['star']): int(x['source_id']) for x in r}
    up = ids_upload(ids[:, 0], ids[:, 1])
    try:
        t = server_rows(RealNet(), JOBS, d, 'wb1devtest', up)
        need(t is not None, "devtest: a part did not complete")
        A = {c: (np.ma.asarray(t[c]) if hasattr(t[c], 'mask')
                 else np.asarray(t[c])) for c in t.colnames}
        cp, reason, cnt = match_server(A, up)
        sid = finish_A(d, t, cp, reason, cnt, up)
        pairs = [p for p in range(len(ids)) if 2*p in cpd and 2*p + 1 in cpd]
        same = sum(1 for p in pairs if cp[2*p] >= 0 and cp[2*p + 1] >= 0
                   and sid[cp[2*p]] == cpd[2*p]
                   and sid[cp[2*p + 1]] == cpd[2*p + 1])
        share = same/len(pairs)
        lines = [f"devtest {time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())}",
                 f"script_sha256: {sha_file(SCRIPT)}",
                 f"query_sha256: {sha_text(ADQL_AS)}",
                 f"directory: {d}",
                 f"pairs with both stars in the Test 3 match: {len(pairs)}; "
                 f"same DR4 identifiers for both stars: {same}; share "
                 f"{share:.5f}; pass mark DEVTEST_MIN {DEVTEST_MIN}"]
        for j in (json.loads(s) for s in io.open(JOBS, encoding='utf-8')):
            if j.get('dir') == d and j.get('stage') == 'end':
                lines.append(f"job {j.get('name')}: id {j.get('job_id')}, "
                             f"created {j.get('creation_time')}, archive "
                             f"start {j.get('start_time')}, end "
                             f"{j.get('end_time')}, run time {j.get('run_s')}"
                             f" s, phase {j.get('phase')}")
        lines.append('PASS' if share >= DEVTEST_MIN else 'FAIL')
        write_text(os.path.join(d, 'devtest.txt'), lines)
        write_text(DEVTEST_FILE, lines)
        print('\n'.join(lines))
    finally:
        write_manifest(d)


def real(mode, tests, adir=None, b1dir=None):
    name, e, path, head, s1, s2, s_kau = read_list()
    refuse_unless(conditions(mode, path, e['sha'], adir, b1dir))
    need(all(ok for _, ok in tests), "a code test fails")
    match = ENV['WB1_MATCH'] or 'matchlocal'
    need(match == 'matchlocal', f"WB1_MATCH={match!r}: only matchlocal runs "
         f"(the server route never passed its devtest)")
    d = f"data/dr4_wb1_pull_{mode}_{time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())}"
    os.makedirs(d, exist_ok=False)
    net = RealNet()
    try:
        up = ids_upload(s1, s2)
        if mode == 'A':
            write_text(os.path.join(d, 'list.txt'),
                       [f"list: {name}", f"list_sha256: {e['sha']}",
                        f"match: {match}"])
            if match == 'server':
                t = server_rows(net, JOBS, d, 'wb1A', up)
                need(t is not None, "A: a part did not complete")
                A = {c: (np.ma.asarray(t[c]) if hasattr(t[c], 'mask')
                         else np.asarray(t[c])) for c in t.colnames}
                cp, reason, cnt = match_server(A, up)
            else:
                print("matchlocal: a blind by procedure, not by information")
                rows, i1, i2 = M.read_candidates(path)
                need(np.array_equal(i1, s1) and np.array_equal(i2, s2),
                     "matchlocal: list rows")
                t, m = matchlocal_A(net, d, rows, up)
                need(t is not None, "A: a part did not complete")
                cp, reason, cnt = m
            finish_A(d, t, cp, reason, cnt, up, s_kau)
        else:
            cp = counterparts_of(adir, s1, s2, e['sha'])
            sel, shared, _, _ = b_pairs(mode, s1, s2, s_kau)
            kept = read_kept(adir)
            kp = {r[0]: r for r in kept}
            for p, r in kp.items():
                need(r[1] == s1[p] and r[2] == s2[p] and cp[2*p] == r[3]
                     and cp[2*p + 1] == r[4],
                     f"{adir}/{KEPT}: pair {p} differs from the list or the "
                     f"counterparts")
            okp = np.zeros(len(s1), dtype=bool)
            okp[[p for p in kp]] = True
            okp &= sel
            star = np.sort(np.concatenate([2*np.nonzero(okp)[0],
                                           2*np.nonzero(okp)[0] + 1]))
            need(len(star) > 0, f"{mode}: no pair to pull")
            cols = dict(star=star, source_id=cp[star])
            with io.open(os.path.join(d, 't3cp.csv'), 'x', encoding='utf-8',
                         newline='\n') as f:
                f.write('star,source_id\n' + ''.join(
                    f"{a},{b}\n" for a, b in zip(star, cp[star])))
            tm = run_parts(net, JOBS, d, f'wb1{mode}m', ADQL_BM, 't3cp',
                           cols)
            need(tm is not None, f"{mode}: a part did not complete")
            tm = take_cols(tm, BM_COLS, f'pull {mode} motions')
            tr = run_parts(net, JOBS, d, f'wb1{mode}r', ADQL_BR, 't3cp',
                           cols)
            need(tr is not None, f"{mode}: a part did not complete")
            tr = take_cols(tr, BR_COLS, f'pull {mode} radial velocities')
            rm = reconcile_B(tm, star, cp[star])
            rr = reconcile_B(tr, star, cp[star])
            mm = motions_missing(tm)
            write_text(os.path.join(d, 'reconcile.txt'),
                       [f"attempt {prior_attempts(mode)} of "
                        f"{MAX_B_ATTEMPTS} (job record {JOBS})",
                        f"kept pairs of the bins of {mode} (manifest "
                        f"{KEPT}): {int(okp.sum())}"]
                       + [f"motions {k}: {v}" for k, v in rm.items()]
                       + [f"motions missing (pmra or pmdec null or 1e20): "
                          f"stars {mm[0]}, pairs {mm[1]}"]
                       + [f"radial velocities {k}: {v}"
                          for k, v in rr.items()]
                       + [f"close pairs set aside for B2 (shared star): "
                          f"{int(shared.sum())}"]
                       + ['COMPLETE' if not (bad_B(rm) or bad_B(rr)
                                             or rm['missing'] or mm[0])
                          else 'INCOMPLETE'])
            need(not bad_B(rm) and not bad_B(rr) and not rm['missing']
                 and not mm[0],
                 f"{mode}: not every kept pair came back with both stars, "
                 f"the manifest's identifiers and motions (reconcile.txt); "
                 f"PREREG-DR4-WB1.md, Section 2: repeated once, then STOP")
            t = merge_B(tm, tr)
            write_table(t, os.path.join(d, 'pullB.vot'))
            nul = []
            for c in t.colnames:
                a = np.ma.asarray(t[c])
                if a.dtype.kind in 'fiu':
                    _, nm, nf = null_count(a)
                    nul.append(f"{c}\tmasked {nm}\t1e20 {nf}")
            write_text(os.path.join(d, 'nulls.txt'), nul)
    finally:
        write_manifest(d)
    print(f"{mode}: complete -> {d}")


def main():
    a = sys.argv[1:]
    if a == ['dry-all']:
        P(f"dr4_wb1_pull.py dry-all, "
          f"{time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())}: dry "
          f"modes for both lists and dry devtest. No network, no archive, no "
          f"proper motion, parallax or radial velocity of any star read.")
        P(f"constants: GATE_A {GATE_A}, GATE_B1 {GATE_B1}, DEVTEST_FILE "
          f"{DEVTEST_FILE}, DEVTEST_MIN {DEVTEST_MIN}, cone {R_CONE} mas, "
          f"jobs {JOBS}")
        P("STILL OPEN:")
        for s in OPEN:
            P("  " + s)
        dry('devtest', None)
        for lst in ('baseline', 'v4'):
            r = subprocess.run([sys.executable, '-I', '-X', 'utf8', SCRIPT,
                                'dry-list'], capture_output=True, text=True,
                               env={**os.environ, 'WB1_LIST': lst})
            if r.returncode != 0:
                raise SystemExit(r.stderr)
            for s in r.stdout.rstrip('\n').splitlines():
                P(s)
        with io.open(DRY_OUT, 'w', encoding='utf-8', newline='\n') as f:
            f.write('\n'.join(L_) + '\n')
        return
    tests = code_tests()
    if a == ['dry-list']:
        for m in ('A', 'B1', 'B2'):
            dry(m, tests)
    elif a[:1] == ['dry'] and len(a) == 2 and a[1] in ('A', 'B1', 'B2',
                                                     'devtest'):
        dry(a[1], tests)
    elif a == ['A']:
        real('A', tests)
    elif len(a) == 2 and a[0] == 'B1':
        real('B1', tests, adir=a[1])
    elif len(a) == 3 and a[0] == 'B2':
        real('B2', tests, adir=a[1], b1dir=a[2])
    elif a == ['devtest']:
        real_devtest(tests)
    else:
        raise SystemExit("usage: see the head of this file")


if __name__ == '__main__':
    main()
