#!/usr/bin/env python
# DR4 wide pairs, the extra quality pull (WX): parallax, its error and the
# image-quality columns of the DR4 astrometric solution for the 77,454 stars
# of the 38,727 kept pairs (kept_pairs.csv of pull A). Standard library plus
# numpy; anonymous asynchronous TAP jobs at the ESA Gaia archive.
#
# The statement has the form of the registered ADQL_B (calcs/dr4_t3_build.py
# lines 131-134): the same upload table t3cp (star, source_id), the same join
# on gaiadr4.all_source_astrometry with astro_pipeline = 3, so every row is
# the solution the proper motions of pulls B1 and B2 came from. No position,
# proper motion or radial velocity column may appear in it (checked in code,
# FORBIDDEN below, before anything goes out).
#
# This program imports no dr4_t3* or dr4_wb* module (they write to the
# registered record paths or change directory at import). The few archive
# functions it needs are copied below with the source file and lines named.
#
# Usage (repo root):
#   py -X utf8 calcs/dr4_wx_pull.py dry
#       no network; builds the star list, prints the statement, the parts and
#       every check that needs no network; writes only a temporary directory
#       that it removes
#   py -X utf8 calcs/dr4_wx_pull.py selftest [--tmp DIR]
#       no network; the fetch-and-verify path against a synthetic archive
#       (clean run, truncated part, missing star, aborted job, transport
#       error, interrupted run resumed, and the failures that must FAIL)
#   py -X utf8 calcs/dr4_wx_pull.py go
#       the real pull -> data/dr4_wx_pull_<UTC stamp>/ and the public
#       summary data/dr4_wx_pull_jobs.txt
#   py -X utf8 calcs/dr4_wx_pull.py go --rows 1500
#       the same in smaller parts (only if parts of 3,000 rows are aborted
#       at the anonymous 60 s limit); a new directory
#   py -X utf8 calcs/dr4_wx_pull.py go --resume data/dr4_wx_pull_<stamp>
#       continues after a failure: verified parts are not asked again; a job
#       id on record without a verified download is polled first and its
#       result downloaded if COMPLETED
#
# Exit codes: 0 every check PASS; 1 a check FAIL; 2 parts still missing
# (resume); 3 refused (a record or directory exists, or an input differs).
import gzip
import hashlib
import io
import json
import os
import re
import shutil
import socket
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import uuid
import xml.etree.ElementTree as ET

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SCRIPT = 'calcs/dr4_wx_pull.py'

TAP = 'https://gea.esac.esa.int/tap-server/tap'   # as calcs/dr4_t3_tap.py L24
TABLE = 't3cp'
QUERY = ("SELECT u.star, a.source_id, a.parallax, a.parallax_error, "
         "a.astrometric_excess_noise, a.ipd_frac_multi_peak, "
         "a.ipd_gof_harmonic_amplitude, a.ipd_frac_odd_win, "
         "a.blended_transits, a.matched_transits, a.tentative_parallax_bias\n"
         "FROM TAP_UPLOAD.t3cp AS u\n"
         "JOIN gaiadr4.all_source_astrometry AS a "
         "ON a.source_id = u.source_id\n"
         "WHERE a.astro_pipeline = 3")
COLS = ('star', 'source_id', 'parallax', 'parallax_error',
        'astrometric_excess_noise', 'ipd_frac_multi_peak',
        'ipd_gof_harmonic_amplitude', 'ipd_frac_odd_win', 'blended_transits',
        'matched_transits', 'tentative_parallax_bias')

# names that may never appear: positions, proper motions, radial velocities,
# their errors and every correlation that involves them
FORBIDDEN = {'ra', 'dec', 'pmra', 'pmdec', 'pm', 'radial_velocity',
             'ra_error', 'dec_error', 'pmra_error', 'pmdec_error', 'pm_error',
             'radial_velocity_error', 'ra_dec_corr', 'ra_pmra_corr',
             'ra_pmdec_corr', 'dec_pmra_corr', 'dec_pmdec_corr',
             'pmra_pmdec_corr', 'ra_parallax_corr', 'dec_parallax_corr',
             'parallax_pmra_corr', 'parallax_pmdec_corr'}
FORBIDDEN_TOKENS = {'ra', 'dec', 'pmra', 'pmdec', 'pm'}

NROW = 3000            # rows per job (calcs/dr4_wb1_pull.py L135)
POLL_S = 4             # calcs/dr4_t3_tap.py L29
TIMEOUT_S = 6*3600     # calcs/dr4_t3_tap.py L29
ROW_CAP = 50000        # calcs/dr4_t3_tap.py L30, L139-142
PAUSE_S = 5            # between jobs (see the report: the earlier code had
                       # no fixed pause; its gaps came from polling)
RETRY_WAIT_S = 60      # calcs/dr4_wb5_pull.py L136
TRIES = 3              # jobs per part at most in one session

KEPT_DIR = 'data/dr4_wb1_pull_A_20261219T112642Z'
KEPT = 'kept_pairs.csv'
KEPT_HEAD = ('pair,edr3_source_id1,edr3_source_id2,source_id1,source_id2,'
             'sep_bin,ruwe_max,stratum')        # calcs/dr4_wb1_real.py L104
BSRC = ('data/dr4_wb1_pull_B1_20261220T040924Z',
        'data/dr4_wb5_pull_B2_20261221T224729Z')
EXPECT = dict(pairs=38727, stars=77454, b_rows=(54758, 22696))
META = 'data/dr4_t3_tap_meta.txt'
SUMMARY = 'data/dr4_wx_pull_jobs.txt'
OUT_PREFIX = 'data/dr4_wx_pull_'
PAR_TOL = 1e-9


class Refuse(Exception):
    pass


class Transport(Exception):
    pass


def utc():
    return time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


# --------------------------------------------------------------- statement
def identifiers(stmt):
    return re.findall(r'[A-Za-z_][A-Za-z0-9_]*', stmt)


def forbidden_name(n):
    n = n.lower()
    return (n in FORBIDDEN or n.startswith('radial_velocity')
            or any(t in FORBIDDEN_TOKENS for t in n.split('_')))


def statement_ok(stmt):
    """(select-list column names, forbidden identifiers in the statement)"""
    sel = stmt.split('FROM', 1)[0].replace('SELECT', '', 1)
    names = [s.strip().split('.')[-1].lower() for s in sel.split(',')]
    bad = sorted({w for w in identifiers(stmt) if forbidden_name(w)})
    return names, bad


_NAMES, _BAD = statement_ok(QUERY)
assert tuple(_NAMES) == COLS, f'select list {_NAMES} differs from COLS'
assert not _BAD, f'forbidden names in the statement: {_BAD}'
assert not any(forbidden_name(c) for c in COLS)


# ------------------------------------------------------------- file writes
def write_new(path, data):
    """atomic: a temporary name, then a rename; never over an existing file"""
    if os.path.exists(path):
        raise Refuse(f'{path} exists; not overwritten')
    if isinstance(data, str):
        data = data.encode('utf-8')
    tmp = f'{path}.tmp-{uuid.uuid4().hex[:8]}'
    with open(tmp, 'xb') as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    if os.path.exists(path):
        os.remove(tmp)
        raise Refuse(f'{path} appeared during the write; not overwritten')
    os.replace(tmp, path)


def move_aside(path):
    k = 1
    while os.path.exists(f'{path}.rejected{k}'):
        k += 1
    os.rename(path, f'{path}.rejected{k}')
    return f'{path}.rejected{k}'


def append_line(path, rec):
    """one JSON line, synced (as calcs/dr4_wb1_pull.py L383-387)"""
    with io.open(path, 'a', encoding='utf-8', newline='\n') as f:
        f.write(json.dumps(rec, sort_keys=True) + '\n')
        f.flush()
        os.fsync(f.fileno())


def read_journal(path):
    if not os.path.exists(path):
        return []
    out = []
    with io.open(path, encoding='utf-8') as f:
        for ln in f:
            ln = ln.strip()
            if ln:
                out.append(json.loads(ln))
    return out


# ---------------------------------------------------------------- VOTable
def votable_upload(stars, sids):
    """the upload table (star, source_id) as VOTable TABLEDATA, both long;
    written by hand (the earlier code used astropy, calcs/dr4_t3_tap.py
    L44-59); read back below and compared before use"""
    out = ['<?xml version="1.0" encoding="utf-8"?>',
           '<VOTABLE version="1.3" '
           'xmlns="http://www.ivoa.net/xml/VOTable/v1.3">',
           ' <RESOURCE type="results">', '  <TABLE>',
           '   <FIELD ID="star" datatype="long" name="star"/>',
           '   <FIELD ID="source_id" datatype="long" name="source_id"/>',
           '   <DATA>', '    <TABLEDATA>']
    for s, i in zip(stars, sids):
        out.append(f'     <TR><TD>{int(s)}</TD><TD>{int(i)}</TD></TR>')
    out += ['    </TABLEDATA>', '   </DATA>', '  </TABLE>', ' </RESOURCE>',
            '</VOTABLE>', '']
    b = '\n'.join(out).encode('utf-8')
    v = read_votable(b)
    if v['names'] != ['star', 'source_id'] or \
            [(int(a), int(c)) for a, c in v['rows']] != \
            [(int(a), int(c)) for a, c in zip(stars, sids)]:
        raise ValueError('upload VOTable does not read back equal')
    return b


def read_votable(src, keep=None):
    """VOTable TABLEDATA -> names (lower case), rows (TD text; '' = null),
    INFO values by name. A file that is cut off does not parse (ValueError).
    keep: column names to keep (others are dropped row by row). Plays the
    part of calcs/dr4_t3_build.py _read_one (L199-216) without astropy; the
    values are kept as the text the archive wrote."""
    stream = io.BytesIO(src) if isinstance(src, (bytes, bytearray)) \
        else open(src, 'rb')
    names, rows, infos, idx, seen_td = [], [], {}, None, False
    try:
        for _, el in ET.iterparse(stream, events=('end',)):
            tag = el.tag.rsplit('}', 1)[-1]
            if tag == 'INFO':
                infos.setdefault(el.get('name'), []).append(el.get('value'))
            elif tag == 'FIELD':
                names.append((el.get('name') or '').lower())
            elif tag == 'TABLEDATA':
                seen_td = True
            elif tag == 'TR':
                tds = [(td.text or '').strip() for td in el
                       if td.tag.rsplit('}', 1)[-1] == 'TD']
                if len(tds) != len(names):
                    raise ValueError(f'row with {len(tds)} cells, '
                                     f'{len(names)} fields')
                if keep is not None:
                    if idx is None:
                        idx = [names.index(k) for k in keep]
                    tds = [tds[j] for j in idx]
                rows.append(tds)
                el.clear()
    except ET.ParseError as ex:
        raise ValueError(f'does not parse ({ex})')
    finally:
        if not isinstance(src, (bytes, bytearray)):
            stream.close()
    if not seen_td:
        raise ValueError('no TABLEDATA element')
    if keep is not None:
        if idx is None:
            [names.index(k) for k in keep]     # a missing name raises here
        names = list(keep)
    return dict(names=names, rows=rows, infos=infos)


# ----------------------------------------------------------- the archive
# _open, _multipart, _uws: copied from calcs/dr4_t3_tap.py L37-41, L62-72,
# L75-83 (unchanged but for names); submit/poll/fetch as RealNet in
# calcs/dr4_wb1_pull.py L354-380.
def _open(req, timeout=600):
    """body and final URL; a gzip body is unpacked"""
    with urllib.request.urlopen(req, timeout=timeout) as r:
        b, url = r.read(), r.geturl()
    return (gzip.decompress(b) if b[:2] == b'\x1f\x8b' else b), url


def _multipart(fields, fname, fbytes):
    bd = uuid.uuid4().hex
    out = []
    for k, v in fields.items():
        out.append(f'--{bd}\r\nContent-Disposition: form-data; name="{k}"'
                   f'\r\n\r\n{v}\r\n'.encode('utf-8'))
    out.append(f'--{bd}\r\nContent-Disposition: form-data; name="{fname}"; '
               f'filename="{fname}.vot"\r\nContent-Type: '
               f'application/x-votable+xml\r\n\r\n'.encode('utf-8'))
    out += [fbytes, f'\r\n--{bd}--\r\n'.encode('utf-8')]
    return b''.join(out), f'multipart/form-data; boundary={bd}'


def _uws(xml):
    """fields of a UWS job document, namespace-blind"""
    got = {}
    for el in ET.fromstring(xml).iter():
        tag = el.tag.rsplit('}', 1)[-1]
        if tag in ('jobId', 'phase', 'creationTime', 'startTime', 'endTime',
                   'ownerId') and tag not in got:
            got[tag] = (el.text or '').strip()
    return got


TRANSPORT_ERRORS = (urllib.error.URLError, socket.timeout, ConnectionError,
                    TimeoutError, EOFError)


class RealNet:
    """anonymous asynchronous jobs at TAP (no account in this program)"""

    def submit(self, query, vb, table):
        fields = dict(REQUEST='doQuery', LANG='ADQL', FORMAT='votable_plain',
                      PHASE='RUN', QUERY=query,
                      UPLOAD=f'{table},param:{table}')
        body, ctype = _multipart(fields, table, vb)
        try:
            xml, url = _open(urllib.request.Request(
                TAP + '/async', data=body, headers={'Content-Type': ctype}))
        except urllib.error.HTTPError:
            raise
        except TRANSPORT_ERRORS as ex:
            raise Transport(f'{type(ex).__name__}: {ex}')
        return url, _uws(xml)

    def poll(self, url):
        try:
            return _uws(_open(urllib.request.Request(url))[0])
        except urllib.error.HTTPError:
            raise
        except TRANSPORT_ERRORS as ex:
            raise Transport(f'{type(ex).__name__}: {ex}')

    def fetch(self, url):
        try:
            return _open(urllib.request.Request(url + '/results/result'),
                         timeout=3600)[0]
        except urllib.error.HTTPError:
            raise
        except TRANSPORT_ERRORS as ex:
            raise Transport(f'{type(ex).__name__}: {ex}')

    def error_doc(self, url):
        try:
            e = _open(urllib.request.Request(url + '/error'))[0]
            e = re.sub(r'\s+', ' ', e.decode('utf-8', 'replace'))
            return e if len(e) < 1500 else e[:500] + ' ... ' + e[-500:]
        except Exception as ex:                       # noqa: BLE001
            return f'error document not read ({type(ex).__name__})'


# ------------------------------------------------------------ configuration
class Cfg:
    def __init__(self, root, kept_dir=KEPT_DIR, bsrc=BSRC, summary=SUMMARY,
                 out_prefix=OUT_PREFIX, nrow=NROW, pause_s=PAUSE_S,
                 poll_s=POLL_S, retry_wait_s=RETRY_WAIT_S, tries=TRIES,
                 expect=EXPECT, meta=META, quiet=False):
        self.root = root
        self.kept_dir, self.bsrc, self.summary = kept_dir, bsrc, summary
        self.out_prefix, self.nrow = out_prefix, nrow
        self.pause_s, self.poll_s = pause_s, poll_s
        self.retry_wait_s, self.tries = retry_wait_s, tries
        self.expect, self.meta, self.quiet = expect, meta, quiet

    def p(self, rel):
        return os.path.join(self.root, rel)

    def rel(self, path):
        return os.path.relpath(path, self.root).replace('\\', '/')

    def say(self, *a):
        if not self.quiet:
            print(*a, flush=True)


# ------------------------------------------------------------ the star list
def read_kept(path):
    """kept_pairs.csv (format of calcs/dr4_wb1_real.py read_kept L139-155:
    a comment line, the header, the rows); returns pair, source_id1/2"""
    with io.open(path, encoding='utf-8') as f:
        lines = f.read().splitlines()
    if not (lines[0].startswith('#') and lines[1] == KEPT_HEAD):
        raise Refuse(f'{path}: first line or header')
    f = [s.split(',') for s in lines[2:] if s]
    return dict(pair=np.array([int(r[0]) for r in f], dtype=np.int64),
                source_id1=np.array([int(r[3]) for r in f], dtype=np.int64),
                source_id2=np.array([int(r[4]) for r in f], dtype=np.int64))


def read_star_csv(path):
    with io.open(path, encoding='utf-8') as f:
        lines = f.read().splitlines()
    if lines[0] != 'star,source_id':
        raise Refuse(f'{path}: header {lines[0]!r}, not star,source_id')
    return [(int(a), int(b)) for a, b in (s.split(',') for s in lines[1:]
                                          if s)]


def star_list(cfg, lines):
    """(stars sorted, source ids) from kept_pairs.csv; star = 2*pair + 0/1;
    checked against the two earlier upload lists"""
    k = read_kept(cfg.p(f'{cfg.kept_dir}/{KEPT}'))
    npair = len(k['pair'])
    if len(set(k['pair'].tolist())) != npair:
        raise Refuse('kept_pairs.csv: a pair number repeats')
    star = np.empty(2*npair, dtype=np.int64)
    sid = np.empty(2*npair, dtype=np.int64)
    star[0::2], star[1::2] = 2*k['pair'], 2*k['pair'] + 1
    sid[0::2], sid[1::2] = k['source_id1'], k['source_id2']
    o = np.argsort(star, kind='stable')
    star, sid = star[o], sid[o]
    nst = len(set(star.tolist()))
    lines.append(f'kept pairs {npair}; stars {len(star)}, distinct {nst}; '
                 f'distinct DR4 source ids {len(set(sid.tolist()))}')
    if cfg.expect:
        if npair != cfg.expect['pairs'] or nst != cfg.expect['stars']:
            raise Refuse(f"expected {cfg.expect['pairs']} pairs and "
                         f"{cfg.expect['stars']} stars")
    if nst != len(star):
        raise Refuse('a star number repeats')
    mine = set(zip(star.tolist(), sid.tolist()))
    union, sizes = set(), []
    for d in cfg.bsrc:
        r = read_star_csv(cfg.p(f'{d}/t3cp.csv'))
        sizes.append(len(r))
        rs = set(r)
        if len(rs) != len(r):
            raise Refuse(f'{d}/t3cp.csv: a row repeats')
        if union & rs:
            raise Refuse(f'{d}/t3cp.csv: overlaps an earlier list')
        union |= rs
    lines.append('earlier upload lists (star, source_id): '
                 + ' + '.join(str(s) for s in sizes) + f' = {len(union)} rows')
    if cfg.expect and tuple(sizes) != tuple(cfg.expect['b_rows']):
        raise Refuse(f"earlier lists hold {sizes}, expected "
                     f"{cfg.expect['b_rows']}")
    if union != mine:
        raise Refuse(f'star list differs from the union of the earlier '
                     f'lists ({len(mine - union)} only here, '
                     f'{len(union - mine)} only there)')
    lines.append('star list equals the union of the earlier upload lists: '
                 'yes')
    return star, sid


def earlier_parallax(cfg, lines):
    """star -> (source_id, parallax text) from the pullB.vot of B1 and B2
    (only these three columns are kept), and what those pulls lost"""
    ref = {}
    for d in cfg.bsrc:
        v = read_votable(cfg.p(f'{d}/pullB.vot'),
                         keep=('star', 'source_id', 'parallax'))
        up = len(read_star_csv(cfg.p(f'{d}/t3cp.csv')))
        for s, i, par in v['rows']:
            s = int(s)
            if s in ref:
                raise Refuse(f'{d}/pullB.vot: star {s} twice')
            ref[s] = (int(i), par)
        gaps = cfg.p(f'{d}/gaps.csv')
        g = 'gaps.csv absent'
        if os.path.exists(gaps):
            with io.open(gaps, encoding='utf-8') as f:
                g = f'gaps.csv {max(0, len(f.read().splitlines()) - 1)} rows'
        nl = cfg.p(f'{d}/nulls.txt')
        n = 'nulls.txt absent'
        if os.path.exists(nl):
            with io.open(nl, encoding='utf-8') as f:
                for ln in f:
                    if ln.startswith('parallax\t'):
                        n = 'nulls.txt parallax: ' + ln.strip().split(
                            '\t', 1)[1].replace('\t', ', ')
        lines.append(f'earlier pull {os.path.basename(d)}: uploaded {up}, '
                     f'returned {len(v["rows"])} rows, lost '
                     f'{up - len(v["rows"])}; {g}; {n}')
    return ref


def parts_of(cfg, star):
    n = len(star)
    return [(i, i*cfg.nrow, min(n, (i + 1)*cfg.nrow))
            for i in range(-(-n//cfg.nrow))]


# --------------------------------------------------------- verify a part
def verify_part(path, want):
    """want: star -> source_id of the part. Returns dict(ok, fatal, why,
    rows, missing, header, query_echo). ok False and fatal False = the file
    is unreadable (cut off): fetch again. fatal = the content is wrong
    (header, a star twice, a star not uploaded, the row cap): stop."""
    try:
        with open(path, 'rb') as f:
            raw = f.read()
        v = read_votable(raw)
    except (ValueError, OSError) as ex:
        return dict(ok=False, fatal=False, why=f'unreadable: {ex}')
    r = dict(header=v['names'], query_echo=(v['infos'].get('QUERY')
                                            or [None])[0])
    bad = [c for c in v['names'] if forbidden_name(c)]
    if bad:
        return dict(r, ok=False, fatal=True, why=f'forbidden columns {bad}')
    if tuple(v['names']) != COLS:
        return dict(r, ok=False, fatal=True, why=f'header {v["names"]}')
    st = v['infos'].get('QUERY_STATUS', [])
    if 'OVERFLOW' in st or b'value="OVERFLOW"' in raw or \
            len(v['rows']) >= ROW_CAP:
        return dict(r, ok=False, fatal=True,
                    why=f'at the row cap ({len(v["rows"])} rows)')
    if st and st[0] not in ('OK', None):
        return dict(r, ok=False, fatal=True, why=f'QUERY_STATUS {st}')
    seen = set()
    for row in v['rows']:
        s = int(row[0])
        if s in seen:
            return dict(r, ok=False, fatal=True, why=f'star {s} twice')
        if s not in want:
            return dict(r, ok=False, fatal=True, why=f'star {s} not uploaded')
        seen.add(s)
    missing = sorted(set(want) - seen)
    return dict(r, ok=True, fatal=False, why='', rows=v['rows'],
                missing=missing)


# ------------------------------------------------------------- the run
def new_dir(cfg):
    stamp = time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())
    d = cfg.p(f'{cfg.out_prefix}{stamp}')
    if os.path.exists(d):
        raise Refuse(f'{cfg.rel(d)} exists')
    os.makedirs(d)
    os.makedirs(os.path.join(d, 'parts'))
    return d


def write_plan(cfg, d, star, sid, lines):
    """the upload parts and plan.json, before any job"""
    parts = parts_of(cfg, star)
    shas = []
    for i, a, b in parts:
        vb = votable_upload(star[a:b], sid[a:b])
        write_new(os.path.join(d, 'parts', f'up_{i:03d}.vot'), vb)
        shas.append(sha_bytes(vb))
    up = 'star,source_id\n' + ''.join(f'{int(s)},{int(i)}\n'
                                      for s, i in zip(star, sid))
    write_new(os.path.join(d, 'upload.csv'), up)
    plan = dict(query=QUERY, tap=TAP, table=TABLE, nrow=cfg.nrow,
                nparts=len(parts), stars=int(len(star)),
                upload_csv_sha256=sha_bytes(up.encode('utf-8')),
                upload_part_sha256=shas, program_sha256=sha_file(__file__),
                created_utc=utc(), kept=f'{cfg.kept_dir}/{KEPT}')
    write_new(os.path.join(d, 'plan.json'),
              json.dumps(plan, indent=1, sort_keys=True) + '\n')
    lines.append(f'plan: {len(parts)} parts of at most {cfg.nrow} rows')
    return plan


def follow(cfg, net, d, jr, i, job, want, res_path):
    """poll a job to its end; download a COMPLETED result (atomic write),
    verify it; the end state is appended to the journal. Returns the
    verification (or None when the job did not complete)."""
    t0 = time.time()
    info = job.get('info') or {}
    while info.get('phase') not in ('COMPLETED', 'ERROR', 'ABORTED'):
        if time.time() - t0 > TIMEOUT_S:
            info = dict(info, phase=f"TIMEOUT ({info.get('phase')})")
            break
        time.sleep(cfg.poll_s)
        info = net.poll(job['job_url'])
    end = dict(event='end', part=i, job_id=job['job_id'],
               creation_time=job.get('creation_time')
               or info.get('creationTime'),
               phase=info.get('phase'), start_time=info.get('startTime'),
               end_time=info.get('endTime'),
               seconds=round(time.time() - job.get('t_sub', t0), 1),
               utc=utc())
    v = None
    if info.get('phase') == 'COMPLETED':
        for k in range(2):           # a cut-off download is fetched again
            res = net.fetch(job['job_url'])
            if os.path.exists(res_path):
                move_aside(res_path)
            write_new(res_path, res)
            v = verify_part(res_path, want)
            end.update(result_sha256=sha_bytes(res), file=cfg.rel(res_path))
            if v['ok'] or v['fatal']:
                break
            aside = move_aside(res_path)
            cfg.say(f'part {i:03d}: download unreadable ({v["why"][:80]}); '
                    f'kept as {os.path.basename(aside)}; fetched again')
            append_line(jr, dict(event='download_rejected', part=i,
                                 job_id=job['job_id'], why=v['why'][:300],
                                 file=cfg.rel(aside), utc=utc()))
        end.update(verified=bool(v and v['ok']),
                   rows=len(v['rows']) if v and v.get('rows') is not None
                   else None,
                   missing=len(v['missing']) if v and v['ok'] else None,
                   why=(v['why'][:300] if v and not v['ok'] else ''))
    else:
        end['error'] = net.error_doc(job['job_url'])
    append_line(jr, end)
    return v, end


def run_part(cfg, net, d, jr, i, want, vb, prior):
    """one part: a verified file on disk is kept; recorded jobs without a
    verified download are polled first; else new jobs (cfg.tries)"""
    res_path = os.path.join(d, 'parts', f'res_{i:03d}.vot')
    if os.path.exists(res_path):
        v = verify_part(res_path, want)
        if v['ok'] or v['fatal']:
            return v, 'on disk'
        aside = move_aside(res_path)
        cfg.say(f'part {i:03d}: file on disk unreadable; kept as '
                f'{os.path.basename(aside)}')
        append_line(jr, dict(event='download_rejected', part=i,
                             why=v['why'][:300], file=cfg.rel(aside),
                             utc=utc()))
    # jobs not to ask again: ended ERROR or ABORTED on record, or followed
    # to their end in this session
    skip = {e['job_id'] for e in prior if e.get('event') == 'end'
            and e.get('phase') in ('ERROR', 'ABORTED')}
    mine = [e for e in prior if e.get('event') == 'submitted'
            and e.get('part') == i]

    def try_recorded():
        for job in reversed(mine):
            if job['job_id'] in skip:
                continue
            try:
                info = net.poll(job['job_url'])
            except (urllib.error.HTTPError, Transport) as ex:
                append_line(jr, dict(event='poll_failed', part=i,
                                     job_id=job['job_id'], utc=utc(),
                                     why=f'{type(ex).__name__}: {ex}'[:300]))
                if isinstance(ex, urllib.error.HTTPError):
                    skip.add(job['job_id'])     # gone (kept 24 h)
                continue
            cfg.say(f'part {i:03d}: job {job["job_id"]} on record, phase '
                    f'{info.get("phase")}')
            try:
                v, _ = follow(cfg, net, d, jr, i,
                              dict(job, info=info, t_sub=time.time()),
                              want, res_path)
            except Transport as ex:
                append_line(jr, dict(event='follow_failed', part=i,
                                     job_id=job['job_id'], utc=utc(),
                                     why=str(ex)[:300]))
                continue
            skip.add(job['job_id'])
            if v and (v['ok'] or v['fatal']):
                return v
        return None

    for k in range(cfg.tries + 1):
        v = try_recorded()
        if v:
            return v, 'recorded job'
        if k == cfg.tries:
            break
        if k:
            time.sleep(cfg.retry_wait_s)
        t_sub = time.time()
        try:
            url, info = net.submit(QUERY, vb, TABLE)
        except Transport as ex:
            append_line(jr, dict(event='submit_failed', part=i, utc=utc(),
                                 why=str(ex)[:300]))
            cfg.say(f'part {i:03d}: submit failed ({ex})')
            continue
        job = dict(event='submitted', part=i, job_id=info.get('jobId'),
                   creation_time=info.get('creationTime'),
                   phase=info.get('phase'), job_url=url,
                   upload_sha256=sha_bytes(vb), utc=utc())
        append_line(jr, job)                  # before any download
        mine.append(job)
        try:
            v, end = follow(cfg, net, d, jr, i,
                            dict(job, info=info, t_sub=t_sub), want,
                            res_path)
        except Transport as ex:               # polled again next round
            append_line(jr, dict(event='follow_failed', part=i,
                                 job_id=job['job_id'], utc=utc(),
                                 why=str(ex)[:300]))
            cfg.say(f'part {i:03d}: transport failure ({ex})')
            continue
        skip.add(job['job_id'])
        cfg.say(f'part {i:03d}: job {job["job_id"]} created '
                f'{job["creation_time"]} {end["phase"]} in '
                f'{end["seconds"]} s'
                + (f', {end.get("rows")} rows' if v else ''))
        if v and (v['ok'] or v['fatal']):
            return v, 'new job'
    return None, 'failed'


def go(cfg, net, resume=None):
    lines = []
    summary = cfg.p(cfg.summary)
    if os.path.exists(summary):
        raise Refuse(f'{cfg.summary} exists; not overwritten')
    star, sid = star_list(cfg, lines)
    if resume:
        d = cfg.p(resume) if not os.path.isabs(resume) else resume
        plan = json.load(io.open(os.path.join(d, 'plan.json'),
                                 encoding='utf-8'))
        up = 'star,source_id\n' + ''.join(f'{int(s)},{int(i)}\n'
                                          for s, i in zip(star, sid))
        if plan['upload_csv_sha256'] != sha_bytes(up.encode('utf-8')) or \
                plan['query'] != QUERY or plan['nrow'] != cfg.nrow:
            raise Refuse('resume: star list, statement or part size differ '
                         'from plan.json')
        if os.path.exists(os.path.join(d, 'pull.csv')):
            raise Refuse(f'{cfg.rel(d)}/pull.csv exists: that run finished')
    else:
        d = new_dir(cfg)
        plan = write_plan(cfg, d, star, sid, lines)
    jr = os.path.join(d, 'journal.jsonl')
    prior = read_journal(jr)
    append_line(jr, dict(event='run_start', utc=utc(),
                         resume=bool(resume),
                         program_sha256=sha_file(__file__)))
    for ln in lines:
        cfg.say(ln)
    cfg.say(f'directory {cfg.rel(d)}')
    results, fatal, failed = {}, None, []
    asked = False
    for i, a, b in parts_of(cfg, star):
        want = dict(zip(star[a:b].tolist(), sid[a:b].tolist()))
        with open(os.path.join(d, 'parts', f'up_{i:03d}.vot'), 'rb') as f:
            vb = f.read()
        if sha_bytes(vb) != plan['upload_part_sha256'][i]:
            raise Refuse(f'upload part {i} differs from plan.json')
        if asked and os.path.exists(
                os.path.join(d, 'parts', f'res_{i:03d}.vot')) is False:
            time.sleep(cfg.pause_s)
        v, how = run_part(cfg, net, d, jr, i, want, vb, prior)
        asked = asked or how != 'on disk'
        if v is None:
            failed.append(i)
            continue
        results[i] = (v, want)
        if v['fatal']:
            fatal = f'part {i}: {v["why"]}'
            cfg.say(f'STOP: {fatal}')
            break
    append_line(jr, dict(event='run_stop', utc=utc(), failed=failed,
                         fatal=fatal))
    if failed and not fatal:
        cfg.say(f'parts not complete: {failed}; resume with: '
                f'py -X utf8 {SCRIPT} go --resume {cfg.rel(d)}')
        return 2, d
    return finish(cfg, d, jr, star, sid, results, fatal, plan)


def finish(cfg, d, jr, star, sid, results, fatal, plan):
    checks = []

    def check(ok, text):
        checks.append(f"{'PASS' if ok else 'FAIL'}  {text}")

    up = dict(zip(star.tolist(), sid.tolist()))
    rows = [r for v, _ in results.values() if v.get('rows') for r in v['rows']]
    rows.sort(key=lambda r: int(r[0]))
    got = [int(r[0]) for r in rows]
    missing = sorted(set(up) - set(got))
    lines_info = []
    check(fatal is None and len(results) == len(parts_of(cfg, star)),
          f'every part asked and read ({len(results)} of '
          f'{len(parts_of(cfg, star))})' + (f'; stopped: {fatal}'
                                            if fatal else ''))
    check(len(got) == len(set(got)) and set(got) <= set(up),
          f'every returned star uploaded and returned once ({len(got)} rows, '
          f'{len(set(got))} distinct)')
    nbad = sum(1 for r in rows if int(r[1]) != up.get(int(r[0])))
    check(nbad == 0, f'returned source_id equals the uploaded one '
                     f'({nbad} differ)')
    ref = earlier_parallax(cfg, lines_info)
    npar, nnull, nabs, worst = 0, 0, 0, 0.0
    for r in rows:
        s = int(r[0])
        if s not in ref:
            nabs += 1
            continue
        if r[2] == '' or ref[s][1] == '':
            nnull += 1
            continue
        dlt = abs(float(r[2]) - float(ref[s][1]))
        worst = max(worst, dlt)
        if not dlt <= PAR_TOL:
            npar += 1
    check(npar == 0 and nnull == 0 and nabs == 0,
          f'parallax equals the earlier pulls to {PAR_TOL:g} for every '
          f'returned star ({npar} differ, {nnull} null, {nabs} not in the '
          f'earlier pulls; largest difference {worst:.3g} mas)')
    badhead = []
    for fn in sorted(os.listdir(os.path.join(d, 'parts'))):
        if fn.startswith('res_'):
            try:
                v = read_votable(os.path.join(d, 'parts', fn), keep=None)
                if any(forbidden_name(c) for c in v['names']):
                    badhead.append(fn)
            except ValueError:
                pass                  # an unreadable file set aside
    check(not badhead, 'no forbidden column in any downloaded file header'
          + (f' ({badhead})' if badhead else ''))
    echo = {v.get('query_echo') for v, _ in results.values()}
    q1 = ' '.join(QUERY.split())
    echo_ok = all(e is not None and ' '.join(e.split()).startswith(q1)
                  for e in echo)
    check(echo_ok, 'the statement the archive echoes (INFO QUERY) is ours')
    journal = read_journal(jr)
    sub = [e for e in journal if e.get('event') == 'submitted']
    check(all(e.get('job_id') and e.get('creation_time') for e in sub),
          f'every job on record with its id and creation time '
          f'({len(sub)} jobs)')
    earlier_lost = [ln for ln in lines_info]
    checks.append(f'INFO  missing stars (no pipeline-3 row returned): '
                  f'{len(missing)} of {len(up)} (listed in missing.csv)')
    for ln in earlier_lost:
        checks.append(f'INFO  {ln}')
    # records
    part_of = {}
    for i, a, b in parts_of(cfg, star):
        for s in star[a:b].tolist():
            part_of[s] = i
    write_new(os.path.join(d, 'missing.csv'),
              'star,source_id,part\n' + ''.join(
                  f'{s},{up[s]},{part_of[s]}\n' for s in missing))
    write_new(os.path.join(d, 'pull.csv'),
              ','.join(COLS) + '\n' + ''.join(','.join(r) + '\n'
                                             for r in rows))
    ends = {}
    for e in journal:
        if e.get('event') == 'end':
            ends[e['job_id']] = e
    jl = []
    for e in sub:
        en = ends.get(e['job_id'], {})
        jl.append(f"part {e['part']:03d}  job {e['job_id']}  created "
                  f"{e.get('creation_time')}  phase "
                  f"{en.get('phase', 'NO END ON RECORD')}  rows "
                  f"{en.get('rows')}  seconds {en.get('seconds')}")
    write_new(os.path.join(d, 'jobs.txt'), '\n'.join(jl) + '\n')
    write_new(os.path.join(d, 'checks.txt'), '\n'.join(checks) + '\n')
    starts = [e['utc'] for e in journal if e.get('event') == 'run_start']
    end_utc = utc()
    pull_sha = sha_file(os.path.join(d, 'pull.csv'))
    s = [f'# DR4 wide pairs, quality pull WX ({SCRIPT})',
         f'endpoint: {TAP} (anonymous asynchronous jobs, FORMAT '
         f'votable_plain, upload table {TABLE})',
         'statement:'] + ['  ' + q for q in QUERY.splitlines()] + [
         f'star list: {cfg.kept_dir}/{KEPT}; {len(up)} stars; '
         f'{plan["nparts"]} parts of at most {plan["nrow"]} rows; '
         f'upload.csv SHA-256 {plan["upload_csv_sha256"]}',
         f'records: {cfg.rel(d)}/',
         f'UTC start (clock): {starts[0] if starts else "?"}'
         + (f'; resumed {", ".join(starts[1:])}' if len(starts) > 1 else ''),
         f'UTC end (clock): {end_utc}',
         'jobs (id, creation time as the archive returned it, rows):']
    for e in sub:
        en = ends.get(e['job_id'], {})
        s.append(f"  part {e['part']:03d}  {e['job_id']}  "
                 f"{e.get('creation_time')}  {en.get('phase')}  "
                 f"rows {en.get('rows')}")
    s += [f'totals: {len(sub)} jobs; {len(rows)} rows returned; '
          f'{len(missing)} stars missing',
          f'SHA-256 pull.csv: {pull_sha}',
          f'SHA-256 {SCRIPT}: {sha_file(__file__)}',
          'checks:'] + ['  ' + c for c in checks]
    write_new(cfg.p(cfg.summary), '\n'.join(s) + '\n')
    append_line(jr, dict(event='finished', utc=end_utc,
                         pull_sha256=pull_sha,
                         fails=sum(c.startswith('FAIL') for c in checks)))
    for c in checks:
        cfg.say(c)
    cfg.say(f'summary {cfg.summary}; records {cfg.rel(d)}')
    return (1 if any(c.startswith('FAIL') for c in checks) else 0), d


# ------------------------------------------------------------------ dry
def dry(cfg):
    lines, fails = [], 0
    star, sid = star_list(cfg, lines)
    ref = earlier_parallax(cfg, lines)
    for ln in lines:
        print(ln)
    print('statement:')
    for q in QUERY.splitlines():
        print('  ' + q)
    names, bad = statement_ok(QUERY)
    print(f"PASS  select list = {', '.join(names)} ({len(names)} columns)")
    print(f"{'PASS' if not bad else 'FAIL'}  no forbidden name in the "
          f'statement ({bad})')
    fails += bool(bad)
    if cfg.meta and os.path.exists(cfg.p(cfg.meta)):
        with io.open(cfg.p(cfg.meta), encoding='utf-8') as f:
            ml = f.read().splitlines()[4]
        meta = {m.split(' (')[0].strip().lower()
                for m in ml.split(':', 1)[1].split(',')}
        miss = [c for c in COLS[1:] if c not in meta]
        forb = sorted(c for c in meta if forbidden_name(c))
        print(f"{'PASS' if not miss else 'FAIL'}  the {len(COLS) - 1} "
              f'archive columns exist in {cfg.meta} line 5 ({len(meta)} '
              f'columns; absent: {miss})')
        fails += bool(miss)
        print(f'INFO  columns of the table the rule forbids ({len(forb)}): '
              + ', '.join(forb))
        ok_pipe = 'astro_pipeline' in meta
        print(f"{'PASS' if ok_pipe else 'FAIL'}  astro_pipeline is a column")
        fails += not ok_pipe
    parts = parts_of(cfg, star)
    print(f'parts: {len(parts)} of at most {cfg.nrow} rows (last part '
          f'{parts[-1][2] - parts[-1][1]} rows)')
    allin = all(int(s) in ref for s in star)
    same = all(ref[int(s)][0] == int(i) for s, i in zip(star, sid)
               if int(s) in ref)
    print(f"{'PASS' if allin and same else 'FAIL'}  every star has a "
          f'parallax on disk from the earlier pulls with the same source_id '
          f'({len(ref)} on disk)')
    fails += not (allin and same)
    tmp = tempfile.mkdtemp(prefix='wx_dry_')
    try:
        tc = Cfg(tmp, nrow=cfg.nrow)
        d = os.path.join(tmp, 'd')
        os.makedirs(os.path.join(d, 'parts'))
        write_plan(tc, d, star, sid, [])
        sizes = [os.path.getsize(os.path.join(d, 'parts', f'up_{i:03d}.vot'))
                 for i, _, _ in parts]
        print(f'PASS  {len(parts)} upload VOTables written and read back '
              f'equal in a temporary directory ({min(sizes)} to '
              f'{max(sizes)} bytes)')
        try:
            from astropy.table import Table
            t = Table.read(os.path.join(d, 'parts', 'up_000.vot'),
                           format='votable')
            a, b = parts[0][1], parts[0][2]
            ok = (list(t.colnames) == ['star', 'source_id']
                  and np.array_equal(np.asarray(t['star']), star[a:b])
                  and np.array_equal(np.asarray(t['source_id']), sid[a:b])
                  and t['source_id'].dtype == np.int64)
            print(f"{'PASS' if ok else 'FAIL'}  astropy reads upload part 0 "
                  f'as written (int64 star, source_id)')
            fails += not ok
        except ImportError:
            print('INFO  astropy absent: no second reading of the upload')
    finally:
        shutil.rmtree(tmp)
    print(f'summary would go to {cfg.summary} (exists: '
          f'{os.path.exists(cfg.p(cfg.summary))})')
    print(f'dry: {fails} FAIL')
    return 1 if fails else 0


# ------------------------------------------------------------- selftest
class Interrupt(BaseException):
    """a stop the program does not catch (as a killed process)"""


class FakeNet:
    """a synthetic archive: jobs keyed by URL, phases EXECUTING then the
    end, results as the archive writes them (INFO, FIELD, TABLEDATA)"""

    def __init__(self, sky, jobs=None, **hooks):
        self.sky = sky                 # source_id -> dict of column text
        self.jobs = {} if jobs is None else jobs   # survives a 'restart'
        # hooks are keyed by the first star of a part
        self.h = dict(truncate_fetch=set(), abort_parts=set(),
                      interrupt_on_poll=None, submit_fail_once=set(),
                      extra_col=False, wrong_sid=None, dup_star=None)
        self.h.update(hooks)
        self.n_submit = self.n_fetch = self.n_poll = 0
        self.fetched = []

    def submit(self, query, vb, table):
        assert query == QUERY and table == TABLE
        up = read_votable(vb)
        stars = [(int(a), int(b)) for a, b in up['rows']]
        key = stars[0][0]
        if key in self.h['submit_fail_once']:
            self.h['submit_fail_once'].discard(key)
            raise Transport('synthetic connection reset')
        self.n_submit += 1
        jid = f'job{len(self.jobs):04d}-O'
        url = f'fake://async/{jid}'
        end = 'ABORTED' if key in self.h['abort_parts'] else 'COMPLETED'
        self.h['abort_parts'].discard(key)
        self.jobs[url] = dict(jid=jid, stars=stars, polls=0, end=end,
                              created=f'2026-12-22T00:00:{len(self.jobs):02d}'
                                      f'.000Z')
        return url, dict(jobId=jid, phase='QUEUED',
                         creationTime=self.jobs[url]['created'])

    def poll(self, url):
        self.n_poll += 1
        j = self.jobs[url]
        if self.h['interrupt_on_poll'] == j['stars'][0][0]:
            self.h['interrupt_on_poll'] = None
            raise Interrupt()         # after the job id is on record
        j['polls'] += 1
        ph = 'EXECUTING' if j['polls'] < 2 else j['end']
        return dict(jobId=j['jid'], phase=ph, creationTime=j['created'],
                    startTime=j['created'], endTime=j['created'])

    def fetch(self, url):
        self.n_fetch += 1
        j = self.jobs[url]
        self.fetched.append(j['stars'][0][0])
        cols = list(COLS) + (['pmra'] if self.h['extra_col'] else [])
        out = ['<?xml version="1.0" encoding="UTF-8"?>',
               '<VOTABLE version="1.4" '
               'xmlns="http://www.ivoa.net/xml/VOTable/v1.3">',
               '<RESOURCE type="results">',
               f'<INFO name="JOBID" value="{j["jid"]}"/>',
               '<INFO name="QUERY_STATUS" value="OK"/>',
               '<INFO name="QUERY" value="'
               + ' '.join(QUERY.split()) + '"/>', '<TABLE>']
        out += [f'<FIELD datatype="double" name="{c}"/>' for c in cols]
        out += ['<DATA>', '<TABLEDATA>']
        for s, i in j['stars']:
            if i not in self.sky:
                continue
            row = dict(self.sky[i], star=str(s), source_id=str(i))
            if self.h['wrong_sid'] == s:
                row['source_id'] = str(i + 1)
            row['pmra'] = '1.0'
            tr = '<TR>' + ''.join(f'<TD>{row[c]}</TD>' if row[c] != ''
                                  else '<TD/>' for c in cols) + '</TR>'
            out.append(tr)
            if self.h['dup_star'] == s:
                out.append(tr)
        out += ['</TABLEDATA>', '</DATA>', '</TABLE>', '</RESOURCE>',
                '</VOTABLE>', '']
        b = '\n'.join(out).encode('utf-8')
        key = j['stars'][0][0]
        if key in self.h['truncate_fetch']:
            self.h['truncate_fetch'].discard(key)
            b = b[:len(b)//2]
        return b

    def error_doc(self, url):
        return 'synthetic error document'


def make_world(base, npair=13, shared=True):
    """synthetic inputs in base/: a kept_pairs.csv, two earlier pull
    directories with t3cp.csv, pullB.vot (with pmra, as the real ones),
    gaps.csv, nulls.txt; returns (cfg, sky)"""
    rng = np.random.default_rng(7)
    os.makedirs(os.path.join(base, 'data', 'A'))
    pairs = np.arange(npair)*3 + 1          # pair numbers not contiguous
    s1 = 4295098369 * (pairs + 11) + 5764607523034234880 // 2**2
    s2 = s1 + 977
    if shared:
        s2[-1] = s1[0]                      # one DR4 source in two pairs
    with io.open(os.path.join(base, 'data', 'A', KEPT), 'w',
                 encoding='utf-8', newline='\n') as f:
        f.write('# manifest (synthetic): kept pairs; stratum edges 1.0, '
                '1.1, 1.4\n' + KEPT_HEAD + '\n')
        for p, a, b in zip(pairs, s1, s2):
            f.write(f'{p},{a},{b},{a},{b},0,1.05,1\n')
    star = np.empty(2*npair, dtype=np.int64)
    sid = np.empty(2*npair, dtype=np.int64)
    star[0::2], star[1::2], sid[0::2], sid[1::2] = 2*pairs, 2*pairs + 1, s1, s2
    sky = {}
    for i in sorted(set(sid.tolist())):
        sky[i] = dict(parallax=repr(float(rng.uniform(1, 20))),
                      parallax_error=repr(float(np.float32(
                          rng.uniform(0.01, 0.1)))),
                      astrometric_excess_noise='0.0',
                      ipd_frac_multi_peak=str(int(rng.integers(0, 5))),
                      ipd_gof_harmonic_amplitude='0.012',
                      ipd_frac_odd_win='0', blended_transits='',
                      matched_transits='40', tentative_parallax_bias='-0.02')
    half = len(star)//2 + 3
    for name, sl in (('B1', slice(0, half)), ('B2', slice(half, None))):
        dd = os.path.join(base, 'data', name)
        os.makedirs(dd)
        with io.open(os.path.join(dd, 't3cp.csv'), 'w', encoding='utf-8',
                     newline='\n') as f:
            f.write('star,source_id\n' + ''.join(
                f'{s},{i}\n' for s, i in zip(star[sl], sid[sl])))
        rows = ''.join(f'<TR><TD>{s}</TD><TD>{i}</TD><TD>2.5</TD><TD>-1.5'
                       f'</TD><TD>{sky[int(i)]["parallax"]}</TD><TD/></TR>\n'
                       for s, i in zip(star[sl][::-1], sid[sl][::-1]))
        with io.open(os.path.join(dd, 'pullB.vot'), 'w', encoding='utf-8',
                     newline='\n') as f:
            f.write('<?xml version="1.0" encoding="utf-8"?>\n<VOTABLE '
                    'version="1.4" xmlns="http://www.ivoa.net/xml/VOTable/'
                    'v1.3"><RESOURCE type="results"><TABLE>'
                    '<FIELD datatype="long" name="star"/>'
                    '<FIELD datatype="long" name="source_id"/>'
                    '<FIELD datatype="double" name="pmra"/>'
                    '<FIELD datatype="double" name="pmdec"/>'
                    '<FIELD datatype="double" name="parallax"/>'
                    '<FIELD datatype="double" name="radial_velocity"/>'
                    f'<DATA><TABLEDATA>\n{rows}</TABLEDATA></DATA></TABLE>'
                    '</RESOURCE></VOTABLE>\n')
        with io.open(os.path.join(dd, 'nulls.txt'), 'w', encoding='utf-8',
                     newline='\n') as f:
            f.write('parallax\tmasked 0\t1e20 0\n')
        if name == 'B2':
            with io.open(os.path.join(dd, 'gaps.csv'), 'w',
                         encoding='utf-8', newline='\n') as f:
                f.write('pair,star,source_id,reason\n')
    cfg = Cfg(base, kept_dir='data/A', bsrc=('data/B1', 'data/B2'),
              summary='data/wx_jobs.txt', out_prefix='data/wx_pull_',
              nrow=4, pause_s=0, poll_s=0, retry_wait_s=0, tries=3,
              expect=dict(pairs=npair, stars=2*npair,
                          b_rows=(half, 2*npair - half)),
              meta=None, quiet=True)
    return cfg, sky


def selftest(tmp_root):
    results = []

    def t(ok, text):
        results.append(ok)
        print(f"{'PASS' if ok else 'FAIL'}  {text}", flush=True)

    def world(name, **kw):
        base = os.path.join(tmp_root, name)
        return make_world(base, **kw)

    def read_checks(d):
        with io.open(os.path.join(d, 'checks.txt'), encoding='utf-8') as f:
            return f.read()

    def first(cfg, i):
        """first star of part i (the key of the synthetic archive's hooks)"""
        k = read_kept(cfg.p(f'{cfg.kept_dir}/{KEPT}'))
        st = np.sort(np.concatenate([2*k['pair'], 2*k['pair'] + 1]))
        return int(st[parts_of(cfg, st)[i][1]])

    # 1 statement rule
    t(statement_ok(QUERY)[1] == [] and
      statement_ok(QUERY.replace('a.parallax,', 'a.pmra, a.parallax,'))[1]
      == ['pmra'] and
      statement_ok(QUERY.replace('a.parallax,', 'a.ra_error, a.parallax,'))[1]
      == ['ra_error'] and
      statement_ok(QUERY.replace('a.parallax,', 'a.radial_velocity, '
                                 'a.parallax,'))[1] == ['radial_velocity']
      and forbidden_name('ra_parallax_corr')
      and forbidden_name('pmra_pseudocolour_corr')
      and not forbidden_name('tentative_parallax_bias')
      and not forbidden_name('astrometric_excess_noise'),
      'statement rule: the real statement passes; pmra, ra_error, '
      'radial_velocity and their correlations are caught')
    # 2 upload VOTable round trip with 64-bit ids
    big = [5764607523034234879, 1, 4295098369]
    b = votable_upload([0, 1, 2], big)
    t([int(r[1]) for r in read_votable(b)['rows']] == big,
      'upload VOTable round trip keeps 64-bit source ids exactly')
    # 3 clean run
    cfg, sky = world('clean')
    net = FakeNet(sky)
    rc, d = go(cfg, net)
    pc = io.open(os.path.join(d, 'pull.csv'), encoding='utf-8').read()
    lines = pc.splitlines()
    stars = [int(x.split(',')[0]) for x in lines[1:]]
    jrn = read_journal(os.path.join(d, 'journal.jsonl'))
    order_ok = all(
        any(e2.get('event') == 'end' and e2['job_id'] == e['job_id']
            for e2 in jrn[k + 1:])
        for k, e in enumerate(jrn) if e.get('event') == 'submitted')
    t(rc == 0 and lines[0] == ','.join(COLS) and len(stars) == 26
      and stars == sorted(stars) and net.n_submit == 7 and net.n_fetch == 7
      and os.path.exists(cfg.p(cfg.summary)) and order_ok
      and not [f for f in os.listdir(os.path.join(d, 'parts'))
               if '.tmp-' in f],
      f'clean run: exit {rc}, 26 rows sorted by star, 7 jobs, each '
      f'"submitted" journalled before its "end", summary written, no '
      f'temporary file left')
    jt = io.open(os.path.join(d, 'jobs.txt'), encoding='utf-8').read()
    t(len(jt.splitlines()) == 7 and 'COMPLETED' in jt
      and 'created 2026-12-22T00:00:00.000Z' in jt,
      'jobs.txt: one line per job with id, creation time, phase, rows, '
      'seconds')
    sm = io.open(cfg.p(cfg.summary), encoding='utf-8').read()
    t('SHA-256 pull.csv: ' + sha_file(os.path.join(d, 'pull.csv')) in sm
      and 'UTC start (clock)' in sm and 'statement:' in sm
      and TAP in sm, 'summary: statement, endpoint, jobs, SHA-256, UTC '
      'start and end')
    # 4 refusals
    try:
        go(cfg, FakeNet(sky))
        t(False, 'a second run refuses while the summary exists')
    except Refuse:
        t(True, 'a second run refuses while the summary exists')
    os.rename(cfg.p(cfg.summary), cfg.p(cfg.summary) + '.moved')
    try:
        go(cfg, FakeNet(sky), resume=cfg.rel(d))
        t(False, 'resume of a finished directory refuses')
    except Refuse:
        t(True, 'resume of a finished directory refuses')
    try:
        write_new(os.path.join(d, 'pull.csv'), 'x')
        t(False, 'write_new refuses an existing file')
    except Refuse:
        t(io.open(os.path.join(d, 'pull.csv'), encoding='utf-8').read()
          == pc, 'write_new refuses an existing file and leaves it as it was')
    # 5 truncated download
    cfg, sky = world('trunc')
    net = FakeNet(sky, truncate_fetch={first(cfg, 2)})
    rc, d = go(cfg, net)
    rej = [f for f in os.listdir(os.path.join(d, 'parts'))
           if 'rejected' in f]
    t(rc == 0 and net.n_submit == 7 and net.n_fetch == 8 and len(rej) == 1,
      f'truncated part: set aside ({rej}), fetched again from the same job, '
      f'exit {rc}')
    # 6 missing star
    cfg, sky = world('miss')
    k = read_kept(cfg.p('data/A/' + KEPT))
    lost = int(k['source_id2'][4])          # star 2*pair[4] + 1
    del sky[lost]
    rc, d = go(cfg, FakeNet(sky))
    mc = io.open(os.path.join(d, 'missing.csv'), encoding='utf-8').read()
    ck = read_checks(d)
    t(rc == 0 and f',{lost},' in mc and len(mc.splitlines()) == 2
      and 'missing stars (no pipeline-3 row returned): 1 of 26' in ck,
      f'missing star: allowed, counted (1), listed in missing.csv; exit {rc}')
    # 7 aborted job, transport error at submit
    cfg, sky = world('abort')
    net = FakeNet(sky, abort_parts={first(cfg, 1)},
                  submit_fail_once={first(cfg, 5)})
    rc, d = go(cfg, net)
    jt = io.open(os.path.join(d, 'jobs.txt'), encoding='utf-8').read()
    t(rc == 0 and 'ABORTED' in jt and len(jt.splitlines()) == 8
      and 'submit_failed' in io.open(os.path.join(d, 'journal.jsonl'),
                                     encoding='utf-8').read(),
      f'aborted job asked again (8 jobs on record) and a failed submit '
      f'retried; exit {rc}')
    # 8 interrupted run, resumed (plus a damaged file on disk)
    cfg, sky = world('resume')
    net = FakeNet(sky, interrupt_on_poll=first(cfg, 3))
    try:
        go(cfg, net)
    except Interrupt:
        pass
    ds = [x for x in os.listdir(cfg.p('data')) if x.startswith('wx_pull_')]
    d = cfg.p('data/' + ds[0])
    jrn = read_journal(os.path.join(d, 'journal.jsonl'))
    sub3 = [e for e in jrn if e.get('event') == 'submitted'
            and e['part'] == 3]
    t(len(sub3) == 1 and not os.path.exists(
        os.path.join(d, 'parts', 'res_003.vot')) and not os.path.exists(
        os.path.join(d, 'pull.csv')),
      'interrupt: the job id of part 3 is on record, no download, no '
      'pull.csv')
    p1 = os.path.join(d, 'parts', 'res_001.vot')
    with open(p1, 'rb') as f:
        whole = f.read()
    with open(p1, 'wb') as f:               # damage inside the test world
        f.write(whole[:200])
    net2 = FakeNet(sky, jobs=net.jobs)       # the archive keeps the jobs
    rc, d2 = go(cfg, net2, resume=cfg.rel(d))
    jt = io.open(os.path.join(d, 'jobs.txt'), encoding='utf-8').read()
    t(rc == 0 and d2 == d and net2.n_submit == 3
      and sorted(net2.fetched) == [first(cfg, i) for i in (1, 3, 4, 5, 6)]
      and len(jt.splitlines()) == 7,
      f'resume: parts 0 and 2 kept, part 1 (damaged on disk) and part 3 '
      f'fetched from their recorded jobs, 3 new jobs; exit {rc}')
    sm = io.open(cfg.p(cfg.summary), encoding='utf-8').read()
    t('resumed' in sm, 'summary names the start and the resumed start')
    # 9 failures that must FAIL
    for name, hook, word in (
            ('forb', dict(extra_col=True), 'forbidden column'),
            ('wsid', dict(wrong_sid=1), 'returned source_id'),
            ('dup', dict(dup_star=1), 'every part asked and read')):
        cfg, sky = world(name)
        hook = {k: (first(cfg, 2) + 1 if v == 1 and k != 'extra_col' else v)
                for k, v in hook.items()}
        rc, d = go(cfg, FakeNet(sky, **hook))
        ck = read_checks(d)
        fl = [x for x in ck.splitlines() if x.startswith('FAIL')]
        t(rc == 1 and any(word in x for x in fl),
          f'{name}: exit {rc}; FAIL lines: '
          + '; '.join(x[6:70] for x in fl))
    cfg, sky = world('par')
    k = read_kept(cfg.p('data/A/' + KEPT))
    i0 = int(k['source_id1'][2])
    sky[i0]['parallax'] = repr(float(sky[i0]['parallax']) + 1e-6)
    rc, d = go(cfg, FakeNet(sky))
    ck = read_checks(d)
    t(rc == 1 and 'FAIL  parallax equals' in ck and '1 differ' in ck,
      f'parallax 1e-6 off for one star: exit {rc}, parallax check FAIL')
    cfg, sky = world('par2')                # 4e-10 is within the 1e-9 line
    sky[i0]['parallax'] = repr(float(sky[i0]['parallax']) + 4e-10)
    rc, d = go(cfg, FakeNet(sky))
    ck = read_checks(d)
    t(rc == 0 and 'PASS  parallax equals' in ck,
      f'parallax 4e-10 off for one star: within the line, exit {rc}')
    # 10 star list check against the earlier lists
    cfg, sky = world('lists')
    with io.open(cfg.p('data/B2/t3cp.csv'), 'a', encoding='utf-8',
                 newline='\n') as f:
        f.write('99999,1\n')
    try:
        star_list(cfg, [])
        t(False, 'a star list differing from the earlier lists refuses')
    except Refuse:
        t(True, 'a star list differing from the earlier lists refuses')
    nf = sum(1 for r in results if not r)
    print(f'selftest: {len(results)} checks, {nf} FAIL')
    return 1 if nf else 0


# ------------------------------------------------------------------ main
def main(argv):
    if not argv or argv[0] not in ('dry', 'selftest', 'go'):
        print(__doc__ or 'usage: dry | selftest [--tmp DIR] | go '
              '[--resume DIR]')
        print('usage: py -X utf8 calcs/dr4_wx_pull.py dry | selftest '
              '[--tmp DIR] | go [--resume DIR]')
        return 3
    cfg = Cfg(ROOT)
    try:
        if argv[0] == 'dry':
            return dry(cfg)
        if argv[0] == 'selftest':
            base = argv[2] if len(argv) > 2 and argv[1] == '--tmp' else None
            if base:
                os.makedirs(base, exist_ok=True)
            tmp = tempfile.mkdtemp(prefix='wx_selftest_', dir=base)
            try:
                return selftest(tmp)
            finally:
                shutil.rmtree(tmp)
        resume = argv[2] if len(argv) > 2 and argv[1] == '--resume' else None
        if len(argv) == 3 and argv[1] == '--rows':
            # only for a new directory, if parts of 3,000 rows meet the
            # anonymous 60 s limit; a resume keeps the plan's part size
            cfg.nrow = int(argv[2])
        elif len(argv) > 1 and not resume:
            print('go takes only --resume DIR or --rows N')
            return 3
        if resume:
            with io.open(os.path.join(cfg.p(resume), 'plan.json'),
                         encoding='utf-8') as f:
                cfg.nrow = json.load(f)['nrow']
        rc, _ = go(cfg, RealNet(), resume=resume)
        return rc
    except Refuse as ex:
        print(f'REFUSED: {ex}')
        return 3


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
