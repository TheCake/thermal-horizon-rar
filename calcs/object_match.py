"""object_match.py: the outside columns of the second round of the object table

Rules: OBJECT-TABLE.md, the dated additions "2026-12-12, second round" (items (a) to (f))
and "2026-12-12, second round, change of route" (items (c'), (d'), (e'), which replace
(c), (d), (e): HyperLEDA does not answer from outside its institute).
This script handles PROPERTIES only. From data/object_table.csv it takes the columns
kind, name, half, D, L36, Reff, M_V, d_mw, d_m31 and no other; it never touches a measure
of oddness, a rotation curve or a velocity dispersion.

Output, one row per object of data/object_table.csv, in its order:
    data/object_round2.csv   kind,name,pgc,ra_deg,dec_deg,theta_eff,log_e_env,B_minus_36,
                             B_minus_V,log_ssfr,delta_ms,nuv_minus_w1,log_w3_w1,theta1,theta5,
                             fuv_minus_b,peri_lmc,peri_nolmc,apo_lmc
    data/object_round2.txt   the short report (coverage by half, problems, checks)
A value that a source does not give stays empty. Nothing is filled in. B_minus_V is dropped
by the change of route: the column stays in the header and is always empty.

Sources:
(a) SPARC, through the table: theta_eff = 206.265 Reff[kpc] / D[Mpc], arcseconds.
(b) data/chae2021_table3.csv: log_e_env = log_eN_maxclust; key = the SPARC name, exactly.
(c') NED's name service, https://ned.ipac.caltech.edu/srs/ObjectLookup, one designation per
    request in the form NED documents for getting the aliases,
        POST  json={"name":{"v":"<designation>"},"aliases":{"v":true}}
    (the GET form with aliases=true answers without the list of aliases). A name counts as
    resolved if NED knows it as one object (ResultCode 3) with a position and the type G.
    ra_deg, dec_deg = Preferred.Position (degrees); pgc = the number of the alias
    "PGC nnnnnn" (an alias "LEDA nnnnnn" is not read as a PGC number). The designation of
    every SPARC name is fixed below (rule + dictionary) and written to
    data/ext_seed/ned/designations.csv before the first request.
(d') z0MGS (Leroy et al. 2019) at IRSA, TAP table z0mgsdr1index: by the PGC number, exactly;
    where NED gives no PGC number, the nearest z0MGS galaxy within 1 arcminute of the NED
    position. log_ssfr = logsfr - logmass; delta_ms = deltams;
    nuv_minus_w1 = -2.5 log10(flux_nuv/flux_wise1); log_w3_w1 = log10(flux_wise3/flux_wise1)
    (a band whose flag has_... is not 1 gives no value);
    M_B = absbtc + 5 log10(dist_mpc / D) with the SPARC D; M_3.6 = 3.24 - 2.5 log10(L36 * 1e9);
    B_minus_36 = M_B - M_3.6.
(e') data/karachentsev_ungc.csv: the nearest of its galaxies within 2 arcminutes of the NED
    position, kept if its Dist is between 0.6 and 1.6 times the SPARC D: theta1 = Ti1,
    theta5 = Ti5, fuv_minus_b = FUV - Bmag where l_FUV is blank (a limit is not a measurement).
(f) Pace, Erkal and Li 2022, Zenodo record 6533295 (summary_table.csv inside its archive):
    peri_lmc = pericenter, peri_nolmc = pericenter_noLMC, apo_lmc = apocenter (kpc, central
    values; -9 is the table's "no entry"). Match by position within 0.5 degree; the
    positions of our dwarfs are the columns key, ra, dec of the three Local Volume Database
    tables on disk (no other column of them is read). A dwarf without a position would be
    matched by name (lower case, punctuation removed, Roman numerals read as numbers).

Downloads are data only (csv, json, zipfile; nothing downloaded is executed), one request
at a time with a plain User-Agent and timeouts, no credentials, each source cached in its
own directory under data/ext_seed/. A second run makes no request: what NED did not answer
is remembered in data/ext_seed/ned (no_answer.json, unreachable.json) and is asked again
only with --retry-ned.

usage, from the repository root:
    py -I -X utf8 calcs/object_match.py [--retry-ned]
options for a dry run outside the repository (tests): --ned-dir DIR --out-dir DIR
"""
import argparse
import csv
import datetime
import hashlib
import html
import io
import json
import math
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, 'data')
EXT = os.path.join(DATA, 'ext_seed')
TABLE = os.path.join(DATA, 'object_table.csv')
ALLOWED = ('kind', 'name', 'half', 'D', 'L36', 'Reff', 'M_V', 'd_mw', 'd_m31')
CHAE = os.path.join(DATA, 'chae2021_table3.csv')
UNGC = os.path.join(DATA, 'karachentsev_ungc.csv')
LVDB = (os.path.join(EXT, 'lvdb', 'dwarf_mw.csv'),
        os.path.join(EXT, 'lvdb_field', 'dwarf_local_field.csv'),
        os.path.join(EXT, 'lvdb_m31', 'dwarf_m31.csv'))

OUT_COLS = ('kind', 'name', 'pgc', 'ra_deg', 'dec_deg', 'theta_eff', 'log_e_env', 'B_minus_36',
            'B_minus_V', 'log_ssfr', 'delta_ms', 'nuv_minus_w1', 'log_w3_w1', 'theta1', 'theta5',
            'fuv_minus_b', 'peri_lmc', 'peri_nolmc', 'apo_lmc')
NEW_COLS = OUT_COLS[2:]

UA = 'object_match.py (catalogue lookup for a research table; Python urllib)'
PAUSE = 1.0

# ---------------------------------------------------------------------------------------
# The designation of every SPARC name, fixed before any query (unchanged by the change of
# route). Rule: catalogue prefix, a space, the number as SPARC writes it
# (UGC00891 -> "UGC 00891"). Dictionary: every name that is not of the form prefix + number,
# and PGC51017.
# ---------------------------------------------------------------------------------------
RULE = re.compile(r'^([A-Z]+)(\d+)$')
EXPLICIT = {
    'F565-V2': 'LSBC F565-V02',
    'F568-3': 'LSBC F568-03',
    'F568-V1': 'LSBC F568-V01',
    'F571-8': 'LSBC F571-08',
    'F571-V1': 'LSBC F571-V01',
    'F574-1': 'LSBC F574-01',
    'F583-1': 'LSBC F583-01',
    'F583-4': 'LSBC F583-04',
    'D512-2': 'LSBC D512-02',
    'D564-8': 'LSBC D564-08',
    'D631-7': 'LSBC D631-07',
    'ESO079-G014': 'ESO 079-014',
    'ESO116-G012': 'ESO 116-012',
    'ESO444-G084': 'ESO 444-084',
    'ESO563-G021': 'ESO 563-021',
    'KK98-251': 'KK98 251',
    'CamB': 'Cam B',
    'PGC51017': 'PGC 51017',
}
CONTROL_LABEL, CONTROL_DESIGNATION, CONTROL_PGC = '_control_PGC51017', 'PGC 51017', 51017

NED_URL = 'https://ned.ipac.caltech.edu/srs/ObjectLookup'
NED_CODES = {0: 'not a name for NED', 1: 'ambiguous name', 2: 'name unknown to NED'}

IRSA_TAP = 'https://irsa.ipac.caltech.edu/TAP/sync'
Z0_TABLE = 'z0mgsdr1index'
Z0_COLS = ('pgc', 'pgc_name', 'ra', 'dec', 'has_nuv', 'has_wise1', 'has_wise3',
           'flux_nuv', 'flux_wise1', 'flux_wise3', 'logmass', 'logsfr', 'deltams',
           'absbtc', 'dist_mpc')
Z0_QUERY = 'SELECT %s FROM %s' % (', '.join(Z0_COLS), Z0_TABLE)

ZEN_API = 'https://zenodo.org/api/records/6533295'
PACE_DUMMY = -9.0

# Notes made by hand on the day of the run; printed under the report.
HAND_NOTES = (
    'By hand: NED\'s GET form with aliases=true returns no aliases; the script uses the POST '
    'form of NED\'s documentation (same service). First-run columns (theta_eff, log_e_env, orbits; same 37 '
    'dwarfs) are identical in the new table. Not done, author\'s call: a rule for a measured negative W3 '
    'flux; pgc for the four names above.',
)


def utcnow():
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')


def fnum(s):
    """A finite float, or None for an empty, null or non-finite entry."""
    s = (s or '').strip()
    if s == '' or s.lower() in ('nan', 'null', 'none', 'inf', '-inf', '+inf', '--'):
        return None
    try:
        v = float(s)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def fmt(v, nd=4):
    return '' if v is None else ('%.*f' % (nd, v))


def safe(label):
    return re.sub(r'[^A-Za-z0-9_.-]', '_', label)


def visible(body, n=220):
    """The first visible words of a page, with addresses of machines removed."""
    t = body.decode('utf-8', 'replace')
    i = t.lower().find('<body')
    t = t[i:] if i >= 0 else t
    t = re.sub(r'(?is)<(style|script).*?</\1>', ' ', t)
    t = re.sub(r'<[^>]+>', ' ', t)
    t = re.sub(r'\b\d{1,3}(?:\.\d{1,3}){3}\b', '[address]', t)
    return re.sub(r'\s+', ' ', html.unescape(t)).strip()[:n]


class Net:
    """One request at a time; counts what was asked."""

    def __init__(self):
        self.n = 0

    def get(self, url, timeout=120, data=None):
        self.n += 1
        req = urllib.request.Request(url, data=data, headers={'User-Agent': UA, 'Accept': '*/*'})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.status, r.geturl(), r.read()
        except urllib.error.HTTPError as e:
            try:
                body = e.read()
            except Exception:
                body = b''
            return e.code, e.geturl(), body
        except (urllib.error.URLError, OSError) as e:
            return None, url, repr(e).encode('utf-8', 'replace')

    def post(self, url, data, timeout=120):
        return self.get(url, timeout=timeout, data=data)


def save(path, data):
    tmp = path + '.part'
    with open(tmp, 'wb') as f:
        f.write(data)
    os.replace(tmp, path)


def sep_deg(ra1, de1, ra2, de2):
    """Angular separation in degrees (haversine)."""
    a1, d1, a2, d2 = (math.radians(x) for x in (ra1, de1, ra2, de2))
    h = math.sin((d2 - d1) / 2) ** 2 + math.cos(d1) * math.cos(d2) * math.sin((a2 - a1) / 2) ** 2
    return math.degrees(2 * math.asin(min(1.0, math.sqrt(h))))


# ------------------------------------------------------------------------- the objects --
def read_table(path):
    with open(path, encoding='utf-8', newline='') as f:
        rd = csv.reader(f)
        header = next(rd)
        idx = [(c, header.index(c)) for c in ALLOWED]
        return [{c: row[i].strip() for c, i in idx} for row in rd if row]


def designation(name):
    if name in EXPLICIT:
        return EXPLICIT[name], 'dictionary'
    m = RULE.match(name)
    if m:
        return m.group(1) + ' ' + m.group(2), 'rule'
    raise SystemExit('no designation for the SPARC name %r: add it to EXPLICIT before any query' % name)


# --------------------------------------------------------------------------- (b) Chae --
def load_chae(path):
    with open(path, encoding='utf-8', newline='') as f:
        lines = [l for l in f if not l.startswith('#')]
    return {r['galaxy'].strip(): fnum(r['log_eN_maxclust']) for r in csv.DictReader(lines)}


# --------------------------------------------------------------------------- (c') NED --
def ned_request(desig):
    return urllib.parse.urlencode(
        {'json': json.dumps({'name': {'v': desig}, 'aliases': {'v': True}},
                            separators=(',', ':'))}).encode('ascii')


def ned_read(text):
    """A NED answer as a dict, or None if the text is not one."""
    try:
        d = json.loads(text)
    except ValueError:
        return None
    return d if isinstance(d, dict) and 'ResultCode' in d else None


def alias_numbers(d, prefix):
    """The numbers of the aliases "<prefix> nnnnnn" of a NED answer (a set)."""
    out = set()
    for a in d.get('Aliases') or []:
        m = re.match(r'^%s\s+0*(\d+)$' % prefix, str(a).strip())
        if m:
            out.add(int(m.group(1)))
    return out


def ned(desig, cache_dir, retry, net):
    ans_dir = os.path.join(cache_dir, 'answers')
    os.makedirs(ans_dir, exist_ok=True)
    with open(os.path.join(cache_dir, 'designations.csv'), 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['sparc_name', 'designation', 'from'])
        for n, (d, src) in desig.items():
            w.writerow([n, d, src])
    flag = os.path.join(cache_dir, 'unreachable.json')
    lost_path = os.path.join(cache_dir, 'no_answer.json')
    lost = {}
    if os.path.exists(lost_path) and not retry:
        with open(lost_path, encoding='utf-8') as f:
            lost = json.load(f)
    closed = os.path.exists(flag) and not retry
    got, in_a_row = {}, 0
    for label, d in [(CONTROL_LABEL, CONTROL_DESIGNATION)] + [(n, v[0]) for n, v in desig.items()]:
        path = os.path.join(ans_dir, safe(label) + '.json')
        if os.path.exists(path):
            with open(path, encoding='utf-8') as f:
                got[label] = ned_read(f.read())
            continue
        if closed or label in lost:
            continue
        text, last = None, None
        for _ in range(2):
            status, final, body = net.post(NED_URL, ned_request(d))
            time.sleep(PAUSE)
            t = body.decode('utf-8', 'replace') if status == 200 else ''
            if ned_read(t) is not None:
                text = t
                break
            last = (status, final, body)
        if text is None:
            in_a_row += 1
            lost[label] = {'time': utcnow(), 'http_status': last[0]}
            if label == CONTROL_LABEL or in_a_row >= 3:
                closed = True
                with open(flag, 'w', encoding='utf-8') as f:
                    json.dump({'time': utcnow(), 'url': NED_URL, 'http_status': last[0],
                               'page_says': visible(last[2])}, f, indent=1, ensure_ascii=False)
            continue
        in_a_row = 0
        with open(path, 'w', encoding='utf-8', newline='') as f:
            f.write(text)
        got[label] = ned_read(text)
    if lost:
        with open(lost_path, 'w', encoding='utf-8') as f:
            json.dump(lost, f, indent=1)
    elif os.path.exists(lost_path):
        os.remove(lost_path)
    if retry and not closed and os.path.exists(flag):
        os.remove(flag)

    res, why, seen = {}, {}, {}
    for n in desig:
        d = got.get(n)
        if d is None:
            why[n] = 'no answer'
            continue
        pref = d.get('Preferred') or {}
        pos = pref.get('Position') or {}
        ra, dec = pos.get('RA'), pos.get('Dec')
        typ = (pref.get('ObjType') or {}).get('Value')
        pg, le = alias_numbers(d, 'PGC'), alias_numbers(d, 'LEDA')
        seen[n] = {'code': d.get('ResultCode'), 'interpreted': (d.get('Interpreted') or {}).get('Name', ''),
                   'preferred': pref.get('Name', ''), 'type': typ or '',
                   'ra': ra, 'dec': dec, 'pgc': sorted(pg), 'leda': sorted(le)}
        if d.get('ResultCode') != 3 or not all(isinstance(x, (int, float)) for x in (ra, dec)):
            why[n] = NED_CODES.get(d.get('ResultCode'), 'no single object with a position')
        elif typ != 'G':
            why[n] = 'not a galaxy (NED type %s)' % typ
        else:
            res[n] = {'ra': float(ra), 'dec': float(dec), 'pgc': min(pg) if len(pg) == 1 else None,
                      'pgc_all': pg, 'leda_all': le}
    names, clash = list(res), []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            same = res[a]['pgc'] is not None and res[a]['pgc'] == res[b]['pgc']
            s = sep_deg(res[a]['ra'], res[a]['dec'], res[b]['ra'], res[b]['dec']) * 3600
            if same or s <= 10.0:
                clash.append((a, b))
    for a, b in clash:
        for n, m in ((a, b), (b, a)):
            why[n] = 'same object as %s' % m
            res.pop(n, None)
    with open(os.path.join(cache_dir, 'resolved.csv'), 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['sparc_name', 'designation', 'used', 'result_code', 'ned_interpreted', 'ned_preferred',
                    'ned_type', 'ra_deg', 'dec_deg', 'pgc_aliases', 'leda_aliases'])
        for n, (d, _) in desig.items():
            s = seen.get(n)
            w.writerow([n, d, 'yes' if n in res else why.get(n, '')] + (
                [s['code'], s['interpreted'], s['preferred'], s['type'], s['ra'], s['dec'],
                 ' '.join(map(str, s['pgc'])), ' '.join(map(str, s['leda']))] if s else [''] * 8))
    ctrl = got.get(CONTROL_LABEL)
    if ctrl is None:
        control = 'PGC51017 NOT ANSWERED'
    elif alias_numbers(ctrl, 'PGC') == {CONTROL_PGC}:
        control = 'PGC51017 gives 51017'
    else:
        control = 'PGC51017 FAILS to give 51017'
    state = None
    if os.path.exists(flag):
        with open(flag, encoding='utf-8') as f:
            state = json.load(f)
    return res, why, {'control': control, 'unreachable': state, 'clash': clash,
                      'types': sorted({s['type'] for s in seen.values()}),
                      'many_pgc': [n for n, r in res.items() if len(r['pgc_all']) > 1],
                      'no_pgc': [n for n, r in res.items() if not r['pgc_all']],
                      'leda_adds': [n for n, r in res.items() if r['leda_all'] - r['pgc_all']]}


# ------------------------------------------------------------------------- (d') z0MGS --
def z0mgs(cache_dir, net):
    os.makedirs(cache_dir, exist_ok=True)
    path = os.path.join(cache_dir, Z0_TABLE + '_columns.csv')
    fresh = False
    if os.path.exists(path):
        with open(path, encoding='utf-8', newline='') as f:
            fresh = set(Z0_COLS) <= set(next(csv.reader(f)))
    if not fresh:   # no cache, or a cache from before the change of route (two columns short)
        url = IRSA_TAP + '?' + urllib.parse.urlencode(
            {'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'CSV', 'QUERY': Z0_QUERY})
        status, final, body = net.get(url, timeout=300)
        if status != 200 or not body[:200].decode('utf-8', 'replace').lower().startswith('pgc,'):
            return None, None, 'IRSA did not give the table (HTTP %s)' % status
        save(path, body)
        with open(os.path.join(cache_dir, 'request.json'), 'w', encoding='utf-8') as f:
            json.dump({'time': utcnow(), 'service': IRSA_TAP, 'query': Z0_QUERY, 'bytes': len(body),
                       'sha256': hashlib.sha256(body).hexdigest()}, f, indent=1)
    with open(path, encoding='utf-8', newline='') as f:
        rows = list(csv.DictReader(f))
    table, dups, where = {}, 0, []
    for r in rows:
        p = int(r['pgc'])
        dups += p in table
        table[p] = r
        a, d = fnum(r['ra']), fnum(r['dec'])
        if a is not None and d is not None:
            where.append((a, d, r))
    return table, where, 'z0MGS: %d rows, PGC %s' % (len(rows), 'unique' if dups == 0 else 'NOT unique (%d)' % dups)


def z0_nearest(ra, dec, where, limit=1.0 / 60.0):
    """The nearest z0MGS row within the limit (degrees) and its distance, or (None, None)."""
    best = None
    for a, d, r in where:
        if abs(d - dec) > limit:
            continue
        s = sep_deg(ra, dec, a, d)
        if best is None or s < best[0]:
            best = (s, r)
    return (best[1], best[0]) if best is not None and best[0] <= limit else (None, None)


def z0_values(r, d_sparc, l36, odd):
    out = {}
    m, s, d = fnum(r['logmass']), fnum(r['logsfr']), fnum(r['deltams'])
    if m is not None and s is not None:
        out['log_ssfr'] = s - m
    if d is not None:
        out['delta_ms'] = d
    f1 = fnum(r['flux_wise1']) if r['has_wise1'].strip() == '1' else None
    for col, band, flag in (('nuv_minus_w1', 'flux_nuv', 'has_nuv'), ('log_w3_w1', 'flux_wise3', 'has_wise3')):
        fb = fnum(r[band]) if r[flag].strip() == '1' else None
        if fb is None or f1 is None:
            continue
        if fb <= 0 or f1 <= 0:
            odd.append(col)
            continue
        out[col] = -2.5 * math.log10(fb / f1) if col == 'nuv_minus_w1' else math.log10(fb / f1)
    ab, dz = fnum(r['absbtc']), fnum(r['dist_mpc'])
    if None not in (ab, dz, d_sparc, l36) and dz > 0 and d_sparc > 0 and l36 > 0:
        out['B_minus_36'] = (ab + 5 * math.log10(dz / d_sparc)) - (3.24 - 2.5 * math.log10(l36 * 1e9))
    return out


# -------------------------------------------------------------------------- (e') UNGC --
def load_ungc(path):
    with open(path, encoding='utf-8', newline='') as f:
        rows = list(csv.DictReader(f))
    out = []
    for r in rows:
        a, d = fnum(r['RAJ2000']), fnum(r['DEJ2000'])
        if a is not None and d is not None:
            out.append((a, d, r))
    ra_max = max(a for a, _, _ in out)
    if not (ra_max > 24.0 and all(0 <= a < 360 and -90 <= d <= 90 for a, d, _ in out)):
        raise SystemExit('the positions of %s are not in degrees' % path)
    return out


def ungc_match(ra, dec, dist, cat):
    """The nearest catalogue galaxy within 2 arcminutes, kept if its distance fits; else None."""
    s, r = min(((sep_deg(ra, dec, a, d), r) for a, d, r in cat), key=lambda x: x[0])
    if s > 2.0 / 60.0:
        return None, None
    du = fnum(r['Dist'])
    if du is None or not (0.6 * dist <= du <= 1.6 * dist):
        return None, s
    return r, s


def ungc_values(r):
    out = {}
    t1, t5, fuv, b = fnum(r['Ti1']), fnum(r['Ti5']), fnum(r['FUV']), fnum(r['Bmag'])
    if t1 is not None:
        out['theta1'] = t1
    if t5 is not None:
        out['theta5'] = t5
    if r['l_FUV'].strip() == '' and fuv is not None and b is not None:
        out['fuv_minus_b'] = fuv - b
    return out


# --------------------------------------------------------------------------- (f) Pace --
def pace(cache_dir, net):
    os.makedirs(cache_dir, exist_ok=True)
    rec_path = os.path.join(cache_dir, 'record_6533295.json')
    if not os.path.exists(rec_path):
        status, final, body = net.get(ZEN_API)
        time.sleep(PAUSE)
        try:
            json.loads(body.decode('utf-8'))
        except ValueError:
            status = None
        if status != 200:
            return None, 'Zenodo did not give the record'
        save(rec_path, body)
    with open(rec_path, encoding='utf-8') as f:
        rec = json.load(f)
    zips = [x for x in rec.get('files', []) if x.get('key', '').lower().endswith('.zip')]
    if len(zips) != 1:
        return None, 'the Zenodo record does not hold exactly one archive'
    zpath = os.path.join(cache_dir, safe(os.path.basename(zips[0]['key'])))
    if not os.path.exists(zpath):
        url = zips[0]['links']['self']
        if not url.startswith('https://zenodo.org/'):
            return None, 'unexpected address of the archive'
        status, final, body = net.get(url, timeout=900)
        if status != 200:
            return None, 'Zenodo did not give the archive (HTTP %s)' % status
        save(zpath, body)
    with open(zpath, 'rb') as f:
        md5 = hashlib.md5(f.read()).hexdigest()
    md5_ok = md5 == zips[0].get('checksum', '').split(':')[-1]
    with zipfile.ZipFile(zpath) as z:
        mem = [i for i in z.infolist() if i.filename.lower().endswith('summary_table.csv')]
        if len(mem) != 1 or mem[0].file_size > 50e6:
            return None, 'no single summary_table.csv in the archive'
        text = z.read(mem[0]).decode('utf-8')
    rows = list(csv.DictReader(io.StringIO(text)))
    info = 'Zenodo version %s, md5 %s' % (rec.get('id'), 'agrees' if md5_ok else 'DISAGREES')
    return rows, info


def dwarf_positions():
    pos = {}
    for p in LVDB:
        with open(p, encoding='utf-8', newline='') as f:
            rd = csv.reader(f)
            h = next(rd)
            ik, ia, idc = h.index('key'), h.index('ra'), h.index('dec')
            for row in rd:
                if not row or row[ik].strip() in pos:
                    continue
                a, d = fnum(row[ia]), fnum(row[idc])
                if a is not None and d is not None:
                    pos[row[ik].strip()] = (a, d)
    return pos


def _roman(n):
    out = ''
    for v, s in ((10, 'x'), (9, 'ix'), (5, 'v'), (4, 'iv'), (1, 'i')):
        while n >= v:
            out, n = out + s, n - v
    return out


ROMAN = {_roman(n): n for n in range(1, 40)}


def norm_name(s):
    out = []
    for i, t in enumerate(t for t in re.split(r'[^a-z0-9]+', s.lower()) if t):
        if i > 0 and t in ROMAN:
            t = str(ROMAN[t])
        elif t.isdigit():
            t = str(int(t))
        out.append(t)
    return ''.join(out)


def pace_value(r, col, bad):
    v = fnum(r[col])
    if v is None or v == PACE_DUMMY:
        return None
    if v <= 0:
        bad.append((r['key'], col))
        return None
    return v


# ------------------------------------------------------------------------------- main --
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--retry-ned', action='store_true')
    ap.add_argument('--ned-dir', default=os.path.join(EXT, 'ned'))
    ap.add_argument('--out-dir', default=DATA)
    args = ap.parse_args()
    stamp = utcnow()
    net = Net()

    objs = read_table(TABLE)
    disks = [o for o in objs if o['kind'] == 'disk']
    dwarfs = [o for o in objs if o['kind'] == 'dwarf']
    if len(objs) != len(disks) + len(dwarfs) or len({(o['kind'], o['name']) for o in objs}) != len(objs):
        raise SystemExit('the object table has an unknown kind or a repeated name')
    desig = {o['name']: designation(o['name']) for o in disks}   # complete before any request
    out = {(o['kind'], o['name']): dict.fromkeys(NEW_COLS, '') for o in objs}
    checks, problems = [], []

    # (a)
    for o in disks:
        re_, d = fnum(o['Reff']), fnum(o['D'])
        if re_ is not None and d is not None and re_ > 0 and d > 0:
            out[('disk', o['name'])]['theta_eff'] = fmt(206.265 * re_ / d)
    # (b)
    chae = load_chae(CHAE)
    for o in disks:
        out[('disk', o['name'])]['log_e_env'] = fmt(chae.get(o['name']), 3)

    # (c')
    nd, why, ninfo = ned(desig, args.ned_dir, args.retry_ned, net)
    for o in disks:
        r = nd.get(o['name'])
        if r is None:
            continue
        row = out[('disk', o['name'])]
        row['pgc'] = '' if r['pgc'] is None else str(r['pgc'])
        row['ra_deg'], row['dec_deg'] = fmt(r['ra'], 5), fmt(r['dec'], 5)
    checks.append(ninfo['control'])
    checks.append('no two names share an object' if not ninfo['clash'] else
                  'NAMES SHARING AN OBJECT, left unmatched: ' + ', '.join('%s=%s' % c for c in ninfo['clash']))
    checks.append('LEDA aliases add no number' if not ninfo['leda_adds'] else
                  'LEDA aliases not read as PGC numbers: ' + ' '.join(ninfo['leda_adds']))
    if ninfo['unreachable']:
        problems.append('NED stopped answering (%s, HTTP %s)'
                        % (ninfo['unreachable']['time'], ninfo['unreachable']['http_status']))
    nline = 'NED resolved %d of %d SPARC names (type %s)' % (len(nd), len(disks), ' '.join(ninfo['types']))
    if ninfo['many_pgc'] or ninfo['no_pgc']:
        nline += '; pgc left empty where NED gives two PGC aliases (%s) or none (%s)' % (
            ' '.join(ninfo['many_pgc']) or 'no case', ' '.join(ninfo['no_pgc']) or 'no case')

    # (d')
    z0, zwhere, zinfo = z0mgs(os.path.join(EXT, 'z0mgs'), net)
    zline = ''
    if z0 is None:
        problems.append(zinfo)
    else:
        odd, offs, absent, near, by_pos, alias_n, alias_ok, ratio = [], [], [], [], [], 0, 0, []
        for o in disks:
            r = nd.get(o['name'])
            if r is None:
                continue
            if r['pgc'] is not None:
                z = z0.get(r['pgc'])
                if z is None:
                    absent.append(o['name'])
                    near += [o['name']] if z0_nearest(r['ra'], r['dec'], zwhere)[0] is not None else []
                    continue
                offs.append((sep_deg(r['ra'], r['dec'], float(z['ra']), float(z['dec'])) * 3600, o['name']))
            else:
                z, s = z0_nearest(r['ra'], r['dec'], zwhere)
                if z is None:
                    continue
                by_pos.append(o['name'])
                if r['pgc_all']:
                    alias_n += 1
                    alias_ok += int(z['pgc']) in r['pgc_all']
            dz, ds = fnum(z['dist_mpc']), fnum(o['D'])
            if dz is not None and ds is not None and ds > 0:
                ratio.append(dz / ds)
            for k, v in z0_values(z, ds, fnum(o['L36']), odd).items():
                out[('disk', o['name'])][k] = fmt(v)
        zline = ('z0MGS matches: %d by PGC number, %d by position (%s); %d PGC numbers absent from z0MGS.'
                 % (len(offs), len(by_pos), ' '.join(by_pos) or 'none', len(absent)))
        wide = [n for s, n in offs if s > 60.0]
        checks.append('%s; z0MGS and NED positions of the PGC matches agree within %.0f arcsec (%s)%s'
                      % ((zinfo,) + (max(offs) if offs else (0, 'none'))
                         + (', BEYOND 1 arcminute: ' + ' '.join(wide) if wide else '',)))
        if alias_n:
            checks.append("position matches: z0MGS number among NED's PGC aliases in %d of %d"
                          % (alias_ok, alias_n))
        checks.append('no absent PGC number has a z0MGS galaxy within 1 arcminute' if not near else
                      'absent PGC numbers with a z0MGS galaxy within 1 arcminute: ' + ' '.join(near))
        if ratio:
            checks.append('z0MGS distance over SPARC distance %.2f..%.2f' % (min(ratio), max(ratio)))
        if odd:
            problems.append('measured fluxes not positive, no logarithm, left empty: '
                            + ', '.join('%s %d' % (c, odd.count(c)) for c in sorted(set(odd))))

    # (e')
    cat = load_ungc(UNGC)
    seps, far = [], []
    for o in disks:
        r, d = nd.get(o['name']), fnum(o['D'])
        if r is None or d is None:
            continue
        u, s = ungc_match(r['ra'], r['dec'], d, cat)
        if u is None:
            far += [o['name']] if s is not None else []
            continue
        seps.append(s * 3600)
        for k, v in ungc_values(u).items():
            out[('disk', o['name'])][k] = fmt(v, 2)
    uline = 'UNGC matches: %d%s.' % (len(seps), '; dropped by the distance rule: ' + ' '.join(far) if far else '')
    if seps:
        checks.append('NED and UNGC positions agree within %.0f arcsec (median %.0f)'
                      % (max(seps), sorted(seps)[len(seps) // 2]))

    # (f)
    prow, pinfo = pace(os.path.join(EXT, 'pace2022'), net)
    with_orbit = []
    if prow is None:
        problems.append(pinfo)
    else:
        pos, bad, seps, used, by_name, disagree, noentry = dwarf_positions(), [], [], {}, [], [], []
        pcat = [(fnum(r['ra']), fnum(r['dec']), r) for r in prow]
        pnames = {norm_name(r['key']): r for r in prow}
        for o in dwarfs:
            k = o['name']
            m = None
            if k in pos:
                s, r = min(((sep_deg(pos[k][0], pos[k][1], a, d), r) for a, d, r in pcat if a is not None
                            and d is not None), key=lambda x: x[0])
                if s <= 0.5:
                    m = r
                    seps.append((s * 3600, k))
                    if norm_name(r['key']) != norm_name(k):
                        disagree.append('%s~%s' % (k, r['key']))
                elif norm_name(k) in pnames:
                    disagree.append('%s (name only, %.2f deg)' % (k, s))
            elif norm_name(k) in pnames:
                m = pnames[norm_name(k)]
                by_name.append(k)
            if m is None:
                continue
            used.setdefault(m['key'], []).append(k)
            vals = [pace_value(m, c, bad) for c in ('pericenter', 'pericenter_noLMC', 'apocenter')]
            row = out[('dwarf', k)]
            row['peri_lmc'], row['peri_nolmc'], row['apo_lmc'] = (fmt(v, 2) for v in vals)
            (with_orbit if any(v is not None for v in vals) else noentry).append(k)
        twice = [k for k, v in used.items() if len(v) > 1]
        checks.append('orbits%s: %d dwarfs matched%s, names %s, %d with an orbit'
                      % ('' if pinfo.endswith('md5 agrees') else ' (' + pinfo + ')', len(seps),
                         ', %d by name' % len(by_name) if by_name else '',
                         'agree' if not disagree else 'DISAGREE: ' + ', '.join(disagree), len(with_orbit)))
        if twice:
            problems.append('one orbit row taken by two dwarfs: ' + ', '.join(twice))
        if bad:
            problems.append('non-positive orbit entries left empty: %s' % bad)

    # ---- write the table
    os.makedirs(args.out_dir, exist_ok=True)
    with open(os.path.join(args.out_dir, 'object_round2.csv'), 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(OUT_COLS)
        for o in objs:
            w.writerow([o['kind'], o['name']] + [out[(o['kind'], o['name'])][c] for c in NEW_COLS])

    # ---- the report
    half = {(o['kind'], o['name']): o['half'] for o in objs}
    groups, ranges = {}, []
    for c in NEW_COLS:
        have = [k for k in out if out[k][c] != '']
        n1, n2 = sum(half[k] == 'first' for k in have), sum(half[k] == 'locked' for k in have)
        if len(have) != n1 + n2:
            raise SystemExit('an object is in neither half')
        groups.setdefault((n1, n2), []).append(c)
        if have and c not in ('pgc', 'ra_deg', 'dec_deg', 'theta_eff', 'log_e_env', 'peri_lmc', 'peri_nolmc',
                              'apo_lmc'):
            v = [float(out[k][c]) for k in have]
            ranges.append('%s %.4g..%.4g' % (c, min(v), max(v)))
    L = ['object_round2, run %s; %d objects (%d disks, %d dwarfs); requests this run: %d.'
         % (stamp, len(objs), len(disks), len(dwarfs), net.n),
         'Carrying a value, first/locked half: '
         + '; '.join('%s %d/%d' % (', '.join(cs), n1, n2) for (n1, n2), cs in groups.items()) + '.']
    reasons = {}
    for n, w in why.items():
        reasons.setdefault(w, []).append(n)
    L.append(nline + ('; none unresolved.' if not why else '; not resolved (%d): %s.' % (len(why), '; '.join(
        '%s: %s' % (w, ' '.join(ns) if len(ns) <= 25 else '%d names' % len(ns)) for w, ns in reasons.items()))))
    L.append((zline + ' ' + uline).strip())
    if problems:
        L.append('Problems: ' + '; '.join(problems) + '.')
    L.append('Checks: ' + '; '.join(checks) + '.')
    L.append('Ranges of the new columns: ' + ('; '.join(ranges) if ranges else 'none') + '.')
    L.append('Names differing from the spec: z0mgsdr1index in lower case (flux_wise1, flux_wise3, has_nuv, '
             'has_wise1, has_wise3, absbtc, dist_mpc); Pace pericenter, pericenter_noLMC, apocenter.')
    L.extend(HAND_NOTES)
    text = '\n'.join(L) + '\n'
    with open(os.path.join(args.out_dir, 'object_round2.txt'), 'w', encoding='utf-8', newline='\n') as f:
        f.write(text)
    print(text)
    print('words: %d' % len(text.split()))


if __name__ == '__main__':
    main()
