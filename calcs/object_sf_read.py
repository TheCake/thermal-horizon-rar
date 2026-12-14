"""object_sf_read.py: could gas that forms stars at the ordinary rate be the extra disk mass that the gas-dominated
disks of 66 to 163 km/s ask for? Section S of the dated addition of 2026-12-14 to OBJECT-TABLE.md, where the line
is fixed before this script was written.

galaxies: first half of the object table, gas_dominated = 1, 66.2 < V <= 163 km/s, own disk factor 10**own0 > 2
(data/object_own.csv); of these, the ones with a star formation rate in the table (log_ssfr not empty)

the ratio: r = extra / (SFR x TAU), with
    extra = (factor - 1) x 0.5 x L[3.6]            the extra disk mass, as in calcs/paper2_sec8_co.py
                                                   (factor = 10**own0, the line's; 10**own1 beside it)
    SFR   = 10**logsfr x (D / dist_mpc)**2         z0MGS (Leroy et al. 2019, ApJS 244, 24) moved to the table's
                                                   distance D
    TAU   = 2.0e9 yr                               the line's molecular depletion time; 1.9e9 yr beside it
the line: r >= 10 in at least 5 of the 6: such gas cannot be the mass; r <= 3 in at least 5 of the 6: it could;
otherwise undecided

sources
    TAU: Bigiel et al. 2008 (AJ 136, 2846; arXiv:0810.2541), abstract: "The average molecular gas depletion time is
    ~2*10^9 yrs."; Leroy et al. 2008 (AJ 136, 2782; arXiv:0810.2556), abstract: "equivalent to an H2 depletion time
    of 1.9x10^9 yr" (both sentences seen in the arXiv listing on 2026-12-14)
    the rate: the z0MGS index table at IRSA (z0mgsdr1index) as cached by calcs/object_match.py on 2026-12-12 in
    data/ext_seed/z0mgs/ (columns logsfr, logmass, dist_mpc), matched as that script matches: by the PGC number NED
    gives (data/object_round2.csv, column pgc), exactly; where NED gives none, the nearest z0MGS galaxy within
    1 arcminute of the NED position
    beside it, for the doubts only (no number of the line rests on it): which tracer each rate rests on, its
    uncertainty and the flags, asked of IRSA for the PGC numbers of the gas-dominated first-half askers only and
    kept in the directory of the fifth argument with the request; a second run makes no request

first half of the object table only: rows of the locked half are dropped when the tables are loaded, and of the
z0MGS cache only the rows matched to first-half disks of the band are kept

usage, from the repository root:
    py -I -X utf8 calcs/object_sf_read.py data/object_table.csv data/object_own.csv data/object_round2.csv data/ext_seed/z0mgs data/ext_seed/z0mgs_sfr data/object_sf_read.txt
"""
import csv
import datetime
import hashlib
import json
import math
import os
import statistics
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

TAU, TAU_BESIDE = 2.0e9, 1.9e9              # yr: the line's value, and Leroy et al. 2008 beside it
ML = 0.5                                    # the catalogue's mass-to-light ratio at 3.6 micron
V_LO, V_HI = 66.2, 163.0                    # km/s, the band
ASK = 2.0                                   # an own disk factor above this asks
N_PLAN = 6                                  # askers with a rate, as counted in the plan
NEAR = 1.0/60.0                             # degrees, the position match of object_match.py
IRSA_TAP = 'https://irsa.ipac.caltech.edu/TAP/sync'
UA = 'object_sf_read.py (catalogue lookup for a research table; Python urllib)'
SUP_COLS = ('pgc', 'logsfr', 'e_logsfr', 'method_sfr', 'logmass', 'dist_mpc', 'e_dist_dex', 'complete_sample',
            'has_fuv', 'has_nuv', 'has_wise3', 'has_wise4',
            'flux_fuv', 'std_flux_fuv', 'flux_nuv', 'std_flux_nuv',
            'flux_wise3', 'std_flux_wise3', 'flux_wise4', 'std_flux_wise4',
            'star_flag_fuv', 'star_flag_nuv', 'star_flag_wise3', 'star_flag_wise4',
            'sat_effects_fuv', 'sat_effects_nuv', 'sat_effects_wise3', 'sat_effects_wise4',
            'galaxy_overlap_flag')
COL_QUERY = "SELECT column_name, unit, description FROM TAP_SCHEMA.columns WHERE table_name = 'z0mgsdr1index'"


def fnum(s):
    """A finite float, or None for an empty, null or non-finite entry (as in object_match.py)."""
    s = (s or '').strip()
    if s == '' or s.lower() in ('nan', 'null', 'none', 'inf', '-inf', '+inf', '--'):
        return None
    try:
        v = float(s)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def sep_deg(ra1, de1, ra2, de2):
    """Angular separation in degrees (haversine; as in object_match.py)."""
    a1, d1, a2, d2 = (math.radians(x) for x in (ra1, de1, ra2, de2))
    h = math.sin((d2 - d1)/2)**2 + math.cos(d1)*math.cos(d2)*math.sin((a2 - a1)/2)**2
    return math.degrees(2*math.asin(min(1.0, math.sqrt(h))))


def utcnow():
    return datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')


def tap(query):
    url = IRSA_TAP + '?' + urllib.parse.urlencode({'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'CSV', 'QUERY': query})
    req = urllib.request.Request(url, headers={'User-Agent': UA, 'Accept': '*/*'})
    with urllib.request.urlopen(req, timeout=300) as r:
        return r.status, r.read()


def supplement(dirpath, pgcs):
    """The tracer, the uncertainty and the flags of the rates, for the given PGC numbers only; cached with the request."""
    query = 'SELECT %s FROM z0mgsdr1index WHERE pgc IN (%s)' % (', '.join(SUP_COLS), ', '.join(str(p) for p in sorted(pgcs)))
    rows_path, req_path = os.path.join(dirpath, 'rows.csv'), os.path.join(dirpath, 'request.json')
    if os.path.exists(req_path):
        with open(req_path, encoding='utf-8') as f:
            log = json.load(f)
        if log['rows']['query'] != query:
            return None, None, 'the kept request is for other PGC numbers: not read, not asked again'
    else:
        os.makedirs(dirpath, exist_ok=True)
        if os.listdir(dirpath):
            return None, None, 'the directory is not empty and holds no request: nothing asked'
        log = {}
        try:
            for key, q, name, head in (('rows', query, 'rows.csv', 'pgc,'), ('columns', COL_QUERY, 'columns.csv', 'column_name,')):
                status, body = tap(q)
                if status != 200 or not body[:200].decode('utf-8', 'replace').lower().startswith(head):
                    return None, None, 'IRSA did not give the %s (HTTP %s)' % (key, status)
                with open(os.path.join(dirpath, name), 'wb') as f:
                    f.write(body)
                log[key] = {'time': utcnow(), 'service': IRSA_TAP, 'query': q, 'http_status': status, 'file': name,
                            'bytes': len(body), 'sha256': hashlib.sha256(body).hexdigest()}
                time.sleep(1.0)
        except (urllib.error.URLError, OSError) as e:
            return None, None, 'IRSA not reached (%s)' % type(e).__name__
        with open(req_path, 'w', encoding='utf-8') as f:
            json.dump(log, f, indent=1)
    with open(rows_path, 'rb') as f:
        body = f.read()
    assert hashlib.sha256(body).hexdigest() == log['rows']['sha256']
    rows = {int(x['pgc']): x for x in csv.DictReader(body.decode('utf-8').splitlines())}
    assert set(rows) <= set(pgcs)                               # nothing but what was asked for
    return rows, log, 'asked %s, %d bytes, %d rows for %d PGC numbers' % (log['rows']['time'], log['rows']['bytes'], len(rows), len(pgcs))


def read_line(rs):
    n = len(rs)
    need = 5 if n == N_PLAN else max(n - 1, 1)
    hi, lo = sum(r >= 10.0 for r in rs), sum(r <= 3.0 for r in rs)
    verdict = 'such gas cannot be the mass' if hi >= need else ('it could' if lo >= need else 'undecided')
    return need, hi, lo, verdict


# ------------------------------------------------------------------- the tables, first half only --
with open(sys.argv[1], encoding='utf-8', newline='') as f:
    tab = {x['name']: x for x in csv.DictReader(f) if x['kind'] == 'disk' and x['half'] == 'first'}
with open(sys.argv[2], encoding='utf-8', newline='') as f:
    own = {x['name']: x for x in csv.DictReader(f) if x['name'] in tab}
with open(sys.argv[3], encoding='utf-8', newline='') as f:
    r2 = {x['name']: x for x in csv.DictReader(f) if x['kind'] == 'disk' and x['name'] in tab}

band = sorted(n for n, t in tab.items() if V_LO < float(t['V']) <= V_HI)
for n in band:
    assert tab[n]['half'] == 'first' and own[n]['half'] == 'first', n
    assert float(own[n]['gas_dominated']) == float(tab[n]['gas_dominated']) and float(tab[n]['gas_dominated']) in (0.0, 1.0), n
    assert abs(float(own[n]['V']) - float(tab[n]['V'])) < 1e-6, n
gasdom = {n: float(tab[n]['gas_dominated']) == 1.0 for n in band}
fac0 = {n: (None if fnum(own[n]['own0']) is None else 10.0**float(own[n]['own0'])) for n in band}
no_factor = [n for n in band if fac0[n] is None]
asks = {n: fac0[n] is not None and fac0[n] > ASK for n in band}
askers = [n for n in band if gasdom[n] and asks[n]]
assert len(askers) == 9, len(askers)

# ---------------------------------------------- the z0MGS cache, only rows matched to the band --
cache_dir = sys.argv[4]
cache_path = os.path.join(cache_dir, 'z0mgsdr1index_columns.csv')
with open(os.path.join(cache_dir, 'request.json'), encoding='utf-8') as f:
    creq = json.load(f)
with open(cache_path, 'rb') as f:
    cache_sha = hashlib.sha256(f.read()).hexdigest()
want_pgc, want_pos = {}, {}
for n in band:
    r = r2.get(n)
    if r is None or fnum(r['ra_deg']) is None or fnum(r['dec_deg']) is None:
        continue
    if r['pgc'].strip():
        want_pgc[int(float(r['pgc']))] = n
    else:
        want_pos[n] = (float(r['ra_deg']), float(r['dec_deg']))
by_pgc, by_pos, n_cache = {}, {}, 0
with open(cache_path, encoding='utf-8', newline='') as f:
    for x in csv.DictReader(f):
        n_cache += 1
        p = int(x['pgc'])
        if p in want_pgc:
            assert want_pgc[p] not in by_pgc                    # the PGC number is unique in the cache
            by_pgc[want_pgc[p]] = x
        a, d = fnum(x['ra']), fnum(x['dec'])
        if a is None or d is None:
            continue
        for n, (ra, de) in want_pos.items():
            if abs(d - de) <= NEAR:
                s = sep_deg(ra, de, a, d)
                if s <= NEAR and (n not in by_pos or s < by_pos[n][0]):
                    by_pos[n] = (s, x)

z0, how = {}, {}
for n in band:
    r = r2.get(n)
    if r is None or fnum(r['ra_deg']) is None:
        how[n] = 'not resolved by NED'
    elif r['pgc'].strip():
        if n in by_pgc:
            z0[n], how[n] = by_pgc[n], 'PGC %d' % int(float(r['pgc']))
        else:
            how[n] = 'PGC %d is not in z0MGS' % int(float(r['pgc']))
    elif n in by_pos:
        z0[n], how[n] = by_pos[n][1], 'position (no PGC number from NED; z0MGS PGC %s at %.0f arcsec)' % (by_pos[n][1]['pgc'], by_pos[n][0]*3600.0)
    else:
        how[n] = 'no PGC number from NED and no z0MGS galaxy within 1 arcminute'


def rate(n):
    """log SFR of z0MGS, its distance, and the rate at the table's distance; None without one."""
    z = z0.get(n)
    if z is None or fnum(z['logsfr']) is None or fnum(z['dist_mpc']) is None:
        return None
    ls, dz = float(z['logsfr']), float(z['dist_mpc'])
    return ls, dz, 10.0**ls*(float(tab[n]['D'])/dz)**2


in_table = {n: fnum(tab[n]['log_ssfr']) is not None for n in band}
odd = [n for n in band if in_table[n] != (rate(n) is not None and fnum(z0[n]['logmass']) is not None)]
with_rate = [n for n in askers if in_table[n]]
for n in with_rate:
    assert rate(n) is not None, n                               # the cache gives the rate the table's column was made of
beside_only = [n for n in askers if not in_table[n] and rate(n) is not None]

sup, slog, sup_text = supplement(sys.argv[5], [int(z0[n]['pgc']) for n in askers if n in z0])

# ------------------------------------------------------------------------------- the output --
L = ['object_sf_read.py: could gas forming stars at the ordinary rate be the extra disk mass? (OBJECT-TABLE.md, addition of 2026-12-14, section S)',
     'first half only. Band %.1f < V <= %.0f km/s: %d first-half disks, %d gas-dominated (%d ask: own0 factor > %.0f), %d star-dominated (%d ask)%s.'
     % (V_LO, V_HI, len(band), sum(gasdom.values()), len(askers), ASK, len(band) - sum(gasdom.values()),
        sum(asks[n] and not gasdom[n] for n in band), '; no own factor: %d' % len(no_factor) if no_factor else ''),
     'r = extra / (SFR x TAU); extra = (factor - 1) x %.1f x L[3.6]; SFR = z0MGS rate moved to the table\'s distance; TAU = %.1e yr (the line\'s; %.1e yr beside it).'
     % (ML, TAU, TAU_BESIDE),
     'z0MGS cache: %s, %d rows, asked %s; SHA-256 %s the one kept with the request. Kept in memory: %d rows, all matched to first-half disks of the band.'
     % (cache_path.replace(os.sep, '/'), n_cache, creq['time'], 'equals' if cache_sha == creq['sha256'] else 'DIFFERS FROM', len(z0)),
     'Tracer, uncertainty and flags (beside; no number of the line rests on them): %s.' % sup_text,
     '',
     'The gas-dominated askers with a rate in the table: %d of %d%s.'
     % (len(with_rate), len(askers), '' if len(with_rate) == N_PLAN else ' (THE PLAN COUNTED %d: A DEPARTURE)' % N_PLAN)]
ratios = {'own0': {TAU: [], TAU_BESIDE: []}, 'own1': {TAU: [], TAU_BESIDE: []}}
span = []
for n in with_rate:
    t, o, z = tab[n], own[n], z0[n]
    assert t['half'] == 'first' and o['half'] == 'first'
    ls, dz, sfr = rate(n)
    d, l36, mhi = float(t['D']), float(t['L36'])*1e9, float(t['MHI'])*1e9
    lm = fnum(z['logmass'])
    ident = 'no logmass in the cache, identity not checked'
    if lm is not None:
        diff = float(t['log_ssfr']) - (ls - lm)
        assert abs(diff) < 0.01, (n, diff)
        ident = 'log_ssfr table %.4f, cache logsfr - logmass %.4f (difference %+.4f)' % (float(t['log_ssfr']), ls - lm, diff)
    L.append('%s: match by %s' % (n, how[n]))
    L.append('    z0MGS log SFR %.3f at %.2f Mpc; the table\'s distance %.2f Mpc; SFR at the table\'s distance %.3e solar masses/yr; %s'
             % (ls, dz, d, sfr, ident))
    L.append('    gas that would keep that rate going for %.1f Gyr: %.2e solar masses (%.3f of 1.33 MHI)' % (TAU/1e9, sfr*TAU, sfr*TAU/(1.33*mhi)))
    for tag, text in (('own0', 'c1 = 0, the line\'s'), ('own1', 'c1 = 1/2, beside')):
        factor = 10.0**float(o[tag])
        extra = (factor - 1.0)*ML*l36
        ra, rb = extra/(sfr*TAU), extra/(sfr*TAU_BESIDE)
        ratios[tag][TAU].append(ra)
        ratios[tag][TAU_BESIDE].append(rb)
        L.append('    %s (%s): own disk factor %.2f; extra disk mass %.2e solar masses (%.2f of 1.33 MHI); r = %.1f (with %.1f Gyr: %.1f)'
                 % (tag, text, factor, extra, extra/(1.33*mhi), ra, TAU_BESIDE/1e9, rb))
    if sup is not None:
        s = sup.get(int(z['pgc']))
        if s is None:
            L.append('    tracer and flags: no row came back')
        else:
            assert abs(float(s['logsfr']) - ls) < 1e-6 and abs(float(s['dist_mpc']) - dz) < 1e-6, n
            sn = []
            for b in ('fuv', 'nuv', 'wise3', 'wise4'):
                fl, sd = fnum(s['flux_' + b]), fnum(s['std_flux_' + b])
                sn.append('%s %s' % (b, 'none' if fl is None or sd is None or sd <= 0 else '%.1f' % (fl/sd)))
            flags = ['%s=%s' % (c, s[c].strip() or 'empty') for c in SUP_COLS if c.startswith(('star_flag', 'sat_effects', 'galaxy_overlap'))
                     and s[c].strip() not in ('0', '0.0', 'false', 'False')]
            el = fnum(s['e_logsfr'])
            ra0 = ratios['own0'][TAU][-1]
            L.append('    tracer (method_sfr): %s; e_logsfr %s dex%s; has fuv/nuv/wise3/wise4: %s/%s/%s/%s; flux over its background scatter: %s'
                     % (s['method_sfr'].strip() or 'empty', s['e_logsfr'].strip() or 'empty',
                        '' if el is None else ' (r of own0 from %.1f to %.1f over that uncertainty)' % (ra0/10.0**el, ra0*10.0**el),
                        s['has_fuv'].strip(), s['has_nuv'].strip(), s['has_wise3'].strip(), s['has_wise4'].strip(), ', '.join(sn)))
            L.append('    flags raised (star, saturation, overlap): %s; distance uncertainty %s dex; in the formal z0MGS sample: %s'
                     % (', '.join(flags) or 'none', s['e_dist_dex'].strip() or 'empty', s['complete_sample'].strip() or 'empty'))
            if el is not None:
                span.append((ra0/10.0**el, ra0*10.0**el))
L.append('')
L.append('The gas-dominated askers without a rate in the table: %d.' % (len(askers) - len(with_rate)))
for n in askers:
    if n not in with_rate:
        why = how[n] if n not in z0 else ('matched by %s; %s' % (how[n], 'logsfr empty in z0MGS' if rate(n) is None else
                                                                'A RATE IN THE CACHE BUT NO log_ssfr IN THE TABLE (logmass empty): beside, not in the line'))
        L.append('%s: %s' % (n, why))
        if n in beside_only:
            ls, dz, sfr = rate(n)
            e0 = (10.0**float(own[n]['own0']) - 1.0)*ML*float(tab[n]['L36'])*1e9
            L.append('    beside, outside the line: SFR %.3e solar masses/yr at the table\'s distance; r (own0) = %.1f' % (sfr, e0/(sfr*TAU)))
if odd:
    L.append('Band disks where the table\'s log_ssfr and the cache disagree on having a rate and a mass: %d (%s)' % (len(odd), ' '.join(odd)))

L.append('')
rs = ratios['own0'][TAU]
need, hi, lo, verdict = read_line(rs)
L.append('THE LINE (own0, TAU = %.1e yr): r sorted: %s' % (TAU, ', '.join('%.1f' % r for r in sorted(rs))))
L.append('    r >= 10 in %d of %d, r <= 3 in %d of %d; the line asks for at least %d%s: %s'
         % (hi, len(rs), lo, len(rs), need,
            '' if len(rs) == N_PLAN else ' (all but one of those with a rate; A DEPARTURE FROM THE PLAN, which counted %d)' % N_PLAN, verdict.upper()))
for tag, tau in (('own0', TAU_BESIDE), ('own1', TAU), ('own1', TAU_BESIDE)):
    b = ratios[tag][tau]
    nb, hb, lb, vb = read_line(b)
    L.append('    beside, not the line: %s with %.1e yr: r sorted %s; >= 10 in %d, <= 3 in %d: %s'
             % (tag, tau, ', '.join('%.1f' % r for r in sorted(b)), hb, lb, vb))
if span and len(span) == len(rs):
    L.append('    beside, not the line: with every rate at the upper end of its z0MGS uncertainty, r >= 10 in %d and <= 3 in %d of %d; at the lower end, %d and %d'
             % (sum(a >= 10.0 for a, b in span), sum(a <= 3.0 for a, b in span), len(span),
                sum(b >= 10.0 for a, b in span), sum(b <= 3.0 for a, b in span)))

# ------------------------------------------------------------------- context, without a line --
def depl(n):
    return ML*float(tab[n]['L36'])*1e9/(rate(n)[2]*TAU)


groups = (('gas-dominated askers with a rate', with_rate),
          ('band disks that do not ask and have a rate, both kinds', [n for n in band if fac0[n] is not None and not asks[n] and in_table[n] and rate(n) is not None]),
          ('    of these, star-dominated', [n for n in band if fac0[n] is not None and not asks[n] and not gasdom[n] and in_table[n] and rate(n) is not None]),
          ('    of these, gas-dominated', [n for n in band if fac0[n] is not None and not asks[n] and gasdom[n] and in_table[n] and rate(n) is not None]),
          ('star-dominated askers with a rate', [n for n in band if asks[n] and not gasdom[n] and in_table[n] and rate(n) is not None]))
L.append('')
L.append('Context, without a line: one catalogue disk mass, 0.5 x L[3.6], in units of SFR x %.1f Gyr (first half, the band; no names).' % (TAU/1e9))
for text, names in groups:
    for n in names:
        assert tab[n]['half'] == 'first'
    if names:
        q = sorted(depl(n) for n in names)
        L.append('%s: n = %d, median %.1f (lowest %.1f, highest %.1f)' % (text, len(names), statistics.median(q), q[0], q[-1]))
    else:
        L.append('%s: n = 0' % text)
n_no = [n for n in band if fac0[n] is not None and not asks[n]]
L.append('The band disks that do not ask: %d, of which %d have a rate in the table.' % (len(n_no), sum(in_table[n] and rate(n) is not None for n in n_no)))

print('\n'.join(L))
with open(sys.argv[6], 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(L) + '\n')
