"""
Fetch sky coordinates for ALL SPARC galaxies (the .mrt master list) from
TWO independent databases, cross-checked:

  route S: SIMBAD TAP  (ident self-join -> basic.ra/dec, ICRS J2000)
  route N: NED via the CDS Sesame resolver, NED backend only (-o/N)

Writes data/sparc_coords.csv with one row per SPARC galaxy:
  sparc_name, ra_deg, dec_deg, l_deg, b_deg, src, sep_arcsec
where (ra,dec) is route S when both resolve (route N as fallback),
(l,b) is the astropy ICRS->galactic conversion of that position, src in
{both, simbad, ned}, and sep_arcsec is the S-vs-N separation when both
resolve.  CROSS-GATE: both-resolved rows must agree to < 120 arcsec;
disagreements are flagged (src='CONFLICT') and listed in the header, as
are single-route rows and outright misses (honest-miss record).  The
10V census rule applies downstream: flagged galaxies are excluded from
or disclosed in any letter-feeding stratum.

Instrument-side only (positions; no kinematics, no fit outputs touched).
Idempotent: skips the fetch if the CSV exists (delete to refetch).
Name-candidate rules extend calcs/fetch_sparc_aliases.py (10K).
"""
import csv, math, os, re, sys, time
import urllib.parse
import urllib.request

MRT = 'data/sparc/SPARC_Lelli2016c.mrt'
OUT = 'data/sparc_coords.csv'
TAP = 'https://simbad.cds.unistra.fr/simbad/sim-tap/sync'
SES = 'https://cds.unistra.fr/cgi-bin/nph-sesame/-op/N?'
BAR = 120.0     # arcsec, S-vs-N cross-gate


def sparc_names():
    with open(MRT) as f:
        lines = f.readlines()
    start = max(i for i, l in enumerate(lines)
                if set(l.strip()) <= set('- ')) + 1
    names = []
    for l in lines[start:]:
        t = l.split()
        if t:
            names.append(t[0])
    return names


def candidates(nm):
    """Query-string candidates for a SPARC designation (10K rules +
    the F/LSBC, CamB, NGC-letter extensions)."""
    c = [nm]
    m = re.match(r'^(NGC|UGC|IC|DDO|ESO|PGC|UGCA)[\s\-_]?0*(\d+)([A-Za-z]*)$',
                 nm, re.I)
    if m:
        base, num, suf = m.group(1).upper(), m.group(2), m.group(3)
        c += ['%s %s%s' % (base, num, suf), '%s%s%s' % (base, num, suf)]
    m = re.match(r'^KK98[\s\-_]?0*(\d+)$', nm, re.I)
    if m:
        c += ['[KK98] %s' % m.group(1), 'KK 98-%s' % m.group(1)]
    m = re.match(r'^ESO(\d+)-G?0*(\d+)$', nm, re.I)
    if m:
        c += ['ESO %s-%s' % (m.group(1), m.group(2)),
              'ESO %s-G%03d' % (m.group(1), int(m.group(2))),
              'ESO %s-G %s' % (m.group(1), m.group(2))]
    m = re.match(r'^D(\d+)-(\d+)$', nm)
    if m:
        c += ['[SPS97] D%s-%s' % (m.group(1), m.group(2))]
    m = re.match(r'^F(\d+)-(\d+)$', nm)
    if m:
        c += ['LSBC F%s-%02d' % (m.group(1), int(m.group(2))),
              '[ISI96] F%s-%s' % (m.group(1), m.group(2)),
              'F%s-%s' % (m.group(1), m.group(2))]
    m = re.match(r'^F(\d+)-V(\d+)$', nm, re.I)
    if m:
        c += ['LSBC F%s-V%02d' % (m.group(1), int(m.group(2))),
              'LSBC F%s-V%s' % (m.group(1), m.group(2))]
    if nm.lower() == 'camb':
        c += ['Cam B', 'CGCG 525-011']
    m = re.match(r'^UGC[\s\-_]?0*(\d+)$', nm, re.I)
    if m:
        c += ['UGC %05d' % int(m.group(1))]
    seen, out = set(), []
    for x in c:
        if x not in seen:
            seen.add(x)
            out.append(x)
    return out


def tap_pos(qname):
    """(ra, dec) from SIMBAD for the object named qname, else None."""
    q = ("SELECT b.ra, b.dec FROM ident i JOIN basic b "
         "ON i.oidref = b.oid WHERE i.id = '%s'"
         % qname.replace("'", "''"))
    try:
        body = urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL',
                                           FORMAT='csv', QUERY=q)).encode()
        with urllib.request.urlopen(
                urllib.request.Request(TAP, data=body), timeout=30) as r:
            text = r.read().decode('utf-8', errors='replace')
        lines = [l for l in text.strip().splitlines()[1:] if l.strip()]
        if not lines:
            return None
        ra, dec = lines[0].split(',')[:2]
        return float(ra), float(dec)
    except Exception as e:
        print('  SIMBAD error for %r: %s' % (qname, e))
        return 'ERR'


def sesame_pos(qname):
    """(ra, dec) from Sesame/NED for qname, else None."""
    url = SES + urllib.parse.quote(qname)
    try:
        with urllib.request.urlopen(url, timeout=30) as r:
            text = r.read().decode('utf-8', errors='replace')
        for l in text.splitlines():
            if l.startswith('%J '):
                t = l.split()
                return float(t[1]), float(t[2])
        return None
    except Exception as e:
        print('  Sesame error for %r: %s' % (qname, e))
        return 'ERR'


def resolve(nm, fn):
    for cand in candidates(nm):
        p = fn(cand)
        time.sleep(0.15)
        if p == 'ERR':
            continue
        if p is not None:
            return p, cand
    return None, None


def sep_arcsec(p, q):
    d2r = math.pi/180
    a1, d1, a2, d2 = p[0]*d2r, p[1]*d2r, q[0]*d2r, q[1]*d2r
    s = (math.sin(d1)*math.sin(d2)
         + math.cos(d1)*math.cos(d2)*math.cos(a1 - a2))
    return math.degrees(math.acos(max(-1.0, min(1.0, s))))*3600


def main():
    if os.path.exists(OUT):
        print('%s exists -- skipping fetch (delete to refetch)' % OUT)
        return
    from astropy.coordinates import SkyCoord   # galactic conversion
    names = sparc_names()
    print('%d SPARC names from %s' % (len(names), MRT))
    rows, misses, conflicts, single = [], [], [], []
    for nm in names:
        ps, cs = resolve(nm, tap_pos)
        pn, cn = resolve(nm, sesame_pos)
        if ps is None and pn is None:
            misses.append(nm)
            print('%-12s MISS (both routes)' % nm)
            continue
        if ps is not None and pn is not None:
            sep = sep_arcsec(ps, pn)
            if sep > BAR:
                conflicts.append('%s(%.0f")' % (nm, sep))
                src, pos = 'CONFLICT', ps
                print('%-12s CONFLICT sep=%.0f"  S=%r(%s) N=%r(%s)'
                      % (nm, sep, ps, cs, pn, cn))
            else:
                src, pos = 'both', ps
        elif ps is not None:
            src, pos, sep = 'simbad', ps, float('nan')
            single.append(nm + '(S)')
        else:
            src, pos, sep = 'ned', pn, float('nan')
            single.append(nm + '(N)')
        g = SkyCoord(ra=pos[0], dec=pos[1], unit='deg',
                     frame='icrs').galactic
        rows.append((nm, '%.5f' % pos[0], '%.5f' % pos[1],
                     '%.5f' % g.l.deg, '%.5f' % g.b.deg, src,
                     '%.1f' % sep if sep == sep else ''))
        if len(rows) % 25 == 0:
            print('  ... %d resolved' % len(rows))
    with open(OUT, 'w', newline='') as f:
        f.write('# SPARC sky coordinates, SIMBAD TAP x Sesame/NED, '
                'fetched %s\n' % time.strftime('%Y-%m-%d'))
        f.write('# cross-gate: both-routes separation < %.0f arcsec\n'
                % BAR)
        f.write('# misses: %s\n' % (misses if misses else 'none'))
        f.write('# conflicts: %s\n' % (conflicts if conflicts else 'none'))
        f.write('# single-route: %s\n' % (single if single else 'none'))
        w = csv.writer(f)
        w.writerow(['sparc_name', 'ra_deg', 'dec_deg', 'l_deg', 'b_deg',
                    'src', 'sep_arcsec'])
        w.writerows(rows)
    nboth = sum(1 for r in rows if r[5] == 'both')
    print('wrote %s: %d rows (%d cross-checked, %d single-route, '
          '%d conflicts, %d misses)'
          % (OUT, len(rows), nboth, len(single), len(conflicts),
             len(misses)))
    if misses or conflicts:
        print('RESOLVE-BEFORE-USE: the flagged names above are excluded '
              'from letter-feeding strata until resolved (10V rule).')


if __name__ == '__main__':
    main()
