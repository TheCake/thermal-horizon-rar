# DR4 Test 3: the archive client for the pulls of PREREG-DR4-T3T4.md
# (Section 2). Standard library plus astropy; anonymous TAP at the ESA
# Gaia archive. Every query runs as an asynchronous job, and its job id,
# creation time, query text and the SHA-256 of what went up and what came
# down are appended to data/dr4_t3_jobs.json (the registration publishes
# every DR4 result with these). Jobs that failed stay in that file.
#
# Usage (repo root):
#   py -X utf8 calcs/dr4_t3_tap.py meta
#       table and column names of the DR4 schema from TAP_SCHEMA (metadata
#       only; no DR4 table is read) -> data/dr4_t3_tap_meta.txt
#   py -X utf8 calcs/dr4_t3_tap.py pull A <upload.csv> <rows per job> [<jobs>]
#   py -X utf8 calcs/dr4_t3_tap.py pull B <upload.csv> <rows per job> [<jobs>]
#       upload table t3up / t3cp written by calcs/dr4_t3_build.py, cut
#       into parts (an anonymous job is cancelled after 60 s); queries
#       ADQL_A1 + ADQL_A2 / ADQL_B of that file; a part already on disk
#       is not asked again -> <T3_PULLDIR>/pullA.vot / pullB.vot
#   py -X utf8 calcs/dr4_t3_tap.py adql <name> <file.adql> [<upload.csv> <table>]
#       one job with any other query text -> <T3_PULLDIR>/<name>.vot
import gzip, hashlib, io, json, os, re, sys, time, uuid
import urllib.error, urllib.parse, urllib.request
import xml.etree.ElementTree as ET

TAP = 'https://gea.esac.esa.int/tap-server/tap'
JOBS = 'data/dr4_t3_jobs.json'
META = 'data/dr4_t3_tap_meta.txt'
PULLDIR = os.environ.get('T3_PULLDIR', 'data/dr4_t3_pull')
SCHEMA = 'gaiadr4'
POLL_S, TIMEOUT_S = 4, 6*3600
ROW_CAP = 50000


def sha(b):
    return hashlib.sha256(b).hexdigest()


def _open(req, timeout=600):
    """body and final URL; a gzip body is unpacked"""
    with urllib.request.urlopen(req, timeout=timeout) as r:
        b, url = r.read(), r.geturl()
    return (gzip.decompress(b) if b[:2] == b'\x1f\x8b' else b), url


def votable_bytes(csv_path):
    """the upload CSV as a VOTable (TABLEDATA), checked to read back equal
    to the last bit"""
    import numpy as np
    from astropy.table import Table
    t = Table.read(csv_path, format='ascii.csv')
    buf = io.BytesIO()
    t.write(buf, format='votable')
    b = buf.getvalue()
    back = Table.read(io.BytesIO(b), format='votable')
    for n in t.colnames:
        if not (back[n].dtype == t[n].dtype
                and np.array_equal(np.asarray(back[n]), np.asarray(t[n]))):
            raise ValueError(f"upload column {n} does not survive the "
                             f"VOTable round trip")
    return b, len(t), list(t.colnames)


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


def _add_job(rec):
    jobs = json.load(open(JOBS, encoding='utf-8')) if os.path.exists(JOBS) \
        else []
    jobs.append(rec)
    with io.open(JOBS, 'w', encoding='utf-8', newline='\n') as f:
        json.dump(jobs, f, indent=1)
        f.write('\n')


def run_job(name, query, upload=None, table=None, out_path=None):
    """asynchronous job; returns the record written to JOBS"""
    fields = dict(REQUEST='doQuery', LANG='ADQL', FORMAT='votable_plain',
                  PHASE='RUN', QUERY=query)
    rec = dict(name=name, query=query, tap=TAP)
    if upload:
        vb, nrow, cols = votable_bytes(upload)
        fields['UPLOAD'] = f'{table},param:{table}'
        body, ctype = _multipart(fields, table, vb)
        rec.update(upload_file=upload.replace('\\', '/'), upload_table=table,
                   upload_rows=nrow, upload_columns=cols,
                   upload_csv_sha256=sha(open(upload, 'rb').read()))
    else:
        body = urllib.parse.urlencode(fields).encode('utf-8')
        ctype = 'application/x-www-form-urlencoded'
    rec['submitted_utc'] = time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())
    xml, url = _open(urllib.request.Request(
        TAP + '/async', data=body, headers={'Content-Type': ctype}))
    rec['job_url'] = url
    t0 = time.time()
    while True:
        info = _uws(_open(urllib.request.Request(url))[0])
        if info.get('phase') in ('COMPLETED', 'ERROR', 'ABORTED'):
            break
        if time.time() - t0 > TIMEOUT_S:
            info['phase'] = f"TIMEOUT after {TIMEOUT_S} s ({info.get('phase')})"
            break
        time.sleep(POLL_S)
    rec.update(job_id=info.get('jobId'), phase=info.get('phase'),
               creation_time=info.get('creationTime'),
               start_time=info.get('startTime'),
               end_time=info.get('endTime'),
               wall_s=round(time.time() - t0, 1))
    if rec['phase'] == 'COMPLETED':
        res, _ = _open(urllib.request.Request(url + '/results/result'),
                       timeout=3600)
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
        with open(out_path, 'wb') as f:
            f.write(res)
        from astropy.table import Table
        t = Table.read(out_path, format='votable')
        rec.update(result_file=out_path.replace('\\', '/'),
                   result_sha256=sha(res), result_rows=len(t),
                   result_columns=list(t.colnames))
        # the archive caps an anonymous result (it appends `Limit 50000`
        # to the statement): a table at the cap may be cut
        if len(t) >= ROW_CAP or b'value="OVERFLOW"' in res:
            rec['phase'] = f'COMPLETED BUT AT THE ROW CAP ({len(t)} rows)'
    else:
        try:
            err, _ = _open(urllib.request.Request(url + '/error'))
            e = re.sub(r'\s+', ' ', err.decode('utf-8', 'replace'))
            rec['error'] = e if len(e) < 1500 else e[:500] + ' ... ' + e[-500:]
        except urllib.error.HTTPError as e:
            rec['error'] = f'HTTP {e.code} on the error document'
    _add_job(rec)
    print(f"{name}: job {rec['job_id']} created {rec['creation_time']} "
          f"phase {rec['phase']} in {rec['wall_s']} s"
          + (f"; {rec['result_rows']} rows -> {rec['result_file']}"
             if rec['phase'] == 'COMPLETED'
             else f"; {str(rec.get('error'))[-300:]}"))
    return rec


def run_parts(name, query, table, upload, nrow, maxparts=None):
    """the same query over the upload table cut into parts of nrow rows,
    one job per part (the anonymous limit is 60 s per job); a part whose
    result file exists is not asked again. Returns the parts stacked in
    upload order (column names in lower case), or None while a part is
    missing."""
    from astropy.table import Table, vstack
    pdir = os.path.join(PULLDIR, 'parts')
    os.makedirs(pdir, exist_ok=True)
    rows = io.open(upload, encoding='utf-8').read().splitlines()
    head, rows = rows[0], rows[1:]
    outs, ran = [], 0
    for i in range(-(-len(rows)//nrow)):
        tag = f'{name}_{nrow}_{i:03d}'
        up_i = os.path.join(pdir, f'up_{tag}.csv')
        out_i = os.path.join(pdir, f'{tag}.vot')
        outs.append(out_i)
        if os.path.exists(out_i):
            continue
        if maxparts is not None and ran >= maxparts:
            return None
        with io.open(up_i, 'w', encoding='utf-8', newline='\n') as f:
            f.write('\n'.join([head] + rows[i*nrow:(i + 1)*nrow]) + '\n')
        r = run_job(f'{name}_part_{nrow}_{i:03d}', query, upload=up_i,
                    table=table, out_path=out_i)
        ran += 1
        if r['phase'] != 'COMPLETED':
            if os.path.exists(out_i):
                os.replace(out_i, out_i + '.rejected')
            return None
    t = vstack([Table.read(p, format='votable') for p in outs],
               metadata_conflicts='silent')
    for n in t.colnames:
        if n != n.lower():
            t.rename_column(n, n.lower())
    return t


def _stacked(k, t, parts):
    """write pull<k>.vot and its record"""
    final = os.path.join(PULLDIR, f'pull{k}.vot')
    t.write(final, format='votable', overwrite=True)
    jobs = json.load(open(JOBS, encoding='utf-8'))
    ids = {n: [j['job_id'] for j in jobs if j.get('phase') == 'COMPLETED'
               and j['name'].startswith(n + '_part_')] for n in parts}
    _add_job(dict(name=f'pull{k}', stacked_from=ids,
                  result_file=final.replace('\\', '/'), result_rows=len(t),
                  result_columns=list(t.colnames),
                  result_sha256=sha(open(final, 'rb').read()),
                  stacked_utc=time.strftime('%Y-%m-%d %H:%M:%S',
                                            time.gmtime())))
    print(f"pull{k}: {len(t)} rows -> {final}")


def pull_a(upload, nrow, maxparts=None):
    """pull A as two statements of calcs/dr4_t3_build.py: the rows of the
    astrometry table by position (ADQL_A1), then G and astrometry_origin
    of gaia_source by identifier (ADQL_A2). A row whose identifier is not
    in gaia_source keeps both null."""
    import numpy as np
    from astropy.table import MaskedColumn
    sys.path.insert(0, 'calcs')
    import dr4_t3_build as B
    t1 = run_parts('pullA1', B.ADQL_A1, 't3up', upload, nrow, maxparts)
    if t1 is None:
        return False
    p3 = np.ma.filled(np.ma.asarray(t1['astro_pipeline']) == 3, False)
    print(f"pullA1: {len(t1)} rows by position, {int((~p3).sum())} of "
          f"them with astro_pipeline other than 3 (dropped)")
    t1 = t1[p3]
    sid = np.asarray(t1['source_id'], dtype=np.int64)
    idcsv = os.path.join(PULLDIR, 'parts', 't3id.csv')
    with io.open(idcsv, 'w', encoding='utf-8', newline='\n') as f:
        f.write('source_id\n' + '\n'.join(str(int(x))
                                          for x in np.unique(sid)) + '\n')
    t2 = run_parts('pullA2', B.ADQL_A2, 't3id', idcsv, nrow, maxparts)
    if t2 is None:
        return False
    s2 = np.asarray(t2['source_id'], dtype=np.int64)
    if len(np.unique(s2)) != len(s2):
        raise ValueError("gaia_source returned an identifier twice")
    o = np.argsort(s2)
    j = np.clip(np.searchsorted(s2[o], sid), 0, len(s2) - 1)
    hit = s2[o][j] == sid
    for n in ('phot_g_mean_mag', 'astrometry_origin'):
        c = t2[n][o][j]
        m = ~hit | (np.asarray(c.mask) if hasattr(c, 'mask') else False)
        t1[n] = MaskedColumn(np.asarray(c), mask=m)
    _stacked('A', t1[list(B.COLS_A)], ('pullA1', 'pullA2'))
    return True


def pull_b(upload, nrow, maxparts=None):
    sys.path.insert(0, 'calcs')
    import dr4_t3_build as B
    t = run_parts('pullB', B.ADQL_B, 't3cp', upload, nrow, maxparts)
    if t is None:
        return False
    _stacked('B', t[list(B.COLS_B)], ('pullB',))
    return True


def meta():
    """names from TAP_SCHEMA: the tables of the DR4 schema, and every
    column of the two tables the builder names"""
    sys.path.insert(0, 'calcs')
    import dr4_t3_build as B
    tmp = os.path.join(PULLDIR, 'meta_{}.vot')
    from astropy.table import Table
    L = [f"TAP_SCHEMA of {TAP}, read "
         f"{time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())} "
         f"(metadata only; no DR4 table read)"]
    r = run_job('meta_tables', "SELECT table_name FROM tap_schema.tables "
                f"WHERE schema_name = '{SCHEMA}'", out_path=tmp.format('t'))
    if r['phase'] != 'COMPLETED':
        raise SystemExit(1)
    names = sorted(str(x) for x in Table.read(tmp.format('t'),
                                              format='votable')['table_name'])
    L.append(f"{len(names)} tables in schema {SCHEMA}: " + ', '.join(names))
    for k, tn in (('T_AGIS', B.T_AGIS), ('T_SRC', B.T_SRC)):
        hit = [n for n in names if n.lower() in (tn.lower(),
                                                 tn.lower().split('.')[-1])]
        L.append(f"{k} = {tn}: {'present as ' + hit[0] if hit else 'ABSENT'}")
        if not hit:
            continue
        r = run_job(f'meta_columns_{k}',
                    "SELECT column_name, datatype, unit, indexed FROM "
                    f"tap_schema.columns WHERE table_name = '{hit[0]}'",
                    out_path=tmp.format(k))
        if r['phase'] != 'COMPLETED':
            raise SystemExit(1)
        t = Table.read(tmp.format(k), format='votable')
        have = {str(c).lower() for c in t['column_name']}
        L.append(f"  {len(t)} columns; indexed: " + ', '.join(
            sorted(str(c) for c, i in zip(t['column_name'], t['indexed'])
                   if int(i))))
        L.append("  all columns: " + ', '.join(
            f"{c} ({d})" for c, d in zip(t['column_name'], t['datatype'])))
        want = [c for c in re.findall(r'\b' + ('a' if k == 'T_AGIS' else 's')
                                      + r'\.(\w+)', B.ADQL_A + B.ADQL_B)]
        miss = sorted({c for c in want if c.lower() not in have})
        L.append(f"  columns the queries name in this table: "
                 f"{len(set(want))}; missing: {miss if miss else 'none'}")
    with io.open(META, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(L) + '\n')
    print('\n'.join(s[:1500] for s in L))


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[:1] == ['meta']:
        meta()
    elif a[:1] == ['pull'] and len(a) in (4, 5) and a[1] in ('A', 'B'):
        f = pull_a if a[1] == 'A' else pull_b
        sys.exit(0 if f(a[2], int(a[3]),
                        int(a[4]) if len(a) == 5 else None) else 1)
    elif a[:1] == ['adql'] and len(a) in (3, 5):
        q = io.open(a[2], encoding='utf-8').read().strip()
        r = run_job(a[1], q, upload=a[3] if len(a) == 5 else None,
                    table=a[4] if len(a) == 5 else None,
                    out_path=os.path.join(PULLDIR, f'{a[1]}.vot'))
        sys.exit(0 if r['phase'] == 'COMPLETED' else 1)
    else:
        raise SystemExit("usage: see the head of this file")
