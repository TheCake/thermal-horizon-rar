"""A look at the mock skies of the error rates of test WB2 after its stop (DR4-WB2-RATES-LOOK.md, questions 1 and 2).

Descriptive only: which mock skies the edge rule stopped, by the truth nodes they were drawn with, from the stored parts
of the error rates (data/dr4_wb2_decide_rates_work_265584df5169e7bf/rates_*.pkl) and their part records
(data/dr4_wb2_decide_rates_<truth>_<a>_<b>.txt). It recomputes nothing: no posterior, no statistic, no word. It reads no
motion of any pair (its inputs are mock-sky summaries) and imports no program of WB1 or WB2 (the parts are plain pickles
of dicts, lists, strings and numbers). It writes one file: data/dr4_wb2_look_rates.txt.

Run from the repository root:  py -X utf8 calcs/dr4_wb2_look_rates.py
"""
import datetime
import glob
import hashlib
import os
import pickle
import re
import sys
from collections import Counter

import numpy as np

OUT = 'data/dr4_wb2_look_rates.txt'
WORK = 'data/dr4_wb2_decide_rates_work_265584df5169e7bf'
COMBINE_TXT = 'data/dr4_wb2_decide_rates_combine.txt'
COMBINE_PKL = 'data/dr4_wb2_decide_rates_combine.pkl'
FROZEN = ['data/dr4_wb2_decide_b1_all.txt', 'data/dr4_wb2_decide_b1_all.pkl', 'data/dr4_wb2_gate_B1.txt']
CODE_READ = ['calcs/dr4_wb2_decide.py', 'calcs/dr4_wb2_cfg.json']   # read for the code answers; hashed, not run

# fixed before the run: the identity of the rates run as its combine record states it
PROGRAM_RATES = '4965a0bc0b756877f3a563d91e72f0042e92e4eda2b979f2faf4115cb0f02df6'
B1_SHA = 'de6704801b7fca869a38ee217aab03b0462cb96e9eaf055c7242e3df906a8b18'
CFG_SHA = 'fea0f58b923821bc21a6932763d80c4d0160ff78211d40d31f7ce2faaf186c0f'
REGISTERED = ['N', 'CT1', 'CT08']
TRUTHS = ['N', 'CT1', 'CT08', 'N-ecc', 'CT1-ecc', 'CT08-ecc', 'N-ecc2', 'CT1-ecc2', 'CT08-ecc2',
          'N-wq', 'CT1-wq', 'CT08-wq', 'N-wl', 'CT1-wl', 'CT08-wl']
NSKY = {w: (200 if w in REGISTERED else 50) for w in TRUTHS}
# the cross-check the SPEC names, fixed before the run (combine record, commit 309ebf3)
SPEC_XCHECK = {'N': dict(read=118, stop=82, kw_stop=68, ws_stop=22),
               'CT1': dict(read=130, stop=70, kw_stop=59, ws_stop=22),
               'CT08': dict(read=129, stop=71, kw_stop=54, ws_stop=27)}
KW_END, WS_END = 1.4, 0.2
CLAUSES = ['kw_stop', 'ws_stop', 'w_stop', 'sq_stop', 'fc_grown_high']
WORDS = ['LIKE THE LAW', 'LIKE NEWTON', 'LIKE NEITHER', 'UNDECIDED']
LETTERS = ['DETECTION', 'SUPPORT', 'LIMIT']

LINES, CHECKS = [], []


def out(s=''):
    LINES.append(s)


def check(name, ok, txt):
    CHECKS.append((name, bool(ok)))
    out(f'{name} {"PASS" if ok else "FAIL"}: {txt}')


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def rel(p):
    return os.path.relpath(p).replace('\\', '/')


def stat(v):
    v = [x for x in v if x is not None]
    if not v:
        return '-'
    return f'median {np.median(v):.3f}, range {min(v):.3f} to {max(v):.3f} (n {len(v)})'


def g(x):
    return f'{x:g}'


def main():
    t0 = datetime.datetime.now(datetime.timezone.utc)
    prog_sha = sha(__file__)
    parts = sorted(glob.glob(os.path.join(WORK, 'rates_*.pkl')))
    recs = sorted(p for p in glob.glob('data/dr4_wb2_decide_rates_*.txt') if not p.endswith('_combine.txt'))
    inputs = [rel(p) for p in parts] + [rel(p) for p in recs] + [COMBINE_TXT, COMBINE_PKL] + FROZEN + CODE_READ
    h0 = {p: sha(p) for p in inputs}

    out('A LOOK AT THE MOCK SKIES OF THE ERROR RATES OF TEST WB2 (DR4-WB2-RATES-LOOK.md, questions 1 and 2): descriptive tables')
    out(f'program calcs/dr4_wb2_look_rates.py SHA-256 {prog_sha}')
    out(f'run started {t0.strftime("%Y-%m-%dT%H:%M:%SZ")} (UTC)')
    out('reads: the stored parts (plain pickles; no program of WB1 or WB2 imported) and the part records; no motion of any pair; '
        'recomputes nothing')
    out('')
    out('CHECKS')
    check('parts-count', len(parts) == 48 and len(recs) == 48, f'{len(parts)} stored parts, {len(recs)} part records (48 each expected)')

    # ---------------------------------------------------------------- load the parts
    sky = {w: {} for w in TRUTHS}
    ident_bad, cover_bad, unknown = [], [], []
    for p in parts:
        with open(p, 'rb') as f:
            x = pickle.load(f)
        if (x.get('program'), x.get('b1_sha256'), x.get('configuration_sha256')) != (PROGRAM_RATES, B1_SHA, CFG_SHA):
            ident_bad.append(os.path.basename(p))
        w = x['which']
        if w not in sky:
            unknown.append(w)
            continue
        ks = [r['k'] for r in x['res']]
        if ks != list(range(x['k0'], x['k1'])) or os.path.basename(p) != f'rates_{w}_{x["k0"]}_{x["k1"]}.pkl':
            cover_bad.append(os.path.basename(p))
        for r in x['res']:
            if r['k'] in sky[w]:
                cover_bad.append(f'{w} sky {r["k"]} twice')
            sky[w][r['k']] = r
    check('parts-identity', not ident_bad, 'every part written by the rates program '
          f'{PROGRAM_RATES[:12]}..., on the close-pair result {B1_SHA[:12]}... and configuration {CFG_SHA[:12]}...'
          + (f'; not: {ident_bad}' if ident_bad else ''))
    check('parts-truths', not unknown and all(sky[w] for w in TRUTHS), f'the parts hold the 15 truths {TRUTHS}'
          + (f'; unknown {unknown}' if unknown else ''))
    cov = all(sorted(sky[w]) == list(range(NSKY[w])) for w in TRUTHS)
    check('parts-cover', cov and not cover_bad, 'each truth\'s skies once (200 per registered truth, 50 otherwise)'
          + (f'; {cover_bad[:5]}' if cover_bad else ''))

    # what a part stores per sky
    keys_read, keys_stop = set(), set()
    for w in TRUTHS:
        for r in sky[w].values():
            (keys_read if r['status'] == 'read' else keys_stop).update(r)
    statuses = Counter(r['status'] for w in TRUTHS for r in sky[w].values())
    check('status-values', set(statuses) <= {'read', 'stop'}, f'status values {dict(statuses)}')
    t_stop = sum(r.get('T') is not None for w in TRUTHS for r in sky[w].values() if r['status'] == 'stop')
    w_stop = sum(r.get('word') is not None for w in TRUTHS for r in sky[w].values() if r['status'] == 'stop')
    out(f'  stored per sky (read skies): {sorted(keys_read)}')
    out(f'  stored per sky (stopped skies): {sorted(keys_stop)}')
    out(f'  stopped skies with a stored T: {t_stop}; with a stored word: {w_stop} (both None by construction: the step stops '
        'before the reference skies are drawn)')
    out('  posterior shares are stored ONLY in stop_detail, i.e. for stopped skies and only for the clause(s) and half/halves that '
        'fired; no share on an end node is stored for a read sky, nor for a half in which the clause did not fire')

    # ---------------------------------------------------------------- the part records (text) against the parts
    rx_truth = re.compile(r'^  rates (\S+) sky (\d+): truth drawn \(half ([AB])\): .*far-star [\d.]+, scale ([\d.]+), '
                          r'second width ([\d.]+); noise factors')
    rx_read = re.compile(r'^  rates (\S+) sky (\d+) \(offset [+-]\d\.\d\d, (?:A->B|B->A)\): T ([+-]?\d+\.\d+); '
                         r'(LIKE THE LAW|LIKE NEWTON|LIKE NEITHER|UNDECIDED)')
    rx_stop = re.compile(r'^  rates (\S+) sky (\d+) \(offset [+-]\d\.\d\d\): stop; carried no further')
    seen, mism = Counter(), []
    for p in recs:
        with open(p, encoding='utf-8') as f:
            for ln in f:
                ln = ln.rstrip('\n')
                m = rx_truth.match(ln)
                if m:
                    w, k = m.group(1), int(m.group(2))
                    r = sky.get(w, {}).get(k)
                    seen['truth'] += 1
                    if r is None or abs(r['truth']['kw'] - float(m.group(4))) > 1e-9 or \
                            abs(r['truth']['ws'] - float(m.group(5))) > 1e-9 or ('AB'[r['d']] != m.group(3)):
                        mism.append(f'truth {w} {k}')
                    continue
                m = rx_read.match(ln)
                if m:
                    w, k = m.group(1), int(m.group(2))
                    r = sky.get(w, {}).get(k)
                    seen['read'] += 1
                    if r is None or r['status'] != 'read' or abs(r['T'][0] - float(m.group(3))) > 0.0051 \
                            or r['word'] != m.group(4):
                        mism.append(f'read {w} {k}')
                    continue
                m = rx_stop.match(ln)
                if m:
                    w, k = m.group(1), int(m.group(2))
                    r = sky.get(w, {}).get(k)
                    seen['stop'] += 1
                    if r is None or r['status'] != 'stop':
                        mism.append(f'stop {w} {k}')
    ntot = sum(NSKY.values())
    check('records-match-parts', not mism and seen['truth'] == ntot and seen['read'] + seen['stop'] == ntot,
          f'the per-sky lines of the 48 part records agree with the parts (truth line: drawing half, scale, second width; '
          f'read line: T to 0.01 and word; stop line: status): {seen["truth"]} truth lines, {seen["read"]} read, '
          f'{seen["stop"]} stop, of {ntot} skies' + (f'; mismatches {mism[:6]}' if mism else ''))

    # ---------------------------------------------------------------- per-sky derived fields (no recomputation)
    def kw_of(r):
        return round(r['truth']['kw'], 9)

    def ws_of(r):
        return round(r['truth']['ws'], 9)

    def larger_share(r, kind):
        """the larger stored share of the two halves for one clause (as the combine reports it), with its end"""
        best = {}
        for dd in r.get('stop_detail') or []:
            kd = 'fc_grown_high' if (dd['kind'] == 'fc_high' and dd.get('grown_box')) else dd['kind']
            if kd == kind:
                key = (dd['end'], dd['value'])
                best[key] = max(best.get(key, 0.0), dd['share'])
        return best

    kwvals = sorted({kw_of(r) for w in TRUTHS for r in sky[w].values()})
    wsvals = sorted({ws_of(r) for w in TRUTHS for r in sky[w].values()})
    out(f'  truth nodes found in the parts (close bin): companion scale {[g(x) for x in kwvals]}; second width {[g(x) for x in wsvals]}')
    other = Counter(c for w in TRUTHS for r in sky[w].values() for c in r['stopped_by'] if c not in CLAUSES)
    check('clause-names', not other, f'every stored clause is one of {CLAUSES}' + (f'; others {dict(other)}' if other else ''))

    # ---------------------------------------------------------------- cross-check against the combine record
    ct = open(COMBINE_TXT, encoding='utf-8').read().splitlines()
    rec = {}
    for ln in ct:
        m = re.match(r'^  (\S+): (\d+) skies; completed (\d+), stopped by the edge rule (\d+) \(by clause ([^;]*);', ln)
        if m:
            d = dict(n=int(m.group(2)), read=int(m.group(3)), stop=int(m.group(4)))
            for kk, vv in re.findall(r'(\w+_stop|fc_grown_high) (\d+)', m.group(5)):
                d[kk] = int(vv)
            ww = re.search(r'words LIKE THE LAW (\d+), LIKE NEWTON (\d+), LIKE NEITHER (\d+), UNDECIDED (\d+); '
                           r'letters DETECTION (\d+), SUPPORT (\d+), LIMIT (\d+)', ln)
            d['words'] = [int(x) for x in ww.groups()[:4]]
            d['letters'] = [int(x) for x in ww.groups()[4:]]
            rec[m.group(1)] = d
            continue
        m = re.match(r'^    (\S+) \(amplitude [^)]*\): (\d+) skies, completed (\d+), stopped (\d+), clamped (\d+); '
                     r'words LIKE THE LAW (\d+), LIKE NEWTON (\d+), LIKE NEITHER (\d+), UNDECIDED (\d+); '
                     r'letters DETECTION (\d+), SUPPORT (\d+), LIMIT (\d+)', ln)
        if m:
            v = [int(x) for x in m.groups()[1:]]
            rec[m.group(1)] = dict(n=v[0], read=v[1], stop=v[2], clamped=v[3], words=v[4:8], letters=v[8:11])
            continue
        m = re.match(r'^    (\S+) \(amplitude [^)]*\): (\d+) of (\d+) skies; clamped at a grid end (\d+); completed (\d+);', ln)
        if m:
            rec[m.group(1)] = dict(n=int(m.group(3)), read=int(m.group(5)), clamped=int(m.group(4)))
    buckets = {}
    for ln in ct:
        m = re.match(r'^    (\S+), the stops by clause and end \(.*?\): (.*)$', ln)
        if m:
            for kd, en, val, n_, bs in re.findall(r'(\w+) (high|low) end \(([\d.]+)\) (\d+) skies: ([\d/]+)', m.group(2)):
                buckets[(m.group(1), kd, en, float(val))] = (int(n_), [int(b) for b in bs.split('/')])
    check('combine-parsed', set(rec) == set(TRUTHS), f'the combine record holds a count line for each of the 15 truths '
          f'(found {len(rec)}), and {len(buckets)} bucket entries')

    mine = {}
    for w in TRUTHS:
        v = list(sky[w].values())
        d = dict(n=len(v), read=sum(r['status'] == 'read' for r in v), stop=sum(r['status'] == 'stop' for r in v),
                 clamped=sum(bool(r.get('clamped')) for r in v),
                 words=[sum(r['word'] == x for r in v) for x in WORDS],
                 letters=[sum(bool(r[x]) for r in v) for x in LETTERS])
        for c in CLAUSES:
            d[c] = sum(c in r['stopped_by'] for r in v)
        mine[w] = d
    xb = []
    for w in TRUTHS:
        R = rec.get(w, {})
        for key in ('n', 'read', 'stop', 'clamped', 'words', 'letters') + tuple(CLAUSES):
            if key in R and R[key] != mine[w][key]:
                xb.append(f'{w} {key}: record {R[key]}, parts {mine[w][key]}')
            if key in CLAUSES and key not in R and 'stop' in R and w not in [t for t in TRUTHS if t.endswith('-wq')
                                                                              or t.endswith('-wl')] and mine[w][key]:
                xb.append(f'{w} {key}: record none, parts {mine[w][key]}')
    check('xcheck-combine-all', not xb, 'per truth, every count the combine record prints (skies, completed, stopped, clamped, '
          'stops per clause where printed, words, letters) equals the count from the parts' + (f'; MISMATCH {xb}' if xb else ''))
    xs = [f'{w} {k}: SPEC {v}, parts {mine[w][k]}' for w, d in SPEC_XCHECK.items() for k, v in d.items() if mine[w][k] != v]
    check('xcheck-spec', not xs, 'the numbers named in the SPEC (N 118/82, CT1 130/70, CT08 129/71; kw_stop 68/59/54; '
          'ws_stop 22/22/27) equal the counts from the parts' + (f'; MISMATCH {xs}' if xs else ''))
    xbk = []
    for (w, kd, en, val), (n_, bs) in buckets.items():
        kd2 = 'fc_grown_high' if kd == 'fc_high' else kd      # in rates a stopping fc_high is the one on the grown box
        sh = [larger_share(r, kd2).get((en, val)) for r in sky[w].values() if r['status'] == 'stop']
        sh = [x for x in sh if x is not None]
        if kd in ('ws_stop', 'fc_high', 'fc_low'):
            mb = [sum(y <= 0.5 for y in sh), sum(y > 0.5 for y in sh)]
        else:
            mb = [sum(0.5 < y <= 0.6 for y in sh), sum(0.6 < y <= 0.8 for y in sh), sum(y > 0.8 for y in sh)]
        if len(sh) != n_ or mb != bs:
            xbk.append(f'{w} {kd} {en}: record {n_} {bs}, parts {len(sh)} {mb}')
    check('xcheck-buckets', buckets and not xbk, 'the stops by clause, end and share bucket of the combine record equal those '
          'from the stored shares' + (f'; MISMATCH {xbk}' if xbk else ''))

    # ---------------------------------------------------------------- TABLE 1: stops by clause per truth
    out('')
    out('TABLE 1. Per truth: skies, read, stopped, and stops by clause (a sky stopped by several clauses counts under each; '
        'kw_stop split by the end that fired; "several" = skies stopped by more than one clause)')
    out(f'  {"truth":10s} {"n":>4s} {"read":>5s} {"stop":>5s} {"kw_hi":>6s} {"kw_lo":>6s} {"ws":>4s} {"w":>4s} {"sq":>4s} '
        f'{"fcgrow":>6s} {"several":>7s}')
    for w in TRUTHS:
        v = [r for r in sky[w].values() if r['status'] == 'stop']
        kwhi = sum(any(e == 'high' for e, _ in larger_share(r, 'kw_stop')) for r in v)
        kwlo = sum(any(e == 'low' for e, _ in larger_share(r, 'kw_stop')) for r in v)
        d = mine[w]
        out(f'  {w:10s} {d["n"]:4d} {d["read"]:5d} {d["stop"]:5d} {kwhi:6d} {kwlo:6d} {d["ws_stop"]:4d} {d["w_stop"]:4d} '
            f'{d["sq_stop"]:4d} {d["fc_grown_high"]:6d} {sum(len(r["stopped_by"]) > 1 for r in v):7d}')

    # ---------------------------------------------------------------- TABLE 2 / 3: by the truth node
    def split_table(title, keyf, vals, endv):
        out('')
        out(title)
        for w in TRUTHS:
            out(f'  {w}:')
            for val in vals:
                v = [r for r in sky[w].values() if keyf(r) == val]
                if not v:
                    continue
                st = [r for r in v if r['status'] == 'stop']
                cl = {c: sum(c in r['stopped_by'] for r in st) for c in CLAUSES}
                out(f'    node {g(val):>5s}{" (end)" if abs(val - endv) < 1e-9 else "      "}: skies {len(v):3d}, read {len(v) - len(st):3d}, '
                    f'stopped {len(st):3d} (share {len(st) / len(v):.2f}); by clause '
                    + ', '.join(f'{c} {n}' for c, n in cl.items() if n))
        out('  pooled, the three registered truths (N, CT1, CT08):')
        for val in vals:
            v = [r for w in REGISTERED for r in sky[w].values() if keyf(r) == val]
            if not v:
                continue
            st = [r for r in v if r['status'] == 'stop']
            cl = {c: sum(c in r['stopped_by'] for r in st) for c in CLAUSES}
            out(f'    node {g(val):>5s}{" (end)" if abs(val - endv) < 1e-9 else "      "}: skies {len(v):3d}, read {len(v) - len(st):3d}, '
                f'stopped {len(st):3d} (share {len(st) / len(v):.2f}); by clause '
                + ', '.join(f'{c} {n}' for c, n in cl.items() if n))

    split_table('TABLE 2. Stops against the truth node of the COMPANION SCALE the sky was drawn with (close bin)', kw_of, kwvals, KW_END)
    split_table('TABLE 3. Stops against the truth node of the SECOND WIDTH the sky was drawn with (close bin; the width truths '
                '-wq/-wl have their own wide-bin width, not used here)', ws_of, wsvals, WS_END)

    out('')
    out('TABLE 4. Joint: companion scale x second width truth nodes, stopped / skies (and kw_stop, ws_stop among them)')
    for grp, ws_ in (('registered (N, CT1, CT08)', REGISTERED), ('all 15 truths', TRUTHS)):
        out(f'  {grp}:')
        for kv in kwvals:
            cells = []
            for wv in wsvals:
                v = [r for w in ws_ for r in sky[w].values() if kw_of(r) == kv and ws_of(r) == wv]
                if v:
                    st = [r for r in v if r['status'] == 'stop']
                    cells.append(f'ws {g(wv)}: {len(st)}/{len(v)} (kw {sum("kw_stop" in r["stopped_by"] for r in st)}, '
                                 f'ws {sum("ws_stop" in r["stopped_by"] for r in st)})')
            out(f'    kw {g(kv):>4s}: ' + '; '.join(cells))

    out('')
    out('TABLE 5. Stops against the drawing half of the sky (half A for even k, B for odd)')
    for w in TRUTHS:
        s = []
        for d0 in (0, 1):
            v = [r for r in sky[w].values() if r['d'] == d0]
            s.append(f'half {"AB"[d0]}: stopped {sum(r["status"] == "stop" for r in v)} of {len(v)}')
        out(f'  {w:10s} ' + '; '.join(s))

    # ---------------------------------------------------------------- TABLE 6: shares on the end node
    out('')
    out('TABLE 6. The stored posterior share on the end node, STOPPED skies only (larger share of the two halves where both '
        'fired; one share where one half fired). Read skies: NOT STORED (no share is kept for a sky that was read).')
    for w in TRUTHS:
        st = [r for r in sky[w].values() if r['status'] == 'stop']
        rows = []
        for c, endkey, lab in (('kw_stop', ('high', KW_END), 'kw high end 1.4'), ('ws_stop', ('high', WS_END), 'ws high end 0.2')):
            for grp, sel in (('truth on the end node', True), ('truth off the end node', False)):
                endv = KW_END if c == 'kw_stop' else WS_END
                tv = kw_of if c == 'kw_stop' else ws_of
                sh = [larger_share(r, c).get(endkey) for r in st if (abs(tv(r) - endv) < 1e-9) == sel]
                sh = [x for x in sh if x is not None]
                if sh:
                    nh = [len({dd['half'] for dd in r['stop_detail'] if dd['kind'] == c and dd['end'] == endkey[0]})
                          for r in st if (abs(tv(r) - endv) < 1e-9) == sel and larger_share(r, c).get(endkey) is not None]
                    rows.append(f'{lab}, {grp}: {stat(sh)}; fired in both halves {sum(x == 2 for x in nh)} of {len(nh)}')
        oth = Counter((dd['kind'], dd['end'], dd['value']) for r in st for dd in r['stop_detail']
                      if not (dd['kind'] in ('kw_stop', 'ws_stop') and dd['end'] == 'high'))
        if oth:
            rows.append('other fired (clause, end, value): ' + ', '.join(f'{k} x{n}' for k, n in sorted(oth.items(), key=str)))
        out(f'  {w}:' + ('' if rows else ' no stop'))
        for x in rows:
            out(f'    {x}')

    # ---------------------------------------------------------------- TABLE 7: words, letters, T of read skies
    out('')
    out('TABLE 7. Read skies: words and letters by the truth node (words: ' + ' / '.join(WORDS) + '; letters: '
        + ' / '.join(LETTERS) + ' as stored, conjunction on the sky in its one direction)')
    for w in TRUTHS:
        out(f'  {w}:')
        for nm, keyf, vals, endv in (('scale', kw_of, kwvals, KW_END), ('second width', ws_of, wsvals, WS_END)):
            for val in vals:
                v = [r for r in sky[w].values() if r['status'] == 'read' and keyf(r) == val]
                if not v:
                    continue
                out(f'    {nm} {g(val):>5s}{" (end)" if abs(val - endv) < 1e-9 else ""}: read {len(v):3d}; words '
                    + '/'.join(str(sum(r['word'] == x for r in v)) for x in WORDS) + '; letters '
                    + '/'.join(str(sum(bool(r[x]) for r in v)) for x in LETTERS))

    out('')
    out('TABLE 8. The statistic T (question 2): read skies per truth, and by the companion-scale node; stopped skies: T NOT '
        'STORED (None in every stopped sky; the step stops before the read), so no comparison is made and nothing is recomputed')
    for w in TRUTHS:
        v = [r['T'][0] for r in sky[w].values() if r['status'] == 'read']
        out(f'  {w:10s} read: T {stat(v)}')
        for kv in kwvals:
            vk = [r['T'][0] for r in sky[w].values() if r['status'] == 'read' and kw_of(r) == kv]
            if vk:
                out(f'    scale {g(kv):>4s}: T {stat(vk)}')

    # ---------------------------------------------------------------- inputs, end hashes
    h1 = {p: sha(p) for p in inputs}
    changed = [p for p in inputs if h0[p] != h1[p]]
    out('')
    check('inputs-unchanged', not changed, f'the {len(inputs)} inputs (with {", ".join(FROZEN)}) hashed at start and end, '
          'identical' + (f'; CHANGED: {changed}' if changed else ''))
    out('')
    out('INPUTS (SHA-256 at the start of the run)')
    for p in inputs:
        out(f'  {p} {h0[p]}')
    nf = sum(not ok for _, ok in CHECKS)
    t1 = datetime.datetime.now(datetime.timezone.utc)
    out('')
    out(f'checks: {len(CHECKS) - nf} of {len(CHECKS)} PASS' + (f'; FAILED: {[n for n, ok in CHECKS if not ok]}' if nf else ''))
    out(f'run ended {t1.strftime("%Y-%m-%dT%H:%M:%SZ")} (UTC); program SHA-256 {prog_sha}')
    text = '\n'.join(LINES) + '\n'
    for bad in (os.path.abspath('.'), os.path.basename(os.path.expanduser('~')), 'private/', 'private\\'):
        if bad.lower() in text.lower():
            sys.exit(f'refused: the output would hold {bad!r}; nothing written')
    with open(OUT, 'w', encoding='utf-8', newline='\n') as f:
        f.write(text)
    print(f'wrote {OUT}; checks {len(CHECKS) - nf} of {len(CHECKS)} PASS')
    return 0 if nf == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
