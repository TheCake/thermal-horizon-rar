# -*- coding: utf-8 -*-
"""
WB3 SMOKE RUN (a trial, not a gate): mock skies of the error rates read in full on the merged tables at H0 67.4, one
process per registered truth, before the error-rate gate is registered and run. Each sky is made exactly as the
gate's rates_part makes it in WB3 mode (calls the decision program's own rates_part for one sky at a time): truth =
one joint draw of the 67.4 close-pair posterior (computed here as b1 computes it, box (0, 0.35); b1's own run needs
73.0 too), the wide-bin offset cycling -0.10, 0, +0.10 by k, the sky's one direction by k, the edge rule as coded.
SEEDS OUTSIDE EVERY REGISTERED RANGE (WB2's below 2.0e8; WB3's gate 1.02e9 to below 1.2e9): base 1.6e9 (N), 1.8e9
(CT1), 2.0e9 (CT08), so no gate sky is previewed. Writes only data/dr4_wb3_smoke_<truth>.txt (one line per sky, as it
goes) and, with `summary`, data/dr4_wb3_smoke.txt. Stops before the next sky when the file named by --stop exists or
at the UTC time --until (HH:MM), finishing the sky in progress.
Run: py -X utf8 calcs/dr4_wb3_smoke.py <N|CT1|CT08> --stop <file> --until 09:35 ; py -X utf8 calcs/dr4_wb3_smoke.py summary
"""
import sys
import os
sys.dont_write_bytecode = True
import argparse
import datetime
import time

ROOT = os.getcwd()
assert os.path.isfile(os.path.join(ROOT, 'calcs', 'dr4_wb3_smoke.py')), 'run from the repository root'
sys.path.insert(0, os.path.join(ROOT, 'calcs'))
BASES = dict(N=1_600_000_000, CT1=1_800_000_000, CT08=2_000_000_000)
WRONG_WORD = dict(N='LIKE THE LAW', CT1='LIKE NEWTON', CT08='LIKE NEWTON')
WRONG_LET = dict(N=('DETECTION', 'SUPPORT'), CT1=('LIMIT',), CT08=('LIMIT',))


def now():
    return datetime.datetime.now(datetime.timezone.utc)


def run(which, stop, until):
    out_p = f'data/dr4_wb3_smoke_{which}.txt'
    if os.path.exists(out_p):
        sys.exit(f'{out_p} exists; nothing is overwritten')
    os.environ.pop('WB3_AS_WB2', None)
    _argv = sys.argv
    sys.argv = [_argv[0]]
    import dr4_wb3_decide as D
    sys.argv = _argv
    F = D.F
    D.PRINT['quiet'] = True
    assert not D.WB3_ID
    D.RUN['cls'] = 'real'      # the data side refuses the real close pairs to another class; nothing here writes through D
    D.SEED['rates'] = BASES[which]
    hh, mm = map(int, until.split(':'))
    t_end = now().replace(hour=hh, minute=mm, second=0, microsecond=0)
    cfg = D.cfg_of('q')
    counts, _, meta = D.load_data('data/dr4_wb1_data_B1.npz', 'data/dr4_wb1_data_B1_pairs.csv')
    h, r = cfg['hs'][0], D.NESTED
    halves, cq = D.unit_tables(cfg, h, r)
    Hc = D.H_of(counts, bins=(0,))
    box = (D.FC_LO0, D.FC_HI0)
    fpm_fix = D.asdr4_fpm_nodes(cfg, F.prolog(dict(cfg, settings=('as DR4',)))[0])
    pairs, lp = D.box_pairs(box, cfg)
    POST = {}
    for g in ('A', 'B'):
        Lw = [F.per_bin(Hc, halves[g][w], nread=len(cfg['amps'])) for w in cfg['weights']]
        for a in cfg['truth_amps']:
            POST[(h, r, g, a)] = D.close_posterior(Lw, cfg, cfg['amps'].index(a), box, pairs, fpm_fix)
    args = argparse.Namespace(b1_result=dict(posterior=POST, box=box), b1_sha='smoke (not a b1 result)',
                              nref=D.NREF['rates'], ngof=D.N_GOF)
    last = {}
    js = D.judge_sky

    def judge_rec(*a, **k):
        res = js(*a, **k)
        last['j'] = res
        return res
    D.judge_sky = judge_rec
    with open(out_p, 'w', encoding='utf-8', newline='\n') as fo:
        fo.write(f'# WB3 smoke run, truth {which}, seed base {BASES[which]}, program SHA-256 {D.PROGRAM_SHA}, start '
                 f'{now():%Y-%m-%d %H:%M:%S} UTC\n')
        fo.flush()
        k = 0
        while not os.path.exists(stop) and now() < t_end:
            last.clear()
            t1 = time.time()
            x = D.rates_part(args, cfg, which, k, k + 1)[0]
            dt = time.time() - t1
            t = x.get('truth') or {}
            j = last.get('j') or {}
            lets = [L for L in ('DETECTION', 'SUPPORT', 'LIMIT') if x.get(L)]
            fo.write('\t'.join([f'truth={which}', f'k={k}', f'half={"AB"[k % 2]}', f'delta={x["delta"]:+.2f}',
                                f'scale={t.get("kw")}', f'width={t.get("ws")}', f'status={x["status"]}',
                                f'clauses={",".join(x.get("stopped_by") or []) or "-"}',
                                f'T={x["T"][0] if x.get("T") else "-"}', f'pN={j.get("pN", "-")}', f'pL={j.get("pL", "-")}',
                                f'word={x["word"]}', f'side={x.get("side_word")}', f'letters={",".join(lets) or "-"}',
                                f'sec={dt:.0f}']) + '\n')
            fo.flush()
            bad = [n for n, ok in F.CHECKS if not ok]
            if bad:
                fo.write(f'# STOP: failed checks {bad}\n')
                break
            k += 1
        fo.write(f'# end {now():%Y-%m-%d %H:%M:%S} UTC after {k} skies\n')


def summary():
    import statistics
    out_p = 'data/dr4_wb3_smoke.txt'
    if os.path.exists(out_p):
        sys.exit(f'{out_p} exists; nothing is overwritten')
    L = ['WB3 SMOKE RUN SUMMARY (a trial, not a gate; seeds outside every registered range; H0 67.4, merged tables, '
         'each sky in its one direction as the gate reads it)']
    for w in ('N', 'CT1', 'CT08'):
        p = f'data/dr4_wb3_smoke_{w}.txt'
        if not os.path.isfile(p):
            L.append(f'{w}: not run')
            continue
        rows = [dict(kv.split('=', 1) for kv in ln.rstrip('\n').split('\t')) for ln in open(p, encoding='utf-8')
                if not ln.startswith('#')]
        rd = [x for x in rows if x['status'] == 'read']
        st = [x for x in rows if x['status'] == 'stop']
        words = {k: sum(x['word'] == k for x in rows) for k in ('LIKE NEWTON', 'LIKE THE LAW', 'LIKE NEITHER', 'UNDECIDED')}
        lets = {L_: sum(L_ in x['letters'].split(',') for x in rows) for L_ in ('DETECTION', 'SUPPORT', 'LIMIT')}
        ww = sum(x['word'] == WRONG_WORD[w] for x in rows)
        wl = sum(any(L_ in x['letters'].split(',') for L_ in WRONG_LET[w]) for x in rows)
        Ts = sorted(float(x['T']) for x in rd)
        secs = [float(x['sec']) for x in rd]
        clauses = {}
        for x in st:
            for c in x['clauses'].split(','):
                clauses[c] = clauses.get(c, 0) + 1
        L.append(f'{w}: drawn {len(rows)}, stopped {len(st)} ({clauses or "none"}), read {len(rd)}; words '
                 + ', '.join(f'{k} {v}' for k, v in words.items()) + '; letters ' + ', '.join(f'{k} {v}' for k, v in lets.items())
                 + f'; WRONG words ({WRONG_WORD[w]}) {ww}, WRONG letters ({"/".join(WRONG_LET[w])}) {wl}; T min / median / max '
                 + (f'{Ts[0]:+.2f} / {statistics.median(Ts):+.2f} / {Ts[-1]:+.2f}' if Ts else '-')
                 + (f'; seconds per read sky median {statistics.median(secs):.0f}' if secs else ''))
    with open(out_p, 'w', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'summary':
        summary()
    else:
        ap = argparse.ArgumentParser()
        ap.add_argument('which', choices=list(BASES))
        ap.add_argument('--stop', required=True)
        ap.add_argument('--until', default='09:35')
        a = ap.parse_args()
        run(a.which, a.stop, a.until)
