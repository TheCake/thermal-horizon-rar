"""WB1: what two runs of the g queue were handed after the wrapper had been
edited mid-queue (2026-12-17). Writes data/dr4_wb1_checks_midrun.txt
(refuses to overwrite). No GPU; no table and no log of the queue is read.

The queue of the g ids (calcs/dr4_wb1.sh startv4, from commit a558c36) was
still starting runs when calcs/dr4_wb1_run.py was edited for the next
configuration (a new switch WB1_FPMLOW, default empty). The runs g730w20p404
and g730w20p505 started after that edit; g730w20p303 before it (control).
For each id this script computes what the wrapper hands to the fit script:
the transformed source of calcs/stage9i_finealpha.py, the T3_FPMX it sets,
the WB1 values it reads and the environment it passes; once with the
wrapper and model module of a558c36 (a scratch copy made by git show into a
temporary directory, removed at the end) and once with the working tree.
The environment of each id is taken from the dry listing of calcs/dr4_wb1.sh
at a558c36 (also a scratch copy).

Usage (repository root): py -X utf8 calcs/dr4_wb1_checks_midrun.py
"""
import datetime
import difflib
import hashlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile

REF = 'a558c36'
IDS = ('g730w20p404', 'g730w20p505', 'g730w20p303')
OUT = 'data/dr4_wb1_checks_midrun.txt'
RUN_UTC = {'g730w20p404': '12:52:52', 'g730w20p505': '12:53:07'}
KIN = r'''
import hashlib, io, json, os, sys
codedir, envfile, outp, repo = sys.argv[1:5]
for ln in io.open(envfile, encoding='utf-8'):
    k, v = ln.rstrip('\n').split('=', 1)
    os.environ[k] = v
os.chdir(repo)
sys.path.insert(0, os.path.join(repo, 'calcs'))
sys.path.insert(0, codedir)
import dr4_wb1_run as R
assert os.path.dirname(os.path.abspath(R.__file__)) == os.path.abspath(codedir)
e = R.env()
src, fpmx = R.build(R.S9I, False, e=e)
io.open(outp + '.src', 'w', encoding='utf-8', newline='\n').write(src)
env = {k: v for k, v in sorted(os.environ.items())
       if k.startswith(('T3', 'WB1_', 'S4QG'))}
json.dump(dict(sha=hashlib.sha256(src.encode('utf-8')).hexdigest(),
               fpmx=fpmx, wb1=e, env=env),
          io.open(outp + '.json', 'w', encoding='utf-8'))
'''


def git(*a):
    r = subprocess.run(['git', *a], capture_output=True)
    assert r.returncode == 0, (a, r.stderr[-300:])
    return r.stdout


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    os.chdir(root)
    if os.path.exists(OUT):
        sys.exit(f'{OUT} exists; refusing to overwrite')
    L = []
    P = L.append
    tmp = tempfile.mkdtemp(prefix='wb1midrun_')
    try:
        old = os.path.join(tmp, 'ref')
        os.mkdir(old)
        for m in ('dr4_wb1_run.py', 'dr4_wb1_model.py', 'dr4_wb1.sh'):
            io.open(os.path.join(old, m), 'wb').write(
                git('show', f'{REF}:calcs/{m}'))
        kin = os.path.join(tmp, 'kin.py')
        io.open(kin, 'w', encoding='utf-8').write(KIN)
        mt = datetime.datetime.fromtimestamp(
            os.path.getmtime('calcs/dr4_wb1_run.py'), datetime.timezone.utc)
        same_model = io.open(os.path.join(old, 'dr4_wb1_model.py'), 'rb') \
            .read() == io.open('calcs/dr4_wb1_model.py', 'rb').read()
        now = datetime.datetime.now(datetime.timezone.utc)
        P(f"dr4_wb1_checks_midrun, {now:%Y-%m-%dT%H:%M:%SZ}")
        P("What happened: the queue of the g ids (calcs/dr4_wb1.sh startv4, "
          f"started from commit {REF}) was still starting runs when "
          "calcs/dr4_wb1_run.py was edited for the next configuration (a new "
          "switch WB1_FPMLOW, default empty). Two runs, g730w20p404 and "
          "g730w20p505, started after that edit and loaded the edited "
          "wrapper; g730w20p303 started before it (control).")
        P("What is compared, per id: the source of calcs/stage9i_finealpha.py "
          "as the wrapper transforms it, the T3_FPMX it sets, the WB1 values "
          "it reads and the environment it passes, once with the wrapper and "
          f"model module of {REF} (a scratch copy of {REF}) and once with the "
          "working tree. The environment of each id is that of the dry "
          f"listing of calcs/dr4_wb1.sh at {REF}. Nothing is run on the GPU; "
          "no table and no log of the queue is read.")
        P(f"calcs/dr4_wb1_model.py byte for byte as at {REF}: {same_model}")
        P(f"calcs/dr4_wb1_run.py last modified {mt:%Y-%m-%d %H:%M:%S} UTC; "
          f"the two runs started at {RUN_UTC['g730w20p404']} and "
          f"{RUN_UTC['g730w20p505']} UTC: after it "
          f"{mt.strftime('%H:%M:%S') < min(RUN_UTC.values())}")
        P("")
        allok = True
        for i in IDS:
            r = subprocess.run(['bash', os.path.join(old, 'dr4_wb1.sh'),
                                'dry', i], capture_output=True, text=True)
            envl = [ln.strip() for ln in r.stdout.splitlines()
                    if ln.startswith('    ') and ln.strip().split('=')[0]
                    .startswith(('T3', 'WB1_'))
                    and not ln.strip().startswith('T3_TAG=')]
            envl.append(f'T3_TAG=wb1{i}')
            ef = os.path.join(tmp, f'env_{i}.txt')
            io.open(ef, 'w', encoding='utf-8', newline='\n').write(
                '\n'.join(envl) + '\n')
            res = {}
            for nm, cd in (('ref', old), ('now', os.path.join(root, 'calcs'))):
                op = os.path.join(tmp, f'{nm}_{i}')
                q = subprocess.run([sys.executable, '-X', 'utf8', kin, cd, ef,
                                    op, root], capture_output=True, text=True)
                assert q.returncode == 0, q.stderr[-500:]
                res[nm] = json.load(io.open(op + '.json', encoding='utf-8'))
                res[nm]['src'] = io.open(op + '.src', encoding='utf-8').read()
            a, b = res['ref'], res['now']
            extra = {k: v for k, v in b['wb1'].items() if k not in a['wb1']}
            common = all(a['wb1'][k] == b['wb1'][k] for k in a['wb1'])
            eq = (a['sha'] == b['sha'] and a['fpmx'] == b['fpmx']
                  and a['env'] == b['env'] and common
                  and all(v == '' for v in extra.values()))
            allok &= eq
            P(f"id {i}")
            P(f"  environment passed (T3 and WB1 variables of the queue): "
              f"{len(a['env'])} values")
            for k in sorted(a['env']):
                P(f"    {k}={a['env'][k]}")
            P(f"  transformed source SHA-256  {REF} {a['sha']}")
            P(f"                              now     {b['sha']}   equal: "
              f"{a['sha'] == b['sha']}")
            P(f"  T3_FPMX                     {REF} {a['fpmx']!r}  now "
              f"{b['fpmx']!r}   equal: {a['fpmx'] == b['fpmx']}")
            P(f"  environment passed          equal: {a['env'] == b['env']}")
            P(f"  WB1 values read             common keys equal: {common}; "
              f"only in the present wrapper: {extra} (printed in the run's "
              f"console, not passed to the fit script)")
            P(f"  KERNEL INPUTS EQUAL: {eq}")
            if a['src'] != b['src']:
                P("  unified diff of the transformed sources (first 60 lines):")
                for ln in list(difflib.unified_diff(
                        a['src'].splitlines(), b['src'].splitlines(),
                        REF, 'now', lineterm=''))[:60]:
                    P('    ' + ln)
            P("")
        P(f"all three ids: kernel inputs equal: {allok}")
    finally:
        shutil.rmtree(tmp)
    io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
    print('\n'.join(L))
    print(f"written {OUT}")


if __name__ == '__main__':
    main()
