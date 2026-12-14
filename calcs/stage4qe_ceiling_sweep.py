"""Stage 4QE: which stored outputs of model scripts were last written before the noise term of
the model's selection ceiling changed from 1.4142 to 2.0 times the per-axis error?

The change is commit 662e4af (2026-10-11 20:37 +0200: the line CS_CEIL of every model script).
The stage found that the stratified tables of stages 9I and 9J (committed the day before) and the
model median of stage 7K-a (written that afternoon) had not been run again after it. This script
searches the repository history for other such outputs, so that the statement in Paper 1 has a
list behind it.

Method (history only; file times on disk are not used, so anyone with the repository gets the
same list):
  1. model scripts = calcs/*.py that carry a line 'CS_CEIL = ';
  2. their outputs = tracked files under data/ whose name starts with the script's stage key
     (the part of the script's name before the first underscore) followed by '_' or '.';
  3. for each such file the time of the last commit that changed it; listed if that commit is
     older than the change;
  4. beside each listed file: the ledger rows (LEDGER.csv) that name it in their script or output
     column, with their status, and whether Paper 1 names the file.
A file of an earlier model generation (written before corrections 22 and 23 of 2026-10-09) is
older than the change as well; the column 'generation' separates the two cases: 'interim' =
last written between the commit that introduced the term 1.4142 (1b123f6) and the change,
'earlier' = before that.

Run from the repository root:  py -X utf8 calcs/stage4qe_ceiling_sweep.py
Output: data/stage4qe_ceiling_sweep.txt
"""
import csv
import glob
import io
import os
import re
import subprocess
import sys

OUT = 'data/stage4qe_ceiling_sweep.txt'
CHANGE, INTRO = '662e4af', '1b123f6'


def git(*a):
    return subprocess.run(['git', *a], capture_output=True, text=True, encoding='utf-8').stdout


def ctime(rev):
    return int(git('show', '-s', '--format=%ct', rev).strip())


t_change, t_intro = ctime(CHANGE), ctime(INTRO)
tracked = set(git('ls-files', 'data').split('\n'))
scripts = []
for f in sorted(glob.glob('calcs/*.py')):
    s = io.open(f, encoding='utf-8', errors='replace').read()
    if re.search(r'^CS_CEIL = ', s, re.M):
        scripts.append(f.replace('\\', '/'))
ledger = list(csv.DictReader(io.open('LEDGER.csv', encoding='utf-8', newline='')))
paper = io.open('papers/paper1_wide_binaries.md', encoding='utf-8').read()

L = []
P = L.append
P('STAGE 4QE: stored outputs of model scripts last committed before the change of the selection ceiling')
P(f'the change: commit {CHANGE} ({git("show", "-s", "--format=%ci", CHANGE).strip()}); the term 1.4142 entered with '
  f'commit {INTRO} ({git("show", "-s", "--format=%ci", INTRO).strip()})')
P(f'model scripts with a line CS_CEIL: {len(scripts)}')
rows = []
for sc in scripts:
    key = os.path.basename(sc)[:-3].split('_')[0]
    outs = sorted(p for p in tracked if re.match(r'data/' + re.escape(key) + r'[_.]', p))
    for o in outs:
        t = git('log', '-1', '--format=%ct|%ci|%h', '--', o).strip()
        if not t:
            continue
        ct, ci, h = t.split('|')
        if int(ct) < t_change:
            gen = 'interim' if int(ct) >= t_intro else 'earlier'
            led = [f"{r['id']} ({r['status']})" for r in ledger
                   if os.path.basename(o) in (r.get('output') or '') or os.path.basename(o) in (r.get('note') or '')]
            rows.append((gen, ci, h, o, sc, led, os.path.basename(o) in paper))
seen = set()
P('')
P('generation | last commit | file | script | ledger rows naming the file | named in Paper 1')
n_int = 0
for gen, ci, h, o, sc, led, inp in sorted(rows):
    if o in seen:
        continue
    seen.add(o)
    if gen == 'interim':
        n_int += 1
    P(f"{gen} | {ci} {h} | {o} | {sc} | {'; '.join(led) or '-'} | {'yes' if inp else 'no'}")
P('')
P(f'files listed: {len(seen)}; of the interim generation (model of corrections 22 and 23 with the term 1.4142): {n_int}')
P("Reading: an 'interim' file is an output of the corrected model made with the earlier term; its numbers are")
P("those of a ceiling the model no longer has unless the run was repeated under another name. An 'earlier' file")
P('belongs to a model generation before corrections 22 and 23 and is not a statement about the present model.')
io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
sys.stdout.write('\n'.join(L[-4:]) + '\n')
