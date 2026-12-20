"""WB2 tables: the identity proof of the new queue (calcs/dr4_wb2_tables.sh,
calcs/dr4_wb2_tables_run.py, calcs/dr4_wb2_tables_queue.py) against WB1's
queue of set q, field by field. Run through calcs/dr4_wb2_tables_dry.sh,
which collects the dry outputs into a temporary directory (argument).
Writes data/dr4_wb2_tables_dry.txt (overwrites only that file). No fit is
run; no file of WB1 is written; no table is opened beyond one WB1 table read
to show the finished-table checks pass on a known-good table.

Checks:
  I1 WB1's grids (dr4_wb1_real_queue.py grids q) and WB2's differ only in WTS.
  I2 for each H and P: the environment WB2's queue exports for wb2q<H>w20rnp<P>
     equals, field by field, the one WB1's queue exports for q<H>w20rnp<P>
     (its dry mode), the one WB1's log recorded at the start of that id
     (data/dr4_wb1_real.log), and WB1's wrapper's real_env (plus WB1R_*).
  I3 for each H and P and W in 25, 30: WB2's environment differs from WB1's
     w20 environment in T3_ETAWR only (1.05,0.25 / 1.05,0.30); seeds
     (T3_SEEDX, T3_CELLS) by WB1's rule.
  I4 the built fit source: WB1's wrapper build for wb1q674w20rnp31 and WB2's
     plan for w20, w25, w30 have one SHA-256; WB2's configuration line at w20
     equals the line WB1's run printed in its console (wrapper name and tag aside).
  I5 names: no existing file in data/ carries a wb2q tag or a dr4_wb2_tables
     queue name; the 24 tags are distinct from every WB1 tag.
  I6 the finished-table checks of verify pass on WB1's table wb1q674w20rnp31 (w 20).
"""
import glob
import hashlib
import io
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import dr4_wb1_real_run as RR                                   # noqa: E402
import dr4_wb2_tables_queue as Q2                               # noqa: E402
import dr4_wb2_tables_run as N                                  # noqa: E402

T = sys.argv[1]
OUT = 'data/dr4_wb2_tables_dry.txt'
L = []
FAIL = []


def P(s=''):
    print(s, flush=True)
    L.append(s)


def chk(name, ok, detail):
    P(f'{name}: {"PASS" if ok else "FAIL"} - {detail}')
    if not ok:
        FAIL.append(name)


def rd(n):
    return io.open(os.path.join(T, n), encoding='utf-8', errors='replace').read()


def parse_dry(text):
    out = {}
    for ln in text.splitlines():
        m = re.match(r'^(\S+) tag (\S+): (.*)$', ln)
        if m and '=' in m.group(3):
            out[m.group(1)] = dict(kv.split('=', 1) for kv in m.group(3).split())
    return out


P('WB2 tables: identity of the new queue against WB1 set q (calcs/dr4_wb2_tables_dry.sh)')
P(rd('rc.txt').strip())
P()
# I1
ng =dict(x.split('=', 1) for x in rd('new_grids.txt').replace("WTS='25 30'", "WTS='25_30'").split())
og = dict(x.split('=', 1) for x in rd('old_grids.txt').replace("WTS='10 15 20'", "WTS='10_15_20'").split())
diff = sorted(k for k in set(og) | set(ng) if og.get(k) != ng.get(k))
chk('I1 grids', diff == ['WTS'], f'WB1 {og}; WB2 {ng}; differing fields {diff}')

# I2
old = parse_dry(rd('old_dry.txt'))
new = parse_dry(rd('new_dry.txt'))
log = io.open('data/dr4_wb1_real.log', encoding='utf-8').read().splitlines()
P()
for h in ('674', '730'):
    for p in ('31', '101', '202', '303', '404', '505'):
        o = old.get(f'q{h}w20rnp{p}')
        n = new.get(f'wb2q{h}w20rnp{p}')
        st = [ln for ln in log if f' start q{h}w20rnp{p} tag wb1q{h}w20rnp{p} (' in ln]
        lg = dict(kv.split('=', 1) for kv in st[-1].split(' (', 1)[1].rstrip(' )').split()) if st else None
        re_ = RR.real_env(f'wb1q{h}w20rnp{p}', __import__('dr4_wb1_real').GRID_Q)
        re_.update(WB1R_ADIR=Q2.ADIR, WB1R_ERR='real', WB1R_KEEP='pull', WB1R_QUAL='dr4')
        ne = N.wb2_env(f'wb2q{h}w20rnp{p}', __import__('dr4_wb1_real').GRID_Q)
        ne.update(WB1R_ADIR=Q2.ADIR, WB1R_ERR='real', WB1R_KEEP='pull', WB1R_QUAL='dr4')
        ok = o is not None and n is not None and lg is not None and o == n == lg == re_ == ne
        d = sorted(k for k in set(o or {}) | set(n or {}) if (o or {}).get(k) != (n or {}).get(k))
        chk(f'I2 H{h} P{p} w20', ok, f'{len(n or {})} fields equal in WB2 dry, WB1 dry, WB1 log '
            f'({"found" if st else "MISSING"}), WB1 real_env, WB2 wb2_env' if ok else f'differing {d}')
        if h == '674' and p == '31':
            for k in sorted(n):
                P(f'    {k:12s} WB1-dry={o.get(k)!s:40s} WB1-log={lg.get(k)!s:40s} WB2-dry={n.get(k)}')
# I3
P()
for w in ('25', '30'):
    for h in ('674', '730'):
        for p in ('31', '101', '202', '303', '404', '505'):
            o = old.get(f'q{h}w20rnp{p}', {})
            n = new.get(f'wb2q{h}w{w}rnp{p}', {})
            d = sorted(k for k in set(o) | set(n) if o.get(k) != n.get(k))
            seed_ok = (n.get('T3_CELLS') == f'{p}:BE'
                       and n.get('T3_SEEDX') == (None if p in ('31', '101') else p))
            chk(f'I3 H{h} P{p} w{w}', d == ['T3_ETAWR'] and n.get('T3_ETAWR') == f'1.05,0.{w}'
                and seed_ok, f'differs from WB1 q{h}w20rnp{p} in {d}: {o.get("T3_ETAWR")} -> '
                f'{n.get("T3_ETAWR")}; T3_CELLS={n.get("T3_CELLS")}, T3_SEEDX={n.get("T3_SEEDX")}')
# I4
P()
import dr4_wb1_run as R                                         # noqa: E402
for k, twin in (('plan20', 'q674w20rnp31'), ('plan25', 'q674w20rnp31'), ('plan30', 'q730w20rnp505')):
    e = {x: old[twin].get(x, R.DEFAULTS[x]) for x in R.WB1_KEYS}
    src, fx = RR.build(R.S9I, False, e=e, tag='wb1' + twin)
    sha1 = hashlib.sha256(src.encode('utf-8')).hexdigest()
    m = re.search(r'source SHA-256 ([0-9a-f]{64})', rd(f'{k}.txt'))
    chk(f'I4 source {k}', m is not None and m.group(1) == sha1,
        f'WB1 wrapper build for wb1{twin} {sha1}; WB2 {k} {m.group(1) if m else None}')
con = sorted(glob.glob('data/dr4_wb1_real_console_wb1q674w20rnp31_*Z.txt'))
c1 = [ln for ln in io.open(con[-1], encoding='utf-8').read().splitlines()
      if ln.startswith('dr4_wb1_real_run: ')] if con else []
c2 = [ln for ln in rd('plan20.txt').splitlines() if ln.startswith('dr4_wb2_tables_run: ')]
a1 = c1[0].replace('dr4_wb1_real_run: ', '').replace('tag wb1q674w20rnp31', 'tag X') if c1 else None
a2 = c2[0].replace('dr4_wb2_tables_run: ', '').replace('tag wb2q674w20rnp31', 'tag X') if c2 else None
chk('I4 configuration line', a1 is not None and a1 == a2,
    f'WB1 console {con[-1] if con else "MISSING"} vs WB2 plan w20: '
    + ('equal' if a1 == a2 else f'\n    WB1 {a1}\n    WB2 {a2}'))
for k in ('plan25', 'plan30'):
    ln = [x for x in rd(f'{k}.txt').splitlines() if x.startswith('PLAN ')]
    P(f'    {ln[0] if ln else k + ": NO PLAN LINE"}')
# I5
P()
hit = [x for x in os.listdir('data') if 'wb2q' in x or x.startswith('dr4_wb2_tables')
       and x not in ('dr4_wb2_tables_dry.txt',)]
tags = Q2.ids('all')
chk('I5 names', not hit and len(set(tags)) == 24 and not any(t.startswith('wb1') for t in tags)
    and all(not os.path.exists(f) for t in tags for f in Q2.Q.files_of(t, Q2.parse(t)[2])),
    f'existing files with a wb2q tag or a WB2 queue name: {hit or "none"}; 24 distinct tags, '
    f'none of WB1 (wb1q...); WB1 log not used by WB2 (WB2 log {Q2.LOG})')
st = [ln.split(': ')[-1] for ln in rd('new_list.txt').splitlines() if ln.startswith('wb2q')]
chk('I5 list', len(st) == 24 and set(st) == {'todo'}, f'WB2 queue list: {len(st)} ids, states {sorted(set(st))}')
# I6
P()
cons = sorted(glob.glob('data/dr4_wb1_real_console_wb1q674w20rnp31_*Z.txt'))
why = Q2.check_files('wb1q674w20rnp31', '20', '31', cons)
chk('I6 table checks on a WB1 table', not why, f'wb1q674w20rnp31: {why or "every check passes"}')
P()
P(f'VERDICT: {"PASS" if not FAIL else "FAIL"} ({len(FAIL)} failed: {FAIL})' )
P('Only difference of the new runs from WB1 set q: T3_ETAWR (the eccentricity weight), the tag '
  '(wb2q...), and the queue files (data/dr4_wb2_tables.*).')
with io.open(OUT, 'w', encoding='utf-8', newline='\n') as f:
    f.write('\n'.join(L) + '\n')
sys.exit(1 if FAIL else 0)
