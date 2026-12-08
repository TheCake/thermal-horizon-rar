"""DR4 Test 3, descriptive read: identity checks of the two co-read
switches of the builder, T3_QMEM=edr3 and T3_PLX=dr4
(calcs/dr4_t3_spec_D.md, sections 2 and 3 and the addition of 2026-12-08
on the switches).

Every array of t3_load('dr4', 'table') and of its strata is hashed
(SHA-256 over dtype, shape and bytes), under T3_MATCH=src T3_VEL=pull:

  B  both switches unset, against the reference hashes in
     data/dr4_t3_switch_ref.json (arrays made with the code of commit
     eef621b, before the switches existed), on the EDR3 data in pull
     format (data/dr4_t3_pull_edr3) and on the real pulls;
  C  T3_QMEM=edr3 on the EDR3 data in pull format against unset;
  D  T3_PLX=dr4 on the EDR3 data in pull format against unset;
  E  T3_QMEM=edr3 on the real pulls against unset: only the quality
     statistic and what is built from it may differ.

Pass mark (spec D section 3): no array differs in B, C and D. The
parallax switch is never run on the real pulls here.

    py -X utf8 calcs/dr4_t3_switch_check.py            (the checks)
    py -X utf8 calcs/dr4_t3_switch_check.py --dump     (hashes as JSON)
    py -X utf8 calcs/dr4_t3_switch_check.py --ref      (writes the
        reference with the two modules as they are in commit eef621b)
"""
import hashlib
import io
import json
import os
import subprocess
import sys
import time

REAL, STANDIN = 'data/dr4_t3_pull', 'data/dr4_t3_pull_edr3'
REF = 'data/dr4_t3_switch_ref.json'
OUT = 'data/dr4_t3_switch_check.txt'
QKEYS = ('qual', 'Q_')                # E: the only keys that may differ
BEFORE = 'eef621b'                    # last commit without the switches
L = []


def P(s=''):
    print(s)
    L.append(s)


def dump():
    import numpy as np
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    if os.environ.get('T3_SWITCH_CODE'):      # --ref: the older modules
        sys.path.insert(0, os.environ['T3_SWITCH_CODE'])
    from astropy.io import fits
    import dr4_t3_loader as LDR
    d = fits.open(LDR.CATALOGUE, memmap=False)[1].data
    real_out = sys.stdout
    sys.stdout = io.StringIO()            # the build's lines: kept apart
    Ld = LDR.t3_load('dr4', 'table', d=d)
    Q = LDR.t3_strata(Ld)
    said, sys.stdout = sys.stdout.getvalue(), real_out
    out = {}
    for k, v in Ld.items():
        if isinstance(v, np.ndarray):
            out[k] = v
        elif isinstance(v, list):
            for i, a in enumerate(v):
                out[f'{k}_{i}'] = np.asarray(a)
        elif isinstance(v, dict) and k == 'rows':
            for n, a in v.items():
                out[f'rows_{n}'] = np.asarray(a)
        else:
            out[f'meta_{k}'] = np.array(json.dumps(v, sort_keys=True,
                                                   default=str))
    for k, v in Q.items():
        if v is None:
            continue
        for i, a in enumerate(v):
            if isinstance(a, list):
                for j, b in enumerate(a):
                    out[f'Q_{k}_{i}_{j}'] = np.asarray(b)
            else:
                out[f'Q_{k}_{i}'] = np.asarray(a)
    h = {k: hashlib.sha256(str((a.dtype.str, a.shape)).encode()
                           + np.ascontiguousarray(a).tobytes()).hexdigest()
         for k, a in out.items()}
    print(json.dumps(dict(hashes=h, pairs=int(Ld['ok'].sum()),
                          said=[s for s in said.split('\n') if s.strip()])))


def run(pulldir, **sw):
    if os.path.normpath(pulldir) == os.path.normpath(REAL) and sw.get('T3_PLX'):
        raise SystemExit('refused: T3_PLX on the real pulls')
    env = dict(os.environ, T3_MATCH='src', T3_VEL='pull', T3_PULLDIR=pulldir)
    for k in ('T3_QMEM', 'T3_PLX'):
        env.pop(k, None)
    env.update(sw)
    r = subprocess.run([sys.executable, '-X', 'utf8', __file__, '--dump'],
                       env=env, capture_output=True, text=True,
                       encoding='utf-8')
    if r.returncode:
        raise SystemExit(f'dump failed ({pulldir}, {sw}): {r.stderr[-400:]}')
    return json.loads(r.stdout.strip().split('\n')[-1])


def diff(a, b):
    ka, kb = set(a['hashes']), set(b['hashes'])
    return sorted(ka ^ kb) + sorted(k for k in ka & kb
                                    if a['hashes'][k] != b['hashes'][k])


def main():
    if '--dump' in sys.argv:
        return dump()
    if '--ref' in sys.argv:
        import tempfile
        tmp = tempfile.mkdtemp()
        for f in ('dr4_t3_build.py', 'dr4_t3_loader.py'):
            src = subprocess.run(['git', 'show', f'{BEFORE}:calcs/{f}'],
                                 capture_output=True, check=True).stdout
            open(os.path.join(tmp, f), 'wb').write(src)
        os.environ['T3_SWITCH_CODE'] = tmp
    s0, r0 = run(STANDIN), run(REAL)
    if '--ref' in sys.argv:
        io.open(REF, 'w', encoding='utf-8', newline='\n').write(json.dumps(
            dict(standin=s0['hashes'], real=r0['hashes']), indent=0,
            sort_keys=True) + '\n')
        print('reference written:', REF)
        return 0
    ok = True
    P("DR4 Test 3, descriptive read: identity checks of the builder "
      "switches T3_QMEM and T3_PLX, "
      + time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()))
    ref = json.load(io.open(REF, encoding='utf-8'))
    for name, got, want in (('EDR3 data in pull format', s0, ref['standin']),
                            ('real pulls', r0, ref['real'])):
        bad = diff(got, dict(hashes=want))
        ok &= not bad
        P(f"B both switches unset, {name} ({got['pairs']} pairs): "
          f"{len(got['hashes']) - len(bad)} of {len(want)} arrays equal to "
          f"the reference -> {'PASS' if not bad else 'FAIL ' + str(bad)}")
    for tag, sw in (('C T3_QMEM=edr3', dict(T3_QMEM='edr3')),
                    ('D T3_PLX=dr4', dict(T3_PLX='dr4'))):
        got = run(STANDIN, **sw)
        bad = diff(got, s0)
        ok &= not bad
        P(f"{tag}, EDR3 data in pull format: "
          f"{len(got['hashes']) - len(bad)} of {len(s0['hashes'])} arrays "
          f"equal to unset -> {'PASS' if not bad else 'FAIL ' + str(bad)}")
        for s in got['said']:
            P("    " + s)
    got = run(REAL, T3_QMEM='edr3')
    bad = diff(got, r0)
    other = [k for k in bad if not k.startswith(QKEYS)]
    ok &= not other
    P(f"E T3_QMEM=edr3, real pulls: {len(bad)} arrays differ from unset "
      f"(the quality statistic, its strata and pools); others differing: "
      f"{other} -> {'PASS' if not other else 'FAIL'}")
    for s in got['said']:
        P("    " + s)
    P()
    P(f"checks of this script: {'PASS' if ok else 'FAIL'}")
    io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
