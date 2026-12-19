"""WB1: THE CHAIN REHEARSAL (the end-to-end run on mock skies of PREREG-DR4-WB1.md,
Section 0; owned by the data side's author). The real code paths of the four programs
in sequence, in the REHEARSAL CLASS, on MOCK PAIRS:

  1  pull A stand-in      the candidate list (v4) with forecast errors and the
                          catalogue's EDR3 ruwe, kept_pairs.csv by the pull
                          script's own kept_pairs(), MANIFEST.sha256; no motion
  2  gate A (rehearsal)   calcs/dr4_wb1_data.py gate_A_lines, letter f, marker
  3  builder              the real path of calcs/dr4_wb1_real_run.py as a
                          rehearsal (WB1R_REHEARSE=1) on that directory, up to
                          the kernel inputs (no fit); the stand-in TABLES of
                          the later steps are the forecast tables of the
                          first list (letter f), as in the other rehearsals
  4-12 PER SKY (a Newtonian sky and a sky of the law, both at the noise truth
       of the setting 'as DR4'; then a short third case, a Newtonian sky at
       the corner of least noise (lowest factor, second width 0), where the
       close-pair step must STOP and no later step can be started):
  4  a SYNTHETIC manifest and stand-in pulls A, B1, B2 whose pairs per
     stratum and separation bin are exactly those stored with the first
     list's tables (letter f), so that every counts check passes for the
     same reason it will on the real run (tables and pairs from one
     manifest); gate A of that directory (rehearsal)
  6  decision mark2 (and its repeat and resolve if NEAR) and its gate
     (PREREG-DR4-WB1.md, Section 6; a stand-in by this script while the decision program
     writes none, said so)
  5  data side B1 (after the mark-2 gate: gates A and mark2, PREREG-DR4-WB1.md, Section 2)
  7  decision b1 -> gate B1 (rehearsal); a STOP ends the sky (no gate B1);
     there is no rebuild (PREREG-DR4-WB1.md, Section 4), and a REBUILD verdict is a failure
  8  decision mark3 ref/reach (12 processes) and combine -> the third gate;
     NEAR: the repeats and resolve; not PASS: the decision program's
     SYNTHETIC INPUT 3 (a PASS copy and its gate), said so
  8b decision rates (the fast route, PREREG-DR4-WB1.md, Section 10): a part of a
     registered truth and one of an eccentricity truth, and the combine, which
     must write no gate while the truths are incomplete
  8c the gate of the error rates (synthetic input 4b in the form of the decision
     program's write_gate): the pull script's gate_ok in both classes and its B2
     condition (refused without the gate, accepted with a real-class gate)
  9  data side B2         calcs/dr4_wb1_data.py unblind, rehearsal class,
                          with the decision program's gates
 10a the read without --gate-rates: refused before its attempt file
 13a the further readings (mode others) before the read: refused
 10  decision read (with --test4csv, --gate-mark3 and --gate-rates); 10b its
     bootstrap form C, the second reading binding, one upward letter
 11  Test 4 rehearsal read on the data side's _test4.csv, with the refusals
     of a real-class data file and of a gate without the rehearsal marker;
     the outcome must be one of the three words
 12  decision cells with Test 4's outcome file (for an upward candidate also
     refused without the file and with a file of another test4_csv_sha256)
 13  decision others after the read: its own result, flags only, no cell, the
     read's and the cells' results unchanged
Sky sets (WB1_CHAIN_SKIES): asdr4 (default: Newton, law, corner), up, law, nc
(Newton and corner).
On the Newtonian sky, probes (a-c), (c), (e): mark 2 given a candidate list
in the real list file's form; b1 and the read on a real-class data file.
Every hand-over is checked by its CONSUMER (the data side's load_data for the
data files, gate_ok and gate_kind for the gates; the slot steps' own checks).
A slot whose command is not yet given is reported as OPEN; where a later step
needs its product (gates B1 and mark 3), a rehearsal stand-in gate is written
by this script and named so.

THE SKIES (steps 4-12). Cell counts drawn by the decision program's own
mock_sky from the first list's tables (boost table H674, weight 0.15, half
A) at its centre truth with the nuisance nodes of its 'as DR4' setting (the
truth its own chain rehearsal uses), amplitude 0 (Newton) or 1 (the law);
per stratum and bin the tables' stored count of that stratum and bin
(asserted); exact values inside each cell (speed flat in ln v,
angle flat, separation flat in ln s inside its bin) by the Test 4 program's
pairs_from_cells. Each pair is then made a SYNTHETIC catalogue row: both
stars at the same right ascension, the separation along declination,
parallax 10 mas, G = 10 for both, separation sep_AU = 1000 s; motions of
star 1 zero and of star 2 the vector that gives the drawn speed and angle
through the data side's own arithmetic; no radial velocity (DR4 and
catalogue values none). Identifiers are SYNTHESIZED for the rehearsal class
(EDR3 and DR4 source_id 9e17 + 2k, + 2k + 1); the candidate list is named
`rehearsal-synthetic` and its SHA-256 is that of these identifiers. The
strata come from a synthetic ruwe (block q of the quartile rule) that the
pull script's kept_pairs() turns back into the drawn strata (asserted).
The builder steps 1-3 run on the stand-in of the candidate list (v4), as
the builder's acceptance check; the tables the later steps read are the
first list's (letter f), as in the other programs' rehearsals.
MOCK PAIRS ONLY: no velocity of the catalogue or of any archive pull is
read; the development set (the 14,070 pairs already read) is not touched.
Seed fixed (MOCK_SEED).

Usage (repository root):
  py -X utf8 calcs/dr4_wb1_chain_rehearsal.py <new scratch dir> [<output>]
      -> data/dr4_wb1_chain_rehearsal.txt (refuses to overwrite)
No GPU, no network, no fit, no commit; writes only into the scratch
directory and the output file.
"""
import io
import json
import os
import shlex
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
OUT = 'data/dr4_wb1_chain_rehearsal.txt'
MOCK_SEED = 20261218
LETTER = 'f'

# The commands of the other programs' steps, in the rehearsal class. Each is
# a list of argument strings with the placeholders {tmp}, {data_B1},
# {pairs_B1}, {data_all}, {pairs_all}, {test4_csv}, {gate_B1}, {gate_mark3},
# {mark2}, {b1}, {mark3}, {read}, {test4_out}; None = OPEN (to be supplied by
# the program's author through the coordinator).
SLOTS = {
    'mark2': None,       # decision program, rehearsal mark 2
    'b1': None,          # decision program, rehearsal b1 on {data_B1} {pairs_B1}
    'mark3': None,       # decision program, rehearsal mark 3 -> {gate_mark3}
    'read': None,        # decision program, rehearsal read on {data_all} {pairs_all}
    # Test 4, rehearsal class (its author, 2026-12-17 night): reads {data_all}
    # and the _test4.csv beside it; exit 0 (a word) or 2 (outcome NONE) both
    # write the outcome file; exit 3 = refused by the lock, nothing written
    'test4': ['calcs/dr4_wb1_test4.py', 'rehearse', '{t4dir}', 'f',
              '{data_all}', '{gate_A}', '{gate_mark2}', '{gate_B1}', '{gate_mark3}'],
    'cells': None,       # decision program, rehearsal cells on {read} {test4_out}
}
NEEDS = {
    'mark2': 'the rehearsal-class mark2 command; its result file name',
    'b1': 'a rehearsal b1 that reads the data side npz through its meta '
          '(the data side\'s keys, class rehearsal) and writes its gate '
          'B1 with first line "kind: B1", second line the rehearsal marker, '
          '"list: f", list_sha256 and manifest_sha256 of pull B1, last line PASS, '
          'at a path this script gives ({gate_B1})',
    'mark3': 'the same for the third gate ({gate_mark3}, "kind: mark3")',
    'read': 'a rehearsal read on {data_all} {pairs_all}; its result file name',
    'test4': 'a REHEARSAL read mode of the Test 4 program (no WB1_T4_READ, '
             'letter f, result outside data/ or named rehearsal) on {test4_csv}, '
             'writing test4_csv_sha256 of the file it read; gates checked per '
             '(A against pull A\'s manifest, B1 and mark 3 against pull B1\'s)',
    'cells': 'rehearsal cells comparing the Test 4 file\'s test4_csv_sha256 with '
             'the data side\'s meta',
}
L_, RES, SCRUB = [], [], []
CREATED_ATT = []      # the decision program's rehearsal read-attempt files this run created
PROBE_DIRS = []       # the directories of the real-class files made to test refusals


def att_of(npz):
    """the decision program's read-attempt file for a data file (its
    attempt_path_of, class rehearsal: data/, prefix, the npz's SHA-256)"""
    import hashlib
    return os.path.join(ROOT, 'data', 'dr4_wb1_decide_rehearsal_read_attempt_'
                        + hashlib.sha256(open(npz, 'rb').read()).hexdigest() + '.txt')


def scrub(s):
    s = str(s)
    for x in SCRUB:
        s = s.replace(x, '<scratch>')
    home = os.path.expanduser('~')
    for x in (home, home.replace(os.sep, '/')):
        s = s.replace(x, '<home>')
    return s


def P(s=''):
    s = scrub(s)
    print(s, flush=True)
    L_.append(s)


def step(name, ok, detail=''):
    RES.append((name, ok))
    word = {True: 'PASS', False: 'FAIL', None: 'OPEN', 'LONG': 'LONG'}[ok]
    P(f"{name} {word}: {detail}")


class SynCat:
    """a synthetic catalogue (dict of float64 arrays) with the attributes the
    data side uses (columns.names, len, item access)"""

    def __init__(self, cols):
        import types
        self._c = cols
        self.columns = types.SimpleNamespace(names=list(cols))

    def __getitem__(self, k):
        return self._c[k]

    def __len__(self):
        return len(next(iter(self._c.values())))


DRAW = r"""
import sys, numpy as np
out, ai, seed, kind = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
sys.argv = ['x']
sys.path.insert(0, 'calcs')
import dr4_wb1_decide as Dd
cfg = dict(Dd.cfg_of('f', True), hs=(674,))
halves, cq = Dd.unit_tables(cfg, 674, Dd.NESTED)
ctx0 = Dd.context(cfg, 'mark2')
nd0 = Dd.F.setting_nodes(cfg, ctx0['nodes'], 'as DR4', 0.0)[0]
t = ctx0['truths'][0]
tr = dict(ic=t['ic'], iw=t['iw'], **nd0)
if kind == 'corner':
    tr = dict(tr, ws=0, node={q: (0, tr['node'][q][1]) for q in tr['node']})
if kind == 'asdr4up':
    tr = dict(tr, node={q: (max(tr['node'][q][0], 1), tr['node'][q][1]) for q in tr['node']})
c, pl = Dd.mock_sky(halves['A'][0.15], dict(tr, a=ai), cq, seed)
np.savez(out, counts=c, truth=np.array(repr(dict(tr, a=ai))))
"""


def draw_sky(ai, rng, sdir, kind='asdr4'):
    """the cell counts of one sky drawn by the DECISION PROGRAM's own mock_sky
    from the first list's tables (boost table H674, weight 0.15, half A) at
    its centre truth with the nuisance nodes of its 'as DR4' setting (the
    truth its own chain uses), amplitude ai; exact values inside the cells by
    Test 4's pairs_from_cells. -> (pairs dict, stored counts, truth text)"""
    import dr4_wb1_test4 as T4
    cq, why = T4.stored_counts(T4.CFG['f'])
    assert cq is not None, why
    out = os.path.join(sdir, 'sky_counts.npz')
    env = {k: v for k, v in os.environ.items() if not k.startswith(('WB1', 'T3', 'S4QG'))}
    t0 = time.time()
    r = subprocess.run([sys.executable, '-X', 'utf8', '-c', DRAW, out, str(ai),
                        str(776001 + ai), kind], cwd=ROOT, capture_output=True, text=True,
                       env=env, timeout=STEP_LIMIT)
    assert r.returncode == 0, r.stderr[-400:]
    with np.load(out) as z:
        c = np.asarray(z['counts'], dtype=np.int64)
        truth = str(z['truth'])
    for q in range(4):
        assert np.array_equal(c[q].reshape(4, -1).sum(axis=1), cq[q]), 'counts'
    H = {q: c[q].reshape(-1) for q in range(4)}
    dd = T4.pairs_from_cells(rng, H, 'lnv')
    node = (f"the decision program's mock_sky at its centre truth, setting 'as DR4'"
            + {'corner': " moved to the corner of least noise (lowest factor, second width 0)",
               'asdr4up': " with every noise factor at the stand-in grid's lowest node (1.2) "
                          "moved one node up (1.5): 1.2 is the lowest node of the first "
                          "list's tables but not of the real grid, which has 0.9 below it"
               }.get(kind, '') + ", "
            f"{truth} ({time.time() - t0:.0f} s)")
    return dd, cq, node


def synth_pulls(sdir, dd, rng):
    """the synthetic list, catalogue, pull A directory (kept_pairs.csv by the
    pull script's own kept_pairs()) and pull B1/B2 directories of one sky"""
    from astropy.table import Table
    import dr4_t3_loader as LDR
    import dr4_wb1_data as D
    import dr4_wb1_pull as PULL
    import dr4_wb1_real as W
    n = len(dd['q'])
    k = np.arange(n)
    i1 = (900000000000000000 + 2*k).astype(np.int64)
    i2 = i1 + 1
    rows = k.copy()
    plx = np.full(n, 10.0)
    G = np.full(n, 10.0)
    s = np.asarray(dd['s_kau'], dtype=np.float64)
    sep = s*1e3
    s_kau = sep/1e3
    dec1 = np.full(n, 10.0)
    dec2 = dec1 + sep*plx/1e3/3600.0
    ra = np.full(n, 180.0)
    nanv = np.full(n, np.nan)
    cat = SynCat(dict(source_id1=i1, source_id2=i2, parallax1=plx, parallax2=plx, sep_AU=sep,
                      phot_g_mean_mag1=G, phot_g_mean_mag2=G, ra1=ra, ra2=ra,
                      dec1=dec1, dec2=dec2, dr2_radial_velocity1=nanv,
                      dr2_radial_velocity2=nanv, dr2_radial_velocity_error1=nanv,
                      dr2_radial_velocity_error2=nanv, pmra1=np.zeros(n),
                      pmra2=np.zeros(n), pmdec1=np.zeros(n), pmdec2=np.zeros(n)))
    sb = W.sbin_of(s_kau)
    assert np.array_equal(sb, dd['sbin']), 'a drawn separation left its bin'
    # strata: block q of the quartile rule
    q = dd['q'] - 1
    ruwe = np.empty(n)
    for qq in range(4):
        m = np.nonzero(q == qq)[0]
        ruwe[m] = 1.0 + qq + 0.5*np.arange(len(m))/max(len(m), 1)
    assert np.array_equal(W.strata_of(ruwe, W.edges_of(ruwe)), q), \
        'the stored counts per stratum are not those of the quartile rule'
    adir = os.path.join(sdir, 'pull_A_rehearsal')
    os.makedirs(adir)
    star = np.arange(2*n)
    sid = np.empty(2*n, dtype=np.int64)
    sid[0::2], sid[1::2] = i1, i2
    ru = np.empty(2*n)
    ru[0::2], ru[1::2] = ruwe, 0.9
    t = Table({'pair': star//2, 'star': star, 'edr3_source_id': sid,
               'source_id': sid, 'pmra_error': np.full(2*n, 0.02),
               'pmdec_error': np.full(2*n, 0.02), 'ruwe': ru,
               'astrometric_gof_al': np.zeros(2*n)})
    t.write(os.path.join(adir, 'pullA.vot'), format='votable')
    with io.open(os.path.join(adir, 'counterparts.csv'), 'w', encoding='utf-8',
                 newline='\n') as f:
        f.write('pair,star,edr3_source_id,source_id,reason\n')
        for j in range(2*n):
            f.write(f"{j//2},{j},{sid[j]},{sid[j]},\n")
    lsha = D.sha_ids(i1, i2)
    io.open(os.path.join(adir, 'list.txt'), 'w', encoding='utf-8',
            newline='\n').write(f"list: rehearsal-synthetic\nlist_sha256: {lsha}\n"
                                 f"match: STAND-IN (chain rehearsal, synthetic)\n")
    io.open(os.path.join(adir, 'REHEARSAL.txt'), 'w', encoding='utf-8',
            newline='\n').write(W.MARK + '\n')
    D.write_kept(adir, t, np.arange(2*n, dtype=np.int64), PULL.ids_upload(i1, i2),
                 s_kau)
    PULL.write_manifest(adir)
    K = W.read_kept(adir)
    assert np.array_equal(K['stratum'], q) and np.array_equal(K['sep_bin'], sb)
    # motions: star 1 at rest, star 2 the drawn speed and angle
    MG = G + 5*np.log10(np.maximum(plx, 1e-6)) - 10
    Mt = np.interp(MG, LDR.MG_T, LDR.MS_T) + np.interp(MG, LDR.MG_T, LDR.MS_T)
    amp = np.asarray(dd['vt'])*(0.9417*np.sqrt(Mt/s_kau))*plx/4.74047
    g = np.deg2rad(np.asarray(dd['gam_deg']))
    pmx, pmy = amp*np.sin(g), amp*np.cos(g)
    bd = {}
    for mode in ('B1', 'B2'):
        sel, _, _, _ = PULL.b_pairs(mode, i1, i2, s_kau)
        pp = np.nonzero(sel)[0]
        st_ = np.concatenate([2*pp, 2*pp + 1])
        o = np.argsort(st_)
        st_ = st_[o]
        pr_ = st_//2
        two = st_ % 2 == 1
        cols = dict(star=st_, source_id=sid[st_],
                    pmra=np.where(two, pmx[pr_], 0.0),
                    pmdec=np.where(two, pmy[pr_], 0.0),
                    parallax=plx[pr_], radial_velocity=np.full(len(st_), np.nan),
                    radial_velocity_error=np.full(len(st_), np.nan))
        bdir = os.path.join(sdir, f'pull_{mode}_rehearsal')
        os.makedirs(bdir)
        Table(cols).write(os.path.join(bdir, 'pullB.vot'), format='votable')
        io.open(os.path.join(bdir, 'reconcile.txt'), 'w', encoding='utf-8',
                newline='\n').write('stand-in (chain rehearsal)\nCOMPLETE\n')
        io.open(os.path.join(bdir, 'REHEARSAL.txt'), 'w', encoding='utf-8',
                newline='\n').write(W.MARK + '\n')
        PULL.write_manifest(bdir)
        bd[mode] = bdir
    return dict(rows=rows, i1=i1, i2=i2, cat=cat, adir=adir, bd=bd, lsha=lsha)


def stand_in_gate(path, kind, list_sha, man):
    """a rehearsal gate written by THIS script for an open slot"""
    import dr4_wb1_data as D
    import dr4_wb1_real as W
    D.write_gate(path, [f'kind: {kind}', W.MARK,
                        f'gate {kind}: STAND-IN of the chain rehearsal (the '
                        f'decision program\'s slot is open)', f'list: {LETTER}',
                        f'list_sha256: {list_sha}', f'manifest_sha256: {man}',
                        'PASS'])


def run_cmd(args):
    t0 = time.time()
    r = subprocess.run([sys.executable, '-X', 'utf8'] + args, cwd=ROOT,
                       capture_output=True, text=True, timeout=600)
    return r, time.time() - t0


def test4_step(fill, meta_all, tmp, label):
    """the Test 4 slot: its refusals of inputs of the wrong class (this
    script makes them, as the producer of its inputs) and its outcome file
    against the hash this script wrote into the meta"""
    import shutil
    import dr4_wb1_real as W
    cmd = SLOTS['test4']
    c = []
    # (1) a real-class data file (the rehearsal file's meta with class real,
    # list q, no marker; its _test4.csv beside it) must be refused
    vdir = os.path.join(tmp, 't4_refuse_real')
    os.makedirs(vdir)
    PROBE_DIRS.append(vdir)
    vnpz = os.path.join(vdir, 'variant_real_data_all.npz')
    with np.load(fill['data_all']) as z:
        mt = json.loads(str(z['meta']))
        mt.update({'class': 'real', 'list': 'q',
                   'jobs': {'A': [{'job_id': 'stand-in'}]}})
        mt.pop('marker')
        np.savez(vnpz, counts=z['counts'], pairs=z['pairs'],
                 meta=np.array(json.dumps(mt, sort_keys=True)))
    shutil.copyfile(fill['test4_csv'], vnpz[:-4] + '_test4.csv')
    NL = chr(10)
    # its status file in the data side's form, class real, so that only the
    # class decides the refusal
    io.open(vnpz[:-4] + '_status.txt', 'w', encoding='utf-8', newline=NL).write(
        NL.join(['status: DONE', 'class: real', 'list: q',
                   f"list_sha256: {mt['list_sha256']}", 'mode: unblind-B2',
                   f'npz_sha256: {W.sha_file(vnpz)}',
                   f"pairs_csv_sha256: {mt['pairs_csv_sha256']}",
                   f"test4_csv_sha256: {mt['test4_csv_sha256']}"]) + NL)
    r, dt = run_cmd([a.format(**dict(fill, t4dir=vdir, data_all=vnpz))
                     for a in cmd])
    left = sorted(os.listdir(vdir))
    c.append((f'a real-class data file: exit {r.returncode} ({last_msg(r.stdout)[:90]}), '
              f'files written besides the inputs: {len(left) - 3}',
              r.returncode == 3 and len(left) == 3))
    # (2) a gate without the rehearsal marker must be refused
    gdir = os.path.join(tmp, 't4_refuse_gate')
    os.makedirs(gdir)
    g_nm = os.path.join(gdir, 'rehearsal_gate_B1_nomarker.txt')
    lines = io.open(fill['gate_B1'], encoding='utf-8').read().splitlines()
    io.open(g_nm, 'w', encoding='utf-8', newline='\n').write(
        '\n'.join(x for x in lines if x != W.MARK) + '\n')
    r, dt = run_cmd([a.format(**dict(fill, t4dir=gdir, gate_B1=g_nm))
                     for a in cmd])
    left = sorted(os.listdir(gdir))
    c.append((f'gate B1 without the rehearsal marker: exit {r.returncode}, '
              f'files written: {len(left) - 1}',
              r.returncode == 3 and len(left) == 1))
    # (3) the rehearsal read itself
    r, dt = run_cmd([a.format(**fill) for a in cmd])
    outp = fill['test4_out']
    lines = io.open(outp, encoding='utf-8').read().splitlines() \
        if os.path.exists(outp) else []
    oc = [x for x in lines if x.startswith('outcome:')]
    hs = [x.split(':', 1)[1].strip() for x in lines
          if x.startswith('test4_csv_sha256:')]
    c.append((f'the rehearsal read: exit {r.returncode} in {dt:.0f} s; '
              f'outcome lines {oc}; test4_csv_sha256 equal to the meta: '
              f'{hs == [meta_all["test4_csv_sha256"]]}',
              r.returncode == 0 and len(oc) == 1
              and oc[0][len('outcome:'):].strip() in ('supporting', 'silent',
                                                      'contradicting')
              and hs == [meta_all['test4_csv_sha256']]))
    step(f'11 Test 4 [{label}] (with the producer-side checks)', all(ok for _, ok in c),
         '; '.join(lab for lab, _ in c)
         + ('' if all(ok for _, ok in c) else f'; stderr {r.stderr[-300:]}'))
    return all(ok for _, ok in c)


# ------------------------------------------------ the decision program's steps
DECIDE = 'calcs/dr4_wb1_decide.py'
BASE = ['--list', 'f', '--alias', '--hs', '674']
# the smallest sizes of the decision program's rehearsal class (its SIZES,
# calcs/dr4_wb1_decide.py L2885, as its own chain uses them)
SIZES = ['--nref', '20', '--nmockboot', '8', '--nmockstop', '8', '--nres', '10',
         '--nboot', '20', '--ngof', '20']
STEP_LIMIT = 900          # s; a step that needs more is marked LONG
SHOW = ('VERDICT', 'B1:', 'RESOLVE', 'ELIGIB', 'status:', 'refus', 'exists',
        'CANDIDATE', 'PROVISIONAL', 'CELLS', 'needs', 'FAIL', 'STOP', 'LETTER')


def dstep(T, argv, env=None, cls=('--rehearsal',)):
    """one decision-program step as its own process, class rehearsal; -> (rc,
    stdout+stderr) or (None, '') if it ran past STEP_LIMIT (LONG)"""
    cmd = [sys.executable, '-X', 'utf8', DECIDE] + argv + list(cls) + ['--tmp', T]
    shown = ' '.join(a.replace(T, '<T>') for a in argv + list(cls) + ['--tmp', T])
    t0 = time.time()
    try:
        r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True,
                           encoding='utf-8', errors='replace', timeout=STEP_LIMIT,
                           env=dict({k: v for k, v in os.environ.items()
                                     if not k.startswith(('WB1', 'T3', 'S4QG'))},
                                    **(env or {})))
    except subprocess.TimeoutExpired:
        step('decide step', 'LONG', f'py -X utf8 {DECIDE} {shown}: more than '
             f'{STEP_LIMIT} s at the smallest sizes; to be run when the processor '
             f'is free')
        return None, ''
    txt = r.stdout + '\n' + r.stderr
    P(f"  $ py -X utf8 {DECIDE} {shown} -> exit {r.returncode} "
      f"({time.time() - t0:.0f} s)")
    for ln in txt.split('\n'):
        if any(x in ln for x in SHOW):
            P(f"      {ln.strip()[:220]}")
    if 'Traceback' in r.stderr:
        P('      ' + r.stderr.strip().split('\n')[-1][:220])
    return r.returncode, txt


def rp(T, name):
    return os.path.join(T, 'dr4_wb1_decide_rehearsal_' + name)


def rl(path):
    import pickle
    if not os.path.isfile(path):
        return {}
    with open(path, 'rb') as f:
        return pickle.load(f)


def last_msg(txt):
    ls = [x.strip() for x in txt.split('\n') if x.strip()]
    hit = [x for x in ls if 'refus' in x or 'FAIL' in x or 'Error' in x
           or 'dr4_wb1_decide:' in x]
    return (hit or ls or [''])[-1][:240]


def real_variant(prefix, out_prefix, which):
    """a copy of a rehearsal data file turned real-class (meta class real,
    list q, no marker, job records, class column real, hashes recomputed):
    for the consumers' class refusal"""
    import dr4_wb1_real as W
    for suf in ('_pairs.csv',) + (('_test4.csv',) if which == 'all' else ()):
        t = io.open(prefix + suf, encoding='utf-8').read().splitlines()
        io.open(out_prefix + suf, 'w', encoding='utf-8', newline='\n').write(
            '\n'.join([t[0]] + [x.rsplit(',', 1)[0] + ',real' for x in t[1:]]) + '\n')
    with np.load(prefix + '.npz') as z:
        mt = json.loads(str(z['meta']))
        mt.update({'class': 'real', 'list': 'q',
                   'jobs': {'A': [{'job_id': 'stand-in'}]},
                   'pairs_csv_sha256': W.sha_file(out_prefix + '_pairs.csv')})
        if which == 'all':
            mt['test4_csv_sha256'] = W.sha_file(out_prefix + '_test4.csv')
        mt.pop('marker')
        np.savez(out_prefix + '.npz', counts=z['counts'], pairs=z['pairs'],
                 meta=np.array(json.dumps(mt, sort_keys=True)))


RATES_PARTS = (('N', 0, 1), ('N-ecc', 0, 1))   # one sky of a registered truth, one of an eccentricity truth


def rates_chain(label, T, S, fill, cand_id, GA, flags2, manA, PULL, W):
    """8b: the error rates and their gate (PREREG-DR4-WB1.md, Section 10). The parts
    run through the decision program's own mode `rates` (class rehearsal, the
    smallest sizes); the combine judges the parts and writes the gate only when every
    truth of the gate is complete (200 or 50 skies) and PASS, which no rehearsal can
    reach: it must write no gate. The gate the later steps need is then written by
    this script in the form of the decision program's write_gate (kind, marker,
    list, list_sha256, manifest_sha256 = pull A's, result_sha256, PASS), named as
    synthetic input 4b as in the decision program's own chain; its hand-over is
    checked by the consumers: the pull script's gate_ok (both classes) and its B2
    condition, then the read (step 10)"""
    import hashlib
    ok_parts = True
    for which, k0, k1 in RATES_PARTS:
        rc, txt = dstep(T, ['rates', which, str(k0), str(k1)] + flags2 + SIZES)
        ok_parts &= rc == 0
        if rc is None:
            return False
    rc, txt = dstep(T, ['rates', 'combine', '--candidates', cand_id, '--gate-rates',
                        fill['gate_rates']] + GA + flags2 + SIZES)
    no_gate = not os.path.exists(fill['gate_rates'])
    said = [x.strip() for x in txt.split('\n') if 'GATE OF THE ERROR RATES' in x]
    step(f'8b [{label}] error rates: parts and combine', ok_parts and rc is not None and no_gate
         and bool(said) and 'STOP' in said[0],
         f"parts {', '.join(f'{w} {a}-{b}' for w, a, b in RATES_PARTS)} through `rates` "
         f"(exit 0: {ok_parts}); combine exit {rc}: {(said or ['(no gate line)'])[0][:150]}; "
         f"no gate written while the truths are incomplete: {no_gate}")
    if not no_gate:
        return False
    rsha = hashlib.sha256(b'synthetic input 4b (the chain rehearsal)').hexdigest()
    lines = ['kind: rates', W.MARK, f'list: {LETTER}', f'list_sha256: {S["lsha"]}',
             f'manifest_sha256: {manA}', f'result_sha256: {rsha}',
             'synthetic input 4b (the chain rehearsal): the combine of the error rates writes '
             'this gate only on complete truths', 'PASS']
    io.open(fill['gate_rates'], 'w', encoding='utf-8', newline='\n').write('\n'.join(lines) + '\n')
    # its real-class twin (no marker), in a probe directory of its own
    Tp = os.path.join(os.path.dirname(T), 'rates_probe')
    os.makedirs(Tp)
    PROBE_DIRS.append(Tp)
    g_real = os.path.join(Tp, 'variant_real_gate_rates.txt')
    io.open(g_real, 'w', encoding='utf-8', newline='\n').write(
        '\n'.join(x for x in lines if x != W.MARK) + '\n')
    a1 = PULL.gate_ok(fill['gate_rates'], S['lsha'], manA, kind='rates', rehearsal=True)
    a2 = PULL.gate_ok(fill['gate_rates'], S['lsha'], manA, kind='rates', rehearsal=False)
    a3 = PULL.gate_ok(g_real, S['lsha'], manA, kind='rates', rehearsal=True)
    a4 = PULL.gate_ok(g_real, S['lsha'], manA, kind='rates', rehearsal=False)
    a5 = PULL.gate_ok(fill['gate_rates'], S['lsha'], '0' * 64, kind='rates', rehearsal=True)
    # the pull script's own B2 condition on the gate of the error rates (its fixed
    # path pointed for this check at the probe directory, then restored): absent,
    # then present (real class, as the real B2 sees it)
    old_p, old_k = PULL.GATE_RATES, dict(PULL.GATE_KIND)
    g_cond = os.path.join(Tp, 'dr4_wb1_gate_rates.txt')

    def cond_rates():
        c = PULL.conditions('B2', cand_id, S['lsha'], S['adir'], S['bd']['B1'])
        hit = [ok for nm, ok in c if g_cond in nm]
        return hit[0] if len(hit) == 1 else None
    try:
        PULL.GATE_RATES = g_cond
        PULL.GATE_KIND[g_cond] = 'rates'
        c_absent = cond_rates()
        io.open(g_cond, 'w', encoding='utf-8', newline='\n').write(
            io.open(g_real, encoding='utf-8').read())
        c_real = cond_rates()
        os.remove(g_cond)
        io.open(g_cond, 'w', encoding='utf-8', newline='\n').write(
            io.open(fill['gate_rates'], encoding='utf-8').read())
        c_marked = cond_rates()
    finally:
        PULL.GATE_RATES = old_p
        PULL.GATE_KIND.clear()
        PULL.GATE_KIND.update(old_k)
    ok = (a1[0] and not a2[0] and not a3[0] and a4[0] and not a5[0]
          and c_absent is False and c_real is True and c_marked is False)
    step(f'8c [{label}] gate of the error rates: hand-over to the pull script', ok,
         f"the rehearsal gate (synthetic input 4b, in write_gate's form) by gate_ok: "
         f"rehearsal {a1[0] or a1[1]}, real class {a2[0] or a2[1][-40:]}; its real-class twin: "
         f"rehearsal {a3[0] or a3[1][-40:]}, real class {a4[0] or a4[1]}; another manifest: "
         f"{a5[0] or a5[1][-40:]}; the B2 condition on the gate of the error rates: absent "
         f"{c_absent}, real-class gate {c_real}, rehearsal gate {c_marked} (pull B2 refused "
         f"without it, accepted with it)")
    return ok


def decision_chain(label, sdir, S, fill, gates, pre_B1, pre_all, man1, D, PULL, W,
                   probe):
    """steps 6-12 of one sky with the decision program's commands of its
    own rehearsal commands (class rehearsal); returns nothing; every hand-over
    is checked from the consumer's side"""
    T = os.path.join(sdir, 'decide')
    os.makedirs(T)
    # the candidate list file IN THE REAL LIST'S FORM (comment header with the
    # identifier hash, then catalogue_row,source_id1,source_id2): no
    # workaround; the hand-over (a-c) is the list hash mark 2 records against
    # the identifier hash that gate A, the gates and the data meta name
    cand_id = os.path.join(sdir, 'rehearsal_candidates.csv')
    with io.open(cand_id, 'w', encoding='utf-8', newline='\n') as f:
        f.write(f"# rehearsal candidate list (synthetic); sha256 of sorted 'id1,id2' "
                f"lines: {S['lsha']}\ncatalogue_row,source_id1,source_id2\n")
        for k, (a, b) in enumerate(zip(S['i1'], S['i2'])):
            f.write(f"{k},{a},{b}\n")
    # 6 mark 2 (and its gate, PREREG-DR4-WB1.md, Section 6)
    GA = ['--gate-a', gates['A'], '--gate-mark2', gates['mark2']]
    rc, txt = dstep(T, ['mark2', '--candidates', cand_id] + GA + BASE + SIZES)
    if rc is None:
        return
    M2p = rp(T, 'mark2.pkl')
    M2 = rl(M2p)
    M2first = M2
    gate_first = os.path.isfile(gates['mark2'])     # a NEAR first run writes no gate
    if M2.get('verdict') == 'NEAR':
        dstep(T, ['mark2', '--repeat', '--candidates', cand_id] + GA + BASE + SIZES)
        dstep(T, ['resolve', 'mark2'] + GA + BASE + SIZES)
        M2 = rl(rp(T, 'mark2_resolved.pkl'))
    M2rep = rl(rp(T, 'mark2_repeat.pkl'))
    reps_on_disk = sorted(x for x in os.listdir(T) if x.startswith('dr4_wb1_decide_rehearsal_mark2_repeat')
                          and x.endswith('.pkl'))
    v = M2.get('verdict')
    if M2first.get('verdict') == 'NEAR' and v == 'PASS':
        M2p = rp(T, 'mark2_resolved.pkl')      # b1 reads the resolved result, as before
    gate_now = os.path.isfile(gates['mark2'])
    # the rule for each verdict (the rehearsal judges the mechanics; the power is judged
    # by the marks at full size): a gate if and only if the verdict is PASS; after a
    # NEAR first run exactly one repeat at the seed base raised by 500, then resolve;
    # the result file records the verdict
    rule = (M2first.get('status') == 'OK' and M2first.get('repeat') is False
            and v in ('PASS', 'STOP') and gate_now == (v == 'PASS')
            and M2first.get('list_sha256') == S['lsha'])
    if M2first.get('verdict') == 'NEAR':
        rule = rule and not gate_first and len(reps_on_disk) == 1 and M2rep.get('repeat') is True \
            and M2rep.get('base') == M2first.get('base', 0) + 500 and M2.get('kind') == 'mark2_resolved'
    else:
        rule = rule and not reps_on_disk and M2first.get('verdict') == v
    why = {k: x for k, x in (M2.get('words') or M2first.get('words') or {}).items()}
    synth2 = ''
    if v != 'PASS' and rule:
        # synthetic input 2 (private/t3_prep/wb1_synth_mark2_1219.py and the decision
        # program's own chain): a copy of the FIRST run's result with the verdict PASS,
        # and the rehearsal gate of mark 2 naming that copy, so that b1 can be rehearsed
        import hashlib
        import pickle
        M2p = rp(T, 'mark2_for_b1.pkl')
        with open(M2p, 'xb') as f:
            pickle.dump(dict(M2first, verdict='PASS',
                             synthetic=f'verdict {v} set to PASS for the b1 branch (synthetic input 2)'), f)
        sha2 = hashlib.sha256(open(M2p, 'rb').read()).hexdigest()
        io.open(gates['mark2'], 'x', encoding='utf-8', newline='\n').write('\n'.join([
            'kind: mark2', W.MARK, f"list: {M2first['cfg']['list']}",
            f"list_sha256: {M2first.get('list_sha256')}",
            f"manifest_sha256: {M2first.get('manifest_A')}", f'result_sha256: {sha2}',
            'synthetic input 2', 'PASS']) + '\n')
        synth2 = ('; the later steps of this sky run on SYNTHETIC INPUT 2 (a copy of the first '
                  'run\'s result with the verdict PASS and its rehearsal gate)')
    step(f'6 [{label}] mark 2 (its rule at its verdict) and the list hash (a-c)', rule,
         f"verdict of power mark 2 at the rehearsal sizes ({SIZES[1]} reference skies): {v} "
         f"(first run {M2first.get('verdict')}, repeats {len(reps_on_disk)}"
         + (f" at base {M2rep.get('base')} = {M2first.get('base')} + 500" if reps_on_disk else '')
         + f"; words {why}); a gate written: {gate_now} (only at PASS); status "
         f"{M2first.get('status')}; the candidate file in the real list's form (no "
         f"workaround); list_sha256 recorded by mark 2 = the identifier hash of gate A and "
         f"the meta: {M2first.get('list_sha256') == S['lsha']}{synth2}"
         + ('' if M2first.get('status') == 'OK' else f"; consumer's message: {last_msg(txt)}"))
    if not rule:
        return
    manA, _ = PULL.verify_manifest(S['adir'])
    g2_dec = [gates['mark2']] if os.path.isfile(gates['mark2']) else []
    if g2_dec:
        gl = io.open(g2_dec[0], encoding='utf-8').read().splitlines()
        ok2, why2 = PULL.gate_ok(g2_dec[0], S['lsha'], manA, kind='mark2', rehearsal=True)
        step(f"6 [{label}] gate mark2 (consumer: pull gate_ok, pull A's manifest)",
             ok2 and W.MARK in gl, f"{os.path.basename(g2_dec[0])}: {ok2 or why2}; "
             f"marker {W.MARK in gl}")
    else:
        stand_in_gate(gates['mark2'], 'mark2', S['lsha'], manA)
        step(f'6 [{label}] gate mark2', None,
             "the decision program wrote no mark-2 gate (not yet in its "
             "code); a rehearsal stand-in naming the list and pull A's manifest is "
             "written by this script so that the data side's B1 step can run")
    # 5 the data side B1 (after the mark-2 gate, PREREG-DR4-WB1.md, Section 2)
    D.unblind('unblind-B1', S['adir'], S['bd']['B1'], None, S['rows'], S['i1'],
              S['i2'], 'rehearsal-synthetic', S['lsha'], S['cat'], gates, pre_B1,
              rehearse=True, letter=LETTER)
    c, pr, mt = D.load_data(pre_B1 + '.npz', 'rehearsal', pre_B1 + '_pairs.csv')
    st = io.open(pre_B1 + '_status.txt', encoding='utf-8').readline().strip()
    step(f'5 [{label}] data side B1 (consumer of gates A and mark2)',
         c[:, 1:].sum() == 0 and st == 'status: DONE' and mt['list'] == LETTER,
         f"{len(pr)} close pairs; consumer load_data: accepted; {st}")
    if probe:
        # (c) b1 on a real-class data file must be refused
        Tc = os.path.join(sdir, 'decide_probe_class')
        os.makedirs(Tc)
        PROBE_DIRS.append(Tc)
        vr = os.path.join(Tc, 'variant_real_data_B1')
        real_variant(pre_B1, vr, 'B1')
        rc, txt = dstep(Tc, ['b1', '--data', vr + '.npz', '--pairs', vr + '_pairs.csv',
                             '--mark2', M2p, '--units', 'n', '--gate-b1',
                             os.path.join(Tc, 'g.txt')] + GA + BASE + SIZES)
        step(f'(c) [{label}] b1 on a real-class data file', rc not in (0, None)
             and not os.path.exists(os.path.join(Tc, 'g.txt')),
             f"exit {rc}, no gate; consumer's message: {last_msg(txt)}")
    # 7 b1 (first pass; a rebuild if asked)
    b1a = ['b1', '--data', pre_B1 + '.npz', '--pairs', pre_B1 + '_pairs.csv',
           '--mark2', M2p] + GA
    rc, txt = dstep(T, b1a + ['--units', 'n'] + BASE + SIZES)
    if rc is None:
        return
    B1p = rp(T, 'b1_n.pkl')
    B1a = rl(B1p)
    flags2, rec = BASE, []
    B1n = B1p
    note = ''
    if B1a.get('verdict') == 'REBUILD':
        step(f'7 [{label}] b1', False, f"b1 answered REBUILD {B1a.get('extension')}; "
             f"no rebuild exists in this test (PREREG-DR4-WB1.md, Section 4): an edge clause that needs "
             f"new tables must be a STOP")
        return
    B1x = rl(B1n)
    S['_b1'] = B1x.get('verdict')
    if B1x.get('verdict') == 'STOP':
        step(f'7 [{label}] b1', not os.path.exists(fill['gate_B1']),
             f"b1 STOP{note} (a verdict on this mock sky at rehearsal sizes; "
             f"{last_msg(txt)[:160]}); no gate B1 written: "
             f"{not os.path.exists(fill['gate_B1'])}; the chain of this sky ends here")
        return
    if B1x.get('verdict') != 'PASS':
        step(f'7 [{label}] b1', False, f"b1 of the nested units: {B1x.get('verdict')}; "
             f"{last_msg(txt)}")
        return
    # the gate B1 comes after all six units (the decision program writes it
    # only with --units all, on the one box)
    rc, txt = dstep(T, b1a + ['--units', 'all', '--gate-b1', fill['gate_B1']] + rec + flags2
                    + SIZES)
    B1all = rp(T, 'b1_all' + ('_rebuilt' if rec else '') + '.pkl')
    B1y = rl(B1all)
    g_ok = os.path.isfile(fill['gate_B1']) and PULL.gate_ok(
        fill['gate_B1'], S['lsha'], man1, kind='B1', rehearsal=True)[0]
    gl = io.open(fill['gate_B1'], encoding='utf-8').read().splitlines() \
        if os.path.isfile(fill['gate_B1']) else []
    step(f'7 [{label}] b1 and gate B1 (consumer: pull gate_ok)',
         B1y.get('verdict') == 'PASS' and g_ok and W.MARK in gl and 'list: f' in gl,
         f"b1 nested {B1x.get('verdict')}, all units {B1y.get('verdict')}{note}; gate B1 by "
         f"pull.gate_ok (kind B1, list hash, pull B1's manifest): {g_ok}; marker: "
         f"{W.MARK in gl}; 'list: f': {'list: f' in gl}"
         + ('' if B1y.get('verdict') == 'PASS' else f"; {last_msg(txt)}"))
    if B1y.get('verdict') != 'PASS' or not g_ok:
        return
    # 8 mark 3
    def m3(extra):
        for sub in ('ref', 'reach'):
            for r_ in ('n', '0', '1'):
                for d_ in ('0', '1'):
                    if dstep(T, ['mark3', sub, '674', r_, d_, '--b1', B1all] + extra
                             + flags2 + SIZES)[0] is None:
                        return False
        return dstep(T, ['mark3', 'combine', '--b1', B1all, '--gate-mark3',
                         fill['gate_mark3']] + extra + flags2 + SIZES)[0] is not None
    if not m3([]):
        return
    M3p = rp(T, 'mark3.pkl')
    M3 = rl(M3p)
    res = []
    if M3.get('verdict') == 'NEAR':
        if not m3(['--repeat']):
            return
        dstep(T, ['resolve', 'mark3', '--gate-mark3', fill['gate_mark3']] + flags2 + SIZES)
        if os.path.isfile(rp(T, 'mark3_resolved.pkl')):
            res = ['--resolved', rp(T, 'mark3_resolved.pkl')]
    synth3 = ''
    if M3.get('status') != 'OK' or 'meta' not in M3:
        step(f'8 [{label}] mark 3', False, f"no mark-3 result with status OK "
             f"({M3.get('status')}; see the mark3 steps above)")
        return
    if not os.path.isfile(fill['gate_mark3']):
        # synthetic input 3 of the decision program's own chain (its L3043-3054)
        M3s = dict(M3, verdict='PASS', synthetic='verdict set to PASS by the rehearsal (synthetic input 3)')
        M3p = rp(T, 'mark3_synthetic_pass.pkl')
        import pickle
        with open(M3p, 'wb') as f:
            pickle.dump(M3s, f)
        io.open(fill['gate_mark3'], 'w', encoding='utf-8', newline='\n').write('\n'.join([
            'kind: mark3', W.MARK, f'list: {M3["meta"].get("list")}',
            f'list_sha256: {M3.get("list_sha256")}',
            f'manifest_sha256: {M3["meta"].get("manifest_B1")}',
            f'result_sha256: {W.sha_file(M3p)}', 'synthetic input 3', W.MARK, 'PASS']) + '\n')
        res = []
        synth3 = (f"; mark 3 {M3.get('verdict')} at the rehearsal sizes: SYNTHETIC "
                  f"INPUT 3 (a PASS copy and its gate, as the decision program's own chain)")
    gl = io.open(fill['gate_mark3'], encoding='utf-8').read().splitlines()
    g3 = PULL.gate_ok(fill['gate_mark3'], S['lsha'], man1, kind='mark3', rehearsal=True)[0]
    step(f'8 [{label}] mark 3 and its gate (consumer: pull gate_ok)',
         g3 and W.MARK in gl and M3.get('b1_close_sha256') == B1y.get('b1_close_sha256'),
         f"mark 3 {M3.get('verdict')}{synth3}; gate by pull.gate_ok (kind mark3, "
         f"pull B1's manifest): {g3}; marker: {W.MARK in gl}; mark 3 names b1's close "
         f"bin: {M3.get('b1_close_sha256') == B1y.get('b1_close_sha256')}")
    if not g3:
        return
    # 8b the error rates (PREREG-DR4-WB1.md, Section 10; the fast route): parts of a
    # registered truth and of an eccentricity truth, then the combine, which writes the
    # gate only when every truth of the gate is complete and PASS; then the gate's
    # hand-over to the pull script (its gate_ok and its B2 condition) and to the read
    if not rates_chain(label, T, S, fill, cand_id, GA, flags2, manA, PULL, W):
        return
    # 9 data side B2 with the decision program's gates
    D.unblind('unblind-B2', S['adir'], S['bd']['B1'], S['bd']['B2'], S['rows'],
              S['i1'], S['i2'], 'rehearsal-synthetic', S['lsha'], S['cat'], gates,
              pre_all, rehearse=True, letter=LETTER)
    c, pr, mt = D.load_data(pre_all + '.npz', 'rehearsal', pre_all + '_pairs.csv',
                            pre_all + '_test4.csv')
    with np.load(pre_B1 + '.npz') as z:
        same_close = np.array_equal(z['counts'][:, 0], c[:, 0])
    st = io.open(pre_all + '_status.txt', encoding='utf-8').readline().strip()
    step(f'9 [{label}] data side B2 (consumer of the decision gates)',
         st == 'status: DONE' and same_close,
         f"{len(pr)} pairs; gates B1 and mark 3 of the decision program accepted by "
         f"unblind (kind, gate_ok, marker); {st}; close bin equal to the B1 file's: "
         f"{same_close}")
    S['_meta_all'] = mt
    # 10 the read
    rd = ['read', '--mark3', M3p] + res + ['--data', pre_all + '.npz', '--pairs',
                                           pre_all + '_pairs.csv', '--test4csv',
                                           pre_all + '_test4.csv', '--gate-mark3',
                                           fill['gate_mark3'], '--gate-b1',
                                           fill['gate_B1'], '--gate-rates',
                                           fill['gate_rates']] + GA
    if probe:
        Tr = os.path.join(sdir, 'decide_probe_read_class')
        os.makedirs(Tr)
        PROBE_DIRS.append(Tr)
        vr2 = os.path.join(Tr, 'variant_real_data_all')
        real_variant(pre_all, vr2, 'all')
        rd2 = [x.replace(pre_all, vr2) for x in rd]
        rc, txt = dstep(Tr, rd2 + flags2 + SIZES)
        step(f'(e) [{label}] read on a real-class data file', rc not in (0, None)
             and not any('read_attempt' in x for x in os.listdir(Tr))
             and not os.path.isfile(os.path.join(ROOT, 'data', 'dr4_wb1_decide_rehearsal_read_attempt_'
                                    + W.sha_file(vr2 + '.npz') + '.txt')),
             f"exit {rc}, no attempt file; consumer's message: {last_msg(txt)}")
    att0 = att_of(pre_all + '.npz')
    pre_existing = os.path.exists(att0)
    # the lock of the error rates (PREREG-DR4-WB1.md, Sections 9 and 10): the same read
    # without --gate-rates, in a directory of its own, is refused before its attempt file
    Tn = os.path.join(sdir, 'decide_probe_norates')
    os.makedirs(Tn)
    PROBE_DIRS.append(Tn)
    i_ = rd.index('--gate-rates')
    rcn, txtn = dstep(Tn, rd[:i_] + rd[i_ + 2:] + flags2 + SIZES)
    att_n = os.path.exists(att0) and not pre_existing
    step(f'10a [{label}] read without the gate of the error rates', rcn not in (0, None)
         and not att_n and not os.path.exists(rp(Tn, 'read.pkl'))
         and 'gate-rates' in txtn,
         f"exit {rcn}; attempt file written: {att_n}; result: "
         f"{os.path.exists(rp(Tn, 'read.pkl'))}; consumer's message: {last_msg(txtn)}")
    if att_n:
        CREATED_ATT.append(att0)
        return
    # the further readings (mode others, PREREG-DR4-WB1.md, Section 7) before the read's
    # result exists: refused, nothing written
    oargs = ['--mark3', M3p, '--data', pre_all + '.npz', '--pairs', pre_all + '_pairs.csv']
    rco, txto = dstep(T, ['others', '--read', rp(T, 'read.pkl')] + oargs + flags2 + SIZES)
    step(f'13a [{label}] others before the read', rco not in (0, None)
         and not os.path.exists(rp(T, 'others.pkl')) and not os.path.exists(rp(T, 'read.pkl')),
         f"exit {rco}; others result written: {os.path.exists(rp(T, 'others.pkl'))}; "
         f"consumer's message: {last_msg(txto)}")
    S['_others'] = oargs
    rc, txt = dstep(T, rd + flags2 + SIZES)
    if os.path.exists(att0) and not pre_existing:
        CREATED_ATT.append(att0)
    if rc is None:
        return
    Rp = rp(T, 'read.pkl')
    R = rl(Rp)
    rtxt = io.open(rp(T, 'read.txt'), encoding='utf-8').read() \
        if os.path.isfile(rp(T, 'read.txt')) else ''
    cl = [x for x in rtxt.split('\n') if 'read-close-as-b1' in x]
    import hashlib
    # the decision program's K2: one fixed place, the repository's data
    # directory, named by the data file's content (rehearsal prefix)
    att = os.path.join(ROOT, 'data', 'dr4_wb1_decide_rehearsal_read_attempt_'
                       + hashlib.sha256(open(pre_all + '.npz', 'rb').read()).hexdigest()
                       + '.txt')
    step(f'10 [{label}] read (consumer of the meta)', R.get('status') == 'OK'
         and os.path.isfile(att)
         and R.get('pairs_csv_sha256') == mt['pairs_csv_sha256']
         and R.get('test4_csv_sha256') == mt['test4_csv_sha256']
         and R.get('list_sha256') == mt['list_sha256'] and bool(cl) and 'PASS' in cl[0],
         f"status {R.get('status')}; candidate {R.get('candidate')}, letter "
         f"{R.get('letter')}; attempt file data/{os.path.basename(att)[:48]}...: "
         f"{os.path.isfile(att)}; "
         f"pairs_csv_sha256 and test4_csv_sha256 recorded equal to "
         f"the meta: {R.get('pairs_csv_sha256') == mt['pairs_csv_sha256']}, "
         f"{R.get('test4_csv_sha256') == mt['test4_csv_sha256']}; close bin as b1: "
         f"{(cl or ['(no line)'])[0].strip()[:120]}")
    # the fast route's rules as the read applied them (PREREG-DR4-WB1.md, Section 7):
    # bootstrap form C, the second reading binding in both directions, one upward letter
    up_ = R.get('upward')
    other_up = {'DETECTION': 'SUPPORT', 'SUPPORT': 'DETECTION'}.get(up_)
    boot = R.get('boot') or {}
    one_up = up_ in ('DETECTION', 'SUPPORT') and R.get('letter') in (None, 'LIMIT', up_) \
        and R.get('candidate') in (None, 'LIMIT', up_)
    step(f'10b [{label}] the read under the fast route', R.get('status') == 'OK'
         and R.get('boot_form') == 'C' and boot.get('boot_form', 'C') == 'C'
         and R.get('side_binds') == dict(upward=True, limit=True) and one_up
         and 'BOOTSTRAP FORM' in rtxt and 'SIDE READING' in rtxt,
         f"bootstrap form {R.get('boot_form')} (the resamples' record: {boot.get('boot_form')}, "
         f"{boot.get('need')} of {boot.get('n')} needed); second reading binding "
         f"{R.get('side_binds')}, its word {R.get('side_word')}; the upward letter in force "
         f"(mark 3) {up_}, the other ({other_up}) can be no letter: candidate "
         f"{R.get('candidate')}, letter {R.get('letter')} (unbound {R.get('letter_unbound')}), "
         f"outcome {R.get('outcome')}; beside it, with DETECTION and LIMIT alone: "
         f"{R.get('signed')}")
    S['_read'] = (Rp, R, T, flags2)


def cells_step(label, S, fill):
    """12: cells after Test 4 (the outcome file of step 11)"""
    if '_read' not in S:
        step(f'12 [{label}] cells', None, 'not reached')
        return
    Rp, R, T, flags2 = S['_read']
    up = (R.get('candidate') in ('DETECTION', 'SUPPORT')
          or R.get('signed_candidate') == 'DETECTION') and R.get('outcome') != 'STOP'
    extra = []
    if up:
        # an upward candidate: cells without the Test 4 file and with a file of
        # another per-pair hash must both be refused
        T1 = os.path.join(T, '..', 'cells_probe_none')
        os.makedirs(T1)
        rc1, t1 = dstep(T1, ['cells', '--read', Rp] + flags2 + SIZES)
        bad = os.path.join(T, '..', 'test4_wrong_hash.txt')
        txt = io.open(fill['test4_out'], encoding='utf-8').read()
        import re
        io.open(bad, 'w', encoding='utf-8', newline='\n').write(
            re.sub(r'test4_csv_sha256: [0-9a-f]{64}', 'test4_csv_sha256: ' + '0'*64, txt))
        T2 = os.path.join(T, '..', 'cells_probe_hash')
        os.makedirs(T2)
        rc2, t2 = dstep(T2, ['cells', '--read', Rp, '--test4', bad] + flags2 + SIZES)
        extra = [f"without the Test 4 file: exit {rc1} ({last_msg(t1)[:90]})",
                 f"with a file of another test4_csv_sha256: exit {rc2} "
                 f"({last_msg(t2)[:90]})"]
        ok_neg = rc1 not in (0, None) and rc2 not in (0, None)
    else:
        ok_neg = True
    rc, txt = dstep(T, ['cells', '--read', Rp, '--test4', fill['test4_out']] + flags2 + SIZES)
    Fr = rl(rp(T, 'final.pkl'))
    step(f'12 [{label}] cells', rc == 0 and Fr.get('status') == 'OK' and ok_neg
         and (not up or Fr.get('test4_outcome_sha256') is not None),
         f"candidate {R.get('candidate')}, letter {Fr.get('letter')}, Test 4 beside "
         f"{Fr.get('test4_beside')}, cell {Fr.get('cell')}; the read result is the chain's own "
         f"(the {label} sky at the smallest rehearsal sizes), nothing hand-made; "
         f"upward by cells' own rule: {up}" + ('; ' + '; '.join(extra) if extra else
                                      ' (Test 4 not needed for this letter)'))



def others_step(label, S):
    """13: the further readings after the letter (mode others, PREREG-DR4-WB1.md,
    Section 7): they run once the read's complete result exists, write their own
    file (flags only, no cell) and leave the read's result unchanged"""
    if '_read' not in S or '_others' not in S:
        step(f'13 [{label}] others', None, 'not reached')
        return
    import hashlib
    Rp, R, T, flags2 = S['_read']
    h0 = hashlib.sha256(open(Rp, 'rb').read()).hexdigest()
    F0 = rp(T, 'final.pkl')
    f0 = hashlib.sha256(open(F0, 'rb').read()).hexdigest() if os.path.isfile(F0) else None
    rc, txt = dstep(T, ['others', '--read', Rp] + S['_others'] + flags2 + SIZES)
    Op = rp(T, 'others.pkl')
    Ox = rl(Op)
    h1 = hashlib.sha256(open(Rp, 'rb').read()).hexdigest()
    f1 = hashlib.sha256(open(F0, 'rb').read()).hexdigest() if os.path.isfile(F0) else None
    rows = Ox.get('rows') or []
    step(f'13 [{label}] others after the read', rc == 0 and Ox.get('status') == 'OK'
         and Ox.get('kind') == 'others' and len(rows) > 0 and 'cell' not in Ox
         and 'gates' not in Ox and h0 == h1 and f0 == f1,
         f"exit {rc}; its own result {os.path.basename(Op)}: status {Ox.get('status')}, "
         f"{len(rows)} readings and directions, flags {Ox.get('flags')}; no cell: "
         f"{'cell' not in Ox}; no gate: {'gates' not in Ox}; the read's result unchanged: "
         f"{h0 == h1}; the cells' result unchanged: {f0 == f1}"
         + ('' if rc == 0 else f"; {last_msg(txt)}"))


def run_slot(name, fill):
    cmd = SLOTS[name]
    if cmd is None:
        step(f'slot {name}', None, 'needs ' + NEEDS[name].format(**fill))
        return None
    args = [a.format(**fill) for a in cmd]
    r, dt = run_cmd(args)
    t0 = time.time() - dt
    step(f'slot {name}', r.returncode == 0,
         f"{shlex.join(args)} -> exit {r.returncode} in {time.time() - t0:.0f} s"
         + ('' if r.returncode == 0 else f"; {r.stderr[-300:]}"))
    return r.returncode == 0


def _main_body(tmp, out=OUT):
    os.makedirs(tmp, exist_ok=False)
    for x in (os.path.abspath(tmp), tmp):
        SCRUB.extend([x, x.replace(os.sep, '/'), x.replace('/', os.sep)])
    SCRUB.sort(key=len, reverse=True)
    for k in [k for k in os.environ if k.startswith('WB1R_')]:
        os.environ.pop(k)
    os.environ.update(WB1_SAMPLE='cand', WB1_LIST='v4')
    P(f"dr4_wb1_chain_rehearsal, {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}; "
      f"rehearsal class, letter {LETTER}, mock pairs (seed {MOCK_SEED}); no fit, "
      f"no network, no velocity of any catalogue or archive row")
    import hashlib
    P(f"programs at the start (SHA-256): " + '; '.join(
        f"{os.path.basename(p_)} {hashlib.sha256(open(p_, 'rb').read()).hexdigest()}"
        for p_ in (os.path.abspath(__file__), DECIDE, 'calcs/dr4_wb1_test4.py',
                   'calcs/dr4_wb1_data.py', 'calcs/dr4_wb1_pull.py', 'calcs/dr4_wb1_real.py',
                   'calcs/dr4_wb1_real_run.py', 'calcs/dr4_wb1_real_checks.py')))
    import dr4_wb1_real_checks as CK
    import dr4_wb1_data as D
    import dr4_wb1_model as M
    import dr4_wb1_pull as PULL
    import dr4_wb1_real as W
    from astropy.io import fits
    d = fits.open('data/edr3_binaries.fits.gz', memmap=False)[1].data
    # 1-2 pull A stand-in and gate A (rehearsal)
    adir, gate_A, LA, _, _, rows = CK.make_standin(tmp, 'pull_A_rehearsal', d)
    io.open(os.path.join(tmp, 'pull_A_rehearsal', 'REHEARSAL.txt'), 'w',
            encoding='utf-8', newline='\n').write(W.MARK + '\n')
    os.remove(os.path.join(adir, 'MANIFEST.sha256'))
    PULL.write_manifest(adir)
    os.remove(gate_A)
    LA = D.gate_A_lines(adir, rows, *M.read_candidates()[1:], 'v4', M.CAND_SHA,
                        d, rehearse=True, letter=LETTER)
    D.write_gate(gate_A, LA)
    okA, whyA = W.gate_status(adir, gate_A, rehearse=True)
    step('1-2 pull A stand-in, gate A', LA[-1] == 'PASS' and okA
         and W.gate_kind(gate_A) == 'A',
         f"gate A {LA[-1]}, first line {LA[0]!r}, marker, list {LETTER}; "
         f"consumer (dr4_wb1_real.gate_status, rehearsal): {okA or whyA}")
    recover_rule_step(tmp)
    # 3 builder (the real path as a rehearsal, kernel inputs only)
    ref = CK.run_dump('dr4_wb1_run', os.path.join(tmp, 'ref.json'), {})
    real = CK.run_dump('dr4_wb1_real_run', os.path.join(tmp, 'real.json'),
                       dict(WB1R_ERR='real', WB1R_QUAL='dr4', WB1R_KEEP='pull',
                            WB1R_REHEARSE='1', WB1R_ADIR=adir,
                            WB1R_GATE=gate_A), 'chain step 3')
    diff, nk = CK.compare(ref, real)
    L_.extend(scrub(x) for x in CK.L_)
    step('3 builder', not diff and real['n_kept'] == 38772,
         f"the builder's real path accepts gate A and the manifest (consumer); "
         f"{nk} entries equal to the committed wrapper's on the stand-in "
         f"(forecast errors); stand-in tables for the later steps: the forecast "
         f"tables of the first list (letter {LETTER})")
    rng = np.random.default_rng(MOCK_SEED)
    SKIES = {'asdr4': ((0, 'Newton', 'asdr4'), (1, 'law', 'asdr4'), (0, 'corner', 'corner')),
             'up': ((0, 'Newton', 'asdr4up'), (1, 'law', 'asdr4up'), (0, 'corner', 'corner')),
             'law': ((1, 'law', 'asdr4'),),
             'nc': ((0, 'Newton', 'asdr4'), (0, 'corner', 'corner'))}
    for ai, label, kind in SKIES[os.environ.get('WB1_CHAIN_SKIES', 'asdr4')]:
        P(f"--- sky {label}")
        sdir = os.path.join(tmp, f'sky_{label}')
        os.makedirs(sdir)
        dd, cq, node = draw_sky(ai, rng, sdir, kind)
        S = synth_pulls(sdir, dd, rng)
        gate_A = os.path.join(sdir, 'rehearsal_gate_A.txt')
        LA = D.gate_A_lines(S['adir'], S['rows'], S['i1'], S['i2'],
                            'rehearsal-synthetic', S['lsha'], S['cat'],
                            rehearse=True, letter=LETTER)
        D.write_gate(gate_A, LA)
        okA, whyA = W.gate_status(S['adir'], gate_A, rehearse=True,
                                  list_sha=S['lsha'])
        step(f'4 [{label}] synthetic manifest, pulls, gate A',
             LA[-1] == 'PASS' and okA,
             f"{len(dd['q'])} pairs, per stratum and bin exactly the tables' "
             f"stored counts {[cq[q].tolist() for q in range(4)]}; truth: {node}; "
             f"identifiers synthesized (rehearsal class); gate A {LA[-1]}; "
             f"consumer gate_status: {okA or whyA}")
        gate_B1 = os.path.join(sdir, 'rehearsal_gate_B1.txt')
        gate_m3 = os.path.join(sdir, 'rehearsal_gate_mark3.txt')
        pre_B1 = os.path.join(sdir, 'rehearsal_data_B1')
        pre_all = os.path.join(sdir, 'rehearsal_data_all')
        fill = dict(tmp=sdir, data_B1=pre_B1 + '.npz', pairs_B1=pre_B1 + '_pairs.csv',
                    data_all=pre_all + '.npz', pairs_all=pre_all + '_pairs.csv',
                    test4_csv=pre_all + '_test4.csv', gate_B1=gate_B1,
                    gate_mark3=gate_m3, gate_rates=os.path.join(sdir, 'rehearsal_gate_rates.txt'),
                    mark2=os.path.join(sdir, 'mark2'),
                    b1=os.path.join(sdir, 'b1'), mark3=os.path.join(sdir, 'mark3'),
                    read=os.path.join(sdir, 'read'), gate_A=gate_A,
                    gate_mark2=os.path.join(sdir, 'rehearsal_gate_mark2.txt'),
                    t4dir=os.path.join(sdir, 't4'),
                    test4_out=os.path.join(sdir, 't4',
                                           f'dr4_wb1_test4_rehearsal_read_{LETTER}.txt'))
        os.makedirs(fill['t4dir'])
        gates = dict(A=gate_A, mark2=os.path.join(sdir, 'rehearsal_gate_mark2.txt'),
                     B1=gate_B1, mark3=gate_m3)
        args = (S['rows'], S['i1'], S['i2'], 'rehearsal-synthetic', S['lsha'],
                S['cat'], gates)
        # 6-10 the decision program (its rehearsal commands), then 11 Test 4, 12 cells
        man1, _ = PULL.verify_manifest(S['bd']['B1'])
        try:
            decision_chain(label, sdir, S, fill, gates, pre_B1, pre_all, man1, D,
                           PULL, W, probe=(ai == 0))
        except (Exception, SystemExit) as ex:
            step(f'6-10 [{label}] stopped', False, f'{type(ex).__name__}: {ex}')
        if '_meta_all' in S:
            test4_step(fill, S['_meta_all'], sdir, label)
            cells_step(label, S, fill)
            others_step(label, S)
        else:
            if kind == 'corner':
                # the close-pair step stopped: no later step can be started
                try:
                    D.unblind('unblind-B2', S['adir'], S['bd']['B1'], S['bd']['B2'],
                              S['rows'], S['i1'], S['i2'], 'rehearsal-synthetic',
                              S['lsha'], S['cat'], gates, pre_all, rehearse=True,
                              letter=LETTER)
                    ub = 'ran'
                except SystemExit as ex:
                    ub = scrub(f'refused: {ex}')
                no_out = not any(os.path.exists(pre_all + x) for x in
                                 ('.npz', '.attempt', '_status.txt'))
                step(f'9-12 [{label}] after the STOP', S.get('_b1') == 'STOP'
                     and not os.path.exists(gate_B1) and ub.startswith('refused') and no_out,
                     f"b1 verdict {S.get('_b1')}; no gate B1: {not os.path.exists(gate_B1)}; the data side's B2 "
                     f"step: {ub[:120]}; nothing written: {no_out}; the read, Test 4 "
                     f"and cells need the all-pairs file and gate mark3, which cannot exist")
            else:
                step(f'11-12 [{label}] Test 4 and cells', None, 'not reached')


def real_class_files(top):
    """every file under top that this chain could have made of class real: an
    npz whose meta says class real, a status file with 'class: real', a
    per-pair csv whose class column says real"""
    found = []
    for r_, _, fs in os.walk(top):
        for f in fs:
            p_ = os.path.join(r_, f)
            try:
                if f.endswith('.npz'):
                    with np.load(p_) as z:
                        if 'meta' in z.files and json.loads(str(z['meta'])).get('class') == 'real':
                            found.append(scrub(p_))
                elif f.endswith('_status.txt'):
                    if 'class: real' in io.open(p_, encoding='utf-8').read().splitlines():
                        found.append(scrub(p_))
                elif f.endswith('.csv'):
                    ls_ = io.open(p_, encoding='utf-8').read().splitlines()
                    if ls_ and ls_[0].endswith(',class') and any(x.endswith(',real') for x in ls_[1:]):
                        found.append(scrub(p_))
            except Exception:
                pass
    return found


def recover_rule_step(tmp):
    """PREREG-DR4-WB1.md, Section 9, step 3 and Section 12, on a stand-in log
    with recover lines: the queue's state (calcs/dr4_wb1_real_queue.py), the
    decision program's queue_id_complete and Test 4's queue gate are asked
    the same five cases and must agree with each other and with the rule"""
    import dr4_wb1_real_queue as Q
    import dr4_wb1_test4 as T4
    qid, tag, other = 'q674w10rnp31', 'wb1q674w10rnp31', 'q674w10rnp101'
    t = '2026-12-18T06:00:00Z'
    end = lambda i, rc: f'{t} end {i} tag wb1{i} exit {rc}; duration 1 min 0 s'   # noqa: E731
    rec = lambda i: f'{t} recover {i} tag wb1{i}; removed 3 files'                  # noqa: E731
    cases = [('fail, recover, exit 0', [end(qid, 1), rec(qid), end(qid, 0)], True),
             ('exit 0, recover, nothing', [end(qid, 0), rec(qid)], False),
             ('exit 0, recover, exit 1', [end(qid, 0), rec(qid), end(qid, 1)], False),
             ('failed gates, recover, exit 0', [f'{t} GATES FAILED in {qid}; stops', rec(qid),
                                                end(qid, 0)], False),
             ('a recover line of another id', [end(qid, 0), rec(other)], True)]
    dd = os.path.join(tmp, 'recover_rule_data')
    os.makedirs(dd)
    std, lpp = (2, 3), (2, 3, 4)
    txt, tab, lp = Q.files_of(tag, 31, dd)
    np.savez(tab, STD=np.zeros(std))
    np.save(lp, np.zeros(lpp))
    io.open(txt, 'w').write('stand-in fit\n')
    cfg = T4.CFG['q']
    others = [end(f'q{h}w{w}r{r}p{p}', 0) for r in cfg['rs'] for h in cfg['hs']
              for w in ('10', '15', '20') for p in (31, 101, 202, 303, 404, 505)
              if f'q{h}w{w}r{r}p{p}' != qid]
    # the decision program's own function, in its own process (its import
    # rewires the standard streams); the cases in and the answers out by file
    fin, fout = os.path.join(dd, 'cases.json'), os.path.join(dd, 'decide.json')
    io.open(fin, 'w', encoding='utf-8').write(json.dumps(dict(qid=qid, tag=tag,
                                                              cases=[x[1] for x in cases])))
    code = ("import sys, json; fin, fout = sys.argv[1], sys.argv[2]; "
            "sys.path.insert(0, 'calcs'); sys.argv = ['x']; import dr4_wb1_decide as D; "
            "c = json.load(open(fin)); json.dump([D.queue_id_complete(l, c['qid'], c['tag']) "
            "for l in c['cases']], open(fout, 'w'))")
    env = {k: v for k, v in os.environ.items() if not k.startswith(('WB1', 'T3', 'S4QG'))}
    r = subprocess.run([sys.executable, '-X', 'utf8', '-c', code, fin, fout], cwd=ROOT, env=env,
                       capture_output=True, text=True, timeout=STEP_LIMIT)
    dec = json.load(open(fout)) if os.path.isfile(fout) else [None] * len(cases)
    rows, agree = [], os.path.isfile(fout)
    for (lab, lines, want), b in zip(cases, dec):
        log = os.path.join(dd, 'log.txt')
        io.open(log, 'w', encoding='utf-8', newline='\n').write('\n'.join(lines) + '\n')
        a = Q.state(qid, tag, 31, log, std, lpp, dd) == 'done'
        c = qid not in T4.gate_queue(cfg, text='\n'.join(others + lines))
        agree &= (a == b == c == want)
        rows.append(f"{lab}: queue {a}, decision {b}, Test 4 {c} (rule {want})")
    step('recover rule: queue, decision program and Test 4 agree', agree, '; '.join(rows))


def data_listing():
    """name, size and modification time of every data/dr4_wb1_* file, but the
    forecast queue's own consoles (data/dr4_wb1_console_wb1h*, another program
    running now)"""
    out = {}
    for x in os.listdir('data'):
        if x.startswith('dr4_wb1_') and not x.startswith('dr4_wb1_console_wb1h'):
            st = os.stat(os.path.join('data', x))
            out[x] = (st.st_size, st.st_mtime_ns)
    return out


def main(tmp, out=OUT):
    """the run, then in every case (a failure half-way included) the removal
    of exactly the decision program's rehearsal read-attempt files this run
    created (CREATED_ATT, names from the data files' hashes), and a last step
    that checks data/ holds nothing this run created"""
    os.chdir(ROOT)
    assert not os.path.exists(out), f'{out} exists'
    before = set(os.listdir('data'))
    listing0 = data_listing()
    try:
        _main_body(tmp, out)
    except BaseException as ex:
        step('the run', False, f'stopped half-way: {type(ex).__name__}: {ex}')
    finally:
        import shutil
        for d_ in PROBE_DIRS:                      # only this run's own probe directories
            if os.path.isdir(d_):
                shutil.rmtree(d_)
        real_left = real_class_files(tmp) if os.path.isdir(tmp) else []
        step('last: no real-class file of this run is left', not real_left,
             f"probe directories removed: {len(PROBE_DIRS)}; real-class files found under "
             f"the scratch directory: {real_left or 'none'}")
        gone = []
        for f in CREATED_ATT:
            if os.path.isfile(f):
                os.remove(f)                       # exactly this run's own file
                gone.append(os.path.basename(f)[:60])
        new = sorted(x for x in set(os.listdir('data')) - before if 'rehearsal' in x)
        listing1 = data_listing()
        changed = sorted(x for x in set(listing0) | set(listing1)
                         if listing0.get(x) != listing1.get(x))
        step('last: data/ after the run', not new and not changed
             and not any(os.path.exists(f) for f in CREATED_ATT),
             f"rehearsal read-attempt files this run created and removed: {len(gone)} "
             f"({', '.join(gone) or 'none'}); names with 'rehearsal' new in data/ now: "
             f"{new or 'none'}; data/dr4_wb1_* added, removed or changed (name, size, "
             f"time; the forecast queue's consoles aside): {changed or 'none'}")
        nf = sum(1 for _, ok in RES if ok is False)
        no = sum(1 for _, ok in RES if ok is None)
        nl = sum(1 for _, ok in RES if ok == 'LONG')
        P(f"\n{len(RES)} steps: {len(RES) - nf - no - nl} PASS, {nf} FAIL, {no} OPEN, {nl} LONG")
        io.open(out, 'x', encoding='utf-8', newline='\n').write('\n'.join(L_) + '\n')
        print(f"written {out}")


if __name__ == '__main__':
    a = sys.argv[1:]
    if len(a) in (1, 2):
        main(*a)
    else:
        raise SystemExit(__doc__)
