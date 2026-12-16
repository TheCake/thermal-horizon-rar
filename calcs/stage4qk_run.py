"""Stage 4QK (plan draft private/t3_prep/stage4qk_plan_draft.md, to be
committed as calcs/stage4qk_spec.md): the fit pair 9I then 9J exactly as the
stage 4QI runs (calcs/stage4qi.sh: the joint noise grid and the wobble grid
0.25, 0.35, 0.5, 0.7 of calcs/stage4qg_runk.py, depth term off, the
eccentricity weight set by T3_ETAWR), with ONE change: each model orbit is
read at a time uniform over its OWN radial period (calcs/stage4qk_phase.py).

How. The manner of calcs/stage4qh_runk.py: calcs/stage4qg_runk.py is
imported and its main() runs unchanged (refusal of the depth term, refusal
to overwrite the outputs of the tag, the T3_FPMX rule, the exec of the
transformed source). Two things are lifted:
  1. TAG_PREFIX: tags starting with 'c20j0sk' OR 'c20j0bk' (as 4QH);
  2. stage4qg_runk.build is replaced by build() below, which calls the
     original build (joint grid + part K replacements) and then, when the
     phase fix is on, applies two more replacements, each asserted to occur
     exactly once in the source as transformed (stage4qg_run.apply_reps):
       PH1 the one kernel call's read-time argument (9I L881, 9J L800)
           "pf['M_s'], pf['uph'], 8, 2500, 5, a0=A0_CAN,"  becomes
           "pf['M_s'], _s4qk_uph(pf, e_f, tab_a, al, vp_f, law, seed), 8,
            2500, 5, a0=A0_CAN,"
           (vp_f and tab_a are computed on the line before, at the same
           amplitude node; e_f once per family);
       PH2 a definition of _s4qk_uph inserted just before "def project(p,
           o):" (9I L388, 9J L372), calling stage4qk_phase.read_uph with the
           script's own LNY_U. At amplitude 0 read_uph returns pf['uph']
           itself (the same array), so the amplitude-0 tables are
           bit-identical to those of the 4QI run of the same population.
Nothing on disk is changed; the fit scripts are not edited.

Switch. T3_PHASE=1 (default, or unset): the fix on; the tag must end in
'p15' (the stage's tags c20j0skp15, c20j0bkp15, c20j0sk101p15,
c20j0bk101p15, or another new tag ending so). T3_PHASE=0: the source is
exactly that of calcs/stage4qg_runk.py / stage4qh_runk.py (asserted byte for
byte in --check); the tag must then end in 'ph0' (an identity run of the
old behaviour under a tag that cannot be mistaken for a fixed run).
Any other value is refused.

Usage (repository root, the environment of calcs/stage4qk.sh):
  py -X utf8 calcs/stage4qk_run.py calcs/stage9i_finealpha.py
  py -X utf8 calcs/stage4qk_run.py calcs/stage9j_stdext.py
  py -X utf8 calcs/stage4qk_run.py --check
      builds both scripts with the fix on and off, prints every replaced
      piece, asserts the 'off' source equals the source of
      calcs/stage4qg_runk.py byte for byte and the 'on' source differs from
      it only by PH1 and PH2, compiles; runs nothing; no GPU.
"""
import os
import sys

import stage4qg_runk as K
from stage4qg_run import SCRIPTS, apply_reps

TAG_PREFIXES = ('c20j0sk', 'c20j0bk')
STAGE_TAGS = ('c20j0skp15', 'c20j0bkp15', 'c20j0sk101p15', 'c20j0bk101p15')
PH1_OLD = "pf['M_s'], pf['uph'], 8, 2500, 5, a0=A0_CAN,\n"
PH1_NEW = ("pf['M_s'], _s4qk_uph(pf, e_f, tab_a, al, vp_f, law, seed), 8, "
           "2500, 5, a0=A0_CAN,\n")
PH2_OLD = "def project(p, o):\n"
PH2_NEW = (
    "import stage4qk_phase as _S4QK\n"
    "\n"
    "\n"
    "def _s4qk_uph(p, e_s, tab_a, al, vp, law, seed):\n"
    "    # stage 4QK: read time uniform over the orbit's own radial period\n"
    "    # (calcs/stage4qk_phase.py); amplitude 0: p['uph'] itself\n"
    "    return _S4QK.read_uph(p['a_s'], e_s, p['M_s'], p['uph'], vp, LNY_U,\n"
    "                          tab_a, float(al), n_orbits=8,\n"
    "                          label=f'{law} {seed}')\n"
    "\n"
    "\n"
    "def project(p, o):\n")

_ORIG_BUILD = K.build


def phase_on():
    v = os.environ.get('T3_PHASE', '1')
    if v not in ('0', '1'):
        raise SystemExit(f'stage4qk_run: T3_PHASE={v!r}; only 0 or 1 '
                         f'(unset = 1)')
    return v == '1'


def ph_reps():
    return [(PH1_OLD, PH1_NEW, 1,
             'stage 4QK: read time over the orbit\'s own radial period'),
            (PH2_OLD, PH2_NEW, 1,
             'stage 4QK: the read-time function, before project()')]


def build(path, verbose=True, on=None):
    """-> (transformed source, T3_FPMX string); `on` None = from T3_PHASE"""
    if on is None:
        on = phase_on()
    src, fpmx = _ORIG_BUILD(path, verbose)
    if not on:
        if verbose:
            print(f"stage4qk_run [phase fix OFF, T3_PHASE=0] {path}: the "
                  f"source of calcs/stage4qg_runk.py unchanged", flush=True)
        return src, fpmx
    # the anchors must be the ones read (9I L881 / L388, 9J L800 / L372)
    assert src.count('_s4qk_uph') == 0, path
    src = apply_reps(src, ph_reps(), path, 'stage 4QK phase fix', verbose)
    assert src.count('_s4qk_uph(') == 2, path
    assert src.count("pf['uph']") == 0, path
    for name in ('LNY_U', 'e_f', 'tab_a', 'vp_f', 'law', 'seed'):
        assert name in src, (path, name)
    return src, fpmx


def check():
    for path in SCRIPTS:
        ref, fr = _ORIG_BUILD(path, False)
        off, f0 = build(path, False, on=False)
        assert off == ref and f0 == fr, path
        on, f1 = build(path, True, on=True)
        assert f1 == fr
        # on differs from ref only by the two replacements
        back = on.replace(PH1_NEW, PH1_OLD).replace(PH2_NEW, PH2_OLD)
        assert back == ref, path
        compile(off, path, 'exec')
        compile(on, path, 'exec')
        lno = [i + 1 for i, l in enumerate(on.split('\n')) if '_s4qk_uph(' in l]
        print(f"stage4qk_run --check {path}: OFF source == stage4qg_runk "
              f"source byte for byte ({len(off)} characters); ON source = "
              f"the same with PH1 and PH2 only ({len(on)} characters; "
              f"_s4qk_uph at lines {lno} of the transformed source); both "
              f"compile; nothing run", flush=True)


def main():
    args = sys.argv[1:]
    if args == ['--check'] or os.environ.get('S4QG_CHECK_ONLY', '') == '1':
        check()
        return
    on = phase_on()
    tag = os.environ.get('T3_TAG', '')
    if on and not tag.endswith('p15'):
        raise SystemExit(f'stage4qk_run: phase fix on (T3_PHASE=1) needs a '
                         f'tag ending in p15 ({tag!r}); stopped before any work')
    if not on and not tag.endswith('ph0'):
        raise SystemExit(f'stage4qk_run: T3_PHASE=0 needs a tag ending in '
                         f'ph0 ({tag!r}); stopped before any work')
    print(f"stage4qk_run: phase fix {'ON' if on else 'OFF'} (T3_PHASE="
          f"{'1' if on else '0'}), tag {tag}", flush=True)
    assert K.TAG_PREFIX == 'c20j0sk', K.TAG_PREFIX
    K.TAG_PREFIX = TAG_PREFIXES
    K.build = build
    # stage4qg_runk.main(): depth refusal, refusal to overwrite the tag's
    # outputs (stage4qg_run.outputs_of), T3_FPMX, exec of build(path)
    K.main()


if __name__ == '__main__':
    main()
