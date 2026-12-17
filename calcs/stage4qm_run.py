"""Stage 4QM (queue calcs/stage4qm.sh): the corrected read time of stage 4QK
at the eccentricity weights 0.10 and 0.20 (populations 31 and 101, both
laws, wobble nodes 0.25, 0.35, 0.5, 0.7, everything else as stage 4QK).

calcs/stage4qk_run.py is imported and NOT edited. Its build() (joint grid,
part K replacements, then PH1 and PH2 when T3_PHASE=1) is used unchanged; the
weight was never fixed there (it comes from T3_ETAWR). The only thing it
fixes that this stage must widen is its tag rule in main(): with the fix on
it demands a tag ending in 'p15'. Here, with the fix on, the tag must end in
'p10' or 'p20' AND that ending must equal the weight of T3_ETAWR (p10 <->
1.05,0.10; p20 <-> 1.05,0.20), so a tag cannot name a weight it was not run
at. T3_PHASE=0 keeps the 4QK rule (tag ending in 'ph0'; any weight).

Usage (repository root, the environment of calcs/stage4qm.sh):
  py -X utf8 calcs/stage4qm_run.py calcs/stage9i_finealpha.py
  py -X utf8 calcs/stage4qm_run.py calcs/stage9j_stdext.py
  py -X utf8 calcs/stage4qm_run.py --check
      the source check of calcs/stage4qk_run.py (T3_PHASE=0 source equals
      the uncorrected wrapper calcs/stage4qg_runk.py byte for byte; T3_PHASE=1
      differs from it only by PH1 and PH2), the same build() object as the
      one main() installs, plus the tag-weight rule tried on every stage tag
      and on wrong pairs; runs nothing; no GPU.
"""
import os
import sys

import stage4qk_run as Q

K = Q.K
STAGE_TAGS = ('c20j0skp10', 'c20j0bkp10', 'c20j0sk101p10', 'c20j0bk101p10',
              'c20j0skp20', 'c20j0bkp20', 'c20j0sk101p20', 'c20j0bk101p20')
TAG_WEIGHT = {'p10': 0.10, 'p20': 0.20}
ETA = 1.05


def etawr():
    v = os.environ.get('T3_ETAWR', '')
    try:
        e, w = (float(x) for x in v.split(','))
    except ValueError:
        raise SystemExit(f'stage4qm_run: T3_ETAWR={v!r} is not "eta,weight"')
    return e, w


def tag_rule(tag, on, eta, wr):
    """-> None if allowed, else the reason"""
    if not on:
        return None if tag.endswith('ph0') else \
            f'T3_PHASE=0 needs a tag ending in ph0 ({tag!r})'
    end = tag[-3:]
    if end not in TAG_WEIGHT:
        return (f'phase fix on (T3_PHASE=1) needs a tag ending in p10 or '
                f'p20 ({tag!r})')
    if eta != ETA or wr != TAG_WEIGHT[end]:
        return (f'tag {tag!r} names weight {TAG_WEIGHT[end]:g} but T3_ETAWR '
                f'is {eta:g},{wr:g} (eta must be {ETA:g})')
    if not tag.startswith(Q.TAG_PREFIXES):
        return f'tag {tag!r} does not start with {Q.TAG_PREFIXES}'
    return None


def check():
    Q.check()   # OFF == stage4qg_runk byte for byte; ON = OFF + PH1, PH2
    assert K.build is Q._ORIG_BUILD  # nothing installed by this import
    for tag in STAGE_TAGS:
        assert tag_rule(tag, True, ETA, TAG_WEIGHT[tag[-3:]]) is None, tag
        other = 0.20 if tag.endswith('p10') else 0.10
        assert tag_rule(tag, True, ETA, other) is not None, tag
        assert tag_rule(tag, True, ETA, 0.15) is not None, tag
        assert tag_rule(tag, False, ETA, TAG_WEIGHT[tag[-3:]]) is not None
    for bad in ('c20j0skp15', 'c20j0ske10', 'c20j0skph0'):
        assert tag_rule(bad, True, ETA, 0.10) is not None, bad
    assert tag_rule('c20j0skp10', True, 1.00, 0.10) is not None
    assert tag_rule('c20j0skph0', False, ETA, 0.10) is None
    print(f"stage4qm_run --check: the tag-weight rule accepts the eight "
          f"stage tags only at their own weight ({', '.join(STAGE_TAGS)}); "
          f"refuses p15, e10, ph0 under the fix, a wrong weight and a wrong "
          f"eta; nothing run", flush=True)


def main():
    args = sys.argv[1:]
    if args == ['--check'] or os.environ.get('S4QG_CHECK_ONLY', '') == '1':
        check()
        return
    on = Q.phase_on()
    tag = os.environ.get('T3_TAG', '')
    eta, wr = etawr()
    why = tag_rule(tag, on, eta, wr)
    if why:
        raise SystemExit(f'stage4qm_run: {why}; stopped before any work')
    print(f"stage4qm_run: phase fix {'ON' if on else 'OFF'} (T3_PHASE="
          f"{'1' if on else '0'}), tag {tag}, T3_ETAWR {eta:g},{wr:g}",
          flush=True)
    # the lifts of calcs/stage4qk_run.py main(), with the tag rule above in
    # place of its 'p15' rule
    assert K.TAG_PREFIX == 'c20j0sk', K.TAG_PREFIX
    K.TAG_PREFIX = Q.TAG_PREFIXES
    K.build = Q.build
    # stage4qg_runk.main(): depth refusal, refusal to overwrite the tag's
    # outputs (stage4qg_run.outputs_of), T3_FPMX, exec of build(path)
    K.main()


if __name__ == '__main__':
    main()
