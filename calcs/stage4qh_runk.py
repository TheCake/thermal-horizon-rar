"""Stage 4QH (calcs/stage4qh_spec.md, the runs "wobble factor free at
w = 0.10", run k10b): calcs/stage4qg_runk.py for the occupation (BE)
family. calcs/stage4qg_runk.py is imported and run unchanged, with ONE
refusal lifted: it accepts only tags starting with 'c20j0sk' (TAG_PREFIX);
here a tag starting with 'c20j0sk' OR 'c20j0bk' is accepted. Nothing else
differs: the replacements of the joint grid and of part K (KW_GRID on
0.25, 0.35, 0.5, 0.7 and the synthetic truth at kw = 1.0 via
KW_TRUTH_GRID), every assertion on their counts, the refusal of the depth
term, the refusal to overwrite existing outputs of the tag, and the
T3_FPMX rule are those of calcs/stage4qg_runk.py, executed by its own
main(). calcs/stage4qg_runk.py itself does not test the family or
T3_ETAWR (neither is refused there), so nothing else needs lifting.

Usage (repository root, environment set by calcs/stage4qh.sh):
  py -X utf8 calcs/stage4qh_runk.py calcs/stage9i_finealpha.py
  py -X utf8 calcs/stage4qh_runk.py calcs/stage9j_stdext.py
  py -X utf8 calcs/stage4qh_runk.py --check     (as calcs/stage4qg_runk.py)
"""
import stage4qg_runk as K

TAG_PREFIXES = ('c20j0sk', 'c20j0bk')

# the one lift: str.startswith takes a tuple; the assertion text of
# stage4qg_runk.main() then names the tuple
assert K.TAG_PREFIX == 'c20j0sk', K.TAG_PREFIX
K.TAG_PREFIX = TAG_PREFIXES

if __name__ == '__main__':
    K.main()
