#!/usr/bin/env bash
# WB2 tables: the identity proof of the new queue against WB1's (no fit is
# run, nothing of WB1 is written). Collects the dry outputs of both queues and
# the new wrapper's plan, then calcs/dr4_wb2_tables_dry.py compares them field
# by field and writes data/dr4_wb2_tables_dry.txt.
#   bash calcs/dr4_wb2_tables_dry.sh
set -u
ADIR=data/dr4_wb1_pull_A_20261219T112642Z
T=$(mktemp -d data/dr4_wb2_tables_drytmp_XXXXXX) || exit 2
OLD=""; NEW20=""; NEW=""
for h in 674 730; do for p in 31 101 202 303 404 505; do
  OLD="$OLD q${h}w20rnp${p}"; NEW20="$NEW20 wb2q${h}w20rnp${p}"
  NEW="$NEW wb2q${h}w25rnp${p} wb2q${h}w30rnp${p}"
done; done
WB1R_ADIR=$ADIR bash calcs/dr4_wb1_real.sh dry $OLD > "$T/old_dry.txt" 2>&1; echo "old dry exit $?" > "$T/rc.txt"
bash calcs/dr4_wb2_tables.sh dry $NEW20 $NEW > "$T/new_dry.txt" 2>&1; echo "new dry exit $?" >> "$T/rc.txt"
bash calcs/dr4_wb2_tables.sh plan wb2q674w20rnp31 > "$T/plan20.txt" 2>&1; echo "plan w20 exit $?" >> "$T/rc.txt"
bash calcs/dr4_wb2_tables.sh plan wb2q674w25rnp31 > "$T/plan25.txt" 2>&1; echo "plan w25 exit $?" >> "$T/rc.txt"
bash calcs/dr4_wb2_tables.sh plan wb2q730w30rnp505 > "$T/plan30.txt" 2>&1; echo "plan w30 exit $?" >> "$T/rc.txt"
WB1_SAMPLE=cand WB1_LIST=v4 py -X utf8 calcs/dr4_wb1_real_queue.py grids q > "$T/old_grids.txt" 2>&1
WB1_SAMPLE=cand WB1_LIST=v4 py -X utf8 calcs/dr4_wb2_tables_queue.py grids > "$T/new_grids.txt" 2>&1
bash calcs/dr4_wb2_tables.sh list > "$T/new_list.txt" 2>&1; echo "new list exit $?" >> "$T/rc.txt"
WB1_SAMPLE=cand WB1_LIST=v4 WB1R_ADIR=$ADIR py -X utf8 calcs/dr4_wb2_tables_dry.py "$T"
rc=$?
rm -rf -- "$T"
exit $rc
