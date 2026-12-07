# -*- coding: utf-8 -*-
"""Test 3 on DR4: the two time spans and the shift between their mid-epochs.

No catalogue is read. Inputs are four printed statements:
  EDR3: "data collected between 25 July 2014 (10:30 UTC) and 28 May 2017 (08:44 UTC)"
        (Gaia EDR3 release text; the same constants as calcs/dr4_t0_scans.py L109-114).
  DR4 astrometry: data from 11 October 2014 (02:54 UTC) that "cover 1927.8 days or
        5.28 yr" (DR4 astrometry paper, p. 3; DR4-T0-PAPERS.md L1221).
Output: data/dr4_t3_epochs.txt.  Run: py -X utf8 calcs/dr4_t3_epochs.py
"""
from datetime import datetime, timedelta

YEAR = 365.25
e3_0 = datetime(2014, 7, 25, 10, 30)
e3_1 = datetime(2017, 5, 28, 8, 44)
d4_0 = datetime(2014, 10, 11, 2, 54)
d4_span = 1927.8                                   # days, as printed

e3_span = (e3_1 - e3_0).total_seconds()/86400.0
e3_mid = e3_0 + timedelta(days=e3_span/2)
d4_mid = d4_0 + timedelta(days=d4_span/2)
dt = (d4_mid - e3_mid).total_seconds()/86400.0

lines = [
    "Test 3 on DR4: time spans and mid-epoch shift (no catalogue read)",
    f"EDR3 span          {e3_span:9.3f} d = {e3_span/YEAR:.4f} yr (the model uses 2.83 yr, as in Paper 1)",
    f"DR4 span (printed) {d4_span:9.3f} d = {d4_span/YEAR:.4f} yr (the model uses 5.28 yr)",
    f"EDR3 mid-epoch     {e3_mid:%Y-%m-%d %H:%M} UTC",
    f"DR4 mid-epoch      {d4_mid:%Y-%m-%d %H:%M} UTC",
    f"shift DT           {dt:9.3f} d = {dt/YEAR:.4f} yr -> DT = {dt/YEAR:.2f} yr",
]
print("\n".join(lines))
with open('data/dr4_t3_epochs.txt', 'w', encoding='utf-8', newline='\n') as f:
    f.write("\n".join(lines) + "\n")
