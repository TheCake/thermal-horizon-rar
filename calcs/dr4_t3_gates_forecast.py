# DR4 Test 3, descriptive read (dated addition of 2026-12-08 to
# PREREG-DR4-T3T4.md, A3 (b)): the outcome of the Section 11 gates on the
# real DR4 errors, read from the two mock outputs, and the forecast that
# is committed before pull B. No DR4 proper motion or parallax is read
# here: the inputs are the two mock outputs and the reader's output on
# the EDR3 velocities of the same pairs.
#
# Usage (repo root):
#   py -X utf8 calcs/dr4_t3_gates_forecast.py  -> data/dr4_t3_gates_forecast.txt
import io, os, re, sys, time

SETS = (('first set (truths carried over from the fit of the EDR3-'
         'configuration tables: the plan\'s "DR4-error-scaled mocks")',
         'data/dr4_t3_read_gates_mocks.txt'),
        ('second set (truths are the best fit of the DR4-configuration '
         'tables to the EDR3 velocities: the EDR3 width kept in absolute '
         'terms)',
         'data/dr4_t3_read_gates_abs_mocks.txt'))
EDR3 = 'data/dr4_t3_read_edr3x_letters.txt'
OUT = 'data/dr4_t3_gates_forecast.txt'
ROW = re.compile(r'^\| (\d\.\d) \| (0\.\d\d)(\*?) \| (\d+)/(\d+)s \| (\d+) '
                 r'\| (\d+) \| (\d+) \|')
L = []


def P(s=''):
    print(s)
    L.append(s)


def read_set(path):
    """{law: [(alpha, f_comp, starred, det_lower, det_upper, null, limit,
    small)]}, the gate lines and the veto lines of one mock output."""
    rows, gates, veto, law = {}, [], [], None
    for s in io.open(path, encoding='utf-8').read().split('\n'):
        m = re.match(r'^generated with law (\w+) ', s)
        if m:
            law = m.group(1)
            rows[law] = []
        m = ROW.match(s)
        if m and law:
            g = m.groups()
            rows[law].append((float(g[0]), float(g[1]), g[2] == '*')
                             + tuple(int(x) for x in g[3:]))
        if re.match(r'^  (DETECTION|NULL|LIMIT): reach at alpha', s):
            gates.append(s)
        if re.match(r'^(DETECTION|NULL|LIMIT): ', s):
            veto.append(s)
    return rows, gates, veto


def summary(rows):
    for law in rows:
        R = [r for r in rows[law] if not r[2]]
        top = max(R, key=lambda r: r[3])
        det_else = max(r[3] for r in R if r is not top)
        lim = max(R, key=lambda r: r[6])
        lim_else = max(r[6] for r in R if r is not lim)
        star = [r for r in rows[law] if r[2]]
        P(f"  generated with {law}: DETECTION by {top[3]} of 100 at alpha = "
          f"{top[0]}, companion fraction {top[1]:.2f} (at most {det_else} at "
          f"any other gated truth); NULL by {max(r[5] for r in R)}; LIMIT by "
          f"{lim[6]} at alpha = {lim[0]}, companion fraction {lim[1]:.2f} "
          f"(at most {lim_else} at any other gated truth); DETECTION at "
          f"alpha = 0 with a companion fraction of 0.50: "
          f"{max(r[4] for r in star)}")


FORECAST = """FORECAST (written 2026-12-08 after the gates above and before pull B; no
DR4 proper motion or parallax has been read)

F1 Letter: none. Test 3 has stopped (dated addition, A1) and the read
   fires no letter (A3 c). Independently of that, both mock sets on the
   real errors veto DETECTION, NULL and LIMIT on reach.
F2 The reader's line "LETTER (data, before bootstrap and power-gate
   vetoes)" on the DR4 velocities: unnamed 0.80, LIMIT 0.10,
   SMALL-AMPLITUDE 0.04, DETECTION 0.04, NULL 0.02. Basis: the same
   line on the EDR3 velocities of these pairs (quoted above); at
   alpha = 0 the mocks return LIMIT only when the true companion
   fraction is 0.10 and nothing named otherwise; DETECTION must hold at
   every companion node and is returned only at alpha = 1.0 with a
   companion fraction of 0.35.
F3 Preferred amplitude a_S (grid value). At the companion node 0.35: at
   most 0.1 in all 12 configurations of the nested option, 0.70. At the
   node 0.10, largest value over its 12 configurations: below 0.2,
   0.25; 0.2 to 0.6, 0.55; above 0.6, 0.20. (EDR3 velocities: 0.00 at
   the node 0.35 and at most 0.40 at the node 0.10.)
F4 Largest D0 over the 36 configurations of the nested option: below
   10, 0.35; 10 to 25, 0.40; 25 or more, 0.25. (EDR3 velocities:
   +11.01.)
F5 Model-free ratio of calcs/stage4q_perspective.py, median velocity of
   wide against close pairs on the DR4 proper motions (EDR3: 1.086):
   below 1.05, 0.20; 1.05 to 1.11, 0.70; above 1.11, 0.10. On the
   13,329 pairs kept under both matching rules it lies within 0.01 of
   the value on the 14,070 pairs: 0.85.
F6 Wall-clock, measured on the tables above (three options in parallel
   on one GPU: fine grid 2 h 33 min, extension 1 h 27 min; one mock set
   17 min). (i) Fits on the DR4 velocities, three options: about 4 h.
   (ii) Letter lines, bootstrap of 2,000 resamples and the model-free
   ratios on both samples: under 1 h. (iii) Each co-read that needs its
   own tables (DT = 0, EDR3 quartile membership, DR4 parallax, and
   T = 5.49 yr if compute allows): about 4 h. (i) and (ii) about 5 h
   after pull B; the co-reads within about 24 h after pull B.

The probabilities of F2 to F5 are forecasts of printed numbers. None is
a credence of DR4.md 9A: the read moves neither the anomaly-real number
(35) nor the mechanism number (8), whatever it shows."""


def main():
    P("DR4 Test 3, descriptive read: gates of Section 11 on the real DR4 "
      "errors and the forecast before pull B, "
      + time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()))
    P("DESCRIPTIVE READ (dated addition of 2026-12-08 to PREREG-DR4-T3T4.md): "
      "Test 3 has stopped under its lost-pair rule and contributes 0; no "
      "letter fires and no credence moves.")
    P("pull B present: %s" % os.path.exists('data/dr4_t3_pull/pullB.vot'))
    P()
    P("GATES (model tables of the tags evn, ev0, ev1: DR4 errors of pull A, "
      "pairs matched through gaia_source, EDR3 velocities as stand-in; "
      "strata clauses only, so DETECTION and NULL counts are upper bounds)")
    nveto = 0
    for name, path in SETS:
        rows, gates, veto = read_set(path)
        P(f"{name}, {path}:")
        summary(rows)
        for s in gates + veto:
            P("  " + s.strip())
        nveto += sum('vetoed' in s for s in veto)
    P(f"letters vetoed: {nveto} of 6 (three letters, two sets)")
    P()
    P(f"EDR3 velocities of the frozen sample, 14,071 pairs ({EDR3}):")
    amax, d0 = {}, []
    for s in io.open(EDR3, encoding='utf-8').read().split('\n'):
        m = re.match(r'^  \[.*\| node (0\.\d\d) \|.*\] a_S (\d\.\d\d) '
                     r'\(.*?\) D0 ([+-]\d+\.\d\d) ', s)
        if m:
            amax[m.group(1)] = max(amax.get(m.group(1), 0.0),
                                   float(m.group(2)))
            d0.append(float(m.group(3)))
        if s.startswith('LETTER (data'):
            P("  " + s)
    P(f"  {len(d0)} configurations; largest a_S per companion node: "
      + ", ".join(f"{k}: {amax[k]:.2f}" for k in sorted(amax))
      + f"; largest D0: {max(d0):+.2f}")
    P()
    for s in FORECAST.split('\n'):
        P(s)
    io.open(OUT, 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')


if __name__ == '__main__':
    sys.exit(main())
