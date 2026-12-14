STAGE 4QE, step E4: the six figures of Paper 1 on corrected pair velocities
written by calcs/stage4qe_figures.py, 2026-12-14 23:18:31 UTC; GPU used; checks: 40, failed: 0

The correction: the turn of the east/north axes between the two stars of a pair is removed from
the pair velocities (switch T3_ROT=1 of calcs/dr4_t3_loader.py). The design of the figures is not
changed; only what they plot.

File names are those of the paper (Figures 4, 5, 6 of the text are the files fig6_phantom,
fig4_census, fig5_medians). A file whose name ends in _waiting is NOT a figure for the paper yet:
an element in it is not drawn, or is drawn from a stored text whose cell has not been read on the
corrected fits. A file without the suffix is complete.

'Switch off' = calcs/paper1_figures.py with T3_ROT unset; 'reference' = the figure script as it
was before this stage (sha256 63798c705a5b275f, the hash that data/stage4qe_reads.txt of
2026-12-14 13:51 UTC names for it), run unchanged with its outputs sent to a scratch directory.
Compared is everything a figure plots (lines, bars, spans, texts, error bars, ticks, limits),
value for value, read from the figure object; then the PNG of the switch-off run against the
committed one, pixel by pixel.

Queue steps are those of calcs/stage4qe_queue.sh: A31 and A101 (older-rule fits of the full
sample), M1 (the narrow-bin meter).

IN SHORT (one line per figure; the sections below give the detail)
  Figure 1 (fig1_vgamma): complete; switch-off checks: 2 of 2 pass
  Figure 2 (fig2_dosecurve): complete; switch-off checks: 2 of 2 pass
  Figure 3 (fig3_priorfamily): complete; switch-off checks: 2 of 2 pass
  Figure 4 (fig6_phantom): complete; switch-off checks: 2 of 2 pass
  Figure 5 (fig4_census): complete; switch-off checks: 2 of 2 pass
  Figure 6 (fig5_medians): complete; switch-off checks: 2 of 2 pass

--------------------------------------------------------------------------------------------------
Figure 1  (file fig1_vgamma): scaled velocity and angle in four separation bins: data histograms and two model curves
  STATE: drawn, complete: fig1_vgamma.png, fig1_vgamma.pdf
  SWITCH-OFF CHECK (and the checks of the routes behind the corrected values):
    PASS  Figure 1 (fig1_vgamma), switch off: everything plotted against the reference: 748
      plotted values, texts, ticks and limits equal
    PASS  Figure 1 (fig1_vgamma.png), switch off: the image against the committed
      papers/figs/fig1_vgamma.png of HEAD: 1530x690 pixels, all equal
    PASS  corrected run, the cells of the model side by the scripts' own lines on the stored
      older-rule cubes against the stored texts (7K-a: Newton-best and best cell per family; 7L:
      the same cells; 11G: Newton-best cell; 11G: cells of its boosted rows): 6 of 6, 6 of 6, 2
      of 2 and 20 of 20 cell lines found
    PASS  corrected run, the same lines on the switch-off cubes of the queue's run return the
      cells of the stored cubes: 6 and 20 cells
    PASS  corrected run, Figure 1, data histograms of this run against the per-pair cells of the
      corrected leg: pairs per separation bin [9950, 2684, 1223, 214]
  NUMBERS PRINTED INSIDE THE FIGURE (texts with a digit; before = switch off, after = corrected):
    unchanged: boosted cell ($\alpha=0.5$); 0.2-2 kAU; 2-6 kAU; 6-20 kAU; 20-50 kAU
  WHAT CHANGES IN WHAT IS PLOTTED (switch off -> corrected):
    panel 1 (scaled velocity, 0.2-2 kAU), data: 13 of 20 points change, the largest by -3 (from
      127 to 124)
    panel 2 (scaled velocity, 2-6 kAU), data: 15 of 20 points change, the largest by +8 (from
      144 to 152)
    panel 3 (scaled velocity, 6-20 kAU), data: 14 of 20 points change, the largest by +11 (from
      205 to 216)
    panel 4 (scaled velocity, 20-50 kAU), data: 12 of 20 points change, the largest by +8 (from
      10 to 18)
    panel 5 (angle, 0.2-2 kAU), line in #000000ff, y values: [1740, 1768, 1696, 1608, 1558,
      1580] -> [1742, 1768, 1701, 1606, 1556, 1577]
    panel 6 (angle, 2-6 kAU), line in #000000ff, y values: [521, 515, 445, 384, 389, 430] ->
      [522, 516, 444, 380, 388, 434]
    panel 7 (angle, 6-20 kAU), line in #000000ff, y values: [230, 190, 197, 192, 196, 218] ->
      [234, 186, 186, 201, 193, 223]
    panel 8 (angle, 20-50 kAU), line in #000000ff, y values: [43, 30, 33, 26, 38, 44] -> [45,
      38, 19, 29, 39, 44]
  REMARKS:
    The model curves read no pair velocity: they depend on the correction only through the cell
      they are evaluated at (the Newton-best cell of the older-rule cube, realization 31, simple
      family), through nothing else. If that cell does not move, the curves of the corrected
      figure are those of the committed one.
    No number is printed inside this figure but the bin titles.

--------------------------------------------------------------------------------------------------
Figure 2  (file fig2_dosecurve): (a) fitted amplitude per quality quartile; (b) the narrow-bin noise diagnostic
  STATE: drawn, complete: fig2_dosecurve.png, fig2_dosecurve.pdf
  SWITCH-OFF CHECK (and the checks of the routes behind the corrected values):
    PASS  Figure 2 (fig2_dosecurve), switch off: everything plotted against the reference: 95
      plotted values, texts, ticks and limits equal
    PASS  Figure 2 (fig2_dosecurve.png), switch off: the image against the committed
      papers/figs/fig2_dosecurve.png of HEAD: 1230x480 pixels, all equal
    PASS  corrected run, Figures 2a and 3a: the strata tables of tag c20 rebuilt with the switch
      unset against the stored tables of the tag, largest |difference| in lnL; amplitude nodes
      and companion prior as in the tables the figure script reads: 1.091e-11 (mark 1e-09);
      nodes and prior equal: True; measured, not checked: the tables of the tag against the
      tables the figure script reads (data/stage9i_tables_*, data/stage9j_tables_*, ceiling term
      1.4142) differ by up to 6.24; with the switch set the tables of the tag move by up to
      16.75
    PASS  corrected run, Figure 2a, the route (per-quartile read of calcs/stage11b_r1read.py on
      the tables of tag c20 rebuilt with the switch unset) against the 16 amplitudes the figure
      script's own lines parse from data/stage9j_stdext_t3c20.txt, the text the run of the tag
      wrote: values that differ: 0 of 16; measured, not checked: 13 of 16 differ from the
      amplitudes of the committed figure (data/stage9j_stdext.txt, ceiling term 1.4142)
    PASS  corrected run, Figures 2a and 3a against the detail lines S15 to S18 and S49 of
      data/stage4qe_reads_c20.txt (per-quartile amplitudes and the posterior share of zero
      amplitude on the tables of tag c20, before and after): 40 of 40 numbers equal to the
      printed digits
  NUMBERS PRINTED INSIDE THE FIGURE (texts with a digit; before = switch off, after = corrected):
    unchanged: simple, r31; occupation, r31; simple, r101; occupation, r101; flat-prior mean
      (2.00); returns from injected truths 1.0-2.4; realization 31; realization 101
  WHAT CHANGES IN WHAT IS PLOTTED (switch off -> corrected):
    panel 1 ((a) fitted amplitude by astrometric quality), simple, r31, y values: [0.149, 0.118,
      0.114, 0.679] -> [0.099, 0.168, 0.064, 0.709]
    panel 1 ((a) fitted amplitude by astrometric quality), occupation, r31, y values: [0.213,
      0.101, 0.164, 0.892] -> [0.250, 0.164, 0.090, 0.620]
    panel 1 ((a) fitted amplitude by astrometric quality), simple, r101, y values: [0.052,
      0.022, 0.174, 0.785] -> [0.080, 0.018, 0.147, 0.701]
    panel 1 ((a) fitted amplitude by astrometric quality), occupation, r101, y values: [0.096,
      0.062, 0.212, 0.864] -> [0.148, 0.042, 0.148, 0.815]
    panel 1 ((a) fitted amplitude by astrometric quality): vertical range [-0.02, 0.94] ->
      [-0.02, 0.85]
    panel 2 ((b) narrow-bin diagnostic (withdrawn calibrator)), realization 31, y values:
      [2.210, 2.170, 2.260, 2.120] -> [2.130, 2.230, 2.300, 2.100]
    panel 2 ((b) narrow-bin diagnostic (withdrawn calibrator)), realization 101, y values:
      [2.130, 2.270, 2.250, 2.300] -> [2.110, 2.190, 2.290, 2.280]
  REMARKS:
    Panel (a): the dotted line at 0.5 and its label are fixed.
    Panel (b): the grey band from 1.89 to 2.13, the dotted line at 2.00 and their two labels are
      written in the figure script (the returns of the meter on mock data,
      data/stage9l_nullinj.txt, and the mean of its grid). They are not parsed and not
      recomputed here.
    Panel (a) of the corrected figure is drawn from the strata tables of tag c20 (the stratified
      fits with the noise term of the model's selection ceiling at its present value; the
      committed figure was drawn from tables made at 1.4142). What changes 'switch off ->
      corrected' in this panel is therefore the sum of that step and of the correction of the
      velocities; the notes below give the two apart.

--------------------------------------------------------------------------------------------------
Figure 3  (file fig3_priorfamily): (a) posterior of the clean strata; (b) amplitude at pinned companion fractions, older rule
  STATE: drawn, complete: fig3_priorfamily.png, fig3_priorfamily.pdf
  SWITCH-OFF CHECK (and the checks of the routes behind the corrected values):
    PASS  Figure 3 (fig3_priorfamily), switch off: everything plotted against the reference: 170
      plotted values, texts, ticks and limits equal
    PASS  Figure 3 (fig3_priorfamily.png), switch off: the image against the committed
      papers/figs/fig3_priorfamily.png of HEAD: 1230x480 pixels, all equal
    PASS  corrected run, Figures 2a and 3a: the strata tables of tag c20 rebuilt with the switch
      unset against the stored tables of the tag, largest |difference| in lnL; amplitude nodes
      and companion prior as in the tables the figure script reads: 1.091e-11 (mark 1e-09);
      nodes and prior equal: True; measured, not checked: the tables of the tag against the
      tables the figure script reads (data/stage9i_tables_*, data/stage9j_tables_*, ceiling term
      1.4142) differ by up to 6.24; with the switch set the tables of the tag move by up to
      16.75
    PASS  corrected run, Figure 3a, the route (the figure script's combiner on the tables of tag
      c20 rebuilt with the switch unset) against its posterior on the stored tables of the tag,
      largest |difference| of a posterior weight: 5.377e-12 (mark 1e-09)
    PASS  corrected run, G-F3 with the switch unset on the tables of tag c20: marginal amplitude
      of the clean strata against the value the run of the tag printed (4 values, <= 0.002): the
      run printed [0.049, 0.026, 0.0, 0.001]
    PASS  corrected run, Figure 3a on the corrected tables: the figure script's combiner against
      the combiner of calcs/stage11b_r1read.py (post9j of calcs/stage4qe_reads.py), weights and
      amplitude nodes: largest |difference| 2.220e-16 (mark 1e-09)
    PASS  corrected run, G-F3 on the corrected tables: marginal amplitude of the clean strata
      against the value the stage 11b reader prints (4 values, <= 0.002): the reader prints
      simple 31 0.006; BE 31 0.002; simple 101 0.000; BE 101 0.008
    PASS  corrected run, Figures 2a and 3a against the detail lines S15 to S18 and S49 of
      data/stage4qe_reads_c20.txt (per-quartile amplitudes and the posterior share of zero
      amplitude on the tables of tag c20, before and after): 40 of 40 numbers equal to the
      printed digits
    PASS  corrected run, Figure 3b, the route (reader C of calcs/stage12a_kernel_read.py, which
      runs the figure script's own pinned-fraction lines) on the stored cubes against the table
      computed in this run: 12 pinned cells and 4 differences equal in every value
    PASS  corrected run, Figure 3b, the same reader on the switch-off cubes of the queue's run
      against the table of this run: equal in every value
  NUMBERS PRINTED INSIDE THE FIGURE (texts with a digit; before = switch off, after = corrected):
    unchanged: simple, r31; occupation, r31; simple, r101; occupation, r101; $\alpha = 0$
      exactly; (b) the amplitude-companion trade (Section 6.1)
    before: +27 to +32 lnL / over Newton
    after:  +21 to +27 lnL / over Newton
  WHAT CHANGES IN WHAT IS PLOTTED (switch off -> corrected):
    panel 1 ((a) clean-strata posterior, measured companion prior), simple, r31, y values:
      [0.662, 0.311, 0.027, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000,
      0.000] -> [0.971, 0.001, 0.027, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000,
      0.000, 0.000]
    panel 1 ((a) clean-strata posterior, measured companion prior), occupation, r31, y values:
      [0.733, 0.266, 0.001, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000,
      0.000] -> [0.989, 0.005, 0.001, 0.000, 0.004, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000,
      0.000, 0.000]
    panel 1 ((a) clean-strata posterior, measured companion prior), simple, r101, y values:
      [0.998, 0.001, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000,
      0.000] -> [0.999, 0.001, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000,
      0.000, 0.000]
    panel 1 ((a) clean-strata posterior, measured companion prior), occupation, r101, y values:
      [0.993, 0.006, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000,
      0.000] -> [0.921, 0.078, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000, 0.000,
      0.000, 0.000]
    panel 1 ((a) clean-strata posterior, measured companion prior): vertical range [-0.05, 1.05]
      -> [-0.05, 1.05]
    panel 2 ((b) the amplitude-companion trade (Section 6.1)), simple, r31, y values: [0.815,
      0.000, 0.000] -> [0.742, 0.000, 0.000]
    panel 2 ((b) the amplitude-companion trade (Section 6.1)), occupation, r31, y values:
      [0.848, 0.271, 0.000] -> [0.853, 0.000, 0.000]
    panel 2 ((b) the amplitude-companion trade (Section 6.1)), simple, r101, y values: [0.905,
      0.442, 0.000] -> [0.813, 0.295, 0.000]
    panel 2 ((b) the amplitude-companion trade (Section 6.1)), occupation, r101, y values:
      [0.704, 0.507, 0.000] -> [0.762, 0.761, 0.000]
    panel 2 ((b) the amplitude-companion trade (Section 6.1)): 1 text(s) leave, 1 come (those
      with a digit are listed above)
  REMARKS:
    Panel (b) prints the range of the lnL gain at the pinned fraction 0.10 ('+27 to +32 lnL over
      Newton' in draft 0.21) and the fixed label 'alpha = 0 exactly' at 0.35. The first is
      computed from the cubes; for the second the corrected run prints whether it still holds
      (notes below).
    Panel (b), the tick label of the last node: the corrected run writes '0.35 (face-value)'
      where the committed figure has '0.35 (measured)'. The text calls 0.35 the face-value
      photometric rate; the measured fraction is 0.29-0.32. With the switch unset the label is
      the committed one.
    Panel (a) of the corrected figure is drawn from the strata tables of tag c20 (the stratified
      fits with the noise term of the model's selection ceiling at its present value; the
      committed figure was drawn from tables made at 1.4142). What changes 'switch off ->
      corrected' in this panel is therefore the sum of that step and of the correction of the
      velocities; the notes below give the two apart.

--------------------------------------------------------------------------------------------------
Figure 4  (file fig6_phantom): velocity-only against joint fits, before and after the window correction
  STATE: drawn, complete: fig6_phantom.png, fig6_phantom.pdf
  SWITCH-OFF CHECK (and the checks of the routes behind the corrected values):
    PASS  Figure 4 (fig6_phantom), switch off: everything plotted against the reference: 58
      plotted values, texts, ticks and limits equal
    PASS  Figure 4 (fig6_phantom.png), switch off: the image against the committed
      papers/figs/fig6_phantom.png of HEAD: 930x510 pixels, all equal
    PASS  corrected run, Figure 4, the route (calcs/stage7jg_read.py from its source on the fpm
      <= 2.4 part of the stored older-rule cubes and their velocity-only twins) against
      data/stage7jg_read.txt: 52 lines, all equal
    PASS  corrected run, Figure 4, the same reader on the switch-off cubes of the queue's run
      against data/stage7jg_read.txt: all lines equal
  NUMBERS PRINTED INSIDE THE FIGURE (texts with a digit; before = switch off, after = corrected):
    unchanged: simple, r31; occupation, r31; simple, r101; occupation, r101
  WHAT CHANGES IN WHAT IS PLOTTED (switch off -> corrected):
    panel 1 (panel 1), simple, r31, y values: [0.470, 0.390, 0.570, 0.500] -> [0.470, 0.390,
      0.560, 0.470]
    panel 1 (panel 1), occupation, r31, y values: [0.510, 0.500, 0.640, 0.630] -> [0.510, 0.500,
      0.640, 0.640]
    panel 1 (panel 1), simple, r101, y values: [0.530, 0.000, 0.640, 0.780] -> [0.530, 0.000,
      0.630, 0.770]
    panel 1 (panel 1), occupation, r101, y values: [0.520, 0.000, 0.670, 0.780] -> [0.520,
      0.000, 0.700, 0.830]
  REMARKS:
    The left pair (fits under the selection window of before correction 22, read from the
      repository's history by the figure script's own two read-only git calls) is not repeated
      on corrected velocities. The labels 'the direction channel vetoes the phantom' and
      'corrected window: channels agree' are fixed texts; for the second the corrected run
      prints whether the bar of gate G-F5 for agreement (0.10) still holds.

--------------------------------------------------------------------------------------------------
Figure 5  (file fig4_census): the perpendicular column and the census
  STATE: drawn, complete: fig4_census.png, fig4_census.pdf
  SWITCH-OFF CHECK (and the checks of the routes behind the corrected values):
    PASS  Figure 5 (fig4_census), switch off: everything plotted against the reference: 139
      plotted values, texts, ticks and limits equal
    PASS  Figure 5 (fig4_census.png), switch off: the image against the committed
      papers/figs/fig4_census.png of HEAD: 810x510 pixels, all equal
    PASS  corrected run, G-F2 on corrected velocities: band and overshoot pairs at s >= 6 kAU,
      then at all separations, from the loader, from the recounted list
      data/ceiling_pairs_rot.csv and from rows P79 and P76 of data/stage4qe_modelfree.txt:
      switch off (9, 2, 39, 23), corrected (8, 2, 37, 23); list 8/2; the record: ((9, 2, 39,
      23), (8, 2, 37, 23))
    PASS  corrected run, the cells of the model side by the scripts' own lines on the stored
      older-rule cubes against the stored texts (7K-a: Newton-best and best cell per family; 7L:
      the same cells; 11G: Newton-best cell; 11G: cells of its boosted rows): 6 of 6, 6 of 6, 2
      of 2 and 20 of 20 cell lines found
    PASS  corrected run, the same lines on the switch-off cubes of the queue's run return the
      cells of the stored cubes: 6 and 20 cells
    PASS  corrected run, Figure 5, inset: the Poisson tail of the observed band count at the
      stored expectations: with nine observed the route gives 0.027-0.033 (the label of draft
      0.21: 0.027-0.033); with 8 observed 0.061-0.073 (row P75 of data/stage4qe_modelfree.txt:
      0.061-0.073); overshoot pairs 2 -> 2, so the stored tail for two or fewer is kept
    PASS  corrected run, Figure 5, inset: the unrounded expectations of the 4QE lines of the
      stage 11G text, printed with two decimals, against the two-decimal values of the same text
      that the figure script parses (fitted Newton cell at s >= 6 kAU and at all separations,
      both realizations): 4.3275 / 3.5072 and 30.6186 / 20.1502 against 4.33 / 3.51 and 30.62 /
      20.15; 4.1600 / 3.3457 and 29.3088 / 19.3359 against 4.16 / 3.35 and 29.31 / 19.34
  NUMBERS PRINTED INSIDE THE FIGURE (texts with a digit; before = switch off, after = corrected):
    unchanged: overshoot / obs 2
    before: forbidden band / obs 9
    before: expected (band, overshoot) at s >= 6 kAU, / the census's own range; observed (9, 2):
      /   fitted Newton cell: (4.2-4.3, 3.4-3.5) /     P(>=9) = 0.027-0.033;  P(<=2) =
      0.320-0.350 /   Newton at companion fraction 0.10: (2.7-3.0, 1.7-1.8) /   Newton at 0.35:
      (6.6-6.7, 5.8-6.2) /   boosted alpha = 0.5 at 0.10: (4.0-5.1, 2.5-3.2); at 0.35: (6.4-7.8,
      5.7-6.6) / retired all-separation convention (0.18): /   model (29-31, 19-20) vs data at
      all s (39, 23)
    after:  forbidden band / obs 8
    after:  expected (band, overshoot) at s >= 6 kAU, / the census's own range; observed (8, 2):
      /   fitted Newton cell: (4.2-4.3, 3.3-3.5) /     P(>=8) = 0.061-0.073;  P(<=2) =
      0.320-0.350 /   Newton at companion fraction 0.10: (2.7-3.0, 1.7-1.8) /   Newton at 0.35:
      (6.6-6.7, 5.8-6.2) /   boosted alpha = 0.5 at 0.10: (4.0-5.1, 2.5-3.2); at 0.35: (6.1-7.8,
      5.5-6.6) / retired all-separation convention (0.18): /   model (29-31, 19-20) vs data at
      all s (37, 23)
  WHAT CHANGES IN WHAT IS PLOTTED (switch off -> corrected):
    panel 1 ($\tilde{v}$ (perpendicular column: $s \geq 6$ kAU, $\gamma \geq 75^\circ$)), bars
      that change (11 of 26; range of the bar, pairs before -> after): 1.00-1.06: 8 -> 9;
      1.06-1.12: 8 -> 6; 1.12-1.18: 4 -> 6; 1.18-1.24: 3 -> 2; 1.24-1.30: 4 -> 5; 1.30-1.36: 2
      -> 3; 1.36-1.42: 4 -> 2; 1.48-1.54: 3 -> 2; 1.54-1.60: 4 -> 3; 1.66-1.72: 2 -> 1;
      2.14-2.20: 0 -> 1
    panel 1 ($\tilde{v}$ (perpendicular column: $s \geq 6$ kAU, $\gamma \geq 75^\circ$)): 2
      text(s) leave, 2 come (those with a digit are listed above)
    panel 1 ($\tilde{v}$ (perpendicular column: $s \geq 6$ kAU, $\gamma \geq 75^\circ$)):
      vertical range [0.00, 8.40] -> [0.00, 9.45]
  REMARKS:
    The expectations in the inset are model side and are printed from the stored text of stage
      11G; they stand if the cells do not move (read after queue steps A31 and A101). Before,
      the tail of nine or more is the one stage 11G printed; after, the tail of the corrected
      count is computed from the stored expectations as printed (two decimals), by a route that
      returns the label of draft 0.21 when it is given nine.
    The expectations of the fitted Newton cell: the corrected run rounds them once from the
      unrounded values in the 4QE lines of the stage 11G text it reads; draft 0.21 printed them
      from the two decimals of that text, which rounds a second time. The other numbers of the
      inset are left as they were; the notes below set each against its unrounded value where
      the text has one.
    The inset box covers the upper part of the bars between 1.48 and 1.72 in the committed
      figure and in the corrected one (the design is not changed here).

--------------------------------------------------------------------------------------------------
Figure 6  (file fig5_medians): median ratios: data and forward model
  STATE: drawn, complete: fig5_medians.png, fig5_medians.pdf
  SWITCH-OFF CHECK (and the checks of the routes behind the corrected values):
    PASS  Figure 6 (fig5_medians), switch off: everything plotted against the reference: 83
      plotted values, texts, ticks and limits equal
    PASS  Figure 6 (fig5_medians.png), switch off: the image against the committed
      papers/figs/fig5_medians.png of HEAD: 960x510 pixels, all equal
    PASS  corrected run, G-F1 on corrected velocities: the anchor ratio and its 68% interval
      (the figure script's own draw, seed 11, 2000 resamples) against row P84 of
      data/stage4qe_modelfree.txt: switch off 1.0784 [1.051, 1.102], corrected 1.0600 [1.038,
      1.082]; the record: ('1.0784', '1.0600', '[1.051, 1.102]', '[1.038, 1.082]')
    PASS  corrected run, the observed step on the Cookson selection: switch-off value of row P84
      of data/stage4qe_modelfree.txt against the value parsed from data/stage7l_step.txt: record
      (0.985, 0.909, 1.06), stage 7L (0.985, 0.909, 1.06); corrected (0.996, 0.904, 1.055)
    PASS  corrected run, the cells of the model side by the scripts' own lines on the stored
      older-rule cubes against the stored texts (7K-a: Newton-best and best cell per family; 7L:
      the same cells; 11G: Newton-best cell; 11G: cells of its boosted rows): 6 of 6, 6 of 6, 2
      of 2 and 20 of 20 cell lines found
    PASS  corrected run, the same lines on the switch-off cubes of the queue's run return the
      cells of the stored cubes: 6 and 20 cells
  NUMBERS PRINTED INSIDE THE FIGURE (texts with a digit; before = switch off, after = corrected):
    none
  WHAT CHANGES IN WHAT IS PLOTTED (switch off -> corrected):
    observed anchor ratio (this work): 1.0784 (1.051 to 1.102) -> 1.0600 (1.038 to 1.082)
    forward model: fitted Newton cell: 1.0140 (1.009 to 1.019) -> 1.0150 (1.010 to 1.020)
    forward model: boosted cells: 1.0807 (1.077 to 1.084) -> 1.0735 (1.059 to 1.088)
    Cookson selection: observed step: 0.9850 (0.909 to 1.060) -> 0.9960 (0.904 to 1.055)
    Cookson selection: fitted Newton cell: 1.0100 (1.010 to 1.010), unchanged
    Cookson selection: boosted cells: 1.0783 (1.075 to 1.081) -> 1.0615 (1.041 to 1.082)
  REMARKS:
    Rows 1 and 4 are data (this script's own draw; the model-free record). Rows 2, 3, 5 and 6
      are model side, from the stored texts of stages 7K-a and 7L; they stand if the cells do
      not move (read after queue steps A31 and A101).
    No number is printed inside this figure.

--------------------------------------------------------------------------------------------------
NOTES OF THE CORRECTED RUN
  Figures 2a and 3a are drawn from the strata tables of tag c20: the stratified fits with the
    noise term of the model's selection ceiling at 2.0 sigma, as the full-sample fits have it.
    The committed figure was drawn from tables made at 1.4142. In the sections of Figures 2 and
    3, 'switch off -> corrected' therefore holds two steps for these panels; the next two notes
    give them apart.
  Figure 2a, amplitude per quartile Q1 to Q4, committed figure (1.4142, switch off) -> 2.0,
    switch off -> 2.0, corrected: [simple 31] [0.149, 0.118, 0.114, 0.679] -> [0.149, 0.116,
    0.12, 0.675] -> [0.099, 0.168, 0.064, 0.709]; [BE 31] [0.213, 0.101, 0.164, 0.892] ->
    [0.198, 0.103, 0.162, 0.883] -> [0.25, 0.164, 0.09, 0.62]; [simple 101] [0.052, 0.022,
    0.174, 0.785] -> [0.052, 0.024, 0.174, 0.738] -> [0.08, 0.018, 0.147, 0.701]; [BE 101]
    [0.096, 0.062, 0.212, 0.864] -> [0.097, 0.076, 0.204, 0.867] -> [0.148, 0.042, 0.148, 0.815]
  Figure 3a, posterior share of zero amplitude on the clean strata, committed figure (1.4142,
    switch off) -> 2.0, switch off -> 2.0, corrected: [simple 31] 0.662 -> 0.569 -> 0.971; [BE
    31] 0.733 -> 0.739 -> 0.989; [simple 101] 0.998 -> 0.999 -> 0.999; [BE 101] 0.993 -> 0.995
    -> 0.921
  Figure 3b on corrected velocities (amplitude / lnL gain at pinned 0.10, 0.20, 0.35): [simple
    31] 0.74/+22.3 0.00/+0.0 0.00/+0.0; [BE 31] 0.85/+26.8 0.00/+0.0 0.00/+0.0; [simple 101]
    0.81/+25.6 0.30/+0.6 0.00/+0.0; [BE 101] 0.76/+21.2 0.76/+1.8 0.00/+0.0; before: [simple 31]
    0.82/+30.2 0.00/+0.0 0.00/+0.0; [BE 31] 0.85/+30.4 0.27/+0.4 0.00/+0.0; [simple 101]
    0.91/+31.9 0.44/+3.1 0.00/+0.0; [BE 101] 0.70/+27.1 0.51/+7.7 0.00/+0.0
  Figure 3b, the label 'alpha = 0 exactly' at 0.35: largest pinned amplitude there 0.000 -> the
    label holds
  Figure 4 on corrected velocities, the rows drawn: [simple 31 2D sq0] a_marg=0.47 dN=+10.5;
    [simple 31 vt sq0] a_marg=0.56 dN=+17.0; [simple 101 2D sq0] a_marg=0.77 dN=+9.9; [simple
    101 vt sq0] a_marg=0.63 dN=+20.2; [BE 31 2D sq0] a_marg=0.64 dN=+8.9; [BE 31 vt sq0]
    a_marg=0.64 dN=+16.0; [BE 101 2D sq0] a_marg=0.83 dN=+15.9; [BE 101 vt sq0] a_marg=0.70
    dN=+18.4
  cells of 7K-a and 7L on the corrected older-rule cubes: 3 of 6 move: realization 31 prof-BE:
    prof-BE      alpha=0.5 eta=1.05 wr=0.2 fcomp=0.2 fpm=3.0 kw=1.0 sq=0.1 -> prof-BE
    alpha=0.0 eta=1.05 wr=0.2 fcomp=0.2 fpm=3.0 kw=1.0 sq=0.1; realization 101 prof-simple:
    prof-simple  alpha=0.5 eta=1.05 wr=0.2 fcomp=0.2 fpm=2.1 kw=1.0 sq=0.1 -> prof-simple
    alpha=0.5 eta=1.05 wr=0.2 fcomp=0.2 fpm=2.4 kw=1.0 sq=0.1; realization 101 prof-BE: prof-BE
    alpha=0.5 eta=1.05 wr=0.2 fcomp=0.2 fpm=3.0 kw=1.0 sq=0.1 -> prof-BE      alpha=1.0 eta=1.05
    wr=0.2 fcomp=0.2 fpm=2.1 kw=1.4 sq=0.1
  cells of the boosted rows of 11G that Figure 5 prints (amplitude 0.5 at companion fractions
    0.10 and 0.35): 3 of 8 move: realization 31 BE     pinned a=0.5 fc=0.35   (a=0.5, fc=0.35,
    fpm=1.8, kw=0.7, sq=0.0) -> BE     pinned a=0.5 fc=0.35   (a=0.5, fc=0.35, fpm=2.1, kw=0.7,
    sq=0.0) (cell index (1, 0, 1, 3, 0, 0, 2, 0, 0) -> (1, 0, 1, 3, 0, 0, 3, 0, 0)); realization
    101 simple pinned a=0.5 fc=0.35   (a=0.5, fc=0.35, fpm=1.2, kw=0.7, sq=0.1) -> simple pinned
    a=0.5 fc=0.35   (a=0.5, fc=0.35, fpm=1.2, kw=0.7, sq=0.0) (cell index (1, 0, 1, 3, 0, 0, 0,
    0, 1) -> (1, 0, 1, 3, 0, 0, 0, 0, 0)); realization 101 BE     pinned a=0.5 fc=0.35   (a=0.5,
    fc=0.35, fpm=2.1, kw=0.7, sq=0.0) -> BE     pinned a=0.5 fc=0.35   (a=0.5, fc=0.35, fpm=1.2,
    kw=0.7, sq=0.1) (cell index (1, 0, 1, 3, 0, 0, 3, 0, 0) -> (1, 0, 1, 3, 0, 0, 0, 0, 1))
  Figure 5, inset, rounding. The fitted Newton cell is printed rounded once from the unrounded
    expectations: (4.2-4.3, 3.3-3.5) (from two decimals, as in draft 0.21, it would read
    (4.2-4.3, 3.4-3.5); DIFFERENT). The other numbers of the inset are left as they were and set
    against their unrounded values: tail of the band count 0.061-0.073 (from the unrounded
    expectations 0.061-0.073); tail of the overshoot count 0.320-0.350 (from the unrounded
    expectations 0.320-0.350); all separations (29-31, 19-20) (rounded once (29-31, 19-20)). The
    companion ladder and the rows at amplitude 0.5 exist with two decimals only; of their values
    4.05, 5.55, 6.65 end in 5, so the first decimal printed for them is not settled by this text

CHECKS THAT BELONG TO NO SINGLE FIGURE (the others are listed under their figures)
  PASS  the reference record on disk was made from the figure script of draft 0.21, as it was
    before this stage changed the file: data/stage4qe_figs_c20/reference/artists.json: sha256
    63798c705a5b275f, expected 63798c705a5b275f; made with the GPU; data/stage4qe_reads.txt
    names 6485ed3069966c2b for calcs/paper1_figures.py
  PASS  console text of the switch-off run against data/paper1_figs.txt (the record of the
    committed figures, all 37 lines): 37 of 37 lines equal
  PASS  corrected run, the shared loader (calcs/dr4_t3_loader.py) with T3_ROT unset against the
    inline block of the figure script: mask, separations, masses, velocities, angles, errors:
    14071 pairs; arrays that differ in any value: none
  PASS  corrected run, the shared loader with T3_ROT=1: the same pairs, separations, masses and
    errors: 14071 pairs; velocity or angle changed in 14071; largest change of the scaled
    velocity 1.412
  PASS  corrected run, the legs of calcs/stage4qd_edr3_refit.py on the strata files of tag c20
    (stored cell log-probabilities times the pairs of the shared loader) hold the pairs of this
    script, each in the same quality quartile and separation bin in both legs: 14071 pairs; in
    another (velocity, angle) cell after the correction: 640, by separation bin [99, 180, 259,
    102]; data/stage4qe_reads_c20.txt has (640, [99, 180, 259, 102])
  PASS  corrected run, queue run, simple 31: its switch-off cube and velocity-only twin against
    the stored older-rule cube and twin: equal in every bit
  PASS  corrected run, queue run, simple 101: its switch-off cube and velocity-only twin against
    the stored older-rule cube and twin: equal in every bit
  PASS  corrected run, queue run, BE 31: its switch-off cube and velocity-only twin against the
    stored older-rule cube and twin: equal in every bit
  PASS  corrected run, queue run, BE 101: its switch-off cube and velocity-only twin against the
    stored older-rule cube and twin: equal in every bit

FILES
  fig*.png, fig*.pdf: the figures of the corrected run.
  paper1_figs.txt: the console text of the corrected run (lines that start with 4QE are those of
    this stage).
  status.json, artists.json: the checks and waits of the corrected run; everything its figures
    plot, as exact values.
  switch_off/: the same two records of the switch-off run.
  reference/: the record of the reference run, its console text, and the figure script as it was
    before this stage (a copy, kept so that the reference can be run again with the GPU).

To finish after the queue: S4QE_STRATA=c20 py -X utf8 calcs/stage4qe_figures.py --gpu   (run time of this run: 339 s)
