What the Cadoni-Tuveri law predicts for wide binaries near the Sun,
and what the present model tables contain
==================================================================

2026-12-17. EDR3-era forward model; no data are read; moves no credence.

Script calcs/dr4_prediction_table.py; outputs data/dr4_prediction_table.txt and
data/dr4_prediction_table_v2.txt (argument v2; sections D and E are in this file only).

## 1. The law
Observed acceleration g = nu(y) g_N with y = g_N / a0 and nu(y) = 1 / (1 - exp(-sqrt(y)))
(Cadoni and Tuveri 2019; labelled BE in the outputs). The scale is a0 = c H0 / (2 pi):
1.0422e-10 m/s^2 for H0 = 67.4 km/s/Mpc and 1.1288e-10 m/s^2 for H0 = 73.0. For comparison the
"simple" function nu(y) = 1/2 + sqrt(1/4 + 1/y) is evaluated at the same a0.

## 2. Formulation and Galactic field
- Modified-Poisson (QUMOND) solution for a point mass M in a uniform Newtonian external field:
  nu acts on the magnitude of the total Newtonian field (calcs/qumond_efe_solver.py L31-33).
- Force factor F = radial internal force averaged over all directions / (G M / r^2) (same file,
  L63); v/v_N = sqrt(F); a test star in the field of the total mass M; r = 3D separation.
- Galactic field: V^2/R with V = 233 km/s, R = 8.2 kpc, i.e. 2.1456e-10 m/s^2
  (calcs/dr4_prediction_table.py L160), read as the observed (total) field. Its Newtonian
  counterpart, from y nu(y) = g/a0, is 1.438 a0 (H0 = 67.4) and 1.290 a0 (H0 = 73.0).

## 3. The prediction (v/v_N; separation in thousand AU)
    Cadoni-Tuveri, H0 = 67.4      r = 2     6       10      20      plateau
      M = 1.0 Msun                  1.012   1.135   1.143   1.144   1.144
      M = 1.5 Msun                  1.005   1.112   1.142   1.144   1.144
      M = 2.0 Msun                  1.002   1.089   1.141   1.144   1.144
    Cadoni-Tuveri, H0 = 73.0
      M = 1.0 Msun                  1.014   1.148   1.157   1.158   1.158
      M = 1.5 Msun                  1.006   1.121   1.156   1.158   1.158
      M = 2.0 Msun                  1.003   1.097   1.154   1.158   1.158
    simple function, plateau:       1.168 (H0 = 67.4), 1.181 (H0 = 73.0)
The plateau is the external-field-dominated limit sqrt(nu_e (1 + K_e/3)), K = d ln nu / d ln y at
the external field (section B(ii) of the outputs), independent of M and r. If V^2/R is read as
the Newtonian field instead, the plateau of the law is 1.10 (H0 = 67.4) and 1.11 (H0 = 73.0).

## 4. What the stored tables of the fits contain
- The EDR3 fits read data/efe_boost_{simple,be}_g1p2.npy (calcs/stage9i_finealpha.py L141-142,
  looked up at L384) with a0 = 1.2e-10 m/s^2 (L135: 7.99e-7 AU/yr^2) and a Newtonian external
  field of 1.2 a0 = 1.44e-10 m/s^2, for both laws. They do not use a0 = c H0 / (2 pi).
- The solver re-run at that field reproduces the stored tables to 0.00 per cent
  (calcs/stage4k_quadrupole.py L139-147; data/stage4k_quadrupole.txt L6, L9).
- The orbit integrator applies the table as a central force F(g_N/a0) g_N
  (calcs/stage2b_population.py L91-103). The strength A enters as 1 + A (F - 1)
  (calcs/stage9i_finealpha.py L878, calcs/stage9j_stdext.py L797): A = 0 is Newton, A = 1 the table.
- In units of A of the stored tables, the Cadoni-Tuveri prediction is A = 0.84 (H0 = 67.4) and
  0.93 (H0 = 73.0) on the plateau. At 2 and 6 thousand AU it lies in 0.69-0.86 and 0.86-0.94,
  depending on mass and separation, because a0 and the field differ from the tables'. For the
  simple function the plateau values are 0.89 and 0.97 (section E of the v2 output).

## 5. What is not modelled
- Orientation. In this formulation F depends on the angle between the pair and the Galactic
  field; the fits use the direction average. Solver output, M = 1, H0 = 67.4: F = 1.39 along the
  field axis (mean of the two poles) and 1.27 across it at 20 thousand AU (far-field limits 1.43
  and 1.25), about 4 per cent in speed; at 6 thousand AU 1.28 and 1.29, the order reversed. The
  solver cannot separate "along" from "against" the field: its odd part is a boundary artefact.
- Two stars of comparable mass. One of the outside derivations (below) reports that equal masses
  lower v/v_N by up to 0.04 at 6 thousand AU and by less than 0.01 at 20. Not verified here.
- A trajectory (modified-inertia) reading of the same law. No number is given: the law alone
  does not fix how the Galactic orbit and the binary orbit combine.

Two independent derivations by other AI models, given only the law and the system, agree with
the direction-averaged v/v_N to 0.0005 and 0.002. One of them also gave direction-dependent factors
(stronger across the field than along it, off ours by up to 0.16 in speed) that our solver
contradicts.

## 6. Checks printed by the script
Eight self-checks, all passing: table limits; the no-field limit of nu; a0 in SI units; fit
lookup against raw table nodes; K against a finite difference; a solver copy against the original
bit for bit; axis, across and mean factors against their far-field limits (within 0.12 per cent);
doubling the radial, angular and multipole resolution changes v/v_N by at most 0.21 per cent.

## 7. Open points for a registration
- Which reading of V^2/R (total or Newtonian) and which H0; the plateau spans 1.10-1.16 across them.
- Whether the orientation dependence is used as a signature; the fits now average it away.
- The field formulation used here predicts a Solar-System quadrupole 4.0-5.8 times the Cassini
  bound for every function the project tested (PREDICTIONS.md L502-503); a trajectory
  formulation avoids it and is not modelled here.
