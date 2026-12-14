# Index by idea

What this is. The record of this program (LOG.md, DIARY.md, PREDICTIONS.md, the notes)
is ordered by date and by stage code. This file is ordered by what an idea is ABOUT, so
that "did we already test X against Y?" is one search. It was extracted from the record
on 2026-12-12 and is a pointer, never a source: the verdict that counts is the one at
the place named in the last column.

How to use it. Search this file for the property in plain words (gas, pressure,
rotation speed, luminosity, surface brightness, density, environment, external field,
host distance, isolation, redshift, expansion rate, a0, curve shape, mass-to-light,
distance, inclination, data quality, selection, separation, eccentricity, companions,
astrometric quality, radial velocity, metallicity, age, star formation, tides, memory,
entropy, horizon), or open the section of its group. Before any new test: search here
first, then read the place it points to.

How it is kept. One row is added in the same commit as every new verdict, in the
group the idea is about. A verdict that later changes gets a new row; the old row
stays and is marked "superseded" in its verdict.

Verdict words. HOLDS, FAILS, UNDECIDED, POWER-LIMITED (the data could not decide and a
power check said so), RETRACTED, CORRECTED, OPEN, NOT RUN, STOPPED, MEASURED (a number
with no pass mark), DO NOT REDO (with the reason).

Rows: 681 in 23 groups. Sources: LOG.md lines 1 to 295, the do-not-redo lists of
DIARY.md, PREDICTIONS.md, PAPER4-SEED.md Part B, TODO.md items 27 to 32.

How far to trust it. On the day it was built, 36 rows drawn at random (6 from each of
the six extraction passes) were checked against the places they cite: 34 said what the
source says, 1 stated a verdict more strongly than its source, 1 pointed at the wrong
line, none contradicted its source. Those two and one incomplete verdict were
corrected. Expect about one row in twenty to be off in such ways, and read the source.


## GAS (30)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Do gas-dominated galaxies read the same c1 dial as others? | gas, curve shape | SPARC gas-dominated galaxies | MEASURED: dial tension, GD interior at c1 ~ -0.8; gas budget cleared |  | 8S/8S-b; LOG.md:99 |
| Is the gas-dominated dial tension a statistical fluke? | gas, curve shape | SPARC gas-dominated galaxies | HOLDS: 0/300 bootstrap replicates reach the dial; split hardened |  | 8V; LOG.md:103 |
| Is the gas-dominated tension about acceleration regime or galaxy type? | gas, curve shape | SPARC galaxies | MEASURED: galaxy type, not regime; DD deep points never vote like GD (0/200) |  | 8X; LOG.md:105 |
| Is the gas-dominated dial tension driven by SPARC quality flags? | gas, data quality | SPARC gas-dominated galaxies | HOLDS: quality-blind; Q1 and Q2 same dial; V-ordering replicates |  | 9B; LOG.md:109 |
| Is the gas-dominated dial an artifact of unconverged rotation curves? | gas, curve shape | SPARC gas-dominated galaxies | HOLDS: artifact point-dead; converged GD reproduces -1.395; GRAY by letter |  | 9M; LOG.md:121 |
| Does the gas-dominated dial anomaly replicate on independent LITTLE THINGS dwarfs? | gas, curve shape | LITTLE THINGS Oh+15 dwarfs | POWER-LIMITED: neither arm passed injection power gate; sky never read |  | 9R; LOG.md:140 |
| Does a two-world contest on LITTLE THINGS replicate the gas-dominated anomaly? | gas, curve shape | LITTLE THINGS Oh+15 dwarfs | POWER-LIMITED: by one injection (15/20 vs 16/20); TODO 28 closed at this input |  | 9R-b; LOG.md:141 |
| Do Iorio+17 dwarf rotation curves replicate the gas-dominated anomaly? | gas, curve shape | Iorio+17 LITTLE THINGS curves | POWER-LIMITED: 47 points / 6 galaxies; sample-size limited; sky never read |  | 9R-c; LOG.md:147 |
| Do gas-rich anchored galaxies prefer a different interpolating form? | gas, curve shape | SPARC anchored leg | UNDECIDED: reversal not established, P_boot 0.920-0.930 < 0.95 | 2026-09-21 | 10V; ROUND 48; LOG.md:221 |
| Are the gas-dominated bootstrap and immunity rows real? | gas, curve shape | SPARC gas-dominated | RETRACTED: confirmed scan-edge artifacts (read grade) | 2026-10-13 | 8S; LOG.md:248 |
| Do faint dwarfs exceed the equation below the speed where warm gas is no longer held? | gas, rotation speed | Local Group dwarfs | OPEN: lead after the fact; near 17 km/s, Leo T 1.76 | 2026-12-12 | seed note; LOG.md:294 |
| At equal slow rotation speed, do gas-dominated and disk-dominated galaxies differ in curve shape? | gas, rotation speed, curve shape | SPARC galaxies | HOLDS: GAS by mark; disk-dominated +1.5 against gas-dominated -2.0 | 2026-12-12 | seed test A1; LOG.md:295; calcs/seed_gas_pressure.py |
| Do faint gas-holding dwarfs sit at the equation with their gas counted? | gas, luminosity | Local Volume dwarfs 8 | UNDECIDED: 5 of 8 with gas, 5 of 8 stars alone | 2026-12-12 | seed test B; LOG.md:295; calcs/seed_gas.py |
| Do dwarfs exceed the equation below the speed at which warm gas is held? | gas, rotation speed, luminosity | Local Volume Database satellites | MEASURED: crossing at flat speed 14.7-19.4 km/s, near 16.6; post hoc | 2026-12-12 | PAPER4-SEED.md:1282 |
| Do gas-dominated SPARC galaxies differ in curve shape from disk-dominated ones? | gas, curve shape | SPARC 149 galaxies | MEASURED: c1 -0.66 against +0.67 (dial -1.309 vs +1.337) |  | 8S-9N; PAPER4-SEED.md:1340 |
| At equal slow rotation speed, do gas-dominated and disk-dominated galaxies read differently? | gas, rotation speed, curve shape | SPARC slow band 10 DD + 19 GD | MEASURED: mark reads GAS; DD +1.5 vs GD -2.0; +0.46 with a0 held | 2026-12-12 | PAPER4-SEED.md:1505; calcs/seed_gas_pressure.py; data/seed_gas_pressure.txt |
| At 66-163 km/s, do gas-dominated and disk-dominated galaxies read differently? | gas, rotation speed | SPARC 56 DD + 19 GD | MEASURED: DD -0.43 vs GD -0.90, inside the bootstrap noise | 2026-12-12 | PAPER4-SEED.md:1519; calcs/seed_gas_pressure.py |
| Do faint dwarfs that hold gas sit at the equation once their gas is counted? | gas, luminosity | Local Volume Database 8 gas-holding dwarfs | UNDECIDED: 5 of 8 at equation with gas, 5 of 8 with stars alone | 2026-12-12 | PAPER4-SEED.md:1570; calcs/seed_gas.py; data/seed_gas.txt |
| Do decisive gas-holding dwarfs show less than the equation, like the gas-dominated anomaly? | gas, rotation speed | Leo A, Sagittarius irregular, Pegasus | MEASURED: two below the equation; pointer only, rotation misreads dispersion | 2026-12-12 | PAPER4-SEED.md:1609 |
| Does the gas-versus-speed dial split hold under paper 2's full treatment? | gas, rotation speed | SPARC | NOT RUN: next, author's call for paper 2 section 8 | 2026-12-12 | PAPER4-SEED.md:1638 |
| Is the gas-dominated anomaly due to gas not being a cold circular tracer? | gas, data quality | none yet | NOT RUN: outside reader's suggestion only | 2026-12-12 | PAPER4-SEED.md:1614 |
| Do thick-disk projection or supernova-driven flows cause the gas-dominated anomaly? | gas, inclination | none yet | NOT RUN: outside reader's suggestion only | 2026-12-12 | PAPER4-SEED.md:1617 |
| Does the gas-dominated anomaly replicate on independent dwarf rotation curves? | gas, curve shape | Oh+15 26 dwarfs, Iorio+2017 | POWER-LIMITED: three instruments failed own-injection power; closed at public grade | 2026-08-08 | 9R/9R-b/9R-c; TODO.md:1115; calcs/fetch_iorio17.py |
| Do Local Group faint dwarfs that hold gas sit at the equation when their gas is counted? | gas, luminosity | Local Volume Database gas-holding faint dwarfs (8) | DO NOT REDO: undecided, 5 of 8 with gas and 5 of 8 without | 2026-12-12 | DIARY.md:37; seed_gas.py |
| Does the gas-rich flow subsample give a quotable a0? | gas, a0, mass-to-light | SPARC flow_gasrich | DO NOT REDO: never quote; a0-M/L ridge, no Newtonian arm | 2026-09-21 | 10V; DIARY.md:1677 |
| Does the slope of each galaxy's residual against acceleration show the gas-dominated anomaly? | gas, curve shape | SPARC disks, first half of the object table | MEASURED: no; +0.09 per dex (p 0.21, 9 against 32 galaxies), scatter 0.20 | 2026-12-12 | data/object_table.txt look 75 |
| Does the gas-dominated dial of paper 2 section 8 keep its sign when the stellar disk factor is held or its ceiling lifted? | gas, mass-to-light, curve shape | SPARC 38 gas-dominated galaxies | FAILS: +0.32 at 0.5, -0.10 at the catalogue's 1, -1.31 at the ceiling 2.5 where section 8's fit sits, -1.69 at 3.5 with the ceiling lifted; the class asks for a disk 2 to 5 times the catalogue's (above 1.5 in 99% of draws) | 2026-12-13 | PAPER4-SEED.md ninth note; calcs/seed_bands.py; data/seed_bands.txt |
| Can ordinary unseen mass that follows the starlight (molecular gas, a higher mass-to-light ratio) supply the heavy disks? | gas, molecular gas, mass-to-light | published surveys, 19 papers checked at source | OPEN by the mark for a factor on the disk (1.0 to 1.6 published, against lines at 1.5 and 1.8); galaxy by galaxy the nine heavy disks of the first half need 0.34 to 3.4 times their catalogued gas mass (median of the ten 0.89) against survey medians of 0.09 to 0.27 for molecular over atomic gas; no CO survey covers such galaxies | 2026-12-13 | PAPER4-SEED.md eleventh note; data/object_own_added.txt |
| Do the two kinds differ inside the middle band in the mass they ask for, in units of all the baryons? | gas, rotation speed, mass-to-light | SPARC, first half of the object table (10 gas-dominated and 31 disk-dominated disks of 66-163 km/s) | MEASURED (first half; the known anomaly in another measure, not a candidate): factor on the baryons 1.63 against 1.06 at the standard function (p 0.0003; shape alone p 0.016), 1.45 against 0.94 at our function; the band is not one speed (median 83.7 against 110.6 km/s) | 2026-12-13 | OBJECT-TABLE.md dated additions; data/object_own_added.txt looks 256-259 |
| Does molecular gas seen in CO supply the extra inner mass that nine gas-dominated disks of 66 to 163 km/s ask for (search by name, first half)? | gas, molecular gas, mass-to-light | published CO pointings of 5 of the 9 (Boeker 2003, Leroy 2005, Matthews 2005, Hunt 2026), all at the centre | FAILS: where the comparison could be made like for like (UGC 12732, central beam) the limit is 10 to 26 times below the mass asked for; three non-detections and two small central masses in all; no CO mass of a whole disk exists for any of the nine; gas that CO does not trace is not excluded | 2026-12-14 | PAPER4-SEED.md Part B Addendum 4, twelfth dated note; calcs/paper2_sec8_co.py; data/paper2_sec8_co.txt |

## PRESSURE-NOISE (10)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Can pressure-support corrections in slow gas dwarfs resolve the gas-dominated tension? | pressure, rotation speed, gas | SPARC gas-dominated galaxies | FAILS: lever out of reach by ~10x; GD dial V-ordered (P = 0.033) |  | 8Y; LOG.md:106 |
| Can a radius-dependent pressure correction resolve the gas-dominated tension? | pressure, gas | SPARC gas-dominated galaxies | FAILS: sign-inverted, dial worse -1.31 to -1.37; pressure dead in-catalog |  | 9C; LOG.md:110 |
| Does a gas pressure term on the response side bring gas-dominated galaxies to zero dial? | gas, pressure | SPARC galaxies | FAILS: never near 0; gains 0.3 of 1.5 needed | 2026-12-12 | seed test A2; LOG.md:295; calcs/seed_gas_pressure.py |
| Does a gas pressure term on the pull side remove the gas-dominated anomaly? | pressure, gas | SPARC 149 galaxies | FAILS: usual form too little (-0.925 at k 3); radial form wrong way |  | 8Y/9C; PAPER4-SEED.md:1345 |
| Could small-scale turbulent accelerations in gas lift it out of the low regime? | turbulence, gas | theory only | NOT RUN: arithmetic only; 0.27 a0 at 100 pc; Milgrom 2022 against | 2026-12-12 | PAPER4-SEED.md:1389 |
| Can temperature or entropy separate gas from stars in the thermal equation? | entropy, gas | theory only | FAILS: horizon 4.9e-31 K; gas and stars hotter by 30+ orders | 2026-12-12 | PAPER4-SEED.md:1396 |
| Does a gas pressure term on the response (inertia) side remove the gas-dominated anomaly? | pressure, gas, a0 | SPARC 149 galaxies | FAILS: gas-dominated dial never near 0 in any variant | 2026-12-12 | PAPER4-SEED.md:1538; calcs/seed_gas_pressure.py |
| Does a pressure term with a measured radial profile remove the gas-dominated anomaly? | pressure, gas | none yet | NOT RUN: outside reader's suggestion only | 2026-12-12 | PAPER4-SEED.md:1618 |
| Does gas pressure, weighed on either side of the boost with a constant dispersion, explain the gas-dominated anomaly? | pressure, gas, a0 | SPARC gas- and disk-dominated galaxies | DO NOT REDO: fails; free a0 swallows it, held a0 moves 0.3 of 1.5 | 2026-12-12 | DIARY.md:37; seed_gas_pressure.py |
| Does pressure support explain the gas-dominated tension, in amplitude and shape? | pressure, gas | SPARC | DO NOT REDO: dead; sign-inverted (8Y/9C) | 2026-08-06 | 8Y, 9C; DIARY.md:4322 |

## SPEED-MASS (5)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| At intermediate and high speeds, do gas-dominated and disk-dominated galaxies differ? | gas, rotation speed | SPARC galaxies | MEASURED: 66-163 km/s inside noise; above 163 km/s +1.5 | 2026-12-12 | seed test A1; LOG.md:295 |
| Do the fastest disk-dominated galaxies read differently from slower ones? | rotation speed | SPARC 45 DD above 163 km/s | MEASURED: +1.5 at grid edge vs -0.43 at 66-163 km/s | 2026-12-12 | PAPER4-SEED.md:1523; calcs/seed_gas_pressure.py |
| At equal rotation speed, do gas-dominated and disk-dominated galaxies differ once a0 is held and the grid of the dial is opened? | rotation speed, gas, curve shape | SPARC, bands below 66 and 66 to 163 km/s | MEASURED: not shown to differ (shares 0.110 and 0.155 by the mark; 0.210 and 0.432 at the catalogue's disk factor); the verdict GAS of test A1 does not stand | 2026-12-13 | PAPER4-SEED.md ninth note; calcs/seed_bands.py; data/seed_bands.txt |
| Does the dial differ between bands of rotation speed inside one kind of galaxy? | rotation speed, mass-to-light | SPARC, three bands of speed | UNDECIDED: fast against middle disk-dominated enters with the disk factor free (0.013) and gives 0.068 at the catalogue's factor; middle against slow gas-dominated 0.195 and 0.018; fast disk-dominated above our function in four variants | 2026-12-13 | PAPER4-SEED.md ninth note; data/seed_bands.txt; data/seed_bands_added.txt |
| Is the step of the dial between the middle and fast disk-dominated bands seen at equal acceleration, or a step with acceleration inside a band? | rotation speed, acceleration, curve shape | SPARC disk-dominated, 66-163 and above 163 km/s | UNDECIDED: in the common window +1.09 against +1.30, share 0.292; upper against lower half of a band 0.695 and 0.438 | 2026-12-13 | PAPER4-SEED.md tenth note; data/seed_regime.txt |

## BRIGHTNESS (2)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Does the wide-over-close ratio depend on the magnitude difference of the two stars? | luminosity, separation | DR4 pairs 14,070 | MEASURED: 1.18 / 0.96 / 1.03 over thirds; alike wide pairs 12-17% fast | 2026-12-11 | LOG.md:287; data/dr4_t3_clean_twins.txt |
| Does the a0 each dwarf needs follow its luminosity? | luminosity, a0 | Local Volume Database dwarfs | MEASURED: Spearman +0.82 (isolated), +0.89 (averaged); fainter needs more | 2026-12-11 | PAPER4-SEED.md:915 |

## DENSITY (7)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Does a switch on mean density near 0.04 Msun/pc3 decide the boost in galaxy disks? | density, a0 | SPARC galaxies | FAILS: dense places 0.91, dense objects 1.01 of recipe | 2026-12-11 | seed check thinness; LOG.md:290 |
| Does a smoothing length (system size) switch the effect on? | density, separation | clusters + MW dwarfs | UNDECIDED: weakened by one object, Segue 1 | 2026-12-11 | PAPER4-SEED.md:644; PAPER4-SEED.md:826 |
| Do clusters and dwarfs separate by mean stellar density near 0.04 Msun/pc3? | density | clusters + MW dwarfs | MEASURED: clusters 0.032-5.9, dwarfs up to 0.038; slight overlap; post hoc | 2026-12-11 | PAPER4-SEED.md:649 |
| Does a mean density of the place above 0.04 Msun/pc3 switch the effect off in galaxy disks? | density, rotation speed | SPARC 47 points in 15 galaxies | FAILS: median f 0.91 (0.70-2.27), mark < 0.4 not met | 2026-12-11 | PAPER4-SEED.md:796; calcs/seed_thinzone.py; data/seed_thinzone.txt |
| Do galaxies dense as objects lose the effect beyond their half radius? | density | SPARC 404 points in 30 galaxies | FAILS: median f 1.01 (0.86-1.22) | 2026-12-11 | PAPER4-SEED.md:803; calcs/seed_thinzone.py |
| Does a density switch act only at very low accelerations, or a switch on size alone? | density, separation | none yet | NOT RUN: untouched by SPARC test; size switch has Segue 1 against | 2026-12-11 | PAPER4-SEED.md:823 |
| Is a mean-density switch near 0.04 Msun/pc3 a rule that also reaches galaxy disks? | density | SPARC dense low-acceleration points | DO NOT REDO: fails; dense places 0.91, dense objects 1.01 of recipe | 2026-12-11 | DIARY.md:164; calcs/seed_thinzone.py |

## ENVIRONMENT-HOST (37)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Is the thermal trend an environmental (external field) effect, per Chae's control? | external field, environment | SPARC galaxies | HOLDS: control passed; thermal survives; EFE collinearity excluded |  | 5B-5H; LOG.md:23 |
| Does a zero-parameter ambient-gated bath fit both galaxies and binaries? | external field, curve shape | SPARC and EDR3 wide binaries | HOLDS: postdicts both tails; first single function to pass both |  | 6E-6G; LOG.md:29 |
| Do measured ambient fields improve the gated fits, and is the gate robust under bootstrap? | external field | SPARC and EDR3 wide binaries | HOLDS: fits improve; bootstrap 37/40 top grade |  | 6H-6J; LOG.md:30 |
| Is one collective ambient mode the reservoir, and does the in-sample ordering hold? | external field | theory and SPARC | RETRACTED: ordering claim withdrawn (correction 14, shuffle control); M=1 theorem stands |  | 6Y/6Z; LOG.md:39 |
| Are gas-dominated galaxies in unusual environments that explain their dial? | environment, external field, gas | SPARC gas-dominated galaxies | HOLDS: control passed; field-typical (perm P 0.81); environmental escape closed |  | 9G; LOG.md:114 |
| Can void dwarf galaxies serve as a gate-free exchange-weight meter? | isolation, environment | Pustilnik+2020 void dwarfs | NOT RUN: data-blocked at public grade; no Newtonian arm |  | 9V; LOG.md:144 |
| Does tidal isolation from catalog neighbors open the ambient external-field gate? | isolation, external field, environment | SPARC x UNGC | POWER-LIMITED: neighbor sum under ~2% of floor; contrast 0.0003; instrument-null, channel untested | 2026-08-09 | 10I; ROUND 30; LOG.md:167,169 |
| Does the void channel have a usable public sample with density-field selection and slow kinematics? | isolation, density, environment | SPARC x UNGC, CAVITY | NOT RUN: no public sample exists; only 3 isolated transition-crossers | 2026-08-09 | 10I; LOG.md:167 |
| Does the weighting move toward one half in denser group environments? | environment, density, external field | SPARC x LV catalogs 48 matches | POWER-LIMITED: unpowered by orders; S_def ~0.000 vs bars 4/9 | 2026-08-09 | 10K; LOG.md:170; calcs/fetch_sparc_aliases.py |
| Can the group-end weighting test be revived with more SPARC catalog matches? | environment, external field, rotation speed | SPARC x LV catalogs | POWER-LIMITED: limit is physics, group galaxies sit at Newtonian g | 2026-08-10 | 10K; ROUND 31; LOG.md:172 |
| Does the host galaxy's pull explain why star pairs and loose clusters show no missing mass? | external field, host distance | outer clusters, Local Group dwarfs | FAILS: clusters 0.40-1.92 of mass, recipe asks 1.5-5.4 | 2026-12-11 | seed check; LOG.md:288; calcs/seed_hostgate.py; data/seed_hostgate.txt |
| What mass does the Local Group edge by radial infall show against the recipe? | environment | Local Group | MEASURED: 0.10 to 0.39 of recipe; known ground (Shi 2011) | 2026-12-12 | seed note; LOG.md:294 |
| Do wide binaries demand the external-field suppression of the boost? | external field, host distance | EDR3 wide binaries | MEASURED: no-EFE fit dead 12/12 (-20 to -28 lnL); attribution suspended (7J) | 2026-07-25 | 4L; PREDICTIONS.md:78; PREDICTIONS.md:96 |
| Does the tail index order by external field strength inside SPARC? | environment, external field | SPARC | RETRACTED: in-sample ordering withdrawn, gate heterogeneity not ordering (correction #14) |  | 6Z; PREDICTIONS.md:104 |
| Can Local Volume neighbor isolation stand in for void environment in the tail test? | isolation, environment, external field | SPARC x UNGC Local Volume | POWER-LIMITED: neighbor meter has no range at isolated end; route closed, sky unread | 2026-08-09 | 10I; PREDICTIONS.md:289 |
| Do galaxies in weaker external fields show sharper tails, out of sample? | environment, external field | environment-resolved DR4-era samples | NOT RUN: out-of-sample, strike clause stands |  | 6I/6Z; PREDICTIONS.md:321 |
| Does the gate close toward dense group environments in SPARC? | environment, density | SPARC x Local Volume | POWER-LIMITED: predicted contrast 0.008 sigma_p; signal about 0 vs bars; sky unread | 2026-08-09 | 10K; PREDICTIONS.md:327; calcs/stage10k_groupend.py |
| Do weak-ambient wide binaries sharpen toward tail index 0.69? | external field, environment | DR4 wide binaries | NOT RUN: Gaia route not feasible at DR4 grade (lever +-10% vs about 3x) | 2026-08-21 | 6U; PREDICTIONS.md:459 |
| Does the gate read only the largest environment's ambient (cluster vs field galaxies differ)? | environment, external field | cluster and field galaxies | NOT RUN: registered, no test recorded |  | 6Y; PREDICTIONS.md:473 |
| Do dwarfs that changed environment recently keep their past environment's boost (memory)? | memory, environment, gas | backsplash dwarfs (needed) | NOT RUN: data-blocked, no released backsplash classification catalog | 2026-08-11 | PREDICTIONS.md:578; TODO.md:1488 |
| Does the Galaxy's pull switch off the boost in star clusters (host pull as single reason)? | host distance, external field | Baumgardt globular clusters | FAILS: mean f -0.154 +- 0.017 (1D), -0.084 +- 0.009 (averaged) | 2026-12-11 | PAPER4-SEED.md:614; calcs/seed_hostgate.py; data/seed_hostgate.txt |
| Do Milky Way dwarfs nearer the Galaxy show less of the recipe's effect? | host distance, external field | Local Volume Database MW dwarfs 46 | FAILS: f rises toward Galaxy, rho +0.57/+0.55, p <= 0.0001 | 2026-12-11 | PAPER4-SEED.md:621; calcs/seed_hostgate.py |
| Is host pull the single reason star pairs show no effect while galaxies do? | host distance, external field | clusters + MW dwarfs | FAILS: split runs between kinds of object, not places | 2026-12-11 | PAPER4-SEED.md:635 |
| Do far-pericentre clusters remember a stronger host pull from their orbit? | memory, host distance | Baumgardt cluster orbits | FAILS: door closed; five far clusters mean f -0.125 +- 0.021 | 2026-12-11 | PAPER4-SEED.md:721; calcs/seed_hostgate.py |
| Do isolated dwarfs sit at today's a0 while satellites need more (boundary flavor)? | isolation, luminosity, expansion rate | Local Volume Database 11 isolated dwarfs | UNDECIDED: 6 of 11 at today's value; degenerate with luminosity trend | 2026-12-11 | PAPER4-SEED.md:1134; calcs/seed_boundary.py; data/seed_boundary.txt |
| Do isolated gas-free faint dwarfs sit at the equation, unlike satellites? | isolation, gas, luminosity | Local Volume Database 5 isolated dwarfs | UNDECIDED: median 1.38; 4 of 5 reach equation and line alike | 2026-12-12 | PAPER4-SEED.md:1579; calcs/seed_gas.py |
| Do isolated gas-free dwarfs sit near the equation once binaries are cleaned from dispersions? | isolation, gas, data quality | isolated gas-free dwarfs (needed) | NOT RUN: next, needs its own plan | 2026-12-12 | PAPER4-SEED.md:1624; PAPER4-SEED.md:1636 |
| Does the equation bind the Local Group correctly under radial infall? | environment, external field | Local Group radial infall | DO NOT REDO: binds too strongly, 0.10-0.39 of recipe seen; Shi 2011 | 2026-12-12 | DIARY.md:73 |
| Does the host galaxy's pull switch the effect off, so outer-halo star clusters should show it? | host distance, external field, environment | 15 outer-halo clusters and Milky Way dwarfs | DO NOT REDO: fails; clusters hold 0.40-1.92, recipe asks 1.5-5.4 | 2026-12-11 | DIARY.md:164 |
| Does a memory of the stronger pull at pericentre explain why clusters show no effect? | memory, host distance, tides | outer-halo clusters never within 30 kpc | DO NOT REDO: fails; five clusters never within 30 kpc show the same nothing | 2026-12-11 | DIARY.md:211 |
| Can a group-end gate-closing contest in SPARC test the environment axis? | environment, external field | SPARC x Local Volume | DO NOT REDO: priced dead; group galaxies Newtonian, signal <= 0.03 | 2026-08-10 | 10K; DIARY.md:2895; DIARY.md:2983 |
| Can a neighbour-catalog isolation instrument open the void channel? | isolation, environment, external field | SPARC x Local Volume neighbours | DO NOT REDO: floor-dominated at isolated end; channel untested, not dead | 2026-08-09 | 10I; DIARY.md:2968 |
| Can void dwarfs (Pustilnik+2020) measure the tail exponent? | isolation, rotation speed | 8 Lynx-Cancer void dwarfs | FAILS: all deep, V_max 31.5-80.3 km/s, no Newtonian arm | 2026-08-08 | 9V; DIARY.md:3934 |
| Does environment explain the gas-dominated tension? | environment, gas | SPARC | DO NOT REDO: dead hypothesis (9G) | 2026-08-06 | 9G; DIARY.md:4323 |
| At equal luminosity, do dwarfs near M31 need more than the rest? | host distance, luminosity | Local Group dwarfs, first half of the object table | OPEN: rank correlation -0.37, p 0.010 among 116 looks; no candidate yet | 2026-12-12 | OBJECT-TABLE.md; data/object_table.txt look 111 |
| At equal rotation speed, do less isolated disk galaxies sit lower against the equation (tidal index)? | isolation, environment, tides, external field | SPARC x nearby-galaxy catalogue, first half, 26 galaxies | OPEN: rank correlation -0.51 (p 0.008) among 168 looks; superseded by the locked test | 2026-12-12 | OBJECT-TABLE.md; data/object_table.txt looks 132, 134, 119 |
| At equal rotation speed, do less isolated disk galaxies sit lower against the equation (tidal index), on held-out galaxies? | isolation, environment, tides, external field | SPARC x nearby-galaxy catalogue, locked half, 27 galaxies | FAILS: not confirmed; rank correlation -0.014, one-sided p 0.47 (first half -0.51) | 2026-12-12 | OBJECT-TABLE.md outcome of the first locked test; data/object_locked.txt |

## TIME-EXPANSION (45)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Did MUSE-DARK III's MOND-framework refit agree with their dark-matter slope? | a0, redshift | MUSE-DARK III | CORRECTED: our note wrong; slopes 1.59+-0.10 vs 1.20+-0.10, framework-conditional | 2026-08-09 | LOG.md:163 |
| Does a0 locked to cH(z)/2pi fit MUSE-DARK III's measured redshift slope? | a0, redshift, expansion rate | MUSE-DARK III | MEASURED: about 10 sigma vs DM row, 1.6-3.1 sigma vs their MOND row | 2026-08-09 | LOG.md:163 |
| Can MUSE-DARK III's a0 redshift slope be reconstructed from its public release to contest the lock? | a0, redshift, data quality | MUSE-DARK III 85 galaxies | POWER-LIMITED: feasibility-limited; slope unreproducible, per-point errors unreleased | 2026-08-09 | 10H; ROUND 29; LOG.md:165-166; calcs/stage10h_addendum.py |
| Does the lock intercept cH0/2pi sit inside MUSE-DARK III's a0 at redshift zero? | a0, expansion rate | MUSE-DARK III | MEASURED: on MOND row 0.7 sigma, per-galaxy 0.1 sigma, DM row 2.3 sigma | 2026-08-09 | 10H; ROUND 29; LOG.md:165-166 |
| Does the MUSE-DARK z~1 a0 level reproduce from the released products? | a0, redshift | MUSE-DARK III | MEASURED: ballpark-grade, a0 2.34/2.51 vs their 2.38 after integrator fix | 2026-08-09 | 10H run 6; ROUND 29; LOG.md:165-166 |
| Does a per-galaxy fit of MUSE-DARK show a rising a0 with redshift? | a0, redshift | MUSE-DARK III | UNDECIDED: positive non-significant lean, Theil-Sen +0.22 [-0.93,+1.34] | 2026-08-09 | ROUND 29; LOG.md:166 |
| Does van Putten's cH/2pi model differ from our lock in the redshift-axis sign? | a0, redshift, expansion rate | theory only | MEASURED: z-axis sign is the discriminant | 2026-08-14 | LIT-P2; LOG.md:192 |
| Does the MIGHTEE-HI/LADUMA low-redshift a0(z) fit discriminate the lock? | a0, redshift, expansion rate | MIGHTEE-HI/LADUMA | UNDECIDED: pure sample 0.22 sigma; anchored 5 sigma zero-point degenerate; lock-direction sign | 2026-08-18 | DELTA; LOG.md:196; lit0818_a0z.py |
| Can the a0 lock be inverted to measure H0 from anchored-distance galaxies? | a0, expansion rate, distance | SPARC anchored + UMa | MEASURED: H0 = 65.4 +- 5.0 stat +- 0.5; nu-form band 65.4-70.4 | 2026-09-20 | 10S/10T; ROUND 45-46; LOG.md:218-219; round45_addendum |
| Can the flow-distance leg give an independent H0 from the a0 lock? | a0, expansion rate, distance | SPARC flow distances | POWER-LIMITED: x7.1 lever near the pole; sigma_B retracted after direction bug | 2026-09-20 | 10S; ROUND 45; LOG.md:218 |
| Do the anchored and flow legs of the H0 meter agree? | expansion rate, distance | SPARC | UNDECIDED: downgraded to gray; consistent but uninformative, no headline H0 | 2026-09-20 | 10S; ROUND 45; LOG.md:218 |
| Do the three registered H0 worlds differ from the anchored-leg H0? | expansion rate | SPARC + CF4 anchors | MEASURED: L 0.3, N 1.5, P 1.9-2.7 sigma(stat) | 2026-09-20 | 10T; LOG.md:219 |
| Does each dwarf need a0 set by the expansion rate at some past epoch, a0* = cH(z*)/2pi? | a0, redshift, expansion rate | Local Group dwarfs 26 | UNDECIDED: 17 of 26 fit; faintest need z above 20 | 2026-12-11 | seed check other slot; LOG.md:291 |
| Do the epochs dwarfs would need match when nine tenths of their stars formed? | a0, star formation, age | Local Group dwarfs, Weisz 2015 | FAILS: 2 of 7 agree; Draco and Sculptor differ sevenfold | 2026-12-11 | seed check; LOG.md:292 |
| Do the needed epochs match the half-mass star formation times of dwarfs? | star formation, age | Local Group dwarfs | NOT RUN: half-mass read owed, archive unavailable | 2026-12-11 | LOG.md:292 |
| Do dwarfs isolated from both large galaxies need today's a0 value? | isolation, a0, expansion rate | isolated Local Group dwarfs 11 | UNDECIDED: 6 of 11; degenerate with luminosity trend | 2026-12-11 | seed check boundary flavor; LOG.md:293 |
| Can the local stretch of the expansion across a galaxy enter a0 directly? | expansion rate, horizon | theory only | FAILS: stretch is 1.2e-5 of a0; only horizon can carry it | 2026-12-12 | seed note; LOG.md:294 |
| Which property of the expansion (rate, constant part, horizon temperature) does a0 track? | a0, redshift, expansion rate | Alcock 2026 exponent | MEASURED: rate nearest (2.0 errors against 5.2, 4.2) | 2026-12-12 | seed note; LOG.md:294 |
| Do a0 and the galaxy tail index drift together with H(z) in fixed ratio? | redshift, a0, curve shape | high-z rotation curves (needed) | NOT RUN: the paired tail drift is unmeasured by anyone | 2026-12-12 | 4V/6U; PREDICTIONS.md:338; PREDICTIONS.md:457 |
| Is a rising a0(z) unique to the horizon reading, or does dark-matter simulation give it too? | redshift, a0 | Magneticum simulation (Mayer+22) | CORRECTED: a0 leg alone not LCDM-immune; simulated a0 rises about x3 by z 2.3 | 2026-07-29 | 8A; PREDICTIONS.md:356 |
| Does a0 rise with redshift in MUSE-DARK rotation curves? | redshift, a0, mass-to-light | MUSE-DARK III | OPEN: kill not triggered; a0 rises 1.99 to 2.71e-10 over z 0.33-1.44 | 2026-07-31 | 8E; PREDICTIONS.md:365 |
| Does Limbach+09 exclude a cH(z)-coupled a0? | redshift, a0 | Limbach+09 literature | CORRECTED: exclusion deflates on primary read (formal errors only) | 2026-07-31 | 8E; PREDICTIONS.md:371 |
| Does the MUSE-DARK MOND-framework a0 slope agree with the H(z) lock? | redshift, a0 | MUSE-DARK III | CORRECTED: earlier 'agrees' clause; a1 1.20 vs lock 1.04-1.09, 1.6 or 3.1 sigma | 2026-08-09 | PREDICTIONS.md:378 |
| Can the MUSE-DARK release decide between the lock and a linear a0(z), and test lens bias? | redshift, a0, gas | MUSE-DARK III release | POWER-LIMITED: release underdetermines slope; level a0 2.2-2.6 reproduced; intercept 0.7/0.1 sigma | 2026-08-09 | 10H; PREDICTIONS.md:391 |
| Does the low-redshift MIGHTEE fit of a0(z) separate no evolution from the H(z) lock? | redshift, a0, selection | MIGHTEE 130 HI galaxies z < 0.09 | UNDECIDED: pure sample a1 -1.60 +- 2.33 contains both (0.69 and 0.91 sigma) | 2026-08-18 | PREDICTIONS.md:405; data/lit0818_a0z.py |
| Do high-redshift rotation curves near z = 2 allow a0 about three times today's? | redshift, a0 | Genzel et al. curves via Milgrom 2017 | OPEN: 2.97 lies below excluded ~4 a0; full text owed | 2026-12-11 | PREDICTIONS.md:430 |
| Which property of the expansion (rate, constant part, horizon temperature) does a0 follow? | expansion rate, horizon, a0, redshift | MUSE-DARK via Alcock 2026 + paper F meter | MEASURED: exponent 0.78 +- 0.15 lies 2.0, 5.2, 4.2 sigma; rate nearest | 2026-12-12 | PREDICTIONS.md:444; PAPER4-SEED.md:1228; calcs/seed_expansion.py |
| Can a response time (orbital period threshold) separate clusters from dwarfs? | age | clusters + MW dwarfs | UNDECIDED: descriptive only; crossing times overlap (6-61 vs 26-80 Myr) | 2026-12-11 | PAPER4-SEED.md:639 |
| Do dwarfs carry the a0 of an earlier epoch (other slot of the equation)? | a0, redshift, memory | Local Volume Database dwarfs 26 in W | UNDECIDED: 17 of 26 fit, 4-6 ask the impossible; both forms | 2026-12-11 | PAPER4-SEED.md:891; calcs/seed_whichh.py; data/seed_whichh.txt |
| Does the earlier-epoch a0 still work if the host's Newtonian pull is rescaled? | a0, external field | Local Volume Database dwarfs | FAILS: unmarked variant, 9 fit, 14 impossible; marks would read DEAD | 2026-12-11 | PAPER4-SEED.md:899 |
| Do older SPARC galaxy types need a larger past a0? | a0, age | SPARC 1,767 points | MEASURED: early over late +0.13 dex (-0.08 to +0.37); no trend | 2026-12-11 | PAPER4-SEED.md:917; calcs/seed_whichh.py |
| Does the a0 at each dwarf's quenching time (tau90) match what it needs? | age, star formation, redshift | Weisz+2015 7 bright dwarfs | FAILS: 2 of 7 agree; Draco and Sculptor same tau90, need differs 7x | 2026-12-11 | PAPER4-SEED.md:1029; calcs/seed_sfh.py; data/seed_sfh.txt |
| Does the a0 at each dwarf's half-mass formation time (tau50) match what it needs? | age, star formation | bright dwarfs | NOT RUN: owed, no tau50 table reachable | 2026-12-11 | PAPER4-SEED.md:1023 |
| Does a dwarf carry the a0 of the epoch it condensed from the flow? | redshift, memory | none yet | NOT RUN: not reached by tau90 | 2026-12-11 | PAPER4-SEED.md:1059 |
| Can the local stretch of the expansion act on bound objects at the a0 level? | expansion rate | theory only | FAILS: stretch H0^2 r is 1.2e-5 of a0 across a disk | 2026-12-12 | PAPER4-SEED.md:1192; calcs/seed_expansion.py |
| Does the Local Group's zero-velocity radius show the recipe's effect under radial infall? | expansion rate, external field | Local Group edge (Karachentsev) | MEASURED: share 0.03-0.08 alone, 0.10-0.39 with outside pull; not a test | 2026-12-12 | PAPER4-SEED.md:1253; calcs/seed_expansion.py |
| Which property of the expansion (plain rate, horizon temperature, other) is the H inside a0? | expansion rate, horizon, a0 | theory plus Alcock 2026 exponent and the meter | DO NOT REDO: plain rate nearest; horizon temperature 4.2 errors from Alcock | 2026-12-12 | DIARY.md:73 |
| Do isolated dwarfs sit at today's a0, as a boundary flavor of the expansion rate predicts? | isolation, a0, luminosity | 11 isolated Local Group dwarfs | DO NOT REDO: undecided 6 of 11; degenerate with luminosity, match it first | 2026-12-11 | DIARY.md:100 |
| Do the epochs dwarfs need for their a0 match their published quenching times? | age, star formation, redshift, a0 | 7 Local Group dwarfs | DO NOT REDO: fails, 2 of 7; Draco and Sculptor need sevenfold different | 2026-12-11 | DIARY.md:131 |
| At what epoch z* would each dwarf's required a0 = cH(z*)/2pi sit? | a0, redshift, luminosity | 26 Local Group dwarfs | DO NOT REDO: undecided, 17 of 26 at star-forming epochs; tracks luminosity | 2026-12-11 | DIARY.md:164 |
| Does the first direct low-redshift a0(z) fit flip the sign of the redshift trend? | redshift, a0 | MIGHTEE-HI/LADUMA | DO NOT REDO: no flip; lock vs flat separated by 0.22 sigma | 2026-08-18 | DIARY.md:2179 |
| Can the MUSE-DARK a0(z) slope be reconstructed from the public release? | redshift, a0, gas | MUSE-DARK release | DO NOT REDO: data wall; every level-passing recipe fails the slope gate | 2026-08-09 | 10H; DIARY.md:3036 |
| Does the elevated z ~ 1 a0 level reproduce from the MUSE-DARK release? | redshift, a0 | MUSE-DARK release | HOLDS: level reproduces (2.62/0.220 in band) | 2026-08-09 | 10H; DIARY.md:3047 |
| Does the lock intercept cH0/2pi sit inside all three MUSE-DARK a0(0) rows? | a0, expansion rate | MUSE-DARK rows | CORRECTED: on MOND (0.7 sigma) and per-galaxy (0.1 sigma) rows, outside DM | 2026-08-09 | 10H, R29; DIARY.md:3081 |
| Is the per-galaxy a0(z) slope absent in MUSE-DARK? | redshift, a0 | MUSE-DARK release | MEASURED: +0.65 / +0.22, CIs contain 0 and 1.42; not 'absent' | 2026-08-09 | 10H, R29; DIARY.md:3077 |

## A0-VALUE (34)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Do galaxy and wide-binary a0 values agree with the horizon value? | a0, horizon | SPARC and EDR3 wide binaries | MEASURED: galaxy a0 on horizon value; binary a0 +2.5 sigma tension |  | 4U/4V; LOG.md:19 |
| Does a vertical control return the a0 values to the horizon value? | a0, horizon | SPARC galaxies | HOLDS: every a0 returns to horizon value; kills boot |  | 5I-5M; LOG.md:24 |
| Is the binary amplitude alpha interior under both laws in v4? | a0 | EDR3 wide binaries | MEASURED: alpha 0.98+/-0.23 simple, 1.21+/-0.30 BE; Newton loses all 1000 bootstraps |  | 3F-3I; LOG.md:51 |
| What is the final binary amplitude alpha, and is Newton excluded? | a0 | EDR3 wide binaries | MEASURED: alpha 1.18+/-0.11 simple, 1.13+/-0.13 BE; Newton excluded 2000/2000 |  | 3U/3V; LOG.md:58 |
| Does the corrected-velocity budget shift the binary amplitude alpha? | a0 | EDR3 wide binaries | HOLDS: alpha shift zero; numbers stand |  | 4R; LOG.md:67 |
| Does the binary amplitude alpha survive a stratified-noise re-fit? | a0, astrometric quality | EDR3 wide binaries | HOLDS: preferred by ~90 lnL; alpha moves +0.0..+0.2; Newton contrast strengthens |  | 9A; LOG.md:108 |
| Do clean binary quartiles allow a small amplitude alpha 0.1-0.3? | a0, astrometric quality | EDR3 wide binaries | MEASURED: mildly prefer 0.1-0.3, reject big boost; credence 53 to 56 |  | 9I; LOG.md:116 |
| Where does the full-strata alpha posterior localize, and how does alpha vary by quality? | a0, astrometric quality | EDR3 wide binaries | MEASURED: alpha 0.39-0.79; per-stratum ladder is a RUWE dose curve |  | 9J; LOG.md:118 |
| Does the alpha >= 0.5 exclusion hold across conversion-band priors? | a0, data quality | EDR3 wide binaries | HOLDS: holds at every measured-prior anchoring; 0.1-0.3 lean fragile; FLAT revives boost |  | 9O; LOG.md:124 |
| Which way does the pre-vertical hierarchical a0 drift with mass-to-light? | a0, mass-to-light | SPARC galaxies | CORRECTED: direction was backwards (low a0 traded against high f_ML) |  | ROUND 15; LOG.md:132 |
| Is the Hubble-flow arm's lean of the H0 meter carried by one galaxy? | a0, distance, selection | SPARC meter, flow arm | MEASURED: UGC03580 gives -47.8 of the flow lean -48.7 | 2026-09-22 | 10W; LOG.md:223 |
| Does galaxy composition explain the meter map beyond acceleration coverage? | a0, curve shape, selection | SPARC meter | FAILS: composition dead beyond coverage, p 0.54 | 2026-09-22 | 10W; LOG.md:223 |
| Is the meter's leg-axis difference established across conditionings? | a0, distance | SPARC meter | UNDECIDED: regraded NOT ESTABLISHED, conditioning-dependent 0.0093/0.107/0.070 | 2026-09-22 | Round 49; LOG.md:223 |
| Does a particular carrier galaxy set drive the meter lean (carrier rotation test)? | a0, selection | SPARC meter | FAILS: carrier rotation 52->46->14->0% = noise, not carrier | 2026-09-22 | Round 49; LOG.md:223 |
| Does any single galaxy dominate the H0 meter reading (leave-one-out)? | a0, distance, selection | SPARC meter 78 galaxies | MEASURED: max NGC5907 2.25 = 0.45 sigma_stat; tracks distance quality | 2026-09-22 | 10X A1, Round 50; LOG.md:226 |
| Does the width of the galaxy-level prior bias the H0 meter reading? | a0, data quality | SPARC meter 78 galaxies | MEASURED: k* 2.5 reads 69.5, realization not correction; variance not bias | 2026-09-22 | 10X A5, Round 50; LOG.md:226 |
| What is the world probability for the meter's discriminant under the measured gearing? | a0, distance | SPARC meter | MEASURED: P 76.8 (2.29 sigma) | 2026-09-23 | Round 51; LOG.md:227; calcs/round51_gearing.py |
| What H0 does the whole catalog read on the meter? | a0, distance | SPARC whole catalog | MEASURED: 67.50 | 2026-09-23 | G1b, Round 51; LOG.md:227 |
| Is the meter injection-validated on sky-matched simulations? | a0, data quality | SPARC meter, simulation | HOLDS: regression -0.665 exact; 3x3 bias table inside bars | 2026-09-27 | 10Z Part 0, R50-C11; LOG.md:243 |
| Does a0 show a dipole or hemispheric anisotropy across the sky? | a0, environment | SPARC 78 galaxies, sky | UNDECIDED: Z-MIXED; hot cell not a detection, p 0.031 -> 0.063 | 2026-09-28 | 10Z, Round 53; LOG.md:246; data/stage10z_verdict.txt |
| Does SPARC replicate the published 0.37 a0 anisotropy? | a0 | SPARC 78 galaxies | UNDECIDED: un-adjudicated; legs bracket 0.37 at 0.340/0.476 | 2026-09-28 | 10Z, Round 53; LOG.md:246 |
| Is a 0.37-level maximum anisotropy unusual under isotropy? | a0, selection | SPARC 78 galaxies | FAILS: inside isotropic expected maximum 0.54-0.60 | 2026-09-28 | 10Z diagnostics; LOG.md:246 |
| Is the sign of the hemisphere signal robust under bootstrap? | a0 | SPARC 78 galaxies | FAILS: P_boot 0.920/0.880 against 0.95 | 2026-09-28 | 10Z C5; LOG.md:246 |
| Does one galaxy carry the dipole leg-A signal? | a0, selection | SPARC 78 galaxies | MEASURED: NGC5907 carries 65% of the leg-A Delta | 2026-09-28 | 10Z diagnostics; LOG.md:246 |
| Does the leg-A cell survive conditioned rotation and exchangeability nulls? | a0 | SPARC 78 galaxies | UNDECIDED: rotation p 0.010-0.020; exchangeability p 0.1147 leg A, 0.0424 leg R | 2026-09-28 | 10Z D0-D12; LOG.md:246 |
| What a0 does the converged stage 5m fit give? | a0 | SPARC | MEASURED: 1.054-1.134e-10, profile errors +/-0.008-0.010 dex | 2026-10-13 | 5m; LOG.md:248 |
| Does the fitted acceleration scale equal c H0 / 2 pi? | a0, horizon | SPARC + EDR3 wide binaries | HOLDS: galaxies +0.1 sigma; hier fits 1.04-1.13e-10; best binary row +1.6 sigma |  | 4V/5M/6G; PREDICTIONS.md:82 |
| What a0 and H0 does the cut-flow subsample give? | a0, distance | SPARC flow leg | DO NOT REDO: H0 77-84 is outside the validity domain; never quote | 2026-09-22 | 10W; DIARY.md:1634 |
| Does the UMa-26 slice give a quotable a0? | a0 | SPARC UMa 26 galaxies | DO NOT REDO: never quote; u-degenerate | 2026-09-21 | 10V; DIARY.md:1679 |
| What H0 does the regrown anchored leg of the a0-to-H0 meter give? | a0, expansion rate, distance | SPARC anchored leg 78 galaxies | DO NOT REDO: 65.4 +- 5.0 +- 0.5; '65.9 +- 10.7' engine-mismatched | 2026-09-20 | 10T; DIARY.md:1770; data/stage10t_verdict.txt |
| Does inverting the a0 lock give an H0 agreeing between the meter's two legs? | a0, expansion rate | SPARC anchored and flow legs | CORRECTED: verdict M-GRAY; 65.7 +- 8.5 and sigma_B 11.58 retracted | 2026-09-20 | 10S; DIARY.md:1807; data/stage10s_verdict.txt |
| Does the meter's leg B cross at p = 0.65? | a0 | SPARC flow leg | CORRECTED: crossing at 86.49; 'NO CROSSING' row was a bug | 2026-09-20 | 10S; DIARY.md:1810 |
| How precise is leg A of the H0 meter alone? | a0, distance | SPARC 67 galaxies (41 anchored + 26 UMa) | MEASURED: sigma(H0_A) 12.2; agreement test is leg-A-limited | 2026-09-20 | 10S; DIARY.md:1841 |
| Has anyone run the anchored/flow split on SPARC for H0 before? | a0, distance | SPARC, Schombert McGaugh Lelli 2020 | DO NOT REDO: SML20 bTFR ladder H0 75.1, no lock; must-cite | 2026-09-20 | 10S; DIARY.md:1845 |

## CURVE-SHAPE (67)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| What screening index p does the SPARC radial acceleration relation prefer, and is p = 1/2 allowed? | curve shape, mass-to-light | SPARC galaxies | MEASURED: p 0.44 fixed M/L; 0.58 +/- 0.12 marginalized; 1/2 inside |  | 1, 4H; LOG.md:11 |
| Does the 1/2-branch Bose-Einstein curve beat the standard interpolating function on SPARC? | curve shape | SPARC galaxies | UNDECIDED: 198-200/200 raw, deflates to strong lean under honest likelihood |  | 4A/4B; LOG.md:14 |
| Can galaxy-galaxy lensing at low acceleration distinguish BE from simple interpolating function? | curve shape | lensing RAR | POWER-LIMITED: about 0.1 sigma; SPARC agnostic, earlier lean retracted; Newton loses |  | 4E; LOG.md:15 |
| What is the next-order coefficient c1 measured on SPARC plus lensing? | curve shape | SPARC plus lensing | MEASURED: c1 0.45 (0.39-0.52); 1/2 interior; c1 = 0 excluded about 7 sigma |  | 4S; LOG.md:17 |
| Does the RAR scatter depend on acceleration? | curve shape, data quality | SPARC galaxies | MEASURED: yes; about 21 modes over a floor; constraint, not detection |  | 4T; LOG.md:18 |
| Can a full hierarchical model separate the channels on SPARC; does the x~1 scatter bump survive? | curve shape, mass-to-light | SPARC galaxies | UNDECIDED: channels degenerate; x~1 bump survives every marginalization |  | 4W; LOG.md:20 |
| Do wide binaries read the same c1 as galaxies? | curve shape | EDR3 wide binaries | RETRACTED: c1 0.37-0.50 later erased at the landed posterior (7J-d) |  | 4X; LOG.md:21 |
| Does hierarchical fitting keep c1 above zero, and is the x~1 bump per-galaxy or per-point? | curve shape | SPARC galaxies | MEASURED: c1 0.26-0.45, 0 excluded everywhere; bump point-level |  | 4Y/4Z/5A; LOG.md:22 |
| Does the boot screening variant survive galaxies plus binaries? | curve shape | SPARC and EDR3 wide binaries | FAILS: boot leads under hier M/L, binaries veto it; galaxies want p ~ 0.65 |  | 5B-5H; LOG.md:23 |
| Does a zero-parameter geometric-mean bath fit galaxies and binaries? | curve shape | SPARC and EDR3 wide binaries | MEASURED: leads galaxies; binaries prefer p = 1/2 |  | 5I-5M; LOG.md:24 |
| Do galaxies and binaries read the same value of a one-parameter mixing dial beta? | curve shape | SPARC and EDR3 wide binaries | MEASURED: galaxies beta ~ 1/2, binaries beta ~ 0; two-system split |  | 5N-5P; LOG.md:25 |
| What bound do binaries put on the mixing dial beta, and what drives the galaxy value? | curve shape | SPARC and EDR3 wide binaries | MEASURED: binaries beta < 0.03; galaxy beta a compromise of deep and tail |  | 5Q-5T; LOG.md:26 |
| Does a zero-parameter spontaneous-fraction bath fit both galaxies and binaries? | curve shape | SPARC and EDR3 wide binaries | UNDECIDED: leads galaxies; binaries improved, not accepted; Saturn lock holds |  | 5U-5X; LOG.md:27 |
| Can a sharpened two-leg function fit both systems? | curve shape, external field | SPARC and EDR3 wide binaries | FAILS: binaries reject every sharpened function; split is system-level |  | 5Y-6D; LOG.md:28 |
| Can pointwise drive-weighting explain the galaxy-binary split? | curve shape | SPARC and EDR3 wide binaries | FAILS: pointwise drive-weighting excluded |  | 5Y-6D; LOG.md:28 |
| Do frozen-bath tests support either side, and is there per-system scatter? | curve shape, data quality | SPARC galaxies | UNDECIDED: no support either side; s-flat scatter worth ~+37 lnL found |  | 6O/6P; LOG.md:33 |
| Does a resolution bath fit galaxies and binaries without the ambient gate? | curve shape, external field | SPARC and EDR3 wide binaries | FAILS: largest galaxy lead but binaries shape-reject; ambient gate required |  | 6R-6T; LOG.md:35 |
| Is the x~1 scatter bump part of the law? | curve shape | SPARC galaxies | FAILS: inner-disk astrophysics (R < 1.5 R_d), not the law |  | 7B/7C; LOG.md:41 |
| Is the parameter gamma measurable on SPARC? | curve shape | SPARC galaxies | POWER-LIMITED: not measurable at any grade tried |  | 7B/7C; LOG.md:41 |
| Which mixing mean reproduces the measured two-system pair? | curve shape | SPARC and EDR3 wide binaries | MEASURED: only the geometric mean (p = 0 interior) |  | 7F; LOG.md:43 |
| Can wide binaries discriminate between interpolating functions at the landed anchor? | curve shape | EDR3 wide binaries | FAILS: all 16 laws within +/-8 lnL; binary c1 erased; Newton dead |  | 7J-d; LOG.md:79 |
| Does any standard-family interpolating function survive both the measured window and Cassini? | curve shape, external field | SPARC, binaries, Solar System | FAILS: none survives both (the pincer) |  | 8A; LOG.md:84 |
| Is the screening index bounded by p <= 3/4? | curve shape | SPARC galaxies | UNDECIDED: ambiguous; break side clean, per-galaxy clause power-limited |  | 8C; LOG.md:86 |
| Is the deep-regime dial or gas tension carried by rising-curve galaxies? | curve shape, gas | SPARC 149 galaxies | HOLDS: N-robust; lam 0.969 to 1.030; GD-DD gap widens |  | 9N; LOG.md:123 |
| Is the quarter-function excluded once the vertical control is applied? | curve shape | SPARC galaxies | CORRECTED: overstated; still 8.55 ahead; lead collapses 76 to 9 |  | ROUND 15, 5M; LOG.md:132 |
| Can SPARC measure the screening index p precisely enough to decide the averaging question? | curve shape | SPARC galaxies | POWER-LIMITED: p 0.6471 +/- 0.0746, need 0.02; 9T tension dissolves |  | 9U; LOG.md:143 |
| What exchange weight r does a direct fit with per-galaxy ambient gates give? | curve shape, external field | SPARC galaxies | POWER-LIMITED: r 0.3365 +/- 0.1869; r = 0 disfavored but only +1.8 sigma bootstrap |  | 9V; LOG.md:144 |
| Is the transmission coefficient kappa measured to be about 1? | curve shape, a0 | SPARC galaxies | CORRECTED: two-pole; a0-lock 1.00+/-0.05, 4Z hier 1.48 excludes at point grade |  | ROUND 24; LOG.md:154 |
| Does one constant kappa fit SPARC plus lensing in the BE family? | curve shape, a0 | SPARC plus lensing | FAILS: one kappa rejected +21.7; kappa-hat 1.503; decomposition retired (R25) |  | 10D, ROUND 25; LOG.md:156 |
| Does the SPARC reconstruction carry the galaxy-binary weight split (exclude p = 1/2)? | curve shape, memory | SPARC | FAILS: reconstruction does not carry the split; never SPARC excludes p=1/2 | 2026-08-21 | U-MISS; GROK ROUNDS 2-3; LOG.md:198-199 |
| Which interpolating form (nu-form) fits the anchored leg best, and does it move the H0 band? | curve shape, a0, expansion rate | SPARC anchored leg | UNDECIDED: BE best, boot demoted at about 2 sigma; band 65.4-70.4 unchanged | 2026-09-21 | 10U; ROUND 47; LOG.md:220 |
| Does the preferred interpolating form differ between anchored and flow legs? | curve shape, distance | SPARC | UNDECIDED: unresolved, 0.71 sigma, carried by one galaxy UGC03580 | 2026-09-22 | 10U/10V; ROUND 48; LOG.md:220-221 |
| Does the flow leg carry an established interpolating-form preference? | curve shape, distance | SPARC flow leg, 200 bootstraps | FAILS: z = -0.83, P(boot beats BE) 0.800; four constructions agree | 2026-09-22 | 10V; LOG.md:222 |
| Is there an inner residual depression in rotation curves, and on which distance arm? | curve shape, distance | SPARC meter, anchored and flow arms | MEASURED: 2.9 sigma on anchored leg, 0.2 on flow | 2026-09-22 | Round 49 (C17); LOG.md:223 |
| Is the inner residual depression organized by acceleration composition? | curve shape, a0 | SPARC meter, anchored leg | FAILS: composition reading 4.0 sigma off the discriminating cell | 2026-09-23 | 10Y, Round 52; LOG.md:233 |
| Is the inner residual depression organized by disk scale length? | curve shape | SPARC meter, anchored leg | FAILS: disk-scale organizer 7.4 sigma off | 2026-09-23 | 10Y, Round 52; LOG.md:233 |
| Is the next-order RAR coefficient c1 positive (bootstrap)? | curve shape | SPARC | MEASURED: c1 0.335 +0.344/-0.314; P(lam>0) 0.860 | 2026-10-13 | 4z; LOG.md:248 |
| Should more interpolating-function shapes be tried and scored on the same in-sample data? | curve shape, selection | SPARC 153 + EDR3 14,071 in-sample | DO NOT REDO: function search closed in-sample; ~30 forms tried, multiplicity uncorrectable | 2026-07-25 | 7I; PREDICTIONS.md:27 |
| Can the number of modes in the scatter law be measured on SPARC? | scatter, mode count | SPARC | POWER-LIMITED: mode count N not identifiable at SPARC depth, retired from claims |  | 4W; PREDICTIONS.md:67 |
| Is the deep-regime boost exponentially screened with a half-quantum next-order term? | curve shape | SPARC + EDR3 wide binaries | MEASURED: c1 galaxies 0.26-0.45, binaries 0.37-0.50; c1 = 0 excluded everywhere |  | 4A/4B/4S/4X/4Z; PREDICTIONS.md:80 |
| Does the gate predict the tail indices of both galaxies and binaries? | curve shape, environment | SPARC + EDR3 wide binaries | HOLDS: p_gal 0.6884 vs measured 0.65-0.75; p_bin 0.528 in band (postdiction) |  | 6E/6G/6U; PREDICTIONS.md:81 |
| Does a gate with untied exponents beat the tied gate? | curve shape | SPARC + EDR3 | HOLDS: tied gate (2,2) survives, margins within noise |  | 6V; PREDICTIONS.md:84 |
| Does the RAR scatter follow the quantum (Einstein particle term) law with gamma = 1 rather than classical gamma = 2? | scatter, curve shape | SPARC | POWER-LIMITED: gamma not measurable on SPARC; awaits anchored, DR4-era or IFU samples | 2026-07-24 | 7A/7B/7C; PREDICTIONS.md:126; PREDICTIONS.md:181; data/stage7c_gammaclean.txt |
| Does a pure shot-noise (corpuscular) bath describe the RAR scatter? | scatter | SPARC | FAILS: corpuscular rival excluded at +25.05, collapses onto floor | 2026-07-24 | 7A; PREDICTIONS.md:170; data/stage7a_einstein.txt |
| Where does the point-level bump near x = 1 in the RAR scatter come from? | scatter, curve shape | SPARC | MEASURED: inner-disk (R < 1.5 Rd), zero on outer points; radius mix explains two-thirds | 2026-07-24 | 7B/7C; PREDICTIONS.md:182; data/stage7b_bumphunt.txt |
| Is every system's tail index capped at 3/4, with void galaxies near 0.72? | curve shape, isolation, environment | void galaxies (needed) | OPEN: armed and untested; needs density-field-selected void galaxies with y >= 1 |  | 6Y; PREDICTIONS.md:199; PREDICTIONS.md:276 |
| In-sample, does any SPARC galaxy exceed the 3/4 tail ceiling? | curve shape | SPARC 40 quotable galaxies | UNDECIDED: pooled p 0.617 +- 0.133, zero exceedances; per-galaxy census power-limited | 2026-07-31 | 8C; PREDICTIONS.md:204 |
| Can SPARC tails measure the swing count (gamma) of the exchange, 0.59 against 0.69? | curve shape, memory | SPARC hier | POWER-LIMITED: p 0.647 +- 0.075 against required 0.02; all bands within 1 sigma | 2026-08-07 | 9U; PREDICTIONS.md:233 |
| Does the fourth ladder coefficient flip sign with ambient strength? | curve shape, environment | DR4+/LSST era | NOT RUN: deep arm of SPARC too thin for this rung |  | 6H/6L; PREDICTIONS.md:485 |
| Is the deep-expansion ladder fixed at every order by the Bernoulli pattern? | curve shape | BIG-SPARC (needed) | NOT RUN: first instrument c2 at BIG-SPARC grade |  | PREDICTIONS.md:773 |
| Could the effect hold only for pressure-supported systems? | density, curve shape | none yet | NOT RUN: not reached by SPARC disks | 2026-12-11 | PAPER4-SEED.md:820 |
| Do categorical bars on the inner-minus-outer residual contrast decide the curve-shape contest? | curve shape | SPARC anchored and flow legs | DO NOT REDO: bars SPENT; successor continuous three-world fit on d_Oi | 2026-09-23 | 10Y; DIARY.md:1531 |
| Is d_Ii independent confirmation of the residual contrast? | curve shape | SPARC | DO NOT REDO: d_Ii is C17 re-expressed (r = 0.98) | 2026-09-23 | 10Y; DIARY.md:1534 |
| Which galaxy carries the S1 residual-contrast signal? | curve shape | SPARC | MEASURED: ESO563-G021, 36-38% of jackknife variance; S1 y-truncated | 2026-09-23 | 10Y; DIARY.md:1536 |
| Is the meter result carried by resolution (W-RESOLUTION-CARRIED)? | curve shape, distance | SPARC meter legs | RETRACTED: retired string, never quote | 2026-09-22 | 10W; DIARY.md:1633 |
| Does form gm win at 20 arcsec (paired t = +4.27)? | curve shape | SPARC | DO NOT REDO: not optimum-grade; t = +4.27 a flagged artefact | 2026-09-22 | 10W; DIARY.md:1635 |
| Does the cross-leg inversion stand measured with no attributed carrier (SS7 gloss)? | curve shape | SPARC | RETRACTED: SS7 gloss false on both halves | 2026-09-21 | 10V; DIARY.md:1676 |
| Is the 10V stratified reversal a real find among the contests inspected? | curve shape, selection | SPARC 16 inspected contests | RETRACTED: coin-flip find; family-wise 0.4-0.75; P_boot 0.920 under 0.95 | 2026-09-21 | 10V; DIARY.md:1679 |
| How many galaxies would decide the interpolation-form contest (N about 25 forecast)? | curve shape | SPARC forecast | RETRACTED: N about 25; honest N about 100-1000, calibration-dominated | 2026-09-21 | 10U; DIARY.md:1736 |
| Which galaxies carry the form-contest leads? | curve shape | SPARC 78 members | MEASURED: IC2574 and NGC0891 carry half the leads (jackknife) | 2026-09-21 | 10U; DIARY.md:1740 |
| Does a flexible-family fit of the c1 coefficient change the result? | curve shape | SPARC | NOT RUN: queued for the author's call; do not run it silently | 2026-08-24 | DIARY.md:2083 |
| Does SPARC exclude the tail exponent p = 1/2 as a sky fact? | curve shape | SPARC | DO NOT REDO: no; U-MISS only kills the cloud-free reconstruction as carrier | 2026-08-21 | DIARY.md:2126 |
| Can a galaxy-side crossing instrument be designed? | curve shape | theory only | DO NOT REDO: meter is binary-native; galaxies die by occupation and smearing | 2026-08-10 | DIARY.md:2806 |
| Where does the SPARC tail exponent p sit, and how sharp is it? | curve shape | SPARC hierarchical, 40 bootstrap reps | MEASURED: 0.6471 +- 0.0746; sigma_p clipped lower bound; no sharp location | 2026-08-08 | 9U; DIARY.md:3891 |
| Does the 9T kill fire on the measured SPARC tail exponent? | curve shape | SPARC | POWER-LIMITED: needed sigma_p <= 0.02, got >= 0.075; U-POWER | 2026-08-08 | 9T, 9U; DIARY.md:3900 |
| Is the 9T tension (r = 0.398 below floor 0.454) real? | curve shape | SPARC | RETRACTED: dissolves at measured error; was a grid point | 2026-08-08 | 9T; DIARY.md:3903 |
| Do the nine gas-dominated disks that ask for a heavy stellar disk have published bars, warps or non-circular motions (search by name, first half)? | curve shape, data quality, inclination | the atomic-gas studies behind the SPARC curves and later ones, 16 papers checked at the source | MEASURED: the observers state doubt about the curve for 2 of 9 (a strong warp, UGC 8490; non-circular inner motions, NGC 2915), report a two-sided difference for 2 more, nothing for 3; no control was read and the cause of the demand is not shown | 2026-12-14 | PAPER4-SEED.md Part B Addendum 4, twelfth dated note; calcs/paper2_sec8_co.py; data/paper2_sec8_co.txt |

## MASS-TO-LIGHT (17)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Does the thermal trend survive a mass-to-light second-moment control? | mass-to-light, curve shape | SPARC galaxies | HOLDS: thermal trend survives |  | 4U/4V; LOG.md:19 |
| Is photometric mass error the source of the smear? | mass-to-light, data quality | EDR3 wide binaries | FAILS: mass error 12x too small; 12.3% overluminous components found |  | 3J; LOG.md:52 |
| Is the twofold binary pair-error inflation caused by the stellar mass model? | mass-to-light, data quality | EDR3 narrow pairs | HOLDS: not mass-model-carried; envelope 1.77-2.52; P-GRAY by the letter |  | 9P; LOG.md:135 |
| Does dropping bulged galaxies move the H0 meter reading? | mass-to-light, a0, selection | SPARC meter 78 galaxies | CORRECTED: -5.87 shift is coverage in disguise (point-cut y<=1 gives -6.07) | 2026-09-22 | 10X A4, Round 50; LOG.md:226 |
| How sensitive is the H0 meter to the frozen bulge mass-to-light ratio? | mass-to-light, a0 | SPARC meter | MEASURED: +12.5 per unit; profile prefers 0.55 (~2 sigma), reads 63.5 | 2026-09-22 | 10X, Round 50; LOG.md:226 |
| Do whole-class gas-dominated fits sit at the upper bound of the disk factor? | mass-to-light, gas | SPARC gas-dominated | OPEN: pointer at 2.5 bound, not examined | 2026-12-12 | PAPER4-SEED.md:1566 |
| At equal rotation speed, do more active disk galaxies (W3 over W1) sit lower against the equation? | star formation, mass-to-light | SPARC x z0MGS, first half, 56 galaxies | OPEN: rank correlation -0.36 (p 0.006) among 168 looks; superseded by the locked test | 2026-12-12 | OBJECT-TABLE.md; data/object_table.txt look 130 |
| At equal rotation speed, do more active disk galaxies (W3 over W1) sit lower against the equation, on held-out galaxies? | star formation, mass-to-light | SPARC x z0MGS, locked half, 50 galaxies | FAILS: not confirmed by a narrow margin; -0.329, one-sided p 0.0104 against 0.0083 (first half -0.363) | 2026-12-12 | OBJECT-TABLE.md outcome of the first locked test; data/object_locked.txt |
| Does the published activity-dependent mass-to-light ratio (z0MGS) fit the rotation curves better than 0.5 for all? | mass-to-light, star formation, a0 | SPARC 114 disks with a z0MGS ratio | FAILS: -2 ln L worse by 47 at full strength; a third of it gains 14, not beyond random dealing; a0 unchanged within 4% | 2026-12-13 | OBJECT-TABLE.md; calcs/object_mtol.py; data/object_mtol.txt |
| Is the trend of a disk's level with activity at equal speed just the built-in trend with luminosity? | star formation, luminosity, mass-to-light | SPARC x z0MGS, first half | MEASURED: no; -0.29 (p 0.03) at equal speed and luminosity; the published ratio takes it to -0.14 | 2026-12-13 | OBJECT-TABLE.md; data/object_table.txt look 169; data/object_mtol.txt look 173 |
| Is the gas-dominated dial immune to the stellar mass-to-light ratio (the August check withdrawn in October, redone in the interior)? | mass-to-light, gas | SPARC 38 gas-dominated galaxies | FAILS: the dial at the factor 0.5 against 2.0 differs by 1.34 where the band was 0.2 | 2026-12-13 | PAPER4-SEED.md ninth note; data/seed_bands_added.txt |
| Does the gas-dominated reversal exist with a mass-to-light ratio free for each galaxy under a wide prior? | mass-to-light, gas | none yet | NOT RUN: named in August (8S-c) as the control still to be run; needed before paper 2 section 8 is reworded; the 0.1 dex prior of stage 4Z is too narrow for a factor of 3.5 | 2026-12-13 | PAPER4-SEED.md ninth note, second outcome |
| Does the gas-dominated reversal exist with a disk factor free for each galaxy under a 0.3 dex penalty? | mass-to-light, gas | SPARC 38 gas-dominated galaxies | MEASURED: no longer established (dial -0.55, draws -1.56 to +0.53; -0.21 at the catalogue's value, draws -1.27 to +1.08); the demand for heavy disks is uneven (13 to 17 of 38 above twice; 10 to 15 of the 19 of 66-163 km/s) | 2026-12-13 | PAPER4-SEED.md tenth note; data/seed_hier.txt |
| Which gas-dominated galaxies ask for a heavy stellar disk when each has its own factor, and what do they share? | mass-to-light, gas, rotation speed, data quality | SPARC, first half of the object table (20 gas-dominated disks of 75) | MEASURED: nothing stands out among 83 looks; 9 of the 10 of 66-163 km/s ask for more than twice the catalogue (26 to 151 in -2 ln L each), and still 9 of 10 with every galaxy free to shift by 1 dex (a demand of shape); in the slow band 7 of 10 indifferent, DDO154 and NGC3109 lighter; the fits over both halves leave 1 of 9 for the locked half, whose disks of the band hold a median of 5 points against 18.5 | 2026-12-13 | OBJECT-TABLE.md dated additions; data/object_own.txt, data/object_own_added.txt, data/object_own_balance.txt |
| Is the demand for heavy disks in gas-dominated galaxies already in the published record? | mass-to-light, gas, curve shape | published fits of single galaxies | HOLDS: known elsewhere; the table of Li et al. 2018 (arXiv:1803.00022; our function, prior 0.5 with 0.1 dex) gives 0.86 to 2.49 for eight of the nine heavy first-half disks and 0.19, 0.21 for DDO154, NGC3109, undiscussed; Swaters et al. 2010 (curve too low inside, too high outside), Sanders 1996 (NGC 2915) | 2026-12-13 | PAPER4-SEED.md eleventh note, first part |
| Is the sign reversal of the leading coefficient in gas-dominated galaxies (paper 2, section 8) an established result? | gas, mass-to-light, curve shape | SPARC 38 gas-dominated, 111 disk-dominated; fits with the disk factor bounded, lifted, held, and one per galaxy | CORRECTED: no; the fit lay at the ceiling (2.5) of the disk factor; a clearly negative coefficient only with disks 2.5 to 3.5 times the catalogue (-0.84, bootstrap -1.20 to -0.33), -0.05 at the catalogue value, -0.54 / -0.27 with a factor per galaxy (0.1 / 0.3 dex); paper 2 draft 0.15, correction 26 | 2026-12-14 | papers/paper2_rar_coefficients.md sec. 8; calcs/seed_bands.py, calcs/seed_bands2.py, calcs/paper2_sec8_rederive.py |
| Is the disk factor of the full-sample fit (149 galaxies) of the section-8 engine at a bound, as the gas-dominated one was? | mass-to-light, data quality | SPARC 149, the section-8 engine, bound at 2.5 and at 10 | MEASURED: interior, 1.14 with a0 free and 1.19 with a0 held, the same at both bounds (c1 +0.48 / +0.42); the disk-dominated fit 1.04 | 2026-12-14 | calcs/paper2_sec8_full.py; data/paper2_sec8_full.txt |

## DISTANCE-INCLINATION (15)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Does the distance/inclination channel remove the gas-dominated dial tension? | distance, inclination, gas | SPARC gas-dominated galaxies | FAILS: barely moves GD; tension survives |  | 8S-c; LOG.md:101 |
| Do SPARC distances already assume a Hubble constant, making an a0-to-H0 meter circular? | distance, a0 | SPARC | MEASURED: 55% of SPARC distances assume H0 = 73; two-leg design adopted | 2026-09-20 | 10S prereg; LOG.md:217 |
| Do distance errors drive the form preference between legs? | distance, curve shape | SPARC | FAILS: distance excluded for the channel it can test | 2026-09-21 | 10V; ROUND 48; LOG.md:221 |
| How much does the anchored arm's H0 reading move with a 20-arcsec cut? | distance, a0 | SPARC meter, anchored arm | MEASURED: anch-20 reads 64.54, sensitivity only | 2026-09-22 | Round 49; LOG.md:223 |
| Do the meter's census distance pairs agree with independent TRGB distances? | distance | SPARC census vs CF4 TRGB | MEASURED: D-pair -1.8%/-0.4%, identification confirmation, not independent | 2026-09-22 | 10X census, Round 50; LOG.md:226 |
| Can KK98-251 be identified in the distance census? | distance | SPARC census | UNDECIDED: unresolved at 3 arcmin; candidate PGC 64824 at 5.6 arcmin deferred | 2026-09-22 | 10X census, Round 50; LOG.md:226 |
| How strongly does the meter's H0 respond to a coherent rescale of the distance anchors (gearing)? | distance, a0 | SPARC meter, anchored arm | CORRECTED: gamma 1.592 measured; untraced 1.3-1.6 retired; discriminant survives | 2026-09-23 | Round 51; LOG.md:227; calcs/round51_gearing.py |
| Which anchors give the quoted 4-9% distance uncertainty? | distance | SPARC anchors | CORRECTED: TRGB-only; SN II 15 -> 15.2% | 2026-09-23 | Round 51; LOG.md:227 |
| Do DR4 fits change if the velocity scale uses the DR4 parallax? | distance | DR4 pairs 14,070 | MEASURED: amplitudes unchanged; LIMIT fails (X05 +9.24) | 2026-12-10 | co-read parallax; LOG.md:282 |
| Does the wide-over-close ratio depend on distance or image asymmetry? | distance, astrometric quality | DR4 pairs 14,070 | MEASURED: near 1.00, far 1.07; asymmetry thirds 1.00/1.07/1.11 (post hoc) | 2026-12-11 | LOG.md:287; data/dr4_t3_clean_follow.txt |
| Can the UMa galaxies join the anchored leg A? | distance | UMa 26 galaxies, Sorce 2013b | DO NOT REDO: desk check done; TFR zero point has 26 anchors | 2026-09-20 | 10S; DIARY.md:1843 |
| Does a galaxy's residual level against luminosity or size at fixed speed mean anything? | luminosity, rotation speed | SPARC disks | DO NOT REDO: built in (Tully-Fisher scatter), -0.73 at fixed speed | 2026-12-12 | OBJECT-TABLE.md dated addition; data/object_table.txt look 8 |
| Can a wrong distance of each galaxy, or an uneven expansion acting through the flow distances, stand behind the heavy disks the gas-dominated class asks for? | distance, expansion rate, mass-to-light, gas | SPARC 38 gas-dominated galaxies | FAILS: with every galaxy free to shift under a width of 1 dex the fitted disk factor stays 3.5, above 1.5 in 99.5% of draws | 2026-12-13 | PAPER4-SEED.md tenth note; calcs/seed_bands2.py; data/seed_dist.txt |
| Does the disk factor the gas-dominated class asks for differ between flow and measured distances? | distance, mass-to-light, gas, rotation speed | SPARC gas-dominated: 22 flow, 16 measured | UNDECIDED: 3.98 (every draw above 1.5) against 1.65 (draws 0.57 to 9.72); share 0.357, not by the mark; tangled with speed (middle half 15 flow of 19, slow half 7) | 2026-12-13 | PAPER4-SEED.md tenth note; data/seed_dist.txt |
| Does the kind of distance matter inside the gas-dominated middle band (the lean toward flow distances of the tenth note)? | distance, expansion rate, rotation speed | SPARC, first half of the object table (10 gas-dominated disks of 66-163 km/s) | MEASURED: no; the three disks whose distances do not come from the flow model ask as the six with flow distances; the lean is the speed band (7 of 11 flow-distance disks in the middle band, 3 of 9 others) | 2026-12-13 | OBJECT-TABLE.md dated additions; data/object_own.txt part III |

## DATA-QUALITY (43)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Is the width-shape of the binary noise resolved? | data quality | EDR3 wide binaries | UNDECIDED: unresolved; operative alpha 0.68-0.74 noise-diluted; physical 0.80 |  | 7J-z6; LOG.md:77 |
| Can fat error tails manufacture the census band? | data quality | simulation | FAILS: excluded 12/12; bias turn-on at 10-20% severity |  | 8F/-b/-c/-d; LOG.md:88 |
| Can any multiplicative smear reconcile binary kinematics and the census? | data quality | EDR3 wide binaries | FAILS: none, any shape or localization; width demand uniform in gamma |  | 8R/8R-b; LOG.md:98 |
| Is there an additive noise floor in binary velocities, and does it replace the smear? | data quality | EDR3 wide binaries | MEASURED: floor real 45 m/s; does not substitute smear; worsens census |  | 8T; LOG.md:100 |
| Can a zero-inflated smear mixture reconcile kinematics and census? | data quality | EDR3 wide binaries | FAILS: none; data-side is last reconciliation class |  | 8U; LOG.md:102 |
| Where in data quality does the binary width object live? | astrometric quality, data quality | EDR3 wide binaries | MEASURED: concentrates in high-RUWE, low-parallax-S/N pairs; clean half nearly zero |  | 8W; LOG.md:104 |
| Does the binary noise smear depend on astrometric quality (RUWE)? | astrometric quality, data quality | EDR3 wide binaries | MEASURED: monolithic 0.2 smear dissolves; clean quartile zero width; pooling fakes ~2x |  | 8Z; LOG.md:107 |
| Does the binary amplitude survive dropping the worst-RUWE quartile? | astrometric quality, a0 | EDR3 wide binaries | FAILS: Q4-carried 4/4; dropping Q4 zeroes block-grade alpha |  | 9D; LOG.md:111 |
| Is the boost core alive in the cleanest quality quartile by a model-light ratio? | astrometric quality | EDR3 wide binaries | HOLDS: B(Q1) 1.12; anchor 1.0779 reproduced; GRAY by the letter |  | 9E; LOG.md:112 |
| Does the marginalized binary amplitude survive in the cleaner quality strata? | astrometric quality, a0 | EDR3 wide binaries | FAILS: Q1-Q3 alone vote Newton; anomaly-real credence 58 to 53 |  | 9F; LOG.md:113 |
| Does the 9E double-ratio control differential noise between wide and narrow arms? | data quality, separation | EDR3 wide binaries | CORRECTED: it does not; counterweight reading withdrawn; headline upper-limit form |  | ROUND 13; LOG.md:117 |
| Does capping the proper-motion error factor change the preferred amplitude? | data quality, a0 | EDR3 wide binaries | UNDECIDED: GRAY by letter; raises alpha +0.045..+0.081; all seeds prefer small alpha |  | 9K; LOG.md:119 |
| Are EDR3 pair velocity errors really about twice the formal errors? | data quality, separation | EDR3 narrow pairs 0.2-2 kAU | MEASURED: E[fpm] 2.21/2.13; noise real; credence 56 to 53 |  | 9L; LOG.md:120 |
| Is the binary dose curve monotone in RUWE? | astrometric quality | EDR3 wide binaries | CORRECTED: not monotone; Q1/Q2 inverted |  | ROUND 14; LOG.md:128 |
| Does the Flynn 2026 HI corpus add decomposed kinematics beyond SPARC? | rotation speed | Flynn 2026 HI corpus | DO NOT REDO: adds none beyond SPARC | 2026-08-09 | 10I; LOG.md:167; calcs/fetch_flynn_corpus.py |
| What do the cited sources say about Gaia error inflation for close pairs? | astrometric quality | literature | CORRECTED: Lindegren+21 miscited; Fabricius PM 1.6-1.8, Brandt 1.37 PM, parallax 1.9-2.4 | 2026-09-03 | NULLINJ; ROUND 43-44; LOG.md:205,207-208 |
| Does cutting the innermost points (20 or 30 arcsec) change the meter's flow lean or the anchored preference? | data quality, distance, curve shape | SPARC meter, both arms | HOLDS: every cut move sub-noise; anchored preference cut-immune 2.4-2.7 sigma | 2026-09-22 | 10W, Round 49; LOG.md:223 |
| Is the snap-back of the flow lean at a 30-arcsec cut due to the cut points or the galaxy population? | data quality, selection | SPARC meter, flow arm | MEASURED: 97.6% point-cut, 2.4% population | 2026-09-22 | Round 49; LOG.md:223 |
| How large is the noise defect found in the earlier anchor-scatter stage? | data quality, distance | SPARC meter | CORRECTED: 2.5x scatter, the 3.85 was inverse-variance | 2026-09-23 | 10U, Round 51; LOG.md:227 |
| Is the inner residual depression organized by angular size (beam smearing)? | data quality, curve shape | SPARC meter, anchored leg | HOLDS: angular organizer fits; smearing not established; 15-25% admixture permitted | 2026-09-23 | 10Y, Round 52; LOG.md:233 |
| How many points carry the inner residual depression? | data quality, curve shape | SPARC meter | MEASURED: whole depression rides on 27 sub-20-arcsec points | 2026-09-23 | 10Y, Round 52; LOG.md:233 |
| Does the DR4 documentation publish a companion detection completeness? | companions, data quality | DR4 documentation 101 pages | MEASURED: none in the pages read; purity preferred over completeness | 2026-12-02 | LOG.md:258; DR4-T0-READING.md |
| Do DR4 acceleration-solution stars carry proper motions in gaia_source? | astrometric quality, data quality | DR4 documentation | MEASURED: no; about 3.5 M sources without proper motion | 2026-12-02 | LOG.md:258; DR4-T0-READING.md |
| Can the DR3-to-DR4 match table find our fast-moving sample stars? | astrometric quality, selection | EDR3 frozen sample | MEASURED: 68.9% move > 40 mas/yr, may fail 60 mas match radius | 2026-12-02 | LOG.md:258; DR4-T0-READING.md |
| Do the DR4 papers give the fraction of real companions labelled? | companions, data quality | DR4 papers 49, 1,355 pages | MEASURED: none found in 197 passages; only partial completeness figures | 2026-12-02 | LOG.md:260; DR4-T0-PAPERS.md |
| Do forecast transits and visibility periods of our stars match the all-sky means of DR4 Table 4.7? | data quality, selection | EDR3 wide binaries 28,142 stars | FAILS: transits 1.11 to 1.26 of table; likely not like with like | 2026-12-03 | Test 0 prep checks 4b 4c; LOG.md:262; calcs/dr4_t0_accel.py |
| How do EDR3 matched transits of our stars compare with the scanning-law forecast? | data quality | EDR3 wide binaries | MEASURED: median 0.963 to 1.000 in five magnitude bins | 2026-12-03 | LOG.md:262; data/dr4_t0_scans.txt |
| Which time span T do the documentation sentences on astrometric_sigma5d_max refer to? | data quality | DR4 documentation, Lindegren papers | CORRECTED: morning clause withdrawn; T used by catalogue stays open | 2026-12-03 | LOG.md:263 |
| Did EDR3 solutions of our stars use fewer transits than the scanning law brings? | data quality | EDR3 wide binaries | MEASURED: 2.9% to 5.3% fewer, not monotonic; no cause stated | 2026-12-03 | LOG.md:263 |
| What distinguishes the third and fourth quality quartiles from the first? | astrometric quality, separation, companions | DR4 pairs 14,070 | MEASURED: closer pairs, more non-single labels; 2 of 4 statements hit | 2026-12-09 | LOG.md:276; calcs/dr4_t3_quart_comp.py; data/dr4_t3_quart_comp.txt |
| Do DR4 fits change if quality quartiles use EDR3 RUWE? | astrometric quality | DR4 pairs 14,070 | MEASURED: amplitude 0.40 at node 0.10; LIMIT fails | 2026-12-10 | co-read EDR3 quartiles; LOG.md:282 |
| Does the EDR3 bright-frame rotation affect the wide-over-close ratio? | astrometric quality | EDR3 wide binaries | MEASURED: present (slope 1.375); moves ratio by under 0.008 | 2026-12-11 | LOG.md:287 |
| Are residuals within one rotation curve correlated? | data quality, scatter | SPARC | MEASURED: within-curve residual coherence rho about 0.87, below systematics floor | 2026-07-24 | 7B; PREDICTIONS.md:189 |
| Does the EDR3 bright-frame rotation correction change the wide-over-close ratio? | astrometric quality, separation | EDR3 bright stars in pairs | DO NOT REDO: real, slope 1.375, irrelevant to the ratio (under 0.01) | 2026-12-11 | DIARY.md:276 |
| Are the 1,083 extra all-source rows near our stars real counterparts or duplicates? | astrometric quality, selection | DR4 all-source astrometry, our stars | DO NOT REDO: all carry the release's duplicate flag, 3.8-6.1 mag fainter | 2026-12-08 | DIARY.md:532 |
| How does DR4 reject outliers inside a transit? | astrometric quality | DR4 paper 216 and documentation 11.1.3.1 | MEASURED: two descriptions, transit median 3x error vs 3 sigma MAD | 2026-12-02 | DIARY.md:1037 |
| Can DR4 solution types be keyed on their documented names? | astrometric quality | DR4 documentation | DO NOT REDO: docs contradict themselves (Jerk/JerkColour); key on tables | 2026-12-02 | DIARY.md:1111 |
| Can KK98-251 be identified by alias for the meter's anchored leg? | distance | SPARC, SIMBAD aliases | OPEN: unresolved after 13 alias forms; PGC guess is no identification | 2026-09-20 | 10T; DIARY.md:1775 |
| How many SPARC galaxies cross-match to the Local Volume catalogue by alias? | isolation, environment | SPARC x LV alias table | DO NOT REDO: 25/28 resolved; 48 matched, 20 iso, 27 group | 2026-08-10 | 10K; DIARY.md:2904; calcs/fetch_sparc_aliases.py |
| Does the Flynn 2026 HI corpus add decomposed kinematics beyond SPARC? | gas, data quality | Flynn 2026 HI corpus | DO NOT REDO: no; LITTLE THINGS V_obs-only, WALLABY undecomposed | 2026-08-09 | DIARY.md:3009 |
| Does a quality flag explain the tension? | data quality | SPARC | DO NOT REDO: dead hypothesis (9B) | 2026-08-06 | 9B; DIARY.md:4323 |
| Do SPARC galaxies with the lower quality flag sit below the equation? | data quality | SPARC disks, first half of the object table | OPEN: rank correlation -0.34, p 0.003 among 116 looks; a measurement effect is likely | 2026-12-12 | data/object_table.txt look 22 |
| Would the gas-dominated disks of 66 to 163 km/s in the first half still ask for a heavy stellar disk if their curves had only the locked half's median five points and reach? | data quality, gas, mass-to-light, rotation speed | SPARC, the 10 first-half gas-dominated disks of the band, curves thinned (2,000 draws) | UNDECIDED: with five points 0.58 (inside 5.5 scale lengths) and 0.77 (whole curve) of the thinned curves still ask, the line wanted 0.60 in both; depth and reach lower the count from nine of ten to six or eight of ten, not near one of nine | 2026-12-14 | OBJECT-TABLE.md (dated addition of 2026-12-14 and its outcome); calcs/object_thin.py; data/object_thin.txt |

## SELECTION (16)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Does catalog selection bias the binary amplitude? | selection | EDR3 wide binaries | CORRECTED: systematic closed; alpha ~1.5 superseded by convention fix |  | 3O-3Q; LOG.md:56 |
| Is the boost robust to 20x tighter chance-alignment cuts? | selection | EDR3 wide binaries | HOLDS: boost stable |  | 4I; LOG.md:59 |
| Is the Cookson flat null compatible with our detection? | selection, data quality | EDR3 wide binaries | HOLDS: flatness replicates; cleaning discards 92% incl. deep anchor; compatible |  | 7L; LOG.md:80 |
| Does the 92% of pairs Cookson removed carry the boost or contamination? | selection, data quality | EDR3 wide binaries | HOLDS: boost-carried 4/4; resolves toward data |  | 8D; LOG.md:87 |
| Does radial coverage explain the form preference across legs? | selection, curve shape | SPARC | UNDECIDED: best-supported axis, p 0.004-0.008, short of margins | 2026-09-21 | 10V; ROUND 48; LOG.md:221 |
| Does the binary forward model respect the catalog's escape-velocity edge? | selection, separation | EDR3 wide binaries (EBRH21) | CORRECTED: edge at circular 5-Msun form; zero occupancy in allowed window | 2026-10-13 | correction 22; LOG.md:248; calcs/reviewgrok_battery3.py |
| What are the frozen wide-binary sample's brightness, distance and RUWE? | astrometric quality, distance, selection | EDR3 frozen sample 28,142 stars | MEASURED: G 12.7, 105 pc, RUWE 1.06, 6.3% >= 1.4 | 2026-12-02 | LOG.md:256; calcs/dr4_t0_sample.py |
| Does the Gaia scanning law limit the frozen sample's DR4 coverage? | astrometric quality, selection | EDR3 frozen sample 28,142 stars | HOLDS: no limit; EDR3 gate ratio 1.000; 25-period need missed 0.2-1.6% | 2026-12-02 | LOG.md:261; calcs/dr4_t0_scans.py |
| Can DR4 counterparts of the 28,142 EDR3 stars be matched under the registered rule with under 5% lost pairs? | selection, data quality | DR4 pairs 14,071 | STOPPED: 5.27% pairs lost; Test 3 contributes 0 | 2026-12-08 | Test 3; LOG.md:269; calcs/dr4_t3_tap.py; data/dr4_t3_pullA_report.txt |
| How many pairs are lost if all-source rows absent from gaia_source are dropped from candidates? | selection | DR4 pairs 14,071 | MEASURED: 1 pair lost (diagnostic, not registered) | 2026-12-08 | LOG.md:269; calcs/dr4_t3_lost_diag.py |
| Does any cleanliness cut (labels, RUWE, spectroscopy, CMD, pm stability) lower the wide-over-close ratio? | companions, astrometric quality, selection | DR4 pairs 14,070 | FAILS: no cut lowers it; ratio 1.04 to 1.06 | 2026-12-11 | LOG.md:287; calcs/dr4_t3_clean.py; data/dr4_t3_clean.txt |
| Does a public void rotation-curve sample reach the Newtonian arm needed for the tail test? | isolation, selection | Pustilnik+2020 8 void dwarfs | NOT RUN: only public void sample is all-deep, no Newtonian arm | 2026-08-07 | 9V; PREDICTIONS.md:283 |
| Can a registered bar keep its number while the statistic's convention or quantity changes? | selection | registrations (counts, credence map) | DO NOT REDO: no; convention is part of the registration (trap #36) | 2026-12-02 | DIARY.md:1229; DIARY.md:1304 |
| What carried the trap-#34 excess in the hemisphere read? | selection | SPARC pull grid | MEASURED: EDGE censoring 15-23% carried all of it | 2026-09-28 | 10Z; DIARY.md:1432 |
| Is galaxy composition separable from data coverage in SPARC? | selection, gas | SPARC | MEASURED: composition IS coverage (rank corr -0.89; p 0.014 to 0.09-0.17) | 2026-09-21 | 10V; DIARY.md:1684 |
| What quality cut and protocol should the DR4 plan treat as baseline? | astrometric quality, selection | literature (Guerriero, Boufourou) | DO NOT REDO: read Guerriero (RUWE_lim 1.15); Boufourou protocol is baseline | 2026-09-01 | DIARY.md:2060 |

## BINARY-COMPANIONS (94)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Can triples produce the wide-binary boost? | companions | EDR3 wide binaries 14,071 | MEASURED: triples capped about 5% by tail shape |  | 2; LOG.md:48 |
| Can physical companions explain the wide-binary boost? | companions | EDR3 wide binaries | FAILS: companions exonerated; smear preferred by 420; f_comp fenced at 0.1 |  | 3K; LOG.md:53 |
| Does freeing the companion fraction, as in Banik-style pipelines, remove the binary detection? | companions | EDR3 wide binaries | HOLDS: absorbs ~60% of Newton deficit but detection never flips |  | 4N; LOG.md:64 |
| Does a strict multiplicity cut change the binary tension? | companions, selection | EDR3 wide binaries | MEASURED: cut fired material; tension opened; credence 70 to ~60-65 |  | 7I; LOG.md:71 |
| Does a completeness-corrected marginalized posterior keep the Newton rejection? | companions | EDR3 wide binaries | RETRACTED: +99-110 Newton rejection dead; ambiguous at literature anchor; credence ~45 |  | 7J; LOG.md:72 |
| What are the host rate and mass-ratio shape of photometric companions? | companions | EDR3 wide binaries | MEASURED: host rate ~0.3/component, twin-heavy; width sq 0.2 demanded interior |  | 7J-z/z2b/z2c; LOG.md:73 |
| How strongly does the anchor depend on noise width, and does the census pair hold? | companions, data quality | EDR3 wide binaries | MEASURED: anchor curve at sigma* 0.02; census pair (9,2) holds both flanks |  | 7J-z3-z8; LOG.md:75 |
| Can a single dial repair the census shape, and to what does the census pair attribute? | companions | EDR3 wide binaries | FAILS: all single-dial repairs fail; attributes to companions (0.81/0.78) |  | 8H; LOG.md:90 |
| Do wobble survival-cap or saturation repairs fit the sky? | companions, astrometric quality | EDR3 wide binaries | FAILS: both refused by the sky |  | 8I/8J; LOG.md:91 |
| Are the census-band pairs hidden companions in the Gaia non-single-star catalog? | companions | EDR3 pairs, Gaia NSS | HOLDS: nine clean; quiet-faker loses hiding place; credence 55 to 57 |  | 8K/8K-b; LOG.md:92 |
| Do census-coherent worlds exist within the companion prior? | companions | EDR3 wide binaries | FAILS: only in prior-forbidden no-companion corners at ~5,000 lnL |  | 8M; LOG.md:94 |
| What drives the two census flanks? | companions, data quality | EDR3 wide binaries | MEASURED: band flank sq tail; cliff flank long-period companions |  | 8N; LOG.md:95 |
| Do external radial-velocity archives reveal companions in the census pairs? | radial velocity, companions | EDR3 pairs, external RV archives | HOLDS: RV-clean at thin coverage; credence 57 to 58 |  | 8O; LOG.md:96 |
| Can the census flanks be repaired by tail shape or the measured subsystem period law? | companions, data quality | EDR3 wide binaries | FAILS: both repairs excluded |  | 8P/8Q; LOG.md:97 |
| What is the chance probability of the nine-pair census? | companions, separation | EDR3 wide binaries | CORRECTED: P(>=9/0.9) = 4.8e-7; 3.8e-9 belonged to eleven pairs |  | ROUND 14; LOG.md:128 |
| Was Paper 1's opening claim about the direction of earlier wide-binary results correct as written? | selection | literature | CORRECTED: false as written, rescoped | 2026-08-14 | LIT-P1; LOG.md:193 |
| Did earlier field analyses use an uncancelled wobble law for companions? | companions, astrometric quality | literature, 8+ analyses | CORRECTED: attribution withdrawn; uncancelled subset empty; our results unaffected | 2026-08-24 | CORRECTION 20; SOL ROUND; LOG.md:202; data/reviewsol_wobble.py |
| Do field simulations carry more wobble variance per companion than a measured twin population? | companions, astrometric quality | simulation | MEASURED: engagement 73.8% vs 48.8-63.4%; 1.26-1.30x variance | 2026-08-24 | SOL ROUND; LOG.md:202; data/reviewsol_wobble.py |
| Does a flexible family change the c1 = 0 reading? | companions, curve shape | EDR3 wide binaries | NOT RUN: queued, author's call | 2026-08-24 | SOL ROUND; LOG.md:202 |
| Can a velocity-only median manufacture a gamma boost from Newtonian pairs plus triples? | companions, radial velocity | literature (Boufourou 2608.24556) | MEASURED: their gamma 1.08-1.13 from Newtonian plus triples; error scale DR4-decidable | 2026-09-01 | SCAN 4; LOG.md:203 |
| Can the narrow-bin meter measure the pair-error factor (claim of at least 2.1x)? | astrometric quality, data quality | EDR3 wide binaries, null injections | RETRACTED: meter instrument-null, all truths give ~2; claim vetoed; RNAAS withdrawn | 2026-09-03 | NULLINJ / 9L-b; LOG.md:205-206 |
| Can a calibrated contrast statistic recover the pair-error factor from the boost-free bin? | astrometric quality | EDR3 wide binaries | POWER-LIMITED: ladder response 0.155/0.182 vs 2 sigma 0.82; information-bound | 2026-09-03 | 9L-b; ROUND 43; LOG.md:206-207 |
| Can a broader channel measure the pair-error factor? | astrometric quality | EDR3 wide binaries | POWER-LIMITED: channel dead too, D 3.12/3.36 vs bar 3.19/3.44 | 2026-09-03 | 9L-c; ROUND 43; LOG.md:207 |
| Do the joint fits demand wider pair errors than arm nulls? | astrometric quality, data quality | EDR3 wide binaries | HOLDS: sky P(fpm=3.0) 0.54/0.97 vs arm nulls <= 0.02; fit-internal | 2026-09-03 | 9L-b; LOG.md:205-207 |
| Is the residual sky lean toward the top quartile a pair-error reading? | astrometric quality | EDR3 wide binaries | FAILS: shape mismatch +1.4-1.7 sigma at every truth, not an fpm reading | 2026-09-03 | 9L-b; LOG.md:206 |
| Was Paper 1's Table 3 width column sourced from a valid fit? | astrometric quality | EDR3 wide binaries | CORRECTED: re-sourced from retracted 9L fit to stratified marginal, Q4 = 0.30 | 2026-09-04 | ROUND 44; LOG.md:208 |
| Does the Paper 1 amplitude depend on the fixed proper-motion noise scale? | companions, astrometric quality | EDR3 wide binaries | MEASURED: alpha_marg flat 0.67-0.80 across fpm 1.2-3.0 | 2026-09-28 | P1 battery; LOG.md:246 |
| What does the 69% cell cost under the operative law? | companions | EDR3 wide binaries | CORRECTED: about 900 lnL, not roughly 2000 | 2026-09-28 | P1 battery; LOG.md:246 |
| Do all strata support a half-strength Milgromian boost after the fixes? | companions, separation | EDR3 wide binaries | RETRACTED: support reversed +5..+9 -> -4..-27 in all four cells | 2026-10-13 | FIX2223; LOG.md:248 |
| Do clean strata exclude the boost after the fixes? | companions, separation | EDR3 wide binaries, clean strata | MEASURED: exclusion stronger, -12..-18 -> -13..-34 | 2026-10-13 | FIX2223; LOG.md:248 |
| What joint band of boost amplitude survives after the fixes? | companions | EDR3 wide binaries | CORRECTED: 0.68-0.74 at +14.5-23.8 -> 0.0-0.5 at +0-8, realization-grade | 2026-10-13 | FIX2223; LOG.md:248 |
| Does the forward median velocity excess survive the fixes? | companions, separation | EDR3 wide binaries | MEASURED: sharpens, +0.042-0.046 net of wiring control | 2026-10-13 | FIX2223; LOG.md:248 |
| Are the surviving lean and the multiplicity tension one effect along the companion-fraction axis? | companions | EDR3 wide binaries | MEASURED: alpha 0.000 at fcomp 0.35; 0.72-0.91 at 0.10 | 2026-10-13 | Round 54; LOG.md:248 |
| Was the census divergence a real model disagreement? | companions | EDR3 wide binaries | RETRACTED: A7 diagnosis; it was a config move (fcomp 0.10 -> 0.20) | 2026-10-13 | Round 54; LOG.md:248 |
| Does the sky demand a large proper-motion noise scale, or did the fixes manufacture it? | astrometric quality, companions | EDR3 wide binaries, simulation | HOLDS: sky-leaning, realization-qualified; fixes did not manufacture the demand | 2026-10-13 | B5, Round 54; LOG.md:248 |
| Overall: does the corrected binary model close the result? | companions | EDR3 wide binaries | MEASURED: FIX-CLOSED-TWO-SIDED (COMPANION-CONDITIONAL) | 2026-10-13 | FIX2223, Round 54; LOG.md:248 |
| Is the clean-strata limit on the boost robust to the noise treatment? | companions, astrometric quality | EDR3 wide binaries, clean strata | HOLDS: a 0.00-0.04, exclusion 16-34 | 2026-10-18 | stage11e E4; LOG.md:250 |
| Were Paper 1's quoted post-correction values up to date? | companions | EDR3 wide binaries | CORRECTED: stale values -> 0.70-0.91 at 27-32; Sec 8 -> 30.4/29.1 | 2026-10-18 | LOG.md:250 |
| What are the all-strata amplitudes per noise treatment? | companions | EDR3 wide binaries | CORRECTED: 0.154/0.000, outside the quoted 0.07-0.15 | 2026-10-18 | LOG.md:250 |
| Does the census excess grow with more companions? | companions | EDR3 wide binaries | RETRACTED: inverted, fewer companions give larger excess | 2026-10-30 | correction 24; LOG.md:252; stage11g |
| How does the boost exclusion depend on the assumed companion fraction? | companions | EDR3 wide binaries | MEASURED: 2.6-20 at fcomp 0.10; full amplitude preferred with no companions | 2026-10-30 | stage11h; LOG.md:252 |
| Will DR4 companion labels on the frozen EDR3 sample move the credence (Test 0)? | companions | DR4 frozen EDR3 sample | NOT RUN: registered; forecast LOW 0.07 HIGH 0.05 UNRESOLVED 0.48 POWER-FAIL 0.40 | 2026-12-02 | DR4.md 9A; LOG.md:253 |
| Will DR4 detect the boost at Paper 1's threshold with undetected companions modelled (Test 3)? | companions, separation | DR4 wide binaries | NOT RUN: registered; detection = amplitude >= 0.5 and 25 units | 2026-12-02 | DR4.md 9A; LOG.md:253 |
| Will pairs new in DR4 show an excess (Test 4)? | companions, selection | DR4 new pairs | NOT RUN: registered; pays only on excess among new pairs | 2026-12-02 | DR4.md 9A; LOG.md:253 |
| Were the Test 0 bars quoted on the right axis (host rate vs model companion fraction)? | companions | theory only | CORRECTED: both conventions registered; a letter needs both | 2026-12-02 | DR4.md 9A.7; LOG.md:253 |
| At what orbital periods do model companions produce the wobble? | companions, separation | simulation, record model | MEASURED: 90% at 4-200 yr, median 14.5 yr; kick-weighted 1.4/38/763 yr | 2026-12-02 | LOG.md:256; calcs/dr4_t0_window.py |
| Which astrometric channel would detect model companions (orbit, acceleration, resolved)? | companions, astrometric quality | simulation on 28,142 stars | MEASURED: by kicks 14/44/42%; orbits+accelerations miss up to two fifths | 2026-12-02 | LOG.md:257; calcs/dr4_t0_signal.py |
| How do wobble shares change under the two transfer rules? | companions | simulation on 28,142 stars | MEASURED: 15/69/15% (leakage) vs 5.5/72/23% (legacy) | 2026-12-02 | LOG.md:258; calcs/dr4_t0_signal.py |
| Do Paper 1's full-sample fits hold under the newer companion transfer rule? | companions | EDR3 wide binaries | MEASURED: OUTSIDE; amplitude 0.521 -> 0.642; still ambiguous; correction 25 owed | 2026-12-02 | 12A; LOG.md:259; data/stage12a_kernel_read.txt |
| Did the forecast that pin costs would move under the new transfer rule hold? | companions | EDR3 wide binaries | FAILS: pin costs held (B5 fails 0.80); the amplitudes moved instead | 2026-12-02 | 12A; LOG.md:259; PREREG-P1-TRANSFER.md |
| Which open choices of the DR4 acceleration fit (excess noise residuals, noise correlation, data span, flags) does the counting rule need? | companions, astrometric quality | DR4 documentation | OPEN: six options (a)-(f) listed, no passage decides (a) | 2026-12-03 | LOG.md:262; calcs/dr4_t0_accel_sweep.py |
| Does the nine-dimensional geometric delivery criterion bind for single stars? | astrometric quality, companions | simulation single stars | MEASURED: does not bind; largest 0.31 mas against 100 | 2026-12-03 | check 11b; LOG.md:263 |
| Which transfer rule for companion leakage should Paper 1 use, and do its fit numbers change? | companions, separation | EDR3 wide binaries | CORRECTED: 0.64/+10.0 and 0.68/+8.7; classification ambiguous unchanged | 2026-12-03 | 12A, correction 25; LOG.md:264; data/corr25_gates.py |
| Do Paper 1 validation tests hold under the adopted leakage-curve transfer rule? | companions | EDR3 wide binaries | NOT RUN: validation tests ran under older rule only | 2026-12-03 | 12A; LOG.md:264 |
| Can DR4 count stellar companions with a known detection efficiency (Test 0)? | companions, astrometric quality | DR4 documentation | POWER-LIMITED: power-fail by plan's own line; no efficiency published | 2026-12-04 | amendment 9B; LOG.md:265; DR4.md 9B |
| Does the EDR3 read in current code, with noise grid extended to 8.4, give any letter? | companions, data quality | EDR3 wide binaries | MEASURED: no letter; largest clean-quartile inflation 3.36 | 2026-12-08 | LOG.md:268 |
| Are wide pairs faster than close pairs in DR4 proper motions (model-free ratio)? | separation, rotation speed | DR4 pairs 14,001 | MEASURED: 1.062 (1.039-1.094) against EDR3 1.086 | 2026-12-08 | LOG.md:271 |
| Do clean-strata fits on DR4 velocities prefer a nonzero low-acceleration amplitude? | companions, separation | DR4 pairs 14,070 | MEASURED: amplitude at most 0.20; LIMIT vetoed; no letter | 2026-12-08 | Test 3 descriptive; LOG.md:272 |
| Did the forecasts written before the first DR4 fit pass come true? | companions | DR4 pairs 14,070 | MEASURED: F2 missed, F3 hit, F4 in band | 2026-12-08 | LOG.md:272 |
| Does the large noise factor stand in for companions left out by a pinned low companion fraction? | companions, data quality | DR4 pairs 14,070 | FAILS: joint fit prefers fraction 0.10 in all 12 sets; three statements missed | 2026-12-09 | LOG.md:275; calcs/dr4_t3_read_fpm.py |
| Which separations drive the large noise factor, and can a companion fraction of 0.35 explain it? | companions, separation | DR4 pairs third quartile | FAILS: 0.35 predicts 46 fast close pairs, 13 observed; wide pairs drive gain | 2026-12-09 | LOG.md:277; calcs/dr4_t3_read_bins.py; data/dr4_t3_read_bins.txt |
| With the axis turn removed, do the DR4 descriptive fits still give the LIMIT line? | companions, separation | DR4 pairs 14,070 | MEASURED: LIMIT no longer holds; amplitudes 0.20, 0.00, 0.00 | 2026-12-09 | LOG.md:279; calcs/dr4_t3_rot_counts.py; data/dr4_t3_read_read_dy_rebuild_rot.txt |
| With the axis turn removed, do the co-reads and EDR3 co-read give any letter? | companions | DR4 and EDR3 pairs | MEASURED: amplitude up to 0.40; LIMIT fails; 11 of 15 statements hit | 2026-12-10 | LOG.md:283 |
| Are pairs with a non-single-star DR4 solution faster, and does excluding them remove the wide-pair excess? | companions, separation | DR4 pairs 14,070 | MEASURED: flagged 1.20-1.34 faster; unflagged ratio still 1.0406 | 2026-12-10 | LOG.md:284; calcs/dr4_t3_label_split.py; data/dr4_t3_label_split.txt |
| Does the share of pairs flagged as non-single rise with separation? | companions, separation | DR4 pairs 14,070 | FAILS: 0.105 at 0.2-2 kAU, 0.097 at 6-30 kAU | 2026-12-10 | LOG.md:284 |
| Do the registered full-sample DR4 fits (Section 7) change the descriptive read? | companions | DR4 pairs 14,070 | NOT RUN: present code lacks noise nodes above 3.0 | 2026-12-10 | LOG.md:286 |
| Do orbit-solution proper motions remove the excess speed of flagged pairs? | companions | DR4 pairs third pull | FAILS: no; gaia_source has no pm for acceleration solutions | 2026-12-11 | LOG.md:287; calcs/dr4_t3_pull_c.py; data/dr4_t3_clean.txt |
| Do wide binaries move faster than Newton predicts at low acceleration? | separation, companions, radial velocity | EDR3 wide binaries | MEASURED: boost 1.078 (1.052-1.103); gravity attribution suspended after companion fit | 2026-07-25 | 2C/2D/4Q/7J; PREDICTIONS.md:77; PREDICTIONS.md:88 |
| How complete is the companion flag and what is the true host multiplicity of wide pairs? | companions | EDR3 wide binaries | RETRACTED: absolute scale of C 0.410, f_host 0.42-0.57 retracted (correction #18) | 2026-07-25 | 7J/7J-y; PREDICTIONS.md:89; PREDICTIONS.md:111 |
| Does a multiplicity-marginalized fit still prefer the boost over Newton plus companions? | companions | EDR3 wide binaries | CORRECTED: COMPANION-WIN relabelled AMBIGUOUS after anchoring fix; anomaly-real to ~35 | 2026-07-25 | 7J/7J-y; PREDICTIONS.md:91; PREDICTIONS.md:114 |
| Does the earlier strong rejection of Newton in wide binaries survive realistic companion priors? | companions | EDR3 wide binaries | RETRACTED: fenced +99-110 Newtonian rejection dead at every defensible companion prior |  | 7J-y; PREDICTIONS.md:116 |
| Does the boost survive companion cuts so that companions cannot produce it? | companions, selection | EDR3 wide binaries | RETRACTED: 7I cut-survival immunity inference (correction #15), now undetermined (#18) |  | 7I/7J; PREDICTIONS.md:106 |
| Does a ladder of companion-cleaning cuts lower the wide-over-close velocity ratio? | companions, astrometric quality, selection | DR4 pairs (28,142 stars) | DO NOT REDO: no cut lowers it; three cuts raise it to 1.06 | 2026-12-11 | DIARY.md:276 |
| Do the orbit solutions' own proper motions slow the companion-flagged pairs down? | companions, astrometric quality | DR4 flagged pairs | DO NOT REDO: no; swapping in orbit-solution motions does not slow them | 2026-12-11 | DIARY.md:276 |
| Which companion fraction do the DR4 fits prefer, and does the noise factor stand in for companions? | companions, data quality | DR4 pairs 14,070, stored tables | DO NOT REDO: fraction 0.10 preferred in all 12 sets; table read, seconds | 2026-12-09 | DIARY.md:404; calcs/dr4_t3_read_fpm.py |
| Can a companion-counting rule (Test 0 census) move a credence cell before DR4? | companions, selection | DR4 documentation, EDR3 pairs | DO NOT REDO: stopped; Test 0 POWER-FAIL, census dropped (9B) | 2026-12-04 | 9B; DIARY.md:658 |
| What do the DR4 documentation pages and papers 216 and aa62345 say about companions? | companions, astrometric quality | DR4 documentation | DO NOT REDO: recorded as dated additions; keyword-search script behind 'no passage' | 2026-12-03 | DIARY.md:911 |
| Does any DR4 paper publish a companion rate for wide binaries? | companions | DR4 papers | DO NOT REDO: paper 299 prints 4.1% and a cross-match table | 2026-12-02 | DIARY.md:1048 |
| Do DR4 papers separate perspective acceleration from a companion's? | companions, astrometric quality | DR4 paper 226 | CORRECTED: paper 226 models the perspective term by construction (p. 5) | 2026-12-02 | DIARY.md:1024 |
| Can close wide pairs appear in the DR4 resolved-pair table as themselves? | companions, separation | EDR3 pairs, 18.8% under 4 arcsec | DO NOT REDO: yes; forgetting this inflates the host companion rate | 2026-12-02 | DIARY.md:1113 |
| Can the non_single_star flag be used to count companions? | companions | DR4 tables | DO NOT REDO: flag has documented gaps; count from the tables | 2026-12-02 | DIARY.md:1116 |
| Must a registered bar be written in the claim's own form (pooled vs per-stratum)? | selection | EDR3 wide binaries strata | DO NOT REDO: B1 per-stratum bar fired withdrawal while pooled claim strengthened | 2026-10-13 | FIX2223 B1; DIARY.md:1366 |
| Does the narrow-bin meter measure the noise factor (about 2) for wide pairs? | data quality, separation | EDR3 wide binaries | RETRACTED: answers ~2 for every truth (flat-prior mean); 9L/9P rows retracted | 2026-09-03 | 9L, 9P; DIARY.md:2007 |
| Does a calibrated contrast statistic (9L-b) give an instrument for the narrow bin? | data quality, separation | EDR3 wide binaries | POWER-LIMITED: B-POWER-DEAD; truth ladder moves 0.16, draws scatter 0.41 | 2026-09-03 | 9L-b; DIARY.md:1994 |
| Does the NSS 14k extension of the companion cross-match change the result? | companions | Gaia NSS 14k | NOT RUN: author-gated; embedding B is a 6R regression; 3T seam scan axis | 2026-08-20 | 6R, 3T; DIARY.md:2168 |
| Does the flat companion prior revive a boost in wide binaries as physics? | companions, a0 | EDR3 wide binaries | DO NOT REDO: no-companion world re-entering; 7J priced it | 2026-08-06 | 9O, 7J; DIARY.md:4249 |
| Do 9N variants (conversion-only contrast +0.703) change the dial? | companions, curve shape | EDR3 wide binaries | DO NOT REDO: different question, reported | 2026-08-06 | 9N; DIARY.md:4251 |
| Is the two-channel Q1 residual unexplained? | data quality | EDR3 wide binaries | DO NOT REDO: EXPLAINED by E2 + 9L; no new instrument | 2026-08-06 | 9L; DIARY.md:4283 |
| Should the pair noise factor fpm be capped at 1.5? | data quality | EDR3 wide binaries | RETRACTED: '~2 is physical' came from the 9L meter, retracted 09-03 | 2026-08-06 | 9K, 9L; DIARY.md:4287; DIARY.md:2007 |
| Is a degraded-injection test (D3) needed for the fpm amplitude? | data quality | EDR3 wide binaries | DO NOT REDO: demoted to optional; width-shape question stays DR4-facing | 2026-08-06 | D3; DIARY.md:4284 |
| Is the wide-binary signal a zero-inflated mixture? | companions | EDR3 wide binaries | DO NOT REDO: dead hypothesis (8U) | 2026-08-06 | 8U; DIARY.md:4321 |
| Is the 9E double-ratio immune to noise, as boost evidence? | data quality, separation | EDR3 wide binaries | CORRECTED: not noise-immune; sigma grows with s (round-13 E2) | 2026-08-06 | 9E; DIARY.md:4325 |
| Do Saad & Ting v2 and C3PO change Paper 1's companion treatment? | companions | literature | DO NOT REDO: primary reads logged in data/lit0814_p1_gates.py | 2026-10-18 | DIARY.md:4373; data/lit0814_p1_gates.py |
| Which companion-fraction-pinned table is operative for Paper 1? | companions | EDR3 wide binaries | DO NOT REDO: data/paper1_figs.txt gate G-F4 (bin-fix-fcomptrade) | 2026-10-18 | DIARY.md:4374; data/paper1_figs.txt |

## BINARY-GEOMETRY (12)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Does the missing perspective correction change the wide-binary anchor? | separation, distance | EDR3 wide binaries | CORRECTED: correction 5x too small to matter; anchor 1.078 (CI 1.052-1.103) |  | 4P/4Q; LOG.md:66 |
| Do velocity-only pipelines report a spurious amplitude that angle data veto? | eccentricity, separation | EDR3 wide binaries | MEASURED: phantom alpha ~0.5 in velocity-only pipelines, vetoed by angles |  | 7J-g; LOG.md:74 |
| Do wide perpendicular-velocity binaries exceed the Newtonian expectation (census, matched bins)? | separation, companions | EDR3 wide binaries s >= 6 kAU | CORRECTED: expects 4.2-4.3 vs 9 (P 0.027-0.033); overshoot unremarkable | 2026-10-30 | correction 24; LOG.md:252; stage11g |
| Do the band-cliff pair, the 11d curve and 8-series census legs stand? | separation | EDR3 wide binaries | RETRACTED: retracted or co-quoted after correction 24 | 2026-10-30 | correction 24, 11d; LOG.md:252 |
| Does the turn of east/north axes between two stars' sky positions inflate wide-pair velocity differences? | separation, radial velocity | EDR3 wide binaries | CORRECTED: anchor ratio 1.078 to 1.060; fast pairs 13 to 5 | 2026-12-09 | 4QB; LOG.md:278; calcs/stage4qb_rotation.py; data/stage4qb_rotation.txt |
| What share of pairs lack a catalogue radial velocity for the perspective correction? | radial velocity | EDR3 wide binaries | MEASURED: 16 to 29 percent; their correction is zero | 2026-12-09 | 4QB; LOG.md:278 |
| How much of the wide-pair velocity excess do the depth term and missing radial velocities explain? | separation, radial velocity, distance | EDR3 wide binaries | MEASURED: predicted 1.010 against 1.060 observed; about one point | 2026-12-09 | 4QC; LOG.md:280; calcs/stage4qc_geometry.py |
| Are pairs with larger systemic proper motion faster at fixed internal acceleration? | separation, distance | EDR3 wide binaries | MEASURED: 1.040 (0.999-1.082), close to injection prediction | 2026-12-09 | 4QC; LOG.md:280 |
| Does the DR4 wide-over-close velocity ratio drop once the axis turn is removed? | separation | DR4 pairs 14,070 | CORRECTED: 1.0521 to 1.0467; clean quartiles 1.0641 to 1.0600 | 2026-12-10 | LOG.md:283; calcs/dr4_t3_rot_ratio.py; data/dr4_t3_rot_ratio.txt |
| Do Paper 1's fit numbers change when the axis turn is removed from EDR3 velocities? | separation | EDR3 wide binaries | MEASURED: barely move (0.567/+10.80, 0.767/+10.09); predicted drop missed | 2026-12-10 | 4QD; LOG.md:285; calcs/stage4qd_edr3_refit.py |
| Does removing the axis turn between the two stars change the DR4 and EDR3 reads and Paper 1 fits? | separation, astrometric quality | DR4 pairs 14,070 and EDR3 pairs | DO NOT REDO: DR4 ratio fell half a point; EDR3 1.078 to 1.060; fits barely move | 2026-12-10 | 4QB, 4QD; DIARY.md:319 |
| Are wide-pair statistics computed from plain pmra2 - pmra1 trustworthy in old stages? | separation, astrometric quality | EDR3 wide binaries, 76 old scripts | DO NOT REDO: do not trust; the axis turn between stars was never removed | 2026-12-09 | 4QB; DIARY.md:349 |

## BINARY-ORBITS (38)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| What velocity boost do EDR3 wide binaries show over Newton? | separation, radial velocity | EDR3 wide binaries 14,071 | MEASURED: median boost 1.086 (CI 1.064-1.110); RUWE-stable |  | 2; LOG.md:48 |
| Are wide-binary velocity angles U-shaped (superthermal eccentricities), and is this new? | eccentricity | EDR3 wide binaries | MEASURED: U-shaped; confirms Hwang+22, not a discovery |  | 3L + 4G; LOG.md:54 |
| Is the broadening carried by circular orbits or a near-parabolic sub-population? | eccentricity | EDR3 wide binaries | MEASURED: circular vetoed; w_rad 0.20 near-parabolic carrier |  | 3M/3N; LOG.md:55 |
| Is there a ceiling on perpendicular velocities in wide binaries? | separation, eccentricity | EDR3 wide binaries | MEASURED: 11 pairs in Newton-forbidden band; cliff at boosted escape edge |  | 4J; LOG.md:60 |
| Can flyby perturbations explain the perpendicular-velocity ceiling residual? | separation, tides | EDR3 wide binaries | HOLDS: residual closes as model shape; boost untouched |  | 4M; LOG.md:63 |
| Is our perpendicular-velocity ceiling finding new? | separation | literature | CORRECTED: founding prior art found (correction 11) |  | 4O; LOG.md:65 |
| How much of the median excess does the landed cell produce in forward accounting? | separation | EDR3 wide binaries | MEASURED: about half (GRAY); census retires to (9,2) pair |  | 7K-a/b; LOG.md:78 |
| Does the width object survive freeing the eccentricity sector? | eccentricity, data quality | EDR3 wide binaries | HOLDS: width object survives, against expectation |  | 8G; LOG.md:89 |
| Can a level crossing at kappa = 1 be detected in wide binaries? | mechanism, separation | theory only | POWER-LIMITED: detectable and diagnostic regimes exclusive; registered downgraded as amplitude test | 2026-08-10 | 10N; ROUND 33; LOG.md:176-177 |
| Is the amplitude effect P10 registered as a detectable ambient-amplitude test? | eccentricity, separation | wide binaries | OPEN: registered downgraded; crossing threshold sigma_S about 0.005 | 2026-08-10 | P10; ROUND 33; LOG.md:177 |
| Do refreshing cloud tides with a memory amplitude survive wide-binary eccentricity data? | eccentricity, memory, tides | Hwang+22 Table 1 | FAILS: refreshing tides dead at e_a*kappa_c >= 1e-3..1e-2 for tau_c <= 1 Gyr | 2026-08-11 | 10O / P15; ROUND 34; LOG.md:179-180; calcs/round34_addendum.py |
| Does the eccentricity channel require frozen memory clouds? | eccentricity, memory, age | Hwang+22 Table 1 | UNDECIDED: conditional vote for frozen; needs tau_c >~ 2.5 Gyr | 2026-08-11 | 10O; ROUND 34; LOG.md:179-180 |
| Does the eccentricity step statistic detect erosion at Hwang-table grade? | eccentricity | Hwang+22 Table 1 | POWER-LIMITED: 35/200; band exclusion not quotable | 2026-08-11 | 10O; LOG.md:179 |
| Is the Galactic halving of eccentricity consistent with the phase-mixing map? | eccentricity, tides | Hwang+22 | MEASURED: +0.10 sigma, map 1.155 vs 1.17 +/- 0.15 (proxy) | 2026-08-11 | 10O; LOG.md:179 |
| Is the P10 amplitude channel alive after the e_a derivation? | eccentricity, mechanism | theory only | FAILS: 0.02 channel dead, 0.005 straddled (reanchor floor) | 2026-08-11 | 10Q; ROUND 36; LOG.md:183-184 |
| Is the Paper 4 orbital prediction P4 feasible with Gaia DR4? | separation, astrometric quality | Gaia DR4 forecast | NOT RUN: P4 ruled not Gaia-feasible with arithmetic | 2026-08-12 | DR4.md v2; LOG.md:190 |
| Does the fixed-step orbit integrator keep high-eccentricity binaries bound? | eccentricity | simulation | CORRECTED: e=0.98 orbits 99.9% spuriously unbound; adaptive substepping fixes it | 2026-10-13 | correction 23; LOG.md:248; calcs/reviewgrok_battery3.py |
| How sensitive is the two-epoch likelihood to epoch shift and noise correlation choices? | companions, data quality | EDR3 wide binaries | MEASURED: epoch shift 23-26 lnL, noise correlation 8-12, versus 17-18 | 2026-12-07 | LOG.md:266; data/dr4_t3_sens.txt |
| Is one common epoch shift of 1.43 yr between EDR3 and DR4 adequate for every companion? | companions, data quality | EDR3 stars, scanning law | HOLDS: per-star spread moves correlation 6% of step, about 0.1 lnL | 2026-12-07 | LOG.md:267; calcs/dr4_t3_dtstar.py; calcs/dr4_t3_dtspread.py |
| Do straight-line fits to Kepler orbits, including eccentric ones, match the model's wobble amplitudes and correlation? | eccentricity, companions | simulation | HOLDS: circular within 0.3%; eccentric lower amplitudes 11-23%, correlation stable | 2026-12-07 | gate E1; LOG.md:267; calcs/dr4_t3_ecc_check.py |
| Do DR4 fit amplitudes change with zero epoch shift between EDR3 and DR4? | companions | DR4 pairs 14,070 | HOLDS: amplitudes unchanged; LIMIT line holds | 2026-12-10 | co-read DT=0; LOG.md:282 |
| Do DR4 fits change with the longer data span T = 5.49 yr? | data quality | DR4 pairs 14,070 | MEASURED: two nodes move by exactly 0.10; LIMIT holds | 2026-12-10 | co-read T; LOG.md:282 |
| Are there wide pairs moving faster than the Newtonian velocity ceiling allows? | radial velocity, separation, companions | EDR3 wide binaries | MEASURED: 11 pairs in forbidden band, leakage null P 3.8e-9; attribution suspended pending 7K-b | 2026-07-25 | 4J/4M; PREDICTIONS.md:79; PREDICTIONS.md:99 |
| Does the radial-orbit excess in wide binaries match the published superthermal eccentricity law? | eccentricity | EDR3 wide binaries + Hwang+22 | HOLDS: w_rad 0.20 matches 20-22% at e > 0.9 |  | 3N/4G; PREDICTIONS.md:83 |
| Do eccentricity-resolved binaries separate modified inertia from modified gravity? | eccentricity, external field | DR4 wide binaries | NOT RUN: awaits DR4 eccentricity-resolved fits |  | 4L/6Y; PREDICTIONS.md:478 |
| Does a fluctuating ambient amplitude modify the wide-binary transition-window boost? | separation, external field | DR4 wide binaries | NOT RUN: sigma 0.02 channel dead at derived amplitude; needs sigma about 0.005 | 2026-08-11 | 10N/10Q; PREDICTIONS.md:505; PREDICTIONS.md:548 |
| Is wide-binary superthermality primordial and frozen rather than pumped? | eccentricity, separation | DR4 wide binaries | NOT RUN: DR4-era; no-pump covered by theorem at primary grade | 2026-08-11 | PREDICTIONS.md:700; PREDICTIONS.md:731 |
| Does survival of superthermal eccentricities bound a fluctuating ambient tide? | eccentricity, separation, age | Hwang+22 tables | MEASURED: refreshing clouds excluded e_a k >= 1e-3..1e-2 for tau <= 1.1..0.1 Gyr | 2026-08-11 | 10O; PREDICTIONS.md:747 |
| Can a step in eccentricity excess be detected from published Hwang tables? | eccentricity | Hwang+22 tables | POWER-LIMITED: step recovered 35/200; band exclusion not quotable | 2026-08-11 | 10O; PREDICTIONS.md:766 |
| Is the widest-bin eccentricity consistent with Galactic tide halving? | eccentricity, tides | Hwang+22 tables | HOLDS: map 1.155 vs widest bin 1.17 +- 0.15 (+0.10 sigma) | 2026-08-11 | 10O; PREDICTIONS.md:765 |
| Could orbit-shape mix hide a full-strength effect in wide pairs? | eccentricity | hand estimate | OPEN: hand estimate only, mix moves medians a few percent | 2026-12-11 | PAPER4-SEED.md:510 |
| Do fits on DR4 velocities show a boost amplitude in wide binaries (first pass)? | separation, a0 | DR4 pairs 14,070 | DO NOT REDO: amplitude 0 to 0.2 in all 108 configs; LIMIT 352 of 2,000 | 2026-12-08 | DIARY.md:463 |
| Is the model-free wide-over-close velocity ratio still above 1 in DR4 proper motions? | separation, radial velocity | DR4 pairs 14,070 (pull B) | DO NOT REDO: 1.062 (1.039-1.094) against EDR3 1.086; 1.078 without duplicates | 2026-12-08 | DIARY.md:494 |
| Does the EDR3 read on the extended noise grid name a letter? | data quality | EDR3 wide binaries | DO NOT REDO: no letter; inflation at most 3.36 against 5.0 | 2026-12-08 | DIARY.md:610 |
| Can the two-epoch model's epoch shift be bracketed by setting DT = 0? | radial velocity, eccentricity | simulation | DO NOT REDO: the DT = 0 bracket is wrong by construction | 2026-12-07 | DIARY.md:643 |
| Does the single epoch shift distort the two-epoch model (star spread, eccentric orbits)? | eccentricity, age | fitted Kepler orbits, simulation | DO NOT REDO: spread 0.38 yr worth 0.1 units; eccentricity under 2% | 2026-12-07 | DIARY.md:641 |
| Does an ambient l=2 cloud make wide binaries superthermal (wing cells, short timescales)? | eccentricity, separation | wide binaries, Hwang Table 1 | DO NOT REDO: wing cells SETTLED 1.709/-0.905; tau <= 1 Gyr excluded robustly | 2026-08-11 | 10O; DIARY.md:2527 |
| Does an in-window step statistic detect the superthermality step? | eccentricity | Hwang Table 1 | POWER-LIMITED: power-dead on Hwang Table 1 | 2026-08-11 | 10O; DIARY.md:2531 |

## CLUSTERS (12)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Does a crowd multiplier on a0 fit fully decomposed X-COP clusters? | a0, density | X-COP 7 clusters | MEASURED: M = 3.43 +/- 0.07, systematic 3.3-4.1; g_eff 1.23e-9 | 2026-08-11 | 10P / P13; ROUND 35; LOG.md:181-182 |
| Does the crowd shape beat a uniform extra-mass factor in clusters? | a0, density, curve shape | X-COP 7 clusters | UNDECIDED: gray, sign flips with radial thinning; extra mass ~4.6x baryons | 2026-08-11 | 10P; ROUND 35; LOG.md:181-182 |
| Does a shifted-scale form or a two-transition form fit clusters better than the crowd shape? | curve shape, a0 | X-COP 7 clusters | MEASURED: shifted-scale beats crowd by ~8 BIC; two-transition beats all one-scale | 2026-08-11 | 10P; LOG.md:181 |
| Could far clusters remember the stronger pull at their pericentre? | memory, host distance | outer clusters, orbit table | FAILS: five clusters never within 30 kpc show -0.125 +- 0.021 | 2026-12-11 | seed check pericentre; LOG.md:289 |
| Do galaxy clusters follow a multimode (crowd) shape at the galaxy temperature? | curve shape, a0 | X-COP 7 clusters | UNDECIDED: crowd M 3.43 +- 0.07; window vs extra-mass contest gray | 2026-08-11 | 10P; PREDICTIONS.md:626 |
| How much extra mass do clusters need beyond the galaxy function? | mass-to-light | X-COP 7 clusters | MEASURED: nearly uniform extra-mass factor 4.2-5.2 (about 4.6x baryons) | 2026-08-11 | 10P; PREDICTIONS.md:643 |
| In the reachable cluster window, does a shifted-scale law beat the same-temperature crowd? | curve shape, a0 | X-COP 7 clusters | MEASURED: shifted-scale wins by dBIC 7.9 +- 1.3; data show two transitions | 2026-08-11 | 10P; PREDICTIONS.md:648 |
| Does the least dense cluster AM 4 show the effect? | density | Baumgardt globular clusters | MEASURED: f 1.02 +- 0.44 (1D), 0.51 +- 0.22; decides nothing | 2026-12-11 | PAPER4-SEED.md:739 |
| Do published far globular clusters show MOND-like boosts? | host distance | Pal 14, Pal 4, NGC 2419, Crater literature | MEASURED: published single-object studies lean Newtonian | 2026-12-11 | PAPER4-SEED.md:660 |
| Does point-level BIC on X-COP decide the CROWD-vs-B contest? | curve shape | X-COP galaxy clusters | DO NOT REDO: SPENT; N_R-degenerate at any thinning | 2026-08-11 | 10P; DIARY.md:2461 |
| Is the inner LIN02 profile (0.02 R500) usable? | curve shape | X-COP galaxy clusters | DO NOT REDO: numerically invalid as coded | 2026-08-11 | 10P; DIARY.md:2465 |
| Which H0 convention do the X-COP mass columns use? | distance, expansion rate | X-COP galaxy clusters | MEASURED: Ettori convention H0 = 70; seam under 0.02 dex | 2026-08-11 | 10P; DIARY.md:2466 |

## DWARFS (10)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Can a population instrument for the memory prediction P11 be built from public data? | memory, environment | Local Group dwarfs | POWER-LIMITED: data-blocked at public grade; N=6 Local Group pilot is the fallback | 2026-08-11 | P11 scout; LOG.md:185 |
| Is the idea of dwarfs that deviate from the relation (the dissident dwarfs) new in the literature? | luminosity, environment | literature | HOLDS: dwarf novelty holds in scout round | 2026-09-20 | PROPOSALS DAY; LOG.md:217 |
| Do tidal dwarf galaxies show missing mass? | tides | literature abstracts | UNDECIDED: mixed; newer analysis finds no missing mass | 2026-12-11 | seed check; LOG.md:288 |
| Do tidal dwarf galaxies need mass beyond their baryons? | mass-to-light, memory | tidal dwarf literature | MEASURED: mixed; Lelli 2015 finds masses consistent with baryons | 2026-12-11 | PAPER4-SEED.md:673 |
| Could an ordinary dark substance explain why galaxies show the effect and star pairs do not? | mass-to-light | none yet | NOT RUN: not touched by the cluster/dwarf tables | 2026-12-11 | PAPER4-SEED.md:509; PAPER4-SEED.md:692 |
| Does formation history (a cloud grown over Gyr, reset by jolts) decide the effect? | age, memory | none yet | NOT RUN: not touched; later tidal-dwarf study leans against | 2026-12-11 | PAPER4-SEED.md:507; PAPER4-SEED.md:693 |
| Where do gas-poor ellipticals and tidal dwarfs sit against the galaxy relation (frozen occupation)? | gas, memory | literature (needed) | NOT RUN: needs literature read at source | 2026-12-11 | PAPER4-SEED.md:873 |
| Is an added mass locked at the last dissipation, followed by baryon loss, behind the dwarf excess? | gas, memory | none yet | NOT RUN: outside reader's idea only | 2026-12-11 | PAPER4-SEED.md:956 |
| Do tidal dwarf rotation curves split a carried origin of the excess from an acquired one? | memory | tidal dwarf rotation curves | NOT RUN: named as deciding data, not done | 2026-12-11 | PAPER4-SEED.md:958 |
| At equal luminosity, do dwarfs with closer pericentres need more? | tides, host distance, luminosity | Milky Way dwarfs with orbits (Pace et al. 2022), first half, 16 | MEASURED: no trend, -0.01 to +0.27; 16 objects cannot exclude one | 2026-12-12 | OBJECT-TABLE.md; data/object_table.txt looks 157 to 168 |

## SOLAR-SYSTEM (12)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Can a different interpolating function escape the Saturn quadrupole constraint? | external field, curve shape | Solar System | FAILS: quadrupole amplitude-locked, no interpolating-function escape |  | 5I-5M; LOG.md:24 |
| Does the mixing dial beta affect the Saturn constraint? | curve shape, external field | Solar System | MEASURED: Saturn veto is beta-blind |  | 5Q-5T; LOG.md:26 |
| Can a scalar external-field escape solve the Saturn constraint? | external field | Solar System and data | FAILS: excluded by data; first EFE composition measurement; Saturn sharpened not solved |  | 6W; LOG.md:38 |
| Does the trajectory formulation pass Saturn, and does the binary tie survive? | external field | Solar System and EDR3 wide binaries | HOLDS: 451 orders below Cassini; binary tie restored; 7G gap was discretization |  | 7G/7H; LOG.md:44 |
| Does the Sun's external-field quadrupole stay within the Cassini bound under binary-calibrated laws? | external field | Solar System | FAILS: both families exceed Cassini about 4.3x; escapes: modified inertia or screening |  | 4K; LOG.md:61 |
| Does the Oort-cloud profile of the external-field effect leave a detectable signature (P14 leg 1)? | external field, separation | simulation | FAILS: P14 adverse; statistic powerless, escape needs R_sc >~ 5e4 au vs 4e3 | 2026-08-12 | 10R; ROUND 39; LOG.md:186 |
| Is the Oort-profile shift threat compensated in the model? | external field | simulation | OPEN: deferred threat 0.84-5.88xW; compensation about 45x short | 2026-08-12 | 10R; ROUND 39; LOG.md:186 |
| How strongly does the Park 2026 Cassini rescale constrain the external-field effect? | external field, a0 | Cassini | MEASURED: rescale x1.731; 6.5x/7.5x; band 6.9-10.0x | 2026-08-14 | LIT-P2; LOG.md:192 |
| Is the screening steep enough to pass the Cassini solar-system bound? | curve shape, external field | Cassini bound + RAR fit | HOLDS: p > 0.234 required, measured 16th percentile 0.462 |  | 3; PREDICTIONS.md:85 |
| Does the measured function keep the Oort-cloud comet 1/a spike intact? | external field | Oort comets (V-N-T 2024) | POWER-LIMITED: profile statistic powerless; prior now adverse; full pipeline needed | 2026-08-11 | 10R; PREDICTIONS.md:670 |
| Can another profile-grade Oort-cloud statistic test the P14 prediction? | external field, tides | Oort cloud models | DO NOT REDO: SPENT; only a full 4.5-Gyr V-N-T pipeline decides | 2026-08-11 | 10R; DIARY.md:2299 |
| What are the mu-contrast table and matched-sky ambient values for P14? | external field | Oort cloud models | DO NOT REDO: banked (1.318/1.271); reuse, do not recompute | 2026-08-11 | 10R; DIARY.md:2303 |

## MECHANISM-THEORY (82)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Is the identity RAR nu = 1 + n_BE(x) a new result? | curve shape | theory only | RETRACTED: priority; already published by Cadoni and Tuveri 2019 |  | BE identity; LOG.md:12 |
| Is the simple interpolating function the exact classical self-consistent thermal bath? | curve shape | theory only | HOLDS: simple-nu is the classical bath; BE quantum; 1/4 boot cell disfavored |  | 4F; LOG.md:16 |
| Can lab analogs realize the bath, and does the leg-count claim hold? | curve shape | theory only | FAILS: rate-based realizations die; leg-count claim deflated to a lean (correction 13) |  | 6K/6L; LOG.md:31 |
| Can a laboratory bath (structured or Lindblad) measure the effect? | curve shape | theory only | FAILS: lab leg closed; buildable fridge measures zero; conditional cut to ~8% |  | 6M/6N; LOG.md:32 |
| Can the ambient gate be derived from KMS detailed balance? | external field | theory only | HOLDS: gate derived; untied contest tolerates tied form |  | 6U/6V; LOG.md:36 |
| Is the lending probability the KMS ratio in a constructive model? | curve shape | theory only | HOLDS: toy grade |  | 6X; LOG.md:37 |
| Does the Einstein fluctuation test exclude a shot-noise bath or decide quantum vs classical? | curve shape | SPARC galaxies | FAILS: shot bath excluded; quantum vs classical blocked by x~1 bump |  | 7A; LOG.md:40 |
| Is the vacuum +1 term load-bearing? | curve shape | SPARC galaxies | HOLDS: classical share dies by +556 |  | 7D/7E; LOG.md:42 |
| Can modified inertia without an external-field effect fit our data as well as modified gravity? | external field | SPARC and EDR3 wide binaries | FAILS: no-EFE modified inertia dead; EFE-respecting MI ties MG |  | 4L; LOG.md:62 |
| Are bound orbits frozen relative to the expansion (SdS stability), so rate analogs must fail? | expansion rate, horizon | theory only | HOLDS: derived; any bound orbit Omega/H > 1.449; rate-analog failures retrodicted |  | 9Q, ROUND 16; LOG.md:138 |
| Is the ambient sector a single collective mode (M=1)? | horizon | theory only | CORRECTED: regime numbers derivation-grade; M=1 label downgraded to consistency condition |  | 9Q, ROUND 16; LOG.md:138 |
| Can the half-ceiling (why exactly 1/2) be upgraded to derived? | curve shape | theory only | OPEN: upgrade did not fire; resonance un-established; question O5 named |  | 9Q, ROUND 16; LOG.md:138 |
| How far off resonance can the exchange be, given the measured galaxy tail? | curve shape | SPARC galaxies archived reads | MEASURED: r >= 0.315, detuning <= 0.77; later demoted point-conditional (9U) |  | 9S; LOG.md:139 |
| Is the detuning phase resolvable within a Hubble time, and does it explain the 1/2? | expansion rate, horizon | theory only | HOLDS: detuning closure only, phase <= 0.16 rad; averaging open; mech 8 to 12 |  | 9T, ROUND 17; LOG.md:142 |
| Does a many-mode ambient sector reduce exactly to one collective mode? | horizon | theory only | HOLDS: bright-mode theorem; M=1 forced; mech 12 to 15 (defensive theorem) |  | 9W, ROUND 18; LOG.md:145 |
| Is the next coefficient c4 target hindered by multimode effects? | curve shape | theory only | HOLDS: c4 0.002536 not hindered; budget rule ill-posed; MULTIMODE-SOFT retired |  | 9W, ROUND 18; LOG.md:145 |
| Is the soft leak of occupied modes into the gate closed (locality)? | horizon | theory only | RETRACTED: 9X X-CLOSED broken by review; X-OPEN; tail VIRTUAL retracted |  | 9X, ROUND 19; LOG.md:146 |
| Can a state meter tell thermal from squeezed ambient states? | horizon | theory only | CORRECTED: renamed non-thermality meter; downgraded Y-DIAL conditional |  | 9Y, ROUND 19; LOG.md:146 |
| Does an ungapped de Sitter horizon leak diverge, so a gap is required? | horizon | theory only | UNDECIDED: Z-AMBIG; gap necessity banked, sufficiency not shown |  | 9Z, ROUND 20; LOG.md:148 |
| Does the de Sitter vacuum shift stay inside the c1 band across x? | curve shape, horizon | theory only | UNDECIDED: DIFF-CLOSED downgraded to DIFF-GRAY; margin order-unity on unpinned axes |  | 9Z-b, ROUND 21; LOG.md:149 |
| Can the radiative continuum supply the measured exchange normalization D? | horizon | theory only | FAILS: under-supplies by 34-44 orders; D displaced not discharged (N-GRAY) |  | 10A, ROUND 22; LOG.md:151 |
| Does the l-general radial problem follow a closed-form E-ladder? | horizon | theory only | MEASURED: E_l = Prod(1+k^2/w^2), l=4 predicted and locked 7e-12 |  | 10A, ROUND 22; LOG.md:151 |
| Can any real-exchange carrier (matter or l=0 constraint) supply the O(H) coupling? | horizon | theory only | FAILS: no real-exchange channel anywhere; carrier must be dispersive (V-DISPERSIVE-PERMITTED) |  | 10B, ROUND 23; LOG.md:152 |
| Does a dispersive coupling transmit the BE form nu = 1 + kappa n_BE, and the measured gate? | curve shape | theory only | HOLDS: linearity transmitted; dispersive arm anti-lending, gate needs real exchange |  | 10C, ROUND 24; LOG.md:153 |
| Is the l=2 near-field coupling to the local cloud strong enough to carry the exchange? | horizon | theory only | UNDECIDED: V-GRAY upheld, no strike; verdict band mis-specified; ceiling identity retracted |  | 10E, ROUND 25; LOG.md:155; LOG.md:157 |
| Is the cloud's l=2 exchange amplitude and the exchange requirement compatible with the closure? | horizon | theory only | HOLDS: G-CLOSED 6/6; strike does not fire; dynamic route short 1.3-2.9 orders |  | 10F; LOG.md:158 |
| Did the bath-mechanism derivation close the lending law from first principles? | mechanism, memory, entropy | theory only | RETRACTED: closure inverted to open; its gate had null power; credence held 15 | 2026-08-09 | ROUND 26 / 10F; LOG.md:159; stage10f_addendum.py |
| Does an equal-temperature dissipator reproduce the lending law as its steady state? | mechanism, entropy | theory only | FAILS: steady state is Gibbs (0.0753/0.1846) at every rate, never the lending law | 2026-08-09 | ROUND 26 / 10F; LOG.md:159; stage10f_addendum.py |
| Can collective amplification over many participants lift the coupling to saturation? | mechanism, a0 | theory only | FAILS: sum-rule ceiling is participant-number free; shortfall 9.4x (6.7x/9.2x at own budget) | 2026-08-09 | 10G; ROUND 27; LOG.md:160-161; stage10g_addendum.py |
| Can non-saturated real exchange imprint the exponential gate on the dressing? | mechanism, memory | simulation | FAILS: reaches 0.07-1.5% of saturation with raw-n structure | 2026-08-09 | 10G; LOG.md:160; stage10g_addendum.py |
| Is the real-exchange leg of the bath mechanism struck while the dispersive leg survives? | mechanism | theory only | HOLDS: strike affirmed, mechanism credence 15 to 8; dispersive leg and RAR fit survive | 2026-08-09 | ROUND 27; LOG.md:161; stage10g_addendum.py |
| Can dephasing-assisted equilibration rescue the exchange gate? | mechanism, entropy | simulation | FAILS: gate only at theta >= pi at every dephasing rate; ceiling angles 0.002-0.015 | 2026-08-09 | ROUND 27; LOG.md:161; stage10g_addendum.py |
| Could strong anharmonicity reopen the struck mechanism? | mechanism | theory only | OPEN: only reopener, adverse prior, needs RMS distortion above about 950% | 2026-08-09 | O5-ANHARM; ROUND 27; LOG.md:161 |
| Can the coupling kappa be derived or bounded at the deep limit from the spectrum? | a0, mechanism | theory only | UNDECIDED: kappa = 1 is two-rung degeneracy; bound kappa <= 1 only conditional | 2026-08-09 | 10J; ROUND 30; LOG.md:168-169 |
| Do the spectral bound and the temperature lock pick the same world? | a0, mechanism | theory only | RETRACTED: bound is truncation-arbitrary; three rungs give kappa <= 2/3, excluding 0.925 | 2026-08-09 | 10J; ROUND 30; LOG.md:169; calcs/round30_addendum.py |
| Does a self-consistent occupation feedback bound the coupling kappa? | mechanism, a0 | theory only | FAILS: no fixed point at sky occupations; kappa_max 0.015-0.14; no bound exists | 2026-08-09 | 10L; ROUND 31; LOG.md:171-172; calcs/round31_addendum.py |
| Is the tension between the lock and the c1 meter robust to the meter convention? | a0, mechanism | theory only | HOLDS: convention-robust in bare convention; vanishes renormalized, so bare-convention physical | 2026-08-09 | 10L; ROUND 31; LOG.md:171-172 |
| Does a coupled-amplitude Hartree solution show a feature at kappa = 1? | mechanism | theory only | FAILS: no kappa=1 feature; edges O(x), fold conservation-frozen; door closed negative | 2026-08-10 | 10M; LOG.md:175 |
| Are the Paper 4 seed predictions (memory, streams, cluster shape, Oort spike, eccentricity) registered before testing? | memory, eccentricity, tides | theory only | NOT RUN: P11-P16 registered pre-test, no data touched | 2026-08-11 | PAPER4-SEED; LOG.md:178 |
| Can the amplitude e_a be derived from the measured static compliance? | mechanism, memory | theory only | MEASURED: e_a 0.234 [0.16, 0.39] (matched 0.268); under both earlier ceilings | 2026-08-11 | 10Q; ROUND 36; LOG.md:183-184 |
| Was the closure factor of the mechanism paper computed in consistent units? | mechanism | theory only | CORRECTED: x29 mixed conventions, now about 40 same-units; strike untouched (trap 25) | 2026-08-11 | ROUND 37; LOG.md:185 |
| Does Luo's pre-thermal work contest our occupation content? | mechanism, entropy | literature | HOLDS: occupation content uncontested | 2026-08-14 | LIT-P3; LOG.md:194 |
| Does the Unruh temperature have the wrong sign for the mechanism? | horizon, mechanism | theory only | HOLDS: objection already closed at 6R; geodesic Unruh temperature zero | 2026-08-20 | 6R; GROK ROUND; LOG.md:197 |
| Does the gate's local factor need the vacuum (+1, spontaneous emission) share? | curve shape, entropy | SPARC galaxy ladder | HOLDS: classical-pull replacement rejected at +556.5; binary leg not applicable |  | 7D; PREDICTIONS.md:86 |
| What is the exchange prefactor r measured directly from per-galaxy gates? | curve shape | SPARC | POWER-LIMITED: r 0.3365 +- 0.1869; r = 0 disfavored only +1.8 sigma | 2026-08-07 | 9V; PREDICTIONS.md:276 |
| Under the dispersive reading, is the void tail exactly 3/4 with no swing dependence? | curve shape, isolation | theory only | NOT RUN: kill registered, needs void/DR4-era r measurement | 2026-08-08 | 10B; PREDICTIONS.md:248 |
| Does the void kill band depend on the quantum state of the soft sector? | curve shape | theory only | HOLDS: squeezed and thermal ambients converge at void asymptote (0.9678 vs 0.9675) | 2026-08-08 | 9Y; PREDICTIONS.md:262 |
| Does super-thermal ambient statistics raise the binary tail index? | curve shape | theory only | NOT RUN: dial registered conditional; today's bound vacuous at 2 sigma | 2026-08-08 | 9Y; PREDICTIONS.md:267 |
| What is the ambient fluctuation amplitude e_a for binaries? | external field | theory only | MEASURED: e_a 0.234, envelope 0.159-0.388 (derived; matched solve 0.268) | 2026-08-11 | 10Q; PREDICTIONS.md:548 |
| Do extreme-mass-ratio inspirals chirp across the occupation transition? | horizon | LISA EMRIs | NOT RUN: not registered, missing D-normalization |  | PREDICTIONS.md:787; TODO.md:1541 |
| Does an object carving its own cavity from the expanding flow keep what it formed with? | horizon, memory, isolation | none yet | NOT RUN: outside reader's idea; source of the gas lead | 2026-12-12 | PAPER4-SEED.md:1312 |
| Is there a healing length near 50 pc, or a cavity closed against the host field? | separation, external field | none yet | NOT RUN: outside reader's idea only | 2026-12-11 | PAPER4-SEED.md:947 |
| Does the mode count differ between rotating and non-rotating systems? | curve shape | none yet | NOT RUN: outside reader's idea only | 2026-12-11 | PAPER4-SEED.md:949 |
| Can the horizon side derive the gate via real exchange (collective amplification)? | horizon | theory only | FAILS: strike fired, needs e_a 6.7-9.2 > 1; real-exchange leg struck | 2026-08-09 | 10G; TODO.md:1336 |
| Is the soft leak closed and the tail virtual? | horizon | theory only | RETRACTED: 'tail virtual' retracted; response linear in n at soft detunings | 2026-08-08 | 9X; TODO.md:1164 |
| Is the radiative free-graviton continuum the D-carrier? | horizon | theory only | FAILS: excluded by 34-44 orders | 2026-08-08 | 10A; TODO.md:1200 |
| Can real-exchange carriers supply the coupling? | horizon | theory only | FAILS: excluded everywhere (C1-C7); any carrier must be dispersive | 2026-08-08 | 10B; TODO.md:1219 |
| Does one coupling constant kappa fit deep and transition regimes together? | curve shape | SPARC | FAILS: one kappa rejected (+21.7 plain, +14.4 vertical); direction unresolved | 2026-08-09 | 10D; TODO.md:1262 |
| Does an equilibrium requirement map close the geometry leg (R-EQ escape)? | horizon | theory only | RETRACTED: G-CLOSED retracted to G-OPEN; map was null-power | 2026-08-09 | 10F; TODO.md:1310 |
| Does the coupled Hartree amplitude family reach kappa = 1? | curve shape | theory only | FAILS: closes negative at exact grade (M-FROZEN) | 2026-08-10 | 10M; TODO.md:1292 |
| Is the fourth ladder rung (c4 sign) fit-able in-catalog? | curve shape | SPARC | NOT RUN: target cleaned c4 0.002536; deep arm too thin, note not fit |  | 9W; TODO.md:1410 |
| Is the one-dimensional external-field formula adequate for the cluster test? | external field | theory only | DO NOT REDO: limit differs from full solution; second form added by dated note | 2026-12-11 | DIARY.md:237 |
| Is the cloud-free reconstruction consistent across galaxy and binary legs (consistency row 4.1)? | curve shape, horizon | ledger rows | DO NOT REDO: CLOSED as U-MISS from ledger rows; future carriers inherit it | 2026-08-21 | 4.1; DIARY.md:2146 |
| Does the wrong-sign Unruh gate need a new run (outside reviewer's G0)? | horizon | theory only | DO NOT REDO: it is 6R, on disk since 2026-07-24; pointers, not reruns | 2026-08-20 | 6R; DIARY.md:2162 |
| What are the amplitude-row values of the round-36 addendum? | horizon | theory only | DO NOT REDO: archived (0.268/0.662); do not re-derive | 2026-08-11 | R36; DIARY.md:2346; data/round36_addendum.txt |
| Can the in-catalog amplitude e_a be derived further or the FD chain rebuilt? | horizon | theory only | DO NOT REDO: amplitude arc CLOSED; L1 virial O(1) residual seam named | 2026-08-11 | 10Q; DIARY.md:2409 |
| Is the mixed-vs-matched pairing gap (0.234 vs 0.268) a bug? | horizon | theory only | DO NOT REDO: disclosed and adopted, not a bug | 2026-08-11 | 10Q; DIARY.md:2410 |
| Can another regulator or bound instrument close the kappa = 1 seam? | horizon | theory only | DO NOT REDO: 10L and 10M closed occupation and coherent-amplitude families exactly | 2026-08-10 | 10L, 10M; DIARY.md:2778 |
| Is the crossing meter diagnostic at detectable amplitude? | horizon, separation | theory only | MEASURED: kappa-plateau; detectable and diagnostic regimes mutually exclusive | 2026-08-10 | 10N, R33; DIARY.md:2790 |
| Do more toy 2x2 scans help decide P10? | horizon | theory only | DO NOT REDO: add nothing; the amplitude e_a is the object | 2026-08-10 | 10N; DIARY.md:2803 |
| Is kappa = 1.50 the split-fit value? | horizon | SPARC fits | CORRECTED: 1.503 is the forced single-kappa fit F1, not split F4 | 2026-08-10 | DIARY.md:2849 |
| Does the 10D kappa decomposition (running direction) survive a change of likelihood? | curve shape | SPARC | RETRACTED: running direction reverses between treatments (R25-C1) | 2026-08-10 | 10D; DIARY.md:2856 |
| Is the reviewer's epicyclic term with Lambda correct? | horizon | theory only | DO NOT REDO: verified in sympy; GM/r^3 - (4/3)Lambda c^2 + 5Lambda GM/r | 2026-08-10 | DIARY.md:2861 |
| Can occupation feedback (softening fixed points, truncated Gibbs caps) bound kappa? | horizon | theory only | DO NOT REDO: family CLOSED; caps nu <= 1.93 against 19 demanded | 2026-08-10 | 10L; DIARY.md:2910 |
| Is the lock-versus-c1 kappa tension a convention artefact? | horizon, curve shape | archived kappa meters | DO NOT REDO: tension physical; renormalized convention kappa-blind; never re-litigate | 2026-08-10 | DIARY.md:2922 |
| Do the spectral bound and the temperature lock pick the same world? | horizon | theory only | RETRACTED: two-rung bound rung-count-arbitrary (three rungs exclude 0.925) | 2026-08-09 | 10J; DIARY.md:2993 |
| Does the ambient axis matter at the fiducial point g = H? | horizon, external field | theory only | DO NOT REDO: proven moot; identical fit for every x_amb | 2026-08-08 | 9Z-b; DIARY.md:3671 |
| Is the 9S bound r >= 0.315 sharp? | curve shape, horizon | SPARC | CORRECTED: point-conditional; r > 0 at about 2 sigma lean | 2026-08-08 | 9S; DIARY.md:3905 |
| Do frozen-bath variance signatures appear? | horizon | simulation | DO NOT REDO: dead hypothesis (6O/6P) | 2026-08-06 | 6O, 6P; DIARY.md:4324 |
| Does a scalar external-field-effect recipe work? | external field | simulation | DO NOT REDO: dead hypothesis (6W) | 2026-08-06 | 6W; DIARY.md:4324 |
| Does modified inertia without an external-field effect fit? | external field | simulation | DO NOT REDO: dead hypothesis (4L) | 2026-08-06 | 4L; DIARY.md:4325 |
| Do rate-based grammar realizations of the mechanism work? | horizon | simulation | DO NOT REDO: dead hypotheses (6K/6M/6N) | 2026-08-06 | 6K, 6M, 6N; DIARY.md:4325 |

## COSMOLOGY (10)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Does a LambdaCDM attractor reproduce the RAR zero-point? | a0 | theory only | FAILS: does not print the zero-point digit (off-family) |  | 8B; LOG.md:85 |
| Is the orbital stability bound Omega/H > 1.449 consistent with the referee's sqrt(3)? | horizon, expansion rate | theory only | HOLDS: one theorem in two unit conventions; sqrt(3 Omega_L) H0 = 1.449 H0 | 2026-08-09 | ROUND 28 / 9Q; LOG.md:164; calcs/round28_addendum.py |
| Can the dipole test separate a bulk-flow imprint from an a0 anisotropy? | distance, a0 | SPARC 78 galaxies, simulation | POWER-LIMITED: zero ROC separation; filter power-dead below false-alarm rate | 2026-09-28 | 10Z, Round 53; LOG.md:246 |
| Is the Hubble sphere itself in the low-acceleration regime, and what does the equation give there? | horizon, expansion rate | theory only | MEASURED: y = pi Omega_b; equation gives 2-3 against 6.4 | 2026-12-12 | seed note; LOG.md:294 |
| What H0 does the a0 lock give when inverted from rotation curves? | a0, distance, expansion rate | SPARC anchored leg | MEASURED: H0 65.4 +- 5.0 stat, function-form band +5.1 | 2026-09-20 | 10S/10T; PREDICTIONS.md:801; PREDICTIONS.md:862 |
| Does the a0 meter separate shared-peg, new-physics and ladder-error worlds for the Hubble tension? | a0, distance, expansion rate | SPARC anchored leg | UNDECIDED: L 0.3, N 1.5, P 1.9-2.7 sigma; nothing excluded | 2026-09-20 | 10T; PREDICTIONS.md:811; PREDICTIONS.md:862 |
| What is the meter's response to a distance-peg rescale? | distance, a0 | SPARC anchored leg | CORRECTED: response band 1.3-1.6 had no computation; measured gamma 1.59 | 2026-09-23 | PREDICTIONS.md:878; calcs/round51_gearing.py |
| Does a0 vary with distance shell or direction as a local void (world V) would require? | a0, distance, expansion rate | SPARC anchored leg | POWER-LIMITED: injected gradients detected below false-alarm rate; no bound | 2026-09-28 | 10Z; PREDICTIONS.md:839; PREDICTIONS.md:900; data/stage10z_verdict.txt |
| Is the Hubble sphere itself in the low-acceleration regime? | expansion rate, horizon | theory only | MEASURED: y = pi Omega_b, 0.155 today; boost 3.08 vs budget 6.40 | 2026-12-12 | PAPER4-SEED.md:1208; calcs/seed_expansion.py |
| Could a compressible vacuum or a preferred frame tie the expansion to the effect? | expansion rate | none yet | NOT RUN: outside reader's ideas only (0.10, 0.02) | 2026-12-12 | PAPER4-SEED.md:1316 |

## INSTRUMENT (69)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Does our QUMOND external-field solver work, and how does the BE law compare with simple-nu? | external field | simulation | MEASURED: solver validated; BE-EFE about 4% weaker than simple-nu |  | EFE solver; LOG.md:13 |
| Do orbit-population realization draws shift the likelihood more than the Newton-MOND gap? | eccentricity | EDR3 wide binaries | MEASURED: yes, realization systematic larger than gap |  | 3A; LOG.md:49 |
| Why does the hierarchical alpha seek corners, and how strong is the Newton rejection with width? | data quality | EDR3 wide binaries | CORRECTED: missing width; smear ~0.2 fixes; Newton rejection +264 to +63 |  | 3B-3E; LOG.md:50 |
| Was our external-field convention correct in the binary pipeline? | external field | EDR3 wide binaries | CORRECTED: bug caught; both laws land at alpha = 1 |  | 3S/3T; LOG.md:57 |
| What causes the gamma = 82 islands in the binary fit? | data quality | EDR3 wide binaries | MEASURED: islands resolved |  | 4J; LOG.md:60 |
| Does the arm suite manufacture signals or recover injections? | data quality | simulation and EDR3 wide binaries | HOLDS: null arm manufactures nothing; injections recovered; credence ~45 to ~50 |  | 7J-z5; LOG.md:76 |
| Does a derived leakage kernel replace the legacy calibration curve? | data quality | EDR3 wide binaries | HOLDS: kernel-paid; calibration debt retires |  | 8L/8L-b; LOG.md:93 |
| Do our reader scripts reproduce stored likelihoods exactly? | data quality | EDR3 wide binaries | CORRECTED: 1-ulp reader bug caught by lnL-grade identity gate |  | 8P/8Q; LOG.md:97 |
| Are the input data files what we think they are? | data quality | all program inputs | HOLDS: data-verified 15/15 invariants; SHA256 manifest |  | 9H; LOG.md:115 |
| Is our ring-force disk integrator correctly normalized against the exact Freeman disk? | curve shape | simulation | CORRECTED: factor-of-pi bug found and fixed; new gate passes at 0.008 | 2026-08-09 | ROUND 29 / 10H amendment 4; LOG.md:166 |
| Does seeding a wiring fit at its target value give a false reproduction? | data quality | MUSE-DARK III | DO NOT REDO: frozen optimizer returned its start values (trap 19) | 2026-08-09 | 10H; LOG.md:165 |
| Was the first anchored-leg H0 uncertainty quoted from the right engine? | expansion rate | SPARC + CF4 anchors | CORRECTED: flat 10.7 engine-mismatched; primary boot 4.99; -3% edge bias at truth 85 | 2026-09-20 | 10T; ROUND 46; LOG.md:219 |
| Was the forecast sample size for the form contest right? | curve shape | simulation | RETRACTED: N-forecast wrong; honest N about 100-1000; calibration arm mismodeled | 2026-09-21 | 10U; ROUND 47; LOG.md:220 |
| Does the parallel CPU fitting pool give exactly the same fits as serial fitting? | data quality | SPARC meter fits | HOLDS: bit-identical to serial at widths 4/14, 16/16 exact | 2026-09-22 | FITPOOL; LOG.md:223 |
| Does the hierarchical fitter stall when fitting cut-world galaxy samples? | data quality | SPARC meter | CORRECTED: engine 5.5-11.8 above profiled points; d -33.99/-56.21 | 2026-09-22 | Round 49; LOG.md:223 |
| Is a single-draw 2-sigma bar valid on a maximum over 78 galaxies? | selection | SPARC meter 78 galaxies | CORRECTED: clause struck; P(fire) 0.973 under its own null | 2026-09-22 | 10X, Round 50, trap 32; LOG.md:226 |
| Does the curvature error of the meter match its bootstrap error? | data quality | SPARC meter | MEASURED: 1.86 vs 4.99, unmodelled galaxy scatter; never quote 1.86 | 2026-09-22 | Round 50; LOG.md:226 |
| Were the simulated worlds dispersed enough to set power bars for the organizer test? | data quality | simulation | CORRECTED: worlds under-dispersed S1 by 1.4-1.8x (trap 34) | 2026-09-23 | 10Y, Round 52; LOG.md:233 |
| Are the local data files byte-identical to the public Zenodo originals? | data quality | EDR3 binaries, SPARC | HOLDS: manifest 15/15 pass; md5 matches published checksums | 2026-09-26 | LOG.md:239; calcs/fetch_inputs.py |
| Is the overdispersion of dipole pulls caused by grid-censored fits? | data quality | SPARC 78 galaxies | HOLDS: 12/78 censored; SD 0.2777 -> 0.2156 vs world 0.2161 | 2026-09-28 | 10Z diagnostics; LOG.md:246 |
| How many fits sit at the edge of the scan range? | data quality | SPARC | MEASURED: joint 13%, raw 92% edge-pinned | 2026-10-13 | 4s; LOG.md:248 |
| Are our quotations from the DR4 papers exact? | data quality | DR4 papers | HOLDS: 179 quotations machine-checked, 0 failed | 2026-12-02 | LOG.md:260; calcs/dr4_quote_check.py |
| Does our code of the DR4 ten-parameter acceleration and jerk fit match gaiamock and pure-noise theory? | astrometric quality, companions | simulation, EDR3 stars | HOLDS: identity to 7.3e-11; 14 of 16 checks pass, two forecast checks fail | 2026-12-03 | Test 0 prep; LOG.md:262; calcs/dr4_t0_accel.py |
| Does the alternative excess-noise reading (six-parameter first step) agree with the original where neither finds excess noise? | astrometric quality | simulation 2,000 single stars | HOLDS: identical on 1,007 stars; 22 of 24 checks pass | 2026-12-03 | Test 0 prep; LOG.md:263; calcs/dr4_t0_accel.py |
| Does our formula reproduce the published EDR3 astrometric_sigma5d_max column? | astrometric quality | EDR3 28,142 stars | HOLDS: median difference 6.7e-7; ratio check passed narrowly (69.3%) | 2026-12-03 | check 11a 11c; LOG.md:263; calcs/dr4_t0_accel.py |
| Does the two-epoch fitting mode reproduce committed full-sample and clean-strata cubes at its identity point? | radial velocity, companions | EDR3 wide binaries | HOLDS: differs by exactly 0 in all identity checks | 2026-12-07 | LOG.md:266; data/dr4_t3_gates_{A,B,R}.txt |
| Can the letter rules recover a known signal on mock skies with EDR3 errors? | companions, selection | simulation mock skies | MEASURED: detection 74 and 25 of 100 at amplitude 1, fraction 0.35 | 2026-12-07 | LOG.md:266; calcs/dr4_t3_read.py; data/dr4_t3_read_identity_mocks.txt |
| With stricter mock reading, how often do the letter rules fire on mock skies with EDR3 errors? | companions, selection | simulation mock skies | MEASURED: detection 67 and 14 of 100; no NULL; LIMIT 25, 23 | 2026-12-07 | LOG.md:267; data/dr4_t3_read_identity_mocks.txt |
| Does the builder for pulled DR4 rows reproduce the EDR3 catalogue arrays and the 1.078 anchor? | selection, data quality | EDR3 catalogue in pull format | HOLDS: 73 of 73 SHA-256 identical; anchor 1.0784 reproduced | 2026-12-08 | LOG.md:268; calcs/dr4_t3_build.py; data/dr4_t3_gates_C.txt |
| Does builder gate C5 pass as written? | data quality | EDR3 catalogue | FAILS: pass mark named a shared file; corrected C5b passes | 2026-12-08 | LOG.md:268; data/dr4_t3_gates_C.txt |
| At DR4-like errors (EDR3 divided by 2.7), can the letter rules reach a verdict on mock skies? | companions, data quality | simulation mock skies | POWER-LIMITED: all three letters vetoed on reach | 2026-12-08 | LOG.md:268; data/dr4_t3_read_forecast_mocks.txt |
| Does the gaia_source matching rule agree with the registered rule where no outside row exists? | selection | DR4 pairs 14,070 | HOLDS: 12 of 12 checks pass; 14,070 kept | 2026-12-08 | LOG.md:270; calcs/dr4_t3_build.py; data/dr4_t3_match_src_gate.txt |
| On the real DR4 errors, can the letter rules reach a verdict on mock skies? | companions, data quality | simulation on DR4 errors | POWER-LIMITED: DETECTION, NULL, LIMIT all vetoed on reach | 2026-12-08 | LOG.md:271 |
| Does the pair count survive the model-free script's own velocity-error cut on DR4 errors? | data quality, selection | DR4 pairs 14,070 | FAILS: cut drops 69 and 62 pairs | 2026-12-08 | LOG.md:271 |
| Is the noise-factor grid wide enough for the DR4 fits (edge rule)? | data quality | DR4 pairs 14,070 | FAILS: edge rule fires in 14 of 36; grid extended | 2026-12-08 | LOG.md:272; calcs/dr4_t3_spec_D.md |
| With a noise node at 11.8, does the edge rule stop firing and do amplitudes stay? | data quality | DR4 pairs 14,070 | FAILS: edge rule fires in 19 of 36; amplitudes unchanged | 2026-12-09 | LOG.md:273 |
| With a noise node at 16.5, does the edge rule stop firing? | data quality, companions | DR4 pairs 14,070 | FAILS: 12 of 36; fires at fraction 0.10, third quartile follows grid | 2026-12-09 | LOG.md:274; calcs/dr4_t3_read_fpm.py |
| With the noise grid ending at 23.1, does the edge rule stop firing and do the fits settle? | data quality | DR4 pairs 14,070 | HOLDS: edge rule not printed; amplitude at most 0.20; no line stands | 2026-12-10 | LOG.md:281; data/dr4_t3_read_read_dw_letters.txt |
| Is the stored cube a2id the one Paper 1 used? | data quality | EDR3 stored cubes | CORRECTED: a2id is stage 8L-b's cube; a2c is Paper 1's | 2026-12-10 | 4QD; LOG.md:285; data/stage4qd_edr3_refit_a2c.txt |
| Are EDR3 thresholds valid on DR4 columns of the same name? | data quality | DR4 pairs | CORRECTED: rung 4 used EDR3 threshold on differently scaled DR4 column | 2026-12-11 | LOG.md:287 |
| Was a 'manufactured significance' claim about the binary fit correct? | selection | EDR3 wide binaries | RETRACTED: section 7.3 claim (correction #16); one clause re-graded under #18 |  | 7J-x; PREDICTIONS.md:108 |
| Should the prior axis be exempt from our own ambiguity criterion? | companions, selection | EDR3 wide binaries | CORRECTED: exemption removed (correction #17); alpha_marg curve is primary statement |  | 7J-y; PREDICTIONS.md:109 |
| Is the binary width object an error tail or astrophysical broadening? | astrometric quality, companions | DR4 wide binaries | NOT RUN: registered before DR4 |  | 8F/8F-c; PREDICTIONS.md:491 |
| Is the wide-binary distance-calibration bound insensitive to the mass model? | distance, mass-to-light | EDR3 wide binaries | NOT RUN: blocking control for the calibration note; parked by author |  | TODO.md:1097 |
| Is the DR4 analysis ready (kill conditions frozen, loaders built, day-one plan)? | astrometric quality | DR4 mocks | OPEN: DR4.md v2 adopted; blocking items listed in its section 10 | 2026-08-12 | TODO.md:1150; TODO.md:1553 |
| Do the co-reads (DT = 0, DR4 parallax, T 5.49 yr, EDR3 quartiles) change the DR4 fit amplitudes? | data quality, astrometric quality | DR4 pairs 14,070 | DO NOT REDO: three quiet; EDR3-quartile co-read 0.40 in capped rows | 2026-12-10 | DIARY.md:319 |
| Is cube a2id the cube behind Paper 1's numbers for the corrected fit read? | selection | EDR3 stored cubes | DO NOT REDO: 4QD on a2id used wrong (August) cube, kept as run; a2c is right | 2026-12-10 | 4QD; DIARY.md:319 |
| Does the axis-turn-corrected DR4 read need new GPU fits? | astrometric quality | DR4 pairs 14,070 | DO NOT REDO: no GPU needed; reader-mode rebuild from stored tables | 2026-12-09 | DIARY.md:349 |
| Does extending the noise-factor grid (configs dx, dy) change the DR4 fit amplitudes? | data quality | DR4 pairs 14,070 | DO NOT REDO: largest amplitudes unchanged (0.20, 0.10, 0.10); identity reproduced | 2026-12-08 | DIARY.md:463 |
| Can the registered power gates name a letter on the real DR4 errors? | data quality | mock skies with DR4 errors | DO NOT REDO: both mock sets veto DETECTION, NULL and LIMIT on reach | 2026-12-08 | DIARY.md:494 |
| Do the builder switch and its checks reproduce the loader after the edit? | data quality | EDR3 catalogue in pull format | DO NOT REDO: switch passes its 12 checks; builder 24 PASS, C5 FAIL kept | 2026-12-08 | DIARY.md:532 |
| Can the registered letters fire on DR4-configuration mock skies (forecast rehearsal)? | companions, data quality | mock skies, EDR3 errors / 2.7 | DO NOT REDO: every letter vetoed on reach; DETECTION only at 35% companions | 2026-12-08 | DIARY.md:610; data/dr4_t3_read_forecast*_mocks.txt |
| Does the DR4 row builder reproduce the EDR3 loader arrays and anchor ratio? | data quality | EDR3 catalogue in pull format | DO NOT REDO: 73 of 73 arrays identical; anchor 1.0784; 24 pass, 1 fail kept | 2026-12-08 | block C; DIARY.md:610; calcs/dr4_t3_build.py; data/dr4_t3_gates_C.txt |
| Does the DR4 scan emulator's block 3 (orbit fit of route 1) pass its checks? | companions, astrometric quality | simulation | DO NOT REDO: parked at 40 of 41 checks, uncommitted; census dropped | 2026-12-04 | DIARY.md:658 |
| Were the paper's 30.4/29.1 produced under the current code state? | data quality | EDR3 wide binaries, committed 7kb output | CORRECTED: output predated the A8 CS=2.0 wave; pre-rebuild numbers | 2026-10-30 | 7kb; DIARY.md:1307 |
| Does a rebuild after a physics fix actually recompute every cube? | data quality | EDR3 cubes | DO NOT REDO: invalidate every resume key first; two silent no-op rebuilds | 2026-10-13 | DIARY.md:1360 |
| Do two null arms with different law tags at alpha = 0 test different things? | a0 | EDR3 cubes | DO NOT REDO: no; arms byte-identical (fixn = fixa); reader aborts duplicates | 2026-10-13 | DIARY.md:1369 |
| Did gate G-CONT have power to catch the pool sigma convention error? | data quality | EDR3 wide binaries | CORRECTED: passed at three conventions; CS 1.4142 to 2.0; G-CONT-PM replaces it | 2026-10-13 | A8; DIARY.md:1372 |
| Is the injection bar a demotion significance for curve-form contests? | curve shape | SPARC anchored leg | DO NOT REDO: never; bootstrap z is the grade (1.94/2.66) | 2026-09-21 | 10U; DIARY.md:1734 |
| What calibration should contests on SPARC use? | curve shape | SPARC | DO NOT REDO: galaxy-block and wild nulls; agree with paired bootstrap | 2026-09-21 | 10U; DIARY.md:1737 |
| Does the corrected search gate G4h pass across truths? | a0 | mock skies | DO NOT REDO: passes at 55/70/85; fix in both stage scripts | 2026-09-20 | 10S; DIARY.md:1812 |
| Is a 1% single-mock calibration bar right for the H0 meter? | a0 | mock skies | CORRECTED: geometry amplifies a0 error by 1.71; G4 split into G4a/G4b | 2026-09-20 | 10S; DIARY.md:1837 |
| Can a limit be gated by one tiny-parameter evaluation against an absolute bar? | horizon | theory only | CORRECTED: 10L run 1 mis-set bar; gate extrapolated limit (trap #21) | 2026-08-10 | 10L; DIARY.md:2932 |
| Were the ring forces in ring_v2 correctly normalised? | curve shape | simulation | CORRECTED: pi-bug real, prefactor G m; gate G10H-9 against Freeman | 2026-08-09 | 10H, R29; DIARY.md:3066 |
| Can a wiring fit be seeded at its target values? | a0 | MUSE-DARK reconstruction | DO NOT REDO: never; dead fit confirmed its seed (trap #19) | 2026-08-09 | 10H; DIARY.md:3056 |
| Would re-running the tail bootstrap at full tolerance reach sigma_p 0.02? | curve shape | SPARC | DO NOT REDO: full-fit curvature alone is 0.031 | 2026-08-08 | 9U; DIARY.md:3915 |
| Does reader-grade re-analysis of the binary fits need the GPU? | data quality | EDR3 stored tables and 7J cubes | DO NOT REDO: never; use archived stage9f/9i/9j tables | 2026-08-06 | DIARY.md:4317 |
| Does correlation resampling produce the signal? | data quality | SPARC | DO NOT REDO: dead hypothesis (8V, 0/300) | 2026-08-06 | 8V; DIARY.md:4323 |
| Can HyperLEDA or SIMBAD be queried for names, positions and PGC numbers? | data quality | name services | DO NOT REDO: HyperLEDA closed to the outside (HTTP 403), CDS down on 2026-12-12; NED's name service works | 2026-12-12 | OBJECT-TABLE.md change of route; calcs/object_match.py |

## OTHER (14)

| idea | property | data | verdict | date | where |
|---|---|---|---|---|---|
| Have our registered claims been published first by others (priority scan)? | selection | literature | HOLDS: 4 clear, 3 near-miss fixed, nothing scooped | 2026-08-14 | SCOOP; LOG.md:191 |
| Are the equation and all registered claims still unpublished by others before sending? | selection | literature | HOLDS: unscooped; C&T zero empirical tests among 31 citations | 2026-09-01 | SCAN 4; LOG.md:203 |
| What fraction of the MIGHTEE result is degenerate? | selection | MIGHTEE | CORRECTED: degeneracy 21%, not 15% | 2026-09-23 | Round 51; LOG.md:227 |
| Is any single mean-law curve shape unique evidence for this reading? | curve shape | theory only | DO NOT REDO: not claimed unique; any mean curve is mimicable |  | PREDICTIONS.md:556 |
| Is the boost amplitude alone evidence against MOND? | a0 | theory only | DO NOT REDO: not claimed unique; amplitude is MOND-generic |  | PREDICTIONS.md:558 |
| Is thermal bunching alone a quantum signature? | scatter | theory only | DO NOT REDO: not claimed; wave term is classical, claim rides on particle term |  | PREDICTIONS.md:559 |
| Should a tabletop laboratory detection be predicted? | other | theory only | DO NOT REDO: cancellation theorem says flat-bath setups measure zero |  | 6N; PREDICTIONS.md:561 |
| Do tidal-stream stars share one coherent boost rather than a local-field boost? | external field | Gaia streams (Pal 5, GD-1, Orphan) | NOT RUN: needs stream modeling the program does not own; design last | 2026-08-11 | PREDICTIONS.md:597; TODO.md:1531 |
| Does the number of bodies decide whether a system shows the effect? | mass-to-light | clusters + MW dwarfs | UNDECIDED: descriptive only; low-mass dwarfs hold 54-1,011x stellar mass | 2026-12-11 | PAPER4-SEED.md:641 |
| Is the repository ready to be made public with its history? | other | repository | OPEN: grep sweep clean; remaining papers shipped and visibility flip | 2026-08-11 | TODO.md:1419 |
| Which seed rows of the Paper-4 queue have been executed? | other | seed queue | OPEN: P15 and P13 executed, P14 first leg, P11 blocked, P12 last | 2026-08-11 | TODO.md:1455 |
| Do categorical hemisphere bars show a sky-direction (dipole) difference in the radial acceleration relation? | a0, selection | SPARC 78/149 galaxies | DO NOT REDO: bars SPENT at N = 78/149; needs BIG-SPARC | 2026-09-28 | 10Z; DIARY.md:1423 |
| Do tonight's two hemisphere cells survive a polar-enhancement shape gate? | a0 | SPARC 78/149 galaxies | DO NOT REDO: both cells collapse under /mu/ > 0.3 | 2026-09-28 | 10Z; DIARY.md:1430 |
| Do the odd objects share a property when all properties are looked at together, with half the objects locked away? | luminosity, rotation speed, gas, isolation, data quality | SPARC 149 disks, 93 Local Group dwarfs | OPEN: first look on the first half, 116 looks, no candidate yet | 2026-12-12 | OBJECT-TABLE.md; calcs/object_table.py; data/object_table.txt |
