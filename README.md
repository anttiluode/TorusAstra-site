# TorusAstra

[Open the interactive field viewer](https://anttiluode.github.io/TorusAstra-site/) to compare 12 recorded simulations of a complex classical field in three dimensions. Try R6 with and without self-lensing and compare the stronger kick. The panels show top and side slices.

## ActionAstra

[Explore the action sweep](https://anttiluode.github.io/TorusAstra-site/actionastra/) · [Data](actionastra/action.csv) · [Calculation](actionastra/run.py)

Can integer phase winding force discrete breathing action? This first control keeps winding at one and self-lensing at T = 0.1. It compares three charges, 40 imposed stretches and two spatial grids. The global phase action equals charge by construction. The plotted action belongs to a separate scale coordinate.

For each fixed charge Q we minimize the cylindrical field energy for profile f. We approximate motion by scaling every length by a and multiplying amplitude by a^(-3/2), preserving the integrated squared amplitude. The effective mass M is the integral of (3f/2 + r f_r + z f_z)^2 over the original volume. V(a) includes phase energy Q²/(2 integral f²), spatial gradients and the nonlinear potential. Between turning points the action J is the integral of sqrt(2M(E − V(a))) da divided by π. Boundary tails are neglected. Grid spacing is in simulation units.

This smooth family of trial motions has no radiation, breakup or selection of final states. Its small-amplitude angular rate near 1 differs substantially from the 0.16 radius oscillation measured in the original 3D runs. This comparison cannot determine whether freely evolving rings select preferred actions or establish a physical Planck constant.

To reproduce the CSV, install NumPy and SciPy, change into actionastra and run `python run.py`. Serve the site root with `python -m http.server` and open /actionastra/ on that server.

## ClockGrid

[Open the ClockGrid viewer](https://anttiluode.github.io/TorusAstra-site/clockgrid/) · [Experiment notes](clockgrid/README.md)

A one-dimensional standing wave confines a kicked packet in a classical two-field toy model. The initial node pattern is imposed. The experiment compares reciprocal feedback, one-way coupling and no background.

## GaugeAstra

[Compare the five radial runs](https://anttiluode.github.io/TorusAstra-site/gaugeastra/) · [Equations and controls](gaugeastra/README.md)

A charged wave packet disperses faster under its own electric repulsion. A second, explicitly attractive scalar field slows spreading. The viewer compares retained fraction and mean radius.

## PrimeDoodleAstra

[Explore eight winding maps](https://anttiluode.github.io/TorusAstra-site/primedoodleastra/) · [Methods and reproducible results](primedoodleastra/README.md)

Compare torus links, arithmetic, ideal frequencies, resonances and wave modulation. A prime flag failed to improve held-out growth predictions for either noise seed. Three apparently quiet waves crossed the contrast threshold on finer grids.

## RelativityAstra

[Explore the two-lobe crossing and moving rings](https://anttiluode.github.io/TorusAstra-site/relativityastra/) · [Methods](relativityastra/README.md)

A common time and space coefficient preserves Lorentz symmetry in the continuum. The tracked growing mode disappears at stronger coupling even with this change. A separate axial boost checks motion and clock rate.

## LockChainAstra

[Explore field peaks and clock chains](https://anttiluode.github.io/TorusAstra-site/lockchainastra/) · [Methods](lockchainastra/README.md)

A free field failed to form a lasting second peak in the sampled window. Directed clock maps do form multiplicative ratios when links are supplied. The arithmetic predictions did not improve consistently across seeds.

Run `python build_experiments.py` from the repository root to regenerate these two self-contained pages from the CSV files. Each experiment folder includes its own reproduction instructions.
