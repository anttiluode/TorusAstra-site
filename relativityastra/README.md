# RelativityAstra

[Interactive results](https://anttiluode.github.io/TorusAstra-site/relativityastra/)

Does suppressing the two-lobe instability require a reduction of local wave speed? In the tested branch, no. Putting the same coefficient on time and space leaves a crossing. This is a classical continuum model in simulation units.

## Equations and stationary profiles

For a complex field q, s = |q|², use

    L = b(s) |q_t|²/2 − g(s) |grad q|²/2 − V(s)
    V(s) = s/2 − 0.3 s² + 0.35 s³/6
    g(s) = 1/(1+T s)     b(s) = 1/(1+B s)

Plain has T=B=0. Space only has B=0. Both has B=T. Only for the plain and common-coefficient cases is the continuum kinetic term Lorentz invariant. The principal wave speed is sqrt(g/b). Boundary conditions and finite lattices do not share the full continuum symmetry.

Use q = f(r,z) exp[i(ωt+θ)] with real amplitude and one winding. At fixed Q=1200 minimize spatial energy plus Q²/(2I) with I = integral b f² dV and ω=Q/I. Each parameter combination gets its own minimization from the same smooth seed. This follows a local branch without proving uniqueness. Cylindrical shells are centered half a cell from the axis. We use even z, outer zero-flux boundaries near r=16, z=12, and mean endpoint density on links. No wall extrapolation is assumed.

## Sideband check

Add real u cos(mθ+νt) and imaginary i v sin(mθ+νt) in the rotating frame with m=2. At fixed ω, U and V are the real and imaginary Hessian blocks of spatial energy minus ω²I/2 at m=0. The mode equations have diagonal operators U or V plus m²g/r² − bν² and shared off-diagonal term

    2m g²/r² − 2ω b² ν.

The squares follow from differentiating s g and s b. The code differentiates the real gradient on a colored stencil and assembles the imaginary block directly. It checks the phase zero mode and compares the static quadratic form with a separate 16-angle energy difference. A sparse shift-invert eigenproblem follows the two frequencies nearest 0.073. Growth is the absolute imaginary part. We search this specific even pair only, not the entire spectrum.

| Grid spacing | Space-only crossing bracket | Common coefficient bracket |
|---|---|---|
|0.40|0.020–0.032|0.040–0.050|
|0.25|0.035–0.0375|0.040–0.050|
|0.20|0.035–0.0375|0.040–0.050|
|0.15|0.035–0.0375|0.0475–0.050|

These are adjacent sampled settings. At h=0.15 the plain rate is 0.02434. At T=0.035 the space-only rate is 0.00539. The shift with grid resolution helps explain why coarse cylindrical calculations crossed earlier than the original Cartesian simulations.

## Boost check

At speed v=0.45 with γ=(1−v²)^(−1/2), sample f(r,γ(z−vt)) exp[i(θ+ωγ(t−vz))] and its time derivative at t=0. The spatial model receives this same trial boost even though it lacks that symmetry. Evolve the axial PDE to time 24 with fourth-order Runge–Kutta, dt=h/4, outer limits near r=16 and z=±32. The acceleration uses the same spatial link energy, divided by b, plus B b conjugate(q) q_t². Axial symmetry excludes the two-lobe mode from this separate test.

Measure speed from charge centroid displacement, phase by projection on a translated initial template, RMS axial width from |q|² about the centroid, and momentum from −integral b Re(conjugate(q_t) q_z) dV. The target clock and width ratios are 1/γ. E₀ is the minimized rest energy. The fraction outside |z−center|≤9 includes profile tails and any outgoing disturbance. It cannot isolate radiation or exclude boundary effects.

| h=0.2 at time 24 | speed | clock / rest | width / rest | (E²−P²)/E₀² |
|---|---:|---:|---:|---:|
|Relativistic target|0.4500|0.8930|0.8930|1|
|Plain|0.4488|0.8935|0.8920|1.0010|
|Space only, T=0.1|0.3928|0.9019|0.9299|0.9657|
|Both, T=0.1|0.4488|0.8935|0.8920|1.0010|

One velocity over a finite time checks consistency. No claim of permanent stability, quantum properties or an experimental explanation follows.

## Reproduce

With NumPy and SciPy installed, run from this directory

    python rings.py
    python fine.py
    python boost.py
    python check.py
    python ../build_experiments.py

The checker recomputes 60 profiles and sideband pairs, compares stored rates and frequencies, and checks charge and energy drift in all nine boost traces. The viewer reads embedded snapshots of sweep.csv, fine.csv and boost.csv.
