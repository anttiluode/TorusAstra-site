# GaugeAstra

[Open the interactive comparison](https://anttiluode.github.io/TorusAstra-site/gaugeastra/)

This radial classical experiment isolates the electric part of U(1) coupling. In spherical symmetry the Coulomb-gauge vector potential can be set to zero. Gauss's law determines the longitudinal electric field from the current density profile at every step. There are no independent transverse photons. A separate massless neutral scalar supplies an adjustable attraction. It starts at zero with zero velocity.

With u the reduced complex radial wave, integral |u|² dr = 1, and w the scalar multiplied by radius, the dimensionless equations are

    i u_t = −u_rr / 2 + (e² A − g w/r) u
    A(r) = integral |u(s)|² / max(r,s) ds
    w_tt = w_rr + g |u|²/r

The initial packet is proportional to r exp(−r²/32). Both reduced fields vanish at zero and the box edge. Split steps alternate local potential and source kicks with exact sine-mode propagation. The scalar response takes time, so equal couplings need not cancel instantaneously. These equations assume nonrelativistic matter and omit spin. They do not model an individual electron.

|Case|e|g|Fraction inside 8 at time 80|
|---|---:|---:|---:|
|Free|0|0|4.14%|
|Electric|1|0|0.74%|
|Equal couplings|1|1|4.67%|
|Extra attraction|1|1.3|56.82%|
|Attraction only|0|1.3|91.08%|

Run `python run.py` then `python build.py` with NumPy and SciPy installed. The viewer uses radius 128, spacing 0.125 and step 0.025. Doubling both steps changed the retained fraction by at most 0.11 percentage points. Increasing the coarse box radius to 192 changed it by less than 0.000001 percentage points. The build checks norm, free Gaussian mean radius and agreement across runs. The finite window does not establish permanent binding.
