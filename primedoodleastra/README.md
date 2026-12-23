# PrimeDoodleAstra

[Open the winding atlas](https://anttiluode.github.io/TorusAstra-site/primedoodleastra/)

Does a prime value of S = m² + n² help predict density growth? We evolved 78 distinct pairs with 1 ≤ m ≤ n ≤ 12. The map reflects them across its diagonal because the equation and initial disturbance are symmetric under coordinate exchange.

### Three interpretations of the same pair

* The drawing shows the torus link T(m,n). Its gcd(m,n) components each wind m/gcd and n/gcd times. If S is prime, a common divisor greater than one is impossible because its square would divide S. The converse fails for (1,3).
* On a square with period 2π in each direction the unit-speed linear wave has angular frequency √S. For quadratic dispersion we count unordered nonzero integer pairs p,q with p+q=(m,n) and p·q=0. This counts continuum four-wave resonances involving a zero mode, excluding trivial exchanges. It does not enumerate every lattice interaction.
* The numerical experiment uses a flat periodic square. Its two phase windings label a plane wave. It does not evolve the illustrated link or the 3D TorusAstra field.

### Dynamics and checks

We use a focusing discrete nonlinear Schrödinger equation in simulation units,

    i du/dt = −(N/32)² Δ_lattice u − 0.095 |u|² u

The Laplacian sums the four neighbors and subtracts four times the center. A symmetric split step alternates half nonlinear rotations and full Fourier propagation. Initial u = exp(i(mx+ny)) times 1 + 0.003 ξ, where ξ is symmetric zero-mean unit-RMS noise. Seed 17 and seed 71 are two shared perturbations across pairs. The solver checks mean density. Halving the time step from 0.2 to 0.1 changed fitted growth by at most 0.0000171 for seed 17.

Density contrast is standard deviation divided by mean of |u|². The measured rate fits log contrast at integer times 10 through 35. First crossing is the first integer sample at or above 10%. Blank means no crossing through time 80. This is a modulation test, not a measured breakup time.

For linear sidebands (a,b), write D(j) = 2(N/32)² [1 − cos(2πj/N)]. The even dispersion shift is

    B = D(a) cos(2πm/N) + D(b) cos(2πn/N).

Linearizing at unit amplitude gives maximum growth max sqrt(max(0,B(0.19−B))) over sidebands. The odd shift causes drift. This fastest rate differs from a finite-time fit to noisy data. On the 32 grid both cosines are nonpositive when both labels reach 8, eliminating exponential growth there in exact arithmetic. This corner disappears at higher resolution.

### Repeating the dynamics

First crossing times with step 0.1 and seed 17. Finer grids use Fourier interpolation of the same disturbance with RMS restored.

| Pair | 32² | 64² | 128² |
|---|---:|---:|---:|
| 1,2 | 61 | 60 | 60 |
| 2,3 | 61 | 61 | 60 |
| 8,8 | >80 | 61 | 61 |
| 10,11 | >80 | 61 | 61 |
| 12,12 | >80 | 60 | 61 |

### Prediction check

After simulation, 20 of 78 sums were prime. For each held-out S we exclude all rows with that S and fit ordinary least squares to the remaining rows. Baseline inputs are an intercept, S, |m−n|, gcd and fastest linear growth. The comparison adds a prime indicator. Values are mean absolute errors for measured rate.

| Noise seed | Baseline | With prime flag |
|---|---:|---:|
|17|0.005622|0.005700|
|71|0.006927|0.007046|

Adding the flag did not improve either fit. Primality is a function of S, so this tests a feature in a specified predictor. Two shared noise realizations, a small range and a coarse lattice limit generalization. There is no test here of atomic levels or prime winding protection in a 3D ring.

### Reproduce

With Python, NumPy and SciPy installed, run in order from this folder

    python simulate.py
    python refine.py
    python analyze.py

Open index.html locally. The map is embedded. The scripts write traces.csv, refinement.csv and map.csv respectively.
