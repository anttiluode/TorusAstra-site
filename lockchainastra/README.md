# LockChainAstra

[Interactive results](https://anttiluode.github.io/TorusAstra-site/lockchainastra/)

Two distinct tests separate spontaneous formation from arithmetic that comes from wiring clocks together. All values use simulation units.

## 1. Free complex field

Use a one-dimensional complex field with kinetic density |q_t|²/2, gradient energy |q_x|²/(2+2T|q|²) and potential s/2 − 0.3s² + 0.35s³/6 where s=|q|². The rotating T=0 seed satisfies

    f² = a / (0.3 + sqrt(0.09 − 0.35a/3) cosh(2 sqrt(a) x))
    a = 1 − ω²

Initialize q=f plus a localized complex perturbation with 16 Fourier components and q_t=iωf. At nonzero T this seed can relax. There is no imposed satellite, periodic drive or nested timing rule. The lens changes spatial coupling only. Leapfrog uses dt=h/5, gradient links at mean endpoint density including the derivative of the coefficient, and a velocity sponge beyond |x|=60 on [−80,80).

The sweep combines T=0,0.1,0.5, ω=0.7,0.8,0.9 and noise amplitudes 0.02 and 0.15. Spacing 0.25 uses seeds 23 and 57. Spacing 0.125 repeats seed 23. These 54 runs include matched inputs. Every two time units count density peaks inside |x|<48 with height ≥0.25, prominence ≥0.15 and separation ≥4. From t=160 through 320, 50 runs had one qualifying peak in every sample. No sample in this late window had more than one. The strongest peak location in field.csv falls back to the global maximum if none qualify. A missing peak can mean drift, decay or failure to meet a threshold. We cannot infer absence of weak or overlapping oscillations.

## 2. Directed clock maps

Model each child by its phase x in turns sampled at parent events. Both links advance by the same rule with independent initial phases and rates, with no downstream feedback. The second link is indexed by the first child's turns. Event indexing supplies the multiplicative structure. It ignores timing jitter between parent events. These are separate maps, not dynamics measured from the free field.

    x(next) = x + rate − K sin(2πx)/(2π)

For each seed (11,37) draw 16,000 pairs of independent rates uniform on [0.06,0.68] and uniform initial phases. Reuse inputs for K=0,0.65,0.95. After 256 burn-in events estimate n by rounding 128 divided by the phase advance over 128 events. Accept 2≤n≤12 only if |x(t+n)−x(t)−1|<0.002 for all 117 tested starting offsets. Zero in routes.csv denotes an unaccepted link. Near matches occur even at K=0.

Perturb each accepted clock by up to 0.015 turn. At multiples of n, test displacement from the post-kick phase plus elapsed events / n. An error exceeding 0.05 turn ends retention. Each link gets 512 of its parent events. Retention for both links means each survived its own window. This is a censored phase test, not a physical lifetime. A link can change its offset under the kick, so the criterion is deliberately specific.

| Coupling | Two-link candidates across seeds | Retained |
|---|---:|---:|
|0|4|0|
|0.65|208|203|
|0.95|1,400|1,389|

For total ratio N the independent prediction sums count₁(i) count₂(j) / 16000 over allowed ordered pairs ij=N. Every two-link product is composite by construction. The separate H(N) counts all ordered factorizations with factors ≥2 including the direct route, without a cap on depth. Ω counts prime factors with multiplicity. Neither function affects the clock update.

## Exploratory prediction check

For direct links only at K=0.95, leave out one N at a time for N=2…12. Fit an intercept and log N using ordinary least squares. For log direct count, add H(N). For mean post-kick window capped at 512, add Ω(N). Mean absolute errors follow.

| Seed | log count baseline | plus H | window baseline | plus Ω |
|---|---:|---:|---:|---:|
|11|0.1570|0.1152|3.21|3.59|
|37|0.1385|0.1556|4.19|4.93|

No consistent advantage appeared. The sample contains only eleven ratios and high retention leaves little variation. The test does not estimate a zeta partition function, particle abundance or quantum levels.

## Reproduce

With NumPy and SciPy installed run

    python field.py
    python chain.py
    python report.py
    python ../build_experiments.py

[Raw field samples](field.csv) and summary, route and count files are included.
