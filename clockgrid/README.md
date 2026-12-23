# ClockGrid | Can an oscillation hold a wave packet?

A separate one-dimensional control for TorusAstra. The clock field evolves freely after initialization, with no external drive. We put in the initial spacing. We ask whether this pattern can exert a restoring force and whether reciprocal feedback is necessary.

![Three comparisons of packet motion](clockgrid.png)

## Model

A complex focusing wave u interacts with a real oscillator field b. In simulation units,

    i u_t = −u_xx/2 − |u|² u + g b² u
    b_tt = b_xx − 4 b − 2 g |u|² b
    g = 0.08

The coupling energy density g b² |u|² favors overlap with low clock amplitude. Initially u = sech(x) exp(i v x), with v = 0 or 0.1. The default b = sin(π(x−d)/8) starts at rest. The initial node spacing is 8. In the one-way controls we omit the last term of the b equation. Then b² averaged over a clock period is sin²(π(x−d)/8)/2. This gives a spatially varying potential even without feedback. An initially uniform clock lacks that initial gradient.

The packet already holds its shape via focusing. The question concerns the motion of its center. A bounded oscillation is different from settling or synchronizing phases. This model has no gauge sector, Standard Model Higgs mechanism or quantum dynamics.

## Checks and limitations

Run `python run.py` and then `python report.py` here with NumPy and Matplotlib installed. The CSV records all cases every 0.25 units. The plot uses 512 cells and time step 0.01. The spatial domain is periodic with length 64 except for the 1024-cell comparison of length 128. The split step alternates exact local kicks with Fourier propagation. Energy includes both fields and the coupling, so conservation only applies to reciprocal runs. The center uses the first moment of |u|² relative to the starting position. Avoid interpreting it near a periodic seam. The traveling wave has extra initial kinetic energy and is illustrative only.

The shifted run moves both fields by 0.37. The node control starts at a zero of b. The free clock and free kick cases keep the wave potential and disable the packet's effect on b. The bare kick case removes b entirely. The RMS column compares the right clock to its one-way counterpart.

Even the larger periodic domain allows signals to return by the end. The experiment cannot establish indefinite trapping or spontaneous formation of the clock pattern.

## Results through time 160

The kicked center stayed between −1.050 and +1.067 with the standing wave and reached +16 without it. With one-way coupling the excursion stayed below 1.043 in magnitude. Doubling the domain changed the kicked track by at most 0.021 at matched resolution. Translating both fields by 0.37 changed the relative rightward track by less than 0.00002 on the fine grid. The standing pattern supplied confinement in this model. The tests do not show spontaneous generation of that pattern.
