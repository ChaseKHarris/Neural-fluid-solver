# Structural benchmark 001: wrapped-pin first gap closure

This structural screen is independent of the CFD verification runs. Run from the repository root with `python -m pip install -e .` and `python structural-benchmarks/001_wrapped_pin_gap_screen/run.py`. It writes figures and CSV tables to a local results folder.

## Inputs and assumptions

- Span 156 in; pitch 7.42 in (21.024 turns); pin diameter 7.62 mm; wire diameter and minimum installed wire-to-wall gap both 1.50 mm. Modeled contacts are the six wire/face alignment stations per turn, with a half-station phase offset at the base, giving 126 stations. The station discretization does not integrate the finite axial contact window.
- Bottom displacement fixed in both transverse planes; bottom rotations free. The top has no bearing or constraint before contact. No bare-pin contacts; the wire only locates candidate contacts and defines clearance and face normal.
- Illustration: solid steel pin, E=193 GPa, rho=8000 kg/m³, 2% bending damping, no axial preload or gravity stiffness. The water curve assumes an added mass equal to displaced water mass per length and is not a confinement correction. No wire inertia or stiffness.
- Euler–Bernoulli bending assembly is reused with identical circular A and I in both directions. The exact rigid tilt is retained rather than assigning a spurious natural frequency.
- The same spatially uniform coherent sinusoidal total lateral force is used throughout. The most favorable horizontal orientation is selected per frequency for the envelope; a fixed global X direction is plotted separately by elevation. Thresholds for initial approach are not nonlinear impact loads, broadband response, fatigue life, or a safe flow limit.

## Verification

The first dry bending frequency is 1.4624 Hz, matching the pinned-free continuum root tan(beta)=tanh(beta). The 120-element/32-mode and 90-element/24-mode first-closure force envelopes differ by less than 0.01% over the plotted grid. The low-frequency compliance separately matches the rigid rotation inertia limit. Zero gravity stiffness in this model does not establish equilibrium stability while the real pin is upright on a bottom pin; that requires axial load and actual contact/preload assumptions.
