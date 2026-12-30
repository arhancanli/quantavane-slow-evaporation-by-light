# Slow loss of mass of a black hole by light: approximate solutions of the semiclassical Einstein equation with the free electromagnetic field

**Arhan Canli** (Quantavane). Preprint, version 1.0, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In semiclassical gravity the metric is classical, and quantum fields act on it through the mean value of their stress tensor. Hawking's radiation should make a black hole lose mass slowly. To compute this one usually takes the stress tensor on a metric that does not change, and then lets the mass change with it. An earlier preprint, [quantavane-slow-evaporation-flat](https://github.com/arhancanli/quantavane-slow-evaporation-flat), proves an error bound for this step for the simplest quantum field, a massless scalar field. That field is a model. What about light?

## Result
**Setting.** The free electromagnetic field, alone or together with massless scalar fields; spherical symmetry; no rotation; no charge; no cosmological constant; Planck units. **Gravitational waves are not included, although they radiate at the same order.**

**Theorem.** For 0 < θ < 1 and all sufficiently large M there is a metric, regular from r = 1.9 μ (a little inside the hole) to future null infinity and equal to an outgoing Vaidya metric for r ≥ 40 M, whose Bondi mass μ falls from M to θM exactly by

    dμ/du = − λ₁ / μ² ,     λ₁ ≈ 3.364·10⁻⁵ (Page's luminosity of a Schwarzschild hole for light).

For every Hadamard state of light without charge that is regular at future null infinity on the first slice, after a transient, the semiclassical Einstein equation holds in all components up to

    K (1 + ln M) / M⁶ · (M/r)²   +   C₀ / M⁴ · (M/r)⁴  (only for r ≥ 20 M),

while its source has the size 1/M⁴ · (M/r)². The second term bounds a static tensor that carries no energy flux. The transient has the length M^(5/3+δ), for any small δ > 0, if the size of the state in this condition stays bounded. The fall takes the time (1 − θ³) M³/(3λ₁), about 9900 (1 − θ³) M³.

**Several fields.** The same holds for n₁ fields of light and n₀ massless minimally coupled scalar fields together, with the rate n₁λ₁ + n₀λ_H, λ_H = 7.44·10⁻⁵. Correlations between the fields are allowed. Among metrics of this form no other rate works.

**After a collapse.** The estimate also holds for light in the ground state of a star before a prescribed collapse. This rests on version 2.0 of the earlier preprint. Light passes freely through the star; this is a model.

**The stress tensor of light in Unruh's state.** No component except the outgoing flux has a term of order r⁻³. Far from the hole the infalling part is negative: T(D,D) = −m/(10π²r⁵) + O(r⁻⁶), where D = ∂ᵣ along the outgoing light rays and m is the mass.

## What is not shown
- **Gravitational waves are not included, although they radiate at the same order** (for a cold hole about a tenth of the power). There is no accepted local stress tensor for them in this setting. So this is a theorem about semiclassical gravity with light as the only quantum field. It says nothing about holes in nature.
- **This is an approximate solution with a controlled error, not an exact solution.** The equation contains fourth derivatives and has runaway solutions. We do not show that an exact solution lies near this metric, and nothing about stability.
- A condition on the state at infinity is needed: no steady light comes in from far away. Without it the statement is false.
- Light is free here: no charged particles, no pair creation, no scattering of light by light. Spin one half and rotation are not treated.
- θ is fixed. The theorem says nothing about the end of the process, and nothing about r < 1.9 μ. The constants are not computed; the smallest allowed M is astronomically large.
- The collapse in the corollary is prescribed, not solved.
- Quoted, not proved: that a local, conserved stress tensor for light exists, and the form of its trace; the existence of Hadamard states of a scalar field and their description by wave front sets. The numbers λ₁ and λ_H are numerical; no proof uses them.

## How it works
Maxwell's equations see the light cones only, so one may divide the metric by r². What is left is a surface times the unit sphere, and there each of the two polarisations of light is a scalar field without spherical waves. This is exact on every spherically symmetric metric, also if it changes in time. The spherical wave, which is the slowest part of a scalar field, is for light the charge of the hole; it radiates nothing. So the estimates of the earlier preprint apply, with simpler equations and faster decay. The paper goes through its lemmas and gives what changes.

Two points need care. The scalar fields are obtained from the field strength with an operator that is not local in the angles; the paper shows that this creates no singularities at points that are not joined by a light ray, with an explicit example in flat space. And the stress tensor far from the hole is computed on the divided metric; the formula for this change is proved here for every metric, from two facts: a local, conserved stress tensor exists, and its trace is the known anomaly.

## Relation to our other preprints
[quantavane-slow-evaporation-flat](https://github.com/arhancanli/quantavane-slow-evaporation-flat), version 2.0: the scalar field. This paper is not independent of it and quotes its lemmas by number. [quantavane-black-holes-lose-mass-by-light](https://github.com/arhancanli/quantavane-black-holes-lose-mass-by-light): a lower bound for the loss of mass by light, for exact solutions that stay close to a Schwarzschild metric, in all states, if little falls in; there such solutions are known only on windows of a fixed length, with a state that is fitted to the metric. Here the solution is approximate, but the state is given at the start and the whole time from M to θM is covered. The rates agree.

The physical picture is not ours: see the paper for S. W. Hawking, D. N. Page, S. Massar, and S. Abdolrahimi, D. N. Page and C. Tzounis, whose metric is essentially the one used here. The search for earlier work was limited; the last section of the paper says what was looked at. We make no claim of priority.

## Programs
The proofs are by hand and do not use a computer. The programs (Python 3.12) test formulas, not the estimates.
- `programs/light.py` (sympy) checks the identities for light by exact computer algebra, for an arbitrary function m(u).
- `programs/conformal.py` (standard library) tests the change of the stress tensor under a conformal change of the metric, for a random metric without symmetry, in exact arithmetic modulo a prime.

Both contain controls, that is wrong statements that must fail.

    cd programs
    pip install sympy==1.14.0
    ./run_and_check.sh python3 light.py
    ./run_and_check.sh python3 conformal.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
