# The slowly decaying quasinormal modes of near-extremal Reissner-Nordström-de Sitter black holes

**Arhan Canli** (Quantavane). Preprint, version 1.1, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

**Credit.** This work continues the paper of Peter Hintz, *Quasinormal modes of near-extremal Reissner-Nordström-de Sitter spacetimes* ([arXiv:2504.01734](https://arxiv.org/abs/2504.01734), 2025). They determined all quasinormal modes whose size is comparable to the surface gravity κ₋ of the Cauchy horizon, and conjectured that there are no other slowly decaying ones (their Conjecture 1.5). The numerical discovery behind it is due to Cardoso, Costa, Destounis, Hintz and Jansen ([arXiv:1711.10502](https://arxiv.org/abs/1711.10502)), and the step from modes to regularity at the Cauchy horizon to Hintz and Vasy ([arXiv:1512.08004](https://arxiv.org/abs/1512.08004)).

A charged black hole has a second horizon inside, the Cauchy horizon, beyond which the past no longer determines what happens. Strong cosmic censorship says that small generic disturbances destroy it. In a universe with a positive cosmological constant Λ disturbances outside the black hole die out exponentially fast. If they die out fast enough, too little reaches the inside. The rate is given by the quasinormal modes, the damped oscillations of the black hole. This paper treats black holes whose charge is close to the largest possible value, where κ₋ tends to zero.

## Results
Reissner-Nordström-de Sitter black hole with mass M, charge Q and horizons r₋ < r₊ < r_c. A mode is a complex frequency ω; it decays at the rate −Im ω. The field is a neutral scalar field. α is the smallest decay rate of the nonzero modes of the massless field.

**Theorem 1.** For every C there is N such that, close to extremality, every mode with −Im ω ≤ C κ₋ satisfies |Re ω| ≤ N κ₋. This holds for all angular momenta together, for the massless field and for massive ones, uniformly as long as ΛM² stays away from 0 and 2/9 and a nonzero mass stays in a fixed range.

**Theorem 2.** Conjecture 1.5 of Hintz: divided by κ₋, the modes with −Im ω < C κ₋ converge to the numbers of the explicit list in arXiv:2504.01734 that satisfy the same bound (C itself must not be one of these decay rates). The proof combines Theorem 1 with Theorem 1.1 of that paper. Section 8 gives a second proof that does not need the latter.

**Corollaries.** Fix Λ and M with 0 < ΛM² < 2/9, and let |Q| increase to its extremal value. Then α/κ₋ → 1. With the theorem of Hintz and Vasy: for every ε > 0 and |Q| close enough to the extremal value, *every* solution of the massless wave equation with smooth initial data is, near the Cauchy horizon and away from the bifurcation sphere, a constant plus a function in H^s for all s < 3/2 − ε. In particular it is in H¹_loc there.

**Theorem 5.** Massless field, close to extremality: the slowest nonzero mode is purely imaginary, has angular momentum 0, and its decay rate is κ₊(1 + (d/r₊)(r_c² − r₊²)/(r_c² + r₊²) + o(d)) with d = r₊ − r₋. So α < κ₋ close to extremality.

**Theorem 12.** In a strip −ε ≤ Im ω ≤ 0 of fixed width, close to extremality, every mode satisfies |Re ω| ≤ N max(−Im ω, κ₋).

## What it means
For such waves the H¹ form of strong cosmic censorship would say: for generic smooth data the solution does not have locally square integrable first derivatives at the Cauchy horizon. For the black holes above this statement is false, because all smooth data lead to solutions that do have them. This confirms, by proof, what Cardoso and others found numerically.

## Limits
- Linear waves of a neutral scalar field on a fixed black hole without rotation. The Einstein-Maxwell equations, gravitational and electromagnetic waves, rotation and charged matter are not treated here; see "Earlier work" and "Later papers" below.
- Smooth data only. For generic data in a slightly larger class, which are not smooth, Dafermos and Shlapentokh-Rothman ([arXiv:1805.08764](https://arxiv.org/abs/1805.08764)) proved that the energy does blow up at the Cauchy horizon.
- How close to the extremal value the charge has to be is not known explicitly. It has to be closer and closer as ΛM² tends to 0.
- The search for earlier work was limited; it is described in Section 1.4 of the paper. We make no claim of priority.

## Earlier work
See the top of this page and Section 1.4 of the paper. J. Joykutty ([arXiv:2112.05669](https://arxiv.org/abs/2112.05669)) proved that modes tending to zero exist for a particular mass. A. Davey, O. J. C. Dias and D. Sola Gil ([arXiv:2404.03724](https://arxiv.org/abs/2404.03724)) derived the leading behaviour by matched expansions, for black holes with rotation as well. For single black holes there are explicit results with computer assistance: Neko2333OWO ([record](https://doi.org/10.5281/zenodo.24285820), 16 November 2026) proved α > (3/5) κ₋ for r₋ : r₊ : r_c = 0.95 : 1 : 2, and M. Perreault ([record](https://doi.org/10.5281/zenodo.25582453), 24 December 2026) the bound (4/5) κ₋ on a small box of black holes around it; both concluded that smooth data give solutions in H¹_loc. The method, a monotone quantity along a path in the complex plane, is that of these two works; Perreault also uses a sign argument inside the potential barrier, as we do. For coupled gravitational and electromagnetic waves see M. Perreault ([record](https://doi.org/10.5281/zenodo.25643737), 26 December 2026), one box of near-extremal black holes.

**The nonlinear equations.** I. D'Ambrosio ([record](https://doi.org/10.5281/zenodo.25663791), 26 December 2026) gives a proof that strong cosmic censorship fails for the full Einstein-Maxwell equations with Λ > 0, without symmetry, for a nonempty open set of smooth data. The data are close to a black hole whose three horizons nearly coincide, so ΛM² is close to 2/9. That is a statement on strong cosmic censorship itself, which ours is not. Our theorems concern scalar waves and the limit of extremal charge for every fixed ΛM² between 0 and 2/9. Neither contains the other.

## Later papers
- [Gravitational and electromagnetic waves](https://github.com/arhancanli/quantavane-near-extremal-gravitational-modes) on the same black holes, as linear waves: the slow modes, and α/κ₋ tends to a number larger than 2.
- [Classical and quantum fields at the inner horizon](https://github.com/arhancanli/quantavane-inner-horizon-classical-quantum): for a quantised scalar field of positive mass on black holes close to extremality the stress tensor is singular at the Cauchy horizon, although classical waves are regular there.

## Programs
The proofs do not depend on a computer. The programs illustrate them in floating point arithmetic, without error bounds. Details are in `programs/README.txt`.

| Program | What it does |
|---|---|
| `modes.py` | the slowest mode compared with Theorem 5; other modes and Wronskians compared with their limits |
| `count.py` | counts modes in boxes, for comparison with Theorems 1 and 5 |
| `paths.py` | the inequalities of the proof along the two kinds of paths |
| `figure.py` | draws Figure 1 |

## Versions
- 1.0 (26 December 2026): first version.
- 1.1 (30 December 2026): the preprint of I. D'Ambrosio and two later papers of ours are cited. Theorems, proofs, numbers and programs are unchanged.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
