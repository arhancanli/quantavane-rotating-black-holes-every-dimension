# Charged rotating black holes with a positive cosmological constant in every dimension: small rotation in all planes, and an instability

**Arhan Canli** (Quantavane). Preprint, version 1.0, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## What was known
- D = 4: the rotating charged black holes are the Kerr–Newman–de Sitter solutions. P. Hintz ([arXiv:1702.05239](https://arxiv.org/abs/1702.05239), Theorem 1.1) proved that every stationary solution of the Einstein–Maxwell equations close to a non-degenerate Reissner–Nordström–de Sitter solution is one of them. So for D = 4 our existence theorem gives nothing beyond the known solutions.
- Without charge the rotating black holes are known in closed form in every dimension (Gibbons, Lü, Page and Pope, [arXiv:hep-th/0404008](https://arxiv.org/abs/hep-th/0404008)), and H. Kodama ([arXiv:hep-th/0403239](https://arxiv.org/abs/hep-th/0403239)) found all regular stationary perturbations of the static ones.
- D > 4 with charge: Y. Brihaye and T. Delsate ([arXiv:gr-qc/0703146](https://arxiv.org/abs/gr-qc/0703146), [arXiv:0806.1583](https://arxiv.org/abs/0806.1583)) found such black holes numerically, in odd dimensions with equal angular momenta. K. Tanabe ([arXiv:1605.08854](https://arxiv.org/abs/1605.08854)) found them, and an instability, in the limit of large dimension, for equal angular momenta. So in this limit Theorem 4 below was known for equal angular momenta. An [earlier preprint](https://github.com/arhancanli/quantavane-rotating-black-hole-instability) proves existence for odd D and equal angular momenta.
- The instability of the static charged black holes for D ≥ 7 was discovered by R. A. Konoplya and A. Zhidenko ([arXiv:0809.2822](https://arxiv.org/abs/0809.2822)).
- The theory of modes between two horizons, and their stability under perturbations, is due to A. Vasy ([arXiv:1012.4391](https://arxiv.org/abs/1012.4391)).

## Results
Einstein–Maxwell theory, Λ > 0, the region between the event horizon r_h and the cosmological horizon r_c, both included.

**Theorem 1 (existence).** Let D ≥ 4. Near every non-extremal static charged black hole, and for every small angular velocity ω in so(D−1), so in any combination of rotation planes, there is a stationary charged black hole with the same Λ whose event horizon rotates with angular velocity ω relative to its cosmological horizon. The bound for ω can be chosen the same for all static black holes in a compact set.

If the static black hole is not in an exceptional set, these solutions form a family that is analytic in ω (in the Lie algebra of a maximal torus) and starts at the given black hole. At exceptional charges the static black hole has a time-independent perturbation. There we obtain the rotating black holes from a neighbouring static black hole, and no family through the given one.

**Theorem 2 (exceptional set).** It is closed, has measure zero, and for each r_h/r_c the exceptional charges are isolated. It is empty for D = 4 and 5. For D ≥ 7 it contains the critical charge and no smaller charge.

**Theorem 3 (persistence).** Near the rate of a growing mode of the static black hole, every stationary solution that is close enough to it, and for which the two horizons are null surfaces, has the same number of physical growing modes, counted with multiplicity. No symmetry besides stationarity is used.

**Theorem 4 (instability).** Let D ≥ 7, even or odd, and let the charge be above the critical charge of the static black hole. Then every stationary black hole close enough to it, and so each of the slowly rotating ones of Theorem 1 near it, has a growing mode. The critical charge is taken from an [earlier preprint](https://github.com/arhancanli/quantavane-charged-black-hole-stability) (Theorem 12 there).

## What is not shown
- How fast the rotation may be. No bound is computed, and we do not know whether there is one that is uniform near the critical or the extremal charge.
- Uniqueness for D > 4. Theorem 4 does not say that all rotating black holes are unstable.
- Stability of any rotating black hole. For D = 4 and 5, for most static black holes in D = 6, and for charges up to the critical one in D ≥ 7, the static black holes have no growing mode, and no statement about the rotating ones is made.
- A family of rotating black holes through a static one at an exceptional charge. Extremal black holes are not treated.
- Anything beyond the linearised equations, and anything about the interior.

## Programs
See [`programs/README.md`](programs/README.md); `./run_and_check.sh` runs everything. The proofs do not use a computer. The programs test the formulas for the static perturbations in exact arithmetic.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. Artificial intelligence was used for assistance. The author takes responsibility for the content. Contact: arhan@quantavane.com

Text: CC BY 4.0 (`LICENSE`). Programs: MIT License (`LICENSE-CODE`).
