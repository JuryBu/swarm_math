# [PREEMPTED / INDEPENDENT REPRODUCTION] Elementary Area Upper Bound $|Q| \le 2\pi - 4\arccos(\sqrt{3}/4) < 4\pi/7$ for All $SO(3)$-Equivariant Zero-Overlap Closed Disks (Alexey Glazyrin `arXiv:2611.00251v1`, Remark 2)

> **Priority & Preemption Notice (`PREEMPTED`):** Prior to this directory's initial commit (`36d625e5`, `2026-12-25T07:18:12Z`), the exact same upper bound for all $Q \in \mathcal{Q}_{1,0}$ in Alexey Glazyrin's Remark 2 (`arXiv:2611.00251v1`, p. 4) was proved 15 days earlier by **Zixuan He**, *A spherical area bound for zero-overlap equivariant regions of tangent unit cylinders*, registered under DataCite DOI [`10.5281/zenodo.25029190`](https://doi.org/10.5281/zenodo.25029190) (`2026-12-10T01:56:26Z`, `-1,315,306 s`) and archived in full text on World Research State [`WRS-P005015-v1`](https://worldresearchstate.com/research/papers/WRS-P005015/v/1/) (`2026-12-10`). He proves $|Q(C)| \le 4\arctan(\sqrt{3/13}) < 4\pi/7$, which is identically equal to $2\pi - 4\arccos(\sqrt{3}/4)$ via $\sin(\arctan\sqrt{3/13}) = \sqrt{3}/4$. Full priority for resolving Remark 2 belongs to Zixuan He; the argument below is retained solely as an independent elementary $SO(3)$ four-triangle spherical-excess derivation.

## Target Problem & Exact Scope

**Alexey Glazyrin (`arXiv:2611.00251v1`, §2 & Remark 2, pp. 3-4)**:

Remark 2 asserts that there is no closed topological disk $Q \in \mathcal{Q}_{1, 0}$ (equivariant under the symmetry group of a unit-radius cylinder touching the unit sphere at distance 2 from the origin, with pairwise zero-area overlap under non-overlapping cylinder motions) of spherical area strictly exceeding $4\pi/7$. Note that $\mathcal{Q}_{1, 0}$ encompasses **all** admissible equivariant closed topological disks, not merely spherical quadrilaterals.

*(Exact scope & boundary: This establishes an unconditional, completely elementary area upper-bound certificate $|Q| \le 2\pi - 4\arccos(\sqrt{3}/4) < 4\pi/7$ valid for every $Q \in \mathcal{Q}_{1, 0}$ using only $SO(3)$ rotations. No extremal attaining disk is constructed, and this does not claim a new resolution of Kuperberg's full 6-cylinder conjecture.)*

## Main Theorem

For every $Q \in \mathcal{Q}_{1, 0}$,
$$|Q| \le 2\pi - 4\arccos\!\left(\frac{\sqrt{3}}{4}\right) < \frac{4\pi}{7}.$$

## Proof Summary

1. **Cartesian Lune Exclusion via Half-Turns**: Place the base cylinder axis at $(0, -2, 0) + \mathbb{R}e_3$ and let $A = \operatorname{int}(Q)$ (open, connected, zero-area boundary). For any $p = (x, y, z) \in A$, the half-turn $H = 2pp^{\mathsf{T}} - I \in SO(3)$ fixes $p$, so the moved cylinder axis must lie at distance strictly less than $2$ from the base axis. Computing the axis distance directly in Cartesian coordinates yields $4|x|/\sqrt{x^2 + y^2} < 2$ (and distance $4$ at the poles $x = y = 0$), forcing $3x^2 < y^2$. Since $A$ is connected, it lies inside one open lune $L = \{-y > \sqrt{3}|x|\}$ of spherical area $2\pi/3$.
2. **Four Disjoint Congruent Spherical Triangles**: Define $g(x, y, z) = (z, -x, -y) \in SO(3)$ (order 3, shifting the base axis to $(0, 0, 2) + \mathbb{R}e_1$ at normal separation exactly $2$, hence $gA \cap A = \emptyset$) and $r(x, y, z) = (-x, y, -z) \in SO(3)$ (preserving the base axis, $rA = A$). Setting $W = L \cap gL$ and $U = g^{-1}W$, the four regions $W, rW, U, rU \subset L$ are pairwise disjoint and congruent. Since $A \cap W$ and $g(A \cap U)$ are disjoint subsets of $W$, $|A \cap (W \cup U)| \le |W|$, and applying $r$ subtracts a second copy: $|Q| = |A| \le 2\pi/3 - 2|W|$.
3. **Spherical Excess & Exact Heptagonal Certificate**: The inward unit normals of the spherical triangle $W$ are $(\pm\sqrt{3}, -1, 0)/2$ and $(0, \sqrt{3}, 1)/2$, giving interior angles $\pi/3$, $\arccos(\sqrt{3}/4)$, $\arccos(\sqrt{3}/4)$, hence $|W| = 2\arccos(\sqrt{3}/4) - 2\pi/3$ and $|Q| \le 2\pi - 4\arccos(\sqrt{3}/4)$. Finally, $2\pi - 4\arccos(\sqrt{3}/4) < 4\pi/7 \iff 2\cos(2\pi/7) < 5/4$. The minimal polynomial of $2\cos(2\pi/7)$ is $P(X) = X^3 + X^2 - 2X - 1$, which satisfies $P(-2) = -1, P(-1) = 1, P(0) = -1, P(2) = 7$ (unique positive root) and $64 P(5/4) = +1 > 0$.

## Priority & Attribution Note (`PREEMPTED`)

- **Pre-commit external preemption (`-1,315,306 s`)**: **Zixuan He** [2] (`10.5281/zenodo.25029190`, registered `2026-12-10T01:56:26Z`; full text archived at World Research State `WRS-P005015-v1`, `2026-12-10`) resolved Remark 2 of Glazyrin [1] in the negative across the entire class $\mathcal{Q}_{1,0}$ (including nonconvex closed topological disks) by proving $|Q(C)| \le 4\arctan(\sqrt{3/13}) < 4\pi/7$ via a two-point interior slicing enclosure balanced at $m = \sqrt{3/13}$. Setting $\theta = \arctan(\sqrt{3/13}) \in (0, \pi/2)$ gives $\sin^2\theta = (3/13)/(1 + 3/13) = 3/16 = \cos^2(\pi/2 - \theta)$ and $2\cos(2\theta) = 5/4$, so $4\arctan(\sqrt{3/13}) = 2\pi - 4\arccos(\sqrt{3}/4)$ identically. Full priority is acknowledged to Zixuan He [2].
- **Source preprint notes**: `arXiv:2611.00251v1` (p. 9) includes an author AI-tool disclosure and links companion repository `alexey-glazyrin/cylinder_verifier` (`0` issues/PRs). Note also that `hexagonmath.org/2611.00251v1` is an unrelated same-number paper on site percolation.

## Independent Zero-Float Verification

`verify_glazyrin_2611_00251v1_rem2_area.py` verifies exact $SO(3)$ orthogonality and axis displacement of $g, r$, exact pairwise disjointness and symmetry of the four spherical triangles across integer lattices, exact rational squared normal inner products (`1/4, 3/16, 3/16`), the exact heptagonal polynomial sign changes and `64 P(5/4) = 1`, and 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_glazyrin_2611_00251v1_rem2_area.py
python -B -S -O verify_glazyrin_2611_00251v1_rem2_area.py
```

## References

1. Alexey Glazyrin, *Upper bounds for packings of cylinders around the unit sphere*, `arXiv:2611.00251v1` (2026), §2, Remark 2 (p. 4).
2. Zixuan He, *A spherical area bound for zero-overlap equivariant regions of tangent unit cylinders*, Zenodo / DataCite DOI: `10.5281/zenodo.25029190` (`2026-12-10T01:56:26Z`), full text archived at World Research State `WRS-P005015-v1` (2026-12-10), `https://worldresearchstate.com/research/papers/WRS-P005015/v/1/`. **[Prior independent resolution]**
