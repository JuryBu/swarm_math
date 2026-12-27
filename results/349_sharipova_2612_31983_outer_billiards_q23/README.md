# Affirmative Resolution of Sharipova's Question 2.3 on 4-Periodic Multidimensional Outer Billiards (`arXiv:2612.31983v1`)

## Target Problem
- **Source**: Anastasiia Sharipova (Stanford University), *Ivrii's Conjecture for 3-periodic multidimensional outer billiards*, `arXiv:2612.31983v1` (`math.DS` / `math.SG`, submitted 19 December 2026, 5 pages; Section 2, p. 4, Question 2.3).
- **Question 2.3**: *Is it possible that for some $z \in \partial X$ there is at least two 4-periodic trajectories passing through $z$?* (where $X \subset (\mathbb{R}^{2n}, \omega)$ is a compact strictly convex body with $C^\infty$ boundary $\partial X$).

## Main Result
**Theorem 1.** *For every even dimension $2n \ge 4$, there exists a compact, uniformly strongly convex (in particular strictly convex) body $X_{2n} \subset (\mathbb{R}^{2n}, \omega)$ with $C^\infty$ boundary $\partial X_{2n}$ and a boundary point $\tilde{z}_1 = 0 \in \partial X_{2n}$ through which there pass two distinct positively oriented primitive $4$-periodic outer billiard trajectories with pairwise disjoint exterior vertex sets (and collinear overlapping first edges $[-2, 2] \subset [-4, 4]$ centered at $\tilde{z}_1 = 0$).*

This establishes a sharp dimensional dichotomy between $2n = 2$ (where Sharipova [12] proved boundary-point uniqueness for smooth strongly convex bodies) and every higher even dimension $2n \ge 4$.

## Files
- `proof.md`: Complete constructive proof via exact integer 7-point symplectic witness, isometric symplectic inclusion $\iota : \mathbb{R}^4 \hookrightarrow \mathbb{R}^{2n}$, sharp separation $300 g_p(\tilde{P}_q) \le -281 < -75$, explicit $C^\infty$ cutoff sum $F_{2n}$ with strictly positive boundary Hessian everywhere on $\partial X_{2n}$, and prior-art boundaries (including Berezovik-Bialy self-polar bodies and ellipsoids).
- `verify_sharipova_q23.py`: Self-contained pure Python 3.9+ stdlib-only exact rational verifier (zero floats, zero bare `assert`, pure 7-bit ASCII, pure LF, `<=115` cols, zero `/`, `\`, `**`). Verifies all `7` contact points, `8` distinct exterior vertices, restricted symplectic tangent kernels, all `42` off-diagonal supporting-hyperplane pairings (`[-17, -1]`) and exact quadratic values (sharp max `-281` at `(4,7)` and `(7,4)`), interior point `(-2,1,2,-1)` values (`<= -885`), finite-difference gradients & Hessians, all `127` nonempty boundary active masks, symplectic embedding in dimensions `4, 6, 8, 10, 22`, `12` built-in parametric negative controls, and `10/10` true-source physical mutants under both normal and `-O` modes.

## Verification
```sh
python -B -S verify_sharipova_q23.py
python -B -S -O verify_sharipova_q23.py
```
Both runs exit `0` with identical byte-for-byte stdout and `10/10` physical mutants killed.

## Priority & Attribution Note

- **External Priority Audit (verified 2026-12-27 UTC)**: Across arXiv, OpenAlex (including forward-citation graphs), DataCite/Figshare, Zenodo, OpenAIRE, aiXiv, GitHub (watched AI repositories, issue trackers, and AFTD), HexagonMath, Palomar, AIRR, IsItSolved, MathDB, MathOverflow/Math.SE, ColdHarvest, Expositions, and ClosedMath, no prior or competing resolution of Sharipova's Question 2.3 (`arXiv:2612.31983v1`, posted `2026-12-19T05:54:38Z`) was found prior to commit `747140a7fc43` (`2026-12-25T16:59:48Z`). Adjacent December 2026 records—including `We-Solve/research#1292` (`2026-12-26T08:22:20Z`, auditing Sharipova's 3-periodic theorem only), Y. Shmalo (`10.5281/zenodo.25169691`, outer contact billiards in $\mathbb{RP}^3$), and S. Bouchebaba (`10.5281/zenodo.25591494`, shortest inner billiard orbits in bodies of constant width)—address distinct problems.
- **Classical Attribution**: The planar ($2n = 2$) boundary-point uniqueness obstruction cited as `[12]` above is A. Sharipova, *Ivrii's conjecture for some cases in outer and symplectic billiards*, *Discrete Contin. Dyn. Syst.* **45** (2025), no. 3, 896–907, DOI `10.3934/dcds.2024117`. Characteristic outer billiard reflection in $(\mathbb{R}^{2n}, \omega)$ is due to S. Tabachnikov, *Dual billiards*, *Russian Math. Surveys* **48** (1993), no. 6, 81–109, DOI `10.1070/RM1993v048n06ABEH001092`, and the contrasting continuum of 4-periodic orbits on symplectically self-polar bodies appears in M. Berezovik and M. Bialy, *Outer billiards of symplectically self-polar convex bodies*, *Math. Ann.* **394** (2026), no. 1, Art. 5, DOI `10.1007/s00208-026-03400-0` (`arXiv:2501.12165v2`).
