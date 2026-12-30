# Syndetic Insertion and Actions Without Stationary Radon Measures

## Problem Source
- **Paper**: Mohammedsaid Alhalimi, Tom Hutchcroft, Minghao Pan, Omer Tamuz, and Tianyi Zheng, *Infinite stationary measures of co-compact group actions*, *Bulletin of the London Mathematical Society* **57** (2025), no. 12, 4096–4110, DOI: `10.1112/blms.70198`, `arXiv:2410.23600v3`.
- **Target**: **Section 1.3 Open Question** (pp. 4–5 of arXiv v3) — asking whether co-compactness is necessary for the existence of nonzero stationary Radon measures on locally compact Hausdorff group spaces for *every* countably infinite discrete group (beyond the virtually nilpotent and non-abelian free examples in Propositions 1.3–1.4).

## Main Results
Let $G$ be an arbitrary countably infinite discrete group (requiring no element of infinite order, no free subgroup, and no cyclic quotient; covering infinite torsion groups, Kazhdan's property (T) groups, and infinite simple groups alike).
1. **Universal Non-Co-Compact Obstruction (Main Theorem)**:
   For any prescribed countable family of semigroup-nondegenerate probability laws on $G$ (without symmetry or moment assumptions), there exists a single nonempty, zero-dimensional, locally compact, second countable, $\sigma$-compact Hausdorff space $X$ with a continuous $G$-action by homeomorphisms that is **not co-compact** and admits **no nonzero stationary positive Radon measure** for any law in the family (ruling out atomic and nonatomic, finite and infinite Radon measures alike).
2. **Simultaneous Finite-Support Strengthening**:
   When $G$ is finitely generated, the same space $X$ can simultaneously exclude **all** (uncountably many) nondegenerate finitely supported laws on $G$, symmetric or asymmetric.
3. **Syndetic Insertion Lemma & Compact Superharmonic Test Classes**:
   - Separating finite-conjugacy-class bad differences via their finite-index centralizer intersection $H$ and applying simultaneous convex-hull avoidance (or Neumann's coset-covering lemma) produces blocks $Px_j \subset H$ of size $L = 8\Delta$ with fiber-injective points; a self-contained Lovász Local Lemma plus compactness yields a **left-syndetic** collision-free reserve $S$ preserving $U \times (E \cup S) \times V \hookrightarrow G$.
   - Pointwise compactness of normalized positive superharmonic functions (and of joint $(\mu, f)$ pairs over nonempty simplices with $q \ge |A|$) extracts finite reserve blocks $T \subset S$ achieving uniform mass $>1$ across each compact class.
   - Reverse-ordered layer assembly $B_n = A_n \cdots A_1$ with permanent finite-prohibition witnesses $B_{n+1} \not\subset FB_n$ builds an invariant Stone open subspace $X = \bigcup_{n,g} gK_n$ that is non-co-compact yet forces $\lambda(gK_n) = 0$ for every stationary positive Radon measure $\lambda$.

## Contents & Independent Verification
- `manuscript.md`: Complete, self-contained proof incorporating all independent referee refinements (explicit forward-translate attribution to Alhalimi et al. [1, §3.4 / Lem. 3.5] and reverse-ordered injective-layer precedent of Matui–Rørdam [2, Lem. 4.2, Prop. 4.3], explicit uniform left action & inverse indicator convention for simultaneous avoidance plus Neumann [4] remark, and nonempty parameter family indexing $q \ge |A|$).
- `verify_stationary_radon.py`: Primary offline pure Python 3.9+ stdlib verifier (testing fiber injectivity, conflict degree bounds, left-syndetic transversal construction, exact rational LLL inequalities, biased superharmonic test mass & Stone open space axioms, plus single-line physical mutations via `--mutate`).
- `independent_verify_stationary_radon.py`: Zero-shared-code independent verifier written from scratch directly from `manuscript.md` (10,086 exact $S_3$ fiber audits, $S_3 \times D_\infty$ infinite affine slices, $S_3 \times C_{96}$ syndetic transversal, exhaustive 4096-state LLL conditional probability verification, biased random walk superharmonic tests, 4-slot permanent prohibition layer dynamics, and `34/34` single-line physical mutations via `--mutate`).

```bash
python -B -S verify_stationary_radon.py
python -B -S -O verify_stationary_radon.py
python -B -S verify_stationary_radon.py --mutate
python -B -S independent_verify_stationary_radon.py
python -B -S -O independent_verify_stationary_radon.py
python -B -S independent_verify_stationary_radon.py --mutate
```
