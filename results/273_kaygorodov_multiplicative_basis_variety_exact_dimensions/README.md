# Exact Dimensions of Complex Multiplicative-Basis Algebra Varieties for All $n$ via Cyclic Fourier Differential Rank (Kaygorodov-Khudoyberdiyev-Yusupov `arXiv:2612.38449v1`, Conjecture 3)

> **External Priority Concession (`PREEMPTED`) & Methodological Note**:
> Conjecture 3 of Kaygorodov, Khudoyberdiyev, and Yusupov (`arXiv:2612.38449v1`, p. 30) was **resolved earlier** by GitHub user **`minimumnz`** in [`khudoyberdiyevabror/MBMath#1`](https://github.com/khudoyberdiyevabror/MBMath/issues/1) (*"Conjectures 3 and 10: sharpness of Proposition 37 and a counterexample to strict degeneration"*, posted **`2026-12-24T04:42:42Z`**, `-102,678 s` / `28h 31m 18s` prior to our commit `f7e696a` at `2026-12-25T09:14:00Z`) using orthogonal idempotents $e_i^2 = e_i$ (general/commutative) and a star-bracket anticommutative witness ($[e_0, e_j] = j e_j$, $[e_1, e_j] = e_0$). Full priority for resolving Conjecture 3 belongs to `minimumnz`. Our record (alongside earlier internal sibling directory `results/93_kaygorodov_2612_38449_multiplicative_basis_conj3_conj10`) is retained solely as an **independent alternative proof** diagonalizing the cyclic type $k(i,j) \equiv i + j \pmod n$ via root-of-unity discrete Fourier modes $\lambda_{ij} = \omega^j - \omega^i$. See also the subsequent independent preprint by Henry Chan Jung (`10.5281/zenodo.25637224`, v1 posted `2026-12-25T17:41:46Z`, `+30,466 s` after `f7e696a`).

## Target Problem & Exact Scope

**Ivan Kaygorodov, Abror Khudoyberdiyev, and Ramziddin Yusupov (`arXiv:2612.38449v1`, p. 30, Conjecture 3)**:
Determine the exact Zariski dimension of the variety of $n$-dimensional complex algebras (general for $n \ge 2$, commutative for $n \ge 2$, and anticommutative for $n \ge 3$) admitting a multiplicative basis, and the codimension in the anticommutative variety for $n \ge 4$.

*(Exact scope & boundary: We prove all three exact dimension formulas **unconditionally for every $n$** over $\mathbb{C}$ (and any algebraically closed field of characteristic $0$): $\dim \mathcal{M}_n^{\mathrm{gen}} = 2n^2 - n$ ($n \ge 2$), $\dim \mathcal{M}_n^{\mathrm{comm}} = (3n^2 - n)/2$ ($n \ge 2$), and $\dim \mathcal{M}_n^{\mathrm{anti}} = (3n^2 - 3n)/2$ ($n \ge 3$, codimension $n(n-1)(n-3)/2$ for $n \ge 4$). We explicitly note that the authors already handled $n = 2, 3$ in p. 31 and established the 2D degeneration and orthogonal-idempotent direct-sum mechanism on p. 37, which already yields general non-closedness for all $n$; our contribution is the complete all-$n$ sharp lower-bound proof matching Proposition 37's upper bound, plus the concise nonzero-spectrum semisimplicity Jordan-block explanation. No claim is made about closedness of the commutative/anticommutative subvarieties.)*

## Complete All-$n$ Proof (Cyclic Type & Fourier Kernel Triviality)

Fix a multiplication type $k(i, j)$ and scalar space $V$ (dimension $n^2$, $n(n+1)/2$, or $n(n-1)/2$ respectively). Since diagonal basis rescaling contributes an $n$-dimensional fiber to the base-change map $\Phi : \mathrm{GL}_n(\mathbb{C}) \times V \to \mathbb{C}^{n^3}$ and there are finitely many types, $\dim \overline{\mathrm{Im}\,\Phi} \le n^2 + \dim V - n$ (Proposition 37).

To prove the matching lower bound in characteristic $0$, choose the **cyclic type** $k(i, j) = i + j \pmod n$. Differentiating $\Phi$ at $(I, \lambda)$ with tangent $(X, \eta)$ splits along shift diagonals $y_r(t) := X_{t+r, t}$ ($r \in \mathbb{Z}/n\mathbb{Z}$):
- Along $r = 0$, arbitrary diagonal entries $X_{ii}$ determine $\eta_{ij} = \lambda_{ij}(X_{ii} + X_{jj} - X_{i+j, i+j})$, preserving both symmetry classes.
- Along each nonzero shift $r \ne 0$, the differential vanishes in the quotient by $V$ iff $y = y_r$ satisfies the homogeneous system
  $$\lambda_{ij}\, y(i + j) = \lambda_{i+r, j}\, y(i) + \lambda_{i, j+r}\, y(j) \qquad (\forall i, j \in \mathbb{Z}/n\mathbb{Z}).$$

1. **General & commutative ($n \ge 2$)**: Take $\lambda_{ij} \equiv 1$. The equation reads $y(i + j) = y(i) + y(j)$ on $\mathbb{Z}/n\mathbb{Z} \to (\mathbb{C}, +)$, whence $n y(1) = y(n) = 0$ and $y \equiv 0$. Thus every nonzero shift has trivial kernel, giving differential rank $n^2 + \dim V - n$, i.e. $2n^2 - n$ (general) and $(3n^2 - n)/2$ (commutative).
2. **Anticommutative ($n \ge 3$)**: Fix a primitive $n$-th root of unity $\omega$ and take $\lambda_{ij} = \omega^j - \omega^i$ (skew-symmetric). Set $\zeta = \omega^r \ne 1$ and expand $y(t) = \sum_{k \in \mathbb{Z}/n\mathbb{Z}} h_k \omega^{kt}$. Comparing the $\omega^{ai + bj}$ Fourier coefficient on both sides yields:
   $$\delta_{b, a+1} h_a - \delta_{a, b+1} h_b = \delta_{b, 1} h_a - \zeta \delta_{b, 0} h_{a-1} + \zeta \delta_{a, 0} h_{b-1} - \delta_{a, 1} h_b.$$
   - Evaluating at $(a, b) = (0, 1)$ gives $h_0 = 0$.
   - Evaluating at $(k, k+1)$ for $k \notin \{0, 1, -1\}$ gives $h_k = 0$.
   - Evaluating at $(2, 1)$ and $(-1, 0)$ yields $h_1 = -h_2$ and $h_{-1} = -\zeta h_{-2}$. For $n \ge 4$, both $h_2$ and $h_{-2}$ already vanish (even at $n=4$ where $2 \equiv -2$), forcing $h_1 = h_{-1} = 0$. For $n = 3$, the two relations combine to $(1 - \zeta) h_1 = 0$, also forcing $h_1 = h_2 = 0$.
   Hence $y \equiv 0$ for every $r \ne 0$, proving differential rank $(3n^2 - 3n)/2$ for all $n \ge 3$ and codimension $n^2(n-1)/2 - (3n^2 - 3n)/2 = n(n-1)(n-3)/2$ for $n \ge 4$. $\square$

## Independent Zero-Float Verification

`verify_kaygorodov_mult_basis_dims.py` performs exact prime-field Gaussian elimination over small primes $p \equiv 1 \pmod n$ for every $n \in \{2, \dots, 9\}$ and every nonzero shift $r \in \{1, \dots, n-1\}$ certifying full column rank $n$ for both $\lambda \equiv 1$ and skew $\lambda_{ij} = \omega^j - \omega^i$ ($n \ge 3$), verifies exact dimension and codimension identities, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

## References

1. Ivan Kaygorodov, Abror Khudoyberdiyev, and Ramziddin Yusupov, *Algebras with a multiplicative basis: $2$-dimensional algebras, embeddings, and open questions*, arXiv:2612.38449v1 [math.RA], December 23, 2026, 40 pp., doi:10.48550/arXiv.2612.38449 (Conjecture 3, p. 30; Proposition 37, p. 31; direct-sum mechanism, p. 37).
2. `minimumnz`, *Conjectures 3 and 10: sharpness of Proposition 37 and a counterexample to strict degeneration*, `https://github.com/khudoyberdiyevabror/MBMath/issues/1`, posted December 24, 2026 (`2026-12-24T04:42:42Z`; prior full resolution of Conjecture 3).
3. Henry Chan Jung, *Dimensions of the varieties of algebras with a multiplicative or quasi-multiplicative basis*, Zenodo preprint, v1 December 25, 2026 (`2026-12-25T17:41:46Z`), doi:10.5281/zenodo.25637224 (concept doi:10.5281/zenodo.25637223).
