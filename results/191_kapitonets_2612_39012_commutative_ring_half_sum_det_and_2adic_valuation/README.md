# Division-Free Commutative-Ring Extension and Exact 2-Adic Valuation Law for the Half-Sum Matrix (`arXiv:2612.39012v1`)

## Target Problem & Exact Scope

In **Kirill V. Kapitonets**, *On a Representation for the Half-Sum of Products* (`arXiv:2612.39012v1`, Dec 2026), Theorem 1 expresses the determinant of the stepped matrix $(A_k(t, v))_{ij} = t_i$ ($i=j$), $v_i$ ($i<j$), $-v_i$ ($i>j$) as $\frac{1}{2}(\prod(t_j+v_j) + \prod(t_j-v_j))$ over rings in which $2$ is invertible.

We remove the invertibility restriction on $2$ across all commutative unital rings and give the exact $2$-adic valuation law:

1. **Universal Commutative-Ring Identity (Including $\operatorname{char}(R)=2$ and $\mathbb{Z}/2^s\mathbb{Z}$)**:
   Over any commutative unital ring $R$,
   $$\det A_k(t, v) = E_k(t, v) := \sum_{\substack{J \subseteq \{1,\dots,k\} \\ |J| \text{ even}}} \Bigl(\prod_{i \in J} v_i\Bigr)\Bigl(\prod_{i \notin J} t_i\Bigr),$$
   proved division-free in the universal polynomial ring $\mathbb{Z}[t_1,\dots,t_k,v_1,\dots,v_k]$ via multilinearity and the integer Pfaffian recursion $\operatorname{Pf}(K_{2\ell}) = 1$ (with odd skew-symmetric determinants vanishing). In characteristic $2$, $A_k = \operatorname{diag}(t_i + v_i) + v \mathbf{1}^\top$ gives the exact rank-one specialization $\det A_k = \prod d_i + \sum_i v_i \prod_{j\neq i} d_j$ without requiring invertible $d_i$.
2. **Exact $2$-Adic Valuation Law with Equal-Valuation Cancellation**:
   For integer $t_i$ and $v = \mathbf{1}$, set $a = \prod(t_i+1)$ and $b = \prod(t_i-1)$. If $v_2(a) \neq v_2(b)$, then $v_2(\det A_k) = \min(v_2(a), v_2(b)) - 1$; if $v_2(a) = v_2(b) = \ell < \infty$, then $v_2(\det A_k) = \ell - 1 + v_2(a/2^\ell + b/2^\ell)$. In particular, for $t_i = 2^{b_i}$ with a unique minimum $b_i > 0$, $v_2(\det A_k) = 0$ for even $k$ and $\min b_i$ for odd $k$.

## Verification

Run `python -B -S verify_commutative_ring_det_2adic.py` and `python -B -S -O verify_commutative_ring_det_2adic.py` (standard library only, exact integer cofactor vs. even-odd recursion, characteristic-2, mod-$2^n$, and exhaustive $2$-adic valuation checks, 10 physical source-level mutations verified and rejected in both modes).

## Priority & Attribution Note

- **Author Name & Bundled Lean 4 Formalization in `arXiv:2612.39012v1`**: In the source manuscript by **Kirill V. Kapitonets** (`arXiv:2612.39012v1`, listed in surname-first order as `Kapitonets Kirill` in arXiv metadata), Section 2 (p. 2) states Theorem 1 under the hypothesis that $2$ is invertible in $R$, and Corollary 3 (pp. 3--4) states the even-degree elementary symmetric polynomial specialization over $\mathbb{Q}[x_1, \dots, x_k]$. At the same time, Section 5 (p. 4) and the accompanying Lean 4 file bundled in the arXiv source archive (`MatrixCosGeneral_2.lean`, theorem `two_mul_det_matA`) already establish the multiplied identity $2 \det A_k(T, V) = \prod_{j=1}^k (T_j + V_j) + \prod_{j=1}^k (T_j - V_j)$ over an arbitrary commutative ring (`[CommRing R]`) without assuming $2$ is invertible.
- **Scope of This Extension**: Because multiplication by $2$ annihilates or loses precision in rings with $2$-torsion (such as $\operatorname{char}(R) = 2$ or $R = \mathbb{Z}/2^s\mathbb{Z}$), `two_mul_det_matA` does not directly evaluate $\det A_k$ inside $2$-torsion rings. Claim 1 above records the division-free even-subset expansion $\det A_k(t, v) = E_k(t, v)$ valid directly in every commutative unital ring $R$ together with its characteristic-$2$ rank-one specialization, while Claim 2 establishes the exact $2$-adic valuation law (including equal-valuation cancellation and the $t_i = 2^{b_i}$ parity-tower formula).

## References

1. Kirill V. Kapitonets, *On a Representation for the Half-Sum of Products* (including accompanying Lean 4 formalization `MatrixCosGeneral_2.lean`), `arXiv:2612.39012v1`, December 22, 2026. https://arxiv.org/abs/2612.39012v1
