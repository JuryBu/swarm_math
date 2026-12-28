# Conjecture 3.8 of Graffeo–Lella (`arXiv:2601.16765v2`): Full-Parameter Classification of Generically Reduced Elementary Components for Nested Hilbert Schemes $((1,s),(1,k,2))$

## Result Summary

This directory contains a complete, all-parameter proof over $\mathbb{C}$ of **Conjecture 3.8** of Michele Graffeo and Paolo Lella, *Components of the nested Hilbert scheme of few points* (`arXiv:2601.16765v2`):

- **Exact If-and-Only-If Classification:** For every integer $n \ge 4$ and every realizable nesting $\underline{\mathbf{h}} = ((1,s), (1,k,2))$ ($2 \le k \le n$, $0 \le s \le k$), the translated Hilbert–Samuel stratum closure $V_{\underline{\mathbf{h}}} = \overline{H^n_{\underline{\mathbf{h}}}} \times \mathbb{A}^n$ is a generically reduced elementary component of $\mathrm{Hilb}^{(1+s, k+3)}(\mathbb{A}^n)$ **if and only if**
  $$
  4 \le k \le n \qquad \text{and} \qquad 2 \le s \le k - 2.
  $$
- **Uniform Diagonal Quadratic Pencil & Dual Evaluation Flag Proof (Sufficiency):**
  - Via projection graph charts identifying the nested Hilbert functor with $n-k$ copies of the tautological rank-$(k+3)$ bundle over dimension $k$, the problem reduces cleanly to embedding dimension $k$.
  - On the dense open locus of regular pencils with simple spectrum, we take the explicit rational diagonal quadric pencil $Q = \frac{1}{2}\sum y_i^2$, $P = \frac{1}{2}\sum t_i^2 y_i^2$ ($t_i = i$) paired with the dual polynomial evaluation flags $U = \{(f(t_j)) : \deg f < s\}$ and $K = U^\perp = \{(g(t_j)/p'(t_j)) : \deg g < k-s\}$.
  - Weight $-1$ nested ideal maps reduce to two symmetric cubic tensors $(F, G)$ parametrized by $(b, c, r)$ together with $(h, A, D)$ subject to the compatibility equation $(*)$ (with $W \cap \mathrm{Sym}^2 U = 0$ on the interior flag ensuring uniqueness of the shorter graph $H_u$ from $(F,h)$). Setting $f = g = T - t_i$ produces the uniform nonzero Cauchy-residue pivot $2t_i / p(-t_i) \neq 0$ killing every $c_i$, coordinate restrictions kill $h|_K$, and a four-column Vandermonde block $(1, t, t^2, t^3)$ forces $r = 0$ for all $k \ge 4$, proving $\dim \mathsf{T}^{=-1} = k$ (pure translations) and $\mathsf{T}^{\le -2} = 0$.
  - Computing the exact nonnegative tangent dimension $2(\binom{k+1}{2}-2) + s(k-s) = \dim H$ shows the full tangent dimension equals $\dim H + k = \dim V$, establishing regularity of the local ring and hence generic reducedness and uniqueness of the elementary component $V$.
- **Explicit General-Point Nontranslation Tangents (Necessity):** On every complementary stratum ($s \in \{0, 1, k-1, k\}$ and $k \in \{2, 3\}$), we exhibit explicit nonzero weight $-1$ nested tangent vectors with $b = 0$ at a **general** point, ruling out $V$ as a generically reduced elementary component via Graffeo–Lella Theorem 2.14.

**Attribution:** For the lowest interior point $(n,k,s)=(4,4,2)$, Giovenzana–Giovenzana–Graffeo–Lella (`arXiv:2507.02789v1`, Theorem C and Theorem 6.2) already proved that $V$ is a generically reduced elementary component with reduced model $\mathrm{Gr}(2,4)\times\mathrm{Gr}(2,10)\times\mathbb{A}^4$. Graffeo–Lella (`arXiv:2601.16765v2`) established existence of a primitive elementary component for $k=n$ (Theorem A / Theorem 3.6), the nested TNT criterion (Theorem 2.14), and finite-range verification for $n \le 15$ (Proposition 3.9). The contribution here is the uniform all-parameter proof over $\mathbb{C}$ via the transverse diagonal pencil and dual evaluation flags, the full boundary necessity constructions at general points, and the vector-bundle projection chart reduction to arbitrary ambient dimension $n \ge k$.

## Contents

- [`proof.md`](proof.md): Self-contained proof over $\mathbb{C}$ including transparent attribution to `2507.02789v1` Thm. C/6.2 and `2601.16765v2` Thm. 2.14 / Thm. A / Prop. 3.9, vector-bundle reduction, explicit $\mathrm{Hom}(U, W\cap\mathrm{Sym}^2 U)$ uniqueness analysis, Cauchy-residue pivot elimination, local-ring regularity, and boundary necessity.
- [`verify_graffeo_nested_hilb_tnt.py`](verify_graffeo_nested_hilb_tnt.py): Primary zero-dependency pure Python 3.9 exact verifier (two independent rational elimination routes—primal ideal syzygy Hom matrix vs dual reduced cubic-tensor matrix—across `20` parameter triples covering all `15` interior points for $k = 4 \dots 8$, extra ambient check $(n,k,s)=(8,4,2)$, all `4` boundary cases at $k=4$, and `37` single-line physical mathematical mutation tests).
- [`verify_graffeo_nested_hilb_referee.py`](verify_graffeo_nested_hilb_referee.py): Independent zero-shared-code clean-room Python 3.9 exact verifier from raw divided-power normal forms and first-order coordinate matrix commutators $[X_i, X_j]=0$ (`66` complete graded Hom kernels over $\mathbb{Q}$ across weights $(-3,-2,-1,0,+1)$ for every $k = 2 \dots 7$, every $s = 0 \dots k$, both $n=k$ and lifted $n=\max(k+1,4)$, plus residue/Vandermonde/boundary identities and `38` single-line physical mathematical mutation tests).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_graffeo_nested_hilb_tnt.py
python -B -S -O verify_graffeo_nested_hilb_tnt.py

python -B -S verify_graffeo_nested_hilb_referee.py
python -B -S -O verify_graffeo_nested_hilb_referee.py
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_graffeo_nested_hilb_tnt.py` | `86666d6603fbd3e2425d8b51c10bdb0d8b57d6a89abe18557117c99654c39084` | `f224b72e79e07b3c` | `37/37` |
| `verify_graffeo_nested_hilb_referee.py` | `ea0af91a0c4f31f63ce1406eff863e93ac0428881d1dd98155da75f7c9c2c1c2` | `24630b2cb18199b2` | `38/38` |

Total single-line physical mutations killed across both independent verifiers: **`75/75`**.
