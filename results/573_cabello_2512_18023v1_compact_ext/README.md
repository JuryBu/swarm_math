# Refutation of Injectivity and Surjectivity for the Adjoint Map on First Compact $\operatorname{Ext}$ (`arXiv:2512.18023v1` / *JPAA* 230, Problem 4)

## Result Summary

This directory contains a complete resolution (over both $\mathbb{R}$ and $\mathbb{C}$) of **Problem 4** in Félix Cabello Sánchez, Jesús M. F. Castillo, Alberto Salguero-Alarcón, and Nazaret Trejo-Arroyo, *Derived functors associated to the ideal of compact operators in Banach spaces* (`arXiv:2512.18023v1`, *Journal of Pure and Applied Algebra* **230**(10) (2026), 108342, §5.2): the adjoint transformation $D : \operatorname{Ext}^1_{\mathfrak{K}}(X, Y) \to \operatorname{Ext}^1_{\mathfrak{K}}(Y^*, X^*)$ is in general **neither injective, nor surjective, nor an isomorphism**, and both failures can occur simultaneously for a single pair of separable Banach spaces.

- **Coefficient-Change Transposition Theorem:** Under the canonical isometric compactness-preserving bilinear transposition $\mathsf{T} : \mathcal{K}(B, Y^{**}) \xrightarrow{\sim} \mathcal{K}(Y^*, B^*)$, there is a natural isomorphism of algebraic quotients $E(Y^*, X^*) \cong E(X, Y^{**})$ identifying $D : [t] \mapsto [t^*]$ with $J_*$ (where $J : Y \hookrightarrow Y^{**}$ is canonical evaluation and $q : Y^{**} \to Q = Y^{**}/JY$). Consequently (as a direct specialization of the covariant long exact sequence [1, Proposition 3.2]),
  $$
  \ker D \cong \mathcal{K}(X, Q) / q\,\mathcal{K}(X, Y^{**}), \qquad \operatorname{im} D = \ker\{q_* : E(X, Y^{**}) \to E(X, Q)\}.
  $$
- **Quantitative Non-Injectivity via Lusky $c_0$-Sums (Even with $Y$ Having MAP):** For any separable Banach space $W = \overline{\bigcup_n F_n}$ ($\dim F_n < \infty$), put $Y = (\bigoplus_n F_n)_{c_0}$ (which has the metric approximation property) and embed $h : W \hookrightarrow Q$ isometrically via convergent sequences. For every Banach space $B$ and every $T \in \mathcal{K}(B, W)$, compactness of the lift gives the exact minimax lifting-distance identity
  $$
  \inf_{S \in \mathcal{K}(B, Y^{**})} \|h T - q S\| = \operatorname{dist}\bigl(T, \mathcal{A}(B, W)\bigr),
  $$
  embedding the entire algebraic quotient $\mathcal{K}(B, W)/\mathcal{A}(B, W)$ into $\ker D_{B, Y}$. Combining Enflo/Davie's separable counterexample to the approximation property (complexified when $\mathbb{K} = \mathbb{C}$) with a compact injection $T : B = \ell_1 / \ker A \to W$ produces a nonzero element of $\ker D_{B, Y}$ for separable $B, Y$.
- **Classical Non-Surjectivity on $(\ell_2, \ell_1)$ and Self-Contained Rademacher Witness:** For $Y = \ell_1$, partitioning $\mathbb{N} = \bigsqcup_n A_n$ into infinite blocks and extending limit functionals gives bounded maps $s : \ell_1 \to (\ell_\infty)^*$ and $r : (\ell_\infty)^* \to \ell_1$ with $r s = 1$ and $r J = 0$, making $E(X, \ell_1)$ a direct summand of $\operatorname{coker} D_{X, \ell_1}$. Taking $X = \ell_2$ (via [1, Corollary 4.8]) gives a classical pair where $D$ is injective yet fails to be surjective. An independent self-contained Rademacher-block construction $P_m = L_1(\{-1, 1\}^{m^4})$ using the exact real/complex fourth-moment identity $\mathbb{E}|f|^4 = 2(\sum|a_i|^2)^2 + |\sum a_i^2|^2 - 2\sum|a_i|^4 \le 3\|a\|_2^4$, Hölder interpolation, and the sharp extension lower bound $\|V\| \ge m$ (attained at $b_\omega = m^{-3}\omega$) provides a second explicit non-surjective example without invoking [1, Corollary 4.8]. Finite direct sums yield a single separable pair failing both injectivity and surjectivity simultaneously.

**Attribution & Prior Art:** Projective/injective presentations, $\ell_1$-lifting, the covariant long exact sequence, and $E(\ell_2, \ell_1) \neq 0$ are Cabello Sánchez–Castillo–Salguero-Alarcón–Trejo-Arroyo ([1], Props. 2.1, 3.1, 3.2, Cor. 4.8); ordinary twisted-sum duality and quasi-reflexive remarks are Cabello Sánchez–Castillo (*J. Funct. Anal.* **175** (2000), Prop. 3, Thm. 4); non-compactly-liftable operators into James–Lindenstrauss bidual quotients already appear in Castillo–García–Suárez (*Mediterr. J. Math.* **9** (2012), Prop. 1, Thm. 3), making qualitative non-injectivity a short corollary once $D = J_*$ is established; convergent-sequence quotients go back to Lusky (*J. Funct. Anal.* **62** (1985), §3) and Chávez-Domínguez (*JLMS* **100** (2019), (1.1), Thm. 5.7); and the separable non-AP input is Enflo (*Acta Math.* **130**, 1973) and Davie (*Bull. LMS* **5**, 1973). The contribution here is the unified transposition characterization, the exact quantitative Lusky compact-lifting distance formula, the $\ell_1$ cokernel direct-summand retraction + self-contained Rademacher non-surjectivity proof, and the simultaneous separable counterexample.

## Contents

- [`proof.md`](proof.md): Self-contained proofs over both $\mathbb{R}$ and $\mathbb{C}$ of the transposition theorem, Lusky exact compact-lifting distance formula, Enflo/Davie separable kernel construction, $\ell_1$ retraction and self-contained Rademacher non-surjectivity proofs, and simultaneous separable failure.
- [`verify_cabello_compact_ext.py`](verify_cabello_compact_ext.py): Primary zero-dependency pure Python 3.9 exact verifier (exact finite-dimensional bilinear transposition pairing (`343` checks), $\ell_1$-retraction mass algebra (`32` checks), Rademacher coordinate equations & complex fourth-moment identities (`133` checks), exact $d$-growth lower bounds (`64` checks), and `29/29` single-line physical mathematical mutation kills via `--mutate`).
- [`verify_blind_referee_cabello_compact_ext.py`](verify_blind_referee_cabello_compact_ext.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (`780` exact Gaussian-integer and rational real/complex Khintchine fourth-moment tuples, `6` exact primal-dual Rademacher cube-extension LP certificates for $1 \le d \le 6$, `12` rectangular bilinear transposition & restriction checks, `12` retraction-atom $rs = I, rJ = 0$ checks, `2,401` two-point periodic minimax-swap & Lusky truncation distance checks, and `35/35` single-line physical mathematical mutation kills across both modes = `70` child refusals via `--mutate`).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_cabello_compact_ext.py
python -B -S -O verify_cabello_compact_ext.py
python -B -S verify_cabello_compact_ext.py --mutate
python -B -S -O verify_cabello_compact_ext.py --mutate

python -B -S verify_blind_referee_cabello_compact_ext.py
python -B -S -O verify_blind_referee_cabello_compact_ext.py
python -B -S verify_blind_referee_cabello_compact_ext.py --mutate
python -B -S -O verify_blind_referee_cabello_compact_ext.py --mutate
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_cabello_compact_ext.py` | `2c672cea3aeab91bbc227807abeca362578ff3aff959dd71a329c1dc84c84867` | `9bae0b5d10089ddf` (`--mutate`: `948746fcf87a8047`) | `29/29` |
| `verify_blind_referee_cabello_compact_ext.py` | `1216b0f504809a042c4c3aaecf4d0552c91b43fa8d67ad20ca95da7b3924d239` | `96aa86356d3f00c5` (`--mutate`: `13157871e9fde34f`) | `35/35` |

Total single-line physical mutations killed across both independent verifiers: **`64/64`**.
