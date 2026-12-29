# Arbitrarily Long Descending Pseudocentre Chains in Finite Congruence $p$-Groups (`arXiv:2511.21175v2`, Question 4.11)

## Result Summary

This directory contains a complete affirmative resolution of **Question 4.11** of M. Brescia, B. G. Di Siena, E. Ingrosso, and M. Trombetti (with an appendix by A. Genevois), *The Pseudocentre of a Group* (`arXiv:2511.21175v2`):

- **Exact Congruence Pseudocentre Theorem:** For every odd prime $p$, every modulus exponent $b \ge 2$, and every depth $1 \le a \le b$, the principal congruence subgroup $K_a = \ker(\mathrm{SL}_2(\mathbb{Z}/p^b\mathbb{Z}) \to \mathrm{SL}_2(\mathbb{Z}/p^a\mathbb{Z}))$ has exact pseudocentre
  $$
  P(K_a) = \bigcap_{x \in K_a} C_{K_a}(x)^{K_a} = K_{\max(a,\, \min(3a,\, b - a))}.
  $$
- **Arbitrarily Long Prescribed Descending Chains in Finite $p$-Groups:** For any prescribed odd prime $p$ and every positive integer $n \ge 1$, taking $b = 4 \cdot 3^{n-1}$ and $G = K_1 \le \mathrm{SL}_2(\mathbb{Z}/p^b\mathbb{Z})$ yields a finite $p$-group (hence finite nilpotent) of order $p^{3(4 \cdot 3^{n-1} - 1)}$ whose descending pseudocentre chain
  $$
  G = K_1 > K_3 > K_9 > \cdots > K_{3^n} = P^{n+1}(G)
  $$
  has **precisely $n$ strict inclusions** ($P^n(G) < P^{n-1}(G)$ and $P^n(G)$ abelian).
- **Two Complementary Mechanisms:**
  1. *Lower bound ($K_{\min(3a, b-a)} \le P(K_a)$):* Any nontrivial $x = I + p^d A \in K_a$ ($a \le d < b$, $X = A \bmod p \in \mathfrak{sl}_2(\mathbb{F}_p) \setminus \{0\}$) commutes strictly with $B = I + p^a A$, whose determinant is $1 \bmod p^{a+1}$; rescaling by the unique near-$1$ inverse square root $s \in 1 + p^{a+1} R$ yields a primitive depth-$a$ centralizer element $y = s B \in C_{K_a}(x)$ with $\ell_a(y) = X$. Inside $D = C_{K_a}(x)^{K_a}$, the images of $y^{p^{2a}}$, $[y, u]^{p^a}$, and $[[y, u], v]$ at level $3a$ realize $\{X\}, [X, L], [[X, L], L]$, which span the simple Lie algebra $\mathfrak{sl}_2(\mathbb{F}_p)$ (for all odd $p \ge 3$, including $p = 3$); $p$-power propagation and descending layer lifting force $K_{3a} \le D$.
  2. *Upper bound ($P(K_a) \le K_{\min(3a, b-a)}$):* The centralizer of the single transvection $u = I + p^a e_{12}$ consists modulo $p^{b-a}$ of matrices $I + s e_{12}$ ($s \in p^a R$); conjugating by $h \in K_a$ with bottom-left entry $c \in p^a R$ yields bottom-left entry $-s c^2 \in p^{3a} R$ plus $p^{b-a} R$, so $C_{K_a}(u)^{K_a}$ is upper-triangular modulo $p^m$. Normality of the characteristic subgroup $P(K_a)$ in $\mathrm{SL}_2(R)$ allows conjugation by $\left(\begin{smallmatrix} 0 & -1 \\ 1 & 0 \end{smallmatrix}\right)$ and $\left(\begin{smallmatrix} 1 & 0 \\ 1 & 1 \end{smallmatrix}\right)$, forcing $P(K_a)$ to be trivial modulo $p^m$.

**Scope & Source Attribution:** The public `v2` LaTeX source (`main__5_.tex`, lines 1651–1667) contains a commented-out wreath-product draft asserting $P(H \wr C_p) = [C_p, B] \cong H^{p-1}$, which is refuted directly by $C_4 \wr C_2$ ($|P| = 8 \neq 4$) and $D_8 \wr C_2$ ($128 \to 16 \to 4 \to 4$, $|P| = 16 \neq 8$). Our construction resolves Question 4.11 cleanly at every odd prime $p$ and every $n \ge 1$ (it does not treat $p = 2$ or minimal-order classification, nor claim resolution of the broader classification Question 4.12).

## Contents

- [`proof.md`](proof.md): Self-contained finite-ring proof of $P(K_a) = K_{\max(a, \min(3a, b-a))}$ and the exact length-$n$ descending pseudocentre chain for every odd prime $p$ and $n \ge 1$.
- [`verify_brescia_pseudocentre_chain.py`](verify_brescia_pseudocentre_chain.py): Primary zero-dependency pure Python 3.9 exact verifier (direct definition-level Cayley-table pseudocentre chains for $D_8, D_{16}, \mathrm{UT}_3(\mathbb{F}_2), \mathrm{UT}_3(\mathbb{F}_3), C_2 \wr C_2, C_3 \wr C_3, D_8 \wr C_2$ ($128 \to 16 \to 4 \to 4$), $K_1(3, 2)$, and $K_1(3, 3)$; exhaustive primitive centralizer lift across all `19,682` non-identity elements of $K_1(3, 4)$ and transvection centralizer check (`243` elements); exact graded two-bracket rank-3 sweeps over $p = 3, 5$; and `26/26` single-line physical mathematical mutation kills via `--mutate`).
- [`verify_blind_referee_brescia_pseudocentre_chain.py`](verify_blind_referee_brescia_pseudocentre_chain.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (definition-level Cayley-table chains for $K_1(3, 2)$, $K_1(3, 3)$, $C_4 \wr C_2$ ($|P| = 8 \neq 4$), and $D_8 \wr C_2$ ($128 \to 16 \to 4 \to 4$); full Lie two-bracket span across all `26 / 124 / 342` nonzero vectors for $p = 3, 5, 7$; exhaustive `19,682` non-identity depth/lift/alternate-lift verification and `13`-word normal-closure subgroup generation of $K_3$ in $K_1(3, 4)$ plus exact intersection of three conjugates of the `729`-element transvection normal closure giving the exact `27`-element $K_3$; large-ring boundary certificates across six $(p, b, a)$ regimes up to $p = 7, b = 10$; and `32/32` single-line physical mathematical mutation kills across both modes with explicit child flag checks via `--mutate`).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_brescia_pseudocentre_chain.py
python -B -S -O verify_brescia_pseudocentre_chain.py
python -B -S verify_brescia_pseudocentre_chain.py --mutate
python -B -S -O verify_brescia_pseudocentre_chain.py --mutate

python -B -S verify_blind_referee_brescia_pseudocentre_chain.py
python -B -S -O verify_blind_referee_brescia_pseudocentre_chain.py
python -B -S verify_blind_referee_brescia_pseudocentre_chain.py --mutate
python -B -S -O verify_blind_referee_brescia_pseudocentre_chain.py --mutate
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_brescia_pseudocentre_chain.py` | `8a24557098bd890ce6c7fff5ecdd89027720c53ca72d9d2f67f86b553b6889c7` | `f1e5d4ba81ddc5ff` (`--mutate`: `f2305bbbbd53b630`) | `26/26` |
| `verify_blind_referee_brescia_pseudocentre_chain.py` | `78b32fccb316f40d79dfeaf704b21541deebb195627cdefae2e16a06f15b0034` | `34edcb041bab1751` (`--mutate`: `af8b3b33eab60f9d`) | `32/32` |

Total single-line physical mutations killed across both independent verifiers: **`58/58`**.
