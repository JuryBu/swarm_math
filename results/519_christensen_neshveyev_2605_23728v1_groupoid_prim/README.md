# Complete Negative Resolution and Sharp Orbit-Transversal Criterion for Christensen--Neshveyev Question 1.10 on Isotropy Induction in Amenable Etale Groupoid C*-Algebras

## Target Problem

- **Source**: J. Christensen and S. Neshveyev, *The ideal structure of Exel--Pardo algebras and their higher rank analogues*, [arXiv:2605.23728v1](https://arxiv.org/abs/2605.23728v1), Question 1.10 (`Selfsimilar_v25.tex`, lines 442--448, §1.3):
  Let $\mathcal{G}$ be an amenable second-countable locally compact Hausdorff étale groupoid, and let $\Omega \subset \mathcal{G}^{(0)}$ be a subset of the unit space.
  1. If the image of $\Omega$ in the quasi-orbit space $\mathcal{G}^{(0)}/\!\sim$ is **very dense**, must the set $Y(\Omega)$ of primitive ideals of $C^*(\mathcal{G})$ induced from irreducible representations of the isotropy groups at points of $\Omega$ be **very dense** in $\operatorname{Prim} C^*(\mathcal{G})$?
  2. If $\Omega$ maps **surjectively** onto the quasi-orbit space $\mathcal{G}^{(0)}/\!\sim$, must $Y(\Omega) = \operatorname{Prim} C^*(\mathcal{G})$?

## Result Summary

We resolve **both parts of Question 1.10 unconditionally in the negative** and establish the exact necessary and sufficient condition on $\Omega$ (`proof.md`):

- **Minimal Lamplighter Counterexample Family (§§1--2)**: Let $T$ be any minimal homeomorphism of an infinite compact metrizable space $X$ (concretely, the irrational circle rotation $X = \mathbb{R}/\mathbb{Z}$, $Tz = z + \sqrt{2} \bmod 1$), and let the countable amenable lamplighter group $L = A \rtimes_\sigma \mathbb{Z}$ ($A = \bigoplus_{j\in\mathbb{Z}} \mathbb{F}_2 e_j$, $\sigma e_j = e_{j+1}$) act on $X$ via its $\mathbb{Z}$-quotient $(a,n)x = T^n x$. The transformation groupoid $G = L \ltimes X$ is second-countable, locally compact, Hausdorff, étale, and amenable, with **constant clopen abelian isotropy bundle** $A \times X$ and a **single unit quasi-orbit** (every orbit is dense). Fourier duality identifies $B = C^*(G) \cong C(X \times \widehat{A}) \rtimes_{T \times S} \mathbb{Z}$, where the lifted $\mathbb{Z}$-action $D = T \times S$ is free.
- **Exact Characterization & Closed Two-Point Obstruction (Theorem & §3)**: For every subset $\Omega \subset X$, the following three statements are equivalent:
  1. $\Omega$ meets every *actual* $T$-orbit;
  2. $Y(\Omega) = \operatorname{Prim} B$;
  3. $Y(\Omega)$ is very dense in $\operatorname{Prim} B$.
  By contrast, $Y(\Omega)$ is *ordinarily* dense whenever $\Omega \ne \varnothing$ (matching Christensen--Neshveyev Proposition 1.9). The obstruction is detected by the single-marker orbit closure $F_y = \{(T^j y, m_j) : j \in \mathbb{Z}\} \cup (X \times \{o\})$, whose hull $\operatorname{hull}(I_{F_y}) = \{I_{F_y}, I_Z\}$ is a closed two-point space with generic point $I_{F_y} \subsetneq I_Z$: any unit $z$ outside the actual orbit of $y$ contributes only the closed point $I_Z$ to this hull. Taking $X = \mathbb{R}/\mathbb{Z}$, $Tz = z + \sqrt{2} \bmod 1$, and $\Omega = \{1/2\}$ surjects onto (and is very dense in) the one-point quasi-orbit space, yet misses the orbit of $y=0$, refuting both parts simultaneously.
- **Role of Essential Centrality & Contrast with Modular Steinberg Algebras (§4)**: The circle example admits *no* continuous grading to any discrete group with essentially central isotropy (in the sense of Christensen--Neshveyev Definition 2.1), showing that the essential centrality hypothesis in their Corollaries 2.11 and 2.16 cannot be dropped even for constant clopen abelian isotropy. We also distinguish our complex $C^*$-algebraic obstruction from Otero Sánchez (`arXiv:2612.28467v1`, Lemma 4.1 & Theorem 4.2), which uses the same underlying transformation groupoid at $p=2$ over the $2$-adic odometer for modular Steinberg algebras in characteristic $p$ (where no unit induces the primitive ideal).

## Independent Audit & Revisions Incorporated

An independent zero-code blind referee audited the anonymous manuscript against `arXiv:2605.23728v1` and classical/recent étale groupoid $C^*$-algebra literature, returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 0 P1 (major), and 3 P2 (citation/notational clarity)** findings. Every P2 finding has been incorporated into `proof.md`:

1. **P2-1 (Exact Mackey/groupoid spectrum citations, §2 & References)**: Explicitly cited Williams (`Trans. AMS` 1981, Corollary 5.12, p. 357) alongside Corollaries 5.10--5.11 for constant normal stabilizers, and added Christensen--Neshveyev (`arXiv:2405.02025v3`, Corollary 2.7) and van Wyk--Williams (`arXiv:2108.02277v2`, Theorem 7.3 and Remark 7.4).
2. **P2-2 (Explicit Fourier pullback & polynomial evaluation formulas, §2)**: Added the explicit identities $v_a \circ S^{-1} = v_{\sigma a}$ and $U(f \otimes v_a)U^* = (f \circ T^{-1}) \otimes v_{\sigma a} = (f \otimes v_a) \circ D^{-1}$ together with $\pi_p(\sum_n f_n U^n)\delta_j = \sum_n f_n(D^{j+n}p)\delta_{j+n}$ to prevent any sign ambiguity between the two pullbacks.
3. **P2-3 (Full Otero Sánchez citation and exact groupoid overlap, §4 & References)**: Corrected author accent and full title (*Two counterexamples to Exel's Effros--Hahn conjecture for ample groupoid algebras*), cited Lemma 4.1 and Theorem 4.2, and explicitly noted the identical underlying groupoid at $p=2$ over the $2$-adic odometer while preserving the distinction between characteristic-$p$ Steinberg algebras and completed complex groupoid $C^*$-algebras.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) verify the finite lamplighter quotient crossed-product isomorphisms, Walsh Fourier orthogonality, explicit sparse signed permutation matrices and block irreducibility, Pell convergent equidistribution nets for $z \mapsto z + \sqrt{2} \bmod 1$ and mod-8 orbit separation, diagonal separators, and the two-point specialization poset topology, with **62/62** physical single-line mutations killed across both `-B -S` and `-B -S -O` (byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_christensen_neshveyev_2605_23728v1_groupoid.py
python -B -S -O verify_christensen_neshveyev_2605_23728v1_groupoid.py
python -B -S verify_christensen_neshveyev_2605_23728v1_referee.py
python -B -S -O verify_christensen_neshveyev_2605_23728v1_referee.py
```

- `verify_christensen_neshveyev_2605_23728v1_groupoid.py`: Author exact-arithmetic certificate (finite $L_m \ltimes \mathbb{Z}/m\mathbb{Z}$ induced irreducible representations, matrix-unit spans, sparse lamp separation, Pell convergents and mod-8 separation, two-point hull-kernel poset, `29/29` physical single-line mutations killed in both `-B -S` and `-B -S -O`).
- `verify_christensen_neshveyev_2605_23728v1_referee.py`: Independent blind-referee certificate (exact $m=3$ 16 blocks of $3\times 3$ dim 144 and $m=4$ 32 blocks of $4\times 4$ dim 512 via Walsh projections and sparse signed permutations, non-periodic sparse lamp supports, quadratic-field distance separator, 14 Pell convergents with exact enclosures, mod-8 separation, all four subsets of the two-point poset, `33/33` physical single-line mutations across 29 distinct source lines killed in both `-B -S` and `-B -S -O`).
