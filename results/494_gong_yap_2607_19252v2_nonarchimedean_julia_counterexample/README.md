# Gong-Yap (arXiv:2607.19252v2) Conjecture 1.9 (IntroConjecture2): Wild Characteristic-3 Counterexample with Trivial Affine Stabilizer

## Problem Statement

In Chen Gong and Jit Wu Yap, *Non-Archimedean rigidity and uniformity for
common preperiodic points* (`arXiv:2607.19252v2`, Section 1.4, Conjecture 1.9
`\label{IntroConjecture2}`), let $K$ be a complete algebraically closed
non-Archimedean field (explicitly allowing positive characteristic), let
$J = J_h$ be the Berkovich Julia set of a polynomial $h \in K[Y]$ of degree
$\ge 2$ without potential good reduction, and suppose the affine linear
stabilizer $\operatorname{Aut}(J) = \{z \mapsto az + b : a \in K^\times, b \in K, aJ + b = J\}$
is finite. Conjecture 1.9 asks whether, fixing a polynomial $g$ of minimal
degree $\ge 2$ with $J_g = J$, every polynomial $f \in K[Y]$ of degree $\ge 2$
with $J_f = J$ must satisfy $f = \sigma \circ g^{\circ n}$ for some $n \ge 1$
and $\sigma \in \operatorname{Aut}(J)$.

## Main Results (`proof.md`)

We disprove Conjecture 1.9 explicitly over $K = \widehat{\overline{\mathbb{F}_3((t))}}$:

1. **Explicit Degree-Nine Counterexample (Sections 1-2)**:
   - Let $C = \mathbb{F}_{3^7} \subset K$, pick $u \in C \setminus \mathbb{F}_3$
     (e.g. a root of $X^7 + X^2 - 1$), set $D = \mathbb{F}_3 + \mathbb{F}_3 u$,
     $h = u^3 - u$, $E = h^{-2}$, $B = -(1 + E)$, and define
     ```text
     P(X) = X + B X^3 + E X^9,   Q(X) = P(X)/t,   Q_1(X) = Q(X) + X,
     F_c(Y) = Y ((1 + B Y + E Y^4)/t + c)^2       (c = 0, 1).
     ```
   - Both $F_0, F_1$ have degree $9$ and induce separable polynomial morphisms
     ($F_c'(Y) = (t^{-1}+c)(t^{-1}(1+BY+EY^4)+c) \not\equiv 0$, with $0$ as a
     simple root and four nonzero double roots).
   - Descending the compact $\mathbb{F}_3$-additive Drinfeld repeller $V$ of
     $Q$ and $Q_1$ through $\pi(X) = X^2$ yields a shared infinite compact
     classical Berkovich Julia set $J = \pi(V)$ without potential good
     reduction ($F_0$ and $F_1$ commute, yet have no common positive iterate).
2. **Third-Order Scalar Obstruction & Trivial Stabilizer (Sections 3-4)**:
   - Analyzing the uniform inverse-branch expansion
     $T^n(d) = t^n d - B t^{n+2} d^3 + O(t^{n+3})$ proves that any $a \in K$
     with $a V \subseteq V$ satisfies $a \in \mathbb{F}_3$: any positive
     valuation $e \ge 1$ forces $B h = -h - h^{-1} \in \operatorname{span}_{\mathbb{F}_3}(1, u, u^2)$,
     producing a monic degree-$6$ vanishing polynomial for $u$ and contradicting
     $[\mathbb{F}_3(u) : \mathbb{F}_3] = 7$.
   - The local nonzero distance spectrum at $0$ is $\{r^{2n}\}$ (skipping all
     odd powers), whereas near every nonzero $w^2 \in J$ it contains all
     sufficiently small consecutive powers of $r$. Hence any affine isometry
     fixes $0$, lifting to $b V \subseteq V$ ($b^2 = \lambda$) and forcing
     $\lambda = 1$, i.e., $\operatorname{Aut}(J) = \{\mathrm{id}\}$.
   - Multiplier ratio $F_1'(0)/F_0'(0) = (1 + t)^2$ has infinite order in
     $\mathbb{F}_3((t))^\times$, ruling out any common positive iterate
     $F_0^{\circ m} = F_1^{\circ n}$ and disproving Conjecture 1.9.
3. **Minimal Degree Nine & Scope Boundary (Sections 5-6)**:
   - Using the shared equilibrium measure $\mu = \pi_* \nu$ and local distance
     spectra, every polynomial $R$ of degree $d \ge 2$ with $J_R = J$ is shown
     to induce a separable map of degree $d = 9^m$ ($m \ge 1$), hence minimal
     degree $9$ and never tame — leaving Conjecture 1.8 (tame rigidity)
     untouched. Section 6 records the analogous degree-$2^m$ restriction for
     the tame quadratic family $(X^2 - 1)/a$ in odd residue characteristic.

## Provenance and Literature Attribution

- C. Gong and J. W. Yap (`arXiv:2607.19252v2`, Section 1.4) posed Conjectures
  1.8 and 1.9 (`\label{IntroConjecture2}`) and noted infinite-translation wild
  examples (such as $J = \mathbb{Z}_p$) which do not address Conjecture 1.9.
- P. Ingram (`arXiv:1210.3059v2`, Lemma 3.1 and Proposition 3.2) established
  shared Berkovich filled Julia sets and compact module structures for
  endomorphisms of Drinfeld modules (covering the lifting layer
  $\phi_T = Q, \phi_{T+1} = Q + I$); M. Baker and R. Rumely (*Potential Theory
  and Dynamics on the Berkovich Projective Line*, AMS, 2010, Theorem 10.91)
  established the equilibrium-measure characterization.
- The new contribution here is the squaring quotient $J = \pi(V)$ together
  with the third-order inverse-branch scalar obstruction proving
  $\operatorname{Aut}(J) = \{\mathrm{id}\}$, disproving Conjecture 1.9 and
  determining all allowed degrees $9^m$.

## Independent Zero-Code Audit & Dual Verification Receipts

Independent zero-code blind audit returned **`0 P0`, `1 P1`, and `3 P2`**
(`MINOR_REVISION`; novelty audit confirmed the counterexample to Conjecture 1.9
is not preempted while noting partial overlap with Ingram's lifting-layer
lemmas), all resolved 100% in `proof.md`:
- **P1**: Distinguished *separable morphisms* ($F_c' = s_c A_c \not\equiv 0$)
  from square-free polynomials (each $F_c$ has a simple root at $0$ and four
  double nonzero roots) in Abstract, Section 1, and Section 6, and explicitly
  noted that $F_0$ and $F_1$ commute.
- **P2-a**: Restricted the unit-norm statement for $P$ in Section 2 to nonzero
  roots and nonzero coefficients (excluding the root $0$).
- **P2-b**: Required $0 < |y^2 - w^2| < r^{2k}$ in Section 4 so $y = \pm w$
  are excluded from the nonzero distance spectrum.
- **P2-c**: Added explicit attribution to Ingram (`arXiv:1210.3059v2`, Lemma
  3.1 & Proposition 3.2) for the additive lifting layer and distinguished our
  trivial-stabilizer counterexample from Gong–Yap's infinite-translation
  examples in Section 1.4.

### Native Windows CPython 3.9 Verification (`-B -S` and `-B -S -O`, `0 B` stderr)

Two completely independent, zero-shared-code standalone Python 3.9 stdlib
checkers are deposited in this directory:

| File | Size (B) | File SHA-256 | Dual-Mode Checks |
| :--- | ---: | :--- | :--- |
| `verify_gong_yap_2607_19252v2_julia_counterexample.py` | 10,416 | `096e7798a8d6854cc579bbaf1636ac5b99e282cec81f0184c23fdca46ca8521f` | Exact $\mathbb{F}_{3^7}$ arithmetic (39 divisor irreducibility checks, 9 roots, 2 digit scalars, 1 quotient affine symmetry), 81 inverse jets, 729 cylinders, Newton slopes, degree-9 quotient check (`171 B`, SHA-256 `960b159be8f372fe...`) + `42/42` physical single-line mutations killed byte-identically (`243 B`, SHA-256 `e84e17c4a532465e...`) |
| `verify_gong_yap_2607_19252v2_referee.py` | 12,823 | `3863ca66410c774e794abba23790a4ed20dffd3cee5814d7881fe7628fc72de5` | Independent clean-room $\mathbb{F}_3[X]/(X^7+X^2-1)$ and Laurent-ring verification of both semiconjugacies, multiplier non-torsion, Newton hulls, order-32 Frobenius inverse jets, all 4,374 third-order scalar candidates (`338 B`, SHA-256 `dfb317508886d4d0...`) + `44/44` physical single-line mutations killed byte-identically |

Total independent dual-mode physical source mutations killed: **`86 / 86`** (`0` survivors).

```sh
python -B -S verify_gong_yap_2607_19252v2_julia_counterexample.py
python -B -S -O verify_gong_yap_2607_19252v2_julia_counterexample.py --mutations
python -B -S verify_gong_yap_2607_19252v2_referee.py
python -B -S -O verify_gong_yap_2607_19252v2_referee.py
```
