# Affirmative Solution to Open Problem 3.10 via an Explicit 13-Element Contracted Monoid Carrying a Symmetric Frobenius Algebra Over Every Field of Characteristic $\ne 2$ (Shahzamanian `arXiv:2612.27017v1`)

## Target Problem & Exact Scope

**M. H. Shahzamanian (`arXiv:2612.27017v1`, pp. 21, 30, Open Problem 3.10 & Prop. 3.21)**:

Open Problem 3.10 asks whether there exists a finite monoid $M$ with zero $z$ whose contracted monoid algebra $K_0[M]$ is Frobenius while the stabilizer subset $I_\chi$ (elements whose left stabilizer is not contained in $\ker \chi$) fails to be a left ideal of $M$. Proposition 3.21 rules out counterexamples with unit group $C_2$ and $N^3 = \{z\}$, so nilpotency index $4$ is minimal in this class.

*(Exact scope & boundary: We provide an explicit **13-element finite monoid with zero** $M = \{1, g, a, A, x, y, s, e, c, d, f, b, z\}$ that unconditionally answers Open Problem 3.10 in the affirmative over every field $K$ with $\operatorname{char}(K) \ne 2$. Moreover, we prove that $K_0[M]$ is not merely Frobenius (via the asymmetric functional $\lambda(b, c, d) = (1, 1, -1)$ with Gram determinant $128$), but in fact a **symmetric Frobenius algebra** via the explicit trace functional $\mu(b, c, d) = (1, 1, 0)$ satisfying $\mu(uv) = \mu(vu)$ for all $u, v \in M$ with exact Gram determinant $16$. Minimality of $|M| = 13$ and characteristic $2$ are not claimed.)*

## Explicit 13-Element Monoid & Certified Properties

Let $M = \{1, g, a, A, x, y, s, e, c, d, f, b, z\}$ with absorbing zero $z$, identity $1$, and $g^2 = 1$:
- Action of $g$: fixes $b, s, e, f$ on both sides; swaps $c \leftrightarrow d$ on both sides; fixes $a, A$ on the left and swaps $a \leftrightarrow A$ on the right; swaps $x \leftrightarrow y$ on the left and fixes $x, y$ on the right.
- Nonzero products among non-units (all other pairs map to $z$):
  - $b$: $ax, Ay, af, Af, xe, ye, sc, sd, cs, ds, ex, ey, fa, fA$;
  - $c$: $xa, yA$; $\quad d$: $ya, xA$; $\quad e$: $as, As$; $\quad f$: $sx, sy$.

1. **Exhaustive Associativity & Structure**: All $13^3 = 2197$ triples satisfy $(uv)w = u(vw)$; idempotents are precisely $\{z, 1\}$; unit group is $\{1, g\} \cong C_2$; radical powers satisfy $N^2 = \{z, b, c, d, e, f\}$, $N^3 = \{z, b\}$, $N^4 = \{z\}$.
2. **Non-Left-Ideal $I_\chi$**: For the nontrivial character $\chi(g) = -1$, $I_\chi = \{m \in M : gm = m\} = \{z, b, s, e, f, a, A\}$; since $a \in I_\chi$ while $xa = c \notin I_\chi$, $I_\chi$ is not a left ideal.
3. **Symmetric Frobenius Algebra ($\operatorname{char} K \ne 2$)**: The linear functional $\mu : K_0[M] \to K$ given by $\mu(b) = \mu(c) = 1$ and $\mu = 0$ on all other basis elements satisfies $\mu(uv) = \mu(vu)$ for all $u, v \in M$, and its $12 \times 12$ Gram matrix $(\mu(uv))$ has exact integer determinant **$16 = 2^4$** (invertible whenever $\operatorname{char} K \ne 2$). The original asymmetric functional $\lambda(b, c, d) = (1, 1, -1)$ has exact Gram determinant **$128 = 2^7$**.

## Independent Zero-Float Verification

`verify_shahzamanian_13_symmetric_frobenius.py` reconstructs the full $13 \times 13$ multiplication table directly from the defining rules, exhaustively verifies all 2197 associativity triples, idempotents, radical powers $N^2, N^3, N^4$, non-left-ideal witness $xa = c \notin I_\chi$, computes exact Bareiss integer determinants for both the asymmetric Gram matrix (`128`) and the symmetric Gram matrix (`16`, plus symmetry check $B = B^T$), and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_shahzamanian_13_symmetric_frobenius.py
python -B -S -O verify_shahzamanian_13_symmetric_frobenius.py
```
