# Affirmative Solution to Open Problem 3.10 via an Explicit 13-Element Contracted Monoid Carrying a Symmetric Frobenius Algebra Over Every Field of Characteristic $\ne 2$ (Shahzamanian `arXiv:2612.27017v1`)

## Target Problem & Exact Scope

**M. H. Shahzamanian (M. Hossein Shahzamanian C., *The Determinant of a Class of Finite Semigroups with Central Idempotents*, `arXiv:2612.27017v1`, pp. 21, 30, Open Problem 3.10 & Proposition 3.21)**:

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

## Priority & Scope Boundary Note

1. **Prior Witnesses & Partial Overlap**: The literal existence question in Open Problem 3.10 was previously answered affirmatively by an external preregistration issue (`the-omega-institute/trureturing#45195`, `2026-12-17T16:12:16Z`, `-663,149 s` prior to our commit `fd4a8536` on `2026-12-25T08:24:45Z`), which constructs a 14-element $C_2 \times C_2$ monoid ($\det = -256$) that additionally satisfies the §3.2 well-defined quotient condition $Gm = mG$, and by our own earlier repository entry `results/12_frobenius_monoid_op310_counterexample` (`2026-12-22T00:58:50Z`, 19-element $C_2 \times C_2$ witness).
2. **Distinctive Contribution Here**: Working in the general §3.3 setting of `arXiv:2612.27017v1` (p. 22, which explicitly drops $GaGb = Gab$, where Proposition 3.21 on p. 30 treats $G \cong C_2$), this directory gives a smaller **13-element monoid with cyclic unit group $G \cong C_2$** whose contracted algebra is a **symmetric Frobenius algebra** ($\mu(uv) = \mu(vu)$, Gram $\det = 16$). By contrast, in the 14-element monoid of `#45195`, $X_{0,0} Y_{1,0} = s \ne z = Y_{1,0} X_{0,0}$ forces any symmetric functional to vanish on $s$ and hence on the entire $s$-row of its Gram matrix, so that 14-element monoid admits no symmetric Frobenius structure over any field.

## References

1. M. H. Shahzamanian (M. Hossein Shahzamanian C.), *The Determinant of a Class of Finite Semigroups with Central Idempotents*, preprint (16 Dec 2026), `arXiv:2612.27017v1` [math.RA], DOI: `10.48550/arXiv.2612.27017` (Section 3.2 Open Problem 3.10, p. 21; Section 3.3 Proposition 3.21, p. 30).
2. `the-omega-institute/trureturing` Issue #45195 (*Preregister a finite Frobenius monoid for Shahzamanian Open Problem 3.10*, 17 Dec 2026, `2026-12-17T16:12:16Z`), 14-element $C_2 \times C_2$ non-symmetric Frobenius witness under the §3.2 $M/G$ quotient convention.
3. Internal prior entry `results/12_frobenius_monoid_op310_counterexample` (commit `0e6ccb25`, `2026-12-22T00:58:50Z`), 19-element $C_2 \times C_2$ Lean 4.34.1 Frobenius witness.
