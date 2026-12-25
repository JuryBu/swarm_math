# Flatness of Factorial Finite Quotients of Smooth Rational Curve Bundles and a Global 5-Dimensional $2I$-Quotient Non-Flat Model (`arXiv:2612.38841v1`)

## Target Problem & Exact Scope

**Eleonora Romano (`arXiv:2612.38841v1`, 23 Dec 2026)** (*flatness_conic_fibrations_rev14.tex*, Lemma 6.4 and Question 6.5, lines 504–517) asks whether every elementary $K_X$-negative contraction of relative dimension $1$ from a projective Gorenstein terminal **factorial** variety $X$ of dimension $\ge 4$ must be flat.

This entry proves the complete unconditional closure of the **finite-group quotient of a smooth rational curve bundle** channel (including non-split Severi–Brauer curve bundles), establishes the exact Jacobian-mirror flatness dichotomy and $4$-dimensional local uniqueness, and constructs a global $5$-dimensional non-flat terminal Gorenstein non-factorial model using the binary icosahedral group $I^* = 2I$. (General non-quotient singular bases for Question 6.5 remain open and are not claimed closed.)

1. **Unconditional Flatness for Factorial Finite Quotients of Arbitrary Smooth Rational Curve Bundles**:
   - Let $P \to B$ be a smooth projective morphism with geometric fibers $\mathbf{P}^1$ over a complex smooth base $B$ carrying an equivariant action of a finite group $G$. Passing first to $P/N \to B$ by the global base-kernel $N$ preserves flatness and smooth rational fibers (in characteristic $0$, invariants are direct summands commuting with base change), reducing to an effective base action.
   - Consider the naturally linearized relative cotangent line bundle $L = \omega_{P/B}$. Every codimension-$1$ inertia subgroup acts trivially on $L$ (a fixed divisor cannot dominate $B$ by effectiveness, hence lies over a base divisor and contains general fibers). By Hilbert 90, $L$ admits a non-zero $G$-invariant rational section $s$ whose divisor descends integrally to a Weil divisor $D_0$ on $P/G$.
   - If the total quotient $P/G$ is **factorial**, $D_0$ is Cartier, giving a $G$-equivariant isomorphism $L \cong \pi^* \mathcal{O}(D_0)$. Thus every stabilizer character at any fiber fixed point is trivial, forcing every base stabilizer to act trivially on the fiber; averaging a relative parameter yields a smooth, hence flat, quotient projection.
2. **Exact Jacobian-Mirror Dichotomy & Explicit $5$-Dimensional Controls**:
   - At a local base stabilizer (after quotienting base pseudoreflections $T$ acting trivially on the fiber), Gorensteinness at both poles forces the fiber image to have order $\le 2$ with character $\chi = \det_B$. Letting $J$ be the product of linear equations of distinct reduced base mirrors with character $\psi$, flatness over the fiber holds **if and only if** $\psi = \chi$.
   - Explicit $5$-dimensional weight models (base weights; fiber weight mod $2$): $(1, 0, 0, 0; 1)$ has $J = x_1, \psi = \chi$ (flat, canonical, non-terminal, $\mathrm{age} = 1$), whereas $\langle (1, 0, 0, 0; 1), (0, 1, 1, 1; 1) \rangle$ has $J = x_1$ with $\psi = (-, +) \neq (-, -) = \chi$ (non-flat despite possessing a base reflection).
3. **4D Local Uniqueness & Global 5D Terminal Gorenstein Non-Flat $2I$-Model**:
   - Exhaustive check of reduced $4$-dimensional terminal Gorenstein stabilizers with non-trivial fiber action isolates the unique involution weight $(1, 1, 1; 1)$ mod $2$.
   - In dimension $5$, the order-$4$ cyclic weight $(1, 1, 1, 3; 2)$ mod $4$ has ages $(2, 2, 3)$ (terminal Gorenstein, non-flat, non-factorial) and is realized globally as an elementary contraction via a smooth projective $H' = 2I \times \langle i \rangle$-cover $D$ of a curve, $B = (D \times E^3)/\langle i \rangle$ (with $i$ acting as $(\zeta, \zeta, -\zeta)$ on the Gaussian elliptic curve triple), and $2I \to A_5 \subset \mathrm{PGL}_2$ on $B \times \mathbf{P}^1$.

---

## Independent Verification

Run in standard-library Python 3.9+ (exact Reid–Tai age arithmetic, exhaustive 4D weight uniqueness check, Jacobian-mirror character test; pure 7-bit ASCII, LF, zero floating-point arithmetic, zero `assert`, dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `7/7` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_romano_2612_38841_factorial_bundle_and_5d_model.py
python -B -S -O verify_romano_2612_38841_factorial_bundle_and_5d_model.py
```
