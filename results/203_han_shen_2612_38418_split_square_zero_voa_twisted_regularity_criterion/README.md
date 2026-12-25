# Exact Twisted-Regularity Criterion for Split Square-Zero VOA Extensions and Fixed-Point-Free Direct-Sum Permutations

- **Target paper**: Han and Shen, *arXiv:2612.38418v1*, Section 7 (Conjecture on equivalence of $g$-regularity and $g^{-1}$-regularity for finite-order VOA automorphisms).
- **Status**: **Strict family-level exact characterization (not a solution of the general conjecture)**.
- **Scope & prior-art caveats**:
  - For $T = 2$ cyclic swap of a direct sum $U \oplus U$, Proposition 3.3 of *arXiv:2612.38418v1* already proves the empty twisted-module category; we generalize this to arbitrary fixed-point-free factor permutations.
  - Because a regular $U$ and an integer-weight ordinary $U$-module $I$ make $V = U \oplus I$ $C_2$-cofinite, the symmetry ($g$-regular iff $g^{-1}$-regular) itself can also be deduced from Shen (*arXiv:2612.34624*, Corollary 6.9). The standalone value here is the **exact fusion-weight-difference criterion** identifying *which* twists are regular vs. non-regular, together with an explicit length-$2$ non-split ordinary twisted module constructed via Li's local twisted-field theorem and a non-self-dual lattice realization.

## Main Results

### 1. Arbitrary Fixed-Point-Free Factor Permutations on Direct Sums
Let $V = \bigoplus_{j=1}^m U_j$ be a finite componentwise direct sum of VOAs and let $g$ be a pure factor permutation with no fixed factor (every cycle has length $d \ge 2$). On each cycle $\mathcal{O}$ of length $d$, the Fourier combinations $a_{\mathcal{O}} = \sum_{j=0}^{d-1} \zeta_d^{-j} e_j$ and $b_{\mathcal{O}} = \sum_{j=0}^{d-1} \zeta_d^j e_j$ have weight $0$, zero $L(-1)$-derivative, eigenvalues $\zeta_d, \zeta_d^{-1}$, and satisfy $Y(a_{\mathcal{O}}, z)b_{\mathcal{O}} = e_{\mathcal{O}}$. Because $1/d + \mathbb{Z}$ excludes $-1$ in characteristic $0$, the derivative axiom forces $Y_W(a_{\mathcal{O}}, z) = 0$ on every weak $g$-twisted module $W$, and the twisted Jacobi identity forces $(e_{\mathcal{O}})_{-1} = 0$ on $W$ and $e_{\mathcal{O}} \in O_g(V)$. Summing over all cycles yields $\mathbf{1}_V \in O_g(V)$, so $A_g(V) = 0$ and the category of weak $g$-twisted modules is zero (vacuously $g$-regular).

### 2. Exact Fusion-Weight-Difference Criterion for Split Square-Zero VOA Extensions
Let $U$ be a regular CFT-type VOA, and let $V = U \oplus I$ be a true split square-zero VOA extension (so $I$ is an ordinary $U$-module with integer weights, lower-truncated and finite-dimensional homogeneous spaces, and $Y_V(i, z)j = 0$ for all $i, j \in I$). For a scalar twist $g_f = \mathrm{id}_U \oplus e^{2\pi i f}\mathrm{id}_I$ with reduced rational $0 < f = r/T < 1$, define the fusion-weight-difference spectrum
$$D = \left\{ [h_A - h_B] \in \mathbb{C}/\mathbb{Z} \;:\; \mathcal{I}\!\binom{B}{I\; A} \ne 0 \right\},$$
where $A, B$ range over irreducible ordinary $U$-modules and $\mathcal{I}\binom{B}{I\,A}$ is the space of ordinary intertwining operators.

- **Theorem (Exact Criterion)**: $V$ is $g_f$-regular if and only if $[f] \notin D$.
  - **Sufficiency ($[f] \notin D$)**: Any weak $g_f$-twisted module $W$ restricts to a weak $U$-module, hence decomposes as an algebraic direct sum of irreducible ordinary $U$-modules. For any two summands $A, B$, the block $\pi_B Y_W(i, z)\iota_A$ obeys the ordinary intertwining Jacobi identity; if nonzero, homogeneity forces $[f] = [h_A - h_B] \in D$, contradiction. Thus $I$ acts trivially on every weak $g_f$-twisted module, giving an equivalence between weak $g_f$-twisted $V$-modules and weak $U$-modules, with non-zero semisimple objects.
  - **Necessity ($[f] \in D$)**: Choosing a nonzero $\mathcal{Y} \in \mathcal{I}\binom{B}{I\,A}$ with $[h_A - h_B] = [f]$, the upper-triangular field assignment on $E = B \oplus A$ (diagonal $U$-action, upper-right $\mathcal{Y}(i,z): A \to B$) consists of mutually local graded fields satisfying both mixed orderings via Li's local twisted-field realization theorem (*arXiv:q-alg/9504022*, Thm 3.14, Prop 3.17, with skew-symmetry handling $(i,u)$). This produces a genuine ordinary $g_f$-twisted module fitting into a non-split exact sequence $0 \to B \to E \to A \to 0$.
  - **Symmetry without self-duality ($D = -D$)**: By Kong's contragredient isomorphism $\mathcal{I}\binom{B}{I\,A} \simeq \mathcal{I}\binom{A'}{I\,B'}$ (*arXiv:math/0603065*, Prop 4.1), the first slot $I$ is preserved while $A, B$ swap and dualize without changing lowest weights. Hence $D = -D$ without assuming $I \simeq I'$.

### 3. Non-Self-Dual Lattice Realization ($L = \sqrt{18}\mathbb{Z}, I = M^6$)
For the even lattice $L = \sqrt{18}\mathbb{Z}$, the $18$ irreducible $V_L$-modules $M^j$ ($j \in \mathbb{Z}/18\mathbb{Z}$) have lowest weights $h_j = \min(j, 18-j)^2/36$. Taking $I = M^6$ gives $h_6 = 1 \in \mathbb{Z}$ and $I' = M^{12} \not\simeq I$. By coset-addition fusion ($j \mapsto j+6$), we have $h_j - h_{j+6} \equiv -j/3 - 1 \pmod{\mathbb{Z}}$, yielding $D = \{0, 1/3, 2/3\} \subset \mathbb{Q}/\mathbb{Z}$ (each residue occurring $6$ times). Thus among all primitive orders $T \ge 2$, $g_{r/T}$ fails to be regular **if and only if $T = 3$** (with explicit non-split witnesses at $j=2$ for $r=1$ and $j=1$ for $r=2$), while every $T \ne 3$ yields a non-zero semisimple twisted category equivalent to $V_L$-mod.

## Independent Verification

Run with Python 3.9+ (pure standard library, zero third-party dependencies, offline):

```sh
python -B -S verify_han_shen_2612_38418_voa_twisted_regularity.py
python -B -S -O verify_han_shen_2612_38418_voa_twisted_regularity.py
```
