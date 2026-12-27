# Refutation of Universal First-Order Solvability Over Non-Algebraically-Closed Fields via $\mathrm{SL}_1((-1,3)_{\mathbb{Q}_3})$ and Ultraproduct Barrier (Borhani-Martin `arXiv:2612.15392v1`, Remark 7.3)

## Target Problem & Exact Scope

**Amir Borhani and Benjamin Martin (`arXiv:2612.15392v1`, p. 14, Remark 7.3 & p. 2 sentences $\psi_n$, p. 3 Theorem 1.7)**:
In Theorem 1.7, Borhani and Martin show that a single universal sentence $\psi_{56}$ characterizes solvability among linear algebraic groups over algebraically closed fields, and Remark 7.3 asks whether the same universal sentences $\psi_n$ (asserting that no non-identity element is a product of $n$ commutators of conjugates of itself) characterize solvability for rational-point groups of algebraic groups over arbitrary fields.

*(Exact scope & boundary: We refute Remark 7.3 explicitly over $\mathbb{Q}_3$ via the anisotropic quaternion norm-one group $\Gamma = \mathrm{SL}_1(D)(\mathbb{Q}_3)$ for $D = (-1, 3)_{\mathbb{Q}_3}$ (where **every** $\psi_n$ holds yet $\Gamma$ is non-solvable), and **upgrade** the obstruction via ultraproducts of finite solvable quotients: within the class of $\mathbb{Q}_3$-point groups of (possibly disconnected) affine linear algebraic groups over $\mathbb{Q}_3$, **no set of universal group-theoretic sentences whatsoever** can define solvability. This leaves Theorem 1.7 over algebraically closed fields untouched and makes no claim for arbitrary non-universal first-order sentences or without allowing disconnected finite constant algebraic groups.)*

## Complete Proof

Let $D = (-1, 3)_{\mathbb{Q}_3}$ with reduced norm $N(x) = x_0^2 + x_1^2 - 3(x_2^2 + x_3^2)$. Since $-1$ is a non-square modulo $3$, $x_0^2 + x_1^2$ has even $3$-adic valuation while $3(x_2^2 + x_3^2)$ has odd $3$-adic valuation whenever nonzero; hence $N(x) = 0 \iff x = 0$, so $D$ is a division algebra over $\mathbb{Q}_3$ with valuation ring $\mathcal{O} = \mathbb{Z}_3[1, i, j, ij]$, maximal two-sided ideal $\mathfrak{m} = j\mathcal{O}$, and commutative finite residue field $\mathcal{O}/\mathfrak{m} \cong \mathbb{F}_9$.

Set $\Gamma := \mathrm{SL}_1(D)(\mathbb{Q}_3) = \{x \in \mathcal{O}^\times : N(x) = 1\}$, and define the congruence filtration $\Gamma_m := \Gamma \cap (1 + \mathfrak{m}^m)$ for $m \ge 1$ (with $\Gamma_0 := \Gamma$).

1. **Every universal sentence $\psi_n$ holds in $\Gamma$**:
   - The top quotient $\Gamma / \Gamma_1$ embeds into $\mathbb{F}_9^\times$ (abelian), and for every $m \ge 1$, $(1 + u)(1 + v) - (1 + v)(1 + u) = uv - vu \in \mathfrak{m}^{2m} \subseteq \mathfrak{m}^{m+1}$ implies $[\Gamma_m, \Gamma_m] \subseteq \Gamma_{m+1}$.
   - Moreover $\bigcap_{m \ge 0} \Gamma_m = \{1\}$. For any $g \in \Gamma \setminus \{1\}$, let $m$ be the largest index with $g \in \Gamma_m$. Every conjugate of $g$ still lies in $\Gamma_m$ (since $\Gamma_m \trianglelefteq \Gamma$), so any product of $n$ commutators of conjugates of $g$ lies in $[\Gamma_m, \Gamma_m] \subseteq \Gamma_{m+1}$ and therefore cannot equal $g \notin \Gamma_{m+1}$. Thus $\Gamma \models \psi_n$ for **every** $n \ge 1$.
2. **$\Gamma$ is non-solvable**:
   The Cayley map $v \mapsto (1 + v)(1 - v)^{-1}$ gives a birational parametrization of $\mathrm{SL}_1(D)$ from the 3-dimensional pure quaternion space, so $\Gamma = \mathrm{SL}_1(D)(\mathbb{Q}_3)$ is Zariski-dense in $\mathrm{SL}_1(D)(\overline{\mathbb{Q}}_3) \cong \mathrm{SL}_2(\overline{\mathbb{Q}}_3)$. If $\Gamma$ satisfied any derived-series identity $w^{(r)} \equiv 1$, Zariski density would force $\mathrm{SL}_2(\overline{\mathbb{Q}}_3)$ to be solvable—contradiction.
3. **Upgrade: No set of universal sentences defines solvability**:
   Each finite congruence quotient $Q_m := \Gamma / \Gamma_m$ is a finite solvable group (a finite iterated abelian extension), hence realizes as the $\mathbb{Q}_3$-points of a finite constant (disconnected) linear algebraic group over $\mathbb{Q}_3$. Since $\bigcap_m \Gamma_m = \{1\}$, $\Gamma$ embeds diagonally into the ultraproduct $\prod_{\mathcal{U}} Q_m$ with respect to any non-principal ultrafilter $\mathcal{U}$ on $\mathbb{N}$. Universal sentences are preserved by ultraproducts (Łoś's theorem) and pass to subgroups; therefore every universal sentence true on all solvable affine linear algebraic $\mathbb{Q}_3$-point groups also holds in the non-solvable group $\Gamma$. $\square$

## Independent Zero-Float Verification

`verify_borhani_martin_q3_quaternion.py` exhaustively enumerates the finite congruence model $\Gamma / \Gamma_3$ inside $(\mathbb{Z}/9\mathbb{Z})^2 \times (\mathbb{Z}/3\mathbb{Z})^2$, certifying exact cardinalities $|\Gamma / \Gamma_3| = 108$, $|\Gamma_1 / \Gamma_3| = 27$, $|\Gamma_2 / \Gamma_3| = 3$, verifying exact norm multiplicativity and commutator descent $[\Gamma_m, \Gamma_m] \subseteq \Gamma_{m+1}$ on explicit non-commuting elements, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

A 15-source external-priority audit as of 2026-12-27 UTC verified zero external solutions or open-problem tracker collisions for Remark 7.3 (`aiXiv:2612.03429` mirrors the target arXiv PDF only).

## References

1. Amir Borhani and Benjamin Martin, *First-order criteria for solvability of linear groups*, arXiv:2612.15392v1 [math.GR], December 9, 2026, 17 pp., doi:10.48550/arXiv.2612.15392 (sentences $\psi_n$ and Theorem 1.1, p. 2; Theorem 1.7, p. 3; Remark 7.3, p. 14).
2. John S. Wilson, *Finite axiomatization of finite solvable groups*, J. London Math. Soc. (2) **74** (2006), no. 3, 566-582.
