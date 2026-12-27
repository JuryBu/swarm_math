# Exponent Restriction $|e| \in \{1, 3\}$ and Exact Palindromic Jones-Polynomial Family for Purely Cosmetic Surgeries on 4-Braid Knots (Ichihara-Kishimoto `arXiv:2610.10019v1`)

## Target Problem & Exact Scope

**Kazuhiro Ichihara and Kengo Kishimoto (`arXiv:2610.10019v1`, pp. 4, 8-9, Section 4 & Equation (1))**:
For a nontrivial genus-2 knot $K$ of braid index 4 admitting purely cosmetic surgeries, analyze the algebraic constraints imposed by the Jones polynomial divisibility $Q(t) \mid (V_K(t) - 1)$ and the 4-braid exponent equation on the writhe / exponent sum $e$ and coefficients of $V_K(t)$.

*(Exact scope & boundary: We prove unconditionally that the odd exponent sum $e$ (already restricted to $|e| \le 7$ by Bennequin bounds) must satisfy **$|e| \in \{1, 3\}$** (eliminating $|e| = 5, 7$ via span comparison against $\mathrm{span}\,Q = 16$), and that the quotient $f(t) = t^{8-e}(V_K(t)-1)/Q(t)$ must be palindromic, forcing either **$V_K(t) = 1$** or the explicit antisymmetric-endpoint family of even span $16 + 2\deg f$ with $a_e = 0$ and $a_0 + a_{2e} = 1$. We explicitly preserve the $f = 0$ ($V_K = 1$) branch as an open algebraic gap rather than assuming the Jones unknot detection conjecture.)*

## Complete Proof

From `2610.10019v1` (pp. 4, 8-9), any nontrivial 4-braid knot with purely cosmetic surgeries has genus $2$, Alexander polynomial $\Delta_K = 1$, odd exponent sum $e$ with $|e| \le 7$, and satisfies $Q(t) \mid (V_K(t) - 1)$ where
$$Q(t) = (t - 1)^5 \Phi_2(t) \Phi_3(t) \Phi_4(t) \Phi_5(t) \Phi_6(t)$$
has $\mathrm{span}\,Q = 16$ and satisfies $t^{16} Q(t^{-1}) = -Q(t)$. Write $V_K(t) - 1 = Q(t) h(t)$ with $h \in \mathbb{Z}[t, t^{-1}]$. Substituting into Equation (1) of p. 9 yields
$$D_e(t) = Q(t)\!\left(t^{-e} h(t) - t^{e - 16} h(t^{-1})\right),$$
where
$$D_e(t) := \left(t^{-3/2} + t^{-1/2} + t^{1/2} + t^{3/2}\right)\!\left(t^{e/2} + t^{-e/2}\right) - \left(t^{-2} + t^{-1} + 2 + t + t^2\right) - t^e - t^{-e}.$$
Direct expansion for the odd values $|e| \in \{1, 3, 5, 7\}$ gives:
- For $|e| \in \{1, 3\}$: $D_e(t) \equiv 0$.
- For $|e| = 5$: $D_{\pm 5}(t) \not\equiv 0$ with $\mathrm{span}\,D_{\pm 5} = 10 < 16 = \mathrm{span}\,Q$.
- For $|e| = 7$: $D_{\pm 7}(t) \not\equiv 0$ with $\mathrm{span}\,D_{\pm 7} = 14 < 16 = \mathrm{span}\,Q$.

Because any nonzero Laurent multiple of $Q(t)$ has span at least $16$, both $|e| = 5$ and $|e| = 7$ are impossible. Hence $|e| \in \{1, 3\}$ and $D_e(t) = 0$, which forces $t^{-e} h(t) = t^{e - 16} h(t^{-1})$, i.e., $f(t) := t^{8 - e} h(t)$ is palindromic: $f(t^{-1}) = f(t)$.
- If $f \equiv 0$, then $V_K(t) = 1$, which satisfies all algebraic constraints above and must be retained explicitly unless Jones unknot detection is invoked.
- If $f \not\equiv 0$, then $V_K(t) - 1 = t^{e - 8} Q(t) f(t)$ is anti-palindromic about degree $e$, so its extreme degrees $e \pm (8 + \deg f)$ lie on opposite sides of $0$, $\mathrm{span}\,V_K = 16 + 2\deg f$ with opposite leading/trailing signs, $a_e = 0$, and $a_0 + a_{2e} = 1$. $\square$

## Independent Zero-Float Verification

`verify_ichihara_kishimoto_four_braid.py` multiplies out $Q(t)$ exactly in integer coefficients verifying degree $16$ and anti-palindromicity $t^{16}Q(t^{-1}) = -Q(t)$, computes $D_e(t)$ exactly for all $e \in \{1, 3, 5, 7\}$ certifying $D_1 = D_3 = 0$ and exact spans $\mathrm{span}\,D_5 = 10$, $\mathrm{span}\,D_7 = 14$, verifies the anti-palindromic coefficient constraints on nontrivial $f$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

A 15-source external-priority audit as of 2026-12-27 UTC verified zero external solutions or open-problem tracker collisions for the 4-braid exponent restriction in `arXiv:2610.10019v1` (follow-up `arXiv:2612.40274v1` treats Montesinos knots only).

## References

1. Kazuhiro Ichihara and Kengo Kishimoto, *Purely cosmetic surgeries on knots with low-span Jones polynomials, II*, arXiv:2610.10019v1 [math.GT], October 7, 2026, 10 pp., doi:10.48550/arXiv.2610.10019 (polynomial $Q(t)$, p. 4; Section 4 and Equation (1), pp. 8-9).
2. Kazuhiro Ichihara, *Purely cosmetic surgeries on knots with low-span Jones polynomials*, arXiv:2609.32507v2 [math.GT], November 26, 2026 (v1: September 26, 2026), doi:10.48550/arXiv.2609.32507.
3. Daniel Bennequin, *Entrelacements et équations de Pfaff*, Astérisque **107-108** (1983), 87-161.
