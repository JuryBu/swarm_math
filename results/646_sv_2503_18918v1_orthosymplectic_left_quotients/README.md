# 646 — Disproof and Super-Parity Repaired Equivariant Isomorphism for Orthosymplectic Quadratic Left Quotients (Sam–VandeBogert, *J. Comb. Algebra* 2026, Conjecture 7.2.2)

## Target Problem

- **Source**: S. V. Sam and K. VandeBogert, *An infinite-dimensional character coincidence between Lie algebras of type B and BC*, `arXiv:2503.18918v1` (published Online First in *Journal of Combinatorial Algebra*, 2026-10-28, `doi:10.4171/JCA/133`), **Conjecture 7.2.2** (§7.2, `inf-coincidence.tex:1581-1590`).
- **Statement**: For $U = \mathbb{C}^{2m|1}$ and $E$ of dimension $n$, is the quadratic left quotient $Z'_{U,E}$ $\operatorname{SpO}(U)$-equivariantly isomorphic to $C^{\otimes n}$ (with Hilbert series $(1+t)^{(2m+1)n}$)?

## Main Result

- **Complete disproof of the unshifted v1 conjecture for all $m \ge 0, n \ge 1$ + exact full-parameter parity-repaired theorem & dual character computation**:
  1. **Unshifted disproof & exact character**: Under the preprint's unshifted parities, $A(E) = Z'_{U,E}$ is infinite-dimensional for every $m \ge 0, n \ge 1$ (already at $n=1$ where $R_- = 0$; at $m=n=1$ degree $2$ has dimension $6 \ne 3$), with exact full torus character $\operatorname{ch} A(E) = \prod_{i=1}^n \prod_{a\in D}(1 - x_i a)^{-1}$ and Hilbert series $(1-t)^{-(2m+1)n}$, plus even $\operatorname{SpO}(U)$-equivariant decomposition $A(E)_\alpha \simeq \bigotimes_i A(\mathbb{C})_{\alpha_i}$.
  2. **Parity-repaired finite typical parabolic module**: Reversing row parity to $W = \Pi U$ and swapping $\Lambda^2 E \leftrightarrow S^2 E$ yields a left quotient $T(E)$ realized as a finite-dimensional typical irreducible scalar parabolic quotient of $\mathfrak{osp}(2n+1\mid 2m)$ at $\ell = (s-2)/2 = -m - \frac{1}{2}$, with exact full torus character $\operatorname{ch} T(E) = \prod_{i=1}^n \prod_{a\in D}(1 + x_i a)$ and Hilbert series $(1+t)^{(2m+1)n}$ via Kac's typical splitting and character formulas.
  3. **Degreewise target parity shift $\Pi^d$ & full-group lift**: Even after repairing the algebra and relations, an even $\operatorname{SpO}(U)$-equivariant isomorphism to $C^{\otimes n}$ fails unless the target receives the degreewise parity shift $\Pi^{|\alpha|}$ ($P = k$ on $T(E)$ vs. $P = (-1)^d k$ on $C^{\otimes n}$), which also matches the disconnected involution $h_1 = (I_{2m}, -1)$.
  4. **Schur-transpose duality**: Evaluating the polynomial functor $T(-)$ at the purely odd column space $\Pi E$ transports $T$ to $A$ with explicit relative sign factor $(-1)^{p_b}$ and flips the dual Cauchy expansion into the ordinary Cauchy expansion, yielding the exact multigraded character of $A(E)$.

## Independent Verification & Audit

- **Independent zero-code blind review**: Passed with **`0 P0 / 0 P1 / 2 P2`**; both P2 refinements (explicit relative sign factor $F_{ab} = (-1)^{p_b} B_{ab}$ and $(F^{-1})_{ab} = (-1)^{p_b} c_{ab}$ for odd-column transport, plus explicit citations to Sam–Snowden `arXiv:1209.5122` and Sam–VandeBogert Prop. 4.1.2 & §6) were fully incorporated.
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_spo_tensor_power.py`: exact PBW/weight verification across $(m,n)$ + `11/11` physical single-line source mutations rejected (`--mutate`).
  - `independent_verify_spo.py`: independent blind-referee clean-room verifier checking 7 $(m,n)$ ranks, `19,255` ordered $D$-$D$ superbracket matrix identities, `162` polarized $Yq$ singularity identities (plus wrong-$\ell$ negative controls), exact Laurent Weyl-sum cross-multiplications, independent SSYT Cauchy/dual-Cauchy checks, and full $P, k, h_1$ parity/mismatch counts.

## Files

- `paper.md` — Complete self-contained manuscript.
- `verify_spo_tensor_power.py` — Primary offline verifier (`11/11` mutations killed).
- `independent_verify_spo.py` — Independent blind-referee clean-room verifier.
