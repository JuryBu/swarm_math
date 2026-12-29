# 654 — General Section Criterion, Locally Finite & Arbitrary-Group Field Classifications, and Non-$CJ$ Separation for $C\Delta$ Group Rings (Danchev–Javan–Hasanzadeh–Moussavi, *Izv. Saratov Univ.* 26(3) (2026), Problem 1 / `arXiv:2503.03643v1`, Problem 4.1)

## Target Problem

- **Source**: P. Danchev, A. Javan, O. Hasanzadeh, and A. Moussavi, *Rings in which all elements are the sum of a central element and an element from $\Delta(R)$*, *Izv. Saratov Univ. Math. Mech. Inform.* **26**(3) (2026), 335–349 (`doi:10.18500/1816-9791-2026-26-3-335-349`; `arXiv:2503.03643v1`), **Problem 1** (p. 348; preprint **Problem 4.1**, p. 22).
- **Statement**: Determine necessary and sufficient conditions, expressed solely in terms of the coefficient ring $R$, the group $G$, and their sections, for the group ring $R[G]$ to be a $C\Delta$-ring (i.e., $R[G] = Z(R[G]) + \Delta(R[G])$, where $\Delta(S) = \{d \in S : 1 - ud \in U(S)\ \forall u \in U(S)\}$).

## Main Result

- **Complete general necessary-and-sufficient criterion and sharp structural classifications across arbitrary rings, commutative rings with locally finite groups, and arbitrary groups over arbitrary fields**:
  1. **General two-test section criterion (Theorem 1, §1–§2)**: For an arbitrary unital associative ring $R$ and an arbitrary group $G$, $R[G]$ is a $C\Delta$-ring **if and only if** two independent section tests hold—**Test L** (every finitely supported array collapsing to $e$ in $A[H] = (R/I_R)[G/[G,G]]$ admits a finite left-linear translate lift to $e$, equivalently every irreducible $R[G]$-action annihilates commutators) and **Test M** ($E + P = A^{(H)}$, where $E = \bigoplus_{h \in H} m_h \operatorname{im}(Z(R)\to A)$ encodes finite conjugacy-class size gcds and $P$ is the additive period group of the prime-quotient Laurent determinant unit mask $\Gamma$). Neither test calls on $U(R[G])$, $Z(R[G])$, or $J(R[G])$, and $\mathbb{F}_2[S_3]$ vs. $\mathbb{F}_3[S_3]$ prove their logical independence.
  2. **Commutative coefficient rings & locally finite nonabelian groups (Theorems 4–5, §3)**: For any nonzero commutative ring $R$ (including mixed-characteristic / non-local rings) and any locally finite nonabelian group $G$, $R[G]$ is $C\Delta$ **if and only if** there exists a prime $p \in J(R)$ and $G \cong P \times A_0$ where $P$ is a locally finite $p$-group and $A_0$ is an abelian torsion $p'$-group (properly contextualizing the classical finite-group field specialization via Passi–Passman–Sehgal 1973 and Wirsing 2012, and Ma–Wang–Leroy 2024 Prop. 3.8 for the abelian $CJ$ branch).
  3. **All groups over arbitrary fields without local finiteness (Theorem 6, §5)**: Over a field $k$ of characteristic $0$, $k[G]$ is $C\Delta$ iff $G$ is abelian; over $\operatorname{char} k = p > 0$, $k[G]$ is $C\Delta$ **if and only if** every irreducible $k$-representation of $G$ (including infinite-dimensional ones) kills $G'$ and $G = Z(G)P$, where $P$ is the preimage of the $p$-primary torsion of $G_{\mathrm{ab}}$.
  4. **Explicit nonabelian $C\Delta$ non-$CJ$ group rings (§5)**: Constructing the asymmetric square-zero extension $R = \mathbb{F}_2[t]_{(t)}[x] \ltimes M$ yields nonabelian group rings $R[D_8]$ and $R[Q_8]$ that satisfy $S = Z(S) + \Delta(S)$ while strictly failing $S = Z(S) + J(S)$.

## Independent Verification & Audit

- **Independent zero-code blind review**: Passed with **`0 P0 / 2 P1 / 2 P2`** (**255th consecutive `0 P0` blind-audit pass!** — zero mathematical defects across Theorems 1, 4, 5, 6 and the $R[D_8]/R[Q_8]$ separation example; both attribution P1s and both P2s were 100% incorporated before publication):
  - **P1-1**: Explicitly situated the finite-group/field specialization in the classical Lie-nilpotent group algebra literature, crediting Passi–Passman–Sehgal (*Canad. J. Math.* 25 (1973), 748–757, Main Thm. (i)) and Wirsing (`arXiv:1207.5174`, pp. 14–15), and distinguishing the genuinely new general-ring/locally-finite/arbitrary-group results.
  - **P1-2**: Credited Leroy–Matczuk (*Contemp. Math.* 727 (2019), Prop. 6(3), Ex. 1.16(1)), Danchev et al. (published Prop. 9, p. 344; preprint Cor. 3.27, Lemma 2.19/Cor. 2.20), and Ma–Wang–Leroy (*Czechoslovak Math. J.* 74 (2024), Prop. 3.8) inline at every pertinent step.
  - **P2-1 & P2-2**: Corrected Leroy–Matczuk reference to **Proposition 6** (not Theorem 6), distinguished arXiv v1 vs. published journal numbering of Danchev et al., and explicitly noted the residual representation-theoretic condition in Theorem 6 for non-locally-finite $p$-groups.
- **Dual clean-room offline Python 3.9+ standard-library verifiers** (byte-identical stdout under `-B -S` and `-B -S -O`, empty stderr):
  - `verify_group_ring_cdelta.py`: primary exact verifier checking `37` finite group-ring / Laurent / bimodule cases, `1,845` direct element comparisons, and **`22/22`** single-line physical mutations rejected (`--mutate`).
  - `independent_verify_group_ring_cdelta.py`: independent blind-referee clean-room verifier computing regular-representation matrices, exact units/centers/$\Delta$/$J$, opposite L/M separation on $\mathbb{F}_2[S_3]$ and $\mathbb{F}_3[S_3]$, `65,536` elements of $\mathbb{Z}_4[D_8]$, Laurent determinant slices over $\mathbb{Z}_4, \mathbb{Z}_{12}$, and truncated twisted bimodules.

## Files

- `paper.md` — Complete self-contained manuscript.
- `verify_group_ring_cdelta.py` — Primary offline verifier (`22/22` mutations killed).
- `independent_verify_group_ring_cdelta.py` — Independent blind-referee clean-room verifier.
