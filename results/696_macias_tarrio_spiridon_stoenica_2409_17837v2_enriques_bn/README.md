# Two-Node Counterexample for the First Brill--Noether Locus on an Enriques Surface

## Problem Source
- **Paper**: I. Macías Tarrío, C. Spiridon, and A. Stoenică, *Brill-Noether loci on an Enriques surface covered by a Jacobian Kummer surface*, *Archiv der Mathematik* **125** (2025), no. 2, 145--156, DOI: `10.1007/s00013-025-02129-7`, `arXiv:2409.17837v2`.
- **Target**: **Question 3.4** (published VoR p. 151; `arXiv:2409.17837v2`, p. 7), asking whether for divisors satisfying the three hypotheses of [1, Theorem 3.3], every irreducible component of the slope-stable rank-$2$ bundle moduli space $M_H(2; c_1(V), c_2(V))$ is *not* contained in the first untwisted Brill--Noether locus $W_H^1 = \{E \in M_H : h^0(Y, E) \ge 1\}$.

## Main Results
1. **Negative Resolution for Every Ample Polarization (Theorem)**:
   - On the Jacobian Kummer K3 double cover $\pi: X \to Y$ of the Enriques surface $Y$, take the two-node divisor $D = E_0 + E_{14}$ and $V = \pi_* \mathcal{O}_X(D)$. Its involution mates $T_{456}, T_{156}$ are pairwise disjoint from $E_0, E_{14}$, so $D^2 = -4$, $D \cdot \theta D = 0$, and $D$ satisfies all three hypotheses of [1, Theorem 3.3].
   - Preserving the essential $2$-torsion canonical factor gives $L = \det V = \mathcal{O}_Y(R) \otimes K$ ($R = A + B$ a sum of two disjoint $(-2)$-curves), a nowhere-vanishing canonical section $0 \to \mathcal{O}_Y \to V \to L \to 0$, and invariants $c_2(V) = 0$, $c_1(V)^2 = -4$, $\chi(V) = 0$.
   - Rigidity of $R$ yields $h^0(\mathcal{O}_Y(R)) = 1$, $h^0(L) = 0$, $h^1(L^{-1}) = 2$, hence a $\mathbf{P}^1$-family of nonsplit locally free extensions with $h^0(E) = h^0(E \otimes K) = 1$ whose nonempty slope-stable open locus $U_H \subset \mathbf{P}^1$ injects into $M_H$ for *every* ample $H$.
   - By the canonical-cover descent criterion (Takemoto [5, Lemma (1.12)], Kim [6, §2]), any stable bundle in $U_H$ fixed by $E \mapsto E \otimes K$ is $\pi_* M$ for a line bundle $M$ with $\pi_* F = R$, allowing at most $4$ effective lifts in $2$ deck orbits (hence at most $2$ fixed points in $U_H$). At any nonfixed point $E \in U_H$, $\operatorname{Ext}^2(E, E) = \operatorname{Hom}(E, E \otimes K)^* = 0$ and $\dim \operatorname{Ext}^1(E, E) = 1$, so $M_H$ is smooth of dimension $1$ at $E$ and the curve closure $C_H \subset W_H^1$ is an entire irreducible component of $M_H$.
2. **Exact Identification of the Claim 2 Dimension Jump**:
   - Because $Z = \varnothing$, $h^0(I_Z \otimes L \otimes K) = h^0(\mathcal{O}_Y(R)) = 1 \neq 0$, lifting the projective extension dimension from $3c_2 - c_1^2/2 - 2 = 0$ to $1$. Unlike [1, Example 3.6] ($\chi > 0$), [1, Remark 3.10] ($D' = E_0 + E_{12}$, $c_2 = 1$), or Hauzer [4, Theorem 0.1 & Lemma 1.5] ($c_2 = 1, \chi = 1$), the component arises at $\chi = 0, c_2 = 0$ for every polarization.

## Contents & Independent Verification
- `manuscript.md`: Complete short paper incorporating all independent referee refinements (citing Takemoto [5, Lemma (1.12)] and Kim [6, §2] directly in §3, adding the explicit global $H^2(Y, E') = 0$ verification for [1, Theorem 2.3], distinguishing [1, Remark 3.10]'s $c_2=1$ two-node pair $E_0+E_{12}$, and specifying Hauzer [4, Theorem 0.1 and Lemma 1.5]).
- `verify_enriques_brill_noether.py`: Primary offline pure Python 3.9+ standard-library verifier checking the $16_6$ incidence table, involution symmetry, all $120$ distinct node pairs ($72$ disjoint-orbit / $48$ intersecting-orbit) plus $16$ double-node controls, witness Chern/cohomology/tangent invariants, the $4$-lift / $2$-orbit bound, and `24/24` physical single-line mathematical mutations (`--mutate`).
- `independent_verify_enriques_brill_noether.py`: Zero-shared-code independent verifier written from scratch from `manuscript.md`, reconstructing the Kummer $16_6$ configuration via the $\mathbb{F}_2^6/\langle \mathbf{1}\rangle$ Hamming-distance-$1$ binary code and involution translation $v_\theta = \{4,5,6\}$, verifying the full $32 \times 32$ intersection matrix $M_{32}$ and its $\theta$-invariance, subdivisor noninvariance, explicit contrast with [1, Remark 3.10] ($c_2=1$), dual independent computation of $h^1(L^{-1})=2$ via Riemann--Roch and $0 \to K(-R) \to K \to K|_A \oplus K|_B \to 0$, Claim 2 jump, Yoshioka Mukai square and Yamada bound, global $H^2$-vanishing slope check, and `22/22` independent physical single-line mathematical mutations (`--mutate`).

```bash
python -B -S verify_enriques_brill_noether.py
python -B -S -O verify_enriques_brill_noether.py
python -B -S verify_enriques_brill_noether.py --mutate
python -B -S independent_verify_enriques_brill_noether.py
python -B -S -O independent_verify_enriques_brill_noether.py
python -B -S independent_verify_enriques_brill_noether.py --mutate
```
