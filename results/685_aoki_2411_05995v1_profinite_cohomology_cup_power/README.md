# The Least Size of a Locally Profinite Space with a Nonzero Cup Power

## Problem Source
- **Paper**: Ko Aoki, *On cohomology of locally profinite sets*, *Proceedings of the London Mathematical Society* (3) **132** (2026), no. 5, e70159, DOI: `10.1112/plms.70159`, `arXiv:2411.05995v1`.
- **Target**: **Question 2.14** (p. 6 of published VoR / arXiv v1) — asking whether the cardinality and weight bound $\aleph_{2d-1}$ in Theorem C for a locally profinite space carrying a nonzero $d$-fold product of degree-one $\mathbf{F}_2$-sheaf cohomology classes is optimal.

## Main Results
For every finite integer $d \ge 1$ (entirely within ZFC, for ordinary sheaf cohomology with constant $\mathbf{F}_2$ coefficients):
1. **Exact Optimal Size & Weight (Main Theorem, resolving Question 2.14)**:
   There exists a locally profinite space $Y$ with $|Y| = w(Y) = \aleph_d$ and a single double-cover class $u \in H^1(Y; \mathbf{F}_2)$ whose $d$-fold cup power satisfies **$u^d \neq 0$** (strictly improving Aoki's $\aleph_{2d-1}$ for every $d \ge 2$, and showing Theorem C is optimal only for $d=1$). Disjointly adjoining $d$ copies of the $d=1$ example produces $d$ linearly independent degree-one classes with nonzero product at the exact same weight and cardinality $\aleph_d$.
2. **Matching Lower Bound**:
   Conversely, every locally profinite space $V$ with $|V| < \aleph_d$ or $w(V) < \aleph_d$ satisfies $H^d(V; A) = 0$ for every discrete abelian group $A$, both by Wiegand's dimension bound and via the normalized Roos derived-limit complex together with the surjective form of Goblot's theorem.
3. **Signed Punctured Product Quotient, Equivariant Thinning & Orbit Parity Detection**:
   - Taking $D_i = \aleph_i \times \{0,1\}$ ($0 \le i \le d$), puncturing $\prod_{i=0}^d D_i^+$ at the all-infinity corner, and dividing by simultaneous sign flip $\tau$ gives a locally profinite space $Y$ of weight and cardinality $\aleph_d$ equipped with a double cover whose ordered Čech cup power $u^d$ is the indicator $a(x) = \prod_{i=0}^{d-1}(s_i(x)+s_{i+1}(x))$ of the two alternating sign words.
   - Thinning any putative coboundary $a = \sum_{i=0}^d b_i$ in descending order $i = d, d-1, \ldots, 0$ isolates a $\tau$-invariant sign cube $\prod_{i=0}^d O_i \cong \{0,1\}^{d+1}$ on which each $b_i$ is independent of bit $i$.
   - Summing over $\tau$-orbits once per orbit defines a parity functional $L$ on $\mathbf{F}_2$-valued $\tau$-invariant functions with $L(b_i) = 0$ (each bit flip acts as a fixed-point-free involution on orbits) yet $L(a) = 1$ (the two alternating words form a single orbit).

## Contents & Independent Verification
- `manuscript.md`: Complete, self-contained ZFC proof incorporating all independent referee refinements (full-index to strictly-increasing ordered Čech comparison and derived cup-product compatibility via Stacks Tags `01ET`, `01FM`, `01FP`/`07MB`, and `0FKV`; precise citation to Wiegand's proof of Theorem 4.1 pp. 292–293; explicit first-face restriction in the normalized Roos complex and $\operatorname{cof}(I) = \aleph_r \le \aleph_m$ case split).
- `verify_profinite_cup_power.py`: Primary offline pure Python 3.9+ stdlib verifier (verifying sign-orbit parity functional, face coboundary ranks for finite cube models, transition cocycle identities, ordered Čech AW product, and `24/24` single-line physical mutations via `--mutate`).
- `independent_verify_profinite_cup_power.py`: Zero-shared-code independent verifier written from scratch directly from `manuscript.md` (independent orbit face-rank calculations up to $d=9$ confirming rank $2^d-1$ vs augmented $2^d$, full-index vs ordered Čech quasi-isomorphism & Leibniz checks, disjoint-union linear independence, integer signed-boundary cone contractions on finite strict-chain nerves, surjective tower Mittag-Leffler checks, and `26/26` single-line physical mutations via `--mutate`).

```bash
python -B -S verify_profinite_cup_power.py
python -B -S -O verify_profinite_cup_power.py
python -B -S verify_profinite_cup_power.py --mutate
python -B -S independent_verify_profinite_cup_power.py
python -B -S -O independent_verify_profinite_cup_power.py
python -B -S independent_verify_profinite_cup_power.py --mutate
```
