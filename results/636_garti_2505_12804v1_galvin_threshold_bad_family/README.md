# Unconditional ZFC Refutation of Alouf's Singular Galvin Threshold Question via Index-Cutoff Bad-Family Assembly (Garti, *C. R. Math.* 363 (2025), Question 12)

- **Target Source**: Shimon Garti, *Magidor-like forcing and the cofinality of the Galvin number*, *Comptes Rendus Mathématique* **363** (2025), 1003–1011 (`DOI: 10.5802/crmath.760`, `arXiv:2505.12804v1`), **Question 12** (v1 **Question 3.2**, attributed to Eran Alouf), plus a published-literature note on the $V = L(\mathbb{R})$ special case of **Questions 10** (v1 **Question 2.4**).
- **Status**: Complete unconditional negative resolution in **$\mathrm{ZFC}$** of **Question 12 / v1 Question 3.2** (note: **Questions 10 / v1 Question 2.4** in an arbitrary $\mathrm{ZF}+\mathrm{AD}$ ground model remains open and is explicitly marked as not resolved here). Passed independent zero-code blind peer review (**`0 P0 / 0 P1 / 3 P2`**, all three exposition/attribution P2 points 100% incorporated into `proof.md`).

## Main Results (`proof.md`)

1. **General Index-Cutoff Bad-Family Assembly (Theorem 1, $\mathrm{ZFC}$)**: Let $\kappa$ be an uncountable regular cardinal, $\mathcal{F}$ a proper filter on $\kappa$ containing all final segments $[i, \kappa)$, and $\mu$ a singular cardinal with $\operatorname{cf}(\mu) = \kappa$. If bad subfamilies of $\mathcal{F}$ exist in cardinalities $\lambda_i$ cofinal below $\mu$, trimming each level $i < \kappa$ via $T_i(C) = C \cap [i, \kappa)$ produces a bad subfamily $\mathcal{I} = \bigcup_{i < \kappa} T_i[\mathcal{C}_i]$ of cardinality exactly $\mu$ (preserving club membership when all inputs are clubs):
   - Every fiber $T_i^{-1}(\{X\})$ lies above $X \in \mathcal{F}$, so badness bounds its size by $< \kappa$ with **no cardinal arithmetic assumptions**; since $\lambda_i > \kappa$, $|\mathcal{I}_i| = \lambda_i$ and $|\mathcal{I}| = \mu$ regardless of cross-level duplicates.
   - For any $B \in \mathcal{F}$, properness gives $\beta = \min(B) < \kappa$, confining all sets $X \in \mathcal{I}$ above $B$ to the $|\beta + 1| < \kappa$ levels $i \le \beta$, each contributing $< \kappa$ sets; regularity of $\kappa$ yields $< \kappa$ sets in total.
   - For $\operatorname{cf}(\mu) < \kappa$, the naive union already suffices without tail cutoffs.
2. **Unconditional $\mathrm{ZFC}$ Refutation of Alouf's Question (Corollary 2)**: If $\mu = \mathfrak{gp} > \operatorname{cf}(\mu) = \omega_1$, taking cofinal successor cardinals $\lambda_i = \theta_i^+$ below the limit cardinal $\mu$ supplies bad club families $\mathcal{C}_i$ by minimality of $\mathfrak{gp}$, so Theorem 1 constructs a bad family of $\mu$ distinct clubs on $\omega_1$. Thus Alouf's three conditions ($\mu > \operatorname{cf}(\mu) = \omega_1$, $\mathfrak{gp} = \mu$, and $\mathrm{Gal}(\mathcal{D}_{\aleph_1}, \aleph_1, \mu)$) cannot hold simultaneously in any model of $\mathrm{ZFC}$. (Clarifies the distinction from earlier conditional uses in Garti–Hayut–Horowitz–Magidor [2, Thm. 1.3(B)] and does not refute the consistency of $\operatorname{cf}(\mathfrak{gp}) = \omega_1$ itself.)
3. **Scope Boundary on the Separate Determinacy Question (Proposition 3)**: For $V = L(\mathbb{R}) \models \mathrm{AD}$, existing theorems (Kechris 1984, Apter–Henle–Jackson 2000 Thm. 11.1 proof & Prop. 6.4, Kleinberg 1970 Thm. 2.1, Apter–Jackson–Löwe 2013) imply both clauses of Garti's Question 10 / v1 Question 2.4 via $\lambda \to (\lambda)^{\omega + \omega}$ in the one-coordinate Henle extension; the general $\mathrm{ZF}+\mathrm{AD}$ ground model remains open.

## Independent Dual Finite-Incidence Verification Suite (`70/70` Single-Line Physical Mutations Killed)

Both scripts are 100% offline, pure 7-bit ASCII, LF-only Python 3.9+ standard-library verifiers (zero floats, zero `ast.Div`, zero `assert`, byte-identical stdout across `-B -S` and `-B -S -O`, empty stderr). They verify the finite combinatorial tail-cutoff incidence mechanism and do not replace the transfinite $\mathrm{ZFC}$ proof.

| Script | Role | Physical Single-Line Mutations Killed |
|---|---|---:|
| `verify_garti_galvin_cofinality.py` | Author finite-incidence verification suite (`n=4` fixture sum `640`, fiber/cutoff/witness-min identity suites) | `34 / 34` |
| `audit_verify_garti_galvin_cofinality.py` | Independent clean-room blind-referee verification suite (`640` fixture, `960` indexed trials, `1,080` level models, `4,096` cross-level duplicate triples) | `36 / 36` |
| **Combined** | **Dual zero-shared-code offline suite** | **`70 / 70`** |

### Reproduction Commands

```bash
python3 -B -S verify_garti_galvin_cofinality.py
python3 -B -S -O verify_garti_galvin_cofinality.py
python3 -B -S verify_garti_galvin_cofinality.py --mutate
python3 -B -S -O verify_garti_galvin_cofinality.py --mutate

python3 -B -S audit_verify_garti_galvin_cofinality.py
python3 -B -S -O audit_verify_garti_galvin_cofinality.py
python3 -B -S audit_verify_garti_galvin_cofinality.py --mutate
python3 -B -S -O audit_verify_garti_galvin_cofinality.py --mutate
```
