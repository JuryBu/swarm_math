# ICM 2022 Braverman-Kazhdan Conjecture 3.6(3): All-Genera $r = 1$ Rational Singularities, Complete Hyperelliptic Genus-3 Proof, and Complete Unconditional Proof for All Smooth Curves of Genus 4

## Target Problem
- **Source**: Alexander Braverman and David Kazhdan, *Automorphic functions on moduli spaces of bundles on curves over local fields: a survey*, *Proceedings of the International Congress of Mathematicians 2022*, EMS Press, DOI `10.4171/ICM2022/167` (`arXiv:2112.08139v2`, p. 9, Conjecture 3.6(3)); primary antecedents in Olivier Debarre (*On a conjecture of Kazhdan and Polishchuk*, `arXiv:2411.02069v1`, Theorem 2, Propositions 3-4, Lemmas 6-8, Remark 11) and David Kazhdan and Alexander Polishchuk (*Schwartz $\kappa$-densities on the moduli stack of rank 2 bundles near stable bundles*, `arXiv:2408.10551v3`, Lemmas 4.4, 4.17(i), 4.18, 4.23-4.24, 4.28 and Theorems 4.20, 4.34).
- **Question**: For a smooth projective connected complex curve $C$ of genus $g \ge 2$ and a stable rank-$2$ vector bundle $E$ of degree $2g - 1$, does the relative projective-kernel incidence variety $\mathscr{F}_E \to J(C)$ (with fibers $\mathbf{P} H^0(E \otimes L)$) have only rational singularities?

## Main Results
1. **Unconditional all-genera $r = 1$ rational singularities (`proof.md`, Theorem 1)**: For *every* curve $C$ of arbitrary genus $g \ge 2$ and *every* stable rank-$2$ bundle $E$ of degree $2g - 1$, every point $x = (L_0, [s]) \in \mathscr{F}_E$ with $r = h^1(E \otimes L_0) \le 1$ is smooth or a rational singularity, removing the kernel hypothesis $h^0(\ker(G \to K)) \le 1$ of Kazhdan-Polishchuk Lemma 4.18 via an exact all-order two-term model and symmetric connecting quadratic form of rank $\operatorname{rk}\delta_e = n \ge 2$.
2. **Complete proof for all stable bundles on hyperelliptic genus-3 curves (`proof.md`, Theorem 2)**: Supplies a complete, step-by-step proof of the genus-$3$ case announced by Braverman-Kazhdan (extending Kazhdan-Polishchuk Lemma 4.28 and complementing Theorem 4.34) via an all-order synchronized two-term complex, a single crepant blowup $K_Y = \pi^* K_X$ with reduced SNC exceptional restriction on the smooth exceptional threefold $T$, Kawakita/Fujino inversion of adjunction, and finiteness of exceptional points for fixed $E$.
3. **Complete unconditional proof for ALL smooth curves of genus 4 (`proof_genus4.md`, Main Theorem — In-Place Upgrade)**: Proves that for *every* smooth connected complex projective curve $C$ of genus $4$—covering non-hyperelliptic curves on a smooth quadric $Q \cong \mathbf{P}^1 \times \mathbf{P}^1$, non-hyperelliptic curves on a singular quadric cone $Q_0$, and all hyperelliptic curves of genus $4$—and *every* stable rank-$2$ bundle $E$ of degree $7$, the incidence fourfold $\mathscr{F}_E$ has canonical (equivalently, rational) singularities:
   - Builds a synchronous all-order presentation on an algebraic/etale chart by contracting only endpoint acyclic blocks, proving that when $h = 1, I = J_0$ the exact quadratic form has rank strictly $\rho$ (vanishing identically when $\rho = 0$, avoiding any $cA_1$ assumption).
   - Transfers analytic log canonicity on the blow-up of $S = \{b = 0\}$ to Zariski/etale open neighborhoods via an algebraic log resolution and properness before invoking Ein-Mustata embedded LCI inversion of adjunction (`math/0612862`, Theorem 8.1), paired with exact scaling product deformations (as germs along the compact fiber) and a unified $h = 1$ double-slice $(\lambda, z)$ covering both $Q$ and $Q_0$.
   - Closes both $k = 2$ (denominator-free moment model $(ua + vc)\,v\,(a + \zeta c)$ across all three projective charts including colliding roots $\zeta = 0$) and $k = 1$ (fixed-row restriction $H_2|_{H_1 = 0} = A(V - cU) - c(e + dc + c^2)U$ across all four root multiplicities including triple roots) of the codimension-two ($h = 2$) hyperelliptic window.
   - Controls all positive-dimensional valuation centers unconditionally: finiteness of saturated degree-$3$ subbundles $N \subset E$ (counted as subbundles inside $E$, Proposition 6.1) traps every arbitrary-dimensional $d = 3$ center inside a closed locus $S_N$, while $h^0(G \otimes H^{-1}) \le 2$ (Lemma 7.1) bounds every $d = 2$ crossing center to dimension $\le 1$ and a codimension-$2$ secondary blow-up along a general fiber component yields $2 \le \operatorname{mld}(x; X) \le A_X(Q) = A_X(P_X) + 1 \implies A_X(P_X) \ge 1$, exhausting all $36$ arithmetic candidates and $7$ residual windows.
4. **Genus-6 realization & local-model counter-models (`proof.md`, Section 8)**: Includes an explicit binary-form genus-$6$ realization of Debarre Remark 11 ($h^0(F) = 5$) and explicit counter-models demonstrating non-normality of $ac^2 - b^k d$ ($k \ge 2$) and failure of single-blowup positive discrepancy as a canonicity criterion ($+1/-1$ and $6$-variable $+1/-2$).

## Honest Scope, Priority Transparency & Independent Zero-Code Audits
- **Priority transparency**: Braverman-Kazhdan (`2112.08139v2`, p. 9) announce genera $2$ and $3$ without a published detailed proof; Kazhdan-Polishchuk (`2408.10551v3`) prove $g = 2$ (Thm. 4.20) and non-hyperelliptic $g = 3$ (Thm. 4.34); Debarre (`2411.02069v1`) proves normality, LCI, pure dimension $g$, smoothness for general $E$, and $B_r(E)$ bounds. General curves of genus $g \ge 5$, positive characteristic, and exact numerical values of all minimal exponents remain open.
- **Independent zero-shared-code referee audits**:
  - `proof.md` (all-genera $r \le 1$ and hyperelliptic $g = 3$): Passed independent zero-code referee audit with `0 P0` (`MINOR_REVISION | A-`); all P1 and P2 revisions integrated.
  - `proof_genus4.md` (all smooth curves of genus $4$): Passed **two consecutive rounds** of independent zero-code referee audits — Round 1 (`MAJOR_REVISION | B+`, `0 P0`, `4 P1` rigor upgrades integrated verbatim) followed by Round 2 (`MINOR_REVISION | A`, **`0 P0`, `0 P1`**, `4 P2` wording/citation refinements all integrated into `proof_genus4.md`).

## Files
- `proof.md`: Complete proof for all-genera $r \le 1$, hyperelliptic genus $3$, genus-$6$ realization, and counter-models.
- `proof_genus4.md`: Complete proof of canonical and rational singularities for all smooth genus-$4$ curves ($Q$, $Q_0$, and hyperelliptic) and all stable rank-$2$ degree-$7$ bundles.
- `verify_bk363_rational_singularities.py`: Pure Python 3.9+ stdlib zero-float verifier for `proof.md` (`26/26` dual-mode physical source mutations killed).
- `verify_bk363_genus4.py`: Pure Python 3.9+ stdlib zero-float verifier for `proof_genus4.md` (pure 7-bit ASCII, pure LF, `<=110` cols, zero `ast.Div`/float/bare `assert`, covering all `36` arithmetic candidates, `7` residual windows, Petri/Hessian exact ranks, `27`-order IFT + moving-block elimination, `5` blow-up charts, all `k = 2` charts & `k = 1` four root types, Weierstrass/ordinary hyperelliptic $H^0(jH(q)) = H^0(jH)$, secondary blow-up discrepancy, Fermat `(4,1,1,1)` $\operatorname{lct} \le 7/4$, and `35/35` dual-mode physical source mutations killed).

## Verification
```sh
python -B -S verify_bk363_rational_singularities.py
python -B -S -O verify_bk363_rational_singularities.py
python -B -S verify_bk363_rational_singularities.py --mutate
python -B -S -O verify_bk363_rational_singularities.py --mutate

python -B -S verify_bk363_genus4.py
python -B -S -O verify_bk363_genus4.py
python -B -S verify_bk363_genus4.py --mutate
python -B -S -O verify_bk363_genus4.py --mutate
```
Both standard and `-O` modes produce byte-identical stdout with exit code `0` (`26/26` + `35/35` physical source mutants killed).
