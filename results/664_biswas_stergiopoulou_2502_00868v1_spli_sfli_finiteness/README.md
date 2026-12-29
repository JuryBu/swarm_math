# When the Homological Length of Injectives Detects Finiteness of a Group (Biswas–Stergiopoulou, *Bull. Lond. Math. Soc.* 58 (2026), Question 3.25)

## Target Problem
- **Source**: R. Biswas and D.-D. Stergiopoulou, *Gorenstein analogues of a projectivity criterion over group algebras*, `arXiv:2502.00868v1` (published as *Gorenstein analogs of a projectivity criterion over group algebras*, *Bulletin of the London Mathematical Society* **58** (2026), no. 1, e70260, `doi:10.1112/blms.70260`), **Definition 3.20** and **Question 3.25 (i)–(iii)** (pp. 13–15).
- **Questions**: For a commutative Noetherian ring $R$, let $p(B) = \mathrm{spli}(B) = \sup_{I\ \mathrm{inj}} \operatorname{pd}_B I$ and $f(B) = \mathrm{sfli}(B) = \sup_{I\ \mathrm{inj}} \operatorname{fd}_B I$.
  - **(i)** Do all commutative Noetherian rings satisfy the spli-finiteness ($p(RG)=p(R) \Rightarrow G$ finite), sfli-local-finiteness ($f(RG)=f(R) \Rightarrow G$ locally finite), or spli-local-finiteness ($p(RG)=p(R) \Rightarrow G$ locally finite) principles?
  - **(ii)** Is there a class of commutative Noetherian rings where the reverse implication of Proposition 3.21 holds (sfli-local-finiteness implies spli-finiteness)?
  - **(iii)** For which classes of groups (with or without extra finiteness hypotheses on the coefficients) do these principles hold?

## Main Results (`paper.md`)
1. **Exact Classification for All Nonzero Commutative Noetherian Rings (Theorem)**: For any nonzero commutative Noetherian ring $R$, $p(R) = f(R) = d := \operatorname{id}_R R$.
   - If $d < \infty$, then for **every** discrete group $G$ (no Kropholler hierarchy or finite-generation hypothesis needed):
     $$p(RG) = d \iff G \text{ is finite}, \qquad f(RG) = d \iff G \text{ is locally finite}.$$
   - If $d = \infty$, then $p(RG) = f(RG) = \infty$ for **every** group $G$, so all three unrestricted principles fail for $R$.
2. **Complete Resolution of Question 3.25 (i)–(iii)**:
   - **(i) Negative in all three variants**: Already the single 8-element Artinian local ring $R = \mathbb{F}_2[x,y]/(x,y)^2$ (Krull dimension $0$, self-injective dimension $\infty$, minimal Betti numbers of $\operatorname{Hom}_{\mathbb{F}_2}(R,\mathbb{F}_2)$ equal to $2, 3, 6, 12, \ldots$) with $G = \mathbb{Z}$ falsifies all three principles simultaneously, while the dual-number control $\mathbb{F}_2[x]/(x^2)$ is self-injective ($d=0$) and satisfies all three.
   - **(ii) Affirmative on the entire class**: A nonzero commutative Noetherian ring satisfies any one of the three principles if and only if $\operatorname{id}_R R < \infty$, so the reverse implication of Proposition 3.21 holds across the entire class.
   - **(iii) Exact group-class characterization**: Under $\operatorname{id}_R R < \infty$, **all** groups qualify; without a coefficient restriction, the largest possible group classes are precisely finite groups (for the finiteness conclusion) and locally finite groups (for either local-finiteness conclusion).
3. **Elementary Central-Regular Descent & Prior-Work Attribution**: A direct resolution-truncation descent lemma proves $u(B) \le n \implies u(B/xB) \le n-1$ ($u \in \{p, f\}$, $n \ge 1$) for arbitrary associative rings $B$ and central non-zero-divisors $x$, reducing $u(RG) \le d$ via a sharp maximal localization $R_{\mathfrak m}$ (with regular sequence length $d$) to $u(LG) = 0$ over a nonzero Artinian quotient $L$, where fixed-vector / finite-support arguments detect finiteness and local finiteness. In the group-ring case, the projective descent step also follows by combining Chen (*Forum Math.* **38** (2026), no. 6, 1639–1660, Thm. 2.10) with Biswas–Stergiopoulou (`arXiv:2510.26746`, Thm. 3.1(i)).

## Independent Offline Verification
Two independently authored, zero-shared-code pure Python 3.9+ standard-library exact-arithmetic scripts verify the 8-element radical-square-zero ring $\mathbb{F}_2[x,y]/(x,y)^2$ dual-module Betti sequence ($2, 3, 6, 12, \ldots$) vs. the self-injective dual-number control $\mathbb{F}_2[x]/(x^2)$ ($1, 0, 0, \ldots$), Frobenius induction/coinduction equivariance on cyclic and nonabelian $S_3$ group algebras, subgroup bimodule projections, finite-stage induced module dimensions, Laurent finite-support injectivity windows, split-tail resolution peeling, and physical single-line mathematical mutations (`43/43` combined mutants killed: `22/22` primary + `21/21` independent):
- `python -B -S verify_spli_sfli_finiteness.py` (byte-identical under `-O`; `--mutate` kills `22/22` physical mutants)
- `python -B -S independent_verify_spli_sfli_finiteness.py` (byte-identical under `-O`; `--mutate` kills `21/21` physical mutants)
