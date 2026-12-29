# Complete Refutation of Question 3.6 of An–Quy (`arXiv:2509.09447v1`, *Acta Math. Vietnam.* 2026) at Sharp Krull Dimensions

## Problem Statement

In *The depth formula for modules over quotients of Gorenstein rings* (`arXiv:2509.09447v1`, Question 3.6, p. 7; journal record *Acta Math. Vietnam.* **51**(1) (2026), 65–73, doi:`10.1007/s40306-026-00602-1`), Tran Nguyen An and Pham Hung Quy prove that when $R$ is a homomorphic image of a finite-dimensional Gorenstein ring $S$, the union
$$\Lambda_M = L_S(M) := \bigcup_{i \ge 0} \min \operatorname{Ass}_R(\operatorname{Ext}_S^i(M, S))$$
is finite, independent of the cover $S$, and computes $\operatorname{depth}_R(I, M) = \min_{p \in L_S(M)} \{\operatorname{ht}((I+p)/p) + \operatorname{depth} M_p\}$ for every ideal $I$ of $R$. In **Question 3.6**, they ask whether these three statements remain true when $S$ is merely a **Cohen–Macaulay** ring (explicitly noting that even the local case is open).

## Main Result

We **refute all three assertions of Question 3.6** in **both the local and genuinely nonlocal settings**, attaining the **sharp minimum possible Krull dimension** for every failure (and simultaneously resolving negatively the general Cohen–Macaulay ring-coefficient forms of earlier positive-degree minimal-prime finiteness/periodicity questions of Dao (2010) and full associated-prime finiteness attributed to Vasconcelos):

1. **Degree masking refutes cover-independence and the depth formula in dimension $1$ (both local and nonlocal, §1)**:
   - Over $R = B \in \{\mathbb{Q}[w]_{(w)}, \mathbb{Q}[w]\}$ with $M = B \oplus B/(w)$ and the Cohen–Macaulay square-zero cover $S = B[x, y]/(x, y)^2 \twoheadrightarrow B$ ($e = 2$), every degree has
     $$\operatorname{Ext}_S^i(M, S) \cong B^{b_i} \oplus (B/(w))^{b_{i-1}} \qquad (b_{-1}=0,\ b_0=2,\ b_i = 3 \cdot 2^{i-1} > 0\ \text{for } i \ge 1).$$
   - Because every degree carries a nonzero free summand $B^{b_i}$, the closed point $(w)$ is permanently masked beneath the generic point $(0)$, giving $L_S(M) = \{(0)\}$ vs. $L_B(M) = \{(0), (w)\}$ for the regular identity cover. For $I = (w)$, $\operatorname{depth}_R((w), M) = 0$ whereas the formula's right-hand side for $S$ equals $1$. (The Gorenstein control $e = 1$ restores $(w)$ in degree $1$ and recovers the formula.)
2. **Moving prime divisors via idealization refute finiteness at sharp dimensions $2$ (local) and $1$ (nonlocal) while separating infinitude from formula failure (§2)**:
   - Over $B = \mathbb{Q}[s, t]_{(s, t)}$ (local, $\dim 2$) or $B = \mathbb{Q}[s], t = 1$ (nonlocal, $\dim 1$), we extend the Gasharov–Peeva / Jorgensen–Şega ($\alpha = 2$) graded algebra $C_0$ and rank-$2$ complex $D(a)$ by a rank-$4$ $C$-module $N = U \oplus W$ to form the rank-$12$ $B$-free Cohen–Macaulay idealization $S = C \ltimes N$ ($R = S$, $M = \operatorname{coker} D(2)$).
   - Because the ring-linear transpose $\operatorname{Hom}_S(-, S)$ exchanges outer blocks *without* transposing the internal actions on $N$, the primal $U^2 \to W^2$ block $P(a)$ has unit determinant $-a(1+at)$ (giving exactness in all degrees), whereas the dual block $Q(a)$ has determinant $-a(s+at)$ and a unit $3 \times 3$ minor $-a$, yielding
     $$\operatorname{Ext}_S^i(M, S) \cong B/(s + 2^i t) \qquad (i \ge 1)$$
     directly over $B$ without fiber specialization. Hence $L_S(M) = \{J\} \cup \{\pi^{-1}((s+2^i t)) : i \ge 1\}$ contains infinitely many pairwise distinct minimal primes, while $M$ is $B$-free of rank $12$ and still satisfies the depth formula for every ideal $I \subset S$.
3. **Sharp Krull dimension boundaries & catenarity-free witness criterion (§3)**:
   - From $\min\operatorname{Supp} M \subseteq L_S(M) \subseteq \operatorname{Supp} M$, all three statements hold in dimension $0$ and infinitude is impossible in a $1$-dimensional local ring; flat polynomial base change extends all failures to every higher dimension.
   - Using Stacks Project Tag `0FCC` locally at $R_q$ (requiring neither catenarity nor global finite Krull dimension), equality in the depth formula for finite $g = \operatorname{grade}(I, M)$ holds if and only if some $p \in L$ and $q \supseteq I + p$ satisfy $g = \operatorname{depth} M_q = \operatorname{depth} M_p + \dim(R_q/pR_q)$.

## Files in This Directory

- `manuscript.md`: Complete, self-contained publication-grade mathematical manuscript (incorporating all independent zero-code blind audit refinements).
- `verify_cm_cover_dual_ext_counterexamples.py`: Pure Python 3.9 standard-library offline exact verifier (exact symbolic $\mathbb{Z}[a,s,t]$ determinant and minor expansions, word/Koszul dual complexes for $e=1,2,3$, 24-dimensional exact eliminations, ideal-depth comparisons, and 33/33 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`).
- `verify_blind_audit_cm_cover_dual_ext_counterexamples.py`: Independent zero-shared-code blind-audit offline exact verifier written from scratch solely from `manuscript.md` (all $12^3 = 1,728$ associativity identities of $S$, direct $24 \times 24$ free $\operatorname{Hom}_S(S^2, S)$ verification of $Q(a) \neq P(a)^T$, graded Koszul/word complexes, symbolic polynomial minors, 14 local/nonlocal ideal depth checks, and 32/32 single-line mathematical mutants killed; byte-identical under `-B -S` and `-B -S -O`; 65/65 combined physical mutants killed).

## Independent Reproduction

```bash
python -B -S verify_cm_cover_dual_ext_counterexamples.py
python -B -S verify_cm_cover_dual_ext_counterexamples.py --mutate
python -B -S verify_blind_audit_cm_cover_dual_ext_counterexamples.py
python -B -S verify_blind_audit_cm_cover_dual_ext_counterexamples.py --mutate
```
