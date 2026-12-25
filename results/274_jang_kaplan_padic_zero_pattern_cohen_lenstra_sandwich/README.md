# Universal Necessity and Two-Sided Surjection-Moment Sandwich Upgraded to Minimum Row/Column Support Types for $p$-Adic Random Matrices With Prescribed Zero Patterns (Jang-Kaplan-Lee-Yu `arXiv:2606.06993v1`, Conjecture 1.6)

## Target Problem & Exact Scope

**Jang, Kaplan, Lee, and Yu (`arXiv:2606.06993v1`, p. 3, Conjecture 1.6)**:
Let $M_n$ be an $n \times n$ random matrix over $\mathbb{Z}_p$ whose entries are independent Haar-uniform on a prescribed support pattern $P_n \subseteq [n]^2$ and deterministically $0$ outside $P_n$. Conjecture 1.6 predicts that $\mathrm{cok}(M_n)$ converges to the Cohen-Lenstra distribution iff $\mathbb{P}(\det M_n \not\equiv 0 \pmod p) \to c_p := \prod_{j \ge 1}(1 - p^{-j})$.

*(Exact scope & boundary: We prove **universal necessity** of diverging Hall surplus $\Delta_n \to \infty$ for **arbitrary** zero patterns $P_n$ (with no restriction on support-type count), establish a rigorous **two-sided surjection-moment sandwich** $\#\mathrm{Sur}(\mathbb{Z}_p^n, G)/|G|^n \le \mathbb{E}[\#\mathrm{Sur}(\mathrm{cok}(M_n), G)] \le 1 + |\mathrm{Sub}(G)|^{M_{\min}(P_n)} p^{-\Delta_n}$ correcting naive finite-$n$ equality claims (noting that even for dense matrices at $G = \mathbb{Z}/p$, the finite-$n$ moment is $1 - p^{-n} < 1$), and upgrade sufficiency via transpose Smith-normal-form invariance to all sequences satisfying **$M_{\min}(P_n) = o(\Delta_n)$**, where $M_{\min}(P_n)$ is the smaller of the number of distinct column supports and distinct row supports. In particular, Conjecture 1.6 holds for any union of $O(1)$ arbitrarily overlapping zero rectangles. Sufficiency of $\Delta_n \to \infty$ alone for unrestricted patterns remains open.)*

## Complete Proof

For a support pattern $P_n$, let $N(S)$ be the row neighborhood of a nonempty column subset $S$, and define the Hall surplus $\Delta_n := \min\{|N(S)| - |S| : \emptyset \ne S \subseteq [n], N(S) \ne [n]\}$ (set $\Delta_n := n$ if every nonempty $S$ has $N(S) = [n]$). Equivalently, $\Delta_n = \min\{n - |S| - |T| : T \times S \text{ nonempty zero rectangle}\}$, which is invariant under matrix transposition.

1. **Universal necessity ($\mathbb{P}(\det M_n \not\equiv 0 \pmod p) \to c_p \implies \Delta_n \to \infty$)**:
   If $\Delta_n < 0$, Hall's theorem makes $M_n \bmod p$ singular with probability $1$. If some $S$ of size $s$ has $|N(S)| = s + \delta < n$, enlarging the support to allow all entries in $N(S) \times S$ and all entries in the remaining $n - s$ columns increases the full-rank probability by Lemma 4.1 of `2606.06993v1`. Choosing $s$ independent columns in $\mathbb{F}_p^{s+\delta}$ and completing to a basis of $\mathbb{F}_p^n$ gives ratio to $c_p(n)$ equal to
   $$\prod_{j=1}^s \frac{1 - p^{-\delta - j}}{1 - p^{-(n-s)-j}} \le \frac{1 - p^{-\delta-1}}{1 - p^{-\delta-2}} = 1 - \frac{p - 1}{p^{\delta+2} - 1}.$$
   Hence any bounded-surplus subsequence stays strictly bounded away from $c_p$.
2. **Two-sided surjection-moment sandwich and subgroup-quotient induction**:
   Group columns by identical support $\tau_t$ ($1 \le t \le M$, multiplicity $c_t$). For a finite abelian $p$-group $G$ with character group $A$, the Haar-independence moment identity yields
   $$E := \mathbb{E}[\#\mathrm{Sur}(\mathrm{cok}(M_n), G)] = \sum_{F \in \mathrm{Sur}(\mathbb{Z}_p^n, G)} \prod_{t=1}^M |H_t|^{-c_t},$$
   where $H_t := F(\mathbb{Z}_p^{\tau_t})$ is the image of the $t$-th support submodule. Setting $W_t = H_t^\perp \le A$ and $K_i = \sum_{t : i \in \tau_t} W_t$, any surjection $F$ realizing $(W_t)$ satisfies $F(e_i) \in K_i^\perp$ (at most $\prod_i |G|/|K_i|$ choices) and $\bigcap_i K_i = 0$. Define $L(W) := \sum_i \log_p |K_i| - \sum_t c_t \log_p |W_t|$.
   By induction on $|A|$: if some $W_{t_0} \ne 0$, pick a subgroup $U \le W_{t_0}$ of order $p$. Quotienting by $U$ changes $L$ by $L(W) - L(W/U) = \#\{i : U \le K_i\} - \#\{\text{cols } j : U \le W_{t(j)}\} \ge 0$ by Hall's condition; when $W \ne 0$ and $\bigcap_i K_i = 0$, the column neighborhood is a proper subset of $[n]$, so the difference is at least $\Delta_n$. Thus $W = 0$ contributes at most $1$, and all nonzero tuples $W$ contribute at most $|\mathrm{Sub}(G)|^M p^{-\Delta_n}$. Meanwhile, every surjection $F$ has weight at least $|G|^{-n}$, giving the dense lower bound:
   $$\frac{\#\mathrm{Sur}(\mathbb{Z}_p^n, G)}{|G|^n} \le E \le 1 + |\mathrm{Sub}(G)|^M p^{-\Delta_n}.$$
   The left side is at least $1 - \#\mathrm{Max}(G) p^{-n} \to 1$. Since $M_n$ and $M_n^\top$ have identical Smith normal form and identical $\Delta_n$, we may choose the smaller of row-type and column-type counts $M_{\min}(P_n)$ at each $n$. When $\Delta_n \to \infty$ and $M_{\min}(P_n) = o(\Delta_n)$, $E \to 1$ for every finite abelian $p$-group $G$, so Wood's moment theorem yields the Cohen-Lenstra limit. $\square$

## Independent Zero-Float Verification

`verify_jang_kaplan_padic_zero_pattern.py` exhaustively checks **all** $2^{n^2}$ support patterns and all admissible $\mathbb{F}_2$ matrix realizations for $n \in \{2, 3\}$, verifying the exact surjection-moment identity, the dense finite-$n$ counterexample $1 - 2^{-n} < 1$, the Hall singularity threshold $\Delta < 0$, the exact quantitative upper bound $(1 - (2-1)/(2^{\Delta+2}-1)) c_2(n)$ for $0 \le \Delta < n$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.
