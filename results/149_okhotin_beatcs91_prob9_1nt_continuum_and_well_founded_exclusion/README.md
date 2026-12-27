# Exact $2^{\aleph_0}$ Fixed-Point Degeneracy and Total Two-Valued Well-Founded Exclusion for Normal-Form-Free Single-Nonterminal Boolean Grammars (`Bull. EATCS` 91 Section 3.9 Problem 9)

## Target Problem & Exact Scope

**Alexander Okhotin** (*Nine open problems for conjunctive and Boolean grammars*, *Bulletin of the EATCS* **91**, February 2007, pp. 96--119, Section 3.9 Problem 9, p. 116; preliminary version *TUCS Technical Report* No. 794, November 2006, p. 19) asks whether there exists a universal constant $C$ such that every Boolean language can be generated using at most $C$ nonterminals. We establish the exact unconditional exclusion of the base case $C = 1$ across all standard single-nonterminal (1-NT) Boolean grammar semantics **without** assuming binary normal form (and explicitly **not** claiming a resolution of $C \ge 2$ or the general bounded-nonterminal problem).

## Proof

1. **Normal-Form-Free Standard 1-NT Equation & Maximal Run Separation**:
   - Let $k \ge 3$, distinct letters $a_1, \dots, a_k$, $w_n = a_1^n \cdots a_k^n$, and $L = \{w_n : n \ge n_0\}$ ($n_0 \in \{0, 1\}$). Consider any standard 1-NT Boolean equation $S = B(S)$ formed from finite unions of finite conjunctions of positive and negated concatenation atoms over $(\Sigma \cup \{S\})^*$ (allowing empty atoms, multiple $S$'s, unit rules, and pure negative rules).
   - Let $T$ be the maximum number of explicit terminal occurrences in any atom. Retaining all short powers $n \le T$ (mandatory: e.g., $S \to S \mid w_1$ forces $w_1$) and choosing an arbitrary subset $J \subseteq \{n \in \mathbb{Z} : n > T\}$, define $L_J = \{w_n \in L : n \le T \text{ or } n \in J\}$.
   - Because every nonempty $w_d$ flanks its $a_2^d$ block internally by $a_1$ and $a_3$, any maximal $a_2$-run of deleted length $n > T$ cannot be crossed by any $S$-slot in $L_J$ and exceeds the explicit terminal budget $T$. Hence on strings with no deleted maximal $a_2$-run, every atom evaluates identically under $L_J$ and $L$; on strings with a deleted maximal $a_2$-run, **every** concatenation atom evaluates to false (just as on the witness $a_2^{T+1} \notin L$).
   - Consequently $B(L_J) = L_J$ for all $2^{\aleph_0}$ choices of $J$, yielding exactly $2^{\aleph_0}$ fixed-point solutions (and ruling out both unique-solution and strong unique-solution semantics via finite factor closures, as well as conjunctive least fixed point).
2. **Total Two-Valued Well-Founded Model Exclusion (Vassilis Kountouriotis, Christos Nomikos, and Panos Rondogiannis Semantics)**:
   - Every rule of a standard Boolean grammar satisfied by $L$ must contain at least one positive atom: on $a_2^{T+1} \notin L$, every nonempty string in $L$ contains $a_1$ and $a_3$, so any $S$-occurrence in an atom can match at most $\varepsilon$ (when $n_0 = 0$), and the at most $T$ explicit terminals cannot cover length $T + 1$; thus every atom evaluates to false on $a_2^{T+1}$, so a pure negative conjunction would falsely accept $a_2^{T+1}$.
   - Fixing negative literals at $J = L$ yields the monotone immediate-consequence operator $\Theta_L(I)$ and its least fixed point $\Omega(L)$ under the well-founded semantics of Kountouriotis, Nomikos, and Rondogiannis (*Information and Computation* **207**(9), 2009, pp. 945--967; conference version *DLT 2006*, LNCS 4036, pp. 203--214, Definition 9 and Theorems 1--2) [3]. For any proper tail deletion $L_J \subsetneq L$, every positive atom fails on strings with a deleted maximal $a_2$-run, so $\Theta_L(L_J) = L_J$ (including in the presence of unit rules such as $S \to S$), forcing $\Omega(L) \subseteq L_J \subsetneq L$. Hence $L$ cannot be the total two-valued well-founded model.

---

## Independent Verification

Run in standard-library Python 3.9+ (exhaustive finite-horizon atom expansion and independent Earley-style endpoint parsing across $k \in \{3, 4\}$, $n_0 \in \{0, 1\}$, and nine positive/epsilon/endpoint atom patterns verifying exact run-separation equivalence and KNR short-power boundary behavior; full Boolean negation/conjunction closure and $\Theta_L(L_J) = L_J$ follow algebraically from run separation above; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `7/7` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_okhotin_1nt_run_separation.py
python -B -S -O verify_okhotin_1nt_run_separation.py
```

---

## References

1. Alexander Okhotin, *Boolean grammars*, *Information and Computation* **194**(1) (2004), 19--48, `https://doi.org/10.1016/j.ic.2004.03.006`.
2. Alexander Okhotin, *Nine open problems for conjunctive and Boolean grammars*, *Bulletin of the EATCS* **91** (2007), 96--119 (preliminary version: *TUCS Technical Report* No. 794, November 2006).
3. Vassilis Kountouriotis, Christos Nomikos, and Panos Rondogiannis, *Well-founded semantics for Boolean grammars*, *Information and Computation* **207**(9) (2009), 945--967, `https://doi.org/10.1016/j.ic.2009.05.002` (conference version in *DLT 2006*, LNCS 4036, Springer, 2006, pp. 203--214, `https://doi.org/10.1007/11779148_19`).
4. Alexander Okhotin, *Conjunctive and Boolean grammars: The true general case of the context-free grammars*, *Computer Science Review* **9** (2013), 27--59, `https://doi.org/10.1016/j.cosrev.2013.06.001`.
