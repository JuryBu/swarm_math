# Exact $2^{\aleph_0}$ Fixed-Point Degeneracy and Total Two-Valued Well-Founded Exclusion for Normal-Form-Free Single-Nonterminal Boolean Grammars (`BEATCS 91 §3.9 Problem 9` / `PPL 153`)

## Target Problem & Exact Scope

**Alexander Okhotin** (*BEATCS 91*, 2007, p. 116, §3.9 Problem 9; indexed as `PPL 153`) asks whether there exists a universal constant $C$ such that every Boolean language can be generated using at most $C$ nonterminals. We establish the exact unconditional exclusion of the base case $C = 1$ across all standard single-nonterminal (1-NT) Boolean grammar semantics **without** assuming binary normal form (and explicitly **not** claiming a resolution of $C \ge 2$ or the full prize problem):

1. **Normal-Form-Free Standard 1-NT Equation & Maximal Run Separation**:
   - Let $k \ge 3$, distinct letters $a_1, \dots, a_k$, $w_n = a_1^n \cdots a_k^n$, and $L = \{w_n : n \ge n_0\}$ ($n_0 \in \{0, 1\}$). Consider any standard 1-NT Boolean equation $S = B(S)$ formed from finite unions of finite conjunctions of positive and negated concatenation atoms over $(\Sigma \cup \{S\})^*$ (allowing empty atoms, multiple $S$'s, unit rules, and pure negative rules).
   - Let $T$ be the maximum number of explicit terminal occurrences in any atom. Retaining all short powers $n \le T$ (mandatory: e.g., $S \to S \mid w_1$ forces $w_1$) and choosing an arbitrary subset $J \subseteq \{n \in \mathbb{Z} : n > T\}$, define $L_J = \{w_n \in L : n \le T \text{ or } n \in J\}$.
   - Because every nonempty $w_d$ flanks its $a_2^d$ block internally by $a_1$ and $a_3$, any maximal $a_2$-run of deleted length $n > T$ cannot be crossed by any $S$-slot in $L_J$ and exceeds the explicit terminal budget $T$. Hence on strings with no deleted maximal $a_2$-run, every atom evaluates identically under $L_J$ and $L$; on strings with a deleted maximal $a_2$-run, **every** concatenation atom evaluates to false (just as on the witness $a_2^{T+1} \notin L$).
   - Consequently $B(L_J) = L_J$ for all $2^{\aleph_0}$ choices of $J$, yielding exactly $2^{\aleph_0}$ fixed-point solutions (and ruling out both unique-solution and strong unique-solution semantics via finite factor closures, as well as conjunctive least fixed point).
2. **Total Two-Valued Well-Founded Model Exclusion (Kountouriotis–Nomikos–Rondogiannis Semantics)**:
   - Every rule of a standard Boolean grammar satisfied by $L$ must contain at least one positive atom (otherwise $a_2^{T+1} \notin L$ would be accepted by a pure negative rule).
   - Fixing negative literals at $J = L$ gives the monotone operator $\Theta_L(I)$ (KNR Definition 11, *Theor. Comput. Sci.* 2011). For any proper tail deletion $L_J \subsetneq L$, every positive atom fails on strings with a bad run, so $\Theta_L(L_J) = L_J$, forcing the least fixed point $\Omega(L) \subseteq L_J \subsetneq L$. Thus $L$ cannot be the total two-valued well-founded model (KNR Theorems 12–13).

---

## Independent Verification

Run in standard-library Python 3.9+ (exhaustive finite-horizon atom expansion and independent Earley-style endpoint parsing across $k \in \{3, 4\}$, $n_0 \in \{0, 1\}$, and nine positive/epsilon/endpoint atom patterns verifying exact run-separation equivalence and KNR short-power boundary behavior; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, `7/7` isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_okhotin_1nt_run_separation.py
python -B -S -O verify_okhotin_1nt_run_separation.py
```
