# Unit-Circle Natural Boundary for All Positive-Density Regular Masks and Optimal Three-State Sparse Reduction for Primitive Words (`Shallit Open Problem 7 / DHI Conjecture / PPL 165`)

## Target Problem & Exact Scope

The **D\"om\"osi-Horv\'ath-Ito conjecture** (Jeffrey Shallit Open Problem 7 / Prize Problem Ledger #165) asks whether the language $Q \subseteq \{0, 1\}^+$ of binary primitive words is context-free. The general ambiguous-CFL question remains **open**; we establish two unconditional structural theorems and an exact sparse-mask equivalence:

1. **Optimal Three-State Zero-Density Equivalence**:
   For the three-state zero-upper-density regular mask $R = \{w \in \{0, 1\}^+ : 11 \text{ is not a factor of } w\}$, the morphism $h(0) = 10, h(1) = 100$ satisfies the exact preimage identity $h^{-1}(Q \cap R) = Q$, whence $Q \in \mathrm{CFL} \iff Q \cap R \in \mathrm{CFL}$. Moreover, every complete binary DFA of zero upper density with at most $2$ states accepts at most one single-letter primitive word, so $3$ states is unconditionally minimal among zero-density complete DFAs for non-unambiguous-CFL slices (and conditionally minimal for non-CFL slices under DHI).
2. **Unit-Circle Natural Boundary Across Every Positive-Upper-Density Regular Mask**:
   For every complete $s$-state binary DFA recognizing $R$ with positive upper density $\limsup |R \cap \{0,1\}^n| 2^{-n} > 0$, transition-monoid size $D$, and density residue $c_R = \lim_{t\uparrow 1/2}(1-2t)H_1(t) > 0$, minimal-rank transition blocks together with Eisenstein irreducibility of $X^p - 2$ prove that every prime $p > D$ with $p \equiv 1 \pmod{s!}$ contributes uncancelled simple poles at all $p$-th roots of $1/2$ with residue $c_R \zeta / p$ to $U_R(z) = \sum_{n\ge 1} |Q \cap R \cap \{0,1\}^n| z^n$. Thus the unit circle is a natural boundary for meromorphic continuation.
3. **Exponential Extra Parse-Tree Lower Bound for Any Hypothetical CNF Grammar & Presburger Bounded Products**:
   For any hypothetical CNF grammar generating $Q$ and any positive-density regular mask $R$, the excess parse-tree count $E_n = \sum_{w \in Q\cap R, |w|=n}(g(w)-1)$ must satisfy $\limsup E_n^{1/n} \ge 2^{1/p} > 1$ (explaining why total extra trees alone do not rule out general ambiguous grammars without a per-word multiplicity bound). Every bounded word product $u_1^* \cdots u_k^*$ intersected with $Q$ and any fixed DFA has a Presburger-definable exponent set.

## Verification

Run `python -B -S verify_primitive_words_natural_boundary_mask.py --self-test` and `python -B -S -O verify_primitive_words_natural_boundary_mask.py --self-test` (standard library only, exact rational transition-monoid, Newton-identity, and Mobius checks across all 64 two-state and 71 total DFA masks plus 500 bounded products, 35 physical source-level mutations verified and rejected in both modes).
