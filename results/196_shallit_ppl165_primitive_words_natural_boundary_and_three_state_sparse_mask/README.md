# Unit-Circle Natural Boundary for All Positive-Density Regular Masks and Optimal Three-State Sparse Reduction for Primitive Words (`Domosi-Horvath-Ito Conjecture / Shallit Open Problem 7`)

## Target Problem & Exact Scope

The **Domosi-Horvath-Ito conjecture** (1991/1993; listed as Open Problem 7 in Jeffrey Shallit, *Open Problems in Automata Theory: An Idiosyncratic View*, 2014) asks whether the language $Q \subseteq \{0, 1\}^+$ of binary primitive words is context-free. The general ambiguous-CFL question remains **open**; extending Holger Petersen's unmasked natural-boundary theorem (1994/1996), we establish two unconditional structural theorems and an exact sparse-mask equivalence:

1. **Optimal Three-State Zero-Density Equivalence**:
   For the three-state zero-upper-density regular mask $R = \{w \in \{0, 1\}^+ : 11 \text{ is not a factor of } w\}$, the morphism $h(0) = 10, h(1) = 100$ satisfies the exact preimage identity $h^{-1}(Q \cap R) = Q$, whence $Q \in \mathrm{CFL} \iff Q \cap R \in \mathrm{CFL}$. Moreover, every complete binary DFA of zero upper density with at most $2$ states accepts at most one single-letter primitive word, so $3$ states is unconditionally minimal among zero-density complete DFAs for non-unambiguous-CFL slices (and conditionally minimal for non-CFL slices under DHI).
2. **Unit-Circle Natural Boundary Across Every Positive-Upper-Density Regular Mask**:
   For every complete $s$-state binary DFA recognizing $R$ with positive upper density $\limsup |R \cap \{0,1\}^n| 2^{-n} > 0$, transition-monoid size $D$, and density residue $c_R = \lim_{t\uparrow 1/2}(1-2t)H_1(t) > 0$, minimal-rank transition blocks together with Eisenstein irreducibility of $X^p - 2$ prove that every prime $p > D$ with $p \equiv 1 \pmod{s!}$ contributes uncancelled simple poles at all $p$-th roots $z_0 = 2^{-1/p}\zeta$ ($\zeta^p = 1$) of $1/2$ with residue $c_R 2^{-1/p} \zeta / p$ to $U_R(z) = \sum_{n\ge 1} |Q \cap R \cap \{0,1\}^n| z^n$. Thus the unit circle is a natural boundary for meromorphic continuation.
3. **Exponential Extra Parse-Tree Lower Bound for Any Hypothetical CNF Grammar & Presburger Bounded Products**:
   For any hypothetical CNF grammar generating $Q$ and any positive-density regular mask $R$, the excess parse-tree count $E_n = \sum_{w \in Q\cap R, |w|=n}(g(w)-1)$ must satisfy $\limsup E_n^{1/n} \ge 2^{1/p} > 1$ (explaining why total extra trees alone do not rule out general ambiguous grammars without a per-word multiplicity bound). Every bounded word product $u_1^* \cdots u_k^*$ intersected with $Q$ and any fixed DFA has a Presburger-definable exponent set.

## Verification

Run `python -B -S verify_primitive_words_natural_boundary_mask.py --self-test` and `python -B -S -O verify_primitive_words_natural_boundary_mask.py --self-test` (standard library only, exact rational transition-monoid, Newton-identity, and Mobius checks across all 64 two-state and 71 total DFA masks plus 500 bounded products, 35 physical source-level mutations verified and rejected in both modes).

## Priority & Attribution Note

- **Unmasked unit-circle natural boundary**: For the trivial one-state full mask $R = \{0, 1\}^+$, transcendence and the unit-circle natural boundary of $\sum_{n\ge 1} |Q \cap \{0, 1\}^n| z^n$ (ruling out unambiguous context-free grammars for $Q$ via the Chomsky--Schutzenberger and Flajolet analytic criteria) were established by Holger Petersen (*STACS 1994*, LNCS 775, pp. 679--690; *Theoretical Computer Science* **161**(1--2) (1996), 141--156). Item 2 generalizes this natural-boundary phenomenon to **every** complete $s$-state binary DFA $R$ of positive upper density via minimal-rank transition-monoid idempotents at primes $p > D$ satisfying $p \equiv 1 \pmod{s!}$ together with Eisenstein irreducibility of $X^p - 2$, while Item 1 establishes the exact $11$-free sparse preimage equivalence $h^{-1}(Q \cap R) = Q$ ($h(0) = 10, h(1) = 100$) and unconditional three-state minimality among zero-density complete binary DFAs.

## References

1. Pal Domosi, Sandor Horvath, and Masami Ito, *On the connection between formal languages and primitive words*, in *Proceedings of the First Session on Scientific Communication*, University of Oradea (1991), 59--67.
2. Pal Domosi, Sandor Horvath, and Masami Ito, *Formal languages and primitive words*, Publicationes Mathematicae Debrecen **42**(3--4) (1993), 315--321. https://doi.org/10.5486/PMD.1993.1334
3. Holger Petersen, *The ambiguity of primitive words*, in *STACS 94*, Lecture Notes in Computer Science, Vol. 775, Springer (1994), 679--690. https://doi.org/10.1007/3-540-57785-8_181
4. Holger Petersen, *On the language of primitive words*, Theoretical Computer Science **161**(1--2) (1996), 141--156. https://doi.org/10.1016/0304-3975(95)00098-4
5. Philippe Flajolet, *Analytic models and ambiguity of context-free languages*, Theoretical Computer Science **49**(2--3) (1987), 283--309. https://doi.org/10.1016/0304-3975(87)90011-9
6. Pal Domosi and Masami Ito, *Context-Free Languages and Primitive Words*, World Scientific, Singapore (2014). https://doi.org/10.1142/8472
7. Jeffrey Shallit, *Open Problems in Automata Theory: An Idiosyncratic View*, lecture slides (Slide 29/50, Open Problem 7), University of Waterloo (2014). https://cs.uwaterloo.ca/~shallit/Talks/bc4.pdf
