# Complete Negative Resolution of Kovalyov's Question 1 on Finite Axiomatizability, Power Induction, and Quantifier Elimination in Base-$k$ Buchi Arithmetic

## Target Problem

- **Source**: K. Kovalyov, *A natural axiomatization of Buchi Arithmetic*, [arXiv:2605.28408v1](https://arxiv.org/abs/2605.28408v1), Remark 1 and Question 1 (PDF p. 13):
  For a fixed integer $k \ge 2$, let $\mathsf{BA}_k = \mathrm{Th}(\mathbb{N}, 0, S, +, V_k, \le)$ be base-$k$ Buchi arithmetic.
  - **(1)** Is $\mathsf{BA}_k$ finitely axiomatizable?
  - **(2)** Is $\mathsf{BA}_k$ finitely axiomatizable over Presburger Arithmetic?
  - **(3)** Is it possible to replace the induction scheme for $\Delta_0$-formulas on powers of $k$ ($d \mapsto kd$) with a quantifier-free induction scheme (with arbitrary parameters) in the axiomatization of $\mathsf{BA}_k$?
  - **(4)** Does $\mathsf{BA}_k$ admit a finite expansion by definable functions or predicates that admits quantifier elimination?

## Result Summary

For every fixed integer $k \ge 2$, we resolve **all four parts of Kovalyov's Question 1 in the negative** and delineate the exact boundary relative to prior theorems (`proof.md`):

- **Part 1 (Absolute non-finite axiomatizability & bi-interpretation transfer, Proposition 1 & §3)**: We explicitly record that Part 1 is already a direct consequence of T. R. Kern's 2016 Cornell dissertation theorem on the non-finite axiomatizability of $\mathrm{WS1S}$ (`doi:10.7298/X4XS5S91`, Ch. 3, §3.15, Theorem 8) via an explicit finite definable bi-interpretation $(I, J)$ between $B$ and $W = (\mathbb{N}, \mathcal{P}_{\mathrm{fin}}(\mathbb{N}); S, \in)$, and also supply a short self-contained Skolem-compactness proof highlighting why the cyclic prime test fails once the full Presburger reduct is forced.
- **Part 2 (Non-finite axiomatizability over full Presburger Arithmetic, Lemma 2, Lemma 3, Lemma 5 & Proposition 6)**: Combining padded synchronized bimachine decomposition (fixing both left/right transition monoids per primitive symbol), solvability of all local subgroups of the affine monoids for most-significant-first fixed division $D_m(x) = \lfloor x/m \rfloor$ ($m \ge 2$), the classical Krohn--Rhodes prime-divisor wreath-product exclusion for large nonabelian simple groups $G$ (e.g., $A_n$, $n \ge 5$), Skolemization over an expansion retaining truncated subtraction and all standard $D_m$, and a total unique quantifier-free automaton run check $C(X,Y)$ on zero-one digit masks, compactness extracts a finite term cover recognizing the word problem of $G$ in an admissible monoid---a contradiction.
- **Part 4 (No finite QE expansion & uniform all-$D_m$ obstruction, Corollary 4 & §3)**: For every finite definable expansion $B+E$ of arbitrary finite arities, every prime $p > Q$ with $p \nmid k$ (where $Q$ is the maximum state count of the primitive graph/predicate automata) fails to have $p\mathbb{N}$ quantifier-free definable. Moreover, for *every* finite definable expansion $E$ of $B$, even adjoining *all* fixed quotients $(D_m)_{m \ge 2}$ to $B+E$ still fails to yield quantifier elimination (extending the bare case $E = \varnothing$, which already follows from Haase--Rozycki `arXiv:2010.12892` Theorem 1 and §2 via existential flattening of total single-valued graphs).
- **Part 3 (Bounded-variation ultrapower countermodel separating QF from $\Delta_0$ power induction, §4)**: Inside a nonprincipal ultrapower $M = B^{\mathbb{N}}/\mathcal{U}$, the substructure $H$ of elements with bounded adjacent base-$k$ digit-change count $c(x) = \#\{i \ge 0 : a_i \ne a_{i+1}\}$ satisfies the sharp linear closure bound $c(x \pm y) \le 2(c(x)+c(y))+1$, contains all powers $P_k(M)$, satisfies all ten basic axiom groups (Add)--(V5) and every quantifier-free $d \mapsto kd$ induction instance with arbitrary parameters from $H$, yet fails the bounded ($\Delta_0$) induction instance $\theta(d) := \exists q \le d \bigvee_{r=0}^k d = (k+1)q + r$ at $d = [k^{2i}]$ because the unique quotient $q_i = (k^{2i}-1)/(k+1)$ has $c(q_i) = 2i - 1$ unbounded over $\mathcal{U}$.

## Independent Audit & Revisions Incorporated

The manuscript underwent **two rounds of independent zero-code blind refereeing**. Round 1 verified all mathematical arguments but raised **1 P0 (missing priority attribution)** because T. R. Kern's 2016 Cornell dissertation theorem for $\mathrm{WS1S}$ directly implies Part 1 via finite bi-interpretation. After a full structural revision adding Proposition 1 and complete attributions, an independent **Round 2 blind referee** audited the revised anonymous manuscript from scratch, returning **VERDICT: MINOR_REVISION** with **0 P0 (fatal), 2 P1 (priority/attribution precision), and 2 P2 (bibliographic/historical precision)** findings. Every P1 and P2 finding from Round 2 has been incorporated into `proof.md`:

1. **P1.1 (Haase--Rozycki bare $B+(D_m)_{m\ge 2}$ special case, Abstract, §1, §3 & Ref. [3])**: Explicitly credited Haase--Rozycki (`arXiv:2010.12892`, Theorem 1 & §2) as already implying that the bare expansion $B+(D_m)_{m\ge 2}$ (with $E = \varnothing$) lacks QE via positive existential flattening of the graphs of $V_k$ and $D_m$, while clearly separating our uniform quantification over *every* finite definable expansion $E$ and our explicit existential prime-divisibility witnesses $p\mathbb{N}$ for $B+E$.
2. **P1.2 (Krohn--Rhodes prime-divisor exclusion, §1, §2 Lemma 2 & Refs. [10, 11])**: Explicitly cited Krohn--Rhodes (*Trans. Amer. Math. Soc.* 1965 & *PNAS* 1965) for the wreath-product exclusion of simple group divisors, distinguishing the brief self-contained local-idempotent proof supplied for convenience from its application to numeric formulas and Skolem hulls.
3. **P2.1 (Kern dissertation title correction, Ref. [8])**: Corrected the thesis title in [8] to *Nonstandard Models of the Weak Second Order Theory of One Successor* (May 2016, DOI `10.7298/X4XS5S91`, Ch. 3, §3.15, pp. 88--92).
4. **P2.2 (Historical precision on bimachines, §1, §2 & Refs. [9, 12, 13])**: Added Schutzenberger (1961) and Elgot--Mezei (1965) alongside Reutenauer--Schutzenberger (1991) and Kern (2016), explicitly separating arbitrary rational word functions from padded synchronized digit-by-digit graphs.

## Executable Verification Artifacts

Two completely independent, zero-shared-code pure Python 3.9 standard-library exact-arithmetic scripts (zero floats, zero `ast.Div`, zero `assert`, 7-bit ASCII, LF) check the bi-interpretation digit rules, bounded variation inequalities and alternating quotient witnesses, nonsequential padded bimachine decomposition, cyclic block moduli, $A_5$ fixed-point run masks, binary relation period divisibility, wreath-product local kernels, and all affine idempotent local groups, with **55/55** physical single-line mutations killed across both `-B -S` and `-B -S -O` (byte-identical stdout, exit code `0`, empty stderr):

```bash
python -B -S verify_kovalyov_2605_28408v1_buchi.py
python -B -S -O verify_kovalyov_2605_28408v1_buchi.py
python -B -S verify_kovalyov_2605_28408v1_buchi.py --structure
python -B -S verify_kovalyov_2605_28408v1_buchi.py --mutants
python -B -S verify_kovalyov_2605_28408v1_referee.py
python -B -S -O verify_kovalyov_2605_28408v1_referee.py
```

- `verify_kovalyov_2605_28408v1_buchi.py`: Author exact-arithmetic certificate (4,488 add/sub pairs across $k=2..7$, alternating missing witnesses $n=1..16$, long division $m=2..13$, 255 nonsequential lookahead words, unary blocks, $A_5$ conjugacy/simplicity/run equations, 1,003 affine local-group bijections, 512 3-state Boolean relations, 256-element wreath local kernels, `26/26` physical single-line mutations killed in both `-B -S` and `-B -S -O` via `--mutants`).
- `verify_kovalyov_2605_28408v1_referee.py`: Independent Round-2 blind-referee certificate (12,288 radix carry/sum pairs across $k=2,3,5$, 186 affine idempotents and full commutator translation checks across $m=2..16$, 5 wreath local idempotents, 530 Boolean relations on 1--3 points, 255 noncausal bimachine words, 7,210 $A_5$ runs, 121,230 variation pairs and exact obstruction counts $i=1..15$, `29/29` physical single-line mutations killed in both `-B -S` and `-B -S -O`).
