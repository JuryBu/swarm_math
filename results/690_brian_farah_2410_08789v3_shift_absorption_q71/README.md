# Absorption of a One-Sided Shift by Countably Many Bilateral Shifts

## Problem Source
- **Paper**: Will Brian and Ilijas Farah, *Conjugating trivial automorphisms of $\mathcal{P}(\mathbb{N})/\mathrm{Fin}$*, *Transactions of the American Mathematical Society* **379** (2026), no. 4, 2919--2954, DOI: `10.1090/tran/9573`, `arXiv:2410.08789v3`.
- **Target**: **Question 7.1** (§7, pp. 33--34) — asking whether there exist two trivial automorphisms of $\mathcal{P}(\mathbb{N})/\mathrm{Fin}$ of opposite index parity (hence non-conjugate by [1, Theorem 3.6]) that are first-order elementarily equivalent, testing whether the parity clause in the $\mathrm{CH}$ classification [1, Theorem 4.10] can be omitted; together with background comparison for **Questions 7.3(1)--(2)** (finite rotary systems).

## Main Results
1. **Complete Affirmative Resolution of Question 7.1 in $\mathrm{ZFC}$ (No $\mathrm{CH}$, No $D(s) \equiv D(s^{-1})$)**:
   - Let $b(i, t) = (i, t+1)$ on $\mathbb{N} \times \mathbb{Z}$ (index $0$) and $s(j) = j+1$ on a disjoint copy of $\mathbb{N}$ ($b \sqcup s$ has index $-1$ under [1, Definition 2.11]). This canonical pair was proposed by Brian and Farah in [1, §7] (and [6, 7]) as an open test candidate.
   - **Sentence-Dependent Finite Peeling**: For every finite integer $k \ge 1$, peeling $k$ bilateral lines and cutting each between $-1$ and $0$ introduces at most $k$ crossing errors and yields exact finite direct-product isomorphisms
     $$D(b) \cong U \times A^k \times C^k, \qquad D(b \sqcup s) \cong U \times A^{k+1} \times C^k$$
     where $U = D(b)$, $A = D(s)$, $C = D(s^{-1})$ (avoiding invalid infinite-product decompositions).
   - **Three-Color Finite-Product Absorption**: Combining classical Feferman--Vaught finite-product counting ([2], [3, Lemma 2.10]) with an explicit $r$-round three-color finite Boolean Ehrenfeucht--Fraïssé strategy ($N_\theta = 2^r$) shows $U \times A^k \times C^k \models \theta \iff U \times A^{k+1} \times C^k \models \theta$ whenever $k \ge 2^r$. Choosing $k = k(\theta)$ separately per sentence establishes $D(b) \equiv D(b \sqcup s)$, proving that the index-parity condition in [1, Theorem 4.10] cannot be dropped.
2. **Background Attribution for Questions 7.3(1)--(2)**:
   - Explicitly records how the affirmative answers for factorial and congruence-matched prime cycle sequences follow directly from [1, Lemma 4.4 & §7] combined with Linkhorn's eventual-periodicity theorem for the $\mathrm{MSO}$ length spectrum of finite linear orders ([5, Prop. 4.16 & Thm. 4.17]), without claiming the rotary corollary as a separate original breakthrough.

## Contents & Independent Verification
- `manuscript.md`: Complete short note incorporating all independent referee refinements (full attribution of the candidate pair to Brian--Farah [1, 6, 7], finite orbit-cutting to [1, Lemma 2.10], finite-product counting to Feferman--Vaught [2] and Medvedev--Van Abel [3, Lemma 2.10], rotary background to [1, Lemma 4.4] and Linkhorn [5], explicit sign-convention warning comparing [1, Def. 2.11] with p. 8, and explicit $j = -t-1$ negative-ray crossing formula).
- `verify_shift_absorption.py`: Primary offline pure Python 3.9+ standard-library verifier checking `21,844` finite subset pairs ($1 \le n \le 7$), `530` unary Boolean transition matrices (`3,269` power comparisons), `112` two-color cyclic sentence comparisons, `1,361` one-move colored-cell EF splits, and `24/24` physical single-line mathematical mutations (`--mutate`).
- `independent_verify_shift_absorption.py`: Zero-shared-code independent verifier written from scratch from `manuscript.md`, running minimax EF recursion (`q = 0..4`, `7,920` legal single-step responses + `96` named three-color games), `8,448` explicit cut-mask orbit checks, `13,824` Feferman--Vaught quantifier-step queries across `54` parameter assignments, `4,330` unary DFAs, and `18/18` physical single-line mathematical mutations (`--mutate`).

```bash
python -B -S verify_shift_absorption.py
python -B -S -O verify_shift_absorption.py
python -B -S verify_shift_absorption.py --mutate
python -B -S independent_verify_shift_absorption.py
python -B -S -O independent_verify_shift_absorption.py
python -B -S independent_verify_shift_absorption.py --mutate
```
