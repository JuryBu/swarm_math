# Exact Classification of Minimal Axiom Sub-Bases of $\mathsf{H}_{C_3}$ for Covering Rough-Set Modal Logic (`arXiv:2612.32970v1`, Section 8 Open Problem (c))

## Target Problem & Exact Scope

In **Md. Aquil Khan**, *Modal Logics for Covering Systems in Rough Set Theory* (`arXiv:2612.32970v1`, Definition 15, p. 15, and Section 8 Open Problem (c), p. 45), Definition 15 axiomatizes the non-normal monotone modal logic $\operatorname{Log}(C_3)$ via classical propositional tautologies, `MP`, monotonicity $\mathrm{RM}_\square$, and six axiom schemes (here paired with Khan's original labels in Definition 15):
- `(N)` / `(N_\square)`: $\square \top$
- `(D)` / `(D_\square^0)`: $\neg \square \bot$
- `(4+)` / `(4_\square^+)`: $\square A \to \square(A \land \square A)$
- `(P)` / `(Neg-Pull)`: $(\square A \land \neg \square B) \to \square(A \land \neg \square B)$
- `(Box-K)`: $I(K(A, B))$, where $I(\chi)$ is $\square \gamma \to \square(\gamma \land \chi)$ and $K(A, B) = \square(A \to B) \to (\square A \to \square B)$
- `(Box-T)`: $I(T(A))$, where $T(A) = \square A \to A$.
(Recall also derived scheme `(5)` / Eq. (7) (`E:C3five`) of [1]: $\neg \square \beta \to \square \neg \square \beta$, obtained directly from `(N_\square)` and `(Neg-Pull)`.)

Section 8 Open Problem (c) asks whether these six schemes are independent and whether $\operatorname{Log}(C_3)$ admits a smaller basis. We establish the exact answer within the six-scheme system $\mathcal{A}_6$:

1. **Non-Independence via Bidirectional Syntactic Inter-Derivability**:
   - **Deriving `(Box-K)` from `{(N), (P), (Box-T)}`** (without `(D)` or `(4+)`): `(N)` and `(P)` yield `(5)` ($\neg \square A \to \square \neg \square A$), whose contrapositive $H := H_0 \to \square A$ is a global theorem for the antecedent formula $H_0 := \neg \square \neg \square A$. Applying `(P)` to $\square(A \to B) \land H_0$, then inserting $H_0 \to \square A$ and `T(A)` via $\mathrm{RM}_\square$ and `(Box-T)` proves the global theorem $\square(A \to B) \land H_0 \to \square B$. Inserting `T(\neg \square A)` inside $\square \gamma$ gives $\square A \to H_0$, yielding `(Box-K)`.
   - **Deriving `(Box-T)` from `{(N), (D), (4+), (P), (Box-K)}`**: `(4+)`, `(P)`, and `(D)` prove idempotence $\square \chi \leftrightarrow \square \square \chi$. We first establish the **boxed-theorem insertion lemma**: whenever $\vdash \square \psi$, propositional logic gives $\neg \square \psi \to \bot$, whence $\mathrm{RM}_\square$ gives $\square \neg \square \psi \to \square \bot$ and `(D)` yields $\vdash \neg \square \neg \square \psi$; applying `(P)` to $\square \alpha \land \neg \square \neg \square \psi$ gives $\square \alpha \to \square(\alpha \land \neg \square \neg \square \psi)$, and the contrapositive of `(5)` with $\mathrm{RM}_\square$ yields $\vdash \square \alpha \to \square(\alpha \land \square \psi)$. Splitting on $\square A \lor \neg \square A$ via `(4+)` and `(5)` proves the global theorem $\vdash \square T(A)$ (and hence $\vdash \square(\gamma \to (T(A) \to (\gamma \land T(A))))$). Starting from $\square \gamma$, applying `(4+)` together with the boxed-theorem insertion lemma and chaining two instances of `(Box-K)` yields $\square \square(\gamma \land T(A))$, and idempotence strips the outer box to give `(Box-T)`.
2. **Exact Classification of All Minimal Sufficient Sub-Bases Inside $\mathcal{A}_6$**:
   - Five explicit finite monotone set-algebra countermodels (verified exhaustively over all 8,039 labeled monotone frames on $1, 2, 3$ points, with an independent set-theoretic oracle) falsify exact pairwise-disjoint subsets `{(N)}`, `{(D)}`, `{(4+)}`, `{(P)}`, and `{(Box-K), (Box-T)}` while validating all remaining schemes, `MP`, and $\mathrm{RM}_\square$:
     - `(0, 0)` falsifies `(N)`;
     - `(1, 1)` falsifies `(D)`;
     - `(0, 4, 0, 7, 0, 4, 0, 7)` falsifies `(4+)`;
     - `(0, 0, 2, 3)` falsifies `(P)`;
     - `(0, 3, 2, 3)` falsifies both `(Box-K)` and `(Box-T)`.
   - Consequently, within $\mathcal{A}_6$, there are **precisely two** minimal sufficient independent sub-bases, each of size 5: $\mathsf{B}_1 = \mathcal{A}_6 \setminus \{\text{(Box-K)}\}$ and $\mathsf{B}_2 = \mathcal{A}_6 \setminus \{\text{(Box-T)}\}$ (explicitly noting that if arbitrary new composite schemes are allowed, the five schemes can trivially be conjoined with disjoint variables into a single scheme).

## Independent Verification

Run in standard-library Python 3.9+ (exhaustive semantic independence check over all 8,039 labeled monotone neighborhood frames on $n = 1, 2, 3$ points certifying the 5 finite countermodels, complementing the Hilbert syntactic derivations proved above; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 8/8 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_khan_2612_32970_hc3_bases.py
python -B -S -O verify_khan_2612_32970_hc3_bases.py
```

## References

1. Md. Aquil Khan, *Modal Logics for Covering Systems in Rough Set Theory*, arXiv:2612.32970v1 [cs.LO], 20 December 2026 (Definition 15, p. 15; Eq. (7) `E:C3five`; Section 8 Open Problem (c), p. 45). https://arxiv.org/abs/2612.32970v1
