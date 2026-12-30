# Absorption of a One-Sided Shift by Countably Many Bilateral Shifts

## Abstract

We give an affirmative answer in $\mathrm{ZFC}$ (requiring neither the Continuum Hypothesis nor the equivalence $D(s) \equiv D(s^{-1})$) to **Question 7.1** of W. Brian and I. Farah, *Conjugating trivial automorphisms of $\mathcal{P}(\mathbb{N})/\mathrm{Fin}$*, *Transactions of the American Mathematical Society* **379** (2026), no. 4, 2919--2954 [1]. Specifically, we prove that the canonical pair of trivial automorphisms already proposed by Brian and Farah in [1, §7] (and in Brian's 2024 Coimbra and 2025 Hejnice lectures [6, 7])—namely, countably many bilateral $\mathbb{Z}$-shifts $b$ (index $0$) and $b \sqcup s$ obtained by adjoining one unilateral forward shift (index $-1$)—satisfy $D(b) \equiv D(b \sqcup s)$ while having indices of opposite parity and hence being non-conjugate by [1, Theorem 3.6]. In particular, under $\mathrm{CH}$ the parity condition in [1, Theorem 4.10] cannot be omitted. The new step combines Brian and Farah's finite orbit-cutting observation ([1, Lemma 2.10]) with classical finite-product counting normal forms (Feferman--Vaught [2], Medvedev--Van Abel [3]) by letting the number $k(\theta)$ of peeled bilateral lines vary with each first-order sentence $\theta$. For background comparison, §4 also records how Questions 7.3(1)--(2) of [1] follow from [1, Lemma 4.4, §7] and Linkhorn's eventual-periodicity theorem for the MSO length spectrum of finite linear orders [5].

---

## 1. Setup, Attribution, and Main Result

Let $X = \mathbb{N} \times \mathbb{Z}$, let $b(i, t) = (i, t + 1)$, and let $s(j) = j + 1$ on a disjoint copy of $\mathbb{N} = \{0, 1, \dots\}$. Any bijection $h$ between cofinite subsets of a countable infinite set $Y$ (an *almost permutation*) induces a trivial Boolean automorphism
$$
T_h[E] \;=\; \bigl[h(E \cap \operatorname{dom} h)\bigr]
$$
of $\mathcal{P}(Y)/\mathrm{Fin}$, where brackets denote equivalence modulo finite symmetric difference. Write $D(h) = (\mathcal{P}(Y)/\mathrm{Fin}, T_h)$ in the first-order language of Boolean algebras augmented by a single unary function symbol $T_h$. Relabeling identifies any two countably infinite base sets with $\mathbb{N}$.

Following [1, Definition 2.11, p. 7], the integer index of an almost permutation $h$ is defined as $|\operatorname{dom}(h)^c| - |\operatorname{ran}(h)^c|$ (omitted domain minus omitted range), giving $\operatorname{ind}(b) = 0$ and $\operatorname{ind}(b \sqcup s) = -1$. *(Sign-convention note: [1, p. 8] contains a sign reversal in subsequent examples where the forward shift is assigned positive index; both opposite integer conventions yield the exact same index parity modulo $2$, so neither Theorem 1 nor [1, Theorem 3.6] is affected.)*

**Theorem 1 (Affirmative Answer to [1, Question 7.1]).** *In $\mathrm{ZFC}$, $D(b) \equiv D(b \sqcup s)$. Their inducing almost permutations have indices of opposite parity ($0$ and $-1$), so by [1, Theorem 3.6] they are not conjugate in $\operatorname{Aut}(\mathcal{P}(\mathbb{N})/\mathrm{Fin})$.*

**Consequence and attribution.**
- The pair $(b, b \sqcup s)$ was explicitly proposed as the canonical test candidate by Brian and Farah in [1, §7, pp. 33--34] (and in Brian's lecture slides [6, 7]), where they conjectured an affirmative answer to Question 7.1; by [1, Theorem 3.6] (which requires no $\mathrm{CH}$), opposite index parity precludes conjugation by *any* automorphism of $\mathcal{P}(\mathbb{N})/\mathrm{Fin}$. Consequently, the parity clause in the $\mathrm{CH}$-classification [1, Theorem 4.10] (conjugacy $\iff$ elementary equivalence and equal parity) is **indispensable** (note that the introductory sentence of [1, §7] inadvertently paired "affirmative" with "redundant"; the formal statement of Question 7.1 and Theorem 4.10 yield the reverse implication). It also follows immediately that no single parameter-free first-order sentence defines index parity across all trivial automorphisms.
- What is already classical or in [1]: the candidate pair $(b, b \sqcup s)$ ([1, §7]); the modulo-finite identification of a bilateral $\mathbb{Z}$-orbit with the disjoint union of a forward and backward unilateral ray ([1, Lemma 2.10]); and the Feferman--Vaught product counting principle ([2], [3, Proposition 2.6 & Lemma 2.10]). What this short note supplies is the sentence-dependent finite peeling trick ($k = k(\theta)$) that connects the known candidate to finite-product counting without invoking $\mathrm{CH}$, without constructing any global isomorphism, and without invoking Brian's deep theorem $D(s) \equiv D(s^{-1})$ ([4, Theorem 12.1], which compares two odd-index unilateral shifts rather than an opposite-parity pair).

---

## 2. Finite-Product Counting Normal Form

Work in a fixed first-order language of functions, constants, and equality. Let $B, A, C$ be nonempty structures.

**Proposition 2 (Classical Finite-Product Absorption; cf. [2], [3, Lemma 2.10]).** *For every sentence $\theta$, there exists $N_\theta \in \mathbb{N}$ such that for all integers $u, u' \ge N_\theta$ and all $v \ge 0$,*
$$
B \times A^u \times C^v \;\models\; \theta
\quad\Longleftrightarrow\quad
B \times A^{u'} \times C^v \;\models\; \theta.
$$

*(Remark on literature connection: [3, Lemma 2.10] is stated for infinite index sets; one can derive Proposition 2 directly from [3, Lemma 2.10] by padding each finite product with countably infinitely many copies of a fixed one-element structure in the same language—which leaves every product unchanged up to isomorphism and sends any local sentence true in the trivial factor to infinite multiplicity on both sides while leaving all other local sentences with their exact finite multiplicities. For self-containedness and explicit quantifier-rank bounds, we include the elementary finite Boolean Ehrenfeucht--Fraïssé proof below.)*

*Proof.* By the standard Feferman--Vaught induction [2] for arbitrary finite direct products $\prod_{i \in I} M_i$ (uniformly independent of $|I|$), every formula $\varphi(\bar x)$ reduces to finitely many local formulas $\delta_1(\bar x), \dots, \delta_m(\bar x)$ (with free variables among $\bar x$) and a Boolean-algebra formula $F_\varphi$ such that $\prod_{i \in I} M_i \models \varphi(\bar a)$ iff $\mathcal{P}(I) \models F_\varphi(E_1, \dots, E_m)$, where $E_j = \{i \in I : M_i \models \delta_j(\bar a_i)\}$:
- Atomic term equalities test $E = I$; negation and conjunction pass directly to the outer Boolean formula.
- For $\exists y\,\psi(\bar x, y)$ with inner local formulas $\delta_1(\bar x, y), \dots, \delta_k(\bar x, y)$, let $\rho_e(\bar x) \equiv \exists y \bigwedge_{j=1}^k \delta_j(\bar x, y)^{e_j}$ for each truth pattern $e \in \{0, 1\}^k$ (where $\delta^1 = \delta$, $\delta^0 = \neg\delta$). Quantify in $\mathcal{P}(I)$ over pairwise disjoint (possibly empty) subsets $(D_e)_{e \in \{0,1\}^k}$ partitioning $I$ with $D_e \subseteq R_e = \{i : M_i \models \rho_e(\bar a_i)\}$, and substitute $\bigcup_{e: e_j = 1} D_e$ for the $j$-th inner argument. A product witness induces such a partition; conversely, since $I$ is finite, choosing a local witness on each coordinate of $D_e$ assembles a product witness.

Now specialize to a closed sentence $\theta$ (no free variables). Every resulting local formula $\delta_j$ is then a closed sentence, so each parameter set $E_j \subseteq I$ is a fixed union of the three color classes $I_B, I_A, I_C \subseteq I$ of sizes $(1, u, v)$ (even if two of the structures happen to be elementarily equivalent). Substituting these unions into $F_\theta$ yields a single fixed sentence in the language of Boolean algebras with three named color constants, say of quantifier rank $r$. Put $N_\theta = 2^r$.

Compare the colored finite Boolean algebras $\mathcal{P}(I)$ and $\mathcal{P}(I')$ with color sizes $(1, u, v)$ and $(1, u', v)$, where $u, u' \ge 2^r$. We verify that Duplicator wins the $r$-round Ehrenfeucht--Fraïssé game by maintaining, with $q$ rounds remaining ($0 \le q \le r$), that every Boolean atom (cell) generated by the three color constants and previously chosen subsets either has the **exact same cardinality** on both sides, or has cardinality **at least $2^q$ on both sides**:
- At $q = r$, the three initial color cells have sizes $(1, 1)$, $(u, u')$ (both $\ge 2^r$), and $(v, v)$ (equal), so the invariant holds (including $v = 0$, $u = u'$, or $r = 0$).
- At a move from $q$ to $q - 1$, Spoiler chooses a subset splitting each cell $K$ into $K_1 \sqcup K_2$. Duplicator responds independently inside each corresponding cell $K'$ and takes the union:
  - If $|K| = |K'|$, match $|K_1'| = |K_1|$ and $|K_2'| = |K_2|$ identically.
  - Otherwise $|K|, |K'| \ge 2^q = 2h$ where $h = 2^{q-1}$. If $|K_1| < h$, pick $K_1' \subseteq K'$ with $|K_1'| = |K_1|$; then $|K_2| \ge h$ and $|K_2'| = |K'| - |K_1| \ge 2h - h = h$. Symmetrically if $|K_2| < h$. If $|K_1| \ge h$ and $|K_2| \ge h$, split $K'$ into $|K_1'| = h$ and $|K_2'| = |K'| - h \ge h$ (note this succeeds tightly when $|K'| = 2h$).
- At $q = 0$, corresponding cells are simultaneously empty or nonempty ($2^0 = 1$), so all Boolean term equalities between constants and chosen subsets agree.

By induction on quantifier rank, $\mathcal{P}(I)$ and $\mathcal{P}(I')$ agree on the translated sentence, establishing Proposition 2. $\square$

---

## 3. Sentence-Dependent Finite Peeling (Proof of Theorem 1)

Set $U = D(b)$, $A = D(s)$, and $C = D(s^{-1})$, where $s^{-1}(j) = j - 1$ on $\operatorname{dom}(s^{-1}) = \mathbb{N}_{>0}$ with range $\mathbb{N}$.

For any **finite** partition $Y = \bigsqcup_{m=1}^M Y_m$, restriction $[E] \mapsto ([E \cap Y_m])_{m=1}^M$ is a Boolean isomorphism $\mathcal{P}(Y)/\mathrm{Fin} \xrightarrow{\sim} \prod_{m=1}^M \mathcal{P}(Y_m)/\mathrm{Fin}$ because a subset of $Y$ is finite iff its intersection with each of the finitely many pieces is finite. If an almost permutation $h$ on $Y$ sends at most finitely many points across distinct pieces, let $h_m$ be its truncation retaining only arrows $y \mapsto h(y)$ with both endpoints in $Y_m$; then for every $E \subseteq Y$, the symmetric difference between $h(E \cap \operatorname{dom} h)$ and $\bigsqcup_m h_m(E \cap Y_m \cap \operatorname{dom} h_m)$ is contained in the fixed finite set of crossed targets, so restriction intertwines $T_h$ with $\prod_m T_{h_m}$.

Fix any integer $k \ge 1$. Partition $X = \mathbb{N} \times \mathbb{Z}$ into $2k + 1$ pieces:
- the remaining tail $(\mathbb{N} \setminus \{0, \dots, k-1\}) \times \mathbb{Z}$ (isomorphic to $X$, carrying $U = D(b)$);
- for each $i \in \{0, \dots, k-1\}$, the positive ray $\{i\} \times \mathbb{Z}_{\ge 0}$ (domain all of $\mathbb{Z}_{\ge 0}$, image missing $(i, 0)$, giving a copy of $A = D(s)$);
- for each $i \in \{0, \dots, k-1\}$, the negative ray $\{i\} \times \mathbb{Z}_{< 0}$: under the coordinate identification $j = -t - 1$ ($t \le -1 \leftrightarrow j \ge 0$), removing the **single** crossing arrow $(i, -1) \mapsto (i, 0)$ leaves domain $t \le -2$ ($j > 0$), full image $t \le -1$ ($j \ge 0$), and shift $j(t + 1) = j(t) - 1$, giving an exact copy of $C = D(s^{-1})$ (cf. [1, Lemma 2.10]).

For every $E \subseteq X$, the full image $b(E)$ differs from the truncated blockwise image by **precisely** $\{(i, 0) : 0 \le i < k,\ (i, -1) \in E\}$ (at most $k$ points). Adjoining one untouched forward ray $s$ adds one extra factor $A$. Hence, for every finite $k \ge 1$,
$$
D(b) \;\cong\; U \times A^k \times C^k,
\qquad
D(b \sqcup s) \;\cong\; U \times A^{k+1} \times C^k.
$$
Now let $\theta$ be **any** first-order sentence. Choose $k \ge \max(1, N_\theta)$ from Proposition 2 with $B = U$, comparing $u = k$ and $u' = k + 1$ at $v = k$. Since $D(b)$ and $D(b \sqcup s)$ are fixed structures independent of $k$, both satisfy the same truth value for $\theta$. As $\theta$ was arbitrary, $D(b) \equiv D(b \sqcup s)$. This proves Theorem 1. $\square$

*Two structural caveats.* (i) One **cannot** peel all countably many lines simultaneously: choosing one point from every line yields an infinite transversal whose intersection with each line is finite, so $\mathcal{P}(\mathbb{N}\times\mathbb{Z})/\mathrm{Fin}$ is not the full infinite product $\prod_\mathbb{N} \mathcal{P}(\mathbb{Z})/\mathrm{Fin}$. (ii) Proposition 2 yields sentence-by-sentence equivalence rather than any isomorphism or uniform $k$ valid for all sentences at once.

---

## 4. Background Comparison: Finite Rotations ([1, Questions 7.3(1)--(2)])

For completeness and comparison, we record how the two finite-rotation questions [1, Questions 7.3(1)--(2), p. 34] follow directly as corollaries of Brian--Farah [1, Lemma 4.4 & §7] together with Linkhorn's theorem on the MSO length spectrum of finite linear orders [5, Proposition 4.16 & Theorem 4.17] (this section is background attribution rather than an independent theorem).

Let $R_n = (\mathcal{P}(\mathbb{Z}/n\mathbb{Z}), \rho_n)$ where $\rho_n(A) = A + 1$ ($n \ge 1$). For any sequence $(n_i)_{i \in \mathbb{N}}$ of positive integers, [1, Lemma 4.4] identifies the induced rotary system $\mathfrak{A}_{(n_i)}$ on the disjoint union of $n_i$-cycles with the Fréchet reduced product $\prod_i R_{n_i} / \mathrm{Fin}$. By Feferman--Vaught [2] on the atomless Boolean index algebra $\mathcal{P}(\mathbb{N})/\mathrm{Fin}$ (as noted in [1, §7], using actual finite partition lifting modulo finite error rather than Łoś's ultrafilter theorem), two sequences $(n_i), (m_i)$ yield elementarily equivalent rotary systems whenever, for every local sentence $\varphi$, the truth sets $\{i : R_{n_i} \models \varphi\}$ and $\{i : R_{m_i} \models \varphi\}$ agree modulo finite error.

As noted in [1, §7], the first-order theory of $R_n$ translates bi-interpretably into the monadic second-order ($\mathrm{MSO}$) theory of the directed $n$-cycle $C_n$ (replacing algebra variables by set variables, $y \in \rho_n(t)$ by $\exists x\,(S(x, y) \land x \in t)$, and conversely coding points by atoms of $\mathcal{P}(\mathbb{Z}/n\mathbb{Z})$). On a nonempty finite linear order of length $n$ (a unary word $a^n$), the directed cycle edge $S(x, y)$ is first-order definable as the disjunction of immediate linear adjacency and the single closing edge from maximum to minimum (which handles $n = 1$ as a self-loop without naming an origin on $C_n$). Note that Linkhorn [5] treats the $\mathrm{MSO}$ theory of finite linear orders rather than rotary reduced products; composing the closing-edge interpretation with [5, Proposition 4.16 & Theorem 4.17] (equivalently, the classical Büchi--Elgot--Trakhtenbrot DFA transition orbit on a unary alphabet) shows that **each** local sentence $\varphi$ has its own threshold $N_\varphi$ and period $d_\varphi \ge 1$ such that $R_n \models \varphi$ is eventually periodic with period $d_\varphi$ for $n \ge N_\varphi$.

Consequently, whenever $n_i, m_i \to \infty$ and for every modulus $d \ge 2$ eventually $n_i \equiv m_i \pmod d$, every local sentence eventually agrees pointwise on $(n_i)$ and $(m_i)$ (choosing $d = d_\varphi$ past $N_\varphi$, with $d_\varphi = 1$ automatic), whence $\mathfrak{A}_{(n_i)} \equiv \mathfrak{A}_{(m_i)}$. This answers both [1, Question 7.3(1)] (for $(2i)!$ and $(2i+1)!$, eventually divisible by every $d$) and [1, Question 7.3(2)] (for strictly increasing prime sequences with eventual congruence modulo every $d$; primality itself is unnecessary beyond divergence to $\infty$).

---

## References

1. W. Brian and I. Farah, *Conjugating trivial automorphisms of $\mathcal{P}(\mathbb{N})/\mathrm{Fin}$*, Transactions of the American Mathematical Society **379** (2026), no. 4, 2919--2954 (online December 2025). DOI: [10.1090/tran/9573](https://doi.org/10.1090/tran/9573). (`arXiv:2410.08789v3`)
2. S. Feferman and R. L. Vaught, *The first order properties of products of algebraic systems*, Fundamenta Mathematicae **47** (1959), no. 1, 57--103. DOI: [10.4064/fm-47-1-57-103](https://doi.org/10.4064/fm-47-1-57-103).
3. A. Medvedev and A. Van Abel, *Variations on the Feferman--Vaught theorem, with applications to $\prod_p \mathbb{F}_p$*, Archive for Mathematical Logic **64** (2025). (`arXiv:1812.02905`)
4. W. Brian, *Does $\mathcal{P}(\mathbb{N})/\mathrm{Fin}$ know its right hand from its left?*, preprint (2024), `arXiv:2402.04358v3`.
5. D. Linkhorn, *The pseudofinite monadic second order theory of linear order*, preprint (2021), `arXiv:2105.12185`; see also Ph.D. thesis, University of Manchester (2021).
6. W. Brian, *Autohomeomorphisms of $\mathbb{N}^*$*, Coimbra Summer Conference on Topology slides (2024), `https://www.mat.uc.pt/~sumtopo/slides/W_Brian.pdf`.
7. W. Brian, *Winter School in Abstract Analysis (Hejnice) — Lecture 3* (January 2025), p. 45, `https://wrbrian.wordpress.com/wp-content/uploads/2025/01/ws3.pdf`.
