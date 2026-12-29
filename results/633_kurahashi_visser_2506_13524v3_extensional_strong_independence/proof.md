# Consistently extensional conservative sentences over Peano arithmetic

## Abstract

For each positive integer $n$, we construct a single $\Pi^0_n$ formula that assigns a strong independent sentence to every consistent one-sentence extension of Peano arithmetic. The negative instance is $\Pi^0_n$-conservative. For provably equivalent axioms defining consistent extensions, the two instances are equivalent already over Peano arithmetic, without adjoining either axiom. This answers both parts of Kurahashi and Visser's Open Question 2.3 (Open Question 8 in the published version). The construction enumerates finite lists of sentences admitted by proof certificates (finite at every stage, and permanently finite once a block closes); the auxiliary disjunction tests the truth of those recorded sentences rather than their provability. When two presentations are identified, they share their earlier admitted lists as well as their future ones. A proof of the positive assertion of the auxiliary construction would close the block, making its list permanently finite and thereby refuting that very assertion.

## 1. Statement and proof strategy

Write $P=\mathsf{PA}$. For the code $i$ of a sentence $A_i$, put $T_i=P+A_i$; subscripts on formulas denote substitution of the standard numeral, not substitution of the sentence itself. A sentence $D$ is $\Pi^0_n$-conservative over $T$ if every $\Pi^0_n$ sentence provable in $T+D$ is already provable in $T$.

**Theorem.** For every $n\geq1$ there is a $\Pi^0_n$ formula $R(x)$ such that:

1. If $T_i$ is consistent, then $T_i+R_i$ is consistent and $T_i+\neg R_i$ is $\Pi^0_n$-conservative over $T_i$.
2. If $T_i$ is consistent and $P\vdash A_i\leftrightarrow A_j$, then $P\vdash R_i\leftrightarrow R_j$.

Here consistency is an *external* hypothesis, not an axiom which either theory must prove. Clause 2 entails conditional extensionality: in the consistent case weaken the conclusion to $T_i$; in the inconsistent case $T_i$ proves every sentence.

We construct the dual $\Sigma^0_n$ formula $D(x)$ and take $R=\neg D$ in prenex form. For conservativity it suffices to ensure the following for each prenex $\Sigma^0_n$ sentence $\theta$:
$$
       T_i\vdash \theta\to\neg D_i\quad\Longrightarrow\quad T_i\vdash\neg\theta .
       \tag{1}
$$
Indeed, for a $\Pi^0_n$ consequence $\pi$ of $T_i+D_i$, take $\theta$ provably equivalent to $\neg\pi$ and apply the deduction theorem and classical logic. Our construction responds to a proof of the antecedent of (1) by admitting $\theta$ as a disjunct of $D_i$. This is not circular as an algorithm: recognizing a proof with a specified last line never requires evaluating that last line.

Two existing mechanisms inform the construction. First, Guaspari's Lemma 2.3 [1, pp. 54–55] (whose simplified argument is credited there to Solovay) already combines a finite cutoff, a disjunction testing the truth of negations of proved consequences, and the resulting contradiction on closure to obtain partial conservativity for a fixed theory, with Theorem 2.4 giving effective hereditary partial conservativity from a theory index. Second, the opening construction of Kurahashi and Visser's Theorem 4.1 [3] (Theorem 10 in the published version, pp. 538–539) already builds an equivalence relation via proof-certified identifications guarded against deciding proofs, yielding consistently extensional ordinary independence (while their Theorem 5.14 / published Theorem 29 gives conditional strong independence at level $n=1$). Neither antecedent implies the combined theorem above: ordinary Rosser sentences fail $\Pi^0_n$-conservativity on the negative side, and level-one solutions cannot be padded to higher $n$; the essential new step below is transporting both pre-merge admitted histories and the finite-closure contradiction across provably equivalent origins inside a single $\Pi^0_n$ formula.

## 2. The finite calculation on syntax

Fix $n$. Work initially with an arbitrary parameter $z$, the code of a formula with a designated free variable, writing $D^z_i$ for that formula at $\bar i$. Its code is computed without any evaluation of $z$. Use any effective Gödel coding by finite strings with primitive recursive operations for recognizing PA proofs, variable-safe numeral substitution, and finite lists. For example, a word can be a length and its digits in a fixed alphabet; variable indices and numerals can themselves be words. Check each proof line against the logical and arithmetic axioms (including the syntactic induction scheme), the single extra axiom if present, or earlier numbered premises. The check is primitive recursive and uniform in the extra axiom. Different PA-provably equivalent prenex presentations of a consequence cause no difficulty: all actual proofs with the designated syntactic shape are scheduled.

The state at each finite stage is a partition of finitely many labels. A block has a finite list of records $(j,q)$ (finite at every stage, and permanently frozen upon closure, with no uniform size bound while the block remains open) and a designation as open or closed. A new label starts in an open singleton with an empty list. Labels are never removed. Process, one at a time, the following events, retaining all data not explicitly changed.

| Event and syntactic certificate | State change |
|---|---|
| A $P$-proof of $A_i\leftrightarrow A_j$ | If the blocks are distinct and both open, replace them by their union, with both lists combined. Otherwise do nothing. |
| A $T_j$-proof of $\theta\to\neg D^z_j$, where $q$ codes the prenex $\Sigma^0_n$ sentence $\theta$ | If the block of $j$ is open, append the record $(j,q)$ to that block. Otherwise do nothing. |
| A $T_j$-proof of $D^z_j$ | Close the block of $j$. A closed block cannot admit records or participate in any subsequent union. |

For precision, at time $s$ first introduce all sentence labels at most $s$ not yet present. Decode $s$ as a tagged tuple of indices, formula and proof codes, and an unused natural number, using a primitive recursive pairing with projections bounded by the code. An invalid certificate gives a null event. Every specified standard certificate occurs (in fact at unbounded times), and labels mentioned by a valid event have already been introduced. The tuple can refer directly to code $i$ even though the formula $D_i^z$ contains its numeral. Encoding a proof formula as a word, or testing that two indices name a common block, adds no semantic oracle. The state after $s$ is primitive recursive in $z,s$: primitive recursion on stages applies primitive recursive list transformations. PA proves totality and uniqueness of this calculation by induction. Invalid formula parameters may simply generate no proof events of the last two kinds.

Let $L(z,i,s,q)$ say that after stage $s$ the block of $i$ has a record with second coordinate $q$. For a missing label this is false. The following facts are provable in PA about the computation:

* Records of a given label persist. A union includes *both* old lists; closing a block does not clear its list.
* Once two labels belong to one block, they remain together. At all later stages they see the same records, including records predating the union.
* Once a block closes, its member set and its list remain unchanged.

Indeed, each assertion holds for a single update by inspection of the three rows. Induction on the number of later stages gives the statements for arbitrary later stages. In particular they hold at nonstandard stages in every model of PA. No induction on truth or on actual consistency is involved.

## 3. Truth at one fixed level and self-reference

There is a $\Sigma^0_n$ predicate $\operatorname{Tr}_n(q)$ with
$$
 P\vdash\operatorname{Tr}_n(\ulcorner\theta\urcorner)\leftrightarrow\theta
 \tag{2}
$$
for each standard prenex $\Sigma^0_n$ sentence $\theta$. Here is a construction to specify the complexity. Allow $n$ alternating unbounded blocks beginning existentially, padding with vacuous variables as necessary. Recognize the prefix syntactically; quantify one code for a tuple per block, existentially or universally as appropriate. Decode its coordinates by a total primitive recursive map onto all tuples of the required length (a default zero tuple on invalid codes suffices). Evaluate the final bounded matrix on the resulting assignment. In the usual language with addition and multiplication, bounded satisfaction is a PA-provably total recursive decision procedure: evaluate terms by recursion, and evaluate a bounded quantifier by a finite search up to its evaluated term. For a uniform termination proof one can induct in PA on formula depth, for all assignments, with ordinary induction on the search bound in the quantifier case. Its halting computation with output one has a $\Sigma^0_1$ description; equivalently, no halting computation of that evaluator has output zero. This gives a $\Pi^0_1$ presentation as well. Choose the presentation agreeing with the polarity of the last block and absorb its quantifier there. All routine syntactic tests are decidable with PA-provable totality and are likewise available in both polarities. For each fixed standard matrix, induction on its syntax verifies evaluation for all assignments, and the tuple quantifiers then give (2). The dual predicate for $\Pi^0_n$ is obtained by negating the truth predicate on the prenex dual; it is not needed on unbounded input sentences $A_i$.

Define the $\Sigma^0_n$ template
$$
 B(z,x)\;:\!\!\iff\; \exists s\,\exists q\,\bigl(L(z,x,s,q)\wedge\operatorname{Tr}_n(q)\bigr).
$$
Thus admission to the list is governed purely by a syntactic proof certificate in $L$, whereas the existential disjunct $B(z,x)$ tests the *truth* $\operatorname{Tr}_n(q)$ of the recorded sentence. A witness to the finite computation expresses $L$ in $\Sigma^0_1$, and the outer existential variables merge with the leading existential block of truth. For conjunction, code the two tuples of leading witnesses together and move the later alternating quantifiers of truth across the independent computational test. Thus the level does not rise, even at $n=1$.

For clarity, let $d(e)$ substitute $\bar e$ for the first variable of a two-variable formula with code $e$, leaving the second variable free. Let $G(u,v)$ be a $\Sigma^0_1$ graph of this primitive recursive operation, single-valued and total in PA (using a default elsewhere). Take the prenex $\Sigma^0_n$ formula $H(u,x)$ equivalent in PA to $\exists v(G(u,v)\wedge B(v,x))$. For $h=\ulcorner H\urcorner$ put $D(x)=H(\bar h,x)$ and $z_0=d(h)=\ulcorner D\urcorner$. PA proves $G(\bar h,\bar z_0)$ and uniqueness. Consequently,
$$
 P\vdash\forall x\ \bigl(D(x)\leftrightarrow B(\bar z_0,x)\bigr).
 \tag{3}
$$
All later computations use this fixed standard $z_0$. In particular the proof events test the *actual syntax* of $D_j$, not merely an unspecified formula provably equivalent to it.

## 4. Why a consistent block never closes

We distinguish a statement about actual proofs from a theorem obtained *in* PA using a particular standard trace.

**Lemma 1 (admitted sentences).** If the standard computation admits the record $(j,\ulcorner\theta\urcorner)$, then $P\vdash\theta\to D_j$ and $T_j\vdash\neg\theta$.

*Proof.* PA verifies the finite computation up to admission on the given numerals. The admitting stage and formula code therefore witness the existential part of (3) under $\theta$, by (2). On the other hand, the certificate of admission is a genuine $T_j$-proof of $\theta\to\neg D_j$. Combining the two implications in $T_j$ proves $\neg\theta$. This reasoning does not use the consistency of $T_j$. $\square$

**Lemma 2 (closure).** If a block closes at a standard stage, every $T_i$ represented in that block is inconsistent.

*Proof.* Let $k$ be the label at whose proof of $D_k$ the block closes. Let its records then be $(j_1,q_1),\ldots,(j_m,q_m)$, with $q_a$ coding $\theta_a$. All origins are members: admission is local, and the only changes of membership are unions. Every union used an actual $P$-proof of equivalence of axioms. Composing along the finitely many union edges shows that each $T_{j_a}$ and each theory represented in the block has exactly the theorems of $T_k$.

PA can verify this particular closing state. For any earlier stage, persistence puts every record of $k$ into the closing list; for any later stage, the closed-block invariant fixes that list. Conversely, each listed code occurs for $k$ at the closing stage. Thus PA proves, with an unrestricted quantifier on $q$,
$$
  \exists s\,L(\bar z_0,\bar k,s,q)\ \longleftrightarrow\
       (q=\bar q_1\ \vee\cdots\vee\ q=\bar q_m).
$$
This is a finite-list identity in PA, not merely agreement on standard codes. Equations (2) and (3) now give $P\vdash D_k\leftrightarrow\bigvee_{a=1}^{m}\theta_a$, with the empty disjunction interpreted as false. By Lemma 1 and equivalence of the theories, $T_k$ refutes each disjunct (transporting each refutation $T_{j_a}\vdash\neg\theta_a$ along the finite chain of PA-equivalence proofs to $T_k$). Yet the closing event furnished a $T_k$-proof of $D_k$. This yields a contradiction in each represented theory. $\square$

It follows that no consistent $T_i$ ever has its label closed at a standard stage. A new label is not subsequently absorbed by a previously closed block. Hence a proof of $D_i$ in a consistent $T_i$ is impossible: its proof event must eventually occur and would close its block.

## 5. Conservativity and extensionality

Fix consistent $T_i$. We have just shown $T_i\nvdash D_i$, so $T_i+\neg D_i$ is consistent. Suppose now that $T_i+D_i\vdash\pi$ where $\pi$ is $\Pi^0_n$. Choose a standard prenex $\Sigma^0_n$ sentence $\theta$ equivalent in PA to $\neg\pi$, using vacuous padding if necessary. The deduction theorem and contraposition give an actual $T_i$-proof of $\theta\to\neg D_i$. Its event occurs at a standard open stage, so Lemma 1 gives $T_i\vdash\neg\theta$, whence $T_i\vdash\pi$. This establishes (1) and the desired conservativity. In particular $T_i+D_i$ is also consistent, since falsity is equivalent to a $\Pi^0_n$ sentence.

Finally, suppose $P\vdash A_i\leftrightarrow A_j$. Both associated theories are consistent if either is. The certificate for that equivalence is eventually processed with both blocks open. Let $b$ be a standard stage by which $i,j$ belong to one block. PA verifies this finite fact and proves the two labels share their records at every stage $t\geq\bar b$. A witness $s,q$ in (3) for $i$ gives a witness $\max(s,\bar b),q$ for $j$, using persistence and equality of lists, with the *same* truth predicate on the *same* $q$. The symmetric implication is identical. This proves $P\vdash D_i\leftrightarrow D_j$, and thus $P\vdash R_i\leftrightarrow R_j$. Notice that PA was never asked to prove that these blocks will stay open. Even a later nonstandard closure closes a common block and preserves the equality. This proves the theorem. $\square$

Unconditional extensionality would impose the same conclusion on two inconsistent presentations. The construction makes no such promise: equivalent labels can be closed separately before the proof identifying them is processed. This is precisely the exception needed to avoid the diagonal obstruction of Kurahashi and Visser, Theorem 3.1 (published Theorem 9). Nor is a single additional axiom interchangeable here with an arbitrary index enumerating the extension: the union certificate is a PA-proof about two *specified axioms*. Thus the negative result for intensional indices in their §6 does not apply.

## References

1. D. Guaspari, “Partially conservative extensions of arithmetic,” *Transactions of the American Mathematical Society* 254 (1979), 47–68 (especially Lemma 2.3, pp. 54–55, with the simplified construction credited to R. M. Solovay, and Theorem 2.4).
2. V. Yu. Shavrukov and A. Visser, “Uniform Density in Lindenbaum Algebras,” *Notre Dame Journal of Formal Logic* 55 (2014), 569–582.
3. T. Kurahashi and A. Visser, “Extensional Independence,” *Zeitschrift für Mathematische Logik und Grundlagen der Mathematik* 72 (2026), 533–552, [DOI: 10.60866/CAM.331](https://doi.org/10.60866/CAM.331) (Open Question 8, p. 538; Theorems 9, 10, 29); preprint [arXiv:2506.13524v3](https://arxiv.org/abs/2506.13524v3) (Open Question 2.3, p. 7; Theorems 3.1, 4.1, 5.14).
