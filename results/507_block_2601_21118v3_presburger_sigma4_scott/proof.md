# A Presburger group of Scott sentence complexity \(\Sigma_4\)

## Abstract

There is a countable model of ordered Presburger arithmetic whose optimal infinitary Scott sentence is \(\Sigma_4\). Its quotient by the standard integers is an Archimedean divisible group. After naming a scale, rational cuts and congruences specify individual elements at level \(\Pi_1\). Without the scale, images of proper elementary self-embeddings contain arbitrary prescribed finite tuples but send no preimage of the scale into its automorphism orbit. Simple poles of rational functions supply these embeddings. The construction yields continuum many isomorphism types.

## 1. The question

We work in \(L=(+,<,0,1)\), with no named congruence predicates. Infinitary complexity means the boldface \(L_{\omega_1\omega}\) hierarchy, not the computable hierarchy. A Scott sentence characterizes a structure among countable structures. Block [1, §6.1] (Question 82 in the published journal edition [1]) asks whether a countable model of \(\operatorname{Th}(\mathbb Z,+,<,0,1)\) can have Scott sentence complexity exactly \(\Sigma_4\).

**Theorem.** There are continuum many pairwise nonisomorphic countable Presburger groups with a \(\Sigma_4\) Scott sentence and no \(\Pi_4\) Scott sentence. In particular none has a \(d\)-\(\Sigma_3\) Scott sentence.

Our construction uses a split extension, not a nonstandard system of residues; split lexicographic products of divisible ordered abelian groups with \(\mathbb Z\) already appear in Block's general setup [1, §2], and Block already uses residues, positive rational dilations, a named scale, and rational-cut readings of an Archimedean quotient in his small \(\mathbb Q\)-quotient example [1, Proposition 3.23] and degree-spectrum analysis [1, §5]. Likewise, Harrison-Trainor and Ho [4] use proper self-reflective copies to witness lower bounds on optimal Scott sentences for finitely generated structures, while Knight and Saraph [3] use finite-height phenomena for subgroups of the additive rationals. Neither precedent yields the present \(\Sigma_4\) result: our groups are not finitely generated, all quotient elements are divisible by every positive integer, and a single fixed proper self-copy does not suffice. The advance here is arranging *proper* order-dilation images that pass through any prescribed finite family while carrying the named scale outside its automorphism orbit—a finite-height phenomenon for order dilations invisible as named operators in \(L\)—and then varying the set of attainable simple poles to obtain continuum many isomorphism types.

## 2. The upper bound from one parameter

Let \(V\) be a nonzero countable rational vector subspace of \(\mathbb R\) containing the real number \(1\). Write \(G(V)=V\oplus_{\rm lex}\mathbb Z\), with the \(V\)-coordinate compared first. Its distinguished \(1\) is \((0,1)\). This is a discretely ordered abelian group satisfying division with remainders \(0,\ldots,n-1\) for every positive integer \(n\): divide the first coordinate in \(V\), and use ordinary integer division on the second. Hence it is a Presburger group [1, §2] (see Block's split-product observation there). Write \(a=(1,0)\), which is **not** the language constant.

**Lemma 1.** In \((G(V),a)\), every element is specified within this structure by a \(\Pi_1\) formula. Consequently \(G(V)\) has a \(\Sigma_4\) Scott sentence.

*Proof.* As in Block's quotient-and-cut mechanism [1, Proposition 3.23 and §5], for \((v,z)\) include \(ma<nx\) for all \(m/n<v\) and \(nx<ma\) for all \(v<m/n\), with \(m\in\mathbb Z,\ n>0\). These inequalities, including when \(v\) itself is rational, pin the quotient coordinate to \(v\) by density. Negative coefficients are moved to the opposite side in \(L\). For every \(n\ge2\) and every \(0\le r<n\) unequal to \(z\bmod n\), include \(\forall y\,(x\ne ny+r1)\). Together these determine the integer coordinate, since distinct integers differ modulo some \(n\). The countable conjunction has complexity \(\Pi_1\). No quantifier-free definition of divisibility has been assumed.

For an explicit complexity count, assign one such label to each element of the pointed structure. Require that each label is realized, each is unique, distinct labels are disjoint, and every element has a label. Require also the full addition, order and constant diagrams on the labels. The realization clauses form a countable conjunction of \(\Sigma_2\) sentences; the covering clause is universal over a disjunction of \(\Pi_1\) labels. Both are \(\Pi_3\). The diagram and uniqueness clauses can be written as universal implications with finite conjunctions of labels in the antecedent and quantifier-free conclusions; these are at most \(\Pi_2\). This yields a pointed \(\Pi_3\) Scott sentence: matching the labels gives the unique labelled isomorphism. Existentially quantify the parameter to obtain the assertion. \(\square\)

## 3. Why a finite tuple cannot certify the scale

Recall the orbit characterization of ordinary Scott rank [2; 1, §1.1]: a countable structure has a \(\Pi_{\alpha+1}\) Scott sentence iff all finite-tuple automorphism orbits are parameter-free \(\Sigma_\alpha\)-definable. Only the direction from a Scott sentence to orbit definitions is needed below.

**Lemma 2 (downward transfer).** If \(j:N\to M\) is a first-order elementary embedding, every infinitary \(\Pi_2\) formula true in \(M\) on \(j(\bar u)\) holds in \(N\) on \(\bar u\).

*Proof.* Each infinitary \(\Sigma_1\) formula is a disjunction of finitary existential formulas, and so has the same truth on corresponding tuples. In a \(\Pi_2\) formula, take each universally quantified conjunct and any finite tuple from \(N\); its image supplies a tuple in \(M\). Transfer the resulting \(\Sigma_1\) or quantifier-free matrix back. This proves the claim, without supposing \(j\) elementary for infinitary logic. \(\square\)

**Lemma 3.** Suppose that for every finite \(F\subset V\) there is a real \(s>0\) such that \(sV\subsetneq V\) and \(F\cup\{1\}\subset sV\). Then the orbit of \(a\) in \(G(V)\) is not \(\Sigma_3\)-definable.

*Proof.* The standard copy \(\{0\}\times\mathbb Z\) is preserved by every automorphism since its elements are integer multiples of the distinguished \(1\). An automorphism induces an additive order isomorphism of the quotient \(V\). Every such isomorphism is multiplication by a positive scalar (cf. [1, Proposition 3.23]): its value \(h(1)>0\) fixes the images of all rationals, and comparing an arbitrary real coordinate to rationals forces \(h(v)=h(1)v\).

Write a \(\Sigma_3\) formula true of \(a\) as a disjunction of existentially quantified \(\Pi_{\le2}\) matrices. Fix one true disjunct and a finite witness tuple \(\bar c\). Choose \(s\) for the quotient coordinates of that tuple. The map \(j(v,z)=(sv,z)\) is an order-preserving group embedding fixing both constants. It preserves and reflects all congruences (the residue modulo \(n\) is just \(z\bmod n\)); Presburger quantifier elimination with congruence predicates thus makes \(j\) elementary in \(L\). Alternatively, the weaker transfer needed here follows by applying [1, Lemma 3.12] in both directions. In its image lie \(a\) and every coordinate of \(\bar c\). By Lemma 2 the chosen matrix holds at their preimages, so the original formula holds at \(b=(1/s,0)\). But if \(a\) were automorphic to \(b\), the quotient automorphism would be multiplication by \(1/s\), implying \(sV=V\). This contradicts properness. Unlike a single fixed proper self-copy as in [4], the multiplier here depends on the finite witnesses; no single alternative element is required to realize all such formulas at once. \(\square\)

## 4. A space with fresh simple poles

Fix a positive transcendental real \(\xi\). For an infinite \(I\subseteq\{1,2,\dots\}\), let \(V_I\) consist of the evaluations at \(\xi\) of rational functions
\[
 Q(T)+\sum_{i\in E}\frac{c_i}{T+i},\qquad Q\in\mathbb Q[T],\quad E\subset I\text{ finite},\quad c_i\in\mathbb Q.
\]
Evaluation is injective by transcendence. This is a countable rational vector space containing \(1\); in particular it is not asserted to be a field.

Given a finite family, choose \(n\in I\) absent from all its poles and put \(s=\xi+n>0\). Multiplication by \(T+n\) preserves the space by \((T+n)/(T+i)=1+(n-i)/(T+i)\). Its image is exactly the hyperplane where the coefficient of \(1/(T+n)\) vanishes. Indeed multiplication removes the pole at \(-n\); conversely, dividing any element regular there by \(T+n\) introduces at most the one new simple pole, with the rational function still polynomial plus simple partial fractions. Thus the image contains the prescribed family and \(1\) but omits \(1/(\xi+n)\). In particular \(1/(\xi+n)^2\notin V_I\). Lemmas 1 and 3 give a \(\Sigma_4\) Scott sentence and rule out a \(\Pi_4\) Scott sentence. Every \(d\)-\(\Sigma_3\) sentence and every lower-level sentence can be written as \(\Pi_4\), proving exactness.

Finally, an isomorphism between the groups for \(I\) and \(J\) induces scalar multiplication by \(r>0\) between the quotients. Since \(1\in V_I\), this \(r\) is an evaluated rational function. At all but finitely many of the primes \(T+n\) it is a unit in the corresponding valuation ring. At such \(n\) the minimum order at \(-n\) of a nonzero member of \(V_I\) is \(-1\) for \(n\in I\) and \(0\) otherwise, and multiplying by \(r\) leaves this minimum unchanged. Consequently \(I\triangle J\) is finite. There are continuum many infinite sets modulo finite symmetric difference, proving the stated multiplicity. \(\square\)

## References

1. J. Block, *Measuring the Complexity of Countable Presburger Models*, ZML **72** (2026), 507–531. [doi:10.60866/cam.330](https://doi.org/10.60866/cam.330), [arXiv:2601.21118v3](https://arxiv.org/abs/2601.21118v3) (the §6.1 problem is Question 82 in the published journal edition).
2. A. Montalbán, *A robuster Scott rank*, Proc. Amer. Math. Soc. **143** (2015), 5427–5436.
3. J. F. Knight and V. Saraph, *Scott sentences for certain groups*, Arch. Math. Logic **57** (2018), 453–472, [arXiv:1606.06353](https://arxiv.org/abs/1606.06353).
4. M. Harrison-Trainor and M.-C. Ho, *On optimal Scott sentences of finitely generated algebraic structures*, Proc. Amer. Math. Soc. (2018), [arXiv:1702.06448](https://arxiv.org/abs/1702.06448).
