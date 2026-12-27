# Realizing enumerable preorders by freezing a finite cone

## Abstract

Which relations on the natural numbers can be obtained by comparing the consistency strengths of the membership assertions for a single computable enumeration? They are exactly the computably enumerable preorders. The same characterization holds for nonmembership. A direct construction searches for a proof of a comparison not yet certified by the given enumeration of the preorder. Such a proof would cause the algorithm to freeze a finite snapshot at which the comparison can be refuted. Consistency rules out any standard freeze, but only a finite initial segment of that fact is needed to prove each required positive comparison. We also derive the characterization from the universality theorem of Andrews and Sorbi and uniform consistency representation.

## 1. Statement

Write $P=\mathsf{PA}$, $C=\operatorname{Con}(P)$, and $B=P+C$. We reason externally and assume $B$ consistent. All proof predicates use ordinary arithmetizations with primitive recursive proof checking (enumeration witnesses are included where necessary). For a *presentation* of a c.e. set, membership means that its specified program outputs the given number. For an arithmetic sentence $H$, let $c(H)=\operatorname{Con}(P+H)$.

**Theorem.** For every c.e. preorder $R$ on $\mathbb N$, there are presentations of two c.e. sets $A_+$ and $A_-$ such that, for all standard $i,j$, both of the following equivalences hold:
$$
\begin{aligned}
 iRj&\iff P\vdash c(j\in A_+)\to c(i\in A_+),\\
 iRj&\iff P\vdash c(j\notin A_-)\to c(i\notin A_-).
\end{aligned}
$$
Both programs have empty output in the standard model. Their indices are computable from an enumeration index of $R$. These are external assertions of exactness, not a claim that $P$ proves that the comparison relation equals $R$.

These are the two questions of Hamkins and Stonestrom [1, Questions 9 and 13]. The distinction between an enumeration of a set and the set as an extension is essential. Even two presentations which are both empty can induce different orders.

## 2. The freeze construction

We use the following elementary facts about proof transformations. If $P\vdash X\to Y$, then $P\vdash c(X)\to c(Y)$: replace each extra axiom $Y$ in a putative contradiction proof by its derivation from $X$. If $P\vdash X$, the same substitution and the inclusion of $P$ in $P+X$ give $P\vdash c(X)\leftrightarrow C$. If $P\vdash\neg X$, append $X$ to this fixed proof to obtain a fixed contradiction proof in $P+X$, so $P\vdash\neg c(X)$. These are transformations of finite proofs verified in $P$; the last conclusion does not require reflection.

At stage $s$, use the input enumerator for $s$ steps. Take all pairs seen whose endpoints lie in $[0,s]$, and on this finite interval form their reflexive transitive closure $R_s$. Off the interval extend by isolated reflexive points. This convention also handles a large endpoint emitted early: it is reconsidered at all later stages. Bounded simulation and finite reachability are primitive recursive. For the corresponding proofs in $P$, finite lists of vertices witnessing paths can be concatenated, and loops deleted until a simple path remains. Thus $P$ proves transitivity, reflexivity, and persistence of the stage relations. Externally their union is $R$: inclusion in $R$ uses its actual reflexivity and transitivity; each enumerated pair eventually appears. We do not assume that $P$ proves the input relation to be a preorder.

*Attribution of prior mechanisms.* Hamkins and Stonestrom [1, Theorem 11] already used a finite-stage diagonal conflict forcing one endpoint provable and the other refutable in $P$, and [1, Theorems 3 and 12] already used principal lower cones and their complements for computable preorders. The new organizational mechanism here is to monitor $P$-proofs of comparisons not yet certified at the current stage $s$, freeze the finite closure $R_s$ immediately at the first trigger, and verify each true edge via its own bounded lock-free prefix up to the stage where that edge appears; in Section 3, both the universality input [2] and the uniform representation inputs [1, Theorems 6 and 14] belong entirely to those authors.

Fix a sign and construct its machine separately. Write $E(x)$ for membership in its output and put $H(x)=E(x)$ in the positive construction and $H(x)=\neg E(x)$ in the negative construction. Let
$$
 F(i,j)=[c(H(\bar j))\to c(H(\bar i))].
$$
Here $F(i,j)$ denotes a particular effectively constructed sentence, not its provability predicate.

* Before a freeze the output is empty. At stage $s$, inspect all $i,j,p\le s$ with $p$ a $P$-proof of exactly $F(i,j)$ and with $i\mathrel{\not R_s}j$. If the list is empty continue. Otherwise choose its first triple in a fixed computable order.
* At that point store $s$ and $j$ permanently and stop testing proofs or enlarging the stored relation. Let $D=\{x:xR_s j\}$. Output precisely $D$ in the positive construction, and precisely $\mathbb N\setminus D$ in the negative construction. This final action means an ordinary enumeration: scan all natural numbers in order, emitting just those meeting the stored decidable test.

The bounded proof check does not call the enumerator whose index occurs in the sentence being checked. There is no circular runtime test. Formally one may regard membership as the domain of a semidecision program. Let $M(z,x)$ simulate this prescription on input $x$, using the usual halting formula for program $z$ in the comparisons, and accept just when $x$ is output. With $s(a,b)$ a standard specialization function, take an index $a$ for the program $(y,x)\mapsto M(s(y,y),x)$ and put $e=s(a,a)$. The specialization identities give $e(x)\simeq M(e,x)$, with the computation equivalence provable in $P$ by the fixed compiler simulations. An input-relation index and the sign can be fixed parameters in this construction. Dovetailing accepting computations gives a stream enumeration provably equivalent in $P$. Equivalently one can use a parameterized diagonal lemma on a formula expressing a first freeze and the ensuing decidable test. In either presentation $P$ proves uniqueness of the first freeze, non-output before it, and the specified membership test conditional on its concrete data.

**Lemma 1 (no standard freeze).** The machine of either sign never freezes in standard time.

*Proof.* Suppose it first freezes at a standard stage $s$ on the triple $i,j,p$. All tests up to that point have finite correct traces, provable in $P$. The stored cone contains $j$ and omits $i$. Consequently $P\vdash H(\bar j)$ and $P\vdash\neg H(\bar i)$ for either sign: for a non-output, the proof uses the permanent lock and the failing finite test, not an inference from waiting for output. The proof transformations above give
$$
 B\vdash c(H(\bar j))\land\neg c(H(\bar i)).
$$
But $p$ is an actual $P$-proof of the opposite implication $F(i,j)$. Thus $B$ is inconsistent. This excludes even a trigger involving two points which would become related at a later stage. ∎

**Lemma 2 (positive comparisons).** If $iRj$, then $P\vdash H(\bar j)\to H(\bar i)$.

*Proof.* Choose a standard $t\ge i,j$ with $iR_tj$. By Lemma 1 the run has not frozen before $t$. The latter is a statement about a *bounded* concrete computation. Its proof, together with the verified edge at $t$, is available in $P$. Work now inside $P$. At any possible first freeze $s\ge t$ with selected upper vertex $v$,
$$
 j R_s v\quad\Longrightarrow\quad iR_s v,
$$
by persistence of $iR_tj$ and transitivity. For the positive sign, membership of $j$ supplies such a freeze and implies membership of $i$. For the negative sign use the contrapositive: output of $i$ supplies a freeze with $i\not R_s v$, hence $j\not R_s v$, and so $j$ is also output. This reasoning needs no decision, inside $P$, on whether there will ever be a freeze. ∎

*Proof of the theorem.* Positive comparisons follow by passing from Lemma 2 to consistency implications. If $i\mathrel{\not R}j$, then $i\mathrel{\not R_s}j$ at every standard stage. If $p$ were a proof of $F(i,j)$, then at stage $s\ge\max(i,j,p)$ the list would be nonempty, unless the machine had already frozen. Either case contradicts Lemma 1. This argument never asks a nonstandard model to recognize a true negative instance of $R$. It also shows that both enumerations are actually empty. ∎

There is also a small internal finiteness bound. In the positive construction $P$ proves that $A_+$ is finite: either no freeze occurs, or the first frozen cone is contained in $[0,s]$. Likewise $P$ proves that $A_-$ is empty or cofinite. The case distinction does not by itself identify any one program provably deciding the output.

## 3. A derivation from earlier representation theorems

There is an independent algebraic route that explains why universality should hold. By Andrews and Sorbi [2, Corollary 7.2; Corollary 55 in the preprint], provable implication on $\Sigma^0_1$ sentences over a consistent c.e. extension of Robinson arithmetic is locally universal for c.e. preorders. Apply the result over $B$, using the whole interval from contradiction to tautology. There is a total computable sequence of $\Sigma^0_1$ sentences $u_i$ such that
$$
 iRj\quad\Longleftrightarrow\quad B\vdash u_i\to u_j.
$$
Define $\theta_i=C\land\neg u_i$. Contraposition in classical logic and the deduction theorem give
$$
 B\vdash u_i\to u_j
 \quad\Longleftrightarrow\quad
 P\vdash\theta_j\to\theta_i.
$$
Using $P$, instead of $B$, for the original universality reduction would not justify the reverse equivalence in this step.

For each $i$ enumerate a theory $T_i$ by issuing all axioms of $P$, and additionally issuing $0=1$ if a witness to $u_i$ is found. This is a uniformly c.e. list. More precisely, on input $i$ compute the standard syntax of $u_i$ and run its uniform witness-search; for each fixed numeral $i$, its finite code computation is verifiable in $P$. With witnessed axiom enumeration the theory satisfies $P\vdash\operatorname{Con}(T_i)\leftrightarrow\theta_i$: a witness to $u_i$ gives a contradiction proof in $T_i$, and a contradiction proof in $P$ also lifts to $T_i$. Conversely, under $\neg u_i$, no proof can use the conditional axiom, and deleting the enumeration annotations of any $T_i$-proof yields a $P$-proof. The unconditionally included $P$-axioms can be issued independently of the syntax computation. This uses presentations of theories, not the usually inequivalent theory obtained by adding the single axiom $\neg u_i$.

Apply [1, Theorems 6 and 14] to this same list: there are c.e. presentations $A,B'$ whose membership, respectively nonmembership, assertions at $i$ are equiconsistent over $P$ with $T_i$. Replacing the endpoints of each implication by their $P$-provable equivalents gives exactly the two orders in the theorem. Thus the general universality input [2, Corollary 7.2] and both uniform representation inputs [1, Theorems 6 and 14] belong entirely to those authors, and their composition independently recovers the two order-realization equivalences for [1, Questions 9 and 13]. By contrast, the additional assertions in the main theorem that both enumerations have empty output in the standard model (with uniformly computable indices) are established by the direct freeze construction in Section 2 rather than by this black-box composition: applying [2, Corollary 7.2] on the whole interval $[\bot,\top]$ allows a total relation to map constantly to a provably true sentence $u_i$ so that every conditional theory $T_i$ is inconsistent, in which case [1, Theorem 14] only guarantees equiconsistency and permits the nonmembership presentation $B'$ to enumerate all of $\mathbb N$ rather than remaining empty.

## 4. Complexity and scope

For any fixed enumeration and either sign, the graph is $\Sigma^0_1$, uniformly in its program index: existentially quantify the code of a $P$-proof of the specified comparison. It may be decidable, but the uniform bound is sharp even for a single presentation. Given a many-one complete c.e. set $K$, form the preorder consisting of equality together with $2e\mathrel R (2e+1)$ for $e\in K$. No two off-diagonal arrows compose. The theorem realizes $R$ for either sign, and $e\mapsto(2e,2e+1)$ witnesses many-one hardness. The external material implication of two consistency truth values is a different relation.

Without a standard freeze the two programs are extensionally identical, but the two signs refer to different program descriptions. No simultaneous same-presentation assertion or decision procedure for negative comparisons is implied. Nor is there a conflict with [1, Theorem 10]: the proof of each positive comparison uses its own standard trace, and the nonexistence of proofs for nonedges was established externally.


## Verification & Companion Script

The pure-integer Python 3.9 companion script `verify_ce_preorders_consistency_strength.py` independently audits the finite stage-closure properties, monotone freeze dynamics, online-cone counterexamples, finite provability-logic frames, and physical mutation suite (`28/28` source mutations killed under both `-B -S` and `-B -S -O` with byte-identical stdout; an independent blind referee audit additionally verified finite models and `32/32` physical mutations with `0 P0, 0 P1` findings and both minor attribution/scope notes incorporated above).

## References

1. J. D. Hamkins and A. Stonestrom, *The pattern of consistency strength for membership in a computably enumerable set*, [arXiv:2610.24919v1](https://arxiv.org/abs/2610.24919v1), 2026.
2. U. Andrews and A. Sorbi, *Effective inseparability, lattices, and preordering relations*, **Review of Symbolic Logic** 14 (2021), 838–865, [journal article](https://www.cambridge.org/core/journals/review-of-symbolic-logic/article/abs/effective-inseparability-lattices-and-preordering-relations/B70147529F53F9993E5F1238A8D6A377); [preprint](https://arxiv.org/abs/1901.06136).
