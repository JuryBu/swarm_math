# A Mixing Subshift Conjugate to a Proper Subshift of Itself

**Abstract.** We construct a radius-one conjugacy between a topologically mixing subshift over an eight-letter alphabet and a proper subshift of itself. Three binary tracks record the endpoints and midpoint of an oriented arithmetic progression; translating the outer tracks in opposite directions shifts the forbidden common differences from the positive integers to the nonnegative integers. This answers Walton's Question 4.24 affirmatively and answers the one-dimensional mixing-surjunctivity question of Ceccherini-Silberstein and Coornaert (2012, Section 6, Question 3) negatively. Intersecting with a per-track bounded-density constraint yields a zero-entropy mixing variant. Passing to lattice-colouring suspensions yields locally derivable, non-locally-isomorphic finite-local-complexity well-separated patterns for identity inflation.

## 1. Context and forbidden configurations

Use the shift convention $(\sigma x)_i = x_{i+1}$. A subshift is a closed, shift-invariant subset of $A^{\mathbb Z}$, where $A$ is finite and discrete; invariance here means equality under the shift. Its language consists of the finite words occurring in its points. We use mixing in the standard sense: for any nonempty language words $u,v$, every sufficiently large integer $g$ is the length of a word $w$ with $uwv$ in the language. In particular the shift is topologically transitive in the forward-time sense. A factor map is a continuous surjection intertwining the shifts, and a conjugacy is an invertible factor map with continuous inverse. A subshift $X$ is *surjunctive* if every injective continuous shift-commuting self-map $X \to X$ is surjective.

**Comparison with adjacent questions and examples.** Question 3 in Section 6 of Ceccherini-Silberstein and Coornaert [2] asks whether every topologically mixing subshift over $\mathbb Z$ is surjunctive; this is distinct from Question 3 in Section 9 of Ceccherini-Silberstein, Coornaert, and Salo [4], which asks for a subshift that is *injunctive* (every surjective endomorphism is injective) but not surjunctive. Classical non-surjunctive examples in Weiss [3, §4, pp. 358–359] either fail forward transitivity in dimension one (the monotone SFT allowing adjacencies $00,01,11,12,22$) or use dimension two ($\mathbb Z^2$) for mixing, whereas one-dimensional mixing SFTs and mixing sofic shifts are known to be surjunctive [3, Theorem 4.1; 5, Corollary 1.3]. Likewise, Zixuan He's six-symbol subshift (`doi:10.5281/zenodo.25029141`, version `.25029142`, December 2026) addresses the 2026 injunctive/non-surjunctive question via at most one left and one right marker globally, so its marker pairs cannot recur and the shift is neither mixing nor transitive. Conversely, as noted in Section 4 below, the mixing subshift constructed here admits an explicit surjective non-injective endomorphism and is therefore not injunctive.

**Theorem.** There are mixing subshifts $Y \subsetneq X \subseteq (\{0,1\}^3)^{\mathbb Z}$ and a radius-one sliding-block conjugacy $Y \to X$. One may additionally require both spaces to have zero topological entropy.

Write $x_i = (L_i, C_i, R_i)$, and put
\[
 D(x) = \{d \in \mathbb Z : \exists i \in \mathbb Z,\quad L_{i-d} = C_i = R_{i+d} = 1\}.
\]
Negative differences are allowed in this definition. For $b \in \mathbb Z$ let $X_b = \{x : D(x) \cap [b,\infty) = \varnothing\}$. Set $X = X_1$ and $Y = X_0$. Each forbidden event has a finite witness; hence these sets are closed. Translating all coordinates preserves the set of differences, so they are shift-invariant. The point equal to $(1,1,1)$ at the origin and zero elsewhere has $D = \{0\}$. Its central letter belongs to the language of $X$, but not to that of $Y$.

**Two-cluster lemma.** Any two words $u,v$ from the language of $X_b$, for $b \in \{0,1\}$, can be joined by a string of $g$ zero letters for every $g \ge \max(|u|,|v|)$.

*Proof.* Erasing any set of ones cannot introduce an occurrence of a forbidden triple. Thus one may place each word in its own interval with zero outside, and the resulting points are legal. Place the two intervals in increasing order with $g$ intervening zero sites and leave the exterior zero. A forbidden triple with positive difference crossing between the intervals has one of its two adjacent pairs in a single interval: the three sites are strictly ordered, and its midpoint cannot lie in the zero gap. Its common difference is therefore at most $\max(|u|-1,|v|-1)$. The other adjacent pair, which crosses the gap, has distance at least $g+1$, a contradiction. For $b=0$ a difference-zero event is contained in one site, hence within one interval. This proves the lemma and gives topological mixing for *both* spaces. $\square$

## 2. The conjugacy

On the entire three-track shift put
\[
 (Tx)_i = (L_{i-1}, C_i, R_{i+1}),\qquad (Fy)_i = (L^y_{i+1}, C^y_i, R^y_{i-1}).
\]
These local rules commute with $\sigma$, are continuous in the product topology, and are inverse to each other. Testing a difference $d$ in $Tx$ tests precisely the difference $d+1$ at the same midpoint in $x$. Consequently
\[
 D(Tx) = D(x) - 1,\qquad T(X_b) = X_{b-1}.
\]
In particular $T(X) = Y$, and $f = F|_Y$ maps $Y$ onto $X$. The equality holds on complete bi-infinite configurations, without recurrence or boundary assumptions. In particular the zero point is fixed.

Here is also a finite-word formulation. Place any legal $X$-word $u$ on $[0,m-1]$, extending by zeros to $x \in X$. Then $v = (Tx)_{[-1,m]}$ belongs to the language of $Y$ and the inner $m$ outputs of $F$ on $v$ equal $u$. For any target $x^* \in X$, the closed subsets of $Y$ on which $F(y)$ agrees with $x^*$ on $[-n,n]$ are nonempty by these lifts (shifted to the required positions). They are nested, hence have nonempty intersection by compactness. Conversely every $y \in Y$ gives $D(Fy) = D(y) + 1$, disjoint from the positive integers, so no limit point produces an extraneous image.

Thus $T|_X : X \to X$ is an injective nonsurjective endomorphism, so $X$ is not surjunctive. In particular, topological mixing cannot replace strong irreducibility in general surjunctivity results for one-dimensional subshifts.

## 3. Entropy, bounded-density restriction, and two obstructions

The unrestricted example has positive entropy: fixing $C \equiv 0$ leaves both outside tracks free, so $h(X) \ge \log 4$. Entropies of $X$ and $Y$ agree by conjugacy. Both shifts are nonminimal, since they contain the fixed zero point as well as nonzero points. They are not sofic. Indeed let $\ell, c, r$ denote the letters with just their indicated track equal to $1$, and $o = (0,0,0)$. For $k,m \ge 1$, the word
\[
 (\ell o^{k-1} c)(o^{m-1} r)
\]
is forbidden exactly when $k = m$: if $k \ne m$ the zero extension has no triple at all. Thus the left factors indexed by $k$ have pairwise different sets of possible finite continuations, whereas a finite labelled graph yields only finitely many follower sets. This proves nonsoficity directly for either threshold.

For the zero-entropy assertion we intersect with a per-track bounded-density shift in the sense of Stanley [6] (compare Kwietniak [7] for mixing constructions combining sublinear window bounds with arbitrarily long zero spacers; note that García-Ramos, Pavlov, and Reyes [8, Lemma 4.4 and Corollary 4.5] prove surjunctivity for entropy-minimal shifts and positive-entropy bounded-density shifts). Impose, **on each track separately**, the closed shift-invariant condition that every interval of $n \ge 1$ sites has at most $\lfloor \sqrt{n} \rfloor$ ones. Write $H$ for the resulting subshift. The novelty here is not the bounded-density spacer device itself, but that the three independent track shifts preserve $H$ in both directions, so restricting the conjugacy preserves the directed-defect proper self-embedding exactly: $T(X \cap H) = Y \cap H \subsetneq X \cap H$. The one-site witness $(1,1,1)$ and the follower witnesses above all survive. In the two-cluster proof choose $g \ge (|u| + |v|)^2$. Any interval meeting both clusters has at least $g + 2$ sites, yet contains at most $|u| + |v| \le \lfloor \sqrt{g+2} \rfloor$ ones on each track; intervals meeting at most one cluster were already legal by zero extension. This proves mixing for $X \cap H$ and $Y \cap H$. For $n \ge 2$ the number of length-$n$ words is bounded by
\[
 \left(\sum_{k=0}^{\lfloor \sqrt{n} \rfloor} \binom{n}{k}\right)^3 \le \bigl((1 + \lfloor \sqrt{n} \rfloor) n^{\lfloor \sqrt{n} \rfloor}\bigr)^3,
\]
whose logarithm divided by $n$ tends to zero. This completes the proof of the theorem.

Two elementary distinctions about the question are useful. First, a one-block factor in a common alphabet presentation cannot work: writing $B_Z$ for the occurring letters, a symbol map $B_Y \to B_X$ would be onto with $B_Y \subseteq B_X$, hence a permutation of their common finite alphabet. If its letterwise extension is $\pi$, then $Y \subseteq \pi Y = X$; iterating this inclusion around a permutation period forces equality. Second, a subshift with only finitely many subsystems cannot work even if the factor need not be invertible: if $f : Y \to X$ is onto with $Y \subsetneq X$, setting $A_0 = X$, $A_1 = Y$, and $A_{j+1} = f^{-1}(A_j) \subseteq Y$ forms an infinite strictly decreasing chain of nonempty subshifts, since preimages under a surjection preserve strict inclusion.

## 4. Identity inflation and full-hull retraction

For $z \in A^{\mathbb Z}$ take the pattern $P_z : \mathbb R \to A \cup \{\bot\}$ which has value $z_i$ at $i \in \mathbb Z$ and value $\bot$ elsewhere; $\bot$ is distinct even from the zero letter $o$. This is the lattice-colouring suspension described in [1, §5 / line 1823]. Equivalently, label consecutive unit tiles and retain their boundaries. Following Walton's separate notation [1, Definitions 2.5 and 2.11], write $P' \xrightarrow{\mathrm{LI}} P$ to mean that every finite patch of $P'$ occurs in $P$ (inclusion of patch languages), and $P' \xrightarrow{\mathrm{LD}} P$ to mean that $P$ is locally derivable *from* $P'$.

Choose a point $x \in X$ with dense forward orbit and let $y = Tx \in Y$. Existence follows directly from mixing: for a countable cylinder basis, each union of nonnegative shift preimages is open dense, so Baire's theorem supplies such an $x$, and conjugacy gives forward orbit density for $y$ in $Y$. Put $P = P_x$ and $P' = P_y$. For any compact shape $U \subset \mathbb R$, choose an integer $N > 1 + \sup_{u \in U} |u|$; a $U$-patch centered at $j + \theta$ ($j \in \mathbb Z$, $0 \le \theta < 1$) is determined by $\theta$ and the lattice labels on $j + [-N,N]$. Picking one occurrence $j_w$ of each of the finitely many legal $(2N+1)$-blocks yields the compact set $\bigcup_w [j_w, j_w+1]$ containing a representative center for every $U$-patch, verifying Walton's bounded-representative finite local complexity [1, Definition 2.23]. The patterns are also well-separated [1, Definition 3.27]: the compact window $V = [-2,2]$ always sees at least one lattice site (hence determines the center's phase modulo $1$). Centers of distinct phases remain distinct under sufficiently small independent perturbations; centers of equal phase with distinct central values must both be lattice sites with different labels, so after independent perturbations of size $< 1/4$, equal phases force equal perturbations and the differing labels remain visible inside $V$.

The radius-one rule $F$ reads the neighbouring labels at any lattice site and returns $\bot$ off the lattice, hence $P' \xrightarrow{\mathrm{LD}} P$. Every finite word of $y$ occurs in $x$, so matching the covering block and phase gives $P' \xrightarrow{\mathrm{LI}} P$. The reverse inclusion fails already at a lattice site carrying $(1,1,1)$, which occurs in $P$ and nowhere in $P'$. Thus
\[
 P' \xrightarrow{\mathrm{LD}} P,\qquad P' \xrightarrow{\mathrm{LI}} P,\qquad P \not\xrightarrow{\mathrm{LI}} P'.
\]
With $L = \mathrm{id}$, this gives an FLC, well-separated predecessor pair [1, Definition 4.20] disproving the local-isomorphism conclusion in the **converse** of [1, Theorem 4.23] when expansivity of the linear map $L$ is dropped (without affecting Theorem 4.23 under its stated hypotheses).

**Full-hull strengthening and non-injunctivity.** Let $r : X \to Y$ be the one-block retraction replacing every letter $(1,1,1)$ by $(0,0,0)$ and fixing all other letters; erasure preserves $X$-legality (and $H$), kills difference $0$, and acts as the identity on $Y$. Then $S = F \circ r : X \to X$ is a radius-one surjective endomorphism with $S \circ T = \mathrm{id}_X$ and $S(y) = x$; it sends both the zero point and the isolated $(1,1,1)$ point to the zero point, showing that neither $X$ nor $X \cap H$ is injunctive. On the suspension hull $\Omega_P$ (the translates of lattice colourings from $X$), $S$ induces a phase-equivariant local derivation defined on the *entire* hull sending $P'$ to $P$, thereby also providing a counterexample to the forward local-isomorphism implication of [1, Theorem 4.23] with a prescribed whole-hull map once linear expansivity is removed.

## References

[1] J. J. Walton, *Recognisability for generalised hierarchical pattern spaces of finite local complexity*, [arXiv:2509.21001v2](https://arxiv.org/abs/2509.21001v2), Definitions 2.5, 2.11, 2.23, 3.27, 4.20, Theorem 4.23, and Question 4.24 (Question 6.47 in v1).

[2] T. Ceccherini-Silberstein and M. Coornaert, *On the density of periodic configurations in strongly irreducible subshifts*, Nonlinearity **25** (2012), 2119–2131, Section 6, Question 3. [arXiv:1110.4921](https://arxiv.org/abs/1110.4921).

[3] B. Weiss, *Sofic groups and dynamical systems*, Sankhyā Ser. A **62** (2000), 350–359, §4, Theorem 4.1 and pp. 358–359.

[4] T. Ceccherini-Silberstein, M. Coornaert, and V. Salo, *On surjunctive and injunctive subshifts of finite type*, [arXiv:2606.17757v2](https://arxiv.org/abs/2606.17757v2), Theorem 1.1 and Section 9, Question 3.

[5] T. Ceccherini-Silberstein and M. Coornaert, *On the surjunctivity of Artin's braid groups / Myhill property for sofic shifts*, [arXiv:1004.2422](https://arxiv.org/abs/1004.2422), Corollary 1.3.

[6] B. Stanley, *Bounded density shifts*, Ergodic Theory Dynam. Systems **33** (2013), 1891–1928. [DOI](https://doi.org/10.1017/etds.2013.38).

[7] D. Kwietniak, comment on *Topologically mixing subshifts without ergodic measures*, MathOverflow question 26810. [Link](https://mathoverflow.net/questions/26810/topologically-mixing-subshifts-without-ergodic-measures/27458#comment467835_27458).

[8] F. García-Ramos, R. Pavlov, and C. Reyes, *On the surjunctivity of symbolic dynamical systems*, Ergodic Theory Dynam. Systems (2024), Lemma 4.4 and Corollary 4.5. [DOI](https://doi.org/10.1017/etds.2024.6).
