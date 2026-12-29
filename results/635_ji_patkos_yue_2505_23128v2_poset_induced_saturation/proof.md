# A linear bound for induced saturation by unions of chains

## Abstract

For every fixed disjoint union \(P = C_{i_1} + \cdots + C_{i_m}\) of mutually incomparable chains, we prove that the minimum size of a maximal induced \(P\)-free family in the Boolean lattice \(B_n = (2^{[n]}, \subseteq)\) is \(O_P(n)\). This resolves Conjecture 1.1 of Ji, Patkós, and Yue [1] (numbered Conjecture 1 in the published *Order* version). The construction builds on the framework of \(m-1\) marked prefix chains, height-bounded auxiliary sets, and greedy completion in [1, §2.1], introducing a two-tier auxiliary family capped at height \(k-1\) (for the shortest chain length \(k = i_m\)) together with a single separated \(0/1\) inversion pair in the tail incidence word that supplies two coordinates witnessing all cross-incomparabilities while reserving prefix intervals of arbitrary prescribed lengths up to \(L = i_1\). Words without such a separated inversion have only linearly many possibilities.

For the stronger boundedness question (Conjecture 1.2 of [1], Journal Conjecture 2), we supply explicit finite template certificates for nine unequal-length tuples valid for every \(n \ge 1\). In particular, these tighten the previously known constant bounds of Keszegh, Lemons, Martin, Pálvölgyi, and Patkós [2, Proposition 3.18 and appendix] from \(12\) to \(10\) for \(2C_2+C_1\) and from \(20\) to \(18\) for \(2C_3+C_2\), and establish constant upper bounds of \(34\) for \(2C_3+2C_2\) and \(42\) for \(3C_3+C_1\). We do not establish boundedness for all unequal chain lengths in general.

## 1. The two bounds

Write \(B_n = (2^{[n]}, \subseteq)\). A copy of a finite poset \(P\) in a family \(\mathcal{F} \subseteq B_n\) is *induced*: it is an injection \(\varphi \colon P \to \mathcal{F}\) such that for all \(u, v \in P\), \(u \le_P v\) if and only if \(\varphi(u) \subseteq \varphi(v)\). A family \(\mathcal{F} \subseteq B_n\) is *induced \(P\)-saturated* if it contains no induced copy of \(P\) and adjoining any \(X \in B_n \setminus \mathcal{F}\) creates an induced copy of \(P\). Its minimum possible cardinality is denoted \(\operatorname{sat}^*(n, P)\). Both extrema \(\varnothing\) and \([n]\) of \(B_n\) are permitted in \(\mathcal{F}\). Write \(C_j\) for the \(j\)-element chain and \(+\) for disjoint union of posets with no comparabilities between distinct summands.

Ji, Patkós, and Yue [1] (arXiv Conjectures 1.1 and 1.2; published in *Order* **43** (2026), article 17, as Conjectures 1 and 2) ask whether every fixed disjoint union \(P = C_{i_1} + \cdots + C_{i_m}\) with \(i_1 \ge \cdots \ge i_m \ge 1\) satisfies \(\operatorname{sat}^*(n, P) = O_P(n)\), and more strongly whether \(\operatorname{sat}^*(n, P) = O_P(1)\) whenever \(i_1 > i_m\). Neither statement is an if-and-only-if characterization of boundedness: for instance, \(\operatorname{sat}^*(n, 2C_2)\) grows linearly in \(n\), whereas \(\operatorname{sat}^*(n, 3C_2)\) is bounded [2]. When \(P\) has a unique longest component (\(i_1 > i_2\)), qualitative boundedness \(\operatorname{sat}^*(n, P) = O_P(1)\) already follows from [2, Theorem 3.8]. Moreover, [2, Proposition 3.18 and appendix] already established the explicit constant bounds \(\operatorname{sat}^*(n, 2C_2+C_1) \le 12\) and \(\operatorname{sat}^*(n, 2C_3+C_2) \le 20\). In [1], the authors treat \(2C_k+C_1\) for \(k \ge 2\), prove the linear upper bound when all chain lengths are equal (\(i_1 = \cdots = i_m\)), and give further bounded examples with equal lengths.

**Theorem 1.** For every \(m \ge 1\) and every integer tuple \(i_1 \ge \cdots \ge i_m \ge 1\), there exists a constant \(c = c(i_1, \ldots, i_m)\) such that
\[
\operatorname{sat}^*(n, C_{i_1} + \cdots + C_{i_m}) \le c n \qquad (n \ge 1).
\]

## 2. A pair of separating coordinates

Put \(L = i_1\), \(k = i_m\), \(r = m - 1\), and \(h = \max\{0, k - 3\}\). It suffices to treat \(n \ge r + h + 3\), since for each of the finitely many smaller positive integers \(n\), any maximal induced \(P\)-free family exists by finiteness and has size at most \(2^n\), which can be absorbed into the constant \(c\). For \(n \ge r + h + 3\), set \(d = n - r - h \ge 3\) and partition \([n]\) into three disjoint sets: private markers \(\{s_1, \ldots, s_r\}\), an auxiliary set \(H\) of size \(h\), and a linearly ordered tail \(T = (t_1, \ldots, t_d)\). Write \(U = [n] \setminus H\) and \(T_j = \{t_1, \ldots, t_j\}\) for \(0 \le j \le d\).

For each \(1 \le e \le r\), define the marked prefix chain
\[
D_e = \{\{s_e\} \cup T_j : 0 \le j \le d\}.
\]
Define the auxiliary family \(E\) according to the shortest chain length \(k\):

* If \(k = 1\), let \(E = \varnothing\).
* If \(k = 2\), let \(E = \{\{t\} : t \in T\}\).
* If \(k \ge 3\), take, for all \(t \in T\) and all \(A \subseteq H\), the lower and upper sets
\[
  L(A, t) = A \cup \{t\}, \qquad R(A, t) = A \cup (U \setminus \{t\}).
\]

Set \(F = E \cup \bigcup_{e=1}^{r} D_e\).

**Lemma 2.** *The auxiliary family \(E\) has height at most \(k - 1\) (counting vertices in a chain). Consequently, \(F = E \cup \bigcup_{e=1}^{r} D_e\) is induced \(P\)-free.*

*Proof.* For \(k = 1\), \(E = \varnothing\) has height \(0\). For \(k = 2\), \(E\) consists of distinct singletons, which are pairwise incomparable, so its height is \(1\). Now assume \(k \ge 3\). Assign weight \(|A| + 1\) to each lower set \(L(A, t)\) and weight \(|A| + 2\) to each upper set \(R(A, t)\). Every upper set contains \(d - 1 \ge 2\) tail coordinates, whereas every lower set contains exactly \(1\) tail coordinate; hence no upper set is contained in or equal to any lower set.

Within the lower class, \(L(A, t) \subseteq L(B, u)\) forces \(t = u\) (comparing traces on \(T\)) and \(A \subseteq B\), so strict inclusion strictly increases \(|A|\) and therefore strictly increases the weight. Within the upper class, \(R(A, t) \subseteq R(B, u)\) forces \(U \setminus \{t\} \subseteq U \setminus \{u\}\), hence \(t = u\) and \(A \subseteq B\), so strict inclusion again strictly increases \(|A|\) and the weight. Across classes, \(L(A, t) \subseteq R(B, u)\) forces \(A \subseteq B\) (and \(t \ne u\)), so the weight increases from \(|A| + 1\) to \(|B| + 2 \ge |A| + 2\). Thus the weight strictly increases along every chain in \(E\). Since all weights lie in \(\{1, 2, \ldots, h + 2\}\) and \(h + 2 = k - 1\), the height of \(E\) is at most \(k - 1\).

Now suppose \(F\) contained an induced copy of \(P = C_{i_1} + \cdots + C_{i_m}\). Because every component has at least \(k\) vertices while \(E\) has height at most \(k - 1\), each of the \(m\) components must contain at least one vertex outside \(E\), and therefore in some \(D_e\). If \(m = 1\), then \(r = 0\) and \(F = E\) already has no \(k\)-chain. For \(m \ge 2\), no single chain \(D_e\) can meet two distinct components of \(P\), because all elements of \(D_e\) are pairwise comparable whereas distinct components of an induced copy of \(P\) must be mutually incomparable and vertex-disjoint. By the pigeonhole principle, \(m\) components cannot each meet one of only \(r = m - 1\) chains \(D_e\). Hence \(F\) is induced \(P\)-free. \(\square\)

**Lemma 3.** *Let \(X \in B_n \setminus F\). Suppose there exist indices \(1 \le a < b \le d\) with \(t_a \notin X\), \(t_b \in X\), and \(b - a \ge L\). Then \(F \cup \{X\}\) contains an induced copy of \(P\).*

*Proof.* For each \(1 \le e \le r\), select on \(D_e\) the \(i_e\) consecutive prefixes
\[
\{s_e\} \cup T_a \subsetneq \{s_e\} \cup T_{a+1} \subsetneq \cdots \subsetneq \{s_e\} \cup T_{a+i_e-1}.
\]
Because \(i_e \le L \le b - a\), the highest index satisfies \(a + i_e - 1 \le b - 1\). These \(r\) chains are pairwise cross-incomparable since each element of \(D_e\) contains the private marker \(s_e\) and no other marker \(s_f\) (\(f \ne e\)). Moreover, every selected prefix element contains \(t_a\) and omits \(t_b\).

It remains to construct a \(k\)-element chain inside \((E \cup \{X\})\) every member of which contains \(t_b\) and omits \(t_a\). That single condition guarantees full cross-incomparability with all \(r\) selected prefix chains: every prefix element contains \(t_a\) (so it cannot lie below any element of the \(k\)-chain) and omits \(t_b\) (so it cannot lie above any element of the \(k\)-chain). Note that for \(k \ge 3\), an upper element \(R(B, t_a)\) contains the markers \(s_e\), yet it still omits \(t_a\) while containing \(t_b\), so the two tail bits \((t_a, t_b)\) alone certify both directions of incomparability.

* If \(k = 1\), take the singleton chain \((X)\).
* If \(k = 2\), take \(\{t_b\} \subsetneq X\). Here \(\{t_b\} \in E\), and equality is impossible because \(X \notin F \supseteq E\).
* If \(k \ge 3\), put \(A = X \cap H\). Start at \(L(\varnothing, t_b)\) and insert the elements of \(A\) one by one in any order to reach \(L(A, t_b)\); follow with \(X\); then continue to \(R(A, t_a)\) and insert the elements of \(H \setminus A\) one by one to reach \(R(H, t_a)\). Since \(A \subseteq X\), \(t_b \in X\), \(t_a \notin X\), and \(X \setminus H \subseteq U \setminus \{t_a\}\), we have
\[
  L(A, t_b) = A \cup \{t_b\} \subseteq X \subseteq A \cup (U \setminus \{t_a\}) = R(A, t_a).
\]
  Both inclusions are strict because \(L(A, t_b), R(A, t_a) \in E \subseteq F\) whereas \(X \notin F\). Every vertex in this chain contains \(t_b\) and omits \(t_a\), and the total number of vertices is \((|A| + 1) + 1 + (h - |A| + 1) = h + 3 = k\).

When \(r = 0\) (\(m = 1\)), there are no prefix chains to verify and the constructed \(k\)-chain alone proves the claim. Thus \(F \cup \{X\}\) contains an induced copy of \(P\). \(\square\)

*Proof of Theorem 1.* For any \(X \subseteq [n]\), record the binary indicator word \(w(X) \in \{0, 1\}^d\) of \(X \cap T\) in the order \((t_1, \ldots, t_d)\). Call \(X\) *exceptional* if \(w(X)\) contains no pair \(a < b\) with \(w_a = 0\), \(w_b = 1\), and \(b - a \ge L\). An exceptional word is either the all-ones word \(1^d\), or has a unique first zero at some position \(a \in \{1, \ldots, d\}\), in which case every coordinate before \(a\) is \(1\), every coordinate strictly beyond \(a + L - 1\) is \(0\), and the remaining \(\min(L - 1, d - a)\) coordinates in \(\{a + 1, \ldots, \min(d, a + L - 1)\}\) are arbitrary. Hence the exact number of exceptional words is
\[
1 + \sum_{a=1}^{d} 2^{\min(L - 1, \, d - a)} \le 1 + d \, 2^{L - 1}.
\]
Allowing arbitrary traces on the \(r + h\) coordinates outside \(T\) gives at most \(2^{r+h}(1 + d \, 2^{L-1})\) exceptional sets in \(B_n\). Meanwhile, \(|D_e| = d + 1\) for each \(e\) and \(|E| \le 2^{h+1} d\) (covering \(k = 1, 2\), and \(k \ge 3\)), so
\[
|F| \le r(d + 1) + 2^{h+1} d.
\]
Extend the induced \(P\)-free seed \(F\) greedily to a maximal induced \(P\)-free family \(\mathcal{F}^* \supseteq F\) by repeatedly adding omitted sets that preserve induced \(P\)-freeness. By Lemma 3, any set \(X \notin F\) that is not exceptional already creates an induced copy of \(P\) inside \(F \cup \{X\}\), and therefore also inside \(\mathcal{F}' \cup \{X\}\) for every enlargement \(\mathcal{F}' \supseteq F\). Consequently, every set adjoined during greedy completion must be exceptional, yielding
\[
\operatorname{sat}^*(n, P) \le |\mathcal{F}^*| \le r(d + 1) + 2^{h+1} d + 2^{r+h}(1 + d \, 2^{L-1}) = O_P(n).
\]
This completes the proof of Theorem 1. \(\square\)

### Relation to the equal-length construction of Ji–Patkós–Yue (§2.1)

Our proof deliberately adopts the macro-architecture introduced in [1, §2.1] for equal chain lengths \(m C_k\): a seed built from \(m - 1\) privately marked prefix chains plus an auxiliary family of height at most \(k - 1\), a pigeonhole freeness check forcing every copy to use the marked chains, oppositely directed coordinate witnesses to separate an outsider's component from the marked chains, counting the remaining exceptional subsets, and greedy completion.

What does *not* carry over directly from [1, §2.1] is the interaction between the longest and shortest chain lengths when the tuple is heterogeneous. In [1, §2.1], the auxiliary family combines lower size layers near \([m + k - 3]\) with upper sets constrained by complementary traces, and the outsider analysis splits on \(|X|\) and marker traces, allowing long components of a purported copy to draw many vertices from the auxiliary layers. One cannot simply substitute the longest length \(L\) into the equal-length seed \(\mathcal{F}(m, L)\) and truncate components: for example, for \(m = L = 3\) and any \(n \ge 5\), the equal-length seed \(\mathcal{F}(3, 3)\) of [1, §2.1] already contains an induced copy of \(2C_3 + C_2\), namely
\[
\{1\} \subsetneq \{1, 4\} \subsetneq \{1, 3, 4\}, \qquad
\{2\} \subsetneq \{2, 4\} \subsetneq \{2, 3, 4\}, \qquad
\{3, 5\} \subsetneq [n] \setminus \{1, 2\},
\]
where the first two chains are separated by \(1\) and \(2\), while the third lacks both \(1, 2\) and contains \(5\). Conversely, instantiating the equal-length seed at the shortest length \(k\) does not yield sufficiently long components for \(i_1 > k\). The two new mechanisms introduced here—(i) replacing the size-layered auxiliary sets by the two-tier family \(L(A, t), R(A, t)\) whose height is strictly capped at \(k - 1\) independently of \(L\), and (ii) using a single tail inversion \((t_a, t_b)\) of gap \(b - a \ge L\) to reserve arbitrary prefix lengths \(i_e \le L\) without altering \(E\)—decouple the shortest-chain height cap from the longest-chain prefix demand. The count of short-inversion words is precisely why this method produces a linear bound rather than a constant one.

## 3. Bounded families with repeated longest chains

Fix \(h \ge 1\) distinguished coordinates and let a nonempty block \(B\) represent all remaining \(n - h\) coordinates. A *template* is a subfamily \(S \subseteq B_{h+1}\); for any block size \(b = |B| \ge 1\), its expansion \(S^{(b)} \subseteq B_{h+b}\) replaces the last coordinate of each member of \(S\) by the entire block \(B\) whenever that coordinate is present. Each subset \(X \subseteq [h + b]\) is classified by its trace \(X \cap [h]\) on the distinguished coordinates and by its block state: empty (\(X \cap B = \varnothing\)), full (\(B \subseteq X\)), or split (\(\varnothing \subsetneq X \cap B \subsetneq B\)).

**Lemma 4.** *For a fixed poset \(P\), the expanded template \(S^{(b)}\) is induced \(P\)-saturated for every block size \(b \ge 1\) if and only if \(S^{(2)}\) is induced \(P\)-free and induced \(P\)-saturated.*

*Proof.* Comparisons among members of \(S^{(b)}\) depend solely on inclusion of their traces on \([h]\) and whether their block state is empty or full; hence the induced poset structure of \(S^{(b)}\) is isomorphic to that of \(S^{(2)}\) for every \(b \ge 1\). Given a single omitted set \(X \in B_{h+b} \setminus S^{(b)}\), its comparability in either direction with any \(Y \in S^{(b)}\) depends solely on the trace comparison between \(X \cap [h]\) and \(Y \cap [h]\) together with which of the three block states (empty, split, full) holds for \(X\). All three block states occur at \(b = 2\) (with both singleton block traces equivalent), whereas \(b = 1\) only uses the empty and full states. Thus the entire induced poset \(S^{(b)} \cup \{X\}\) for any \(b \ge 1\) is isomorphic to \(S^{(2)} \cup \{X'\}\) for a canonical outsider \(X' \notin S^{(2)}\). \(\square\)

Conversely, any uniform constant bound \(s\) on \(\operatorname{sat}^*(n, P)\) forces the existence of such a template. For \(n > 2^s\), a saturated family \(\mathcal{F} \subseteq B_n\) of size at most \(s\) has at most \(2^s\) distinct columns in its set-coordinate incidence matrix, so some column is repeated. Retaining two coordinates from a repeated column class as the block \(B\) and one representative from each other distinct column class yields an induced isomorphism on \(\mathcal{F}\), and any omitted set on this reduced cube lifts to an omitted set in \(B_n\) with identical comparisons to \(\mathcal{F}\) (filling unsplit classes uniformly and splitting the two-element block when needed). Thus a uniform bound \(s\) always admits a two-block certificate with at most \(2^s - 1\) distinguished coordinates. This is the identical-coordinate collapse underlying the boundedness dichotomy in [2]; by itself it does not construct bounded templates for arbitrary unequal tuples.

**Theorem 5.** *For each row below and every \(n \ge d = h + 1\), expanding the listed template \(S \subseteq B_d\) produces an induced \(P\)-saturated family of the stated size. These values are valid upper bounds (not claimed to be minimum possible sizes). Qualitative boundedness for the first three rows (which have a unique longest chain) was already known by [2, Theorem 3.8]; the rows for \(2C_2+C_1\) and \(2C_3+C_2\) sharpen the constant bounds \(12\) and \(20\) of [2, Proposition 3.18 and appendix] to \(10\) and \(18\), respectively.*

| Chain lengths | \(d\) | Size | Members of \(S\), in decimal | Prior constant context |
|---|---:|---:|---|---|
| \(2,1\) | 2 | 4 | 0 1 2 3 | Unique longest ([2, Thm. 3.8]) |
| \(3,2\) | 3 | 8 | 0 1 2 3 4 5 6 7 | Unique longest ([2, Thm. 3.8]) |
| \(3,1,1\) | 4 | 10 | 0 2 3 4 6 9 11 12 13 15 | Unique longest ([2, Thm. 3.8]) |
| \(2,2,1\) | 4 | 10 | 0 3 4 5 6 9 10 11 12 15 | Tightens \(12\) in [2, Prop. 3.18] |
| \(3,3,2\) | 5 | 18 | 0 1 4 5 6 7 8 10 12 18 19 21 25 26 27 29 30 31 | Tightens \(20\) in [2, Prop. 3.18 / app.] |
| \(2,2,2,1\) | 5 | 17 | 0 1 2 3 4 5 6 11 13 14 19 21 22 27 29 30 31 | Repeated longest |
| \(2,2,1,1\) | 5 | 13 | 0 4 5 6 8 11 19 20 23 25 26 28 31 | Repeated longest |
| \(3,3,2,2\) | 6 | 34 | 0 1 2 3 4 6 8 9 10 14 15 17 18 21 24 27 30 31 32 33 37 38 41 43 46 47 49 52 54 55 57 61 62 63 | Repeated longest ([1, final discussion]) |
| \(3,3,3,1\) | 6 | 42 | 0 4 6 7 8 10 12 13 14 16 19 20 21 22 23 25 27 28 31 32 35 37 38 40 41 43 44 45 46 49 50 51 52 53 54 55 56 57 58 60 61 63 | Repeated longest ([1, final discussion]) |

For \(n < d\), any maximal induced \(P\)-free family in \(B_n\) has size at most \(2^n \le 2^{d-1}\). Because \(2^4 = 16 \le 18\) and \(2^5 = 32 \le 34 \le 42\), the explicit upper bounds \(\operatorname{sat}^*(n, 2C_3+C_2) \le 18\), \(\operatorname{sat}^*(n, 2C_3+2C_2) \le 34\), and \(\operatorname{sat}^*(n, 3C_3+C_1) \le 42\) hold for *every* \(n \ge 1\).

*Finite verification.* Encode a subset of the \(h\) distinguished coordinates by its binary mask \(z \in \{0, \ldots, q - 1\}\), where \(q = 2^h\). Map each entry \(v \in S\) to \(v\) if \(v < q\), and to \(v + 2q\) if \(v \ge q\); the resulting family \(D = S^{(2)}\) realizes the two-element block on bits \(q\) and \(2q\). The canonical external candidates are \(x = z + gq\) with \(0 \le z < q\) and \(g \in \{0, 1, 3\}\) (empty, split, full), discarding any \(x \in D\).

For any finite family \(Y \subseteq B_{h+2}\), define \(c_1(u, v) = [u = v]\) and
\[
c_{j+1}(u, v) = \sum_{w \in Y : \, w \subsetneq v} c_j(u, w),
\]
counting strict \(j\)-element chains in \(Y\) from \(u\) to \(v\). For a tuple of lengths \(\lambda\) and an order-convex subset \(A \subseteq Y\), define \(\Phi(\varnothing, A) = 1\) and
\[
\Phi((j, \lambda), A) = \sum_{u, v \in A} c_j(u, v) \, \Phi(\lambda, \, A \cap I(u) \cap I(v)),
\qquad I(u) = \{w \in Y : w \parallel u\}.
\]
Starting at \(A = Y\), every set \(I(u)\) is order-convex in \(Y\) (any \(w\) between two elements incomparable to \(u\) must itself be incomparable to \(u\)), and intersections preserve order-convexity. Therefore every strict chain in \(Y\) with endpoints \(u, v \in A\) lies entirely inside \(A\), and an element is incomparable to that whole chain if and only if it lies in \(I(u) \cap I(v)\). By induction on the number of components, \(\Phi(\lambda, Y)\) counts induced copies of \(P\) in \(Y\) with ordered component labels.

The table below gives \(\Phi(\lambda, D)\) together with, for each block state \(g \in \{0, 1, 3\}\), the number of canonical omitted traces and the minimum and maximum of \(\Phi(\lambda, D \cup \{x\})\) over those omitted traces (a dash indicates no omitted trace of that state), along with the total number of actual omitted subsets directly checked at block sizes \(b = 1, 2, 3\):

| Lengths | Internal | Empty | Split | Full | Actual omissions (\(b = 1, 2, 3\)) |
|---|---:|---|---|---|---|
| \(2,1\) | 0 | – | 2:1–1 | – | 0, 4, 12 |
| \(3,2\) | 0 | – | 4:1–2 | – | 0, 8, 24 |
| \(3,1,1\) | 0 | 3:2–4 | 8:2–8 | 3:2–4 | 6, 22, 54 |
| \(2,2,1\) | 0 | 3:8–8 | 8:8–12 | 3:8–8 | 6, 22, 54 |
| \(3,3,2\) | 0 | 7:2–8 | 16:4–16 | 7:2–8 | 14, 46, 110 |
| \(2,2,2,1\) | 0 | 6:24–90 | 16:24–150 | 9:24–120 | 15, 47, 111 |
| \(2,2,1,1\) | 0 | 10:24–108 | 16:8–132 | 9:8–108 | 19, 51, 115 |
| \(3,3,2,2\) | 0 | 14:16–500 | 32:8–900 | 16:4–304 | 30, 94, 222 |
| \(3,3,3,1\) | 0 | 13:1428–16398 | 32:114–25338 | 9:840–12738 | 22, 86, 214 |

For instance, for \(3, 3, 2\) (\(q = 16\)), the split outsider with empty trace is \(x = 16\); adjoining it yields the induced copy \((4, 6, 7)\), \((16, 50, 51)\), \((8, 10)\). Zero internal copies and strictly positive external counts across all 246 canonical omitted types, together with Lemma 4, prove Theorem 5. \(\square\)

**Template coordinate lower bound.** In the \(3, 3, 2\) row, \(h = 4\) distinguished coordinates is minimum possible for this template format. More generally, suppose \(P\) has at least three components and at least two attain the maximum length \(L\). Adjoin the split outsider \(x\) with empty distinguished trace and nonempty proper block trace (at \(b = 2\)). In any induced copy of \(P\) in \(S^{(2)} \cup \{x\}\), every vertex belonging to a component other than \(x\)'s must omit the block (otherwise it contains \(x\)) and must have nonempty distinguished trace (otherwise it is \(\varnothing \subseteq x\)). Deleting \(x\)'s component leaves at least two remaining components, one of length \(L\) since \(L\) is repeated. A strict chain of \(L\) nonempty subsets of \([h]\) requires \(h \ge L\); if \(h = L\), its top element is the entire set \([h]\), which contains every trace of the remaining component, a contradiction. Hence \(h \ge L + 1\). This lower bound constrains the number of distinguished coordinates of a single-block template, not the minimum size of an arbitrary saturated family.

These nine constructions settle specific repeated-longest instances of Conjecture 1.2, including \(3C_3+C_1\) and \(2C_3+2C_2\) highlighted in the closing discussion of [1]. They do not resolve either infinite family or Conjecture 1.2 in general (for example, boundedness for \(2C_5+2C_4\) remains open).

## 4. Independent offline verification

Two independent, self-contained, pure-integer Python 3.9+ standard-library scripts accompany this proof:

1. `verify_ji_poset_induced_saturation_chains.py` — independently checks the linear seed construction, exception counts, and greedy completions across test tuples, verifies all nine templates via the endpoint-chain recurrence \(\Phi\), and kills `36/36` distinct single-line physical mathematical mutations in both `-B -S` and `-B -S -O` modes.
2. `audit_verify_ji_poset_induced_saturation_chains.py` — an independent verifier written without using the endpoint recurrence (enumerating strict chains directly via up-neighbours, cross-checking against a factorial permutation oracle on small families, verifying 16 linear-seed fixtures with 2,097 full directed witness matrices and 26 opposite-order greedy completions, verifying all 246 canonical omitted types plus all 112 / 380 / 916 actual omitted subsets directly at block sizes \(b = 1, 2, 3\)), and killing `39/39` distinct single-line physical mathematical mutations in both `-B -S` and `-B -S -O` modes (combined `75/75` physical mutations killed).

## References

1. S. Ji, B. Patkós, and E. Yue, *Poset saturation of unions of chains*, Order **43** (2026), article 17. [DOI: 10.1007/s11083-026-09731-6](https://doi.org/10.1007/s11083-026-09731-6); [arXiv:2505.23128v2](https://arxiv.org/abs/2505.23128v2).
2. B. Keszegh, N. Lemons, R. R. Martin, D. Pálvölgyi, and B. Patkós, *Induced and non-induced poset saturation problems*, Journal of Combinatorial Theory, Series A **184** (2021), 105497. [DOI: 10.1016/j.jcta.2021.105497](https://doi.org/10.1016/j.jcta.2021.105497); [arXiv:2003.04282](https://arxiv.org/abs/2003.04282).
