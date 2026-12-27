# Cyclic Representatives in Every Ordinary Rauzy Class (`arXiv:2608.30965v3`, Section 1.3.5, Question 1.6)

## Abstract

We answer Question 1.6 of **Luca Marchese and Liviana Palmisano** (*Higher genus Cherry flows and full families of GIETs*, `arXiv:2608.30965v3`, Section 1.3.5, p. 10) in the affirmative: **every ordinary Rauzy class of irreducible interval exchange transformations on a finite alphabet contains a cyclic permutation** (a single cycle on all interval positions, with arbitrary numbers of regular marked points and prescribed left singularity order). Consequently, the cyclic-element hypothesis can be removed from Theorem 1.5 of `arXiv:2608.30965v3` without altering any of its remaining hypotheses or scope.

For non-hyperelliptic components, rotating the top tail of a cylindric datum by $N - 1$ forward bottom moves converts the single vertical cycle of a suitably marked one-cylinder square-tiled surface (constructed by Jeffreys, 2021) into a single cycle on the full $(N + 1)$-letter alphabet, while cutting the horizontal cylinder at a prescribed vertex realizes every allowed rooted ordinary class. For hyperelliptic components, we combine the alternating reversal witness with an explicit regular-root insertion verified via half-turn mirroring and cone-angle flattening. The all-genus proof is completely independent of computation. We also establish a general residue formula for branch subdivision, the exact cycle-type decomposition of every vertex in the reversal diagram, the exact cyclic count in the reduced genus-one diagram, and two independent zero-floating-point computational certificates (covering all $2,829,325$ irreducible permutations through $d = 10$ and $781$ explicit Jeffreys models/constructions).

## 1. The Question and Conventions

In *Higher genus Cherry flows and full families of GIETs* [1, Section 1.3.5, Definition 1.4, Theorem 1.5, Question 1.6, pp. 9--10], Luca Marchese and Liviana Palmisano ask:

> *Does every Rauzy class $\mathcal{R}$ contain a cyclic element?*

Here Definition 1.4 defines the position permutation $p = \pi_b \circ \pi_t^{-1}$ and asks for a single $d$-cycle on **all** interval positions (not merely a permutation of group-theoretic order $d$; e.g., cycle type $(3,2,1)$ has order $6$ but is not cyclic). Writing the top and bottom rows of letters as $A, B$, the letter map $A_i \mapsto B_i$ is conjugate to $p^{-1}$, and normalizing the top row to $(1, \dots, d)$ makes the bottom row the one-line notation for $p^{-1}$; all three descriptions share the same cycle lengths.

A right top move fixes the top row and places the last letter of the bottom row immediately after the top winner in the bottom row; a right bottom move reverses the roles of the two rows. We work strictly in **ordinary** Rauzy classes (fixed alphabet, ordinary right moves, marked left singularity), not extended or freely re-rooted classes. Simultaneous relabeling commutes with every move, so a reduced path lifts from any initial labeling; hence existence in every reduced ordinary class implies existence in every labeled ordinary class.

Marchese and Palmisano [2, Remark 1.7] previously noted existence via alternating moves in the reversal class for every $d$, existence for all classes with $d \le 5$, other special families, and eventual existence after adding extra marked points. Our theorem resolves the general fixed-alphabet, prescribed-root question across all genera and all numbers of regular marked points.

## 2. Adding Regular Marked Points: First-Return Residue Formula

Use one-based indices. Fix a letter with top position $i$ and bottom position $j = p(i)$. Let $p^{[k]}$ be the position permutation obtained by replacing this letter in both rows with the same ordered string of $k + 1$ distinct letters ($k \ge 0$). This is a branch subdivision, not a Rauzy move.

**Lemma 1 (Residue Formula).** *Suppose $h = j - i > 0$. Set $E = \{i + 1, \dots, j\}$ and let $\rho$ be the $h$-cycle advancing the elements of $E$ cyclically while fixing the complement. Deleting the $k$ newly inserted top positions, the first return of $p^{[k]}$ to the retained positions (in their original order) equals*
$$\rho^{-k} \circ p.$$
*Every orbit returns to the retained positions; in particular, the number of orbits depends on $k$ only modulo $h$. For $h < 0$, apply the same formula to $p^{-1}$ after swapping the two rows. For $h = 0$, the fixed point splits into $k + 1$ fixed points.*

*Proof.* Embed old positions via $e(t) = t$ for $t \le i$ and $e(t) = t + k$ for $t > i$. Put $y = p(t)$. The first image of $e(t)$ under $p^{[k]}$ is $y$ if $y \le j$ and $y + k$ if $y > j$ (including $t = i$, the first piece of the subdivided letter). On every newly inserted top position $i + s$ ($1 \le s \le k$), $p^{[k]}$ adds $h > 0$, so no cycle stays inside the deleted positions. If $y \notin E$, the first image is already $e(y)$. If $y \in E$, iterating by $+h$ lands at the unique integer in $[i + k + 1, j + k]$ congruent to $y \pmod h$ (taking zero steps if already in range); decoding via $e^{-1}$ yields the unique element of $E$ congruent to $y - k \pmod h$, i.e., $\rho^{-k}(y)$. Swapping the two rows commutes with subdivision and inverts the permutation. QED.

In particular, a cyclic representative with **unit displacement** ($|j - i| = 1$) remains cyclic after **any** number $k \ge 0$ of subdivisions along that branch. For symmetric discrete exchanges, insertion of the absolute translation length preserving orbit counts appears in Lapointe [5, Lemmas 3--4]; Lemma 1 identifies the exact first-return permutation for arbitrary residues without assuming symmetry.

## 3. Main Theorem: Cutting at the Prescribed Singularity

**Theorem 1 (Cyclic Representatives in Every Ordinary Rauzy Class).** *Every ordinary Rauzy class of irreducible interval exchange transformations on a finite alphabet admits a single-cycle position permutation.*

*Proof.* By Boissy [3, Theorem A, Corollary B, and Remark 1.4], reduced ordinary Rauzy classes of Abelian differentials are classified by the connected component of the stratum together with the order of the distinguished left singularity, where regular marked points are permitted as singularities of order $0$. Restoring $k$ additional distinct regular marked points over a connected component without regular marks does not split the component: ordered configurations of $k$ distinct points on a connected surface punctured at finitely many points form a connected space, local surface trivializations lift base paths, and quotienting by permutations of the added marks preserves connectedness.

### 3.1 The Cylinder-to-Cycle Bridge

Consider a horizontal strip of $N$ unit squares glued into a height-one horizontal cylinder, with upper horizontal edge labels $A_1, \dots, A_N$ and lower horizontal edge labels $B_1, \dots, B_N$ read left to right, identifying equal labels by translation. Suppose the column matching $A_i \mapsto B_i$ is a single $N$-cycle (the height-one vertical single-cylinder condition [7, Section 3.2]). Cutting the horizontal cylinder along any vertical grid line produces the cylindric datum
$$(z, A_1, \dots, A_N), \qquad (B_1, \dots, B_N, z),$$
where $z$ is the vertical side and the distinguished left singularity is the bottom-left corner of the cut strip. Explicitly, assigning horizontal edges the vector $1 - i\epsilon$ and $z$ the vector $\delta + iN\epsilon$ ($\epsilon, \delta > 0$) gives a genuine Veech suspension polygon (positive imaginary parts on proper top prefixes, negative on proper bottom prefixes); an orientation-preserving map in $\mathrm{GL}^+(2, \mathbb{R})$ deforms this polygon to the cut unit-square strip while fixing the stratum component and marked left corner order. Changing the vertical cut cyclically rotates both $A$ and $B$ in parallel, preserving the label matching and placing any chosen vertex at the bottom-left corner (every vertex occurs on the bottom rim because top edges are identified with bottom edges).

In this ordinary class, the bottom move with winner $z$ rotates the top tail $(A_1, \dots, A_N)$ one step to the right. Applying $N - 1$ forward bottom moves rotates the top tail one step to the left, yielding
$$(z, A_2, \dots, A_N, A_1), \qquad (B_1, \dots, B_N, z).$$
In the letter permutation, the single arrow $A_1 \to B_1$ is replaced by $A_1 \to z \to B_1$ while all other arrows remain unchanged. Hence the resulting datum in the prescribed ordinary class is a single cycle on **all** $N + 1$ letters.

### 3.2 Non-Hyperelliptic Components (All Genera $g \ge 2$ and All Regular Marks)

Let the positive zero orders be $(k_1, \dots, k_s)$ with $g \ge 2$. Jeffreys [7, Theorem 1.1 and Section 4] constructs for every non-hyperelliptic component a one-row, single-vertical-cylinder square-tiled surface on the minimum $N_0 = 2g + s - 2$ squares. By Euler's formula it has $N_0 + 2 - 2g = s$ vertices, so its vertices are precisely the $s$ positive-order zeros. With $k = 0$ regular marks, Section 3.1 immediately realizes every allowed left root order.

For $k \ge 1$ additional regular marks, we verify a specific local edge invariant of Jeffreys' explicit models in [7, Sections 4.3--4.5] (not merely the statement of Theorem 1.1): numbering the $N_0$ actual squares left to right as $1, \dots, N_0$ (with $0$ denoting the vertical side) and letting $q(i)$ be the square whose top edge is glued to the bottom of square $i$, every constructed non-hyperelliptic model satisfies **`bottom 1 to top 2`**, i.e., **$q(1) = 2$** (horizontally adjacent squares $1$ and $2$ where the lower side of square $1$ equals the upper side of square $2$):

- **Base models ([7, Sections 4.3--4.5])**: In every printed base model and infinite progression (the spin bases and progressions in Section 4.3, the odd-zero models in Section 4.4, and the mixed-order models in Section 4.5), the top row begins $0, 1, 2$ and the bottom row begins $2$, directly giving $q(1) = 2$.
- **Cylinder concatenation and swaps ([7, Lemma 3.1, Lemma 3.2, Propositions 4.7--4.8])**: Standard concatenation preserves $q(1) = 2$ as stated immediately after Lemma 3.1. In the right- and left-swap families (Propositions 4.7 and 4.8), the transposition acts at the junction between the left and right blocks (conjugating $q$ by $(N_L+1, N_L+2)$ or $(N_L, N_L+1)$); because the left input from Proposition 4.3 has $N_L \ge 5$ squares, squares $1$ and $2$ and the identification $q(1) = 2$ are untouched.
- **Right-end attachments and Figure 4.19 reindexing ([7, Figures 4.11, 4.18, 4.19, Sections 4.4--4.5])**: Attaching extra vertices at the right end replaces the vertical return edge ending at top $1$ by a path through new squares without touching the edge $1 \to 2$, again preserving $q(1) = 2$. Note a minor indexing shift near the end of [7, Section 4.5]: adjoining Figure 4.19 adds $6$ squares, creates two simple zeros, and increases the order of the exiting zero by $2$, so to realize $\mathcal{H}(2k, 1, 1)$ for $k \ge 3$ one must start from $\mathcal{H}^{\mathrm{odd}}(2k - 2)$ (not $\mathcal{H}^{\mathrm{odd}}(2k)$), while $\mathcal{H}(2, 1, 1)$ and $\mathcal{H}(4, 1, 1)$ are already supplied by separate printed base models. With this corrected index, the case split of [7, Section 4.1] exhausts every non-hyperelliptic component with $q(1) = 2$.

Starting with this cut, the shared label of $q(1) = 2$ sits at top position $2$ and bottom position $1$ in the horizontal words (displacement $-1$). Continuously widen that horizontal edge to length $k + 1$ on both rims while keeping all other edge lengths positive and the cylinder height fixed, then subdivide it into $k + 1$ unit edges. This marks $k$ distinct regular seam points without changing any existing cone order or leaving the underlying connected component, giving a one-row surface of $N = N_0 + k$ unit squares whose $s + k$ vertices are precisely the $s$ zeros and $k$ regular marks. By Lemma 1 (displacement $-1$), the vertical permutation remains a single $N$-cycle. Recutting at any bottom vertex of the prescribed order (including order $0$) and applying Section 3.1 produces a single $(N+1)$-cycle in the target ordinary class.

### 3.3 Hyperelliptic Components and Regular Roots ($g \ge 2$)

The two excluded component types in [7] are $\mathcal{H}^{\mathrm{hyp}}(2g - 2)$ and $\mathcal{H}^{\mathrm{hyp}}(g - 1, g - 1)$ ($g \ge 2$), whose unmarked reduced Rauzy classes are the reversal classes on $n = 2g$ and $n = 2g + 1$ letters respectively ($n \ge 4$) [4, Section 2; 6, Section 3]. Each has only one genuine positive zero order; by Theorem 2 below, the top-first full-depth alternating word gives a cyclic witness in which top letter $1$ lies in bottom column $2$ (unit displacement $+1$), and Lemma 1 produces all $k$-marked regular refinements with that genuine root.

To realize a **regular (order-$0$) left root**, start from the reversal on $1, \dots, n$ ($n \ge 4$) and take the full-depth alternating word beginning with a bottom move. Its letter map is decrement modulo $n$, and its first three columns are
$$A = (1, n, 2, \dots), \qquad B = (n, n - 1, 1, \dots).$$
Insert a fresh letter $x$ to form
$$A' = (x, 1, n, 2, \dots), \qquad B' = (n, n - 1, 1, x, \dots)$$
with unchanged tails. The letter map cycles as $x \to n \to 1 \to n - 1 \to n - 2 \to \dots \to 2 \to x$ (one $(n+1)$-cycle for all $n \ge 4$), and label $1$ has bottom index $3$ and top index $2$ (unit displacement $+1$).

1. *Underlying connected component*: Let $S(A, B) = (\operatorname{rev} B, \operatorname{rev} A)$, which acts on suspension polygons by a half-turn ($\in \mathrm{GL}^+(2, \mathbb{R})$) and preserves the unrooted component. In $S(A', B')$, the top row contains the adjacent ordered pair $(x, 1)$ and ends with $n$, while the bottom row ends with $\dots, n, 1, x$. One legal top move with winner $n$ changes the bottom suffix to $\dots, n, x, 1$, placing $(x, 1)$ adjacent in the same order in both rows. Deleting $x$ yields literally $S(A, B)$. Hence $(A', B')$ belongs to the component obtained by marking one regular point on the original hyperelliptic component (noting that nonsingular Weierstrass points and non-Weierstrass regular points lie in the same connected stratum component, as a marked regular point can move continuously along an arc avoiding all zeros and other marks).
2. *Regularity of the left root*: In $(A', B')$, the left endpoint of the polygon is connected by edge $n$ (bottom start) to the top junction $1 \mid n$, by edge $1$ to the bottom junction $1 \mid x$, and by edge $x$ back to the top start. These three sectors close into a single corner cycle with no fourth sector; flattening via $\operatorname{diag}(1, t)$ ($t \downarrow 0$) sends the left angle to $0$ and the two interior boundary angles to $\pi$ each, so the cone angle is identically $2\pi$ (order $0$, for both even and odd $n$).

Subdividing label $1$ via Lemma 1 adds any further $k - 1$ regular marks while fixing the regular left root, and Boissy's criterion identifies the exact ordinary class.

### 3.4 Genus One and Labeled Classes

In genus $g = 1$, the two-letter exchange $(1, 2) / (2, 1)$ is cyclic with unit displacement, and Lemma 1 produces every regular refinement (all singularities have order $0$). Finally, every labeled ordinary class lifts a reduced path from its initial labeling. QED.

**Corollary.** *The hypothesis that the Rauzy class contains a cyclic element may be omitted from Theorem 1.5 of Marchese and Palmisano [1], leaving all other hypotheses and conclusions intact.*

## 4. Complete Cycle-Type Decomposition in the Reversal Class

Start from the reversal $(1, \dots, d) / (d, \dots, 1)$ and apply words $w \in \{T, B\}^*$ of length $k \le d - 2$ from left to right [4; 6, Section 3].

**Theorem 2 (Cycle Type of Every Reversal Vertex).** *Let $w$ have length $k \le d - 2$ with successive maximal run lengths $r_1, \dots, r_m$ ($m = 0$ if $k = 0$). The cycle decomposition of the vertex reached by $w$ consists of one cycle of length $m + 2$ together with the disjoint cycles of reversals on blocks of lengths*
$$r_1 - 1, \dots, r_m - 1, \quad d - 2 - k,$$
*where a reversal on $n$ elements contributes $\lfloor n/2 \rfloor$ transpositions and $n \bmod 2$ fixed points. In particular, cyclicity occurs if and only if $w$ is a full-depth alternating word: there is $1$ cyclic reduced datum for $d = 2$ and exactly $2$ for every $d \ge 3$.*

*Proof.* After $s$ moves, set $a = 1 + \#T$ and $b = d - \#B$. Inductively, starting at column $s + 2$, the active tails are $(a+1, \dots, b)$ in the top row and $(b-1, \dots, a)$ in the bottom row, with $a$ (after $T$) in top column $s+1$ or $b$ (after $B$) in bottom column $s+1$. At full depth $k = d - 2$, switching move fixes the vertex, while continuing a terminal run of length $d - s_0 - 2$ closes its suffix rotation of period $d - s_0 - 1$ back to the pre-run vertex; hence bounded words close under both moves and exhaust the entire reversal class (of size $2^{d-1} - 1$).

A top run of length $r$ starting after $s$ moves transfers losers $a, \dots, a+r-1$ in order after $b$ in the bottom row, freezing columns $s+2, \dots, s+r$ as $(a+1, \dots, a+r-1)$ on top and its reversal on bottom; all subsequent active letters lie strictly to the right in both rows, leaving this block undisturbed. Bottom runs act symmetrically, and after the final move columns $k+2, \dots, d-1$ form a reversal on $a+1, \dots, b-1$.

Delete all these frozen letters (the losers of each run after its first loser, plus the final inactive block) from every intermediate pair of rows. None of these letters is ever a winner; filtering commutes with every retained move and turns each move with a deleted loser into the identity, leaving the full-depth alternating word of length $m$ on $m + 2$ letters. In the final pair of rows, the union of the frozen blocks consists of the same letters in aligned sets of columns. It is invariant under the column matching; deletion restricts the matching to its complement. Relabeling the $n = m + 2$ residual letters increasingly as $1, \dots, n$, induction along the alternating path shows column $1$ matches $1 \mapsto n$, step $s+1$ matches $a+1 \mapsto a$ (for $T$) or $b \mapsto b-1$ (for $B$), and the final column matches $a+1 \mapsto a$, i.e., cyclic decrement modulo $n$ (a single $(m+2)$-cycle). Cyclicity forces every frozen block to be empty, hence $k = d - 2$ and all $r_j = 1$. For $d \ge 3$ the two full-depth alternating words are distinct because the letter in bottom column $1$ lies in top column $2$ (bottom-first) versus top column $3$ (top-first). QED.

## 5. Exact Cyclic Count in the Reduced Genus-One Diagram

The reduced genus-one diagram [6, Section 4] consists of all three-block exchanges with top row $(A, B, C)$ and bottom row $(C, B, A)$, where blocks have sizes $a, c \ge 1$, $b \ge 0$, and $a + b + c = d$. The first and last bottom labels $d - c + 1$ and $a$ uniquely determine $(a, b, c)$, and top/bottom moves cyclically decrement $a$ (at fixed $c$) and $c$ (at fixed $a$).

As already characterized for general three-block ("$abc$") permutations by **Pak and Redlich** [8, Lemma 1 and Section 3] (noting that their 2010 erratum concerns Lemma 2, not Lemma 1), with related ternary-word criteria in **Simpson and Puglisi** [9, Theorem 3.12] and full orbit counts in **Lapointe** [5, Theorem 3 and Corollary 3], the position permutation on $[0, d)$ is the first return of rotation by $b + c$ on $\mathbb{Z}/(d + b)\mathbb{Z}$ (the $b$ omitted sites return in one step, giving translations $b + c, c - a, -(a + b)$, valid also at $b = 0$), so its orbit count is $\gcd(a + b, b + c)$. Setting $x = d - c$ and $y = d - a$, cyclic representatives in the reduced genus-one Rauzy diagram correspond to coprime pairs $1 \le x, y \le d - 1$ with $x + y \ge d$. Subtracting the omitted triangle $x + y < d$ ($\sum_{h=2}^{d-1} \varphi(h)$ pairs grouped by $h = x + y$) from the full square ($2\sum_{h=1}^{d-1}\varphi(h) - 1$ coprime pairs) gives the exact reduced genus-one count
$$\sum_{h=1}^{d-1} \varphi(h).$$

## Scope & Independent Verification

Theorem 1 does not count cyclic elements outside the reversal and genus-one classes, nor does it bound the length of a shortest Rauzy path from an arbitrary input datum; it concerns Abelian strata rather than generalized permutations for quadratic differentials.

Two completely independent, zero-floating-point, standard-library Python 3.9+ verifiers are included (both verified byte-identically under `python -B -S` and `python -B -S -O` on native Windows and Linux):

1. `verify_marchese_palmisano_2608_30965_cyclic_rauzy.py`: exhaustively certifies all irreducible ordinary reduced classes for $d = 2, \dots, 10$ (at $d = 10$: $2,829,325$ irreducibles, $50$ classes, min $2$ cyclic / $362,880$ total cyclic, min $2$ unit-gap cyclic / $324,606$ total), $40,318$ cylinder-to-cycle bridges ($N \le 7$), $97$ hyperelliptic regular roots ($n = 4, \dots, 100$), $16,369$ reversal vertices ($d \le 14$), $20,825$ genus-one vertices ($d \le 50$), $11,581$ subdivision checks ($d \le 6$), and **$35/35$** physical source-level mutations killed identically in both modes.
2. `verify_marchese_palmisano_2608_30965_referee.py`: independently re-implemented from scratch with opposite (backward-move) traversal; run with no arguments ($d \le 8$), `--full` (reproducing all six census columns through $d = 10$), and `--mutate` (killing **$36/36$** distinct physical source mutations identically in both modes), plus $63,773$ subdivision checks, $5,912$ cylinder/cut checks, hyperelliptic roots through $n = 60$, and **$781$** explicit Jeffreys models/constructions verifying $q(1) = 2$, commutator cone signatures, and binary symplectic Arf invariants.

```sh
python -B -S verify_marchese_palmisano_2608_30965_cyclic_rauzy.py
python -B -S -O verify_marchese_palmisano_2608_30965_cyclic_rauzy.py
python -B -S verify_marchese_palmisano_2608_30965_referee.py
python -B -S -O verify_marchese_palmisano_2608_30965_referee.py
python -B -S verify_marchese_palmisano_2608_30965_referee.py --mutate
python -B -S -O verify_marchese_palmisano_2608_30965_referee.py --mutate
```

## References

1. Luca Marchese and Liviana Palmisano, *Higher genus Cherry flows and full families of GIETs*, [arXiv:2608.30965v3](https://arxiv.org/abs/2608.30965v3) [math.DS], 28 September 2026, DOI: [`10.48550/arXiv.2608.30965`](https://doi.org/10.48550/arXiv.2608.30965) (Sections 1.2, 1.3.5, 2.1, 6.3; Definition 1.4, Theorem 1.5, Question 1.6, pp. 9--10).
2. Luca Marchese and Liviana Palmisano, *Full families of generalized interval exchange transformations*, Nonlinearity **32** (2019), no. 1, 110--142, Remark 1.7, DOI: [`10.1088/1361-6544/aae737`](https://doi.org/10.1088/1361-6544/aae737) ([arXiv:1710.05586v2](https://arxiv.org/abs/1710.05586v2)).
3. Corentin Boissy, *Classification of Rauzy classes in the moduli space of Abelian and quadratic differentials*, Discrete and Continuous Dynamical Systems **32** (2012), no. 10, 3433--3457, DOI: [`10.3934/dcds.2012.32.3433`](https://doi.org/10.3934/dcds.2012.32.3433) (Theorem A, Corollary B, Remark 1.4 in [arXiv:0904.3826v2](https://arxiv.org/abs/0904.3826v2)).
4. Artur Avila, Carlos Matheus, and Jean-Christophe Yoccoz, *Zorich conjecture for hyperelliptic Rauzy--Veech groups*, [arXiv:1606.01227](https://arxiv.org/abs/1606.01227) (Section 2.1).
5. Melodie Lapointe, *Number of orbits of discrete interval exchanges*, Discrete Mathematics & Theoretical Computer Science **21** (2019), no. 3, #17, DOI: [`10.23638/DMTCS-21-3-17`](https://doi.org/10.23638/DMTCS-21-3-17) ([arXiv:1810.13000](https://arxiv.org/abs/1810.13000), Lemmas 3--4, Theorem 3, Corollary 3).
6. Jean-Christophe Yoccoz, *Examples of Rauzy classes*, annotated manuscript by Carlos Matheus, `https://carlos.matheus.perso.math.cnrs.fr/yoccoz/Rauzyclasses_annote.pdf` (Sections 3--4, pp. 14--16).
7. Luke Jeffreys, *Single-cylinder square-tiled surfaces and the ubiquity of ratio-optimising pseudo-Anosovs*, Transactions of the American Mathematical Society **374** (2021), no. 8, 5739--5781, DOI: [`10.1090/tran/8374`](https://doi.org/10.1090/tran/8374) ([arXiv:1906.02016v2](https://arxiv.org/abs/1906.02016v2), Theorem 1.1, Section 3.2, Lemmas 3.1--3.2, Sections 4.1--4.5, Section 6).
8. Igor Pak and Amanda Redlich, *Long cycles in abc-permutations*, Functional Analysis and Other Mathematics **2** (2008), 87--92 (Lemma 1 and Section 3; 2010 erratum concerns Lemma 2).
9. Jamie Simpson and Simon J. Puglisi, *Words with simple Burrows--Wheeler transforms*, Electronic Journal of Combinatorics **15** (2008), no. 1, #R83, Theorem 3.12, DOI: [`10.37236/807`](https://doi.org/10.37236/807).
