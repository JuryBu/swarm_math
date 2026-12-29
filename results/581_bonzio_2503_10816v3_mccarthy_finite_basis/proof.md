# Independent Four-Identity Equational Bases for Three Pointed Involuted Unital Bands

## Abstract

We resolve Open Problems 2 and 3 of Stefano Bonzio and Gavin St. John (*On the structure and theory of McCarthy algebras*, *Semigroup Forum* **113** (2026), 1–44; `arXiv:2503.10816v3`, Section 7, p. 28). In the original $(2, 1, 0)$ signature $(\cdot, ', e)$, each of the three pointed three-element involuted unital bands with fixed unit — commutative $\mathbf{C}_3^s$, left-priority $\mathbf{L}_3^s$, and right-priority $\mathbf{R}_3^s$ — generates a finitely based variety $\mathsf{V}(\mathbf{A}) = \operatorname{HSP}(\mathbf{A})$. For each variety we construct an explicit, absolute equational basis consisting of **four mutually independent identities** (via an associativity-free four-equation packing schema; we make no claim that four is the minimum cardinality over all possible bases). We also obtain explicit normal-form descriptions of the free algebras of arbitrary rank:
- for $\mathbf{L}_3^s$ and $\mathbf{R}_3^s$, signed injective words with rank-$n$ cardinality $\sum_{k=0}^n 2^k n!/(n-k)!$;
- for $\mathbf{C}_3^s$, Boolean truth tables indexed by syntactic supports (fibers $B_d = \{u : D(u) = d\}$ over the semilattice $\operatorname{Im}(D)$), with rank-$n$ cardinality $\sum_{k=0}^n \binom{n}{k} 2^{3^k - 1}$.

Finally, we note that while the free algebras embed into powers of the respective generators, their homomorphic images need not do so: in all three cases, $\operatorname{HSP}(\mathbf{A}) \supsetneq \operatorname{ISP}(\mathbf{A})$.

---

## 1. The Generators and Variety vs. Quasivariety Distinction

Work in the $(2, 1, 0)$ language with one binary operation (juxtaposition), one unary operation (prime $'$), and one constant $e$. (The De Morgan dual sum $x + y = (x'y')'$ is term-definable rather than primitive; there are no separate Boolean constants.) Each of the three algebras $C = \mathbf{C}_3^s$, $L = \mathbf{L}_3^s$, and $R = \mathbf{R}_3^s$ has carrier $\{e, t, f\}$ (corresponding to $\{e, a, b\}$ in [1, Section 3.1, Figures 2–3]), with prime fixing $e$ and interchanging $t \leftrightarrow f$, and with $e$ acting as a two-sided multiplicative unit. On $\{t, f\}$:
- in $C$, multiplication is Boolean meet with $t$ as top ($tt = t$, $tf = ft = ff = f$; equivalently, meet on the 3-element chain $f < t < e$ where prime is *not* order-reversing);
- in $L$, multiplication is first projection ($xy = x$ for $x, y \in \{t, f\}$, i.e., first non-$e$ argument);
- in $R$, multiplication is second projection ($xy = y$ for $x, y \in \{t, f\}$, i.e., last non-$e$ argument).

*(Notice that these differ from the McCarthy algebra $\mathbf{M}_3$ of [1, Figure 4], whose unit is not fixed by prime.)*

A finite equational basis below means a finite set of identities axiomatizing the generated variety $\mathsf{V}(\mathbf{A}) = \operatorname{HSP}(\mathbf{A})$ (absolutely in signature $(2,1,0)$, hence a fortiori relative to i-ubands), *not* the quasivariety $\operatorname{ISP}(\mathbf{A})$. Indeed, for each $\mathbf{A} \in \{C, L, R\}$, collapsing $t, f \mapsto 1$ and $e \mapsto 0$ defines a surjective homomorphism onto the two-element join-semilattice $Q = \{0, 1\}$ with identity prime ($0' = 0, 1' = 1$, unit $0$). Since $Q$ has two distinct fixed points of prime whereas every power $\mathbf{A}^I$ has only one fixed point (the constant $e$-tuple; even for $I = \varnothing$ there is only one point), every homomorphism $Q \to \mathbf{A}$ maps both $0$ and $1$ to $e$. Thus $Q \in \operatorname{HSP}(\mathbf{A}) \setminus \operatorname{ISP}(\mathbf{A})$.

---

## 2. An Associativity-Free Four-Equation Packing Schema

Given any finite ordered list of identity blocks $E = \bigl((l_j, r_j) : 1 \le j \le m\bigr)$, rename the variables so that distinct blocks have pairwise disjoint variable sets (keeping the same renaming on both sides of a given block $(l_j, r_j)$). Define left-nested packed terms recursively by
$$H_0 = K_0 = e', \qquad H_j = (H_{j-1} l_j), \qquad K_j = (K_{j-1} r_j) \qquad (1 \le j \le m).$$
Consider the four absolute identities in signature $(2, 1, 0)$:
$$e x = x, \qquad x e = x, \qquad e' = e, \qquad H_m e' = K_m e'. \tag{1}$$

**Lemma 1 (Associativity-Free Unpacking).** *Suppose every term occurring in $E$ has the property that substituting $e$ for all of its variables evaluates to $e$ modulo $\{ex=x,\, xe=x,\, e'=e\}$ (this holds automatically for every term in our signature by structural induction using $e'=e$ and $ee=e$). Then the four identities (1) are equationally equivalent to $\{ex=x,\, xe=x,\, e'=e\} \cup \{l_j = r_j : 1 \le j \le m\}$, with no prior assumption of associativity.*

*Proof.* Conversely, assuming $l_j = r_j$ for all $1 \le j \le m$, repeated congruence of multiplication yields $H_j = K_j$ for $j = 0, \dots, m$, and right-multiplying by $e'$ gives $H_m e' = K_m e'$. In the forward direction, assume (1) and fix any block index $j \in \{1, \dots, m\}$. Leave the variables of block $j$ free and substitute $e$ for every variable in every block $i \ne j$ (possible by variable disjointness). By induction, every $l_i, r_i$ ($i \ne j$) evaluates to $e$. Since $H_0 = e' = e$, for $i < j$ each step evaluates $(e \cdot e) = e$, so $H_{j-1} = e$. At step $j$, $H_j = (e \cdot l_j) = l_j$. Each subsequent step $i > j$ multiplies on the right by $e$, giving $(l_j \cdot e) = l_j$, and the outermost right factor $e' = e$ again leaves $l_j$. The same evaluation on $K_m e'$ yields $r_j$. At every step only the outermost left parenthesis is stripped; associativity is never used. $\square$

In all three lists below, the first three blocks are
$$(xy)w = x(yw), \qquad xx = x, \qquad x'' = x.$$
Thus after unpacking, every model is a pointed involuted unital band (i-uband) with fixed unit $e' = e$. In subsequent expressions, unparenthesized products are left-associated.

---

## 3. Left and Right Priority: Resolution of Open Problem 3

For $L = \mathbf{L}_3^s$, append to the three opening blocks the two blocks
$$(xy)' = x'y', \qquad (xy)x' = xy \qquad (m = 5).$$
For $R = \mathbf{R}_3^s$, append the symmetric two blocks
$$(xy)' = x'y', \qquad x'(yx) = yx \qquad (m = 5).$$

**Theorem 1 (Finite Bases and Free Algebras for $\mathbf{L}_3^s$ and $\mathbf{R}_3^s$).** *The four-identity presentations (1) with these 5-block lists are sound, complete, and independent equational bases for $\mathsf{V}(\mathbf{L}_3^s)$ and $\mathsf{V}(\mathbf{R}_3^s)$, respectively. In either variety, the rank-$n$ free algebra consists of signed injective words on $n$ variables and has cardinality*
$$\sum_{k=0}^n 2^k \frac{n!}{(n-k)!}.$$

*Proof.* By left-right duality (reversing multiplication maps $L$ to $R$, preserves prime as a homomorphism, and maps $(xy)x' = xy$ to $x'(yx) = yx$), it suffices to treat $L$.

*Soundness:* In $L$, multiplication returns the first non-$e$ factor (or $e$ if all factors are $e$). Applying prime swaps $t \leftrightarrow f$ while fixing $e$, so $(xy)' = x'y'$. For $(xy)x' = xy$: if $x \ne e$ then $x$ wins on both sides; if $x = e$ then $x' = e$ and both sides equal $y$.

*Reduction to signed injective words:* In any model of the $L$-list, substituting $x \mapsto x'$ and $y \mapsto e$ in $(xy)x' = xy$ gives $x' x = x'$ (using $x'' = x$ and unit laws). Hence
$$(xy)x = \bigl((xy)x'\bigr)x = (xy)(x'x) = (xy)x' = xy.$$
By associativity, involution, $(xy)' = x'y'$, and unit elimination, every term reduces to a finite word of signed letters $x_i$ or $x_i'$ (with the empty word representing $e$). Reading from left to right, whenever an underlying variable reappears later in the word (with either the same or opposite sign), the subword between the two occurrences takes the form $u v u$ or $u v u'$ (where $u$ may be a primed letter, using $u'' = u$, and $v$ may be empty via $e$). Applying $(uv)u = uv$ or $(uv)u' = uv$ deletes the later occurrence inside any surrounding prefix/suffix by associativity. Repeating strictly decreases word length until a *signed injective word* (each underlying variable appears at most once, with one of two signs) is reached.

*Separation in $L$ (completeness):* Let $w_1 \ne w_2$ be two distinct signed injective words.
- If they have different variable supports, assign $t$ to a variable in the symmetric difference and $e$ to all others: one word evaluates to $t$ or $f$, the other to $e$.
- If they have the same support but disagree in sign on some variable $x_i$, assign $x_i = t$ and all other variables $e$: one evaluates to $t$ and the other to $f$.
- If they have the same support and matching signs on every variable, their linear orders must invert some pair $(x_i, x_j)$ ($x_i$ precedes $x_j$ in $w_1$, while $x_j$ precedes $x_i$ in $w_2$). Set all other variables to $e$ and assign $x_i, x_j \in \{t, f\}$ so that the signed letter for $x_i$ evaluates to $t$ while the signed letter for $x_j$ evaluates to $f$. Then $w_1$ evaluates to $t$ and $w_2$ evaluates to $f$.

Thus two terms are equal on all assignments in $L$ if and only if they have the same reduced signed injective word, which is provably equal to both terms from our basis (at arbitrary finite or infinite rank, since every term involves finitely many variables). Counting words of length $0 \le k \le n$ gives $\sum_{k=0}^n 2^k n!/(n-k)!$. *(Unsigned injective-word free left regular bands are classical [2]; first-nonzero composition and sign reversal on signed covectors also appear in oriented-matroid / sign-vector theory, e.g. Bandelt–Chepoi–Knauer [3, Section 2], whereas the absolute equational basis and free-algebra characterization for $\operatorname{HSP}(\mathbf{L}_3^s)$ and $\operatorname{HSP}(\mathbf{R}_3^s)$ in signature $(2,1,0)$ are established here.)* $\square$

---

## 4. Commutative Priority: Resolution of Open Problem 2

Define the following term abbreviations in the signature $(\cdot, ', e)$:
$$x + y := J(x, y) := (x' y')', \qquad D(x) := x + x', \qquad P(x, z) := x + \bigl(D(z)' D(x)'\bigr).$$
In $C = \mathbf{C}_3^s$, $D(x)$ is the definedness indicator ($t$ when $x \in \{t, f\}$, and $e$ when $x = e$; note that the equivalent term $x \to x$ with $x \to y = (x y')'$ appears in Raftery [4, Section 13, Example 9, pp. 142–143] in the constant-free setting, and the related Sobociński operations appear in [6, 7]). Meanwhile, $P(x, z)$ returns $x$ if $x \ne e$, returns $f$ if $x = e$ and $z \ne e$, and returns $e$ if $x = z = e$.

For $C = \mathbf{C}_3^s$, form the 16-block list starting with the three opening blocks $(xy)w = x(yw),\, xx = x,\, x'' = x$, followed by:
- Seven anchor/projection laws (blocks 4–10):
  $$\begin{gathered}
  xy = yx,\quad D(e) = e,\quad D(x') = D(x),\quad D(xy) = D(x)D(y),\\
  D(D(x)) = D(x),\quad D(P(x, y)) = D(x)D(y),\quad P(x, D(x)) = x.
  \end{gathered} \tag{2}$$
- Two fiber lattice laws (blocks 11–12), writing $z = (D(x)D(y))D(w)$ and $X = P(x, z),\, Y = P(y, z),\, W = P(w, z)$:
  $$X(X + Y) = X, \qquad X(Y + W) = XY + XW. \tag{3}$$
- Two fiber bottom/disjointness laws (blocks 13–14), writing $h = D(x)D(w)$:
  $$P(e, D(w)) = D(w)', \qquad P(x, h) P(x', h) = h'. \tag{4}$$
- Two rail recursion laws (blocks 15–16), with $z, X, Y$ as in (3) and $N = P(x', z) + P(y', z)$:
  $$P(xy, z) = (X + Y) N', \qquad P((xy)', z) = N. \tag{5}$$

*(Here $z, X, Y, W, h, N$ are purely macro abbreviations for terms in $x, y, w$; no extra symbols are introduced. Counting $3 + 7 + 2 + 2 + 2 = 16$ blocks total.)*

**Theorem 2 (Finite Basis and Free Algebras for $\mathbf{C}_3^s$).** *The four-identity presentation (1) built from the 16-block list (2)–(5) is a sound, complete, and independent equational basis for $\mathsf{V}(\mathbf{C}_3^s)$. For every rank $n \ge 0$, the free algebra is faithfully modeled by pairs $(S, b)$ where $S \subseteq \{x_1,\dots,x_n\}$ is a syntactic support and $b : \{e, t, f\}^S \setminus \{(e,\dots,e)\} \to \{t, f\}$ is an arbitrary Boolean truth table (with value $e$ at the all-$e$ tuple); its cardinality is*
$$\sum_{k=0}^n \binom{n}{k} 2^{3^k - 1}.$$

*Proof.*

**Step 1 (Soundness on $C$).** Blocks 1–3 and $xy = yx$ hold because $C$ is a meet-semilattice with top $e$ and involution $'$. In (2), $D(e) = (e'e')' = e$, $D(x') = D(x)$, and $D(xy) = t \iff x \ne e \text{ or } y \ne e \iff D(x)D(y) = t$, giving $D(xy) = D(x)D(y)$ and $D(D(x)) = D(x)$. Similarly $P(x, y) \ne e \iff x \ne e \text{ or } y \ne e$, so $D(P(x, y)) = D(x)D(y)$, and $P(x, D(x)) = x$ by direct check on $e, t, f$. In (3)–(5), if the anchor ($z$ or $h$ or $D(w)$) evaluates to $e$, then every input it covers evaluates to $e$ and both sides evaluate to $e$. Otherwise the anchor evaluates to $t$, every padded term $P(u, \text{anchor})$ takes values in $\{t, f\}$ (returning $t$ iff $u = t$, and $f$ iff $u \in \{f, e\}$), $P(u', \text{anchor})$ returns $t$ iff $u = f$, and the two are disjoint ($P(x,h)P(x',h) = f = t' = h'$). On $\{t, f\}$, multiplication is ordinary Boolean meet, $+$ is ordinary Boolean join, and $'$ is ordinary Boolean complement: thus (3) holds, $P(e, t) = f = t'$, and a product $xy$ is false iff $x = f$ or $y = f$ (matching $P((xy)', z) = N$) and is true iff $(x = t \text{ or } y = t)$ and neither is $f$ (matching $P(xy, z) = (X + Y)N'$).

**Step 2 (Boolean algebra structure on each fiber $B_d$).** Let $A$ be any model of (1) with the 16-block list. By (2), $\operatorname{Im}(D) = \{d \in A : D(d) = d\}$ is a commutative idempotent monoid under multiplication. Define a partial order on $\operatorname{Im}(D)$ by $a \le b \iff ab = b$ (so $e$ is the bottom element and multiplication is join on $\operatorname{Im}(D)$). For any $d \in \operatorname{Im}(D)$, consider the fiber
$$B_d = \{u \in A : D(u) = d\}.$$
Then $d, d' \in B_d$ by (2), and $B_d$ is closed under multiplication ($D(uv) = D(u)D(v) = dd = d$), prime ($D(u') = D(u) = d$), and $+$ ($u + v = (u'v')'$). For any $x, y, w \in B_d$, the anchor in (3) is $z = (dd)d = d$, and $P(x, d) = P(x, D(x)) = x$ (and similarly for $y, w$). Hence (3) gives $x(x+y) = x$ and $x(y+w) = xy + xw$ on $B_d$. Because multiplication is a commutative idempotent semigroup operation and $x + y = (x'y')'$ is its De Morgan dual via the involution $'$, $+$ is also commutative, associative, and idempotent, and applying $'$ to $x'(x'+y') = x'$ and $x'(y'+w') = x'y' + x'w'$ gives the dual absorption law $x + xy = x$ and dual distributivity. Thus $(B_d, \cdot, +)$ is a distributive lattice. Furthermore, for every $x \in B_d$:
$$x + x' = D(x) = d, \qquad x x' = (x' + x'')' = (x + x')' = d'.$$
Substituting $y = x'$ into both absorption laws gives $xd = x(x + x') = x$ and $x + d' = x + xx' = x$. Therefore $(B_d, \cdot, +, ', d, d')$ is a Boolean algebra with top $OT := d$ and bottom $OB := d'$ (possibly one-element if $d = d'$).

**Step 3 (Syntactic support and uniform Boolean rail translation).** The *syntactic support* $\operatorname{supp}(t)$ of a term $t$ is the set of variables occurring in $t$ ($e$ contributes none). In $C$, structural induction immediately shows $t(\vec{a}) \ne e \iff \exists x_i \in \operatorname{supp}(t)$ with $a_i \ne e$. Consequently, any two terms agreeing identically on $C$ have the exact same syntactic support $S$ (activating a single variable in the symmetric difference to $t$ and all others to $e$ separates them; note that this single-variable support-separation fact in the Sobociński algebra already appears in Da Ré–Szmuc [5, Section 4.2, Fact 4.6]).

Now fix a finite nonempty variable set $S = \{x_1, \dots, x_k\}$ and work in any model $A$ on an arbitrary assignment. Define the common anchor $d = \prod_{i \in S} D(x_i) \in \operatorname{Im}(D)$. Repeated application of (2) yields $D(v) = \prod_{i \in \operatorname{supp}(v)} D(x_i)$ for every term $v$; in particular $D(t) = d$ whenever $\operatorname{supp}(t) = S$, and for every subterm $v$ of $t$, $\operatorname{supp}(v) \subseteq S$ implies $D(v) d = d$, i.e., $D(v) \le d$ in $\operatorname{Im}(D)$.

For every subterm $v$ with $\operatorname{supp}(v) \subseteq S$, define its two rails in $B_d$:
$$T_v = P(v, d), \qquad F_v = P(v', d).$$
Both lie in $B_d$ since $D(P(v, d)) = D(v) D(d) = D(v) d = d$ (and similarly for $v'$). By (4) and $e' = e$, $T_e = F_e = P(e, D(d)) = d' = OB$. Involution swaps the rails ($T_{v'} = F_v$, $F_{v'} = T_v$). For a product $uv$ with $\operatorname{supp}(u), \operatorname{supp}(v) \subseteq S$, applying (5) with $(x, y, w) = (u, v, d)$ gives anchor $z = (D(u)D(v))D(d) = D(u)D(v)d = d$, yielding the exact Boolean recursion in $B_d$:
$$F_{uv} = F_u + F_v, \qquad T_{uv} = (T_u + T_v)(F_u + F_v)'. \tag{6}$$
For each variable $x_i \in S$, applying (4) with $(x, w) = (x_i, d)$ gives $h = D(x_i)d = d$ and hence $T_i F_i = d' = OB$ (where $T_i = T_{x_i}, F_i = F_{x_i}$; note we do *not* assume $T_i + F_i = d$, as the absent piece $(T_i + F_i)'$ represents the third state).

**Step 4 (Boolean partition completeness in arbitrary rank).** Write $OT = d$ and $OB = d'$. For each $i \in \{1, \dots, k\}$, the three elements
$$q_{i,t} := T_i, \qquad q_{i,f} := F_i, \qquad q_{i,e} := (T_i + F_i)'$$
are pairwise disjoint ($q_{i,a} q_{i,b} = OB$ for $a \ne b$) and satisfy $q_{i,t} + q_{i,f} + q_{i,e} = OT$. For every ternary pattern $\alpha \in \{t, f, e\}^S$, set $p_\alpha = \prod_{i \in S} q_{i, \alpha_i} \in B_d$. By distributivity in the Boolean algebra $B_d$, the pieces $p_\alpha$ are pairwise disjoint and satisfy $\sum_{\alpha \in \{t,f,e\}^S} p_\alpha = OT$.

For every Boolean polynomial $b$ in the generators $\{T_i, F_i : i \in S\}$ and every pattern $\alpha$, structural induction (using distributivity and complementation on the interval $[OB, p_\alpha]$) proves the exact identity
$$p_\alpha \cdot b = \begin{cases} p_\alpha & \text{if } \mathrm{val}_\alpha(b) = 1, \\ OB & \text{if } \mathrm{val}_\alpha(b) = 0, \end{cases}$$
where $\mathrm{val}_\alpha$ evaluates $T_i \mapsto 1$ iff $\alpha_i = t$ and $F_i \mapsto 1$ iff $\alpha_i = f$ (in particular, this holds in *every* Boolean algebra $B_d$ without invoking Stone representation or assuming $B_d$ is two-element).
- For every **non-all-absent** pattern $\alpha \ne (e, \dots, e)$, $\alpha$ defines an actual assignment in $C$ whose anchor is $D = t$, and the two-valued rail recursion (6) agrees identically with the evaluation of subterms in $C$ (returning $(\mathrm{val}_\alpha(T_v), \mathrm{val}_\alpha(F_v)) = (1,0), (0,1), (0,0)$ according as $v(\alpha) = t, f, e$).
- For the **formal all-absent pattern** $\alpha_0 = (e, \dots, e)$ inside $B_d$ (note: we evaluate the formal Boolean recursion (6) on $p_{\alpha_0}$ inside $B_d$, *without* claiming that an actual all-$e$ assignment in $C$ has anchor $t$ — under an actual all-$e$ assignment in $C$, the anchor itself is $e$), every variable and constant $e$ satisfies $(\mathrm{val}_{\alpha_0}(T), \mathrm{val}_{\alpha_0}(F)) = (0, 0)$, and this $(0,0)$ state is preserved by rail swap and by (6). Thus $p_{\alpha_0} \cdot T_u = OB = p_{\alpha_0} \cdot T_v$ automatically for *all* terms $u, v$ with support $S$ (even if $p_{\alpha_0} \ne OB$ in $A$).

Now let $u = v$ be any identity valid in $C$. If $S = \operatorname{supp}(u) = \operatorname{supp}(v)$ is empty, both $u$ and $v$ reduce directly to $e$ via $e' = e$ and $ee = e$. If $S \ne \varnothing$, then for every $\alpha \ne \alpha_0$, $u(\alpha) = v(\alpha)$ in $C$ gives $\mathrm{val}_\alpha(T_u) = \mathrm{val}_\alpha(T_v)$, hence $p_\alpha \cdot T_u = p_\alpha \cdot T_v$; at $\alpha_0$ both equal $OB$. Summing over all $\alpha \in \{t, f, e\}^S$ gives
$$T_u = OT \cdot T_u = \sum_{\alpha} p_\alpha \cdot T_u = \sum_{\alpha} p_\alpha \cdot T_v = OT \cdot T_v = T_v.$$
Since $D(u) = D(v) = d$, the last identity of (2) yields $u = P(u, D(u)) = T_u = T_v = P(v, D(v)) = v$ in $A$. This proves completeness at arbitrary rank.

**Step 5 (Exact normal-form realizability and free-algebra cardinality).** Given any finite support $S$ ($|S| = k \ge 1$) and any Boolean table $b : \{e, t, f\}^S \setminus \{\alpha_0\} \to \{t, f\}$, form the anchor $d = \prod_{i \in S} D(x_i)$ and the partition terms $p_\alpha$ as above, and define
$$t_{S, b} := d \cdot \left(d' + \sum_{\alpha \ne \alpha_0,\, b(\alpha) = t} p_\alpha\right)$$
(with an empty sum reducing to $d \cdot d' = d'$). Every variable occurring in $t_{S, b}$ belongs to $S$, and the outer factor $d$ forces $\operatorname{supp}(t_{S, b}) = S$ exactly. On every $\alpha \ne \alpha_0$ in $C$, $d(\alpha) = t$ and $p_\beta(\alpha)$ is $t$ if $\beta = \alpha$ and $f$ otherwise, so $t_{S, b}(\alpha) = b(\alpha)$; on $\alpha_0 = (e, \dots, e)$, every variable is $e$, so $t_{S, b}(\alpha_0) = e$. For $S = \varnothing$, the unique term is $e$. Distinct pairs $(S, b)$ define distinct term functions on $C$, yielding exact rank-$n$ cardinality $\sum_{k=0}^n \binom{n}{k} 2^{3^k - 1}$. $\square$

---

## 5. Independence of All Four Identities

**Theorem 3 (Mutual Independence).** *For each of the three varieties $\mathsf{V}(\mathbf{C}_3^s)$, $\mathsf{V}(\mathbf{L}_3^s)$, and $\mathsf{V}(\mathbf{R}_3^s)$, removing any single identity from the four-identity basis (1) strictly enlarges the class of models in signature $(2, 1, 0)$.*

*Proof.* We exhibit twelve explicit drop-one countermodels (four per basis):
1. *Omission of $ex = x$:* Take the 2-element left-zero band $\{0, 1\}$ ($xy = x$), identity prime ($x' = x$), and $e = 0$. Then $xe = x$ and $e' = e$ hold; both $H_m e'$ and $K_m e'$ evaluate to their common leftmost factor $H_0 = K_0 = e' = 0$, so $H_m e' = K_m e'$ holds identically; yet $e \cdot 1 = 0 \ne 1$.
2. *Omission of $xe = x$:* Take the 2-element right-zero band $\{0, 1\}$ ($xy = y$), identity prime, and $e = 0$. Then $ex = x$ and $e' = e$ hold; both $H_m e'$ and $K_m e'$ evaluate to their common rightmost factor $e' = 0$; yet $1 \cdot e = 0 \ne 1$.
3. *Omission of $e' = e$:* Take the 2-element Boolean meet monoid $\{0, 1\}$ with unit $e = 1$ and Boolean complement $0' = 1, 1' = 0$. Then $ex = x$ and $xe = x$ hold; since $e' = 0$ is an absorbing zero for meet, $H_m e' = 0 = K_m e'$ identically regardless of the internal blocks; yet $e' = 0 \ne 1 = e$.
4. *Omission of $H_m e' = K_m e'$:* All three leading laws hold in $C, L, R$. Take $L$ as countermodel for the $C$-list (commutativity fails at $t \cdot f = t \ne f = f \cdot t$); take $R$ for the $L$-list ($(xy)x' = xy$ fails at $x = t, y = e$: $(te)t' = t f = f \ne t = te$); take $L$ for the $R$-list ($x'(yx) = yx$ fails at $x = t, y = e$: $t'(et) = f t = f \ne t = et$). By Lemma 1, setting all variables of other blocks to $e$ falsifies $H_m e' = K_m e'$ directly. $\square$

---

## References

1. S. Bonzio and G. St. John, *On the structure and theory of McCarthy algebras*, Semigroup Forum **113** (2026), 1–44 (`doi:10.1007/s00233-026-10641-7`; `arXiv:2503.10816v3`).
2. K. S. Brown, *Semigroups, rings, and Markov chains*, Journal of Theoretical Probability **13** (2000), 871–938 (`arXiv:math/0006145`).
3. H.-J. Bandelt, V. Chepoi, and K. Knauer, *COMs: Complexes of oriented matroids*, Journal of Combinatorial Theory, Series A **156** (2018), 195–237 (`arXiv:1507.06111`).
4. J. G. Raftery, *On the variety generated by involutive Stone algebras*, Reports on Mathematical Logic **41** (2006), 107–154 (Section 13, Example 9, pp. 142–143).
5. B. Da Ré and D. Szmuc, *Immune logics*, Australasian Journal of Logic **18** (2021), 39–69 (`doi:10.26686/ajl.v18i1.6582`, Section 4.2, Fact 4.6).
6. N. Cao and M. Štěpnička, *Sufficient solvability conditions for systems of partial fuzzy relational equations*, Fuzzy Sets and Systems (2020), `PMC7274352`.
7. P. G. Calabrese, *Deduction with uncertain conditionals (revised & simplified, with examples)*, Heliyon **7** (2021), e08328 (`doi:10.1016/j.heliyon.2021.e08328`).
