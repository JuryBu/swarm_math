# The First Cohomological Koszul Module of an Elliptic Configuration Space

## Abstract

For the ordered configuration space $\operatorname{Conf}(E,n)$ ($n \ge 2$) of a complex elliptic curve $E$, we prove that the first Koszul module of its cohomology algebra (with zero differential) is naturally isomorphic to the graded section module of $\mathcal{O}(0,2)$ on the affine cone over $\mathbb{P}^1 \times \mathbb{P}^{n-2}$, twisted by the one-dimensional determinant character $\det(H^1(E)^\vee)$. This settles Conjecture 22.11 and Problem 22.8 of Alexander I. Suciu (`arXiv:2604.24986v2`) in Suciu's standing characteristic-zero setting, and simultaneously establishes the exact alternating-cup analogue over **every** coefficient field $k$ (including characteristic $2$, once the cup-product kernel is identified with divided powers $\det W \otimes \Gamma^2 U_0$ rather than naive symmetric squares). The proof identifies the projected third Koszul differential with index exchanges between polynomial slots and two unordered generator slots, connecting each monomial fiber without any division by $2$ or $n$. From this natural isomorphism we deduce the exact scheme-theoretic annihilator $J = I_2(M) + (\sum x_i, \sum y_i)$, the primary-power identification $B \cong P^2(2)$ (reproducing Bruns–Vetter's $P^{(h)}=P^h$ directly for the row prime $P$), the Hilbert series, projective dimension $2n-2$, and linear graded Betti table over the $2n$-variable polynomial ring. Finally, we clarify the status of Suciu's Conjecture 12.24 for two-step nilpotent Lie algebras: combining known prior examples of Aprodu–Farkas–Raicu–Suciu (`arXiv:2512.10160`, Examples 2.1 and 3.4) and Măcinic–Papadima / Dimca–Papadima–Suciu already refutes both reducedness and the finite-component linearity interpretation in nilpotency class $2$; we record a direct annihilator computation for the nonreduced example and an explicit seven-dimensional centered representative for the nonlinear quadric cone.

---

## 1. Statement and Scope

Let $E$ be a complex elliptic curve, $X = \operatorname{Conf}(E,n)$ its **ordered** configuration space for $n \ge 2$, and $k$ an arbitrary field. Write $W = H^1(E;k) \cong k^2$, $U = k^n$ with standard basis $u_1,\dots,u_n$, $U_0 = \ker(\sum : U \to k)$ of dimension $r = n-1$, $L = W^\vee$, and $F = U_0^\vee$. Put $V = H_1(X;k)$ and $S = \operatorname{Sym}(V)$. Throughout, $B = \mathfrak{B}_1(H^*(X;k))$ denotes the first Koszul module of the cohomology algebra $H^*(X;k)$ with **zero differential**, graded so that the dual of the space of quadratic cup relations lies in degree $0$. (This is the cohomological Koszul module of [Suciu, §22.7], distinct from the Koszul module of the positive-weight Bibby CDGA model with nonzero differential treated in [Suciu, §§21.2, 22.1–22.3].)

In [Suciu, §22.7], Propositions 22.9 and 22.10 established the set-theoretic support, Krull dimension, and minimal generator count of $B$; Lemmas 22.13–22.14 removed the two central linear forms and reduced each multidegree to its active columns; Corollary 22.15 verified Conjecture 22.11 through internal degree $d \le 9$ for all $n$; and Example 22.16 / Remark 22.17 verified the annihilator for $2 \le n \le 10$, the symbolic-square isomorphism for $3 \le n \le 6$, and the Hilbert series numerically for $2 \le n \le 16$. The theorem and corollary below establish the complete all-degree, all-$n$, arbitrary-field identification.

**Clarification of the group action.** The canonical object carrying the algebraic action of $\mathrm{GL}(W) \times \mathrm{GL}(U_0)$ is the effective polynomial ring $S_0 = \operatorname{Sym}(L \otimes_k F)$ and the $S_0$-module $B$ obtained after factoring out the two central forms in $V$. To realize this action on the ambient polynomial ring $S = \operatorname{Sym}(W^\vee \otimes_k U^\vee)$, one either fixes a linear splitting $U = U_0 \oplus k u_n$ or, more invariantly, acts via the parabolic stabilizer $\mathrm{Stab}_{\mathrm{GL}(U)}(U_0)$ (whose unipotent radical acting trivially on $U_0$ acts trivially on the effective presentation with $W$ fixed). In particular, no $\Sigma_n$-equivariant complement to $U_0$ is ever needed, even when $\operatorname{char}(k) \mid n$.

**Theorem 1 (Resolution of [Suciu, Conjecture 22.11] in Arbitrary Characteristic).** *For every $n \ge 2$ and every field $k$, there is a natural graded $S$-module isomorphism*
\[
B \;\simeq\; \det L \otimes_k N, \qquad
N = \bigoplus_{d \ge 0} \operatorname{Sym}^d L \otimes_k \operatorname{Sym}^{d+2} F,
\]
*where $V \to L \otimes_k F$ is restriction to $W \otimes_k U_0$ and each simple tensor in $L \otimes_k F$ acts on $N$ by simultaneous multiplication in the two symmetric factors. In particular, for every $d \ge 0$ this yields a natural isomorphism of rational $\mathrm{GL}(W) \times \mathrm{GL}(U_0)$-representations (including over finite fields and in characteristic $2$, with no division by $2$ or $n$):*
\[
B_d \;\simeq\; \bigwedge^2 W^\vee \otimes_k \operatorname{Sym}^d W^\vee \otimes_k \operatorname{Sym}^{d+2} U_0^\vee.
\]

**Corollary 2 (Resolution of [Suciu, Problem 22.8]).** *In coordinates dual to the $n$ copies of $H^1(E;k)$, form the $2 \times n$ matrix $M = \binom{x_1 \ \cdots \ x_n}{y_1 \ \cdots \ y_n}$. Then over any field $k$ and for all $n \ge 2$:*
1. *The exact scheme-theoretic annihilator is $J = \operatorname{Ann}_S(B) = (\sum_{i=1}^n x_i,\; \sum_{i=1}^n y_i) + I_2(M)$, and $R = S/J$ is a normal domain of Krull dimension $n$ (the coordinate ring of the affine cone over $\mathbb{P}^1 \times \mathbb{P}^{n-2}$).*
2. *For the height-one row prime $P = (\bar{x}_1,\dots,\bar{x}_n) \subset R$, one has $P^{(h)} = P^h$ for every $h \ge 1$ and $B \cong P^2(2)$ as graded $S$-modules. Over $R$, $B$ is torsion-free, reflexive, and of rank one (for $n=2$, $R$ is a polynomial plane and $P$ is principal, so $B$ is free of rank one over $R$).*
3. *The Hilbert series of $B$ is*
   \[
   H_B(t) = \frac{(1-t)^n - 1 + nt}{t^2 (1-t)^n} = \frac{\sum_{j=0}^{n-2} (-1)^j \binom{n}{j+2} t^j}{(1-t)^n}.
   \]
4. *The minimal graded free resolution of $B$ over the $2n$-variable polynomial ring $S$ is linear of length $\operatorname{pd}_S(B) = 2n - 2$ (and length $2n-4$ over $S_0$), with graded Betti numbers*
   \[
   \beta_{i,i}^S(B) = \binom{2n}{i+2} - \binom{n}{i+2} - n \binom{n}{i+1} \qquad (0 \le i \le 2n - 2),
   \]
   *and all off-diagonal Betti numbers zero (using the standard convention $\binom{a}{b}=0$ outside $0 \le b \le a$).*

---

## 2. The Cup-Product Kernel Over an Arbitrary Field

Set $Y = E^n$ and $D = \bigcup_{1 \le i < j \le n} D_{ij}$, where $D_{ij} = \{z \in E^n : z_i = z_j\}$. In real dimension $m = 2n$, $D$ is a compact triangulable union of codimension-$2$ oriented submanifolds whose pairwise intersections have real dimension at most $m - 4$. Relative Poincaré–Alexander duality identifies $H^q(Y, Y \setminus D; k) \cong H_{m-q}(D; k)$. Adding one diagonal $D_{ij}$ at a time in Mayer–Vietoris, the intersection homology in degrees $m-2$ and $m-3$ vanishes by dimension, yielding $H_{m-1}(D; k) = 0$ and $H_{m-2}(D; k) = \bigoplus_{i < j} k [D_{ij}]$. Under $H^2(Y, X; k) \to H^2(Y; k)$, each generator $[D_{ij}]$ maps to the Poincaré dual of $D_{ij}$; pulling back the fundamental class of the origin along $(z_1,\dots,z_n) \mapsto z_i - z_j$ gives, for an oriented integral basis $a_i, b_i$ of $H^1(E_i; \mathbb{Z})$ reduced modulo $k$,
\[
\Delta_{ij} = (a_i - a_j) \wedge (b_i - b_j) \in H^2(Y; k) \qquad (1 \le i < j \le n).
\]
These $\binom{n}{2}$ classes are linearly independent over **every** field $k$: for $i < j$, the mixed monomial $a_i \wedge b_j$ occurs in $\Delta_{ij}$ with coefficient $-1$ (a unit in $k$) and in no other $\Delta_{i'j'}$. The long exact sequence of the pair $(Y, X)$ therefore yields $H^1(Y; k) \xrightarrow{\sim} H^1(X; k)$ and identifies $\ker\bigl(H^2(Y; k) \to H^2(X; k)\bigr)$ with $C := \operatorname{span}_k\{\Delta_{ij} : 1 \le i < j \le n\}$. Because $H^*(Y; k) = \bigwedge^* H^1(Y; k)$ is an exterior algebra (in particular all degree-$1$ squares vanish even when $\operatorname{char}(k) = 2$), $C$ is precisely the kernel of the cup product $\cup : \bigwedge^2 H^1(X; k) \to H^2(X; k)$.

*Remark on degree-$2$ surjectivity.* Notice that the argument above never requires $\cup : \bigwedge^2 H^1(X; k) \to H^2(X; k)$ to be surjective—and indeed it is **not** surjective for $n \ge 3$! For example, over $\mathbb{Q}$ at $n=3$, the quadratic quotient $\bigwedge^2 H^1 / C$ has dimension $\binom{6}{2} - 3 = 12$, whereas $b_2(\operatorname{Conf}(E,3)) = 14$ (more generally, $b_2(\operatorname{Conf}(E,n)) = 2\binom{n}{3} + 3\binom{n}{2} + n$ by [Pagaria, Cor. 2.9], while the decomposable cup image has dimension $3\binom{n}{2} + n$). Thus the stronger full-$H^2$ generation assertion in [Suciu, Prop. 22.3] (and its invocation in the proof of Prop. 22.10) should not be imported; the first Koszul module depends only on the image of the dual cup map, on which extra indecomposable classes in $H^2$ vanish automatically.

Now set $f_i = u_i - u_n$ ($1 \le i \le r$) to form a basis of $U_0$, completed by $u_n$ to a basis of $U$, and write $p_i = a_i - a_n$, $q_i = b_i - b_n$. Then the elements
\[
p_i \wedge q_i = \Delta_{in} \quad (1 \le i \le r), \qquad
p_i \wedge q_j + p_j \wedge q_i = \Delta_{in} + \Delta_{jn} - \Delta_{ij} \quad (1 \le i < j \le r)
\]
form a $k$-basis of $C$ over any field $k$ (note the diagonal generators are primitive $p_i \wedge q_i$, **not** $2 p_i \wedge q_i$). Intrinsically, define the bilinear map on $V \times V$ by restricting to $L \otimes_k F$ and setting
\[
\pi : \bigwedge^2 V \longrightarrow \det L \otimes_k \operatorname{Sym}^2 F, \qquad
(l \otimes \xi) \wedge (l' \otimes \eta) \longmapsto (l \wedge l') \otimes \xi \eta.
\]
On any sum $\sum_a l_a \otimes \xi_a$, the paired cross terms cancel and diagonal terms vanish because $l_a \wedge l_a = 0$ in $\bigwedge^2 L = \det L$, so $\pi$ descends to $\bigwedge^2 V$ even in characteristic $2$. Its dual $\pi^\vee : (\det L \otimes_k \operatorname{Sym}^2 F)^\vee \to \bigwedge^2 H^1(X; k)$ has image precisely the basis above, identifying
\[
C = \det W \otimes_k \Gamma^2 U_0, \qquad \Gamma^2 U_0 := (\operatorname{Sym}^2 F)^\vee.
\]
When $\operatorname{char}(k) \ne 2$, $\Gamma^2 U_0 \cong \operatorname{Sym}^2 U_0$ via the usual symmetrization isomorphism; when $\operatorname{char}(k) = 2$ and $r = 2$, the ordinary squares $f_1^2, f_2^2, (f_1 - f_2)^2 \in \operatorname{Sym}^2 U_0$ span only a $2$-dimensional subspace, whereas the three true cup relations $\Delta_{13}, \Delta_{23}, \Delta_{12}$ remain $3$-dimensional. Working with $\pi$ and $\Gamma^2 U_0$ avoids transposing a characteristic-zero Cauchy splitting in characteristic $2$.

---

## 3. Projected Koszul Presentation and Division-Free Straightening

Let $\delta$ be the Koszul differential on $S \otimes_k \bigwedge^\bullet V$. Over any field $k$, the polynomial Koszul complex is exact in positive homological degrees, so the first Koszul module $B = \ker(\delta_1) / \delta_2(S \otimes_k C^\perp)$ (since $\operatorname{im}(\cup^\vee) = C^\perp = \ker(\pi)$) admits the exact presentation
\[
S(-1) \otimes_k \bigwedge^3 V \xrightarrow{\;(1 \otimes \pi)\delta_3\;} S \otimes_k (\det L \otimes_k \operatorname{Sym}^2 F) \longrightarrow B \longrightarrow 0.
\]
If $z \in \ker(V \to L \otimes_k F)$, then for all $v, w \in V$ we have $\pi(z \wedge v) = \pi(z \wedge w) = 0$, so $(1 \otimes \pi)\delta_3(z \wedge v \wedge w) = z \cdot \pi(v \wedge w) = 0$ in $B$. Since $\pi$ is surjective, the $2$-dimensional central subspace $\ker(V \to L \otimes_k F) = \operatorname{span}_k\{\sum_{i=1}^n x_i, \sum_{i=1}^n y_i\}$ annihilates $B$ identically—including when $\operatorname{char}(k) \mid n$, because the defining linear functional is $(1,\dots,1)$ without any division by $n$.

Factoring out these two central variables passes to $S_0 = \operatorname{Sym}(L \otimes_k F)$. Choose bases $s, t$ of $L$ and $z_1,\dots,z_r$ of $F$, and set $X_i = s \otimes z_i$, $Y_i = t \otimes z_i$, and $g_{ij} = g_{ji} = (s \wedge t) \otimes (z_i z_j)$ ($1 \le i, j \le r$). Then $\pi(X_i \wedge Y_j) = g_{ij}$ for all $i, j$ (**including $i = j$**), while $\pi(X_i \wedge X_j) = \pi(Y_i \wedge Y_j) = 0$. Evaluating $(1 \otimes \pi)\delta_3$ on all basis triples of $\bigwedge^3(L \otimes_k F)$:
- One-row triples $X_i \wedge X_j \wedge X_k$ and $Y_i \wedge Y_j \wedge Y_k$ map to $0$;
- Type $XXY$ triples $X_i \wedge X_j \wedge Y_k$ map to $X_i g_{jk} - X_j g_{ik}$;
- Type $XYY$ triples $X_k \wedge Y_i \wedge Y_j$ map to $-Y_i g_{kj} + Y_j g_{ki}$.

Thus $B$ is presented over $S_0 = k[X_1,\dots,X_r,Y_1,\dots,Y_r]$ by the generators $\{g_{ij} = g_{ji} : 1 \le i,j \le r\}$ modulo the exact linear relations
\[
X_i g_{jk} = X_j g_{ik}, \qquad Y_i g_{jk} = Y_j g_{ik} \qquad (1 \le i, j, k \le r). \tag{1}
\]

**Proof of Theorem 1.** Define the graded $S_0$-module homomorphism $\Psi : B \to \det L \otimes_k N$ by sending $g_{ij} \mapsto (s \wedge t) \otimes z_i z_j$, with $X_i \mapsto s z_i$ and $Y_i \mapsto t z_i$ acting by multiplication inside $\det L \otimes_k k[s,t,z_1,\dots,z_r]$. Every relation (1) maps to zero: $(s z_i)(z_j z_k) = (s z_j)(z_i z_k)$ and $(t z_i)(z_j z_k) = (t z_j)(z_i z_k)$. Hence $\Psi$ is a well-defined, natural $S$-module map (functorial in $L$ and $F$, hence $\mathrm{GL}(W) \times \mathrm{GL}(U_0)$-equivariant as a map of rational representations over any field $k$).

In internal degree $d \ge 0$, a spanning word in $B_d$ consists of $a$ polynomial $X$-slots, $d - a$ polynomial $Y$-slots, and $2$ unordered generator slots, each carrying a column index in $\{1,\dots,r\}$. Its image under $\Psi$ (suppressing $s \wedge t$) is $s^a t^{d-a} z_{i_1} \cdots z_{i_{d+2}}$, so $\Psi$ is surjective onto $\det L \otimes_k N_d$. Fix the row count $a$ and the multiset of $d+2$ column labels. Temporarily label the $d+2$ slots: by (1), either generator slot may swap its column label with any $X$-slot or any $Y$-slot, and the two generator slots may swap with each other by symmetry $g_{ij} = g_{ji}$. The graph of allowed transpositions on the $d+2$ slots is connected (even at $d=0$), so these transpositions generate the entire symmetric group on the slots without any averaging or scalar division. Repeated column labels cause no obstruction. Consequently, any two words mapping to the same monomial in $\det L \otimes_k N_d$ are equal in $B_d$. Because distinct monomials $s^a t^{d-a} z^\gamma$ are linearly independent in $\det L \otimes_k N_d$, $\Psi$ is injective as well as surjective, completing the proof of Theorem 1. $\square$

---

## 4. Exact Annihilator, Symbolic Powers, and Reflexivity

Suppressing the $1$-dimensional determinant line $\det L$, let $R' = k[s z_i, t z_i : 1 \le i \le r] \subset k[s, t, z_1, \dots, z_r]$ be the image of $S_0 \to k[s,t,z_1,\dots,z_r]$ sending $X_i \mapsto s z_i$, $Y_i \mapsto t z_i$. Its kernel is precisely $I_2(M_0)$ generated by $X_i Y_j - X_j Y_i$ ($1 \le i < j \le r$): within fixed row counts $(a,b)$, these $2 \times 2$ minors exchange column labels across opposite rows while commutativity permutes within each row, connecting every monomial fiber. Under the surjection $S \twoheadrightarrow S_0$ mapping $x_i \mapsto X_i$, $y_i \mapsto Y_i$ ($i \le r$) and $x_n \mapsto -\sum_{i=1}^r X_i$, $y_n \mapsto -\sum_{i=1}^r Y_i$, any $2 \times 2$ minor of $M$ involving column $n$ is a linear combination of the minors of $M_0$ modulo $(\sum x_i, \sum y_i)$. Hence the preimage of $I_2(M_0)$ in $S$ is precisely $J = (\sum x_i, \sum y_i) + I_2(M)$. Because $N$ is a nonzero $R'$-submodule of the polynomial domain $k[s,t,z_1,\dots,z_r]$, $\operatorname{Ann}_{R'}(N) = 0$, proving $\operatorname{Ann}_S(B) = J$ scheme-theoretically (with no embedded component at the origin) and identifying $R = S/J \cong R'$.

The exponent monoid of $R'$ consists of all $(a,b;\gamma) \in \mathbb{Z}_{\ge 0}^2 \times \mathbb{Z}_{\ge 0}^r$ with $a + b = |\gamma|$, which is saturated in its generated lattice of rank $r + 1 = n$. Thus $R$ is a normal domain of Krull dimension $n$.

Let $P = (\bar{x}_1,\dots,\bar{x}_n) \subset R$, corresponding in $R'$ to all sums of balanced monomials with $s$-exponent $\ge 1$. Since $R'/P \cong k[t z_1, \dots, t z_r]$ is a polynomial ring of dimension $r = n - 1$, $P$ is a height-one prime. For any $h \ge 1$, a balanced monomial $s^a t^b z^\gamma$ with $a \ge h$ satisfies $|\gamma| = a + b \ge h$, so one can choose $h$ column variables to pair with $s^h$, showing $P^h$ consists precisely of all polynomials in $R'$ of $s$-order $\nu_s \ge h$. Because $\nu_s$ is additive on nonzero products in $k[s,t,z_1,\dots,z_r]$ and every element of $R' \setminus P$ has $\nu_s = 0$, contracting $P^h R'_P$ back to $R'$ leaves $P^h$ unchanged. Thus $P^{(h)} = P^h$ for all $h \ge 1$ (a direct proof of this special case of Bruns–Vetter's determinantal primary-powers theorem [Bruns–Vetter, Cor. 7.10(b), Cor. 9.18]). Moreover, multiplying by $s^2$ maps $N_d$ isomorphically onto $(P^2)_{d+2}$, giving $B \cong P^2(2)$ as graded $S$-modules (note that fixing the row prime $P$ breaks full $\mathrm{GL}(W)$-equivariance while retaining the graded $S$-module isomorphism). Since $P^{(2)} = R \cap P^2 R_P$ is divisorial in the normal domain $R$, $B$ is torsion-free and reflexive of rank one over $R$ (when $n = 2$, $r = 1$, $R \cong k[s z_1, t z_1]$ is a polynomial plane and $P = (s z_1)$ is principal, so $B$ is free of rank one over $R$).

---

## 5. Hilbert Series, Local Cohomology, and Linear Free Resolution

From Theorem 1, $\dim_k B_d = (d+1)\binom{d+n}{n-2}$ for all $d \ge 0$. Setting $A(t) = \sum_{d \ge 0} \binom{d+n}{n-2} t^d = t^{-2}\bigl[(1-t)^{-(n-1)} - 1 - (n-1)t\bigr]$, applying $\frac{d}{dt}(t \cdot)$ gives
\[
H_B(t) = \sum_{d \ge 0} (d+1)\binom{d+n}{n-2} t^d = \frac{(1-t)^n - 1 + nt}{t^2 (1-t)^n} = \frac{\sum_{j=0}^{n-2} (-1)^j \binom{n}{j+2} t^j}{(1-t)^n}.
\]

For $r = n-1 \ge 2$, let $Z = \mathbb{P}(W) \times \mathbb{P}(U_0)$ with Segre polarization $\mathcal{O}(1,1)$. Since $H^0(Z, \mathcal{O}(d, d+2)) = 0$ for $d < 0$, $N$ is the complete graded section module $\bigoplus_{d \in \mathbb{Z}} H^0(Z, \mathcal{O}(d, d+2))$. Consequently $H^0_{\mathfrak{m}}(N) = H^1_{\mathfrak{m}}(N) = 0$ and $H^{j+1}_{\mathfrak{m}}(N)_d \cong H^j(Z, \mathcal{O}(d, d+2))$ for all $j \ge 1$. By the Künneth formula on $\mathbb{P}^1 \times \mathbb{P}^{r-1}$:
- $H^1(\mathbb{P}^1, \mathcal{O}(d)) \otimes H^0(\mathbb{P}^{r-1}, \mathcal{O}(d+2))$ is nonzero precisely at $d = -2$ (where it is $1$-dimensional), giving $H^2_{\mathfrak{m}}(N) \ne 0$ concentrated in degree $-2$;
- $H^0(\mathbb{P}^1, \mathcal{O}(d)) \otimes H^{r-1}(\mathbb{P}^{r-1}, \mathcal{O}(d+2))$ requires simultaneously $d \ge 0$ and $d+2 \le -r$, which is impossible;
- $H^1(\mathbb{P}^1, \mathcal{O}(d)) \otimes H^{r-1}(\mathbb{P}^{r-1}, \mathcal{O}(d+2))$ lies in cohomological degree $j = r$ (so $H^{r+1}_{\mathfrak{m}}(N)_d$) and requires $d \le -r - 2$.

Hence $\operatorname{depth}_S(B) = 2$ and $\operatorname{reg}_S(B) = \max_{j} (\operatorname{end} H^j_{\mathfrak{m}}(N) + j) = \max(-2+2, -r-2+r+1) = 0$ (consistent with the general Segre–Veronese regularity formula of [Cox–Materov, Thm. 1.4] and the characteristic-zero $\operatorname{Tor}$ computation of [Reiner–Roberts, Thm. 1.1] on the target Segre module). For $r = 1$ ($n = 2$), $N$ is free of rank one over $S/(\sum x_i, \sum y_i)$, which again has $\operatorname{depth}_S(B) = 2$ and $\operatorname{reg}_S(B) = 0$.

By Auslander–Buchsbaum, $\operatorname{pd}_S(B) = 2n - 2$ (and $\operatorname{pd}_{S_0}(B) = 2n - 4$). Because $B$ is generated in degree $0$ and has Castelnuovo–Mumford regularity $0$, its minimal free resolution over $S$ is purely linear ($\beta_{i,j}^S(B) = 0$ for $j \ne i$). Comparing coefficients in
\[
(1-t)^{2n} H_B(t) = t^{-2}\bigl[(1-t)^{2n} - (1-t)^n + nt(1-t)^n\bigr] = \sum_{i=0}^{2n-2} (-1)^i \beta_{i,i}^S(B)\, t^i
\]
yields $\beta_{i,i}^S(B) = \binom{2n}{i+2} - \binom{n}{i+2} - n\binom{n}{i+1}$ for $0 \le i \le 2n-2$, proving Corollary 2. $\square$

---

## 6. Prior Counterexamples and Direct Verification for Conjecture 12.24

Suciu's Conjecture 12.24 (`arXiv:2604.24986v2`, §12) asks whether, for any finite-dimensional nilpotent Lie algebra $\mathfrak{g}$, the annihilator scheme $\operatorname{Spec}(S/\operatorname{Ann}_S \mathfrak{B}_1(H^*(\mathrm{CE}(\mathfrak{g}))))$ is (i) reduced and (ii) supported on a union of linear subspaces (where the nontrivial content of (ii) is that its irreducible components are linear, i.e. a **finite** union of linear subspaces; literally any homogeneous cone is trivially an arbitrary union of lines).

Over a field of characteristic $0$, every subspace $C \subseteq \bigwedge^2 T$ of a finite-dimensional vector space $T$ occurs as the degree-$1$ cup-product kernel of $H^*(\mathrm{CE}(\mathfrak{g}))$ for a finite-dimensional $2$-step nilpotent Lie algebra $\mathfrak{g}$: adjoin dual central generators $u_1,\dots,u_s$ with Chevalley–Eilenberg differential $du_j = c_j$ spanning $C$ and $dT = 0$. Then $Z^1(\mathrm{CE}(\mathfrak{g})) = T$ and $B^2(\mathrm{CE}(\mathfrak{g})) = C$, imposing no nilpotence constraint on the cup presentation. We note how existing literature already refutes both clauses in nilpotency class $2$, and record compact self-contained verifications:

1. **Failure of reducedness (crediting [Aprodu–Farkas–Raicu–Suciu, `arXiv:2512.10160`, Examples 2.1 and 3.4]).** The $6$-dimensional $2$-step nilpotent Lie algebra $\mathfrak{h}_4$ constructed in [AFRS, Example 3.4] (via its nilmanifold and Nomizu's theorem, with the nonreduced pencil of Example 2.1) already provides a counterexample to Conjecture 12.24(i) predating `2604.24986v2`. Under the basis relabeling $e_1 = a$, $e_2 = b$, $e_3 = d$, $e_4 = -c$, its Chevalley–Eilenberg differential is $du = a \wedge b$, $dv = a \wedge d + c \wedge b$ on closed degree-$1$ basis $a,b,c,d$. For a short direct verification of the annihilator ideal (not merely the Fitting scheme): with dual variables $A, B', C', D$ and dual generators $g, h$, the four projected $\delta_3$ relations read
   \[
   C' g = A h, \qquad D g = B' h, \qquad C' h = 0, \qquad D h = 0.
   \]
   Over $k[A, B']$, the quotient is free of rank $2$ on $g, h$, with commuting endomorphisms $C' = A E_{21}$ and $D = B' E_{21}$. Comparing identity and $E_{21}$ matrix entries yields the exact annihilator
   \[
   \operatorname{Ann}_S\bigl(\mathfrak{B}_1(H^*(\mathrm{CE}(\mathfrak{h}_4)))\bigr) = \bigl((C')^2,\; C' D,\; D^2,\; B' C' - A D\bigr),
   \]
   which is nonradical since $(C')^2$ annihilates the module whereas $C' g = A h \ne 0$.

2. **Failure of linear irreducible components (crediting [Măcinic–Papadima, Remarks 2.3–2.4] + [Dimca–Papadima–Suciu, Example 10.1]).** Combining [Măcinic–Papadima, `arXiv:0710.5398`, Remarks 2.3–2.4] (realizing the first resonance variety of a finite-type complex via a torsion-free finitely generated $2$-step nilpotent group) with [Dimca–Papadima–Suciu, `arXiv:0902.1250`, Example 10.1] (computing the nonlinear determinantal resonance cone for $\operatorname{Conf}(E,3)$) and Nomizu's theorem already implies the existence of a $2$-step nilpotent Lie algebra over $\mathbb{C}$ whose cohomological resonance has a nonlinear irreducible component. Using Section 2 with $r = 2$ ($\dim T = 4$, $\dim C = 3$) gives an explicit $7$-dimensional centered representative whose annihilator is the irreducible quadratic cone $(X_1 Y_2 - X_2 Y_1)$ in $4$ variables, which is not a finite union of linear subspaces over $\mathbb{C}$.

---

## References

1. A. I. Suciu, *Koszul modules, holonomy Lie algebras, and resonance of groups and CDGAs*, [arXiv:2604.24986v2](https://arxiv.org/abs/2604.24986v2) (2026), §§12, 21–22.
2. M. Aprodu, G. Farkas, C. Raicu, and A. I. Suciu, *The effective Chen ranks conjecture*, [arXiv:2512.10160](https://arxiv.org/abs/2512.10160) (2025), Examples 2.1 and 3.4.
3. R. Pagaria, *The cohomology rings of elliptic configuration spaces*, [arXiv:2005.02106](https://arxiv.org/abs/2005.02106) (2020), Corollary 2.9.
4. W. Bruns and U. Vetter, *Determinantal Rings*, Lecture Notes in Math. 1327, Springer, 1988, Corollaries 7.10(b) and 9.18.
5. V. Reiner and J. Roberts, *Minimal resolutions and the homology of matching and chessboard complexes*, J. Algebraic Combin. **11** (2000), 135–154, [doi:10.1023/A:1008728115910](https://doi.org/10.1023/A:1008728115910), Theorem 1.1.
6. D. A. Cox and E. Materov, *Tate resolutions for Segre embeddings*, Algebra Number Theory **2** (2008), 523–550, [arXiv:0711.0550](https://arxiv.org/abs/0711.0550); and *Regularity of Segre–Veronese varieties*, [arXiv:0805.4631](https://arxiv.org/abs/0805.4631), Theorem 1.4.
7. I. V. Netay, *Syzygy algebras for Segre embeddings*, Funct. Anal. Appl. **47** (2013), 210–226, [arXiv:1108.3733](https://arxiv.org/abs/1108.3733).
8. A. Măcinic and Ş. Papadima, *On the monodromy action on Milnor fibers of graphic arrangements*, Topology Appl. **156** (2009), 761–774, [arXiv:0710.5398](https://arxiv.org/abs/0710.5398), Remarks 2.3–2.4.
9. A. Dimca, Ş. Papadima, and A. I. Suciu, *Topology and geometry of cohomology jump loci*, Duke Math. J. **148** (2009), 405–457, [arXiv:0902.1250](https://arxiv.org/abs/0902.1250), Example 10.1.
10. Ş. Papadima and A. I. Suciu, *Vanishing resonance and representations of Lie algebras*, J. Reine Angew. Math. **706** (2015), 83–101, [doi:10.1515/crelle-2013-0073](https://doi.org/10.1515/crelle-2013-0073), Proposition 6.2.
