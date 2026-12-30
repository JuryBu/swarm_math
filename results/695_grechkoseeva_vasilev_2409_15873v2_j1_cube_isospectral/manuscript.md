# A metabelian group with the element orders of the cube of the first Janko group

## Abstract

The direct cube of the first Janko group is not recognizable by spectrum. We construct infinitely many pairwise nonisomorphic metabelian groups with precisely its element orders. The construction realizes the orders using three lines in each of three elementary abelian groups of rank two. In particular no nonsolvable composition factor is needed.

## 1. The target spectrum

Write $\omega(X)$ for the set of orders of elements of a finite group $X$. A finite group $X$ is *recognizable by spectrum* if every finite group $Y$ satisfying $\omega(Y)=\omega(X)$ is isomorphic to $X$, and *almost recognizable by spectrum* if there are only finitely many pairwise nonisomorphic finite groups $Y$ with $\omega(Y)=\omega(X)$. Li, Moghaddamfar, Vasil'ev and Wang [3, Theorem 1.2] proved that the direct square $J_1^2$ is recognizable by spectrum (and in [3, Proposition 3.4] exhibited a metabelian product of two Frobenius groups imitating the spectrum of $\mathrm{PSL}_2(q)^2$). Grechkoseeva and Vasil'ev [1, Problem 3] ask whether $J_1^3$ is recognizable by spectrum. Their Theorem 2 treats the fourth power $J_1^4$, and their Proposition 3.1 shows that almost recognizability of the cube would imply recognizability.

**Theorem.** There are infinitely many pairwise nonisomorphic finite metabelian groups $G$ with $\omega(G)=\omega(J_1^3)$.

Once a single finite group with nontrivial solvable radical is isospectral to $J_1^3$, the classical unrecognizability criterion of Mazurov and Shi [2] (specifically, duplicating an elementary abelian normal module while preserving the spectrum) yields infinitely many pairwise nonisomorphic finite groups with the same spectrum. The new contribution here is constructing a matching metabelian witness for the cube $J_1^3$ via simultaneous fixed-space incidence; we retain the elementary one-line multiplicity count in §3 so the proof remains self-contained.

Put $S=\{2,3,5\}$ and $T=\{7,11,19\}$. By [1, Lemma 1.8], the maximal element orders under divisibility in $J_1$ are $6,7,10,11,15,19$. Thus an order from a single factor contributes either one prime of $T$, or at most two primes of $S$. Conversely, every such choice occurs. The order of a tuple in a direct product is the least common multiple of its coordinate orders. It follows that for subsets $U\subseteq T$ and $D\subseteq S$ the squarefree number
$$n(U,D)=\prod_{r\in U}r\prod_{s\in D}s$$
belongs to $\omega(J_1^3)$ exactly when
$$|U|+\lceil |D|/2\rceil\leq 3.\tag{1}$$
Indeed, separate factors are required for the large primes, and the remaining factors can accommodate the small primes in pairs. No nonsquarefree orders occur. In total $\omega(J_1^3)$ consists of $54$ squarefree orders, with $13=3+9+1$ maximal elements under divisibility: the three products $30r$ ($r\in T$), the nine products $brt$ ($b\in\{6,10,15\}$ and distinct $r,t\in T$), and $7\cdot 11\cdot 19=1463$.

## 2. A diagonal action

Let $H=\prod_{s\in S}\mathbb F_s^2$, written additively. Let $E$ be the three edges of the triangle with vertex set $T$. At each $s$, assign the edges bijectively to three distinct lines in $\mathbb F_s^2$. For example, use the kernels of the linear forms $x$, $y$, and $x-y$, in the same edge order for all $s$. Denote the resulting forms by $f_{s,e}$. Distinct assigned lines intersect only in zero, also when $s=2$.

For $r\in T$ let $W_r$ consist of the maps $w:S\to E$ whose values are incident to $r$ and which are not constant. Each $W_r$ contains six maps. Set
$$B_r=\mathbb F_r[X]/(\Phi_{30}(X)),\qquad z_r=X\bmod\Phi_{30}(X).$$
For $h=(h_s)\in H$ and $w\in W_r$ put
$$k_w(h)=\sum_{s\in S}(30/s)f_{s,w(s)}(h_s)\pmod {30}.$$
This definition is independent of the chosen integer lifts and gives a homomorphism to $\mathbb Z/30\mathbb Z$. Reducing modulo each $s$ shows that $k_w(h)=0$ if and only if each $h_s$ lies on the line assigned to $w(s)$.

Take one copy of the additive group of $B_r$ for each $w\in W_r$. On this copy let $h$ act by multiplication by $z_r^{k_w(h)}$. Since $r$ is coprime to $30$, the polynomial $X^{30}-1$ is separable over $\mathbb F_r$ and its cyclotomic factors have disjoint root sets. The roots of $\Phi_{30}$ in an algebraic closure consequently have order exactly $30$. Hence $z_r^{30}=1$, and $z_r^k-1$ is a unit of $B_r$ for $0<k<30$. This argument does not assert that $B_r$ is a field.

Define $A_r=\bigoplus_{w\in W_r}B_r$, $A=\prod_{r\in T}A_r$, and $G=A\rtimes H$. Both $A$ and $H$ are abelian; in particular $G$ is metabelian. One explicit order for the construction is $900(7\cdot11\cdot19)^{48}$.

## 3. Exact element orders

Fix $h\in H$ of order $m$ and write $D=\{s:h_s\ne0\}$, so $m=\prod_{s\in D}s$. For $a\in A$ and $g=(a,h)\in G$,
$$g^m=((1+h+\cdots+h^{m-1})a,0).$$
Since $mh=0$ in $H$, we have $m k_w(h)=k_w(mh)=0\pmod{30}$, so $h^m=1$ on every summand $B_r$. On a component on which $h$ acts trivially the norm sum is multiplication by $m$, a unit modulo $r$. On every other component it is zero: multiplying the sum by the invertible operator $h-1$ gives $h^m-1=0$. Because $g$ projects onto $h\in H$ of order $m$, we have $m\mid |g|$ and $|g^m|=|g|/m$, so $|g|=m|g^m|$. It follows that the orders of elements projecting to $h$ are exactly $n(U,D)$ for the subsets $U\subseteq T$ such that for each $r\in U$ there exists $w_r\in W_r$ with
$$h_s\in\ker f_{s,w_r(s)}\quad(s\in D).\tag{2}$$
In particular, any allowable choice of prime components is attained simultaneously, by selecting a nonzero vector in one such component for each $r\in U$ and zero elsewhere, and all realized orders are squarefree.

We now determine when (2) is possible for **some** $h$ with prescribed support $D$.

* For $U=\varnothing$, there is no condition. For $U=\{r\}$, fix any mixed word $w_r$ and choose a nonzero vector on its line for each $s\in D$. Thus every $D$ is possible in both cases.
* Suppose $U=\{r,t\}$. At every $s\in D$ the nonzero vector $h_s$ can lie on only one assigned line. Therefore $w_r(s)=w_t(s)$ must be the unique edge $\{r,t\}$. If $D=S$ this makes both words constant, which is forbidden. Conversely, if $|D|\leq 2$, choose two coordinates containing $D$. In both words put the edge $\{r,t\}$ on these two coordinates; at the third coordinate give each word its other incident edge. Choose nonzero $h_s$ on the shared line for $s\in D$, and zero off $D$. This realizes (2).
* If $U=T$, no edge is incident to all three vertices. Thus no coordinate with $h_s\ne0$ is possible. For $D=\varnothing$ take $h=0$ and use all three primary summands of $A$.

These are exactly the four cases of (1). This proves the spectral equality $\omega(G)=\omega(J_1^3)$. The group $G$ is solvable and hence not isomorphic to $J_1^3$. As noted in §1, Mazurov--Shi module duplication [2] immediately produces infinitely many pairwise nonisomorphic metabelian examples; explicitly, replacing every $B_r$ component by $t$ copies for any positive integer $t\ge1$ leaves (2) unchanged and yields $|G_t|=900(7\cdot11\cdot19)^{48t}$. This proves the theorem.

## References

1. M. A. Grechkoseeva and A. V. Vasil'ev, On finite groups isospectral to groups with abelian Sylow 2-subgroups, *Siberian Electronic Mathematical Reports* **22** (2025), no. 1, 169–178. DOI: 10.33048/semi.2025.22.013. arXiv:2409.15873v2.
2. V. D. Mazurov and W. J. Shi, A criterion of unrecognizability by spectrum for finite groups, *Algebra and Logic* **51** (2012), no. 2, 160–162. DOI: 10.1007/s10469-012-9179-4.
3. T. Li, A. R. Moghaddamfar, A. V. Vasil'ev and Z. Wang, On recognition of the direct squares of the simple groups with abelian Sylow 2-subgroups, *Ricerche di Matematica* **74** (2025), no. 1, 61–78. DOI: 10.1007/s11587-024-00847-8.
