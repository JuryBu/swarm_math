# A closed relation with initial but not absolute-time Hausdorff specification

## Abstract

Both existence questions in Problem 6.11 of Banič, Erceg, Jelić and Kennedy [1] have affirmative answers. A single example on a Cantor space has full domain and full range ($p_1(F)=p_2(F)=X$); its relation is the union of two graphs of continuous maps. A reset can reproduce any initial state of a prescribed block. In contrast, a block viewed in absolute time can contain two descendants whose joint position requires one more step of preparation than any tracing point has available. A return translation makes that one-step difference visible at a fixed Hausdorff scale.

## 1. The two clocks

Let $F$ be a closed subset of $X\times X$, where $(X,d)$ is a nonempty compact metric space. Write $F(x)=\{v:(x,v)\in F\}$, $F^0(x)=\{x\}$, and
$$
 F^{t+1}(x)=\bigcup_{v\in F^t(x)}F(v).
$$
Thus an iterate is the set of **all** endpoints of paths of the indicated length (cf. [4, Definition 2.8]). These sets are compact by projection of the closed finite path space with fixed first coordinate. In the example below they are always nonempty. We use the Hausdorff distance on nonempty compact sets:
$$
 H(A,C)=\max\bigl\{\sup_{a\in A}d(a,C),\,\sup_{c\in C}d(c,A)\bigr\}.
$$

We follow Definitions 4.4–4.6 and Definitions 5.2–5.4 of [1]. For **Hausdorff initial specification** (HISP, [1, Definitions 5.2–5.4]), every $\varepsilon>0$ must admit an integer $N\ge1$ with the following property. Given any $n\ge1$, points $x_1,\dots,x_n$, integers $L_i\ge0$, and integer gaps $m_i\ge N$ for $1\le i<n$, set $s_1=0$ and $s_{i+1}=s_i+L_i+m_i$. Some $y\in X$ must satisfy
$$
 H(F^{s_i+j}(y),F^j(x_i))\le\varepsilon
 \quad(1\le i\le n,\ 0\le j\le L_i).
 \tag{1}
$$
For **Hausdorff specification** (HSP, [1, Definitions 4.4–4.6]), every $\varepsilon>0$ must admit an integer $N\ge1$ such that for every finite nonempty list of points $x_i$ and integer intervals $0\le k_i\le l_i$, $k_{i+1}-l_i\ge N$, some $y\in X$ satisfies
$$
 H(F^j(y),F^j(x_i))\le\varepsilon
 \quad(1\le i\le n,\ k_i\le j\le l_i).
 \tag{2}
$$
No periodicity or distinguished choice of branch is imposed. In particular, the orbit-selection specification of Raines and Tennant [2] (which selects one tracing orbit with periodic return) and the pointwise set-valued specification of Cordeiro and Pacífico [5, Definition 5.4] (which requires proximity to prescribed single target points rather than the full evolved endpoint sets $F^j(x_i)$ in the Hausdorff metric) are distinct conditions. In (1) each target restarts at a point; in (2) the target at the start of a later block has already evolved $k_i$ times.

We also note that an unpublished comment in the arXiv TeX source of [1] sketches adding $(1/2,0)$ to the graph of the tent map $f(x)=\min(2x,2-2x)$ on $[0,1]$. That closed relation $F=\Gamma(f)\cup\{(1/2,0)\}$ does not satisfy HISP (1): taking a first segment $x_1=1/2$, $L_1=1$, $\varepsilon=1/4$ forces the tracing point to be $y=1/2$ in order to approximate $F(x_1)=\{0,1\}$ within $1/4$ in Hausdorff distance (any singleton has distance at least $1/2$ from $\{0,1\}$), whence $F^2(y)=\{0\}$ and $F^t(y)=\{0\}$ for all $t\ge 2$; a second segment $x_2=2/3$, $L_2=0$ at any gap $m_1\ge 1$ then stays at distance $2/3$ from $F^{1+m_1}(y)=\{0\}$.

Regarding the projection hypothesis in [1, Problem 6.11(2)], the source TeX prints the literal formula $p_1(X)=p_2(X)=X$; since the coordinate projections are defined on $X\times X$ and the immediately preceding discussion in [1] treats $p_1(F)=p_2(F)=X$, we adopt the intended surjectivity condition $p_1(F)=p_2(F)=X$.

**Theorem.** There is a compact metric space $X$ homeomorphic to the Cantor set and a closed relation $F\subseteq X\times X$ with $p_1(F)=p_2(F)=X$ which satisfies (1) but does not satisfy (2).

## 2. The space and the relation

Let $D=\mathbb Z\cup\{\infty\}$. Put $h(\infty)=0$ and $h(a)=2^{-|a|}$ for $a\in\mathbb Z$. Set
$$
 \rho(a,b)=
 \begin{cases}0&a=b,\\ \max(h(a),h(b))&a\ne b.\end{cases}
$$
This is an ultrametric: for three distinct arguments the maximum of the two successive distances dominates both endpoint heights. Integers are isolated; a neighborhood basis at $\infty$ is given by complements of finite sets of integers. Hence $D$ is the one-point compactification of the discrete integers. Translation by $+1$ or $-1$ on the integers extends to a homeomorphism of $D$ fixing $\infty$. Importantly, $\rho(0,b)=1$ for every $b\ne0$.

Use the compact alphabet
$$
 A=\{+,-,b\}\ \sqcup\ \{r_a:a\in D\},
$$
a disjoint union of three isolated letters and a copy of $D$. Give this union the metric $d_A$ equal to $\rho(a,c)$ between reset letters $r_a,r_c$, zero on the diagonal, and one between distinct components. Let $U=A^{\mathbb N_0}$, $\sigma$ its left shift, and $X=U\times D$, with metric
$$
 d((u,a),(v,c))=
 \max\bigl(\rho(a,c),\ \sup_{j\ge0}2^{-j}d_A(u_j,v_j)\bigr).
 \tag{3}
$$
This metric induces the product topology (the tail from coordinate $q$ onward contributes at most $2^{-q}$). Thus $X$ is nonempty, compact and metrizable. It is zero-dimensional, since the factors have clopen bases, and has no isolated points, since any as yet unrestricted control coordinate can be changed. Brouwer's characterization of the Cantor set [3, §7] gives the asserted homeomorphism; it is not needed for specification.

Define the action on a single fibre point $a\in D$ by
$$
 T_+(a)=\{a+1\},\quad T_-(a)=\{a-1\},\quad
 T_b(a)=\{\infty,0\},\quad T_{r_c}(a)=\{c\},
$$
with $\infty\pm1=\infty$. For sets, take unions of the point images. Now define
$$
 F((u,a))=\{\sigma u\}\times T_{u_0}(a).
 \tag{4}
$$
For closedness, select either $0$ or $\infty$ as the output on the fork letter $b$, keeping the other outputs as specified. Each selection is a continuous self-map: the four control pieces are clopen, the translations and the shift are continuous, and on the reset piece the parameter is extracted by the homeomorphism $r_c\mapsto c$. Their graphs are closed, so their union $F$ is closed. Every point has an image. Every $(v,c)$ has a preimage, for instance $(r_c v,\infty)$, with the reset letter prepended to $v$. This proves both projection equalities $p_1(F)=p_2(F)=X$.

For $x=(u,a)$, let $S_0=\{a\}$ and $S_{t+1}=T_{u_t}(S_t)$. Induction in (4) gives
$$
 F^t(x)=\{\sigma^t u\}\times S_t. \tag{5}
$$
In particular the control is common to all branches. The possible fibre sets are singletons and pairs $\{\infty,z\}$ for integers $z$: a reset yields a singleton, a fork replaces the whole fibre by $\{\infty,0\}$, and a translation acts on both members.

## 3. Initial specification

Fix $\varepsilon>0$. Choose $q\ge1$ with $2^{-q}\le\varepsilon$, and take $N=q+1$. Given the data of (1), write $x_i=(u^i,a_i)$. Build a control $v$ as follows. At indices $s_i,\ldots,s_i+L_i+q-1$ copy the first $L_i+q$ letters of $u^i$. For every $i>1$, prescribe $v_{s_i-1}=r_{a_i}$. These prescriptions are disjoint: the copied interval for block $i$ ends at most at $s_{i+1}-2$. Fill unused coordinates with $+$, and take $y=(v,a_1)$.

At time $s_i$ the fibre set for $y$ equals $\{a_i\}$, by its initial condition for $i=1$ and by the preceding reset otherwise. For $0\le j\le L_i$ the first $j$ transitions in the block agree exactly with the target transitions, so (5) gives identical complete fibre sets. Moreover the two current control tails agree for at least $q$ letters, even at $j=L_i$. Pair each fibre point with the same fibre point in the other iterate; this works in both directions, at distance at most $2^{-q}$ by (3). This proves (1), including blocks of length zero.

## 4. Failure at absolute times

Take $\varepsilon=1/2$. Fix any proposed gap $N$ and put $K=\max(2,N)$. Use two observation intervals,
$$
 [0,0]\qquad\text{and}\qquad[K,2K-1].
$$
Choose $x_1$ with first control letter $r_0$, and $x_2$ with control beginning with one $b$, then $K-1$ copies of $+$, then $K-1$ copies of $-$. Subsequent controls and initial fibre coordinates can be arbitrary. At time $K$ the fibre for $x_2$ is $\{\infty,K-1\}$; at time $2K-1$ it is $\{\infty,0\}$.

Suppose that $y=(v,a)$ traced both blocks. By the contribution of the zeroth control coordinate in (3), tracing at time zero forces $v_0$ to be a reset letter (in fact $v_0=r_0$ since $\rho(c,0)=1$ for $c\ne 0$). More generally, (5) and nonemptiness show that if two current controls have zeroth letters in distinct components of $A$, every cross-distance is at least one. Applying this to the second block forces $v_t=-$ for $K\le t\le 2K-2$.

The fibre of $y$ at time 1 is a singleton. If it is still a singleton at time $K$, the $K-1$ forced translations preserve that cardinality. Otherwise it is a pair $\{\infty,z\}$. To have such a pair at time $K$, the last non-translation among $v_0,\ldots,v_{K-1}$ must be a fork at some time $s\ge1$. This fork makes the integer member zero at time $s+1$; at most $K-1-s\le K-2$ unit translations follow. Thus $z\le K-2$. At time $2K-1$ the integer member is $z-(K-1)\le-1$.

The target fibre at the terminal time meets both $\{0\}$ and $D\setminus\{0\}$. The candidate fibre misses at least one: it is a singleton, or else it consists of $\infty$ and a negative integer. The two parts of this partition are $\rho$-distance one apart. A target point in the missing part therefore has distance at least one from the entire candidate iterate, contradicting (2). The intervals have gap $K\ge N$, and the same $\varepsilon$ works for every $N$. This finishes the proof.

## References

[1] I. Banič, G. Erceg, I. Jelić and J. Kennedy, “Specification in Mahavier systems via closed relations,” *Topology and its Applications* **381** (2026), 109742. [DOI](https://doi.org/10.1016/j.topol.2026.109742); [arXiv:2507.01155v1](https://arxiv.org/abs/2507.01155v1), Problem 6.11.

[2] B. E. Raines and T. Tennant, “The specification property on a set-valued map and its inverse limit,” *Houston Journal of Mathematics* **44** (2018), 665–677. [arXiv:1509.08415](https://arxiv.org/abs/1509.08415).

[3] A. S. Kechris, *Classical Descriptive Set Theory*, Graduate Texts in Mathematics 156, Springer-Verlag, New York, 1995. [DOI](https://doi.org/10.1007/978-1-4612-4190-4).

[4] I. Banič, G. Erceg, S. Greenwood and J. Kennedy, “Transitivity of closed relations,” [arXiv:2209.07605](https://arxiv.org/abs/2209.07605), Definition 2.8.

[5] W. Cordeiro and M. J. Pacífico, “Continuum-wise expansiveness and specification for set-valued functions and topological entropy,” [arXiv:1510.07615](https://arxiv.org/abs/1510.07615), Definition 5.4.
