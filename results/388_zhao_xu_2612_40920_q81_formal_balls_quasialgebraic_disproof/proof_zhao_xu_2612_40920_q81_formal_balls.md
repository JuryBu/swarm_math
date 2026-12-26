# Two-point spheres do not imply quasialgebraicity of discrete formal balls

**Abstract.** We give a negative answer to Question 8.1 of Zhao and Xu. On the countable product of discrete copies of the integers we construct a complete metric whose open dyadic balls are prefix cylinders and whose dyadic spheres each consist of two points. For every nonempty finite family of positive dyadic balls, a single lexicographically maximal endpoint belongs to the union of their closed balls but to none of their open balls. The restricted formal-ball poset is therefore quasicontinuous but not quasialgebraic. The base has covering dimension zero as well as a clopen basis.

## 1. The criterion

For a metric space and a radius \(t>0\), write \(B(a,t)=\{x:d(a,x)<t\}\) and \(D(a,t)=\{x:d(a,x)\le t\}\). In particular, \(D(a,t)\) denotes a *closed metric ball*, not the topological closure of \(B(a,t)\). Given \(S=\{0\}\cup S_+\), the formal balls are pairs in \(B_S(X)=X\times S\), with \((x,r)\le (y,s)\) exactly when \(d(x,y)+s\le r\).

We use two results of Zhao and Xu [1]. For a nonempty complete metric space and a strictly decreasing null sequence of positive levels, their Theorem 4.3 characterizes quasicontinuity by compactness of all spheres at those levels. Under quasicontinuity, their Theorem 6.2(3) characterizes quasialgebraicity as follows: for each \(x\) and \(\varepsilon>0\) there is a finite family \((a_i,t_i)\), with \(t_i\in S_+\) and \(d(x,a_i)+t_i<\varepsilon\), for which
\[
x\in\bigcup_i B(a_i,t_i)=\bigcup_i D(a_i,t_i).
\tag{1}
\]
We construct a space in which the two unions are unequal for **every** nonempty finite family, without a localization constraint.

## 2. A complete metric with two-point dyadic spheres

Let \(X=\mathbb Z^{\mathbb N_0}\), \(w_n=2^{-n}\) for \(n\ge0\), and \(S_+=\{w_n:n\ge0\}\). Let \(e_n\) be the sequence with value \(1\) at \(n\) and zero elsewhere. Give \(\mathbb Z\) the bounded metric
\[
h(u,v)=\begin{cases}
0 & u=v,\\
1 & |u-v|=1,\\
3/2 & |u-v|\ge2 .
\end{cases}
\]
Indeed, in a triangle of three distinct points each side is at most \(3/2\), whereas any two sides sum to at least \(2\). For \(a,b\in X\) put \(q_i=w_i h(a_i,b_i)\), and set
\[
d(a,b)=\tfrac34\sup_{i\ge0}q_i+\tfrac14\sum_{i\ge0}q_i .
\tag{2}
\]
Both terms are finite because \(0\le q_i\le(3/2)2^{-i}\). Each satisfies the triangle inequality by that of \(h\); symmetry and separation follow coordinatewise. Thus (2) is a metric on the entire product, not just the sequences of finite support.

**Lemma.** If \(a\ne b\) and \(m\) is their first differing coordinate, then
\[
w_m\le d(a,b)\le \tfrac{15}{8}w_m.
\tag{3}
\]
Equality on the left holds exactly when \(b=a+e_m\) or \(b=a-e_m\).

**Proof.** Since both the supremum and the sum dominate \(q_m\), we have \(d(a,b)\ge q_m\ge w_m\). If equality holds, then \(q_m=w_m\) and, since the coefficient of the sum is positive, every other \(q_i\) is zero. The converse follows by substitution. For the upper bound, the supremum is at most \(3w_m/2\) and the sum is at most \((3/2)\sum_{i\ge m}w_i=3w_m\). Taking the indicated convex combination gives (3). \(\square\)

Let \(P_n(a)=\{b:b_i=a_i\text{ for }0\le i\le n\}\). The lemma gives the exact formulas
\[
 B(a,w_n)=P_n(a),\qquad
 D(a,w_n)=P_n(a)\ \dot\cup\ \{a-e_n,a+e_n\}.
\tag{4}
\]
In fact, first difference after \(n\) gives distance at most \((15/8)w_{n+1}=(15/16)w_n<w_n\); first difference before \(n\) gives distance at least \(2w_n\). At \(n\), equality is classified by the lemma. The coincident point \(a\) lies in both balls. This proves (4) for every center and every allowed positive radius, including \(n=0\). Because the open cylinder is clopen, its topological closure is the cylinder itself; the two additional points are on the metric sphere, not its topological boundary.

The cylinders form a clopen basis: at each depth they partition \(X\) into open balls, and their radii tend to zero. If a sequence is Cauchy, it eventually has a fixed prefix at each depth by (4). These prefixes are compatible and determine a point of the full product, to which the sequence converges, again by (4). Thus \(d\) is complete.

In particular \(X\) is zero-dimensional in the clopen-basis sense of [1, §2]. It also has covering dimension zero: for any open cover, take the prefix cylinders of shortest sufficient length along each branch that are contained in a member of the cover (allow the empty prefix). They cover, and any two distinct chosen cylinders are disjoint, since nested ones would contradict shortest length. This gives an open refinement of order one. For a finite cover these disjoint cylinders can also be grouped according to the first cover member containing them, giving a finite disjoint open refinement.

## 3. The escaping endpoint

Order \(X\) lexicographically, giving earlier coordinates priority. For each \(a,n\), every \(z\in B(a,w_n)\) satisfies
\[
 z<_{\mathrm{lex}}a+e_n.
\tag{5}
\]
Indeed, \(z\) agrees with \(a+e_n\) before \(n\), and \(z_n=a_n<a_n+1\).

**Theorem.** The base \((X,d)\) is complete and zero-dimensional, and for every center and every positive admissible radius \(r\in S_+\) the sphere \(C(a,r)=\{x:d(a,x)=r\}\) has exactly two points (while at radius \(0\) the open ball is empty and the sphere is the singleton \(\{a\}\)), yet \(B_S(X)\) is quasicontinuous and not quasialgebraic.

**Proof.** Given any nonempty finite family \((a^j,w_{n_j})\), take
\[
 p=\max\nolimits_{\rm lex}\{a^j+e_{n_j}:j\}.
\]
The maximum is attained, so (4) puts \(p\) on one of its metric spheres. For each \(j\), (5) places every point of the \(j\)-th open ball strictly below its right endpoint and therefore strictly below \(p\). Therefore \(p\in\bigcup_j D(a^j,w_{n_j})\setminus\bigcup_j B(a^j,w_{n_j})\). No finite family witnesses (1), at any point or scale. By (4) all spheres at positive admissible levels are finite, hence compact. The two cited criteria give the assertions about \(B_S(X)\). (Adding zero-radius balls leaves every open-ball union unchanged and cannot remove the witness \(p\), so by [1, Corollary 3.3(5)] no nonempty finite subset of \(B_S(X)\) is even way below itself.) \(\square\)

Neither positive special case in [1] applies. Every cylinder contains points with arbitrarily many different integer values at its next coordinate, pairwise separated by at least the next weight; no neighborhood can be contained in a compact set. The metric is not ultrametric: \(0,e_n,2e_n\) have successive distances \(w_n,w_n\) but endpoint distance \(3w_n/2\). Finally, the order used in (5) is not a claim of an additive real-valued distance calibration. In fact the metric is bounded by \(15/8\), so uniformly iterating a fixed positive increment of a real 1-Lipschitz function would be impossible. The escape is an order comparison, not the construction of a geodesic.

## Reference

[1] Chongyun Zhao and Xiaoquan Xu, *Finite approximation and quasicontinuity of formal balls with discrete radii*, arXiv:2612.40920v1 (2026), Definition 2.3, Theorems 4.3, 6.2, 6.4 and 6.8, and Question 8.1. [Versioned paper](https://arxiv.org/pdf/2612.40920v1).
