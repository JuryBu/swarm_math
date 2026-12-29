# Octahedral norms from the super alternative Daugavet property

## Abstract

We prove that the norm of every infinite-dimensional real or complex Banach space with the super alternative Daugavet property is octahedral. In particular, the given norm is $2$-rough. This gives an affirmative answer to Question 6.1 of Langemets, Lõo, Martín, Perreau and Rueda Zoca. The difficulty is that a near-norming evaluation supplied by the hypothesis may have a different phase for every prescribed dual neighborhood. We retain previously attained lower bounds under weak perturbation, average over finitely many scalar rotations, and pass from weighted estimates to simultaneous estimates by successive refinement of the dual neighborhoods. As an immediate consequence of octahedrality, we also recover the theorem of Lõo and Perreau that every infinite-dimensional space with the super alternative Daugavet property contains an isomorphic copy of $\ell_1$.

## 1. The assertion

Let $\mathbb K=\mathbb R$ or $\mathbb C$, and let $\mathbb T$ be its group of scalars of modulus one. We use $B_X,S_X$ for the closed unit ball and unit sphere. A Banach space $X$ has the **super alternative Daugavet property** if, for every $x\in S_X$ and every relatively weakly open $W\subset B_X$ meeting $S_X$,
\[
 \sup_{z\in W}\max_{\theta\in\mathbb T}\|x+\theta z\|=2 .
\]
For infinite-dimensional $X$, every nonempty relatively weakly open subset of $B_X$ meets $S_X$: in a basic neighborhood of a point one can move along a nonzero common kernel of its finitely many defining functionals until reaching the sphere.

**Theorem.** If $X$ is infinite dimensional and has the super alternative Daugavet property, then for every finite-dimensional subspace $F\subset X$ and every $\varepsilon>0$ there exists $v\in S_X$ such that
\[
 \|u+v\|\ge(1-\varepsilon)(\|u\|+1)\qquad(u\in F).
\]
Furthermore, for every $x\in X$,
\[
 \limsup_{0<\|h\|\to0}
 \frac{\|x+h\|+\|x-h\|-2\|x\|}{\|h\|}=2 .
\]

These are statements about the **given norm**, not an equivalent renorming. For the roughness quotient, the case $x=0$ is identically $2$, while any nonzero $x\in X$ reduces to the unit vector $x/\|x\|\in S_X$ by replacing $h$ with $h/\|x\|$. We establish the stronger global finite-dimensional octahedrality assertion first and deduce $2$-roughness directly over both scalar fields; for a fixed norm, octahedrality implies $2$-roughness, whereas the converse fails in general (for instance, $\ell_1\oplus_2\ell_1$ is $2$-rough in both scalar fields yet not octahedral), so Question 6.1 of [1] should not be read as asserting a general equivalence between these two given-norm properties. Likewise, Godefroy's classical characterization [9] relates to the existence of an equivalent octahedral renorming rather than proving that a given norm is octahedral; the distinction between a single weak-star slice and convex combinations of such slices is essential here [2, 3].

## 2. Absolute values on weak neighborhoods

Write $E=\operatorname{ext}B_{X^*}$, with its relative weak-star topology. For nonempty open $U\subset E$ put
\[
 p_U(z)=\sup_{f\in U}\operatorname{Re}f(z),\qquad z\in B_X .
\]
This is a weakly lower semicontinuous function with values in $[-1,1]$. The set $\lambda U$ is open in $E$ and $p_{\lambda U}(z)=p_U(\lambda z)$ for $\lambda\in\mathbb T$; our dual consists of linear functionals.

**Lemma 1.** For every such $U$ and every $0<\eta<1$, the set
\[
 G(U,\eta)=\{z\in B_X:\text{ some }f\in U\text{ satisfies } |f(z)|>1-\eta\}
\]
is relatively weakly open and dense in $B_X$.

*Proof.* Openness follows by taking a union over $f$. Choose $f_0\in U$. There is a weak-star slice
\[
 S=\{f\in B_{X^*}:\operatorname{Re} f(x)>1-a\},\qquad x\in S_X,\ a>0,
\]
with $S\cap E\subset U$. Indeed, take a relative weak-star neighborhood $O$ of $f_0$ in the dual ball such that $O\cap E\subset U$. The compact set $B_{X^*}\setminus O$ does not have $f_0$ in its closed convex hull, by the converse to the Krein–Milman theorem applied to that hull: $f_0$, if in it, would still be an extreme point. Weak-star separation gives the stated slice (and the case $O=B_{X^*}$ is immediate).

For any nonempty relatively weakly open $W\subset B_X$ choose $0<\delta<\min(a,\eta)$. The hypothesis gives $z\in W$ and $\theta\in\mathbb T$ with $\|x+\theta z\|>2-\delta$. The face of norming functionals for $x+\theta z$ contains an extreme point $f$ of the dual ball. Since the real parts of $f(x)$ and $\theta f(z)$ are each at most one, both exceed $1-\delta$. Hence $f\in S\cap E$ and $z\in G(U,\eta)$. $\square$

The corresponding density argument with primal slices is familiar from the ordinary alternative Daugavet property [4, Proposition 4.2]. For a single primal weakly open set $W$, the same extreme-point slice and absolute-value incidence step appears in He [8, Section 3, Lemmas 3–4] (where a single functional simultaneously witnesses multiple primal weakly open sets to address [1, Question 6.2]). We include this brief self-contained proof because Sections 3–4 require intersecting finitely many sets $G(U_i,\eta)$ with a weak neighborhood and rotating by a finite phase net to obtain one vector $z$ witnessing positive real parts simultaneously across arbitrarily many prescribed dual open sets $U_i$.

## 3. From weighted to simultaneous estimates

For $0\le r\le1$ let $H(r)$ denote the following assertion: for every finite nonempty list of nonempty open sets $U_1,\ldots,U_n\subset E$ and every $\eta>0$, there is $z\in B_X$ with
\[
 p_{U_i}(z)>r-\eta\qquad(1\le i\le n).
\]
Repetitions and different rotations of the same open set are allowed.

The next argument is the positive-orthant form of the squared-distance method in approachability [5]. The successive restrictions of the open sets are needed because the support functions themselves are convex, not concave.

**Lemma 2.** Suppose $0\le c\le1$ and that, for each such list, each probability vector $w=(w_i)$, and each $\eta>0$, some $z\in B_X$ satisfies
\[
 \sum_i w_i p_{U_i}(z)>c-\eta.
\]
Then $H(c)$ holds.

*Proof.* Fix the original sets, choose $0<\delta<1/4$, and write $b=c-2\delta$. Beginning with $U_i^0=U_i$ and $D_i^0=0$, run $N$ rounds. At round $j$, take weights proportional to $(D_i^{j-1})_+=\max(D_i^{j-1},0)$, or arbitrary probability weights if all these numbers vanish. On the current open sets $U_i^{j-1}$ use the hypothesis with accuracy $\delta/2$ to find $z_j$. By the definition of the suprema one can choose real $a_{ij}\in[-1,1]$ and nonempty open $U_i^j\subset U_i^{j-1}$ with
\[
 \sum_i w_i a_{ij}\ge b,\qquad
 \operatorname{Re} f(z_j)\ge a_{ij}\quad(f\in U_i^j).
\]
For example, choose a functional within $\delta/2$ of each supremum and restrict to a neighborhood on which its real evaluation decreases by less than $\delta/2$, cutting the lower bound off at $-1$ when needed.

Set $D_i^j=D_i^{j-1}+b-a_{ij}$. For real $d,t$ we have
$(d+t)_+^2\le d_+^2+2d_+t+t^2$. The linear terms in the sum of these inequalities are nonpositive by our choice of weights, even in the all-zero case. Since $|b-a_{ij}|\le2$, induction gives
\[
 \sum_i ((D_i^N)_+)^2\le 4nN .
\]
Choose one $f_i\in U_i^N$ for each $i$. Nesting means that this same $f_i$ witnesses all its earlier lower bounds. Thus $z=N^{-1}\sum_{j=1}^N z_j\in B_X$ satisfies
\[
 p_{U_i}(z)\ge \operatorname{Re} f_i(z)
 \ge N^{-1}\sum_{j=1}^N a_{ij}
 \ge c-2\delta-2\sqrt{n/N}\quad(1\le i\le n).
\]
First choose $\delta$ small and then $N$ large. $\square$

## 4. Improving the common lower bound

**Lemma 3.** If $0\le r<1$ and $H(r)$ holds, then $H(c)$ holds for some $c>r$.

*Proof.* Choose $r<b<1$. Compactness of $\mathbb T$ gives a nonempty finite set $A\subset\mathbb T$ such that for every $s\in\mathbb T$ there is $\lambda\in A$ with $\operatorname{Re}(\lambda s)\ge b$. Let $m=|A|$ and $c=r+(b-r)/m$.

Fix $U_1,\ldots,U_n$, weights $w_i\ge0$ summing to one, and $0<\delta<1$. Apply $H(r)$ to the finite list $\lambda U_i$, $i=1,\ldots,n,\ \lambda\in A$. The set
\[
 W=\{z\in B_X:p_{U_i}(\lambda z)>r-\delta
       \text{ for all }i,\lambda\}
\]
is therefore nonempty; it is relatively weakly open by lower semicontinuity. By Lemma 1 and finite intersection of open dense sets there is $z\in W\cap\bigcap_iG(U_i,\delta)$. For each $i$ choose $g_i\in U_i$ with $|g_i(z)|>1-\delta$. Some $\lambda_i\in A$ has
$\operatorname{Re}(\lambda_i g_i(z))\ge b|g_i(z)|>b-\delta$.
All the other rotations retain the lower bound $r-\delta$. Hence
\[
 \frac1m\sum_{\lambda\in A}p_{U_i}(\lambda z)>c-\delta
 \qquad(1\le i\le n).
\]
Weighting and summing these inequalities shows that for some **single** $\lambda\in A$,
$\sum_i w_i p_{U_i}(\lambda z)>c-\delta$. Lemma 2 yields $H(c)$. $\square$

Since $H(0)$ holds with $z=0$, the set of admissible $r$ is nonempty. Its supremum is admissible by the arbitrary error in the definition of $H$. Lemma 3 forces this supremum to be one. In the real case one can use $A=\{-1,1\}$ and the improved level $(1+r)/2$. The finite-circle argument avoids any real-sign assumption in the complex case.

## 5. Proof of the theorem and consequences

Given a nonzero finite-dimensional $F$, take a finite $\delta$-net $x_1,\dots,x_n$ in $S_F$, where $0<\delta<1/4$. The sets $U_i=\{f\in E:\operatorname{Re}f(x_i)>1-\delta\}$ are nonempty, since a norming face contains an extreme point. By $H(1)$ choose $z\in B_X$ and $f_i\in U_i$ with $\operatorname{Re} f_i(z)>1-\delta$ for all $i$. For $v=z/\|z\|$ the same inequalities hold. If $u=ts\in F$ with $s\in S_F,\ t\ge0$, choose $x_i$ within $\delta$ of $s$. Then
\[
 \|u+v\|\ge\operatorname{Re} f_i(ts+v)>
 t(1-2\delta)+1-\delta\ge(1-2\delta)(t+1).
\]
The zero subspace is immediate. This proves octahedrality.

For roughness, the case $x=0$ is immediate and any nonzero $x\in X$ reduces by homogeneity to $x\in S_X$. Fix $x\in S_X$ and apply the preceding argument to the two unit vectors $x,-x$ with $\delta=t^2$, $0<t<1/2$. The resulting $v_t\in S_X$ admits functionals $f_1,f_2\in B_{X^*}$ satisfying $\operatorname{Re}f_1(x)>1-t^2$, $\operatorname{Re}f_1(v_t)>1-t^2$, $\operatorname{Re}f_2(-x)>1-t^2$, and $\operatorname{Re}f_2(v_t)>1-t^2$. Evaluating $x+tv_t$ at $f_1$ and $-x+tv_t$ at $f_2$ gives $\|x\pm t v_t\|\ge (1+t)(1-t^2)$. Substituting $h=t v_t$ yields a lower limit of $2$ for the difference quotient along these choices, while the triangle inequality bounds it above by $2$. This proves the second assertion in both scalar fields. $\square$

We also recover, from octahedrality, the affirmative answer of Lõo and Perreau [6, Theorem 2.4] to the first part of [1, Question 6.6] (subsequently cited in [7, Section 1]): starting with a unit vector, adjoin unit vectors successively using octahedrality on the spans already chosen with errors $\varepsilon_j$ such that $\prod_j(1-\varepsilon_j)>0$. By homogeneity the resulting lower bound on every finite scalar combination is this product times the sum of the moduli of its coefficients; the matching upper bound is the triangle inequality. Thus $X$ contains an isomorphic copy of $\ell_1$, without invoking the convex point of continuity property of the dual.

## References

1. J. Langemets, M. Lõo, M. Martín, Y. Perreau and A. Rueda Zoca, [The super Alternative Daugavet property for Banach spaces](https://doi.org/10.1017/S0013091525101168), *Proc. Edinb. Math. Soc.* **69** (2026), 471–499 ([arXiv:2504.07631v2](https://arxiv.org/abs/2504.07631v2)).
2. J. Becerra Guerrero, G. López-Pérez and A. Rueda Zoca, [Octahedral norms and convex combination of slices in Banach spaces](https://doi.org/10.1016/j.jfa.2013.09.004), *J. Funct. Anal.* **266** (2014), 2424–2435.
3. R. Haller, J. Langemets and M. Põldvere, [On duality of diameter 2 properties](https://arxiv.org/abs/1311.2177), *J. Convex Anal.* **22** (2015), 465–483.
4. A. Avilés, V. Kadets, M. Martín, J. Merí and V. Shepelska, [Slicely countably determined Banach spaces](https://doi.org/10.1090/S0002-9947-10-05038-5), *Trans. Amer. Math. Soc.* **362** (2010), 4871–4900.
5. D. Blackwell, [An analog of the minimax theorem for vector payoffs](https://doi.org/10.2140/pjm.1956.6.1), *Pacific J. Math.* **6** (1956), 1–8.
6. M. Lõo and Y. Perreau, *On the super Alternative Daugavet property and isomorphic copies of $\ell_1$*, [arXiv:2603.12947v1](https://arxiv.org/abs/2603.12947v1) (2026), Theorem 2.4.
7. A. Ribeiro and D. L. Rodríguez-Vidanes, *Unconditional bases and the super Alternative Daugavet property*, [arXiv:2607.12880v2](https://arxiv.org/abs/2607.12880v2) (2026), Section 1.
8. Z. He, *Super Alternative Daugavet property and strong regularity*, WRS-P002537-v1, [doi:10.5281/zenodo.24800711](https://doi.org/10.5281/zenodo.24800711) (2026), Section 3, Lemmas 3–4.
9. G. Godefroy, [Metric characterization of first Baire class linear forms and octahedral norms](https://doi.org/10.4064/sm-95-1-1-15), *Studia Math.* **95** (1989), 1–15.
