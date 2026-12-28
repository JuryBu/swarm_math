# Radical layers of the hyperoctahedral descent algebra in characteristic two

**Abstract.** Let \(R\) be the radical of Solomon's descent algebra of type \(B_n\) over a field of characteristic two. We prove uniformly for all \(n\ge1\) that \(R^m\) has as basis the Solomon elements whose defining sets omit at least \(m\) simple reflections. This answers Conjecture 4.4 of Erdmann and Lim. The reverse inclusion follows from an integral unitriangular basis: order compositions by their total size, rather than by their number of parts. A coatom can place its whole ordinary block inside the hyperoctahedral block of the second factor in exactly one way. We also give the action of the degree-one generators on the associated graded algebra.

## 1. Two statistics on parabolics

Write \(W=B_n\) for the signed permutations of \(\{1,\ldots,n\}\), extended by \(w(-i)=-w(i)\). Let \(s_0\) change the sign of \(1\), and let \(s_i\), \(1\le i<n\), interchange \(i,i+1\) and their negatives. Set \(S=\{s_0,\ldots,s_{n-1}\}\). For \(J\subseteq S\) write \(W_J=\langle J\rangle\),
\[
X_J=\{w:\ell(ws)>\ell(w)\text{ for every }s\in J\},\qquad x_J=\sum_{w\in X_J}w .
\]
By Solomon's multiplication theorem [1], the \(x_J\) form an integral basis of an algebra and
\[
 x_Jx_K=\sum_{w\in X_J^{-1}\cap X_K} x_{w^{-1}Jw\cap K}. \tag{1}
\]
The same multiplication after scalar extension defines the algebra over a field \(F\).

A composition \(q=(q_1,\ldots,q_k)\) of weight \(|q|=\sum_j q_j\le n\) has positive parts and length \(k\). Allow the empty composition \(()\) of weight zero. Put \(b=n-|q|\) and omit, from \(S\), the simple reflections at positions
\[
 b,\ b+q_1,\ \ldots,\ b+q_1+\cdots+q_{k-1}.
\]
For \(k=0\) omit none. Denote the resulting \(x_J\) by \(x(q)\). This is a bijection. The standard parabolic acts as \(B_b\) on the first \(b\) positions and as an ordinary symmetric group on each successive interval of lengths \(q_j\). In particular \(x(())=1\). Let \(E_t=x((t))\), \(1\le t\le n\); its omitted reflection is \(s_{n-t}\).

**Theorem.** If \({\rm char}(F)=2\), \(A=\mathscr D_F(B_n)\), and \(R={\rm rad}(A)\), then for \(0\le m\le n+1\)
\[
 R^m=\operatorname{span}_F\{x(q):\ell(q)\ge m\},
 \qquad \ell(q)=\text{number of parts of }q.
\]
The products \(E_{q_1}\cdots E_{q_k}\) for \(\ell(q)\ge m\), \(|q|\le n\), give a second basis of that space.

Erdmann and Lim [5, Lemma 4.3, Conjecture 4.4 and Remark 4.5] established the upper inclusion and asked for the reverse, and also computed the low-rank cases \(n=2,3\) directly in [5, Lemma 4.7(i)–(ii)]. Van Willigenburg had already obtained the filtration upper bound and determined its nilpotency index \(n+1\) (as distinct from equality at every intermediate layer): in her 1996 technical report [3, Lemma 6(i), p. 8 and Theorem 3(i), p. 10], using the opposite multiplication convention (under the explicit dictionary \(x((t))x(q)\leftrightarrow B_q B_{(t)}\) for the row-read template on p. 2 of [3], with \(a_{01}=h\) and \((b_{j1},a_{j0},a_{j1})=(u_j,v_j,w_j)\)), and in her 1997 St Andrews thesis [4, §4.2, Lemma 19(i) and Theorem 14(i)] with the radical on the left.

## 2. The extremal term of a coatom product

For a list of nonnegative integers let \(P\) delete its zero entries. A comma between lists in the argument of \(P\) signifies concatenation.

**Lemma 1 (one ordinary row).** Over the integers, \(E_t x(q)\) is the sum, with one term per tuple, of
\[
 x\!\left(P(h,u_1,v_1,w_1,\ldots,u_k,v_k,w_k)\right), \tag{2}
\]
where
\[
 0\le h\le b,\qquad u_j,v_j,w_j\ge0,\quad
 u_j+v_j+w_j=q_j,\qquad h+\sum_{j=1}^k(u_j+w_j)=t .
\]
In a summand, the hyperoctahedral block has size \(b-h\).

*Proof.* This is a specialization of the Bergeron–Bergeron multiplication rule [2] (matching the row-read template of [3, p. 2] under \(x((t))x(q)\leftrightarrow B_q B_{(t)}\)). We derive it to fix the product orientation in (1). Let \(T=\{n-t+1,\ldots,n\}\) as a set of positive signed letters. The left parabolic \(H=B_{n-t}\times\mathfrak S_t\) is the setwise stabilizer of \(T\). Thus \(H\backslash W\) identifies under \(w\mapsto w^{-1}T\) with the \(t\)-subsets of signed letters containing no opposite pair. Double cosets are the orbits of the right parabolic \(W_K\) on these sets. Its first block has full sign changes and permutations, so only the number \(h\) of selected absolute positions in that block matters. In each ordinary block the three counts are positions selected negatively, unselected, and selected positively. Arbitrary permutations within that block make these counts complete orbit invariants. This gives the listed tuples, each once.

Choose the minimal double-coset representative \(d\). Since \(d\in X_K\), its window is increasing in each ordinary interval, in the order \(-n<\cdots<-1<1<\cdots<n\); the first \(b\) entries are increasing and positive if \(b>0\). (These are the adjacent ascent conditions, including the sign ascent at zero.) Membership of \(-i\) in \(d^{-1}T\) means \(d(i)\in -T\); membership of \(i\) means \(d(i)\in T\). Hence in an ordinary interval the three classes occur consecutively in the order negative, unselected, positive. In the initial block the \(h\) selected entries form a positive terminal interval.

For \(s\in K\), stabilizing \(d^{-1}T\) means \(d s d^{-1}\in H\). In this event \(d s d^{-1}\) is a simple reflection of \(H\): indeed, for \(u=d s d^{-1}\), left minimality gives \(\ell(ud)=\ell(u)+\ell(d)\), while right minimality gives \(\ell(ds)=\ell(d)+1\). Thus the stabilizing simple generators are precisely \(K\cap d^{-1}Jd\), where \(H=W_J\). They preserve the successive nonempty intervals just described, with sign changes only in the first \(b-h\) positions. At \(h=b>0\), \(s_0\) does not stabilize the all-selected first block; at \(b=0\), it is not in \(K\). Formula (1) now gives exactly (2). \(\square\)

**Lemma 2 (weight pivot).** Every term \(x(r)\) in \(E_t x(q)\) satisfies \(|r|\le |q|+t\). If \(|q|+t\le n\), there is exactly one term of that weight, namely \(x((t,q_1,\ldots,q_k))\), with coefficient one.

*Proof.* Formula (2) gives \(|r|=|q|+h\). The maximum \(h=t\) is permitted under the stated inequality. It forces \(u_j=w_j=0\), \(v_j=q_j\) for all \(j\); the resulting tuple is unique. \(\square\)

For each composition \(q\) of weight at most \(n\) write \(W(q)=E_{q_1}\cdots E_{q_k}\), including \(W(())=1\). By induction on the length, Lemma 2 gives the integral expansion
\[
 W(q)=x(q)+\sum_{|r|<|q|}c_{qr}x(r). \tag{3}
\]
Indeed the leading term from the suffix is carried to \(x(q)\); terms of strictly lower suffix weight cannot reach weight \(|q|\) even after multiplication by the first coatom. Ordering all compositions by weight therefore makes (3) unitriangular, with no tie-breaking condition at equal weights. Consequently the \(W(q)\) are a basis over \(\mathbb Z\) and remain so after any change of scalars. This assertion is about the internal product at a single rank \(n\), not the external product connecting different ranks.

## 3. The radical filtration

Let \(V_m=\operatorname{span}\{x(q):\ell(q)\ge m\}\), with \(V_0=A\) and \(V_{n+1}=0\). We include a proof of the upper bound working directly from (2).

**Lemma 3.** In characteristic two, \(E_t V_m\subseteq V_{m+1}\) for every \(t>0\).

*Proof.* Each ordinary interval contributes at least one part. A summand of (2) with exactly \(k=\ell(q)\) parts must have \(h=0\) and exactly one nonzero entry in each triple. Since \(t>0\), at least one interval is wholly selected. Toggle its sign in the first such interval. This is a fixed-point-free involution on such tuples, preserving both \(t\) and the output composition. Their contributions vanish in characteristic two. \(\square\)

*Proof of the theorem.* By (3) the coatoms generate \(A\). Lemma 3 makes \(V_1\) invariant under left multiplication by \(A\). The action on the one-dimensional quotient \(A/V_1\) is an algebra character; its kernel \(I\) is the span of the nonempty \(W(q)\), since all of these kill the quotient and the remaining basis element is the identity. Every element of \(I\) raises the \(V\)-filtration by at least one. Thus \(I^{n+1}A=0\), and \(A/I=F\); these two facts imply \(I=R\). In particular \(R^m\subseteq V_m\).

Every \(W(q)\) of length at least \(m\) is a product of at least \(m\) elements of \(R\), so belongs to \(R^m\). These elements are independent by (3) and their number equals \(\dim V_m\), by its definition in the other basis. This proves both assertions, including \(m=0,n+1\). \(\square\)

There are \(\binom{n}{m}\) possible omitted sets of size \(m\). Hence \(\dim_F R^m/R^{m+1}=\binom{n}{m}\), the Loewy length is \(n+1\), and \(R^n=F x_\varnothing\). The quotient \(A/R=F\) implies that the regular module is the projective cover of its unique simple module \(F\); each layer multiplicity equals its dimension. Applying \(\operatorname{Hom}_A(-,F)\) to \(0\to R\to A\to F\to0\) yields \(\operatorname{Ext}^1_A(F,F)\simeq (R/R^2)^*\). Thus the Ext-quiver uniformly has one vertex and precisely \(n\) loops for every \(n\ge1\) (matching the low-rank cases \(n=2,3\) previously computed in [5, Lemma 4.7(i)–(ii)]). No splitting-field hypothesis is needed.

## 4. Degree-one multiplication

Let \(v_q\) be the image of \(x(q)\) in \(R^k/R^{k+1}\), \(k=\ell(q)\), and \(D_t\) left multiplication by the image of \(E_t\). With brackets denoting indicators and coefficients read in \(F\), one has
\[
 D_t v_q=[t\le b]\,v_{(t,q)}
 +\sum_{j=1}^{k}\sum_{\substack{a+c=q_j\\a,c>0}}
 ([t=a]+[t=c]+[t=q_j])\,
 v_{(q_1,\ldots,q_{j-1},a,c,q_{j+1},\ldots,q_k)}. \tag{4}
\]
Here the first summand is absent when its index is inadmissible. To obtain exactly one additional part in (2), either \(h>0\) and all ordinary intervals are monochromatic, or \(h=0\) and exactly one ordinary interval splits into two nonempty classes. In either case a fully selected monochromatic interval cancels by the same sign toggle as in Lemma 3. In the former case this leaves \(h=t\). In the latter the two classes in the split interval may be negative/unselected, unselected/positive, or negative/positive, consuming \(a,c,a+c\) selections respectively. This gives (4), including equal-part cancellations.

The classes of the words of length \(k\) form a basis in degree \(k\) by the theorem. In particular the degree-one classes generate the graded algebra, so the operators (4), acting on the space with basis \(v_q\), generate its faithful left regular representation (with the identity adjoined). As a consistency check with [5, Lemma 4.7(i)], at \(n=2\) formula (2) reproduces \(E_1^2=E_2^2=x((1,1))\ne0\) and \(E_1E_2=E_2E_1=0\), showing that the Hilbert polynomial \((1+z)^n\) does not make the associated graded algebra exterior; likewise [5, Lemma 4.7(ii)] already established three loops and \(R^2=X(2)\) for \(B_3\), while the present theorem yields the uniform loop count and complete radical filtration for all \(n\ge1\). This result does not extend verbatim even to type \(D_4\): its characteristic-two quiver has five loops [5, Example 4.12], rather than four. For odd \(n\) in type \(D_n\) there are already two simple modules [5, Proposition 3.12]. We make no assertion about the whole socle or an odd-characteristic analogue.

## References

1. L. Solomon, A Mackey formula in the group ring of a Coxeter group, *J. Algebra* **41** (1976), 255–264.
2. F. Bergeron and N. Bergeron, A decomposition of the descent algebra of the hyperoctahedral group, I, *J. Algebra* **148** (1992), 86–97.
3. S. J. van Willigenburg, *The p-modular descent algebras of the hyperoctahedral group and dihedral group*, Technical Report CS/96/1, University of St Andrews, 8 January 1996, §§1.1–1.3, [author's manuscript](https://personal.math.ubc.ca/~steph/papers/Bnpinpddd.pdf).
4. S. J. van Willigenburg, *The Descent Algebras of Coxeter Groups*, Ph.D. thesis, University of St Andrews, August 1997, §4.2, Lemma 19(i) and Theorem 14(i), [hdl:10023/13713](https://hdl.handle.net/10023/13713).
5. K. Erdmann and K. J. Lim, *The representation type of the descent algebras*, [arXiv:2604.21619v1](https://arxiv.org/abs/2604.21619v1), 2026.
