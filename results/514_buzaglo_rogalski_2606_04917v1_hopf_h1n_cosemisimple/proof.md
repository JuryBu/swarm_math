# A Cosemisimple Quantum Symmetry of Ordinary Affine Three-Space

**Abstract.** For every $n \ge 3$ over an algebraically closed field of characteristic zero, the universal involutive Hopf algebra $H_1(n)$ coacting linearly on the polynomial ring in $n$ variables is not cosemisimple, yet admits an infinite-dimensional, noncommutative, involutive, cosemisimple Hopf quotient $K$. Non-cosemisimplicity of $H_1(n)$ is proved directly at the source via a single quadratic comodule extension whose unique $\mathcal{O}(\mathrm{GL}_n)$-equivariant section fails to intertwine the free-shear quotient. For the quotient $K$, we apply an explicit abelian unipotent two-cocycle twist to $\mathcal{O}(\mathrm{SL}_3)$, keeping the classical coalgebra and antipode intact while deforming multiplication so that the ordinary polynomial relations survive and the matrix coefficients star-generate $K$. Over $\mathbb{C}$, $K$ is identified (up to exchanging the two fundamental representations) with case I.b in Ohn's classification of quantum $\mathrm{SL}_3$ (corresponding to Ewen–Ogievetsky's classical-plane / nonclassical-coplane datum $(B_2)$ at $u=1$); thus complex existence was already implicit in earlier classification theorems, while the explicit twist realization over arbitrary algebraically closed characteristic-zero fields, the direct non-splitting theorem for $H_1(n)$, and the explicit resolution of Buzaglo–Rogalski Question 8.9 and Bichon's Question 8.4 / Walton–Wang Question 2.21 are established here in full.

## 1. The quadratic extension

Let $k$ be algebraically closed of characteristic zero, let $V = k^n$ with basis $x_1,\ldots,x_n$, and put $A = S(V)$. We use right coactions. Write $H = H_1(n)$ for the universal Hopf algebra coacting linearly on $A$ subject to $S^2 = 1$ [1, Notation 5.2 and Remark 5.3]. Put $T = (t_{ij})$ for the matrix of any such coaction, so $x_j \mapsto \sum_i x_i \otimes t_{ij}$.

Because the polynomial multiplication map $m : V \otimes V \to S^2 V$ is a morphism of right $H$-comodules ($\rho(m(v \otimes w)) = v_0 w_0 \otimes v_1 w_1$), its kernel $\ker(m) = \operatorname{span}\{x_i \otimes x_j - x_j \otimes x_i\}$ is a right $H$-subcomodule of $V \otimes V$ equipped with its **inherited** comodule structure. Identifying $\ker(m)$ as a vector space with $\bigwedge^2 V$ makes no assumption that the ordinary tensor flip is an $H$-comodule intertwiner.

**Theorem 1.** If $n \ge 3$, the exact sequence of finite-dimensional right $H$-comodules
\[
  0 \longrightarrow \ker(m) \longrightarrow V \otimes V \xrightarrow{m} S^2 V \longrightarrow 0
\]
does not split. In particular, $H_1(n)$ is not cosemisimple.

**Proof.** A right $H$-comodule section $s : S^2 V \to V \otimes V$ of $m$ would remain a section after corestriction $(\mathrm{id} \otimes \pi)$ along any Hopf algebra morphism $\pi : H \to \overline{H}$, and hence along both quotients below simultaneously.

First, pass to the classical quotient $\mathcal{O}(\mathrm{GL}(V))$. The diagonal torus weight space of weight $2e_i$ in $V \otimes V$ is spanned by $x_i \otimes x_i$, and $ms = 1$ forces $s(x_i^2) = x_i \otimes x_i$. Applying equivariance under the elementary substitution $x_i \mapsto x_i + x_j$, subtracting the square terms, and dividing by $2$ uniquely locks
\[
  s(x_i x_j) = \tfrac{1}{2}(x_i \otimes x_j + x_j \otimes x_i) \qquad (1 \le i, j \le n).
\]

Second, pass to the free shear coaction of [1, Proposition 8.5 and Corollary 8.6]: take the tensor algebra $k\langle a, b \rangle$ with $a, b$ primitive, fixing every generator $x_r$ ($r \ne 3$) and sending
\[
  x_3 \longmapsto x_1 \otimes a + x_2 \otimes b + x_3 \otimes 1.
\]
This defines a graded algebra coaction because the unchanged generators commute with the image of $x_3$ and primitivity of $a, b$ gives coassociativity. Its antipode is involutive, so the coaction factors through a Hopf morphism from $H_1(n)$. In $\rho(s(x_3^2)) = \rho(x_3 \otimes x_3)$ the coefficient of $x_1 \otimes x_2$ is $ab$, whereas in $(s \otimes 1)\rho(x_3^2)$ the coefficient of $x_1 \otimes x_2$ is $(ab + ba)/2$. Their difference is $(ab - ba)/2 \ne 0$ in the free algebra. Thus no section $s$ exists. This obstructs splitting directly *over the source $H_1(n)$*, without fallaciously lifting non-cosemisimplicity from a quotient. $\square$

The same proof of non-splitting applies to the analogous universal object in odd positive characteristic (requiring only invertibility of $2$ and distinct torus weights). In characteristic two the classical quotient alone already obstructs splitting: linearity of $s$ on $(x_i + x_j)^2 = x_i^2 + x_j^2$ contradicts equivariance because the two mixed tensor words in $(x_i + x_j)^{\otimes 2}$ do not vanish. These characteristic-$p$ remarks apply only to Theorem 1; characteristic zero is essential to the construction in Section 2.

## 2. An algebraic, noncompact quotient

**Theorem 2.** For every $n \ge 3$, $H_1(n)$ admits as a Hopf quotient a two-cocycle deformation $K$ of $\mathcal{O}(\mathrm{SL}_3)$ having the same underlying coalgebra and antipode. The algebra $K$ is noncommutative, involutive, cosemisimple, and infinite-dimensional.

**Construction.** Put $G = \mathrm{SL}_3$, $C = \mathcal{O}(G)$, $X = E_{13}$, $Y = E_{23}$, and $r = X \otimes Y - Y \otimes X$. The commuting unipotent translations $I + sX + tY$ form a copy of $\mathbb{G}_a^2 \subset \mathrm{SL}_3$. Viewing $X, Y$ as commuting primitive distributions at the identity in the convention of [3, §2, (1)–(3)], inflate the normalized Hopf two-cocycle $J = \exp(-r)$ from this subgroup by restriction of regular functions. As in [3, §5, Example 5.1], every regular function restricts to a polynomial in $s, t$, so all but finitely many derivatives vanish in each evaluation; thus $J$ is an algebraic functional over $k$ without formal completion. Because $X, Y$ are commuting primitives, both sides of the two-cocycle condition reduce to $\exp(-r_{12} - r_{13} - r_{23})$, with convolution inverse $J^{-1} = \exp(r)$.

Define $K$ to have the unchanged coalgebra $C$ and deformed multiplication
\[
 f \star h = \sum J^{-1}(f_1, h_1)\, f_2 h_2\, J(f_3, h_3).
 \tag{1}
\]
By the standard Hopf two-cocycle theorem, $K$ is a Hopf algebra. In the twisted antipode formula [3, §2, (3)], the exterior factors are the contractions $J^{-1}(f_1, S(f_2))$ and $J(S(f_4), f_5)$ evaluated via the algebra maps $p \otimes q \mapsto p S(q)$ and $p \otimes q \mapsto S(p) q$ on the commutative distribution algebra $k[X, Y]$. Both maps send $r = X \otimes Y - Y \otimes X$ to $-XY + YX = 0$, so both exponential contractions equal the counit $\varepsilon$. Consequently $S_K = S_C$, and in particular $S_K^2 = \mathrm{id}$. Because the coalgebra $C = \mathcal{O}(\mathrm{SL}_3)$ is unchanged and rational representations of $\mathrm{SL}_3$ in characteristic zero are completely reducible, $K$ is cosemisimple. Its underlying vector space is $C$, which is infinite-dimensional (e.g., powers of $t_{13}$ restricted to $I + sE_{13}$ are linearly independent).

**The product on matrix coefficients.** Let $t_{ij}(g) = g_{ij}$, and define the commuting locally nilpotent derivations $L_Z f(g) = \partial_s f((I + sZ)g)|_{s=0}$ and $R_Z f(g) = \partial_s f(g(I + sZ))|_{s=0}$ for $Z \in \{X, Y\}$. Specifically, $L_X t_{ij} = \delta_{i1} t_{3j}$, $L_Y t_{ij} = \delta_{i2} t_{3j}$, $R_X t_{ij} = \delta_{j3} t_{i1}$, and $R_Y t_{ij} = \delta_{j3} t_{i2}$. Writing $P \wedge Q = P \otimes Q - Q \otimes P$, formula (1) reads
\[
  m_C \circ \exp(D), \qquad D = L_X \wedge L_Y - R_X \wedge R_Y.
  \tag{2}
\]
Let $e_{ik} = \delta_{i1}\delta_{k2} - \delta_{i2}\delta_{k1}$. On a pair of coordinate functions $t_{ij} \otimes t_{kl}$, two successive left derivations or two successive right derivations vanish. For the second-order operator $D^2$ on the tensor product, the cross-term does **not** vanish identically on tensors: specifically,
\[
  D^2(t_{ij} \otimes t_{kl}) = -2\, e_{ik}\,\delta_{j3}\delta_{l3}\, (t_{31} \otimes t_{32} - t_{32} \otimes t_{31}),
\]
which is nonzero at $(i,j,k,l) = (1,3,2,3)$, yet is **annihilated after applying ordinary commutative multiplication $m_C$**. Every power $D^m$ with $m \ge 3$ forces at least two same-side derivations on one factor and vanishes identically on $t_{ij} \otimes t_{kl}$ already before multiplication. Therefore
\[
  t_{ij} \star t_{kl} = t_{ij} t_{kl} + e_{ik} t_{3j} t_{3l} - \delta_{j3}\delta_{l3}(t_{i1} t_{k2} - t_{i2} t_{k1}),
  \tag{3}
\]
and swapping factors yields the exact star commutator
\[
  [t_{ij}, t_{kl}]_\star = 2\, e_{ik} t_{3j} t_{3l} - 2\,\delta_{j3}\delta_{l3}(t_{i1} t_{k2} - t_{i2} t_{k1}),
  \tag{4}
\]
where all products on the right are ordinary products in $C$. In particular, $[t_{11}, t_{22}]_\star = 2 t_{31} t_{32}$, which evaluates to $2 \ne 0$ at the $\mathrm{SL}_3$ matrix with rows $(1,0,0)$, $(0,1,0)$, $(1,1,1)$ (evaluating an element of the underlying vector space $C$, not asserting a character of $K$).

**The coaction and surjectivity.** In $k[x_1, x_2, x_3] \otimes K$, set $z_j = \sum_{i=1}^3 x_i \otimes t_{ij}$. Multiplying (4) by $x_i x_k$ and summing over $i, k$ gives zero for every pair $(j, l)$ because both arrays in (4) are alternating in $(i, k)$. Hence the $z_j$ commute pairwise, so $x_j \mapsto z_j$ defines a graded linear right $K$-comodule algebra structure on the *ordinary* polynomial ring $k[x_1, x_2, x_3]$ (coassociativity and counitality follow from the matrix coalgebra formulas).

To verify that $K$ is actually a **quotient** of $H_1(3)$ (i.e., that the universal map $H_1(3) \to K$ is surjective), let $C_d \subset C$ be the linear span of ordinary degree-$d$ monomials in the $t_{ij}$ ($C_0 = k$). All four commuting derivations in (2) preserve each finite-dimensional space $C_d$ (even after taking the quotient by $\det(t) - 1$, since all four annihilate $\det(t)$) and act nilpotently on $C_d \otimes C_1$. Thus $\exp(D)$ is an invertible linear automorphism of $C_d \otimes C_1$ with inverse $\exp(-D)$, so applying ordinary multiplication yields
\[
  \operatorname{span}(C_d \star C_1) = m_C(\exp(D)(C_d \otimes C_1)) = m_C(C_d \otimes C_1) = C_{d+1}.
\]
By induction from $C_0 = k$, the matrix coordinates $t_{ij}$ star-generate all of $K$ as an algebra (without assuming a direct grading on $C$). Since $S_K^2 = \mathrm{id}$, the universal property [1, Remark 5.3] supplies a surjective Hopf algebra morphism $H_1(3) \twoheadrightarrow K$ (and the coaction is inner-faithful). For $n > 3$, fixing $x_4,\ldots,x_n$ gives a surjective Hopf morphism $H_1(n) \twoheadrightarrow K$. This proves Theorem 2. $\square$

**What splits in the quotient.** In degree two, formula (1) conjugates the corepresentation matrix of $V^{\otimes 2}$ ($V = k^3$) to $F_2 (g \otimes g) F_2^{-1}$ with $F_2 = 1 + r$. Here $r^2 = 0$ and the sole nonzero basis image is $r(x_3 \otimes x_3) = x_1 \otimes x_2 - x_2 \otimes x_1$, so $m r = 0$ and $m F_2 = m$. The $K$-equivariant splitting of $m$ is therefore $F_2 s = (1 + r) s$, not ordinary symmetrization $s$ on $x_3^2$. Splitting after passage to the quotient $K$ does not split the universal extension over $H_1(n)$, and illustrates why an algebraic complementary subcomodule need not make the ordinary flip colinear.

## 3. Identification with Ohn's case I.b and prior boundaries

**Identification over $\mathbb{C}$ with Ohn (1997/1999) and Ewen–Ogievetsky (1994).** Over $\mathbb{C}$, the complex Hopf algebra $K$ and its ordinary polynomial comodule algebra are not new objects in isolation: they match an already classified nonelliptic quantum $\mathrm{SL}_3$. Let $v \in V^{\otimes 3}$ be the alternating volume tensor and $\lambda \in (V^*)^{\otimes 3}$ its dual alternating form normalized by $\lambda(x_1 \otimes x_2 \otimes x_3) = 1$. Under the iterated tensorator $F_3 = \exp(r_{12} + r_{13} + r_{23})$, no word in $v$ contains two factors of $x_3$, so every $r_{ab}$ kills $v$ and the transported volume tensor is unchanged: $e = F_3 v = v$. Dually, on $x_3^{\otimes 3}$ the three first-order derivatives of $\lambda$ along $r_{12}, r_{13}, r_{23}$ contribute $+2, -2, +2$ while all other basis words and all higher powers of $r_{ab}$ vanish, giving
\[
  e = v, \qquad E = \lambda F_3^{-1} = \lambda - 2\,(x^3)^{\otimes 3},
\]
where $x^3$ is the third dual basis covector. Since contractions of positive powers of $r$ vanish on evaluation and coevaluation, Ohn's square-of-antipode matrix is $Q = I$, and both three-tensors $e, E$ are cyclically invariant. Up to exchanging the two fundamental representations (Dynkin symmetry), basis choice, and scalar normalization, this datum is precisely **case I.b** in Ohn's classification of quantum $\mathrm{SL}_3$ with classical representation ring [7, Definition 1.1, Lemma 5.1, Proposition 8.1, Theorem 9.1, and §10.1 Case I.b] (corresponding to the classical-plane / nonclassical-coplane pair $(B_2)$ at $u=1$ of Ewen–Ogievetsky [8, §4.1, pp. 17–18]). In the purely alternating $e$ orientation, the quadratic slices of $e$ span ordinary $\bigwedge^2 V$, so Ohn's shape-algebra component $T(V)/(\operatorname{im} a)$ is the ordinary polynomial ring $S(V)$, and Ohn's reconstruction yields inner-faithful coaction, involutivity, and cosemisimplicity over $\mathbb{C}$.

Thus, the *existence* of a complex infinite-dimensional noncommutative involutive cosemisimple Hopf algebra coacting inner-faithfully on $\mathbb{C}[x_1, x_2, x_3]$ was already implicit in Ohn's classification (though to our knowledge not previously connected to Bichon's Question 8.4 [1; 2, Question 2.21] or Buzaglo–Rogalski Question 8.9 [1]). What Theorems 1 and 2 add beyond that classification are: (i) the direct non-splitting proof showing $H_1(n)$ itself is not cosemisimple for all $n \ge 3$; (ii) a self-contained, elementary abelian-unipotent two-cocycle twist construction and surjectivity proof valid over *every* algebraically closed field of characteristic zero without invoking reconstruction/classification machinery; and (iii) the explicit resolution of both clauses of Buzaglo–Rogalski Question 8.9 together with Bichon's Question 8.4.

**Relation to other twist, cocommutative, finite-dimensional, and compact boundaries.**
- *Abelian twists*: The terminating translation exponential $J = \exp(-r)$ is an instance of Etingof–Gelaki [3, §5, Example 5.1]. In Kulish–Lyakhovsky–Samsonov [4, §2.4, (8), at $\mu = 0$], the exponent is written in one-sided form $\xi E_{12} \otimes E_{13}$; passing to the negative transpose and permuting indices yields a common-column carrier, and antisymmetrizing differs from the one-sided form by a symmetric abelian coboundary and rescaling.
- *Finite-dimensional & cocommutative boundaries*: Etingof and Walton's finite-dimensional theorem [5, Theorem 4.1] forces the coacting Hopf algebra to be **commutative** (i.e., coordinate functions on a finite group, not necessarily a group algebra of an abelian group; e.g., $k^{S_3}$ coacts inner-faithfully on $k[x_1, x_2, x_3]$ by permuting variables). For a *cocommutative* cosemisimple Hopf quotient over $k$, all simple subcoalgebras are one-dimensional and spanned by grouplikes, so the coaction is a group grading; in a commutative domain any two nonzero homogeneous elements have nonzero product in either order, forcing their degrees to commute and hence an abelian group under inner-faithfulness.
- *Compact quantum group obstruction*: Over $\mathbb{C}$, the degree-one generators of $S(V)$ are quadratically independent. In any unitary realization of a compact quantum group, the invariant alternating subspace $\bigwedge^2 V$ would have as its invariant orthogonal complement the *ordinary* symmetric tensors for the tensor-product inner product, making the ordinary flip colinear and forcing all matrix coefficients to commute [6, Lemmas 2.3/2.5, Proposition 2.6, Remark 2.7, Corollary 2.8]. In particular, our deformed Hopf algebra $K$ admits **no** compact quantum group Hopf-$*$ structure: its cosemisimplicity is purely algebraic, inherited from the classical coalgebra $\mathcal{O}(\mathrm{SL}_3)$, rather than from positivity of a Haar state.

## References

1. L. Buzaglo and D. Rogalski, *Coactions of cocommutative Hopf algebras on skew polynomial rings*, [arXiv:2606.04917v1](https://arxiv.org/abs/2606.04917v1), Notation 5.2, Remark 5.3, Proposition 5.4, Question 8.4, Proposition 8.5, Corollaries 8.6–8.7, and Question 8.9.
2. C. Walton and X. Wang, *On quantum groups associated to non-Noetherian regular algebras of dimension 2*, Math. Z. **284** (2016), 543–574, Example 2.20 and Question 2.21. [arXiv:1503.09185](https://arxiv.org/abs/1503.09185).
3. P. Etingof and S. Gelaki, *On cotriangular Hopf algebras*, Amer. J. Math. **123** (2001), 699–713, §2 (1)–(3) and §5 Example 5.1. [arXiv:math/0002128](https://arxiv.org/abs/math/0002128).
4. P. P. Kulish, V. D. Lyakhovsky, and M. E. Samsonov, *Twists in $U(\mathfrak{sl}_3)$ and their quantizations*, [arXiv:math/0605392](https://arxiv.org/abs/math/0605392), §2.4 (8).
5. P. Etingof and C. Walton, *Semisimple Hopf actions on commutative domains*, Adv. Math. **251** (2014), 47–61, Theorem 4.1. [arXiv:1301.4161](https://arxiv.org/abs/1301.4161).
6. P. Etingof, D. Goswami, A. Mandal, and C. Walton, *Hopf coactions on commutative algebras generated by a quadratically independent comodule*, Comm. Algebra **45** (2017), 3410–3412, Lemmas 2.3/2.5, Proposition 2.6, Remark 2.7, and Corollary 2.8. [arXiv:1507.08486](https://arxiv.org/abs/1507.08486).
7. C. Ohn, *Quantum $\mathrm{SL}(3,\mathbb{C})$'s with classical representation theory*, J. Algebra **213** (1999), 721–756, Definition 1.1, Lemma 5.1, Proposition 8.1, Theorem 9.1, and §10.1 Case I.b. [DOI](https://doi.org/10.1006/jabr.1998.7658) / [arXiv:q-alg/9711005](https://arxiv.org/abs/q-alg/9711005).
8. H. Ewen and O. Ogievetsky, *Classification of the $\mathrm{GL}(3)$ quantum matrix groups*, [arXiv:q-alg/9412009](https://arxiv.org/abs/q-alg/9412009), §4.1, pp. 17–18, case $(B_2)$ at $u=1$.
