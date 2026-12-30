# A two-node counterexample for the first Brill–Noether locus on an Enriques surface

**Abstract.** For the Enriques quotient of a Jacobian Kummer surface considered by Macías Tarrío, Spiridon and Stoenică, we exhibit two nodes whose sum gives a negative answer to their Question 3.4. For every polarization the moduli space of slope-stable bundles with the resulting Chern classes has a curve component consisting entirely of bundles with a section. The Euler characteristic is zero. The component arises from extensions without a zero-dimensional residual scheme, not from positivity of the Euler characteristic.

## The statement

Work over the complex numbers. Use the fixed-point-free involution and the labeling in [1, §2.2]. Write $\pi:X\to Y$ for the cover, $\theta$ for its involution and $K=\omega_Y$. As in [1, Definition 2.1 and Theorem 2.3], $M_H$ parametrizes slope-stable vector bundles with the specified integral Chern classes, and the support of $W_H^1$ is defined by $h^0(Y,E)\ge1$.

**Theorem.** Take $D=E_0+E_{14}$ and $V=\pi_*\mathcal O_X(D)$. The divisor $D$ satisfies all the hypotheses of [1, Theorem 3.3]. For every ample line bundle $H$ on $Y$, the closure in $M_H(2;c_1(V),c_2(V))$ of an injectively parametrized open subset of a projective line is an irreducible component contained in $W_H^1$. In fact $h^0(E)=h^0(E\otimes K)=1$ on that open subset.

### 1. The orbit configuration and the determinant

The two mates of $E_0,E_{14}$ are $T_{456},T_{156}$, respectively. Neither node is incident to either trope: for $E_0$ both are triple-indexed tropes; for $E_{14}$ the index set $\{1,4\}$ meets each triple in precisely one entry. Distinct nodes, as well as distinct tropes, are disjoint. These are [1, Lemma 2.5 and the involution table following Lemma 2.6]. Thus the four curves are pairwise disjoint. Let $A,B$ be the images of the two orbits. Each maps isomorphically from either lift, and $A,B$ are disjoint smooth rational curves with square $-2$. This also follows by squaring $\pi^*A=E_0+T_{456}$ and its counterpart for $B$. Set $R=A+B$. The two-node divisor has square $-4$. Its two components are fixed parts of its complete linear system, by negative intersection. The same argument applies to either single component. No nonzero subdivisor is linearly equivalent to its disjoint translate: the subdivisor has negative intersection with one of its components, and its translate has intersection zero there. This checks all three hypotheses directly (also [1, Proposition 3.7]).

We have $\pi_*\mathcal O_X=\mathcal O_Y\oplus K$. By the determinant definition of the norm and the norm formula for divisors,
$$L:=\det V=\mathcal O_Y(R)\otimes K.$$
It is essential not to discard the torsion factor. The section of $V$ given by the canonical section of $\mathcal O_X(D)$ is nowhere zero: in the two summands over a geometric point, simultaneous vanishing would mean that both points of its fiber belong to $D$. Consequently
$$0\longrightarrow\mathcal O_Y\longrightarrow V\longrightarrow L\longrightarrow0.$$
In particular $c_2(V)=0$, $c_1(V)^2=-4$ and $\chi(V)=0$. For each ample $H$, the bundle $V$ is slope-stable by [1, Corollary 3.2]; the extension cannot split, since $L$ has greater slope than $V$.

### 2. The extension curve

Any effective divisor numerically equivalent to $R$ must contain both $A$ and $B$ because it meets each negatively. Its effective remainder is numerically zero and hence zero, by intersection with an ample divisor. Therefore
$$h^0(\mathcal O_Y(R))=1,\qquad h^0(L)=0,$$
the second equality using $K\not\simeq\mathcal O_Y$. Since $L^{-1}$ has negative degree against $H$, it has no section. Riemann–Roch and Serre duality give
$$\chi(L^{-1})=-1,\quad h^2(L^{-1})=h^0(L\otimes K)=1,\quad h^1(L^{-1})=2.$$
Thus nonsplit extensions of $L$ by $\mathcal O_Y$, up to scalar equivalence, are parametrized by $P=\mathbf P\operatorname{Ext}^1(L,\mathcal O_Y)\simeq\mathbf P^1$.

Note also that the global $H^2$-vanishing hypothesis of [1, Theorem 2.3] holds throughout $M_H$: for every slope-stable $E'\in M_H$, Serre duality gives $H^2(Y,E')^*\simeq\operatorname{Hom}(E',K)=0$, because $\mu_H(E')=R\cdot H/2>0=\mu_H(K)$ (relying only on the positive numerical degree of $c_1(V)$, not on effectivity of $L$).

All middle terms $E$ are locally free. They have a unique section up to scalar, and that section is nowhere zero. Tensoring their extension sequences by $K$ also gives $h^0(E\otimes K)=h^0(\mathcal O_Y(R))=1$, since $h^0(K)=h^1(K)=0$. For a fixed $H$, the stable locus $U_H\subset P$ is nonempty (it contains the point of $V$) and open. Here one may use the universal extension, with the subbundle twisted by the tautological $\mathcal O_P(1)$ from the base; equivalently one may use affine charts and glue the classifying maps. Openness of slope stability in flat families and the coarse moduli property give a morphism $U_H\to M_H$. This morphism is injective on closed points: an isomorphism of middle terms preserves the unique subline supplied by the section, and induces scalars on both end line bundles. It follows from the fiber dimension theorem that the closure $C_H$ of the image is an irreducible curve. By semicontinuity it is contained in $W_H^1$.

### 3. Why the curve is a component

We first bound the number of fixed points of $E\mapsto E\otimes K$ in this family. By Takemoto [5, Lemma (1.12)] and Kim [6, §2], any simple (in particular slope-stable) rank-two bundle $E$ on $Y$ satisfying $E\simeq E\otimes K$ is of the form $E\simeq\pi_*M$ for a line bundle $M$ on $X$. Explicitly, choosing an isomorphism $K\otimes E\to E$, composing it twice gives a nonzero scalar by stability; rescaling so that its square agrees with the trivialization of $K^{\otimes2}$ defining the cover makes $E$ a module over $\mathcal O_Y\oplus K=\pi_*\mathcal O_X$, hence $E=\pi_*M$ for a sheaf $M$ on $X$ whose rank is constant and equal to one since the algebra splits étale locally.

The unique section of $E$ gives an effective divisor $F$ of the line bundle $M$; the norm identity gives $\pi_*F\sim R$. The rigidity just proved forces $\pi_*F=R$ as divisors. Over each of $A$ and $B$ the cover is split, so $F$ must take exactly one lift of each, with multiplicity one. There are four choices, paired by the deck transformation; in each pair the pushforwards are isomorphic (cf. [6, pp. 89–90]). Thus at most two points of $U_H$ are fixed. This argument only bounds fixed points of this particular family, not all points of the moduli space.

Choose a nonfixed point of $U_H$. The stable bundles $E$ and $E\otimes K$ have the same slope. Hence $\operatorname{Hom}(E,E\otimes K)=0$: a nonzero map of stable bundles of the same slope must have full rank here, and its determinant, a section of $K^{\otimes2}=\mathcal O_Y$, is then invertible. Serre duality yields $\operatorname{Ext}^2(E,E)=0$. By Riemann–Roch,
$$\chi(\mathcal E nd E)=4\chi(\mathcal O_Y)+c_1^2-4c_2=0.$$
Simplicity gives $\dim\operatorname{Ext}^1(E,E)=1$. The moduli space is smooth of dimension one at this point by deformation theory [2, §4.5]; fixing the determinant makes no difference since $H^1(\mathcal O_Y)=0$. The irreducible curve $C_H$ through the point must therefore be an entire irreducible component. This proves the theorem.

### The dimension jump

The construction does not infer containment of the *whole moduli space*. The smoothness argument at a nonfixed point does not assert uniqueness of a component through the deck pushforward $[V]$. In the notation of Claim 2 in the proof of [1, Theorem 3.3], the section above has $Z=\varnothing$. Hence $h^0(I_Z\otimes L\otimes K)=h^0(\mathcal O_Y(R))=1$, rather than zero. Even the unique point of $\operatorname{Hilb}^0(Y)$ cannot give the asserted vanishing here. The dimension of the projective extension space is one, not zero. This identifies the precise obstruction to carrying that argument over to this branch. It does not assert that every branch through $[V]$ is contained in the locus.

This example is distinct from obtaining sections by positive Euler characteristic, as in [1, Example 3.6]. It also differs from the two-node pair $D'=E_0+E_{12}$ in [1, Remark 3.10]: there the involution mates are $T_{456},T_3$, giving $D'\cdot\theta D'=2$ and hence $c_2(\pi_*\mathcal O_X(D'))=1$ rather than $0$, so the absence of a residual zero-dimensional subscheme is not automatic for an arbitrary pair of nodes. The result is consistent with the irreducibility theorem [3, Theorem 0.2]: the quotient is nodal and the Mukai square is zero. Likewise, the one-dimensional moduli spaces with half-pencil determinant and $c_2=1$ ($\chi=1$, extensions by the ideal sheaf of a point) described in [4, Theorem 0.1 and Lemma 1.5] illustrate reducibility on nodal surfaces for particular polarizations, but do not yield this $c_2=0$, $\chi=0$, empty-residual, all-polarization Brill–Noether component.

## References

1. I. Macías Tarrío, C. Spiridon and A. Stoenică, *Brill-Noether loci on an Enriques surface covered by a Jacobian Kummer surface*, Archiv der Mathematik **125** (2025), no. 2, 145–156. DOI: 10.1007/s00013-025-02129-7. arXiv:2409.17837v2.
2. D. Huybrechts and M. Lehn, *The Geometry of Moduli Spaces of Sheaves*, 2nd ed., Cambridge Mathematical Library, Cambridge University Press, Cambridge, 2010. DOI: 10.1017/CBO9780511711985.
3. K. Yoshioka, *Moduli spaces of stable sheaves on Enriques surfaces*, Kyoto Journal of Mathematics **58** (2018), no. 4, 865–914. DOI: 10.1215/21562261-2017-0037.
4. M. Hauzer, *On moduli spaces of semistable sheaves on Enriques surfaces*, Annales Polonici Mathematici **99** (2010), no. 3, 305–321. DOI: 10.4064/ap99-3-7.
5. F. Takemoto, *Stable vector bundles on algebraic surfaces. II*, Nagoya Mathematical Journal **52** (1973), 173–195. DOI: 10.1017/S0027763000015968.
6. H. Kim, *Moduli spaces of stable vector bundles on Enriques surfaces*, Nagoya Mathematical Journal **150** (1998), 85–94. DOI: 10.1017/S002776300002506X.
