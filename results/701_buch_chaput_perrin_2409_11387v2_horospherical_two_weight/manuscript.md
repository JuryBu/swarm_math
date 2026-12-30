# Two-weight orbit closures and Picard-one horospherical fibrations

## Abstract

We answer Question 9.6 of Buch, Chaput, and Perrin [1] in the negative and record the exact integral character-lattice criterion for equivariant two-weight realizations in horospherical rank one. First, specializing Pasquier's toroidal induction construction [5, Example 2.3] to the standard two-dimensional torus action on $\mathbb P^2$ induced from a Borel subgroup of $\mathrm{SL}_3(\mathbb C)$ produces a smooth projective fivefold fibered over $\mathrm{SL}_3/B$ with smooth Picard-one horospherical fibres, whereas every orbit closure $\overline{\mathrm{SL}_3\cdot[v_0+v_1]}$ of two highest-weight vectors has dimension at most four, ruling out even an abstract isomorphism. Second, restricting to complete normal horospherical varieties of rank one, we apply the classical normality theorem of Vinberg and Popov [6, Theorem 10] (together with an elementary self-contained invariant-ring proof) and the moment-polytope / coloured-fan dictionary of Pasquier [3, 7] and Floris–Pasquier [4] to formulate the exact unit-length character-lattice criterion for a fixed-group $G$-equivariant two-weight realization, deduce that it always holds when $[G,G]$ is simply connected, and exhibit a smooth rank-one equivariant descent obstruction for $G=(\mathrm{SL}_2\times\mathrm{SL}_2)/\langle(-1,-1)\rangle$.

## 1. Dimension obstruction to Question 9.6

We work over $\mathbb C$. Let $G$ be a connected reductive linear algebraic group with a fixed Borel subgroup $B=TU$ and maximal torus $T\subset B$. A $G$-variety is *horospherical* if it is normal and contains an open orbit whose stabilizer contains a maximal unipotent subgroup (conjugate to $U$). Highest-weight vectors are taken relative to the fixed Borel $B$, as in [1, §9].

**Lemma 1.** Let $V$ be any finite-dimensional rational $G$-module, and let $v_0,v_1\in V$ be $B$-highest-weight vectors with $v_0+v_1\ne 0$. Then
$$
\dim\overline{G\cdot[v_0+v_1]} \le \dim(G/B)+1.
$$

*Proof.* Write $\lambda_0,\lambda_1\in X^*(T)$ for the weights of $v_0,v_1$. The unipotent radical $U$ fixes both $v_0$ and $v_1$, and $T$ acts diagonally on $\mathrm{span}(v_0,v_1)$. Hence the subgroup
$$
U\cdot\ker\big((\lambda_1-\lambda_0):T\to\mathbb G_m\big)\subseteq B
$$
fixes the line $[v_0+v_1]$. Its codimension in $B$ is at most $1$ (and $0$ when $\lambda_0=\lambda_1$). The orbit dimension formula gives $\dim(G\cdot[v_0+v_1])\le \dim G - (\dim B - 1) = \dim(G/B)+1$, and taking closure preserves dimension. $\square$

**Proposition 1 (Negative answer to [1, Question 9.6]).** For $G=\mathrm{SL}_3(\mathbb C)$ there exists a smooth projective $G$-horospherical variety $X$ admitting a Zariski locally trivial $G$-equivariant fibration $X\to G/B$ with smooth horospherical fibres of Picard number $1$, such that $X$ is not even abstractly isomorphic to $\overline{G\cdot[v_0+v_1]}$ for any rational $G$-module $V$ and $B$-highest-weight vectors $v_0,v_1\in V$.

*Proof.* Following Pasquier's general toroidal induction $G\times^P Y$ for a toric $P/H$-variety $Y$ ([5, §2, Example 2.3, p. 202]), take $G=\mathrm{SL}_3(\mathbb C)$, $P=B=TU$ upper triangular, $H=U$, and let $\omega_1,\omega_2\in X^*(T)$ be the two fundamental weights, inflated trivially across $U$ to $B$. Consider the $B$-module
$$
W=\mathbb C\oplus \mathbb C_{\omega_1}\oplus \mathbb C_{\omega_2}, \qquad X=G\times^B \mathbb P(W),
$$
where $(g,y)\sim(gb^{-1},by)$. Equivalently, $X=\mathbb P_{G/B}(\mathcal O_{G/B}\oplus \mathcal L_{\omega_1}\oplus \mathcal L_{\omega_2})$ is a Zariski locally trivial $\mathbb P^2$-bundle over $G/B$; hence $X$ is smooth, projective, and normal of dimension $\dim(G/B)+2=5$ (matching [5, Eq. (2.1.1)]).

On the fibre $\mathbb P(W)$ with homogeneous coordinates $[z_0:z_1:z_2]$, the Levi torus $T$ acts by $t\cdot[z_0:z_1:z_2]=[z_0:\omega_1(t)z_1:\omega_2(t)z_2]$. For $t=\operatorname{diag}(a,b,(ab)^{-1})$ we have $(\omega_1(t),\omega_2(t))=(a,ab)$, an isomorphism $T\xrightarrow{\sim}(\mathbb G_m)^2$. Thus the open subset $z_0z_1z_2\ne 0$ is a single free $T$-orbit; the fibre is a smooth toric (hence horospherical) $T$-variety of Picard number $1$. The $G$-orbit of $[1,[1:1:1]]$ is the associated bundle of this dense fibre orbit, hence open in $X$. Its stabilizer lies in $B$ by projection to $G/B$, and inside $B$ equals $U$. Thus $X$ is $G$-horospherical of horospherical rank $2$. Since $\dim X=5>4=\dim(G/B)+1$, Lemma 1 excludes even a nonequivariant isomorphism with any two-highest-weight orbit closure for $\mathrm{SL}_3(\mathbb C)$. $\square$

*Remark.* The dimension deficit already occurs over a point if $G$ is a torus ($G=(\mathbb G_m)^2$, $P=G$, $X=\mathbb P^2$), where every pair of weight vectors generates an orbit closure of dimension at most $1$. Proposition 1 shows that neither a torus acting group nor a zero-dimensional base is responsible. This is consistent with Pasquier's classification [2, Theorem 1.4(ii)]: smooth Picard-one horospherical embeddings of rank $\ge 2$ have underlying variety $\mathbb P^m$, where homogeneity under $\mathrm{PGL}_{m+1}$ does not imply transitivity of the specified Levi action.

## 2. Integral realization criterion and descent obstruction in rank one

Once the horospherical rank is restricted to $1$, the classification of complete normal $G$-horospherical embeddings is well known via coloured fans and moment polytopes (see [3, §2, Theorem 2.3 & Proposition 2.14], [4, §2.1, Propositions 4–6], and [7, Propositions 2.10–2.11]). What remains specific to Question 9.6 is whether the embedding can be realized **without dilating the open-orbit lattice** by **exactly two** highest-weight vectors of the **given** group $G$.

Let $X$ be a complete normal $G$-horospherical variety of rank $1$ with open orbit $G/H$. Set $P_I=N_G(H)$ (the standard parabolic subgroup of simple-root type $I\subseteq \Delta$) and let $M=X^*(P_I/H)=\mathbb Z m\subset X^*(T)$ be the rank-$1$ intrinsic character lattice of the open orbit, with dual lattice $N=\mathrm{Hom}(M,\mathbb Z)=\mathbb Z\rho$ normalized by $\langle m,\rho\rangle=1$. The coloured fan of $X$ consists of the two opposite rays $\mathbb Q_{\ge 0}\rho$ and $\mathbb Q_{\ge 0}(-\rho)$ with colour sets $F_+,F_-\subseteq \Delta\setminus I$ (together with $\{0\}$). For any character $\mu\in X^*(T)$ write $Z(\mu)=\{\alpha\in\Delta:\langle\mu,\alpha^\vee\rangle=0\}$.

**Lemma 2 (Normality of projective two-weight orbit closures).** Let $\mu_0,\mu_1\in X^*(T)$ be distinct dominant weights, and let $v_0\in V(\mu_0)$, $v_1\in V(\mu_1)$ be nonzero $B$-highest-weight vectors. Then the projective orbit closure $Y=\overline{G\cdot[v_0+v_1]}\subset\mathbb P(V(\mu_0)\oplus V(\mu_1))$ is normal.

*Proof.* Normality of the affine cone $\widehat Y\subset V(\mu_0)\oplus V(\mu_1)$ is an immediate special case of the normality criterion of Vinberg and Popov [6, §3.1 & §3.4, Theorem 10, p. 755] (see also Timashev [8, Proposition 28.1]): for the homogenized group $G\times\mathbb C^*$ scaling both summands, the generating weights $(\mu_0,1)$ and $(\mu_1,1)$ are $\mathbb Q$-linearly independent because $\mu_0\ne\mu_1$, so their nonnegative integral span is automatically saturated in their own integral span $\mathbb Z(\mu_0,1)\oplus\mathbb Z(\mu_1,1)$.

For completeness, we also record a direct self-contained invariant-ring proof. Set $A=\mathbb C[G]^U$ for right translation by $U$. Under left $G$-action and right $T$-action, $A=\bigoplus_{\nu\in X^*(T)^+} V(\nu)^*$ with surjective Cartan multiplication $V(\nu)^*\otimes V(\nu')^*\twoheadrightarrow V(\nu+\nu')^*$ (nonzero product into an irreducible module). Endow $A[z_0,z_1]$ with the $T$-action giving $z_i$ weight $-\mu_i$, and form
$$
R=(A[z_0,z_1])^T = \bigoplus_{a,b\ge 0} V(a\mu_0+b\mu_1)^* z_0^a z_1^b.
$$
Because $\mathbb C[G]$ is a normal domain and taking invariants under any automorphism group preserves integral closedness in the invariant fraction field, $A$, $A[z_0,z_1]$, and $R$ are normal domains. Surjectivity of Cartan multiplication shows $R$ is standard-graded in total degree $a+b$ and generated in degree $1$ by $V(\mu_0)^*z_0\oplus V(\mu_1)^*z_1$. Pulling back linear forms identifies $R$ with the coordinate ring of the closure of $(g,c_0,c_1)\mapsto (c_0 g v_0, c_1 g v_1)$. Since $\mu_1-\mu_0\ne 0$, every nonzero scalar ratio $(c_0,c_1)$ is attained via $T$-scaling, so this closure is the affine cone $\widehat Y$. Thus $Y=\mathrm{Proj}\,R$ is (projectively) normal. $\square$

**Theorem 1 (Unit-length rank-one criterion and descent obstruction).** Let $X$ be a complete normal $G$-horospherical variety of rank $1$ with open-orbit data $(I, M=\mathbb Z m)$ and ray colour sets $(F_+, F_-)$.
1. $X$ is $G$-equivariantly isomorphic to $\overline{G\cdot[v_0+v_1]}\subset\mathbb P(V)$ for some rational $G$-module $V$ and $B$-highest-weight vectors $v_0,v_1$ if and only if, up to replacing $m$ by $-m$ (swapping $F_+$ and $F_-$), there exists an actual character $\lambda\in X^*(T)$ such that $\lambda$ and $\lambda+m$ are dominant and
$$
Z(\lambda)=I\cup F_+, \qquad Z(\lambda+m)=I\cup F_-.
$$
2. If the derived subgroup $[G,G]$ is simply connected, such a character $\lambda\in X^*(T)$ always exists; hence every complete normal rank-$1$ $G$-horospherical variety admits a $G$-equivariant two-weight realization.
3. Without the simply-connectedness assumption on $[G,G]$, (2) fails even for smooth Picard-one varieties: for $G=(\mathrm{SL}_2\times\mathrm{SL}_2)/\langle(-1,-1)\rangle$, the smooth rank-$1$ horospherical variety $X=\mathbb P(\mathbb C^2\oplus\mathbb C^2)$ admits no $G$-equivariant realization as $\overline{G\cdot[v_0+v_1]}$.

*Proof.* (1) By complete reducibility, each highest-weight vector generates a single irreducible $G$-module, so if $X\cong_G \overline{G\cdot[v_0+v_1]}$ with weights $\mu_0,\mu_1$, rank $1$ forces $\mu_0\ne\mu_1$ and independent summands $V(\mu_0)\oplus V(\mu_1)$. The open-orbit stabilizer is $H=\ker(\mu_1-\mu_0:P_{Z(\mu_0)}\cap P_{Z(\mu_1)}\to\mathbb G_m)$. Since $R_u(H^\circ)=R_u(P_{Z(\mu_0)\cap Z(\mu_1)})$ (cf. [5, §2]), its normalizer is $P_I$ with $I=Z(\mu_0)\cap Z(\mu_1)$, and $M=X^*(P_I/H)=\mathbb Z(\mu_1-\mu_0)$ (the intrinsic lattice, not a dilation), so $\mu_1-\mu_0=\pm m$. Swapping $\mu_0,\mu_1$ if needed, set $\lambda=\mu_0$ and $\lambda+m=\mu_1$. By the moment-polytope / coloured-fan correspondence ([3, Proposition 2.14], [4, Propositions 4–6], [7, Propositions 2.10–2.11]), the unit segment $[\lambda,\lambda+m]$ has inward normal rays $\pm\rho$, and the closed orbits $G\cdot[v_0], G\cdot[v_1]$ have parabolic stabilizers of types $I\cup F_+=Z(\lambda)$ and $I\cup F_-=Z(\lambda+m)$.

Conversely, given dominant $\lambda,\lambda+m\in X^*(T)$ with $Z(\lambda)=I\cup F_+$ and $Z(\lambda+m)=I\cup F_-$, set $Y=\overline{G\cdot[v_0+v_1]}\subset\mathbb P(V(\lambda)\oplus V(\lambda+m))$. Since $F_+\cap F_-=\varnothing$ (a colour valuation $\alpha_i^\vee|_M$ cannot be both a strictly positive and a strictly negative multiple of $\rho$), we have $Z(\lambda)\cap Z(\lambda+m)=I$ and $\lambda+m-\lambda=m$ generates $M$. Thus $Y$ has the same open orbit $G/H$ and the same coloured fan $(F_+,F_-)$ as $X$. By Lemma 2, $Y$ is normal; by uniqueness of normal horospherical embeddings from their coloured fans ([3, Theorem 2.3]), $X\cong_G Y$.

(2) Write $m_i=\langle m,\alpha_i^\vee\rangle$ for each simple root $\alpha_i\in\Delta$. Since $m\in X^*(P_I/H)$, we have $m_i=0$ for $\alpha_i\in I$. By the coloured-cone axioms, for $\alpha_i\in F_+$ (resp. $\alpha_i\in F_-$) the colour valuation $\alpha_i^\vee|_M\in N$ is a strictly positive (resp. strictly negative) multiple of $\rho$, equivalently $m_i>0$ (resp. $m_i<0$). The restriction $X^*(T)\to X^*(T\cap[G,G])$ is surjective for any reductive $G$, and when $[G,G]$ is simply connected the fundamental weights form a $\mathbb Z$-basis of $X^*(T\cap[G,G])$, allowing arbitrary integral Dynkin labels to lift to $X^*(T)$. Choose $\lambda\in X^*(T)$ with
$$
\langle\lambda,\alpha_i^\vee\rangle =
\begin{cases}
0 & \alpha_i\in I\cup F_+,\\
-m_i & \alpha_i\in F_-,\\
\max(0,-m_i)+1 & \alpha_i\in \Delta\setminus(I\cup F_+\cup F_-).
\end{cases}
$$
Then $\langle\lambda,\alpha_i^\vee\rangle\ge 0$ with equality precisely on $I\cup F_+$, and $\langle\lambda+m,\alpha_i^\vee\rangle=\langle\lambda,\alpha_i^\vee\rangle+m_i\ge 0$ with equality precisely on $I\cup F_-$. Thus (1) applies.

(3) For $\widetilde G=\mathrm{SL}_2\times\mathrm{SL}_2$ acting on $X=\mathbb P(\mathbb C^2\oplus\mathbb C^2)$ (the upstairs model of [2, proof of Theorem 1.4(iii), p. 969]), the diagonal central element $(-1,-1)$ acts as $-1$ on $\mathbb C^2\oplus\mathbb C^2$ and trivially on $X$, so the action descends to $G=\widetilde G/\langle(-1,-1)\rangle$. Its character lattice is $X^*(T)=\{(a,b)\in\mathbb Z^2:a+b\equiv 0\pmod 2\}$, with $I=\varnothing$, intrinsic generator $m=(-1,1)\in X^*(T)$, and opposite ray colours $F_+=\{\alpha_2\}$, $F_-=\{\alpha_1\}$. Any $\lambda=(a,b)$ satisfying (1) (for either orientation $\pm m$) must satisfy $b=0, a-1=0$ or $a=0, b-1=0$, giving $\lambda=(1,0)$ or $(0,1)$; neither has $a+b$ even, and semisimplicity precludes central twists. Dilating $m$ to $2m$ yields descended endpoints $(2,0),(0,2)$ whose difference alters $H$ and whose quadratic Veronese embedding introduces the third weight $(1,1)$. Hence no $G$-equivariant two-weight realization exists. $\square$

## References

1. A. S. Buch, P.-E. Chaput, and N. Perrin, *Equivariant rigidity of Richardson varieties*, Pacific J. Math. **338**(2) (2025), 209–229. [DOI](https://doi.org/10.2140/pjm.2025.338.209); [arXiv:2409.11387v2](https://arxiv.org/abs/2409.11387v2).
2. B. Pasquier, *On some smooth projective two-orbit varieties with Picard number 1*, Math. Ann. **344**(4) (2009), 963–987. [DOI](https://doi.org/10.1007/s00208-009-0341-9); [arXiv:0801.3534](https://arxiv.org/abs/0801.3534).
3. B. Pasquier, *Smooth projective horospherical varieties of Picard group $\mathbb Z^2$*, Épijournal Géom. Algébrique **4** (2020), Article Nr. 4. [DOI](https://doi.org/10.46298/epiga.2020.volume4.5090).
4. E. Floris and B. Pasquier, *A description of the Sarkisov program of horospherical varieties via moment polytopes*, Osaka J. Math. **63**(1) (2026), 37–81. [DOI](https://doi.org/10.18910/103804).
5. B. Pasquier, *Variétés horosphériques de Fano*, Bull. Soc. Math. France **136**(2) (2008), 195–225. [DOI](https://doi.org/10.24033/bsmf.2554).
6. È. B. Vinberg and V. L. Popov, *On a class of quasihomogeneous affine varieties*, Math. USSR Izv. **6**(4) (1972), 743–758. [DOI](https://doi.org/10.1070/IM1972v006n04ABEH001898).
7. B. Pasquier, *An approach of the Minimal Model Program for horospherical varieties via moment polytopes*, J. Reine Angew. Math. **708** (2015), 173–212. [arXiv:1211.6229](https://arxiv.org/abs/1211.6229).
8. D. A. Timashev, *Homogeneous spaces and equivariant embeddings*, Encyclopaedia of Mathematical Sciences **138**, Springer (2011), §28, Proposition 28.1. [arXiv:math/0602228](https://arxiv.org/abs/math/0602228).
