# Cyclic images of rationalization in degree-zero algebraic K-theory

## Abstract

For each integer $n\ge 2$ we construct a virtually free group $G$ for which the image of
$\widetilde K_0(\mathbb Z G)\to\widetilde K_0(\mathbb Q G)$ is cyclic of order exactly $n$.
All simple components of the rational group algebras of the edge and vertex stabilizers are split over their centers. Thus odd torsion in the image does not require a nontrivial Schur index. An explicit double along a cyclic group of order 1339 gives order three. The calculation uses the finite-group singular-character resolution and the tree exact sequence of Lehner.

Torsion in the target alone is a distinct phenomenon, studied for example by Leary [3]. The issue here is whether a torsion class is the rationalization of an integral projective class.

## 1. From an amalgam to two induction cokernels

Write $R(F)=K_0(\mathbb Q F)/\mathbb Z[\mathbb Q F]$ and $N(F)=K_{-1}(\mathbb ZF)$ for a finite group $F$. For a prime $v$, let $S_v(F)$ be the image of the virtual $\mathbb Q_v$-character lattice under restriction to the elements whose orders are divisible by $v$. Set $S(F)=\bigoplus_{v\mid |F|} S_v(F)$; an omitted summand is understood to be zero. Characters are genuine local virtual characters, not arbitrary class functions with values in a cyclotomic field. Lehner [1, Definition 5.6, Theorem 6.11, Lemmas 6.13 and 6.16] identifies $S(F)$ with the degree-zero singular-character group and gives a natural exact sequence
$$
        0\longrightarrow R(F)\xrightarrow{j_F}S(F)\longrightarrow N(F)\longrightarrow 0.
$$
Here $j_F$ takes the singular restrictions of one rational character at all the primes. Induction commutes with these maps: on a $v$-singular element the induced character only uses values on $v$-singular conjugates.

Let $H\le K$ be finite, with the same embedding on both sides of $G=K*_H K$. Its Bass–Serre tree, without inversions, is a model for the classifying space for finite subgroups: stabilizers are finite and fixed subtrees of finite subgroups are nonempty and contractible. The action is proper and cocompact on a locally finite tree, so $G$ is word-hyperbolic. It is also virtually free because the fold onto $K$ has finite-index kernel acting freely on the tree. In particular the Farrell–Jones hypothesis of [1] follows from [2].

For $T=R,S,N$ the cellular boundary is $x\mapsto (I_T x,-I_T x)$, where $I_T:T(H)\to T(K)$ is induction. Its kernel is just $\ker I_T$. By [1, Theorem 1.6, proof in Section 7], the image of rationalization for $G$ is the cokernel of $\ker I_S\to\ker I_N$. Apply the snake lemma to the two finite-group short exact sequences above, using the single vertical induction maps. We obtain the useful isomorphism
$$
 \operatorname{im}\big(\widetilde K_0(\mathbb ZG)\to\widetilde K_0(\mathbb QG)\big)
 \ \cong\ \ker\big(\operatorname{coker} I_R\longrightarrow\operatorname{coker} I_S\big). \tag{1}
$$
This argument uses the tree theorem, not the index-two special case of [1, Section 8.3]. Since $I_R[\mathbb QH]=[\mathbb QK]$, its cokernel may equivalently be computed with unreduced rational representation groups. The image in (1) is torsion by [1, Theorem 1.3] (Lück–Reich). We emphasize that the odd-torsion question resolved here is the one explicitly posed in version 5 of [1] (following Theorem 1.6); earlier versions (such as v1 and the author's doctoral thesis) stated a $2$-torsion bound based on objectwise splittings of $0 \to R(F) \to S(F) \to N(F) \to 0$. Objectwise splitting of rows does not force the snake connecting homomorphism to vanish: for instance, taking both rows to be $0 \to \mathbb Z \xrightarrow{(1,0)} \mathbb Z^2 \xrightarrow{\mathrm{pr}_2} \mathbb Z \to 0$ with vertical maps $n$, $(x,y) \mapsto (nx+y, 0)$, and $0$ gives split rows and a split right map whose snake boundary sends $1 \in \mathbb Z$ to $1 \bmod n \in \mathbb Z/n$.

## 2. A two-prime construction

**Proposition.** Suppose $r,s$ are distinct primes congruent to one modulo $n\ge2$, and
$$
     \gcd(n,\operatorname{ord}_s(r))=\gcd(n,\operatorname{ord}_r(s))=1. \tag{2}
$$
Take $H=C_r\times C_s$ and let $A=C_n$ act by a unit of order exactly $n$ on each factor. With $K=H\rtimes A$ and $G=K*_H K$, the image in (1) is cyclic of order $n$.

**Proof.** Identify $H$ with $C_{rs}$. Every nonidentity element of $A$ has no fixed points on $H\setminus\{1\}$ and on the nontrivial linear characters of $H$. In particular every element of $K\setminus H$ is conjugate to an element of $A$: on each coordinate $1-a$ is invertible for $1\ne a\in A$.

The rational $H$-simples correspond to the conductors $d=1,r,s,rs$. Their characters $V_d$ are sums of all linear characters of exact order $d$. In $\mathbb Q K=(\mathbb QH)\rtimes A$ the conductor-one block is $\mathbb Q A$. At each $d>1$ the block is
$$
 E_d\rtimes A\ \simeq\ \operatorname{End}_{E_d^A}(E_d),\qquad E_d=\mathbb Q(\zeta_d).
$$
Indeed $A$ acts faithfully on $E_d$; multiplication and the given field automorphisms define the homomorphism, which is injective by linear independence of distinct field automorphisms and surjective by dimension. The crossed product is untwisted because the group extension is split. Write $W_d$ for its simple module $E_d$. Its restriction to $H$ is $V_d$, and its character vanishes off $H$: after extending scalars to $\mathbb C$, the group permutes the primitive weights freely in $A$-orbits. These blocks and the abelian complement blocks exhaust $\mathbb QK$, and remain matrix algebras over the factors of their centers after every completion. In particular all global and local Schur indices are one.

We have $I_R(V_1)=[\mathbb Q A]$ inflated to $K$, and $I_R(V_d)=nW_d$ for $d>1$. For the latter statement the entire induced module belongs to the same conductor block and has $n\dim W_d$ dimensions. The regular representation of $A$ is primitive in $K_0(\mathbb Q A)$, since the trivial representation occurs once. Thus the torsion subgroup of $\operatorname{coker} I_R$ is $(\mathbb Z/n)^3$ with respective generators $[W_r],[W_s],[W_{rs}]$.

We first show that $[W_{rs}]$ is killed by the map to $\operatorname{coker}I_S$. At $v=r$, label the complex primitive weights of $H$ by $U_r\times U_s$, where $U_t=(\mathbb Z/t)^\times$. The local Galois image is
$$
      D_r=U_r\times\langle r\bmod s\rangle .
$$
Indeed the $r$-th roots generate a totally ramified extension of $\mathbb Q_r$; the $s$-th roots generate the unramified extension with Frobenius $r$. These extensions are linearly disjoint. The action of $A$ on the $D_r$-orbits of primitive weights is free: an element stabilizing such an orbit has its $s$-coordinate in $\langle r\bmod s\rangle$, and (2) makes that coordinate trivial. The $s$-projection is faithful on $A$. Partition the local weight orbits into these free $A$-orbits, choose one local weight orbit from each, and let $X_r$ be the sum of the corresponding simple $\mathbb Q_rH$-modules. They exist with weight multiplicity one since $H$ is cyclic. On $H$, induction sums the $A$-translates of their characters,
$$
 (\operatorname{Ind}_H^K X_r)|_H = \sum_{a\in A} {}^a X_r = \sum_{\lambda \text{ primitive of order } rs} \lambda = V_{rs},
$$
where every primitive weight of order $rs$ appears with integral coefficient one (so this is an exact equality in the integral character lattice, not merely a rational-span relation). Off $H$, the induced character vanishes. Thus $\operatorname{Ind}_H^K X_r$ agrees with the full $\mathbb Q_r$-character of $W_{rs}$, and in particular has the same $r$-singular restriction. Interchanging $r$ and $s$ gives $X_s$. For every prime $v \mid n$, we have $v \nmid |H| = rs$ (since $r, s \equiv 1 \pmod n$), so the edge summand $S_v(H) = 0$ and every $v$-singular element of $K$ lies outside $H$, where $W_{rs}$ vanishes. These are all primes dividing $|K|$, so $[W_{rs}]$ is in the kernel of (1). Its order there is exactly $n$, not just a divisor, by the rational computation.

To exclude additional torsion, evaluate the $r$-singular character at a generator $x$ of $C_r\times1$. Every $\mathbb Q_rH$-character takes an integer value at $x$ constant across all generators of $C_r\times1$: after restriction to $C_r$ only the trivial simple and the sum of all nontrivial weights occur, with values $1,-1$. Thus the value at $x$ of anything induced from $S_r(H)$ is a multiple of $n$. At $x$, the three $W$'s have values $-1,s-1,-(s-1)$, respectively. Since $n\mid s-1$, an element of the kernel has zero $W_r$-coefficient modulo $n$. Evaluation on a generator of $1\times C_s$ instead forces zero $W_s$-coefficient modulo $n$. The kernel has no free part by the torsion statement following (1). This proves the proposition. ∎

**Example.** Set $n=3,r=13,s=103$; the complement may act by $3\bmod13$ and $46\bmod103$. Both have order three. We have $103\equiv-1\pmod{13}$, and $13^{17}\equiv1\pmod{103}$ with $13\not\equiv1\pmod{103}$, so the orders in (2) are two and seventeen. The edge group has order 1339 and each vertex group order 4017. This answers the odd-torsion question following [1, Theorem 1.6].

## 3. Realizing every order

**Lemma.** For every $n\ge2$ there are infinitely many pairs of primes satisfying (2).

**Proof.** By Dirichlet, take a prime $s\equiv1\pmod{4n}$. Put $D=\operatorname{rad}(n)$, $B=\mathbb Q(\zeta_{ns})$, $L_0=\mathbb Q(\zeta_n,s^{1/n})$ (using the positive real root), and $L=L_0B$. We claim that the maximal abelian subextension of $L/\mathbb Q$ is $B$.

The polynomial $T^n-s$ is Eisenstein at any place of $\mathbb Q(\zeta_n)$ above $s$, because the rational prime $s$ does not divide $n$ and is therefore unramified there. Thus the rotations $s^{1/n}\mapsto\zeta_n^j s^{1/n}$ form a cyclic group $C_n\le\operatorname{Gal}(L_0/\mathbb Q)$. Complex conjugation inverts rotations, so the commutator subgroup contains their squares. The fixed field of these squares is $\mathbb Q(\zeta_n)$ for odd $n$, and $\mathbb Q(\zeta_n,\sqrt s)$ for even $n$, by degrees. In the even case $\sqrt s\in\mathbb Q(\zeta_s)$ since $s\equiv1\pmod{4}$ by the quadratic Gauss sum formula. Hence the fixed field is contained in $B$ in both cases. Every commutator in $\operatorname{Gal}(L/\mathbb Q)$ fixes $B$; restriction to $L_0$ maps the commutator subgroup onto the commutator subgroup for $L_0$ since restriction of the Galois groups is surjective. In particular the commutator subgroup of $L$ has order at least $|C_n^2|$, while
$[L:B]=[L_0:L_0\cap B]\le |C_n^2|$. This proves the claim.

Let $M=\mathbb Q(\zeta_{nDs})$. Then $L\cap M=B$, as $M$ is abelian. Choose a unit $a\bmod nDs$ with $a\equiv1+n\pmod{nD}$ and $a\equiv1\pmod{s}$; these congruences are compatible by CRT. The automorphism of $M$ corresponding to $a$ is the identity on $B$. Together with the identity on $L$ it gives an automorphism of $LM$ because both extensions are Galois with intersection $B$. Its conjugates have the same restrictions, since $M$ is abelian. By Chebotarev infinitely many unramified primes $r$ have this Frobenius conjugacy class. Then $r\equiv1\pmod{s}$, and $r-1=n(1+Dk)$ is divisible by $n$ with $\gcd((r-1)/n,n)=1$. Moreover $r$ splits completely in $L$, so $s$ is an $n$-th power in $\mathbb F_r^\times$. Consequently $\operatorname{ord}_r(s)\mid(r-1)/n$, while $\operatorname{ord}_s(r)=1$. This proves (2). ∎

The proposition and lemma together realize every nontrivial finite cyclic group as the *entire* image of rationalization for a virtually free group. No effectivity of the prime-existence theorem is needed for the explicit order-three example.

### References

1. G. Lehner, *The passage from the integral to the rational group ring in algebraic K-theory*, [arXiv:2110.01413v5](https://arxiv.org/pdf/2110.01413v5), 16 October 2025.
2. A. Bartels, W. Lück and H. Reich, *The K-theoretic Farrell–Jones conjecture for hyperbolic groups*, Invent. Math. **172** (2008), 29–70, [doi:10.1007/s00222-007-0093-7](https://doi.org/10.1007/s00222-007-0093-7).

3. I. J. Leary, *A torsion projective class for a group algebra*, Bull. London Math. Soc. **32** (2000), 75–77, [doi:10.1112/S0024609399006566](https://doi.org/10.1112/S0024609399006566).
