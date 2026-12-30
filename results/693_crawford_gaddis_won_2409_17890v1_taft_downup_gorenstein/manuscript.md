# A socle criterion for Gorenstein Taft invariants of down-up algebras

## Abstract

For the noncommutative branch of the inner faithful homogeneous Taft actions on noetherian graded down-up algebras, we give a necessary and sufficient arithmetic condition for the fixed ring to be Artin--Schelter Gorenstein. We transfer the Hilbert-series test to a commutative Cohen--Macaulay invariant domain with the same graded trace, interpret its finite parameter quotient via the intersection of Apéry sets of a simplicial affine semigroup, and evaluate the coordinate maxima in closed form. The resulting criterion yields a unique admissible parameter at every power of two and exactly \(2m+1\) admissible parameters at every odd prime power \(p^m\), determines the exact reciprocity exponent, and accounts uniformly for all composite-order cases.

## 1. The criterion

Work over an algebraically closed field \(K\) of characteristic zero. Let \(n \ge 2\), let \(\omega\) be a primitive \(n\)-th root of unity, and choose a square root \(\eta\) of \(\omega\) of order \(2n\). We treat the family in [1, Theorem 1.1(1)] for noetherian graded down-up algebras (\(\beta \ne 0\)): for any \(0 \le k < n\), the grouplike generator \(g \in T_n\) acts on the degree-one generators \(u, v\) of \(A(\alpha, \beta)\) with eigenvalues \(\omega^{k+1}, \omega^k\), while the skew-primitive generator \(x\) sends \(v\) to a nonzero scalar multiple of \(u\) and kills \(u\). The down-up parameters are
\[
  \alpha = \omega^{-(k+1)}(1 + \eta), \qquad \beta = -\omega^{-2(k+1)}\eta.
\]
The exchanged-generator family in [1, Theorem 1.1(2)]—with reversed diagonal action on \(u, v\), skew-primitive sending \(u\) to a nonzero multiple of \(v\), and parameters \((\omega^{k+1}(1+\theta), -\omega^{2(k+1)}\theta)\) where \(\theta^2 = \omega^{-1}\)—is isomorphic to case (1) via swapping the generators \(u \leftrightarrow v\), which transforms the down-up parameters by \((\alpha, \beta) \mapsto (-\alpha/\beta, 1/\beta)\) and replaces \(\theta\) by the reciprocal root \(\eta = \theta^{-1}\) while preserving \(k\) and \(\operatorname{ord}(\eta) = 2n\) (see [1, Section 3]).

Write \(R = A(\alpha, \beta)^{T_n}\) and set
\[
  r = k + 1, \qquad s = 2k + 1 = 2r - 1, \qquad
  D = \gcd(n, r), \qquad E = \gcd(n, s).
\]

**Theorem.** *Define \(h = 2\) if \(E = 1\), and \(h = E\) otherwise. Then*
\[
  R \text{ is AS Gorenstein} \quad \Longleftrightarrow \quad n \mid hr + Ds.
\]
*In the affirmative case, the ordinary graded Hilbert series \(H_R(t)\) satisfies the functional equation*
\[
  H_R(t^{-1}) = -t^{h + 2D} H_R(t).
\]

The root-order hypothesis \(\operatorname{ord}(\eta) = 2n\) is essential. When \(n\) is odd and one instead chooses the square root of \(\omega\) of order \(n\), the invariant ring is commutative and [1, Corollary 6.7] already gives the exact criterion \(n \mid Er + Ds\), without replacing \(E\) by \(2\) at \(E = 1\). In the order-\(2n\) branch treated here, \(R\) is noncommutative ([1, Lemma 6.10]), and our proof settles the closing observations of [1, Table 1 and p. 2624] regarding powers of two, odd primes, and the uncircled composite-order check marks.

## 2. Transfer to a commutative domain

Let \(G = \langle g \rangle\) be cyclic of order \(n\), and assign degrees and \(\mathbb{Z}/n\mathbb{Z}\)-weights as follows:
\[
\begin{array}{c|rrrr}
            & a    & b & c & d  \\ \hline
\deg        & 2n-1 & 1 & 2 & 2n \\
\mathrm{wt} & -r   & r & s & 0.
\end{array}
\]
Consider the commutative positively graded \(G\)-algebra
\[
  S = K[a, b, c, d] / (a^2 - b^{2n-2} d).
\]
The defining polynomial \(a^2 - b^{2n-2} d\) is homogeneous of degree \(4n - 2\) and semi-invariant of weight \(-2r \equiv (2n-2)r \pmod n\), so the ideal it generates is \(G\)-stable. There is a graded algebra embedding \(S \hookrightarrow K[b, c, z]\) sending \(a \mapsto b^{n-1} z\) and \(d \mapsto z^2\), where \(\deg z = n\). Indeed, \(S\) has a \(K\)-basis consisting of the monomials \(a^\epsilon b^i c^j d^\ell\) with \(\epsilon \in \{0, 1\}\) and \(i, j, \ell \in \mathbb{Z}_{\ge 0}\), whose images \(b^{i + (n-1)\epsilon} c^j z^{2\ell + \epsilon}\) are distinct monomials because the parity of the \(z\)-exponent uniquely recovers \(\epsilon\) and \(\ell\), and then the \(b\)-exponent recovers \(i\). Hence \(S\) and its fixed subring \(S^G\) are commutative domains.

**Lemma.** *The noncommutative fixed ring \(R\) is AS Gorenstein if and only if the commutative domain \(S^G\) is Gorenstein.*

*Proof.* Because \(g x = \omega x g\), the kernel \(A^x\) is \(g\)-stable and \(R = (A^x)^G\). For each \(g^v \in G\), the graded trace series of \(g^v\) on the basis \(\{a^\epsilon b^i c^j d^\ell\}\) of \(S\) is
\[
  \operatorname{Tr}_S(g^v; t)
  = \frac{1 + \omega^{-vr} t^{2n-1}}{(1 - \omega^{vr} t)(1 - \omega^{vs} t^2)(1 - t^{2n})}.
\]
Multiplying numerator and denominator by \(1 - \omega^{-vr} t^{2n-1}\) yields the exact rational expression established for \(\operatorname{Tr}_{A^x}(g^v; t)\) in [1, Lemma 6.11]. Averaging over the finite cyclic group \(G\) in characteristic zero projects onto weight zero and gives \(H_{S^G}(t) = H_{(A^x)^G}(t) = H_R(t)\). No Molien formula for the nonsemisimple Taft algebra \(T_n\) is used.

We verify the hypotheses of the noncommutative and commutative Stanley criteria on both sides:
- On the noncommutative side, [1, Proposition 5.19 and Corollary 5.20] realize \(A^x\) as a regular-normal quotient of a noetherian iterated Ore extension and prove it is AS Gorenstein; as established in [1, Section 6, immediately before Lemma 6.11], the finite-group fixed ring \(R = (A^x)^G\) is therefore a connected locally finite graded AS Cohen--Macaulay PI domain, and it is noetherian as the averaging idempotent corner of the finite free extension \(A^x \# KG\). Every noetherian connected graded PI domain has enough normal elements (in any nontrivial graded prime factor, the nonzero augmentation ideal meets the center, supplying a nonzero homogeneous central element), so both the first branch of Jørgensen--Zhang [2, Theorem 6.2] and its PI specialization [1, Theorem 2.12] apply to \(R\).
- On the commutative side, \(S^G\) is a connected positively graded noetherian commutative integral domain which is finite free over the three-variable polynomial subring \(P\) constructed in Section 3, hence Cohen--Macaulay of Krull dimension \(\dim S^G = 3 = \operatorname{GKdim} R\). By Stanley [3, Theorem 4.4] (which requires positive grading and connectedness, not degree-one generation), \(S^G\) is Gorenstein if and only if \(H_{S^G}(t)\) satisfies the functional equation \(H_{S^G}(t^{-1}) = (-1)^3 t^m H_{S^G}(t) = -t^m H_{S^G}(t)\) for some integer \(m\).

Since \(H_R(t) = H_{S^G}(t)\) has a pole of order \(3\) at \(t = 1\) (fixing the sign in [2, Theorem 6.2] to \(-1\)), both sides satisfy Gorensteinness if and only if this same rational function satisfies Hilbert reciprocity. Note that this transfers only the Hilbert-series criterion and does not assert an algebra isomorphism between \(R\) and \(S^G\). \(\square\)

## 3. Simplicial semigroup structure and socle calculation

Put \(B = n/D\) and \(C = n/E\), the exact additive orders of \(r\) and \(s\) in \(\mathbb{Z}/n\mathbb{Z}\). The elements \(b^B, c^C, d\) lie in \(S^G\) and are algebraically independent inside \(K[b, c, z]\). Dividing the \(b\)- and \(c\)-exponents of any \(G\)-invariant basis monomial \(a^\epsilon b^i c^j d^\ell\) by \(B\) and \(C\) respectively shows that \(S^G\) is finite free over the homogeneous polynomial subring \(P = K[b^B, c^C, d]\) with monomial basis indexed by
\[
  \mathcal{F} = \big\{ (\epsilon, i, j) \in \mathbb{Z}^3 :
    0 \le \epsilon \le 1,\ 0 \le i < B,\ 0 \le j < C,\
    r(i - \epsilon) + sj \equiv 0 \pmod n \big\}.
\]
In particular, \((b^B, c^C, d)\) is a homogeneous regular sequence on \(S^G\). Let \(U = S^G / (b^B, c^C, d) S^G\). Under the embedding \(S \hookrightarrow K[b, c, z]\), the invariant monomials form a positive simplicial affine semigroup \(\Lambda \subset \mathbb{Z}_{\ge 0}^3\) with extremal ray parameters \(e_1 = (B, 0, 0)\), \(e_2 = (0, C, 0)\), and \(e_3 = (0, 0, 2)\), and the image of \(\mathcal{F}\) is precisely the intersection of the Apéry sets \(\bigcap_{m=1}^3 \operatorname{Ap}(\Lambda, e_m)\).

In the finite-dimensional graded Artinian quotient \(U\), the product of two basis monomials indexed by \(x, y \in \mathcal{F}\) corresponds to coordinatewise addition \(x + y\) when the sum remains inside the box \([0,1] \times [0, B-1] \times [0, C-1]\), and vanishes otherwise: a carry in the \(b\)- or \(c\)-coordinate extracts \(b^B\) or \(c^C\) with \(G\)-invariant cofactor, while \(\epsilon_1 = \epsilon_2 = 1\) produces \(a^2 b^{i_1+i_2} c^{j_1+j_2} = d \cdot b^{2n-2+i_1+i_2} c^{j_1+j_2} \in d S^G\) because the cofactor has weight \(r(i_1-1)+sj_1+r(i_2-1)+sj_2 \equiv 0 \pmod n\).

By the general theorem of Rosales and García-Sánchez [4, Theorems 4.6 and 4.8] for Cohen--Macaulay simplicial affine semigroups, \(S^G\) is Gorenstein if and only if this intersection of Apéry sets has a unique maximal element under the semigroup order. In our box coordinates this criterion admits a direct self-contained proof:
- Whenever \(y > x\) in the componentwise order on \(\mathcal{F}\), the difference \(y - x\) lies in \(\mathcal{F} \setminus \{(0,0,0)\}\) and multiplying the basis monomial \(m_x\) by \(m_{y-x}\) yields \(m_y \ne 0\) in \(U\). Conversely, any nonzero product with a positive-degree basis element strictly increases the index triple. If a linear combination \(u = \sum_{x \in \mathcal{F}} c_x m_x\) has a nonzero coefficient \(c_{x_0}\) at a nonmaximal triple \(x_0 < y\), then multiplying \(u\) by \(m_{y - x_0}\) produces \(m_y\) with coefficient precisely \(c_{x_0} \ne 0\) (distinct surviving products from distinct triples remain distinct by cancellation in \(\mathbb{Z}^3\)). Thus \(\operatorname{soc}(U)\) has as a basis the set of maximal elements of \((\mathcal{F}, \le)\).
- Since \(S^G\) is finite free over \(P\), its graded canonical module is \(\omega_{S^G} \cong \operatorname{Hom}_P(S^G, P)\) up to degree shift, whose reduction modulo \(P_+\) is the graded \(K\)-dual \(U^*\); by duality the minimal number of \(U\)-generators of \(U^*\) equals \(\dim_K \operatorname{soc}(U)\). Graded Nakayama lifts a single generator of \(U^*\) to a surjection \(S^G(\delta) \twoheadrightarrow \omega_{S^G}\), which is automatically injective because both modules are finite free of the same rank over the domain \(P\) (and conversely an isomorphism forces \(\dim_K \operatorname{soc}(U) = 1\)).
- A finite poset has a unique maximal element if and only if it has a greatest element, i.e., if and only if the vector of the three individual coordinate maxima belongs to \(\mathcal{F}\).

Our main calculation evaluates these coordinate maxima in closed form. Because \(s = 2r - 1\), we have \(\gcd(r, s) = 1\), hence \(\gcd(D, E) = 1\), \(E \mid B\), and \(D \mid C\).
- For fixed \(\epsilon \in \{0, 1\}\) and \(i \in [0, B-1]\), the congruence \(sj \equiv -r(i - \epsilon) \pmod n\) has a solution \(j \in [0, C-1]\) if and only if \(E \mid i - \epsilon\) (as \(j\) ranges over a full period modulo \(C = n/E\)).
- Symmetrically, for fixed \(\epsilon\) and \(j \in [0, C-1]\), there exists \(i \in [0, B-1]\) satisfying the congruence if and only if \(D \mid j\).
- Both layers occur in \(\mathcal{F}\): take \(j = 0\) and the unique \(i \in [0, B-1]\) congruent to \(\epsilon \pmod B\). Thus the maximum first coordinate is \(1\), and the maximum third coordinate is \(J = C - D\).
- For the second coordinate, if \(E = 1\) then every \(i \in [0, B-1]\) occurs in both layers, giving maximum \(I = B - 1\). If \(E > 1\), layer \(\epsilon = 0\) attains maximum \(B - E\) while layer \(\epsilon = 1\) attains maximum \(B - E + 1 < B\), giving \(I = B - E + 1\). Setting \(h = 2\) if \(E = 1\) and \(h = E\) if \(E > 1\) unifies both cases as
\[
  I = B - h + 1.
\]
Hence the unique candidate greatest element is \((1, I, J) = (1, B - h + 1, C - D)\), including in the degenerate boundary cases \(B = 1\) (where \(D = n, E = 1, I = 0\)) and \(C = 1\) (where \(E = n, D = 1, J = 0\)). Using \(rB \equiv sC \equiv 0 \pmod n\), its weight is
\[
  r(I - 1) + sJ = r(B - h) + s(C - D) \equiv -hr - Ds \pmod n.
\]
Thus \((1, I, J) \in \mathcal{F}\) if and only if \(n \mid hr + Ds\), proving the claimed equivalence.

In the affirmative case, the involution \(x \mapsto (1, I, J) - x\) preserves \(\mathcal{F}\) and pairs degrees symmetrically about \(L = (2n - 1) + I + 2J\), so the finite numerator polynomial satisfies \(H_U(t^{-1}) = t^{-L} H_U(t)\). Dividing by \((1 - t^B)(1 - t^{2C})(1 - t^{2n})\) gives
\[
  H_R(t^{-1}) = -t^{B + 2C + 2n - L} H_R(t) = -t^{h + 2D} H_R(t),
\]
completing the proof of the Theorem. \(\square\)

## 4. Consequences and comparison with finite tables

1. **Powers of two (\(n = 2^m, m \ge 1\)).** Since \(s = 2k + 1\) is odd, \(E = 1\) and \(h = 2\). Dividing \(2r + Ds \equiv 0 \pmod n\) by \(D\) gives \(B \mid 2(r/D) + s\). The right-hand side is odd while \(B = n/D\) is a power of two, forcing \(B = 1\), i.e., \(D = n\) and \(k = n - 1\). This establishes the uniqueness observed in [1, p. 2624] for all powers of two.
2. **Odd primes (\(n = p\)).** The cases \(D = p\) (\(r \equiv 0\)) and \(E = p\) (\(s \equiv 0\)) yield one solution each; otherwise \(D = E = 1\) and the criterion reduces to \(2r + s = 4k + 3 \equiv 0 \pmod p\). These three solutions are distinct for every odd prime \(p\) and coincide with the three sufficient classes of [1, Theorem 6.24], confirming the prime pattern observed in [1, p. 2624] for all odd primes.
3. **Odd prime powers (\(n = p^m, p \ge 3\)).** We obtain exactly \(2m + 1\) solutions:
   - *Case \(E = 1\):* Stratify by \(D = p^t\) (\(0 \le t \le m\)). For \(t = m\) we get the unique solution \(r \equiv 0 \pmod n\). For \(0 \le t < m\), write \(r = p^t v\) with \(p \nmid v\); dividing \(2r + D(2r - 1) \equiv 0 \pmod{p^m}\) by \(p^t\) gives \(2(1 + p^t) v \equiv 1 \pmod{p^{m-t}}\). The coefficient \(2(1 + p^t)\) is a unit modulo \(p\) (equal to \(4\) at \(t = 0\) and congruent to \(2\) for \(t > 0\)), yielding a unique unit \(v \bmod p^{m-t}\); its induced \(s = 2r - 1\) satisfies \(s \equiv -1/2\) (\(t = 0\)) or \(s \equiv -1\) (\(t > 0\)) modulo \(p\), automatically ensuring \(E = 1\). This branch contributes \(m + 1\) distinct parameters.
   - *Case \(E = p^t > 1\) (\(1 \le t \le m\)):* Then \(D = 1\). For \(t = m\) we get the unique solution \(s \equiv 0 \pmod n\). For \(1 \le t < m\), write \(s = p^t w\) with \(p \nmid w\); using \(2r = s + 1\) and dividing \(2(Er + s) = E(s + 1) + 2s \equiv 0 \pmod{p^m}\) by \(p^t\) gives \((p^t + 2) w \equiv -1 \pmod{p^{m-t}}\). Again \(p^t + 2 \equiv 2 \pmod p\) is a unit, giving a unique unit \(w \bmod p^{m-t}\) and (since \(2\) is invertible modulo \(p^m\)) a unique \(k \bmod n\). This disjoint branch contributes \(m\) parameters, for a total of \(2m + 1\) (for instance, \(5\) parameters at \(n = 9\), explaining the two uncircled entries \(k = 1, 5\) in [1, Table 1]).
4. **General composite orders.** For general composite \(n\), the uncircled check marks tabulated in [1, Table 1] arise precisely from mixed coprime divisor pairs \((D, E)\) and the boundary shift \(h = 2\) at \(E = 1\), rather than from triviality of either homological determinant. For example, at \(n = 12\) the five successful parameters in [1, Table 1] are \(k = 1, 3, 4, 7, 11\): the first four have \((D, E) = (2, 3), (4, 1), (1, 3), (4, 3)\) and satisfy \(12 \mid hr + Ds\) directly, whereas only \(k = 11\) lies in the sufficient families of [1, Theorem 6.24]. Similarly, the criterion reproduces all \(15\) rows of [1, Table 1] (\(2 \le n \le 16\)), including all \(12\) uncircled entries.

## References

1. S. Crawford, J. Gaddis, and R. Won, Actions of Taft Algebras on Noetherian Down-Up Algebras, *Transformation Groups* **31** (2026), no. 3, 2581--2626. [DOI: 10.1007/s00031-025-09921-3](https://doi.org/10.1007/s00031-025-09921-3).
2. P. Jørgensen and J. J. Zhang, Gourmet's Guide to Gorensteinness, *Advances in Mathematics* **151** (2000), no. 2, 313--345. [DOI: 10.1006/aima.1999.1897](https://doi.org/10.1006/aima.1999.1897).
3. R. P. Stanley, Hilbert functions of graded algebras, *Advances in Mathematics* **28** (1978), no. 1, 57--83. [DOI: 10.1016/0001-8708(78)90045-2](https://doi.org/10.1016/0001-8708(78)90045-2).
4. J. C. Rosales and P. A. García-Sánchez, On Cohen--Macaulay and Gorenstein simplicial affine semigroups, *Proceedings of the Edinburgh Mathematical Society* (2) **41** (1998), no. 3, 517--537. [DOI: 10.1017/S0013091500019866](https://doi.org/10.1017/S0013091500019866).
