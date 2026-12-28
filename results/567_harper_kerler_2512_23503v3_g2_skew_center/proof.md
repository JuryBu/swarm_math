# The two middle power root vectors for a six-term braid

## Abstract

For a primitive root of unity of order greater than six, the two skew-polynomial subalgebras of the unrestricted positive quantum group of type $G_2$ attached to the two longest words coincide over $\mathbb{Z}[\zeta, 1/[3]_\zeta!]$. We give both middle-generator changes in ascending PBW order. The numbers of nonzero terms are six and three; the roles reverse when three divides the order of $\zeta^2$. The proof separates the support statement, which follows by transposing divided-power Frobenius and using a coordinate summand, from a low-weight calculation of the coefficients. A height sign is needed when the order of $\zeta$ is divisible by four, resolving a sign discrepancy with the unsigned comparison in Tanisaki's braid convention.

## 1. The statement and the formulas

Use the conventions of Harper and Kerler [HK, Sections 4--6]: $i$ is short, $j$ long, $a_t, b_t$ are the alternating prefixes of length $t$ beginning with $i, j$, respectively, and $E_w = \Gamma_{w^\flat}(E_{\tau(w)})$, where $\Gamma_i = T_i^{-1}$. Write $k = \operatorname{ord}(\zeta) > 6$, $r = \operatorname{ord}(\zeta^2)$, $g = (r, 3)$, $d_\beta = (\beta, \beta)/2$, $r_d = r/(r, d)$, and $X_w = E_w^{r_{d_w}}$. In prefix order the six roots, in coordinates relative to $(i, j)$, are
$$
(1, 0), (3, 1), (2, 1), (3, 2), (1, 1), (0, 1).
$$
Their $d$'s alternate $1, 3$. The opposite order reverses this list. The involutive word-reversing anti-automorphism $\rho = \mho$ fixes $E_i, E_j$ and the coefficient ring; $E_{b_{7-t}} = \rho(E_{a_t})$, so on ascending PBW monomials $\rho$ reverses both indices and multiplication order simultaneously:
$$
\rho(A_1^{m_1} \cdots A_6^{m_6}) = B_1^{m_6} \cdots B_6^{m_1},
$$
where $A_t = X_{a_t}$, $B_t = X_{b_t}$ (and identically for the rescaled generators $P_t$ below). Note that by [HK, (6.26), (6.30)--(6.32)], the $q$-commutation factor between $A_\alpha$ and $A_\beta$ is $\zeta^{(r_\alpha \alpha, r_\beta \beta)}$: these root powers mutually commute in type $G_2$ when $k$ is odd or $4 \mid k$ (without being central in the full ambient algebra), whereas when $k \equiv 2 \pmod 4$ distinct pairs can anticommute (for instance, the simple short and long powers acquire the exchange sign $(-1)^{3r/g} = -1$). Reversing only the generator labels without reversing the multiplication order is therefore not the operation of $\rho$.

Put
$$
D = \mathbb{Z}[\zeta, 1/[3]_\zeta!], \quad e = (-1)^{[k \equiv 2 \pmod 4]}, \quad
h_d = (-1)^{[4 \mid k] + r_d + 1} \zeta^{-d \binom{r_d}{2}} (\zeta^d - \zeta^{-d})^{r_d}, \qquad P_t = h_{d_{a_t}} X_{a_t}.
$$
Here $[n]_q = (q^n - q^{-n})/(q - q^{-1})$; integer exponents on signs use indicator brackets. For a string $m = m_1 \ldots m_6$, write $P^m = P_1^{m_1} \cdots P_6^{m_6}$ **in that order**. The following two ordered polynomials are specified by (string, coefficient) pairs:

| polynomial | nonzero terms |
|---|---|
| $L$ | $001000: 1,\ 100010: 2e,\ 200001: e$ |
| $H$ | $000100: 1,\ 001010: 3,\ 010001: -e,\ 100020: 3e,\ 200011: 3,\ 300002: 1$ |

A superscript $R$ means reverse **each string** and form the monomial in ascending order again, not substitute names in a noncommutative product.

**Theorem.** If $g = 1$, then $h_3 X_{b_3} = H(P)$ and $h_1 X_{b_4} = L(P)$. If $g = 3$, then $h_3 X_{b_3} = L^R(P)$ and $h_1 X_{b_4} = H^R(P)$. After division by $h_3, h_1$, respectively, every coefficient lies in $D$. In particular, [HK, Conjecture 6.20] holds.

The divisions in this display describe coefficients in the fraction field; they do not instruct one to invert $\zeta - \zeta^{-1}$ in $D$. For example at $k = 8$, putting $A_t = X_{a_t}$, one gets
$$
X_{b_4} = A_3 + 8 \zeta^2 A_1 A_5 + 16 A_1^2 A_6.
$$

## 2. Support and descent

We work temporarily over $\mathbb{C}$. Use the dual specialization of the positive half of De Concini--Procesi and the negative Lusztig divided-power half, with their homogeneous Drinfeld pairing. For each reduced expression, Tanisaki [T, §2.8 and (2.10), pp. 56, 60] gives mutually orthogonal PBW monomials in descending order: the entries on the positive side are $a_\beta = (q_\beta - q_\beta^{-1}) e_\beta$, and those on the negative side are $f_\beta^{(n)}$. At equal multi-index $n$ the pairing is
$$
\prod_\beta (-1)^{n_\beta} q_\beta^{\binom{n_\beta}{2}}. \tag{1}
$$
These bases and the pairing specialize, including at the source parameter $e = \pm 1$. At $\zeta$ the factors $\zeta_\beta - \zeta_\beta^{-1}$ are nonzero: on the **field** level this is also the unrestricted positive algebra of [HK]. At $e = \pm 1$ the $a'_\beta$ are specialized generators of the dual integral form, not the numerical expression $0 \cdot e'_\beta$.

Let $\Delta' = \{r_\beta \beta : \beta \in \Delta\}$, $\alpha'_u = r_u \alpha_u$, and $e'_u = \zeta_u^{r_u^2}$ be the simple-root parameters in this datum (here $r_u = r_{d_u}$). This is $G_2$, with short/long interchanged precisely when $g = 3$; the parameter on its short root is $e$. Use Lusztig's modified divided-power Frobenius [Lu, 35.1.9; T, §4.3]: on an admissible weight idempotent it kills $f_u^{(n)}$ unless $r_u \mid n$, and otherwise sends it to $f'_u{}^{(n/r_u)}$; it has the identical rule on positive divided powers. Weight idempotents outside $P' = \{\lambda : \langle \alpha_u^\vee, \lambda \rangle \in r_u \mathbb{Z}\}$ go to zero. The resulting map on the negative half is word independent. Write $F^*$ for its transpose under (1), using the finite-dimensional homogeneous pieces. This is the positive-half support/orthogonal-complement architecture underlying [T, Proposition 4.1, (4.6)--(4.7), pp. 69--70] and independently developed over rings (with torally modified even parts and additional coefficient hypotheses) in Losev--Tsymbaliuk--Vu [LTV, Lemma 5.26(a), Definition 6.2, and Lemma 6.3(b)]; Baumann [B, Lemma 6.2(iii)] likewise establishes the divisible-index principle for divided-power PBW parameters using the braid convention $T'_{i,-1}$ on the half. No multiplicativity of the transpose is needed. What is specific to the present paper is not this abstract support architecture, but the exact signed braid comparison below together with the two explicit unscaled polynomials over the lattice $D$ for all primitive orders $k > 6$.

**Braid sign.** On a negative PBW root divided power of exponent $r_\beta n$ for the braid convention in [T, §2.8], Frobenius has scalar
$$
s_\beta^n, \qquad s_\beta = (-1)^{[4 \mid k](\operatorname{ht}_{\Delta'}(r_\beta \beta) - 1)} \tag{2}
$$
relative to the corresponding primed root divided power of exponent $n$. Other exponents are killed.

Here are the sign details. On distinct nodes the divided braid expression on $e_v^{(N)}$ has terms $e_u^{(s)} e_v^{(N)} e_u^{(t)}$ with $s + t = -a_{uv} N$ and coefficient $(-1)^s q_u^{-t}$; on $f_v^{(N)}$ the corresponding coefficient is $(-1)^t q_u^s$ (the divided braid formulas, [Lu, Chapters 37, 39]; compare [HK, Corollary 5.8, (5.52)--(5.53)]). Frobenius retains only $N = r_v n, s = r_u S, t = r_u T$, hence $S + T = -a'_{uv} n$. If $r_u$ is odd, then $q_u^{r_u} = q_u^{r_u^2}$ at specialization and both comparisons have scalar one. If $4 \mid k$, both $r_u$ are even, $\zeta_u^{r_u} = -1$, and $e'_u = 1$. Comparing either coefficient with its primed counterpart gives $(-1)^{S+T} = (-1)^{\langle \alpha'_u{}^\vee, n \alpha'_v \rangle}$, independent of the summand. These are the only two cases for $d = 1, 3$. On the same node, the formulas $T_u(e_u) = -f_u k_u$, $T_u(f_u) = -k_u^{-1} e_u$ give no residual sign: for example the $e$-coefficient is $(-1)^N \zeta_u^{-N(N-1)}$ before the toral weight factor. At $N = r_u n$ its ratio to $(-1)^n (e'_u)^{-n(n-1)}$ is $(-1)^{(r_u - 1)n} (\zeta_u^{r_u})^{(r_u - 1)n} = 1$. The inverse toral exponent gives the same cancellation on $f$. Toral weight factors agree since $\langle \alpha_u^\vee, \lambda \rangle = r_u \langle \alpha'_u{}^\vee, \lambda \rangle$ for admissible weights. Nonadmissible idempotents remain nonadmissible under reflections. Thus on the modified algebra the commutation on simple divided generators and idempotents extends to products, with the weight character $(-1)^{[4 \mid k] \langle \alpha'_u{}^\vee, \gamma \rangle}$ on a surviving homogeneous weight $\gamma$; on generators killed by Frobenius both compositions vanish. This character is unchanged by reflecting $\gamma$. Along the braid word its exponents telescope, since $\operatorname{ht}(\gamma) - \operatorname{ht}(s_u \gamma) = \langle \alpha'_u{}^\vee, \gamma \rangle$. Starting at a simple root gives (2).

*Sign discrepancy with Tanisaki [T, (4.7)].* In the printed convention of [T, §2.8] at $k = 8$ ($r_u = r_v = N = 4$) with long node $u$ acting on short node $v$ ($-a_{uv} = 1$), the two surviving terms of $T_u(f_v^{(4)})$ after Frobenius are $(-1)^0 \zeta_u^{12} f'_u f'_v + (-1)^4 \zeta_u^{0} f'_v f'_u = -f'_u f'_v + f'_v f'_u$, whereas the primed braid image is $T_u(f'_v) = +f'_u f'_v - f'_v f'_u$. By PBW linear independence these differ by a minus sign, so the unsigned display immediately preceding [T, Proposition 4.1] and hence [T, (4.7)] cannot hold literally in those simultaneous conventions when $4 \mid k$. Equation [T, (4.6)] and the divisible-index support assertion remain completely valid, as does Baumann's zero/nonzero support statement [B, Lemma 6.2(iii)] under its braid convention $T'_{i,-1}$; our proof uses the corrected positive-half transpose incorporating $s_\beta$ from (2).

Put $c_\beta = (-1)^{r_\beta + 1} \zeta_\beta^{-\binom{r_\beta}{2}}$. By (1), the transpose carries each descending primed PBW monomial to the descending monomial of $r_\beta$-multiple exponents, with scalar $\prod_\beta (s_\beta c_\beta)^{n_\beta}$. Indeed, take the ratio of (1) at the two parameters using $e'_\beta = \zeta_\beta^{r_\beta^2}$. Conjugate this linear map on both positive halves by their word-reversing anti-automorphisms $\rho$. [HK, Proposition 5.2 and (5.16)] identify $\rho$ of the ordinary Tanisaki--Lusztig root vectors with the $\Gamma$-root vectors; multiplication order reverses. We now have an intrinsic image whose basis in **either** word consists of the ascending pure-power PBW monomials, up to nonzero scalars. Hence their spans coincide over $\mathbb{C}$.

For integral descent, the complete ascending PBW monomials constitute a $D$-basis of the unrestricted positive half [HK, Proposition 5.17, Theorem 5.18, and Corollary 6.3]; the power subalgebra has as $D$-basis precisely the subset with each exponent divisible by the appropriate $r_d$ [HK, Proposition 6.10]. For any subset $J$ of a basis $M = \bigoplus_t D m_t$ one has
$$
M \cap \operatorname{span}_{\mathbb{C}}\{m_t : t \in J\} = \bigoplus_{t \in J} D m_t
$$
inside $M \otimes_D \mathbb{C}$, simply by reading coordinates. Apply this to the two field spans. This argument would fail for a nonsaturated rescaling of a basis. It proves equality in the stated ring $D$ (unlike the base-changed rings with inverted $v^{2s} - 1$ or toral modifications in [LTV, §6]), with its inherited grading. In the dihedral Weyl group there is no braid shorter than six, so only the longest element has two reduced expressions.

## 3. The small coordinate calculation

We give the calculation of the image coordinates at $e = \pm 1$. Generic PBW transition matrices in type $G_2$ can also be approached via $R$-matrix intertwiners (Kuniba--Okado--Yamada [KOY, Theorem 5 and §5.4]); here we compute the two low-weight degree-$(2, 1)$ and $(3, 2)$ tables directly in the free algebra modulo the short Serre relation so that specialization in the dual integral form at $v = e = \pm 1$ never divides by a vanishing factorial. Work generically with short generator $x$, long generator $y$, and parameter $v$; let $D_d(v) = v^d - v^{-d}$. Write $A$ for the six $\Gamma$-root vectors for the word starting short and $B = \rho(A_6, \ldots, A_1)$ for the other list. Set $V = v^{-3} yx - xy$, and $f_n = [n]_v!$. The following free-word formulas suffice:
$$
\begin{split}
U &= \sum_{t=0}^3 (-1)^t v^{t-3} x^{3-t} y x^t / (f_t f_{3-t}), \\
C &= v^{-4} x^2 y / [2] - v^{-2} xyx + yx^2 / [2], \\
J &= \sum_{t=1}^3 \sum_{h=0}^{t-1} \frac{(-1)^{t+1} v^{t-3-3h}}{f_t f_{3-t}} V^{3-t+h} x V^{t-1-h}, \\
A &= (x, U, C, \rho(J), \rho(V), y).
\end{split}
$$
In fact $U = \Gamma_i(y)$, $V = \Gamma_j(x)$. In $\Gamma_i(V)$ the terms with a remaining $F_i$ cancel, leaving $K_i^{-1} [F_i, U]$; commuting $F_i$ across each occurrence of $x$ gives $C$. In $\Gamma_j(U)$ replace $x$ by $V$, $y$ by $-K_j^{-1} F_j$. Using $[F_j, V] = v^{-3} x K_j$, $K_j V K_j^{-1} = v^3 V$, the commutator terms give $J$. The terms with $F_j$ on the right sum to zero by the degree-three quantum binomial identity (or the positivity of this root vector). Reversal then gives the displayed list.

Let $p = v^4 + v^2 + 1$. Express $D_d(v) B_t$ in ascending monomials of $D_{d_s}(v) A_s$. The complete tables are:

| $t$ | string | coefficient |
|---|---|---|
| 4 | 001000 | $v^{-4}$ |
| 4 | 100010 | $(v^2 + 1) v^{-5}$ |
| 4 | 200001 | $v^{-5}$ |
| 3 | 000100 | $v^{-6}$ |
| 3 | 001010 | $p v^{-8}$ |
| 3 | 010001 | $-(v^4 + v^2 - 1) v^{-9}$ |
| 3 | 100020 | $p v^{-9}$ |
| 3 | 101001 | $-(v^4 - 1) p v^{-11}$ |
| 3 | 200011 | $p v^{-12}$ |
| 3 | 300002 | $v^{-12}$ |

For an explicit elimination procedure, list all strings by equating the two simple-root coefficients of the monomial with those of $B_t$; there are three or seven. Insert the displayed free-word formulas in each column and in the target. In degree $(2, 1)$ there is no Serre relation. In degree $(3, 2)$ use exactly the three columns $x^h (y^2 x - [2]_{v^3} yxy + xy^2) x^{2-h}$, $0 \le h \le 2$. These three relations have different leading words for the ordering that moves $x$ left through $y^2$. Reducing $yyx \longmapsto (v^3 + v^{-3}) yxy - xyy$ therefore checks the table directly in a seven-dimensional coordinate space. For instance the unscaled coefficients for $B_4$ are $v^{-4}, (v^2 + 1) v^{-5} D_1, v^{-5} D_1 D_3$ in the three displayed positions. This also gives a calculation entirely in Laurent rational functions without dividing by a vanishing specialization of $D_d$.

Specialize the table **in the dual form** at $v = e$. If $g = 3$, the original first node is long in the new datum. Exchanging word roles and applying $\rho$ gives the reversed strings and interchanges the two rows of the change (reversing both generator indices and multiplication order simultaneously, with zero permutation cost). Transposing back multiplies each coefficient by the product of $s_\alpha c_\alpha D_{d_\alpha}(\zeta)^{r_\alpha}$ for its monomial and divides by the analogous target factor. Homogeneity in the primed root lattice cancels the heights in (2), leaving $(-1)^{[4 \mid k](\sum m_t - 1)}$. This is exactly the common sign incorporated into $h_d$. We obtain the formulas of §1.

## References

[B] P. Baumann, *The canonical basis and the quantum Frobenius morphism*, [arXiv:1201.0303](https://arxiv.org/abs/1201.0303).

[HK] M. Harper and T. Kerler, *Hopf Ideals, Integrality, and Automorphisms of Quantum Groups at Roots of 1*, [arXiv:2512.23503v3](https://arxiv.org/abs/2512.23503v3), 2026.

[KOY] A. Kuniba, M. Okado, and Y. Yamada, *A common structure in PBW bases of the nilpotent subalgebra of $U_q(\mathfrak{g})$ and quantized algebra of functions*, SIGMA **9** (2013), 049, [arXiv:1302.6298](https://arxiv.org/abs/1302.6298).

[LTV] I. Losev, A. Tsymbaliuk, and H. Vu, *Frobenius centers and PBW bases for quantum groups at roots of unity*, [arXiv:2601.06696](https://arxiv.org/abs/2601.06696), 2026.

[Lu] G. Lusztig, *Introduction to Quantum Groups*, Birkhäuser, 1993, Chapters 35, 37, 39, and 41.

[T] T. Tanisaki, *The center of a quantized enveloping algebra at an even root of unity*, Osaka J. Math. **53** (2016), 47--81, [publisher PDF](https://ir.library.osaka-u.ac.jp/repo/ouka/all/58904/ojm53_01_047.pdf).
