# The Density of Finite Algebras Without Nonzero Proper Subalgebras (Problem 10)

## Abstract

Fix a finite field $\mathbb{F}_q$ of order $q$. For a uniformly random bilinear multiplication on $V = \mathbb{F}_q^m$, we prove that the number $X$ of one-dimensional subalgebras converges in distribution to a Poisson random variable of mean $\lambda = q/(q-1)$ as $m \to \infty$, via a direct rank-gap bound on quadratic evaluation functionals over all finite fields (including characteristic $2$) and truncated Bonferroni inequalities. Combining this with the vanishing of proper subalgebras of dimensions $2 \le d \le m - 1$ (already established on isomorphism classes in Bahturin and Olshanskii [1, Theorem 23]) and a weighted stabilizer-moment estimate $\mathbb{E}[|\operatorname{Aut}(A)| - 1] = o(1)$ (which also follows from [1, Theorem 21], here given an explicit self-contained bound), we determine the exact asymptotic density of isomorphism classes $\omega_q(m)$ of $m$-dimensional $\mathbb{F}_q$-algebras without nonzero proper subalgebras:
\[
 \lim_{m \to \infty} \frac{\omega_q(m)}{q^{m^3 - m^2}} = \frac{e^{-q/(q-1)}}{\prod_{i=1}^\infty (1 - q^{-i})} > 0.
\]
This resolves Problem 10 at the end of Section 6.4 (p. 63) of Bahturin and Olshanskii [1] affirmatively with the exact limiting constant.

## 1. Statement, Scope, and Prior Results

Let $V = \mathbb{F}_q^m$ for a fixed prime power $q$. An algebra on $V$ is a bilinear map $V \times V \to V$ with no prior assumption of associativity, commutativity, or identity; two algebras are isomorphic if they lie in the same orbit under $G = \operatorname{GL}(V)$ acting by $(g \cdot A)(x, y) = g A(g^{-1} x, g^{-1} y)$. Following [1, §3.4, p. 23], an algebra is *minimal* (has no proper nonzero subalgebra) if it has no subalgebra of dimension $d$ with $1 \le d \le m - 1$ (note that a $1$-dimensional subspace $L = \langle v \rangle$ is a subalgebra precisely when $v^2 \in L$, including the nilpotent case $v^2 = 0$). Let $\omega_q(m)$ denote the number of isomorphism classes of $m$-dimensional $\mathbb{F}_q$-algebras without nonzero proper subalgebras, and put
\[
 c_q = \prod_{i=1}^\infty (1 - q^{-i}) > 0, \qquad \lambda = \frac{q}{q - 1}.
\]

**Theorem.** *For every fixed prime power $q$, as $m \to \infty$,*
\[
 \frac{\omega_q(m)}{q^{m^3 - m^2}} \longrightarrow \frac{e^{-\lambda}}{c_q} > 0.
\]
*Both the proportion of uniformly sampled labelled multiplication tables and the proportion of uniformly sampled isomorphism classes having no nonzero proper subalgebra converge to $e^{-\lambda}$; the extra factor $c_q^{-1}$ comes from the normalization $q^{m^3 - m^2} = (q^{m^3}/|G|) \cdot \prod_{i=1}^m (1 - q^{-i})$.*

*Scope and prior attribution.* In [1], Theorem 21 (p. 57) already determines the total isomorphism-class count $\phi(m) = q^{m^3 - m^2 + c - O(q^{-m})}$ ($c = -\log_q c_q$) and proves exponential decay of the fraction of non-rigid isomorphism classes, which by the Burnside orbit identity already implies $\mathbb{E}[|\operatorname{Aut}(A)|] = \phi(m)|G|/q^{m^3} = 1 + O_q(q^{-m})$ (see also Verhulst [2] for general finite-field algebra orbit counting, and Artamonov [3, 4] for structure and cyclic automorphism groups of prime-dimensional algebras without subalgebras or nilpotents). Moreover, [1, Theorem 23, p. 61] already proves at the isomorphism-class level that generic algebras contain no subalgebras of dimensions $2, \dots, m - 1$, leaving precisely one-dimensional subalgebras open in Problem 10 (p. 63). On the probabilistic side, random inclusions over finite fields with fixed or input-dependent targets and Poisson limits have an extensive literature due to Fusco–Bach [5] and Kopyttsev–Mikhailov [6–9]; indeed, conditioning on the first $h$ output coordinates of the squaring map also connects $X$ to the linear random-inclusion criteria of [8, Theorem 2] and [9, Theorem 1]. We do not claim general orbit transfer or input-dependent random-inclusion frameworks as new; our contribution is the elementary self-contained rank-gap proof of the Poisson limit $X \xrightarrow{d} \operatorname{Poisson}(\lambda)$ across all characteristics, paired with self-contained higher-dimensional and stabilizer-moment bounds, settling [1, Problem 10] with its exact constant.

## 2. Evaluating a Random Squaring Map

Fix a basis $e_1, \dots, e_m$ of $V$. Under uniform sampling of the $q^{m^3}$ multiplication tables, the $m^2$ structure vectors $a_{ij} = e_i e_j$ are independent and uniform on $V$. In coordinates $x = \sum_i x_i e_i$, the squaring map is
\[
 Q(x) = \sum_{i=1}^m x_i^2 a_{ii} + \sum_{1 \le i < j \le m} x_i x_j (a_{ij} + a_{ji}).
\]
For every pair $i < j$, the linear change of variables $(a_{ij}, a_{ji}) \mapsto (a_{ij} + a_{ji}, a_{ji})$ is a bijection on $V \times V$ in **every** characteristic, including characteristic $2$ (its inverse is $(s, b) \mapsto (s - b, b)$). Therefore the $\binom{m+1}{2}$ coefficient vectors $a_{ii}$ ($1 \le i \le m$) and $a_{ij} + a_{ji}$ ($1 \le i < j \le m$) are independent and uniformly distributed on $V$; the remaining coordinates $a_{ji}$ ($i < j$) are independent and invisible to $Q$ (corresponding to alternating bilinear maps, without invoking a symmetric/antisymmetric direct sum in characteristic $2$). Even as functions on $V$, the formal quadratic coefficients are uniquely recovered from $Q(e_i) = a_{ii}$ and $Q(e_i + e_j) - Q(e_i) - Q(e_j) = a_{ij} + a_{ji}$.

A one-dimensional subspace $L = \langle v \rangle$ ($v \ne 0$) is a subalgebra if and only if $Q(v) \in L$ (independent of the nonzero representative $v$). Let $w(v) = (v_i v_j)_{1 \le i \le j \le m} \in \mathbb{F}_q^{\binom{m+1}{2}}$ be the monomial evaluation row, and let $X$ count the closed lines among the $P_m = (q^m - 1)/(q - 1)$ lines in $\mathbb{P}(V)$. For each fixed $L = \langle v \rangle$, $w(v) \ne 0$, so $Q(v)$ is uniform on $V$ and $\mathbb{P}(Q(v) \in L) = q^{-(m-1)}$; hence $\mathbb{E}[X] = P_m q^{-(m-1)} \to \lambda$.

For an ordered tuple of $k$ distinct lines with nonzero representatives $v_1, \dots, v_k$, let $d = \operatorname{rank}(v_1, \dots, v_k)$ and $r = \operatorname{rank}(w(v_1), \dots, w(v_k))$. Both ranks are basis-independent (invertible linear changes on $V$ act invertibly on formal homogeneous quadratics, and scaling $v_i$ rescales $w(v_i)$ by a nonzero square). If $r = k$, the $k$ vectors $Q(v_1), \dots, Q(v_k)$ are independent and uniform on $V$, so the joint probability that all $k$ lines are closed is exactly $q^{-k(m-1)}$. For general $r \le k$, keeping only $r$ linearly independent rows gives the upper bound $q^{-r(m-1)}$. More precisely, if $H \subseteq \mathbb{F}_q^k$ is the space of linear relations on the $k$ rows $w(v_i)$ and $T = \{(t_i) \in \mathbb{F}_q^k : \sum_{i=1}^k h_i t_i v_i = 0 \text{ for all } h \in H\}$, the image of $(Q(v_1), \dots, Q(v_k))$ has size $q^{mr}$ and closure selects precisely $(t_i v_i)_i$ for $t \in T$, giving exact probability $q^{\dim T - mr} \le q^{-r(m-1)}$ (strict inequality can occur: for the four lines of $\mathbb{F}_3^2$, $r = 3$, yet closure forces the binary cubic $\det(x, Q(x))$ to vanish identically, giving probability $3^{-4} < 3^{-3}$).

## 3. Rank Gap, Factorial Moments, and Poisson Convergence

**Lemma (Quadratic Evaluation Rank Gap).** *For $k$ distinct lines in $\mathbb{P}(\mathbb{F}_q^m)$ of linear span dimension $d$ and quadratic evaluation rank $r$: if $k = d$, then $r = d$; if $k > d$, then $r \ge d + 1$.*

*Proof.* Choose a basis of $V$ whose first $d$ vectors are $d$ linearly independent representatives among $v_1, \dots, v_k$. Their evaluation rows $w(e_1), \dots, w(e_d)$ occupy $d$ distinct pure diagonal coordinates $(i, i)$, giving rank $d$. When $k > d$, any further distinct line has a representative $v \in \operatorname{span}(e_1, \dots, e_d)$ with at least two nonzero coordinates $v_i, v_j$ ($1 \le i < j \le d$). Its evaluation row $w(v)$ has nonzero entry $v_i v_j$ in the mixed coordinate $(i, j)$, where all $d$ basis rows vanish. Because $w(v)$ evaluates the formal monomial $x_i x_j$ directly (with no factor of $2$), this holds over every finite field $\mathbb{F}_q$ and gives $r \ge d + 1$. $\square$

For $0 \le d \le m$, the Gaussian binomial coefficient counting $d$-dimensional subspaces of $V$ satisfies
\[
 {m \brack d}_q = \prod_{i=0}^{d-1} \frac{q^m - q^i}{q^d - q^i}
 = q^{d(m-d)} \prod_{i=0}^{d-1} \frac{1 - q^{i-m}}{1 - q^{i-d}}
 \le c_q^{-1} q^{d(m-d)},
\]
where $c_q > 0$ since $0 \le -\log(1 - t) \le 2t$ on $[0, 1/2]$ and $\sum_{i=1}^\infty q^{-i} < \infty$. Stratifying ordered tuples of $k$ distinct lines by their unique $d$-dimensional span gives
\[
 N_{m,q}(k, r) = \sum_{d=1}^{\min(m, k)} {m \brack d}_q C_q(d, k, r),
\]
where $C_q(d, k, r)$ counts ordered $k$-tuples of distinct lines spanning $\mathbb{F}_q^d$ with evaluation rank $r$. By the Lemma, whenever $r < k$ only $d \le r - 1$ can occur, and $C_q(d, k, r) \le P_d^k$, so $N_{m,q}(k, r) = O_{k,q}(q^{(r-1)m})$ for fixed $k, r, q$.

Now compute the $k$-th falling factorial moment $\mathbb{E}[(X)_k]$ for fixed $k \ge 0$ and $m \ge k$. The linearly independent tuples ($d = k$, hence $r = k$) contribute exactly
\[
 q^{-k(m-1)} \prod_{i=0}^{k-1} \frac{q^m - q^i}{q - 1}
 = \lambda^k \prod_{i=0}^{k-1} (1 - q^{i-m}) \longrightarrow \lambda^k.
\]
For every $d < k$, note that $d = 1$ has $P_1 = 1$ (so no distinct $k$-tuple with $k > 1$ exists), while for every $2 \le d \le k - 1$ the Lemma yields $r \ge d + 1$ and hence total contribution at most
\[
 {m \brack d}_q P_d^k q^{-(d+1)(m-1)}
 \le c_q^{-1} P_d^k q^{d(m-d) - (d+1)(m-1)}
 = c_q^{-1} P_d^k q^{-m - d^2 + d + 1} = O_{k,q}(q^{-m}),
\]
since $-d^2 + d + 1 \le -1$ for all $d \ge 2$ (covering both dependent tuples with $r < k$ and dependent tuples with $r = k$). Thus $\mathbb{E}[(X)_k] \to \lambda^k$ as $m \to \infty$ for every fixed $k \ge 0$.

To pass to the distribution of $X$ without invoking moment determinacy, fix any integer $t \ge 0$ and truncation $J \ge 0$, and define $S_{t,J}(x) = \binom{x}{t} \sum_{j=0}^J (-1)^j \binom{x-t}{j}$ for integers $x \ge t$ and $S_{t,J}(x) = 0$ for $x < t$. Then $S_{t,J}(t) = 1$, while for $x > t$, $S_{t,J}(x) = 0$ if $J \ge x - t$ and by Pascal's identity $\sum_{j=0}^J (-1)^j \binom{x-t}{j} = (-1)^J \binom{x-t-1}{J}$ otherwise. Hence $S_{t,J}(x) \ge \mathbf{1}_{x=t}$ for even $J$ and $S_{t,J}(x) \le \mathbf{1}_{x=t}$ for odd $J$. Taking expectations gives
\[
 \mathbb{E}[S_{t,J}(X)] = \sum_{j=0}^J \frac{(-1)^j}{t!\, j!}\, \mathbb{E}[(X)_{t+j}] \xrightarrow[m \to \infty]{} \frac{\lambda^t}{t!} \sum_{j=0}^J \frac{(-\lambda)^j}{j!}.
\]
Letting $J \to \infty$ along even and odd integers traps $\lim_{m \to \infty} \mathbb{P}(X = t) = e^{-\lambda} \lambda^t / t!$ for every $t \ge 0$.

## 4. Higher-Dimensional Subalgebras and Weighted Stabilizers

For any fixed $d$-dimensional subspace $U \subset V$ ($2 \le d \le m - 1$), in a basis adapted to $U$, closure requires $d^2$ independent basis products to fall in $U$, occurring with probability $q^{-d^2(m-d)}$. Since $(d - 1)(m - d) - (m - 2) = (d - 2)(m - d - 1) \ge 0$ for all $2 \le d \le m - 1$, the expected number of proper subalgebras of dimensions $2, \dots, m - 1$ is at most
\[
 \sum_{d=2}^{m-1} {m \brack d}_q q^{-d^2(m-d)}
 \le c_q^{-1} \sum_{d=2}^{m-1} q^{-d(d-1)(m-d)}
 \le c_q^{-1} (m - 2) q^{-2(m-2)} = o(1).
\]
By a union bound with Section 3 (requiring no independence across dimensions), the event $F$ that a uniformly random labelled multiplication table has no nonzero proper subalgebra satisfies $\mathbb{P}(F) \to e^{-\lambda}$.

To transfer from labelled tables to isomorphism classes (recall that [1, Theorem 21] already yields $\mathbb{E}[|\operatorname{Aut}(A)|] = 1 + O_q(q^{-m})$; we include a short self-contained proof with an explicit error term), observe that merely showing $\mathbb{P}(|\operatorname{Aut}(A)| > 1) \to 0$ does not control orbit counts because exceptional stabilizers enter weighted by $|\operatorname{Aut}(A)|$. For any $g \in G = \operatorname{GL}(V)$, let $s$ be the maximum dimension of an eigenspace of $g$ over $\overline{\mathbb{F}}_q$. A bilinear map $A : V \otimes V \to V$ is fixed by $g$ iff $g A = A(g \otimes g)$. Extending scalars to $\overline{\mathbb{F}}_q$ preserves the rank of this linear system; choosing an invariant flag of $g \otimes g$ on $\overline{V} \otimes \overline{V}$, restricting a solution along consecutive subspaces of the flag has kernel at step $j$ embedded in $\ker(g - \alpha_j I)$, of dimension at most $s$. Summing over $m^2$ steps shows the fixed subspace has dimension at most $m^2 s$, hence $\mathbb{P}(g \cdot A = A) \le q^{-m^2(m - s)}$.

For $m \ge 3$, sum over $g \in G \setminus \{I\}$:
1. *$s \le m - 2$:* At most $|G| \le q^{m^2}$ elements, each contributing $\le q^{-2m^2}$, total $\le q^{-m^2}$.
2. *$s = m - 1$:* The eigenvalue $a$ with an $(m-1)$-dimensional eigenspace is unique (two such eigenspaces would sum in dimension to $> m$), hence fixed by Frobenius and therefore in $\mathbb{F}_q$. Thus $g - aI$ has rank $1$ over $\mathbb{F}_q$ (including non-diagonalizable Jordan blocks such as $I + E_{12}$), so $g = aI + u v^T$ has at most $q \cdot q^m \cdot q^m = q^{2m+1}$ choices, contributing at most $q^{2m+1 - m^2}$.
3. *$s = m$:* Here $g = aI$ with $a \in \mathbb{F}_q^\times \setminus \{1\}$ (empty for $q = 2$). Since $a^2 \ne a$, $g$ fixes only the zero multiplication table, contributing $(q - 2) q^{-m^3} \le q^{1 - m^3}$.

Combining all three regimes yields
\[
 \mathbb{E}\bigl[|\operatorname{Aut}(A)| - 1\bigr]
 = \sum_{g \in G \setminus \{I\}} \mathbb{P}(g \cdot A = A)
 \le (1 + q^{2m+1}) q^{-m^2} + q^{1 - m^3} = o(1).
\]
For any $G$-invariant event $D$ on the $q^{m^3}$ multiplication tables, each orbit $O \subseteq D$ with stabilizer order $h$ has size $|G|/h$ and thus contributes $|G|$ to $\sum_{A \in D} |\operatorname{Aut}(A)|$. Hence the number of isomorphism classes in $D$ equals
\[
 \frac{q^{m^3}}{|G|}\, \mathbb{E}\bigl[\mathbf{1}_D |\operatorname{Aut}(A)|\bigr]
 = \frac{q^{m^3}}{|G|}\bigl(\mathbb{P}(D) + o(1)\bigr),
\]
uniformly in $D$. Setting $D = F$ and using $|G| = q^{m^2} \prod_{i=1}^m (1 - q^{-i}) = (1 + o(1)) c_q q^{m^2}$ yields $\omega_q(m) / q^{m^3 - m^2} \to e^{-\lambda} / c_q$, and comparing $D = F$ with $D = \text{all tables}$ proves the uniform isomorphism-class proportion converges to $e^{-\lambda}$ as well. $\square$

## 5. Exact Finite-Dimensional Cross-Checks ($m = 2$ and $m = 3, q = 2$)

For $m = 2$, writing $Q(x, y) = (P(x, y), R(x, y))$, the linear map sending the pair of binary quadratics $(P, R)$ to the homogeneous binary cubic $x R(x, y) - y P(x, y)$ is surjective (every cubic monomial lies in $x\langle x^2, xy, y^2\rangle + y\langle x^2, xy, y^2\rangle$), so each binary cubic arises from $q^2$ quadratic pairs and $q^4$ multiplication tables. Having no closed line means the binary cubic has no root in $\mathbb{P}^1(\mathbb{F}_q)$, i.e., a nonzero scalar multiple of a monic irreducible cubic; by inclusion-exclusion over linear factors, there are $(q^3 - q)/3$ monic irreducible cubics, giving exact labelled count $q^4(q - 1)(q^3 - q)/3$ (`32`, `1,296`, `15,360`, `100,000` for $q = 2, 3, 4, 5$).

For $m = 3, q = 2$, each multiplication table is encoded by $27$ bits. For each nonzero $z \in \mathbb{F}_2^3$, the line $\langle z \rangle$ is closed iff $Q(z)$ is orthogonal to two basis vectors of $z^\perp$ ($2$ linear bit constraints), and the plane $z^\perp$ is closed iff the four ordered products of a basis of $z^\perp$ lie in $z^\perp$ ($4$ linear bit constraints). Exhausting all $2^{27} = 134{,}217{,}728$ labelled tables yields `17,915,904` line-free tables, `85,250,368` plane-free tables, and `15,593,472` tables with no nonzero proper subalgebra. Enumerating all $167$ nonidentity matrices $g \in \operatorname{GL}_3(\mathbb{F}_2)$, solving the linear intertwiner kernel $g A = A(g \otimes g)$ for each $g$, and deduplicating the fixed subalgebra-free tables by table ID partitions the `15,593,472` subalgebra-free labelled tables into `15,593,424` tables with trivial stabilizer (`92,818` free orbits of size `168`) and **`48` labelled tables** with stabilizer order `7` (`2` orbits of size `24`, compatible with Artamonov [4] on prime-dimensional algebras), yielding exactly **`92,820`** isomorphism classes (out of `801,168` total isomorphism classes). These finite enumerations illustrate exact orbit weighting and are not used in proving the $m \to \infty$ limit.

## References

1. Y. Bahturin and A. Olshanskii, *Locally finite varieties of nonassociative algebras*, [arXiv:2603.09655v1](https://arxiv.org/abs/2603.09655v1) (2026), §3.4 (p. 23), §6.2 Theorem 21 (p. 57), and §6.4 Theorem 23 & Problem 10 (pp. 61, 63).
2. N. D. Verhulst, *Counting finite-dimensional algebras over finite fields*, Results Math. **75** (2020), article 153 ([DOI: 10.1007/s00025-020-01281-6](https://doi.org/10.1007/s00025-020-01281-6)).
3. V. A. Artamonov, *On finite algebras of prime dimension without proper subalgebras*, J. Algebra **42** (1976), 247–260 ([DOI: 10.1016/0021-8693(76)90039-9](https://doi.org/10.1016/0021-8693(76)90039-9)).
4. V. A. Artamonov, *On algebras without proper subalgebras*, Mat. Sb. (N.S.) **104(146)** (1977), 428–459; English transl. Math. USSR-Sb. **33** (1977), 375–402 ([DOI: 10.1070/SM1977v033n03ABEH002429](https://doi.org/10.1070/SM1977v033n03ABEH002429)).
5. G. Fusco and E. Bach, *Phase transition of multivariate polynomial systems*, Math. Structures Comput. Sci. **19** (2009), 9–23 ([DOI: 10.1017/S0960129508007251](https://doi.org/10.1017/S0960129508007251)).
6. V. A. Kopyttsev and V. G. Mikhailov, *Poisson type theorems for the number of solutions of random inclusions*, Mat. Vopr. Kriptogr. **1** (2010), 63–84 ([DOI: 10.4213/mvk21](https://doi.org/10.4213/mvk21)).
7. V. A. Kopyttsev and V. G. Mikhailov, *Poisson limit theorems for the number of solutions of a system of random inclusions with input-dependent targets*, Discrete Math. Appl. **22** (2012), 273–285 ([DOI: 10.1515/dma-2012-033](https://doi.org/10.1515/dma-2012-033); [Math-Net dm1202](https://www.mathnet.ru/eng/dm1202)).
8. V. A. Kopyttsev and V. G. Mikhailov, *Limit theorems for the number of solutions of a system of random linear inclusions*, Diskret. Mat. **26** (2014), 52–60 ([DOI: 10.4213/dm1268](https://doi.org/10.4213/dm1268)).
9. V. A. Kopyttsev and V. G. Mikhailov, *On the Poisson approximation for the distribution of the number of solutions of random inclusions*, Mat. Vopr. Kriptogr. **6** (2015), 89–101 ([Math-Net mvk151](https://www.mathnet.ru/eng/mvk151)).
