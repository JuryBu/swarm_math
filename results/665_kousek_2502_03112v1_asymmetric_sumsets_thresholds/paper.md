# Sharp upper-density thresholds for both orientations of an asymmetric sum

## Abstract

Let \(l>m\ge1\) be integers. A subset of the positive integers of upper natural density greater than \(l/(l+m)\) contains a translate of all \(m b_i+l b_j\) from one infinite strictly increasing sequence, with only \(i=j\) excluded. Without translation the sharp threshold is \(1-m/(l+m)^2\). These give affirmative answers to the two parts of Kousek's Question 7.3. The main point is to synchronize two different returns: we weight their separate first moments by the *same* orbit neighborhood and use an intersection inequality before extracting the sequence.

Kousek already uses a marginal-sum intersection estimate for one ordered configuration (§4 of Kousek 2026); the endpoint obstruction is his Proposition 7.1. Hernández's simultaneous ordered-form theorem requires a common coefficient on the largest variable (`arXiv:2505.15458v3`, Theorem 1.3). Kousek's coupled-density criterion for \(B+B\) (`arXiv:2607.18132v2`, Theorem 1.1) concerns equal coefficients. Here localized first moments with a shared weight at two distinct return speeds produce both orientations with one translate; dilation then removes the translate at the higher threshold.

## 1. A weighted orbit lemma

Use additive notation for compact abelian groups, normalized Haar measure \(dv\), and \(S\) for an invertible transformation. We record the details of the joining argument. Suppose \(Y\) is a compact metric space, \(S\) a homeomorphism, \(q\ge1\), \(a\in Y\), and \(\mu_0\) an ergodic \(S^q\)-invariant probability supported in the forward tail orbit closure of \(a\) under \(S^q\). Put
\[
 \mu=q^{-1}\sum_{j=0}^{q-1}S_*^j\mu_0 .
\]
Then \(\mu_0\le q\mu\) and \(\mu\) is \(S\)-ergodic: an invariant set has the same mass under all the summands, and has \(\mu_0\)-mass zero or one. Identities modulo null sets suffice here by domination.

Use the Kronecker factor \(\pi:(Y,\mu,S)\to(K,dv,+\alpha)\), and write \(F(\pi x)=\mathbb E_\mu(f\mid\pi)(x)\). We recall the spectral description used below. The normalized eigenfunctions of an ergodic invertible transformation have constant modulus, and each eigenspace is one-dimensional. In separable \(L^2\) there are only countably many eigenvalues. Mapping into the product of the corresponding unit circles by their unit eigenfunctions intertwines \(S\) with a translation; ergodicity concentrates its law on one coset of the closure of the cyclic group of that translation, where its law is Haar by invariance. Translating the coset gives \(K\) and \(\alpha\) above. The characters span \(L^2(K)\); their pullbacks are eigenfunctions, so the orthogonal complement consists of vectors with atomless spectral measure. The map \(\pi\) need not be continuous or defined at \(a\).

There exist intervals \(I_k\) of positive integers of lengths tending to infinity, a point \(z\in K\), and a measurable family of probabilities \(\xi_v\) on \(Y\), such that
\[
 |I_k|^{-1}\sum_{h\in I_k}\delta_{(S^{qh}a,h\alpha)}
       \longrightarrow \xi_v(dx)\,dv,\qquad
 \int_K \xi_v\,dv=\mu_0,\qquad
 \pi(x)=z+qv\quad \xi_v(dx)\,dv\text{-a.e.}                 \tag{1}
\]
Indeed, if an ergodic measure is supported in a tail orbit closure, the original point is generic for it along some translated intervals: take an ordinary generic point in its support by the ergodic theorem, approximate increasingly long finite orbit segments by segments of the original orbit using continuity, and diagonalize on a countable dense family of continuous functions. Apply this first to \(\mu_0\); add the coordinate \(h\alpha\) and take a weak limit. It is a joining of \(\mu_0\) and Haar (a dense rotation is uniquely ergodic, as seen on characters). Choose an ergodic component: both marginal laws remain unchanged by extremality, and almost every component is supported in the joint tail orbit closure. Apply the same generic-segment argument to this component for the transformation \(S^q\times(+\alpha)\), starting from \((a,0)\). In the component \(\pi(x)-qv\) is invariant, hence constant. Disintegration gives (1).

Fix a countable base of \(\mu_0\)-continuity neighborhoods \(U\) of \(Y\) (in the application one may simply take cylinders), and a countable uniformly dense family of continuous real functions \(\psi\) on \(K\). For bounded \(f\) and positive integer \(d\), write \(w_h=1_U(S^{qh}a)\psi(h\alpha)\). Then, in \(L^2(\mu)\),
\[
 {1\over |I_k|}\sum_{h\in I_k} w_h f(S^{dh}x)
 \ \longrightarrow\
 \int_K\psi(v)\xi_v(U)F(\pi x+dv)\,dv .                    \tag{2}
\]
For a character of the factor this follows directly from (1) and the eigenfunction equation. Linear combinations approximate all factor functions in \(L^2\); both operators in (2) have norm at most \(\|\psi\|_\infty\), by invariance of \(\mu\) and translation invariance of Haar. For the orthogonal complement, put \(L=|I_k|\). Expansion of the squared norm gives the bound
\[
 {\|\psi\|_\infty^2\over L}\sum_{|j|<L}
             |\langle f\circ S^{dj},f\rangle|.
\]
It tends to zero: the Cesàro mean of the squared Fourier coefficients of the spectral measure along \(dj\) is zero. Indeed its pushforward under \(\lambda\mapsto\lambda^d\) is atomless (finite fibers), and integration of the Cesàro exponential kernels against the product measure leaves only the diagonal, of zero measure. Cauchy–Schwarz gives the stated convergence. This estimate works for *arbitrary* bounded weights and translated intervals. For countably many \(U,\psi,d,f\), pass to one subsequence with almost-everywhere convergence throughout. Uniform approximation in \(\psi\) then allows every continuous weight for each such \(x\).

## 2. Simultaneous returns

Suppose \(d_1,d_2\ge1\) and \(f_1,f_2\) are indicator functions. Write \(F_i=\mathbb E_\mu(f_i\mid K)\), regarded as functions on \(K\). If
\[
 \int_K [F_1(z+(q+d_1)w)+F_2(z+(q+d_2)w)]\,dw>1,        \tag{3}
\]
then there is \(x\in Y\) such that, in every neighborhood \(U\) of \(x\), there are arbitrarily large \(h\) with
\[
 S^{qh}a\in U,\qquad f_1(S^{d_1 h}x)=f_2(S^{d_2 h}x)=1. \tag{4}
\]
Here and below a factor function can be altered on Haar-null sets: multiplication by any positive integer \(k\) maps Haar onto the normalized Haar measure of \(kK\), a subgroup of index at most \(k\). Indeed \(K/kK\) has a dense cyclic subgroup generated by an element of order dividing \(k\) and is finite.

Here are details of localization that avoid assuming a differentiation theorem on an arbitrary compact group. Let \(D_j\) be positive-Haar open neighborhoods shrinking to zero in \(K\). For each base \(U\), the local average over \(u\in D_j\) of \(|\xi_{w+u}(U)-\xi_w(U)|\) tends to zero in \(L^1(dw)\) by continuity of translations in \(L^1(K)\). For either \(i\), so does the average of
\[
 |F_i(z+(q+d_i)w+d_i u)-F_i(z+(q+d_i)w)| .
\]
For this use the bounded density of the image of Haar just proved, followed by translation continuity. Take a common subsequence for which these averaged errors tend to zero almost everywhere for the countable family. Draw \(w\) Haar and \(x\) from \(\xi_w\). Almost surely (2) holds at \(x\), since its law is \(\mu_0\ll\mu\); also \(\pi x=z+qw\), and every base neighborhood of \(x\) has positive \(\xi_w\)-measure. By (3) choose such a pair with the pointwise sum in (3) greater than one. For every base \(U\ni x\), the average over \(v\in w+D_j\) of
\[
 g(v)=\xi_v(U)[F_1(\pi x+d_1v)+F_2(\pi x+d_2v)-1]
\]
converges on this subsequence to a strictly positive number. Thus \(g\) has positive part of positive integral; by regularity there is a continuous \(0\le\psi\le1\) with \(\int\psi g>0\). Apply (2) with this *same* \(U,\psi\) to the two indicators and to the constant one. The limit of the weighted average of \(f_1(S^{d_1h}x)+f_2(S^{d_2h}x)-1\) is positive. Since the expression is at most the indicator that both events occur and the weights are nonnegative and bounded, infinitely many distinct \(h\) satisfy (4). This proves the assertion without any independence assumption.

## 3. The two scales

Write \(D(N)=|A\cap[1,N]|/N\), and take a sequence with \(D(N)\to\delta=\limsup D(N)>l/(l+m)\). Let \(T\) be the left shift of the two-sided binary shift, \(e(n)=1_A(n)\) on the positive integers and zero elsewhere. Use the product of two binary shifts, \(a=(e,e)\), \(S=(T^l,T^m)\), and take \(q=lm\). Denote the coordinate speeds by \(s_1=l,s_2=m\). Define
\[
 H_i(y)=(q s_i)^{-1}\sum_{u=1}^{q s_i} y_i(u),\qquad
 G_i(y)=s_i^{-1}\sum_{u=1}^{s_i} y_i(u).
\]
Average the point masses at \(S^{qh}a\), \(1\le h\le\lfloor N/(lq)\rfloor\), and pass to a weak limit. The \(H_i\) read contiguous blocks; apart from a bounded endpoint error in the counts, their averages give the density up to \(N\) and up to \(mN/l\), respectively. Put \(J=\lfloor mN/l\rfloor>0\). Every hole of \([1,J]\) is also a hole of \([1,N]\), so \(D(J)\ge 1-(N/J)(1-D(N))\). Since \(N/J\to l/m\), this gives the limiting lower bound \(1-(l/m)(1-\delta)\). Consequently the integral of \(H_1+H_2\) exceeds one, since \(\delta+1-(l/m)(1-\delta)>1\). Select an ergodic \(S^q\)-component \(\mu_0\) with this same strict inequality and support in the tail orbit closure. Construct (1) from it. Put \(p_i=\int H_i\,d\mu_0=\int G_i\,d\mu\); the equality is precisely the partition into \(q\) adjacent blocks in the symmetrization. Thus \(p_1+p_2>1\).

For \(t=1,2,\ldots\) let \(f_i^t(y)=y_i(t)\) and \(F_i^t=\mathbb E_\mu(f_i^t\mid K)\). The Cesàro averages in \(t\) of \(f_i^t\) tend in \(L^2(\mu)\) to \(p_i\), by grouping consecutive blocks of length \(s_i\) and applying the mean ergodic theorem for \(S\) to \(G_i\). Hence the averages of \(F_i^t\) tend to \(p_i\) in \(L^2(K)\). Take
\[
 d_1=mq/l,\qquad d_2=lq/m .
\]
For each \(i\), substituting \(z+(q+d_i)w\) preserves this convergence in \(L^1(dw)\) by finite-index domination. Therefore the Cesàro mean in \(t\) of the left side of (3) tends to \(p_1+p_2>1\). Fix one positive \(t\) satisfying (3), then use (4).

Construct \(B\) recursively. Choose \(h\) as in (4) and put \(b=qh\). For every chosen \(b\) we have \(x_1(t+mb)=x_2(t+lb)=1\). For the next choice prescribe the cylinder \(U\ni x\) fixing these two coordinates for *each* previous \(b\). If \(b'=qh'\) is a larger new choice from (4), the membership \(S^{b'}a\in U\) gives
\[
 e(t+mb+lb')=e(t+lb+mb')=1 .
\]
Its two endpoint conditions preserve the induction invariant. This constructs one infinite sequence and a common translate, with no claim on its diagonal.

In fact the proof of this section needs only
\[
 \limsup_{N\to\infty}\bigl(D(N)+D(\lfloor mN/l\rfloor)\bigr)>1 .
\]
Both densities must be taken at these coupled cutoffs, not along unrelated maximizing sequences.

## 4. Removing the translation and optimality

Let \(s=l+m\). If \(\overline d(A)>1-m/s^2\), let \(C=\{n:sn\in A\}\). Counting missing multiples in \([1,N]\) on a maximizing sequence gives \(\overline d(C)\ge1-s(1-\overline d(A))>l/s\). Apply the translated conclusion to \(C\), obtaining \(B,t\). Then \(sB+t\) works without translation in \(A\), because \(m(sb+t)+l(sb'+t)=s(mb+lb'+t)\).

For completeness the strict inequalities are essential. Set \(r=l/m\). Use the integers in the intervals
\[
 [r^{2k},(r-1/k)r^{2k}),\qquad k=1,2,\ldots ,
\]
ignoring empty initial intervals. The untrimmed intervals \([r^{2k},r^{2k+1})\) have peak prefix density \(r/(r+1)\) by summing the geometric series at right endpoints (the ratio increases inside a filled interval and decreases across a gap). The total trimming through block \(k\) is \(o(r^{2k})\): split the sum of \(r^{2j}/j\) at \(k/2\). Lattice rounding costs \(O(k)\). Thus this set \(E\) has upper density \(l/s\). For fixed positive \(b,t\) (also \(t=0\)), if the larger value \(X=t+mb+lc\) belongs to block \(k\) for large \(c>b\), the smaller \(Y=t+lb+mc=X/r+C\) with \(C=(l-m^2/l)b+(1-1/r)t>0\). Hence \(r^{2k-1}\le Y<r^{2k}\) for all sufficiently large \(k\), which lies in the gap. This forbids every translated off-diagonal configuration. The set \(E'=(\mathbb N\setminus s\mathbb N)\cup sE\) has upper density \(1-(1-l/s)/s\). Thin any proposed unshifted sequence in \(E'\) to a common residue \(u\pmod{s}\); after writing its elements as \(sc+u\) and dividing the sums by \(s\), one obtains a forbidden translate in \(E\). This also explains the relation between the thresholds. These endpoint constructions are Kousek's geometric obstruction and the elementary residue lifting of it, not new strict counterexamples.

### References

I. Kousek, *Asymmetric infinite sumsets in large sets of integers*, Forum of Mathematics, Sigma **14** (2026), e7, doi:10.1017/fms.2025.10157, especially Proposition 7.1, Remark 7.2 and Question 7.3.

B. Kra, J. Moreira, F. K. Richter and D. Robertson, *A proof of Erdős's \(B+B+t\) conjecture*, Communications of the American Mathematical Society **4** (2024), 480–494.

F. Hernández, *Infinite linear patterns in sets of positive density*, [arXiv:2505.15458v3](https://arxiv.org/abs/2505.15458v3), Theorem 1.3.

I. Kousek, *Sharp density conditions for infinite \(B+B\) sumsets in abelian groups*, [arXiv:2607.18132v2](https://arxiv.org/abs/2607.18132v2), Theorem 1.1.
