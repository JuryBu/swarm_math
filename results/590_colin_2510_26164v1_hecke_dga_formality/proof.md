# Stable Conjugates of a Boundary Dot and Formality of the Differential Graded Hecke Algebra

## Abstract

Colin, Honda, and Tian (*Towards a symplectic Khovanov homology for links in fibered 3-manifolds*, arXiv:2510.26164v1, Section 6.1, Conjecture 6.1.12) defined degree-one cocycles in the differential graded Hecke algebra $R_n$ of a disk and conjectured that they generate an exterior algebra already on the chain level, making $R_n$ formal. We prove the conjecture for all $n \ge 1$, all nonzero parameters $b$, and all ground fields, including characteristic two. After scalar normalization, their four-term recursion conjugates a single boundary odd generator $x_1$ by a row of Baxterized Hecke crossings. Exchanging two such rows via the Fomin–Kirillov Yang–Baxter factorization over $\mathbb{Z}[b]$ reduces the pairwise anticommutator to a two-strand boundary identity, up to a terminal crossing beyond the support of every coefficient under consideration. Strict square-zero then follows directly from the $2r$-th coefficient of $X_n(t)^2 = 0$ without dividing by two. An explicit endpoint-filtration cohomology calculation over an arbitrary field completes the proof that the resulting unital DGA morphism from $H(R_n)$ to $R_n$ is a quasi-isomorphism.

## 1. The Algebra and the Statement

Let $F$ be an arbitrary field (of any characteristic, including $\operatorname{char}(F) = 2$) and let $b \in F^{\times}$ be a nonzero parameter. In the differential graded algebra $R_n$ of Colin, Honda, and Tian [1, Section 6.1] (with $b = \hbar$ and $x_i = \xi_i$), the even generators $T_1, \dots, T_{n-1}$ (degree $0$) obey the type-$A$ braid and distant commutation relations together with $T_i^2 = 1 + b T_i$ (so $T_i^{-1} = T_i - b$). The odd generators $x_1, \dots, x_n$ (degree $1$) generate an exterior algebra ($x_i^2 = 0$ and $x_i x_j + x_j x_i = 0$). The mixed relations are
$$
x_i T_i = T_i x_{i+1}, \qquad x_{i+1} T_i = T_i x_i + b(x_{i+1} - x_i),
\qquad x_j T_i = T_i x_j \quad (j \notin \{i, i+1\}).
$$
The differential $d$ is the degree-$+1$ graded derivation specified by $d T_i = x_i - x_{i+1}$ and $d x_i = 0$. As a vector space, this twisted tensor product has the PBW basis $T_w x_I$ with $w \in S_n$ and $I \subseteq \{1, \dots, n\}$ increasing. In particular, adding a final trivial strand defines an injective unital DGA embedding $R_n \hookrightarrow R_{n+1}$, which we use throughout.

Following [1, Definition 6.1.8], set $h_{1,1} = x_1$ and $h_{1,i} = 0$ for $i \ne 1$. For $n \ge 2$ and all integers $i$, define, with $T = T_{n-1}$,
$$
h_{n,i} = h_{n-1,i} - T^{-1} h_{n-1,i-1} + h_{n-1,i-1} T - T^{-1} h_{n-1,i-2} T.
\tag{1}
$$

**Theorem (Conjecture 6.1.12 of [1], arbitrary characteristic).** *For every $n \ge 1$, every field $F$, and every $b \in F^{\times}$, the elements $h_{n,1}, \dots, h_{n,n} \in R_n$ are closed ($d h_{n,i} = 0$), satisfy $h_{n,i}^2 = 0$ strictly on the chain level, and pairwise anticommute ($h_{n,i} h_{n,j} + h_{n,j} h_{n,i} = 0$). The unique unital DGA map sending the generators of the exterior algebra on $n$ degree-one generators (with zero differential) to $h_{n,1}, \dots, h_{n,n}$ is a quasi-isomorphism to $R_n$. In particular, $R_n$ is formal over every ground field, including in characteristic two.*

## 2. Conjugation, Support Stabilization, and Closedness

For a central formal variable $t$, set
$$
B_i(t) = 1 + t T_i, \quad C(t) = 1 + b t - t^2, \quad
P_n(t) = B_1(t) \cdots B_{n-1}(t), \quad X_n(t) = P_n(t)^{-1} x_1 P_n(t).
$$
Here $P_1(t) = 1$, $X_1(t) = x_1$, and all inverses are formal power series in $t$ with constant term $1$. Since $T_i^{-1} = T_i - b$, we have the exact identity
$$
(1 - t T_i^{-1}) B_i(t) = 1 + t(T_i - T_i^{-1}) - t^2 = C(t).
$$
Multiplying (1) by $t^{i-1}$ and summing over $i$ gives $H_n(t) = (1 - t T_{n-1}^{-1}) H_{n-1}(t) (1 + t T_{n-1})$, where $H_n(t) = \sum_{i=1}^{2n-1} h_{n,i} t^{i-1}$. By induction on $n$, this yields the exact polynomial identity
$$
\sum_{i=1}^{2n-1} h_{n,i} t^{i-1} = C(t)^{n-1} X_n(t).
\tag{2}
$$

**Support stabilization.** We claim that there exist elements $g_r \in R_{r+1}$ ($r \ge 0$) of pure exterior degree $1$ such that $[t^r] X_n(t) = g_r$ for every $n \ge r+1$. Indeed, $X_{m+1} = B_m^{-1} X_m B_m$, so
$$
X_{m+1} - X_m = B_m^{-1}(X_m B_m - B_m X_m) = t B_m^{-1}[X_m, T_m].
$$
Inductively, for $s \le m - 2$ the coefficient $[t^s] X_m$ lies in $R_{s+1} \subseteq R_{m-1}$ and hence commutes with $T_m$. Because $B_m(t)^{-1}$ has constant term $1$, multiplying by $t B_m^{-1}$ affects only orders $\ge m$. Thus every coefficient through order $m - 1$ is unchanged from $X_m$ to $X_{m+1}$, while the new $t^m$-coefficient first settles in $R_{m+1}$. Starting from $X_1 = x_1$ ($g_0 = x_1$) proves the claim. Working coefficientwise in the union $\bigcup_{n \ge 1} R_n$, write $X(t) = \sum_{r \ge 0} g_r t^r$.

**Closedness.** Using $d B_i = t(x_i - x_{i+1})$ and the first mixed relation $x_i T_i = T_i x_{i+1}$, the quadratic $t^2$-term vanishes, giving the telescoping differential identities
$$
d B_i = t(x_i B_i - B_i x_{i+1}), \qquad d P_n = t(x_1 P_n - P_n x_n), \qquad
d X_n = t(x_n X_n + X_n x_n).
\tag{3}
$$
For the last identity, differentiate $X_n = P_n^{-1} x_1 P_n$ using the odd parity of $x_1$ and $x_1^2 = 0$:
$$
d X_n = -P_n^{-1}(d P_n) X_n - P_n^{-1} x_1 (d P_n)
= -t X_n^2 + t x_n X_n - t P_n^{-1} x_1^2 P_n + t X_n x_n = t(x_n X_n + X_n x_n),
$$
where $X_n^2 = P_n^{-1} x_1^2 P_n = 0$. For $r = 0$, $d g_0 = d x_1 = 0$. For $r \ge 1$, pick $n \ge r + 1$; then $[t^r] d X_n = d g_r$ equals $x_n g_{r-1} + g_{r-1} x_n$, which vanishes because $g_{r-1} \in R_r$ has pure odd degree $1$ and does not involve the $n$-th strand (so its even Hecke factors commute with $x_n$ while its single odd factor anticommutes with $x_n$). Hence $d g_r = 0$ for all $r \ge 0$, and (2) gives $d h_{n,i} = 0$ for $1 \le i \le n$.

## 3. Exchange of Two Rows and Strict Exterior Relations

We use the local Hecke Yang–Baxter factorization and formal group coordinate law from the proof of Fomin and Kirillov's Yang–Baxter lemma ([2, Section 2, pp. 125–126, eq. (2.9)]; preprint [3, Section 2, Lemma 2.2, eqs. (2.7)–(2.8), p. 4]). Whereas [2, 3] motivate the coordinate law via characteristic-zero exponential parameters, the polynomial identity itself holds directly over $\mathbb{Z}[b]$ and hence over every ground field $F$, without dividing by $b$ or $2$ (note that [2, 3] contain none of the boundary-dot, chain-level, or formality conclusions proved below). Specifically, for formal parameters satisfying $t = a \oplus u := a + u + b a u$,
$$
B_j(a) B_{j+1}(t) B_j(u) = B_{j+1}(u) B_j(t) B_{j+1}(a).
\tag{4}
$$
Indeed, expanding both sides and applying $T_j^2 = 1 + b T_j$, $T_{j+1}^2 = 1 + b T_{j+1}$, and $T_j T_{j+1} T_j = T_{j+1} T_j T_{j+1}$ leaves precisely $(a + u + b a u - t)(T_j - T_{j+1}) = 0$.

Take independent commuting variables $u, t$ and set $a = (t - u)/(1 + b u) \in \mathbb{Z}[b][[u, t]]$ (which has zero constant term, so every $B_i(a)$ is invertible in $R_{n+1}[[u, t]]$). Let $Q_n(t) = B_2(t) \cdots B_n(t)$ in $R_{n+1}$. Then
$$
B_1(a) Q_n(t) P_n(u) = Q_n(u) P_n(t) B_n(a).
\tag{5}
$$
To prove (5), use only distant commutations ($B_k(t) B_j(u) = B_j(u) B_k(t)$ for $k \ge j + 2$) to interlace the middle rows as $Q_n(t) P_n(u) = \prod_{j=1}^{n-1} (B_{j+1}(t) B_j(u))$. Now sweep $B_1(a)$ rightward across the $n-1$ adjacent pairs using (4) at $j = 1, 2, \dots, n-1$ in turn: each step transforms $B_j(a) B_{j+1}(t) B_j(u)$ into $B_{j+1}(u) B_j(t) B_{j+1}(a)$. Uninterlacing the resulting product $\prod_{j=1}^{n-1} (B_{j+1}(u) B_j(t))$ via the exact same distant index pairs (with $u, t$ swapped) yields $Q_n(u) P_n(t) B_n(a)$.

Write $\{y, z\} = y z + z y$. On two strands we have the boundary identity
$$
\{x_1, B_1(a)^{-1} x_1 B_1(a)\} = 0.
\tag{6}
$$
Indeed, multiplying the second argument by the invertible scalar $C(a)$ and using $T_1^{-1} x_1 T_1 = x_2$ gives
$$
C(a) B_1(a)^{-1} x_1 B_1(a) = (1 - a T_1^{-1}) x_1 (1 + a T_1) = x_1 + a(x_1 T_1 - T_1^{-1} x_1) - a^2 x_2.
$$
The outer terms anticommute with $x_1$ by the exterior relations, while the coefficient of $a$ has anticommutator
$$
x_1(x_1 T_1 - T_1^{-1} x_1) + (x_1 T_1 - T_1^{-1} x_1) x_1 = x_1(T_1 - T_1^{-1}) x_1 = b x_1^2 = 0.
$$

Now conjugate (6) by $L = Q_n(t) P_n(u)$ via $z \mapsto L^{-1} z L$. Since $x_1$ commutes with $Q_n(t)$, the first conjugate is $L^{-1} x_1 L = P_n(u)^{-1} x_1 P_n(u) = X_n(u)$. For the second conjugate, (5) gives $B_1(a) L = Q_n(u) P_n(t) B_n(a)$, and $x_1$ commutes with $Q_n(u)$, so $(B_1(a) L)^{-1} x_1 (B_1(a) L) = B_n(a)^{-1} X_n(t) B_n(a)$. Hence, identically in $R_{n+1}[[u, t]]$,
$$
\{X_n(u),\, B_n(a)^{-1} X_n(t) B_n(a)\} = 0.
\tag{7}
$$
Fix $r, s \ge 0$ and choose $n \ge \max(r, s) + 2$. Modulo the two-sided ideal $(t^{s+1})$, every coefficient of $X_n(t)$ lies in $R_{s+1} \subseteq R_{n-1}$ and commutes with $B_n(a)$ over $\mathbb{Z}[b][[u, t]]$, while $B_n(a)^{-1}(t^{s+1} Y) B_n(a) = t^{s+1} B_n(a)^{-1} Y B_n(a)$ because $t$ is central. Dropping the outer $B_n(a)$-conjugation modulo $t^{s+1}$ and extracting the coefficient of $u^r t^s$ yields $\{g_r, g_s\} = 0$ in $R_{n+1}$, and hence in $R_{\max(r,s)+1}$ by injectivity of the strand inclusions.

**Strict square-zero in arbitrary characteristic (no division by two).** Because $X_n(t) = P_n(t)^{-1} x_1 P_n(t)$ is a conjugate of $x_1$, we have $X_n(t)^2 = 0$ identically. For any $r \ge 0$, take $n \ge 2r + 1$ and extract the coefficient of $t^{2r}$ in $X_n(t)^2 = 0$:
$$
0 = [t^{2r}] X_n(t)^2 = g_r^2 + \sum_{0 \le i < r} \{g_i, g_{2r - i}\}.
$$
Every anticommutator in the sum vanishes by the preceding paragraph, leaving $g_r^2 = 0$ directly over $\mathbb{Z}[b]$ and in every characteristic (including $\operatorname{char}(F) = 2$). By (2), for $1 \le i \le n$, each $h_{n,i}$ is a scalar linear combination of $g_0, \dots, g_{i-1}$ with leading coefficient $1$. Since pairwise anticommuting square-zero elements remain pairwise anticommuting and square-zero under arbitrary scalar linear combinations ($(\sum c_r g_r)^2 = \sum c_r^2 g_r^2 + \sum_{r < s} c_r c_s \{g_r, g_s\} = 0$), the elements $h_{n,1}, \dots, h_{n,n}$ satisfy the strict chain-level exterior relations over every field $F$.

## 4. Cohomology and Formality over Every Field

We now establish the cohomology basis and quasi-isomorphism explicitly over every field $F$, including characteristic two, while recording the exact stabilization law for the unnormalized generators. Comparing $H_n(t) = C(t) H_{n-1}(t) \pmod{t^{n-1}}$ via (2) and the stabilization of $X_n(t)$ through order $n-2$ gives
$$
h_{n,i} = h_{n-1,i} + b h_{n-1,i-1} - h_{n-1,i-2} \qquad (1 \le i < n).
\tag{8}
$$
In particular, $h_{2,2} = x_1 T_1 - (T_1 - b) x_1$ and $h_{3,2} = h_{2,2} + b x_1 \ne h_{2,2}$ since $b \ne 0$. Thus the literal equality $h_{n,i} = h_{n-1,i}$ for $i < n$ stated just after [1, Definition 6.1.8] should be replaced by the unitriangular change of generators (8).

Following the endpoint filtration of [1, Lemma 6.1.7], put $A = R_{n-1}$, $a_p = T_{n-1} \cdots T_p$ for $1 \le p < n$, and $a_n = 1$. As a graded vector space, $R_n$ decomposes into free left $A$-modules:
$$
R_n = \bigoplus_{p=1}^n (A a_p \oplus A a_p x_p).
$$
Indeed, the words $a_p$ are minimal parabolic coset representatives for $S_{n-1} \backslash S_n$ with additive length (with terminal strand position $w^{-1}(n) = p$), and passing an exterior generator $x_j$ of $A$ rightward across $a_p$ yields $x_j$ for $j < p$ and $x_{j+1}$ for $j \ge p$; the missing exterior index $p$ is supplied by the optional right factor $x_p$.

Filter $R_n$ decreasingly by $F^p R_n = \bigoplus_{q=p}^n (A a_q \oplus A a_q x_q)$. Differentiating $a_p$ removes one crossing $T_j$ ($p \le j \le n-1$), producing $a_q (x_j - x_q) U$ with $q = j + 1 \ge p + 1$ and $U = T_{j-1} \cdots T_p \in A$ (empty if $j = p$). Because every crossing in $a_q$ has index $\ge q = j + 1$, both $U$ and $x_j$ commute with $a_q$, while $x_q$ commutes with $U$; hence
$$
a_q (x_j - x_q) U = (x_j U) a_q - U a_q x_q \in A a_q \oplus A a_q x_q \subseteq F^{p+1} R_n.
$$
For the dotted basis summand $A a_p x_p$, right multiplication by $x_p$ preserves both $A a_q$ and $A a_q x_q$ for every $q = j + 1 > p$, because $x_p$ commutes with $a_q$ and anticommutes with $x_q$ (so $(x_j U) a_q x_p = \pm (x_j U x_p) a_q \in A a_q$ and $U a_q x_q x_p = - U x_p a_q x_q \in A a_q x_q$, while $d x_p = 0$). Therefore $d(F^p R_n) \subseteq F^p R_n$, and the associated graded differential $d_0$ inside each column $p$ is precisely $d_A$.

Write $E = H(A)$ and retain the same notation for column generators on the $E_1$-page. Only the $j = p$ term increases the filtration index by $1$, so for homogeneous $f \in E$, up to the common sign $(-1)^{|f|}$, the $E_1$-differential $d_1$ from column $p$ to column $p + 1$ acts by
$$
f a_p \longmapsto f x_p a_{p+1} - f a_{p+1} x_{p+1}, \qquad
f a_p x_p \longmapsto f x_p a_{p+1} x_{p+1},
$$
where $x_p$ in the left coefficients denotes its cohomology class in $E$. Projecting to the second component $E a_{p+1} x_{p+1}$ shows that the images of $f a_p$ span a subspace of dimension $\dim E$, and the images of $f a_p x_p$ lie inside this span (replacing $f$ by $-f x_p$ and using $x_p^2 = 0$). Since every source column $p < n$ and target column $p > 1$ has total dimension $2 \dim E$ and $d_1^2 = 0$, every interior column $1 < p < n$ is exact on the $E_2$-page. In the last column $p = n$, the cokernel is represented freely by $f \in E$ (via the $E a_n$ summand). In the first column $p = 1$, using $a_1 x_2 = x_1 a_1$ (which holds for all $n \ge 2$ since $T_1 x_2 = x_1 T_1$ and $x_2$ commutes with $T_{n-1}, \dots, T_2$), the $d_1$-cycles on the $E_1$-page are precisely the elements $f a_1(x_1 - x_2) = f a_1 x_1 - f x_1 a_1$ ($f \in E$): they are linearly independent by their $a_1 x_1$ component, have dimension $\dim E$, and satisfy $d_1(f a_1(x_1 - x_2)) = 0$ by the two $d_1$ formulas above. (Note that $f a_1(x_1 - x_2)$ is a $d_1$-cycle on the $E_1$-page rather than a cycle in the full complex $R_n$: for instance, at $n = 3, f = 1$ one has $d(a_1(x_1 - x_2)) = T_1(x_1 x_3 - x_1 x_2 - x_2 x_3) \ne 0$. Its lift to a genuine cycle in $R_n$ is $f h_{n,n}$ below.)

Next, the leading projection of the genuine cycle $h_{n,n} \in R_n$ to column $1$ ($R_n / F^2 R_n$) is
$$
h_{n,n} \equiv (-1)^{n-1} a_1(x_1 - x_2) \pmod{F^2 R_n}.
\tag{9}
$$
For $n = 2$, $h_{2,2} = b x_1 - T_1(x_1 - x_2) \equiv -a_1(x_1 - x_2) \pmod{F^2 R_2}$. For $n \ge 3$, examine the four terms of (1) at $i = n$: the first term $h_{n-1,n} \in A = F^n R_n$ lies in $F^2 R_n$; the third term $h_{n-1,n-1} T_{n-1}$ lies in $A a_{n-1} \oplus A a_{n-1} x_{n-1} \subseteq F^2 R_n$; and the fourth term $-T_{n-1}^{-1} h_{n-1,n-2} T_{n-1} = -h_{n-1,n-2} \in A \subseteq F^2 R_n$ because $h_{n-1,n-2} \in R_{n-2}$ commutes with $T_{n-1}$ by (2). For the remaining term $-T_{n-1}^{-1} h_{n-1,n-1} = -T_{n-1} h_{n-1,n-1} + b h_{n-1,n-1}$, left multiplication by $T_{n-1}$ on an old PBW basis element $T_w x_I$ ($w \in S_{n-1}$) increases length by $1$ and sends the new last strand $n$ to the old terminal position $w^{-1}(n-1)$ without changing exterior indices. Hence only the old column-$1$ projection of $h_{n-1,n-1}$ contributes to the new column $1$, multiplying it by $-T_{n-1}$ and yielding (9) by induction.

Therefore every $E_2$-class in the two surviving columns $p = n$ and $p = 1$ lifts to a genuine cycle in $R_n$: take $f$ in column $n$ and $f h_{n,n}$ in column $1$ (representing genuine cycles in $A$ lifted to $R_n$). Consequently all higher spectral-sequence differentials vanish ($E_2 = E_\infty$), and since the endpoint filtration is finite, exhaustive, and separated, these representatives form a basis of $H(R_n)$ over $F$. Starting from $R_1 = \Lambda_F(x_1)$, induction on $n$ and the unitriangular linear transformation (8) (whose exterior power is invertible over every field $F$) imply that the ordered square-free monomials in $[h_{n,1}], \dots, [h_{n,n}]$ form a basis of $H(R_n)$.

Finally, by Section 3, the strict chain-level exterior relations ensure that sending the $i$-th generator of $\Lambda_F(u_1, \dots, u_n)$ (with zero differential) to $h_{n,i}$ defines a unital DGA homomorphism $\Phi_n : \Lambda_F(u_1, \dots, u_n) \to R_n$. On cohomology, $\Phi_n$ maps the monomial basis of $\Lambda_F(u_1, \dots, u_n)$ bijectively onto the monomial basis of $H(R_n)$ established above. Thus $\Phi_n$ is a quasi-isomorphism, and $R_n$ is formal over every ground field $F$.

## References

1. V. Colin, K. Honda, and Y. Tian, *Towards a symplectic Khovanov homology for links in fibered 3-manifolds*, [arXiv:2510.26164v1](https://arxiv.org/abs/2510.26164v1), 2025, Section 6.1, Conjecture 6.1.12.
2. S. Fomin and A. N. Kirillov, *The Yang–Baxter equation, symmetric functions, and Schubert polynomials*, Discrete Mathematics **153** (1996), 123–143, Section 2, pp. 125–126, eq. (2.9), [doi:10.1016/0012-365X(95)00132-G](https://doi.org/10.1016/0012-365X(95)00132-G).
3. S. Fomin and A. N. Kirillov, *The Yang–Baxter equation, symmetric functions, and Grothendieck polynomials*, [arXiv:hep-th/9306005](https://arxiv.org/abs/hep-th/9306005), 1993, Section 2, Lemma 2.2, eqs. (2.7)–(2.8), p. 4.
