# Translate Containment for Finite-Support Group Sums-of-Squares Operator Systems

## Abstract

We resolve Question 5.12 (`\label{qu:Delta-partial-order}`) of Evgenios T. A. Kakariadis, Malte Leimbach, Ivan G. Todorov, and Walter D. van Suijlekom, *Operator systems and positive extensions over discrete groups* ([arXiv:2603.29958v1](https://arxiv.org/abs/2603.29958v1)). Let $\Gamma$ be an arbitrary discrete group and let $A, B \subseteq \Gamma$ be finite nonempty subsets with $A A^{-1} \subseteq B B^{-1}$. We prove that the canonical coefficient-preserving linear map $\mathrm{SOS}(A) \to \mathrm{SOS}(B)$ ($\delta_{st^{-1}} \mapsto \delta_{st^{-1}}$) is completely positive if and only if there exists a single right multiplier $\gamma \in \Gamma$ such that $A \gamma \subseteq B$; moreover, $|A|$-positivity already suffices. We give two independent proofs (a five-line common-row algebraic rigidity proof in the group algebra and a Stinespring dilation proof on the dual Toeplitz system), construct an explicit integer-valued separating matrix whose positivity threshold equals the maximum right-translate overlap $r(S, B) = \max_\gamma |S\gamma \cap B|$ (which simultaneously separates $K_A$ from the norm-closed sum of cones over any family of supports lacking a right translate of $A$), establish a finite real-algebraic decision criterion for every intermediate level $k$, and exhibit a reflected three-point Sidon pair separating $1$-positivity from $2$-positivity inside the canonical map class (refuting the general OMAX identification in [1, Remark 4.5]).

---

## 1. The Question, Cones, and Fixed-Level Duality

For a finite nonempty subset $S \subseteq \Gamma$, write $D_S = S S^{-1}$ and let $u_g = \delta_g$ be the canonical unitary generators in the complex group algebra $\mathbb{C}[\Gamma] \subseteq C^*(\Gamma)$ (distinct group elements are linearly independent via the left regular representation applied to $\delta_e$). Set $V_S = \operatorname{span}\{u_g : g \in D_S\}$ with order unit $u_e$. Following [1, Definition 4.1, Lemma 4.2], the matrix positive cones of $\mathrm{SOS}(S)$ are
$$Q_n(S) = \left\{Y Y^* : Y = \sum_{s \in S} C_s \otimes u_s,\; C_s \in M_{n,d}(\mathbb{C}),\; d \ge 1\right\}.$$
Concatenating columns packages finite sums $\sum_i Y_i Y_i^*$ into a single rectangular square $Y Y^*$; equivalently, the coefficient of $u_g$ is $\sum_{s t^{-1} = g} G_{st}$ for a positive block matrix $G = [G_{st}]_{s,t \in S}$ with $G_{st} \in M_n(\mathbb{C})$. Note the product order $Y Y^*$ matching difference labels $s t^{-1}$ (not $s^{-1} t$).

Write $P_S(g) = [1_{\{s = g t\}}]_{s,t \in S} \in M_S$ (zero if $g \notin D_S$). The concrete Toeplitz operator system $T_S \subset M_S$ has basis $\{P_S(g) : g \in D_S\}$. A matrix-valued symbol $f : D_S \to M_n(\mathbb{C})$ defines the block Toeplitz array $T_S[f] = [f(s t^{-1})]_{s,t \in S}$. By [1, Proposition 4.14 and Corollary 4.15], $T_S$ is the operator system dual of $\mathrm{SOS}(S)$: $T_S[f] \ge 0$ if and only if the linear map $u_g \mapsto f(g)$ is completely positive on $\mathrm{SOS}(S)$.

Given $D_A \subseteq D_B$, let $j : V_A \to V_B$ be the canonical map $u_g \mapsto u_g$. Its dual $R : T_B \to T_A$ sends $P_B(g) \mapsto P_A(g)$ (zero if $g \notin D_A$), i.e., $T_B[f] \mapsto T_A[f]$. Both maps are unital, and complete positivity of $j$ is equivalent to complete positivity of $R$. At each fixed level $k \ge 1$, $k$-positivity also passes between $j$ and $R$ in both directions: on finite-dimensional closed matrix cones, positive functionals on $M_k(V)$ correspond naturally to completely positive maps $V \to M_k$ via evaluation on the maximally entangled vector $\Omega_k$, while every $k$-positive map into $M_k$ is automatically completely positive (any test vector in $\mathbb{C}^n \otimes \mathbb{C}^k$ uses at most $k$ independent first-leg vectors and therefore compresses into a $k$-level positivity test).

---

## 2. Main Theorem: Right-Translate Containment Rigidity

**Theorem 1.** *Let $\Gamma$ be a discrete group and $A, B \subseteq \Gamma$ finite nonempty subsets with $A A^{-1} \subseteq B B^{-1}$. Set $m = |A|$. The following are equivalent:*
1. *$j : \mathrm{SOS}(A) \to \mathrm{SOS}(B)$ is completely positive.*
2. *$j$ is $m$-positive.*
3. *The universal square $K_A = [u_{s t^{-1}}]_{s,t \in A}$ belongs to $Q_m(B)$.*
4. *$H(A, B) := \bigcap_{s \in A} s^{-1} B$ is nonempty.*
5. *There exists $\gamma \in \Gamma$ such that $A \gamma \subseteq B$.*
6. *The dual restriction map $R : T_B \to T_A$ is completely positive.*

*Proof (Common-Row Rigidity).* Because $K_A = Y_A Y_A^*$ for the column $Y_A = (u_s)_{s \in A}$, we have $K_A \in Q_m(A)$, giving $(1) \Rightarrow (2) \Rightarrow (3)$.

Assume $(3)$. By [1, Lemma 4.2], there exists a rectangular matrix $Z$ with rows $z_s$ ($s \in A$) whose entries are group-algebra polynomials supported in $B$ such that $z_s z_t^* = u_{s t^{-1}}$ for all $s, t \in A$. Set $w_s = u_{s^{-1}} z_s$; then its entries are supported in $s^{-1} B$, and for every $s, t \in A$,
$$w_s w_t^* = u_{s^{-1}} (z_s z_t^*) u_t = u_{s^{-1}} u_{s t^{-1}} u_t = u_e = 1.$$
Hence for any $s, t \in A$, the row difference $d = w_s - w_t$ satisfies $d d^* = w_s w_s^* - w_s w_t^* - w_t w_s^* + w_t w_t^* = 0$. Writing each entry $d_r = \sum_{\gamma \in \Gamma} a_{r,\gamma} u_\gamma$, the coefficient of $u_e$ in $\sum_r d_r d_r^*$ equals $\sum_{r,\gamma} |a_{r,\gamma}|^2 = 0$, so $d = 0$, i.e., $w_s = w_t$ for all $s, t \in A$. Because $w_s w_s^* = 1$, this common row is nonzero, so at least one component has a nonzero coefficient at some group element $\gamma \in \Gamma$. That index $\gamma$ must belong to the support of $w_s$ for every $s \in A$, hence $\gamma \in \bigcap_{s \in A} s^{-1} B = H(A, B)$. This proves $(3) \Rightarrow (4)$, with no hypothesis of commutativity, torsion-freeness, or uniqueness of differences.

Conditions $(4)$ and $(5)$ are tautologically equivalent. Assuming $(5)$, right-multiplying every rectangular factor $Y$ supported in $A$ by $I \otimes u_\gamma$ yields a factor supported in $B$ with identical square $(Y(I \otimes u_\gamma))(Y(I \otimes u_\gamma))^* = Y Y^*$, proving $(5) \Rightarrow (1)$ (and recovering the sufficiency of [1, Lemma 5.10]). On the dual side, the isometry $e_s \mapsto e_{s\gamma}$ implements $R$ as a principal compression, giving $(5) \Rightarrow (6)$, and $(6) \Rightarrow (1)$ holds by duality. $\square$

**Consequence for the Colimit Diagram.** Theorem 1 settles Question 5.12 of [1]: the morphisms in the colimit diagram of [1, Theorem 5.11] are precisely right-translated inclusions, and mutual arrows between finite nonempty subsets hold if and only if they lie in the same right-translate orbit, yielding a genuine partial order on right-translation classes. For $|A| \le 2$, difference-set inclusion already suffices ($s t^{-1} = p q^{-1} \implies s^{-1} p = t^{-1} q$). Given finite multiplication tables, fixing $a_0 \in A$ tests at most $|B|$ candidates $\gamma = a_0^{-1} b$ using only group operations and equality.

**Independent Stinespring Dilation Proof of $(6) \Rightarrow (4)$.** Suppose $R : T_B \to T_A \hookrightarrow M_A$ is completely positive. By Arveson's extension theorem [3] and finite-dimensional Stinespring dilation [4], $R$ extends to $X \mapsto V^* (X \otimes I_K) V$ on $M_B$ for an isometry $V : \ell^2(A) \to \ell^2(B) \otimes K$. Set $\xi_s = V e_s \in \ell^2(B) \otimes K$, extended by zero to $\ell^2(\Gamma) \otimes K$. Since $P_B(g) = P_B \lambda_g|_{\ell^2(B)}$ and $\xi_s$ is supported in $B$, for $g = s t^{-1}$ we obtain
$$\bigl\langle \xi_s,\, (\lambda_{s t^{-1}} \otimes I_K) \xi_t \bigr\rangle = \bigl\langle e_s,\, R(P_B(s t^{-1})) e_t \bigr\rangle = P_A(s t^{-1})_{st} = 1.$$
Because both $\xi_s$ and $(\lambda_{s t^{-1}} \otimes I_K) \xi_t$ are unit vectors, they are equal. Hence $(\lambda_{s^{-1}} \otimes I_K) \xi_s$ is a single nonzero vector independent of $s \in A$, whose support must intersect $\bigcap_{s \in A} s^{-1} B = H(A, B)$. $\square$

---

## 3. Sharp Integer Overlap Separator and Multi-Support Cone Sums

For any nonempty $S \subseteq A$, define the maximum right-translate overlap
$$r(S, B) = \max_{\gamma \in \Gamma} |S \gamma \cap B|.$$
For an integer $c$, consider the $M_{|S|}$-valued symbol on $D_B$ given by
$$f_c(g) = c\, 1_{\{g = e\}} I_{|S|} - P_S(g).$$

**Theorem 2 (Exact Overlap Separator).** *Indexing $T_B[f_c]$ by $(b, s) \in B \times S$, we have $T_B[f_c] \ge 0$ if and only if $c \ge r(S, B)$. On the target array $T_S[f_c]$, the identity-fiber diagonal vector $\Omega_S = \sum_{s \in S} e_s \otimes e_s$ yields*
$$\bigl\langle \Omega_S,\, T_S[f_c] \Omega_S \bigr\rangle = |S|\bigl(c - |S|\bigr).$$
*In particular, whenever $H(S, B) = \emptyset$, setting $c = r(S, B) \le |S| - 1$ gives an exact integer-valued dual separating functional nonnegative on $Q_{|S|}(B)$ and strictly negative ($-|S|(|S| - r(S, B)) < 0$) on $K_S$.*

*Proof.* The $((b, s), (b', s'))$-entry of $T_B[f_c]$ is $c\, 1_{\{(b,s)=(b',s')\}} - 1_{\{b b'^{-1} = s s'^{-1}\}}$. The label equation $b b'^{-1} = s s'^{-1}$ is equivalent to $s^{-1} b = s'^{-1} b'$. Permuting $B \times S$ by the fibers of $(b, s) \mapsto s^{-1} b$ decomposes $T_B[f_c]$ into a direct sum of blocks $c I_d - J_d$, where $J_d$ is the $d \times d$ all-ones matrix and $d = |S \gamma \cap B|$ on fiber $\gamma$. The eigenvalues of $c I_d - J_d$ are $c - d$ (on the all-ones vector) and $c$ (if $d > 1$). Since $S, B$ are nonempty, $\max d = r(S, B) \ge 1$, so $T_B[f_c] \ge 0 \iff c \ge r(S, B)$. On $S \times S$, the fiber $\gamma = e$ has size $|S|$, so $\langle \Omega_S, T_S[f_c] \Omega_S \rangle = |S| c - |S|^2$. $\square$

**Corollary 3 (Level Bounds).** *If $H(A, B) = \emptyset$, the least matrix level $k_*$ at which $j$ fails to be $k$-positive satisfies*
$$k_* \le h := \min\bigl\{|S| : \varnothing \ne S \subseteq A,\; H(S, B) = \emptyset\bigr\} \le r(A, B) + 1 \le \min\bigl(|A|, |B| + 1\bigr),$$
*and $j$ fails at every level $k \ge k_*$ (by padding with zeros).*

**Theorem 4 (No Mixing Across Multiple Supports).** *Let $\mathcal{B}$ be any (possibly infinite) family of finite nonempty subsets of $\Gamma$. Inside the matrix group $C^*$-algebra $M_m(C^*(\Gamma))$, the universal square $K_A$ lies in the norm closure of the algebraic sum $\sum_{B' \in \mathcal{B}} Q_m(B')$ if and only if some single $B' \in \mathcal{B}$ contains a right translate of $A$.*

*Proof.* Sufficiency uses a single member $B'$. Conversely, if no $B' \in \mathcal{B}$ contains a right translate of $A$, take $S = A$ and $c = m - 1$ in Theorem 2, defining $f_{m-1}(g) = (m-1) 1_{\{g=e\}} I_m - P_A(g)$ on all of $\Gamma$. For every $B' \in \mathcal{B}$, every fiber size satisfies $|A \gamma \cap B'| \le m - 1$, so $T_{B'}[f_{m-1}] \ge 0$ simultaneously (without requiring $D_A \subseteq D_{B'}$). Hence the single linear functional $L(X) = \langle \Omega_A, (\mathrm{id}_m \otimes f_{m-1})(X) \Omega_A \rangle$ is nonnegative on every $Q_m(B')$ and their finite sums, whereas $L(K_A) = -m < 0$. Because $f_{m-1}$ evaluates only finitely many group coefficients (each bounded in norm via the left regular representation), $L$ is continuous in the ambient $M_m(C^*(\Gamma))$-norm and strictly separates $K_A$ from the norm closure of $\sum_{B' \in \mathcal{B}} Q_m(B')$. Thus a family of finite supports generates all cone levels of a positivity domain $\Delta$ (algebraically or in ambient norm closure) if and only if it is cofinal under right translation. $\square$

---

## 4. Exact Finite-Level Criterion

For fixed $1 \le k \le m$, $j$ (equivalently $R$) is $k$-positive if and only if **for every** isometry $W : \mathbb{C}^k \hookrightarrow \mathbb{C}^A$, **there exists** a positive semidefinite block matrix $C = [C_{pq}]_{p,q \in B}$ ($C_{pq} \in M_k(\mathbb{C})$) satisfying
$$\sum_{\substack{p, q \in B \\ p q^{-1} = g}} C_{pq} = W^* P_A(g) W \qquad (g \in D_B). \tag{1}$$

*Proof.* If $R$ is $k$-positive, then $W^* R(\cdot) W : T_B \to M_k$ is $k$-positive into $M_k$, hence completely positive, and extends to a ucp map $\Phi : M_B \to M_k$; its Choi matrix [5] $C_{pq} = \Phi(E_{pq})$ satisfies (1) because $P_B(g) = \sum_{pq^{-1}=g} E_{pq}$. Conversely, given $C \ge 0$ solving (1) for a fixed $W$, the cp map $E_{pq} \mapsto C_{pq}$ realizes $W^* R(\cdot) W$ (with unitality from $g = e$). Any test vector in $\mathbb{C}^k \otimes \mathbb{C}^A$ has the form $\sum_{i=1}^k e_i \otimes \eta_i$; extending $\operatorname{span}\{\eta_1, \dots, \eta_k\}$ to the image of some isometry $W : \mathbb{C}^k \hookrightarrow \mathbb{C}^A$ shows $R$ is $k$-positive. $\square$

Separating real and imaginary parts and expressing $C \ge 0$ by all principal minors makes (1) a finite first-order statement over $\mathbb{R}$, decidable by quantifier elimination from the finite difference tables (at $k = m$, $W = I$ suffices). Thus the exact threshold $k_* \in \{1, \dots, h\}$ is algebraically decidable for every pair $(A, B)$ (without claiming polynomial-time complexity or a universal bound below $|A|$).

---

## 5. Explicit Certificates, Remark 4.5, and Literature Context

1. **Reflected Sidon Pair ($1$-Positive, Not $2$-Positive).** In $\mathbb{Z}$, take $a = (0, 1, 3)$ and $b = (3, 2, 0)$. Both have difference set $\{-3, \dots, 3\}$ with unique off-diagonal representations and no translate containment. On scalars, $T_A[f] = T_B[f]^t$ (entrywise conjugate on Hermitian symbols), so $1$-positivity holds unconditionally. At level $2$, set
   $$U_1 = I_2, \quad U_2 = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}, \quad U_3 = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}, \qquad f(b_i - b_j) = U_i^* U_j.$$
   This symbol is well defined (constant diagonal $I_2$, distinct off-diagonal differences) and $T_B[f] \ge 0$ is a Gram matrix. On $A$, $T_A[f] = [U_j^* U_i]_{i,j}$, and for $v = (-1, 0, 0, 1, 1, 0)^t$ we have $T_A[f] v = -v$ and $v^* T_A[f] v = -3 < 0$. Hence $k_* = 2$ (and $|A| = 3$ is minimal for this separation).
2. **Repeated Differences.** For $A = (0, 1, 2)$, $B = (0, 1, 3)$ in $\mathbb{Z}$, the scalar symbol $f(0) = f(\pm 1) = 1$, $f(\pm 2) = f(\pm 3) = -1$ gives the rank-$1$ Gram matrix $(1,1,-1)^t(1,1,-1)$ on $B$ but evaluates to $-3$ on $(1, -1, 1)^t$ over $A$, so $k_* = 1$. By contrast, $A + 5 \subset (5, 6, 7, 9)$ is completely positive despite repeated differences.
3. **Strict Slack in $h$.** In $C_4$, take $A = C_4$ and $B = \{0, 1, 2\}$. Every proper subset of $A$ translates into $B$, so $h = 4$, yet the scalar symbol $f(g) = 3 \cdot 1_{\{g=0\}} - 1$ gives $3 I_3 - J_3 \ge 0$ on $B$ and $3 I_4 - J_4 \not\ge 0$ on $A$, so $k_* = 1 < h$.
4. **Noncommutative Directionality (Left vs. Right Translates).** In $S_3 = (\mathbb{Z}/3) \rtimes (\mathbb{Z}/2)$ with $(i, j)(l, t) = (i + (-1)^j l, j + t)$, take $A = \{0, 1\} \times C_2$ and $B = (0, 1) A = \{0, 2\} \times C_2$. Both have difference set $S_3$, and $B$ is a *left* translate of $A$, yet every right multiplier $(p, q)$ achieves overlap $|A(p, q) \cap B| \in \{2, 3\} < 4$. Thus $j$ is not completely positive (separated at $c = 3$), whereas $B' = A(1, 0)$ is completely positive.
5. **Caveat on OMAX Identification and Prior Literature.** Remark 4.5 of [1, v1] (appearing also in Leimbach's dissertation [7, Chapter 5, p. 95, alongside Lemma 5.3.3, Proposition 5.3.16, and Corollary 5.3.17]) identifies $\mathrm{SOS}(A)$ with the maximal operator system $\mathrm{OMAX}(V_A)$ in the sense of Paulsen--Todorov--Tomforde [2], for which every positive map out of the system would automatically be completely positive. Earlier work of Farenick [8, Proposition 3.2 and Example 3.4] (combined with the matrix Fejér--Riesz property of [1, Example 4.10]) already shows that interval Fejér--Riesz / Toeplitz systems admit positive maps into $2 \times 2$ Toeplitz matrices that are not completely positive, ruling out ordinary OMAX structure in general. Our reflected three-point example demonstrates that the failure of automatic complete positivity occurs **even within the canonical coefficient-preserving map class** $\mathrm{SOS}(A) \to \mathrm{SOS}(B)$ studied in Question 5.12 (reflecting that [1, Lemma 4.3(iii)] imposes positivity of prescribed matrices at every level rather than only at the scalar level; we do not rely on [1, Remark 4.5], nor do we claim this refutes conclusions elsewhere in [1] that admit independent proofs). Finally, general matrix-inequality domination / cp-extension frameworks [9] and translated-support sufficient constructions in finite abelian Fourier SOS [10] are established precedents; the new contribution here is the exact necessity of a single common right translate and the sharp overlap/multi-support separation theorem for the label-preserving canonical maps over arbitrary discrete groups.

---

### References

1. E. T. A. Kakariadis, M. Leimbach, I. G. Todorov, and W. D. van Suijlekom, *Operator systems and positive extensions over discrete groups*, [arXiv:2603.29958v1](https://arxiv.org/abs/2603.29958v1) (2026), Sections 4--5.
2. V. I. Paulsen, I. G. Todorov, and M. Tomforde, *Operator system structures on ordered spaces*, Proc. Lond. Math. Soc. **102** (2011), 25--49. [doi:10.1112/plms/pdq011](https://doi.org/10.1112/plms/pdq011).
3. W. B. Arveson, *Subalgebras of $C^*$-algebras*, Acta Math. **123** (1969), 141--224.
4. W. F. Stinespring, *Positive functions on $C^*$-algebras*, Proc. Amer. Math. Soc. **6** (1955), 211--216.
5. M.-D. Choi, *Completely positive linear maps on complex matrices*, Linear Algebra Appl. **10** (1975), 285--290.
6. D. Farenick, *The operator system of Toeplitz matrices*, Trans. Amer. Math. Soc. Ser. B **8** (2021), 999--1023. [doi:10.1090/btran/83](https://doi.org/10.1090/btran/83).
7. M. Leimbach, *Spectral Truncations and Operator Systems*, PhD dissertation, Radboud University Nijmegen (2025), Chapter 5. [doi:10.54195/9789465151496](https://doi.org/10.54195/9789465151496).
8. D. Farenick, *Operator systems of Toeplitz and Fejér--Riesz type*, [arXiv:2312.01462v2](https://arxiv.org/abs/2312.01462), Proposition 3.2 and Example 3.4.
9. J. W. Helton, I. Klep, and S. McCullough, *The matricial relaxation of a linear matrix inequality*, Math. Program. **138** (2013), 401--445. [arXiv:1003.0908](https://arxiv.org/abs/1003.0908).
10. H. Fawzi, J. Saunderson, and P. A. Parrilo, *Sparse sums of squares on finite abelian groups and polyhedral lifts*, Math. Program. **160** (2016), 149--191. [arXiv:1503.01207](https://arxiv.org/abs/1503.01207).
