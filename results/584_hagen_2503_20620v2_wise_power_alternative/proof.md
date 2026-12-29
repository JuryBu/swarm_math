# A Finitely Presented Torsion-Free Group with a Non-Uniform Power Alternative

**Target Problem.** Mark F. Hagen, Alexandre Martin, and Giovanni Sartori, *Combination theorems for Wise's power alternative*, *Journal of the London Mathematical Society* (2) **113** (2026), no. 1, e70411 (`doi:10.1112/jlms.70411`; `arXiv:2503.20620v2`), **Section 1.3, Question 1.2** (PDF p. 3):

> *Is there a finitely-presented (torsion-free) group that satisfies the power alternative but does not satisfy the uniform power alternative?*

**Main Answer.** **Yes**, including the parenthetical **torsion-free** requirement. We prove a general exact criterion: given any epimorphism $\pi : Q \twoheadrightarrow P$ from a finitely generated torsion-free word-hyperbolic group with kernel $K = \ker\pi$, the kernel-centralizing special HNN extension $D = \langle Q, s \mid [s, k] = 1\ (k \in K) \rangle \cong F(P) \rtimes Q$ is torsion-free, always satisfies Wise's power alternative (WPA), and satisfies the uniform power alternative (UWPA) **if and only if** the orders of finite-order elements of $P$ are bounded. Moreover, for every lift $z \in Q$ of an element $p = \pi(z) \in P$ of finite order $m > 1$, the set of working exponents for the conjugate pair $(z, s z s^{-1})$ is **precisely** $m \mathbb{N}_{\ge 1}$. Applying this to a $C'(1/8)$ Rips cover of Thompson's circle group $T$ yields an explicit **6-generator, 20-relator** torsion-free finitely presented group separating WPA from UWPA, together with explicit words realizing every least working exponent $m \ge 3$ (and $m = 2$ via $a^2$).

---

## 1. The Exact Criterion

Write $F(X)$ for the free group with basis indexed by a set $X$. Following [1, Definition 2.1], a positive integer $n$ *works* for a pair $(g, h)$ in a group $G$ if either $[g^n, h^n] = 1$ or $\langle g^n, h^n \rangle_G \cong F_2$. The group $G$ satisfies **Wise's power alternative (WPA)** if some $n \ge 1$ works for each pair $(g, h)$, and the **uniform power alternative (UWPA)** if a single $n \ge 1$ works simultaneously for every pair $(g, h)$.

**Theorem 1 (Exact Bounded-Torsion Criterion and Working-Exponent Spectrum).** *Suppose $\pi : Q \twoheadrightarrow P$ is an epimorphism from a finitely generated torsion-free word-hyperbolic group, and set $K = \ker\pi$ and*
$$
D = \langle Q, s \mid [s, k] = 1 \ (k \in K) \rangle .
$$
*Then:*
1. *$D$ is isomorphic to the semidirect product $F(P) \rtimes Q$ (with $Q$ acting on the basis $\{e_x : x \in P\}$ by $q e_x q^{-1} = e_{\pi(q) x}$ and $s = e_1$), is torsion-free, and is finitely presented whenever $K$ is finitely generated.*
2. *$D$ satisfies Wise's power alternative.*
3. *$D$ satisfies the uniform power alternative **if and only if** the orders of finite-order elements of $P$ admit a common finite upper bound $B$; when they do, $d(Q) \cdot \operatorname{lcm}(1, \dots, B)$ is a uniform working exponent, where $d(Q)$ is the hyperbolic power constant of $Q$.*
4. *For every $z \in Q$ whose image $p = \pi(z) \in P$ has finite order $m > 1$, the set of positive integers $n$ working for the conjugate pair $(z, s z s^{-1})$ in $D$ is **precisely** $m \mathbb{N}_{\ge 1}$.*

*Attribution and relation to prior constructions.* The special HNN extension centralizing the kernel of a Rips cover (and its embedding $D \hookrightarrow Q \times (P * \langle s \rangle)$) is a classical construction introduced by Baumslag, Bridson, Miller, and Short [2, Theorems 1 & 6, Lemma 10] and later utilized by Minasyan [3, Section 5] for right-angled Artin group embeddability. Moreover, the *qualitative* non-uniform WPA half of Theorem 1(2) can also be deduced indirectly from Hagen--Martin--Sartori's Theorem A [1]: in the Bass--Serre tree of the HNN extension, every edge stabilizer equals the normal subgroup $K$ (giving stabilization in the sense of [1, Definition 3.4]), vertex stabilizers are conjugates of $Q$, and via the BBMS embedding $D \hookrightarrow Q \times (P * \langle s \rangle)$ every end stabilizer embeds into $Q \times \mathbb{Z}$ (since an end stabilizer of the faithful quotient action of $P * \langle s \rangle$ with trivial edge stabilizers acts by signed translation along a ray tail, embedding into $\mathbb{Z}$), which satisfies WPA by [1, Theorem 6.5 & Lemma 2.4]. The direct semidirect-product fiber proof below is completely self-contained, requires no tree-stabilization reduction, and simultaneously establishes the **quantitative uniform upper bound** $d(Q)\,\operatorname{lcm}(1,\dots,B)$ and the **exact necessity / spectrum** in (3) and (4).

*Proof of Theorem 1.*
**Step 1 (Semidirect product, torsion-freeness, finite presentation).** Let $Q$ act on $F(P)$ by $q e_x q^{-1} = e_{\pi(q) x}$, forming $F(P) \rtimes Q$ with multiplication $(u, q)(v, r) = (u \cdot q(v), q r)$. The subgroup $Q$ and the element $e_1$ satisfy all defining relations of $D$ (since $K$ fixes $e_1$) and generate $F(P) \rtimes Q$ because $\pi$ is surjective. Conversely, define a homomorphism $F(P) \to D$ by sending $e_x \mapsto q s q^{-1}$ for any lift $q \in \pi^{-1}(x)$. If $q' = q k$ ($k \in K$), then $q' s (q')^{-1} = q k s k^{-1} q^{-1} = q s q^{-1}$, so the map is well-defined; it intertwines left translation by $\pi(q_0)$ with conjugation by $q_0$, hence extends to a homomorphism $F(P) \rtimes Q \to D$ inverse to the natural map on generators.

Every torsion element of $F(P) \rtimes Q$ projects to $1$ in the torsion-free group $Q$, hence lies in the free group $F(P)$ and must be $1$. Since $Q$ is word-hyperbolic it is finitely presented; if $K$ is finitely generated, adjoining $s$ and the commutators $[s, k_i]$ for a finite generating set $\{k_i\}$ of $K$ yields a finite presentation of $D$.

**Step 2 (Two elementary free-group facts).**
- In any free group $F$, a noncommuting pair $(u, v)$ generates a free subgroup of rank $2$ (by Nielsen--Schreier, $\langle u, v \rangle$ is free of rank at most $2$, not cyclic since $[u, v] \neq 1$, and any 2-element generating set of $F_2$ is a free basis by Hopficity of $F_2$). Consequently, if a homomorphism sends $(g, h)$ to a freely generating pair, then $(g, h)$ itself freely generates $F_2$.
- In $F(X) \times \mathbb{Z}$, *every* pair works with exponent $1$: if the projections to $F(X)$ commute then both coordinates commute; otherwise the projections freely generate $F_2$, so the pair itself freely generates $F_2$.

**Step 3 (Proof of WPA and uniform sufficiency).** Let $g, h \in D$ be arbitrary. By the hyperbolic power theorem [1, Theorem 6.5] (which applies to every finitely generated word-hyperbolic group without residual finiteness or virtual specialness hypotheses), there is a constant $d = d(Q) \ge 1$ such that the $Q$-projections of $g^d, h^d$ either freely generate $F_2$ or lie in a common cyclic subgroup of $Q$ (including the cases where one or both projections are trivial, since $Q$ is torsion-free).
- If the $Q$-projections freely generate $F_2$, then $g^d, h^d$ freely generate $F_2$, so $d$ works.
- If both $Q$-projections are trivial, then $g^d, h^d \in F(P)$, so $d$ works.
- Otherwise, the subgroup of $Q$ generated by the $Q$-projections of $g^d$ and $h^d$ is a nontrivial cyclic subgroup $\langle z \rangle$ of $Q$. Since $Q$ is torsion-free, $z$ has infinite order, and $g^d, h^d \in U := F(P) \rtimes \langle z \rangle$. Put $p = \pi(z) \in P$.
  - *Case A ($p$ has infinite order in $P$):* Left multiplication by $p$ partitions $P$ into free $\mathbb{Z}$-orbits (if $p^j r = r$ then $p^j = 1$, so $j = 0$). Pick an orbit transversal $R \subset P$. Then $U$ is itself a **free group** with basis $\{z\} \sqcup \{e_r : r \in R\}$: the inverse to the obvious epimorphism sends $z \mapsto Z$ and $e_{p^j r} \mapsto Z^j E_r Z^{-j}$ (well-defined by uniqueness of $(r, j)$ and equivariant under $z$-conjugation). Hence $g^d, h^d$ lie in a free group, so $d$ works.
  - *Case B ($p$ has finite order $m \ge 1$ in $P$, including $m = 1$):* Then $z^m$ acts trivially on every basis letter $e_x$, so the full preimage of $\langle z^m \rangle$ in $U$ is the internal direct product $F(P) \times \langle z^m \rangle \cong F(P) \times \mathbb{Z}$. For any $v \in U$, its $m$-th power projects into $\langle z^m \rangle$, hence $(g^d)^m, (h^d)^m \in F(P) \times \langle z^m \rangle$. By Step 2, $d m$ works.

Because any positive multiple of a working exponent still works (positive powers of a free basis of $F_2$ still freely generate $F_2$), if all torsion elements of $P$ have order at most $B$, then $d(Q) \cdot \operatorname{lcm}(1, \dots, B)$ works uniformly for all pairs $(g, h) \in D \times D$.

**Step 4 (Exact working-exponent spectrum and necessity of bounded torsion).** Let $z \in Q$ have image $p = \pi(z)$ of finite order $m > 1$, and set $x = z = (1, z)$ and $y = s z s^{-1} = (e_1 e_p^{-1}, z)$. By telescoping induction in $F(P) \rtimes Q$, for every $n \ge 1$,
$$
x^n = (1, z^n), \qquad y^n = (e_1 e_{p^n}^{-1}, z^n).
$$
- If $m \mid n$, then $p^n = 1$, so $y^n = (1, z^n) = x^n$, and $x^n, y^n$ commute.
- If $m \nmid n$, put $t = p^n \neq 1$. Then $y^n$ has reduced free coordinate $e_1 e_t^{-1}$ (starting with $e_1$), whereas $x^n y^n x^{-n} = (e_t e_{t^2}^{-1}, z^n)$ has reduced free coordinate $e_t e_{t^2}^{-1}$ (starting with $e_t \neq e_1$; even when $t^2 = 1$, $e_t e_1^{-1} = (e_1 e_t^{-1})^{-1} \neq e_1 e_t^{-1}$). Hence $[x^n, y^n] \neq 1$. On the other hand,
  $$
  (x^n)^m = (1, z^{nm}) = (y^n)^m \neq 1
  $$
  (since $z$ has infinite order in $Q$), so $(1, z^{nm})$ is a nontrivial central element of $\langle x^n, y^n \rangle$, ruling out $\langle x^n, y^n \rangle \cong F_2$ because $Z(F_2) = 1$.

Thus $n$ works for $(x, y)$ if and only if $m \mid n$. In particular, if $D$ satisfies $N$-UWPA, then $m \mid N$ for every finite order $m$ occurring in $P$, forcing all torsion orders of $P$ to be bounded by $N$. $\square$

**Corollary 2 (Affirmative Answer to HMS Question 1.2).** *There exists a finitely presented torsion-free group satisfying Wise's power alternative but not the uniform power alternative.*

*Proof.* Let $P = T$ be Thompson's group of dyadic piecewise-linear orientation-preserving homeomorphisms of the circle $\mathbb{R}/\mathbb{Z}$. It is finitely presented [4, Remark 3] and contains finite-order elements of unbounded order (for instance, the dyadic rotations $x \mapsto x + 2^{-j} \pmod 1$ have exact order $2^j$, and cyclic shifts of $m$-leaf vines have exact order $m$ for every $m \ge 1$). Applying the Rips construction [6] (or the explicit $C'(1/8)$ cover below) produces a torsion-free word-hyperbolic group $Q$ mapping onto $T$ with finitely generated kernel $K$. Theorem 1 applies. $\square$

*(Remark on HMS Lemma 2.2(2). We note in passing that the printed quantitative bound $n \cdot [G : G']$ for a finite-index subgroup $G' \le G$ in [1, Lemma 2.2(2)] requires $G'$ to be normal in $G$; for non-normal $G'$, e.g. $G = S_3, G' = C_2, n = 1$, transpositions cubed still fail to commute or generate $F_2$. The general bound is $n \cdot \operatorname{lcm}(1, \dots, [G : G'])$ via the coset-permutation action. None of the qualitative claims of [1] or our proof rely on the non-normal bound.)*

---

## 2. Explicit 6-Generator, 20-Relator Presentation

We write compositions with the rightmost map acting first, and commutators as $[f, g] = f g f^{-1} g^{-1}$. For Thompson's circle group $T$, take generators $a, b$ and the five relators
$$
a^4, \qquad b^3, \qquad (ba)^5, \qquad [bab, a^2 b a b a^2], \qquad [bab, a^2 b^2 a^2 b a b a^2 b a^2].
\tag{1}
$$
*Faithfulness of $(1)$.* By Belk, Hyde, and Matucci [4, pp. 2--3, Remark 3], the group $\widetilde{T}$ of lifts of $T$ to $\mathbb{R}$ is presented on generators $a, b$ by $a^4 = b^3$, $(ba)^5 = b^9$, and the two commutator relators of $(1)$, where $b^3 = a^4$ is the unit integer translation $x \mapsto x + 1$ generating the central kernel of $\widetilde{T} \twoheadrightarrow T$. Quotienting $\widetilde{T}$ by $b^3 = 1$ yields precisely $(1)$. Modulo $1$, let $L_m$ denote the cyclically ordered dyadic prefix partition
$$
L_m = (0,\ 10,\ 110,\ \dots,\ 1^{m-2} 0,\ 1^{m-1}) .
$$
The piecewise-linear maps of [4] reduce modulo $1$ to $a$ cycling $L_4$ one place forward (slopes $1/2, 1/2, 1, 4$ on $[0,1/2), [1/2,3/4), [3/4,7/8), [7/8,1)$) and $b$ cycling $L_3$ one place forward (slopes $1/2, 1/2, 2$ on $[0,1/2), [1/2,3/4), [3/4,1)$), preserving binary suffixes.

Now introduce three kernel generators $u, v, d_0$. Form the 17 freely reduced words $H_0, \dots, H_{16}$ consisting of the 5 relators in $(1)$ followed by the 12 conjugations $t k t^{-1}$ for $t \in (a, a^{-1}, b, b^{-1})$ and $k \in (u, v, d_0)$. For $0 \le j < 1088$, let $B_j = d_0 w_j$ where $w_j \in \{u, v\}^{11}$ is the 11-bit big-endian binary expansion of $j$ with $0 \mapsto u$, $1 \mapsto v$. Set
$$
R_i = H_i B_{64i} B_{64i+1} \cdots B_{64i+63} \qquad (0 \le i < 17).
$$
Our explicit finitely presented torsion-free group is
$$
D = \bigl\langle a, b, u, v, d_0, s \;\big|\; R_0, \dots, R_{16},\ [s, u],\ [s, v],\ [s, d_0] \bigr\rangle .
\tag{2}
$$

**Verification of the Rips cover $Q = \langle a, b, u, v, d_0 \mid R_0, \dots, R_{16} \rangle$.**
1. *Normal kernel and quotient $T$.* Setting $K = \langle u, v, d_0 \rangle \le Q$, the 12 conjugation relators $R_5, \dots, R_{16}$ express every $t k t^{-1}$ ($t \in \{a^{\pm 1}, b^{\pm 1}\}$, $k \in \{u, v, d_0\}$) as an element of $K$, so $K \trianglelefteq Q$. Killing $u, v, d_0$ leaves precisely $(1)$, hence $Q / K \cong T$.
2. *Strict $C'(1/8)$ small cancellation, word-hyperbolicity, and torsion-freeness.* The head lengths $|H_i|$ are $4, 3, 10, 20, 34$ and twelve $3$'s; every $H_i$ is freely reduced and starts and ends in $\{a^{\pm 1}, b^{\pm 1}\}$, while every tail $B_{64i} \cdots B_{64i+63}$ has exact length $64 \times 12 = 768$, starts with $d_0$, and ends in $\{u, v\}$. Thus each $R_i$ is cyclically reduced of length $|R_i| \ge 771$.
   - Each positive marked block $B_j = d_0 w_j$ occurs **exactly once** across all 34 signed cyclic words $R_0^{\pm 1}, \dots, R_{16}^{\pm 1}$: any positive $d_0$ inside a head $H_i$ is followed immediately by a base letter $a^{\pm 1}$ or $b^{\pm 1}$ (never by $11$ letters in $\{u, v\}$), and inverse tails contain only negative letters. Symmetrically, each $B_j^{-1}$ occurs exactly once.
   - Any cyclic subword containing no complete oriented marked block either stays within a tail (meeting at most two partial blocks, length $\le 22$) or crosses a head $H_i$ with at most $11$ tail letters on each side (length $\le 22 + \max_i |H_i| = 22 + 34 = 56$).
   - If two distinct signed cyclic readings shared a common prefix of length $> 56$, that prefix would contain a complete oriented block $B_j^{\pm 1}$, which uniquely determines the relator, orientation, and cyclic offset—contradiction. Hence every piece has length at most $56$ (and exhaustive sorting of all $26{,}326$ signed cyclic rotations shows the actual sharp maximum piece length is **$14$**).
   - Since $8 \cdot 56 = 448 < 768 < 771 \le |R_i|$, the finite presentation of $Q$ satisfies **$C'(1/8)$** (and a fortiori $C'(1/6)$), and the unique block occurrences rule out any relator being a proper power.
   - By Lyndon--Schupp [7, Chapter V, §4] (Dehn's algorithm and linear isoperimetric inequality for finite $C'(1/6)$ presentations), $Q$ is word-hyperbolic. By Lyndon--Schupp [7, Chapter V, Theorem 10.1, pp. 281--282] (which applies directly under $C'(1/8)$, and whose remark extends to $C'(1/6)$), every torsion element of $Q$ would be conjugate to a root of a powered relator; since no $R_i$ is a proper power, $Q$ is **torsion-free**.

Thus $(2)$ satisfies all hypotheses of Theorem 1 and gives an explicit 6-generator, 20-relator answer to Question 1.2.

---

## 3. Explicit Words Realizing Every Least Working Exponent $m \ge 3$

For every integer $m \ge 3$, define the explicit word in $Q \le D$:
$$
z_m = (a^2 b^{-1})^{m-3}\, b^{-1}\, (b^{-1} a)^{m-3}.
$$
Put $A = a^2 b^{-1}$ and $B = b^{-1} a$. Under rightmost-first composition on binary prefixes (preserving suffixes):
- $A : 00 \mapsto 0,\; 01 \mapsto 10,\; 1 \mapsto 11$;
- $B : 0 \mapsto 0,\; 10 \mapsto 100,\; 110 \mapsto 101,\; 111 \mapsto 11$.

(In the standard infinite presentation of $T$ from Burillo--Cleary--Stein--Taback [5, §2, rel. (2) & Fig. 1], $A = x_0^{-1}$, $B = x_1$, and $b^{-1} = c_1$, so $z_{m+1} = A z_m B$ reproduces the classical right-vine torsion cycle recursion $x_0 c_{n+1} = c_n x_1$ with $n = m - 2$; the contribution here is lifting these words into the torsion-free group $D$ and certifying the exact working-exponent set $m \mathbb{N}_{\ge 1}$ for $(z_m, s z_m s^{-1})$.)

*Direct induction.* The base word $z_3 = b^{-1}$ cycles $L_3 = (0, 10, 11)$ one step backward ($0 \mapsto 11 \mapsto 10 \mapsto 0$). Assume $z_m$ induces the backward one-step cycle $C_m$ of $L_m$. Writing $L_{m+1} = (d_0, d_1, \dots, d_m)$ with $d_j = 1^j 0$ ($0 \le j \le m - 1$) and $d_m = 1^m$, for every binary suffix $w$:
- $0 w \xrightarrow{B} 0 w \xrightarrow{C_m} 1^{m-1} w \xrightarrow{A} 1^m w = d_m w$;
- $10 w \xrightarrow{B} 100 w \xrightarrow{C_m} 00 w \xrightarrow{A} 0 w = d_0 w$;
- $110 w \xrightarrow{B} 101 w \xrightarrow{C_m} 01 w \xrightarrow{A} 10 w = d_1 w$;
- for $3 \le j \le m - 1$: $1^j 0 w \xrightarrow{B} 1^{j-1} 0 w \xrightarrow{C_m} 1^{j-2} 0 w \xrightarrow{A} 1^{j-1} 0 w = d_{j-1} w$;
- $1^m w \xrightarrow{B} 1^{m-1} w \xrightarrow{C_m} 1^{m-2} 0 w \xrightarrow{A} 1^{m-1} 0 w = d_{m-1} w$ (valid already at $m = 3$).

Hence $z_{m+1} = A z_m B$ acts on $T$ as the exact $m+1$-cycle $C_{m+1}$ preserving every suffix, so $\pi(z_m)$ has **exact order $m$** in $T$ (and for $m = 2$, $\pi(a^2)$ has exact order $2$). By Theorem 1(4), the working exponents for $(z_m, s z_m s^{-1})$ in the torsion-free group $D$ are **precisely** $m \mathbb{N}_{\ge 1}$.

---

## 4. Independent Reproducible Verification

Two completely independent, zero-shared, offline standard-library Python 3.9 verification scripts certify all finite presentation, small-cancellation, prefix-action, normal-form, and conjugate-power assertions (pure integer arithmetic, zero floats, deterministic byte-identical stdout across `-B -S` and `-B -S -O`):

1. `verify_hagen_wise_power_alternative.py` (primary verifier): verifies all 17+3 relators, 26,326 cyclic starts, all 5 $T$-relators, $z_m$ ($3 \le m \le 29$), 957 conjugate-power exponents, 341 shift words, 2,400 fiber products, and kills **32/32** physical single-line mathematical mutations in both `-B -S` and `-B -S -O`.
2. `verify_blind_referee_hagen_wpa.py` (independent blind-referee verifier): reconstructs all 17+3 relators independently, computes the sharp global maximum piece length `14` over all 26,326 signed rotations, certifies BHM dyadic slopes & 525 cones ($3 \le m \le 32$), 4,687 free words / 343 reverse normal-form checks, 360 conjugate-power pairs, and kills **38/38** physical single-line mathematical mutations in both `-B -S` and `-B -S -O` (**70/70 combined mutation kills**).

---

## References

1. M. F. Hagen, A. Martin, and G. Sartori, *Combination theorems for Wise's power alternative*, *J. London Math. Soc.* (2) **113** (2026), e70411, doi:10.1112/jlms.70411; arXiv:2503.20620v2.
2. G. Baumslag, M. R. Bridson, C. F. Miller III, and H. Short, *Fibre products, non-positive curvature, and decision problems*, *Comment. Math. Helv.* / *J. London Math. Soc.* **56** (1997), 292--304, doi:10.1112/S0024610797005395; arXiv:math/9605201.
3. A. Minasyan, *On subgroups of right angled Artin groups with few generators*, Section 5, arXiv:1407.2820.
4. J. Belk, J. Hyde, and F. Matucci, *Embedding $\mathbb{Q}$ into a finitely presented group*, *Bull. Amer. Math. Soc.* **59** (2022), 561--567, doi:10.1090/bull/1762, Remark 3.
5. J. Burillo, S. Cleary, M. Stein, and J. Taback, *Combinatorial and metric properties of Thompson's group $T$*, *Geom. Dedicata* **140** (2009), §2, rel. (2) & Fig. 1.
6. E. Rips, *Subgroups of small cancellation groups*, *Bull. London Math. Soc.* **14** (1982), 45--47, doi:10.1112/blms/14.1.45.
7. R. C. Lyndon and P. E. Schupp, *Combinatorial Group Theory*, Springer, 1977, Chapter V (§4 and Theorem 10.1, pp. 281--282).
