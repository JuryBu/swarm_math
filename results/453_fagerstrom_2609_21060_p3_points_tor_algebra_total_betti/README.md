# When Do Total Betti Numbers Determine the Tor Algebra of a Set of Points in $\mathbb{P}^3$? (Fagerstrom `arXiv:2609.21060v1`, Question 5.3)

## Target Problem & Exact Scope

**Kara Fagerstrom (`arXiv:2609.21060v1`, Section 5, Question 5.3, p. 14)**:

*Are the Tor algebra classes for coordinate rings of points in $\mathbb{P}^3$ with general Hilbert function determined by their total Betti numbers?*

*(Exact scope & boundary: Under the standing assumptions of `arXiv:2609.21060v1`—an algebraically closed field $k$ of characteristic zero, a finite nonempty reduced set $X \subset \mathbb{P}^3$ with general Hilbert function $H_{S/I(X)}(t) = \min(s, \binom{t+3}{3})$ (Definition 5.1, p. 13), the fixed ambient ring $S = k[w, x, y, z]$, and homological-degree-only Tor algebra classification—we give a **complete classification** resolving Question 5.3 in full: (1) for **variable** cardinality $s$ (Question 5.3 as stated, which does not supply $s$), the answer is **negative**, with **unique** ambiguous nondegenerate total Betti format $b = (1, 6, 9, 4)$ realized over $\mathbb{Q}$ by explicit $8$-point (`H(1,0)`) and $14$-point (`H(0,0)`) lattice configurations; (2) for **fixed** cardinality $s$ (and hence also for any fixed graded Betti table), the answer is **affirmative** without any generic-position assumption beyond the general Hilbert function. Note that the bare negative answer for variable $s$ already follows by combining Fagerstrom's general-point theorem `[1]` with the generic Betti numbers of Ballico–Geramita `[2]`; our independent contributions are the explicit rational lifting witnesses requiring no generic-resolution assumption, the orbit-by-orbit multiplicative `Tor^P(A,k)` classification across all Artinian reductions of length $5 \le s \le 8$ (distinguished from Backelin–Fröberg's `Tor^A(k,k)` Poincaré series table `[7]`), and the proof of fixed-$s$ uniqueness and uniqueness of the cross-cardinality ambiguity `(1,6,9,4)` at `8` vs `14`.)*

## Abstract

For reduced points in projective three-space with general Hilbert function, total Betti numbers need not determine the multiplicative class of Tor. Eight and fourteen rational lattice points give the same total format `(1,6,9,4)` and different product ranks. Conversely, fixing the number of points restores uniqueness. Among nondegenerate configurations, `(1,6,9,4)` is the only ambiguous format, and `8` versus `14` is the only pair of cardinalities exhibiting ambiguity. In particular the entire *graded* Betti table always suffices. The proof uses Artinian reduction, the classification of pencils and nets of plane conics, and small rational Koszul complexes.

## 1. Statements and Conventions

Let $k$ be algebraically closed of characteristic zero, $S = k[w,x,y,z]$, and $X$ a finite nonempty set of distinct points of $\mathbb{P}^3$. Assume throughout that the Hilbert function of its coordinate ring $S/I(X)$ is $\min(s, \binom{t+3}{3})$ in each degree $t \ge 0$, where $s = |X|$ (Definition 5.1 of `[1]`). This is not an assumption that $X$ lies in any smaller unspecified generic open set. We consider the Tor algebra $\operatorname{Tor}^S(S/I(X), k)$ of $S/I(X)$ over the fixed ambient ring $S$ with residue field $k$. Its degree refers to homological degree unless called internal. Write $b = (1, l, m, n)$ for its total Betti numbers. The classification used below ignores internal degree, as in `[1]`. With $H$ its Koszul homology algebra, write $p = \dim(H_1 \cdot H_1)$, $q = \dim(H_1 \cdot H_2)$, and $r$ for the rank of the map $H_2 \to \operatorname{Hom}_k(H_1, H_3)$ induced by multiplication.

**Theorem.** For fixed $s \ge 1$, the total Betti format $b$ determines the multiplicative class of $H$. For variable $s \ge 4$ (nondegenerate configurations) there is precisely one ambiguous format:

- $b = (1, 6, 9, 4)$ gives class `H(1,0)` for $s = 8$ points and class `H(0,0)` for $s = 14$ points.
- Both possibilities occur for sets defined over $\mathbb{Q}$. No other cardinality yields this format.

Consequently Question 5.3 of `[1]`, which does not supply $s$ as part of its input, has a negative answer. Requiring the examples to have the *same* $s$, or even the same graded Betti table, would instead ask for an impossibility: a graded Betti table recovers the Hilbert series by its alternating numerator, hence recovers $s$.

For small cardinalities $1 \le s \le 4$ with general Hilbert function, the points are projectively independent and there is a unique configuration up to $\operatorname{PGL}_4(k)$ for each $s$. Computed over the fixed four-variable ambient ring $S = k[w,x,y,z]$ (noting that for $s \le 3$ the defining ideal $I(X)$ contains linear forms, so the ambient Tor algebra carries exterior factors from those linear relations rather than representing a minimal-presentation codepth-3 ring in the sense of `[1, §2.1]`):

| $s$ | Total format $b = (1,l,m,n)$ | $(p, q, r)$ | Ambient Tor algebra structure over $S$ |
|---|---|---|---|
| $1$ | $(1, 3, 3, 1)$ | $(3, 1, 3)$ | Exterior algebra on $3$ generators |
| $2$ | $(1, 3, 3, 1)$ | $(3, 1, 3)$ | Exterior algebra on $3$ generators |
| $3$ | $(1, 4, 5, 2)$ | $(3, 2, 2)$ | $\operatorname{Tor}^{k[x,y]}(k[x,y]/(x,y)^2, k) \otimes_k \Lambda(e)$ |
| $4$ | $(1, 6, 8, 3)$ | $(0, 0, 0)$ | Class `H(0,0)` (codepth $3$, $A \cong P/\mathfrak{m}^2$) |

In particular, $s = 1$ and $s = 2$ share the same total format `(1,3,3,1)` and the *same* multiplicative class, so no ambiguity arises for $s \le 4$ either.

The bare negative answer without fixed $s$ already follows by combining the general-point theorem of `[1]` with the generic Betti numbers `[2]`: at $8$ and $14$ the total formats coincide. At $14$ the Hilbert numerator is $1 - 6t^3 + 3t^4 + 6t^5 - 4t^6$ and the minimal resolution conjecture in $\mathbb{P}^3$ gives the natural table. We do not attribute those generic theorems or the classification of quadratic spaces to this note; the explicit witnesses below require no generic-resolution assumption.

## 2. Explicit Rational Witnesses

For a finite order ideal (lower set) $D \subset \mathbb{Z}_{\ge 0}^3$, set $X(D) = \{[1 : a : b : c] \in \mathbb{P}^3 : (a,b,c) \in D\}$. Write $M_j$ for all triples of sum at most $j$, and define:

```
D8  = M2 \ {(2,0,0), (0,2,0)},
D14 = M2 union {(2,1,0), (0,2,1), (1,0,2), (1,1,1)}.
```

Their Artinian reductions modulo $w$ are $P/J$ with $P = k[x,y,z]$ and:

```
J8  = (x^2, y^2, z^3, y*z^2, x*z^2, x*y*z),
J14 = (z^3, y*z^2, y^3, x*y^2, x^2*z, x^3).
```

This is an explicit instance of classical monomial lifting / distraction (see e.g. Migliore–Nagel `[9]` and Bigatti–Conca–Robbiano `[10]`, which we cite rather than claim as new). Concretely, replace each minimal border monomial $X^u$ of $D$ by the homogeneous Newton polynomial
$$N_u = \prod_{i=1}^3 \prod_{0 \le j < u_i} (X_i - j w), \qquad (X_1, X_2, X_3) = (x, y, z).$$
Every minimal border equation $N_u$ vanishes at every point of $X(D)$ since any $(a,b,c) \in D$ has at least one coordinate $a_i < u_i$. The quotient of $S$ by the ideal generated by these border equations is spanned over $k[w]$ by $\{N_a : a \in D\}$ via the identity $X_i N_a = N_{a+e_i} + a_i w N_a$ by induction, and any $N_v$ with $v \notin D$ is divisible by a minimal border equation. Evaluating $\{N_a : a \in D\}$ at $(w, aw, bw, cw)$ in an inclusion-compatible order produces a triangular matrix over $k[w]$ with nonzero diagonal entries $w^{|a|} \prod_{i=1}^3 a_i!$. Hence the spanning set is $k[w]$-linearly independent, so the border ideal equals the saturated vanishing ideal $I(X(D))$ with no embedded component or component at $w = 0$. This proves reducedness, regularity of $w$, and the stated monomial Artinian reduction $S/(I(X(D)), w) \cong P/J$. In particular the Hilbert functions are `(1, 4, 8, 8, ...)` and `(1, 4, 10, 14, 14, ...)`.

Artinian reduction by the regular linear form $w$ preserves the full Tor algebra structure, not only its dimensions: the Koszul complex on $w$ is quasi-isomorphic as a DG algebra to its degree-$0$ quotient, and tensoring with the bounded free Koszul complex on $x, y, z$ induces a multiplicative quasi-isomorphism $\operatorname{Tor}^S(S/I(X), k) \cong \operatorname{Tor}^P(P/J, k)$. In either monomial quotient the socle basis consists of its four highest-degree corners, so $H_3$ is that socle shifted by internal degree $3$; the first shifts are the minimal border degrees, and the Hilbert numerator then forces the middle shifts. Writing `j:a` for multiplicity `a` in internal degree `j`:

| $s$ | First shifts ($H_1$) | Second shifts ($H_2$) | Third shifts ($H_3$) | $(p, q, r)$ | Class |
|---|---|---|---|---|---|
| $8$ | `2:2, 3:4` | `4:9` | `5:4` | `(1, 0, 0)` | `H(1,0)` |
| $14$ | `3:6` | `4:3, 5:6` | `6:4` | `(0, 0, 0)` | `H(0,0)` |

At $s = 8$, the Koszul cycles $x e_x$ and $y e_y$ multiply to $xy\, e_x \wedge e_y$. In the coefficient of $e_x \wedge e_y$, any boundary in internal degree $4$ lies in $z \cdot (P/J_8)_1$, which does not contain $xy$ in the monomial quotient. Thus the two cycles have nonzero product in $H_2$, and degree considerations forbid all other positive products (including all of $H_1 \cdot H_2$), yielding $(p, q, r) = (1, 0, 0)$ and class `H(1,0)`. At $s = 14$, the internal degree shifts forbid all positive products, yielding $(p, q, r) = (0, 0, 0)$ and class `H(0,0)` by the codepth-3 classification `[3, 4, 8]`.

## 3. The Vanishing Range

Choose a hyperplane missing $X$; after changing coordinates call its equation $w$. It is regular on $S/I(X)$ because $I(X)$ is an intersection of homogeneous point primes. For $s \ge 4$, the Artinian reduction $A = S/(I(X), w)$ is a quotient of $P = k[x,y,z]$ with no linear relation. Let $d$ be the least degree where $H_{S/I(X)}$ reaches $s$. The Hilbert function of $A$ is the first difference of that of $X$: it agrees with $P$ in degrees $< d$ and vanishes above degree $d$. Put $u = \dim A_d = s - \binom{d+2}{3}$.

For $i \ge 1$, all internal degrees of $\operatorname{Tor}_i^P(A, k)$ lie in $[d+i-1, d+i]$: the lower bound follows from initial degree $\ge d$ and minimality of the resolution, and the upper bound from the degree $\le d$ coefficients in homological degree $i$ of the Koszul complex.

- If $d \ge 3$, then any product of two positive homological classes has internal degree $\ge (d+i-1) + (d+j-1) = 2d+i+j-2 > d+i+j$, so all positive products vanish (`H(0,0)`).
- At $s = 10$, $A = P/(x,y,z)^3$ has initial degree $3$ and top degree $2$, so all positive products vanish (`H(0,0)`), with type $n = 6$.
- At $s = 9$, $A$ has a single quadratic relation $f$: the square of its Koszul class in odd homological degree $1$ is zero, and a single nonzero quadric has no linear syzygy in $P$, excluding the only possible products in internal degrees $4$ and $5$; thus class `H(0,0)`, with type $n \ge 5$.
- At $s = 4$, $A = P/(x,y,z)^2$ has top degree $1$, so all positive products vanish (`H(0,0)`).

Moreover, for $d \ge 3$ we have $l \ge \binom{d+2}{2} - u$ (counting relations first appearing in degree $d$) and $n \ge u$ (since $A_d$ lies in the socle), hence
$$l + n \ge \binom{d+2}{2}.$$

## 4. The Four Exceptional Sizes ($5 \le s \le 8$)

For $5 \le s \le 8$, $A = P/(L, (x,y,z)^3)$ where $L \subset P_2$ is a $(10 - s)$-dimensional subspace of ternary quadrics. Its degree-$2$ annihilator in the dual space has dimension $s - 4$. Thus at $s = 5$ and $s = 6$ we classify the dual space (a single quadratic form or a pencil), at $s = 7$ the net $L$, and at $s = 8$ the pencil $L$. We use the standard differential pairing on $P_2$: on a monomial $x^{a_1}y^{a_2}z^{a_3}$ the diagonal pairing weight is $a_1! a_2! a_3!$. Because every reduced point configuration with general Hilbert function reduces to one of these Artinian algebras, classifying *all* such Artinian reductions suffices for uniqueness with no lifting or smoothing assumption needed.

**Comparison with Backelin–Fröberg `[7]`**: Backelin and Fröberg (`[7, Theorem 1 and Table I, p. 498]`) studied precisely these short Artinian quotients of $k[x,y,z]$ by quadratic ideals plus $\mathfrak{m}^3$, computing the residue-field Poincaré series $\sum_i \dim_k \operatorname{Tor}_i^A(k, k) t^i$ (for instance, their entries `2a` and `2b` correspond to pencils of two quadrics without or with a common linear factor, matching our two Betti formats at $s = 8$, with `2a` truncated yielding denominator $1 - 6t^2 - 8t^3 - 3t^4$ for numerator $(1+t)^3$). However, `[7]` records the vector-space dimensions of $\operatorname{Tor}^A(k, k)$ rather than the multiplicative algebra structure of $\operatorname{Tor}^P(A, k)$. In general the Poincaré series alone cannot separate all multiplicative classes of $\operatorname{Tor}^P(A, k)$ at a given Betti format: for example, standard rational-Poincaré-series formulas do not distinguish class `B` ($r = 2$) from class `H(1,1)` ($r = 1$) at the same format, whereas the direct Koszul multiplication rank $r$ computed below separates them cleanly and yields both fixed-$s$ uniqueness and the cross-$s$ uniqueness theorem.

Here is the resulting summary grouped by $(l, n)$ (with $m = l + n - 1$):

| $s$ | Possible $(l, n)$: multiplicative class |
|---|---|
| $4$ | `(6,3): H(0,0)` |
| $5$ | `(6,3): H(0,0)`; `(5,2): B`; `(5,1): G(5)` |
| $6$ | `(4,2): H(3,2)`; `(5,2): B`; `(6,3): H(0,0)` |
| $7$ | `(4,3): T`; `(5,3): H(2,1)`; `(6,3), (7,4): H(0,0)` |
| $8$ | `(6,4): H(1,0)`; `(7,4): H(0,0)` |

For full reproducibility we list all $33$ discrete orbits. Write `A` for `(0,0,0)` (`H(0,0)`), `B` for `(1,1,2)` (`B`), `C` for `(3,2,2)` (`H(3,2)`), `D` for `(2,1,1)` (`H(2,1)`), `E` for `(1,0,0)` (`H(1,0)`), `G` for `(0,1,5)` (`G(5)`), and `T` for `(3,0,0)` (`T`). At $s = 5$, dual quadrics of ranks $1, 2, 3$ (`xx`, `xx+yy`, `xx+yy+zz`) give `6,3 A`, `5,2 B`, `5,1 G`.

| Pencil generators | $s = 6$ (dual) | $s = 8$ (direct) |
|---|---|---|
| `xx-zz, yy-zz` | `4,2 C` | `6,4 E` |
| `yz, xx-zz` | `4,2 C` | `6,4 E` |
| `xy, zz` | `5,2 B` | `6,4 E` |
| `xy, xz-yy` | `4,2 C` | `6,4 E` |
| `xx, xz-yy` | `5,2 B` | `6,4 E` |
| `xy, xz` | `4,2 C` | `7,4 A` |
| `xx, xy` | `6,3 A` | `7,4 A` |
| `xx, yy` | `6,3 A` | `6,4 E` |

| Net generators at $s = 7$ | `(l, n)` and code |
|---|---|
| `xy, xx+yz, yy+xz` | `4,3 T` |
| `zz, xx-yz, yy-xz` | `4,3 T` |
| `xx+yz, xy, xz` | `5,3 D` |
| `xx+yz, xy, zz` | `4,3 T` |
| `xx+yz, yy, zz` | `4,3 T` |
| `xy, yz, xz` | `6,3 A` |
| `xx, yz+zz, xy` | `5,3 D` |
| `xz, xx+zz, yz` | `5,3 D` |
| `xx, yy, zz` | `4,3 T` |
| `xy, xz, zz` | `6,3 A` |
| `yy, zz, xy` | `5,3 D` |
| `xx+yz, xy, yy` | `6,3 A` |
| `xx, yy, xy` | `6,3 A` |
| `xx, xy, xz` | `7,4 A` |

Exhaustion of all orbits except one one-parameter net family is the pencil and net classification of Abdallah, Emsalem, and Iarrobino `[5, Tables 1 and 2, §3.1]` (where `xx, yy, (x+y)^2` has the same linear span as `xx, yy, xy`). Every row above is computed over $\mathbb{Q}$ by exact sparse linear algebra on the Koszul complex (chain dimension at most $24$), so all ranks are invariant under field extension to $k$. The only possible class ambiguity among the rank codes `(p,q,r)` is `T` versus `H(3,0)`; in every row with code `(3,0,0)` we have $(l, n) = (4, 3)$, i.e., a height-three almost complete intersection of odd type $3$, which forces class `T` by `[6; 1, Lemma 2.2]`.

**Uniform proof for the one-parameter net family**: Consider the continuous family in `[5, Table 1]` spanned by
$$x^2 + a y z, \qquad y^2 + a x z, \qquad z^2 + a x y.$$
Let $\omega$ be a primitive cube root of unity. In `[5, Table 1]`, the truly open parameter family excludes the seven values
$$a \in \{-1, -\omega, -\omega^2, 0, 2, 2\omega, 2\omega^2\}:$$
- At $a^3 = -1$ ($a \in \{-1, -\omega, -\omega^2\}$), the net acquires projective base points and belongs to the isolated orbit `6a` (row `xy, yz, xz`, giving `6,3 A`);
- At $a \in \{0, 2, 2\omega, 2\omega^2\}$, the net falls into the isolated orbit `6d` (row `xx, yy, zz`, giving `4,3 T`), still a complete intersection of three quadrics.

For **every** $a \in k$ with $a^3 \ne -1$ (covering both the open family and the four `6d` values simultaneously), the three quadrics have no common projective zero: if one coordinate vanishes then all three vanish, while multiplying the three equations at a point with no zero coordinate forces $a^3 = -1$. Thus they form a regular sequence in $P$. The resulting complete intersection has Hilbert series $(1+t)^3 = 1 + 3t + 3t^2 + t^3$ and socle purely in degree $3$. Truncating by $\mathfrak{m}^3$ adds exactly one minimal degree-$3$ generator (hence $l = 4$) and creates no degree-$1$ socle (degree-$1$ products into degree $2$ are unchanged), leaving the entire $3$-dimensional degree-$2$ component as socle (hence $n = 3$). By `[6; 1, Lemma 2.2]`, every member with $a^3 \ne -1$ has $(l, n) = (4, 3)$ and class `T`. This completes the proof of fixed-cardinality uniqueness.

## 5. Why `(1,6,9,4)` at `8` vs `14` Is the Only Ambiguity

The tables of Section 4 contain no conflict among $4 \le s \le 8$ (neither within fixed $s$ nor across $s \in \{4,5,6,7,8\}$). Sizes $s = 9$ and $s = 10$ have class `H(0,0)` and types $n \ge 5$ and $n = 6$ respectively, exceeding every nonzero-product type in the small table (which all have $n \le 4$); all larger sizes ($d \ge 3$) also have class `H(0,0)` by Section 3.

Therefore any ambiguous format for $s \ge 4$ must pair a nonzero-product row from $5 \le s \le 8$ with a size having $d \ge 3$. Every nonzero-product row in Section 4 satisfies $l + n < 10$ **except** $(l, n) = (6, 4)$ at $s = 8$. By the Section 3 inequality $l + n \ge \binom{d+2}{2}$, the format $(6, 4)$ with $l + n = 10$ forces $d = 3$, hence $\binom{d+2}{2} = 10$ and $l \ge 10 - u, n \ge u$ force equality $u = n = 4$, giving $s = \binom{5}{3} + u = 14$. Section 2 realizes both sides over $\mathbb{Q}$. This proves the theorem. $\square$

## Independent Zero-Float Verification

`verify_fagerstrom_2609_21060_tor_betti.py` constructs the explicit rational point sets $D_8$ and $D_{14}$, verifies order-ideal closure, point-evaluation ranks, Artinian monomial reduction, vanishing of all Newton border equations, full exact-rational Koszul differentials ($d^2 = 0$), Koszul multiplication tables (`(1,0,0)` vs `(0,0,0)`), independent Taylor-resolution minimal cancellation and multigraded strand exactness, all $33$ discrete quadratic normal forms across $s = 5, 6, 7, 8$ (both direct and factorial-weighted dual), and kills **32 physical source-level semantic mutations** in fresh `-B -S` and `-B -S -O` subprocesses.

```sh
python -B -S verify_fagerstrom_2609_21060_tor_betti.py
python -B -S -O verify_fagerstrom_2609_21060_tor_betti.py
```

## References

1. Kara Fagerstrom, *Classification of Tor algebras for rings from general points by Waring Rank*, arXiv:2609.21060v1 [math.AC], 17 September 2026, 15 pp. (Question 5.3 on p. 14; Definition 5.1 on p. 13; Lemma 2.2 on p. 4). https://arxiv.org/abs/2609.21060
2. Edoardo Ballico and Anthony V. Geramita, *The minimal free resolution of the ideal of $s$ general points in $\mathbb{P}^3$*, in *Proceedings of the 1984 Vancouver Conference in Algebraic Geometry*, CMS Conference Proceedings **6** (1986), 1–10.
3. Luchezar L. Avramov, Andrew R. Kustin, and Matthew Miller, *Poincaré series of modules over local rings of small embedding codepth or small linking number*, Journal of Algebra **118** (1988), no. 1, 162–204. https://doi.org/10.1016/0021-8693(88)90056-7
4. Lars Winther Christensen and Oana Veliche, *Local rings of embedding codepth 3: A classification algorithm*, Journal of Software for Algebra and Geometry **6** (2014), no. 1, 1–8. https://doi.org/10.2140/jsag.2014.6.1
5. Nancy Abdallah, Jacques Emsalem, and Anthony Iarrobino, *Nets of conics and associated Artinian algebras of length 7*, European Journal of Mathematics **9** (2023), no. 2, article 22; arXiv:2110.04436v3. https://doi.org/10.1007/s40879-023-00600-9
6. Luchezar L. Avramov, *Poincaré series of almost complete intersections of embedding dimension three*, Pliska Studia Mathematica Bulgarica **2** (1981), 167–172.
7. Jörgen Backelin and Ralf Fröberg, *Poincaré series of short Artinian rings*, Journal of Algebra **96** (1985), no. 2, 495–498 (Theorem 1 and Table I, p. 498). https://doi.org/10.1016/0021-8693(85)90023-7
8. Jerzy Weyman, *On the structure of free resolutions of length 3*, Journal of Algebra **126** (1989), no. 1, 1–33. https://doi.org/10.1016/0021-8693(89)90318-9
9. Juan C. Migliore and Uwe Nagel, *Lifting monomial ideals*, Communications in Algebra **28** (2000), no. 12, 5679–5701; arXiv:math/9907045. https://arxiv.org/abs/math/9907045
10. Anna M. Bigatti, Aldo Conca, and Lorenzo Robbiano, *Generic initial ideals and distractions*, Communications in Algebra **33** (2005), no. 6, 1709–1732; arXiv:math/0308004. https://arxiv.org/abs/math/0308004
