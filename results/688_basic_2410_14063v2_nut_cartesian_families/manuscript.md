# Complete Classification of Three Cartesian Families of Regular Nut Graphs

**Result.** All three assertions of Bašić--Damnjanović--Fowler [1, Conjecture 5.2] hold. More precisely, for every positive integer $t \ge 1$, the exact necessary and sufficient condition for each Cartesian product to be a nut graph is given by the following table:

| Product | Degree | Original Conjecture 5.2 [1] (sufficient) | Exact necessary & sufficient condition (proved here) | Possible nonzero cancelling pairs $(\lambda_{\mathcal D}, \mu_F)$ |
|---|---|---|---|---|
| $\mathcal D(4t+6,t)\square F_5$ | $4t+5$ | all $t \ge 1$ | always (all $t \ge 1$) | none |
| $\mathcal D(4t+6,t)\square F_3$ | $4t+3$ | $t \not\equiv 0 \pmod 3$ | $t \not\equiv 0 \pmod 3$ | only $(-3, 3)$ (occurs iff $3 \mid t$) |
| $\mathcal D(4t+10,t)\square F_3$ | $4t+3$ | $t \equiv 0 \pmod 3$ | $t \not\equiv 5 \pmod 6$ | only $(-3, 3)$ (occurs iff $t \equiv 5 \pmod 6$) |

**Attribution and scope.** Three pieces of prior context from [1, 2] are fixed upfront and not claimed as new:
1. Damnjanović [2, Theorem 4] (restated as [1, Theorem 5.1]) already proved that $\mathcal D(n,t)$ is a $4t$-regular nut graph for every $t \ge 1$ and $n \ge 4t+6$ with $n \equiv 2 \pmod 4$.
2. Bašić, Damnjanović, and Fowler [1, Theorem 1.2] already established non-constructively that infinitely many $d$-regular nut graphs exist for every $d \ge 3$, and remarked on p. 13 that $\mathcal D(4t+6,t)$ has eigenvalue $-3$ whenever $t \equiv 0 \pmod 3$ (the converse obstruction for the second family).
3. In [1, Section 5], Conjecture 5.2 was verified numerically only for product degrees below $1000$.

**New contribution.** Assuming only Damnjanović's circulant nut theorem [2, Theorem 4] and the standard Frobenius cycle-type theorem, this note gives a self-contained spectral and algebraic classification of all three product families for all $t \ge 1$. In particular, this proves all three assertions of Conjecture 5.2 (furnishing a fully constructive proof of odd-degree existence in [1, Theorem 1.2]) and determines the complete failure residue class $t \equiv 5 \pmod 6$ for the third family (whose first failure outside the original conjecture occurs at $t = 5$, order $n = 30$).

## 1. Source, Graph Data, and Spectral Criterion

The published journal record is N. Bašić, I. Damnjanović, and P. W. Fowler, *Ars Math. Contemp.* **26** (2026), no. 4, #P4.10 (pp. 1--15), published online 16 October 2026, DOI `10.26493/1855-3974.3641.49c` (`arXiv:2410.14063v2`). Conjecture 5.2 appears on printed p. 13. The Cartesian nut criterion is [1, Proposition 2.3] (while [1, Lemma 2.2] states the spectral sum rule): for two nut graphs $G$ and $H$, $G \square H$ is a nut graph if and only if $G$ and $H$ share no pair of nonzero opposite eigenvalues $\lambda + \mu = 0$ ($\lambda \ne 0, \mu \ne 0$).

Write $n = 2m$ with $m = 2t + c$, where $c \in \{3, 5\}$ (so $n = 4t + 6$ for $c = 3$ and $n = 4t + 10$ for $c = 5$). The undirected circulant graph $\mathcal D(n,t)$ on $\mathbb Z_n$ has symmetric connection set $S^+ \cup (-S^+)$, where the **positive distance set** is
\[
S^+ = \{1, \dots, t-1\} \cup \{(n+2)/4, (n+6)/4\} \cup \{m-t+1, \dots, m-1\}.
\]
Since $(n+2)/4 = t + (c+1)/2$ and $(n+6)/4 = t + (c+3)/2$ lie strictly between $t-1$ and $t+c+1 = m-t+1$, all $2t$ elements of $S^+$ lie in $\{1, \dots, m-1\}$, giving degree $4t$ with no loops or collisions modulo $2m$.

For the two small regular nut graphs $F_3$ (the 12-vertex cubic Frucht graph) and $F_5$ (the 10-vertex 5-regular nut graph), the following adjacency lists give only the larger neighbors of each vertex in order $0, 1, \dots$; the second list specifies the simple **complement** $\overline{F_5}$:

```text
F3:    1,6,7 | 2,7 | 3,8 | 4,9 | 5,9 | 6,10 | 10 | 11 | 9,11 | - | 11 | -
co-F5: 6,7,8,9 | 6,7,8,9 | 5,7,8,9 | 4,5,6,9 | 5,6,8 | 7 | - | - | - | -
```

*Source-file note for reproducibility.* In `arXiv:2410.14063v2` (`main.tex`, line 693), an uncompiled `%`-comment lists a `graph6` string `K}GOOSE@?A_F` whose decoded graph has four triangles ($x^9$-coefficient $-8$) and is not isomorphic to the Frucht graph $F_3$ defined by the text, rendered Figure 2(a), and the first TikZ edge list (which has three triangles and $x^9$-coefficient $-6$). We follow the published PDF, text, and visible TikZ edge definitions. The second TikZ picture renders $\overline{F_5}$, and the accompanying `graph6` comment for $F_5$ matches $F_5$ itself under the same vertex ordering.

Put $q_4(x) = x^4 + x^3 - 6x^2 - 5x + 4$ and $q_5(x) = x^5 + 3x^4 - 6x^3 - 21x^2 - x + 16$. Exact integer determinant expansion confirms the characteristic polynomials
\[
\chi(F_3, x) = x(x-3)(x-2)(x+1)(x+2)(x^3+x^2-2x-1)\, q_4(x),
\]
\[
\chi(F_5, x) = x(x-5)(x+1)(x^2+x-1)\, q_5(x),
\]
and verifies that every principal cofactor of the adjacency matrices $A(F_3)$ and $A(F_5)$ is nonzero:
- $A(F_3)$ diagonal cofactors: $(8, 2, 2, 2, 2, 2, 8, 2, 8, 8, 2, 2)$; primitive kernel vector $(2,-1,-1,-1,-1,-1,2,-1,2,2,-1,-1)$;
- $A(F_5)$ diagonal cofactors: $(-2, -2, -32, -2, -2, -2, -32, -2, -2, -2)$; primitive kernel vector $(-1,-1,4,-1,-1,-1,4,-1,-1,-1)$.

Because $0$ is a simple eigenvalue with a full-support eigenvector for both factors, the tensor eigenbasis gives all eigenvalues $\lambda + \mu$ of $\mathcal D(n,t) \square F_h$, and the $(0,0)$-pair already spans a full-support nullvector. Hence $\mathcal D(n,t) \square F_h$ is a nut graph if and only if $-\lambda \ne \mu$ for every nonzero eigenvalue $\lambda$ of $\mathcal D(n,t)$ and every nonzero eigenvalue $\mu$ of $F_h$.

## 2. Galois Exclusion of the High-Degree Factors

Every eigenvalue of a circulant graph $\mathcal D(n,t)$ is an integer Laurent polynomial in an $n$-th root of unity, hence belongs to the cyclotomic field $\mathbb Q(\zeta_n)$, which is a finite abelian Galois extension of $\mathbb Q$. Neither $q_4$ nor $q_5$ can have **even one** root in any abelian extension of $\mathbb Q$.

| Factor | Discriminant $\operatorname{disc}(q)$ | Prime: irreducible reduction | Prime: other squarefree factorization |
|---|---:|---|---|
| $q_4$ | $22545 = 3 \cdot 5 \cdot 1503$ | $p = 7$: $x^4 + x^3 + x^2 + 2x + 4$ | $p = 2$: $x(x^3 + x^2 + 1)$ |
| $q_5$ | $2812912 = 2^4 \cdot 175807$ | $p = 3$: $x^5 - x + 1$ | $p = 5$: $(x^2 + 2)(x^3 - 2x^2 + 2x - 2)$ |

Each displayed modular factor is irreducible over $\mathbb F_p$ (verified exhaustively against all monic divisors of degree at most half its degree). Since $q_4$ and $q_5$ are monic in $\mathbb Z[x]$ with an irreducible reduction, both are irreducible over $\mathbb Q$. None of the four primes divides the corresponding discriminant ($\operatorname{disc}(q_4) \bmod 7 = 5$, $\bmod 2 = 1$; $\operatorname{disc}(q_5) \bmod 3 = 1$, $\bmod 5 = 2$). By the Frobenius density / cycle-type theorem, $\operatorname{Gal}(q_4/\mathbb Q) \le S_4$ contains both a $4$-cycle and a $3$-cycle (order $3$), while $\operatorname{Gal}(q_5/\mathbb Q) \le S_5$ contains both a $5$-cycle and a permutation of cycle type $(2,3)$ (order $6$).

In $S_r$, the centralizer of an $r$-cycle is the cyclic subgroup of order $r$ that it generates. An abelian subgroup containing an $r$-cycle therefore has order $r$, contradicting the presence of an element of order $3 \nmid 4$ (for $q_4$) or order $6 \nmid 5$ (for $q_5$). Hence both splitting fields are nonabelian over $\mathbb Q$. If any root $\alpha$ of $q_4$ or $q_5$ belonged to an abelian extension $K/\mathbb Q$, then by normality $K$ would contain all conjugates of $\alpha$, hence the entire splitting field, making a nonabelian group a quotient of the abelian group $\operatorname{Gal}(K/\mathbb Q)$, a contradiction.

## 3. Complement Fourier Transform: Four Constant Symbols

For each $n$-th root of unity $z = \exp(2\pi i j / n)$ ($0 \le j < 2m$), the circulant eigenvalue is
\[
\lambda(z) = \sum_{s \in S^+} (z^s + z^{-s}).
\]
**Principal character $z = 1$.** Here $-\lambda(1) = -4t$. For $F_3$, every eigenvalue satisfies $|\mu| \le 3 < 4t$. For $F_5$, $|\mu| \le 5$, so only $t = 1$ ($-4t = -4$) lies in the spectral interval, and $\chi(F_5, -4) = 223344 \ne 0$. Thus $z = 1$ never yields a nonzero cancellation.

**Non-principal characters $z \ne 1$.** Set $e = z^m \in \{+1, -1\}$. Since $m = 2t + c$ is odd, $(ez)^m = 1$ and squaring is a bijection on the odd-order group $\mu_m$ of $m$-th roots of unity. Hence there is a unique pair $(e, u) \in \{+1, -1\} \times \mu_m$ such that $z = e u^2$ (with $(e, u) \ne (+1, 1)$), and conversely every such pair $(e, u)$ gives a valid non-principal $2m$-th root of unity $z$. Let $d = \operatorname{ord}(u) \mid m$ (so $d$ is odd), and denote $C_k = u^k + u^{-k}$ and $y = C_1$.

Because $\sum_{r=0}^{2m-1} z^r = 0$ for $z \ne 1$, the **negative** eigenvalue $-\lambda(z)$ equals the sum of $z^r$ over the omitted residues modulo $2m$: namely $0$, $m$, and $\pm(t + h)$ where $h \in \{0, 1\}$ for $c = 3$, and $h \in \{0, 1, 2, 5\}$ for $c = 5$. Using $2t = m - c$ and $u^m = 1$, each omitted pair contributes
\[
z^{t+h} + z^{-(t+h)} = e^{t+h}(u^{2t+2h} + u^{-(2t+2h)}) = e^{t+h}(u^{2h-c} + u^{c-2h}) = e^{t+h} C_{2h-c}.
\]
Adding the residue pair $1 + z^m = 1 + e$ yields four $t$-independent Laurent polynomials in $u$:

| Family parameter $c$ | $e = +1$ (valid for $u \ne 1$, i.e. $d > 1$) | $e = -1$ (valid for all $d \mid m$) |
|---|---|---|
| $c = 3$ ($n = 4t+6$) | $A(u) = 2 + C_3 + C_1$ | $(-1)^t B(u)$ |
| $c = 5$ ($n = 4t+10$) | $D(u) = 2 + 2C_5 + C_3 + C_1$ | $(-1)^{t+1} B(u)$ |

where $B(u) = C_3 - C_1$, and we write $M(u) = -B(u) = C_1 - C_3$. All dependence on $t$ has been eliminated from the exponents; $t$ enters only through the parity sign $(-1)^t$ and the divisibility condition $d \mid 2t + c$.

## 4. Characteristic-Two Cyclotomic Sieve and Exact Lifts

Because $C_3 = y^3 - 3y \equiv y^3 \pmod 2$, over $\mathbb F_2[u, u^{-1}]$ **all four symbols collapse to the single polynomial**:
\[
A(u) \equiv D(u) \equiv B(u) \equiv M(u) \equiv y^3 \pmod 2.
\]
Suppose $V(u)$ is a root of a nonzero integer polynomial $q(x) \in \mathbb Z[x]$ at a primitive odd $d$-th root of unity $u$. Clearing negative powers of $u$ gives $P(u) = u^k q(V(u)) \in \mathbb Z[u]$ with $P(u) = 0$. Since the $d$-th cyclotomic polynomial $\Phi_d(u) \in \mathbb Z[u]$ is monic and irreducible over $\mathbb Q$, polynomial division yields $\Phi_d \mid P$ in $\mathbb Z[u]$. Reducing modulo $2$ and stripping any factor of $u$ (valid because $\bar\Phi_d(0) = 1$) shows that $\bar\Phi_d(u) = \Phi_d(u) \bmod 2$ must divide the cleared mod-$2$ polynomial of $\bar q(y^3)$ in $\mathbb F_2[u]$.

Remaining non-Galois factors of $\chi(F_3, x)$ and $\chi(F_5, x)$ reduce modulo $2$ to just four polynomials $\bar q(X) \in \mathbb F_2[X]$. Bit $j$ in the hexadecimal mask below encodes the coefficient of $u^j$ after shifting the lowest nonzero power to $u^0$:

| Eigenvalue factor type | $\bar q(X)$ | Cleared mod-$2$ mask of $\bar q(y^3)$ | Degree | Surviving odd orders $d$ |
|---|---|---|---:|---|
| even integers ($\pm 2$) | $X$ | `0x55` | $6$ | $1$ |
| odd integers ($3, -1, 5$) | $X + 1$ | `0x5d` | $6$ | $3, 5$ |
| quadratic of $F_5$ ($x^2 + x - 1$) | $X^2 + X + 1$ | `0x13f9` | $12$ | none |
| cubic of $F_3$ ($x^3 + x^2 - 2x - 1$) | $X^3 + X^2 + 1$ | `0x58a8d` | $18$ | $9$ |

The maximum cleared degree is $18$, so every surviving odd order satisfies $\varphi(d) \le 18$. For every odd prime power $p^a$, $\varphi(p^a)^2 / p^a = p^{a-2}(p-1)^2 \ge 1$ (since $(p-1)^2 \ge p$ for all $p \ge 3$); multiplicativity gives $d \le \varphi(d)^2 \le 324$. Enumerating all odd integers $1 \le d \le 324$ with $\varphi(d) \le 18$ yields exactly twelve candidates, whose exact $\bar\Phi_d(u) \in \mathbb F_2[u]$ hexadecimal masks (computed recursively via $u^d + 1 = \prod_{h \mid d} \bar\Phi_h(u)$) are:

| $d$ | $1$ | $3$ | $5$ | $7$ | $9$ | $11$ | $13$ | $15$ | $17$ | $19$ | $21$ | $27$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\varphi(d)$ | $1$ | $2$ | $4$ | $6$ | $6$ | $10$ | $12$ | $8$ | $16$ | $18$ | $12$ | $18$ |
| $\bar\Phi_d$ (hex) | `3` | `7` | `1f` | `7f` | `49` | `7ff` | `1fff` | `1bb` | `1ffff` | `7ffff` | `1b5b` | `40201` |

Exact polynomial division in $\mathbb F_2[u]$ across all $12 \times 4 = 48$ pairs leaves precisely the four odd orders $d \in \{1, 3, 5, 9\}$ shown above.

We now lift each surviving order to characteristic zero:

- **$d = 1$ ($u = 1$):** Here $e = +1$ is the principal character $z = 1$, handled separately in Section 3 (the formal values $A(1) = 6$, $D(1) = 10$ do not occur as $-\lambda(1)$). For $e = -1$ ($z = -1$), $B(1) = M(1) = 0$, giving the known simple zero eigenvalue $\lambda(-1) = 0$ of $\mathcal D(n,t)$, not a nonzero cancellation.
- **$d = 3$ ($y = -1, C_3 = 2, C_5 = -1$):** $(A, D, B, M) = (3, 1, 3, -3)$. Neither $F_3$ nor $F_5$ has nonzero odd integer eigenvalues $\pm 1$ or $-3$, and $5$ does not occur. Only $\mu = 3$ of $F_3$ matches, exclusively via $A = 3$ or $B = 3$.
- **$d = 5$ ($y^2 + y - 1 = 0, C_3 = -1 - y, C_5 = 2$):** $(A, D, B, M) = (1, 5, -1 - 2y, 1 + 2y)$. Both $B$ and $M$ are irrational (hence cannot equal an odd integer), while the quadratic factor of $F_5$ was already eliminated for all $d$ modulo $2$. Although $D = 5$ matches the eigenvalue $5$ of $F_5$, the symbol $D$ occurs only for $c = 5$ ($\mathcal D(4t+10,t)$), which is paired **only with $F_3$** (never with $F_5$). Hence no cancellation occurs.
- **$d = 9$ ($C_3 = -1$, $H(y) = y^3 - 3y + 1 = 0$):** $H$ has no rational root, so it is irreducible over $\mathbb Q$. Since $C_5 = C_4 = y^4 - 4y^2 + 2 \equiv 2 - y - y^2 \pmod H$, we get $A = M = 1 + y$, $B = -1 - y$, and $D = 5 - y - 2y^2$. Substituting these into the cubic factor $x^3 + x^2 - 2x - 1$ of $F_3$ yields nonzero remainders modulo $H$:
  - at $A$ and $M$: $4y^2 + 6y - 2 \not\equiv 0 \pmod H$;
  - at $B$: $-2y^2 - 2y + 2 \not\equiv 0 \pmod H$;
  - at $D$: $-36y^2 - 12y + 104 \not\equiv 0 \pmod H$.
  Thus $d = 9$ produces no match.

## 5. Completion of the Exact Classification

Every possible nonzero cancellation therefore requires $d = 3$, $\mu = 3 \in \sigma(F_3)$, and either $V = A$ or $V = B$.

1. **$\mathcal D(4t+6,t) \square F_5$ ($c = 3$, paired with $F_5$):** Since $3 \notin \sigma(F_5)$, no nonzero cancellation ever occurs. The product is a $(4t+5)$-regular nut graph for **every** $t \ge 1$.
2. **$\mathcal D(4t+6,t) \square F_3$ ($c = 3$, paired with $F_3$):** Here $m = 2t + 3$, so $3 \mid m \iff 3 \mid t$. Whenever $3 \mid t$, choosing any primitive cube root $u \in \mu_m$ and $e = +1$ gives a valid non-principal character $z = u^2 \ne 1$ with $-\lambda(z) = A(u) = 3 \in \sigma(F_3)$, creating a nonzero $(-3, 3)$ cancellation. Conversely, when $3 \nmid t$, $3 \nmid m$, so $d = 3$ is impossible. Thus $\mathcal D(4t+6,t) \square F_3$ is a $(4t+3)$-regular nut graph **if and only if** $t \not\equiv 0 \pmod 3$.
3. **$\mathcal D(4t+10,t) \square F_3$ ($c = 5$, paired with $F_3$):** Here $m = 2t + 5$, and the $e = +1$ branch uses $D(u) = 1 \ne 3$, so only the $e = -1$ branch $(-1)^{t+1} B(u) = 3$ can cancel. This happens if and only if $3 \mid 2t + 5$ (i.e., $t \equiv 2 \pmod 3$) **and** $(-1)^{t+1} = +1$ (i.e., $t$ is odd), which is equivalent to $t \equiv 5 \pmod 6$. In that case, choosing any primitive cube root $u \in \mu_m$ and $e = -1$ yields a valid order-$6$ character $z = -u^2 \ne 1$ satisfying $z^{2m} = 1$ and $-\lambda(z) = B(u) = 3$, giving a genuine $(-3, 3)$ cancellation. Thus $\mathcal D(4t+10,t) \square F_3$ is a $(4t+3)$-regular nut graph **if and only if** $t \not\equiv 5 \pmod 6$.

Because $t \equiv 0 \pmod 3$ implies $t \not\equiv 5 \pmod 6$, assertion (iii) of Conjecture 5.2 follows immediately, completing the proof of all three assertions and the full necessary-and-sufficient classification.

## References

1. N. Bašić, I. Damnjanović, and P. W. Fowler, *On the degrees of regular nut graphs and Cayley nut graphs*, *Ars Math. Contemp.* **26** (2026), no. 4, #P4.10 (pp. 1--15). DOI: `10.26493/1855-3974.3641.49c`; `arXiv:2410.14063v2`.
2. I. Damnjanović, *Two families of circulant nut graphs*, *Filomat* **37** (2023), no. 24, 8331--8360. DOI: `10.2298/FIL2324331D`; `arXiv:2210.08334`.
