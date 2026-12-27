# Strict 44-Point Separation Certificate for 5-Dimensional Alternating Tverberg Partitions (`arXiv:2612.40327v1`, $c_0(5,6) \in \{45, 46\}$ and Asymptotic Slope $t + 8$)

## Target Problem & Exact Scope

**Edgardo Roldán-Pensado (`arXiv:2612.40327v1`, 2026-12-24, p. 9)**:
For a fixed ordered point set $x_1, \dots, x_N$ on the $d$-dimensional moment curve $\gamma_d(u) = (u, u^2, \dots, u^d)$ with fixed cyclic coloring $c(i) = i \bmod r$, let $M(d, r)$ (and its tolerance-$t$ generalization $c_t(d, r)$) denote the minimum $N$ forcing an alternating Tverberg partition (or $t$-tolerant alternating Tverberg partition). Theorem 4 of `arXiv:2612.40327v1` establishes the general lower bound $40$ points (giving $c_0(5, 6) \ge 41$) and an exhaustive 46-row sign-array nonexistence upper bound at $46$ points (backed by commented-out Kissat/DRAT SAT references in the arXiv LaTeX source), leaving the window
$$41 \le c_0(5, 6) \le 46$$
and asking for sharper bounds on $c_t(d, r)$ (p. 9).

*(Exact scope & boundaries: We construct an explicit **44-point strict integer separation certificate** on the 5-dimensional moment curve $\gamma_5$, proving unconditionally:*
$$45 \le M(5, 6) \le M'(5, 6) = c_0(5, 6) \le 46,$$
*narrowing the 5-dimensional window from width $5$ down to **width $1$**. We further prove the tolerance-$t$ and dimension-$d$ extension*
$$c_t(d, r) \ge r(t + 8) - 3 + (d - 5)(r - 1) \qquad (t \ge 0,\; r \ge 6,\; d \ge 5),$$
*which together with the Theorem 4 upper bound $c_t(5, r) \le r(t + 8) - 2$ pins down the exact asymptotic slope*
$$\lim_{r \to \infty} \frac{c_t(5, r)}{r} = t + 8 \qquad (\forall t \ge 0).$$
*Exact scope boundary: This settles neither whether $c_0(5, 6)$ equals $45$ or $46$, nor the full scope of Questions 1–3 of the paper.)*

## Complete Proof

### 1. Explicit 44-Point Strict Separation Certificate in $\mathbb{R}^5$
Consider the six degree-$5$ integer polynomials $F_j(v) = \sum_{k=0}^{5} C_{j,k} v^k$ ($j = 0, \dots, 5$) with coefficient rows:
- $C_0 = (278400000,\; 0,\; -28480000,\; 0,\; 138940,\; 0)$
- $C_1 = (32000000,\; 0,\; 0,\; 0,\; 0,\; 0)$
- $C_2 = (6572800000,\; -1920800000,\; -158624000,\; 23232400,\; 427260,\; -53408)$
- $C_3 = (-6726400000,\; -1947360000,\; 172864000,\; 22601200,\; -496740,\; -49673)$
- $C_4 = (-6726400000,\; 1947360000,\; 172864000,\; -22601200,\; -496740,\; 49673)$
- $C_5 = (6569600000,\; 1920800000,\; -158624000,\; -23232400,\; 427280,\; 53408)$

Direct integer addition confirms $\sum_{j=0}^{5} C_{j,k} = 0$ for every $k = 0, \dots, 5$, hence the six affine linear functionals $\Lambda_j(y_1, \dots, y_5) := C_{j,0} + \sum_{k=1}^{5} C_{j,k} y_k$ satisfy $\sum_{j=0}^{5} \Lambda_j \equiv 0$ identically on $\mathbb{R}^5$.

Take the $10$ base centers $V = (-20, -18, -14, -9, -3, 3, 9, 14, 18, 20)$ with block multiplicities $B = (4, 5, 4, 4, 5, 5, 3, 5, 5, 4)$ ($\sum B_m = 44$). Assign strictly increasing integer parameters $U_i = 2000 v_m + \delta$ ($0 \le \delta < B_m$) in order $i = 0, \dots, 43$, with fixed cyclic color $c(i) = i \bmod 6$. Evaluating the homogenized polynomials $G_j(U) := 2000^5 F_j(U / 2000)$ at each point $U_i$ with its assigned color $j = i \bmod 6$ gives strictly positive integers throughout, with minimum value
$$\min_{0 \le i < 44} G_{i \bmod 6}(U_i) = 272451846819386303070208 > 0$$
(and minimum center value $28085888 > 0$). By convexity, on the convex hull $\operatorname{conv}(A_j)$ of color class $A_j = \{\gamma_5(U_i / 2000) : i \equiv j \pmod 6\}$, the functional $\Lambda_j$ is strictly positive everywhere. If a point $p \in \bigcap_{j=0}^{5} \operatorname{conv}(A_j)$ existed, then $0 = \sum_{j=0}^{5} \Lambda_j(p) > 0$, contradiction. Since Vandermonde determinants are strictly positive for strictly increasing $U_i$, every $6$-tuple has consistent orientation, proving $M(5, 6) \ge 45$, hence $45 \le M(5, 6) \le M'(5, 6) = c_0(5, 6) \le 46$.

### 2. Tolerance-$t$ Insertion, Extra Colors $r \ge 6$, and Dimension Lifting $d \ge 5$
1. **Tolerance $t \ge 0$**: At center $v = -18$, exact evaluation gives $F_j(-18) > 0$ for every $j \in \{0, 1, 2, 4, 5\}$ and $F_3(-18) < 0$. Define the exact derivative Lipschitz bound on $[-21, 21]$:
   $$L := \max_{0 \le j \le 5} \sum_{k=1}^{5} k |C_{j,k}| \cdot 21^{k-1}.$$
   Choosing integer scaling $K := (6t + 5) L + 2000$ and replacing $U_i = K v_m + \delta$, we insert $6t$ consecutive points immediately inside the $v = -18$ cluster (preserving cyclic color order globally). Every point's displacement from its center $v_m$ satisfies $|U_i / K - v_m| \le \max(4, 6t + 4) / K < 1 / L$, so every $F_j(U_i / K)$ changes by less than $1$ from $F_j(v_m)$ (strictly less than $28085888$). Deleting the $t$ newly inserted color-$3$ points leaves $44 + 6t - t$ retained points all satisfying $\Lambda_{c(i)}(\gamma_5(U_i / K)) > 0$, yielding $44 + 6t$ points with no $t$-tolerant alternating Tverberg partition, i.e., $c_t(5, 6) \ge 6t + 45$.
2. **Extra colors $r \ge 6$**: Place the $44 + 6t$ active points in the last $6$ residue classes modulo $r$, padding $r - 6$ extra integer parameters before the first active point and between consecutive active clusters (scaling parameters by $r + 2$ to leave integer room; affine diagonal rescaling preserves the moment curve). Total points: $N = r(t + 8) - 4$. Assign the $r - 6$ auxiliary colors the constant functional $+1$, multiply the six active functionals by a sufficiently large integer $M_0$ and subtract $r - 6$ from one active functional while preserving positivity on all undeleted active points and keeping $\sum_{j=0}^{r-1} \Lambda_j \equiv 0$.
3. **Dimension lifting $d \ge 5$**: Inductively from dimension $s$ to $s + 1$, pick the last color $k$, rescale existing functionals by a large positive integer so every undeleted point retains strict positivity, add $+u^{s+1}$ to $\Lambda_j$ for $j \ne k$ and $-(r - 1) u^{s+1}$ to $\Lambda_k$, and append $r - 1$ new points at sufficiently large positive integers (avoiding color $k$) so the leading $u^{s+1}$ term dominates. Each dimension adds $r - 1$ points with zero extra deletions, giving
   $$c_t(d, r) \ge r(t + 8) - 3 + (d - 5)(r - 1) \qquad (t \ge 0,\; r \ge 6,\; d \ge 5).$$
   For $d = 5$, combining with Theorem 4's upper bound $r(t + 8) - 2$ pins $c_t(5, r) \in \{r(t + 8) - 3, r(t + 8) - 2\}$ (width $1$) and $\lim_{r \to \infty} c_t(5, r) / r = t + 8$. $\square$

## Independent Zero-Float Verification

`verify_roldan_pensado_2612_40327_tverberg.py` checks with pure exact integers (zero floats): column zero-sum across all 6 degree-5 polynomials, strict monotonicity and exact cyclic color order of all 44 integer parameters $U_i$, minimum center value $28085888$ and homogenized dispersed minimum $272451846819386303070208 > 0$, all $6! = 720$ global color relabelings, tolerance sign pattern at $v = -18$, exact Lipschitz scaling $K = (6t + 5)L + 2000$ for $t = 0, 1, 2, 3$ (verified up to 62 points with $t = 3$ deletions), and kills 6 source-level physical mutations in `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

- **External Audit Window & Post-Baseline Watch**: Verified through `2026-12-27` against commit `eec832d7577a010f9825cf9fa5189791de2832dd` (`2026-12-25T12:20:32Z`, `+31h 03m 43s` after `arXiv:2612.40327v1` submission `2026-12-24T05:16:49Z`) across all 14 academic and AI-math registries with zero external proofs of $c_0(5, 6) \ge 45$ or $\lim_{r \to \infty} c_t(5, r)/r = t + 8$. On `2026-12-27T12:51:13Z` (`+48h 30m 41s` after our commit), `rainwangphy/aftd-platform` (`5ae4d7a6faa87ce70b80b5fb91c4156057c2bbc9`) added Lean 4 formalizations of the paper's definitions and published elementary bound $c_t(d, r) \le c_0(d, r) + r t$ (`AlternatingTverbergNumber.lean`, `AlternatingTverbergTolerant.lean`, `AlternatingTverbergToleranceUpperBound.lean`) without improving the lower bound $c_0(5, 6) \ge 41$.
- **Source Provenance & AI-Disclosure Transparency**: In `arXiv:2612.40327v1` (*Alternating Tverberg partitions with tolerance*, `Alternating.tex`, p. 4 Theorem 4 & p. 9), Edgardo Roldán-Pensado states on p. 9 (`Alternating.tex` L390-393) that no 46-row valid sign array exists (with Kissat 4.0.4 and `drat-trim` `\bibitem` entries present in `%` comments at L416-418 and L483-486 of `Alternating.tex`), and discloses in the Acknowledgements (`Alternating.tex` L413, p. 9) that OpenAI's Codex assisted in developing proofs, examples, verification programs, and manuscript preparation for the target preprint. (Companion directory `Dir 306` in this repository addresses Question 3 via $c_0(d, r) \le 68 d r$ and is orthogonal to the 5-dimensional lower bounds proved here.)
