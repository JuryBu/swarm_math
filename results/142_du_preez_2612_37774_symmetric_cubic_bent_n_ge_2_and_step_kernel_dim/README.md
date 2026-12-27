# Single-Step Kernel Dimension $\gcd(q, s) - 1$ and Signed-Walsh Computational Verification for Homogeneous Cubic Bent Functions with Charnes--Rotteler--Beth Symmetry (`arXiv:2612.37774v1`)

## Target Problem & Exact Scope

**Megan du Preez, Brandon Goodell, Lukas Kolsch, Cooper O'Kuhn, Freeman Slaughter, Kovid Tandon, and Divyesh Vaghasiya**, *Cubic Homogeneous Bent Functions with Charnes-Rotteler-Beth Symmetry* (`arXiv:2612.37774v1 [math.CO]`, submitted 22 December 2026, 18 pp.; `paper2updated.tex` lines 170--208, 1292--1405, 1550--1567) resolve Conjecture I.1 of Charnes, Rotteler, and Beth (2002) affirmatively for every $n \ge 2$ ($4n$ variables, $q = 2n - 1 \ge 3$): Proposition VII.1 (pp. 13--14) constructs the $\sigma_n$-invariant homogeneous cubic family $H_{q,C}$ and proves bentness if and only if $A$ and $A + A^\top$ are invertible on the even-weight subspace $U \subset \mathbb{F}_2^q$, Theorem VII.2 (pp. 14--15) proves bentness of $H_{q,\{1\}}$ for all $n \ge 2$ together with the Burnside affine-family dimension $\dim \mathcal{K}_q = (q - 1)/2 + ((q - 1)(q - 2) + 4\mathbf{1}_{3 \mid q})/6 = \lceil (q^2 - 1)/6 \rceil$, and Proposition VII.3 (pp. 14--15) establishes the ANF monomial count $2q(3q - 5)$, while leaving open the two Section VIII questions (p. 16) on duadic triple-cover criteria and infinite families outside $\mathcal{MM}^\#$.

Crediting those existence and dimension theorems in full to du Preez, Goodell, Kolsch, O'Kuhn, Slaughter, Tandon, and Vaghasiya (2026), this entry contributes:

1. **Exact Single-Step Kernel Dimension $\dim_{\mathbb{F}_2} \ker_U(S^s + S^{-s}) = \gcd(q, s) - 1$**:
   Generalizing the $s = 1$ step of Theorem VII.2 to an arbitrary single-step connection set $C = \{s\}$ ($s \not\equiv 0 \pmod q$, odd $q \ge 3$), $H_{q,\{s\}}$ is bent **if and only if** $\gcd(q, s) = 1$.
2. **Independent Zero-Dependency Signed-Walsh & $n = 1$ Spectrum Certification**:
   Self-contained standard-library verification of the $n = 1$ ($4$-variable) exact homogeneous cubic weight spectrum $\{0, 2, 4\}$ (maximum weight $4$, disjoint from $\{6, 10\}$) and full $2^8$- and $2^{12}$-point truth-table, symmetry, pure cubic ANF ($24$ and $100$ monomials), and signed Walsh transforms for $q \in \{3, 5\}$.

## Proof

Let $q = 2n - 1 \ge 3$ be odd, $U = \{u \in \mathbb{F}_2^q : \sum_{i \in \mathbb{Z}/q\mathbb{Z}} u_i = 0\}$, and $A = S^s$ be the cyclic shift by $s \not\equiv 0 \pmod q$ on $\mathbb{F}_2^q$. By Proposition VII.1 of `arXiv:2612.37774v1`, $H_{q,\{s\}} = h(c + u \cdot A u) + d t + v \cdot (A + (1 + t) A^\top) u$ is homogeneous cubic, $\sigma_n$-invariant, and bent if and only if both $A|_U$ and $(A + A^\top)|_U$ are invertible. Since $S^s$ permutes coordinates, $A|_U$ is always an automorphism of $U$. For $u \in \mathbb{F}_2^q$, $(S^s + S^{-s})u = 0$ holds if and only if $u_{i + 2s} = u_i$ for all $i \in \mathbb{Z}/q\mathbb{Z}$, meaning $u$ is constant on each orbit of addition by $2s$ modulo $q$. Because $q$ is odd, $\gcd(q, 2s) = \gcd(q, s) =: g$, partitioning $\mathbb{Z}/q\mathbb{Z}$ into $g$ cycles each of odd length $q / g$. On this $g$-dimensional subspace of cycle-constant vectors, the parity functional $\sum_{i=0}^{q-1} u_i = (q / g) \sum_{r=0}^{g-1} c_r = \sum_{r=0}^{g-1} c_r \pmod 2$ is nonzero, cutting out a codimension-$1$ intersection with $U$. Hence
$$\dim_{\mathbb{F}_2} \ker_U(S^s + S^{-s}) = \gcd(q, s) - 1, \qquad |\ker_U(S^s + S^{-s})| = 2^{\gcd(q, s) - 1}.$$
In particular, $(A + A^\top)|_U$ is invertible if and only if $\gcd(q, s) = 1$; at $q = 9$, $C = \{3\}$ yields $|\ker_U| = 2^{3-1} = 4$ (strictly non-bent), whereas $C = \{1\}$ has $|\ker_U| = 1$ (bent). For $n = 1$ ($4$ variables), a nonzero sum of $k \in \{1, 2, 3, 4\}$ cubic monomials vanishes on the $11$ inputs of Hamming weight $\le 2$, takes weight $k$ across the $4$ weight-$3$ inputs, and takes value $k \bmod 2$ at $(1, 1, 1, 1)$, giving exact weight $k + (k \bmod 2) \in \{2, 4\}$, disjoint from the bent weights $\{6, 10\}$.

## Priority & Attribution Note

- **Full Credit to Source Authors**: Existence for all $n \ge 2$ ($C = \{1\}$), $n = 1$ non-existence, the $U$-invertibility reduction, the Burnside family dimension $\lceil (q^2 - 1)/6 \rceil$, and the ANF count $2q(3q - 5)$ are proved in **Megan du Preez, Brandon Goodell, Lukas Kolsch, Cooper O'Kuhn, Freeman Slaughter, Kovid Tandon, and Divyesh Vaghasiya**, `arXiv:2612.37774v1` (submitted 22 December 2026; companion scripts at `https://github.com/FreemanSlaughter/CRBSymmetry`; an earlier header in this file abbreviated the author list to `du Preez et al.` and miswrote the date as `23 Dec 2026`). Open-problem desk listing `isitsolved.com` `posed-7106` (`2026-12-24T07:10:29Z`, status `open`, zero external reports) automatically extracted Conjecture I.1 from Section I without linking Theorem VII.2 of the same paper.

## Independent Verification

Run in standard-library Python 3.9+ (exhaustive $n = 1$ $4$-variable homogeneous cubic weight check, full $2^8$ ($q = 3$) and $2^{12}$ ($q = 5$) truth-table, $\sigma_n$-symmetry, degree-$3$ ANF count $24$ and $100$, and signed Walsh transform cross-checked against direct truth-table inner products at $q = 3$, plus $|\ker_U(S^s + S^{-s})|$ checks for $(q, s) \in \{(3, 1), (5, 1), (9, 1), (9, 3)\}$; note that the Burnside family dimension formula of Theorem VII.2 is not evaluated in this script; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, $9/9$ physical subprocess mutations killed in both modes):

```bash
python -B -S verify_du_preez_2612_37774_symmetric_cubic_bent.py
python -B -S -O verify_du_preez_2612_37774_symmetric_cubic_bent.py
```

## References

1. Megan du Preez, Brandon Goodell, Lukas Kolsch, Cooper O'Kuhn, Freeman Slaughter, Kovid Tandon, and Divyesh Vaghasiya, *Cubic Homogeneous Bent Functions with Charnes-Rotteler-Beth Symmetry*, `arXiv:2612.37774v1 [math.CO]`, submitted 22 December 2026, 18 pp. (Conjecture I.1 on pp. 1--2; Proposition VII.1, Theorem VII.2, and Proposition VII.3 on pp. 13--15). https://arxiv.org/abs/2612.37774
2. Chris Charnes, Martin Rotteler, and Thomas Beth, *Homogeneous Bent Functions, Invariants, and Designs*, Designs, Codes and Cryptography **26**(1--3) (2002), 139--154. https://doi.org/10.1023/A:1016509410000
3. O. S. Rothaus, *On "bent" functions*, Journal of Combinatorial Theory, Series A **20**(3) (1976), 300--305. https://doi.org/10.1016/0097-3165(76)90024-8
4. Qingshu Meng, Huanguo Zhang, Min Yang, and Jingsong Cui, *On the degree of homogeneous bent functions*, Discrete Applied Mathematics **155**(5) (2007), 665--669. https://doi.org/10.1016/j.dam.2006.10.008
5. Claude Carlet and Sihem Mesnager, *Four decades of research on bent functions*, Designs, Codes and Cryptography **78**(1) (2016), 5--50. https://doi.org/10.1007/s10623-015-0145-8
