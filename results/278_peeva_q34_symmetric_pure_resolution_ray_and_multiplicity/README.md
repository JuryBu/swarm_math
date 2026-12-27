# Total Betti Number Lower Bound and Exact Multiplicity-Aware Equality Classification on Symmetric Pure Resolution Rays (Peeva ICM 2022, p. 1664, Question 3.4; Charalambous-Evans-Miller 1990)

## Target Problem & Exact Scope

**Irena Peeva (*Syzygies over a polynomial ring*, ICM 2022 Proc. Vol. 3, EMS Press, 2023, p. 1664, Question 3.4; originally posed in Charalambous-Evans-Miller 1990)**:
For a finitely generated graded Artinian non-complete-intersection $S$-module $T$ of codimension $n$, Question 3.4 asks whether the total Betti number satisfies $\sum_{i=0}^n \beta_i(T) \ge 2^n + 2^{n-1}$.

*(Exact scope & boundary: We establish the sharp lower bound and **exact equality classification** across the entire family of modules with symmetric pure degree sequence $\mathbf{d} = (0, a, a + b, \dots, a + (n-2)b, 2a + (n-2)b)$ ($a, b \ge 1$, $a \ne b$, $n \ge 3$): $\sum \beta_i(T) \ge 2^n + 2^{n-1}$, with equality **if and only if $(n, a, b, L) \in \{(3, 2, 1, 1), (3, 1, 2, 2)\}$** where $L \ge 1$ is the Herzog-Kuhl primitive scaling multiplicity (explicitly correcting degree-only equality statements via $T \oplus T$ and constructing concrete Gorenstein and Buchsbaum-Rim modules attaining both equalities). General non-pure modules in Question 3.4 remain open.)*

## Proof Outline & Realized Equalities

By the Herzog-Kuhl equations on $\mathbf{d} = (0, a, a+b, \dots, a+(n-2)b, 2a+(n-2)b)$, the Betti vector is $\beta = L B$, where $B$ is the primitive integer vector proportional to $R_i = D_0 / D_i$ ($D_i = \prod_{j \ne i} |d_i - d_j|$) and $L \in \mathbb{Z}_{\ge 1}$. Let $r = a/b$ and $\rho = \sum_{i=0}^n R_i$.
1. **Monotonicity and $r \to 0$ boundary**: For every interior index $1 \le i \le n - 1$, $\frac{d}{dr}\log R_i > 0$, while $R_1, R_{n-1} \to 1$ as $r \to 0^+$, so $\rho > 4$ for all $n \ge 4$.
2. **Prime-power and 2-adic primitive denominator forcing ($n \ge 4$)**:
   - If an odd prime $\ell \mid b$, then $B_0 \ge 3^{n-2}$; if $4 \mid b$, the numerator 2-adic valuation is $1$ so $B_0 \ge 2^{2n-4}$. Combined with $\rho > 4$, $L \sum B_i > 3 \cdot 2^{n-1}$.
   - For $b = 1$ ($a \ge 2$), $R_i / \binom{n}{i} \ge (n+2)(n-1)/(2n) > 5/3$ for $n \ge 4$, exceeding $3/2$.
   - For $b = 2, a \ge 3$ ($r \ge 3/2$): even $n$ gives $B_0 \ge 4, \rho > 2^n$; odd $n \ge 5$ gives $R_i/\binom{n}{i} > \sqrt{n/2}$, exceeding $3/2$.
   - For $b = 2, a = 1$: $n = 4$ has primitive sum $36 > 24$; $n = 5$ has primitive sum $28$, and Walker's theorem ($\sum \beta_i \ge 2^5 = 32$) forces $L \ge 2$ (total $\ge 56 > 48$); for $n \ge 6$, $c_n = R_1$ is strictly increasing with $c_5 = 5/2$ so $\rho > 7$, while $v_2(B_0) \ge 2n - 5 - s_2(n-2) - v_2(n-1) \ge n - 2$, giving strict inequality.
3. **Codimension $n = 3$ and concrete equality realizations**:
   The primitive sum is $4(a+b)$ for odd $b$ and $2(a+b)$ for even $b$. Below $12$ only $(a,b) \in \{(1,2), (3,2), (1,4)\}$ occur; Walker excludes total $6$ (forcing $L \ge 2$ at $(1,2)$) and Charalambous-Evans-Miller [2] (which already established $\sum_{i=0}^n \beta_i(T) \ge 2^n + 2^{n-1}$ for all graded finite-length non-complete-intersection modules of codimension $n \le 4$) excludes total $10$ at $n = 3$ (note a cyclic regular sequence with pure resolution must have equal steps $a = b$). Thus equality $\sum \beta_i = 12$ holds iff $(n, a, b, L) \in \{(3, 2, 1, 1), (3, 1, 2, 2)\}$, both concretely realized over $\mathbb{C}[x,y,z]$:
   - $(3, 2, 1, 1)$: Gorenstein quotient $S/(xy, xz, yz, x^2-y^2, x^2-z^2)$ with Betti vector $(1, 5, 5, 1)$ and shifts $(0, 2, 3, 5)$;
   - $(3, 1, 2, 2)$: Buchsbaum-Rim cokernel of the $2 \times 4$ linear matrix $[(x,y,z,0),(0,x,y,z)]$ with Betti vector $(2, 4, 4, 2)$ and shifts $(0, 1, 3, 4)$. $\square$

## Independent Zero-Float Verification

`verify_peeva_q34_pure_ray.py` computes exact primitive Herzog-Kuhl Betti vectors across $(n, a, b)$ up to $n = 12$, verifies the exact $(n,a,b,L)$ equality set, verifies $T \oplus T$ multiplicity doubling, checks the 2-adic valuation lower bound $2n - 5 - s_2(n-2) - v_2(n-1) \ge n - 2$ for $6 \le n \le 80$, and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

Question 3.4 in Peeva's ICM 2022 lecture [1, p. 1664] recalls the total Betti number problem of Charalambous, Evans, and Miller [2], who proved $\sum_{i=0}^n \beta_i(T) \ge 2^n + 2^{n-1}$ for all graded finite-length non-complete-intersection modules of codimension $n \le 4$. The contribution of this directory (`81046cbe`, 2026-12-25) is the unconditional all-codimension ($n \ge 3$) proof along the symmetric pure resolution ray family $\mathbf{d} = (0, a, a+b, \dots, a+(n-2)b, 2a+(n-2)b)$ ($a \ne b$) together with the exact multiplicity-aware equality classification $(n, a, b, L) \in \{(3, 2, 1, 1), (3, 1, 2, 2)\}$. Adjacent late-2026 works treat non-overlapping problems: Santibanez-Leal (`10.5281/zenodo.24385387`, 2026-11-20) studies pure degree shifts over the noncommutative Heisenberg enveloping algebra; Wu and Peng (`10.5281/zenodo.25222913` and `10.5281/zenodo.25225842`, 2026-12-15) classify Total Rank equality $\sum \beta_i = 2^d$ and next-gap $2^d + 2$ rigidity; and Eriksson (AIRR `ARR-2026-53BR5ARTM38A3VV6`, 2026-12-25) studies individual Buchsbaum-Eisenbud-Horrocks bounds $\beta_i(R) \ge \binom{c}{i}$ on Gorenstein quotients with large last shift.

## References

1. Irena Peeva, *Syzygies over a polynomial ring*, in *International Congress of Mathematicians 2022*, Vol. 3 (Sections 1-4), EMS Press, Berlin, 2023, pp. 1660-1680, doi:10.4171/icm2022/42 (Question 3.4, p. 1664).
2. Hara Charalambous, E. Graham Evans, and Matthew Miller, *Betti numbers for modules of finite length*, Proc. Amer. Math. Soc. **109** (1990), no. 1, 63-70, doi:10.1090/s0002-9939-1990-1013967-1.
3. Jürgen Herzog and M. Kühl, *On the Betti numbers of finite pure and linear resolutions*, Comm. Algebra **12** (1984), no. 13, 1627-1646, doi:10.1080/00927878408823070.
4. Mark E. Walker, *Total Betti numbers of modules of finite projective dimension*, Ann. of Math. (2) **186** (2017), no. 2, 641-646, doi:10.4007/annals.2017.186.2.6 (arXiv:1702.02560).
5. David A. Buchsbaum and Dock S. Rim, *A generalized Koszul complex. II. Depth and multiplicity*, Trans. Amer. Math. Soc. **111** (1964), no. 2, 197-224, doi:10.1090/s0002-9947-1964-0159860-7.
