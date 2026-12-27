# Complete Classification of Equal-Size Universal-Separator Partitions, Infinite Unequal-Block Prime-Square Family, and Quotient-Spectrum Escape for Aw-Cao-Ku (`arXiv:2612.36095v1`)

## Target Problem & Exact Scope

In **Wee Chong Aw, Xiwang Cao, and Cheng Yeaw Ku**, *Constrained Cyclic Roots of Prime-Power Length and Uniform Mixing* (`arXiv:2612.36095v1`, 22 Dec 2026; revised `v2`, 23 Dec 2026, Section 1 on p. 2, Section 2 on pp. 7--8, Section 3 on p. 9, Section 4 on pp. 10--15, Section 5.1 on pp. 16--17, and Section 6 on p. 22; p. 22 acknowledges OpenAI ChatGPT assistance), Section 6 asks to identify other partitions of $\mathbb{Z}_n$ admitting universal separators and to determine how analogous constraints behave for more general circulant graphs. Complementing [Dir 150](../150_aw_cao_ku_2612_36095_universal_separator_farey_capacity_and_order9_mixing/README.md) (finite Farey capacity criterion and order-9 mixing exclusions), we establish four audited structural results:

1. **All-Order Complement Symmetry & All-Divisor Equidistribution Necessity**: Over every $n \ge 2$, a subset $S \subseteq \mathbb{Z}_n$ ($0 < |S| < n$) is a universal sampling set iff its complement $\mathbb{Z}_n \setminus S$ is universal (via Jacobi's complementary-minor identity for $F^{-1} = F^*/n$). For every divisor $d \mid n$, the block-column Fourier rank bound forces $|S \cap C_u^{(d)}| \in \{\lfloor |S|/d \rfloor, \lceil |S|/d \rceil\}$ for all $u \in \mathbb{Z}_d$ (necessary at all $n$, not sufficient at general composite $n$).
2. **Exact Rigidity of All Equal-Size Nondegenerate Partitions ($\forall n \ge 2, m \ge 2$)**: An equal-size partition $\mathcal{R}$ of $\mathbb{Z}_n$ into blocks of size $m \ge 2$ admits universal separators **if and only if** $n = p^e$ is a prime power, $m = p$, and $\mathcal{R}$ is the unique $p$-element subgroup coset partition $\mathcal{R}_{\mathrm{coset}}$ (with $\mathcal{R} = \{\mathbb{Z}_p\}$ for $e = 1$). In particular, no composite order $n$ with $\omega(n) \ge 2$ admits any equal-size ($m \ge 2$) universal-separator partition.
3. **Infinite Non-Coset Unequal-Block Family on $\mathbb{Z}_{p^2}$ ($\forall$ odd prime $p \ge 3$) & Exact Low-Order Classification**: Take $Q_0$ intact (size $p$), remove one chosen element $x_a$ from each remaining mod-$p$ class $Q_a$ ($1 \le a \le p - 1$, leaving $p - 1$ cores of size $p - 1$), and pair the $p - 1$ extracted elements arbitrarily into $(p - 1)/2$ blocks of size $2$. This non-coset partition has **$(3p - 1)/2$ blocks** (all of size $\ge 2$; e.g., $4$ blocks at $p = 3$, shape $(3, 2, 2, 2)$), admits universal separators for **every odd prime $p \ge 3$** (with interval $[A_a, p - B_a]$ always intersecting $\{k, k + 1\}$ for $k = \lfloor (p - 1)t \rfloor$), and yields a **proper** block-product map $\mathcal{B}: \mathcal{V}_{p^2} \to (\mathbb{C}^\times)^{(3p-1)/2}$ with finite fibers and algebraic coordinates over algebraic targets (without claiming surjectivity). At $n = 4$, $\mathcal{R}_{\mathrm{coset}}$ is the unique nondegenerate universal-separator partition (`1/4`); at $n = 6$, **none** of the `41` nondegenerate partitions (including all `15` unequal $(4, 2)$ partitions) admits universal separators (`0/41`).
4. **Quotient-Spectrum Law & Non-Unit Circulant Escape**: For $X = \mathrm{Cay}(\mathbb{Z}_{p^e}, D_{\mathrm{unit}} \sqcup D_p)$ ($q = p^{e-1}$), $\sum_{j \in R_a} \lambda_j(X) = p\,\lambda_a(X_p)$ where $X_p = \mathrm{Cay}(\mathbb{Z}_q, D_p/p)$. Thus $\prod_{j \in R_a} e^{it\lambda_j(X)} = 1$ for all $a \in \mathbb{Z}_q$ and all $t \in \mathbb{R}$ iff $D_p = \varnothing$. Coarsening blocks loses properness, witnessed on $\mathcal{V}_4$ by the unbounded curve $z(b) = (b, b^{-1}, b, -b^{-1})$ with $z_0 z_1 z_2 z_3 = -1$; and $K_4 = \mathrm{Cay}(\mathbb{Z}_4, \{1, 2, 3\})$ ($D_2 = \{2\}$) achieves uniform mixing at $t = \pi/4$ with coset products $(i, -i) \neq (1, 1)$.

---

## Independent Verification

Run in standard-library Python 3.9+ (exact cyclotomic Fourier minor enumeration over all 4 and 41 nondegenerate partitions at $n = 4, 6$, Farey endpoint/midpoint capacity checks for $p \in \{3, 5, 7, 11\}$, prime-power quotient-spectrum identities, $n = 4$ unbounded curve and $K_4$ mixing phase checks; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, 14/14 isolated physical subprocess mutations killed in both modes):

```bash
python -B -S verify_aw_cao_ku_2612_36095_partitions_spectra.py
python -B -S -O verify_aw_cao_ku_2612_36095_partitions_spectra.py
```

## Priority & Attribution Note (`PARTIAL_OVERLAP` on Item 1 Complement Symmetry)

- **Source-paper overlap on complement symmetry**: Complement invariance of universal sampling sets ($S$ is universal iff its complement is universal) for prime-power orders is already observed and proved in Section 2 (p. 7) of Aw, Cao, and Ku [1] (`arXiv:2612.36095v1/v2`, `-260,459 s` / `-129,703 s`; cf. Osgood--Siripuram--Wu [4]). Item 1 records the general-$n$ Jacobi complementary-minor form alongside the all-divisor residue-class equidistribution necessity used in Item 2.
- **Unoverlapped main results & sibling boundary**: Items 2--4 -- the all-order rigidity of equal-size ($m \ge 2$) universal-separator partitions ($\iff n = p^e, m = p, \mathcal{R} = \mathcal{R}_{\mathrm{coset}}$), the infinite $(3p - 1)/2$-block non-coset proper-map family on $\mathbb{Z}_{p^2}$ with exhaustive $n = 4$ (`1/4`) and $n = 6$ (`0/41`) classifications, and the prime-power quotient-spectrum sum law with $\mathcal{V}_4$/$K_4$ escape witnesses -- had zero external collisions prior to commit `56b1e1d8` (`2026-12-25T01:49:25Z`) and are disjoint from sibling `Dir 150` (`-2,404 s`).

## References

1. Wee Chong Aw, Xiwang Cao, and Cheng Yeaw Ku, *Constrained Cyclic Roots of Prime-Power Length and Uniform Mixing*, `arXiv:2612.36095` [math.CO] (`v1`: 22 Dec 2026; `v2`: 23 Dec 2026).
2. Chris Godsil, Natalie Mullin, and Aidan Roy, *Uniform Mixing and Association Schemes*, The Electronic Journal of Combinatorics **24** (2017), no. 3, Paper P3.22, DOI: `10.37236/4745` (`arXiv:1301.5889`).
3. Uffe Haagerup, *Cyclic $p$-roots of prime length $p$ and related complex Hadamard matrices*, `arXiv:0803.2629` [math.AC] (2008).
4. Brad Osgood, Aditya Siripuram, and William Wu, *Discrete Sampling and Interpolation: Universal Sampling Sets for Discrete Bandlimited Spaces*, IEEE Transactions on Information Theory **58** (2012), no. 7, 4176--4200, DOI: `10.1109/tit.2012.2193871` (`arXiv:1204.0992`).
5. P. Stevenhagen and H. W. Lenstra, *Chebotarev and his density theorem*, The Mathematical Intelligencer **18** (1996), no. 2, 26--37, DOI: `10.1007/BF03027290`.
6. Terence Tao, *An uncertainty principle for cyclic groups of prime order*, Mathematical Research Letters **12** (2005), no. 1, 121--127, DOI: `10.4310/MRL.2005.v12.n1.a11` (`arXiv:math/0308286`).
