# Closed Classification of Conjugacy-Class and Subgroup Multiple Tilings in $\mathrm{PSL}_2(q)$ (Fang-Yang `arXiv:2612.34750v1`, Problem 1.2 Restricted to $\mathrm{PSL}_2(q)$)

## Target Problem & Exact Scope

**Teng Fang and Yong Yang (`arXiv:2612.34750v1`, p. 2, Problem 1.2)**:
Problem 1.2 asks for all multiple tiling factorizations $G = X \cdot_r H$ of a finite nonabelian simple group $G$ by a single conjugacy class $X$ and a subgroup $H$ (so every element of $G$ has exactly $r = |X||H|/|G|$ representations $xh$ with $x \in X, h \in H$).

*(Exact scope & boundary: We establish the complete closed classification **across the entire infinite family $G = \mathrm{PSL}_2(q)$ ($q \ge 4$)** using Dickson's subgroup classification and the ordinary complex character table of $\mathrm{PSL}_2(q)$, supplying the rigorous odd-characteristic nonsplit torus-normalizer intersection proof (via free regular action at $q \equiv 1 \pmod 4$) and the complete explicit fixed-coset elimination table for all sporadic subgroups $A_4, S_4, A_5$. This resolves the $\mathrm{PSL}_2(q)$ family and does not classify arbitrary nonabelian simple groups.)*

## Classification & Key Proof Elements

A pair $(X, H)$ gives a tiling $G = X \cdot_r H$ iff for every nontrivial irreducible character $\chi$ appearing in the permutation character $1_H^G$, $\chi(X) = 0$. Across Dickson's subgroup list for $G = \mathrm{PSL}_2(q)$ ($q \ge 4$, $d = \gcd(2, q-1)$):

0. **Trivial subgroup, Borel subgroups, split normalizers, and subfield subgroups**:
   - **Trivial full group $H = G$**: Tiles with every conjugacy class $X$ at multiplicity $r = |X|$.
   - **Borel subgroups $H = B$ (order $q(q-1)/d$, index $q+1$)**: Since $1_B^G = 1 + \mathrm{St}$ and the Steinberg character $\mathrm{St}$ vanishes precisely on the $d$ nontrivial unipotent (order-$p$) classes $X_{\mathrm{unip}}$ (and takes values $\pm 1$ on semisimple elements), $(X, B)$ is a multiple tiling **if and only if** $X$ is a nontrivial unipotent class, yielding multiplicity $r = (q-1)/d$ for every $q \ge 4$. Any proper subgroup $H < B$ either fails $|G| \mid |X||H|$ or introduces nontrivial principal-series constituents $I(\lambda)$ taking value $1 \ne 0$ on unipotents (and $\ge 2$ fixed cosets or non-vanishing roots on semisimple classes).
   - **Split torus normalizers $D_{2(q-1)/d}$ and subfield subgroups $\mathrm{PSL}_2(q_0), \mathrm{PGL}_2(q_0)$ ($q = q_0^k, k \ge 2$)**: Split normalizers fail $|G| \mid |X||H|$ except on unipotents at even $q$ (where $q \nmid 2(q-1)(q^2-1)$) or small $q=4$ ($D_6 \cong S_3 < A_5$, excluded since $1_{S_3}^{A_5} - 1 = \chi_4 + \chi_5$ takes $\pm 1 \ne 0$ on 3-cycles). For subfield subgroups, $p$-adic valuation excludes unipotents and $|G| \mid |X||H|$ forces $k = 2$ with split semisimple $|X| = q(q+1)/d$; then $(1_H^G)(x) \ge (q_0 - 1)/d \ge 2$ for all $q_0 \notin \{2, 3\}$, while the boundary cases $(q, H) = (4, S_3)$ and $(9, \mathrm{PGL}_2(3) \cong S_4 < A_6)$ fail because $1_H^G - 1$ splits into two constituents taking values $\pm 1 \ne 0$.

1. **Nonsplit torus normalizers $N$**:
   - For **even $q$**, the nonsplit torus $T$ (order $q+1$) acts regularly on $\mathbb{P}^1$, and every discrete series character $\theta$ averages to $1$ on $T$ (as $q+1$ is odd, no root $\beta(x)$ equals $\pm i$), excluding $T$. Adding the $q+1$ unipotent involutions (character value $-1$) kills the discrete series and Steinberg averages on $N$ (order $2(q+1)$), leaving only principal series characters, which vanish on every nonsplit element $x \in T \setminus \{1\}$.
   - For **odd $q$**, only the full normalizer $N$ can satisfy the divisibility condition. When $q \equiv 1 \pmod 4$, $N$ contains involutions fixing points of $\mathbb{P}^1$, contradicting that a transitive action of degree $|N| = q+1$ must be free (rigorously replacing any unverified fixed-Borel intersection step). When $q \equiv 3 \pmod 4$, $\gcd(|N|, |B|) = 1$ so $N$ is regular on $\mathbb{P}^1$. Writing $T = \langle g \rangle$ of order $h = (q+1)/2$ with unique involution $z$, all involutions of $N$ lie in one $G$-class fixing $h + 1 > 1$ cosets (excluded). For non-involution $t \in T$, discrete-series $N$-invariants have dimension $1 - \beta(z)$, vanishing for $q \equiv 3 \pmod 8$ only trivially, while for $q \equiv 7 \pmod 8$ ($4 \mid h$) all odd-exponent characters vanish iff $\beta(t)^2 = -1$, i.e. $t$ has order $4$ (giving multiplicity $r = 2$).
2. **Complete sporadic subgroup sieve ($A_4, S_4, A_5$)**:
   Divisibility by $q+1$ and $|G|$ leaves only five excluded configurations and four surviving 2-transitive coset realizations:
   - **Excluded via exact fixed-coset count $|C_G(x)| |X \cap H| / |H| > 1$**: $(q=11, A_4)$ orders $2\to 3, 3\to 4$; $(q=19, A_5)$ orders $2\to 5, 3\to 3, 5\to 2$; $(q=23, S_4)$ orders $2\to 9, 3\to 4, 4\to 3$; $(q=29, A_5)$ orders $2\to 7, 3\to 5, 5\to 3$; $(q=59, A_5)$ orders $2\to 15, 3\to 10, 5\to 6$.
   - **Surviving 2-transitive exceptions** ($\pi - 1$ irreducible, fixing exactly $1$ coset): $q=5$ ($H=A_4$, order $2$); $q=7$ ($H=S_4$, orders $3, 4$); $q=9$ ($H=A_5$, order $5$); $q=11$ ($H=A_5$, order $5$). The isomorphism $\mathrm{PSL}_2(4) \cong \mathrm{PSL}_2(5) \cong A_5$ reconciles Borel and sporadic embeddings identically. $\square$

## Independent Zero-Float Verification

`verify_fang_yang_psl2_tiling.py` directly constructs the full $60 \times 60$ multiplication table of $A_5 \cong \mathrm{PSL}_2(4) \cong \mathrm{PSL}_2(5)$, enumerates all 59 subgroups and all 5 conjugacy classes without character shortcuts, verifies the exact multiset of all tiling pairs $(|H|, r)$ to be $\{(60,1):1, (60,12):2, (60,15):1, (60,20):1, (12,3):5, (10,2):12\}$, cross-checks the exact fixed-coset counts for all 5 excluded sporadic configurations ($q=11,19,23,29,59$), and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

Problem 1.2 of `arXiv:2612.34750v1` appeared as an open tracker card `isitsolved.com` `posed-6925` (2026-12-22, `status: open, reports: 0`). After our commit `f7e696a` (`2026-12-25T09:14:00Z`), Lluis Eriksson (`AIRR ARR-2026-6P9ESASXSH9T0TDN`, first repository commit `2026-12-26T19:53:31Z`, `+124,771 s` later) independently studied Problem 1.2 for alternating groups $A_n$ ($n \ge 5$), intersecting $\mathrm{PSL}_2(q)$ at the low-order isomorphisms $A_5 \cong \mathrm{PSL}_2(4) \cong \mathrm{PSL}_2(5)$ and $A_6 \cong \mathrm{PSL}_2(9)$.

## References

1. Teng Fang and Yong Yang, *Tiling factorizations of the symmetric group by a conjugacy class and a subgroup*, arXiv:2612.34750v1 [math.GR], December 21, 2026, 17 pp., doi:10.48550/arXiv.2612.34750 (Problem 1.2, p. 2).
2. Lluis Eriksson, *Multiple Tilings of the Alternating Groups by Conjugacy Classes, Young Subgroups, and Primitive Maximal Subgroups*, AIRR `ARR-2026-6P9ESASXSH9T0TDN`, December 26, 2026 (postdated independent work on $A_n$).
