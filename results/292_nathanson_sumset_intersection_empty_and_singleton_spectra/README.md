# Complete Classification of Realizable Sumset-Intersection Spectra in $\mathbb{Z}$ for Empty and Singleton Intersections (Nathanson `arXiv:2604.04781v3`)

## Target Problem & Exact Scope

**Melvyn B. Nathanson (*Problems and results on intersections of product sets and sumsets in semigroups*, `arXiv:2604.04781v3` [`math.CO`, `math.GR`, `math.NT`], pp. 2–4, Problems 2, 4 & 6, Theorem 1; and *Diversity, equity, and inclusion for problems in additive number theory*, *The Ramanujan Journal* **71**, Article 21 (2026), DOI `10.1007/s11139-026-01469-4`, `arXiv:2603.15556v4`, pp. 8–9, Problems 10–11)**:
Given an asymptotically or strictly decreasing chain of subsets $A_1 \supsetneq A_2 \supsetneq \cdots$ in $\mathbb{Z}$ with fixed intersection $A = \bigcap_{q \ge 1} A_q$, let $X = H(A_q) \subseteq \mathbb{Z}_{\ge 1}$ be the set of positive integers $h$ for which $\bigcap_{q \ge 1} h A_q = h A$. Problem 6 of `arXiv:2604.04781v3` (p. 3; cf. Problem 2 on p. 2 for general index sets $Q$ and Problem 4 on p. 2 for the master union $\mathbf{H}_Q(S_0)$) asks to determine $\mathcal{H}_{\mathbb{N}}^*(A)$, and Problem 11 of `arXiv:2603.15556v4` (p. 9) specifically asks to compute $\mathcal{H}^*(0)$ for singleton intersection $A = \{0\}$ in $\mathbb{Z}$.

*(Exact scope & boundary: In the fixed ambient group $\mathbb{Z}$, we give a **complete necessary and sufficient classification of all realizable success spectra $X$** in two fundamental regimes:
1. **Empty intersection ($A = \emptyset$)**: $X$ is realizable **if and only if** $\mathbb{Z}_{\ge 1} \setminus X$ is an additive subsemigroup of $\{2, 3, \dots\}$ (possibly empty);
2. **Singleton intersection ($A = \{a\}$)**: $X$ is realizable **if and only if** $X = \mathbb{Z}_{\ge 1}$ or $X = \{1, 2, \dots, d - 1\}$ for some integer $d \ge 2$.
We explicitly credit Marques-Nathanson (`2603.14510`, Thm. 5) for two-element fixed-$d$ blocks $\{P, -(d-1)P\}$ and Nathanson `v3` Thm. 1 for single-modulus/tail spectra; our contribution upgrades this to variable block lengths with exact stripping necessity and complete dichotomy for both regimes. General multi-point intersections ($|A| \ge 2$) in Problem 4 remain open.)*

## Complete Proof

Write $L_h := \bigcap_{q \ge 1} h A_q$ ($h \ge 1$, repetitions allowed).

1. **Empty intersection ($A = \emptyset$)**:
   - *Necessity*: Failure at $h$ means $L_h \ne \emptyset$ (since $h\emptyset = \emptyset$). Clearly $1 \notin \mathbb{Z}_{\ge 1} \setminus X$ because $L_1 = A = \emptyset$. If $z \in L_u$ and $w \in L_v$, then $z + w \in L_{u+v}$, so the failure set $Y := \mathbb{Z}_{\ge 1} \setminus X$ is closed under addition and satisfies $Y \subseteq \{2, 3, \dots\}$.
   - *Sufficiency*: If $Y = \emptyset$, take $A_q = \{q, q+1, \dots\}$. If $Y \ne \emptyset$, choose a sequence $(k_m)_{m \ge 1}$ repeating every generator of $Y$ infinitely often. Recursively set $M_0 = 0$, $P_m = m(M_{m-1} + 1)$, $T_m = \{P_m, -(k_m - 1)P_m\}$, and $M_m = \max(M_{m-1}, (k_m - 1)P_m)$. Put $A_q = \bigcup_{m \ge q} T_m$. The blocks are pairwise disjoint, so $A_q$ strictly decreases with $\bigcap A_q = \emptyset$.
     * For $h \in Y$: write $h$ as a sum of generators; in every tail $q$, pick distinct indices $m \ge q$ matching those generators and sum $k_m - 1$ copies of $P_m$ with one copy of $-(k_m - 1)P_m$ to get $0 \in L_h$.
     * Conversely, fix $z \in L_h$ and choose $q \ge \max(h, |z| + 1)$. Take ONE representation of $z$ in $h A_q$, and let $m \ge q$ be the largest block index used, with $a$ copies of $P_m$ and $b$ copies of $-(k_m - 1)P_m$ ($a + b \ge 1$). Its block sum is $(a - (k_m - 1)b)P_m$. If nonzero, $|z| \ge P_m - (h - 1)M_{m-1} \ge m > |z|$, contradiction. Hence $a = (k_m - 1)b$, consuming $b k_m \in Y$ summands and leaving $z$ represented with $h - b k_m$ summands strictly below block $m$. Peeling blocks downward in this SAME representation yields $z = 0$ and $h \in Y$.
2. **Singleton intersection ($A = \{a\}$)**:
   - *Necessity*: Failure at $u$ means some $z \in L_u$ with $z \ne u a$. For every $t \ge 0$, $z + t a \in L_{u+t}$ and $z + t a \ne (u + t)a$, so any nonempty failure set is an upward-closed tail $\{d, d+1, \dots\}$ ($d \ge 2$).
   - *Sufficiency*: By translation invariance, assume $a = 1$. If $Y = \emptyset$, take $A_q = \{1\} \cup \{q + 2, q + 3, \dots\}$. For failure tail $\{d, d+1, \dots\}$ ($d \ge 2$), take $M_0 = 1$, fixed $k_m = d$, $T_m = \{P_m, -(d-1)P_m\}$, and $A_q = \{1\} \cup \bigcup_{m \ge q} T_m$. For $h \ge d$, zero sum in $d A_q$ plus $h - d$ copies of $1$ gives $h - d \in L_h \setminus \{h\}$. For $h < d$ and $z \in L_h$, any sufficiently deep representation using any block $m \ge \max(h, |z| + 1)$ must cancel block $m$ completely, consuming $\ge d > h$ terms—impossible; hence only $1$ is used and $z = h$. $\square$

## Priority & Attribution Note

- **Retrospective audit (15-source screen, commit `c3f31d24669e`, `2026-12-25T09:39:59Z`, `PARTIAL_OVERLAP`)**:
  - *Prior external overlap on Regime 2 (singleton intersection $A = \{a\}$)*: Prior to our commit, GitHub issue `the-omega-institute/trureturing#44736` (opened `2026-12-16T01:32:48Z`, updated `2026-12-20T15:00:02Z`, targeting Nathanson [2, Problem 11]; unmerged as a Lean file in `trureturing` as of `2026-12-28`) independently recorded the singleton-intersection downward-closure dichotomy $X \in \{\mathbb{Z}_{\ge 1}\} \cup \{\{1, \dots, d-1\} : d \ge 2\}$ in $\mathbb{Z}$ via nested congruence classes $A_q = \{0\} \cup \{x \in \mathbb{Z} : d x \equiv 1 \pmod{(d+1)^q}\}$ and $A_q = 2^q \mathbb{Z}$. Our singleton proof uses an independent archimedean two-element block cancellation construction $A_q = \{1\} \cup \bigcup_{m \ge q} \{P_m, -(d-1)P_m\}$, and full priority for the singleton classification statement is acknowledged to `the-omega-institute/trureturing#44736`.
  - *Unpreempted contribution on Regime 1 (empty intersection $A = \emptyset$)*: No prior external counterpart was found for our complete classification of fixed empty-intersection spectra $\mathcal{H}_{\mathbb{N}}^*(\emptyset)$ in $\mathbb{Z}$ ($X$ realizable iff $\mathbb{Z}_{\ge 1} \setminus X$ is a possibly empty additive subsemigroup of $\{2, 3, \dots\}$). W. van Doorn, P. Monticone, and Q. Tang (`arXiv:2604.18869v2`, 27 Apr 2026) characterize global master spectra $\mathbf{H}_Q$ and $\mathbf{H}_{\mathbb{N}}^*$ across varying semigroups rather than fixed-intersection spectra in $\mathbb{Z}$.
- **Problem-number & citation corrections**: Separated `2604.04781v3` Problem 4 (master union, p. 2) from Problem 6 (fixed intersection, p. 3), and added companion published DOIs [2, 3] and full author metadata for [4].

## Independent Zero-Float Verification

`verify_nathanson_sumset_spectra.py` constructs explicit deep tails for both the non-periodic subsemigroup $Y = \langle 3, 5 \rangle$ (success spectrum $X = \{1, 2, 4, 7\}$ in $h \le 7$, verifying both multi-digit and simplified two-element blocks $\{P, -(k-1)P\}$) and the singleton-intersection threshold $d = 4$ ($A = \{1\}$, verifying small elements of $h A_q$ equal $\{h\}$ for $h < 4$ and include $h - 4$ for $h \ge 4$), and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.

## References

1. M. B. Nathanson, *Problems and results on intersections of product sets and sumsets in semigroups*, `arXiv:2604.04781v3` [`math.CO`, `math.GR`, `math.NT`] (18 Dec 2026), pp. 2–4, Problems 2, 4 & 6, Theorem 1.
2. M. B. Nathanson, *Diversity, equity, and inclusion for problems in additive number theory*, *The Ramanujan Journal* **71** (2026), article 21, DOI `10.1007/s11139-026-01469-4` (`arXiv:2603.15556v4`, pp. 8–9, Problems 10–11).
3. M. B. Nathanson, *Intersections of sumsets in additive number theory*, *Bulletin of the Australian Mathematical Society* **114** (2026), 228–236, DOI `10.1017/S0004972726101270` (`arXiv:2512.23574v3`).
4. D. Marques and M. B. Nathanson, *Arithmetical structure of sumset intersections*, `arXiv:2603.14510v1` [`math.NT`] (15 Mar 2026), p. 5, Theorem 5.
