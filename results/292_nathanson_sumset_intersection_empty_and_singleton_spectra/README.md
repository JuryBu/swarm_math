# Complete Classification of Realizable Sumset-Intersection Spectra in $\mathbb{Z}$ for Empty and Singleton Intersections (Nathanson `arXiv:2604.04781v3`)

## Target Problem & Exact Scope

**Nathanson (`arXiv:2604.04781v3`, pp. 2, 4, Problem 4 & Theorem 1)**:
Given a strictly decreasing chain of subsets $A_1 \supsetneq A_2 \supsetneq \cdots$ in $\mathbb{Z}$ with intersection $A = \bigcap_{q \ge 1} A_q$, let $X \subseteq \mathbb{Z}_{\ge 1}$ be the set of positive integers $h$ for which $\bigcap_{q \ge 1} h A_q = h A$ (the success spectrum). Problem 4 asks which sets $X$ can or cannot occur in a fixed ambient semigroup.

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

## Independent Zero-Float Verification

`verify_nathanson_sumset_spectra.py` constructs explicit deep tails for both the non-periodic subsemigroup $Y = \langle 3, 5 \rangle$ (success spectrum $X = \{1, 2, 4, 7\}$ in $h \le 7$, verifying both multi-digit and simplified two-element blocks $\{P, -(k-1)P\}$) and the singleton-intersection threshold $d = 4$ ($A = \{1\}$, verifying small elements of $h A_q$ equal $\{h\}$ for $h < 4$ and include $h - 4$ for $h \ge 4$), and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.
