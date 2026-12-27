# Reversibility of the Gaps in a Finite Elastic Particle Cloud (Menshikov–Popov–Wade `arXiv:2509.08430v2`, Problem 5.2)

## Abstract

Consider $N \ge 3$ ordered continuous-time nearest-neighbour walkers on $\mathbb{Z}$ with arbitrary positive masses $m_i > 0$ and intrinsic jump rates $a_i, b_i \ge 0$, where at each occupied site the leftmost particle carries all leftward momentum and the rightmost carries all rightward momentum (Menshikov, Popov, and Wade, `arXiv:2509.08430v2`, Problem 5.2). For the nonfrozen stable cloud, the literal answer for unmodified ordinary product-geometric gap probabilities is **negative**: no reversible ordinary geometric probability exists unless all rates vanish ($a_i = b_i = 0$). Extending to **face-modified geometric laws** depending on the set of vanishing gaps, a reversible probability exists in the nonfrozen case if and only if the intrinsic momenta $A_i = m_i a_i$ and $B_i = m_i b_i$ are opposite orderings of a single geometric progression, $A_i = K t^{i-1}$ and $B_i = K t^{N-i}$ with $K > 0$ and $t > 1$. In this case the unique invariant measure up to scale is a geometric gap weight multiplied by a product of reciprocal $q$-factorials $1/[|I|]_t!$ over maximal stacks $I$. Under strictly positive rates, this family exhausts *all* reversible measures without assuming any geometric ansatz; for reducible chains with mixed zero rates, the classification governs unions of whole faces and does not classify reversible laws on thin finite closed classes. The local reciprocal $q$-factorial stack weight is a known occupancy factor in zero-range and $q$-boson models (Povolotsky 2004; van Diejen and Emsiz 2014), whereas the present theorem establishes the necessary reversed-momentum locus, rank-dependent gap tilt, normalizability equivalence, and sharp cycle obstructions for the MPW elastic cloud.

## 1. Chain and Conventions

Let $N \ge 3$, $m_i > 0$, and $a_i, b_i \ge 0$. Write
$$
 A_i = m_i a_i, \qquad B_i = m_i b_i, \qquad
 A_{l:r} = \sum_{j=l}^r A_j, \qquad B_{l:r} = \sum_{j=l}^r B_j.
$$
The state of interest is the gap vector $g_j = x_{j+1} - x_j$ ($1 \le j \le N-1$) for ordered positions $x_1 \le \cdots \le x_N$ in $\mathbb{Z}$, not the absolute position. Write $e_0 = e_N = 0$; the other $e_j$ are the standard basis of $\mathbb{Z}^{N-1}$. Set $d_i = e_{i-1} - e_i$. Every maximal stack (maximal block of coincident coordinates) $[l, r]$ contributes precisely
$$
 q(g, g - d_l) = A_{l:r} / m_l, \qquad q(g, g + d_r) = B_{l:r} / m_r. \tag{1}
$$
All other off-diagonal rates vanish; the diagonal is minus the escape rate. The $2N$ possible signed increments are distinct for $N \ge 3$, so every positive transition has a unique reverse label. At the corner $g = 0$ only $-d_1$ and $d_N$ occur. The escape rate is uniformly bounded for fixed parameters, so detailed balance for a probability implies stationarity (e.g., by uniformization).

Call $w(g) = C \prod_{j<N} \rho_j^{g_j}$ an **ordinary geometric product**, and call
$$
 w(g) = c(S(g)) \prod_{j<N} \rho_j^{g_j}, \qquad S(g) = \{j : g_j = 0\}, \tag{2}
$$
a **face-modified geometric weight**. The latter is not, in general, a product of independent one-coordinate distributions. Unless called a probability, a measure need only have finite individual weights. The full-support case has $c > 0, \rho_j > 0$. We also allow zero face coefficients or zero ratios, with $0^0 = 1$; we exclude the identically zero measure. A face of positive mass is then positive at every point of that face, since vanishing ratios can equivalently be absorbed into discarded faces. Rates are not assumed strictly positive unless explicitly stated.

## 2. Classification

**Theorem.** For the chain (1) with $N \ge 3$ and arbitrary positive masses $m_1, \dots, m_N > 0$:

1. *Unmodified ordinary geometric products (literal negative resolution).* A reversible ordinary geometric probability exists if and only if the chain is frozen ($a_i = b_i = 0$ for all $i$). The same classification holds for nonzero ordinary geometric measures without requiring finite total mass.
2. *Face-modified geometric laws.* A reversible face-modified geometric probability (2) exists if and only if the chain is frozen or there are $K > 0$ and $t > 1$ such that
$$
 A_i = K t^{i-1}, \qquad B_i = K t^{N-i} \qquad (1 \le i \le N). \tag{3}
$$
   For a nonzero reversible face-modified geometric measure without normalization, replace $t > 1$ by $t > 0$.
3. *Explicit invariant measure and exhaustion under strictly positive rates.* In the nonfrozen case such a measure is unique up to scale. Writing $[s]_t = 1 + t + \cdots + t^{s-1}$ and $[h]_t! = \prod_{s=1}^h [s]_t$ (with $[0]_t! = 1$), the weight is
$$
 w(g) = \left(\prod_{j=1}^{N-1} t^{-j(N-j)g_j}\right)
 \prod_{I\text{ maximal stack at }g} \frac{1}{[|I|]_t!}. \tag{4}
$$
   Moreover, whenever **all intrinsic rates are strictly positive** ($a_i, b_i > 0$ for all $i$), condition (3) with $t > 0$ characterizes reversibility among **all** nonzero measures (and $t > 1$ among all probability measures) without initially postulating (2).

For equal masses, (3) says that the rates are reversed copies of one geometric progression; for unequal masses, it is the intrinsic momenta $A_i = m_i a_i, B_i = m_i b_i$ that satisfy (3). In the frozen case every probability measure is trivially invariant and reversible; uniqueness and irreducible positive recurrence are not claimed there.

### Why Zero Rates Do Not Supply Missing Whole-Face Geometric Families

Suppose that a nonzero reversible measure has support equal to a union of whole faces, as in (2). A positive-weight state cannot jump to a zero-weight state. Pick a supported face with the largest number of distinct occupied sites, and represent it with all nonzero gaps at least three. A nonsingleton stack therein cannot contain any active label (one with at least one positive intrinsic rate): otherwise a positive outward rate in (1) splits this stack into two occupied sites, contradicting maximality. Hence every active label is a singleton. Its jump to an empty neighbouring site leaves it a singleton, so detailed balance and uniqueness of the opposite increment force both of its intrinsic rates to be positive.

If some but not all labels are active, an interface between active and inactive labels separates an active singleton from an all-inactive stack. Within the same face place those two sites at distance one, keeping all other nonzero gaps at least three. The active singleton can jump into the inactive stack; in the resulting positive-weight stack, the inactive extreme opposite the joining particle can now jump outward with strictly positive rate, since the active label supplies momentum in both directions. Its destination is empty (the outer gap is at least three, or unbounded), leaving an isolated inactive label whose reverse rate is zero, contradicting detailed balance. Thus either all rates vanish or all $a_i, b_i > 0$.

*Necessity of the strictly-positive-rate qualifier for arbitrary measures.* The preceding argument governs unions of whole faces and does not assert a classification of reversible laws on arbitrary thin supports of reducible chains. For example, at $N = 3$ with unit masses and only $b_1 = a_3 = 1$ positive, the finite closed class $\{(0, 0), (1, 0), (0, 1)\}$ transitions pairwise at rate $1$ with no exit, so its uniform distribution is reversible and stationary; its axis portions terminate at distance $1$ and do not form whole faces, so it lies outside (2) and demonstrates that the strictly-positive-rate qualifier cannot be dropped from Part 3.

With all rates strictly positive the gap chain is irreducible: in an ordered representative one may transport particles $2, \dots, N$ leftward in label order to $x_1$ and reverse the path step by step. Hence any nonzero reversible measure is strictly positive everywhere and unique up to scale.

## 3. Necessary Cycles

On any closed path, detailed balance equates the forward and reverse rate products. Starting with all gaps equal to three and moving particles $1, 2, \dots, N$ right by one unit in turn gives a closed loop of length $N$ in gap space with no collisions and no repeated intermediate vertices. Canceling $\prod_i m_i$ yields
$$
 \prod_{i=1}^N B_i = \prod_{i=1}^N A_i. \tag{5}
$$
At $N = 3$ this is an interior triangle; for $N > 3$ the analogous translation test has length $N$. On any interior right step the required weight ratio is $B_i / A_i$.

Next form an isolated stack $[l, r]$ ($l < r$) with all remaining gaps at least three. Move $l$ one unit left and $r$ one unit right, in either order. These two paths and their reversals form a four-cycle of four distinct gap states (anchored by a third unchanged rank). Both reverse steps have singleton departure momenta $B_l, A_r$, and mass denominators cancel, yielding
$$
 A_{l:r} B_{l+1:r} = B_{l:r} A_{l:r-1},
 \qquad\text{equivalently}\qquad
 A_r B_{l+1:r} = B_l A_{l:r-1}. \tag{6}
$$
Two-particle stacks $[i, i+1]$ give $A_{i+1} B_{i+1} = A_i B_i =: H$ for all $i$. Three-particle stacks $[i, i+2]$ (including the full system when $N = 3$) then give $A_{i+2}(H/A_{i+1} + H/A_{i+2}) = (H/A_i)(A_i + A_{i+1})$, i.e.,
$$
 A_{i+1}^2 = A_i A_{i+2}. \tag{7}
$$
Thus $A_i = K t^{i-1}$ and $B_i = (H/K) t^{1-i}$ for some $K, t > 0$, and (5) forces $H = K^2 t^{N-1}$, establishing (3).

For comparison, the boundary triangle $(1,1) \to (0,2) \to (0,1) \to (1,1)$ in [1, Fig. 5] has forward product $a_2 a_3 A_{1:2} / m_1$ and reverse product $b_1 b_3 B_{1:2} / m_2$; under (5) this reduces to $A_1 B_1 = A_2 B_2$, and reflection gives $A_2 B_2 = A_3 B_3$. Neither boundary triangle tests a three-particle stack.

## 4. All Transitions, All Cycles, and Normalization

Consider any right step of label $i$ from a departure stack $[i-h+1, i]$ of size $h \ge 1$ into a target stack of size $k \ge 0$ (forming $[i, i+k]$ after the jump). Under (3),
$$
 \frac{q(g, g + d_i)}{q(g + d_i, g)}
 = \frac{B_{i-h+1:i}}{A_{i:i+k}}
 = \frac{B_i}{A_i} \frac{[h]_t}{[k+1]_t}. \tag{8}
$$
In (4), the geometric factor changes by $t^{N+1-2i} = B_i / A_i$ (with fictitious end ratios equal to $1$), while the factorial factor changes by $[h]_t / [k+1]_t$ across all four transition classes: isolated-to-empty ($h=1, k=0$), isolated-to-stack ($h=1, k \ge 1$), peel-to-empty ($h \ge 2, k=0$), and simultaneous peel-and-merge at distance $1$ ($h \ge 2, k \ge 1$), including the completely coincident corner. Reciprocating (8) covers every left step. Multiplying along any closed path telescopes, proving sufficiency of (5) and the two- and three-stack instances of (6) for *every* cycle without invoking a cycle-basis assumption.

For necessity against an unmodified ordinary geometric product, bulk right steps force $\rho_{i-1}/\rho_i = B_i / A_i$ (with $\rho_0 = \rho_N = 1$), whereas peeling the right particle of an isolated two-stack into an empty site gives the same gap increment $d_i$ with strictly larger rate ratio $(B_{i-1} + B_i)/A_i > B_i / A_i$. Even independent single-coordinate zero multipliers cannot reproduce (4): a pair carries factor $1/[2]_t$, whereas a triple carries $1/([2]_t [3]_t) \ne 1/[2]_t^2$.

Since there are finitely many strictly positive face coefficients $F(S) = \prod_{I} 1/[|I|]_t!$, formula (4) has finite total mass if and only if $\rho_j = t^{-j(N-j)} < 1$ for all $1 \le j \le N-1$, i.e., $t > 1$, with partition function
$$
 Z = \sum_{S \subseteq \{1, \dots, N-1\}} F(S) \prod_{j \notin S} \frac{\rho_j}{1 - \rho_j}.
$$
At $t \le 1$, detailed balance still holds as an infinite measure, showing that normalizability is not detected by Kolmogorov cycles. Moreover, under (3) the total intrinsic momentum drift is $U_N = 0$ and the proper prefix sums satisfy $-U_j = \sum_{i=1}^j (B_i - A_i) = K [j]_t (t^{N-j} - 1)$, matching the strict mass-weighted prefix stability criterion of [1, Theorem 1.3 and Corollary 1.5] precisely when $t > 1$. Individual velocities $u_i = b_i - a_i$ need not be strictly decreasing: for $N = 4, K = 1, t = 2, m = (100, 1, 1, 1)$, the velocities are $(7/100, 2, -2, -7)$ yet (4) is a normalizable reversible gap probability.

## 5. Sharpness and Comparison with Two Particles

The algebraic conditions (5), pairwise equality in (6), and curvature (7) are mutually independent at every $N \ge 3$ and arbitrary positive masses (set $a_i = A_i/m_i, b_i = B_i/m_i$):
- $A_i = 1, B_i = 2$ violates only (5) (ratio $2^N$);
- $A_i = 1$, $B_i = 2^{N-k}$ ($i \le k$) and $2^{-k}$ ($i > k$) satisfies (5) and (7) while violating only the two-stack square $[k, k+1]$;
- $v_i = \max(0, i - k - 1)$, $s = \sum_i v_i$, $A_i = 2^{N v_i - s}$, $B_i = 1/A_i$ satisfies (5) and $A_i B_i = 1$ while violating only the three-stack curvature equation at $k$.
Explicitly, at $N = 3$ with unit masses and $A = (1, 2, 1/2), B = (1, 1/2, 2)$, both bulk products equal $1$ and all $A_i B_i = 1$, yet the three-stack corner square has products $35/8 \ne 21/4$.

At $N = 2$ the two labels induce parallel gap increments whose rates sum, so the classification above does not apply. With $\lambda = a_1 + b_2$, $\mu = b_1 + a_2$, and $\lambda_0 = A_{1:2}/m_1 + B_{1:2}/m_2$, for $0 \le \lambda < \mu$ and $r = \lambda/\mu$ (with $0^0 = 1$) the normalized stationary law is $\pi_0 = (\mu - \lambda)/(\mu - \lambda + \lambda_0)$, $\pi_k = \pi_0 (\lambda_0/\mu) r^{k-1}$ ($k \ge 1$), specializing at equal masses to $\lambda_0 = \lambda + \mu$ as in [1, §5.2].

## Priority & Attribution Note

- **Attribution of the local reciprocal $q$-factorial occupancy weight**: The single-site stationary factor $1/[n]_q!$ associated with hopping rate $[n]_q$ predates this work—it appears in Povolotsky [2, Eqs. (1), (2), (20)] for totally asymmetric zero-range processes on a ring and as a product over occupied integer sites in van Diejen and Emsiz [3, Eq. (6.2b)] for the infinite-lattice $q$-boson system. We explicitly attribute that local occupancy factor to [2, 3]; the contribution here is deriving the reversed-momentum locus (3), the rank-dependent geometric gap tilt, the whole-face degenerate-support lemma, the sharp cycle obstructions, and the complete classification for the MPW elastic particle cloud [1, Problem 5.2].
- **Independent Verification**: `verify_mpw_2509_08430_elastic_particles.py` runs under pure Python 3.9 standard library (`-B -S` and `-B -S -O`, byte-identical output, zero floats) and verifies exact rational detailed balance across all four transition classes (including unequal masses and simultaneous peel-and-merge), necessity and sharpness witnesses, and `28/28` physical source-level semantic mutations (`--mutations`).

## References

1. M. Menshikov, S. Popov, and A. Wade, *One-Dimensional Particle Clouds with Elastic Collisions*, *Journal of Statistical Physics* **193**(10) (2026), article 153, DOI `10.1007/s10955-026-03700-4`; preprint `arXiv:2509.08430v2` (2026), Section 1 and Problem 5.2.
2. A. M. Povolotsky, *Bethe ansatz solution of zero-range process with nonuniform stationary state*, *Physical Review E* **69**(6) (2004), 061109, DOI `10.1103/PhysRevE.69.061109` (`arXiv:cond-mat/0401249`).
3. J. F. van Diejen and E. Emsiz, *Diagonalization of the infinite $q$-boson system*, *Journal of Functional Analysis* **266**(9) (2014), 5801–5817, DOI `10.1016/j.jfa.2014.01.021` (`arXiv:1308.2237`).
