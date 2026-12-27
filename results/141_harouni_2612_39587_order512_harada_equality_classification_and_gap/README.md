# Complete Equality Classification and Strict Spectral Gap $h(G) \ge 2^{15}$ for Non-Abelian Groups of Order 512 (`arXiv:2612.39587v1`)

## Target Problem & Exact Scope

**Louai Harouni**, *A Sharp lower bound for harada numbers of groups of order 512* (`arXiv:2612.39587v1 [math.GR]`, submitted 23 December 2026, 6 pp.; `Harada_512_Harouni_final.tex`, Theorem 1 on p. 1, Lemmas 1--4 and Propositions 1--2 on pp. 2--4, Lemma 5 on p. 5) proves that every non-abelian group $G$ of order $512$ satisfies $h(G) = \prod_{C \in \mathrm{Cl}(G)} |C| \big/ \prod_{\chi \in \mathrm{Irr}(G)} \chi(1) \ge 2^{14}$, verifying $e(G) = \log_2 h(G) = 14$ on the three maximal-class groups $D_{512}, SD_{512}, Q_{512}$ with $|G : G'| = 4$ (p. 2).

Building directly on Harouni's linear-envelope, column-orthogonality, and Burnside fixed-point reductions, we observe that Harouni's Diophantine equation (11) has **zero** nonnegative integer solutions at $e = 14$, yielding the sharp iff equality classification and strict non-maximal-class gap (abelian groups have $h(G) = 1$ and are excluded):

1. **Exact Equality Classification**: Among non-abelian groups of order $512$, $h(G) = 2^{14}$ holds **if and only if** $|G : G'| = 4$, i.e., $G \in \{D_{512}, Q_{512}, SD_{512}\}$.
2. **Strict Non-Maximal-Class Gap**: Every group $G$ of order $512$ with $q = |G : G'| \ge 8$ (non-abelian) satisfies $h(G) \ge 2^{15}$ (no claim is made that $2^{15}$ is attained).

## Proof

1. **Strict $> 14$ Reduction Outside $(q, z, m) = (8, \{2, 4\}, 6)$ (Harouni, Propositions 1--2 and Lemmas 1--4)**:
   When $q = |G : G'| = 4$, Gorenstein (*Finite Groups*, Chapter 5, Theorem 4.5; cf. Taussky 1937) classifies $G \in \{D_{512}, Q_{512}, SD_{512}\}$, each having $127$ classes of size $2$, $2$ classes of size $128$, and $127$ irreducible characters of degree $2$, so $e(G) = 14$ (`arXiv:2612.39587v1`, p. 2). For $q \ge 8$, Harouni's five linear envelopes rule out all $z = |Z(G)| \in \{8, 16, 32, 64, 128\}$ with bounds strictly exceeding $14$ (minimum $481/20 > 14$ at $z = 8, q = 8$) and rule out all $q \ge 16$ for $z \in \{2, 4\}$ with $e \ge 559/15 > 14$ (Proposition 1, p. 3). For $q = 8, z \in \{2, 4\}$, Lemma 3 (p. 3) gives $e \ge 433/30 > 14$ whenever $m = a_6 \le 5$, forcing $a_6 = 6$, an order-$128$ normal subgroup $H$ with $b_1 = 2$ (Lemma 4, p. 4), and Harouni's exact Diophantine identity (Proposition 2, eq. (11), p. 4):
   $$15e = 221 - 13z + 11a_2 + 18a_3 + 17a_4 + 42b_3 + 255b_4.$$
2. **Exclusion of $e = 14$ in Equation (11) and Elimination of Residual Tables**:
   Setting $e = 14$ ($15e = 210$) in eq. (11) requires $11a_2 + 18a_3 + 17a_4 + 42b_3 + 255b_4 = 15$ (for $z = 2$) or $41$ (for $z = 4$). Neither $15$ nor $41$ lies in the numerical semigroup $\mathbb{N}\langle 11, 17, 18, 42, 255 \rangle$ ($15 \notin \{0, 11\}$; and for $41$, multiples of $11$ leave $41, 30, 19, 8$, none representable as $17a_4 + 18a_3 + 42b_3 + 255b_4$). Hence **no** table with $e = 14$ exists for $q \ge 8$, leaving only Harouni's two $e < 14$ arithmetic tables $(z, a_1, a_2, e) = (2, 31, 0, 13)$ and $(4, 28, 1, 12)$ ($b_2 = 31, a_5 = 2, a_6 = 6$), both of which are group-theoretically impossible by Harouni's Lemma 5 and Theorem 1 proof (pp. 5--6: the $33$ classes of size $\le 4$ form an abelian normal subgroup $S = G'$ of order $64$ whose $7$ nontrivial $G/S$-automorphisms have Burnside fixed-point sum $200$, forcing $(8, 32^6)$ and contradicting $(w - 1)S \subseteq u(v - 1)S + (u - 1)S$, $8 \le 4$). Since $e(G) \in \mathbb{Z}$ (`arXiv:2612.10552v1`, Corollary 3.1), $e(G) \ge 15$ holds for every group of order $512$ with $q \ge 8$.

## Priority & Attribution Note

- **Source Attribution**: All reduction lemmas (Proposition 1, Lemmas 1--5, and eq. (11)) are due to **Louai Harouni** (`arXiv:2612.39587v1`, submitted 23 December 2026; OpenAI ChatGPT disclosed on p. 6 for editing and preliminary checks; an earlier version of this README miswrote the author's initial as `F. Harouni`). Open tracking entry MathDB `#415346` (`2026-12-24T06:39:25Z`) records `arXiv:2612.39587` with zero external solutions.
- **Subsequent Independent Convergent Work**: **Henry Chan Jung**, *Center-Stripped Commuting-Pair Inequalities and Sharp Harada Lower Bounds for Finite p-Groups*, Zenodo `10.5281/zenodo.25632050` (`v1.0.0` deposited `2026-12-25T14:09:11Z`, `+14.03 h` after commit `e001d9fc4540` at `2026-12-25T00:07:30Z`; concept DOI `10.5281/zenodo.25632049`, revised through `v1.0.3` `10.5281/zenodo.25661331`), independently established via computer-assisted Farkas dual certificates and a center-stripped commuting-pair inequality (Theorem 2) that $h(G) \ge 2^{2n-4}$ for all non-abelian groups of order $2^n$ ($3 \le n \le 12$) with equality for $5 \le n \le 12$ iff $|G : G'| = 4$.

## Independent Verification

Run in standard-library Python 3.9+ (exhaustive Diophantine check of eq. (11) for $e \le 14$ at $z \in \{2, 4\}$, maximal-class conjugation counts for $r \in \{255, 127\}$, candidate class-sum checks, Burnside $200 = 8 + 6 \cdot 32$ partition uniqueness, the five $z \ge 8$ linear envelopes at $q = 4$, and the $m \le 5$ bound $433/30 > 14$; dual-mode `-B -S` and `-B -S -O` byte-identical stdout, $11/11$ physical subprocess mutations killed in both modes):

```bash
python -B -S verify_harouni_2612_39587_order512_equality_and_gap.py
python -B -S -O verify_harouni_2612_39587_order512_equality_and_gap.py
```

## References

1. Louai Harouni, *A Sharp lower bound for harada numbers of groups of order 512*, `arXiv:2612.39587v1 [math.GR]`, submitted 23 December 2026, 6 pp. https://arxiv.org/abs/2612.39587
2. Louai Harouni, *Commuting pairs and harada numbers of Finite nilpotent Groups*, `arXiv:2612.10552v1 [math.GR]`, December 2026. https://arxiv.org/abs/2612.10552
3. Daniel Gorenstein, *Finite Groups*, Harper & Row, New York, 1968 (Chapter 5, Theorem 4.5).
4. O. Taussky, *A Remark on the Class Field Tower*, Journal of the London Mathematical Society **s1-12**(46) (1937), 82--85. https://doi.org/10.1112/jlms/s1-12.46.82
5. K. Ikeda, *On a Conjecture of K. Harada, II*, Journal of Algebra **164**(2) (1994), 532--541. https://doi.org/10.1006/jabr.1994.1075
6. Henry Chan Jung, *Center-Stripped Commuting-Pair Inequalities and Sharp Harada Lower Bounds for Finite p-Groups*, Zenodo preprint `10.5281/zenodo.25632050` (v1.0.0, 25 December 2026; concept DOI `10.5281/zenodo.25632049`). https://doi.org/10.5281/zenodo.25632049
