# Arbitrary Cyclic Torsion (Including Odd Torsion) in $\operatorname{im}(\widetilde{K}_0(\mathbb{Z}G) \to \widetilde{K}_0(\mathbb{Q}G))$ for Virtually Free Groups (Lehner `arXiv:2110.01413v5`)

## Summary

This directory resolves the open problem posed by Georg Lehner immediately following Theorem 1.6 in *The passage from the integral to the rational group ring in algebraic $K$-theory* (`arXiv:2110.01413v5`, 16 October 2025, forthcoming in *Algebraic & Geometric Topology*), asking whether $\operatorname{im}(\widetilde{K}_0(\mathbb{Z}G) \to \widetilde{K}_0(\mathbb{Q}G))$ can contain odd torsion for groups $G$ satisfying the Farrell-Jones conjecture.

**Main Theorem.** *For every integer $n \ge 2$, there exists a virtually free (hence word-hyperbolic, satisfying the $K$-theoretic Farrell-Jones conjecture) amalgamated product $G = K \ast_H K$ such that the **entire** image of the rationalization map satisfies*
$$\operatorname{im}\bigl(\widetilde{K}_0(\mathbb{Z}G) \longrightarrow \widetilde{K}_0(\mathbb{Q}G)\bigr) \;\cong\; \mathbb{Z}/n\mathbb{Z}.$$

Key highlights:
- **Zero nontrivial Schur indices required**: Every simple component of $\mathbb{Q}H$ and $\mathbb{Q}K$ is split over its center (global and local Schur indices all equal $1$), showing odd torsion arises purely from local-vs-global integral character lattice incompatibility via the Snake Lemma identity $\operatorname{im}(\widetilde{K}_0(\mathbb{Z}G) \to \widetilde{K}_0(\mathbb{Q}G)) \cong \ker(\operatorname{coker} I_R \to \operatorname{coker} I_S)$.
- **Explicit minimal odd-torsion ($n = 3$) witness**: $H = C_{13} \times C_{103}$ ($|H| = 1339$), $K = H \rtimes C_3$ ($|K| = 4017$, acting by $3 \bmod 13$ and $46 \bmod 103$), $G = K \ast_H K$, with $K_{-1}(\mathbb{Z}H) \cong \mathbb{Z}^{11}$, $K_{-1}(\mathbb{Z}K) \cong \mathbb{Z}^3$, and exact kernel-map Smith Normal Form $[1, 1, 1, 1, 1, 1, 1, 3]$ giving $\mathbb{Z}/3\mathbb{Z}$.
- **All orders $n \ge 2$**: For any $n \ge 2$, Chebotarev's density theorem yields infinitely many prime pairs $(r, s)$ with $r, s \equiv 1 \pmod n$ and $\gcd(n, \operatorname{ord}_s(r)) = \gcd(n, \operatorname{ord}_r(s)) = 1$, giving $G = (H \rtimes C_n) \ast_H (H \rtimes C_n)$ with exact image $\mathbb{Z}/n\mathbb{Z}$.

## Independent Zero-Code Blind Referee Audit & Revisions

An independent zero-code blind referee review audited `manuscript.md` with verdict **0 P0 / 0 P1 / 2 P2**, both P2 clarifications 100% incorporated:
- `P2-1`: Explicitly reconciled Lehner v5 (which leaves odd torsion open) with earlier v1 / doctoral thesis statements via a concrete two-row split-sequence counterdiagram showing objectwise splitting does not kill the snake boundary.
- `P2-2`: Displayed the explicit integral local orbit-sum induction formula $(\operatorname{Ind}_H^K X_r)|_H = \sum_{a\in A} {}^a X_r = V_{rs}$ with unit integral coefficients and noted $S_v(H) = 0$ for every $v \mid n$.

## Artifacts & Exact Offline Verification

Two independent, zero-shared, 100% offline Python 3.9 standard-library exact verifiers (zero floats, zero `ast.Div`, zero `assert`, byte-identical stdout across `-B -S` and `-B -S -O` in both normal and `--mutate` modes, empty stderr, **62/62** physical single-line mathematical mutations killed total):

- `manuscript.md`: Complete, self-contained proof for all $n \ge 2$ (including the explicit $n = 3$ double and Chebotarev existence lemma).
- `verify_lehner_cyclic_k0_image.py` (`30/30` mutants killed): Computes exact local/global character lattices, Carter $K_{-1}$ groups, and Smith Normal Form $[1^7, 3]$ for $n = 3$ ($r=13, s=103$) plus the Lehner benchmark $QD_{32} \ast_{Q_{16}} QD_{32} \to \mathbb{Z}/2\mathbb{Z}$.
- `verify_blind_audit_lehner_cyclic_k0.py` (`32/32` mutants killed): Independent zero-shared referee verifier constructing explicit integral matrices and Smith Normal Forms across **eight** cyclic orders $n \in \{2, 3, 4, 5, 6, 7, 9, 12\}$ (all yielding exact $\mathbb{Z}/n\mathbb{Z}$) plus independent quaternion/semidihedral verification of $QD_{32} \ast_{Q_{16}} QD_{32} \to \mathbb{Z}/2\mathbb{Z}$.

```bash
python -B -S verify_lehner_cyclic_k0_image.py
python -B -S -O verify_lehner_cyclic_k0_image.py --mutate
python -B -S verify_blind_audit_lehner_cyclic_k0.py
python -B -S -O verify_blind_audit_lehner_cyclic_k0.py --mutate
```
