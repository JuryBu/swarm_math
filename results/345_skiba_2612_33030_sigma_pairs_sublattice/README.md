# Unconditional Negative Resolution of Skiba's Problem 5.4 (arXiv:2612.33030v1)

## Target Problem
- **Source**: Alexander N. Skiba, *On the Lattice of $\sigma_{\mathfrak{I}}$-pairs*, `arXiv:2612.33030v1` (submitted 20 December 2026, 16 pages; Definitions 1.1 and 1.3, Remark 1.2, Example 1.5 on pp. 2-3; Problem 5.4 on p. 15).
- **Problem 5.4**: Given a finite (soluble) group $G$ and a hereditary saturated formation $\mathfrak{F}$ such that the set $\mathcal{L}_{K,\mathfrak{F}}(G)$ of $K$-$\mathfrak{F}$-subnormal subgroups is a sublattice of $\mathcal{L}(G)$, must there exist a $\sigma_{\mathfrak{F}}$-pair such that $\mathcal{L}_{K,\mathfrak{F}}(G) = \mathcal{L}_{\sigma_{\mathfrak{F}}}(G)$?

## Main Results
1. **Quantifier Clarification & Soluble Two-Prime Dichotomy (Proposition 1)**: Distinguishes the substantive **free-pair reading** (any admissible pair $(\mathfrak{I}, \sigma)$ with complete class $\mathfrak{I}$ and $\sigma_0 = \pi(\mathfrak{I})$) from the literal same-symbol reading ($\mathfrak{I} = \mathfrak{F}$). For every finite soluble group $G$ with $|\pi(G)| = 2$, representability by an admissible pair holds if and only if $\mathcal{L}_{K,\mathfrak{F}}(G) \in \{\mathrm{SN}(G), \mathcal{L}(G)\}$.
2. **Four Infinite Counterexample Families (Section 3)**: Constructs four infinite families of finite soluble counterexamples under the free-pair reading, with concrete smallest witnesses:
   - **Family 0** (explicit hereditary saturated local formation $\mathfrak{F} = LF(f)$): $F_{20} = C_5 \rtimes C_4$ (order **$20$**);
   - **Family 1** ($q$-nilpotent formation $\mathfrak{N}_q$): $S_4$ with $\mathfrak{N}_3$ (order **$24$**);
   - **Family 2** (supersoluble formation $\mathfrak{U}$): $\mathbb{F}_3^2 \rtimes C_4 \cong \mathrm{SmallGroup}(36, 9)$ (order **$36$**);
   - **Family 3** (dual-sided non-degenerate $\mathfrak{U}$, $\ge 2$ ambient maximal subgroups): $A_4 \times S_3$ (order **$72$**, `5` ambient maximals).
3. **Exact Sharp Minimal Orders `(20, 24, 36, 72)` (Theorems 1-3)**: Proves all four minimal orders are sharp under the free-pair reading via theoretical chief-factor reductions plus exact subgroup-lattice and partition verification over `166` finite groups (`14` non-nilpotent groups of order $\le 23$ and all `112` groups across orders `{12, 24, 36, 48, 56, 60}`, using right-regular generators from GAP SmallGroups 1.5.4 / GAP 4.14.0 solely as catalog input).

## Files
- `proof.md`: Complete proof with exact primary-source references, quantifier separation, chief-factor arithmetic bounds, and exhaustive census table.
- `verify_skiba_p54.py`: Self-contained pure Python 3.9+ stdlib-only exact verifier (zero floats, zero bare `assert`, pure 7-bit ASCII, pure LF, `<=115` cols, zero `/`, `\`, `**`). Independently rebuilds all `166` multiplication tables from embedded URL-safe base64 generator data (SHA-256 verified), reconstructs all `4` explicit witnesses from arithmetic/permutation formulas, verifies all `6` non-representable $\mathfrak{U}$-rows, `42` $\mathfrak{N}_p$ checks, `3` Frattini lifts, `8` targeted reference controls, and `10/10` true-source physical mutants under both normal and `-O` modes.

## Verification
```sh
python -B -S verify_skiba_p54.py
python -B -S -O verify_skiba_p54.py
```
Both runs exit `0` with identical byte-for-byte stdout and `10/10` physical mutants killed.
