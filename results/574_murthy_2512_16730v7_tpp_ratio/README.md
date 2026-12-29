# Sharp Triple Product Ratio for Finite Groups with a Cyclic Normal Subgroup of Prescribed Index (`arXiv:2512.16730v7`, Conjectures 1.3 & 5.1)

## Result Summary

This directory contains a complete refutation of **Conjecture 1.3** (index $2$, $\rho(G) \le 4/3$) and **Conjecture 5.1** (prime index $p$, $\rho(G) \le p^2/(2p - 1)$) of Sandeep R. Murthy, *A note on the triple product property for finite groups with abelian normal subgroups of prime index* (`arXiv:2512.16730v7`), together with Hedtke–Murthy's index-two subset Conjecture 7.6 (*Groups Complex. Cryptol.* **4** (2012)), and determines the exact supremum for every fixed integer index $q \ge 2$:

- **Exact Unattained Supremum Theorem:** For every integer $q \ge 2$,
  $$
  \sup\{\rho(G) : G \text{ finite},\; H \triangleleft G,\; H \text{ cyclic},\; [G : H] = q\} = q^2,
  $$
  the supremum is **never attained** by any finite group in the class, and it is already approached arbitrarily closely by split metacyclic groups $G = C_n \rtimes C_q$.
- **Strict Upper Bound (Arbitrary Abelian Normal Kernel & Quotient):** Partitioning any TPP triple $(S, T, U)$ into right-translated $H$-fibers $A_i g_i, B_j g_j, C_k g_k$ ($g_0 = 1$) gives $|A_i||B_j||C_k| \le |H|$ and hence $|S||T||U| \le q^3 |H| = q^2 |G|$. If equality held, every fiber would be nonempty and every signed-sum map onto $H$ surjective; choosing $g \notin H$ and solving $x' - y + z' = R(x - y') + z$ yields $(x' g) x^{-1} \cdot y' (y g)^{-1} \cdot z' z^{-1} = 1$ with cross-layer quotients, contradicting the TPP (without requiring splitting or cyclicity of $G/H$).
- **Cyclic Radix Shift Construction & Cyclic Carry Lemma:** For $M \ge 8$, $L = 2q$, $N = M^L - 1$, and $G = (\mathbb{Z}/N) \rtimes (\mathbb{Z}/q)$ with automorphism $r = M^2$, multiplying a base-$M$ word by $r$ rotates its two-row digit array by two modulo $L$. Coloring position $0$ by $B$, position $1$ by $C$, and all remaining $2q - 2$ positions by $A$ with trimmed alphabet $I = \{4, \ldots, M - 4\}$ ensures every nonzero layer shift $(d, l) \neq (0, 0)$ isolates a single signed digit $4 \le |v_j| \le M - 4$, which cannot be cancelled by bounded cyclic carries $|c_j| \le 3$ (proved via $c_j = \sum_{k=0}^{L-1} v_{j+1+k} M^k / (M^L - 1) \in \mathbb{Z}$, $M c_j - c_{j-1} = v_j$). This yields $\rho(G) \ge q^2 (M - 7)^{2q} / (M^{2q} - 1) \to q^2$ (and taking $M = 100q$ beats $q^2/(2q - 1)$ for every $q \ge 2$).
- **Explicit Order-$2590$ Index-$2$ Counterexample:** In $G = C_{1295} \rtimes C_2$ ($r = 36$, $36^2 \equiv 1 \pmod{1295}$), the sets $S = \{(a + 6b, i) : 2 \le a \le 5, 0 \le b \le 4, i \in \{0,1\}\}$, $T = \{(36c, i) : 0 \le c \le 4\}$, $U = \{(216h, i) : 1 \le h \le 5\}$ have sizes $(40, 10, 10)$, distinct right-quotient cardinalities $|Q(S)| = 55 + 400 = 455$, $|Q(T)| = 34$, $|Q(U)| = 34$, and exactly $4\,000$ diagonal solutions out of all $16\,000\,000$ ordered sextuples, proving $\rho(G) \ge 4000/2590 = 400/259 > 4/3$.

**Attribution & Scope:** The nonstrict upper bound $\rho(G) \le q^2$ (even for nonnormal abelian subgroups of index $q$) is Neumann (*LMS J. Comput. Math.* **14** (2011), Cor. 4.2), who also observed (p. 237) that the noncyclic wreath-product construction of Cohn–Kleinberg–Szegedy–Umans (FOCS 2005, Lem. 2.1) approaches $4$ at index two. The subgroup-triple bound $\rho_0(G) \le p^2/(2p - 1)$ (Murthy `2512.16730v7`, Thm. 4.1) and dihedral Conjecture 7.5 of Hedtke–Murthy are unaffected; our refutation concerns arbitrary subset triples $\rho(G)$ with a cyclic normal subgroup of arbitrary prescribed index $q \ge 2$.

## Contents

- [`proof.md`](proof.md): Self-contained proof of strictness $\rho(G) < q^2$ for arbitrary abelian normal kernels, the cyclic carry lemma, the general $q \ge 2$ cyclic-radix construction approaching $q^2$, and the explicit order-$2590$ index-$2$ counterexample.
- [`verify_murthy_tpp_ratio.py`](verify_murthy_tpp_ratio.py): Primary zero-dependency pure Python 3.9 exact verifier (order-$2590$ quotient-set and 4-digit cyclic-carry automaton check across `729` signed carry vectors, all `10,415` shift pairs for $q = 2 \dots 31$, nonsplit carry check in $Q_8$ and layer-sextuple tests across four groups, exact $\beta(G)$ on $D_6, D_8, D_{10}, D_{12}, Q_8, C_7 \rtimes C_3$, and `34/34` single-line physical mathematical mutation kills via `--mutate`).
- [`verify_blind_referee_murthy_tpp_ratio.py`](verify_blind_referee_murthy_tpp_ratio.py): Independent zero-shared-code clean-room Python 3.9 exact verifier (raw group-law multiplication check over all `16,000,000` ordered sextuples of $C_{1295} \rtimes C_2$ yielding exactly `4,000` diagonal solutions, direct group-law verification for $(q, M) \in \{(2, 8), (3, 9), (4, 9), (5, 8)\}$, `216` full carry automata, `2,869` shift pairs ($2 \le q \le 20$), `4,424` closing layer sextuples, `12,005` length-$4$ cyclic carry loops, exact $\beta$ recomputation on $S_3, D_8, Q_8, C_8, C_6$, first counterexample bases $M$ for primes $p \le 101$, and `28/28` single-line physical mathematical mutation kills across both modes = `56` child refusals via `--mutate`).

## Independent Exact Verification

Both verifiers use only the Python 3.9 standard library, share zero code, emit byte-identical stdout under `-B -S` and `-B -S -O`, and require no external packages or network access:

```bash
python -B -S verify_murthy_tpp_ratio.py
python -B -S -O verify_murthy_tpp_ratio.py
python -B -S verify_murthy_tpp_ratio.py --mutate
python -B -S -O verify_murthy_tpp_ratio.py --mutate

python -B -S verify_blind_referee_murthy_tpp_ratio.py
python -B -S -O verify_blind_referee_murthy_tpp_ratio.py
python -B -S verify_blind_referee_murthy_tpp_ratio.py --mutate
python -B -S -O verify_blind_referee_murthy_tpp_ratio.py --mutate
```

Verified on native Windows CPython 3.9 (both `-B -S` and `-B -S -O`, zero stderr, byte-identical stdout):

| Script | SHA-256 | Dual-Mode stdout SHA-256 | Mutation Kills |
| :-- | :-- | :-- | :-- |
| `verify_murthy_tpp_ratio.py` | `3e391fe6589241d271a4a2d7ca83a67fcd03b30fd9b994e0fa0cfd4579bbb14a` | `a785e5ae2ae3aeaf` (`--mutate`: `07a105574fa938fc`) | `34/34` |
| `verify_blind_referee_murthy_tpp_ratio.py` | `23617bfb15d3755ad9fbd039652ccc16ffdc05653703a6932b4c222708b92578` | `06dcd0b3eaa43256` (`--mutate`: `2a15fecb4b9863be`) | `28/28` |

Total single-line physical mutations killed across both independent verifiers: **`62/62`**.
