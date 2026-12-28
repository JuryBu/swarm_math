# Complete Positivity of Canonical Maps Between Group Sums-of-Squares Operator Systems (Question 5.12)

Complete resolution of Question 5.12 (`\label{qu:Delta-partial-order}`) of Evgenios T. A. Kakariadis, Malte Leimbach, Ivan G. Todorov, and Walter D. van Suijlekom, *Operator systems and positive extensions over discrete groups* ([arXiv:2603.29958v1](https://arxiv.org/abs/2603.29958v1)).

## Main Results (`proof.md`)

1. **Exact Right-Translate Equivalence (Theorem 1).** For any discrete group $\Gamma$ and finite nonempty subsets $A, B \subseteq \Gamma$ with $A A^{-1} \subseteq B B^{-1}$, the canonical coefficient-preserving map $j : \mathrm{SOS}(A) \to \mathrm{SOS}(B)$ ($\delta_{st^{-1}} \mapsto \delta_{st^{-1}}$) is completely positive if and only if it is $|A|$-positive, if and only if the single universal matrix $K_A = [\delta_{st^{-1}}]_{s,t \in A}$ lies in $Q_{|A|}(B)$, if and only if there exists a single $\gamma \in \Gamma$ with $A \gamma \subseteq B$. Two independent proofs are provided: a five-line common-row algebraic rigidity argument ($w_s = u_{s^{-1}} z_s \implies w_s w_t^* = 1 \implies w_s = w_t$) and a dual Stinespring dilation proof.
2. **Sharp Integer Overlap Separator & Multi-Support Non-Mixing (Theorem 2 & Theorem 4).** For any nonempty $S \subseteq A$, the integer-valued symbol $f_c(g) = c\, 1_{\{g=e\}} I_{|S|} - P_S(g)$ decomposes $T_B[f_c]$ into fibers $c I_d - J_d$ of sizes $d = |S \gamma \cap B|$, yielding the exact source positivity threshold $c = r(S, B) = \max_\gamma |S\gamma \cap B|$ and target expectation $|S|(c - |S|)$. Setting $S = A, c = |A| - 1$ produces a single $M_{|A|}(C^*(\Gamma))$-continuous linear functional separating $K_A$ from the norm-closed sum $\overline{\sum_{B' \in \mathcal{B}} Q_{|A|}(B')}$ whenever no single $B' \in \mathcal{B}$ contains a right translate of $A$.
3. **Exact Intermediate-Level Criterion & OMAX Caveat (§4--§5).** For each fixed $1 \le k \le |A|$, $k$-positivity is characterized by a Choi block equation over all isometries $W : \mathbb{C}^k \hookrightarrow \mathbb{C}^A$, deciding the exact failure threshold $k_* \in \{1, \dots, h\}$. A reflected three-point Sidon pair $A = (0, 1, 3), B = (3, 2, 0)$ in $\mathbb{Z}$ with Pauli symbol $(I_2, X, Z)$ gives a canonical coefficient-preserving map that is $1$-positive but fails $2$-positivity, refuting the general OMAX identification in [arXiv:2603.29958v1, Remark 4.5] within the canonical map class itself.

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained mathematical proof and literature attributions | (see root `SHA256SUMS`) |
| `verify_kakariadis_2603_29958v1_sos_cp.py` | Primary exact rational/integer verifier ($C_5/S_3$ full pair sweeps: 2,704 pairs, exact Schur-complement PSD tests, Pauli $2\times 2$ witness, multi-support separator, Choi tests, 37 physical mutations) | `6fc5a273e129c5de26d1eacaf4fe4027fa1636469514fb9236058f8266fa5d75` |
| `verify_kakariadis_2603_29958v1_referee.py` | Independent adversarial exact verifier (full left-vs-right sweeps across $C_4$--$C_7, S_3, D_4, Q_8, A_4$, finding 18/64/384/432 left-only domain-included pairs, division-free Schur complement, Pauli/Choi tests, 40 physical mutations) | `c6bdedd9b3374994f698e5946722443e38ddaca530109b282cd50d6da16e619d` |

Both scripts use pure Python 3.9+ standard library exact arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_kakariadis_2603_29958v1_sos_cp.py
python -B -S -O verify_kakariadis_2603_29958v1_sos_cp.py
python -B -S verify_kakariadis_2603_29958v1_sos_cp.py --mutations

python -B -S verify_kakariadis_2603_29958v1_referee.py
python -B -S -O verify_kakariadis_2603_29958v1_referee.py
python -B -S verify_kakariadis_2603_29958v1_referee.py --mutations
```

- Primary verifier: `37/37` physical mathematical mutations killed (`stdout` SHA-256 prefix `d7b3a4f5056c8359`).
- Independent adversarial verifier: `40/40` physical mathematical mutations killed (`stdout` SHA-256 prefix `da7d88c0a1b78843`).
- Finite verifications serve as adversarial diagnostics; universal claims rest on the proofs in `proof.md`.
