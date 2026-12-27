# Counterexamples, Natural-Labeling Boundary, Source-Set Toggle Repair, and Bijection for Two-Row-and-Leg Schur Coefficients of Claw-Free Graphs (`arXiv:2612.27462v1`)

## Problems Resolved

In *Some positive Schur coefficients of claw-free graphs* ([arXiv:2612.27462v1](https://arxiv.org/abs/2612.27462v1)), M. Bayer, B. A. Castellano, and K. Celano stated a fixed-point enumeration for $[s_{(a,b,1^k)}]X_G$ of an arbitrary numerically labeled claw-free graph $G$ (Theorems 1.1 and 6.19) via a sign-reversing involution (Theorem 6.18), and posed **Problem 7.1** (p. 29) asking for an explicit bijection between Gasharov's $P$-tableaux and their fixed points when $G = \operatorname{inc}(P)$ is the incomparability graph of a $(3+1)$-free poset $P$.

## Main Results

1. **Disproof of literal Theorems 1.1, 6.18, 6.19 and unrestricted Problem 7.1 (Propositions 1 & 2):**
   - At order $n=5$ ($\lambda = (1^5)$), the printed third cancellation $\gamma$ fails to preserve its domain $\mathcal R$ and does not square to the identity (tracing to the lost boundary comparison at `THCandCG.tex:2120-2121`).
   - At order $n=6$ ($\lambda = (2,2,1,1)$) on $2P_3$ (an incomparability graph of a $(3+1)$- and $(2+2)$-free poset), the printed fixed-point formula counts **26** objects whereas the true Schur coefficient is **25** (verified independently by vertical Pieri paths $4 + 6\cdot 2 + 9 = 25$ and relabeling). Both witnesses are minimal by order across all labeled claw-free graphs.
2. **Exact natural-labeling boundary (Theorem 8):** When $G = \operatorname{inc}(P)$ carries a **natural labeling** ($u <_P v \implies \operatorname{label}(u) < \operatorname{label}(v)$) of a $(3+1)$-free poset $P$, the unmodified v1 contiguous-pool toggle *is* a valid involution on its intended domain and the literal v1 fixed-point formula holds (0 failures across all 2,166 natural labelings at $n=6$, including 884 containing $2+2$).
3. **Intrinsic source-set toggle repair for arbitrary labeled claw-free graphs (Definition 5, Theorem 6, Corollary 7):** Replacing the contiguous pool $D$ by the full source set $E(O,X) = \{v \notin X : \deg^-_{O[V\setminus X]}(v) = 0\}$ of the residual oriented graph $O[V\setminus X]$ and sorting the entire remaining tail preserves the orientation $O$, every vertex rank, the pool $E(O,X)$, ballotness, and the selected pivot (leaving the first two cancellations and three-level priority rule untouched), restoring a valid sign-reversing involution $B^\star$ and positive fixed-point formula for **every numerically labeled claw-free graph** and every shape $(a,b,1^k)$.
4. **Explicit reversible bijection resolving Problem 7.1 (Theorem 9):** Combining Gasharov's tail-exchange involution $A$ with $B^\star$ on a single signed carrier via the Garsia–Milne involution principle gives an explicit forward-and-reverse bijection between $P$-tableaux and Corollary 7 fixed points for arbitrary labelings—and between $P$-tableaux and the literal v1 targets under natural labelings.

## Files

- `proof_bayer_2612_27462_repair_and_bijection.md`: Complete self-contained English proof incorporating all three minor-revision clarifications and full literature attributions (Bayer–Castellano–Celano, Gasharov, Chow, Kaliszewski, Allen–Celano–Mason, Garsia–Milne).
- `verify_bayer_2612_27462_repair_and_bijection.py`: Zero-float, pure Python 3.9+ standard-library verification script exhaustively auditing all labeled $(3+1)$-free posets through $n=6$ (51,423 labelings / 163,425,600 states), all labeled claw-free graphs through $n=5$ (769 graphs at $n=5$), non-poset claw-free graphs ($C_5$, net, $C_7$), and an explicit deterministic $n=7$ sample (18 classes / 880 labelings / 17,570,190 states), with 37 physical source mutations killed in both `-B -S` and `-B -S -O` modes.

## Priority & Attribution Note

Independent prior public work discovered in post-publication audit (including GitHub version-suffixed search `arXiv:2612.27462v1`):
- `Combin-Kai/clawfree-problem-71` (GitHub repository, committed 2026-12-25, ~48 hours prior to our 2026-12-27 commit): independently established the $n=6$, $\lambda=(2,2,1,1)$ counterexamples ($20$ vs $21$ on $K_1\sqcup P_2\sqcup P_3$ and $25$ vs $26$ on $2P_3$), validity under natural labelings, a full-sink repair replacing the contiguous prefix via a Jacobi–Trudi involution $J_L$, and a bijection via an auxiliary linear extension.
- `the-omega-institute/trureturing#46254` (open GitHub issue, 2026-12-21, unmerged): noted a single non-natural-labeling $n=6$ count mismatch ($20 \ne 21$).

Our work remains methodologically distinct in three specific contributions: (i) the minimal-order $n=5$, $\lambda=(1^5)$ local involution failure of Theorem 6.18 (Proposition 1); (ii) the in-place source-set toggle repair $B^\star$ operating directly on BCC's original three-level tunnel-hook carrier $\mathcal R$ without altering the first two cancellations $\alpha,\beta$ or priority rule (Theorem 6); and (iii) the single-carrier Garsia–Milne bijection operating directly under arbitrary fixed labelings without routing through an auxiliary linear extension (Theorem 9).

## Independent Verification

Run with Python 3.9+ (standard library only):

```bash
python -B -S verify_bayer_2612_27462_repair_and_bijection.py
python -B -S -O verify_bayer_2612_27462_repair_and_bijection.py
python -B -S verify_bayer_2612_27462_repair_and_bijection.py --mutate
python -B -S -O verify_bayer_2612_27462_repair_and_bijection.py --mutate
```
