# Hagen–Martin–Sartori (JLMS 2026) Question 1.2: Explicit 6-Generator, 20-Relator Torsion-Free Group Separating Wise's Power Alternative from the Uniform Power Alternative

- **Target paper:** Mark F. Hagen, Alexandre Martin, and Giovanni Sartori, *Combination theorems for Wise's power alternative*, *J. London Math. Soc.* (2) **113** (2026), no. 1, e70411 (`doi:10.1112/jlms.70411`; `arXiv:2503.20620v2`), **Section 1.3, Question 1.2**.
- **Verdict:** **AFFIRMATIVE (STRONG TORSION-FREE FORM) + EXACT CHARACTERIZATION.** We prove a general exact criterion for kernel-centralizing special HNN extensions $D = \langle Q, s \mid [s, K] = 1 \rangle \cong F(P) \rtimes Q$ of a torsion-free hyperbolic cover $Q \twoheadrightarrow P$: $D$ is always torsion-free and satisfies Wise's power alternative (WPA), and satisfies the uniform power alternative (UWPA) **if and only if** the torsion orders in $P$ are bounded. Applying this to a $C'(1/8)$ Rips cover of Thompson's group $T$ yields an explicit **6-generator, 20-relator** torsion-free finitely presented group answering Question 1.2 affirmatively, with explicit words $z_m$ ($m \ge 3$) whose conjugate pair $(z_m, s z_m s^{-1})$ has exact working-exponent set $m \mathbb{N}_{\ge 1}$.
- **Independent blind-referee audit:** `0 P0 / 0 P1` (`MINOR_REVISION`, all 4 P2 attribution/citation refinements—BBMS 1997 Thms. 1 & 6 / Lemma 10, indirect HMS Theorem A + BBMS end-stabilizer comparison, Burillo–Cleary–Stein–Taback §2 cycle recursion credit, and Lyndon–Schupp V.§4 / V.10.1 $C'(1/8)$ precision—100% absorbed into `proof.md`).

## Key Contributions

1. **Exact Bounded-Torsion Criterion & Working-Exponent Spectrum (Theorem 1):** Using HMS Theorem 6.5 on the torsion-free hyperbolic quotient $Q$, every pair $(g, h) \in D \times D$ powers either into a free pair or into $U = F(P) \rtimes \langle z \rangle$, which is free when $\pi(z)$ has infinite order and contains $F(P) \times \langle z^m \rangle$ as an index-$m$ preimage when $\pi(z)$ has finite order $m$. Conversely, $(z, s z s^{-1})$ has working-exponent set strictly equal to $m \mathbb{N}_{\ge 1}$, giving UWPA $\iff$ bounded torsion in $P$.
2. **Explicit 6-Generator, 20-Relator $C'(1/8)$ Realization (Section 2):** Explicitly constructs $Q \twoheadrightarrow T$ on 5 generators and 17 relators of length $\ge 771$ with analytical piece bound $56$ ($8 \cdot 56 = 448 < 771$, sharp actual max piece length `14` across all `26,326` signed cyclic rotations) and 3 commutator relators for $s$.
3. **Explicit Unbounded Exponent Witnesses (Section 3):** Lifts $z_m = (a^2 b^{-1})^{m-3} b^{-1} (b^{-1} a)^{m-3}$ into $D$ so $(z_m, s z_m s^{-1})$ has exact least working exponent $m$ for every $m \ge 3$ (and $a^2$ for $m = 2$).

## Files

| File | Description |
|---|---|
| `proof.md` | Full self-contained proof, exact 6-generator 20-relator $C'(1/8)$ verification, explicit $z_m$ induction, and complete attribution/priority analysis |
| `verify_hagen_wise_power_alternative.py` | Primary exact pure-Python 3.9 standard-library verifier (`26,326` cyclic starts, `957` exponents, `341` shift words, `2,400` fiber products, `32/32` physical mutation kills) |
| `verify_blind_referee_hagen_wpa.py` | Independent zero-shared blind-referee exact verifier (sharp max piece `14`, `525` cones, `4,687` free words, `360` conjugate pairs, `38/38` physical mutation kills; **`70/70` combined**) |

## Quick Verification

```bash
python -B -S verify_hagen_wise_power_alternative.py
python -B -S -O verify_hagen_wise_power_alternative.py --mutate
python -B -S verify_blind_referee_hagen_wpa.py
python -B -S -O verify_blind_referee_hagen_wpa.py --mutate
```
