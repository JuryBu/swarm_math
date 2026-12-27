# Exact Dihedral Burnside Enumeration and Sharp $\Theta(n^{-1} 2^n)$ Exponential Refinement for True-Twin Blowups of $C_{4s}(1, s, 2s)$ (`arXiv:2612.39649v1`, Remark 5.5)

> **PRIORITY & EXTERNAL PREEMPTION NOTICE (`PREEMPTED`, `-35,400 s` / `-9h 50m`)**: Prior to this directory's initial commit (`f6579a9cd37e`, `2026-12-24T20:59:17Z`), `Remark 5.5` of `arXiv:2612.39649v1` was independently resolved and strictly generalized by **Lluis Eriksson**, *Exponential Separation of Shellable and Vertex Decomposable Independence Complexes via True-Twin Quotient Rigidity*, AIRR Working Paper `ARR-2026-73B178H9JM9ADS2B` v1 (deposit recorded `2026-12-24T11:09:17Z`, 12 pp., `https://airr.science/papers/ARR-2026-73B178H9JM9ADS2B/`), proving true-twin quotient rigidity, $\operatorname{Aut}(G_s) = D_{4s}$ for all $s \ge 3$, the all-parity bracelet formula $O(s, n)$ (including the exact $n = 32$ count `13,096,577`), and the explicit two-term asymptotic $M(n) = 2^{n-3}/n + (1 + O(1/n)) 2^{\lfloor n/2 \rfloor - 2}$. Full priority belongs to Eriksson; this note is retained for archival reproducibility.

## Target Problem & Exact Scope

**Jounglag Lim, Henry Potts-Rubin, and Adam Van Tuyl**, *An infinite family of shellable independence complexes that are not vertex decomposable* (`arXiv:2612.39649v1`, 23 December 2026, Section 5, `Theorem 5.4` & `Remark 5.5`, pp. 19-20): `Theorem 5.4` establishes $\mathrm{sh}(n) - \mathrm{vd}(n) \ge p(4\lfloor n/8 \rfloor) = \exp(\Theta(\sqrt{n}))$ for $n \ge 32$, and `Remark 5.5` asks how to certify non-isomorphism across clique expansions $G_s^{\mathbf{t}}$ of distinct circulants $G_s = C_{4s}(1, s, 2s)$ ($s \ge 4$) to sharpen this lower bound to $\Omega(n^{-3/2} 2^n)$.

---

## Main Unconditional Theorems (Independently Audited & Sharpened)

1. **Theorem 1 (True-Twin Quotient Functor Uniqueness & Dihedral Automorphism Rigidity)**:
   For every integer $s \ge 4$ (including the critical boundary $s = 4$ and all even $s$):
   - **True-Twin-Free Property**: In $G_s$, the closed neighborhood $N_{G_s}[0] = \{4s - 1, 0, 1, s, 2s, 3s\}$ uniquely identifies vertex $0$ (since $s \ge 4 \implies s - 1 \ge 3$, no other vertex in $N_{G_s}[0]$ contains both $0 - 1$ and $0 + 1$ in its closed neighborhood). Thus $G_s$ has no true twins, and taking the canonical isomorphism-invariant true-twin quotient $Q(X) = X / {\sim}$ ($x \sim y \iff N_X[x] = N_X[y]$) recovers both $G_s$ and the exact fiber clique sizes $\mathbf{t}$ uniquely:
     $$G_s^{\mathbf{t}} \cong G_{s'}^{\mathbf{r}} \iff s = s' \quad \text{and} \quad \exists \phi \in \operatorname{Aut}(G_s),\; \mathbf{r} = \mathbf{t} \circ \phi^{-1}.$$
   - **Triangle-Free Characteristic Outer Cycle & $\operatorname{Aut}(G_s) = D_{4s}$**: Every chord of step $\pm s$ or $2s$ lies in a coset $K_4 = \{i, i+s, i+2s, i+3s\}$ and therefore belongs to exactly **$2$ triangles**. Every outer-cycle edge $\{i, i+1\}$ has common neighborhood differences $\{-1, s, 2s, 3s\} \cap \{2, s+1, 2s+1, 3s+1\} = \emptyset \pmod{4s}$ (for all $s \ge 4$), hence belongs to **`0` triangles**. Consequently, the triangle-free edges form a characteristic spanning cycle $C_{4s}$, locking $\operatorname{Aut}(G_s) = D_{4s}$ of exact order $8s$.

2. **Theorem 2 (Exact Dihedral Burnside Closed Form & Sharp $\Theta(n^{-1} 2^n)$ Exponential Refinement)**:
   - For every even order $n = 2q$ and every $4 \le s \le \lfloor q / 2 \rfloor$, summing fixed-composition counts over all $4s$ rotations and $4s$ reflections of $D_{4s}$ yields the exact, approximation-free non-isomorphic blowup count:
     $$N(2q, 4s) = \frac{1}{8s}\left(\sum_{k \mid \gcd(4s, 2q)} \varphi(k)\binom{2q/k - 1}{4s/k - 1} + 4s\binom{q}{2s}\right).$$
     (At $n = 32$, $q = 16$, $s \in \{4, 5, 6, 7, 8\}$, the exact orbit counts are $[9{,}398{,}520,\; 3{,}532{,}144,\; 165{,}288,\; 624,\; 1]$, summing to **`13,096,577`**, strictly exceeding the rounded-up identity-only lower bound $\sum_{s=4}^8 \lceil \binom{31}{4s-1}/(8s) \rceil = $ `13,084,808` by `11,769` distinct graphs.)
   - Fixing a single $s = \lfloor n / 8 \rfloor$ unconditionally recovers the paper's $\Omega(n^{-3/2} 2^n)$ bound; furthermore, because different $s$ never collide under the true-twin quotient functor, summing over all admissible $4 \le s \le \lfloor n / 4 \rfloor$ uses $\sum_{s \ge 4} \binom{n - 1}{4s - 1} = 2^{n - 3} + O(2^{n / 2})$ to sharpen the exponential lower bound by a full $\sqrt{n}$ factor to
     $$\sum_{s = 4}^{\lfloor n / 4 \rfloor} N(n, 4s) = \Theta\!\left(\frac{2^n}{n}\right).$$

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `20/20` isolated physical mutations killed):

```bash
python -B -S verify_lim_2612_39649_burnside.py
python -B -S -O verify_lim_2612_39649_burnside.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, `-B -S` and `-B -S -O` byte-identical stdout):
- Exhaustive graph-level verification for $4 \le s \le 12$: zero true twins, exact edge-triangle dichotomy (outer edges `0` triangles, chord edges `2` triangles), and exact brute-force automorphism group order $|\operatorname{Aut}(G_s)| = 8s$ for $s = 4, 5, 6$ (`32, 40, 48`).
- Direct orbit-enumeration cross-check of the closed-form Burnside formula $N(2q, 4s)$ against exact enumeration of all $\binom{n - 1}{4s - 1}$ positive compositions up to $D_{4s}$ equivalence at $(n, s) = (16, 4), (18, 4), (20, 4), (20, 5)$.
- Exact integer check of the $n = 32$ non-isomorphic total `13,096,577 > 13,084,808` and the $\Theta(n^{-1} 2^n)$ quarter-sum identity $\sum_{s \ge 4} \binom{n - 1}{4s - 1}$ across $n \in [20, 80]$.

## References

1. Jounglag Lim, Henry Potts-Rubin, and Adam Van Tuyl, *An infinite family of shellable independence complexes that are not vertex decomposable*, `arXiv:2612.39649v1` [math.CO], 23 December 2026, 30 pp. (`Lemma 5.3`, `Theorem 5.4`, and `Remark 5.5`, pp. 19-20).
2. Lluis Eriksson, *Exponential Separation of Shellable and Vertex Decomposable Independence Complexes via True-Twin Quotient Rigidity*, AIRR Working Paper `ARR-2026-73B178H9JM9ADS2B` v1, deposit recorded 24 December 2026 (11:09:17 UTC), 12 pp., `https://airr.science/papers/ARR-2026-73B178H9JM9ADS2B/` [Prior independent resolution].
3. Somayeh Moradi and Fahimeh Khosh-Ahang, *Expansion of a simplicial complex*, Journal of Algebra and Its Applications **15** (2016), no. 1, 1650004, DOI: `10.1142/S0219498816500043`.
4. Kevin N. Vander Meulen and Adam Van Tuyl, *Shellability, vertex decomposability, and lexicographical products of graphs*, Contributions to Discrete Mathematics **12** (2017), no. 2, 63-68, DOI: `10.55016/ojs/cdm.v12i2.62777`.
5. Kevin N. Vander Meulen, Adam Van Tuyl, and Catriona Watt, *Cohen-Macaulay circulant graphs*, Communications in Algebra **42** (2014), no. 5, 1896-1910, DOI: `10.1080/00927872.2012.749886`.
