# $\mathrm{GL}_2(\mathbb{F}_2)$ Continued-Fraction Parity Criterion, Quadratic BR-Numbers, and Zero-Float Rational-Offset Negative-Dive Certificates for Fokkink's Deterministic Random Walks (`arXiv:2612.33655v2`)

## Target Problem & Exact Scope

**Robbert Fokkink (`arXiv:2612.33655v2`, 22 Dec 2026)** (*On the automaticity of zeros of deterministic random walks*, Section 9 Rational Offsets):

For an irrational slope $\xi \in (0, 1)$ and offset $\gamma \in \mathbb{R}$, define the deterministic random walk
$$S_0(\xi, \gamma) = 0, \qquad S_n(\xi, \gamma) = \sum_{j = 1}^n (-1)^{\lfloor 2 j \xi + \gamma \rfloor},$$
which satisfies $S_n(\xi, \gamma + 2) = S_n(\xi, \gamma)$ and $S_n(\xi, \gamma + 1) = -S_n(\xi, \gamma)$. In Section 1 `Theorem 1.3`, Fokkink partitions quadratic irrationals $\xi \in (0, 1)$ into Case (1) (every rotation number in the ultimate cycle has odd leading partial quotient, in which no rational offset $\gamma \in \mathbb{Q}$ can yield a one-sided bounded walk) and Case (2) (where infinitely many cosets of $\mathbb{Z} + 2\xi\mathbb{Z}$ yield nonnegative walks returning to zero infinitely often), and asks in Section 9 which quadratic irrationals in Case (2) admit *rational* offsets $\gamma \in \mathbb{Q}$ yielding nonnegative walks returning to zero infinitely often.

---

## Main Unconditional Results

Independently verified across two zero-shared derivations and exact zero-float quadratic integer arithmetic certificates:

1. **Theorem 1 ($\mathrm{GL}_2(\mathbb{F}_2)$ Continued-Fraction Parity Criterion & Universal Nonnegativity of Quadratic BR-Numbers at $\gamma = 0$)**:
   The convergent denominator recurrence $q_{k + 1} = a_{k + 1} q_k + q_{k - 1}$ ($q_0 = 1, q_{-1} = 0$) reduces modulo $2$ to multiplication by the two $\mathrm{GL}_2(\mathbb{F}_2)$ matrices $M_0 = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$ (even $a_{k+1}$) and $M_1 = \begin{pmatrix} 1 & 1 \\ 1 & 0 \end{pmatrix}$ (odd $a_{k+1}$).
   - Because $M_0 (1, 0)^T = (0, 1)^T$ and *both* $M_0 (0, 1)^T = (1, 0)^T$ and $M_1 (0, 1)^T = (1, 0)^T$, every **quadratic BR-number** (every odd-indexed partial quotient $a_{2i + 1}$ is even, with arbitrary even-indexed partial quotients $a_{2i + 2}$) unconditionally satisfies
     $$q_{2i + 1} \equiv 0 \pmod 2, \qquad q_{2i} \equiv 1 \pmod 2 \qquad (\forall i \ge 0).$$
   - By Ostrowski representation and convergent walk values ($S_{q_k}(\xi, 0) = 0$ for even $q_k$; $S_{q_k}(\xi, 0) = (-1)^k$ for odd $q_k$), every quadratic BR-number satisfies $S_n(\xi, 0) \ge 0$ for all $n \ge 0$ and returns to zero infinitely often along $S_{q_{2i + 1}}(\xi, 0) = 0$. *Attribution Note*: The nonnegativity and infinitely many zeros of quadratic BR-numbers at offset $\gamma = 0$ were already established by Bruin and Fokkink (*Adv. Appl. Math.* **172** (2026), 102963) and restated as baseline facts in `arXiv:2612.33655v2` (Section 1, p. 4 and Section 7, p. 16); Theorem 1 here provides a self-contained $\mathrm{GL}_2(\mathbb{F}_2)$ matrix-parity proof and exact zero-float convergent certificates on $\sqrt{2} - 1 = [0; \overline{2}]$, $(\sqrt{3} - 1)/2 = [0; \overline{2, 1}]$, and $\sqrt{5} - 2 = [0; \overline{4}]$ rather than a newly discovered witness family for Section 9.

2. **Theorem 2 (Exact Zero-Float Negative-Dive Certificates for $\xi = (\sqrt{5} - 1)/2$ Across All Integer Offsets and All 24 Mod-2 Reduced Rational Offsets with Denominator $1 \le s \le 6$)**:
   For the golden ratio conjugate $\xi = (\sqrt{5} - 1)/2 = [0; \overline{1}]$ (which belongs to **Theorem 1.3 Case (2)** -- as explicitly noted in `arXiv:2612.33655v2`, Section 1, p. 3 and Section 7, p. 16, because Ralston renormalization swaps $\xi$ with $1 - \xi = [0; 2, \overline{1}]$ having even leading partial quotient $a_1 = 2$; an earlier version of this line mislabeled $\xi$ as Case (1), and the unconditional all-denominator proof for every $q \ge 1$ is recorded in `results/275_fokkink_golden_mean_all_rational_offsets_unbounded`), since $5 j^2 s^2$ has odd $5$-adic valuation and is never a perfect square, the floor evaluates with zero floating-point error via
   $$\bigl\lfloor 2 j \xi + r/s \bigr\rfloor = \Bigl\lfloor \frac{\lfloor \sqrt{5 j^2 s^2} \rfloor + r}{s} \Bigr\rfloor - j.$$
   Every integer offset dives negative (even integers at $n_{\min} = 1$, odd integers at $n_{\min} = 5$), and all $24$ mod-$2$ reduced rational offsets $r/s \in [0, 2)$ with $1 \le s \le 6$ dive strictly negative within explicit finite steps, including the extreme near-square Ostrowski boundary witness $\gamma = 4/5$ diving at **$n_{\min} = 23$** (surviving near-squares $j = 11$: $15125 < 123^2 = 15129$ and $j = 22$: $60500 < 246^2 = 60516$) and $\gamma = 5/6$ diving at **$n_{\min} = 5$**.

---

## Reproducible Machine Verification

Run in standard-library Python 3.9+ (dual-mode byte-identical stdout, zero stderr, `20/20` isolated physical mutations killed):

```bash
python -B -S verify_fokkink_2612_33655_drw.py
python -B -S -O verify_fokkink_2612_33655_drw.py
```

Verified on native Windows Python 3.9 (`PYTHONUTF8=0`, `-B -S` and `-B -S -O` byte-identical stdout):
- Exhaustive $\mathrm{GL}_2(\mathbb{F}_2)$ parity verification across all $2^8 = 256$ even-index parity patterns confirming $q_{2i+1} \equiv 0, q_{2i} \equiv 1 \pmod 2$ for every BR-number.
- Exact zero-float walk verification of $S_n(\xi, 0) \ge 0$ and exact zeros at all odd-index convergent denominators up to $n = 408$ for $\sqrt{2} - 1$, $(\sqrt{3} - 1)/2$, and $\sqrt{5} - 2$.
- Exact zero-float first negative-dive indices across all $24$ reduced mod-$2$ rational offsets with denominator $1 \le s \le 6$ for $\xi = (\sqrt{5} - 1)/2$, including exact verification of the near-square witnesses at $\gamma = 4/5$ ($n_{\min} = 23$) and $\gamma = 5/6$ ($n_{\min} = 5$).

## References

1. Robbert Fokkink, *On the automaticity of zeros of deterministic random walks*, `arXiv:2612.33655v2` [math.CO], December 22, 2026 (v1: December 20, 2026), 20 pp., DOI: `10.48550/arXiv.2612.33655` (Section 1, pp. 3-4; Section 7, pp. 14-16; Section 9, p. 19).
2. Henk Bruin and Robbert Fokkink, *On the records and zeros of a deterministic random walk*, Advances in Applied Mathematics **172** (2026), 102963, DOI: `10.1016/j.aam.2025.102963`.
3. David Ralston, *Substitutions and $1/2$-discrepancy of $\{n\theta + x\}$*, Acta Arithmetica **154** (2012), no. 1, 1-28, DOI: `10.4064/aa154-1-1`.
4. David Ralston, *$1/2$-Heavy sequences driven by rotation*, Monatshefte fur Mathematik **175** (2014), no. 4, 595-612, DOI: `10.1007/s00605-014-0662-y`.
