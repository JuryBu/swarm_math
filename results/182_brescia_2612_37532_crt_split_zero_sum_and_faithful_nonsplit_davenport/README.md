# Short Product-One Constants for CRT Split Metacyclic Families and Multiwise Davenport Constants for All Faithful Cyclic-by-Cyclic Extensions (`arXiv:2612.37532v1`)

## Target Problem & Exact Scope

In **Mattia Brescia** (*Bass' conjecture and the multiwise Davenport constants of split metacyclic groups*, `arXiv:2612.37532v1`, 38 pp., submitted `2026-12-22T17:25:57Z`; Theorem 1.1 p. 2, Theorem 1.2 & Corollary 1.3 p. 3, Corollary 9.3 p. 32, and Proposition 9.6 p. 34), zero-sum constants $f(G)$, $\mathsf{s}_{\le n}(G)$, and multiwise small Davenport constants $\mathsf{d}_k(G)$ are studied for metacyclic groups $C_n \hookrightarrow G \twoheadrightarrow C_m$. We establish two unconditional extensions with explicit scope hypotheses:

1. **CRT Split Metacyclic Family (Allowing Composite Odd $M \ge 3$)**: Let $G = \langle x, y \mid x^{2M} = y^n = 1, x^{-1} y x = y^\lambda \rangle$ be split with odd $M \ge 3$ (not required to be prime). Whenever $n$ has two distinct odd prime divisors $p, q$ with $\lambda \equiv -1 \pmod p$ and $\operatorname{ord}_q(\lambda) = M$, the quotient $D \times F = (C_p \rtimes C_2) \times (C_q \rtimes C_M)$ satisfies $f(G) = n$ and $\mathsf{s}_{\le n}(G) = n + 2M - 1$. The base case $n = pq$ splits by the reflection count $e$ ($e > 2M$ uses the dihedral alternative + $F$-short bound; $e \le 2M$ reserves $p - 1$ $F$-blocks of constant $D$-rotation $w \ne 0$ and cancels any reflection-pair sum via signed insertion $\{\pm jw : 0 \le j \le (p-1)/2\} = C_p$), and lifts to all multiples of $pq$.
2. **All Faithful Exact Extensions $C_n \hookrightarrow G \twoheadrightarrow C_m$ (Split or Non-Split, Removing $m \mid n$ and $x^m \in N^m$)**: Let $x^{-1}yx = y^\lambda$ and $x^m = y^t$ with faithful action $\operatorname{ord}_n(\lambda) = m$. Removing both $m \mid n$ and $x^m \in N^m$ (and handling order-dropping quotients $m' = \operatorname{ord}_{n/h}(\lambda) < m$), we prove $\mathsf{d}_k(G) = kn + m - 2$ for every $k \ge 1$. Quotienting by the central subgroup $H = \langle x^m \rangle$ of order $h = n/\gcd(t, n)$ identifies $G/H \cong S/H_*$ for the faithful split mother group $S = C_n \rtimes_\lambda C_m$, yielding $\mathsf{d}_j(G/H) = j(n/h) + m - 2$ via Brescia's central-quotient corollary, and block-lifting $j = kh$ closes the upper bound. Explicit non-split witnesses: $(n, m, \lambda, t) = (28, 6, 11, 14)$ ($m \nmid n$, dropped quotient action order $3 < 6$) and $(6, 2, 5, 3)$ ($x^m \notin N^m$).

## Verification

Run `python -B -S verify_brescia_2612_37532_metacyclic_zero_sum.py` and `python -B -S -O verify_brescia_2612_37532_metacyclic_zero_sum.py` (standard library only, zero floating-point arithmetic, 16 physical source-level mutations verified and rejected).

## Priority & Attribution Note

- **Primary source verification**: Verified against **Mattia Brescia**, `arXiv:2612.37532v1` (`2026-12-22T17:25:57Z`, 38 pp.): Theorem 1.1 (p. 2), Theorem 1.2 and Corollary 1.3 (p. 3), **Corollary 9.3** (p. 32, `\label{app:cor:central-quotients}`, the central-quotient multiwise Davenport corollary cited above), and **Proposition 9.6** (p. 34, `\label{app:prop:nonsplit}`, the prior non-split benchmark assuming $m \mid n$ and $x^m \in N^m$). Pages 35--36 disclose extensive assistance from Anthropic Claude (Opus 5.5) and OpenAI ChatGPT (up to GPT-6.3).
- **External priority status**: Timestamped in commit `94afd6f8ec7eeb4e42898153e2be306de1151c35` (`2026-12-25T02:57:44Z`) with zero external collisions.

## References

1. Mattia Brescia, *Bass' conjecture and the multiwise Davenport constants of split metacyclic groups*, `arXiv:2612.37532v1` [math.CO], submitted 22 Dec 2026 (38 pp.), DOI: [`10.48550/arXiv.2612.37532`](https://doi.org/10.48550/arxiv.2612.37532) (Theorem 1.1, p. 2; Theorem 1.2 & Corollary 1.3, p. 3; Corollary 9.3, p. 32; Proposition 9.6, p. 34).
2. Mattia Brescia and Eshita Mazumdar, *Combinatorial Invariants for Metacyclic Groups*, `arXiv:2611.11628v2` [math.CO], 2026, DOI: [`10.48550/arXiv.2611.11628`](https://doi.org/10.48550/arxiv.2611.11628).
3. Jared Bass, *Improving the Erdos--Ginzburg--Ziv theorem for some non-abelian groups*, Journal of Number Theory **126** (2007), no. 2, 217--236, DOI: [`10.1016/j.jnt.2006.10.020`](https://doi.org/10.1016/j.jnt.2006.10.020).
4. D. V. Avelar, F. E. Brochero Martinez, and S. Ribas, *A note on Bass' conjecture*, Journal of Number Theory **249** (2023), 462--469, DOI: [`10.1016/j.jnt.2023.02.014`](https://doi.org/10.1016/j.jnt.2023.02.014).
5. Weidong Gao and Alfred Geroldinger, *Zero-sum problems in finite abelian groups: A survey*, Expositiones Mathematicae **24** (2006), no. 4, 337--369, DOI: [`10.1016/j.exmath.2006.07.002`](https://doi.org/10.1016/j.exmath.2006.07.002).
6. David J. Grynkiewicz, *The large Davenport constant II: General upper bounds*, Journal of Pure and Applied Algebra **217** (2013), no. 12, 2221--2246, DOI: [`10.1016/j.jpaa.2013.03.002`](https://doi.org/10.1016/j.jpaa.2013.03.002).
7. Guoqing Wang and Yang Zhao, *On Bass' conjecture of the small Davenport constant*, Journal of Number Theory **279** (2026), 512--526, DOI: [`10.1016/j.jnt.2025.06.009`](https://doi.org/10.1016/j.jnt.2025.06.009).
8. Jing Yang, Xiaoqian Zhang, and Lihua Feng, *On the direct and inverse zero-sum problems over non-split metacyclic group*, Discrete Mathematics **347** (2024), no. 12, 114213, DOI: [`10.1016/j.disc.2024.114213`](https://doi.org/10.1016/j.disc.2024.114213).
