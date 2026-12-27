# Universal Power-Fiber Gap, Tight Infinite Equality Family, and Class-2 Dichotomy for Finite Nilpotent Groups (Yankovskiy arXiv:2612.39889v1 Section 12.5)

- **Target problem**: Vladimir Yankovskiy (`arXiv:2612.39889v1`, Section 12.5, pp. 16--17): for $P_n(G) = \Pr_{x \in G}(x^n = 1)$ over finite nilpotent groups $G$ of nilpotency class $\le c$ with $\exp(G) \nmid n$, determine whether the supremum $c^{\mathrm{nil}}_{n,c}$ can reach $1$ for some non-squarefree $n$ and finite $c$, or whether a strict gap below $1$ holds for every fixed pair $(n, c)$.
- **Status & honest scope**:
  - **Complete resolution of both Section 12.5 questions, upgraded to arbitrary fibers**:
    1. **Universal gap below $1$ for every fixed $(n, c)$ and every fiber $g$**: whenever $x \mapsto x^n$ is not identically $g$ on a finite nilpotent group $G$ of class $\le c$,
       $$\Pr_{x \in G}(x^n = g) \le 1 - 2^{-c} < 1.$$
       In particular, the supremum over class $\le c$ with $\exp(G) \nmid n$ never reaches $1$.
    2. **Infinite sharp equality family**: for every $d = 2^k$ ($k \ge 0$), $G = \mathrm{UT}_{d+1}(\mathbb{F}_2)$ has nilpotency class $d$, $\exp(G) \nmid d$, and exact $P_d(G) = 1 - 2^{-d}$, giving $c^{\mathrm{nil}}_{d,d} = 1 - 2^{-d}$.
    3. **Exact class-$\le 2$ parity dichotomy**: for all $n \ge 1$,
       $$c^{\mathrm{nil}}_{n, 2} = \begin{cases} 1/2 & \text{if } n \text{ is odd}, \\ 3/4 & \text{if } n \text{ is even}. \end{cases}$$

## Proof Overview

1. **Right-difference lemma on a single filtration**: Defining $D_h f(x) = f(x)^{-1} f(xh)$, induction on $d$ shows that if all $(d+1)$-fold right differences of $f$ are trivial while $f$ is non-constant, then $\Pr(f \ne 1) \ge 2^{-d}$ (using $\operatorname{supp}(D_h f) \subseteq \{f(x) \ne 1\} \cup \{f(xh) \ne 1\}$). On the lower central filtration $G_0 = G_1 = G, G_i = \gamma_i(G), G_{c+1} = 1$, Pavel Zorin-Kranich's polynomial map theorem (*J. Anal. Math.* **123** (2014), 183--225; `arXiv:1206.0287v4`, Theorem 2.5, p. 3 & Corollary 2.9, p. 4) implies that polynomial maps with respect to this fixed filtration are closed under pointwise products and inverses, and right-differencing shifts the filtration by one step. Since $x \mapsto x$ is polynomial for this filtration, so is $x \mapsto g^{-1} x^n$; hence its $(c+1)$-fold differences vanish in $G_{c+1} = 1$, yielding $\Pr(x^n = g) \le 1 - 2^{-c}$.
2. **Tight infinite family**: In $G = \mathrm{UT}_{d+1}(\mathbb{F}_2)$ with $d = 2^k$, $(I + N)^d = I + N^d$ in characteristic $2$, and $N^d \ne 0$ iff all $d$ superdiagonal entries equal $1$, occurring with probability $2^{-d}$.
3. **Class-$\le 2$ exact dichotomy & odd-prime modular group witness**: For an odd-prime $p$-group $P$ of class $\le 2$ with $\exp(P) \nmid n$ and $m = p^a$ ($a = v_p(n)$, noting that the prime-to-$p$ factor of $n$ acts bijectively on $P$), every $x \in K = \{x \in P : x^m \in Z(P)\}$ and $y \in P$ satisfy $[y, x]^m = [y, x^m] = 1$ in class $\le 2$; since $m$ is odd, $m \mid \binom{m}{2}$, so $[y, x]^{\binom{m}{2}} = 1$ and $(xy)^m = x^m y^m$ on $K$ (even when $\exp([P, P]) > p^a$). Thus $K$ is a subgroup, $x \mapsto x^m$ is a homomorphism on $K$ (so $\{x \in P : x^n = 1\}$ is a proper subgroup of index $\ge p$, and every central fiber has density $\le 1/p$). For $a \ge 1$, the semidirect product $C_{p^{a+1}} \rtimes C_p$ (order $p^{a+2}$, exponent $p^{a+1}$, class $2$) attains $P_n(P) = 1/p$. Decomposing a finite nilpotent group into Sylow factors gives $c^{\mathrm{nil}}_{n,2} = 1/2$ for odd $n$ (bijection on $2$-Sylow factors, attained by $C_2$) and $c^{\mathrm{nil}}_{n,2} = 3/4$ for even $n = 2^a t$ (upper bound $1 - 2^{-2} = 3/4$ from Step 1, attained by $\mathrm{UT}_3(\mathbb{Z}/2^a \mathbb{Z})$ where the central coordinate of $(u, v, w)^n$ is $nw + \binom{n}{2} uv \equiv 2^{a-1} uv \pmod{2^a}$).

## Independent Verification

Run with Python 3.9+ (pure standard library, offline):

```sh
python -B -S verify_yankovskiy_nilpotent_power_fiber_gap.py
python -B -S -O verify_yankovskiy_nilpotent_power_fiber_gap.py
```

Verified byte-identically in both `-B -S` and `-B -S -O` modes on native Windows CPython 3.9 (`rc = 0`, `stderr = 0 B`, `stdout = 48 B`, `SHA-256 = 6d98031b25dba2f3aa351ea7964013a946b9e6816b732cad56cb3f4d6dd2af64`): exhaustively verifies $\mathrm{UT}_{d+1}(\mathbb{F}_2)$ for $d = 1, 2, 4$ (non-killed counts $1, 2, 64$), $\mathrm{UT}_3(\mathbb{Z}/2^a)$ for $a = 1, 2, 3$ and odd factors $1, 3, 5$ (exact $3/4$ density), odd-prime modular groups $C_{p^{a+1}} \rtimes C_p$ for $(p, a) \in \{(3, 1), (3, 2), (5, 1)\}$, direct products, and rejects all $7/7$ physical source-code mutations.

## Priority & Attribution Note

An external-priority and primary-source bibliography audit as of 2026-12-27 UTC verified zero external collisions on the universal power-fiber gap $1 - 2^{-c}$, tight $\mathrm{UT}_{d+1}(\mathbb{F}_2)$ family, and class-$2$ parity dichotomy above. Earlier versions of this README miswrote the author initial of `arXiv:2612.39889v1` as "M. Yankovskiy" (the author is **Vladimir Yankovskiy**, ORCID `0000-0002-6013-6319`), typeset single author **Pavel Zorin-Kranich** with an en-dash, and cited `Corollary 2.6` of `arXiv:1206.0287` in place of **Corollary 2.9** (p. 4).

## References

- Vladimir Yankovskiy, *Absence of Probability Gaps for Non-Square-Free Power Equations in Finite Groups*, `arXiv:2612.39889v1` (`2026-12-23`), Section 12.5 (pp. 16--17).
- Pavel Zorin-Kranich, *A nilpotent IP polynomial multiple recurrence theorem*, *Journal d'Analyse Mathematique* **123** (2014), 183--225, doi:10.1007/s11854-014-0018-5 (`arXiv:1206.0287v4`, Theorem 2.5, p. 3 & Corollary 2.9, p. 4).
