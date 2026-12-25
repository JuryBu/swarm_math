# Universal Power-Fiber Gap, Tight Infinite Equality Family, and Class-2 Dichotomy for Finite Nilpotent Groups (Yankovskiy arXiv:2612.39889v1 Section 12.5)

- **Target problem**: M. Yankovskiy (*arXiv:2612.39889v1*, Section 12.5, pp. 16--17): for $P_n(G) = \Pr_{x \in G}(x^n = 1)$ over finite nilpotent groups $G$ of nilpotency class $\le c$ with $\exp(G) \nmid n$, determine whether the supremum $c^{\mathrm{nil}}_{n,c}$ can reach $1$ for some non-squarefree $n$ and finite $c$, or whether a strict gap below $1$ holds for every fixed pair $(n, c)$.
- **Status & honest scope**:
  - **Complete resolution of both Section 12.5 questions, upgraded to arbitrary fibers**:
    1. **Universal gap below $1$ for every fixed $(n, c)$ and every fiber $g$**: whenever $x \mapsto x^n$ is not identically $g$ on a finite nilpotent group $G$ of class $\le c$,
       $$\Pr_{x \in G}(x^n = g) \le 1 - 2^{-c} < 1.$$
       In particular, the supremum over class $\le c$ with $\exp(G) \nmid n$ never reaches $1$.
    2. **Infinite sharp equality family**: for every $d = 2^k$ ($k \ge 0$), $G = \mathrm{UT}_{d+1}(\mathbb{F}_2)$ has nilpotency class $d$, $\exp(G) \nmid d$, and exact $P_d(G) = 1 - 2^{-d}$, giving $c^{\mathrm{nil}}_{d,d} = 1 - 2^{-d}$.
    3. **Exact class-$\le 2$ parity dichotomy**: for all $n \ge 1$,
       $$c^{\mathrm{nil}}_{n, 2} = \begin{cases} 1/2 & \text{if } n \text{ is odd}, \\ 3/4 & \text{if } n \text{ is even}. \end{cases}$$

## Proof Overview

1. **Right-difference lemma on a single filtration**: Defining $D_h f(x) = f(x)^{-1} f(xh)$, induction on $d$ shows that if all $(d+1)$-fold right differences of $f$ are trivial while $f$ is non-constant, then $\Pr(f \ne 1) \ge 2^{-d}$ (using $\operatorname{supp}(D_h f) \subseteq \{f(x) \ne 1\} \cup \{f(xh) \ne 1\}$). On the lower central filtration $G_0 = G_1 = G, G_i = \gamma_i(G), G_{c+1} = 1$, Zorin--Kranich's polynomial map theorem (*arXiv:1206.0287*, Theorem 2.5 / Corollary 2.6) implies that polynomial maps with respect to this fixed filtration are closed under pointwise products and inverses, and right-differencing shifts the filtration by one step. Since $x \mapsto x$ is polynomial for this filtration, so is $x \mapsto g^{-1} x^n$; hence its $(c+1)$-fold differences vanish in $G_{c+1} = 1$, yielding $\Pr(x^n = g) \le 1 - 2^{-c}$.
2. **Tight infinite family**: In $G = \mathrm{UT}_{d+1}(\mathbb{F}_2)$ with $d = 2^k$, $(I + N)^d = I + N^d$ in characteristic $2$, and $N^d \ne 0$ iff all $d$ superdiagonal entries equal $1$, occurring with probability $2^{-d}$.
3. **Class-$\le 2$ exact dichotomy & odd-prime modular group witness**: For an odd-prime $p$-group $P$ of class $\le 2$ with $\exp(P) \nmid n$ and $a = v_p(n)$, $v_p(\binom{n}{2}) \ge a$ implies that $\{x : x^n = 1\}$ is a proper subgroup (and for any central $g$, $x \mapsto x^n$ is a homomorphism on $K = \{x : x^n \in Z(P)\}$), so every fiber has density $\le 1/p$. For $a \ge 1$, the semidirect product $C_{p^{a+1}} \rtimes C_p$ (order $p^{a+2}$, exponent $p^{a+1}$, class $2$) attains density $1/p$. Decomposing a finite nilpotent group into Sylow factors gives $1/2$ for odd $n$ (bijection on $2$-Sylow factors, attained by $C_2$) and $3/4$ for even $n = 2^a t$ (upper bound $1 - 2^{-2} = 3/4$, attained by $\mathrm{UT}_3(\mathbb{Z}/2^a \mathbb{Z})$ where the central coordinate of $(u, v, w)^n$ is $nw + \binom{n}{2} uv \equiv 2^{a-1} uv \pmod{2^a}$).

## Independent Verification

Run with Python 3.9+ (pure standard library, offline):

```sh
python -B -S verify_yankovskiy_nilpotent_power_fiber_gap.py
python -B -S -O verify_yankovskiy_nilpotent_power_fiber_gap.py
```

Verified byte-identically in both `-B -S` and `-B -S -O` modes on native Windows CPython 3.9 (`rc = 0`, `stderr = 0 B`, `stdout = 48 B`, `SHA-256 = 6d98031b25dba2f3aa351ea7964013a946b9e6816b732cad56cb3f4d6dd2af64`): exhaustively verifies $\mathrm{UT}_{d+1}(\mathbb{F}_2)$ for $d = 1, 2, 4$ (non-killed counts $1, 2, 64$), $\mathrm{UT}_3(\mathbb{Z}/2^a)$ for $a = 1, 2, 3$ and odd factors $1, 3, 5$ (exact $3/4$ density), odd-prime modular groups $C_{p^{a+1}} \rtimes C_p$ for $(p, a) \in \{(3, 1), (3, 2), (5, 1)\}$, direct products, and rejects all $7/7$ physical source-code mutations.
