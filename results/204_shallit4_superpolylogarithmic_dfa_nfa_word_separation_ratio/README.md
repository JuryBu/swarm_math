# Superpolylogarithmic Same-Pair DFA/NFA Word Separation Ratio and Exact Small-Budget Bounds

- **Target problem**: Jeffrey Shallit, BCTCS 2014 Problem #4 (also Demaine--Eisenstat--Shallit--Wilson 2011, Open Problem 3): determine sharp bounds on the separation-state ratio
  $$H(L) = \max_{u \ne v,\ |u|=|v|=L} \frac{D(u,v)}{K(u,v)}, \qquad F(q) = \max_{K(u,v)=q} D(u,v)$$
  for equal-length distinct binary words $u \ne v$, where $D(u,v)$ is the minimum number of states of a complete DFA separating $u$ from $v$, and $K(u,v)$ is the minimum number of states of a directed single-initial-state NFA accepting $u$ and rejecting $v$.
- **Status & honest scope**:
  - **Substantive general improvement** over Nicol (*arXiv:2608.30928v1*, $\Omega(\log L / (\log\log L)^2)$) on the length-parameterized same-pair ratio $H(L)$, together with unconditional exact small-budget results ($F(2) = 4$, an infinite exact family with $K = q$ and $D = (q-1)^2 + 3$, and exact acyclic-NFA maxima $2, 2, 2, 3$ for $q = 2, 3, 4, 5$).
  - **Caveats**: Shallit's public talks page notes that Nicol (2026-08) partially solved Problem #4. The asymptotic lower bound below is **superpolylogarithmic** (exceeding every fixed power of $\log L$), **not** superpolynomial in $L$, and does not close the polynomial gap against the upper bound $O(L^{1/4}(\log L)^7)$. The numerical exponent $1/4$ takes Xu--Regan (*arXiv:2612.21244v1*, Theorem 1.2(3)) as a cited group-theoretic input; the transfer theorem in terms of the shortest positive binary equal-length $S_N$-identity length $h_S(N)$ is self-contained.

## Main Results

### 1. Multi-Mark Common Return Word Lemma
For any positive integers $d, N$, there exists a nonempty word $W$ over $\{a_1, \dots, a_d\}$ of length
$$|W| \le \exp\!\big(O(\log(2Nd)\log(2N))\big)$$
such that for every $N$-state deterministic transition table over $\{a_1, \dots, a_d\}$, $W$ and every $a_i W$ act as permutations on the image $P = QW$ (note: permuting $P$, not reaching minimum monoid rank). Extending Xu--Regan Section 2 (Lemmas 2.3--2.11) to $d$ marked letters keeps the number of tables fixed at $T = N^{Nd}$ (so $\log_2 T = Nd\log_2 N$ does not grow with macro-alphabet size across rounds), yielding $|W| \le \exp(O(\log^2(2N)))$ whenever $d = N^{O(1)}$.

### 2. Dual-Label Neutral-Frame Transfer and Superpolylogarithmic Same-Pair Lower Bound
1. **Constant-weight pairwise simulation dictionary**: Taking $r = \lceil\log_2(2N^2)\rceil$, $k = 2r$, and $\mathcal{S} = \{01, 10\}^r$, greedy covering over all $U = N^{3N+2}$ triples $(T, p, q)$ yields a single valid word $z \in G_k$ over $\{0,1,\#\}$ and a polynomial-size dictionary $B$ of equal-length invalid words ($|z|, |B| = N^{O(1)}$) such that for every $N$-state table $T$ and ordered state pair $(p, q)$, a single $h \in B$ satisfies $ph = pz$ and $qh = qz$.
2. **Two active labels + pure-neutral return**: Applying Result 1 to the $2|B|$ neutral frames $\mathcal{A} = \{\sigma h : \sigma \in \{+,-\}, h \in B\}$ yields a pure-neutral return word $W$. Setting $X = (+z)W$ and $Y = (-z)W$, pairwise simulation implies both $X$ and $Y$ act injectively (hence as permutations) on $P = QW$.
3. **Same-pair separation bound**: Substituting a positive equal-length distinct $S_N$-identity $(s', t')$ (with longest common suffix cancelled in $S_N$ so the final letters differ) gives $u = Ws'(X,Y)$ and $v = Wt'(X,Y)$, indistinguishable by every $N$-state $5$-letter DFA ($D > N$), while scanning right-to-left for the first valid frame's label takes $O(\log N)$ states in either acceptance direction. Encoding the $5$ symbols by distinct length-$5$ binary palindromes (`00000`, `00100`, `01010`, `01110`, `10001`) and padding to any exact length $L \ge b$ with $1\,0^{L-b-1}$ preserves both bounds.
4. **Asymptotic bounds**: Combining this transfer with Xu--Regan (*arXiv:2612.21244v1*, Theorem 1.2(3)), for every sufficiently large $L$,
   $$H(L) \ge \exp\!\left(c\left(\frac{\log L}{\log\log L}\right)^{1/4}\right)$$
   for an absolute constant $c > 0$. Conversely, combining $D \le 2^K$ (hence $D/K \le D/\log_2 D$) with Bathie (*arXiv:2612.13417*, Theorem 1: $D = O(L^{1/4}(\log L)^8)$) gives $H(L) = O(L^{1/4}(\log L)^7)$.

### 3. Unconditional Exact Small-Budget Family and $F(2) = 4$
For every integer $q \ge 2$, let $s = q - 1$, $h = s^2$, $m = h + 2$, $P = \operatorname{lcm}(1, \dots, m)$, and
$$u = 0^{h+P} 1\, 0^{h+1}, \qquad v = 0^h 1\, 0^{h+1+P}.$$
By Geffert (2007, Theorem 3.5) for the unary NFA lower bound, a two-cycle $q$-state NFA for the upper bound, and Bulatov--Karpova--Shur--Startsev (2017, Proposition 6) for the DFA lower bound, this pair satisfies
$$K(u, v) = q, \qquad D(u, v) = (q - 1)^2 + 3.$$
Since $D \le 2^K$, $q = 2$ yields the exact global maximum **$F(2) = 4$** (witnessed by $u = 0^7 1 0^2, v = 0 1 0^8$), while $F(3) \in [7, 8]$, $F(4) \in [12, 16]$, $F(5) \in [19, 32]$. Under the acyclic-NFA budget restriction, exhaustive enumeration over all $4, 64, 4096, 1{,}048{,}576$ strictly upper-triangular transition pairs proves exact maximum DFA sizes $2, 2, 2, 3$ for $q = 2, 3, 4, 5$.

## Independent Verification

Run with Python 3.9+ (pure standard library, zero third-party dependencies, offline):

```sh
python -B -S verify_shallit4_superpolylog_separation.py
python -B -S -O verify_shallit4_superpolylog_separation.py
```

Verified byte-identically on Linux CPython 3.12.16 and native Windows CPython 3.9 (`rc = 0`, `stderr = 0 B`, `stdout = 179 B`, `SHA-256 = 11f4f90ae4b3620bef0084f37ae4c75fa1b2fa2d11330bef375032afe39ce487`): exhaustively checks all $1{,}024$ $5$-letter $2$-state tables for the dual-label transfer, the exact family for $q = 2 \dots 9$, all $2^{s^2}$ unary relations for $s = 1 \dots 4$, all $m^m$ unary functions for $m = 2 \dots 5$, all acyclic NFA pairs for $q = 2 \dots 5$, and $26/26$ physical source-code mutations rejected in both `-B -S` and `-B -S -O` modes.
