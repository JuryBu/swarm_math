# Zilka (arXiv:2510.05737v3) Conjecture 2: Strict Taylor Positivity at 1728 for Miller-Basis Faber Polynomials

## Source Problem

A. Zilka, *Moments of the zeros of Faber polynomials of the Miller basis*, [arXiv:2510.05737v3](https://arxiv.org/abs/2510.05737v3) (23 November 2026), Section 1 (`Linearity.tex:136-138`, `Conjecture 2`, `\label{no big zeros}`):

> The Faber polynomials of modular forms in the Miller basis have no zeros in $[1728, \infty)$.

## Main Result

Write $k = 12\ell + k'$ with $\ell \ge 0$ and $k' \in \{0, 4, 6, 8, 10, 14\}$ (covering all nonempty spaces $M_k(\mathrm{SL}_2(\mathbb{Z}))$, including $k=0$ where $F_{0,0}=1$; $M_2 = 0$), and write $E_{k'} = E_4^a E_6^b$ with $(a,b) \in \{(0,0),(1,0),(0,1),(2,0),(1,1),(2,1)\}$. For every $0 \le m \le \ell$, let $D = \ell - m$ and expand $F_{k,m}(1728 + x) = \sum_{r=0}^D c_r x^r$.

- **Theorem (Strict Taylor positivity at 1728)**: With $P = \Delta / q = \prod_{n \ge 1}(1-q^n)^{24}$, $h = D - r$, and $B = 2r + 1 + b$, every coefficient for $0 \le r \le D$ satisfies
  $$c_r = [q^h]\,P^{-(\ell-r)} E_4^{2-a} E_6^{-B} \ge \binom{B+h-1}{h} 504^h > 0.$$
  Consequently $F_{k,m}(t) > 0$ for all real $t \ge 1728$, proving Conjecture 2 unconditionally. Moreover, $F_{k,m}$ is strictly increasing on $[1728,\infty)$ for $D \ge 1$ and strictly convex for $D \ge 2$.
- **Scope and attribution**: The exact equality in (1) is the expansion at $t = 1728$ of the classical Duke-Jenkins (2008, Theorem 2) generating kernel; we give a self-contained formal Laurent-series residue proof in $w = (j-1728)^{-1} = q + O(q^2)$ (explicitly resolving the $r=0$ simple-pole cancellation). On the imaginary ray $\tau = iy$ ($y > 1$) this excludes zeros of $f_{k,m}$ itself, while at $\tau = i$ the modular form still retains its forced simple zero from $E_6$ whenever $b = 1$ ($k' \in \{6, 10, 14\}$).

## Files and Verification

- `proof_zilka_2510_05737_faber_1728.md`: Self-contained proof and literature context.
- `verify_zilka_2510_05737_faber_1728.py`: Zero-float, stdlib-only Python 3.9 exact integer verification script:
  - Directly computes $19{,}206$ Faber polynomials ($547{,}206$ shifted Taylor coefficients up to weight $k = 974$) by triangular elimination and Horner translation without invoking the residue formula, verifying all coefficients are strictly positive;
  - Independently cross-checks all $816$ polynomials ($4{,}896$ coefficients) for $0 \le \ell \le 15$ and all six residual weights against the residue formula and explicit lower bound $\binom{B+h-1}{h} 504^h$;
  - Passes both `python -B -S verify_zilka_2510_05737_faber_1728.py --mutate` and `python -B -S -O verify_zilka_2510_05737_faber_1728.py --mutate` with `32/32` substantive physical source mutants killed and byte-identical stdout.
