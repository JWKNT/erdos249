# A comparison below the triple logarithm

Fix any nonnegative gap bound $H(X)=o(\ln\ln\ln X)$ on integer
scales. There is a single integer function $\psi$ for which
$S_\psi=\sum_{n\ge1}2^{-n}\psi(n)$ is irrational but the
[short unit-pair test](short-unit.md) fails at $d=4$ for **every**
fixed integer $B\ge4$. More precisely, write
$$
 a_n^\psi=\psi(n)/2,\qquad s_n^\psi=\sum_{j\ge1}2^{-j}a_{n+j}^\psi,
 \qquad A_m^\psi(n)=\sum_{j=0}^{m-1}2^j a_{n-j}^\psi\pmod{2^m}.
$$
For all sufficiently large $X$ depending on $B$, no integers
$e,f\in[2.4X,2.7X]$, $0<|e-f|\le H(X)$ and
$\ell-B\le m\le\ell-4$, $\ell=\lceil\log_2 X\rceil$, satisfy both
$$
 \frac{|s_e^\psi-s_f^\psi|}{2^m}\le\frac1{16},\qquad
 \left\|\frac{A_m^\psi(e)-A_m^\psi(f)}{2^m}-\frac12\right\|
                       \le\frac1{16}.                          \tag{1}
$$
Here $\|\cdot\|$ is distance to the nearest integer. We have
even relaxed the real-tail tolerance from $1/64$ to $1/16$ and
dropped the gap divisibility and current pairing requirements.

Given any fixed integer $u\ge1$ and prime set $\mathcal P$ with
$N(x)=\#\{p\in\mathcal P:p\le x\}=o(\ln x)$, we can require
$$
 \varphi(n)\le\psi(n)\le n,\qquad
 \psi(n)\equiv\varphi(n)\pmod{2^{u+1}},\qquad
 \psi(pn)=(p-1+\mathbf1_{p\mid n})\psi(n)\quad(p\in\mathcal P).
$$
Thus $a_n^\psi\equiv\varphi(n)/2\pmod{2^u}$ for $n\ge3$ and
the labels agree modulo $2^{\min(m,u)}$ for $n-m\ge2$.
We preserve all prime powers and any fixed initial segment.
The comparison does not establish a lower bound on the gap for
the actual totients. It lacks full multiplicativity.

## 1. A large term with small neighbors

For each large integer $s$ put $L_s=\ln\ln\ln(2^s)$ and
$$
 R_s=\left\lceil\sqrt{L_s}
             +4\max_{2^{s-1}\le X\le2^{s+1}}H(X)\right\rceil,
 \qquad y_s=s(\ln2)/4 .
$$
Then $R_s\to\infty$ and $R_s=o(L_s)$. The primes outside
$\mathcal P$ in $(2R_s,y_s]$ have reciprocal sum
$(1+o(1))L_s$ by Mertens' estimate, since $\sum_{p\in\mathcal P}1/p$
converges by dyadic summation. For each $0<|j|\le R_s$ allocate
a disjoint set of these primes with reciprocal sum at least
$\sqrt{L_s/R_s}$. Greedy allocation works since the total cost
including overshoots is at most $2R_s(1+\sqrt{L_s/R_s})=o(L_s)$.

Choose $n_s\in[2.49,2.51]\cdot2^s$ congruent to $-j$ at every
prime allocated to $j$ and to one at every other prime through
$y_s$. The Chinese remainder modulus is $2^{s/4+o(s)}$ by the
prime number theorem. No prime through $y_s$ divides $n_s$,
so $\varphi(n_s)/n_s=1-o(1)$ by counting at most
$O(s/\ln y_s)$ larger factors. At the other sites
$$
 \frac{\varphi(n_s+j)}{n_s+j}\le\exp(-\sqrt{L_s/R_s})=o(1)
                       \qquad (0<|j|\le R_s).
$$
Their parts supported on primes outside $\mathcal P$ exceed $2R_s$.

## 2. Realizing the isolated binary digits

Use the [rough-part construction](grid-infinite.md#1-gaps-between-available-rough-parts).
Call a number smooth if all its prime factors lie in $\mathcal P$,
and rough if none do. Let $M$ be the product of two distinct
primes outside $\mathcal P$. There are increasing rough multiples
$r_i$ of $M$, starting arbitrarily far out, with
$r_{i+1}-r_i=o(\ln r_i)$. Indeed choose a finite
$\mathcal P_0\subset\mathcal P$ leaving reciprocal sum below $1/8$.
In the progression $M\bmod M\prod_{p\in\mathcal P_0}p$, any run
of $t$ candidates through $x$ all divisible by primes in
$\mathcal P\setminus\mathcal P_0$ satisfies $t\le t/8+N(x)$
by counting multiples. This gives the gap bound using $x=2r_i$.

Put $S=\sum_{n\ge1}2^{-n}\varphi(n)$ and
$$
 w_i=2^{u+1}\sum_{a\ \mathrm{smooth}}\varphi(a)2^{-ar_i}
                \asymp_u2^{-r_i}.
$$
Choose a dyadic rational $D\in(S,S+w_1)$ and then $s_0$ so large
that, with $i_s=n_s-s$,
$$
             \alpha=D+\sum_{s\ge s_0}2^{-i_s}<S+w_1.
$$
The integer positions $i_s$ start beyond the terminating expansion
of $D$ and have gaps tending to infinity. These are exactly the
subsequent ones, so $\alpha$ is irrational.

Expand $\alpha-S=\sum_i c_i w_i$ greedily by taking the floor
of the current remainder divided by $w_i$. The next remainder
is in $[0,w_i)$, so the expansion converges, $c_1=0$, and
$c_i\le w_{i-1}/w_i\ll 2^{r_i-r_{i-1}}=r_i^{o(1)}$ for $i>1$.
Set
$$
           \psi(ar_i)=\varphi(ar_i)+2^{u+1}c_i\varphi(a)
                            \qquad(a\ \mathrm{smooth})
$$
and use $\varphi$ elsewhere. Unique decomposition into a smooth
and a rough part gives the prime laws and $S_\psi=\alpha$.
The bound $r_i-\varphi(r_i)\ge r_i/M$ gives $\psi(n)\le n$
on starting sufficiently far out. The other required properties
follow directly. Moreover $(\psi(n)-\varphi(n))/n=o(1)$ as
the rough part tends to infinity, so the estimates in Section 1
hold uniformly with $\psi$ in place of $\varphi$.

## 3. Why the two tests cannot both pass

For $x=e,f$,
$$
      \frac{A_m^\psi(x)}{2^m}
            \equiv 2^{x-m-1}\alpha-\frac{s_x^\psi}{2^m}\pmod1.
$$
Indeed $s_y^\psi\equiv2^{y-1}\alpha\bmod1$ for $y\ge2$ by
evenness from index three on, and the recurrence gives the formula.
If neither $e-m$ nor $f-m$ equals an $i_s$, both fractional parts
$\{2^{x-m-1}\alpha\}$ are at most $1/4+o(1)$ because the first
digit is zero and the subsequent ones are increasingly separated.
The first bound in (1) then puts the label difference divided by
$2^m$ within $5/16+o(1)$ of an integer, contradicting the second.

Thus, interchanging the endpoints if needed, $e-m=i_s$.
For large $X$ this lies in $[2.39X,2.7X]$ and also in
$[2.48,2.52]\cdot2^s$. Hence $2^{s-1}<X<2^{s+1}$ and
$\ell\in\{s,s+1\}$. In particular $3\le s-m\le B$ and
$e=n_s-(s-m)<n_s$. Both endpoints are within $R_s/2$ of $n_s$
eventually, by the choice of $R_s$. For either endpoint $x$,
$$
 s_x^\psi=\mathbf1_{x<n_s}2^{x-n_s}\psi(n_s)/2+o(2^s).
$$
Indeed all other terms through $n_s+R_s$ contribute $o(2^s)$
by Section 1 and the geometric weights, and the rest cost
$O(2^s2^{-R_s/2})$ using $\psi(n)\le n$. Consequently
$$
 \frac{s_e^\psi-s_f^\psi}{2^m}
  =\frac{\psi(n_s)}{2^{s+1}}
       \left(1-\mathbf1_{f<n_s}2^{f-e}\right)+o_B(1).
$$
The prefactor eventually exceeds one and the parenthesis has
absolute value at least $1/2$ since $f-e$ is a nonzero integer.
This contradicts the first bound in (1) for every fixed $B$.
