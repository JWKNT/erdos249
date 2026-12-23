# Shortening the first-pair test using odd prime divisors

Use the normalized totients $a_i=\varphi(i)/2$ for $i\ge3$,
$S=\sum_{n\ge1}\varphi(n)2^{-n}$, and the finite labels
$$
 A_i(d)=\sum_{j=0}^{d-1}2^j a_{i-j}\pmod{2^d}.
$$
We change each label by an explicit integer depending on the next
$O(\ln\ln X\cdot\ln\ln\ln X)$ totients. This shortens the search
interval of [the two-column test](pair-split.md) by more than any
fixed power of $\ln X$. The cost is that each of the two positions
now stands for a short group of binary coefficients. Both groups
have the same pattern and opposite signs.

## 1. The search

Put $L=\ln\ln X$ and take
$$
 F=L(\ln L-\ln\ln L+C),\qquad m_0=\lceil2L\ln L\rceil,
$$
with $C$ given by [the common-divisor estimate](common-profile.md).
Choose a fixed $\epsilon>0$ and let $\sigma=0$ for all centers or
$\sigma=1$ to require prime centers. Put
$$
 H=\left\lfloor X\exp(-F+(\sigma+\epsilon)L)\right\rfloor,\quad
 r=\left\lceil\log_2\left(X\exp(-F+\epsilon L/2)\right)\right\rceil,
 \quad D=2H .
$$
Thus $H=X^{1-o(1)}$ and $H=o(X/(\ln X)^A)$ for every fixed $A$.

* At each allowed center $2X+3\le i<2X+3+H$ compute
  $M_i$, the divisor $G_*(i)$ of [the estimate](common-profile.md),
  using $m_0$ shifts and $a_{i+j}$ in place of $\varphi(i+j)$.
  If $M_i\ge2^{m_0}$ remove prime factors one at a time, smallest
  first, until $M_i<2^{m_0}$. Keep $M_i\ge\exp(F-\epsilon L/4)$.
* Use a most frequent remaining value $M$ and write
  $M=\sum_{j=0}^J b_j2^j$ with $b_J=1$. For each retained center
  having this value form
  $$
   c_i=\sum_{j=1}^J\left\lfloor M/2^j\right\rfloor
                           \frac{a_{i+j}}M,\qquad
   B_i(d)=A_i(d)+c_i\pmod{2^d}.
  $$
  Every term defining $c_i$ is integral.
* Choose any $i<j$ with $j-i>J$ and $B_i(r)=B_j(r)$.
  Test whether $B_i(D)\ne B_j(D)$.

**Theorem.** The choice of a pair is always possible for large
integer $X$. The test succeeds at unbounded scales if and only if
$S$ is irrational. This holds for every rule for breaking ties
and choosing a pair. In fact under irrationality there are
unbounded scales where **all** matches split. Under rationality
every match at every large scale persists through precision $X$.

Each success gives a ternary witness at a halfway residue with an
odd current pairing, as in [the variable precision test](pair-split.md).
The support has size at most $2m_0$. Both groups have length
at most $m_0$ and the distance between their starts is less than $H$.
The actual modulus includes the power of two in $M$, as specified
in Section 4. These are congruences, and the proof does not force
a split without the irrationality hypothesis.

## 2. Many low-precision pairs

The number of eligible centers before testing $M_i$ is
$\asymp H/(\ln X)^\sigma$. For primes use the
[prime number theorem with error term](https://dlmf.nist.gov/27.12)
at the two ends, since $F=o(\sqrt{\ln X})$.
All but a vanishing fraction have $\ln M_i\ge F-\epsilon L/4$ by
[the shorter-interval estimate](common-profile.md). The cap does not
affect this conclusion. The last factor removed is at most $L/\ln L$, so the result
still exceeds $\exp(F-\epsilon L/4)$ for large $X$ since $2\ln2>1$.

There are at most $\exp(o(L))$ possible values of this capped
divisor. The winning group therefore has size
$$
             N\ge X\exp(-F+\epsilon L-o(L)).
$$
There are only $2^r$ initial labels. In particular
$N/2^r\ge\exp(\epsilon L/2-o(L))\gg m_0$. Cauchy–Schwarz
gives at least $N^2/2^r$ ordered matches. Deleting those at
distance $\le J$ costs at most $(2J+1)N=o(N^2/2^r)$.

## 3. The normalized tail

Let $s_n=\sum_{t\ge1}2^{-t}a_{n+t}$. By iterating
$s_{n+1}=2s_n-a_{n+1}$, for a center with divisor $M$,
$$
 Z_i:=s_i-c_i=\frac1M\sum_{j=0}^J b_j s_{i+j},
 \qquad 0< Z_i\ll X m_0/M=o(2^r).
$$
In particular
$$
             B_i(d)\equiv 2^d s_{i-d}-Z_i\pmod{2^d}.       \tag{1}
$$
No division by the even part of $M$ in a residue ring is involved.

Under rationality take $q$ the odd part of the reduced denominator.
Then $q s_n$ is integral for every sufficiently large $n$. Thus
$q B_i(d)\equiv-qZ_i\pmod{2^d}$ for $d\le X$. A match at precision
$r$ makes $q(Z_i-Z_j)$ a multiple of $2^r$ of strictly smaller
absolute value, so $Z_i=Z_j$. Since $q$ is odd the labels agree
at every precision through $X$.

For the other implication suppose $S$ irrational. Write
$u=2X+3$, $x=2^{u-D-1}S$ and $N_0=2^H$. At unbounded scales
$$
          \|v x\|_{\mathbb R/\mathbb Z}\ge1/(20N_0)
                         \qquad(1\le v<N_0).               \tag{2}
$$
Indeed consecutive $H$ values differ by zero or one eventually,
by differentiating the real function inside the floor. Hence
$x'=c x$ with $c=1,4$ and $1\le N_0'/N_0\le2$ at the next
scale. If a violation $|v x-p|<1/(20N_0)$ existed at every large
scale, we would have
$$
 |cpv'-p'v|<(cN_0'/N_0+N_0/N_0')/20<1 .
$$
The integer would vanish, so the fractions $p/(2^{u-D-1}v)$
would eventually be constant and converge to $S$, a contradiction.

At any of these large scales use $v=2^{j-u}-2^{i-u}$ for $i<j$.
Since $s_{i-D}\equiv 2^{i-u}x\pmod1$, (1) and (2) give
$$
 \operatorname{dist}(B_j(D)-B_i(D),2^D\mathbb Z)
       \ge 2^D/(20N_0)-|Z_j-Z_i|>0 .
$$
This proves simultaneous separation.

## 4. Returning to signs of magnitude one

Let $d$ be the first precision giving a difference and put
$w=v_2(M)$. For $0.95X\le K\le X$ use
$W_K(n)=\sum_{t=1}^K2^{K-t}a_{n+t}$. Place $+b_l$ at
$i-K+l$ and $-b_l$ at $j-K+l$ for $0\le l\le J$.
The groups do not overlap and lie in $[K+3,2K+2]$ for large $X$.
Iteration of the column recurrence modulo $2^K$ gives
$$
       \sum_{l=0}^J b_l W_K(i-K+l)
                 \equiv M\big(A_i(K)+c_i\big)\pmod{2^K}.
$$
As $d+w\le D+m_0<K$, subtracting the two groups realizes
$2^{d+w-1}\bmod 2^{d+w}$. In particular the modulus has size
$\gg 2^r 2^w$. Because of the normalization, it is (1) that
gives the rational obstruction even when $2^{d+w}=o(X)$.

For the pairing let $l_0$ be the first occupied bit. Choose $K$
so $i-K+l_0$ is a prime $3\bmod4$, possible in $\gg X/\ln X$
ways. At each other position the number of these choices with odd
normalized totient is $O(X(\ln\ln X)^2/(\ln X)^2)$ by the
[two-residue sieve](seven.md#1-prime-endpoints-with-even-current-entries)
at the nonzero difference, including the prime-power exceptions.
The union over $O(m_0)$ positions is $o(X/\ln X)$. Thus one
can arrange exactly one odd current entry.
