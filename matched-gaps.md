# Small absolute errors from matching the small prime divisors

Use $a_n=\varphi(n)/2$ for $n\ge3$, $s_e=\sum_{u\ge1}2^{-u}a_{e+u}$
and $S=\sum_{n\ge1}\varphi(n)2^{-n}$. At integer scale $X$ put
$$
       L=\ln X,\quad B=\ln L,\quad r=\lceil\log_2(XB)\rceil .
$$
For $X\le K\le1.05X$ and endpoints $e,f\in[2.4X,2.7X]$ use
$$
 D_m(e,f)=|W_K(e-K)-W_K(f-K)-2^{m-1}|_{2^m},\qquad
 W_K(n)=\sum_{j=1}^K2^{K-j}a_{n+j},
$$
where $|x|_M$ is distance to $M\mathbb Z$.
For $m\le X$ this **absolute** error is independent of $K$,
since just the last $m$ half-totients enter each label.

**Theorem.** Fix $0<\eta<1$. If $S$ is irrational, at unbounded
integer scales $X$ there are two strings of endpoints
$$
 e_m=i+m,\quad f_m=i'+m,\qquad
 r+1\le m\le r+h,\quad h=\lfloor(\eta/4)\log_2 X\rfloor,
$$
all in the indicated interval, with the following properties.

* The same gap $0<|i'-i|\le X^\eta$ is divisible by **every**
  prime $\le(\eta/8)L$.
* We have simultaneously
  $$
       \max_m D_m(e_m,f_m)\ll_\eta X/B,\qquad
       \frac1h\sum_m D_m(e_m,f_m)\ll_\eta X/L.                 \tag{1}
  $$
  In particular the first allowed precision has absolute error
  $o(X)$, and at least half the precisions have error
  $O_\eta(X/\ln X)$.
* At **each** precision, $\gg X/L$ choices of $K$ have $e_m-K$
  prime $3\bmod4$ and $a_{f_m-K}$ even. One may instead keep
  both positions fixed and move the depth by one at each step.

Conversely even one pair with $D_m=o(2^m)$ and $m\ge r+1$
at unbounded scales proves irrationality by the
[rational bound](prescribed-pair.md#1-the-digit-at-a-position).
For the restricted gaps in this theorem the first precision can
even be put slightly **below** $\log_2 X$, as explained in Section 4.

The result improves the absolute error over
[the prescribed-prime test](prescribed-pair.md) when the anchor
is free. It does not show that any error vanishes.

## 1. The residue to keep in the word search

Let $N=\lfloor X^\eta/2\rfloor$, $a=\lfloor2.5X\rfloor$.
At unbounded integer scales the digits
$b_j=\lfloor 2^j S\rfloor\bmod 2$ on $[a,a+N-1]$ have no
period $\le N/4$. Otherwise the periodic extensions of successive
intervals agree for all sufficiently large $X$ by
[the overlap argument](prescribed-pair.md#2-walking-backward-from-any-endpoint),
since the initial index changes by at most three, and $N$ by
at most one. That would imply rationality.

Set
$$
 y=(\eta/8)L,\quad P=\prod_{\ell\le y}\ell,\qquad
 d=h+\lceil 3\log_2 L\rceil ,
$$
taking the product over primes. The prime number theorem gives
$P=X^{\eta/8+o(1)}$, hence $P2^d<N/4$. At each
$j\in[a,a+2N-1]$ record
$$
                    (j\bmod P,b_{j+1},\ldots,b_{j+d}).
$$
There must be indices $i,i'$ with equal records and opposite
$b_i,b_{i'}$. If every appearing record determined $b_j$,
it would determine the previous record as well, by decrementing
the residue and prepending the bit. Iterating from the right,
a record repeats in at most $P2^d$ steps. The resulting cycle
gives periodicity going to the left after an initial transient
of length at most $P2^d$. In particular the whole interval
$[a,a+N-1]$ would have period at most $N/4$. The two resulting
indices have positive gap in absolute value at most $2N-1$
and are congruent modulo $P$.

The two digit strings starting at $i,i'$ differ at their first bit
and agree on the next $d$. By the
[tail identity](prescribed-pair.md#1-the-digit-at-a-position),
at every precision in the theorem,
$$
    D_m(e_m,f_m)\le 2^{m-d-1}+|s_{e_m}-s_{f_m}|
            \ll XB/L^3+|s_{e_m}-s_{f_m}|.                    \tag{2}
$$

## 2. Comparing the actual tails

Write $g=i'-i$ and $R_y(v)=\sum_{\ell\mid v,\,\ell>y}1/\ell$
over primes. Because $P\mid g$, the factors at every prime
up to $y$ in the products for $\varphi(v)/v$ and
$\varphi(v+g)/(v+g)$ agree. For both arguments in $[X,4X]$
we obtain
$$
       |a_v-a_{v+g}|\ll |g|+X(R_y(v)+R_y(v+g)).               \tag{3}
$$
Indeed dropping the larger factors changes each normalized
product by at most its sum of omitted reciprocals.

For a single $v$, there are at most $\ln(4X)/\ln y$ relevant
prime divisors, giving $R_y(v)\ll_\eta 1/B$. For any block
of $h$ consecutive integers in $[X,4X]$,
$$
                   \sum_{v\text{ in block}} R_y(v)\ll_\eta 1 . \tag{4}
$$
For $y<\ell\le L^2$ the number of multiples is $\le h/\ell+1$,
so the bound follows from $h/y=O(1)$ and
$\sum_{y<\ell\le L^2}1/\ell=O_\eta(1)$ by Mertens.
Each $v$ has $O(L/B)$ prime factors larger than $L^2$,
which add only $O(h/(LB))$ altogether.

Use (3) at $v=i+m+u$ for $1\le u\le\lceil 3\log_2 L\rceil$,
weighted by $2^{-u}$. The remaining terms of either tail cost
$O(X/L^3)$. The individual bound gives $O_\eta(X/B)$.
For the average use (4) separately for each $u$ on both sides,
then sum the geometric weights. The outcome is
$O_\eta(X/h)=O_\eta(X/L)$ since $|g|\le X^\eta$.
Equation (2) proves (1).

## 3. A single prime position for all the precisions

At the first precision $r+1$ choose
$K_0\in[X,1.04X]$ with $p=e_{r+1}-K_0$ prime $3\bmod4$
and $a_{p+g}$ even. The
[two-form sieve](pair-split.md#4-obtaining-the-odd-pairing)
leaves $\gg X/L$ choices, uniformly in the nonzero gap.
Set $K=K_0+m-r-1$. The two positions remain $p,p+g$ and
the endpoint conditions hold. Thus the same signed pair with
odd pairing attains all the estimates, varying the depth.
Using the first precision alone does not require a depth change.

## 4. Lowering the starting precision

For every pair with the stated gap and prime divisors, even
without a digit condition, Section 2 gives $|s_e-s_f|\ll_\eta X/B$.
If $S$ is rational with odd denominator part $q$, then
$$
                  q D_m(e,f)\ge 2^{m-1}-q|s_e-s_f|,           \tag{5}
$$
since $qW_K(e-K)\equiv-q s_e\bmod 2^m$ for large indices
and $m\le X$. In particular we can start at
$$
                     m_0=\lceil\log_2(X\ln B/B)\rceil .
$$
The ratio $2^{m_0}/X$ tends to zero. The existence at unbounded
scales of **one** such restricted pair with $D_{m_0}=O_\eta(X/B)$
and odd pairing is equivalent to irrationality. For necessity
use the same two digit positions in Sections 1–2, replacing
$r+1$ by $m_0$ in the endpoint and depth choices. The bound
on the digit error only decreases. For sufficiency use (5).

The restriction on the gap matters here. At this modulus alone
the general $O(X)$ tail bound would give no contradiction.
