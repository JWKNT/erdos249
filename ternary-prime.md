# A three-way prime divisor prediction equivalent to irrationality

Write $S=\sum_{i\ge1}2^{-i}\varphi(i)$, $a_i=\varphi(i)/2$ and
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$. At a public scale $X$ and public
anchor $A$, a hidden index $n$ belongs to one of three equally large
samples. For a public prime $r$ the question is whether $r$ divides
$n+1$, divides $n$, or divides neither. The only observation at $n$
is **one word of $O(\log\log\log X)$ bits** from a difference of
two weighted sums ending at $n$ and $n-1$.

The following are equivalent for the rule below.

1. $S$ is irrational.
2. At unbounded scales there is a wrong answer.
3. At unbounded scales there is a false positive on the **neither**
   sample.

The converse argument producing errors uses only the neither sample.
It does not force a wrong answer when $r$ actually divides $n+1$ or
$n$. We have no unconditional proof of errors at unbounded scales.

In the version with a growing list of primes, a correct answer
also identifies which prime divides one of the two arguments. Unlike
[the larger-prime prediction](next-factor.md), a candidate prime
here can divide earlier arguments in the input. The smaller primes
allow the neither samples to cover enough consecutive indices for
the converse.

## 1. Public data and samples

For sufficiently large integer $X$ set
$$
 \ell=\lfloor\log_2 X\rfloor,\quad B=\ln\ell,\quad
 w=\lfloor(\log_2 B)/10\rfloor,\quad Q=2^w,\quad m=\ell-w,
 \qquad d=\lceil\log_2 B\rceil .
$$
Put
$$
 M=\prod_{p\le\ell/10}p,\qquad F(v)=\prod_{p\mid (M,v)}(1-1/p),
 \quad H=\lceil(\log_2 B)/2\rceil,\quad J=\lceil2\log_2 B\rceil,
$$
where products are over primes. Let $\mathcal P$ be the primes in
$(B^{2/5},2B^{2/5}]$. For any integer $v$ put
$$
 \mathcal R(v)=\{r\in\mathcal P:r\nmid v+j\text{ for }0\le j\le H\}.
$$
Use all integer anchors $2.46X\le A\le2.51X$ satisfying
$$
 F(A),F(A+1)\ge B^{-1/20},\qquad
 |\mathcal R(A)|\ge |\mathcal P|/2 .                              \tag{1}
$$
For the three-way rule use the smallest $r\in\mathcal R(A)$, or
any one chosen publicly. In the larger version use every
$r\in\mathcal R(A)$. All these primes divide $M$ at large scales.
By the [prime number theorem](https://dlmf.nist.gov/27.12),
$|\mathcal P|\asymp B^{2/5}/\ln B$ and
$M=\exp((1/10+o(1))\ell)$.

Take $N=\lfloor X^{3/4}\rfloor$ and
$$
                  A+M\le n<A+(N+1)M .
$$
The sample consists of the following classes.

| Answer | Class |
|---|---|
| $0$ (neither) | $n\equiv A\pmod M$ |
| $+r$ | $n\equiv A\pmod{M/r}$ and $n\equiv-1\pmod r$ |
| $-r$ | $n\equiv A\pmod{M/r}$ and $n\equiv0\pmod r$ |

Each answer occurs exactly $N$ times by CRT. The classes are
disjoint because $A,A+1$ are both units at every candidate prime.
In particular in a nonzero class no other candidate prime divides
$n(n+1)$. We have $n-A<X^{9/10}$ for large $X$.

## 2. The word and the rule

Use
$$
 R_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j},\qquad
 Z(n)=\frac{R_m(n)-R_m(n-1)}{2^m}\pmod1.
$$
These sums use $m+1$ consecutive entries in all. Receive only
$\lfloor2^d Z(n)\rfloor$ with the circle representative in $[0,1)$,
and divide it by $2^d$ to obtain $z$. From the public data form
$$
 C=\frac A{2^{m+2}}\left(\sum_{j=1}^J2^{-j}F(A+j)-F(A)\right),
 \qquad
 b_{+r}=\frac{A F(A+1)}{2^{m+3}r},\qquad
 b_{-r}=-\frac{A F(A)}{2^{m+2}r},\qquad b_0=0.
$$
Find the nearest rational on the circle of odd denominator at most
$Q$ to $z+C$. Let $u\in[-1/2,1/2)$ be the displacement of $z+C$
from that rational.

* If $|u|\le\tau=Q B^{-7/8}$, answer $0$.
* Otherwise take the nonzero answer of the sign of $u$ whose
  $b$ is closest to $u$.

Break ties by the smaller denominator and then the smaller numerator
in $[0,1)$ representatives, or by the smaller prime. In the
three-way version only the sign is needed after the threshold test.

## 3. What the rule measures

For the true answer $e$ there is an unconditional identity with
uniform error on the circle,
$$
 z+C\equiv y_n+b_e+O(Q B^{-9/10})\pmod1,\qquad
                   y_n=2^{n-m-2}S .                           \tag{2}
$$
Indeed $R_m(i)+s_i=2^m s_{i-m}$ and
$s_i\equiv2^{i-1}S\pmod1$ for large $i$. Subtracting at the
two endpoints gives
$$
 Z(n)+\frac{s_n-s_{n-1}}{2^m}\equiv y_n\pmod1,\qquad
 s_n-s_{n-1}=\tfrac12(s_n-a_n).
$$
For $0\le j\le J$,
$$
 \frac{\varphi(n+j)}{n+j}=F(n+j)+O(1/B),
$$
since the $O(\ell/\ln\ell)$ prime factors above $\ell/10$
have reciprocal sum $O(1/B)$. In the zero class $F(n+j)=F(A+j)$.
In a nonzero class only the factor at $r$ can change. Through $H$
it is added just at $j=1$ for $+r$ or $j=0$ for $-r$, since
$r>J$ and $r\in\mathcal R(A)$. At $H<j\le J$ the total weighted
effect of changing this factor is $O(2^{-H}/r)$ before scaling.
In the tail formula replace $n+j$ by $A$, and discard $j>J$.
Thus
$$
 \frac{s_n-s_{n-1}}{2^m}
 =C-b_e+O\left(Q\left(B^{-1}+2^{-H}B^{-2/5}
                       +X^{-1/10}+2^{-J}\right)\right).
$$
This proves (2), including the word error $2^{-d}\le B^{-1}$.

Every nonzero displacement has size between constant multiples of
$Q B^{-9/20}$ and $Q B^{-2/5}$, by (1). Distinct displacements of
the same sign are separated by $\gg Q B^{-17/20}$ using
$|1/r-1/r'|\ge1/(rr')$. In particular
$$
 Q B^{-9/10}=o(\tau),\qquad \tau=o(Q B^{-17/20}),\qquad
 Q B^{-2/5}=o(Q^{-2}).
$$
Distinct rational centers have circular spacing at least $Q^{-2}$.
If $S$ is rational, $y_n$ eventually has odd denominator at most $Q$
uniformly over the samples. The nearest center is therefore $y_n$
modulo one, and both steps of the rule are correct. In fact the
recovered denominator is the odd part of the reduced denominator
of $S$.

## 4. Irrationality forces false positives

First we show that admissible residues cannot have long gaps.
In **any 44 consecutive integers** there is a consecutive pair
with both $F$ values at least $B^{-1/20}$. Indeed the product of
the 44 values is $\gg1/B$ by
[Mertens' product estimate](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/),
since only primes below 44 can occur more than once. If no adjacent
pair qualified, at least 22 of the values would be below the cutoff
and the product would be at most $B^{-22/20}$.

Write $D=\lfloor(\log_2 B)/50\rfloor$. Given any interval of
$2D+H$ consecutive integers, extend it by $H$ places on the right
and split the result into two consecutive blocks of $D+H$ each.
A prime in $\mathcal P$ cannot hit both blocks
since it exceeds their combined length. At least one block is
therefore avoided by at least half the primes. Throughout its first
$D$ positions the list condition in (1) holds. These positions
belong to the original interval even if the second block was
chosen. By the preceding paragraph $\gg\log B$ of them also
pass the two $F$ conditions.
These conditions are periodic modulo $M$.

Now suppose $S$ is irrational. At arbitrarily large integer scales
$X$, with $n_0=\lfloor2.49X\rfloor$, we have
$$
   \operatorname{dist}(y_{n_0},\mathcal F_Q)>1/(32Q^2),          \tag{3}
$$
where $\mathcal F_Q$ is the set of rational centers on the circle.
For the proof let $b(X)=n_0-m-2$. Eventually $b(X+1)-b(X)$
lies between 1 and 3, and $Q(X+1)/Q(X)$ is 1 or 2. If (3)
always failed at late scales, take a center within the indicated
radius at each such scale. Multiplying the first of two consecutive
centers by $2^{b(X+1)-b(X)}$ puts it within $9/(32Q^2)$ of
the second. This is less than $1/(Q(X)Q(X+1))$, so the two
points after the multiplication agree modulo one. The signed
errors therefore multiply by that same power of two exactly,
as their magnitudes after multiplication are below $1/2$.
Boundedness forces every late error to vanish, contradicting
irrationality.

At a scale in (3), fix all parameters and take
$0\le j\le\lfloor(11/20)\log_2 B\rfloor$. Since multiplying a
center by $2^j$ again gives a center,
$$
 \operatorname{dist}(y_{n_0-j},\mathcal F_Q)>
       2^{-j}/(32Q^2)\gg B^{-3/4}\gg \tau ,
$$
where the ratio to $\tau$ tends to infinity. The interval of
indices has length at least $2D+H$ since $2D+H\le(11/20)\log_2 B$
eventually. Hence $\gg\log B$ different indices $n=n_0-j$
pass the two periodic conditions of (1). For each such $n$
take **any** of the $N$ anchors $A=n-vM$, $1\le v\le N$.
They lie in the public range and satisfy (1), and $n$ is in
their neither sample. By (2) the word gives $|u|>\tau$ for
each of these trials. This proves the claimed equivalences,
also for the larger list. The $N$ trials for one $n$ use the
same observed word.

## 5. A single-scale consequence

The rationality argument in Section 3 needs only that $y_n$
be within $o(\tau)$ of a member of $\mathcal F_Q$. In particular
suppose an odd $D_0\le Q$ and integers $h_i$ satisfy
$$
         |s_i-h_i/D_0|\le2^{-0.005X}
                   \quad(2.45X\le i\le2.53X).
$$
Both $n-m$ and $n-1-m$ are in this range. The exact identity
$y_n\equiv s_{n-m}-s_{n-1-m}\pmod1$ gives the required
approximation. Thus **even one error** of any type at a large
scale excludes these simultaneous approximations. Apply the
[finite implication for the two lists](chained-pairs.md#1-results)
at $E=1/Q$, which exceeds $X^{-1/300}$ eventually. A wrong
prediction forces a weighted error below $1/Q$ on at least one
of those lists, with the exact first-bit midpoint and odd current
pairing at $\gg X/\ln X$ legal depths. The resulting pair need
not be among the arguments used by the predictor.
