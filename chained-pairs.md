# Propagating a one-bit test through ordinary primes

Let
$$
 S=\sum_{n\ge1}2^{-n}\varphi(n),\qquad a_i=\varphi(i)/2,\qquad
 s_i=\sum_{j\ge1}2^{-j}a_{i+j}.
$$
At a large integer scale $X$ consider two positions $p,i$ in
$[2.4X,2.7X]$ with $p$ prime, $p\equiv3\bmod8$ and $a_i$ even.
We seek coprime positive integers $A,B$ with $A$ odd. Thus
$A a_p-Ba_i$ is odd, the exact midpoint at the first bit. At
$\gg X/\ln X$ depths $K\in[X,1.05X]$ both current positions are
legal and $A a_{p-K}-B a_{i-K}$ is odd as well. Indeed take
$p-K$ prime $3\bmod4$ and $a_{i-K}$ even by the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).

We change the prime endpoint repeatedly while keeping the
**same** rational approximation. Only the initial tests need
primes with special factors in $p-1,p+1$. This also lets us
use smaller coefficients for the longer gaps.

## 1. Results

Put $L=\ln X$, $V=\ln L$ and
$$
 Y=X^{1/19},\qquad H=\lceil Y^{5.5}e^{3L/V}\rceil,\qquad
 Z=\lceil(4X)^{21/40}\rceil,\qquad
 T(E)=\left\lceil X^{369/190} L E^{-3/2}\right\rceil .
$$

* **Unconditional.** At every sufficiently large scale,
  $|A s_p-Bs_i|\le1$ at height $\max(A,B)\le T(1)$
  with $0<|p-i|\le H=X^{11/38+o(1)}$. The inequality is strict
  if $S$ is nondyadic. The [previous bound](three-neighbors.md)
  has a shorter gap at greater height.
* **Irrationality test.** Take $X^{-1/300}\le E=E(X)\le 1$
  with $E(X)\to0$. Then $S$ is irrational if and only if at
  unbounded scales there is a pair with
  $$
       0<|p-i|\le2Z,\qquad
       \max(A,B)\le T(E),\qquad |A s_p-Bs_i|<E.                 \tag{1}
  $$
  In particular $E=X^{-1/300}$ allows height below
  $X^{37/19}$ for all sufficiently large $X$, and gap
  $O(X^{21/40})$. In the irrational case, every integer
  scale in $[X,1.02X]$ succeeds for arbitrarily large $X$.

In fact a sparse list suffices. For each scale choose **any**
integer $1\le F\le(\log_2 X)/1000$ with $F=2\bmod4$. For
example take the largest primorial within this bound. It
includes all primes through $(1-o(1))\ln\ln X$ in the sense
that every fixed smaller leading constant works, by the
[prime number theorem](https://dlmf.nist.gov/27.12.E5).
It suffices to allow just the following two families.

| Family | Gap | Height bound |
|---|---|---|
| Initial pairs | $0<\lvert p-i\rvert\le H$ | $T(E)$ |
| Continuing pairs | $p-i\equiv F\bmod 4F$, $0<p-i\le2Z$ | $T_1(E)=\lceil 10^5\cdot 2^{8F} X/E\rceil$ |

The initial pairs can all be chosen inside **one** interval
of length $H+O(1)$ in $[2.53X,2.56X]$. They number $O(H)$.
The continuing pairs need only $O(X/F)$ tests, each specified
before computing the real tails. The bound $T_1(E)$ is at most
$X^{1.012}$ eventually. With $E=1/\ln X$ and
$F=o(\ln X)$ it is $X^{1+o(1)}$.

**Finite implication.** Even for a single scale, failure of
the strict error target on these lists forces coprime positive
integers $D,h_n$ with one common odd $D\le 1/E$ throughout
$2.45X\le n\le2.53X$ such that
$$
 h_{n+1}=2h_n-Da_{n+1},\qquad
             |s_n-h_n/D|\le 2^{-0.005X}.                       \tag{2}
$$
The recurrence is for adjacent indices in the interval.
In particular a failure with $E=1$ forces integer approximations.
We have no proof that (2) must fail at unbounded scales.

## 2. The initial pairs

Use the [power of three construction](cube-factor-primes.md)
in $I=(2.54X,2.55X]$. Its interval conditions hold eventually
since $7.75/19<0.4125$. Choose a cluster from that result and
keep $\lceil e^{2.9L/V}\rceil$ primes in it. Call the last
$p_0$. Set $N=p_0-H$. The initial tests are as follows.

1. Test $p_0$ with $p_0-1,p_0-2,p_0+1$ and with every multiple
   of four in $[N,p_0)$.
2. From the retained cluster omit primes within $20\log_2 X$
   of $N$ or $p_0$. For every remaining $p\ge r$
   test $p$ with $r-1$.

These tests have even partner half-totients by the construction
and the formula for multiples of four. The second list has size
$O(e^{5.8L/V})=o(H)$. All the indicated distances are at most $H$.

Suppose no test gives error below $E$ at height $T=T(E)$.
We give the estimates for the sharper height explicitly.
Use [the three integers](three-neighbors.md#1-the-three-integers)
at $p_0$,
$$
  a=(p_0-1)/2,\qquad W_1=a,\quad W_2=a+\varphi(a),\quad
  W_f=\varphi(a+1).
$$
Their gcd is at least $Y^{1.1}$ and their lcm is
$\gg X^2 Y^{2.2}$. For the three immediate partners the
[two-coordinate alternative](two-heights.md#1-a-two-coordinate-alternative)
gives positive coprime $u_j,v_j\ll X/E$, $u_j$ even, $v_j$ odd,
with $|u_j s_{p_0}-v_j s_i|\le8X/T$. The recurrence gives
$$
        |d_j s_{p_0}-v_j W_j|\le32X/T,\qquad
        d_j=2^j u_j-v_j\ (j=1,2),\quad d_f=2v_f-u_f.
$$
All $d_j$ are positive since the $W_j$ are positive integers
and $X/T=o(1)$. The cross determinants are divisible by
the common gcd and have size at most
$$
      O(X^2/(TE))=O(Y^{1.1}\sqrt E/L)=o(Y^{1.1}).
$$
Thus the fractions $v_j W_j/d_j$ coincide. Write their
reduced value $h_{p_0}/D$, and $d_j=D t_j$. In particular
$D$ is odd because $d_1$ is. With $t=\max_j t_j$,
$$
    X^2Y^{2.2}\ll h_{p_0}t_1t_2t_f\ll DX t^3\ll X^2t^2/E
$$
by divisibility of $h_{p_0}t_j$ by $W_j$ and $Dt\ll X/E$.
Consequently $t\gg Y^{1.1}\sqrt E$, so
$$
 D\ll XY^{-1.1}E^{-3/2},\qquad
 |D s_{p_0}-h_{p_0}|\ll X/(Tt)\ll E/(XL).                      \tag{3}
$$

Define $h_i=(h_{i+1}+D a_{i+1})/2$ backwards. It obeys
$$
               D s_i-h_i=2^{i-p_0}(D s_{p_0}-h_{p_0}).         \tag{4}
$$
For a tested multiple of four $i$, if the preceding step of
this descending induction has integral value, $16h_i$ is
integral. The same alternative at $p_0,i$ supplies $u_i,v_i$
as above, hence
$$
  |u_i h_{p_0}-v_i h_i|
       \ll DX/T+(X/E)|D s_{p_0}-h_{p_0}|\ll 1/L.
$$
The left side vanishes and $v_i$ is odd. Therefore $h_i$
is integral, as are all intervening coordinates by the forward
recurrence. We have integrality down to the first multiple
of four $N_0\ge N$. All coordinates there are positive,
$O(DX)$ and coprime to $D$ by (3), (4) and oddness of $D$.

Now apply [the cross gcd argument](three-neighbors.md#3-absolute-error-at-every-scale)
to the second list. Its only inputs are the size of the
cluster, pairwise coprimality of the $a_p$, $2h_{p-1}-h_p=D a_p$,
coprimality to $D$, the parity of the two coordinates and
$h_p,h_{p-1}\ll X^2$. These hold by construction and (3),
since $E\ge X^{-1/300}$. Parity follows from the recurrence
one step earlier.

It gives $p\ge r$ with $(h_p,h_{r-1})=1$. Both signs of
$A h_p-B h_{r-1}=\pm 1$ have positive solutions with
$A$ odd, coprime to $B$ and height $O(DX)=o(T)$. By (4),
$$
 D(A s_p-Bs_{r-1})=\pm1+
       (A-2^{r-1-p}B)(D s_p-h_p).
$$
The perturbation is $o(1)$ by the buffer of $20\log_2 X$.
Its first factor is positive for either sign since
$$
 (2^{p-r+1}A-B)h_{r-1}
    = A D\sum_{j=r}^{p}2^{p-j}a_j\ \pm1>0.
$$
Taking the sign opposing the perturbation gives absolute
error at most $1/D$, strictly below one if $S$ is nondyadic.
Indeed a zero perturbation for $D=1$ would make $s_{p_0}$
integral and $S$ dyadic. For $D>1$ the bound $1/D$ is already
strictly below one. This proves the unconditional claim at
$E=1$ and in general failure forces $D\le1/E$.

## 3. Changing the prime in the test

Fix one of the primes $r$ left on the second list, so that
$N_0< r<p_0-20\log_2 X$. This buffer is important. In all
further tests $p\le r$, so the error in (4) is smaller than
that in (3) by a factor of at least $X^{20}$.

Take, in descending order, all nonsquare integers
$$
       2.44X\le i<N_0,\qquad i\equiv r-F\bmod 4F .
$$
These numbers are $1\bmod4$. An odd integer $i$ with $a_i$
odd is a power of a single prime $3\bmod4$ by multiplicativity.
If also $i=1\bmod4$ it is a square. Thus all our partners have
$a_i$ even. The spacing is at most $8F$, including the first
step from $N_0$, since consecutive squares are farther apart
than $4F$.

* If $r-i\le2Z$ take $p=r$.
* Otherwise take any prime $p\equiv r\bmod 4F$ in
  $(i+Z,i+2Z]$.

These rules always give $p\equiv3\bmod8$ since $8\mid4F$.
The class is reduced because $r$ is a prime larger than $4F$.
The supply of primes follows from
[Alweiss and Luo, Theorem 2.3](https://arxiv.org/pdf/1707.05437#page=8).
Use their prime minorant with $x=4X$, $y=i+2Z$, $z=h=Z$
and $Q=4F$. Indeed $x/2\le y<x$, $z\ge x^{0.525}$ and
$Q\ll\ln X$ is within the allowed level. Parts (ii) and (iii)
give a lower bound
$$
        \gg \frac{Z}{\varphi(4F)\ln X}
$$
for the prime count in this class, since the absolute
discrepancy with exponent four is $O(Z/(\ln X)^4)$.

Assume that every such pair also misses the strict error
target at height $T_1(E)$. Suppose inductively that integrality
is known back to the previous tested index $i+l$, starting
at $N_0$. Then $l\le8F$, $2^l h_i$ is integral and
**$h_p$ is already integral**, since $p\ge i+l$ even after
the change of prime. The two-coordinate alternative now gives
$u,v\le\lceil16X/E\rceil$ with $v$ odd and
$|u s_p-v s_i|\le8X/T_1(E)$. Therefore
$$
   2^l |u h_p-v h_i|
       \le 2^{8F}\left(8DX/T_1(E)+O(X^{-20}/L)\right)<1,
$$
using $D\le1/E$ and the buffer. Thus $v h_i=u h_p$.
As $v$ is odd, $h_i$ is integral. The intervening values are
integral by forward recurrence, so this continues all the way
down, including every future prime we use.

Equation (4) still holds with the **original** $p_0$.
No errors are accumulated in changing the prime. The interval
in (2) is now covered, at distance at least $0.01X$ below
$p_0$. This proves (2).

## 4. Overlap across scales

If $S$ is rational with odd denominator part $q$, eventually
$q s_i$ is integral and has the parity of $a_i$ by
$s_i=2s_{i-1}-a_i$. Thus every allowed pair has
$q|A s_p-Bs_i|\ge1$. This precludes (1) eventually when
$E(X)\to0$.

Conversely, suppose there is a failed scale in every interval
$[X,1.02X]$ for all sufficiently large integers $X$. Consecutive
failed scales $X<X'$ then have $X'\le1.02(X+1)$. Their
intervals in (2) overlap because $2.45\cdot1.02<2.53$.
At a shared index the two approximations to $s_n$ coincide,
since their denominators are polynomially bounded and their
errors exponentially small.

On each interval, replacing $s_n$ by $h_n/D$ in
$$
       S=\sum_{j\le n}2^{-j}\varphi(j)+2^{1-n}s_n
$$
gives the same rational for every $n$ there by the recurrence.
Successive intervals therefore give the identical rational,
whose error tends to zero. This proves rationality and the
stated stronger conclusion about runs of successful scales.
