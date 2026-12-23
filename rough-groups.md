# Cancellation after removing smooth factors

Let $K\ge1$ and let $y$ be a nonzero integer vector with finite support
in $[K+3,N]$, where $N=\max\operatorname{supp} y$. Put
$$
 F_j=\sum_n y_n\varphi(n+j)/2,\qquad
 W=\sum_{j=1}^K 2^{K-j}F_j,\qquad
 H=\sum_n |y_n|(n+K+2).
$$
We study the [odd witness](ternary-scalar.md) conditions
$$
 F_0\text{ odd},\qquad W=0,\qquad H<2^{K+1}. \tag{1}
$$

For $z\ge 2$ call $s$ smooth if its prime divisors are $\le z$ and
$r$ rough if its prime divisors are $>z$. The decomposition $t=sr$ is
unique, with 1 allowed in both roles. Group the **numerical** arguments
$t=n+j$ by their rough part $r$, including terms from different shifts.
Write
$$
 C_t=\sum_{j=1}^K2^{K-j}y_{t-j},\qquad
 G_r=\sum_{s\ \mathrm{smooth}}\varphi(s) C_{sr},
 \qquad 2W=\sum_{r\ \mathrm{rough}} \varphi(r)G_r .
$$
The last equality uses multiplicativity. These groups can cross the
proportionality classes of the [affine argument](affine-limit.md).
They are the sets on which the allowed changes in
[the small-prime comparison](comparison.md) act.

**Conclusion at polynomial indices.** Fix $0<\delta<1$, $A>1$, a
nonnegative integer $w$, and $0<\theta<1/(w+2)$. Suppose (1) holds,
$N\le K^A$ and $H\le 2^{(1-\delta)K}$. At $z=K^\theta$ there are
$\gg_{\delta,A,w,\theta} K/\log K$ distinct rough parts $r$, all with
at least $w+1$ distinct prime factors, for which

* the $G_r$ have distinct subset sums modulo $2^K$,
* the actual contributions $\varphi(r)G_r$ also have distinct subset
  sums modulo $2^K$,
* in both assertions any two different subset sums are separated by
  at least $2^{(1-\delta/2)K}$ modulo $2^K$ for sufficiently large $K$.

In particular these contributions cannot cancel among themselves.
This works even if the method allows arbitrary treatment of all groups
with at most $w$ distinct large prime factors. For the **individual**
constraints $F_1=\cdots=F_K=0$, at least this many groups have linearly
independent contribution vectors, without any height or parity assumption.
These are restrictions on possible cancellations. They do not rule out
cancellation against the other groups.

## 1. Exact control by the binary moment

Set $Y=\sum_n 2^n y_n$. For positive $t$ put
$$
 R_t=\sum_{n<t-K} 2^{K+n-t} y_n .
$$
Then
$$
 C_t+2^K y_t\equiv 2^{K-t}Y-R_t\pmod{2^{K+1}},
 \qquad \sum_{t\ge1} t|R_t|\le H. \tag{2}
$$
Indeed the missing terms with $n>t$ are multiples of $2^{K+1}$.
In the absolute sum a given $n$ has weight
$\sum_{j\ge1}2^{-j}(n+K+j)=n+K+2$.
If $Y=0$, multiply (2) by $\varphi(t)/2$ for $3\le t\le N+K$ and
sum. The left side gives $W+2^K F_0\equiv 2^K\pmod{2^{K+1}}$,
whereas the right side has absolute value at most $H/2<2^K$.
Hence $Y\ne0$.

Write $d=\lfloor\log_2|Y|\rfloor$. We have
$$
 K+3\le d\le N+\log_2\|y\|_1\le H.
$$
The first inequality follows from $2^{K+3}\mid Y$. For the last one
use $H\ge N+\|y\|_1$. Everything below uses only $Y\ne0$ and the
size estimates, so it applies to any such vector even without (1).

## 2. Which small relations are possible?

Let $M\ge1$. Choose integers $L,U$ such that
$$
 d+4+\lceil\log_2 M\rceil\le L\le U
 \le d+K-3-\log_2(MH/d). \tag{3}
$$
In particular $U\le d+K<2L$. For **any** integer coefficients $b_t$
supported on $[L,U]\cup[2L,\infty)$ with
$$
 |b_t|\le M\quad (L\le t\le U),\qquad
 |b_t|\le Mt/L\quad (t\ge 2L)
$$
we have
$$
 \sum_{t=L}^U 2^{-t} b_t\ne0
 \quad\Longrightarrow\quad
 \operatorname{dist}\left(\sum_t b_t C_t,2^K\mathbb Z\right)
 \ge 2^{K+d-U-1}. \tag{4}
$$
One may first set $b_t=0$ for $t>N+K$ in the second interval, since
$C_t=0$ there. In fact the upper end in (3) is at most $N+K$,
as will also follow by taking a single $b_U=1$ in the proof.

To prove (4), reduce (2) modulo $2^K$ and sum over the finite set
of indices in the two intervals with the indicated coefficients.
The total contribution of the $R_t$ has magnitude at most $MH/L$.
The part of $2^KY\sum b_t2^{-t}$ from $t\ge 2L$ has magnitude at most
$$
 M 2^{K+d+2-2L}(2L+1)/L\le M\le MH/d ,
$$
using $L\ge d+4$ and $d\ge K+3$. The main term
$2^KY\sum_{t=L}^U b_t2^{-t}$ has magnitude at most
$M 2^{K+d+2-L}\le 2^{K-2}$. If nonzero, it has magnitude at least
$2^{K+d-U}\ge 8MH/d$ by integrality. Thus the combined error is
at most a quarter of its magnitude and the result follows.

For rough $r\in[L,U]$ and integers $v_r$ with $|v_r|\le M$, we may
take $b_{sr}=\varphi(s)v_r$ for every smooth $s$, setting all other
entries to zero. Indeed $sr\ge 2L$ when $s>1$, and
$\varphi(s)\le s\le sr/L$. The groups are disjoint. Thus
$$
 \sum_r v_r 2^{-r}\ne0
 \quad\Longrightarrow\quad
 \operatorname{dist}\left(\sum_r v_r G_r,2^K\mathbb Z\right)
 \ge 2^{K+d-U-1}. \tag{5}
$$
In particular, take $M=1$. Every nonzero ternary combination on
these rough parts meets the hypothesis, by uniqueness of binary
expansion for finite subsets. The same statement holds after deleting
any terms $s>1$ from any of the groups. More generally one can replace
$\varphi(s)$ by **any** integers of absolute value at most $s$ for
$s>1$. Even disjointness is unnecessary for the one-group estimate.
In (4) take only $b_r=1$ in the first interval and any such weights
on the multiples $sr$ in the second. For instance the ratio
$\varphi(sr)/\varphi(r)$ is always an integer at most $s$, without a
coprimality condition. The same interval works for every cutoff $z$.

For the actual contributions, use $M=2d$ and
$v_r=\epsilon_r\varphi(r)$ for $\epsilon_r\in\{-1,0,1\}$.
This respects the bound since $r\le U<2d$. When $N\le K^A$,
$H\le 2^{(1-\delta)K}$ and $z=K^\theta$, we have $d\le N+K$.
All rough $r$ in the interval are odd, with $\varphi(r)=(1-o(1))r$
uniformly, since the number of their prime factors is bounded by
$\log(2d)/\log z=O_{A,\theta}(1)$. If $r$ is the least index with
$\epsilon_r\ne0$, the later terms in the dyadic sum, after scaling
by $2^r$, have total absolute value at most
$$
 \sum_{i\ge1} (r+2i)4^{-i}=r/3+8/9<\varphi(r)
$$
for large $K$. This proves the hypothesis of (5) once again. In
particular positivity is unnecessary for the asserted separation.

Take $L=d+4+\lceil\log_2(2d)\rceil$ and
$U=d+\lfloor\delta K/2\rfloor-1$. These satisfy (3) with $M=2d$
for large $K$. The interval has length $\asymp_\delta K$ and
(5) gives the claimed separation. It remains to count the rough
parts in the interval.

## 3. Counting even after setting aside almost primes

Fix $w,\theta$ as in the conclusion and $z=K^\theta$. In every
interval $I$ of $\asymp K$ consecutive integers between $K$ and
$K^{O(1)}$ there are $\gg K/\log K$ rough integers with at least
$w+1$ distinct prime factors. The constants may depend on $w,\theta$
and the constants in the interval bounds.

We recall the needed lower bound from the linear sieve of
Friedlander and Iwaniec, *Opera de Cribro*, Theorem 11.12, in
[the formulation of Tao, Supplement 5, Theorem 2 and equations
(11), (13)](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/).
For any fixed $\eta>0$, an interval of $X\ge z^{2+\eta}$ consecutive
integers contains $\gg_\eta X/\log z$ rough integers, uniformly in
its location for sufficiently large $z$. Indeed apply the lower sieve
to divisibility by primes $<z+1$ with density $1/p$, level
$D=(z+1)^u$ for $2<u<\min(3,2+\eta)$, and the indicator of the
interval. Every squarefree modulus has remainder of magnitude at most
one, so the total error is $O(D)=o(X/\log z)$. The lower sieve
function $2e^\gamma\log(u-1)/u$ is positive and the product over
primes has size $\asymp1/\log z$ by Mertens' theorem. This slightly
stronger sifting avoids any endpoint issue at $z$.

Choose $\beta>\theta$ and $\eta>0$ so that
$w\beta+(2+\eta)\theta<1$. Take $m$ to be the product of $w$
distinct primes in $(K^\theta,K^\beta]$, using $m=1$ for $w=0$.
Then $I/m$ contains $\asymp K/m$ consecutive integers, more than
$z^{2+\eta}$ for large $K$. The sieve supplies
$\gg K/(m\log K)$ rough integers $v$ there. We have $v>1$, and
discarding the $v$ divisible by a prime of $m$ costs at most
$w(O(K/(mz))+1)=o(K/(m\log K))$. Now $mv$ is rough with at least
$w+1$ distinct prime factors.

The sum of $1/m$ over these choices is bounded below by a positive
constant. Indeed Mertens' theorem gives
$\sum_{K^\theta<p\le K^\beta}1/p=\log(\beta/\theta)+o(1)$,
and repeated primes in its fixed $w$-th power cost $o(1)$.
Each $r=mv$ is counted boundedly often since $r\le K^{O(1)}$
and every prime divisor exceeds $K^\theta$. This proves the count.

## 4. Individual shifts

For each rough $r$ form the vector
$$
 V_r=\left(\sum_{s\ \mathrm{smooth}}\varphi(s)y_{sr-j}\right)_{1\le j\le K}.
$$
Then $2(F_j)_{j=1}^K=\sum_r\varphi(r)V_r$. For every rough
$r=N+i$, $1\le i\le K$, the coordinates before $i$ vanish and
coordinate $i$ equals $y_N\ne0$. Thus these $V_r$ are linearly
independent by triangularity. The same holds over each prime field
in which $y_N$ is nonzero. In the polynomial range Section 3 applied
to $[N+1,N+K]$ gives the claimed number of groups even with the
extra prime factor requirement. If all the individual pairings
vanish, the remaining groups must cancel the sum of these nonzero
independent contributions.

For this last argument only $N\ge K+3$ and the support condition
are used before counting. For the single weighted equation, keeping
the odd pairing in (1) ensures the nonzero binary moment needed in
Section 1. The argument gives no contradiction to an odd witness
that uses general arithmetic relations among different rough parts.
