# Prescribed slopes for two positions with a common odd partner

Use $a_i=\varphi(i)/2$, $W(i)=2a_i+a_{i+1}$ and the
[prefix, tail and level notation](chen-tilt.md#1-statement).
Write $L=\ln X$, $B=\ln L$, and take
$$
 \mathcal D=\frac{\pi^2}{3}\frac{B^2}{\ln B}
             +\xi\,\frac{B^2}{(\ln B)^{3/2}},\qquad \xi<4\pi^3/9 .
$$

**Claim.** Fix any real slope $\theta$ and any $A>0$.
At every sufficiently large scale there are $X^{1-o(1)}$
disjoint groups of centers in $[2.4X,2.7X]$, each of size at least
$\lfloor\exp(B^{4/5})\rfloor$, with these properties.

* The value of $W$ is constant in a group. For every two members
  $n>v$, the first increment $d=a_n-a_v$ is nonzero and
  $a_{n+1}-a_{v+1}=-2d$. Moreover
  $$
      \left|\frac{d}{n-v}-\theta\right|\le L^{-A},\qquad
      \frac{X}{C R L}\le n-v\le \frac{CX}{R},
      \qquad R=X^{\epsilon_0/s},
  $$
  with fixed $C,\epsilon_0>0$ and
  $s=\lfloor 2B+2\pi B/\sqrt{\ln B}\rfloor$.
  The points $(n,a_n)$ in a group are in strictly convex position
  on a lower chain, so no three are collinear.
* Every such pair has a visible strict return at levels
  $m,r',m+2$ with $m-r'\ge B^{9/10}$ and $m\ll X/R$.
  The signed normalized errors satisfy
  $$
                0<|e_{-1}|=|e_1|\le X\exp(-\mathcal D).
  $$
* Choose **any** one member $i$ of a group. At $\gg X/L$ common
  depths $K\in[X,1.03X]$ the half-totient at $i-1-K$ is odd and
  all the other current half-totients $a_{j-1-K}$ in that group
  are even. Thus every comparison with $i$ works at once, each
  with just two unit signs and the same positions through the
  three steps. The depths may depend on $i$.

One can choose the distinguished member and retain
$\gg\exp(B^{4/5})/B$ partners on one side of it with the **same
three levels**. In fact take the smallest entering level $m$ in
the group. The labels $P_{n-1}$ agree modulo $2^{m-1}$ and
split into two nonempty classes modulo $2^m$. Choose the member
from the smaller class and use the larger for partners. All
comparisons across the classes enter at $m$. There are $O(B)$
possible middle levels by Section 2 below. Pigeonhole by middle
level and side of the distinguished member.

The error bound here still grows. The result controls the
geometry of many matches while leaving the question of vanishing
normalized error open.

## 1. Choosing two primes to control the slope

Start with the [short-gap construction](chen-short.md), using
the first value of $s$ there. We change just the prime choices
in the slots for $c$ and $d$. Write $J=\lfloor L\rfloor$,
$\tau=1/(100(1+|\theta|))$ and use the grid
$t=j\tau/J$ for $1\le j\le J$. For each grid point set
$$
 \begin{aligned}
  F(t)&=\theta t+L^{-A}t^2,\\
  x(t)&=7/10+t-2F(t),\qquad y(t)=7/10+t+8F(t),\\
  \delta&=L^{-A-4}.
 \end{aligned}
$$
Both $x,y$ stay in $[.55,.85]$. The first prime $p_c$ for
$c$ and the first prime $p_d$ for $d/2$ must satisfy
$$
       |R/p_c-x(t)|\le\delta,\qquad
       |R/p_d-y(t)|\le\delta .                                \tag{1}
$$
Use $[R^{3/2},R^2]$ for every other slot. These ranges identify
the two first primes from $c,d$. Their joint box (1) identifies
$t$ since $4x(t)+y(t)=5(7/10+t)$. This works even at slopes
$1/2$ and $-1/8$.

Keep all the restrictions on $p=1+2u_i v$ in
[the original prime count](chen-short.md#1-a-larger-pool-of-primes).
For a fixed allocation the reciprocal sum in each first slot
is $\gg\delta/(u_i B L)$. Indeed (1) gives an interval of
length $\asymp R\delta$ inside $[R,2R]$. Apply the same linear
sieve at level $L^{300}$ through $L^{100}$, subtracting the
Siegel–Walfisz estimates at the endpoints with a sufficiently
large fixed saving depending on $A$. This is valid since
$\ln R\asymp L/B$ and $u_i\le e^{6s}$. The exclusions of
$L^{O(1)}$ primes are negligible. For each other slot the old
lower bound $\gg 1/(Bu_i)$ still holds, since summing over the
full dyadic intervals of $[R^{3/2},R^2]$ gives a constant
harmonic sum over primes.

With the reciprocal probability measure on a first slot the
chance that a prime $\ell>L^{100}$ divides the residual $v$ is
$$
       \ll BL/\ell+BL e^{6s}/(R\delta).
$$
Indeed there are $O(1+R\delta/(u_i\ell))$ integer candidates
before primality. A specified prime is chosen with probability
$O(BL e^{6s}/(R\delta))$. Thus all coprimality exclusions still
cost $o(1)$ by the same union bounds, since each residual has
$O(L)$ prime factors.

Write $\mathfrak P_t=\sum 1/(cd)$ over the resulting distinct
multiplier pairs for this $t$. Counting ordered allocations as
in the link and dividing by at most $(s!)^2$ gives
$$
 \mathfrak P_t\gg
    \left(\frac{\delta}{L}\right)^2
    \frac{1}{(s!)^2}
    \left(\frac{\mathcal A}{G_o(C_1 B)^s}\right)^2 ,          \tag{2}
$$
with a fixed sufficiently large $C_1$. Here $\mathcal A$ is
the number of allowed allocations and $G_o$ the common odd
divisor there. Each summand is at most $X^{-2\epsilon_0}$,
whereas the right side is $\ge\exp(-O_A(B^2))$. Trim the
sets by adding pairs in any order up to the first partial sum
reaching a common lower bound from (2). Thus after trimming,
with $\mathfrak P=\sum_t\mathfrak P_t$, we have
$\mathfrak P_t\asymp\mathfrak P/J$ uniformly. The cost of
the two short intervals in the logarithm of the supply bound
is $O_A(B)$, absorbed by the error in (2) of the short-gap proof.

## 2. Extracting many centers at once

Use [Sections 2–6 of the short-gap proof](chen-short.md#2-large-primes-in-the-chen-multipliers)
on this set of multiplier pairs, with $u=0$, $w=\mathcal D$.
The additional prime exclusions in that proof were allowed
in Section 1. Put
$$
 \begin{aligned}
  G&=2^s G_o,\quad M=X\mathfrak P/L^2,\quad
  A_0=(X/G)e^{\mathcal D},\\
  r&=R_0=s+\lceil 3B^{9/10}\rceil,\qquad
  k=\lfloor r-s-B^{9/10}\rfloor .
 \end{aligned}
$$
Keep one common prime or semiprime type as there. The resulting
centers have total weight $\gg M$, individual weights bounded by
$\mathcal H$ and $2^r\mid P_{n-1}$. Use the key
$$
                    (W(n),\lfloor s_{n+1}e^{\mathcal D}/X\rfloor).
$$
There are $O(A_0)$ keys. On **any** subset of weight at least
a fixed positive multiple of $M$, the sum of squared key masses
is $\gg M^2/A_0$. This includes the diagonal, whose fraction
in the sum is $O(A_0\mathcal H/M)$ by Cauchy–Schwarz using the
actual subset mass. This fraction is $\exp(-\Omega(B^2/(\ln B)^{3/2}))$
by the strict margin on $\xi$.

Among off-diagonal pairs in the same key, discard pairs with
$2^{s-1+k}\mid a_n-a_v$ or
$|s_{n+1}-s_{v+1}|\le Xe^{-2\mathcal D}$. By
[(6) of the short-gap proof](chen-short.md#5-weighted-collision-bound)
at $(k,\mathcal D)$ and $(0,2\mathcal D)$, their total product
weight divided by $M^2/A_0$ is at most
$$
          (2^{-k}+e^{-\mathcal D})\exp(O(\sqrt B)).
$$
Also discard pairs from the same grid point. For each $t$
apply (6) at $(0,\mathcal D)$ just to its multiplier set,
using $\mathfrak P_t$ in place of $\mathfrak P$.
This upper bound is uniform over the sets in (2). Indeed the
line summation only uses their reciprocal weights, the
exceptional estimates absorb $\exp(O_A(B^2))$ losses, and all
the factor ranges are unchanged or narrower. Thus the additional
fraction is at most
$$
         \exp(O(\sqrt B))\frac{\sum_t\mathfrak P_t^2}
                                      {\mathfrak P^2}
             \ll \exp(O(\sqrt B))/J .
$$

Choose a key proportionally to its squared mass in the subset,
then draw $\lfloor\exp(B^{4/5})\rfloor$ independent centers
from it proportionally to their weights. Two draws repeat a
center or form a discarded pair with probability at most
$\exp(-\Omega(B^{9/10}))$. A union bound gives a group with
no such pairs. Remove the entire group and repeat until less
than half the total original mass remains. This gives at least
$\gg M/(\mathcal H\exp(B^{4/5}))=X^{1-o(1)}$ disjoint groups.

Within any group the choices of $r,k$ give the levels
$$
     m=M_{-1}>r,\qquad s\le r'=M_0=1+v_2(a_n-a_v)
         \le r-B^{9/10},\qquad M_1=m+2 .
$$
Indeed $2\Delta P_{-1}+\Delta a_0$ has the valuation of
$\Delta a_0$, and $W(n)=W(v)$ gives
$\Delta P_1=4\Delta P_{-1}$ and $\Delta s_1=4\Delta s_{-1}$.
The key and the second deletion give
$Xe^{-2\mathcal D}<|\Delta s_1|\le Xe^{-\mathcal D}$.

## 3. Reading the slope from multiplicativity

For the center $n$ with parameter $t$ all prime factors of $n$
and of $(n+1)/2$ except the two first primes are at least
$R^{3/2}$. There are $O(s)$ of them and $2\Vert n+1$.
Multiplicativity gives, uniformly,
$$
 \begin{aligned}
  2a_n&=n(1-x(t)/R+O(\delta/R)),\\
  4a_{n+1}&=(n+1)(1-y(t)/R+O(\delta/R)).
 \end{aligned}
$$
Here $s/\sqrt R=o(\delta)$. In a group set $N=(4W-1)/5$,
which is constant and $\asymp X$. Since $4x+y=5(7/10+t)$,
$$
 \begin{aligned}
 N &= n(1-(7/10+t)/R)+O(X\delta/R),\\
 n &= N+(N/R)(7/10+t+O(\delta)),\\
 a_n &= N/2+(N/R)(F(t)+O(\delta)).
 \end{aligned}                                                   \tag{3}
$$
The grid spacing is $\gg_\theta 1/L$. Consequently the ordering
of centers agrees with that of their parameters and the asserted
gap bounds follow. For different parameters $t,t'$ equation
(3) gives
$$
          \frac{a_n-a_v}{n-v}
             =\theta+L^{-A}(t+t')+O_\theta(L^{-A-3}).
$$
The total perturbation is less than $L^{-A}$ eventually.
For three increasing parameters the two successive slopes
increase strictly since the main difference is
$\gg_\theta L^{-A-1}$. This proves the convexity assertion.

## 4. Visibility and simultaneous odd pairing

Partition the larger centers into intervals of length $U=CX/R$
with $C$ sufficient for the gap bound. If a group contains a
pair with $m>\lfloor6U\rfloor$, select one such pair. All
selected pairs are disjoint. In any one interval their endpoints
lie in an interval of length $2U$. By the
[two-approximant bound](chen-precision.md#4-visibility-and-odd-pairing)
and the two bounds on $|\Delta s_1|$ in Section 2, their larger
centers lie in a span $O(1+\mathcal D)$. Discard all groups
giving a selected pair. This loses $O(R(1+\mathcal D))=X^{o(1)}$
groups. Every pair in every surviving group now has $m+2=o(X)$.

Fix any member $i$ of a surviving group. The
[prime translate argument](halfway.md#2-two-positions-within-42k-of-the-target)
gives $\gg X/L$ depths with $i-1-K$ prime congruent to $3\bmod4$.
For each other $j$, at most $O(XB^2/L^2+\sqrt X L)$ of these
depths have $a_{j-1-K}$ odd. Indeed this requires a second
prime, twice a prime, or one of the exceptional higher powers
listed there. The group size is $L^{o(1)}$, so the total loss
is $o(X/L)$. Each chosen comparison thus has odd pairing with
the same $K$. At depths $K,K+1,K+2$ the positions remain legal
and the prefix truncation preserves the levels, as in the
[two-column identity](two-unit-return.md#6-returning-to-the-two-columns).

## 5. Finite checks

The following four centers have $W=124008$. For each row the
given depth makes its own current position odd in half-totient
and all the others even.

| Center | Half-totient | Next half-totient | Depth |
|---:|---:|---:|---:|
| 153879 | 46620 | 30768 | 58792 |
| 154011 | 42960 | 38088 | 58812 |
| 157856 | 39456 | 45096 | 58793 |
| 158738 | 39330 | 45348 | 58814 |

The successive slopes are negative and strictly increasing.
All six pairs have strict drops. In particular the last center
gives levels $5,2,7$ against each other center at $K=58814$.

In a separate example $K=410442$ and center $985086$ give
**nine** partners with $W=793296$ at the identical levels
$3,2,5$. Only comparisons against the distinguished member are
claimed in this second example. These calculations illustrate
the shared odd pairing and levels independently of the
asymptotic prime choices. The [verifier](experiments/adjacent/returns/partners.py)
uses trial division, exact low bits and a nonzero tail check.
Run from the repository root with

~~~sh
python3 -B experiments/adjacent/returns/partners.py
~~~
