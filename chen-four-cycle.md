# Four strict returns on a cycle

We give a four-edge version of the
[cycle test](chen-odd-chain.md#7-an-integer-calculated-around-the-cycle).
Two edges come from an early interval and two from a later supply.
Both early edges end at the same physical position when oriented
toward the larger index. This gives a short nonzero coefficient
in the rational approximation even though there are two early
errors to control.

## 1. Statements

Write $L=\ln X$, $B=\ln L$, $F=\lfloor B\rfloor$ and
$$
 a_i=\varphi(i)/2,\quad P_2=0,\quad P_i=2P_{i-1}+a_i,\quad
 T_i=\sum_{j\ge0}2^{-1-j}a_{i+j},\quad W_i=2a_i+a_{i+1}
 \qquad(i\ge3).
$$
For every sufficiently large integer $X$ there is a cycle of
four distinct physical positions in $[1.46X,1.48X]$, in order
$$
                       u,\ p,\ v,\ p',\ u .
$$
Here $p,p'$ are primes $3\bmod4$ and $a_u,a_v$ are even.
All four links have unit signs and odd current pairing.
The early links are $p\to v\to p'$ and the late ones are
$p'\to u\to p$. Each link $i$ has its own depth $K_i$.
For positions $x\to y$, the two original centers are
$x+K_i+1,y+K_i+1$. All eight centers are distinct.

At every link, writing the two centers in increasing order
as $j<n$, we have $W_n=W_j$, $a_n\ne a_j$ and the visible
strict levels
$$
        m,\ r,\ m+2,\qquad m=1+v_2(P_{n-1}-P_{j-1}),\qquad
        r=1+v_2(a_n-a_j)<m .
$$
For each link the **oriented** tail difference
$U_i(K_i)=T_{y+K_i+1}-T_{x+K_i+1}$ satisfies
$$
        |U_i(K_i)-J_i|\le1/F,\qquad J_i\in2\mathbb Z\setminus\{0\}.
$$
Use the integer $D$ of Section 3. We have two versions.

* **Separated scales.** The two early gaps are $o(X/B^A)$
  for every fixed $A>0$. Both late gaps are at least $X/B^{C_0}$
  for a fixed $C_0$. If $S=\sum_{n\ge1}\varphi(n)2^{-n}$ is
  irrational, at unbounded $X$ every cycle constructed below
  has $D\ne0$ at every integer scale in $[X,1.01X]$.
* **Short interval.** Put
  $H_X=\lfloor X\exp(-cL/\sqrt{B\ln B})\rfloor$ for a fixed
  sufficiently small $c>0$. All eight centers lie in the interval
  of length $17H_X$ starting at $\lceil2.5X\rceil$.
  Here $|U_i(K_i)-J_i|\le2^{-B/5}$
  on all four links. If $S$ is irrational the same assertion
  holds on $[X,X+H_X]$ in place of $[X,1.01X]$.
  The integer $D$ uses the roundings and $O(H_X)$ intervening
  entries.

In either version one cycle with $D\ne0$ at each of unbounded
scales would prove irrationality. We do not establish this
nonvanishing.

## 2. Two sets of gaps

We need two matchings, one early and one late, with disjoint
ranges of centers. Each will supply at least $X^{1/2+\eta}$
distinct positive gaps for a fixed $\eta>0$.

For the short interval use the
[repeated-gap theorem](chen-repeated.md#1-result)
with $\alpha=\beta=\gamma=1/5$ and $u=w=1$, taking $c$
as there. Put $H=H_X$ and $b=\lceil2.5X\rceil$. Use the
intervals $[b,b+H]$ and $[b+16H,b+17H]$ independently.
Each matching has $X^{1-o(1)}$ disjoint pairs, each entering
level is $o(X)$ and the
[fixed-gap bound](chen-gap-fiber.md#1-the-centers-and-the-uniform-estimate)
gives the asserted number of gaps. Choose the factor
hierarchy there in both applications.

For separated scales use the same early construction at
$X'=\lfloor.9X\rfloor$ on $[b,b+H]$ with $b=\lceil2.30X\rceil$
and $H=H_{X'}$. This lies inside $[2.4X',2.7X']$.
For the late supply take the
[strict pairs of the gap walk](chen-gap-walk.md#2-a-family-of-strict-pairs)
in $[2.4X,2.7X]$. Here each gap is between $X/B^{C_0}$
and $o(X)$, and $m\le .9X$. To obtain the required matching,
first [prune high degrees before grouping](chen-coverage.md#2-the-sampling-input-with-a-flexible-extra-prime).
In detail, with $M_0=X\mathfrak P/L^2$ and
$E_0=XG\mathfrak P^2/L^4$ in the notation there, all
distinct-center $W$ collisions cost $O(E_0)$ before the tail
tests by the [averaged line estimate (5) at divisor one](chen-fixed-walk.md#3-averaging-the-line-sieve-conditional-on-divisibility)
and the upper sieve, including the $X^{1-\Omega(1)}$ cost
of the exceptional lines separately. This estimate holds for the original
$Y=B^a$ with $a$ sufficiently large. Deleting centers of
degree above $C E_0/M_0$ costs $O(M_0/C)$ centers. Take $C$
large, leaving $\gg M_0$ centers. Grouping and the same upper
bounds for deletions still give $\gg E_0/B$ suitable pairs.
Greedy matching leaves $\gg M_0/B=X^{1-o(1)}$ disjoint pairs.

The fixed-gap estimate applies also here. Its proof only uses
the sizes, squarefreeness and factorization of the multipliers.
The extra prime $\ell$ on the even multiplier is distinct
from all ordinary slot primes and does not divide the odd
multiplier. To absorb its size replace the upper-bound exponent
$\epsilon_0$ there by $2\epsilon_0$, keeping the hierarchy.
Thus in either version both sets have the stated size after
decreasing $\eta$.

Thin the two sets to disjoint sets $\mathcal E,\mathcal L$
of early and late gaps, each of size $\gg X^{1/2+\eta}$,
by choosing half the smaller size first on one side and
deleting those choices from the other. Keep one original
matched pair per gap.

For every $h\in\mathcal E$, $g\in\mathcal L$ there are
$\gg X/L$ primes $p\equiv3\bmod4$ in $[1.465X,1.475X]$
for which both $a_{p+h}$ and $a_{p+g}$ are even. Indeed
each nonzero shift excludes $o(X/L)$ primes uniformly by
the [translated-prime sieve](halfway.md#2-two-positions-within-42k-of-the-target).
Send the triple to
$$
                       (u,v)=(p+g,p+h).
$$
All positions lie in $[1.46X,1.48X]$ since the gaps are
$o(X)$. There are $\gg X^{2+2\eta}/L$ triples and $O(X^2)$
images, so one image has $\gg X^{2\eta}/L$ preimages, necessarily
with different primes $p,p'$. We have $u\ne v$ and both
exceed both primes. The two early gaps $v-p,v-p'$ are
distinct, as are the two late gaps $u-p,u-p'$. Therefore
the four original matched pairs use eight distinct centers.
In fact all links from these primes to $u$ and $v$ use
disjoint original centers, and any two primes give a cycle.

Place the larger center over the larger position on each
link. This determines the depth. The two early depths
differ by at most $H$ since both use $v$ and their larger
centers lie in $[b,b+H]$. Write $K_E$ for their maximum.
In the separated version the early depths are in
$[.82X-O(1),.84X+o(X)]$ and both late depths are in
$[.92X-O(1),1.24X]$. Thus both late depths exceed $K_E$
by at least $.07X$. In the short version $|u-v|\le H$
since $u-p,v-p\le H$. Both late depths therefore exceed
$K_E$ by at least $14H$, and the span of the four depths
is at most $18H$. All four are $1.02X-O(1)$ to
$1.04X+o(X)$ in this version.

Throughout the span of the depths and two steps further,
all positions are legal since the depths are between
$.82X-O(1)$ and $1.24X+2$. The entering levels quoted above
ensure $m+2<K_i$ on each link. Thus the original levels
survive truncation by the [two-position identity](two-unit-return.md#6-returning-to-the-two-columns).

## 3. The defect and the approximation

For $x\to y$ put
$$
 U_i(t)=T_{y+t+1}-T_{x+t+1},\quad
 V_i(t)=P_{y+t}-P_{x+t},\quad
 b_i(t)=a_{y+t+1}-a_{x+t+1}.
$$
As in the [general cycle test](chen-odd-chain.md#7-an-integer-calculated-around-the-cycle),
put $K_*=\max_i K_i$ and compute
$$
 D=\sum_i\left(2^{K_*-K_i}J_i-
       \sum_{t=K_i}^{K_*-1}2^{K_*-1-t}b_i(t)\right).
$$
With $\epsilon_i=U_i(K_i)-J_i$, the recurrences
$U_i(t+1)=2U_i(t)-b_i(t)$ and $V_i(t+1)=2V_i(t)+b_i(t)$
and telescoping at $K_*$ give
$$
       D=-\sum_i2^{K_*-K_i}\epsilon_i
         =\sum_i2^{K_*-K_i}(V_i(K_i)+J_i).                     \tag{1}
$$
If $S$ is rational with odd denominator part $q$,
$P_{n-1}+T_n=2^{n-2}(S-3/4)$ gives $qU_i(K_i)\in\mathbb Z$
eventually. Since $F\to\infty$, every $\epsilon_i$ then
vanishes. This proves one direction.

Suppose $D=0$. Let $W=.07X$ in the separated version and
$W=14H$ in the short version. Divide the error sum in
(1) by $2^{K_*-K_E}$ and bound the two late errors to obtain
$$
           \left|\sum_{i\ {\rm early}}2^{K_E-K_i}\epsilon_i\right|
                                    \le 2^{1-W}/F.              \tag{2}
$$
At $K_E$ the two early links telescope from $p$ to $p'$.
Their three centers at that depth are in $[b,b+2H]$
because the depth increases were at most $H$. In particular
$$
             q_X=\left|2^{p'+K_E+1-b}-2^{p+K_E+1-b}\right|
                           \in[1,2^{2H}]\cap\mathbb Z.
$$
It is nonzero because the two primes are distinct. Since
$U_i+V_i$ doubles and $V_i(K_i)+J_i$ is integral on each
early link, (2) implies, with $\theta=S-3/4$,
$$
       \|q_X2^{b-2}\theta\|\le 2^{-E_X},\qquad
 E_X=\begin{cases}
        .06X &\text{separated scales},\\
        13H  &\text{short interval}.
     \end{cases}                                               \tag{3}
$$

For either version, if every sufficiently late run in
Section 1 contains a scale with some zero defect, take
consecutive such scales $X<X_1$. Write $b_1,H_1$ for the
later parameters. In the separated version
$X_1\le1.01(X+1)$, so $b_1-b\le.024X$ eventually and
$H,H_1=o(X)$. In the short version
$X_1\le X+1+H_{X+1}$, hence $H_1\sim H$ and $b_1-b\le3H$.
The asymptotic follows by taking logarithms in the formula
for $H_X$, since $X_1/X\to1$ and the derivative of
$y-cy/\sqrt{\ln y\ln\ln y}$ is bounded for large $y$.

Use the nearest integers in (3) to approximate $\theta$
with denominators $q_X2^{b-2}$ and $q_{X_1}2^{b_1-2}$.
If the rationals differ, their separation is at least
$1/(q_Xq_{X_1}2^{b_1-2})$. Yet multiplication by this
denominator bounds the sum of the errors by
$$
 q_{X_1}2^{b_1-b-E_X}+q_X2^{-E_{X_1}}=o(1)
$$
in both cases. Thus the rationals eventually agree and
their limit $\theta$ is rational. This proves the tests.

A nonzero defect also gives a two-position measurement.
Some nonzero $V_i(K_i)+J_i$ in (1) has valuation $r_i$
such that
$$
      r_i\le K_i-\min_j K_j+\log_2(4/F),
$$
since the smallest valuation of the summands in the last
sum of (1) is at most $v_2(D)$, and the error sum gives
$v_2(D)\le\log_2|D|\le K_*-\min_j K_j+\log_2(4/F)$.
For large $X$, at depth $K_i-r_i-1\ge\min_j K_j$ the same
two signed positions have tail difference within
$2^{-r_i-1}/F$ of a half-integer, by dividing $U_i+V_i$
by $2^{r_i+1}$ and removing the integer prefix.
