# Predicting a Möbius difference from one rounded digit

There is a version of the [two-position rectangle test](strict-rectangles.md)
with a **fixed rounding margin**. The main step is to subtract
one copy of the Möbius series in base eight. This changes the
weight at multiples of three in a finite square. Its nearest
integer at the two positions must now predict a difference
of Möbius values if the totient series is rational.

The positions can come from any one of the strict returns
specified below. We keep both signs and the odd pairing. The
depth varies in a scan, so this trades the original depth for
the fixed margin. One trial needs two short windows of divisor
calculations, using $\varphi$ and $\mu$ through $O(\sqrt X)$
once the positions are given. Checking the answer in the
first version also uses the two target Möbius values.
Section 5 removes the need for those answers.

## 1. The two positions

Put $S=\sum_{m\ge1}\varphi(m)2^{-m}$. Use all sufficiently large
integer scales $X$ and let
$$
 Q_X=\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor),
 \qquad I_X=[\lceil .85X\rceil,\lfloor .88X\rfloor].
$$
Fix one gap parameter $1\le g\le .025X$ divisible by $Q_X$
at each scale. For a choice with the strict two-position pattern,
use [the prescribed gap divisor](strict-rectangles.md#2-prescribing-the-gap-divisor-and-the-odd-position)
with $Q=3Q_X$. This is allowed by $\ln Q_X=O(\sqrt{\ln\ln X})$.
For the original centers $i>j$ in $[2.4X,2.7X]$ take
$g=(i-j)/3=o(X)$ and keep the positions
$$
                        +(i-1-K),\quad -(j-1-K)
$$
at any of the indicated odd-pairing depths $K$. They give
the three visible levels $m,r,m+2$ with $r<m$ at $K,K+1,K+2$.

At $n\in I_X$ use depth $K+3n+2-j$ on these positions.
The new centers are $3(n+g)+2,3n+2$. The depth lies between
$.85X+O(1)$ and $1.27X+O(1)$. The two positions lie between
$1.37X-O(1)$ and $1.70X$. For the upper position bound use
$i=j+o(X)$, or directly
$$
  2(K+3n+2-j)+2-(i-1-K)=3K+6n+7-2j-i\ge 7
$$
since $3+6(.85)=3(2.7)$. For the lower bound,
$j-1-K-(K+3n+2-j)\ge .10X-3$. These positions stay legal.
Only the earlier three depths have the asserted strict return.

## 2. A finite square and the test

Use
$$
 \begin{gathered}
 Y=\lfloor\sqrt{3X}\rfloor+1,\qquad
 c_a=\varphi(a)-\mathbf1_{3\mid a}\mu(a/3),\\
 C_Y=\sum_{d\le Y}\mu(d)\frac{2^d}{(2^d-1)^2}
                  -\sum_{a,d\le Y}\frac{c_a\mu(d)}{2^{ad}-1}.
 \end{gathered}
$$
At $n$ round $8^n(8^g-1)C_Y$ to the nearest integer, then
reduce modulo eight. Break ties upward. A **miss** means the
result differs from
$$
                       \mu(n)-\mu(n+g)\pmod8 .                  \tag{1}
$$
In particular $3,4,5$ are impossible answers under the prediction.

**Theorem.** For any allowed choice of one gap per scale,
$S$ is irrational if and only if there is a miss somewhere in
$I_X$ at unbounded scales. The same holds if the observation
before rounding is changed by at most $1/32$ modulo eight
at every trial, including the short computation in Section 4.
If $S$ is irrational then at unbounded scales **every** allowed
gap has a miss somewhere in $I_X$. The location can depend on
the gap. We have not proved that the three impossible answers
alone give an equivalence. Any one of them at unbounded scales
would suffice.

## 3. Why the digit detects irrationality

Write $M=\sum_{a\ge1}\mu(a)8^{-a}$. The identities
$$
        \sum_{a\mid r}c_a=r-\mathbf1_{r=3},\qquad
        \sum_{d\mid r}\mu(d)=\mathbf1_{r=1}
$$
give the two strips of the [Mersenne square](mersenne-square.md#1-two-finite-strips)
with one extra dyadic correction. Explicitly,
$$
 S-M=C_Y+\sum_{a\le Y}c_a2^{-a}
                  -\sum_{d\le Y}\mu(d)8^{-d}
                  +\sum_{a,d>Y}\frac{c_a\mu(d)}{2^{ad}-1}.
$$
Indeed the full strip at $d$ has kernel
$2^d/(2^d-1)^2-8^{-d}$. The corner is $O(Y2^{-(Y+1)^2})$
since $0\le c_a\le a$. The two dyadic sums vanish modulo
eight after multiplication by $8^n(8^g-1)$. Since
$3(n+g)\le2.715X$, the scaled corner is $O(2^{-.28X})$.
Consequently the reading before rounding, even after the
allowed change, is congruent modulo eight to
$$
           8^n(8^g-1)S+\mu(n)-\mu(n+g)+e_n,\qquad
           |e_n|\le 2/7+1/32+O(2^{-.28X})<.32 .                \tag{2}
$$
The $2/7$ comes from the two remaining base-eight tails,
starting at the next digit. All preceding Möbius digits
contribute multiples of eight.

If $S$ is rational with odd denominator part $q$, the order
of eight modulo $q$ divides $Q_X$ eventually, with order one
for $q=1$. Thus the first term of (2) is a multiple of eight
at every late scale. The prediction holds with a margin
greater than $.18$ in the rounding.

Conversely, if an entire scan at one gap succeeds then
$$
        \|8^{n-1}(8^g-1)S\|\le (.5+.32)/8<.103
                      \qquad(n\in I_X),                         \tag{3}
$$
with distance to the nearest integer. Since $9(.103)<1$,
the nearest integers multiply exactly by eight from one
step to the next. Writing $a,b$ for the first and last $n$
and $q_g=8^g-1$, we obtain a rational $p/(8^{a-1}q_g)$
approximating $S$ with error $\le .103/(8^{b-1}q_g)$.

Suppose every late scale has at least one such successful gap.
Use primes on the parameters at the next scale. The difference
of successive approximants times $8^{a'-1}q_g q_{g'}$ is
integral and bounded in magnitude by
$$
              .103\left(8^{a'-b}q_{g'}+8^{a'-b'}q_g\right)=o(1).
$$
Indeed $b-a'\ge .026X$ eventually and $g,g'\le .0252X$.
The approximants therefore agree eventually and have limit
$S$. This proves the theorem, also if we restrict the scales to
$X=\lfloor 1.004^k\rfloor$ since the same overlaps apply.
The same reasoning shows that
the irrational case forces misses even if one chooses favorable
rounding perturbations separately on every scan.

## 4. A calculation with short windows

For either $f=c$ or $f=\varphi$, at $Y<m\le Y^2$ compute
$$
 D_f(m)=\sum_{\substack{d\mid m,\ d\le Y\\r=m/d>Y}}
        \mu(d)\left(r-\sum_{\substack{a\mid r\\a\le Y}}f(a)\right).
                                                                    \tag{4}
$$
Then $D_f(m)=f(m)$. In fact the parenthesis is
$\sum_{a\mid r,\ a>Y}f(a)$ since $r>Y>3$.
In the resulting sum any $a>Y$ forces $d\le Y$.
Summing $\mu(d)$ over the divisors of $m/a$ leaves exactly
$a=m$.

With $J=\lceil\log_2 X\rceil+7$, set
$$
  B_f(n,g)=\sum_{\ell=-2}^J 2^{-\ell}
       \big(D_f(3(n+g)+\ell)-D_f(3n+\ell)\big).
$$
Use $B_c$ as the reading. Earlier terms of each shifted
series are multiples of eight. Each omitted tail is between
zero and $(3(n+g)+J+2)2^{-J}$, so the **difference** costs
at most this much. Even with the exponentially small corner
the total is less than $1/32$ eventually. Thus (4) with
$J+3$ slots per endpoint suffices. In particular the test
requires no exact reduction of a large common denominator.

The transformation is exact on the two windows. It does not
give independence of the predicted digit from the correct
answer. Evaluating (4) can use divisibility tests on the large
indices themselves.

## 5. A second test with no answer supplied

Here one needs just the two outputs, with no comparison to
large-index Möbius values. Write $\lambda(m)=(-1)^{\Omega(m)}$
for Liouville's function, counting prime factors with
multiplicity. Put $p=2^{v_2(g)}$ and $r=n\bmod p$ in $[0,p)$.
For this trial define
$$
 f(u)=
 \begin{cases}
  \lambda((u-r)/(2p)),& u>r,\quad 2p\mid u-r,\\
  0,&\text{otherwise}.
 \end{cases}
$$
Exactly one of $n,n+g$ is in this support since $g/p$ is odd.
For later offsets at most one is in the support. Form
$$
  V=\sum_{j=0}^{\lfloor J/3\rfloor}8^{-j}
                  (f(n+g+j)-f(n+j)).
$$
Round each of $B_\varphi(n,g)+V$ and $B_\varphi(n,g)-V$
to the nearest integer modulo eight. A miss means **at least
one of the two outputs lies outside $\{1,7\}$**.
The equivalence and simultaneous-gap assertion of Section 2
hold separately for this test.

Indeed $V=\epsilon+u$ with $\epsilon=\pm1$ and $|u|\le1/7$.
The uncorrected $B_\varphi$ differs modulo eight from
$x=8^n(8^g-1)S$ by less than $1/32$. Thus if $x$ is a multiple
of eight both rounded values have the required form.
Conversely, when both are allowed, $x$ is within
$.5+1/7+1/32<.68$ modulo eight of a member of each of
$\{0,2\}$ and $\{0,-2\}$. Only zero is possible.
This gives (3) with $.68/8$ in place of $.103$.

The inputs for this version again stop at $Y$. For $Y<m\le Y^2$
use (4) with $f=\lambda$ and replace $r$ inside the parenthesis
by $\mathbf1_{r\text{ a square}}$. This follows from
$\sum_{d\mid r}\lambda(d)=\mathbf1_{r\text{ a square}}$
by multiplying the alternating sums at prime powers.
This version uses only the magnitude of the first surviving
Liouville value. The two signs remove its unknown orientation.
It does not yield a statistical independence assertion.

## 6. Integer checks

The [verifier](experiments/mobius_digit.py) uses the seven
[checked strict pairs](strict-rectangles.md#5-checks-past-the-first-valuation-prediction)
with $g=(i-j)/3$. It checks the odd pairing, visible levels
and positions, then takes just the first 128 points of each
scan. The small divisor identities are checked against full
sieves for five smaller cutoffs. In the table the middle count
is the subset of the first count giving $3,4,5$.

| $\log_2 X$ | $g$ | $Y$ | Möbius misses | Impossible outputs | Second test misses |
|---:|---:|---:|---:|---:|---:|
|16|120|444|111|49|111|
|17|2420|628|115|45|112|
|18|6208|887|111|46|111|
|19|4140|1255|115|46|116|
|20|4020|1774|112|51|112|
|21|5336|2509|116|49|118|
|22|1228|3548|108|44|109|

These illustrations at powers of two all satisfy the gap cap.
The counts establish neither a limiting proportion nor unbounded
misses.
