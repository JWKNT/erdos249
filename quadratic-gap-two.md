# Gap two with nonzero residual and two semiprime cofactors

Put $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$,
$s_i=\sum_{k\ge1}2^{-k}a_{i+k}$. A gap-two return satisfies
$$
    2\varphi(n)-\varphi(n-1)=2\varphi(n-2)-\varphi(n+1).
$$
Call this common value the residual. In the
[four-prime family](gap-two-return.md) it is zero.
Here the residual is **48**. There is a certified example with
$$
          n=214725181010003648,\qquad K=85890072404001162
$$
and levels $(5,3,7)$ with odd pairing. The
[checker](experiments/adjacent/returns/quadratic.py) uses only standard Python.

We give infinitely many disjoint polynomial families. For each family,
Schinzel's hypothesis H would imply infinitely many hits, and the
corresponding quantitative prime prediction would give
$\gg\sqrt X/(\ln X)^6$ hits in $[X,2X]$. This matches the power of
$X$ in the [two-semiprime upper bound](two-composite.md) under its
roughness hypotheses. The prime hypotheses are unproved. The example
and all polynomial identities below are unconditional.

## 1. Factoring the condition

Look for six large prime values with
$$
             n=64pq,\qquad n-1=rs,\qquad n-2=6P,\qquad n+1=81Q
                                                               \tag{1}
$$
and $p\ne q$, $r\ne s$. The right residual is automatically
$$
          4(P-1)-54(Q-1)=\tfrac23(n-8)-\tfrac23(n-80)=48.
$$
The left residual is
$64(p-1)(q-1)-(r-1)(s-1)=r+s-64(p+q)+64$.
Consequently the two requirements on $r,s$ are
$$
              rs=64pq-1,\qquad r+s=64(p+q)-16.
$$
Eliminating $q$ gives the factorization
$$
                    (r-p)(p-s)=(7p-1)(9p-1).
$$
Set $r-p=t(7p-1)$ and $p-s=d=(9p-1)/t$.
For $t\ge20$ let $m=(7t+1)(t-9)$ and take
$$
   p=\frac{td+1}{9},\quad q=\frac{md+82-2t}{576},\quad
   r=(7t+1)p-t,\quad s=p-d,\quad
   P=\frac{64pq-2}{6},\quad Q=\frac{64pq+1}{81}.              \tag{2}
$$
Both requirements now hold identically.

When $d\ge1$, we have $p<q$ since
$576(q-p)=(7t^2-126t-9)d+18-2t>0$. Also $s<r$.
Thus each sufficiently large hit in (1) determines $p,q$ by
factoring $n/64$ and $r,s$ by factoring $n-1$. It recovers
$t=(r-p)/(7p-1)$ and $d=p-s$. This proves disjointness.

## 2. Visible levels

Take the base point
$$
                (t_0,d_0)=(20,23678986).
$$
Its six prime values in order $p,q,r,s,P,Q$ are
$$
 \begin{gathered}
 52619969,\quad63760603,\quad7419415609,\quad28940983,\\
 35787530168333941,\quad2650928160617329.
 \end{gathered}
$$
For later use put
$$
 \begin{aligned}
  H&=2\cdot3\cdot5\cdot7\cdot19\cdot865^2\cdot4817
                   \cdot 37\cdot11\cdot31\cdot202021\cdot207877,\\
  M&=2^6 3^8 H .
 \end{aligned}
$$
Require $t=t_0\bmod M$ and $d=d_0\bmod M$. Each polynomial in
(2) has denominators dividing $2^6 3^8$, since
$n=(td+1)(md+82-2t)/81$. On substituting $t=t_0+Mu$,
$d=d_0+Mv$ the six polynomials have integer coefficients and
all six values keep their original residues modulo $H$.

At prime hits, write $\Delta f_j=f_{n+j}-f_{n-2+j}$ and
$M_j=1+v_2(\Delta P_j)$. We have
$$
       2\Delta a_0+\Delta a_1=0,\qquad
       \Delta P_1=4\Delta P_{-1},\qquad
       \Delta s_1=4\Delta s_{-1}.
$$
Also $a_n=16(p-1)(q-1)$ and $a_{n-2}=P-1=(32pq-4)/3$,
giving $v_2(\Delta a_0)=2$. The entering difference is
$$
 \begin{aligned}
 \Delta P_{-1}&=3P_{n-3}+2a_{n-2}+a_{n-1},\\
 2a_{n-2}+a_{n-1}
     &=\frac{64pq-8}{3}+32(p-1)(q-1)-24
                         \equiv16\pmod{32}.
 \end{aligned}
$$

To show $32\mid P_{n-3}$ it suffices to give divisors of
$n-j$ implying $2^{9-j}\mid\varphi(n-j)$ for $3\le j\le7$.
Direct substitution at the base point gives
$$
 \begin{array}{c|c}
 j&\text{divisor of }n-j\\\hline
 3&865=5\cdot173\\
 4&4\cdot4817\\
 5&3\cdot7\cdot37\\
 6&11\cdot31\cdot202021\\
 7&207877
 \end{array}
$$
and $(n-3)/865$ is $5\bmod8$ and coprime to $865$.
All these facts persist by the congruences and $64\mid n$.
In the last four rows the odd factors displayed are prime and
the divisors already suffice. In the first row
$v_2(\varphi(865))=4$. Any positive integer $5\bmod8$ has
totient divisible by four, since it cannot be a power of one
prime $3\bmod4$. This proves the required divisibilities.
Therefore
$$
                       (M_{-1},M_0,M_1)=(5,3,7).
$$

At the base point $n-3-K=128835108606002483$ is prime
$3\bmod4$ and $5\mid n-1-K$, giving odd pairing. The positions
are legal at all three depths $K,K+1,K+2$. Run
`python3 -B experiments/adjacent/returns/quadratic.py` from the project root to verify
the data. For primality the checker factors each candidate minus
one by trial division and verifies a unit of that full order.
At large hits the [translated prime argument](pair-split.md#4-obtaining-the-odd-pairing)
gives odd pairing at $\gg n/\ln n$ depths in $[.38n,.40n]$.

## 3. Admissibility and irreducibility

Fix any $t\ge20$ in its progression and vary $d=d_0+Mv$.
At primes dividing $M$, all six values are fixed units since
the base values are primes exceeding every prime factor of $M$.
Let $l\nmid M$ be prime. Then $l\ge11$ and $d$ is a free
variable modulo $l$. We show that no candidate becomes the zero
polynomial.

* If $l\mid t$, the forms $p,r$ are both constant $1/9$, and
  $q,s$ are nonconstant.
* If $l\mid t-9$, $q,s$ are constant $1/9$, and $p,r$ are
  nonconstant. If $l\mid7t+1$, $q,r$ are constant $1/7$, and
  $p,s$ are nonconstant. These cases are disjoint since
  $l\nmid 64$.
* Otherwise all four are nonconstant.

In every case $pq$ is nonconstant, which covers $P,Q$ as well.
The product has degree at most eight, so a class avoiding all
roots exists. This proves admissibility and primitivity of
each candidate.

The four linear polynomials are pairwise nonproportional.
The roots of $r,s$ in the coordinate $p$ are respectively
$t/(7t+1)$ and $-1/(t-9)$. Neither can be a root of $p$ or $q$
by $rs=64pq-1$. Also
$$
      q=\frac{mp+h}{64t},\qquad h=-t^2+16t+1\ne0.
$$
For $c=1,-2$ the quadratic $n+c$ is proportional to
$mp^2+hp+ct$. Its discriminant $h^2-4mct$ is respectively
$6\bmod7$ and $10\bmod19$, as checked at $t=20$.
Both residues are nonsquares, so the quadratics are irreducible
over the rationals. They have distinct roots from one another
since $n+1$ and $n-2$ differ by three.

Thus these are six distinct irreducible integral polynomials
with positive leading coefficients and no fixed prime divisor of
their product. Schinzel's hypothesis H for this system would
give arbitrarily large prime hits. For fixed $t$, $n$ grows
quadratically in $v$. A lower bound of order $Y/(\ln Y)^6$
for simultaneous primes on every fixed proportional interval
of parameters at scale $Y$ would give the quantitative claim by
taking $Y=\sqrt X$. Both semiprime cofactors then have all
their prime factors of order $\sqrt X$, as required for the
roughness hypotheses. This only concerns the two semiprime
slots and does not produce an unconditional infinite sequence.
