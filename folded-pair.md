# Two columns with midpoint error below the depth

Use $a_n=\varphi(n)/2$ for $n\ge3$ and
$$
 S=\sum_{n\ge1}2^{-n}\varphi(n),\quad
 m_K=\lfloor2\log_2 K\rfloor,\quad M_K=2^{m_K},\quad
 W_K(n)=\sum_{u=1}^K 2^{K-u}a_{n+u}.
$$
Write $|x|_M$ for distance to $M\mathbb Z$.

**Theorem.** The series is irrational if and only if at unbounded
depths $K$ there are two distinct columns $n,n'\in[K+3,2K+2]$
with $a_n-a_{n'}$ odd and
$$
       |W_K(n')-W_K(n)-M_K/2|_{M_K}<0.99K.                \tag{1}
$$
We can require $0<n'-n\le0.502K$. In the forward implication
there are intervals of consecutive depths of length $\gg K$
on which the endpoints $n+K,n'+K$, modulus and error in (1)
are all fixed. The inequality holds throughout each interval,
and the odd pairing at $\gg K/\ln K$ depths in it.

The [earlier two-position approximation](halfway.md#2-two-positions-within-42k-of-the-target)
used $4.2K$. We use a single pair at each scale. The error
bound drops because we incorporate the current term when
choosing the pair, then follow it backward across changes of
modulus.

## 1. A single pair and a decreasing precision

For an integer $m$ tending to infinity put
$$
 X=2^{(m+1)/2},\qquad M=2^m=X^2/2,\qquad
 H=\lceil0.307 X\rceil,\qquad U=\lfloor2.49 X\rfloor .
$$
Define the endpoint labels
$$
             A_i(l)=\sum_{v=0}^{l-1}2^v a_{i-v}\pmod{2^l}.
$$
At the $H+1$ endpoints $U-H,\ldots,U$ compare
$$
                       2(A_i(m)-a_i/9)\pmod M .
$$
Choose any two indices $i,i+p$, $1\le p\le H$, for which the
circular distance is at most $M/(H+1)$. Such a pair exists
by the sum of the circular gaps. The factor two tests both
zero and the midpoint. The shift by $a_i/9$ balances the
first two backward steps.

For $4H\le t\le i$ use
$$
  V_t=\min(X,t/2),\quad
  l_t=\left\lfloor2\log_2(0.999 V_t)\right\rfloor,\quad
  M_t^*=2^{l_t}.
$$
Thus $l_i=m$, and $l_{t-1}$ is either $l_t$ or $l_t-1$.
At $t$ test whether
$$
 |A_{t+p}(l_t)-A_t(l_t)-M_t^*/2|_{M_t^*}<0.988 V_t .      \tag{2}
$$
We prove that for irrational $S$, at unbounded $m$, **every**
permitted choice of the initial pair succeeds at some step.

## 2. A failed test forces a real recurrence

Set $\Delta a_t=a_{t+p}-a_t$. Let $D_t$ be the centered integer
representative of $A_{t+p}(l_t)-A_t(l_t)$, choosing either sign
at a tie. If (2) fails throughout the run, then
$$
 |D_i-\Delta a_i/9|\le0.815X,\qquad
 D_{t-1}=(D_t-\Delta a_t)/2 \quad(4H<t\le i).              \tag{3}
$$
Indeed the initial choice gives a candidate representative
within $M/(2(H+1))<0.815X$ of $\Delta a_i/9$, either for zero
or for the midpoint. Its magnitude is at most
$(0.815+1.245/9)X<0.988X$, excluding the midpoint.

At every step we have
$$
                    2D_{t-1}\equiv D_t-\Delta a_t
                                    \pmod{M_t^*}.
$$
For equal precisions this is the backward label recurrence.
When precision drops by one, any omitted bit in $D_{t-1}$
is annihilated by doubling, so the modulus here is still the
**old** modulus. The right side is even. If the proposed next
value has magnitude below $0.988V_{t-1}$ it must be correct.
At equal precisions the alternative would pass (2). At a
drop the proposed value already determines the residue modulo
$M_{t-1}^*=M_t^*/2$ uniquely.

To bound the candidates, unroll (3) starting at $i$. At
$t=i-h$ with $h\ge1$ the proposed value has the form
$$
  2^{-h}(D_i-\Delta a_i/9)
       -\left(\sum_{j=1}^h 2^{-j}\Delta a_{t+j}
                     -2^{-h}\Delta a_i/9\right).            \tag{4}
$$
The parentheses are a difference of two nonnegative sums, with
the final weight reduced by a ninth. Each argument is at most
$2.49X$. By the totient formula
$$
   a_r\le (r/2)c_r,\qquad
   (c_0,c_1,c_2,c_3,c_4,c_5)=(1/3,1,1/2,2/3,1/2,1)
$$
with subscripts periodic modulo six. Thus for $1\le h\le8$
the magnitude of (4) divided by $X$ is at most
$$
   0.815\,2^{-h}
       +1.245\max_{0\le v<6}\left(
           \sum_{j=1}^h 2^{-j}c_{v+j}-2^{-h}c_{v+h}/9\right).
$$
Upper bounds in order are $0.961,0.965,0.973,0.968,0.981,
0.979,0.982,0.982$ by substitution. Here $V_t=X$.

For $h\ge9$ and $t\ge2X$ use
$\max_v\sum_{j\ge1}2^{-j}c_{v+j}=149/189$ by a geometric
series. The resulting bound is
$(0.815/512+1.245\cdot149/189)X<0.984X$.
Finally for $t<2X$ we have $h\gg X$, $p\le t/4$, and
each sum in parentheses in (4) before differencing is at most
$$
             \frac{t+p}{2}\frac{149}{189}
                      +\frac12\sum_{j\ge1}j2^{-j}
          \le \frac54 V_t\frac{149}{189}+1 .
$$
This is below $0.988V_t$ with room for the exponentially
small initial term. This proves (3) by induction.

## 3. Comparing consecutive failed scales

Set $s_t=\sum_{j\ge1}2^{-j}a_{t+j}$ and
$\Delta s_t=s_{t+p}-s_t$. Since $s_t=2s_{t-1}-a_t$
and $s_t\equiv2^{t-1}S\bmod1$, (3) implies for $b=4H$
$$
     D_b+\Delta s_b=2^{b-i}(D_i+\Delta s_i)=O(X2^{b-i}).
$$
In particular for some integer $P$ we have
$$
  \left| S-\frac{P}{2^{b-1}(2^p-1)}\right|
                       \ll X2^{-i-p}.                       \tag{5}
$$
Here we used only the integrality of $D_b$.

Suppose one could choose an unsuccessful pair at every
sufficiently large $m$. Use primes on symbols for the choice
at $m+1$, so $X'=\sqrt2 X$. If the two fractions in (5)
differ, their distance is at least $2^{-b'-p-p'}$ by their
common denominator. To compare the first error with this
separation we use
$$
 i-b'-p'\ \ge\
         (2.49-0.307-5\sqrt2\cdot0.307)X-O(1)\gg X.
$$
Likewise $i'-b'-p\gg X$ since
$(2.49-5\cdot0.307)\sqrt2-0.307>0$.
Both errors are smaller than half the separation for large
$m$. The fractions are therefore eventually equal, and their
limit $S$ is rational.

## 4. Returning to the original columns

If (2) holds, allow any integer
$$
      0.998 V_t\le K\le0.9995 V_t,\qquad m_K=l_t .
$$
This contains an interval of length $\gg X$. The class of
real depths with exponent $l_t$ contains $0.999V_t$ and
its endpoints have ratio $\sqrt2$, so at least one side of
the displayed interval from this point remains intact.
The columns $t-K,t+p-K$ are in the required range since
$2K+3\le t$ eventually and $t+p\le2.5V_t\le3K+2$.
Also $p\le0.502K$ using $p\le H$ for $V_t=X$ and
$p\le t/4$ otherwise. Their last $l_t$ terms give the labels
in (2). Since $0.988<0.99\cdot0.998$ this gives (1).

As in [the two-position sieve](halfway.md#2-two-positions-within-42k-of-the-target)
we can take the first column prime congruent to three modulo
four with the other current entry even. This costs just a
logarithmic factor in the count of depths.

Conversely, under rationality let $q$ be the odd denominator
part. Then $qs_n$ is integral eventually, so
$qW_K(n)\equiv -q s_{n+K}\bmod M_K$. The midpoint is fixed
by multiplication by $q$, and (1) would force $M_K/2=O_q(K)$,
impossible as $M_K>K^2/2$. This direction uses no parity
condition.
