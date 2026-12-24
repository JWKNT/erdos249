# An explicit exponent from consecutive half-totients

Use the [54 linear forms](experiments/adjacent/tuple.md) and
$A_D(i)=\sum_{j=0}^{D-1}2^j\varphi(i-j)/2\bmod 2^D$.
For every large integer $Z$ one can choose
$$
 Y\in\{\lfloor 53Z/j\rfloor:1\le j\le53\},\qquad
 J=[2.4Y,2.7Y]\cap\mathbb Z
$$
and a set of $\gg Y/(\ln Y)^{930}$ centers $n$ with $n-1,n,n+1\in J$.
For **every subset** of these centers, let $N$ be the number of
distinct labels on the three slots together, for any $Y\le2^D$
with $D\le Y$. Then the subset has cardinality
$$
              \ll N^{1/\theta},\qquad
                  \theta=\frac12+\frac1{3\,300\,000}.          \tag{1}
$$
We use the entropy approach to projections as in
[Tao, *Sum-difference exponents for boundedly many slopes, and rational complexity*](https://arxiv.org/abs/2511.15135).
Here an addition circuit gives a numerical bound for the particular
coefficients needed.

## 1. A graph inequality

Let $P$ edges $(x,y)$ in a finite cyclic group have at most $N$
values each of $x,y,x+y$, and distinct outputs $ax+by$ for positive
integers $a,b$. Take canonical integer representatives. The sum now
has at most $2N$ values and the integer output is still injective.
Suppose for independent copies $U,V$ of **any** finitely supported
integer law we have the entropy inequality
$$
 H(aU-bV)-H(U)\le C\big(H(U-V)-H(U)\big).                     \tag{2}
$$
Then
$$
                P\le (2N)^{2-1/(3+3C)}.                    \tag{3}
$$

Take a uniform random edge $(X,Y')$, writing $Y'$ for the second
coordinate to distinguish it from the scale. Put $h=\ln(2N)$,
$\delta=2h-H(X,Y')$, $I=I(X;Y')$ and $h_*=H(X\mid Y')$.
We have $\delta=(h-H(X))+(h-H(Y'))+I$. Let $X'$ be an independent
copy of $X$ conditional on $Y'$. By the chain rule,
$I((X,X');Y')\le2I$. The two sums $X+Y',X'+Y'$ determine $X-X'$,
and conditional on $X,X'$ their joint entropy is $H(Y'\mid X,X')$.
Conditioning on just the difference leaves at least as much entropy.
Consequently
$$
 H(X-X')\le 2h-H(Y')+2I,\qquad
 d=H(X-X'\mid Y')-h_*\le\delta+2I\le3\delta.
$$
From $aX-bX'$ and $X'+Y'$ we recover $aX+bY'$, hence the original
edge and then $X'$. Apply (2) conditional on $Y'$ and use data
processing for $I(aX-bX';Y')$. This gives
$$
  2h-\delta+h_*
     \le h+H(aX-bX')
     \le h+h_*+Cd+2I .
$$
Thus $h\le(3+3C)\delta$, proving (3).

## 2. An addition circuit

Let $U,V,W,Z'$ be independent copies, write $h_0=H(U)$ and
$d=H(U-V)-h_0\ge0$. For independent $A,B,C$, the increase
$H(A+B+C)-H(A+B)=I(C;A+B+C)$ is at most
$I(C;A+C)=H(A+C)-H(A)$ by data processing.
Thus
$$
 H(U\pm V-W)\le h_0+2d,\qquad H(2U-W)\le h_0+3d.
$$
For the first bound start with $U-W$ and use the summand
opposite in sign to the added term. For the second, the pair
$U-Z',U+Z'-W$ determines $2U-W$ by addition and still has
entropy at least $h_0$ given the sum, by conditioning further on $U,W$.

Compute $aU-bV$ by a circuit with $l$ gates adding or subtracting
two distinct earlier wires, and $t$ gates doubling one wire.
Take the input wires to have values $M_1=U,M_2=V$. Assign each
gate a fresh independent copy $M_j$ of the same law. Record
$$
        R_j=M_i\pm M_k-M_j\quad\text{or}\quad R_j=2M_i-M_j
$$
according to the operation on its input wires. Record also the
value $M_{\rm out}$ at the output wire. These records determine
the true output. Indeed the difference between the true value
and $M_j$ starts at zero on the inputs and propagates by the
same operations with $R_j$ added at each step. Given $U,V$ the
records recover every fresh copy in order. Hence
$$
 H(aU-bV)+(l+t)h_0
 \le H((R_j)_j,M_{\rm out})
 \le (l+t+1)h_0+(2l+3t)d.                                    \tag{4}
$$
An input used at several gates causes no problem since only the
marginal entropy of each record enters the upper bound.

Suppose $a,b<2^{78540}$. We may interchange $a,b$ since $U,V$
have the same law and negation preserves entropy. Put the larger
coefficient first. Precompute all multiples from 1 through 1023
of each input by successive additions, counting the first doubling
on each side separately. Scan the 7854 ten-bit blocks from the
top, skipping common leading zeros. Start with the first nonzero
multiple of $U$, subtract the corresponding multiple of $V$ if
needed, then for each later block double ten times, add the
corresponding multiple of $U$ and subtract that of $V$, skipping
zero digits. The accumulator after the ten doublings is a fresh
wire, distinct from either table entry. Thus
$$
       t\le2+78530,\qquad l\le 2\cdot1023+2\cdot7854,
       \qquad 2l+3t<272000.
$$
This proves (2) with $C=272000$.

## 3. Applying the bounds

For any successful pair in the [tuple certificate](experiments/adjacent/tuple.md#1-the-tuple)
there are fixed multipliers $u,v$ with $n=uP_i(t)$ and
$n+1=vP_j(t)$ for large primes $P_i(t),P_j(t)$.
By multiplicativity the half-totients satisfy
$$
 s a_{n+1}=r a_n+c,\qquad
 \frac rs=\frac{u\varphi(v)}{v\varphi(u)},\qquad
 a_n=\varphi(n)/2
$$
with $a_n$ injective in $t$. The [integer verification](experiments/adjacent/verify.py)
gives $uv<2^{78532}$. Thus for $r/s$ in lowest terms,
$a=r$ and $b=2s+r$ are both below the bound in Section 2.

Take $x=(2s+r)A_D(n)$, $y=-2r A_D(n-1)$ modulo $2^D$.
The recurrence for the labels gives
$$
              x+y=sA_D(n+1)-c,\qquad ax+by=r(2s+r)a_n .
$$
Each output has bounded multiplicity since $a_n<2Y$, $2^D\ge Y$
and the multipliers lie in a fixed finite list. Keep one edge per
output and apply (3). Since $4(3+3C)<3\,300\,000$, we have
$1/(2-1/(3+3C))>\theta$. This proves (1) with the center count
from the [quantitative prime estimate](experiments/adjacent/tuple.md#2-quantitative-prime-count).
