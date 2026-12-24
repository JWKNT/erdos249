# Prescribing the bits after the gain

The two adjacent positions can exhibit a specified jump in
precision followed by a return and a long run of unit steps.
The initial bit and the jump can both stay fixed. We can
also prescribe the odd part of the ratio of the two initial
differences, and recover that word when comparing different
centers in the same family.

## 1. Statement

Write $a_n=\varphi(n)/2$, $P_n=2P_{n-1}+a_n$ with $P_2=0$,
$s_n=\sum_{l\ge1}2^{-l}a_{n+l}$, $D_n=s_n-s_{n-1}$ and
$E_n=P_n-P_{n-1}$. A level $b$ means valuation $b-1$.

Fix $\eta>0$ and $A\ge1$. Put $H=\lfloor c\sqrt{\ln X}\rfloor$
with $c=c(\eta,A)>0$ sufficiently small. For every sufficiently
large $X$ choose
$$
   m_0\le m\le H,\qquad 1\le G\le H,\qquad
   w\text{ any odd residue modulo }2^H,\qquad z=2^G w .
$$
Use the parity and two signed real targets of
[the gap sieve](sieved-gaps.md#1-result), with its constants
$m_0,k,\epsilon$. There are at least $X^{1-\eta}$ centers
$n\in[X,8kX]$ satisfying its conclusions, in particular
$$
  |D_n/a_{n+1}-x_0|<e^{-2h},\qquad
  |D_{n+1}/a_{n+1}-x_1|<e^{-2H},\quad
  h=\min(H,\lfloor e^{\epsilon m}\rfloor).
$$
They also satisfy
$$
  \frac{E_{n+1}}{E_n}\equiv z\pmod {2^{G+H}},\qquad
  1+v_2(E_{n+j})=
   \begin{cases}
     m& j=0,\\
     m+G& j=1,\\
     m+j-2&2\le j\le H+1 .
   \end{cases}                                                   \tag{1}
$$
Rational congruences here are taken after cancelling powers of
two. At each of $\gg X/\ln X$ depths $K$ there are at least
$X^{1-\eta}$ disjoint pairs of adjacent positions $q,q-1$ with
$q=n-K$. **The same two positions** with coefficients $+1,-1$
realize the levels in (1) at depths $K,K+1,\ldots,K+H+1$
with odd current pairing throughout. The real estimates above
apply to the first two depths only.

There is a second assertion for comparisons. As in
[the repeated gain theorem](repeated-gain.md#1-statement)
we obtain $H+1$ sets of at least $X^{1-\eta}$ centers each,
and levels $m+G<M_1<\cdots<M_H\ll_A H$. For any centers
$n,n'$ from sets $j<l$, write $\Delta P_i=P_{n'+i}-P_{n+i}$,
and similarly for $a,s$. Then
$$
 \begin{gathered}
  v_2(\Delta P_0)=v_2(\Delta P_1)=M_j-1,\qquad
  \frac{\Delta P_1-\Delta P_0}{\Delta P_0}
                          \equiv z\pmod {2^{G+H}},\\
  v_2(\Delta P_i)=M_j+i-2\qquad (2\le i\le H+1),\\
  \max_{i=-1,0,1}|\Delta s_i|\le Xe^{-AH}.
 \end{gathered}                                                  \tag{2}
$$
Both comparisons in slots zero and one have full order as
in that theorem, using $e^{-H}$ in place of $e^{-G}$ in the
denominator bound. The same common-depth conclusion for edges
from the last set holds for either chosen slot and the
four-position difference. Starting with slot zero, we can
keep its current pair and odd pairing through all $H+1$
additional depths. Thus the comparison levels are
$M_j,M_j,M_j+1,\ldots,M_j+H$. The gain $G$ in (2) is in
the **difference** of the first two comparisons.

## 2. Setting the ratio

In [the sieved construction](sieved-gaps.md#3-reducing-the-cost-of-the-optional-primes)
use precision $R=G+H$ everywhere the binary adjustment previously
required $G+1$ digits. The desired ratio of the two
half-totients is the unit
$$
                     \lambda=(z-1)^{-1}\pmod {2^R}.
$$
In the [pair correction](both-sides.md#4-tuning-the-ratios-and-preserving-the-gain)
replace $-1+2^G$ by $\lambda$. More explicitly, if the
intermediate ratio is $2^b u$ with $u$ a unit, retain the
positive exponents $l,l'$ with $b+l=l'$ chosen by the sieve.
The two prime prescriptions are
$$
 f(p)\equiv 2^l u^{-1}\lambda\pmod {2^{l+R}},\qquad
 f(p')\equiv 2^{l'}\pmod {2^{l'+R}},\qquad f(d)=\varphi(d)/d.
$$
Each is a single odd class since $f(p)=1-1/p$. Keep the
optional pairs equal after scaling to this same precision.
Their valuation costs are unchanged. The
[private prime adjustment](prescribed-gain.md#5-a-simultaneous-adjustment-by-private-primes)
now uses $E=k+1$, $N=E+R$, giving
$$
    h_i-d_i\equiv2^E\pmod {2^N},\qquad
    f(d_i)/2^{V-E}\equiv1\pmod {2^R}.
$$
The odd derivative argument lifts to all $R$ bits for the
same $V$. All powers of two used here have log size $O_k(H)$.
Thus the progression estimates and the gap sieve apply with
the same size bounds after increasing the fixed constants in
the prime intervals. Costs to the real approximations are
unchanged.

In $t=t_0+Wv$ retain $2^N\mid t_0$ and $v_2(W)=N$. At a
fixed pair of successful forms write $a_{n+i}=A_i+B_iv$ for
$i=0,1$. The [slope calculation](repeated-gain.md#2-equalizing-the-two-slopes)
gives
$$
  v_2(A_i)=m-1,\qquad v_2(B_i)=m-1+R,\qquad
        A_0/A_1\equiv B_0/B_1\equiv\lambda\pmod {2^R}.
$$
Indeed the two factors $(t_0+h_i-d_i)/2^E$ at the vertices
are one modulo $2^R$. Passing from the intercepts to the
slopes multiplies by $W/(t_0+h_i-d_i)$ at each vertex.
In particular $1+a_{n+1}/a_n$ and, between any two hits,
$1+\Delta a_1/\Delta a_0$ both equal $z$ modulo $2^R$.

## 3. Clearing the other positions

Let $r=\binom k2$, $\alpha=A+1$, and take
$$
 J=\lceil (10+2\alpha+6r)H\rceil,\qquad
                  M=m+2R+J .
$$
For every candidate pair require
$$
  2^M\mid a_{n-l}\quad(1\le l\le M),\qquad
  2^M\mid a_{n+l}\quad(2\le l\le H+1).
$$
Use the [backward prime choices](prescribed-gain.md#6-the-prime-sample-and-real-tails)
for **both** lists. Indeed a reserved prime for the pair
shows that its entire arithmetic progression of offsets
contains no other vertex, as in
[the gap calculation](extra-bits.md#3-which-factors-survive-division-by-the-gap).
Neither list contains either vertex of the pair itself.
Exclude all prime divisors of the differences with vertices,
all core primes and all prime factors of the listed conductors.
We may take distinct primes $1\bmod 2^{M+1}$ in one dyadic
interval with logarithmic size $C_{k,A}H$, also above
$\exp(10T)$ where $T=3c\sqrt{\ln X}$. At each such prime
we impose one residue of $t$, since the gap is a unit.
The prime forms stay units. Even if two different lists
have an offset in common they use different primes.

These additional fixed factors lie beyond the forward
product cutoff. They preserve all small-prime conditions
and contribute $o(1)$ in total reciprocal square-root sum.
Their log cost is $O_{k,A}(H^2)$, and the core has log size
$O_k(H)$. Decreasing $c$ gives the same conductor and size
estimates for the [prime sample](prescribed-gain.md#6-the-prime-sample-and-real-tails).
It gives a single pair with
$$
       \gg e^{-3rH}x/(\ln X)^k
$$
successful parameters in $[x,2x)$ and the stated real estimates.
Here $x=\lceil3kUX/W\rceil$ as in that proof. With gap
$g_0$ of the forms and $d_0=W/g_0$ we have
$d_0x\ll_k X$, $20\mid d_0$ and
$d_0\ge\exp(\Omega_{k,A}(H^2))$ by the new primes.

Now $P_{n-1}\equiv0\bmod 2^M$ and
$$
  E_n\equiv a_n,\qquad E_{n+1}\equiv a_n+a_{n+1},\qquad
  E_{n+i}\equiv 2^{i-2}P_{n+1}\quad(2\le i\le H+1)
                       \pmod {2^M}.
$$
Since $P_{n+1}=P_n+E_{n+1}$ has valuation $m-1$, this proves
(1). Use the [depth count](both-sides.md#1-result) with
$q=n-K$ prime $11\bmod20$. The margin in $0.38n\le K\le0.40n$
keeps the same positions legal throughout the run.
All levels and required ratio precisions are below $K$.

## 4. Comparing the same word across centers

When $u=v_2(v'-v)<J$, put $b=m+R+u$. Then
$v_2(\Delta a_0)=v_2(\Delta a_1)=b-1$ and $b+R\le M$.
The prefix recurrence gives
$$
  \Delta P_0\equiv\Delta a_0,\qquad
  \Delta P_1-\Delta P_0\equiv\Delta a_0+\Delta a_1
                                             \pmod {2^M}.
$$
This gives (2) at $M_j=b$ since $z$ is even and
$\Delta P_i\equiv 2^{i-1}\Delta P_1\bmod 2^M$ for
$2\le i\le H+1$. The labels in either slot zero or one
at precision $m-1+R+J$ distinguish exactly the classes
of $v\bmod 2^J$.

Use [the cell and tree count](repeated-gain.md#4-a-single-bin-with-many-binary-branches)
and [the removal of exceptional edges](repeated-gain.md#5-keeping-every-edge-between-the-sets)
with size parameter $H$ in place of the old $G$. Indeed
the interval lengths, the sample lower bound and the number
$J$ of available digits are as there. The two half-totients
still have real slopes of magnitude at most $1/2$ in the
center variable. The label precision is $O_{k,A}(H)$,
below the spacing $d_0$. Thus the same counts give $H+1$
sets with the stated real estimates and full order at both
slots. The [depth argument](repeated-gain.md#6-odd-pairing)
uses only the diameter, $20\mid d_0$ and the number of sets.
The positions at the first slot again stay legal at every
additional depth.

## 5. A restriction on the real errors

For any qualifying edge of (2),
$$
 \frac{\max(|\Delta s_0|,|\Delta s_1|)}{2^{M_j}}
 \ge\frac{|\Delta a_1|}{3\cdot2^{M_j}}\ge\frac16
$$
since $2\Delta s_0-\Delta s_1=\Delta a_1$. In these
progressions the bound is actually $\exp(\Omega_{k,A}(H^2))$,
since $|\Delta a_1|=f(d_{i'}/g_0)d_0|v'-v|/2$ for the
later vertex $i'$, the factor $f(d_{i'}/g_0)$ is bounded
below, and $M_j=O_{k,A}(H)$. Thus only **one** of the two
translated comparisons can have small normalized error.
The [finite search](experiments/adjacent/cross_gain.md)
illustrates this restriction in a separate prime family.
The construction does not force either normalized error
to tend to zero.
