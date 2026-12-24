# Four signed binary digits from two copies of a strict pair

We can strengthen the precision of the [two-digit test](chen-bracket.md#4-odd-integers-and-the-original-two-sites)
by using the [many translations of the same gap](chen-repeated.md).
First we obtain an unconditional approximation to an **even**
integer with a common multiplier $2^d-1$. A second factor
$1+2^t$ would give an **odd** integer on unbounded runs of
scales under irrationality. Both multipliers preserve the
strict drop, exact return and odd pairing on the original two
sites. Their bit lengths can be large.

## 1. Copies with close rounding errors

Use the [repeated-gap theorem](chen-repeated.md#1-result)
and its constants $c,\rho$, with
$$
 L=\ln X,\quad B=\ln L,\quad D=\sqrt{B\ln B},\quad
 H=\lfloor X e^{-cL/D}\rfloor,\quad b_X=\lceil2.5 X\rceil,
 \quad I_X=[b_X,b_X+H].
$$
Write $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for
$i\ge3$, $T_i=\sum_{l\ge0}2^{-1-l}a_{i+l}$.
For an edge $n>v$ put
$$
    P(s)=P_{n+s-1}-P_{v+s-1},\qquad T(s)=T_{n+s}-T_{v+s},
    \qquad Z(s)=P(s)+T(s)=2^s Z(0).
$$
Use $P,T$ without an argument at $s=0$. Each selected edge has
$2^R\mid P$ and $T=J+\epsilon$, where $J$ is divisible by
$2^h$, $h=\lfloor\alpha B\rfloor<R$, $|\epsilon|\le2^{-\beta B}$.
Put
$$
             U=8H,\qquad b=\left\lfloor\frac{c L}{4D\ln 2}\right\rfloor .
$$

For each of at least $X^\rho$ gaps choose the disjoint edges
in $I_X$ having that gap. Sort them into classes by
$$
           \left(\lfloor 2^b\epsilon\rfloor,\,
                 \lfloor 2^b\{T(U)\}\rfloor\right),
$$
where braces denote the fractional part. There are $O(2^{2b})$
classes. The largest therefore has at least $\exp(cL/(3D))$
edges for all large $X$, since the initial count is at least
$\exp(cL/D)$. The same count works with truncated tails and
twice the resolution, taking $\lceil2\log_2 X\rceil$ terms
so that the error $O(1/X)$ is negligible. For truncated tails
use their own nearest integers and fractional parts.

Take **any** two edges in the chosen class and use the earlier
one as base. The later one is exactly $(n+d,v+d)$ for some
$0<d<H$. At the original depth $K$ and at $K+d$ the same
two physical positions exhibit strict returns. Both use the
same odd pairing, since the physical positions have not moved.
Indeed the signed positions $n-1-K,v-1-K$ remain legal by
$H=o(X)$, and all six levels are $o(X)$. Each choice of $K$
giving odd pairing for the earlier edge works this way.

Write $J_d$ for the rounded value of $T(d)$. We have
$$
   |T(d)-T-(J_d-J)|\le2^{-b},\qquad
   |T(U+d)-T(U)-J_U|\le2^{-b}                                  \tag{1}
$$
for an integer $J_U$. Thus with $F=2^d-1$ we obtain
$$
      |FT-J_*|\le2^{-b},\qquad
      J_*=P(d)-2^dP+J_d-J\in 2^h\mathbb Z .                     \tag{2}
$$
This follows from $Z(d)=2^d Z(0)$. It requires no assumption
on the series, and the accuracy $2^{-b}$ beats every negative
power of $\ln X$. It does not imply a valuation shortfall.

**A sufficient test with no further multiplier.** Within any
one of these large classes, find two copies with
$J_d\not\equiv J\pmod{2^R}$. Since both prefixes are multiples
of $2^R$, this is exactly the condition $v_2(J_*)<R$ in (2).
It already implies at least one original unit-sign edge has a
shortfall. Even a single such class at each of unbounded scales
would prove irrationality. In fact a rational series forces
every original $J$ to be zero modulo $2^R$ eventually.
Our count forces repetitions of the gap and closeness of
rounding errors, but leaves these integer residues uncontrolled.

## 2. A parity test

Suppose $S=\sum_{i\ge1}2^{-i}\varphi(i)$ is irrational. At
arbitrarily large $X$ the following holds at every integer
scale from $X$ through $X+H_X$, using each scale's parameters.
For every choice of the two edges above, there is an integer
$H<t\le U$ such that for each integer $0\le j<h$,
$$
 \begin{gathered}
   M_j=(2^d-1)(1+2^{t+j}),\qquad
   |M_j T-N_j|\le (1+2^j)2^{-b},\\
                 v_2(N_j)=j<h<R\le v_2(M_jP)                    \tag{3}
 \end{gathered}
$$
for integers $N_j$. The four signed binary digits at
$0,d,t+j,t+j+d$ are distinct. Both coefficients are multiplied
by the same odd number, so this retains the strict levels and
odd pairing at $K$. Even at $j=h-1$ the error is
$\exp(-(c/4+o(1))L/D)$ or smaller.

**Proof.** The second approximation in (1) gives an integer
$$
           V=P(U+d)-P(U)+J_U,\qquad
           |2^U F Z(0)-V|\le2^{-b}.
$$
If $2^{7H}\mid V$ for any such comparison, divide by $2^{7H}$.
Using $Z(0)=(2^{n-2}-2^{v-2})(S-3/4)$ yields
$$
 \|q_X2^{b_X-2+H}(S-3/4)\|\le2^{-7H-b},\qquad
 q_X=(2^d-1)(2^{n-b_X}-2^{v-b_X})\in[1,2^H].
$$
Here the bound on $q_X$ uses $n+d\le b_X+H$. By the
[consecutive-scale comparison](chen-bracket.md#3-proof-by-comparing-two-integer-labels)
with $e=8$, irrationality gives the stated runs on which **no**
such comparison has $2^{7H}\mid V$.

Take $t=U-v_2(V)$ there. Dividing the approximation of $V$
by $2^{U-t}$ and subtracting the even integer $2^t F P$
gives an odd integer $N$ with
$$
                    |2^t F T-N|\le 2^{t-U-b}.
$$
Combining with (2) gives (3) with $N_j=J_*+2^j N$.
Conversely, even a single success in (3) at each of unbounded
scales would imply irrationality. For rational $S$ we would
have $T=J\in2^R\mathbb Z$ eventually by
[the rational prediction](chen-rounding.md#4-what-the-rounded-integer-must-predict),
making (3) impossible.

The same division followed by one more halving gives a version
using only unit signs at two depths,
$$
    \operatorname{dist}\big(T(t+d-1)-T(t-1),\mathbb Z+1/2\big)
                     \le2^{t-U-b-1}.
$$
This compares the same two physical positions at depths
$K+t+d-1$ and $K+t-1$. Rationality excludes even the coarser
tolerance $2^{-b-1}$ eventually, since the two tail differences
then lie on a fixed grid of odd denominator. Here too
$\lceil2\log_2 X\rceil$ terms per site suffice if we double the
coarser tolerance. The strict returns are at $K$ and $K+d$.
The test depths themselves need not have strict returns.

## 3. One pair with two strict returns

The [integer check](experiments/adjacent/returns/four_digits.py)
uses
$$
  n=10602398,\quad v=10473038,\quad d=14389,\quad
  K=4189215,\quad t=U=1466240.
$$
At the fixed positions $+6413182,-6283822$ the pairing is odd.
The levels at $K$ are $5,1,7$, and at $K+d$ they are $5,4,7$.
The rounded tails at those depths are $5374$ and $-14586$.
The two differences in (1) meet the error bound directly at
$b=9$, with respective integer targets $-19960,-131203$.
In particular the two original rounded values both have
valuation one. Their difference $-19960$ has valuation three,
while both entering prefixes have valuation four. Thus the
residue test above works at precision four in this example.
Even before applying the second factor, $(2^d-1)T$ lies within
$1/576$ of an integer of valuation three.

The prefix differences at all four shifts $0,d,t,t+d$ are even.
Consequently for an odd integer $N$ we get
$$
       \frac1{199302}<(2^{14389}-1)(1+2^{1466240})T-N
                        <\frac1{199301}.
$$
The two residuals have opposite signs and partially cancel.
For the unit-sign version the translated tail difference is
within $1/1156$ of $-298151/2$. These are finite arithmetic
checks of (1)–(3), independent of the choice of bins or any
asymptotic supply claim.
