# Predicting a prime divisor of the next integer from two past blocks

Write $a_i=\varphi(i)/2$, $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$,
$S=\sum_{n\ge1}2^{-n}\varphi(n)$. We give a necessary condition
for rationality that uses the **unmodified** totients. There is
also a quantitative implication for the
[two-position search](three-neighbors.md) at a single scale.

Take sufficiently large integers $X$. Set
$$
 \ell=\lfloor\log_2 X\rfloor,\quad t=\lfloor\sqrt\ell/8\rfloor,\quad
 \lceil\log_2\ell\rceil\le w\le c\sqrt\ell,\quad
 m=\ell-w,\quad k=m-t,\quad Q=2^w ,
$$
where $w$ is integral and $c>0$ is a sufficiently small absolute constant.
Choose **any** gap $1\le P\le k$. Use
$$
         R_k(n)=\sum_{j=0}^{k-1}2^j a_{n-j},\qquad
         Z(n)=\frac{R_k(n)-R_k(n-P)}{2^m}\pmod1 .
$$
Here the numerator is formed before reduction, even though $k<m$.
Put $\rho=2.47X$, $J=10w$ and $y=2^{10w}$. We will use
$\rho-X^{39/40}\le n\le\rho+2X^{39/40}$.

## 1. Prediction and alternatives

For each prime $2^{4w}<r<2^{4w+1}$ consider the following conditions.

* $n=0\bmod p$ at every prime $p\le100w$.
* Among the integers at the distinct offsets in
  $\{1,\ldots,J\}\cup\{1-P,\ldots,J-P\}$ from $n$, the only
  divisibility by a prime in $(100w,y]$ is $r\mid n+1$.
* At $b=n-k,n-P-k$ we have
  $2^{t-j}\mid a_{b-j}$ for $0\le j<t$.

These are selection conditions. The prediction itself receives
only $X,w,P$ and **one binary word from $Z(n)$**. It gets neither
$n$ nor $r$. As $r>2k+1$, it divides none of the arguments read
in the two blocks.

Here is the deterministic rule. For any integer $j$, including zero,
let $f_j=\prod_{p\le100w,\ p\mid j}(1-1/p)$ over primes. Precompute
$$
 C_P=\frac{\rho}{2^{m+1}}\sum_{j=1}^{J}2^{-j}(f_j-f_{j-P}),
 \qquad
 B_P=\frac{\rho}{2^{m+2}}\left(1-\mathbf1_{P<J}\,2^{-P}\right).
$$
Given $z$ within $2^{-8w}$ of $Z(n)$ on the circle, take the
nearest rational on the circle of **odd** denominator at most $Q$
to $z+C_P$. Then predict the prime $r$ in the indicated range
for which $B_P/r$ is closest to the displacement of $z+C_P$
from that rational, again on the circle. Break ties by smaller
denominator, then smaller nonnegative numerator or smaller prime.
One can take $z$ to be the first $8w$ bits of $Z(n)$.
The error tolerance also permits the input compression in Section 4.

**Rationality prediction.** If $S$ is rational, the rule is
correct for **every** selected $n$ at every sufficiently large
scale. At $P=1$ the recovered denominator is also exactly the
odd part of the reduced denominator of $S$. Thus wrong predictions
at unbounded scales would prove irrationality.

**One-scale implication.** Choose $Y=X^{1/32}$ and
$H=\lceil X^{11/160}\exp(3\ln X/\ln\ln X)\rceil$. Choose a
[cluster](three-neighbor-primes.md#4-selecting-a-cluster)
in $(\rho,\rho+X^{39/40}]$ and denote its last prime by $p_0$.
In the interval
$$
                    p_0-3H/4\le n\le p_0-H/2                    \tag{1}
$$
there are at least $X^{0.02}$ selected $n$ for **each** prime $r$
in the indicated range. If the rule fails even once there, there
exist a prime $p=3\bmod8$ and a partner $i$ in $[2.46X,2.51X]$,
$0<|p-i|\le H$, with coprime positive weights such that
$$
  A\ \text{odd},\quad a_p\ \text{odd},\quad a_i\ \text{even},
  \qquad\max(A,B)\le\lceil X^{63/32}\rceil,\qquad
                       |A s_p-B s_i|<2^{-w}.                  \tag{2}
$$
This is the exact one-bit midpoint with odd current pairing at
$\gg X/\ln X$ legal depths. The two positions giving (2) need
not be those read by the predictor. The read positions themselves
admit odd current pairing for $+1,-1$ by the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).

For $P=1$ the input to the rule uses $k+1$ consecutive half-totients,
fewer than $\log_2 X$ by order $\sqrt{\log_2 X}$. For $P=k$ the
two read blocks are disjoint. At the smallest $w$ the prediction
distinguishes $\gg\ell^4/\ln\ell$ possible primes from
$O(\log\ell)$ bits. We have no proof that the prediction fails
infinitely often.

## 2. Why a missed target determines the prime

First, regardless of rationality, the selection on *future*
arguments gives
$$
      \frac{s_n-s_{n-P}}{2^m}
               =C_P-\frac{B_P}{r}+O(\ell\,2^{-9w}+2^w X^{-1/40}).
                                                               \tag{3}
$$
In the first $J$ terms use
$$
 \frac{\varphi(n+j)}{n+j}
   = f_j\left(1-\frac{\mathbf1_{j=1}}r\right)+O(\ell/y)
$$
on the union of offsets. Indeed there are $O(\ell)$ distinct
larger prime factors. Replacing every linear numerator by $\rho$
costs $O(2^w X^{-1/40})$ after normalization, and the remaining
geometric tails cost $O(2^{w-J})$. The term $n+1$ occurs in the
second tail too when $P<J$, giving the factor in $B_P$ since $f_1=1$.

Suppose (2) fails. Use the
[common fraction and backward recurrence](three-neighbors.md#a-finite-obstruction-at-the-short-gap)
at $E=2^{-w}$, which is above $Y^{-1/16}$ for large $X$.
That proof works with this cluster since its whole interval lies
inside $[2.46X,2.51X]$ and has the required length in the prime
construction. There is an odd $D\le Q$ and there are integers
$h_i$ coprime to $D$ with
$$
 h_i=2h_{i-1}-Da_i,\qquad |D s_i-h_i|\ll 2^{i-p_0}
$$
on $[p_0-H+3,p_0]$, with the recurrence on internal steps.
Every index needed for (1) lies there. For the assertion about
rational $S$ instead, use its odd denominator part $D$ and
$h_i=D s_i$, valid at all sufficiently large indices.
Indeed $s_i-2^{i-1}S$ is integral, giving coprimality too.
Now $D\le Q$ eventually, and there is no restriction to (1).

The last selection condition implies $2^t\mid h_b$ at both
starting indices $b$ by the recurrence. Also
$$
   D R_k(n)+h_n=2^k h_{n-k}.
$$
Subtract the corresponding identity at $n-P$ and divide by $D2^m$.
In both settings (3) gives
$$
 z+C_P \equiv
 \frac{h_{n-k}-h_{n-P-k}}{2^t D}+\frac{B_P}{r}+O(2^{-8w})
                                                    \pmod 1 .    \tag{4}
$$
Here $\ell\le2^w$ and the recurrence errors are zero or
exponentially small in $H$. The rational in (4) has denominator
dividing $D$. For $P=1$ its numerator before division by $2^t$
is congruent to $h_{n-1-k}$ modulo $D$, hence its reduced
denominator is $D$.

Distinct rational points with denominators through $Q$ have
circular spacing at least $2^{-2w}$. Since $B_P\asymp2^w$, the
positive displacement $B_P/r\asymp2^{-3w}$ preserves uniqueness
of the nearest rational. Distinct primes in the range give
displacements separated by $\gg 2^{-7w}$, larger than the
remaining error. Both steps of the rule are therefore forced.

## 3. Supplying all the primes as possible answers

The same construction works in **any** interval of length $H/4$
in the stated range of $n$. We use the
[prime number theorem](https://dlmf.nist.gov/27.12.E5) and
[Mertens' estimates](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/).
First require $n=0$ at the primes through $100w$ and
$n=-1\bmod r$. The latter class cannot put $r$ at any
other offset since $r>2k+1$.

For each of the two lists of $t$ backward conditions and each
$0\le j<t$ choose a distinct prime $l$ congruent to one modulo
$u_j=2^{t-j+1+10w}$, in $(u_j^{12/5},2u_j^{12/5}]$.
These primes exceed $y$. Their supply follows from
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
with $x=h=u_j^{12/5}$ and prime-power modulus $u_j$. Indeed
$x/\varphi(u_j)\gg x^{7/12}$ with $7/12>17/30$.
The $O(\sqrt x\ln^2 x)$ weight from higher prime powers
is negligible. Each pool gives more than $2t$ primes since
$w\ge\log_2\ell$. Require $n$ to put the chosen prime into
the corresponding argument $b-j$. Even if two backward arguments
coincide these conditions are compatible. By the prime-power
formula, $l-1\mid\varphi(b-j)$, as needed.

The combined progression modulus $M$ satisfies
$$
 \log_2 M\le \tfrac{12}5(t^2+20tw)+O(t+w)\le 0.04\ell
$$
on choosing $c$ small enough, since $(12/5)/64=0.0375$.
Thus we have at least $X^{0.028}$ consecutive progression
parameters in the interval for all large $X$.

For primes $100w<p\le y$ other than $r$, exclude the classes
hitting the forward offsets. There are at most $2J=20w$
forbidden classes per prime and $(p,M)=1$. The independent
survival product is at least $\exp(-O(w\ln w))$. We include
the transfer detail to handle the growing number of offsets.

Group primes in $(y^{2^{-i-1}},y^{2^{-i}}]$ for $i\ge0$
as in [the simultaneous sieve](edge-bits.md#4-finding-both-centers).
There are $O(\ln w)$ nonempty groups. If $N_i$ counts hits in
one group, in the independent model the mean is $O(w)$ and
$\pi_i=\Pr(N_i=0)\ge e^{-O(w)}$ by the reciprocal prime sum
and the bound $2J/p<1/2$. Use an even integer $b$ just above
$Cw$ with $C$ a large absolute constant. Put
$$
 U_i=\sum_{j=0}^b(-1)^j\binom{N_i}j,\qquad
 V_i=\binom{N_i}{b+1}.
$$
Then $0\le U_i-\mathbf1_{N_i=0}\le V_i$, and
$\mathbb E V_i\le(O(w))^{b+1}/(b+1)!\le e^{-w}\pi_i$
in the independent model. A lower bound for the survival indicator is
$$
           \prod_i U_i-\sum_i V_i\prod_{j\ne i} U_j
$$
by telescoping. Its independent expectation is at least
$(1-o(1))\prod_i\pi_i$ by independence between groups.

Expanding and choosing an individual forbidden class at every
hit gives at most
$$
 (1+O(\ln w))\prod_i (b+2)(2J y^{2^{-i}})^{b+1}
                              \le\exp(C_1 w^2)
$$
terms counted with multiplicity, taking the product only over
nonempty groups. Each prescription transfers with error at most
$X^{-0.028}$ by CRT in the progression parameter. Reduce $c$
so that $\exp(C_1 w^2)\le X^{0.01}$. This proves the desired
count since $\prod_i\pi_i\ge X^{-o(1)}$.

## 4. How much of each past entry is used?

The floor of $2^{8w} Z(n)$, using the representative in $[0,1)$,
suffices. Alternatively take
$$
                  d=8w+\lceil\log_2(2k)\rceil+1 .
$$
In each of the two blocks, from the entry at distance $j$ read
only the $d$ bits of $a$ at positions
$m-j-d,\ldots,m-j-1$, with the units bit numbered zero and
negative positions filled with zeros. Set the other bits to zero
and use these shortened entries in $Z(n)$. Discarded upper bits
contribute integers, and the total lower-bit error is at most
$2k\,2^{-d}<2^{-8w}$. Neither the prime nor the index of the
block is an input to this last computation.

This is a restriction on two finite sums of totients under
rationality. The supply proof gives many samples for each required
answer. It does not establish that the past sums ever give a
wrong answer at arbitrarily large scales.
