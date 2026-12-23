# Two weighted tails within one at a subpower gap

Write
$$
 S=\sum_{n\ge1}\varphi(n)2^{-n},\qquad a_n=\varphi(n)/2,\qquad
 s_n=\sum_{j\ge1}2^{-j}a_{n+j}.
$$
Fix $\kappa>\tfrac32\ln 2$ and let
$H=\lceil\exp(\kappa\ln X/\ln\ln X)\rceil$.
Use endpoints $i<p$ in $[2.4X,2.7X]$ with $p-i\le H$,
$p$ prime $3\bmod4$ and $a_i$ even. Take coprime positive integers
$A,B$ with $A$ odd, so that $Aa_p-Ba_i$ is odd. This is the exact
midpoint congruence at one bit for the coefficients $+A,-B$.
In addition, [choosing the depth](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/\ln X$ legal depths $K\in[X,1.05X]$ with $p-K$
prime $3\bmod4$ and $a_{i-K}$ even. Thus the same coefficients
give an odd **current** pairing.

Let $E(X,T)$ be the minimum of $|A s_p-B s_i|$ over these choices
with $A,B\le T$.

**Theorem.** There is an absolute constant $C$ such that at every
sufficiently large integer $X$
$$
                         E(X,C X^2)\le1.                        \tag{1}
$$
The inequality is strict if $S$ is irrational. If $S$ is rational
with odd denominator part $q$, then eventually
$$
                         E(X,2qX)=1/q.                          \tag{2}
$$
In particular the same equality holds with the height in (1).
Thus strict improvement on one at arbitrarily large scales with
this height is equivalent to $S$ being nondyadic.

The absolute bound in (1) is on the **weighted** difference.
The [unit-coefficient search](experiments/adjacent/tail_pairs.md)
uses $A=B=1$. Even with arbitrary heights, making the error tend
to zero along an unbounded sequence would prove irrationality.
The [prescribed prime criterion](two-heights.md) gives a converse
when the gap allowance is larger.

## 1. A short interval of rough shifted primes

Put $L=\ln X$ and $V=\ln L$. Fix $\lambda<1/4$ close enough
to $1/4$ that $2(1-\lambda)\ln 2<\kappa$.
Some interval of length at most $H$ inside $[2.46X,2.51X]$
contains $\gg_\lambda H/L^2$ primes $p\equiv3\bmod8$ with
$a_{p-1}$ even and every prime factor of $a_p=(p-1)/2$
larger than $X^\lambda$. In particular these $a_p$ are
pairwise coprime, as they differ by less than $X^\lambda$.

First sieve the **whole** interval $[2.46X,2.51X]$. On primes
$p\equiv3\bmod8$ each odd squarefree divisor $d$ of $(p-1)/2$
selects one reduced class modulo $8d$. Its local density among
the base primes is $1/\varphi(d)$, with zero density for even $d$.
Take the base mass to be a quarter of the number of primes in
the interval before imposing the class modulo eight. With
$z=X^\lambda+1$ choose a fixed $2<s<\min(3,1/(2\lambda))$.
At level $z^s$ the total absolute remainder is $O_A(X/L^A)$
for every fixed $A$ by [Bombieri–Vinogradov, Theorem 13 in Maynard's survey](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
at the two interval endpoints, since $8z^s<X^{1/2-\delta}$
for some fixed $\delta>0$. The sieve product
$\prod_{2<r<z}(1-1/(r-1))$ over primes is asymptotic to a
positive constant divided by $\ln z$ by Mertens' theorem.
The [lower linear sieve, Theorem 2 and (13)](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)
therefore gives $\gg_\lambda X/L^2$ survivors.

Odd $a_{p-1}$ would require $(p-1)/2$ to be a power of a prime
$3\bmod4$, since $p-1$ is twice an odd integer. Here $(p-1)/2$
is $1\bmod4$, so the exponent would be even. Removing squares
costs $O(\sqrt X)$. Partitioning into intervals of length at
most $H$ proves the assertion.

Let $p_0$ be the largest survivor in such an interval.
Retain survivors below $p_0-20\log_2 X$, with mutual distances
greater than $20\log_2 X$, by greedy selection. The resulting
set $\mathcal P$ still has size $\gg H/L^3$. Drop its first member
so that at least four earlier integers remain in the interval.

## 2. Integral coordinates on the interval

For the irrational case suppose that every allowed pair at height
$T=\lceil10^7 X^2\rceil$ gives error at least one. For every
multiple of four $i$ in the chosen interval below $p_0$, test
the anchor $p_0$ and $i$. Such $a_i$ are even
for large $i$. By [the two-coordinate alternative](two-heights.md#1-a-two-coordinate-alternative)
with tolerance one there are coprime positive $u_i,v_i\le Q=16X$,
with $u_i$ even and $v_i$ odd, such that
$$
                         |u_i s_{p_0}-v_i s_i|\le8X/T.
$$
The [backward integer argument](two-heights.md#2-why-the-small-even-approximants-must-agree)
then gives an odd $1\le D\le32Q$ and integers $h_j$ at every
index from the first tested multiple of four through $p_0$, with
$$
       h_j=2h_{j-1}-D a_j,\qquad
       D s_j-h_j=2^{j-p_0}(D s_{p_0}-h_{p_0}),\qquad
       |D s_{p_0}-h_{p_0}|\le128X/T .                          \tag{3}
$$
Here is the induction.
With $i_0=p_0-3$ set
$$
 D=8u_{i_0}-v_{i_0},\qquad
 h_{p_0}=v_{i_0}(4a_{p_0-2}+2a_{p_0-1}+a_{p_0}).
$$
The recurrence for $s_j$ gives (3) by going backwards and
forces $D>0$. At a tested index following an integral one
in this backward procedure, $h_i$ has denominator dividing 16.
But
$$
      |v_i h_i-u_i h_{p_0}|
                \le(32Q\cdot8+2Q\cdot128)X/T<1/16.
$$
Thus this difference vanishes. Odd $v_i$ implies integral $h_i$.
The forward recurrence from the first tested index now gives
integrality everywhere. Divide $D$ and all coordinates by
$\gcd(D,h_{p_0})$. The gcd with $D$ is the same at all indices
since $D$ is odd. This preserves (3) and gives $(D,h_j)=1$.

For the rational case use (3) directly with $D=q$ and
$h_j=q s_j$. Indeed $s_j\equiv 2^{j-1}S\bmod1$, so these are
integers coprime to $q$ for all sufficiently large $j$.

In both cases let $b_p=h_p$, $c_p=h_{p-1}$ on $\mathcal P$.
They are positive and at most $2DX$, with $b_p$ odd and $c_p$
even by the recurrence. We have
$$
            2c_p-b_p=D a_p,\qquad g_p=\gcd(b_p,c_p)\mid a_p.   \tag{4}
$$
In particular the $g_p$ are pairwise coprime, and each is
either one or larger than $X^\lambda$.

## 3. Finding a small gcd across two indices

We show that some $p,r\in\mathcal P$ with $p\ge r$ satisfy
$$
            \gcd(b_p,c_r)\le\max(1,DX^{-\epsilon})              \tag{5}
$$
for a fixed sufficiently small $\epsilon>0$. Take $p=r$ if
any $g_p=1$. Otherwise put
$$
 u=1-\lambda,\qquad \tau=\ln D/L,\qquad w=u+\tau .
$$
Then $0\le\tau\le1+o(1)$ and $b_p/g_p,c_p/g_p\le 2X^w$.
Recall the elementary bound that integers $\le2X^v$ have at
most $(v+o(1))L/V$ distinct prime factors uniformly for bounded
$v\ge0$. Indeed $k$ distinct primes have product at least $k!$.

First remove all primes occurring in some $g_p$ from the coloring
below, after thinning the index set. More precisely join two indices
if a prime dividing the gcd at one also divides either coordinate at
the other. Each index sees $O(1)$ such gcds of other indices because
they are pairwise coprime and their factors exceed $X^\lambda$.
Thus every induced graph has bounded average degree. Greedy
independent selection keeps a positive fraction. On this subset
a factor of $g_p$ cannot contribute to a gcd across distinct
indices. Ignore all primes in these $g_p$.

Independently color the remaining primes red or blue. At each index
the two remaining prime supports of $b_p,c_p$ are disjoint, and
their products, including multiplicities, are at most $2X^w$.
Keep an index if all remaining primes of $b_p$ are red and the
product of the red prime powers of $c_p$ is at most $X^t$ where
$t=\max(0,\tau-\epsilon)$. Two retained indices give (5) with
the larger one in the first coordinate.

Here are the probability bounds. Choose $\epsilon$ small enough
that $(2u+2\epsilon)\ln 2<\kappa$ and $0<2\epsilon<u$.

* If $\tau\le u$, use fair colors. For the $c_p$ support,
  in any fixed order demand blue until the product of those
  prime powers reaches $2X^{w-2t}$, or the list ends.
  This uses at most $(w-2t+o(1))L/V$ primes by applying the
  factorial bound just before the last one. The remaining
  product is at most $X^{2t}$. By symmetry its red part is at
  most $X^t$ with probability at least $1/2$. Including the
  red requirements for $b_p$, the negative logarithm of
  the survival probability is at most
  $$
             ((2u+2\epsilon)\ln2+o(1))L/V .
  $$
* If $\tau>u$, use red probability $(\tau-2\epsilon)/w$.
  The expected logarithm of the red part of $c_p$ is at most
  $(\tau-2\epsilon)L+O(1)$. By Markov's inequality the $c_p$
  condition holds with probability bounded below in terms of
  $\epsilon$. Thus the negative logarithm of survival is at most
  $$
          (w\ln(w/(\tau-2\epsilon))+o(1))L/V .
  $$
  The leading coefficient decreases with $\tau$, since
  $\ln x+1-x\le0$ for $x=w/(\tau-2\epsilon)$. Its maximum at
  $\tau=u$ tends to $2u\ln 2$ as $\epsilon$ tends to zero.
  Decrease $\epsilon$ so that this maximum is below $\kappa$.

In both cases the expected number surviving tends to infinity
by the size of $\mathcal P$. This proves (5).

## 4. Choosing the sign in Bézout's identity

Write $i=r-1$, $g=\gcd(b_p,c_r)$, $b=b_p/g$, $c=c_r/g$.
Then $b$ is odd and $c$ even. Both tend to infinity by (3),
(5) and $s_j\ge\varphi(j+1)/4\gg\sqrt X$.
For each sign choose $1\le A\le c$, $1\le B\le b$ such that
$Ab-Bc=\pm1$, by inverting $b$ modulo $c$. They are coprime,
$A$ is odd and the height is at most $2DX$, within the stated
bounds. Equation (3) gives
$$
       D(A s_p-B s_i)=\pm g+
            (A-2^{i-p}B)(D s_p-h_p).                          \tag{6}
$$
If $p>r$ the coefficient of the perturbation is positive for
both signs by the separation of the indices. If $p=r$ it is
also positive since $2A-B=(A D a_p\pm g)/c_p>0$ by (4) and (5).
The perturbation is $o(1)$ because $p_0-p\ge20\log_2 X$.

For irrational $S$ the perturbation is nonzero and its sign is
independent of the chosen Bézout sign. Choose the opposite sign
in (6). Then $|A s_p-B s_i|<g/D\le1$, contradicting the assumed
failure. For rational $S$, $D=q$ is fixed and (5) gives $g=1$
for large $X$. The perturbation vanishes, so equality $1/q$ is
attained. Conversely $q(A s_p-B s_i)$ is an odd integer for
every allowed pair at large $X$, which proves the lower bound
in (2).

## 5. An absolute bound of one at linear height with a choice of bits

Allow a precision $1\le m\le M\le\ell=\lceil\log_2 X\rceil$
and require
$$
         A A_m(p)-B A_m(i)=2^{m-1}\pmod {2^m}
$$
with the [usual labels](height-precision.md).
Use the same endpoints, gap bound and coprime positive coefficients
as above, now allowing either coefficient to be odd. At one bit
$A$ must still be odd. At a higher bit put the prime current
position on whichever coefficient is odd.

**Corollary.** For every sufficiently large $X$ and every such $M$
there is a pair satisfying the displayed midpoint with
$$
               \max(A,B)\ll X^2/2^M,\qquad |A s_p-B s_i|\le1 .     \tag{7}
$$
The error can be made strictly less than one for nondyadic $S$.
In particular $M=\ell$ gives **linear height**. At the opposite
end $M=1$ recovers (1).

Suppose no pair gives error **strictly** below one with height
$$
 Q=16X,\qquad T=\left\lceil 2^{10} Q\max(1,X2^{8-M})\right\rceil
$$
where $T$ is the height cap and $Q$ is auxiliary. Repeat Section 2
with this $T$, $h=0$ and $J=4$ in
[the determinant argument](height-precision.md#2-a-determinant-divisible-by-the-full-modulus).
Its local calculation needs only the gaps between the tested
indices, and the approximation errors used there are strictly
less than one for $\epsilon=1$. Thus (3) holds with this $T$
and we also have
$$
                 h_j+D A_M(j)\equiv0\bmod 2^M
$$
at every tested index. This extends forward to the intervening
indices by the recurrence. Dividing out the common gcd with $D$
preserves it since $D$ is odd. All of Section 3 now applies as
before. Take $p,r$ from (5) and put $i=r-1$.

The remaining issue is the height of the Bézout solutions.
Apply [the small approximants and congruence](height-precision.md#1-a-list-of-test-indices)
to this very pair, with anchor $p$. The same failure assumption
gives coprime positive $u,v\le Q$ with
$$
      |u s_p-v s_i|\le8X/T,\qquad
                   u A_M(p)=v A_M(i)\pmod {2^M}.
$$
Consequently $u b_p-v c_r$ is an integer multiple of $2^M$ with
absolute value at most
$$
       (32Q\cdot8+2Q\cdot128)X/T<2^M.
$$
It vanishes, so $b_p/g=v$ and $c_r/g=u$. Thus the Bézout
coefficients in Section 4 are at most $Q$. The perturbation
in (6) is still $o(1)$ by the buffer of $20\log_2 X$.
If nonzero, choosing the opposite sign contradicts failure.
If zero, then $D s_p$ is integral and $g/D\le1$, proving (7).
Failure of the strict version additionally forces $g=D$,
hence $D=1$ by (5). An integral $s_p$ implies that $S$ is
dyadic. Conversely an eventual dyadic tail precludes strict
improvement by the rational lower bound in
[the precision test](height-precision.md#2-a-determinant-divisible-by-the-full-modulus).
