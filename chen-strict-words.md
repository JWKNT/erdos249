# Matching the outside digits across many exact two-position returns

The [prime multiplier construction](chen-exterior-words.md) has
a long rise. Here we keep **exact recovery at the next step**.
We obtain agreement of the outside digits over much longer
windows. This agreement is between different copies of the
return, separately on the larger and smaller centers.
We have no prescription of how the middle digits vary.

## 1. Statement

Use the [dense matching theorem](chen-dense.md#1-statement).
Write $L=\ln X$, $B=\ln L$, $a_i=\varphi(i)/2$,
$P_2=0$, $P_i=2P_{i-1}+a_i$ and
$T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}$. Fix $0<\kappa<1$ and set
$$
 \begin{gathered}
 R=\lfloor\kappa B\ln B/\ln 2\rfloor,\qquad
 H=\lceil LB\rceil,\quad J=\lceil\log_2(2X)\rceil,\\
 s=\lfloor 2B-10\sqrt{B\ln B}\rfloor,\qquad
 u=\lfloor\log_2(L/B^{12})\rfloor .
 \end{gathered}
$$
At every sufficiently large scale there is a family of
$X^{1-o(1)}$ disjoint pairs $(n,v)$ in $[2.4X,2.7X]$, $n>v$,
with these properties.

* Write $A=a_n-a_v$, $m=1+v_2(P_{n-1}-P_{v-1})$ and
  $r=1+v_2(A)$. Then $A\ne0$, $a_{n+1}-a_{v+1}=-2A$,
  $r<R<m$ and the visible levels are $m,r,m+2$. The
  middle level $r$ is common. At one common depth the
  two coefficients $+1,-1$ give odd pairing on every pair.
  Alternatively one can use a common positive position,
  allowing the depths to vary.
* At **each** offset $-H\le j\le H$, the two words
  $$
             a_{i+j}\bmod 2^s,\qquad
             \lfloor a_{i+j}/2^{J-u}\rfloor                     \tag{1}
  $$
  are constant over the family for $i=n$, and separately
  constant for $i=v$. The constants may depend on $j$ and
  the choice of side. These are exact words, including leading
  zeros. Each side can also be fixed modulo every prime up to
  $L/B^2$.
* The first two assertions use the unconditional dense
  matching theorem. If the series is rational, the family can
  further be taken with a common $m\le\log_2 X+O(1)$.
  A test using only middle digits, independent of $m$, is in
  Section 3.

The stronger [frequency estimate](chen-frequency.md) is optional.
The key input here is the supply $\gg X/B$ of disjoint pairs
before any digit restrictions. The proof preserves exact
multiplicative matches by taking a subfamily after the matching.

## 2. A small number of possible records

We show that, outside $o(X/B)$ exceptional centers in the full
interval, the entire record (1) takes only $\exp(o(L))$ values.
All probability estimates below are for a uniform integer $i$
in that interval. Uniformity in one shift suffices.

**Low words.** For $m'=i+j$ use the distinct primes
$p\le Y=X^{1/B^4}$, $p>2$, dividing $m'$. Write
$Z=\sum_{p\mid m',\,2<p\le Y}v_2(p-1)$ and
$\theta=\sqrt{\ln B/B}$. A nonzero low word implies $Z\le s$.
We have
$$
 \mathbb E e^{-\theta Z}\le
     \prod_{2<p\le Y}\left(1-\frac{1-e^{-\theta v_2(p-1)}}p\right)
               +o(\exp(-B)).
$$
Indeed expand the product of the corresponding factors with
$1_{p\mid m'}$ in place of $1/p$ through an even degree
$B^2+O(1)$. This is an upper bound by Bonferroni (independently
thin the divisibility events). Each distinct-prime product has
counting error $O(1/X)$ by the Chinese remainder theorem, with
at most $\exp(O(L/B^2))$ terms. The next independent moment is
bounded by $(O(B)/B^2)^{B^2+O(1)}$.

The [weighted reciprocal sums](prime-poisson.md#1-weighted-prime-sums)
give first and second mark sums with weights $1/p$ equal to
$2B+O(\ln B)$ and $6B+O(\ln B)$ respectively. Indeed
$\ln\ln Y=B-4\ln B$, the mark law has weights $2^{-j}$ at
positive integers $j$, and replacing $1/(p-1)$ costs $O(1)$
even with the squared marks. Use $1-e^{-x}\ge x-x^2/2$ to
obtain
$$
 \Pr(Z\le s)\le
   \exp\{\theta(s-2B)+3B\theta^2+o(1)\}+o(B^{-10})
   \ll B^{-7}.
$$
Here the transferred remainder can be taken smaller than
$\exp(-B)$ by the displayed moment and term counts, which
absorbs the multiplier $e^{\theta s}$. Thus the expected number
of nonzero low words is $O(L/B^6)$. Outside a proportion
$O(B^{-3})$ of centers there are at most $L/B^3$ such words.
Recording their locations and contents costs $O(L/B^2)$ bits.

**High words.** Record $i$ modulo the product of primes
$p\le z=L/B^2$ and record which of $\lceil L^5\rceil$ equal
intervals partitioning the range of $i$ contains it. The cost
is $O(L/B^2+B)$ bits by the Chebyshev bound. For every slot
approximate $a_{i+j}/2^J$ by
$$
            \frac{i_*+j}{2^{J+1}}
                  \prod_{p\mid i+j,\ p\le z}(1-1/p)
$$
using the interval midpoint $i_*$. Except on $o(X/B)$ centers,
each slot has at most $B^2$ distinct prime factors. Indeed if
there are more, the product of the smallest
$d=\lfloor B^2/2\rfloor$ is at most $\sqrt{3X}$.
Summing the probability of divisibility by such products gives
at most $O(1)(O(B))^d/d!$ per slot, allowing the union over
$2H+1$ slots. The simultaneous approximation error is therefore
$O(L^{-5}+B^2/z)=O(B^4/L)$.

For a fixed residue of $i$ the approximating affine function
in $i_*/X$ has slope $\gg1/B$ by Mertens. The interval index
is uniform up to relative error $X^{-1+o(1)}$ by counting in
the progression. Thus at each slot the fraction within
$C B^4/L$ of any multiple of $2^{-u}$ is
$$
             O\big(2^u(B^5/L+L^{-5})\big)=O(B^{-7})
$$
for any fixed $C$. With $C$ large enough the high word is
determined outside those events. As for the low words, we may
record $L/B^3$ exceptional slots and their exact words with
$O(L/B^2)$ bits after deleting $o(X/B)$ centers.

This proves the record bound. Disjointness means we lose only
$o(X/B)$ pairs to all deletions. Pigeonhole by both records
and $r\le R$, leaving $X^{1-o(1)}$ pairs. Each pair allows
$\gg X/L$ depths by the dense theorem. Averaging over the
$O(X)$ possible depths retains this exponent with a common
depth. For a fixed pair distinct depths give distinct positive
positions $n-1-K$. A second averaging over positive positions
retains the exponent and gives the alternative placement.
The two placements need not coincide.

## 3. A necessary condition on middle digits

Write $T=T_n-T_v$. The dense theorem gives an integer $I\ne0$
with $|T-I|=o(1)$ uniformly, and $|T|\le X$. Under rationality
the odd denominator part $q$ of $S-3/4$ is fixed, and
$$
 q(P_{n-1}-P_{v-1}+T)
          =q(2^{n-2}-2^{v-2})(S-3/4).
$$
The right side is an integer divisible by $2^{m+1}$ eventually,
since $m=o(X)$. Hence $qT$ is integral, forcing $T=I$ by
the vanishing error. It follows that $v_2(I)=m-1$.
In particular $m\le 1+\log_2 X$, so under this hypothesis
pigeonholing also by $m$ preserves $X^{1-o(1)}$ pairs.

Use $F=J+2R<H$ and let $d_{i,j}$ be $a_{i+j}$ with only
the bits in positions
$$
      \max(s,j+1-2R)\ \le l<\ \min(J-u,j+1+R)
$$
retained at their original place values. Form
$$
           D(n,v)=\sum_{j=0}^{F-1}2^{-1-j}(d_{n,j}-d_{v,j}).
$$
For any two returns of the family rationality requires
$$
        \operatorname{dist}\big(D(n,v)-D(n',v'),\,2^R\mathbb Z\big)
                                < 2^{-R}                       \tag{2}
$$
eventually, even without selecting a common $m$. Indeed both
values of $T$ are multiples of $2^R$. When differencing,
the shared upper and lower words cancel separately on each side.
Bits at positions at least $j+1+R$ vanish modulo $2^R$.
Further lower bits discarded at each slot contribute less
than $2^{-2R}$ per term after weighting. Each of the four tails
beyond the truncation costs at most $2X2^{-F}\le2^{-2R}$.
The total is bounded by $4(F+1)2^{-2R}<2^{-R}$ since
$R/\ln L\to\infty$.

Thus at most $3R$ consecutive middle bits per input are needed
for this comparison. The common high and low records are used
to select the family. They need not be read again in (2).
Proving a failure of (2) at unbounded scales remains open.
