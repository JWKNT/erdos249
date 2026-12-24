# Counting exact returns at short gaps

Use $a_i=\varphi(i)/2$, $W(i)=2a_i+a_{i+1}$, and let
$N_g(X)$ count **all** $X\le n\le2X$ with $W(n)=W(n-g)$.
The bounds below also apply to the subset with a strict drop.
All logarithms are natural. Put $L=\ln X$, $B=\ln L$.

* At gap one, even allowing
  $|W(n)-W(n-1)|\le X\exp(-\sqrt{2LB})$, the count is
  $$
                  \le X\exp\big(-(1/\sqrt{8}-o(1))\sqrt{LB}\big).
                                                                    \tag{1}
  $$
* At gap two, let $F(X)$ count the parameters of
  [the four-prime family](gap-two-return.md#1-two-separate-cancellations)
  with $X\le n\le2X$. Then
  $$
              N_2(X)=F(X)+O\big(X/L^{5-o(1)}\big).             \tag{2}
  $$
  This also holds with $N_2$ restricted to strict drops, or
  restricted to strict drops with **exactly** the three levels
  $3,2,5$ and odd pairing available. Thus a lower bound
  $\gg X/L^4$ for all gap-two returns would force the same
  order of lower bound for the four simultaneous primes.
  The estimate is unconditional and gives no such lower bound.

For (1) we use the largest unmatched prime to show that one
slot must contribute a moderately sized product of primes.
Holding the other factors fixed, its Euler product has to lie
in a very short interval. The product of primes is recoverable
from the exact Euler product. For (2) there is one exceptional
pattern of small factors. There we need to bound the frequency
of two further prime factors with comparable logarithms.

## 1. An estimate using only small primes

Write
$$
       f_T(j)=\prod_{\substack{p\le T\\p\mid j}}(1-1/p),\qquad
       V_T(n)=\sum_{i\in I} c_i f_T(n+i).
$$
Use the following two choices of consecutive offsets and weights,
listed from left to right.

| $g$ | $I$ | $(c_i)$ |
|---|---|---|
| 1 | $-1,0,1$ | $-2,1,1$ |
| 2 | $-2,-1,0,1$ | $-2,-1,2,1$ |

In each case $\sum c_i\varphi(n+i)=2(W(n)-W(n-g))$.
Let $r=|I|$, $Y=\exp(h)$ where $B^2\le h\le 2L/B$, and
suppose $|W(n)-W(n-g)|\le X/Y$. For $3\le T\le Y$ we have
$$
                         |V_T(n)|\ll L/T .                      \tag{3}
$$
Indeed replacing each $n+i$ by $n$ in front of the full
Euler products costs $O(1)$ in the unnormalized sum, and
deleting the factors beyond $T$ costs $O(L/T)$ per product
since there are only $O(L)$ prime factors.

Put $\alpha=1/(r+1)$ and $Z=Y^{1-\alpha}$. We claim that
the number satisfying the displayed tolerance and $V_Z(n)\ne0$
is at most
$$
 X L^{O(1)} Y^{-\alpha}
     +X\exp\big(-u\ln u+O(u+\ln h)\big),\qquad u=L/h.           \tag{4}
$$

Let $D_T$ be the product of distinct primes through $T$
dividing any of the $r$ integers. First discard $D_Y>X$.
Such a product has a divisor $X/Y<d\le X$ by multiplying
its primes one at a time. Each prime of $d$ has at most $r$
possible offsets. By CRT this costs at most
$$
 \begin{aligned}
  2X\sum_{X/Y<d\le X,\ d\mid\prod_{p\le Y}p}\frac{r^{\omega(d)}}d
   &\le 2X (X/Y)^{-\lambda}
              \prod_{p\le Y}(1+r p^{\lambda-1}),\\
  \lambda&=\ln(u)/h .
 \end{aligned}
$$
Here $\omega$ counts distinct prime divisors. Convexity gives
$p^\lambda\le 1+(u-1)\ln(p)/h$ for $p\le Y$.
Mertens' estimates on $\sum1/p$ and $\sum(\ln p)/p$ bound the
log of the product by $O_r(\ln h+u)$. This proves the second
term of (4).

For the rest, $V_Z$ has denominator dividing $D_Z$, so (3)
and nonvanishing give $D_Z\gg Z/L$. Ignore the primes two
and three. Each other prime belongs to just one offset.
Consequently at one offset $j$ the product of those primes
through $Z$ is $\gg (Z/L)^{1/r}$. We may select a subproduct
$m$ at this offset with
$$
                  Y^\alpha/L\le m\le Y^{1-\alpha}.              \tag{5}
$$
Take a single prime if one reaches the lower bound. Otherwise
multiply up to the first crossing and use $2\alpha\le1-\alpha$.

Fix $j$, the residue of $n$ modulo six, and the product $d$
of **all other** primes $5\le p\le Y$ in $D_Y$, including
which offset each belongs to. The contribution from the
selected slot to $V_Y$ is now $c_j b f(m)$, where
$f(m)=\varphi(m)/m$ and $b$ is a known Euler product.
Everywhere here $b\gg1/h$ by Mertens' product estimate.
All other contributions are known, so by (3) the value
$f(m)$ is in an interval of length $O(Lh/Y)$.

In a dyadic interval $M\le m<2M$, distinct possible values
are separated by at least $1/(4M^2)$ since their denominators
are at most $2M$. They also specify $m$ uniquely. Indeed the
largest prime belonging to just one of two different squarefree
products survives in its Euler denominator after cancelling
the shared factors. There are therefore $O(1+Lh M^2/Y)$
choices. Every choice gives one class modulo $md$ since
$m$ lies entirely on slot $j$. As $md\le X$, this costs
$$
        \ll \frac{X}{d}\left(\frac1M+\frac{Lh M}{Y}\right)
               \ll \frac{X}{d} L^{O(1)}Y^{-\alpha}
$$
by (5). Sum over $O(h)$ intervals and use
$\sum_d r^{\omega(d)}/d\le\prod_{p\le Y}(1+r/p)\ll h^r$
for the squarefree products in question. This proves (4).

For gap one the [adjacent obstruction](gap-two-return.md#2-the-adjacent-obstruction)
shows $V_T(n)\ne0$ for **every** $T\ge 3$. The proof applies
to the truncated radicals since the factor two is retained.
Now take $h=\sqrt{2LB}$. We have $\alpha h=h/4$ and
$u\ln u=(1/\sqrt8+o(1))\sqrt{LB}$, proving (1).
For example, if the tolerance is instead $X e^{-L^{1/4}}$,
(4) gives the bound $X\exp(-(1/4-o(1))L^{1/4})$.
Such estimates allow the $X^{1-o(1)}$ family of
[near returns](adjacent-recovery.md).

## 2. The exception at gap two

Take $h=L/B$ in (4) and put $Z=\exp(4L/(5B))$.
Both terms of (4) are $O_A(X/L^A)$ for every fixed $A>0$.
Thus apart from this many exceptions every exact return at
gap two has $V_Z=0$. The largest prime argument in
[the classification](gap-two-return.md#3-classification-at-gap-two)
applies here as well. There is no prime from $[5,Z]$ on any of
the four integers, and $n$ is even with $n=2\bmod3$. The
multipliers formed by removing all primes above three are
$$
            2^a,\quad 3^b,\quad 2^c 3^d,\quad 1
            \quad\text{at } n,n+1,n-2,n-1 .
$$
Discard also cases where any power of two or three dividing
one of the four integers exceeds $L^{10}$. The two first
powers exceeding this cutoff, tested at four offsets, cost
$O(X/L^{10})$ integers by counting multiples.
Each remaining multiplier is $\le L^{20}$ and the cofactor
is greater than one. When all four cofactors are prime the
single-hit classification gives exactly the family in (2).

Suppose some cofactor is composite. Then the smallest prime
$p>3$ among the four positions satisfies
$$
                  Z<p\le \sqrt{3X}.
$$
Say $p\mid n+i$. Relative to $V_Z=0$, the full Euler product
at this offset changes its weighted term by at least $1/(3p)$
in absolute value. Each change has sign opposite to its weight.
The full sum is $O(1/X)$ by exact equality. Thus at some
offset $j$ of opposite weight sign there is a prime $q>Z$
with
$$
                         p<q\ll Bp .                            \tag{6}
$$
Indeed the four integers have $O(L/\ln Z)=O(B)$ factors
above $Z$ and each can change the weighted sum by at most
twice its reciprocal. Also $p$ cannot divide the other offset.

## 3. Counting the two comparable primes

Direct counting in a class modulo $pq$ loses accuracy when
both primes approach $\sqrt X$. Instead fix $q$ and a dyadic
range $P\le p<2P$ meeting (6). Write $n+i=p w$.
We bound the number of pairs of integers $a,w$ in the box
$$
        P\le a<2P,\qquad 1\le w\le R=\lceil 3X/P\rceil,\qquad
                      aw\equiv i-j\pmod q .                    \tag{7}
$$
We require that no prime $5\le l\le z=Z^\epsilon$ divide
$$
                    a w\prod_{k\in I,\ k\ne i}(a w+k-i),
$$
for a small absolute constant $\epsilon>0$. This includes
the pairs of interest with $a=p$. At a sieving prime $l$,
the proportion of excluded pairs of residues is
$$
          g(l)=\frac{2l-1+3(l-1)}{l^2}=\frac5l-\frac4{l^2}.
$$
Indeed the axes account for $2l-1$ pairs and the three nonzero
products are distinct. The fifth dimension of this sieve comes
from separating $a$ and $w$.

For $d$ squarefree supported on the sieving primes and
$d\le Z^{.02}$, fix one pair of residue classes modulo $d$.
The count in (7) in these classes is
$$
 \frac{q-1}{q^2}\frac{PR}{d^2}
  + O\left(q^{.51}\left(1+\frac{P+R}{q}\right)\right).           \tag{8}
$$
To see this, the allowed coordinates before imposing (7)
form arithmetic progressions of lengths $P/d+O(1),R/d+O(1)$
with steps coprime to $q$. Expand their residue counts in
additive characters modulo $q$. After normalization by $1/q$
the zero Fourier coefficients are their lengths divided by
$q$, and the nonzero coefficients have absolute sum $O(\ln q)$
by the geometric sum bound. The product of the constant
coefficients contributes the displayed main term, up to
$O((1+P+R)/q)$. Each remaining complete sum on
$aw=i-j\bmod q$ is $O(q^{1/2+o(1)})$ by the
[Kloosterman sum bound in Shparlinski, equation (1)](https://arxiv.org/pdf/1103.2879#page=3),
since $q$ is prime and $i-j$ is nonzero modulo $q$.
This proves (8).

Use the [upper sieve by a square of divisor sums](odd-valuations.md#11-a-sieve-in-one-progression)
with support $D=Z^{.01}$, local densities $g(l)$ and
$z=Z^\epsilon$. Its mean log divisor
$\sum_{5\le l\le z}g(l)\ln l$ over primes is at most
$\frac12\ln D$ for sufficiently small $\epsilon$. Thus its
main term is at most
$$
      \ll \frac{X}{q}\prod_{5\le l\le z,\ l\ {\rm prime}}(1-g(l))
                   \ll\frac{X}{q(\ln Z)^5}.                     \tag{9}
$$
For the errors the same inversion gives weights of absolute
value at most $1/g(d)\le d$, extending $g$ multiplicatively.
There are at most $D^2$ pairs of weights, each product at most
$D^2$. Their lcm is at most $D^2$, with at most $D^4$ residue
pairs. Hence the error is bounded by $O(D^8)$ times the
error in (8).

For fixed $q$ there are $O(\ln B)$ eligible dyadic $P$, and
$Z<q\ll B\sqrt X$. Summing (9) therefore costs
$O(X(\ln B)^2/(\ln Z)^5)$ by Mertens' estimate.
For errors we have $P\ll q$ and $R\ll BX/q$. Even summing
over all integers $q$ in this range gives total error
$$
 \ll D^8 B\ln B\left((B\sqrt X)^{1.51}+X Z^{-.49}\right)
                   \ll X Z^{-.3}.
$$
Thus all returns with a composite cofactor cost
$O(X L^{-5+o(1)})$. This proves (2) for all returns since
every parameter counted by $F(X)$ supplies one.

## 4. How often the strict drop is automatic

In the prime family, a sufficient condition for the three
levels $3,2,5$ is
$$
            2^{7-j}\mid\varphi(n-j)\quad(j=3,4,5)
$$
by [the prefix calculation](gap-two-return.md#1-two-separate-cancellations).
If this fails for some $j$, at most three distinct odd primes
divide $n-j$. Let $z=X^\delta$ with sufficiently small fixed
$\delta>0$ and take the product $d$ of primes in $[7,z]$
dividing $n-j$. Then $d\le z^3$ and $n\equiv j\bmod d$.

On the remaining primes in $[7,z]$ the prime family already
avoids the four roots $-1,0,1,2$ in coordinate $n$.
Indeed its four prime factors are $\asymp X$ and its
multipliers have no primes above three. It must also avoid
$j$, giving five distinct roots. By the same upper sieve
in an interval of length $O(X/d)$ in the progression parameter
the bound at fixed $d$ is $\ll X/(dL^5)$. To check the
uniformity use divisor support $(X/d)^{.01}$ and decrease
$\delta$ so that the mean log divisor is at most half the
log support. Omission of at most three sieving primes changes
the product by a bounded factor, and the elementary rounding
error is $O((X/d)^{.06})$ as in the linked proof.
Summing $1/d$ over the possible products costs $O(B^3)$.
This gives $O(X B^3/L^5)$ exceptions over all three shifts.

Every remaining parameter gives the strict drop with the stated
three levels and odd pairing at $\gg X/L$ legal depths.
Combining this lower bound with the upper bound by all returns
proves the remaining claims. In particular the existence of
even a single such simultaneous prime tuple at arbitrarily
large scales is still open in this argument. An infinite
sequence of exceptional returns of smaller order also remains
possible.

## 5. Finite check

The [segmented scan](experiments/adjacent/returns/short.cpp)
covers $101\le n\le10^8$ inclusive. These are counts of centers,
each counted once regardless of how many legal depths work.

| Gap and case | All exact | Both entries equal | Strict | Strict with odd pairing | Levels $3,2,5$ |
|---|---:|---:|---:|---:|---:|
| One | 128 | 1 | 16 | 16 | 1 |
| Two, four-prime family | 68 | 0 | 58 | 58 | 49 |
| Two, outside the family | 84 | 3 | 33 | 33 | 4 |

All 91 strict gap-two returns had a legal depth with odd pairing.
The 33 outside the family are one reason to keep that route open.
Equation (2) is a bound on an absolute error, so it does not say
the family must dominate even at large scales without a lower
bound on its count.

The scan checks prefix differences modulo $2^{64}$, aborting
if a valuation could be ambiguous. For a strict drop it searches
$K\ge\max(\lfloor n/3\rfloor+1,M_{-1}+2)$ with $2K+6\le n-g$
for opposite half-totient parities at $n-1-K,n-g-1-K$. This
range ensures legality and visibility across the three depths.
The [saved counts](experiments/adjacent/returns/short.tsv) are
cumulative. The [checker](experiments/adjacent/returns/check.py)
recomputes all counts through $10^5$ using the divisor sum for
$\varphi$, and independently sieves the four forms in $t$ and
checks each of the 68 family hits through $10^8$.

From the repository root run

~~~sh
cd experiments/adjacent/returns
c++ -std=c++17 -O3 -Wall -Wextra short.cpp -o /tmp/erdos249-shortscan
/tmp/erdos249-shortscan | cmp - short.tsv
python3 -B check.py
~~~
