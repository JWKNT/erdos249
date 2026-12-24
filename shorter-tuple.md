# A smaller affine ratio and a better error bound on two positions

With $a_i=\varphi(i)/2$ for $i\ge3$ put
$$
 P_i=\sum_{n=3}^i2^{i-n}a_n,\qquad
 s_i=\sum_{v\ge1}2^{-v}a_{i+v}.
$$
A new [integer certificate](experiments/adjacent/short_tuple.py) reduces
the maximum bit length of the multiplier product in the
[54-form argument](experiments/adjacent/tuple.md) from 78,532
to 31,190. Two other changes use signed digits in the entropy
estimate and allow slightly shorter gaps in the matching.

## 1. Consequences

For every sufficiently large integer $X$ choose one of the scales
$$
             Y\in\{\lfloor53X/j\rfloor:1\le j\le53\}.
$$
At the depths $K\in[Y,1.05Y]$ specified below, there are
$\gg\log Y$ distinct levels
$$
            (\log_2 Y)/50\,000\,000<m\le\lceil\log_2Y\rceil.
$$
For each such level there are at least $Y/(\ln Y)^{933}$ pairs
$i,j\in[2.4Y,2.7Y]$ with all the following properties.
$$
 \begin{gathered}
      P_i-P_j\equiv2^{m-1}\pmod{2^m},\qquad
      a_{i-K}\ \text{odd},\quad a_{j-K}\ \text{even},\\
      |s_i-s_j|\le Y^{1/2-1/1\,350\,000},\qquad
      2^{-m}|s_i-s_j|<Y^{1/2-1/1\,320\,000}.
 \end{gathered}                                                 \tag{1}
$$
No position is reused, even across levels at this depth.
The coefficients are $+1,-1$ on $i-K,j-K$. Both positions are
in $[K+3,2K+2]$ and the first is prime $3\bmod4$. The midpoint
is exact since the weighted columns at depth $K$ give $P_i,P_j$
modulo $2^m$. The normalized error bound still grows with $Y$.

Here are the two depth guarantees, allowing different choices of $Y$.

* For fixed $1/15<\gamma<1$, in **every** interval of $H\ge Y^\gamma$
  consecutive depths in the range, at least $\gg_\gamma H$ depths
  work, with the count of levels also depending on $\gamma$.
* For all but $o(Y)$ starting depths $K_0$ in the range, at least
  one depth $K\in[K_0,K_0+3\,000\,000]$ in the range works.

The separation and order conclusions also hold with
$\tau=10^{-9}$. For each pair $g=|i-j|\ge Y^\tau$. Writing
$e=\min(i,j)$, the reduced denominator $Q$ of
$(P_{e+g}-2^gP_e)/(2^g-1)$ satisfies
$$
       Q>2^{(1/2-Y^{-\tau/2})g},\qquad \operatorname{ord}_Q(2)=g .
$$

## 2. The 54 offsets

Use the [new list and verifier](experiments/adjacent/short_tuple.py).
Set $S=2^{296}$, $h_i=iS+x_i$ with the listed offsets, and
$$
        d_i=\operatorname{lcm}_{j\ne i}|h_i-h_j|,
          \qquad d_0\ \text{then multiplied by }\prod_{p\le54}p
$$
where the product is over primes. Direct integer arithmetic checks
$0\le10^5x_i<S$, $x_0=0$, and for all 1,431 pairs $i<j$
$$
  g=h_j-h_i=\gcd(d_i,d_j),\qquad
           (d_i/g)(d_j/g)<2^{31190}.
$$
At each prime through 54 the valuation of $d_0$ is strictly
larger than all the others. These are all the conditions for
[the CRT forms and their admissibility](experiments/adjacent/tuple.md#1-the-tuple).
In particular $F=\operatorname{lcm}_i d_i$ divides the product
of all gaps times the primorial through 54. The relative locations
are unchanged to the accuracy used in that proof. The
[quantitative count](experiments/adjacent/tuple.md#2-quantitative-prime-count)
and [selection of scales](experiments/adjacent/tuple.md#3-the-scales)
therefore apply without changing their constants in the exponents.

For the search we assigned $v_p(h_i)=\lfloor(53-i)/(p-1)\rfloor$
for $1\le i\le53$ at primes through 53, separating units within
each valuation. This puts the largest required prime powers first.
The later steps thus have more room to sieve. At each step we
used a varying initial set of further primes to avoid earlier
residues by the Chinese remainder theorem. For the other primes
above 53 dividing a previous gap, we sieved out all earlier
residues. A final gcd test catches primes too large for the sieve.
The verifier only uses the resulting offsets and does not depend
on how they were found.

## 3. Entropy cost

With the notation of [the graph inequality](affine-entropy.md#1-a-graph-inequality),
the output coefficients are $a=r$, $b=2s+r$, where
$r/s=u\varphi(v)/(v\varphi(u))$ is reduced and
$u=d_i/g,v=d_j/g$. Hence $a,b<3\cdot2^{31190}$.

In the [addition circuit](affine-entropy.md#2-an-addition-circuit)
use balanced radix 1024. At each division take a remainder in
$[-512,511]$. Both coefficients need at most 3,121 digits,
since after 3,120 divisions the remaining magnitude is at most
$3\cdot2^{31190}/1024^{3120}+512/1023<1$.
Precompute positive multiples through 512 of each input, using
one doubling on each side and successive additions. Start at the
highest nonzero digit of either coefficient and reverse the sign
of the whole expression if needed to start with a positive
multiple. This does not change entropy. Add or subtract the
other multiple if needed. For each further digit double ten
times and add or subtract at most two table entries. Each
addition uses distinct wires, since even a zero-valued
accumulator after the doublings is a new wire.

The number of doublings is at most $2+31200$ and the number of
other gates is at most $2\cdot512+2\cdot3121$. Thus the entropy
constant is at most $C=108138$. Since $4(3+3C)=1297668$,
the [application to the three labels](affine-entropy.md#3-applying-the-bounds)
works with
$$
                     \theta=1/2+1/1\,300\,000 .
$$
This holds on every subset of the selected prime hits, as
required before the depth is chosen.

## 4. Substitutions in the two matching proofs

In [counting unmatched labels](disjoint-midpoints.md#2-counting-unmatched-labels)
use
$$
    \alpha=1/1\,350\,000,\qquad \beta=1/50\,000\,000,\qquad
    \tau=10^{-9},\qquad w=\lfloor10^{-10}\lceil\log_2Y\rceil\rfloor .
$$
The incompatible-label bound still applies since
$Y^{\tau/2}\gg\ln Y$. For $t=10^{-10}$ we have
$H_2(t)+t\le t\log_2(2\mathrm e/t)<4\cdot10^{-9}$.
Thus the excess exponent in that proof's count of infrequent
labels is at most
$$
  \alpha+\beta+\tau+4\cdot10^{-9}
     <766\cdot10^{-9}<1/1\,300\,000 .
$$
This gives the same power margin needed to make the exceptional
centers negligible. The [depth and parity count](disjoint-midpoints.md#3-odd-pairing-and-disjointness-across-levels)
is unchanged. The second bound in (1) uses
$\alpha+\beta>1/1\,320\,000$.

For [the translated-depth result](translated-depths.md) use the same
new parameters, including the replacement for $w$ in the number
of selected incidences per endpoint. The numerical shift changes
in [the fixed-prime exclusions](translated-depths.md#3-the-matched-endpoints-and-the-shift).
Use $n=749999$ positive shifts in the desired class modulo four.
The [new shift check](experiments/adjacent/short_window.py) applies
the same upper and lower recursions through 3000. It gives at least
37,288 survivors, and 797 further primes through $2^{21}$ dividing
$F$ cost at most 15,857. We have $F<2^{433000}$ by the product
bound in Section 2. The larger primes therefore cost at most
$\lfloor433000/21\rfloor=20619$, each removing at most one
index. There are at least 812 survivors and $4n<3\,000\,000$.
The balance, Fourier and final counting arguments there require
only a fixed bound on the shift and a positive constant times
$\log Y$ selected levels. This proves the second depth guarantee.

Run both checks from the repository root with
`python3 -B experiments/adjacent/short_window.py`.
