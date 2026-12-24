# Almost all pairs miss an integer at one common depth

The [fixed-distance estimate](chen-fixed-walk.md) supplies an
unrounded family of strict returns. We use its distribution of
gaps. At each translated depth the test simply counts the pairs
whose tail difference is near **any integer**.

## 1. Statement

Write
$$
 B=\ln\ln X,\quad Y=B^{20},\quad N=\lfloor X/Y\rfloor,
 \qquad a_i=\varphi(i)/2,\quad T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}.
$$
At each sufficiently large integer scale there is a list of
$\asymp X^{.05}$ disjoint original pairs $n>v$ satisfying the
[strict return conditions (2)](chen-gap-walk.md#1-result)
except for the rounding assertion. In particular $2a_n+a_{n+1}
=2a_v+a_{v+1}$, $a_n\ne a_v$, and the three levels are
$m,r,m+2$ with $r<m\le .9X$. The gaps $g=n-v$ are
$\ll N$. We specify the list independently of the translated
measurements. Give every pair equal mass, counting repeated gaps
with their multiplicities, and denote the resulting gap law by $\mu$.

Let $s=s_X$ be any positive integers tending to infinity with
$s\le N/100$. Define
$$
 c_s(M)=\mu\{g:\|T_{M+g}-T_M\|\le 2^{-s}\},
 \qquad 2.74X\le M\le 2.80X,
$$
where the norm means distance to an integer. The same original list
works for all $s$. There is an absolute $\eta>0$ with the following
properties.

* If $S=\sum_{i\ge1}\varphi(i)2^{-i}$ is rational, let $q$ be the
  odd part of its reduced denominator and put $r_q=\operatorname{ord}_q2$,
  using $r_1=1$. Then $c_s(M)\gg 1/r_q$ for **every** such $M$
  eventually. In fact this proportion has exactly integral differences.
* If $S$ is irrational, at unbounded $X$ and **every** integer scale
  from $X$ through $1.001X$, with the parameters of that scale, there
  is a single $M$ in $[2.75X,2.80X]$ with
  $$
                       c_s(M)\ll s^{-\eta}.                    \tag{1}
  $$
  Even the same exceptional sublist suffices at every one of the
  preceding $s$ integers if the tolerance there is $2^{-2s}$.
  The runs of scales can work simultaneously for every integer
  precision from any prescribed divergent lower bound through
  $N/100$. The choice of $M$ may depend on the precision.

Thus a vanishing proportion at one depth along an unbounded sequence
of scales is equivalent to irrationality. This does not establish
such a vanishing proportion for the totients.

All pairs can use a common physical lower position $u$, with
$+(u+g),-u$ giving odd current pairing. The depths of the original
strict returns are $v-1-u$. At the new comparison the depth is the
**same** $M-1-u$ for every pair. Only the original depths have
the asserted strict levels. For a finite version, truncate each
tail after $\lceil\log_2 X\rceil+s+8$ terms. The total error of a
difference is $<2^{-s-2}$ by the bound
$(i+D+1)2^{-D-1}$ for the omitted tail after $D$ terms.
The alternatives still hold with the same test tolerances, by
applying the irrational case at $M$ with $s-1$ and truncating the
preceding comparisons with $2s$ in place of $s$.

## 2. A distribution and a sparse sample

We use two properties, with absolute constants $K,C,c>0$.
Convolution is on the integers.
$$
 \operatorname{supp}\mu\subset[1,CN],\qquad
 \sum_h\mu^{*K}(h)^2\le C/N,\qquad
 \mu(j\mathbb Z)\ge c/j\quad(1\le j\le\sqrt B).               \tag{2}
$$
The last bound needs attention. Cutting away a fixed fraction
of close auxiliary primes before imposing congruences could
lose all the pairs at a large fixed period.

Use the [supply of strict edges](chen-fixed-walk.md#4-the-measure-on-gaps)
with no rounding coordinate. Keep every regular eligible edge
after the indicated deletions, except that the separation of its
two extra primes is required to be
$$
             |\ell-\ell'|\ge \delta_2Y/F_*^2,
       \qquad F_*=2^{\lfloor\log_2 B\rfloor}.
$$
Write $E_0$ as there. The number of edges is $\asymp E_0$.
Indeed the lower bound follows by grouping only by $W$ and
the upper bound by the line majorants at zero frequency.
For any integer $1\le j\le\sqrt B$ adjoin the center modulo $j$
to the $W$ key. The Cauchy–Schwarz count gives $\gg E_0/j$
pairs before deletions, since the number of keys increases
by at most $j$. The diagonal is negligible by the same surplus.
The exceptional line, increment, real magnitude and visibility
deletions cost $o(E_0/B)$ even before imposing this congruence.
The close-prime deletion costs $O(E_0/F_*)$ by the estimate
preceding (7) in the linked proof. This proves the last bound
in (2) for the uniform law $\lambda$ on this full collection.

For the moment estimate split $\lambda$ into positive submeasures
$\lambda_F$ at dyadic $1\le F\le F_*$. Use the first such $F$
for which $|\ell-\ell'|\ge\delta_2Y/F^2$. The same close-prime
estimate at $F/2$ gives $\|\lambda_F\|_1\ll F^{-1}$ for $F>1$.
For every band the majorant of
[(7)–(8)](chen-fixed-walk.md#4-the-measure-on-gaps) gives
$$
 \sum_h\lambda_F^{*k_0}(h)^2\ll F^2/N .
$$
Indeed the majorant is normalized by $E_0$, and the proof of
(8) uses only the separation for that band, never a restriction
on rounding. One may take all contributing lines satisfying the
separation. Domination by a constant times the majorant suffices
by nonnegativity before convolution. The support bound follows
from (7). With $k=k_0+2$, Parseval and
$|\widehat{\lambda_F}|\le\|\lambda_F\|_1$ give
$$
   \int_0^1|\widehat{\lambda_F}|^{2k}
         \ll F^{-4} F^2/N.
$$
The $L^{2k}$ norms are summable over dyadic $F$. Hence
$\sum_h\lambda^{*k}(h)^2\ll1/N$.

Draw $D=\lceil X^{.05}\rceil$ independent edges from the full
collection. The site incidence bound $O(X^{-.2})$ in the
supply proof gives disjointness with probability $1-o(1)$.
Chebyshev's inequality and a union bound preserve the lower
bounds for multiples in (2), up to a factor two, with failure
probability $O(\sum_{j\le\sqrt B}j/D)=o(1)$.

For the empirical gap law, take $K=k+80$. The expected sum
of squares of its $K$-fold convolution is $O(1/N)$. Indeed
sample two $K$-term sums independently with replacement from
the $D$ slots. The probability of more than 40 repetitions
among the $2K$ draws is $O_K(D^{-41})$, counting a repetition
each time a previously seen index occurs. Otherwise at most
80 slots of the $2K$ draws have a nonsingleton index. Keep
$k$ singleton draws per side and condition on the indices and
all other gap values. The remaining independent $k$-fold sums
with law $\lambda^{*k}$ have any prescribed difference with
probability $O(1/N)$ by Cauchy–Schwarz. This proves the
expectation bound. Markov's inequality yields a disjoint sample
meeting all three requirements.

Choose $u$ prime $3\bmod4$ in $[1.46X,1.48X]$. For each gap
the proportion of these choices with $a_{u+g}$ odd is
$O(B^{O(1)}/\ln X)$ uniformly, by the
[translated-prime upper sieve](pair-split.md#4-obtaining-the-odd-pairing).
Indeed $g$ is even, since both original centers are odd, and
$u+g$ must be a prime power for its half-totient to be odd.
The exceptional local factor from the nonzero shift
is $O(\prod_{p\mid 2g}(1-1/p)^{-1})\ll B$, and prime powers
of exponent at least two contribute $O(\sqrt X\ln X)$ sites.
By averaging, for some $u$ we can therefore remove $o(D/\sqrt B)$
edges and keep odd pairing on the rest. This preserves (2)
by positivity and renormalization. The original depths are between
$.92X-O(1)$ and $1.24X$, and all the compared depths are between
$1.26X-O(1)$ and $1.34X$. Since both positions are in
$[1.46X,1.48X+o(X)]$ they remain legal. All these choices can be
made before estimating any translated difference.

## 3. Following the successful steps

Set $\theta=S-3/4$ and $x_i=\{2^{i-2}\theta\}$. The identity
$P_{i-1}+T_i=2^{i-2}\theta$ with $P_2=0$ and $P_i=2P_{i-1}+a_i$
gives $\|T_{M+g}-T_M\|=\|x_{M+g}-x_M\|$. For rational $S$
all sufficiently late $x_i$ have period $r_q$, so (2) proves
the rational alternative.

Suppose at scale $X$ every $M$ in $[2.75X,2.80X]$ satisfies
$c_s(M)\ge\rho$. Start at any $i\in[2.75X,2.79X]$ and add $K$
independent gaps with law $\mu$. All intermediate locations
remain in the testing range since $KCN=o(X)$. By conditional
probability, with probability at least $\rho^K$ each step
changes the phase by at most $2^{-s}$ in circle distance.
Consequently
$$
   \sum_{h:\|x_{i+h}-x_i\|\le K2^{-s}}\mu^{*K}(h)\ge\rho^K.
$$
By (2), at least $C^{-1}\rho^{2K}N$ distinct integers
$h\in[1,KCN]$ satisfy this closeness condition.

In any interval of $N$ consecutive starts inside
$[2.75X,2.79X]$ take a maximal subset whose phases are
pairwise farther apart than $2K2^{-s}$. Their sets of close
copies are disjoint and lie in a common interval of length
$(1+KC)N$. Thus this subset has size $O(\rho^{-2K})$.
Its $2K2^{-s}$ neighborhoods cover the phases. Each such
neighborhood meets at most $4K+2$ binary cells of length
$2^{-s}$ on the circle. It follows that at most
$$
                         C_1\rho^{-2K}                         \tag{3}
$$
different words of $s$ consecutive binary digits begin at
these $N$ starts in the orbit, counting the first digit of
$x_i$ as the start and using terminating expansions at dyadics.

## 4. A period and overlapping scales

Take $\eta=1/(2K)$ and $\rho=C_2s^{-\eta}$ with $C_2$ large
enough that (3) is at most $s/4$. For a fixed interval of
$N$ starts, let $p_j$ be the number of distinct length-$j$
words on those same starts, including $p_0=1$. Then
$p_j\le p_{j+1}$, and $p_j=p_{j+1}$ for some $0\le j<s$.
Each observed word of length $j$ determines its next digit.
Among the first $\lfloor s/4\rfloor+1$ starts two such words
coincide. From these two starts onwards the digits agree up
to the last available start on the later copy, by induction.
In particular the middle half of this interval of digits is
periodic with a period $\le s/4$.

For clarity, extend each such middle half to a doubly infinite
periodic string. Two periodic strings of periods $p,p'$ agreeing
on $p+p'$ consecutive digits are identical. On the overlap the
period-$p$ relation holds on at least $p'$ consecutive positions,
so it holds everywhere in the second string by its period $p'$.
Agreement on $p$ positions now suffices. Applying this to sliding
intervals of $N$ starts shows that the digits indexed by
$i\in[2.76X,2.78X]$ all agree with a single periodic string
of period $\le s/4$, since $s\le N/100$.

Call a scale failing if at **any** allowed precision $s$ we have
$c_s(M)\ge\rho$ throughout the range. Use one such precision
for the periodicity conclusion above. If there are no arbitrarily late runs of successes
as in Section 1, consecutive sufficiently large failing scales
$X<X'$ obey $X'\le1.001(X+1)$. The two last intervals of digits then
overlap in $\gg X$ positions, longer than the sum of the two
periods since $N=o(X)$. Their periodic strings coincide.
Hence one fixed periodic string gives all sufficiently late
digits, proving rationality. This proves (1) by contraposition.

Finally, if a gap gives distance $\le 2^{-2s}$ at any $M-j$
with $0\le j\le s$, doubling $j$ times gives distance
$\le 2^{-s}$ at $M$. This proves the simultaneous exception
bound, without an extra union over $j$.

## 5. A faster decay bound at low precision

There is a second choice of list for which (1) improves to
$$
                 c_s(M)\ll\frac{(\ln(2s))^{C_3}}s
                   \qquad (s\le B).                            \tag{4}
$$
Here $Y=B^a$ with a sufficiently large fixed $a$ and again
$N=\lfloor X/Y\rfloor$. The rational lower bound for this list
is $\gg r_q^{-3}$, still independent of the scale. As before
$s$ can go to infinity arbitrarily slowly. The list can be
chosen before $s$ or any translated measurements are specified.

### Selection

In Section 2 replace the probability law $\lambda$ by
$$
            \lambda'=\frac{\sum_F F^{-2}\lambda_F}
                            {\sum_F F^{-2}\|\lambda_F\|_1}.
$$
The denominator is bounded above and below by positive
constants by the tail bound $\sum_{F>R}\|\lambda_F\|_1\ll1/R$.
For $j\le\sqrt B$, taking $R=C_4j$ with $C_4$ large enough
leaves mass $\gg1/j$ at multiples of $j$ in the original
bands up to $R$. Hence $\lambda'(j\mathbb Z)\gg j^{-3}$.
The support and convolution estimates persist by domination.
In the sampling proof the Chebyshev cost is now
$O(\sum_{j\le\sqrt B}j^3/D)=o(1)$. The odd pairing deletion
removes $O(DB^{O(1)}/\ln X)=o(D/B^{3/2})$ slots.

In addition require the empirical law $\mu_0$ **before**
the odd pairing deletion to satisfy
$$
              \|\widehat\mu_0-\widehat{\lambda'}\|_\infty
                                  \le X^{-.01}.                \tag{5}
$$
This holds with probability $1-o(1)$. On a grid of mesh
$X^{-3}$ the failure probability at half this tolerance
is $O(X^3\exp(-cDX^{-.02}))$ by the exponential bound for
independent bounded summands applied to real and imaginary
parts. Indeed for centered $|Z|\le2$ one has
$\mathbb E e^{tZ}\le\exp(Ct^2)$ for $|t|\le1$ by Taylor's
formula, giving the bound by multiplication and Markov's
inequality. Both transforms have derivative $O(X)$, proving
(5) between grid points. The final law $\mu$ is at most
$2\mu_0$ pointwise.

### Counting transitions between two sets

For finite sets of indices $A,A'$ with $|A|,|A'|\ll N$,
the selected list satisfies, for a fixed sufficiently large
$P$ and all $2\le s\le B$,
$$
 \sum_{i\in A}\mu\{g:i+g\in A'\}
 \ll_P \frac{(\ln(2s))^{C_5}}N |A||A'|
                        + s^{-P}\sqrt{|A||A'|}.               \tag{6}
$$
Choose $P$ once, then $a$ sufficiently large depending
on $P$. To see this, (5) and Parseval allow $\lambda'$ on
the left at a cost $O(X^{-.01}\sqrt{|A||A'|})$ and a factor
of two. Use the [sieve projection](chen-linear-walk.md#4-measuring-short-intervals-in-a-residue-class)
with $Q=\lceil(C_1s)^{K_1}\rceil$ and $K_1$ sufficiently
large compared with $P$. Take $a>10K_1+20$.

The lines failing (2) of that proof have total actual mass
$O(Q^{-.2}+L^{-1/2}+X^{-c})$ for $L=\ln X$ and some fixed
$c>0$, by its deletion estimate. Their contribution fits
the second term of (6) since a fixed shift contributes at
most $\sqrt{|A||A'|}$. On each remaining band $F$ the
natural scale in the projection is $N_F\asymp N/F^2$,
also for $F=1$ by the fixed cutoff $\delta_2$. The full
submeasure $\lambda_F$ on these lines is dominated by a
constant times the sieve measure normalized by $E_0$.
Use [(14) of the projection proof](chen-linear-walk.md#5-paying-for-the-rounding-just-once)
for this latter measure. Its first kernel has coefficients
$O((\ln(2Q))^{C_5}/N_F)$, so the contribution is bounded
by that times $|A||A'|$. Its second kernel has supremum
$O((\ln(2Q))^4 Q^{-1/128})$, to be multiplied by at most
$\sqrt{|A||A'|}$ by Parseval and Cauchy–Schwarz. Neither
bound requires the band to contain a specified number of
edges. Sum with weights $F^{-2}$ for $F\le s^P$, losing
$O_P(\ln(2s))$ in the first term, absorbed by increasing
$C_5$. Larger bands have total weighted mass $O(s^{-2P})$.
This proves (6).

### One further step

Suppose $c_s(M)\ge\rho$ throughout the range, with
$\rho\ge1/s$. For each starting $i$ use the set $A$ of
close copies $i+h$ found in Section 3. Thus
$|A|\gg\rho^{2K}N$ and the phases there are within
$K2^{-s}$ of $x_i$. Let $A'$ contain all indices from
$i$ to $i+(K+1)CN$ within $(K+1)2^{-s}$ of that same
phase. Every successful step starting in $A$ lands in $A'$,
and all starts are still in the testing range. Dividing (6)
by $|A|$ gives
$$
       \rho\ll_P (\ln(2s))^{C_5}|A'|/N+s^{-P}\rho^{-K}.
$$
Choose $P>K+2$ with $K$ from Section 2, independent of $a$.
The last term is $o(\rho)$, so each phase obtains
$\gg\rho N/(\ln(2s))^{C_5}$ copies in this slightly
larger neighborhood. Repeat the disjoint-neighborhood
argument with $K+1$ in place of $K$. The bound in (3)
becomes $O((\ln(2s))^{C_5}/\rho)$. Taking
$\rho=C_6(\ln(2s))^{C_5}/s$ with $C_6$ sufficiently large
proves (4) by Section 4.

## 6. A finite check at one common depth

Take $X=2^{23}$. In the wide $R=5$ sample of
[the frequency experiment](chen-frequency.md), take consecutive
gaps four apart after sorting. This gives 19 walks, or 38
disjoint edges. Each edge has a strict drop from above five
to at most five and recovers two levels above its start.
The original difference rounds to a nonzero even integer
with error at most $1/8$.

All 38 edges can use the lower physical position $12250463$,
with the other position obtained by adding the gap. At
$M=11X/4=23068672$ the common depth is $10818208$.
The [integer check](experiments/adjacent/returns/one_depth.py)
gives the following counts at that depth.

| Tolerance | $1/4$ | $1/8$ | $1/16$ | $1/32$ | $1/64$ |
|---|---:|---:|---:|---:|---:|
| Differences within tolerance of an integer | 14 | 9 | 3 | 1 | 0 |

The smallest distance lies between $0.020527165$ and
$0.020527166$. This illustrates the test with a finite
choice of edges. No asymptotic sampling estimate is assumed
for these 38 examples. Run from the repository root with
`python3 -B experiments/adjacent/returns/one_depth.py`.

### The full sample at the same depth

Keep that same $u$ and $M$. Of all 3,444 wide pairs, 2,947
have even $a_{u+g}$, so the same odd pairing works. This
larger count uses no selection by the distance between gaps.

| Tolerance | $2^{-4}$ | $2^{-6}$ | $2^{-8}$ | $2^{-10}$ | $2^{-12}$ | $2^{-14}$ | $2^{-16}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Differences within tolerance of an integer | 381 | 93 | 28 | 8 | 4 | 3 | 1 |

A separate search within this sample for the closest **odd**
rounding with even translated prefix difference gives
$$
 \begin{gathered}
    n=21610086,\qquad v=20794538,\qquad g=815548,\\
    (m,r,m+2)=(6,2,8),\qquad |T_n-T_v-65880|<1/20,\\
    |T_{M+g}-T_M+775691|<1/32808 .
 \end{gathered}
$$
Indeed $a_{M+g-1}=11830448$ and $a_{M-1}=7689556$ are
both even. The two physical positions are $+13066011,-12250463$.
The depth changes from $8544074$ to $10818208$ and the signs
stay fixed. The Python check above also verifies this edge
using 112 terms per tail. A sequence of such odd roundings
with even prefix difference and vanishing errors at unbounded
scales would itself suffice for irrationality. Under rationality,
multiplication by the fixed odd denominator part makes the
late tail differences integers of the same parity as the
prefix differences, excluding these roundings eventually.

To reproduce the full count, build
[the frequency search](experiments/adjacent/returns/frequency.cpp)
with C++17 and assertions enabled, then run the executable with
`--one-depth`. It checks the classification margins in units of
$2^{-32}$. The odd rounding above is the best in that search,
chosen after inspecting the translated differences.
