# Many prime dilations of one two-position return

There is a way to keep **both** nonzero increments of a strict
return when changing scale. Multiply the two original indices
and their successors by a prime $p$ coprime to them. Both
increments pick up $p-1$. They now occur $p$ slots apart.
With many primes we get two separate visible drops on each
row. We can then omit a growing block of entries in a comparison
of these rows, by using the different binary weights at which
the copies occur.

The [successive divisions](chen-vertical-local.md#5-omitting-an-entire-block-with-more-rows)
omit $r$ entries using a largest dilation $3^r$. Here the
largest dilation is $O(r\ln r)$, and there are just $r+1$
possible translates per edge. All the individual measurements
use two unit signs. Combining them uses larger integral weights
with exactly one odd weight. Section 5 gives the remaining
nonvanishing problem.

## 1. Parameters and result

Write $L=\ln X$, $B=\ln L$, $a_m=\varphi(m)/2$ for $m\ge3$,
$P_2=0$, $P_m=2P_{m-1}+a_m$, and
$$
 T_m=\sum_{j\ge0}2^{-1-j}a_{m+j},\qquad
 S=\sum_{m\ge1}2^{-m}\varphi(m).
$$
At centers $x>y$ the entering level is
$1+v_2(P_{x-1}-P_{y-1})$. The next level uses $P_x-P_y$.
At depth $K$ we call a level visible if it can be read from
the low $K$ bits. Odd pairing of positions $u>w$ with signs
$+1,-1$ means $a_u-a_w$ is odd.

Let $C$ be a sufficiently large absolute constant from Section 2.
At every sufficiently large integer $X$ choose any integer
$$
  B^{C+2}\le Q\le\sqrt{\log_2 X}/100,\qquad
                   r=\lfloor Q/(10\ln Q)\rfloor .              \tag{1}
$$
There is a bounded list of disjoint pairs $e=(n,v)$,
$2.41X\le v<n\le 2.69X$, and a common list $\mathcal P$ of
$r$ primes $p\equiv3\bmod4$ in $(Q,2Q]$ with these properties.

* For each original pair let $A=a_n-a_v$, $g=n-v$,
  $b=1+v_2(A)$. The two increments are $A,-2A$ with
  $A\ne0$. The three visible levels are $m,b,m+2$ with
  $m\ge (2-o(1))B$ and $b\le .14B$.
  We have $|T_n-T_v-J|\le1/B$ for a nonzero even integer $J$.
* On row $p$ of the same pair, at the two pairs of centers
  $$
       (pn,pv),\qquad (p(n+1),p(v+1))
  $$
  the increments are $(p-1)A,-2(p-1)A$ respectively.
  Each has entering level above $\lfloor .16B\rfloor$,
  dropping to $b+1$ and $b+2$ respectively. These are two
  separate drops. The intervening entries are present in the
  ordinary recurrence, so the original exact recovery is only
  asserted on row one.
* In each row $q\in\mathcal Q=\{1\}\cup\mathcal P$ the same
  two physical positions, at distance $qg$, carry $+1,-1$
  with odd pairing throughout. This includes the measurements
  in Section 4. The positive position on a row can be shared
  by every edge. The depths can differ.
* There are $r+1$ translated comparisons per edge, each reading
  at most $O(\log X)$ consecutive slots per endpoint per row
  except for the omissions. In a single comparison we omit
  $r$ consecutive integers at **each** of two sites in the
  first row, and read **no multiple** of any of those integers.
  The omitted blocks are in the interior of the observed sites.
  At the upper choice in (1) they have length
  $\asymp\sqrt{\ln X}/\ln\ln X$.

The remaining test asks whether
a specified finite sum has distance to an integer exceeding
$2^{-20Q^2}$. A single hit at each of unbounded scales implies
irrationality. Conversely fix any $Q=Q_X$ as in (1) with
$Q_{X+1}/Q_X\to1$. If $S$ is irrational then at unbounded
scales every permitted list for this choice gives a hit.
[Section 5](#5-why-a-hit-suffices-and-what-is-open) gives a
common precision allowing all $Q$ at once. The comparison
count is after constructing the original pairs.

## 2. Two drops on each prime row

We detail the modifications to the
[short signed sum of gaps](chen-gap-walk.md#2-a-family-of-strict-pairs).
Use its multiplier distribution, $s=\lfloor B/8\rfloor$,
extra prime $\ell\in(Y,2Y)$ with $Y=B^a$, $a>10$ a sufficiently
large fixed constant, and the same fixed hierarchy. Use the
slightly narrower interval $[2.41X,2.69X]$ throughout. All
supply and sieve bounds there hold on this fixed proportional
interval. A center $n$ has
$$
      n=c p_0,\qquad n+1=2\ell d_1 z_1z_2z_3w
$$
with all the prime factors except $2,\ell$ larger than
$\exp(\Omega(L/B))$. In particular choose $C>a+5$ so that
no prime in $(Q,2Q]$ divides $n(n+1)$.

Keep all original predecessor tests. In addition, for **every**
prime $p\equiv3\bmod4$ in $(Q,2Q]$ require
$$
       2^h\mid a_{p(n+j)-i}\qquad
       (j=0,1,\quad 1\le i\le h),\qquad h=\lfloor .16B\rfloor. \tag{2}
$$
This costs a negligible proportion of the supply. At fixed
multipliers and auxiliary primes use the
[predecessor comparison](two-unit-return.md#3-keeping-the-entering-prefixes-divisible)
at primes $L^{20}<l\le X^{1/B^4}$ omitting divisors of the
fixed multipliers and auxiliary primes. The tested argument
at $l$ has one root distinct from the two rough roots $n=0,-1$,
since $0<i<p$ and $2p<L^{20}$. The progression length exceeds
$X^{.98}$ by the small exponent choices. Thus the same
inclusion-exclusion with truncation of order $B^2$ has
negligible rounding error even after the union over (2).

In the independent model the two rough tests cost
$B^{O(1)}/L^2$ by Mertens. Conditional on these tests, the
number $Z$ of distinct retained primes dividing our argument
is a sum of independent Bernoulli variables of probabilities
$1/(l-2)$, with mean $B+O(\ln B)$. Each such prime supplies
at least one factor of two in the totient. By applying Markov's
inequality to $.16^Z$, the probability that $Z\le h$ is at most
$$
    \exp\{-(1-.16+.16\ln(.16))B+O(\ln B)\}
                        \le \exp(-.54B)
$$
eventually. The strict margin above $1/2$ in the rate pays
for the $O(B\sqrt L)$ tests and all the polynomial losses in
$B$. Hence the same lower bound for the retained supply holds.

Make the same matches by weight $2a_n+a_{n+1}$ and by the
rounding key. In the deletion of large middle levels use
$k=\lfloor .014B\rfloor$ in place of $\lfloor B\rfloor$.
The [congruence estimate](chen-sums.md#4-matching-lines-with-a-nonnegligible-slope)
costs $O(E_0 2^{-k}L^{o(1)})=o(E_0/B)$ in the notation of
that proof. Its estimate (5) is stated for two values of $k$.
The proof applies here as well since the divisor sum costs
only $O(k+1)$ and the progression is longer than for
$k=\lfloor B\rfloor$. Thus $b\le s+k\le .14B$.
Keep its other deletions including $\ell\ne\ell'$.

For clarity, visibility on all the new rows requires two more
checks. On every retained long line for the weight match at
$k=0$, the centers $n,v$ are distinct integral affine forms of
positive unequal slopes by the nonzero step of the gap. For each $p,j$ apply the
[real separation bound](chen-tail.md) at scale $pX$ to
$p(n+j)-2,p(v+j)-2$. Both arguments belong to
$[2.4pX,2.7pX]$, the coefficients are polynomially bounded,
and the lengths still exceed a fixed power of $pX$.
Thus we can require
$$
       |T_{p(n+j)}-T_{p(v+j)}|>pX\exp(-4 L^{1/5}).
$$
The unsieved length sum is $O(E_0 L^4 B^{O(1)})$ by
[the line count](chen-bounded-sums.md#2-the-two-samples-and-the-majorants).
The saving $\exp(-\Omega(L^{1/5}))$ absorbs this loss and
the number of tests. Now use the
[two-approximant argument](two-unit-return.md#5-pairing-and-visibility)
with entering cutoff $\lfloor .9pX\rfloor$. For each $p,j$
all hidden larger centers lie in a span $O(1+L^{1/5})$, since
the real differences are also $O(pX)$ and the whole center
interval has length at most $.3pX$. By the
[incidence bound](chen-gap-walk.md#2-a-family-of-strict-pairs)
each original site has mass $O(X^{-.2})$ under the uniform
edge law. Injectivity of $n\mapsto p(n+j)$ makes the total
additional deletion negligible.

Thus the same $\gg E_0/B$ edge lower bound and all the majorants
in the [moment and selection argument](chen-gap-walk.md#4-a-moment-bound-for-gaps)
still apply. In particular for an absolute number $l=O(1)$
of disjoint edges there are signs $\sigma_j$ with
$$
   x_0=0,\quad x_j=x_{j-1}+\sigma_j g_j,\quad
   1\le d=x_l\le B^C,\qquad
             X/Y^2\ll g_j\ll X/Y .                             \tag{3}
$$
Increase $C$ once for this bound. The choices in (1) remain
nonempty. Multiplicativity gives the two claimed increments,
and (2) makes both entering prefix differences divisible by
$2^h$. Since $v_2(p-1)=1$ the two drops follow.

For each $q$ choose a prime $u_q\equiv3\bmod4$ in
$[1.46qX,1.48qX]$ with all $a_{u_q-qg_j}$ even, by the
[translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
on the bounded list. Use signs $+1,-1$ at positions $u_q,u_q-qg_j$ at depth
$qn_j-1-u_q$ on edge $j$ and add $q$ for the second increment.
The strict levels are below the depths since the latter are
$\ge .93qX-O(1)$. At these and the following depths $K$ the positions are
in $[K+3,2K+2]$, since $g_j=o(X)$ and
$.93qX-O(1)\le K\le1.23qX+O(q)$.

## 3. Choosing the rows and the weights

Let $D=\lceil\log_2 X\rceil+40Q^2$, $k=\lfloor D/2\rfloor$,
$M_*=\lceil2.8X\rceil$. We can choose $M\in[M_*,M_*+2Q]$
and $r$ of the primes from Section 2 with
$$
          p\nmid M+x_j+t\qquad
          (0\le j\le l,\quad 0\le t\le 2r).                    \tag{4}
$$
For fixed $p$ at most $O_l(r)$ choices of $M$ are excluded,
so on average the proportion lost is $O_l(r/Q)=o(1)$.
The original count is $(1/2+o(1))Q/\ln Q$ by the prime number
theorem in a fixed progression.

We can also require for both orderings $z,z'$ of
$M+x_{j-1},M+x_j$ and every positive integer $f$ that
$$
                           |pz-fz'|>20QD .                    \tag{5}
$$
Indeed $|p-f|\ll Q/Y+1$ for any violation by (3). At fixed
$p-f$ the expression inside the absolute value has slope
$\pm g_j$ in $p$, so by (3) at most one integer $p$ violates
the bound. The loss $O_l(Q/Y+1)$ is $o(Q/\ln Q)$ since
$\ln Q=O(B)$ and $a>10$. This proves existence. For $q=1$
the same separation is automatic for large $X$ by (3).

Set $\lambda_1=1$ and $\lambda_p=p-1$. For the $r+1$ nodes
$2^q$, $q\in\mathcal Q$, form
$$
 t_q=\frac{2^{(r-1)q}}
             {\lambda_q\prod_{j\in\mathcal Q,\ j\ne q}(2^q-2^j)} .
$$
Let $(c_q)$ be the primitive integer vector proportional to
$(t_q)$ with $c_1>0$. It satisfies
$$
 \sum_{q\in\mathcal Q}c_q\lambda_q2^{-qh}=0\quad(0\le h<r),
               \qquad \max|c_q|\le2^{6Q^2}.                   \tag{6}
$$
The equalities are the leading coefficients in Lagrange
interpolation of the polynomials $z^{r-1-h}$ at these nodes.
For the bound, **the differences of exponents can repeat at
most twice in any one denominator** after taking absolute
values. Hence a common denominator is
$$
 K=2^{2Qr}\prod_{a=1}^{2Q}(2^a-1)^2\prod_{p\in\mathcal P}(p-1).
$$
It has $\log_2 K\le4Q^2+o(Q^2)$. Even bounding each numerator
by $2^{2Qr}$ proves (6) for large $Q$. Using all the minors
of the integer matrix separately would give a weaker bound.

There is exactly one odd weight, at the smallest prime.
Indeed the valuation of $t_q$ equals
$$
      (r-1)q-\sum_{j\ne q}\min(j,q)-v_2(\lambda_q).
$$
At $q=1$ it is $-1$ and at the smallest prime it is $-2$.
At successive primes $p<p'$ in the list it increases by
$(p'-p)$ times the number of nodes strictly below $p$.
Thus $2\Vert c_1$ and only the smallest-prime weight is odd.
In particular, even the weighted sum of the different rows'
odd current pairings is odd.

## 4. The finite test

For link $j$ put $z=M+\min(x_{j-1},x_j)$, so the other site
is $z+g_j$. For each $s=0,\ldots,r$ compute
$$
 \widehat G_j(s)=
  \sum_{q\in\mathcal Q}c_q\left(
       \widehat T_{q(z+g_j+s)-k}-\widehat T_{q(z+s)-k}\right),
 \qquad
 \widehat T_n=\sum_{i=0}^{D-1}2^{-1-i}a_{n+i}.                 \tag{7}
$$
Combine the terms **before** evaluation. For either base site
$y=z,z+g_j$ omit every entry at
$$
                    q(y+s+h),\qquad 0\le h<r .
$$
They are inside the windows since $k+2Qr<D$.
By (4) the half-totient there is $\lambda_q a_{y+s+h}$, and
the combined coefficient on this last entry is zero by (6).
There is no other multiple of any omitted base argument inside
these windows. Indeed in a window at the same endpoint, a
possible multiplier must be $q$ since $2Qr+D=o(X)$.
At the opposite endpoint the multiplier would be at most $4Q$
by size and would contradict (5), since the shifts of the two
base arguments are at most $2r$ and $2r< D$.
The omission is for one comparison. Other translates may use
some of the omitted values.

These are observations at the physical positions of Section 2.
The new depth at $q$ equals $q(z+g_j+s)-k-1-u_q$,
between $(1.32-o(1))qX$ and $(1.34+o(1))qX$. Both positions
are in $[K+3,2K+2]$ at this depth $K$. The coefficient pair
within each observation remains $+1,-1$. The integers $c_q$
compare those observations across rows.

Call (7) a hit when
$$
                      \|\widehat G_j(s)\|>2^{-20Q^2},          \tag{8}
$$
with $\|\cdot\|$ distance to an integer. Write $G_j(s)$ for
the true expression using $T$. Each argument is at most $6QX$
eventually. By $a_m\le m/2$ the truncation error in a single
tail is at most $(6QX+D+1)2^{-D-1}$. Consequently
$$
             |\widehat G_j(s)-G_j(s)|<2^{-20Q^2-2}             \tag{9}
$$
by (6) and the choice of $D$.

## 5. Why a hit suffices and what is open

If $S$ is rational with odd denominator part $q_0$, then the
original $T_n-T_v$ is an integer eventually on every link.
Indeed $P_{n-1}+T_n=2^{n-2}(S-3/4)$ puts the difference in
$q_0^{-1}\mathbb Z$ for large $X$, and it is within $1/B$
of an integer. The odd denominator part of $S-3/4$ is also
$q_0$, so $q_0\mid2^{g_j}-1$. In particular all true tail
differences in (7) are integers since their gaps are $qg_j$.
Thus (9) rules out a hit eventually.

For the converse, suppose there are no hits on a chosen list.
Set $\theta=S-3/4$ and
$$
        F(t)=\prod_{p\in\mathcal P}(t-2^p)
                 =\sum_{s=0}^r f_s t^s .
$$
We have $\sum|f_s|\le2^{(2Q+1)r}\le2^{Q^2}$ eventually.
For each link use this polynomial in the forward shift of (7).
Since $T_n\equiv2^{n-2}\theta\bmod1$, row $q$ has multiplier
$2^q$ in $s$. Thus with $J=c_1F(2)\ne0$,
$$
    \sum_{s=0}^r f_s G_j(s)
       \equiv J(2^{g_j}-1)2^{z-k-2}\theta\pmod1 .
$$
The left side is within $2^{1-19Q^2}$ of an integer, by
(8)–(9). Multiply by the signs in (3) and sum. All intermediate
sites cancel because $J$ is the same on every link. Hence
$$
   \|m_X2^{a_X}\theta\|\le 2^{-18Q^2},\quad
   m_X=|J|(2^d-1)\le 2^{8Q^2},\quad a_X=M-k-2,                 \tag{10}
$$
where $m_X$ is positive by (3). The bound uses $d\le B^C$.

Fix any allowed function $Q=Q_X$ whose successive values have
ratio tending to one. For example take the upper endpoint of
(1) rounded down. If at each sufficiently large $X$ any list
fails at this $Q_X$, (10) gives a rational approximant to
$\theta$ with denominator $m_X2^{a_X}$. At consecutive scales
$X,X+1$ we have $|a_{X+1}-a_X|=o(Q_X^2)$ by the ranges of $M$
and $k$. Distinct approximants would be separated by at least
$1/(m_Xm_{X+1}2^{\max(a_X,a_{X+1})})$. Multiplying the sum
of their errors by that denominator gives
$O(2^{(-10+o(1))Q_X^2})=o(1)$. The approximants must therefore
agree eventually, giving a rational limit.

For a version simultaneous in $Q$ write
$H_X=\lfloor\sqrt{\log_2 X}/100\rfloor$. Use
$D=\lceil\log_2 X\rceil+40H_X^2$ in (5) and (7) with the
corresponding $k$, and threshold $2^{-20H_X^2}$ in (8).
Keep $Q$ itself for the primes, $M$ and $r$. The proof of (5)
still works since $QD$ grows at most as a power of $L$.
All upper bounds in (6)–(10) hold with $H_X$ in the exponents.
Now even an arbitrary choice of a failing $Q$ at each scale
gives $|a_{X+1}-a_X|=O(H_X)$, so the same argument works.

In fact if $S$ is irrational there must be arbitrarily large
$X$ such that **every** integer scale in $[X,X+H_X^2]$
gives a hit for every permitted $Q$ and list at this common
precision. Otherwise select one failure per such interval
for every sufficiently large $X$. Between successive selections
the scale changes by at most $H_X^2+O(H_X)$ and $H$ changes
by at most one. Thus the drift of $a$ is at most
$(2.8+o(1))H_X^2$, still within the margin of $10H_X^2$
in the separation argument. Again $\theta$ would be rational.

The simultaneous drops and the omissions are unconditional.
Proving hits at unbounded scales is open.

## 6. Exact checks

Run the [integer checker](experiments/adjacent/returns/prime_lifts.py)
from the repository root.

~~~sh
python3 -B experiments/adjacent/returns/prime_lifts.py
~~~

Take $X=1300425$, $M=3641190$ and primes $19,23,31$. The five
ordered pairs below give signed distance $47$. Their original
tail differences round to nonzero even integers. The integer
weights on rows $1,19,23,31$ in that order are
$$
 (497250,-2025427919057785,26612078074086960,-18300267169579008).
$$
Only the weight at $19$ is odd. The common positive positions
are $1898759,36073811,43668347,58857283$, respectively.

| $n$ | $v$ | signed gap | original levels | best shift $s$ | lower bound on $\|G_j(s)\|$ |
| ---: | ---: | ---: | :---: | ---: | ---: |
| 3298598 | 3280059 | +18539 | 6, 1, 8 | 0 | .371206 |
| 3496444 | 3476366 | +20078 | 3, 1, 5 | 2 | .241388 |
| 3322596 | 3269438 | −53158 | 2, 1, 4 | 2 | .261581 |
| 3248522 | 3186542 | +61980 | 4, 1, 6 | 1 | .331917 |
| 3478859 | 3431467 | −47392 | 2, 1, 4 | 3 | .337790 |

On every prime row the two drops land at levels $2,3$.
For example, on the first edge and row $19$ they are
$4\to2$ and $5\to3$. The checker uses $D=320$ and bounds
the total truncation error by $2^{-200}$ for each comparison.
It skips three entries at each endpoint of each row, and
checks before each remaining query that the index is not a
multiple of any of the six omitted base arguments. This
finite example illustrates the identities with directly
checked errors. Its parameters do not implement the large
$X$ bounds in (1) and (8).

Separately the checker uses all primes $3\bmod4$ in $(Q,2Q]$
for $Q=32,64,\ldots,1024$ doubling each time. It checks
primitivity, valuations, all $r$ cancellations and the first
failure at $h=r$, and verifies that $F$ eliminates exactly
the upper rows. For $Q=1024$ there are $71$ prime rows and
the largest absolute weight takes $182824$ bits.
