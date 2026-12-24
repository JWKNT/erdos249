# A sparse set of steps controls short paths between close tails

Write $S=\sum_{n\ge1}\varphi(n)2^{-n}$, $a_n=\varphi(n)/2$,
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod 2^m$.
For large integer $X$ put
$$
 I=[2.4X,2.7X]\cap\mathbb Z,\qquad L=\ln X,\qquad
 B=\ln L,\qquad T=B^{1/3},\qquad H=\lceil e^T\rceil .
$$

In the [graph of close tails](unit-cycles.md), we can now keep
**all but $O(Xe^{-cT})$ of the consecutive steps** and obtain an
explicit bound on the number of linked indices. The graph below
allows every eligible pair, including overlapping pairs. There is
no need to choose bins in advance.

## 1. The graph and the test

Fix $0<\alpha<b<2\ln 2$ and $A>0$. Take
$$
 E=L^\alpha,\quad k=\lfloor b\log_2 L\rfloor,\quad
 P=\lceil L^A\rceil,\quad M=3H+k+\lceil\log_2(16PE)\rceil,
 \qquad u=\lfloor 3B/4-T^2/3\rfloor .
$$
Call a pair of distinct indices $i,j\in I$ close if
$$
       A_k(i)=A_k(j),\qquad |s_i-s_j|\le E.
$$
Use a left and a right copy of each index in $I$.

* On each side join every close pair.
* For $i-1,i\in I$ join the left copy of $i-1$ to the right
  copy of $i$ if $3^u\mid a_i$.

Call $i$ linked if there is a path of at most $P$ edges between
its copies. There is an absolute $c>0$ such that the following
hold at all sufficiently large scales.

1. At most $O(Xe^{-cT})$ consecutive steps fail the divisibility
   test.
2. Unless there is a close pair $e,f$ giving
   $$
       A_m(e)-A_m(f)\equiv2^{m-1}\pmod{2^m},\qquad
       k<m\le M,\qquad
       \frac{|s_e-s_f|}{2^m}\le L^{\alpha-b},                   \tag{1}
   $$
   at most $O(Xe^{-cT})$ indices are linked.
3. Start instead with all the steps for which $3\mid a_i$.
   Unless (1) holds, deleting the steps with $1\le v_3(a_i)<u$
   leaves only $O(Xe^{-cT})$ linked indices. In particular any
   family of paths of length at most $P$ linking distinct indices
   and sharing no consecutive step has size $O(Xe^{-cT})$.
   Sharing edges within the two sides is allowed.

The bound in part 3 follows by charging a path lost during deletion
to one deleted step. A family using each step at most $D$ times
has the corresponding bound $O((1+D)Xe^{-cT})$.

There are $\gg XE$ close pairs unconditionally. By the
[common divisor estimate](pair-split.md#1-why-a-pair-always-exists)
all but $o(X)$ indices have $A_k(i)=0$. Place their tails,
which lie in $[0,2X]$, in intervals of length $E$ and apply
Cauchy–Schwarz to the counts. The test needs information on
how these pairs connect after including the consecutive steps.

The [two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives odd current pairing at $\gg X/L$ legal depths for each
pair in (1). Since $M<X$ eventually, the two coefficients
$+1,-1$ attain the exact midpoint at the displayed precision.
The precision cap here grows faster than the $O(B)$ cap of
[the earlier test](unit-cycles.md#1-a-bipartite-graph-test).

If $S$ is rational, (1) is impossible eventually, and part 2
holds **without any length limit**. Indeed for the odd part $q$
of the reduced denominator, $q s_i$ is eventually integral and
$q s_i\equiv-q A_k(i)\bmod2^k$. Thus close pairs have equal tails
since $qE<2^k$, and the same congruence with $m$ precludes a split.
On a path assign the real values $2s_i,s_i$ to the left and right
copies. The within-side edges have zero difference and the
consecutive steps have left minus right difference $a_i$. A path
linking $i$ therefore gives $s_i\in3^u\mathbb Z$. The counting
bound below applies regardless of path length. In fact if $q>1$
there can be no such link since $s_i\equiv2^{i-1}S\pmod1$.

It is open whether there are enough links to prove (1) at unbounded
scales. The result gives an obstruction to such links and a
sufficient condition for irrationality.

## 2. A condition on intervals between linked indices

For $j>i$ put
$$
        D_{j-i}(i)=\sum_{t=i+1}^j 2^{j-t}a_t=2^{j-i}s_i-s_j,
         \qquad u_0=\lfloor 3B/4-T^2/2\rfloor .
$$
We use the following counting statement, proved in Sections 3–5.

**Spacing lemma.** Let $\mathcal A\subseteq I$ have the property
that for every $i<j$ in $\mathcal A$ with $j-i\le H$, the minimum
of $v_3(a_t)$ on $i<t\le j$ is either at least $u_0$ or attained
more than once. Then $|\mathcal A|\ll Xe^{-cT}$.

In particular this applies if $3^{u_0}\mid D_{j-i}(i)$ for every
such pair. A unique smaller minimum cannot cancel because the
coefficients are units at three.

Suppose (1) fails. Then $A_M$ is constant across every close
edge by taking the first differing bit. Assign $Z_i=-A_M(i)$
modulo $2^M$. For consecutive steps $2Z_{i-1}-Z_i\equiv a_i$.
Along a path from left $i$ to right $i$ take the signed sum
$z_i$ of the consecutive step values, positive from left to
right. Telescoping with $2Z_i,Z_i$ on the two sides and then
with $2s_i,s_i$ gives
$$
    3^u\mid z_i,\qquad z_i\equiv Z_i\pmod{2^M},\qquad
                          |z_i-s_i|\le2PE .
$$
Indeed a within-side edge costs at most $2E$ in the real sum.
For two linked indices at distance $h=j-i\le H$ the integer
$2^h z_i-z_j-D_h(i)$ vanishes modulo $2^M$ and has magnitude
at most $2PE(2^H+1)<2^M$. It is zero. Hence $3^u\mid D_h(i)$
and the spacing lemma proves part 2. In the rational case the
same conclusion follows from $s_i,s_j\in3^u\mathbb Z$.

### Walks through several levels

Part 2 also holds if the following more general walks are used
to mark indices. Identify the two copies, allowing a walk to
move along a close edge with level change zero or along a
consecutive step with level change $+1$ forward and $-1$
backward. Start at $i$ at level zero and end at $i$ at **any
nonzero level**, using at most $P$ edges, with the difference
between the highest and lowest levels at most $H$. A two-copy
path above gives such a walk of level range one.

As in [the bounded-level argument](unit-cycles.md#5-more-general-walks-with-bounded-changes-in-level),
write $U$ for the largest level and $d$ for the final one.
Use $2^{U-t}Z_j$ at level $t$ and index $j$, and likewise for
$s_j$. Summing initial minus final values along each edge gives
$$
 c_i=2^U-2^{U-d},\qquad 0<|c_i|\le 2^H,\qquad
 3^u\mid z_i,\quad z_i\equiv c_i Z_i\pmod{2^M},\quad
                |c_i s_i-z_i|\le PE2^H,
$$
where $z_i$ is now the sum of the signed consecutive step values
multiplied by $2^{U-\max(t,t')}$ at a step between levels $t,t'$.
We have $v_3(c_i)\le1+\log_3 H$ by factoring $4^j-1$ at powers
of three. For two marked indices $i,j=i+h$ with $1\le h\le H$,
$$
             2^h c_j z_i-c_i z_j-c_i c_j D_h(i)
$$
is zero modulo $2^M$ and bounded in magnitude by
$PE2^{2H}(2^H+1)<2^M$. Thus $D_h(i)=2^h z_i/c_i-z_j/c_j$
has valuation at least $u-1-\log_3 H\ge u_0$ eventually.
The lemma applies again.

## 3. Approximating all valuations in a block

We need a simultaneous estimate on a growing number of shifts.
Choose a sufficiently large fixed integer
$r$ divisible by four, to be specified in Section 5. Set
$$
 J=\lfloor T/\ln r\rfloor,\qquad N=r^J,\qquad
           e^T/r<N\le e^T .
$$
Take $n$ uniform on the integers with $[n+1,n+N]\subseteq I$.
Write
$$
   Z=\exp(B^5),\qquad Y=X^{1/(N B^4)},\qquad
   w_p=v_3(p-1).
$$
There is a coupling of the vector $v_3(a_{n+j})$, $1\le j\le N$,
to independent copies $V_j$ of
$$
           V=\sum_{Z<p\le Y}w_p N_p,\qquad
           N_p\text{ independent Poisson of mean }1/p ,
$$
such that, for an absolute $C_0$ and $D=\lceil C_0 T\rceil$,
$$
    0\le v_3(a_{n+j})-V_j\le D\quad(1\le j\le N)                  \tag{2}
$$
except with probability $O(e^{-10T})$. The constants can be
taken independent of the fixed $r$.

To see this, first keep just the contributions $w_p$ from
$p\mid n+j$ in the indicated prime range. Use the
[hit record comparison](rare-pairs.md#11-comparing-all-the-small-prime-records)
with $N$ shifts. At each prime only one shift can be hit since
$p>Z>N$. In the independent residue model each shift has
probability $1/p$ of being hit at that prime. The expected
number of hits over all primes is at most $2NB$ for large $X$.
Compare exact records by inclusion-exclusion up to total order
$K=\lceil100 NB\rceil$. The error in total variation is at most
a constant times
$$
 2^K(2eNB/K)^K+2^K(K+1)(NY)^K/X=o(e^{-10T}).
$$
Indeed every specified set of at most $K$ compatible hits has
probability differing by $O(1/X)$ by CRT. The sum over sets of
$K$ hits in the independent model is at most $(2NB)^K/K!$.
This bounds the probability of at least $K$ hits and also the
Bonferroni error for shorter exact records, counting each set
at most $2^K$ times over its subsets. The rounding term tends
to zero as indicated since $K\ln Y=O(L/B^3)$ and
$K\ln(2N)=o(L)$. Replacing the hits at each prime by $N$
independent Poisson counts of mean $1/p$ changes the law by
$O(N^2\sum_{p>Z}p^{-2})=O(N^2/Z)$ in total variation. Indeed
their sum has mean $N/p$, and conditional on one hit its position
is uniform. Coupling on common mass gives simultaneous equality
of the retained sums with $V_j$ outside the stated errors.

We check that the discarded contributions are small uniformly
over the block. The [Brun–Titchmarsh estimates](odd-valuations.md#43-a-bound-for-every-length-from-nearby-endpoints)
give
$$
 \sum_{p\le x,\ p\equiv1\bmod 3^a}\frac1p\ll
             \frac{1+\ln\ln x+a}{3^a},\qquad
 \sum_{Y<p\le4X,\ p\equiv1\bmod 3^a}\frac1p\ll
             \frac{1+B-\ln\ln Y}{3^a}\quad(3^a\le\sqrt Y).
$$
For $3^a>\sqrt Y$ the second sum is $O(L/3^a)$ by counting
integers. Fix $0<\theta<\ln3$. Summing in $a$ with weights
$e^{\theta a}$ gives
$$
     \sum_{p\le Z\ \mathrm{or}\ Y<p\le 4X}
            \frac{e^{\theta w_p}-1}p
       \ll_\theta 1+\ln\ln Z+B-\ln\ln Y\ll T .
$$
Here $\ln\ln Z=5\ln B$ and $B-\ln\ln Y=\ln N+4\ln B$.
At each shift the omitted contribution $W$ is the sum of the
discarded $w_p$ over prime divisors, plus $(v_3(n+j)-1)_+$.
Consequently
$$
 \mathbb E e^{\theta W}\ll
 \left(1+\sum_{a\ge1}\frac{e^{\theta a}}{3^a}\right)
 \prod_{p\le Z\ \mathrm{or}\ Y<p\le4X}
       \left(1+\frac{e^{\theta w_p}-1}p\right)\le e^{O(T)} .
$$
Expand into nonnegative terms and use the probability bound
$O(1/m)$ for divisibility by any $m$, noting that $w_3=0$.
Markov's inequality and a union bound over $N\le e^T$ shifts
give (2) by taking $C_0$ sufficiently large.

## 4. The relevant lower tails

For $\sqrt N\le h\le N$ there is an integer $t_h$, nonincreasing
in $h$, such that with $G(x)=\Pr(V\le x)$ we have
$$
   G(t_h)\gg 1/h,\qquad G(t_h+2D)\ll 1/h,\qquad t_h+D<u_0.      \tag{3}
$$
All constants are absolute. We also have
$$
                         \Pr(V<u)\ll e^{-cT}.                    \tag{4}
$$
Since the retained contributions never exceed the actual
valuation, (4) and the coupling at a single shift prove part 1,
with the $O(N)$ possible boundary positions absorbed.

Here are details of the estimates for $V$. Its mean and variance
are
$$
        \mu=3B/4+O(T),\qquad \sigma^2=3B/2+O(T),
        \qquad \sum_{Z<p\le Y} w_p^3/p=O(B).
$$
Indeed for $a\le\lceil2\log_3 B\rceil$, use
[Siegel–Walfisz as in the common divisor proof](prime-collisions.md#1-a-common-divisor-on-a-short-block)
to obtain
$$
  \sum_{Z<p\le Y,\ p\equiv1\bmod 3^a}1/p
       =\frac{\ln\ln Y-\ln\ln Z}{\varphi(3^a)}+O(B^{-6}).
$$
The other levels contribute $O((1+\ln B)^2/B)$ even to the
third moment sum, by the first prime estimate of Section 3.
Use weights $1,2a-1,3a^2-3a+1$ respectively for the three
sums. In particular the primes with $w_p=1$ have reciprocal
sum $B/3+O(T)$.

For any integer $v=3B/4-\beta T^2$, $1/4\le\beta\le3$, put
$K(t)=\ln\mathbb E e^{-tV}=\sum_{Z<p\le Y}(e^{-t w_p}-1)/p$.
Choose $t>0$ so that $-K'(t)=v$. It exists by monotonicity,
and Taylor expansion gives uniformly
$$
   t=\frac{2\beta}{3T}+O(T^{-2}),\qquad
             K(t)+tv=-\beta^2T/3+O(1).
$$
Indeed $-K'(t)=\mu-\sigma^2t+O(Bt^2)$ and
$K(t)=-\mu t+\sigma^2t^2/2+O(Bt^3)$ using the third moment
sum. The exponential Markov bound at $v=u$ gives (4).

Under the tilted law with density $e^{-tV-K(t)}$ the counts
are independent Poissons with means $e^{-t w_p}/p$.
The sum over $w_p=1$ is Poisson of mean $\asymp B$ and
independent of the remaining part, whose variance is $O(B)$.
Thus every point probability is $O(B^{-1/2})$. For each integer
$|j|\le1/t$ the tilted point probability at $v+j$ is also
$\gg B^{-1/2}$. In fact with probability at least $1/2$ the
remaining part is within a fixed multiple of $\sqrt B$ of its
mean. The required Poisson count is then within another fixed
multiple of $\sqrt B$ of its mean, and Stirling's formula
gives both Poisson bounds.

Undoing the tilt and summing a geometric progression gives
$$
 G(v)\asymp\frac{e^{K(t)+tv}}{t\sqrt B},\qquad
 G(v+2D)\ll\frac{e^{K(t)+tv+2Dt}}{t\sqrt B}\ll G(v).
$$
For the lower bound sum only the last $\lfloor1/t\rfloor$
atoms through $v$. Since $Dt=O(1)$ the constants are uniform.
At $v=\lfloor 3B/4-2T^2\rfloor$ the probability is below
$1/N$. At $v=\lfloor3B/4-T^2\rfloor$ it is above $1/\sqrt N$
for all sufficiently large $X$, since $\ln N=T+O_r(1)$.
Take $t_h$ to be the largest integer with $G(t_h)\le1/h$.
It lies between these two cutoffs, and
$G(t_h+2D)\ll G(t_h)$ together with $G(t_h+1)>1/h$ proves (3).

## 5. A nested sequence of intervals

Partition a block of $N=r^J$ consecutive positions successively
into $r$ equal children at each level down to single positions.
A block of length $h=r^j$ with $\lceil J/2\rceil\le j\le J$
is called good if its middle half contains a position where the
model value is at most $t_h$ and **every other** value in the
block exceeds $t_h+2D$. By (2) and (3) a good block has a unique
actual minimum below $u_0$, in its middle half. For any set
satisfying the spacing lemma's hypothesis, all members in this
block must lie strictly before the minimum or all must lie at
or after it. Thus at most $3r/4$ children can contain members.

We show that on average all but an $O(e^{-cT})$ fraction of
positions have $\gg J$ good blocks among their ancestors.
Fix a position and consider its nested blocks $I_j$ of lengths
$r^j$. Write $j_0=\lceil J/2\rceil$,
$U_j=I_j\setminus I_{j-1}$ for $j_0\le j\le J$, and
$U_{j_0-1}=I_{j_0-1}$. The sets $U_j$ are disjoint.

In $U_j$ with $j\ge j_0$ ask for one site in the middle half
of $I_j$ at most $t_{r^j}$ and every other value in $U_j$
above $t_{r^j}+2D$. These events are independent across $j$
and each has probability at least an absolute $p_0>0$.
Indeed there are at least $r^j/4$ possible sites, and (3)
gives the lower bound
$$
              (r^j/4)(c_1/r^j)(1-C_1/r^j)^{r^j}.
$$
The constants $c_1,C_1,p_0$ do not depend on $r$ for large $X$.
By the exponential bound for sums of independent indicators,
except with probability $O(e^{-cJ})$ at least $p_0J/4$ events
occur.

An event at $j$ can fail to make $I_j$ good only because a
site of $I_{j-1}$ has value at most $t_{r^j}+2D$.
For each $i\ge j_0-1$ let $K_i$ count the levels $i<j\le J$
at which a site of $U_i$ has value that small. These $K_i$
are independent since each depends only on $U_i$. Monotonicity
of the thresholds and (3) give
$$
       \Pr(K_i\ge a)\le |U_i| C_1 r^{-i-a}\le C_1 r^{-a}
                            \qquad(a\ge1).
$$
For $i+a>J$ the probability is zero. Hence
$\mathbb E e^{K_i}\le1+O(C_1/r)$. Now fix $r$ divisible by four
and so large that the latter bound is at most $e^{p_0/32}$.
There are at most $J+1$ terms, so exponential Markov gives
$\Pr(\sum K_i>p_0J/8)\ll e^{-cJ}$. No independence between
the two types of events is needed. Outside both exceptions
the position has at least $p_0J/8$ good ancestors.
By summing over positions, the expected fraction of exceptions
is $O(e^{-cJ})=O(e^{-c'T})$.

Finally fix a realization satisfying (2) and any admissible
subset of the block. If it is nonempty, distribute a unit mass
down the tree, dividing it equally among the children containing
members of the subset. A member with at least $p_0J/8$ good
ancestors receives mass at least
$$
                      N^{-1}(4/3)^{p_0J/8}.
$$
There can be at most $N(3/4)^{p_0J/8}$ such members. Adding
the exceptional positions and allowing all positions on failure
of (2) gives an expected bound $O(Ne^{-cT})$ for the maximum
admissible size. This estimate is uniform over all subsets
chosen after seeing the block.

Apply the bound to $\mathcal A$ in a uniformly chosen block of
length $N$ in $I$. Each index except for $O(N)$ boundary
positions belongs to $N$ such blocks, so
$|\mathcal A|\ll Xe^{-cT}+N\ll Xe^{-cT}$. This proves the
spacing lemma and completes the graph test.

The same counting lemma applies to any integer recurrence
$C_i=\lambda_i C_{i-1}-v_i a_i$ with $3\nmid \lambda_i v_i$.
Indices with $3^{u_0}\mid C_i$ obey the hypothesis by iteration.
If the recurrence has $D_0$ arbitrary defective steps, removing
each defect and the $H$ positions before it restores the
hypothesis, for a total bound $O(Xe^{-cT}+H D_0)$.
