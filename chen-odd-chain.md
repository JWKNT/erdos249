# Joining strict returns with odd pairing on every link

A signed sum of gaps can leave a small distance between indices.
There is a further issue if the **physical positions themselves**
are to cancel. Along a chain of positions every other half-totient
must be odd. The odd sites have density tending to zero. We
construct such a chain, with a prime at each required odd site,
by using positivity of the complete collection of equal-key pairs.

## 1. Result

Use $L=\ln X$, $B=\ln L$, $a_i=\varphi(i)/2$,
$P_2=0,\ P_i=2P_{i-1}+a_i$ for $i\ge3$,
$T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}$ and $W_i=2a_i+a_{i+1}$.
There are absolute constants $k,C,C_0,a$ with the following
property. Take $X$ sufficiently large, $1\le F\le B$ integral,
$Y=B^a$ and $N=X/Y$. Give any finite set $\mathcal D$ of integers
with
$$
             \operatorname{diam}\mathcal D\le N,\qquad
                       |\mathcal D|\ge C(2F)^C .
$$
Some nonzero $d\in\mathcal D-\mathcal D$ has a representation by
distinct physical positions
$$
  u_0,u_1,\ldots,u_{2k+1}\in[1.46X,1.48X],\qquad u_{2k+1}-u_0=d .
$$

* For even $j$, $u_j$ is a prime $3\bmod4$. For odd $j$,
  $a_{u_j}$ is even. Thus each link $[u_{j+1}]-[u_j]$
  has odd pairing. Their sum is just $[u_{2k+1}]-[u_0]$,
  also with odd pairing.
* Every link has a depth of its own giving a strict return.
  More precisely, the positions in increasing order are
  $v-1-K,n-1-K$ for a pair $2.4X\le v<n\le2.7X$ with
  the [strict levels and rounding](chen-gap-walk.md#1-result)
  $$
   \begin{gathered}
    W_n=W_v,\quad A=a_n-a_v\ne0,\quad
    r=1+v_2(A)\le R_0-B/3,\quad
    R_0<m=1+v_2(P_{n-1}-P_{v-1})\le .9X,\\
    R_0=\lfloor2B-B^{4/5}\rfloor,\qquad
    X/(4L)<|T_n-T_v|\le2X,\quad
    |T_n-T_v-J|\le1/F,\quad J\in2\mathbb Z\setminus\{0\}.
   \end{gathered}                                                \tag{1}
  $$
  The same two unit signs give visible levels $m,r,m+2$.
  All the centers of these links are distinct and
  $X/B^{C_0}\le n-v\ll N$. One can avoid any prescribed
  $O(1)$ original centers.
* At **every common depth** $K\in[.92X,1.24X]$ the
  intermediate physical positions cancel exactly. For instance
  $$
   \sum_{j=0}^{2k}(T_{u_{j+1}+K+1}-T_{u_j+K+1})
                 =T_{u_{2k+1}+K+1}-T_{u_0+K+1}.
  $$
  All positions remain legal. The original strict levels
  on each link are asserted at its own depth.

For $\mathcal D$ an initial interval and $F=B$ this gives
$0<|d|\le B^{O(1)}$ with odd pairing on the links and on
the surviving endpoints. At fixed $F$, every sufficiently
large scale admits a nonzero distance bounded in terms of
$F$ alone. The arbitrary set version will also let us put
a strict return on the surviving endpoints.

## 2. Two distributions of signed gaps

Take the two measures of the [residue estimate](chen-gap-residues.md).
Normalize the full measure $\lambda$ to mass one and denote it
by $\nu$. Retain the diagonal in $\nu$. Use the uniform
strict measure $\mu$ after the close-prime deletion, choosing
both orientations equally. A draw from either law includes
its two centers as well as the signed step. Both laws are
symmetric, supported on $[-C_1N,C_1N]$. Indeed the uniform
approximation to $2W_n/n$ in
[the slope calculation](chen-gap-walk.md#3-the-step-of-the-gap)
gives the upper bound even when $\ell=\ell'$.
All gaps are multiples of 12 since each center is $1\bmod4$
and $1\bmod3$ as in [the interval coverage](chen-coverage.md#2-the-sampling-input-with-a-flexible-extra-prime).

Here are the estimates we use.

1. For a fixed integer $h$, the largest atom of $\mu^{*j}$,
   $j\ge2h$, is $\ll F^{2h+2}/N$. This is Fourier inversion
   using [the moment (8)](chen-fixed-walk.md#4-the-measure-on-gaps)
   and domination of the strict probability by $O(F)$ times
   the majorant in that proof. Symmetrizing preserves the
   bound on the even moment since it takes the real part.
2. Any nonzero atom of either law is $O(X^{-c})$ for some
   fixed $c>0$, by (1) of the residue estimate with modulus
   $\lfloor X^\rho\rfloor$. The diagonal mass of $\nu$ is
   $o(L^{-A})$ for every fixed $A$. For either law the chance
   of using a specified center is $O(X^{-.2})$. Indeed
   one may use the [site degree estimate](chen-gap-walk.md#2-a-family-of-strict-pairs)
   before tail tests, or prune the centers before collecting
   the keys as in Section 2 of the coverage argument. We
   take this last option. The remaining supply still has
   $\gg M_0$ centers and the original lower count, decreasing
   the close-prime cutoff constant if necessary.
3. Given any fixed $A_1>0$, we can take $a$ and $C_0$
   sufficiently large that the probability under $\nu$ of a
   nonzero step failing (1) or having magnitude below
   $X/B^{C_0}$ is $O(B^{-A_1})$. Indeed the deletions before
   extra-prime separation in
   [the original supply](chen-gap-walk.md#2-a-family-of-strict-pairs)
   cost $O(E_0 L^{-c'})$ for some $c'>0$, by the stated
   power, real-size, increment and visibility estimates.
   Before normalization the count is $\gg E_0/F$.
   The [nearby-prime estimate](chen-fixed-walk.md#4-the-measure-on-gaps)
   for $|\ell-\ell'|<Y/B^J$ costs $O(E_0 B^{-J/2})$
   by exactly the same Brun–Titchmarsh and Cauchy–Schwarz
   argument, taking $a>2J+20$. Take $J>2A_1+4$. Outside
   this range the gap is $\gg N/B^J$ by the slope calculation.
   We can take $C_0>a+J+1$. The moment order $h$ does not
   depend on these fixed powers of $B$.

Set $k=2h+3$. In the following estimates constants may depend
on this absolute choice. We choose $A_1$ after $k$.

## 3. Positive matrices count the chains

Take an interval of length $N$ inside $[1.465X,1.475X]$
containing a set $\mathcal P$ of $\gg N/L$ primes
$3\bmod4$. This follows just by partitioning and the
prime number theorem in the fixed progression. Use all such
primes in that interval. Let $\tau$ be the distribution
of the difference of two independent uniform elements of
$\mathcal D$. On rows and columns indexed by $\mathcal P$
use the symmetric matrices
$$
       A(p,q)=(\mu*\mu)(q-p),\qquad
       H(p,q)=(\nu*\tau)(q-p).
$$
Write $\mathbf1$ for the vector of ones. In positive
semidefinite order,
$$
                A\succeq \frac{c_2}N\mathbf1\mathbf1^t,
       \qquad   H\succeq \frac{c_2}N\mathbf1\mathbf1^t.         \tag{2}
$$
Indeed for a probability $f$ on a set of diameter $O(N)$
the difference law of two draws gives the Gram matrix
of the vectors $f(\cdot-p)$ for $p\in\mathcal P$. Their
supports together lie in $O(N)$ consecutive integers.
Cauchy–Schwarz against ones on that interval gives (2).
Use $f=\mu$ for $A$. For $H$ condition on the common
key $(W_n,\lfloor4F\{T_n/2\}\rfloor)$. By including the
diagonal and both orientations we have two independent
uniform centers within this key. Their range has diameter
$O(N)$. Add an independent uniform element of $\mathcal D$
to each center and use its resulting law for $f$.
Averaging the matrix inequalities gives (2).

By nonnegativity of the trace of a product of two positive
semidefinite matrices, followed by Jensen's inequality on
the eigenvalues of $A$,
$$
 \operatorname{tr}(A^kH)
  \ge \frac{c_2}N\mathbf1^t A^k\mathbf1
  \ge \frac{c_2|\mathcal P|}N
       \left(\frac{\mathbf1^t A\mathbf1}{|\mathcal P|}\right)^k
  \gg L^{-k-1}.                                                \tag{3}
$$

Draw $g_1,\ldots,g_{2k}$ independently from $\mu$ and
$g_{2k+1}$ independently from $\nu$. Put $s_0=0$ and
$s_j=g_1+\cdots+g_j$. For any $d$ write
$$
  U(d)=\mathbb E\left[
    \mathbf1_{s_{2k+1}=d}
    \sum_{p\in\mathcal P}
         \prod_{i=1}^k\mathbf1_{p+s_{2i}\in\mathcal P}
                 \right].
$$
Expanding the trace gives $\sum_d\tau(d)U(d)$ exactly, by
symmetry of $\tau$. The even-indexed vertices are already
primes. The last edge drawn from $\nu$ allows the end
$p+d$ to be different from the beginning $p$.

## 4. Removing coincidences

All the following costs are uniform in $|d|\le N$.
It suffices here to bound the count of $p$ by $O(N)$.
Write $R=F^{2h+2}$.

* A diagonal last step contributes $O(R\nu(0))=o(L^{-k-1})$,
  by the atom bound on the first $2k$ steps.
* Two of $s_0,\ldots,s_{2k}$ agreeing forces a nonempty
  consecutive segment of the first $2k$ steps to sum to zero.
  If its length is $\le k$, its probability is $O(X^{-c})$
  by fixing all but one step. The complement has at least
  $k$ independent $\mu$ steps, so the additional prescribed
  sum costs $O(R/N)$. For length $>k$ reverse the roles.
  A complement containing only the last step still has the
  required power saving off the diagonal. The same reasoning
  removes $s_j=d$ for $0<j\le2k$ by splitting at $j$,
  using the prescribed sums $d$ and zero. For $d=0$ we
  allow just the obligatory coincidence $s_0=s_{2k+1}$.
* When any two drawn edges share an original center, first
  condition on the two draws in question. The probability
  of sharing is $O(X^{-.2})$ by the site bound. There are
  still at least $2h$ independent $\mu$ draws for the sum
  constraint. The same estimate applies to any fixed number
  of forbidden centers.

These removals together cost $o(L^{-k-1})$.

## 5. Prime counts on the surviving paths

For fixed distinct even-indexed partial sums the
[upper sieve on affine forms](chen-collision.md#2-the-one-dimensional-sieve)
bounds the count of $p$ by
$$
 \ll \frac N{L^{k+1}}
            \prod_{0\le i<j\le k} S_{C_3}(s_{2j}-s_{2i}),
 \qquad S_A(n)=\prod_{p\mid n,\,p>8}(1+A/p)\quad(n\ne0).        \tag{4}
$$
Here the forms are $p+s_{2i}$ in the variable $p$.
Sieve outside primes up to $2(k+2)$ and divisors of the
differences. The band proof there applies verbatim with a
fixed number of forms and a fixed small power cutoff since
$N=X^{1-o(1)}$. Keeping the omitted prime factors explicitly
gives (4). By Mertens and the size bound $O(X)$ each factor
is $B^{O_k(1)}$ pointwise, splitting the primes at $L$.

The probability of the sum condition on a nonzero bad last
step of Section 2 is $\ll B^{-A_1}R/N$. Thus by (4) such
steps cost $o(L^{-k-1})$ for $A_1$ sufficiently large.
For $d\ne0$ require in addition that every odd-indexed
position $p+s_j$ has even half-totient. All these positions
are $3\bmod4$ since every step is divisible by four. The
only possible failures are primes and higher prime powers,
by the totient formula. For a prime use the extra form
$p+s_j$, now distinct by Section 4. Its cost is at most
$NB^{O_k(1)}L^{-k-2}$ by the same sieve. For higher powers
the count is $O(\sqrt X L)$ for each shift. Multiplying by
the sum bound $O(R/N)$ makes both costs $o(L^{-k-1})$.

### The zero displacement

For $d=0$ we need the sharper bound
$$
                       U(0)\ll RF L^{-k-1}.                   \tag{5}
$$
It is essential here that no factor growing with $B$ remain
when $F$ is fixed. Consider independent steps restricted to
the sum zero and to noncoincidences as in Section 4. Give
their joint measure the additional factor $N/R$, so its
mass is $O(1)$. For any one factor of (4) its moment of
any fixed positive order against this measure is $O(F)$.

Indeed write $s_{2j}-s_{2i}$ as the corresponding segment
sum, or as the negative of its complement using the sum
condition. Use the one containing fewer $\mu$ steps, so
that at least $k\ge2h$ independent $\mu$ steps remain
outside it. If the segment covers all the first $2k$
steps, the shorter expression is just the negative of the
last step. In every case the chosen expression contains
at least one draw. Condition on its draws. The probability
of the sum condition on the others is $O(R/N)$. We can now
drop the other restrictions except that the chosen expression
is nonzero. Apply the
[translated singular factor moment](chen-gap-residues.md#2-singular-factors)
to one draw in that expression, fixing the others. This
proves the moment assertion. Hölder bounds the integral
of the entire product in (4) by $O(F)$ as well. Restoring
$R/N$ and including the negligible coincidences gives (5).

Finally $\tau(0)=1/|\mathcal D|$. By (5) this contribution
is smaller than half the lower bound in (3) for a sufficiently
large absolute $C$ in Section 1. The remaining costs are
$o(L^{-k-1})$ uniformly before averaging over nonzero $d$.
This proves existence with $u_j=p+s_j$. All $u_j$ stay in
the stated interval since $k$ is fixed and $N=o(X)$.
For each edge place the larger center $n$ over the larger
position at depth $K=n-1-\max(u_j,u_{j+1})$. The smaller
center then lies over the smaller position. We have
$.92X-O(1)\le K\le1.24X$, so $m+2$ is visible and both
positions are legal through $K+2$. This proves Section 1.

The estimate (5) in fact holds for every $d$ under
consideration. In the proof use $d$ minus the complementary
sum in place of its negative, and use uniformity of the
singular factor moment in the shift. Consequently successful
nonzero displacements have total $\tau$-mass $\gg 1/(RF)$.
Each atom of $\tau$ is at most $1/|\mathcal D|$, so there
are $\gg|\mathcal D|/(RF)$ distinct choices of $d$.

## 6. Closing the chain with a further strict return

Take $F=\lfloor B\rfloor$. There is a choice for which the
surviving endpoints **themselves** have a strict return at a
common depth $K_0$ earlier than any of the link depths. We
can therefore close the chain with one more edge. Every edge
of the cycle has unit signs, odd pairing, a visible strict drop
and exact recovery at its own depth, and a tail within $1/F$
of a nonzero even integer. The proof allows all original
centers to be distinct. The earlier edge has its own bounds
in place of (1).

Here are the details. Take $X'=\lfloor.9X\rfloor$ and
$b=\lceil2.30X\rceil$. Use the
[short interval construction](chen-interval.md#1-statement)
at scale $X'$ on $[b,b+H]$ with its prescribed length
$H=X'\exp(-c_*\ln X'/\ln\ln X')+O(1)=o(N)$.
For definiteness use $\sigma=1$, $\gamma=\alpha=\beta=1/5$
and $u=w=1/10$ in that construction. We can obtain
a group $\mathcal D$ of $\lceil B^{C+2}\rceil$ centers in it
such that **every pair** has the conclusions there.

Indeed use exactly [the key and counts](chen-interval.md#5-matching-and-visibility)
in that proof before the disjoint matching. The diagonal
fraction of same-key ordered pairs is $\exp(-\Omega(B^2/\ln B))$
by the surplus. The proportion of bad off-diagonal pairs
is $\exp(-\Omega(B))$ by the displayed two-deletion estimate
there and the strict parameter margins. On any subset
containing at least half the centers, choose a key with
probability proportional to its squared size in the subset.
Draw the specified number of independent uniform centers from
this key. Any two draws are a uniform same-key pair, so
the union bound gives a group with no repetition or bad pair.
Remove it and repeat, obtaining $X^{1-o(1)}$ disjoint groups.
For visibility discard a whole group if it has an invisible
pair at the cutoff in that proof. Choosing one such pair
per discarded group gives disjoint pairs, so the very same
two-approximant deletion costs only $X^{o(1)}$ groups.

In particular all pairwise gaps are $o(N)$, the entering
levels are $o(X)$ and exceed $c_4 B^2/\ln B$, the middle
levels are lower by $\gg B$, and the tails round within
$2^{-(\ln\ln X')/5}$ of nonzero even integers. Use this
$\mathcal D$ in Section 1. Match the resulting signed distance
$d$ to a difference in the group and orient the closing edge
from $u_{2k+1}$ to $u_0$. Putting the group's two selected
centers over these endpoints gives a common depth
$$
                .82X-O(1)\le K_0\le .84X+o(X).
$$
The positions are legal since twice the lower bound exceeds
$1.48X$ by a fixed proportion. At this depth the whole sum
along the chain, after cancellation, has exactly the three
levels of the selected pair. Its two centers are below every
center used to build the path.

## 7. An integer calculated around the cycle

For each oriented edge $i$, including edge zero, write
$K_i$ for its strict depth. Write $U_i(t)$ for its oriented
tail difference and $V_i(t)$ for its oriented prefix difference
at depth $t$ using the same physical positions. Thus for
an edge from $x$ to $y$,
$$
 U_i(t)=T_{y+t+1}-T_{x+t+1},\quad
 V_i(t)=P_{y+t}-P_{x+t},\quad
 b_i(t)=a_{y+t+1}-a_{x+t+1}.
$$
Use the original rounded integers $J_i$ with these orientations.
Let $K_*=\max_i K_i$ and compute the integer
$$
 D=\sum_i\left(2^{K_*-K_i}J_i-
           \sum_{t=K_i}^{K_*-1}2^{K_*-1-t}b_i(t)\right).       \tag{6}
$$
It uses only the original roundings and the intervening
half-totients. Put $\epsilon_i=U_i(K_i)-J_i$. Since
$U_i(t+1)=2U_i(t)-b_i(t)$ and $V_i(t+1)=2V_i(t)+b_i(t)$,
both signed sums vanish around the cycle at common depth
$K_*$. Thus
$$
 D=-\sum_i2^{K_*-K_i}\epsilon_i
   =\sum_i2^{K_*-K_i}(V_i(K_i)+J_i).                           \tag{7}
$$

**Test.** If the series is irrational, then at unbounded $X$
and every integer scale in $[X,1.01X]$, every cycle just
constructed has $D\ne0$. Conversely a single such cycle
with $D\ne0$ at each of unbounded scales forces irrationality.

For rational $S$ of odd denominator part $q$, all late
$U_i(K_i)$ belong to $q^{-1}\mathbb Z$. Since $F\to\infty$,
eventually $\epsilon_i=0$ for every edge, proving the converse.
Suppose instead $D=0$. The earlier depth is separated from
all others by at least $.07X$ for large $X$. By (7),
$$
            |\epsilon_0|\le(2k+1)2^{-.07X}/F.
$$
Write $\theta=S-3/4$. As $P_{n-1}+T_n=2^{n-2}\theta$,
the closing centers in $[b,b+H]$ give
$$
        \|q_X 2^{b-2}\theta\|\le 2^{-.06X},\qquad
                     1\le q_X\le 2^H                           \tag{8}
$$
by taking $q_X$ to be the absolute difference of their
powers of two after removing $2^{b-2}$.
If every late run in the test contains a scale with $D=0$,
successive such scales $X<X_1$ satisfy $X_1\le1.01(X+1)$.
Thus $b_1-b\le .024X$ eventually. The two approximants
in (8) must agree since the sum of their errors multiplied
by $q_X q_{X_1}2^{b_1-2}$ is bounded by
$$
             q_{X_1}2^{b_1-b-.06X}+q_X2^{-.06X_1}=o(1).
$$
Consequently a single rational is their common limit
$\theta$. This proves the test.

A nonzero $D$ also identifies a unit-sign comparison inside
the same physical cycle. By (7) at least one edge has
$$
   r_i=v_2(V_i(K_i)+J_i)
        \le K_i-K_0+\log_2((2k+2)/F).
$$
Indeed some summand has valuation at most $v_2(D)$, which is
at most $\log_2|D|$. For large $X$ this edge must be one of
the later links. At depth $K_i-r_i-1\ge K_0$ its tail
difference is within $2^{-r_i-1}/F$ of a half-integer, by
dividing $V_i(K_i)+U_i(K_i)$ by $2^{r_i+1}$. Its current
pairing remains odd. This last inference does not prescribe
the prefix parity at the next depth. We have no proof that
$D$ is nonzero at unbounded scales.

## 8. A four-edge cycle with nonzero defect

At $X=2^{23}$ use the physical positions in order
$$
  12306431,\qquad 12267623,\qquad 12247919,\qquad 12272099 .
$$
Their half-totients are $6153215,6039360,6123959,5259450$.
The first and third positions are primes $3\bmod4$. The three
successive signed gaps sum to $-34332$. Closing the cycle
uses the opposite gap at an earlier depth.

| Edge | Larger center | Smaller center | Signed gap | Depth | Levels | Oriented rounding |
|---|---:|---:|---:|---:|:---:|---:|
| Closing | 19452199 | 19417867 | 34332 | 7145767 | 13, 5, 15 | 22252 |
| 1 | 20448721 | 20409913 | −38808 | 8142289 | 7, 3, 9 | −99464 |
| 2 | 22000673 | 21980969 | −19704 | 9733049 | 8, 3, 10 | 222720 |
| 3 | 21515686 | 21491506 | 24180 | 9243586 | 8, 4, 10 | 498 |

The errors at the indicated depths are all below $1/55$.
The [exact check](experiments/adjacent/returns/odd_chain.py)
evaluates (6) and (7) independently modulo $2^{64}$ and gets
$$
             D\equiv165458967622483584\pmod{2^{64}},
             \qquad D\equiv128\pmod{256}.
$$
At the same four pairs of positions the following earlier
measurements each give an even prefix difference and an odd
rounding.

| Edge | Steps back | Odd rounding | Error below |
|---|---:|---:|---:|
| Closing | 2 | 1204267 | $1/220$ |
| 1 | 3 | −637523 | $1/1054$ |
| 2 | 7 | 102833 | $1/137488$ |
| 3 | 1 | 335265 | $1/424$ |

This example was selected by searching for good roundings
among four-edge cycles. The theorem allows a much larger
number of edges, and the proof gives neither the displayed
low residue of $D$ nor the four individual odd roundings.
The check uses trial division, 64 prefix bits and 112 terms
for each tail with an explicit remainder bound. Run from the
repository root with
`python3 -B experiments/adjacent/returns/odd_chain.py`.
