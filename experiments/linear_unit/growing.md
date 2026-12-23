# Support proportional to the modulus divided by depth

Use the notation and the progression construction of
[the 39-column theorem](larger.md).

**Theorem.** For some absolute $c>0$, on a fixed progression of
depths, all but $o(X)$ of its $K\in[X,1.01X]$ have the following
property simultaneously for all powers of two $M\le cK^2$ and
all targets $z\bmod M$. There are distinct signed columns in
$[K+3,2K+2]$ with
$$
                      F_0=1,\qquad W_K\equiv z\pmod M
$$
and their number is at most
$$
              \max\left(39,7+12\left\lceil\frac{12M}{67K}\right\rceil\right)
              \le \max\left(39,19+\frac{144}{67}\frac MK\right).                \tag{1}
$$
For $M\le K^2/(\ln K)^{13}$ the stronger bound
$\max(39,3+12\lceil12M/(67K)\rceil)$ holds. The constant $c$
can be very small. The support grows linearly with $M/K$ for
large ratios, so this does not contradict the
[rational lower bound](../../halfway.md#1-why-the-midpoint-is-special).

The key is to spend the prime constructions on just one final
correction. In the other copies there is room to change the
weighted label by a small multiple of $K$ when removing a doubled
pair. This can be done at constant cost on a positive proportion
of the parameters, without a primality requirement.

## 1. Reserving a final exact adjustment

Use all the finitely many configurations of
[larger.md](larger.md). In advance reserve every physical position
in every good prime pool in these configurations, and the three
initial columns with pairing one. The reserved set is $o(X)$.
Indeed in each pool already the first prime form takes distinct
prime values of size $O(X)$, and there are $O(X/\ln X)$ such
primes. We can impose a further fixed refinement of the depth
progression in §2, as all newly used primes will be disjoint
from those in the construction.

For every power of two $M\le K^2$, at successful depths one may obtain
the final correction $|r|\le67K/8$ modulo $M$ with $F_0=0$
using at most 40 signed columns in the reserved set, disjoint
from the initial three. To see this, take a configuration and
a plane from [§§4–5](larger.md#4-covering-a-long-real-interval)
for $|r|$. Its $\gg X^2/(\ln X)^{12}$ triples do not depend on
$M$. The integer weighted formulas reduce modulo $M$ since
$\log_2 M\le K$.

Use [the quadratic replacement bound](forty.md) and
[the smaller-modulus bound](corrections.md#2-four-positions-as-a-single-object)
as justified in [the wider interval proof](larger.md#5-obtaining-distinct-columns).
This uses at most 40 columns, or 36 for $M\le K^2/(\ln K)^{13}$.
All replacements use the same prime pools. For clarity, in one
copy the four pairs of the cycle are
$$
 B_1=[n_3]-[n_1],\quad B_2=[n_2]-[n_4],\quad
 B_3=[n_1+1]-[n_2+1],\quad B_4=[n_4+1]-[n_3+1].
$$
Each pair has current pairing zero, and
$Y=2B_1+2B_2+B_3+B_4$.

## 2. A positive density of large weighted changes

Use the same $t,n_j,Y$ as in [§1](larger.md#1-a-cycle-with-four-odd-left-endpoints),
now with $608X\le t\le609X$. There is a fixed refinement of the
progression and a fixed $\eta>0$ such that at least $\eta X$
parameters satisfy the cofactor tests and
$$
 d(K+n_j+1)\begin{cases}
       \ge1-10^{-5} & j=1,4,\\
       \le10^{-5}   & j=2,3,
 \end{cases}
 \qquad d(n)=\varphi(n)/n.                                 \tag{2}
$$
This assertion is uniform in $K$ on the refined progression.
In fact choose two disjoint finite products of distinct new
primes above 1000 with densities below $10^{-5}$. At each such
prime prescribe $K,u$ so that only the assigned argument
($j=2$ or $3$) vanishes, as in
[the prime construction](larger.md#2-three-copies-with-independently-chosen-real-densities).
This fixes the additional depth progression. At every other
prime through a sufficiently large fixed $Z$ exceeding the
assigned primes choose $u$ to pass the cofactor tests and avoid
all four zeros. This is possible by the table at primes dividing
$L$, and at the other primes the four slopes are units and the
prime exceeds four. The class of $u$ may depend on $K$.

This leaves $\gg_Z X$ parameters in one progression. For either
$j=1,4$ the mean over them of
$\sum_{q\mid K+n_j+1,\ q>Z}1/q$ over prime divisors is at most
$$
          \sum_{q>Z}q^{-2}+O_Z((\ln X)/X).
$$
Each $q>Z$ prescribes one class, and all relevant primes are
$O(X)$. Take $Z$ large, then $X$ large. Markov's inequality
leaves at least half with both missing sums below $10^{-5}$,
which proves (2).

Write $T(u)=\sum_j e_j a_{K+n_j+1}$.
Then $W_K(Y(u))\equiv T(u)\bmod M$ and
$$
  \frac{T(u)}K\ge
  (1-10^{-5})\left(1+\frac{304}{1.01}
                            \left(\frac1{372}+\frac1{305}\right)\right)
         -3\cdot10^{-5}-o(1)> 2.795 ,
  \qquad T(u)\le 3K+3 .                                   \tag{3}
$$
These follow from (2), the range of $t$ and the legal endpoints.

## 3. Removing repetitions approximately

Discard from §2 every parameter whose eight positions meet
the reserved set in §1. At least $\eta X/2$ remain for large
$X$ by injectivity. All positions attached to distinct parameters
in this pool are disjoint by their separated ranges.

For any one parameter, keep $B_1,B_2,B_3,B_4$ once each.
To replace the second occurrences of $B_1,B_2$, partition
the least nonnegative residues modulo $M$ into consecutive
intervals of length at most $.001K$ using at most
$1+1000M/K$ intervals, by intersecting real intervals with
the integers. In the remaining pool, for each of the two pair
types label a parameter by the interval of $W_K(B_i)$.
At most $2(1+1000M/K)$ parameters per type lie in intervals
with fewer than three members.

As long as the pool has more than $4(1+1000M/K)$ members we
may therefore choose a parameter with both intervals populated
by at least three members. Replace each excess pair by a pair
of its type from the same interval, choosing two distinct other
parameters. Remove all three parameters from the pool. The
12 resulting columns are distinct, preserve $F_0=0$, and give
a residue congruent to an integer $T'$ satisfying
$$
           \frac{67}{24}K<T'<3.01K                          \tag{4}
$$
by (3), since the error is at most $.002K$. The sign can also
be reversed. This argument applies repeatedly with all previous
positions excluded.

## 4. Combining the changes

Subtract the weighted label of the initial three columns from
the target and take a centered representative of magnitude
at most $M/2$. While the absolute remainder exceeds $67K/8$
subtract one change from (4) with the same sign. The remainder
cannot cross zero, and at most
$$
             \max\left(0,\left\lceil\frac{12M}{67K}\right\rceil-3\right)
$$
changes are needed. Fix $0<c<\min(1,\eta/10^5)$. For $M\le cK^2$
the initial pool of size at least $\eta X/2$ still has more
than $4(1+1000M/K)$ members after removing three parameters
per change, since $K\le1.01X$. Finish with the reserved exact
adjustment. For $M>67K/4$ the total cost is at most
$3+40+12(\lceil12M/(67K)\rceil-3)$, which is (1).
For smaller moduli use [the 39-column result](larger.md)
on the same refined progression.
In the smaller range $M\le K^2/(\ln K)^{13}$ use 36 in place
of 40 for the final adjustment. This gives the stronger bound
claimed above.
