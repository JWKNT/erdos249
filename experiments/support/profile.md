# A finite convex profile for the support cost at every depth

For each depth $K$ we use a finite optimization over residues of $K$
at small primes. It gives an unconditional upper bound for every
target residue. If the binary totient sum is rational, the same
optimization gives the leading cost up to $o(M/K)$, even at
[atypical depths](rare.md). In that case every intermediate value
between the lower and upper limits of the normalized midpoint cost
occurs as a subsequential limit.

Put
$$
 S=\sum_{m\ge1}2^{-m}\varphi(m),\qquad a_n=\varphi(n)/2\quad(n\ge3),
 \qquad s_n=\sum_{j\ge1}2^{-j}a_{n+j}.
$$
On $I_K=[K+3,2K+2]\cap\mathbb Z$ use
$$
 F_i(y)=\sum_n y_n a_{n+i},\qquad
 W(n)=\sum_{j=1}^K2^{K-j}a_{n+j}=2^K s_n-s_{K+n}.
$$
For a fixed integer $h\ge1$, let $D_h(K,M;z)$ be the minimum
support of a vector $y\in\{-1,0,1\}^{I_K}$ with
$$
   F_0(y)=1,\qquad F_i(y)=0\quad(1\le i<h),\qquad
                  \sum_n y_n W(n)\equiv z\pmod M.
$$
Use $+\infty$ if necessary. Let $|z|_M$ denote distance to
$M\mathbb Z$. Throughout, $M=M(K)$ is any power of two with
$$
          M/K\to\infty,\qquad t=\ln(K^2/M)\to\infty.          \tag{1}
$$
Recall the [constant $B$](sharp.md#1-the-constant). The maximum
$B_r$ of the first $r$ terms of $\sum_{j\ge1}2^{-j}d(N+j)$,
using $d(m)=\varphi(m)/m$ restricted to primes through $r$,
satisfies $B_r\le B\le B_r+2^{-r}$.

**Theorem.** Put $Y=t/20$ and $k=(K\bmod p)_{p\le Y}$ over primes.
For the positive number $A=A_{h,Y}(k)$ defined in Section 1,
uniformly over $z\bmod M$,
$$
 \begin{aligned}
 \frac{K D_h(K,M;z)}{M}
       &\le \frac{|z|_M}{AM}+o(1) &&\text{unconditionally},\\
 \frac{K D_h(K,M;z)}{M}
       &= \frac{|qz|_M}{qAM}+o(1) &&\text{if }S\text{ is rational}.
 \end{aligned}                                                \tag{2}
$$
Here $q$ is the odd part of the reduced denominator, fixed in
the rational case. The set of subsequential limits of $A$ is
exactly $[\alpha_h,3B/2]$, where
$$
 \alpha_h=\lim_{Y\to\infty}\min_k A_{h,Y}(k),\qquad
 \alpha_1=3B/4,\qquad \alpha_2=3B/8.
$$
The limit defining $\alpha_h$ exists and the minimum ranges
over all residue lists at primes through $Y$. We also have
$$
   \frac{2^{-h}}{\ln(h+2)}
        \ll \alpha_h-B/6 \ll 2^{-h}.                         \tag{3}
$$
In natural density $A\to3B/2$.

Consequently, under rationality the two quantities
$$
         \frac K M D_h(K,M;M/2),\qquad
         \frac K M\max_z D_h(K,M;z)
$$
differ by $o(1)$ and have every point of
$[1/(3qB),1/(2q\alpha_h)]$ as a subsequential limit, with no
others. Both converge to the lower endpoint in natural density.
This follows from $|qM/2|_M=M/2$. For $h=1$ the upper endpoint
is twice the lower endpoint. With [odd pairing alone](odd.md)
the rational midpoint cost converges at every depth. See also
[the second-order cost of pairing one](second-order.md).

## 1. The convex set

For a residue list $u=(u_p\bmod p)_{p\le Y}$ put
$$
 d_Y(u)=\prod_{p\le Y,\ u_p=0}(1-1/p),\qquad
 G_Y(u)=\sum_{j\ge1}2^{-j}d_Y(u+j).
$$
Operations on lists are coordinatewise. Write $d_Y(m)$ also
for the product on the residues of an integer $m$. With
$Q=\prod_{p\le Y}p$, the sum $G_Y$ is rational since
$d_Y(u+j)$ is periodic in $j$ of period $Q$. Define
$$
 v_k(u,x)=\left(\left(\frac{x d_Y(u+i)}2\right)_{0\le i<h},
                     \frac{(1+x)G_Y(k+u)}2\right),\qquad 1\le x\le2.
$$
Let $C=C_{h,Y}(k)$ be the convex hull of all $\pm v_k(u,x)$,
with $u$ unrestricted, and put
$$
         A_{h,Y}(k)=\max\{s:(0,\ldots,0,s)\in C\}.
$$
Only $x=1,2$ are needed since $v_k(u,x)$ is affine in $x$.
If a single $k_p$ changes, the same convex combination attaining
$A$ still has first $h$ coordinates zero. The last coordinate
changes by at most $3/(2p)$, so in either direction
$$
                       |\Delta A|\le 3/(2p).                  \tag{4}
$$
Truncating $G_Y$ after $\lfloor Y\rfloor$ terms gives
$A\le 3B/2+o(1)$ uniformly in $k$.

For all large $Y$ the set $C$ contains a ball about zero of
radius $c_h>0$ independent of $k$. Indeed
$$
         (2v_k(u,1)-v_k(u,2))/3=(0,\ldots,0,G_Y(k+u)/6).
$$
Maximizing $G_Y$ gives at least $B_{\lfloor Y\rfloor}$.
For each $i<h$ choose $x=2$ and take $u$ avoiding every
hit at $u+i$. For each other $i'<h$ impose $u_p=-i'$ on a
separate set of primes $p>h$, with the reciprocal sum of each
set tending to infinity. These choices are compatible and
give first $h$ coordinates tending to the $i$-th unit vector.
The resulting $h+1$ vectors have bounded entries and absolute
determinant bounded away from zero. The convex hull of them
and their negatives therefore contains the required ball,
by the uniform bound on the inverse matrix. In particular, a
point of $C$ with first $h$ coordinates of norm $e$ can be
moved to the last axis at cost $O_h(e)$ in its last coordinate,
by combining it with a point of the ball.

## 2. Approximating the generators by actual columns

Two estimates hold for every fixed $\delta>0$.

* Outside $o(M/K)$ positions $n\in I_K$, the vector
  $((a_{n+i})_{0\le i<h},s_{K+n})/K$ is within $\delta$ of
  $v_k(u,x)$, with $u_p=n\bmod p$ and $x=\min(n/K,2)$.
* For every $u$ and $x=1,2$ at least $\gg_{h,\delta} K/Q$
  positions with residue list $u$ approximate $v_k(u,x)$
  within $\delta$. For any fixed positive integer $r$, one
  may keep both $n,n+r$ in $I_K$ outside $[1.1K,1.8K]$.
  This number of choices exceeds $M/K$ by a factor tending
  to infinity.

For the first estimate put $Z(m)=\sum_{p>Y,p\mid m}1/p$
and $\lambda=Y\ln Y/2$. Expanding into nonnegative terms
and counting multiples gives
$$
 \sum_{m\le4K}e^{\lambda Z(m)}
 \le4K\prod_{Y<p\le4K}\left(1+\frac{e^{\lambda/p}-1}{p}\right)
 \le4K\exp(O(\sqrt Y\ln Y)).
$$
Here $e^{\lambda/p}-1\le\sqrt Y\,\lambda/p$ and
$\sum_{j>Y}j^{-2}\ll1/Y$. For any fixed $c>0$ the count
with $Z(m)>c$ is $o(K e^{-t})=o(M/K)$, since $t=20Y$.
Apply this to $n+i$ and a sufficiently long fixed initial
segment of $K+n+j$. The ratios $d_Y(m)$ and $d(m)$ differ by
at most $Z(m)$. The normalization by $x$ costs $O_h(1/K)$
after weighting and the remaining terms have arbitrarily small
total by geometric decay. This proves the first estimate.

For the second use the first with tolerance $\delta/2$. The
[prime number theorem](https://dlmf.nist.gov/27.12) gives
$Q=\exp((1+o(1))t/20)$. A sufficiently small fixed proportional
interval near the requested endpoint has $\gg_{h,\delta}K/Q$
positions in the progression for $u$, much more than the exceptional
count. This suffices by the uniform Lipschitz bound in $x$.

## 3. Selecting columns with signs

Let $0<\epsilon<c_h/4$. The ball of radius $c_h\epsilon/2$
about $(0,\ldots,0,A-\epsilon)$ lies in $C$ by convexity, since
$A\le3/2$. This also holds for its negative and every point
$w$ between them. Suppose each signed generator of $C$ can be
requested with error at most $c_h\epsilon/4$. We can keep the
error in approximating $Nw$ by $N$ such choices bounded by
$O_{h,\epsilon}(1)$ independent of $N$. If $E$ is the current
sum minus the number of choices so far times $w$, request a
generator $v'$ minimizing $E\cdot(v'-w)$. The ball property
gives a minimum at most $-c_h\epsilon|E|/2$. For actual output
$v''$,
$$
      |E+v''-w|^2\le |E|^2-c_h\epsilon|E|/2+O_h(1).
$$
This keeps $E$ bounded. The argument also applies to the set
obtained by reflecting the last coordinate of $C$.

### Unconditional upper bound

Fix a large $r$, put $b=2^r$ and choose $\delta>0$ small, all
in terms of $h,\epsilon$. For any requested generator $v_k(u,x)$
choose $b$ fresh approximating positions $n_i$ from Section 2
in the residue class $u$ with labels $W(n_i)\bmod M$ in an
interval of length $\delta K$. The pigeonhole threshold is
$(b-1)(1+M/(\delta K))$. Since $Q>r$, no two positions in that
class differ by $r$. Excluding previously used positions and
their translates during $O_{h,\epsilon}(M/K+1)$ steps costs
$O_{h,\epsilon}(M/K+1)$ positions, so Section 2 supplies enough.

Write $[n]$ for a unit column. The block
$$
                          \sum_{i=1}^b[n_i]-[n_1+r]
$$
has first $h$ pairings and a weighted representative, in units
$bK$, equal to $v_k(u,x)$ with its last coordinate negated, up to
$O_h(1/b+\delta)$. For the last coordinate, the
[long difference](sharp.md#4-a-long-difference) gives a
representative
$$
                    -b s_{K+n_1}+s_{K+n_1+r}+O(b\delta K)
$$
by iterating $W(n+1)-2W(n)\equiv a_{K+n+1}\pmod M$.
This uses $M\mid2^K$, valid eventually by (1).
Negating the block supplies the other sign. Take $b$ sufficiently
large and $\delta$ sufficiently small for the selection rule.

For a centered representative $z_0$ of $z$ take
$N=\lceil |z_0|/(bK(A-\epsilon))\rceil$ steps toward
$w=(0,\ldots,0,z_0/(NbK))$, skipping the steps for $N=0$.
The remaining errors in all pairings and the weighted residue
are $O_{h,\epsilon}(K)$, including the desired unit in row zero.
Apply the [all-depth correction](correction.md) in the untouched
interval $[1.1K,1.8K]$. Counting $b+1$ positions per step gives
$$
          D_h(K,M;z)\le\frac{(1+1/b)|z|_M}{K(A-\epsilon)}
                                +O_{h,\epsilon}(1).
$$
Taking $1/b\le\epsilon$, letting $K$ grow and then letting
$\epsilon$ decrease proves the unconditional part of (2).

### Rational upper bound

If $S$ is rational with odd denominator part $q$, then for large
$K$ the [prefix formula](law.md#1-rational-lower-bound) gives
$$
            qs_{K+n}\in\mathbb Z,\qquad
            qW(n)\equiv-qs_{K+n}\pmod M.
$$
Use single columns, in units $K$ for the first $h$ pairings
and $qK$ for the weighted coordinate after multiplication by
$q$. With representative $-qs_{K+n}$ these approximate the
reflected generators to $\delta$. Apply the selection rule
to the centered representative of $qz$ in
$N=\lceil |qz|_M/(qK(A-\epsilon))\rceil$ steps.

For $q>1$ reserve $q-1$ positions in one class modulo
$\operatorname{ord}_q(2)$ outside the correction interval.
Their $qs_{K+n}$ are congruent modulo $q$ to the same unit
by the prefix formula. Add the needed number of them to make
the integer residual in the weighted coordinate divisible by
$q$. Divide it by $q$ and make all bounded corrections as in
[the rational upper bound](law.md#2-rational-upper-bound),
since $q$ is odd. For $q=1$ just make the corrections. Thus
$$
           D_h(K,M;z)\le\frac{|qz|_M}{qK(A-\epsilon)}
                                  +O_{h,\epsilon,q}(1).
$$

### Rational lower bound

Write $D=D_h(K,M;z)=O_{h,q}(M/K)$ and take a minimizing vector.
It satisfies $|\sum_n y_ns_{K+n}|\ge |qz|_M/q$. Its average
signed vector
$$
          \frac1{KD}\sum_n y_n\big((a_{n+i})_{0\le i<h},s_{K+n}\big)
$$
has first $h$ coordinates of norm $1/(KD)$. It lies within
$\delta+o(M/(KD))$ of $C$ by Section 2, using zero as the
approximant for each exceptional column. Moving the approximant
in $C$ to the last axis as in Section 1 costs
$O_h(\delta)+o(M/(KD))$. Hence
$$
              |qz|_M/(qK)\le D(A+O_h(\delta))+o(M/K).
$$
All errors are uniform in $z$. Letting $\epsilon,\delta$
decrease gives (2).

## 4. The full interval of limits

For any fixed infinite list $k$ of prime residues the values
$A_{h,Y}(k)$ have a limit as $Y\to\infty$. When adding a prime
$p>h+2$, extend each generator separately by choosing $u_p$ to
avoid hits at all $u+i$, $0\le i<h$, and at the first $p-h-1$
shifts of $k+u$. At most $p-1$ classes are forbidden. The first
$h$ coordinates are unchanged, and the last changes by at most
$(3/2)2^{h+1-p}$. Thus the possible decreases of $A$ are
summable. The same argument holds for the minimum over $k$,
since at any extension the new value is bounded below by its
prefix value minus that error. Both sequences are bounded,
proving convergence.

Some fixed infinite list attains the limiting minimum $\alpha_h$.
Indeed choose minimizing lists with cutoffs tending to infinity
and take a subsequence eventually constant at each fixed prime.
At each sufficiently large fixed cutoff the limiting list has
value at most $\alpha_h$ plus the sum of all subsequent allowed
decreases. Its values therefore tend to $\alpha_h$.

Starting with this list, change one prime at a time until
$k_p=h$ on $R<p\le Z$, for $R>2h$ large and $Z$ sufficiently
large in terms of $R$. At the end maximize the first $R$ terms
of $G_Y(k+u)$ through primes $p\le R$. On $R<p\le2R+h$ and
$p>Z$ set $k_p+u_p=0$. Partition $2R+h<p\le Z$ into $h$
sets each of reciprocal sum at least $\ln R$, which is possible
by divergence of the prime reciprocal sum. On set $i$ take
$u_p=-i$. None of the first $R$ shifts of $k+u$ are hit since
$1\le h-i+j<p$ for $1\le j\le R$. Thus at $x=2$ and $Y\ge Z$
the first $h$ coordinates are at most $1/R$ and the last at
least $3B_R/2$. Moving to the last axis gives a limit at least
$3B_R/2-O_h(1/R)$.

Each change of one prime affects the limit by at most $3/(2R)$
by (4). Without requiring monotonicity, for every
$A_0\in[\alpha_h,3B/2]$ this produces a fixed infinite list
whose limit differs from $A_0$ by $O_h(1/R)$. Choose
$K\in[X,2X]$ matching that list at every prime through
$(\ln X)/10$. This is possible by the Chinese remainder theorem
since their product is $X^{1/10+o(1)}$. The prescribed range
contains $Y=t(K)/20$ for all large $X$ by (1), and $Y\to\infty$.
Let $R\to\infty$, taking $X$ sufficiently large at each step.
This proves the interval assertion with no regularity assumption
on $M(K)$.

## 5. Typical depths

Sample $K$ uniformly in $[X,2X]$. Fix a large $R>2h$ and choose
$k+u$ at primes through $R$ to attain $B_R$. Among $R<p\le Y$
exclude primes dividing some $K+j-i$, $1\le j\le R$,
$0\le i<h$. Their expected reciprocal sum is bounded by
$$
            O\left(hR\sum_{p>R}p^{-2}+hR\ln X/X\right)
                       =O_{R,h}(1),
$$
using all primes up to $\ln X$ for the upper bound to handle
the varying cutoff. The total reciprocal sum tends to infinity
uniformly in $K$, so by Markov's inequality the unexcluded sum
tends to infinity in probability. Partition the unexcluded
primes into $h$ sets with all reciprocal sums tending to
infinity in probability, for instance by successively adding
each prime to a set of least sum. On set $i$ take $u_p=-i$.
At excluded primes take $u_p=-k_p$. The first $R$ future terms
are unchanged, whereas all current ratios tend to zero in
probability. Use $x=2$, move to the last axis and then let $R$
grow. This gives convergence to $3B/2$ in probability on
dyadic intervals, hence in natural density.

## 6. Endpoint bounds

For a residue assignment $b=(b_p)$ over all primes put
$$
          D_j(b)=\prod_{p:\ b_p\equiv j\bmod p}(1-1/p).
$$
We claim
$$
 \alpha_h\ge\max\left\{\frac{3B}{2^{h+1}},\,
     \frac16\sup_b\left(\sum_{j=1}^h2^{-j}D_j(b)
                +4\sum_{j>h}2^{-j}D_j(b)\right)\right\}.    \tag{5}
$$

Use a minimizing infinite list $k$ from Section 4. Fix an integer
$R>h$ and group the primes $p>2R+2h$ by whether
$k_p\equiv i-j\pmod p$ for some $0\le i<h$, $1\le j\le R$.
If so group by that unique integer $i-j$. At least one group,
possibly the group with no match, has divergent reciprocal sum.

If this group has no match or its matching integer is below
$-1$, we can suppress every current coordinate while keeping
the first future ratio one. Indeed $k_p+1\ne i$ for every
$i<h$ with $i\ge0$ in this group. Put $u_p=-i$ on disjoint
sets of divergent reciprocal sum in the group and avoid all
hits at $k+u+1$ elsewhere. At $x=2$, moving to the last axis
and passing to the limit gives $\alpha_h\ge3/4$, which implies
both bounds in (5).

Otherwise the matching integer is at least $-1$, so none of
the shifts $h<j\le R$ can coincide modulo these primes with
an early coordinate. First choose the residues through $R$
to maximize the block $h<j\le R$ after translation, attaining
$2^{-h}B_{R-h}$ by having the primes between $R-h$ and $R$
avoid the block. On disjoint sets of divergent reciprocal sum
in the chosen group force all early coordinates to zero in
the limit as above. On all other larger primes take $u_p=-k_p$,
so they avoid the entire block. Taking $x=2$ gives the first
bound of (5) on passing to the limit and letting $R$ grow.

For the second bound set $k_p+u_p=-b_p$ for $p\le R$.
Use two lists extending these residues, one at $x=1$ and
one at $x=2$. For each $h<j\le R$, allocate a separate set of
divergent reciprocal sum in the chosen group. On this set take
$u_p=-k_p-j$ in the second list, so the $j$-th future ratio
there tends to zero. In the first list use a neutral residue
missing all current coordinates and the first $R$ future shifts,
possible since $p>R+h$. Both choices avoid all current hits.
On all unallocated primes above $R$ take $u_p=-k_p$ in both
lists. The current ratios of the lists are identical and the
first $h$ future ratios agree. Twice the first vector minus the
second, divided by three, therefore belongs to $C$ with zero
current coordinates. Its last coordinate is at least
$$
        \frac16\sum_{j\le h}2^{-j}D_j(b)
        +\frac23\sum_{h<j\le R}2^{-j}D_j(b)
                    -O(2^{-R})-o_{Y\to\infty}(1).
$$
Let $Y$ and then $R$ tend to infinity. This proves (5).

To quantify the improvement over $B/6$, take a maximizing
assignment for $B$ as in [the maximal-tail proof](maxima.md#1-infinite-maximizers).
At $j=h+1$ the product truncated through $m=2j+10$ is
$\gg1/\ln m$ by Mertens' product theorem. Equation (2) of
that proof bounds the further loss by $2^{j-m}$. Thus
$D_{h+1}(b)\gg1/\ln(h+2)$, using also the elementary product
bound $1/m$ for positivity at small $h$. This gives the lower
bound of (3).

For the reverse bounds take $k_p=-1$ at every prime. Use the
[linear functional at primorial depths](rare.md#3-lower-bounds-at-primorial-depths)
directly on the generators. Write $d_j=d_Y(k+u+j)$,
$U=\sum_{j=1}^h2^{-j}d_j$, $V=\sum_{j>h}2^{h-j}d_j$.
Then $0\le U\le B_h$ for $Y\ge h$, $0\le V\le B+o(1)$.
Since $d_Y(u+j-1)=d_j$, twice the last coordinate of a generator
minus $2\lambda$ times its early coordinates with weights
$2^{-j}$ for $1\le j\le h$ is
$$
           (1+x-\lambda x)U+(1+x)2^{-h}V.
$$
An absolute bound for this expression bounds twice $A$ by
convexity and symmetry. For $h=1,2$ take respectively
$\lambda=3/2,17/10$. At $x=1,2$ the bounds are $3B/2+o(1)$
and $3B/4+o(1)$ respectively, using $B_1=1/2$, $B_2=5/8$
and $B>3/4$, as in the linked proof. Comparing with (5)
gives the asserted $\alpha_1,\alpha_2$. For general $h$
take $\lambda=5/3$, giving
$\alpha_h\le B/6+3B/2^{h+1}$, which completes (3).
