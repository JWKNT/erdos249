# Excluding pairs with a very large common divisor

Use the notation of [the four-term estimate](lines.md). In this
note $H=X^{1/2+o(1)}$, $X\le r\le5X$, and
$h=\lfloor c\sqrt{\ln X}\rfloor$ for a sufficiently small
absolute $c>0$. As before let $a_n=\varphi(n)/2$,
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and allow
$$
  |z_i-s_{r+i}|\le\lambda,\qquad 0\le\tau\le\lambda,
        \qquad \lambda=X e^{-100h}/10,\quad 0\le i<H .
$$
For any set $A$ of offsets let $E$ count ordered quadruples in
$A^4$ satisfying
$$
                     |z_i+z_j-z_k-z_l|\le\tau .           \tag{1}
$$

**Theorem.** In every such window at most
$O(H\sqrt E\,e^{-h/6})$ of these quadruples have two distinct
offsets $i',j'$ among their four entries with
$$
        \gcd(r+i'+\nu,r+j'+\mu)\ge H e^{-h/40}            \tag{2}
$$
for **any** integers $|\nu|,|\mu|\le e^{h/80}$.
In particular in [the application to the near-mask width](lines.md#3-a-consequence-at-the-four-term-width)
we can exclude all pairs (2), in addition to the lines there,
and retain all but a vanishing proportion of the matches on
four distinct positions. Under rationality this includes the
$\gg_q LH^2$ exact matches on every window, $L=\ln\ln X$.
It does not exclude matches with smaller common divisors.

We prove the bound with $e^{-h/5}$ in place of $e^{-h/6}$
first at $\mu=\nu=0$, then explain the uniform shifts in
Section 5.

## 1. The common divisor as a variable

Put $T=e^{h/40}=H^{o(1)}$. For the two orientations of an edge
we may use the same estimates. Order the endpoints increasingly.
Every edge in (2) has a representation
$$
             r+i'=dm,\qquad r+j'=d(m+\ell),\quad
              H/T\le d\le H,\qquad 1\le\ell\le T .
$$
Use all such representations, allowing repetitions for an
upper bound. Thus $r\le dm<d(m+\ell)<r+H$. There are
$O(HT^2)$ triples since for each $d$ there are at most $1+H/d$
possible $m$.

Fix $\ell$ and set $\alpha=1/50$, $R=\lceil H^\alpha\rceil$.
Partition the $d$ range into intervals of length at most $R$.
On each one the graph $m=r/d$ is within one unit of its tangent
$m=\beta d+\gamma$ at the left end since its second derivative
is $O(XT^3/H^3)=H^{-1+o(1)}$. Hence
$$
      |m-\beta d-\gamma|\le T+1,\qquad -\beta=H^{o(1)} .
$$
Take relatively prime integers $p,q$ with
$1\le q\le\lceil\sqrt R\rceil$ and $|q\beta+p|\le1/\sqrt R$
by Dirichlet approximation. Here $p>0$ since
$-\beta\ge X/H^2=H^{o(1)}$ is larger than $1/\sqrt R$ for
large $X$. We have $p,q\le H^{\alpha/2+o(1)}$.

There are only $O(\sqrt R(T+1))$ possibilities per interval
for $\Lambda=qm+pd$, since $(q\beta+p)d+q\gamma$ varies by at
most $\sqrt R$ there. For each value the integral solutions
form a progression of step $(q,-p)$ in $(d,m)$. Intersecting
with the interval and $r\le dm<d(m+\ell)<r+H$ gives at most
a constant number of consecutive subprogressions by quadratic
inequalities. In total over $\ell$ we obtain at most
$H^{1-\alpha/2+o(1)}$ progressions. We may discard all with
length $P<H^{1/200}$ at a cost of $H^{1-1/200+o(1)}$ points.

## 2. A bound for exceptional discriminants

Write $J=180h$. On a progression parameterized by
$d(t)=d_0+qt$, $m(t)=m_0-pt$ the discriminants of
$$
            d(t)(m(t)+s)+j,\qquad s=0,\ell,\quad 1\le j\le J
$$
are
$$
          D=(\Lambda+qs)^2+4pqj .                         \tag{3}
$$
We need many primes at which the marked quadratic has roots.
Let $\mathcal P$ consist of primes $e^{8h}<v\le e^{16h}$ not
dividing $2pqj$. Write $(\cdot/v)$ for the Legendre symbol.
For each fixed $p,q,\ell,s,j$, the number of integers $\Lambda$
in the possible range with
$$
          \left|\sum_{v\in\mathcal P}\frac{(D/v)}v\right|
                         >1/10                           \tag{4}
$$
is at most $H^{1+\alpha/2-1/8+o(1)}$.

Indeed $d,m\le H^{1+o(1)}$, so the range is contained in
$[1,U]$ for an integer $U=H^{1+\alpha/2+o(1)}$ which we may
take at least $H$. At a uniform residue $\Lambda\bmod v$,
the symbol has mean $-1/v$. This follows by counting the $v-1$
solutions of $y^2-x^2=4pqj$ modulo $v$ via
$(y-x)(y+x)=4pqj$. Take $k=\lfloor\ln H/(64h)\rfloor$.
The $2k$-th moment of the centered sum, averaged over
$1\le\Lambda\le U$, differs from the independent-residue
moment by at most
$$
        O\left(\frac{H^{1/2}}U
                  \left(2\sum_{v\in\mathcal P}1/v\right)^{2k}\right)
                         \le H^{-1/2+o(1)} .
$$
In fact every term in the expansion has period at most
$\exp(32kh)\le H^{1/2}$, and the complete-period average equals
the independent one by CRT. The reciprocal sum is bounded by
the prime Mertens estimate. In the independent moment only
tuples with each prime occurring at least twice contribute.
Each such tuple has at most $k$ distinct primes. For a
partition into $b\le k$ blocks, bound one reciprocal per block
by summation over its prime and the other $2k-b$ reciprocals
by $e^{-8h}$ apiece. With at most $(2k)^{2k}$ partitions and
centered symbols bounded by two, this gives
$$
             \exp(O(k\ln(2k))-8hk)=H^{-1/8+o(1)} .
$$
The removed mean is $O(e^{-8h})$. Markov, costing only
$\exp(O(k))$, proves the count in (4).

We now weight each exceptional $\Lambda$ by its number of points.
For fixed $p,q$ let $\Lambda_0=\lceil2\sqrt{pqr}\rceil$.
Necessarily $\Lambda\ge\Lambda_0$. Since
$$
      (\Lambda-2pd)^2=\Lambda^2-4pq\,dm ,
$$
the number of possible $d$ with $r\le dm<r+H$ is
$$
       \ll 1+\frac{H^{1/2+\alpha/2+o(1)}}
                         {\sqrt{1+\Lambda-\Lambda_0}} .     \tag{5}
$$
For $\Lambda=\Lambda_0$ the width for the square root is
at most $\sqrt{4pqH}$. For $\Lambda>\Lambda_0$ put
$B=\Lambda^2-4pqr\ge H^{1+o(1)}(\Lambda-\Lambda_0)$.
The width is at most $4pqH/\sqrt B$, including when $B<4pqH$.
Dividing by $2p$ and allowing both signs proves (5).

Put $V=H^{1+\alpha/2-1/8+o(1)}$. Summing (5) over any $V$
exceptional values costs at most
$$
       O(V+ H^{1/2+\alpha/2+o(1)}\sqrt V)
                          \le H^{1-1/16+3\alpha/4+o(1)} .
$$
There are at most $H^{\alpha+o(1)}$ choices of $p,q,\ell,s,j$.
For fixed $p,q,\ell,\Lambda$, each point $(d,m)$ occurs at
most once, since we partitioned the $d$ range. Thus removing
all progressions with any violation of (4) costs at most
$H^{1-1/16+7\alpha/4+o(1)}$ points, a power saving. This step
allows the slope approximations to vary from interval to interval.

## 3. A sieve for one retained progression

For a fixed sign $\sigma=\pm1$ consider the list
$$
          B_t=z_{d(t)m(t)-r}+\sigma z_{d(t)(m(t)+\ell)-r}.
$$
We claim that
$$
              \#\{t,t': |B_t-B_{t'}|\le\tau\}
                           \ll P^2 e^{-h/2}.               \tag{6}
$$
Use $t'=t+b$. The case $b=0$ costs $P$. For each
$0<|b|<P$ with $N=P-|b|<H^{1/400}$ use the trivial bound $N$.
Their total contribution is $\ll P H^{1/400}$, negligible
since $P\ge H^{1/200}$. Fix a remaining $b$ and translate $t$
to start at zero on this interval of $N$ integers.

We give the changes to [the affine proof](lines.md#1-comparing-sums-along-an-arithmetic-progression).
Use the four arguments
$$
       P_{s,u}(t)=d(t+u)(m(t+u)+s),\qquad
                         s\in\{0,\ell\},\quad u\in\{0,b\}
$$
with the signs of the difference. Form $Z(t)$ by replacing each
tail with
$$
       \sum_{j=1}^J 2^{-j}
            \prod_{v\le Y,\ v\mid P_{s,u}(t)+j}(1-1/v),
                 \qquad Y=e^{128h},
$$
where products use primes. Since all endpoints lie in $[r,r+H)$,
$|B_t-B_{t+b}|\le\tau$ implies $|Z(t)|\le 2e^{-100h}$ by the
same common normalization $2/r$.

The four quadratics have the same leading term $-pq\,t^2$.
Their linear coefficients differ from a common constant by
$qs-2pqu$. The maximum is attained uniquely. Mark the first
$h$ shifts of that quadratic. Each marked polynomial is
irreducible over $\mathbb Q$ since (3) lies strictly between
two consecutive squares, using $\Lambda\ge\Lambda_0$ and
$4pqJ\le H^{\alpha+o(1)}$. Its resultant with any other
shifted polynomial in $Z$ is nonzero. Indeed a common root
would imply proportionality, then equality by the leading
coefficients, which is excluded by the linear coefficient or
the shift. This applies also between different marks.

Record all residues through $16J$ and the hit class or a blank
through $Y$, treating constant reductions as fixed. There are
at most $8J$ root classes per prime for nonconstant reductions.
The one-sided comparison used in the affine proof applies with
these same records since $8J\ln Y\le a_0\ln N$ and
$\ln N/(8\ln Y)\ge h$ for sufficiently small $c$. The modulus
of the small primes is $\exp(O(J))\le N^{1/100}$. Thus a record
event has probability $O(\Pr_*(\text{event})+e^{-h})$, using
independent residues in the starred model.

In the prime band $e^{8h}<v\le e^{16h}$ delete divisors of
$2pq$, all marked discriminants and the nonzero resultants
just described. These are $O(J^2\ln X)$ primes as all polynomial
coefficients have size $X^{O(1)}$. The deleted reciprocal sum
is $o(1)$. Each marked polynomial now has
$1+(D/v)$ isolated roots modulo $v$. Its sum of the numbers
of roots divided by $v$ over the remaining primes is at least
$\ln2-1/10-o(1)>1/2$ by (4), since deleting divisors of $j$
would also cost $o(1)$. Therefore the independent probability
of no marked hit is at most $e^{-h/2}$.

For a hit, remove its prime from the record. Reinserting at a
given mark has the same change for either of the at most two
root classes. As in the affine proof two distinct possible
primes give changes separated by
$\gg 2^{-h}e^{-32h}/\ln Y>4e^{-100h}$. Thus at most one prime
can work per mark and residual record. Its probability relative
to the blank is at most $2/(v-8J)\le4e^{-8h}$. Summing over the
marks, then applying the comparison, gives $O(Ne^{-h/2})$
solutions at this $b$. Summing over $b$ proves (6).

## 4. Counting the forbidden pairs

Bin the signed pair values with width $\tau$ or use exact
values if $\tau=0$. For the pairs in one retained progression
the count vector has Euclidean norm $O(Pe^{-h/4})$ by (6).
The sum of $P$ is $O(HT^2)$. Discarded points contribute at
most their number to this norm, which is $O(H^{1-\delta})$
for some $\delta>0$ by Sections 1 and 2. Thus by the triangle
inequality the entire count vector for the forbidden pairs has
norm
$$
                  O(HT^2 e^{-h/4}+H^{1-\delta})
                          \ll H e^{-h/5} .
$$
The reverse ordering gives the same estimate, since (6) is
unchanged by an overall sign. The unrestricted norm is at most
$\sqrt E$. Applying [the argument with neighboring bins](lines.md#2-from-two-restricted-pairs-to-one)
to the six pairs of slots proves the claim at zero shifts.

## 5. Simultaneous neighborhoods

Now put $U_0=e^{h/80}$ and fix two shifts in the indicated
range. Equal shifted arguments require $|i'-j'|\le2U_0$,
already covered by the [line estimate](lines.md). For unequal
shifted arguments order them increasingly, exchanging the
roles of $\nu,\mu$ as needed, and write them as $dm$ and
$d(m+\ell)$. The range becomes
$$
 r-U_0\le dm<d(m+\ell)<r+H+U_0,\qquad
 H/T\le d\le H+2U_0,\quad 1\le\ell\le2T .
$$
Intersect with the exact conditions on the two unshifted
endpoints as well. This only adds a bounded number of quadratic
inequalities. The tangent approximation in Section 1 now uses
error $O(T+1)$, and (5) uses $r-U_0,H+2U_0$ in place of $r,H$.
Both changes preserve the bounds.

For the sieve the unshifted endpoints are $dm-\nu$ and
$d(m+\ell)-\mu$. The maximum linear coefficient again singles
out one of the four polynomials. Among its first $h+1$ shifts
mark any $h$ for which $j-\nu$ or $j-\mu$, as appropriate
on that side, is nonzero. Replace $j$ by that signed nonzero
integer in (3) and the character estimate. The proof only uses
that the added term in (3) is nonzero of absolute value
$H^{\alpha+o(1)}$ or smaller. In particular the discriminant
still lies strictly between consecutive squares. In applying
the exceptional estimate, test (4) only for nonzero replacements
and use primes not dividing the corresponding $2pq(j-\nu)$ or
$2pq(j-\mu)$. The isolated roots and reinsertion estimates
are unchanged. Thus the bound per choice of shifts is still
$O(H\sqrt E\,e^{-h/5})$. Summing over $O(e^{h/40})$ choices
proves the stated bound, as $1/5-1/40>1/6$.
