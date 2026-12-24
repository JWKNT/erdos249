# Removing the gap term from a growing number of lifts

In the [one-bit decomposition](experiments/adjacent/lift_scan.md)
the difference of the gaps contributes to the next bit. We can
make that difference **exactly zero** if each row may use two
signed pairs. The same comparison then works for order
$\sqrt{\ln X}$ additional bits using only the interiors of the
blocks. [One pair per row](#5-keeping-just-one-pair-per-row)
suffices for the same lift formula if we only equate the gaps
modulo a small power of $X$. Every constituent pair still has both prime predecessors,
equal incoming totients and a common prime just after the two
blocks.

The counting issue is that a vertex can belong to many pairs.
Recording the exact gap as well as the delayed residue makes
each individual record a matching. This gives a useful bound
even when we have to pass to sums of two records.

## 1. Statement

Use integer $X$ and put
$$
 L=\ln X,\quad h=\lfloor\log_2 L\rfloor,\quad A=2^h,\quad
 D=\lceil\log_2(8X)\rceil,\quad d=D+1+h,\quad
 b=\lfloor c\sqrt L\rfloor
$$
for a sufficiently small absolute $c>0$. Set
$$
 N=\lfloor 2.5X\rfloor,\qquad Y=\lfloor X^{.99999}\rfloor,
 \qquad T=Y+\lceil10\log_2 X\rceil.
$$
Write $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$ and $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$.
For a pair $e=(n,v)$ define
$$
 \begin{aligned}
 g(e)&=n-v, &R(e)&=P_{n+D}-P_{v+D},\\
 H(e)&=s_{n+D}-s_{v+D}, &
 U(e)&=\sum_{j=1}^D2^{D-j}(a_{n+j}-a_{v+j}).
 \end{aligned}
$$
A row consists of $t$ disjoint pairs, all with signs $+1,-1$.
Sum these functions over the row.

At every sufficiently large scale there is a list of at least
$X^{.00001}$ disjoint rows, all with the same $t\in\{1,2\}$.
All centers are in $[N,N+Y]$. There are a common prime $p>L^3$
and a common level $m=h/2+O(1)$ such that every pair satisfies
$$
 \begin{gathered}
 n-1,\ v-1\text{ prime},\qquad \varphi(n)=\varphi(v),\qquad
       p\mid n+D+1,\quad p\mid v+D+2,\\
 2^b\mid P_{n-2},P_{v-2},\qquad
 v_2(n-v)=1+v_2(P_{n-1}-P_{v-1})=m,\qquad
 |s_n-s_v|\le X A^{-.10}.
 \end{gathered}                                                   \tag{1}
$$
The two individual labels $P_{n-1},P_{v-1}\bmod A$ are common
over all constituents. The pairs can also have $H(e)$ all of
the same strict sign. Throughout the list both
$$
                   g(\text{row}),\qquad R(\text{row})\bmod 2^d       \tag{2}
$$
are constant, with **no modulus on the gap**.

For $\gg X/L^{O(1)}$ depths $K\in[X,1.03X]$ at least $X^{.000009}$
of the rows have just one odd half-totient at their current
positions $n-1-K,v-1-K$. At depths $K,K+1$ these signed rows
have first differing bits $m+t-1,m+t$, respectively, with
exact doubling of both differences.

For any two rows write $\Delta$ for subtraction. Then
$$
  2^d\mid\Delta U,\qquad
  \boxed{\displaystyle
    \frac{\Delta R}{2^d}\equiv\frac{\Delta U}{2^d}
           \pmod{2^{b+1-h}}.}                                     \tag{3}
$$
Indeed at each center $n$, $P_{n-1}\equiv n/2-1\bmod 2^{b+1}$.
Thus $R(e)\equiv 2^D g(e)+U(e)\bmod 2^{D+b+2}$ by (1).
Subtract and use (2). The interior block alone gives the
first $b+1-h$ lift bits, including the very next bit.

The series $S=\sum_{i\ge1}2^{-i}\varphi(i)$ is irrational if and
only if at unbounded scales some two rows disagree in $R\bmod 2^T$.
A nonzero right side in (3) at unbounded scales would suffice.
We do not prove that discrepancy or exact equality of the gaps
for single-pair rows.

## 2. A larger supply per group

We specify the changes to
[Sections 2–6 of the short-interval construction](short-dyadic-collisions.md#2-prime-tuples-in-a-shrinking-interval).
Use its $k,k',H,J,E$, conductor lists and reserved primes, writing
$H(e)$ only for the tail functional here. The new relative length
$Y/X$ is larger, so the argument of its Section 2 applies verbatim
with this $Y$. The smoothing scale and the height cutoff are
unchanged.

In Section 3 there take $X_0=X^{.00002}$ in the auxiliary tuple
in place of $X^{.0002}$. All coefficients of the first application
of Maynard are still $X_0^{o(1)}$. Its conductor exclusions and
choice of primes are unchanged since $\ln X_0$ is still a fixed
multiple of $L$. The resulting $B_i$ have size $X^{.00002+o(1)}$
and ratios $1+O(X^{-.00002})$. In particular they fit in the new
relative width. Keep the primes $p_{ii'}$ and their identities (4)
there, with $j=\lfloor h/2\rfloor$ as before.

In Section 4 there use auxiliary primes $\ell_{il}$ for every
$2\le l\le b+1$, with
$$
              e^{5b}<\ell_{il}\le2e^{5b},\qquad
                     \ell_{il}\equiv1\bmod 2^{b+1}.
$$
The [power-of-two progression estimate](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
applies with exponent $1/3$. The primes must be distinct, avoid
all listed conductor factors and avoid the nonzero integers
$l B_r-B_i$ for all retained $r$. The exclusions cost only
$L^{O_k(1)}$ primes in total. With $M$ their product, decrease $c$
so that
$$
             \ln M\le kb(5b+\ln 2)\le .000001 L .
$$
Use $W$ as there including this $M$, so
$W\le X^{.000001+o(1)}$. The estimate
$\ln\gcd(d',WB_i)=O(\sqrt L)$ for a listed conductor $d'$
still holds since every new prime in $M$ avoids it.
In particular the same thinning of the pool at $L^{3.25}$
works and the new primes are disjoint from the pool.

Use budget $.0025L$ for the squarefree products $z$ there
and interval width $X^{-.00001}/100$ for $\ln z$. Keep the same
common totient and residue requirements modulo $AMP R_s$.
The exponent available is
$$
       .0025(1-1/3.25)-.00001-.000001>.00171.
$$
Keep exactly $Z=\lfloor X^{.00171}\rfloor$ products.
With $c_i=B_i z$, all such multipliers have size
$X^{.00252+o(1)}$ and ratio at most $1+X^{-.00001}/50$.

Apply the progression of Section 5 there with our auxiliary
primes, including $uB_i z_0\equiv l\bmod\ell_{il}$ for every
new offset. Unit and admissibility checks are unchanged.
The length parameter and slopes satisfy
$$
 x=\left\lfloor\frac{Y}{8Wc_*}\right\rfloor\ge X^{.997468},
              \qquad Wc_i<X^{.003}
$$
for large $X$, with $c_*$ the least multiplier. This verifies the
hypotheses of the second prime tuple estimate. The same upper
sieve for $(u,c_i)=1$ applies since the prime factors of $c_i$
exceed $L^2$ and $x\ge X^{.99}$. At $n=c_i u$, the imposed
divisibilities give $2^b\mid a_{n-l}$ for $2\le l\le b+1$.
This proves the strengthened prefix condition in (1).

The initial tail bound of Section 6 there holds since
$Y=o(XA^{-.10})$. The estimate excluding zero for each delayed
difference also applies. Indeed $W$ cancels in checking distinct
roots, $Wc_i x\asymp Y$, and the subintervals of length
$x\exp(-110w)$ for $w\asymp\sqrt L$ still exceed $X^{.55}$.
Thus we may rule out zero without changing the lower bound.

Choose two hitting indices in increasing index order. Pigeonhole
on those indices and the sign of $H(e)$, and forget the other
$k-2$ products. This leaves $\gg x Z^2/L^k$ occurrences. The pair
of centers determines $u$ up to $X^{o(1)}$ possibilities by
the divisor bound, then both products are determined. Fixing
the two early labels costs at most $A^2=X^{o(1)}$. We have
therefore obtained a set $\mathcal E$ of distinct ordered pairs
satisfying (1), with
$$
   |\mathcal E|\ge X^{1.000888-o(1)},\qquad
   \max_w\#\{e\in\mathcal E:w\in e\}\le X^{.00171+o(1)}.         \tag{4}
$$
For the second bound a center specifies which side it occupies
by the two different classes modulo $p$. Each possible divisor
$u$ leaves at most $Z$ opposite products. The common early labels
fix $m$ since $m<h-1$ eventually.

## 3. Two records suffice

Give each edge the record $(g(e),R(e)\bmod 2^d)$. Each individual
record is a matching. A shared vertex has the same role by the
prime $p$, and the exact gap determines its partner. If a record
occurs at least $X^{.00001}$ times take $t=1$.

Otherwise take all unordered pairs of disjoint edges as rows.
By (4) there are $\gg |\mathcal E|^2$ rows. Their summed records
take only $O(Y2^d)=X^{1.99999+o(1)}$ values. Some value occurs on
at least
$$
                  X^{.001786-o(1)}
$$
rows. In this class a given vertex belongs to at most
$X^{.00172+o(1)}$ rows. Indeed an incident edge has at most
$X^{.00171+o(1)}$ choices, and its complementary record, now fixed,
occurs fewer than $X^{.00001}$ times. A greedy matching of rows
leaves more than $X^{.00001}$ disjoint rows as claimed.

## 4. Common depths and the test

The centers are all $2\bmod4$ and coincide modulo every fixed
odd prime eventually by the common small-prime conditions in
Section 5 of the short-interval construction. Batch the rows in
disjoint groups of a sufficiently large fixed size $s$. In each
batch designate the first positive center of each row.
Apply [the common depth argument](long-marker-collisions.md#5-a-common-odd-depth)
with at least one prime hit among these $s$ designated centers.
Take $K\equiv2\bmod4$ here, so a prime at $n-1-K$ is $3\bmod4$.
Give each nondesignated center $v$ of the batch its own auxiliary
prime in $[L^2,2L^2]$, avoiding all differences from designated
centers, and impose $K\equiv v-1$ there. The modulus stays
$L^{O_s(1)}$ and the prime forms remain admissible exactly as in
the linked proof. The composite odd translates have even
half-totients except for powers of the assigned prime, costing
$O_s(L)$ depths. Thus each batch contributes a successful row
at $\gg X/L^{O_s(1)}$ depths. Counting incidences gives the
claimed common depths and list sizes. All column positions lie
in the required intervals with room for one step. The initial
prefix differences of the constituents coincide modulo $A$ and
have valuation $m-1$, so adding two raises the valuation by
exactly one. The recurrence and equal incoming totients give
both doublings.

Finally apply [the successive-scale argument](narrow-prime-collisions.md#1-an-exact-test).
For rational $S$ with odd denominator part $q$, the identity
$P_i+s_i=2^{i-1}(S-3/4)$ gives
$q(\Delta R+\Delta H)\in 2^T\mathbb Z$ eventually. Since
$|q\Delta H|=O_q(X)=o(2^d)$, (2) forces $\Delta H=0$ and
$2^T\mid\Delta R$. In the irrational direction the multiplier
in that argument is now $2^D$ times an absolute signed sum of
at most eight distinct powers $2^{n-N}$. It is nonzero by its
least exponent and at most $2^{D+Y+3}$. The same denominator
bound $2^{Y+\lceil2\log_2 X\rceil}$ and the same approximation
error work, since $Y$ still changes by at most one per step.
At unbounded scales every two rows in the list then split by
bit $T$. This proves the stated test.

## 5. Keeping just one pair per row

There is also a single-pair version of (3), with (2) weakened
to equality of the gaps modulo $2^w$ where
$w=\lfloor .0006\log_2 X\rfloor$. This is more than needed to
remove the gap term through $b+1-h$ further bits.

In Section 2, at each fixed $u$ in each group $i$, label each
of its $Z$ centers by
$$
                   (n\bmod 2^w,\ P_{n+D}\bmod 2^d).
$$
Before selecting the two prime hits, color a center heavy if
its label occurs on at least $X^{.0001}$ centers in that group
and light otherwise. As in
[the two-color argument](short-dyadic-collisions.md#7-matching-and-common-data),
we have at least three prime hits, so can select two of the same
color. Fix their indices, sign of $H(e)$ and color. The lower
bound on occurrences before deduplication is still
$\gg xZ^2/L^k$.

For heavy hits partition the two groups for each $u$ into label
classes. Since over all $u$ the rectangles of two classes have
total area at most $x Z^2$, some rectangle of heavy classes has
density $\gg L^{-k}$ of selected edges. Greedy matching gives
$\gg X^{.0001}L^{-k}$ disjoint pairs there. Both early labels
are fixed by $u$ and the groups. For light hits fix the difference
of the two labels, at cost $2^{w+d}=X^{1.0006+o(1)}$, and both
early labels at cost $A^2$. By (4) and its counting argument
there are at least $X^{.000288-o(1)}$ distinct edges left.
A vertex now has degree at most $X^{.0001+o(1)}$ since fixing
$u$ determines the partner label. Either way we can keep
$X^{.00001}$ disjoint rows. The proof of (3) only requires
$2^{b+2}\mid\Delta g$, which holds since $w>b+2$. Section 4
applies without change.
