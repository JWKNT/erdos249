# Few free high residues from neighboring totient sums

Use the notation of [the six-sign argument](six-strict.md), with
$L=\ln X$, $I=[2.4X-1,2.7X]\cap\mathbb Z$ and
$$
 x_i=(W_i,P_{i-1}\bmod M),\qquad W_i=2a_i+a_{i+1}.
$$
Here $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ and $M$
is dyadic. Addition of the keys is in
$\mathbb Z\times(\mathbb Z/M\mathbb Z)$. A key needs just
$O(\log M)$ adjacent totients. The following estimate uses the
arithmetic of **both** entries of a key.

## 1. Projected sums of the formal operations

Let $J$ be any fixed proportional subinterval of $[2.4X,2.7X]$.
Even after deleting at most $X/L^4$ sites from $J$, we have
at least $\gg X^2/L^{14}$ distinct sums
$$
       (2x_i-x_{i+1})+(2x_j-x_{j+1})                         \tag{1}
$$
with $i,i+1,j,j+1$ distinct undeleted sites of $J$.
The constant depends on the interval. This holds simultaneously
for all $M\ge16X$. One may require $i=2p,j=2p'$ with $p,p'$
in disjoint sets of odd primes. Indeed
$$
      2x_i-x_{i+1}=(4a_i-a_{i+2},-a_i\bmod M).              \tag{2}
$$
When $i=2p$ we have $a_i=a_p$ and $a_{i+2}=2a_{p+1}$.
Thus (1) determines the two integer sums of neighboring
half-totients at $p,p'$ because $a_p+a_{p'}<M$.

Apply [Section 2 of the six-sign argument](six-strict.md#2-nearly-quadratic-growth-for-neighboring-totients)
on a fixed interior subinterval of $J/2$. The proof works on any
such interval by [Chen's estimate](chen-uniform.md) at scale
$X$. Here are the quantitative details. The five choices of $d$
each supply $\gg X/L^2$ primes. Deletions at either doubled
site cost $O(X/L^4)$ primes. Keeping a most frequent type and,
as necessary, a dyadic interval for the smaller factor gives
two families each with $\gg X/L^3$ primes. In the prime case
all pairs give different sums. In the other case the bound for
the number of ordered collisions is $O(X^2 L^2)$ by that section,
so Cauchy–Schwarz gives at least
$\gg (X/L^3)^4/(X^2 L^2)=X^2/L^{14}$ distinct sums.
The same count holds if we later lose $O(X/L^4)$ more primes
in each family.

## 2. Distinct sites and fixed signs

With the same assumptions, there is a list of
$\gg X^2/L^{14}$ different keys, each the sum on exactly $k$
distinct undeleted sites of $J$ with signs in $\{1,-1\}$, where
$k\in\{2,8\}$ is common to the list. The signs at the sites
are fixed across the list, and the number of positive signs and
the number of negative signs are constant. Thus subtracting
any two choices gives a balanced ternary relation on at most
sixteen sites.

Reserve three disjoint fixed proportional subintervals of $J$.
Use the first one for Section 1 and its two prime families.
Create two disjoint pools of undeleted sites. In each pool put
both sites $i,i+1$ of each prime in the corresponding family
and add the undeleted sites of one of the two remaining
subintervals, a different subinterval for each pool.

Each added interval contains $\gg X/L^7$ distinct keys $x_b$.
To check this, take $b=p$ prime with $p+1=2v$, where $v$ is
prime or a product $tq$ of two large primes, as in Section 1
but now at scale $2X$. This gives $\gg X/L^2$ sites even
after the deletions. In the prime case $2W_p=5v-5$, and in
the other case
$$
                   5(2W_p)+16=(5t-1)(5q-1).
$$
Thus each value of $W$ has multiplicity at most
$1+\tau(10W+16)$, where $\tau$ is the divisor count. The sum
of the squares of these bounds for $W=O(X)$ is $O(X L^3)$,
by $\tau(n)^2\le\tau_4(n)$ and summing over three factors
of an ordered factorization into four. Cauchy–Schwarz proves
the stated bound. Keep one possible $b$ per different key.

If either pool has at least $X^2/L^{14}$ distinct sums of
two keys at different sites, use them with $k=2$. Otherwise
in each pool choose a single unordered representation of
every such two-term sum. In one pool, let $i$ run through
the doubled prime starts of its family and $b$ through the
distinct added keys. A pair $(i,b)$ fails if the chosen
representation $\{u,v\}$ of $x_i+x_b$ meets $\{i,i+1\}$.
For each sum its chosen representation permits at most four
failing values of $i$, and the sum and $i$ determine $b$.
There are at most $4X^2/L^{14}$ failures. Fix a single $b$
with at most $O(X/L^7)$ failures, discard those starts and
write for each survivor
$$
          2x_i-x_{i+1}+x_b=x_i+x_u+x_v-x_{i+1}.              \tag{3}
$$
The right side uses four different sites. Perform this
construction independently in the other pool.

By Section 1 the sums of one right side from each pool give
$\gg X^2/L^{14}$ distinct keys, since the two added terms
are fixed translations. Every representation uses eight
different sites with six positive and two negative signs.
Choose one representation per distinct key. Assign a sign
independently and uniformly to every site, retaining only
representations agreeing with all assigned signs. Their
expected proportion is $2^{-8}$. A fixed successful coloring
gives the claimed list.

## 3. An elementary counting bound

Let $\mathcal Y$ be a finite nonempty set in $G\times\mathbb F_2^r$
for an abelian group $G$. Let $g_1,\dots,g_d$ be elements
whose binary coordinates are linearly independent. Set
$\mathcal Z=\mathcal Y\cup\bigcup_{j=1}^d(\mathcal Y+g_j)$.
Then
$$
                   d|\mathcal Y|\le|\mathcal Z|\log_2|\mathcal Z|.       \tag{4}
$$
Indeed make the binary coordinates of the $g_j$ coordinate
vectors by changing basis. For binary $u$ let $n_u$ count
points of $\mathcal Z$ over $u$. The directed edges
$y\to y+g_j$ from one binary value $u$ to a neighboring $v$
number at most $\min(n_u,n_v)$ by injectivity. Summing this
bound amounts to counting the directed cube edges on
$\{u:n_u\ge l\}$ for each integer $l\ge1$ and adding.

A set of $N$ vertices of a binary cube carries at most
$N\log_2 N$ directed edges. Split along a coordinate, leaving
$a,b$ vertices in the two halves. Induction gives the bound
since the cross edges number at most $2\min(a,b)$ and
$$
       a\log_2 a+b\log_2 b+2\min(a,b)\le(a+b)\log_2(a+b).
$$
Use $0\log_2 0=0$. The inequality is concavity of binary entropy
above its chords on $[0,1/2]$ and $[1/2,1]$. This proves (4).

## 4. Dimension of the lift

Take $16X\le M\le X^2$. Let $\mathcal R$ consist of all balanced
ternary rows $y$ on $I$ of support size at most eighteen with
$\sum_i y_i x_i=0$. In particular this matrix uses only low keys.
Then
$$
       \dim_{\mathbb F_2}\ker \mathcal R
                      \ll (M/X)L^{15}.                         \tag{5}
$$
Consequently over $\mathbb Z/2^H\mathbb Z$, for any $H$,
every solution of $\mathcal R z=0$ is determined by that many
entries of $z$, with the entries to use chosen from the low keys.
The same entries work for all $H$. Indeed select a maximal square
minor of odd determinant and invert it modulo $2^H$ to express
the corresponding coordinates using all the others.

To prove (5), write $\ell_i$ for the $i$th coordinate functional
on the binary kernel, in a fixed basis of its dual.
Split $I$ in two consecutive halves. Use the signed list of
Section 2 on a fixed proportional interval inside the first half,
with one chosen representation per key. Adjoin to each key
the sum of the $\ell_i$ with those same coefficients. This gives
a set $\mathcal Y$ of $\gg X^2/L^{14}$ points in the product
of the key group and the binary dual. From the second half choose
a basis $\ell_j$ of the span of the functionals there. For each
basis member use the translate by $g_j=(x_j,\ell_j)$.

On the union of all these translates each key determines its
binary coordinate. Indeed a projected equality gives a row in
$\mathcal R$ by subtraction. The signs are fixed in the first
half, the extra sites in the second half are fresh, and both
representations have the same mass. Hence the two sums of
coordinate functionals agree. As all keys of sums here have
$O(X)$ possible integer coordinates and $M$ possible cyclic
coordinates, the union has size $O(XM)$. Including the
untranslated $\mathcal Y$ costs another $O(XM)$.
Apply (4) to get the bound in (5) for the dimension contributed
by the second half. Reverse halves and add the bounds to prove (5).

## 5. Implication for strict returns

Fix $M=2^{\lceil\log_2(XL)\rceil}$, $H=\lfloor .8X\rfloor$.
Consider balanced ternary $y$ of support size at most 24 with
$$
       W(y)=0,\qquad P(y)\equiv0\bmod M,\qquad A(y)\ne0 .
$$
The notation is that of [Section 1 of the six-sign proof](six-strict.md#1-statement).
The three levels are $m,1+v_2(A(y)),m+2$ with $m=1+v_2(P(y))$.
Indeed $0<|A(y)|\le48X<M$ eventually and $P(y)\ne0$ as in
[the visibility argument](six-strict.md#4-the-missing-bit).
The drop is at least $\log_2 L-O(1)$ and the normalized endpoint
errors are $O(1/L)$. For $m\le H$ this gives a visible strict
return and odd current pairing at $\gg X/L$ legal depths.

If there is no such visible return, the actual high labels
$z_i=P_{i-1}\bmod2^H$ satisfy $\mathcal R z=0$. For a row
with $A(y)\ne0$ this follows directly. Otherwise choose a
disjoint six-sign return $v$ at $b=1+1/256$, $t=1/512$ in
[the six-sign theorem](six-strict.md). This ensures
$M\mid P(v)$ and $A(v)\ne0$. Apply the assumption to $v$
and $v+y$, and subtract. Thus (5) leaves only $O(L^{16})$
free high labels on the entire interval, improving the
[power-sized count for fixed support](replacement-lifts.md#2-arbitrary-indices-with-more-signs).

Rationality is compatible with this bound. In that case the
exact low-key relations annihilate the corresponding real
tails for large $X$, by the common odd denominator and
$M/X\to\infty$. The proof does not establish a failure of
the high equations.

### 5.1. With four more signs

Let $\mathcal R_{22}$ allow up to 22 sites in Section 4. For
$16X\le M\le X^{2-\delta}$ and any fixed $0<\delta<1$ we have
$$
       \dim_{\mathbb F_2}\ker \mathcal R_{22}
                           \ll_\delta (M/X)L .
$$
Indeed the [three-sum estimate](chen-triples.md) lets us replace
the list of Section 2 by $\gg X^2$ distinct keys on at most ten
sites. Use the [construction with three doubled starts](strict-window.md#3-a-positive-density-of-short-corrections)
on an interior interval in either half of $I$. Use no reserved
sites. Only the low keys are needed here. Every replacement in
that construction is a low-key equality by definition, so the
hypothesis about high keys there can be omitted. The two sums
of neighboring half-totients are recovered since their first
sum is below $M$. In the blue triangle case the exceptional
count is $O(XM)=o(X^3/L^6)$ throughout this range. All signs
are fixed by parity. Adding one fresh site and subtracting
two representations now costs at most $2(10+1)=22$ sites.
Equation (4) gives the stated bound since $|\mathcal Y|\gg X^2$
and $|\mathcal Z|\ll XM$.

In particular at the modulus of Section 5, absence of a visible
strict return on at most 28 sites leaves just $O(L^2)$ free high
residues. Apply the same disjoint six-sign argument separately
to each row of $\mathcal R_{22}$.

## 6. Predicting an individual high prefix from sparse observations

This section gives a prediction with **no free high residues**.
One can also test two predictions against each other without
reading either true high prefix, as in Section 7. The count below
concerns observed totients, with no claim of efficient search
through all the sums.

For this application increase the modulus to
$M=2^{\lceil\log_2(XL^3)\rceil}$, and keep $H=\lfloor .8X\rfloor$.
Fix $J$ as in Section 1. Use integers
$$
           7\le m\le\lceil L/\ln L\rceil,\qquad
                 N=\lceil X^{2/m} L^{21}\rceil .
$$
Here $m$ counts pools. In each pool independently sample $N$
ordered pairs $i,j$ uniformly with replacement from those
integers with $i,i+1,j,j+1\in J$. Read the low keys at the four
sites and the three half-totients beginning at each start.
In particular we know the key (1) and the **exact** prefix sum
$-a_i-a_j$ of the corresponding formal vector
$$
                     2e_i-e_{i+1}+2e_j-e_{j+1}.
$$
Here $e_i$ denotes a coordinate vector. Each formal vector has
mass two. Its exact prefix sum uses no high bits from the
observations.

Choose a target block $b,\dots,b+D-1$ in $I$ disjoint from $J$,
using either of the following choices.
$$
 \begin{array}{c|cc}
             & D & k\\ \hline
 \text{short block}&\lceil26\log_2 L\rceil &\lfloor D/2\rfloor\\
 \text{single target terms}&\lceil L^{22}\rceil &1 .
 \end{array}                                                     \tag{6}
$$
Read the low keys throughout the block and the intervening
half-totients. This requires at most $D+\log_2 M+O(1)$ consecutive
totients. In the short block only $O(\log L)$ sites on the
forward side are needed, besides the backward low prefix.

The sample succeeds with probability $1-o(1)$, simultaneously
for every such target block. Success can be verified from the
observations alone. For a successful sample the procedure below
predicts $P_{b-1}$ modulo $2^{H-D}$, or reports inconsistency.
An incorrect prediction or an inconsistency implies a visible
balanced ternary strict return using at most
$$
                         S_*=8m^2+4m+2k+6                       \tag{7}
$$
sites. Its normalized endpoint error is $O(S_*/L^3)=o(1)$,
and it has odd pairing at $\gg X/L$ legal depths.

The number of observed totients per batch is $O(mNL+D)$.
For fixed $m$ this is $O_m(X^{2/m}L^{22})$, so **any fixed
positive exponent** is possible, with bounded support in the
second version of (6). Taking $m=\lceil L/\ln L\rceil$ gives
$O(L^{25})$ observations in either version. Repeating independently
until success has the same expected bounds. The resulting claims
about prediction and visibility are deterministic for each
successful batch.

### 6.1. Removing the doubled coefficients locally

With probability $1-o(1)$ all four sites of all sampled pairs
are distinct, since the chance of a repetition is
$O((mN)^2/X)=o(1)$. Require this for success. For the set of
sampled sites, put $F=\lceil100(m^2+\ln L)\rceil$. Call a site
$i$ usable if for any set of at most $F$ blocked sites we can
write
$$
       x_i=\sum_{j\in U}x_j-\sum_{j\in V}x_j,\qquad
            |U|=|V|+1\le m,\quad U\cap V=\varnothing
$$
on sampled sites avoiding $i$ and the blocked sites.
This can be tested on the sampled low keys alone. There are at most
$$
                      O(Fm(mXM)^{1/m})                         \tag{8}
$$
unusable sites. Indeed for each of them fix a blocking set
preventing the representation. Among unusable sites retain a
fraction at least $1/(2F+1)$ with none blocking another. In every
induced undirected conflict graph the average degree is at most
$2F$, so greedily select a vertex of degree at most $2F$ and
remove it and its neighbors. All sums of $m$ distinct retained
keys are different, since a collision after cancelling common
terms gives a forbidden replacement of any remaining site.
If $n_0\ge m$ sites were retained, then
$(n_0/m)^m\le\binom{n_0}m\ll mXM$ by counting the keys.
This proves (8), including the case $n_0<m$.

Discard any sampled pair with a site that is unusable. The
replacements themselves may use discarded sites.

### 6.2. Many keys remain

Take one remaining pair from each pool, adding its formal key
(1) to those of the others. Require for success that the set
$\mathcal A$ of these sums satisfies
$$
                   |\mathcal A|\ge X^2/L^{16}.                 \tag{9}
$$
To prove high probability fix, for analysis only, a list
from Section 1 of $R\gg X^2/L^{14}$ different keys with one
ordered pair per key. Each draw hits this list of pairs with
probability $\gg L^{-14}$. With probability $1-o(1)$ every
pool initially has at least $n=\lceil X^{2/m}L^6\rceil$ hits.
Their mean is $\gg nL$ in each pool, so even Chebyshev and a
union bound suffice. Conditional on enough hits, the first $n$
hits per pool are independent uniform draws from the list.

There are $n^m$ choices of one hit index per pool. For different
choices the probability of equal sums is at most $1/R$, by
conditioning on all but one draw used on just one side. Thus
the expected fraction of ordered collisions including the
diagonal is at most $n^{-m}+1/R\ll L^{14}/X^2$. By Markov this
fraction is at most $L^{15}/X^2$ with probability $1-o(1)$.

On this event and the event of distinct sites, the removals in
Section 6.1 leave at least $(1-o(1))n^m$ of these choices.
Indeed each discarded hit affects $n^{m-1}$ choices, and (8)
is $o(n)$ uniformly since $Fm=O(L^3)$ and
$(mXM)^{1/m}\ll X^{2/m} L^{4/7}$. The number of collisions can
only decrease. Cauchy–Schwarz proves (9). The actual procedure
uses all the remaining pairs and requires no membership test
in the reference list.

### 6.3. The prediction

Translate $\mathcal A$ by the sums of the target keys over all
$k$-element subsets of the $D$ sites. The number of indexed
choices of subset is at least $L^{21}$ in either case of (6).
The resulting keys occupy a space of size
$O((m+k)XM)=O(X^2L^4)$. By (9), two translations for different
target subsets overlap. Use one representation on each side
and subtract them to obtain a formal vector $w$ with
$$
       \sum_i w_i=0,\qquad W(w)=0,\qquad M\mid P(w).
$$
The target subsets differ, so $w$ is nonzero.

Write $\epsilon_r$ for their signed difference at $b+r$,
$0\le r<D$. Iterating the prefix recurrence gives
$$
 P(w)=\eta P_{b-1}-z,\qquad
 \eta=\sum_{r=0}^{D-1}\epsilon_r2^r,\qquad
 0<|\eta|<2^D,                                                   \tag{10}
$$
where $z$ is known. Explicitly $-z$ is the difference of the two
exact formal prefix sums from the pools plus
$\sum_r\epsilon_r\sum_{j=0}^{r-1}2^{r-1-j}a_{b+j}$.
The prescribed high equation is $\eta P_{b-1}\equiv z\bmod2^H$.
Put $\nu=v_2(\eta)<D$. If $2^\nu\nmid z$, report inconsistency.
Otherwise divide by $2^\nu$ and invert the odd cofactor to
predict $P_{b-1}$ modulo $2^{H-\nu}$. In particular this
predicts it modulo $2^{H-D}$.

For rational $S$ with odd denominator part $q$, $qT(w)$ is
an integer divisible by $M$ for large $X$, as in Section 5.
Its magnitude is $O_q((m+k)X)=o(M)$, so $T(w)=0$ exactly and
$2^H\mid P(w)$. The tail recurrence gives
$$
                   T(w)=\eta s_{b-1}+z                         \tag{11}
$$
since (2) has tail $a_i$. Thus in the rational case every
collision gives the same exact real prediction $s_{b-1}=-z/\eta$.

### 6.4. A wrong prediction gives a visible strict return

A wrong prediction or an inconsistency forces $2^H\nmid P(w)$.
After cancelling pairs common to the two sums, $w$ has support
at most $8m+2k$ with at most $4m$ doubled coefficients. Replace
one copy of each doubled term using Section 6.1, with the
appropriate sign and avoiding the original support and all
previous replacements. This is possible since $F$ suffices
for large $X$. Every change is a balanced ternary low-key
relation of support at most $2m$. The resulting vector is also
a balanced ternary low-key relation, with support at most
$$
             8m+2k+4m(2m-1)=S_*-6 .
$$
At least one of these rows $y$ must have $2^H\nmid P(y)$,
by subtraction.

We explain how to ensure both $A\ne0$ and odd current pairing
despite the possibly growing support. Choose two disjoint
auxiliary six-sign returns $v,v'$ as in Section 5, also disjoint
from $y$, possible by their disjoint count. They have nonzero
$A$ and low keys summing to zero, since $X^{1/256}>2L^3$
eventually. If either is visible we are done. Otherwise
$2^H\mid P(v),P(v')$. At $\gg X/L$ legal depths the vector $v$
has odd current pairing and $v'$ has even current pairing.
Indeed use the [translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
to make one current site from $v$ prime $3\bmod4$ and all the
other sites of these two bounded supports even in half-totient.
At least half those depths have the same current parity on $y$.
If it is even add $\pm v$, and if odd add $\pm v'$, choosing
the sign to avoid $A=0$. The result is balanced and ternary,
is visible, and has odd current pairing throughout these depths.
Its nonzero $A$ has magnitude at most $2S_*X=o(M)$, so
the middle level is strictly lower than the entering level.
Its real tail has the same size bound and the normalized endpoint
error is $O(S_*/L^3)$ as asserted.

The existence of these additional signs follows from an incorrect
prediction. Finding the actual signs or checking the individual
high prefix directly may require further data.

## 7. Comparing predictions without the true high prefix

There is an exact test which reads only the data in Section 6
at two consecutive scales. Take $b=b_X=\lfloor2.55X\rfloor$,
with a common choice of (6) and, for example, $J=[2.41X,2.49X]$.
At every large $X$ use any successful batch and any overlapping
translations as in (10). Form the rational prediction
$R_X=-z/\eta$. Put $\Delta=b_{X+1}-b_X$, either two or three.
Test the equality
$$
           R_{X+1}=2^\Delta R_X
                    -\sum_{j=0}^{\Delta-1}2^{\Delta-1-j}a_{b_X+j}.
                                                                    \tag{12}
$$
All entries used here are in the observed windows. In the short
version $R_X$ has denominator at most $2^{\lceil26\log_2 L\rceil}$.

A failure forces a visible strict return from one of the two
scales. Indeed, if the two prescribed high equations in Section
6.3 hold, then $P_{b-1}+R_X$ has two-adic valuation at least
$H-D$ at each scale, by (10). The true prefix recurrence shows
that the difference of the sides of (12) has two-adic valuation
at least the smaller of these bounds. On multiplying by the
product of the two denominators $\eta$ in (10), this difference
becomes an integer of magnitude $2^{o(X)}$, since
$D\le O(L^{22})$ and $|z|\ll (m+k) X 2^D$ at both scales.
It must vanish. Hence a failure forces $2^H\nmid P(w)$ at one
scale, which suffices in Section 6.4.

For **every** sequence of successful choices, (12) fails at
unbounded scales if and only if $S$ is irrational.
Indeed rationality gives (11) with zero left side eventually.
Conversely, if (12) always holds after one scale then
$R_X-s_{b_X-1}$ grows by the exact factor $2^\Delta$ in each
successive step. Since both terms are $2^{o(X)}$ in magnitude,
the difference is zero from that scale onward. A single rational
tail implies rationality of $S$.

The test therefore gives an obstruction involving only sparse
data even when the predicted labels have linearly many bits.
It leaves open whether any of these identities fail at
unbounded scales for the actual totients.
