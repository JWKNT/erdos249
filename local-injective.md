# Unconditional separation for neighboring totients

Use $a_n=\varphi(n)/2$ for $n\ge3$,
$t_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and write $|u|_M$ for distance
to $M\mathbb Z$. Let $X$ run over large powers of two and put
$$
 h=\lfloor c\sqrt{\ln X}\rfloor
$$
for a sufficiently small absolute $c>0$. For any fixed integer
$D$ on this dyadic block with
$2\log_2 X\le D\le 4\log_2 X$ define
$$
 W_i(n)=\sum_{j=1}^D2^{D-j}a_{n+i+j}\qquad(0\le i<h).
$$

**Theorem.** For all but $O(X/\sqrt{\ln X})$ starts
$X\le n<2X$, all $2^h$ subset sums of the $W_i(n)$ are pairwise
separated modulo $2^D$ by more than $n e^{-100h}$.
This applies to the depth of [the local test](experiments/local.md),
discarding the one start $n=X$ where the formula for $D$ changes.
The assertion here concerns a shorter list of columns and requires
no hypothesis on the series.

The proof first controls ordinary real differences of subset sums
of the tails at the opposite end of the interval. Two close
congruences a suitable distance apart would force one of these
real differences to be small.

## 1. Separation in the real tails

For $y\in\{-1,0,1\}^h\setminus\{0\}$ put
$$
 U_y=\sum_{i=0}^{h-1}2^i y_i,\qquad T_y(r)=\sum_{i=0}^{h-1}y_i t_{r+i}.
$$
Then $1\le |U_y|<2^h$. We show that except at $O(Xe^{-h/3})$
integers $X\le r<2X$ we have, simultaneously for all these $y$,
$$
 |T_y(r)|>r e^{-40h}.
 \tag{1}
$$

Take $t=e^{20h}$, $J=\lceil5\log_2 t\rceil$, $Y=t^5$.
Write
$$
 b_j=\sum_{\substack{0\le i<h\\i<j}} 2^{i-j}y_i,\qquad
 R_y(r)=\sum_{j=1}^J b_j\prod_{\substack{p\le Y\\p\mid r+j}}(1-1/p),
$$
where $p$ runs over primes. Then $|b_j|\le1$ and for $j\ge h$
we have $b_j=2^{-j}U_y$. Expanding $2T_y(r)/r$ gives the
untruncated sum with factors $\varphi(r+j)/r$. Replacing their
denominators by $r+j$ costs $O(h^2/X)$, since
$\sum_{j\ge1}j|b_j|\ll h^2$. The tail beyond $J$ costs at most
$2^{h-J}$ and the primes above $Y$ cost $O(J\ln(3X)/Y)$ since
each remaining argument has at most $\log_2(3X)$ prime divisors.
In particular, uniformly in all $r,y$,
$$
 \left|2T_y(r)/r-R_y(r)\right|\le e^{-90h}
 \tag{2}
$$
for large $X$.

Apply [the finite record comparison, equation (10)](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers)
with $A=1$, $q=1$, and the above $t,J,Y$ (there $Y$ is called $y$).
It applies to the **single event** that some $y$ has
$|R_y(r)|\le3e^{-40h}$, which depends only on the recorded residues.
Its probability differs from the one for independent uniform residues
at each prime by
$$
 O(t^{-2})+X^{-1}\exp(C_1''(\ln t)^2)
 \ll e^{-40h}+X^{-1/2}
$$
on choosing $400C_1''c^2<1/2$ and $c$ below the fixed frequency
threshold there divided by $20$.

In the independent model consider the primes
$e^{8h}<p\le e^{16h}$. Each can hit at most one shift in
$1,\dots,J$. The probability that none hits any shift in
$h\le j<2h$ is
$$
 \prod_p(1-h/p)\le e^{-h/3},
$$
since the sum of $1/p$ in this band tends to $\ln 2$ by
partial summation of the [prime number theorem](https://dlmf.nist.gov/27.12).
This one exceptional event is common to all $y$.

Now fix $y$ and one such $j$. For every assignment with a hit
there in this band, remove one hitting prime, treating it as
hitting none of $1,\dots,J$. For each resulting assignment the
possible primes $p$ for reinsertion are among the no-hit primes
in the band. Reinsertion multiplies the probability of the
record by $1/(p-J)$, since a specified hit has probability
$1/p$ and no hit has probability $1-J/p$. It changes $R_y$
by $-b_j f_j/p$, where $f_j$ is the product in the $j$-th
term before reinsertion. The elementary product estimate
[(5) of the density proof](carry-density.md#2-an-exponential-sum-over-primes)
gives $f_j\gg1/\ln Y$. Thus the resulting values from two
distinct choices of $p$ differ by at least
$$
 |b_j| f_j e^{-32h}\gg 2^{-2h}e^{-32h}/h>6e^{-40h}.
$$
At most one choice can land in the required interval. Summing
over the assignments before reinsertion gives probability at
most $2e^{-8h}$ for a hit at this $j$ and the required small
value. Multiple ways to remove a prime can only overcount.
Summing over the $h$ possible shifts and at most $3^h$ patterns
now costs $O(h3^h e^{-8h})$. Together with the common exception,
the record comparison and (2), this proves (1).

## 2. Two nearby bad starts

Call $n$ bad if some $y$ satisfies
$|\sum_i y_i W_i(n)|_{2^D}\le n e^{-100h}$. By
$W_i(n)=2^Dt_{n+i}-t_{n+D+i}$ and
$t_{n+i}\equiv 2^i t_n\pmod1$, there is an integer $a$ with
$$
 2^D(U_y t_n-a)=T_y(n+D)+R,\qquad |R|\le n e^{-100h}.
 \tag{3}
$$
In particular $|U_y t_n-a|\ll Xh\,2^{-D}$, by
$0\le t_m\le(m+2)/2$.

Suppose both $n$ and $n+j$ are bad in the same block with
$$
 100h\le j\le \tfrac12\log_2 X .
$$
Write $U=U_y$ and use $U',a'$ for the analogous data at $n+j$.
The difference
$$
 2^j U'(Ut_n-a)-U(U't_{n+j}-a')
$$
is an integer since $2^jt_n-t_{n+j}$ is integral. Its absolute
value is $O(2^{j+h}Xh\,2^{-D})=o(1)$, so it is zero.
Using $|U'|\ge1$ in (3) gives
$$
 |T_y(n+D)|\le n e^{-100h}+O(2^{h-j}Xh)<(n+D)e^{-40h}.
$$
By (1) there are only $O(Xe^{-h/3}+\log X)$ possible earlier
starts $n$, allowing for $n+D\ge2X$.

Discard these exceptions. In each interval of
$\lfloor\tfrac12\log_2 X\rfloor$ successive starts all remaining
bad starts are within $100h$ positions of the first one. Partitioning
the block into such intervals, with a possible shorter final interval,
gives $O(Xh/\ln X)$ bad starts in total. This proves the theorem.

Under rationality of $S$ the exception bound would improve to
$O(X e^{-h/3})$. Indeed $t_n$ would eventually be on a fixed
rational grid, so (3) would force $U_y t_n=a$ immediately and
then (1) would exclude the start. The range of $h$ in this proof
is below the order $\log_2 X$ needed for the pigeonhole collision
under rationality. Thus this separation does not settle the problem.

## 3. A restriction on all collisions in the longer list

Now let $m$ be the full length in the local test, or any positive
integer $m\le4\log_2 X$, fixed on the block. Put $L=\ln X$.
Fix a positive integer $b$ which may vary with $X$ and take
$$
 H=\left\lfloor c_0\sqrt{L/b}\right\rfloor,\qquad
 b\ln(m+1)\le H,
$$
where $c_0>0$ is an absolute constant chosen sufficiently small.
Allow all nonzero ternary vectors $y$ on $0,\dots,m-1$ whose
support is covered by at most $b$ integer intervals of total
length at most $H$, counting integer positions.

**Claim.** Unconditionally, except at $O(X e^{-H/3})$ integers
$X\le r<2X$, every such $y$ satisfies
$$
 \left|\sum_i y_i t_{r+i}\right|>r e^{-40H}.
 \tag{4}
$$
If $S$ is rational then at all but $O(Xe^{-H/3})$ starts the
same vectors satisfy
$$
 \left|\sum_i y_i W_i(n)\right|_{2^D}> n e^{-100H}.
 \tag{5}
$$
In particular, for the full local test, rationality forces
collisions at every sufficiently large start, yet almost every
start would require **every** nonzero collision to use more than
$$
 \left\lfloor c_1\left(\frac{\ln X}{(\ln\ln X)^2}\right)^{1/3}\right\rfloor
$$
active positions for some absolute $c_1>0$. Indeed take this many
singleton intervals. The condition $b\ln(m+1)\le H$ holds for
this $b$ if $c_1$ is sufficiently small. The implication from
(4) to (5) is exactly (3) and the fixed rational grid argument,
since the number of nonzero entries is at most $H$ regardless
of the span of the support.

### 3.1. Transferring a sparse set of shifts

Set $J=\lceil100H/\ln 2\rceil$ and $Y=e^{100H}$. For any set
$\mathcal D$ of at most $R=H+bJ$ distinct positive shifts through
$m+J$, the distributions of the following records in the integer
and independent models of Section 1 differ by $O(e^{-12H})$
in total variation. Record full residues at primes $p\le2R$.
At $2R<p\le Y$ record the residue if it hits any shift, and a
single no-hit symbol otherwise. In particular, if several shifts
coincide modulo $p$, use just one class for each common residue.

We give the quantitative changes to the
[record comparison proof](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers).
Here $R\asymp bH$, $H\gg L^{1/3}$ and $R=O(H^2)$ by the
assumption on $b$. For each block
$(Y^{2^{-s-1}},Y^{2^{-s}}]\cap(2R,Y]$ the independent mean
number of hits is $O(R)$ by the prime reciprocal sum estimate,
since the hit probability is at most $R/p<1/2$. Use the least
even truncation order $B'\ge C R$, with $C$ a sufficiently
large absolute constant. The probability in the independent
model of no hit at any specified subset of the block primes
is at least $\exp(-O(R))$. The expected binomial coefficient of
order $B'+1$ of the hit count on that subset is at most
$(O(R)/(B'+1))^{B'+1}$ by independence, so it is at most
$e^{-20R}$ times that no-hit probability.

Consequently the same upper Bonferroni products and error bound
(11) of the cited proof give total independent-model truncation
error $O(e^{-15R})$ after summing over all patterns with at most
$B'$ hits in each block. The same factorial moment bound covers
the omitted patterns in both models, with the additional Chinese
remainder errors in the integer model. More explicitly, the
omitted patterns are bounded by the sum of the binomial
coefficients of order $B'+1$ over the blocks, and these too are
expanded into prescribed residues and transferred.

There are $O(\ln H)$ blocks. The number of terms, counting
multiplicity in all expansions, is at most
$$
 (2R)^{2R}(1+\ln H)^{O(1)}
 \prod_{s\ \mathrm{used}}(B'+2)^2
             (R Y^{2^{-s}})^{2B'+1}
 \le \exp(O(RH)).
$$
Indeed at most $B'$ prescribed and $B'+1$ additional hits per
block occur, each with at most $R$ possible residues, and
$\sum_s 2^{-s}\le2$. Each term costs at most $1/X$ in the
Chinese remainder comparison. Since $RH\ll bH^2\le c_0^2 L$,
choosing $c_0$ small makes the total rounding error $O(X^{-1/2})$.
This proves the asserted transfer.

### 3.2. Varying a prime just after the last occupied position

There are at most $(m+1)^{2b}3^H\le e^{4H}$ patterns $y$,
using two endpoints per interval and allowing empty intervals.
For fixed $y$ truncate each tail after $J$ terms and use the
products up to $Y$ for the totient ratios, as in (2). This needs
only the shifts
$$
 \mathcal D=\bigcup_{i:y_i\ne0}\{i+1,\ldots,i+J\},
 \qquad |\mathcal D|\le H+bJ.
$$
The error for $2\sum_i y_i t_{r+i}/r$ is
$O(H(m+J)/X+H2^{-J}+H\ln(3X)/Y)\le e^{-90H}$ for large $X$.
For the truncated expression a small value means absolute value
at most $3e^{-40H}$.

Write $u=\max\{i:y_i\ne0\}$. For $1\le j\le H$ the coefficient
of the product at shift $u+j$ in the truncated expression is
$$
 2^{-j}\sum_{\substack{i\le u\\u+j-i\le J}} 2^{i-u} y_i.
$$
Its absolute value is at least $2^{1-H-j}$, since the leading
entry is $\pm1$ inside the sum and at most $H-1$ smaller
distinct powers can oppose it. The same reinsertion estimate
as in Section 1, with $e^{8H}<p\le e^{16H}$, therefore gives
probability at most $2H e^{-8H}$ of a small value together with
a hit on one of these $H$ shifts. In this band $p>m+J$, and
each reinsertion costs the probability ratio
$1/(p-|\mathcal D|)$. Apply Section 3.1 to this joint event
of a small value and at least one hit for the specified $y$.
The probability of no hit is at most
$e^{-H/3}$, which alone would be too large to sum over patterns.

For this last event transfer it once for each possible $u$,
using only the $H$ shifts after $u$. In fact its independent
probability is at most $e^{-H/2}$ for large $H$, since the
prime reciprocal sum tends to $\ln 2>1/2$. Thus the total
exceptional proportion is at most
$$
 O\big(m e^{-H/2}+e^{4H}(H e^{-8H}+e^{-12H})\big)
 =O(e^{-H/3}).
$$
Here $\ln m=o(H)$. This proves (4).

### 3.3. Unconditional bounds when there is room for the determinant

Set $P=\lfloor D-m-\log_2 X-3\log_2 L\rfloor$. For $P>0$
the proportion of starts violating (5) is unconditionally at most
$$
 \frac{m+100H}{P}+O(e^{-H/3}+L/X).
$$
Indeed in Section 2 take $m+100H\le j\le P$. Now the moment
bound is $|U|<2^m$, so the determinant has magnitude
$O(2^{j+m-D}XH)=O(H/L^3)=o(1)$. Its vanishing again implies
$|T_y(n+D)|\le n e^{-100H}+O(2^{m-j}XH)$, contradicting (4)
outside the stated exceptions. Partition into intervals of
length $P$ as before.

In particular (5) holds almost everywhere for $m=o(\ln X)$
throughout the allowed depth range. For the full length
$m=(1+o(1))\log_2 X$ and the larger depth $D=4\log_2 X$,
at least a proportion $1/2-o(1)$ of all starts satisfy (5).
These statements concern only patterns with the specified
support restriction.
