# Comparing adjacent starts of the remote row interval

Use the [original odd pair](paired-disjoint.md) at frequency
one. All $N$ rows stay in every trial and both original
references are tested at the same physical start. Write
$$
  g_p(t)=\min_{i=0,1}(C_i^{o,p}(t)-C_i^p(t)),\quad
  M=m^3,\quad h_0=2\Pi,\quad T=NMh_0 .
$$

**Theorem.** At every sufficiently large scale, for each
legal gap, one of these alternatives holds on the full scan
for a proportion $1-o(1)$ of the legal primes $p$, with a
common choice of alternative.

* More than $X^{.11146}$ starts per prime have $g_p>1/N$.
* More than $X^{.19999}$ starts per prime have $0\le g_p<1/N$.
  They have both relative gains in (2) of
  [the moments theorem](paired-intact-moments.md) with $D_0=h_0$
  on their contributing tiles. Both gains can be taken
  positive if $S$ is irrational.

This allows exact agreement. More generally the exponents
can be any fixed numbers strictly below $2f$ and $.2$,
respectively, with $f=.2-.1/\ln2$.

Write $\gamma=.1/\ln2$, $f=.2-\gamma$, $k=.05573<f$,
$\eta=.000005$, $H=\lfloor X^{.07}\rfloor$. Here $H$ denotes the length parameter for an average over ordinary
shifts. On any prescribed tile of $m^4T$ starts one of the following holds
for a proportion $1-o(1)$ of the legal primes, with a common choice.

* More than $X^k$ starts have $g_p>1/N$.
* More than $h_0 X^{-\eta}$ starts have $g_p<1/N$ and meet both
  relative thresholds.

Tiling and keeping the more frequent type as in the moments theorem
gives the stated full-scan exponents since $f+k>.11146$,
$f+\gamma-\eta=.199995$. The same proof works with any fixed
$0<k<f$ and $\eta>0$. Call the starts in the second count
weak successes.

The proof moves the beginning of a remote window by **one row at a time**.
There is no need to fix the membership of a packet. The change
in the imaginary projection across one step includes the entering
and leaving individual rows. Two finite lists of cuts on opposite
sides of this step give a strictly negative upper bound for the mean
projection. The first-hit signs of the reference tails can be chosen
from these lists even with arbitrary source lifts. A longer list
controls the error on the exceptional shifts.

## 1. One first event and one line

Argue on a contrary sequence with positive proportions failing
the two counts, possibly disjoint. Use the first family for the
angular estimate and propagation as in §1 of
[the drift proof](paired-intact-drift.md). The common model
and $X^{k+o(1)}$ event bound hold on the middle $19/20$
for every legal prime. This step uses only $X^k=o(N)$.
Screen the second family using §1 of
[the simultaneous theorem](paired-intact-simultaneous.md)
for $|\Im W_p|=o(m^{-1}e^{-c\sqrt B})$, $B=\ln m$, with a
fixed sufficiently small $c>0$. We also impose the following
screen for short lists of sources, which loses $o(1)$ of all primes.

For $1\le |d|\le m^{.04}$, $|e|\le100B$, $a=0,1,-1$, require
$$
 \sum_{d,e,a}
 \sum_{P<q\le m^4,\ q\text{ prime}}
       \frac1q\mathbf1_{q\mid d p h_0 + aG+ e}
                  \le m^{-.7},\qquad P=m/10.                    \tag{1}
$$
Indeed at every such $q$ the prescription fixes one class of $p$,
and counting integers gives probability $O(B/q+B/m^3)$.
The expectation is at most $m^{-.96+o(1)}$. This bound is used for the
short-list sign estimate alone.

To recall the notation, write $e(x)=\exp(2\pi\mathrm i x)$,
$w_p(t)=e(D_L^t(0)-D_\infty^t(0))$ and
$W_p(t)=\mathbb E_{N\le r<2N} w_p(t+2rh)$. The common
[periodic model](paired-intact-model.md) supplies $F_p$,
$\Xi$ and the residual
$$
 x_p(t)=e(D_\infty^t(0))/F_p(t),\qquad x_p(t+1)=x_p(t)^2 .
$$
Here $F_p(t+2h)=F_p(t)$, $F_p(t+h)/F_p(t)=\Xi(t)$.
There is an event $|1-x_p(y)|>.1$ at a retained prime in the
middle $9/10$, since otherwise §5 of the moments theorem gives
$\gg Nh_0$ weak successes at each retained prime.
Fix such $p,y$, write $h=ph_0$, and use spatial indices $i$
with physical times $y+2ih+n$, $|i|\le 30N$, $|n|\le 3h_0$.
Include the sites displaced by $h$ in checking events.
These times lie inside the angular plateau. Choose the endpoints
of an inner interval of indices with magnitudes between $10N$
and $11N$, so both endpoints have a buffer of $N X^{-.1}$ free
of any event indices in this entire ordinary range. Indeed
$X^{k+o(1)}$ indices exclude $o(N)$ choices.

Choose an integer $w\in[-h_0/2,-h_0/4]$ satisfying the following.

1. All sites, including the displaced ones, are event-free
   throughout $[w-4H,w+4H]$ in ordinary offsets.
2. The sum over $i$ of the fractions of $n\in[w-2H,w-H]$
   giving weak successes at $y+2ih+n$ is at most
   $X^{-\eta+o(1)}$.

The first exclusion costs $O(H X^{k+o(1)})=o(h_0)$. For the
second, average over $w$ and use bounded multiplicity in the
physical starts and normalized ordinary offsets. In fact
$2h>2h_0$, so the index $i$ is unique on the tested offsets.
Markov with a factor $m$ suffices.

Let $v$ be the first event offset after $w$ on the inner
interval at an **undisplaced** site. Then $w+4H<v\le0$. Put
$z=y+v-1$, $z_i=z+2ih$, and take centered lifts
$x_p(z_i)=e(a_i)$ on the inner interval. We have
$|a_{i_*}|\gg1$ at a witness, and the lifts at $z_i-s$
are exactly $2^{-s}a_i$ for all $s$ with
$$
                       v-1-s\in [w-2H,w-H].                   \tag{2}
$$
All expectations below are uniform on these $s$. Discard
$|a_i|<X^{-5}$ by setting them to zero. The remaining number
$D$ is $\le X^{k+o(1)}$ by doubling for another $10m$ ordinary
steps, and $A=\sum_i|a_i|\gg1$. Extend these truncated
coefficients by zero. Every retained index is separated from
the endpoints by the indicated buffer.

## 2. A comparison for a single cut

For every window $[j,j+N)$ inside the inner interval set
$$
 F_j=\sum_{i=j}^{j+N-1}a_i w_p(z_i-s),\quad
 W_j=\frac1N\sum_{i=j}^{j+N-1} w_p(z_i-s),\quad
 V_j=\Im(F_j\overline{W_j}),\quad R_j=\Re(F_j/W_j).
$$
The physical source is $t_j=z_{j-N}-s$. We have $W_j=\rho+o(1)$
uniformly, and
$$
                     |\mathbb E V_j|\le X^{-f+o(1)}A.        \tag{3}
$$
Indeed freeze both copies at $z+aG$ on side $a=0,1$,
at cost $X^{-f+o(1)}$ per unit mass. The unweighted CRT estimate
(6) of the moments theorem costs $X^{o(1)}(H^{-1}+X^{-.2})$
per product. It applies to any consecutive interval of shifts
of length $H$ by translation of records. The independent mean is
real since conditional on residues at primes dividing $h$ the
opened row is independent of the first copy at every other
prime, with identical distribution. No derivative is needed.

Write $\lambda_s=2\pi 2^{-s}/N$. By (2) and exact doubling
on the **common quiet interval**, the principal arguments
of the two source errors at $t_j,t_j+h$ have the form
$\lambda_s B_{j,0},\lambda_s B_{j,1}$ with real constants
independent of $s$. These constants can be arbitrarily large.
Both arguments are $O(2^{-H})$ since the quiet interval extends
past every tested time by at least $H$. This uses no absence of
events at the source all the way to $v$. In particular the actual
gain at reference zero is $o(1/N)$ uniformly, by the expansion
below. Write $u_s=\arg\Xi(t_j)/\lambda_s$, independent of $j$
since consecutive sources differ by $2h$.

Write $T_i(t)=D_\infty^t(i)-D_m^t(i)$.
In what follows $L$ denotes a list length and $L_{\rm row}$
the fixed remote truncation length. Fix a base cut $j_0$ and
an interval of at most $L$ consecutive cuts containing it, with
$L\le m^C$ for any fixed $C$. Let $A_L$ be the sum of absolute
values of all entering and leaving coefficients in this interval,
enlarged to radius $2L$ around $j_0$ if needed. At each cut $j$
prescribe the signs
$$
    \operatorname{sgn}(R_{j_0}-B_{j,0}),\qquad
    \operatorname{sgn}(R_{j_0}-u_s-B_{j,1}),                   \tag{4}
$$
using the convention $\operatorname{sgn}0=1$. If both
$\Im(e(T_i(t_j)) W_j)$ have the prescribed signs and this cut
is not a weak success, then
$$
                     V_j\le o(1) A_L + O(X^{-3}+LA/N).             \tag{5}
$$
The little-oh is uniform on the entire range of $L$.

Indeed put $Z_j=1+\mathrm i\lambda_s F_j/W_j$.
The two gains equal
$$
 \Re\left[e(T_i)W_j
     \left(1-e^{-\mathrm i\lambda_s(B_{j,i}+i u_s)} Z_j\right)
         \right]+O(\lambda_s X^{-4})
$$
where $i=0,1$ inside $B_{j,i}+i u_s$ denotes the reference
index. This follows by expanding only the remote angles, as in
§2 of [the power proof](paired-intact-power.md).
Uniformly $\Re(e(T_i)W_j)\gg1$ and $|\Im(e(T_i)W_j)|=o(1)$.
We have
$$
 1-|Z_j|=\lambda_s V_j/|W_j|^2+O(\lambda_s^2 A^2),\qquad
 \arg Z_j=\lambda_s R_j+O(\lambda_s^2 A^2).
$$
Also $|R_j-R_{j_0}|\ll A_L+LA/N$. If $i=1$ and
$|\arg\Xi(t_j)|>1$, use $1-\cos\theta\gg1$ for the
relative angle $\theta$. Otherwise there is no wrap, and
the signed sine term in the real projection is nonnegative
unless $|\theta|\ll\lambda_s(A_L+LA/N+\lambda_s A^2)$ by
(4). In the unfavorable case its loss after division by
$\lambda_s$ is $o(1)(A_L+LA/N)+O(\lambda_s A^2)$.
Finally $2^{-h_0}/\lambda_s$ is exponentially small by (2).
This proves (5). The extra error $O(LA/N)$ is negligible even when summed over
$O(D)$ cuts.

## 3. Sign selections with tails

We give the details since finite-dimensional convergence alone
would not justify optimizing over the cut. A candidate is a
cut where both imaginary signs agree with a specified pair.
Use a sufficient event at that cut, called a certificate below,
depending only on the six reference columns. Each column is at
a translate $a h+uG$ with $a=0,1,2$, $u=0,1$ from the source.

Omit the prime $p$ throughout, at a deterministic extra error
$O(1/p)$ in the sign estimate. Use the first-prime costs of §2 of the simultaneous theorem on
slots $m+l$, $l\ge1$. Require one hit at each of the two
outer columns of the specified signs at costs between $c/5$
and $2c/5$, and no other hits on the six columns through cost
$c/2$. Also require on the six columns together at most
$\exp(c\sqrt B/20)$ prime-label hits through slot
$\lceil20B\rceil$ and primes $P<q\le m^4$.
This last count includes the two chosen hits. These events imply
the requested actual imaginary signs for large $m$.
Indeed the low Euler products are $\gg1/B$ and the residual
tail of the selected slots is at most
$O(m^{-1}e^{-(c/2-c/20)\sqrt B})$. Larger slots and primes
cost $O(2^{-20B}+m/m^4)$ deterministically, using the
number of prime factors of one argument. The fixed-screen
bound on $\Im W_j$ is smaller than the winning terms.
Uniformly over the four patterns the probability of the
sufficient event tends to the same constant $\nu>0$.
The first-hit calculation applies to ordinary $s$ of stride
one, and the extra hit bound costs $o(1)$ by Markov, since
its expected count is $O(B)$.

Define $\mathcal G_L$ to be the property that for **every**
pair of real thresholds $r_0,r_1$, at least one of the cuts
$j_0+2t$, $1\le t\le L$, has the certificate with signs
$\operatorname{sgn}(r_i-B_{j,i})$, $i=0,1$. Here and below one can use an interval of radius $2L$
in (5), changing absolute constants. We only use
lists contained in the original array. We claim for some
fixed sufficiently large $C$ and $L_* =\lfloor m^C\rfloor$,
$$
 \begin{split}
 \Pr(\mathcal G_L^c)&\ll (L+1)^2 e^{-c_0 L}
                  +O(e^{-m^{.1}}),\qquad 1\le L\le m^{.02},\\
 \Pr(\mathcal G_{L_*}^c)&\ll B/H.                            \tag{6}
 \end{split}
$$
For $m^{.02}<L<L_*$ use monotonicity. Constants may depend
on the retained prime proportion. The same bounds hold on
a left-directed list.

### Small lists

On $L$ such cuts the joint law of all hit records through
$20B$ and $m^4$ can be replaced by independent prime records,
at total variation cost $O(e^{-m^{.1}})$. Indeed at one
prime use its full residue class if at least one hit occurs,
or the empty symbol otherwise. There are $O(LB)$ nonempty
symbols per prime, and the total hit-prime intensity
is $O(LB)$. Use inclusion-exclusion through order
$J=\lfloor m^{.3}\rfloor$ on nonempty records. The factorial
tail is bounded by $(C L B)^J/J!$ times $2^{O(J)}$,
and the rounding cost by $(C m^4 LB)^{O(J)}/H$.
For detail, for an arbitrary bounded test of the records,
expand by mixed differences from the all-empty record up to
order $J-1$. On inputs with at least $J$ nonempty records
the truncation error is at most $3^J\binom{D'}J$
where $D'$ is the nonempty count, by
$\binom{D'}i\le\binom{D'}J\binom Ji$ for $i<J$.
Bound the last factorial moment by the same CRT counting.

In the independent prime model couple these records to
records independent **between cuts** as well, retaining
their exact marginal law at each cut. We may couple independently
at every prime with total expected number of differing primes
$\ll L^2 B^2(m^{-.7}+\sum_{q>P}q^{-2})=o(1)$.
Indeed at $q$ the total variation distance to the product
of the cut marginals is bounded by a constant times the sum
of pairwise simultaneous nonempty probabilities in the two
models. To see this, first bound the probabilities of two
or more nonempty cuts, then use the common marginals for
exactly one and use the empty probability last.
All differences between cuts have nonzero coefficient of $h$
because of the spacing by two cuts. Their magnitudes in
the $h$ coefficient and in the slot differences are in (1).
This proves the asserted expectation by that screen.

In fact the number of cuts corrupted by this coupling
has a bounded exponential moment at a fixed small positive
exponent. In the common-residue model, one differing
prime can hit at most $C_1 B$ cuts since $4h$ is a unit
and $L<P$, allowing one cut per label. Each differing
prime that hits at most one independent-model cut thus adds
a factor at most $\exp(t(C_1 B+1))$ in the exponential
moment. In the other case, with $Z_q$ the number of
independent-model cuts hit by $q$, we have
$$
      \mathbb E e^{t Z_q}\mathbf1_{Z_q\ge2}
          \ll_t (LB/q)^2
$$
by the binomial majorant. Thus the sum over primes of the
increments of these moment factors above one is $o(1)$ by
the preceding estimate, for $t>0$ small enough that
$e^{t C_1 B}< m^{.1}$. Independence across primes proves
the exponential moment bound.

For fixed signs at all cuts the independent list has at
least $\nu L/4$ certificates except with probability
$O(e^{-c' L})$ by the binomial tail. The same conclusion
with at least one certificate in the actual list follows
by the exponential moment bound and CRT error.
The two thresholds give at most $(L+1)^2$ sign patterns,
which proves the first estimate in (6).

### A long list and simultaneous thresholds

We keep the original certificates. Dropping the extra hit-count
condition during the probability calculation costs $o(1)$, since
the total hit count has mean $O(B)$ in the cut variable by
direct progression counting for $L_*=m^{C+o(1)}$, $C>6$.

For each fixed sign pair write $I_s(j)$ for its certificate
indicator. On $j=j_0+2t$, $1\le t\le L_*$,
$$
  |\mathbb E_j I_s(j)-\nu|\le\zeta,\qquad
  |\mathbb E_j(I_s(j)-\nu)(I_{s'}(j)-\nu)|\le\zeta
                                                               \tag{7}
$$
for any prescribed small fixed $\zeta>0$ after taking
$C$ large enough, provided the two lists have no identical
labels through cost $c/2$. In particular the second estimate
holds outside $O(B)$ forbidden differences $s-s'$,
since the labels have the six indicated translations.
Indeed the stride $4h$ is invertible at all the relevant primes.
Use the one- or two-list first-hit calculation on these
progressions. For completeness, there are $O(\sqrt B)$
distinct nonzero label differences of size $O(X)$ within
one or two lists. The cost of excluding all prime hits below
$mB^2$ is $O(\ln B/\sqrt B)$. The reciprocal sum of divisors
above $mB^2$ of their product is $O(\sqrt B/B^3)$ from
its logarithm, and multiplying by the $O(\sqrt B)$ labels
still gives $o(1)$. On the remaining primes the records have
mutually exclusive nonempty labels and bounded total intensity.
The independent-prime probabilities tend to the one- and
two-list product limits by the usual Poisson calculation.
For the CRT error in $j$, truncate inclusion-exclusion at
a sufficiently large **fixed** order depending on $\zeta$,
then take $C$ large in the same factorial and rounding estimates
as above, with denominator $L_*$ in place of $H$.
This proves (7).

Approximate each chain of threshold patterns on the $L_*$
indices by a fixed collection with at most $O(1/\delta)$
members, to Hamming distance $\delta L_*$. This follows by
sorting the thresholds, using a grid of ranks and allowing
the sorted list to split ties for this approximation only.
Thus there are $O(\delta^{-2})$ pairs of fixed patterns.
For each pair choose one of the four signs occurring on at
least $L_*/4$ indices, say on the set $C'$. If a shift fails
$\mathcal G_{L_*}$ and corresponds to that approximation,
then at most $2\delta L_*$ of the indices in $C'$ have
that sign certificate. With $\delta<\nu/32$ we have
$$
             \mathbb E_j \mathbf1_{C'}(\nu-I_s)\ge \nu/8.
$$
By (7), Cauchy applied to the sum of $\nu-I_s$ over any
subfamily avoiding the forbidden differences bounds its
size by a constant, taking $\zeta<(\nu/8)^2/2$.
A greedy selection loses only a factor $O(B)$ from the
forbidden differences. Summing over the fixed collection
of pattern pairs proves the second estimate in (6).

## 4. A finite collection of adjacent rows

For any **fixed** list of cuts spaced by two as above, on
either side of $j_0$ and including $j_0$ if desired, the
certificate vectors are asymptotically independent between
cuts, each with probability $\nu$ of every specified sign
pair. Moreover they are jointly asymptotically independent
of the omitted factors $w_p(z_i-s)$ entering or leaving
between any such cuts. The latter factors converge jointly
to independent copies of
$$
         Z\sim \rho\delta_1+(1-\rho)\,\mathrm{Haar}(S^1).
                                                               \tag{8}
$$
Here cuts chosen on opposite sides are still mutually spaced
by at least two. The rows forming differences lie in two
disjoint groups near indices $j_0$ and $j_0+N$, whereas
the source indices lie near $j_0-N$.

We detail this use of [the omitted Poisson law](paired-poisson.md).
Take all fixed joint Fourier harmonics of these omitted factors,
and any fixed pattern of occurrence of certificates. Drop the
extra hit-count condition at probability cost $o(1)$. The
labels of the truncated remote sums at distinct row indices
are disjoint, since their step is $2h$ and each pair uses
only columns 0 and 1. They are also disjoint from all source
labels. This uses $p\nmid G+e$ for $|e|\le3m$ for a
difference involving both sides, and $h\gg m$ for the
others. The source cuts of spacing two have disjoint
three-column lists. There are still just $O(\sqrt B)$
distinct label differences with constants depending on the
fixed lists, so the same prime coincidence removal as in
(7) works.

The Poisson estimate is now on the ordinary $s$ progression.
To justify the variable low products, condition on the residues
through $\sqrt m$, costing a modulus $\exp(O(\sqrt m))$.
Replace each low product by the one through $\sqrt m$.
The mean cost in the linearized high-prime phase is $o(1)$. For distinct low and high primes $q,r$, count simultaneous
hits with probability $1/(qr)+O(1/H)$ before conditioning.
Summing the reciprocal weights in §§2–3 of the Poisson proof
gives cost
$$
  \ll Y\left(\sum_{q>\sqrt m} q^{-2}\right)
         \left(\sum_{r>P}r^{-2}\right)+X^{o(1)}/H=o(1),
 \qquad Y=X2^{-L_{\rm row}}=m^{1+o(1)}.
$$
Here $L_{\rm row}$ is the remote truncation length. The slot
and prime truncations, linearization, and freezing of the
linear argument cost $o(1)$ by the same reciprocal-square
bounds as in that proof. Conditional on the small residues
the shortened products still lie in $[c'/B,1]$.
Apply the independent-label transfer through order $\lceil B^2\rceil$,
with CRT rounding $\exp(O(\sqrt m+B^3))/H=o(1)$.
The active labels at source and remote positions can
equivalently be taken independent after coincidence removal,
since the cost of simultaneous Bernoulli hits at one prime
is $O(B\sum_{q>P}q^{-2})=o(1)$. Each nonzero fixed remote
harmonic contributes $\rho+o(1)$ by §4 of the Poisson proof,
uniformly in the frozen small residues, proving (8).

Consequently for a fixed neighborhood the changes of $V_j$
have the limiting description
$$
      V_{j+1}-V_j
         =\rho\Im\big(a_{j+N} Z_{j+N}-a_j Z_j\big)
                       +o_{\rm law}(1).                       \tag{9}
$$
This formula denotes joint convergence with the corresponding
coefficients along any subsequence where the coefficients
converge. The elementary error before applying (8) is
$o(1)(|a_j|+|a_{j+N}|)+O(A/N)$ by the uniform mean estimate
and $|W_{j+1}-W_j|\le 2/N$. In particular any collection of
fixed changes uses independent symmetric random variables in
the limit. We use these estimates in a homogeneous form, by
dividing all local coefficients by their local absolute sum
plus $A/N$ times a growing factor. Uniformity in these bounded
normalized coefficients follows from compactness.

## 5. The two medians and summation over all the marks

Let $\mathcal J$ be the set of $j_0$ with windows and their
$4L_*$-neighborhood in the inner interval and
$u_{j_0}=|a_{j_0}|+|a_{j_0+N}|>0$. Write $u_j$ by this
formula also outside $\mathcal J$. Then
$$
 |\mathcal J|\le2D,\qquad
             A\le\sum_{\mathcal J}u_{j_0}\le2A.
$$
Indeed every retained site, by endpoint padding, can be taken
as at least one of the two ends indicated here. In particular
if an event is close to the right boundary we use its **entry**
into the window, and near the left boundary its **exit**.
Write $U_L(j_0)=\sum_{|j-j_0|\le4L}u_j$. We will use
$\sum_{\mathcal J}U_L\ll L A$ for $L\ge1$.

Fix a large odd integer $L$, independent of the scale. For each
$j_0$ take the two lists $j_0-2t$ and $j_0+2t$, $1\le t\le L$.
Put $D_j=V_j-V_{j_0}$ on these lists. For any one of the
$\le(2L+1)^2$ possible patterns in (4), find the maximum
of $D_j$ at cuts with a matching certificate, using
$-10(U_L+LA/N)$ if there is no match. Take the minimum
of these maxima over the patterns, and denote the result by $Z$.
The error convention has magnitude larger than every
$|D_j|$ by the sliding bound. We claim that for an absolute
$c_2>0$ and positive constants $c_3,C_3$ depending on the
fixed screen,
$$
 \mathbb E Z\ge c_2 u_{j_0}
          -\big(C_3(L+1)^2 e^{-c_3 L}+o_L(1)\big)U_L
          -O_L(A/\sqrt N).                                    \tag{10}
$$

To prove (10) divide by $U_L+A/\sqrt N$. Both maxima and
minima are continuous functions of the normalized changes
for any fixed certificate pattern. There are only finitely
many possible families of threshold patterns for fixed $L$.
Thus §4 applies with an error $o_L(1)$ uniformly. In the
independent limit take the median of the $L$ changes on
each side, and call them $M_-,M_+$. Conditional on the
changes, each pattern has, except with probability
$\le 2(1-\nu)^{L/2}$, a matching cut among the upper half
on each side. Use a fixed ordering in case of ties. A union
bound over the patterns shows that the expected minimum of
the maxima is bounded below by
$$
       \mathbb E\max(M_-,M_+)
             -O((L+1)^2 e^{-c_3L})U_L
$$
in the original units, up to the stated normalization errors.
Both medians have mean zero by symmetry. All changes on the
right contain the independent summand
$$
    J=\rho\Im(a_{j_0+N}Z_{j_0+N}-a_{j_0} Z_{j_0})
$$
from (9), and none on the left do. Therefore $M_+-M_-$
is $J$ plus an independent centered variable. Jensen gives
$$
 \mathbb E\max(M_-,M_+)=\tfrac12\mathbb E|M_+-M_-|
             \ge\tfrac12\mathbb E|J|\ge c_2u_{j_0}.
$$
For the last estimate retain the larger of the two
coefficients using Jensen once more and
$\mathbb E|\Im Z_i|=2(1-\rho)/\pi$.
This proves (10). No independence from the original $F_{j_0}$
or from the parity angle was assumed.

If every pattern has a match and the entire neighborhood
of radius $4L_*$ is free of weak successes at this shift,
(5) gives
$$
 V_{j_0}+Z\le o_L(1) U_L+O_L(X^{-3}+A/N).                    \tag{11}
$$
In fact apply (5) at the maximizing cut of the actual pattern.
Let $\mathcal B_{j_0}$ denote the failure of the no-success
condition in this neighborhood. By §1
$$
                 \sum_{\mathcal J}\Pr(\mathcal B_{j_0})
                        \ll L_* X^{-\eta+o(1)}=o(1).
$$
These shifts and the shifts failing $\mathcal G_{L_*}$ cost
$O(A)$ per failure on the left of (11). Their total expected
cost is $o(A)$ since $D B/H=o(1)$.

On the remaining shifts with a missing pattern in the two
short lists, use the right-directed lists in (6) at dyadic
lengths $L,2L,4L,\ldots$, capping at $L_*$. The property at
length $L$ must have failed. At the first successful larger
length $L'$ the bound (5) at one matching cut and the
elementary sliding estimate give
$$
                 V_{j_0}+Z\ll U_{L'}+L'A/N+X^{-3}.
$$
The previous test length is at least $L'/2$. Summing over
$j_0$ and taking expectations thus gives total extra cost
at most
$$
   O(A)\sum_{t\ge L/2} (t+1)^3 e^{-c_0t}+o(A),
$$
by (6), $\sum_{\mathcal J}U_{L'}\ll L' A$, and polynomial
$L_*$. In the range past $m^{.02}$ the monotone failure
estimate at $\lfloor m^{.02}\rfloor$ beats every power of $m$.
The $X^{-3}$ terms are harmless since $A\gg1$.

Finally sum (10) and (11), using (3) and
$D X^{-f+o(1)}=o(1)$. We obtain
$$
 c_2 A\le
  O\left(A\left((L+1)^3e^{-c_3 L}
            +\sum_{t\ge L/2}(t+1)^3 e^{-c_0 t}\right)\right)
       +o_L(A),
$$
which is impossible on taking $L$ sufficiently large first.
This contradiction proves the stated count.

The restriction $k<f$ enters in the sum of the absolute unweighted mean bounds (3).
For larger $k$ their first spatial derivatives can no longer
be discarded at this point.

## 6. Keeping a constant fraction of the ordinary offsets

At any fixed prime tolerance $\epsilon>0$ the local theorem
also holds with the second count replaced by
$\gg_\epsilon h_0$ weak successes, for fixed $0<k<f$.
Otherwise there would be positive proportions failing the
strong test and having $o(h_0)$ weak successes respectively.
Use the same screens with fixed parameters. In §1 the sum
of weak-success fractions can now be made $o(1)$ by taking
an offset below twice the mean among the allowed offsets.

We strengthen $\mathcal G_L$ to require at least
$\lambda L$ matches for **each** pattern, $\lambda=\nu/128$.
For $L\le m^{.02}$ the short-list proof works even with
$2\lambda$ since it starts with $\nu L/4$ matches before
the coupling. For $L=L_*$ the approximation argument for (7)
still gives correlation at least $\nu/8$, since at most
$(2\delta+\lambda)L_*$ matches now occur on $C'$ and
$\delta<\nu/32$. For intermediate $L$, partition into full
blocks of $\lfloor m^{.02}\rfloor$ cuts plus a remainder.
The full blocks cover at least half the list. Each satisfies
the short-list estimate with $2\lambda$ since only within-block
differences are used. A union bound costs at most
$m^{O(1)}\exp(-c_4 m^{.02})$, for some $c_4>0$.
This replaces the monotonicity step of §5.

For each shift write $b_j=1$ if cut $j$ gives a weak success
and zero otherwise, extending by zero outside the domain.
Thus $\mathbb E_s\sum_j b_j=o(1)$. Keep the fixed two-sided
median test with $L$ large and odd. Discard a center $j_0$
at this shift if there is a weak success within $4L$ cuts,
or if some right list $j_0+2t$, $1\le t\le L'\le L_*$,
contains at least $\lambda L'/2$ weak successes.
The first deletion costs at most $(8L+1)\sum_j b_j$
centers. The second costs $O_\lambda(\sum_j b_j)$ by the
maximal inequality. Indeed the interval $[j_0,j_0+2L']$
has average at least $\lambda/6$. Select disjoint witnessing
intervals greedily by decreasing length and triple them
to cover all such centers. Thus the cost in (11) from both
deletions is $o_L(A)$ in expectation. On each retained
center the original short test applies, and at the first
successful larger list at least one match for the required
pattern survives. All remaining errors in §5 have the same
bounds. This proves the strengthened local theorem.

The number of complete tiles is $\asymp X/(m^4 NMh_0)$.
Taking a smaller fixed tolerance on each tile, keeping a
most frequent alternative and averaging over primes gives
**$\gg_\epsilon X^{.2}/m^7$** in the weak alternative for
prime proportion $1-\epsilon$, with the same strong exponent.
The constants can depend on $k$. For proportion $1-o(1)$
one may divide this lower bound by an arbitrarily slowly
diverging factor, by diagonalization.
