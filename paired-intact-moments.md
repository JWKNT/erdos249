# Counting simultaneous comparisons with weighted moments

Use the [original odd pair](paired-disjoint.md) at frequency one,
with all $N$ rows and both reference tests. Fix any legal gap
at each scale, and write
$$
 \gamma=.1/\ln2,\qquad f=.2-\gamma,\qquad
 h_0=2\Pi,\quad M=m^3,\quad T=NMh_0,\quad h=ph_0,\quad
 g_p(t)=\min_{i=0,1}(C_i^{o,p}(t)-C_i^p(t)).
$$

**Theorem.** In each row of this table there is a common
alternative on the full scan for a proportion $1-o(1)$ of the
legal primes $p$. Either more than $X^\alpha$ starts per prime
have $g_p>1/N$, or more than $X^\beta$ starts per prime have
$0\le g_p<1/N$.

| $\alpha$ | $\beta$ | local parameter $k$ |
|---:|---:|---:|
| $.0835$ | $.9554$ | $.0278$ |
| $.0882$ | $.9442$ | $.0325$ |
| $.0907$ | $.9221$ | $.035$ |
| $.092884$ | $.907116$ | $.03715355$ |

The starts can depend on the prime. Both gains are simultaneous
at each counted start. In the second alternative both can be
taken positive if $S$ is irrational. The proof still permits
eventual exact agreement under rationality.

Here are the parameters and the local assertion. Take
$0<k<2f/3$ and let $D_0=h_0$ or $\lfloor X^{.14}\rfloor$,
with $a=\gamma$ or $.14$ respectively. Put
$$
 u=\begin{cases}
 \min\{\max(3k/2,(10k-a)/3),12k/7\},& k\le7f/12,\\
 \min\{12k-6f,7k-3f\},& k>7f/12 .
 \end{cases}                                                    \tag{1}
$$
For any fixed $\xi>0$ and any interval $I$ of $m^4 T$
consecutive starts, one of the following counts holds for
a proportion $1-o(1)$ of the primes.

* More than $X^k$ starts in $I$ have $g_p>1/N$.
* At least $N D_0 X^{-u-\xi}$ starts in $I$ have $g_p<1/N$
  and simultaneously
  $$
    C_i^{o,p}(t)-C_i^p(t)\ge
       \min(2^{-D_0},2^{|I|/8}\Delta_i)\qquad(i=0,1),           \tag{2}
  $$
  where $\Delta_i$ is the maximum circular row discrepancy
  for reference $i$ on the middle half of $I$, over all
  rows and legal primes, as in [the power count](paired-intact-power.md).

The full-scan exponents can be any fixed numbers strictly below
$f+k$ and $.8+a+f-u$, respectively. Use each start's own
interval for the discrepancies. The table takes $D_0=h_0$.

We first choose intervals of offsets whose lengths depend on
how many row errors are significant. We test their combined
contribution against a sum of centered divisibility indicators.
A signed second moment controls cancellation. To count the
positive values, we also estimate the square of the contribution
against the fourth power of the sum.

## 1. Many intervals of offsets and rows

Suppose a positive proportion of primes fail each conclusion,
possibly on different families, along a sequence. Use
[§1 of the two-count proof](paired-intact-counts.md#1-local-statement-and-setup)
on these two families. The first has at most $X^{k+o(1)}$
exceptional pairs in total, within the [sparse bound](paired-intact-sparse.md)
since $k<.04$. The common model and the two-prime transfer
therefore give at most $X^{k+o(1)}$ events $|1-x_p(t)|>.1$
on the middle $19/20$ at **every** prime. Screen the second
family as there to retain a positive proportion of all primes
satisfying (2) of the power count.

Suppose a retained prime has such a time $y$ in the middle $9/10$.
Write $y_i=y+2ih$. Call $|i|\le4N$ occupied if there is an event
at $y_i+u$ with $|u|\le10h$. There are $X^{k+o(1)}$ or fewer
event pairs $(i,u)$ by bounded overlap. Tile $[N,2N)$ by intervals
$\mathcal J$ of $\lfloor N X^{-.12}\rfloor$ consecutive indices $j$.
Discard the remainder, intervals containing $j$ with $-j$ occupied,
and intervals on which the occupied subset of $[N-j,2N-j)$ changes.
This discards $o(N)$ indices by the number of occupations.

For each interval use the same construction independently. List
the distinct event offsets $u\in[-D_0/2,0]$ for its fixed occupied
remote subset, including zero from $i=0$. At each listed offset $b$
take $z=y+b-1$, $z_i=z+2ih$ and form the window $z_i-s$ for
$m^2\le s\le b-b_{\rm prev}-2$, using $-D_0/2-1$ initially as predecessor.
The windows are disjoint in ordinary offset and cover $D_0/2-o(D_0)$
offsets. Let $H$ be the length of a window. For now omit empty ones.
All remote indices and both source sites at $z_{-j}$ and $z_{-j}+h$
are event-free back through this window. Hence the centered angles
at shift $-s$ are $2^{-s}$ times the angles at zero shift.
Write $x_p(z_i)=e(\alpha_i)$ on the remote list, with centered angles.
At least one $|\alpha_i|\gg1$ by the event at $b$. Retain the indices
with $|\alpha_i|\ge X^{-5}$, say $D$ of them. All are occupied and
their set is fixed across the source interval. Indeed each forces
an event at an offset in $[b,b+6m]$ by forward doubling. Both source
angles at zero shift are $O(2^{-3h})$ by the same argument.
Summing $D$ over all windows for one source interval gives
$\le X^{k+o(1)}$, since each event pair can contribute at most
$6m+1$ times. For small fixed $\epsilon>0$ discard windows with
$$
                 H < X^{a-k-\epsilon}D .
$$
This costs only $o(D_0)$ offsets.

On each remaining rectangle write $a_*=\max|\alpha_i|$,
$c_i=\alpha_i/a_*$, $A=\sum|c_i|$, $F(s)=\sum c_i w_p(z_i-s)$
with the sums over the retained set. Thus $1\le A\le D$.
Fix $j_0\in\mathcal J$ and put
$$
 W(s)=W_p(z_{-j_0}-s),\qquad v(s)=\Im(F(s)\overline{W(s)})/A .
$$
If $v(s)>X^{-.07}$, at least a fixed positive proportion of
$j\in\mathcal J$ give both gains $>2^{-D_0}$ at $t=z-s-2jh$.
Indeed repeat §2 of the power count with
$\lambda=2\pi a_* 2^{-s}/N$. Sliding costs $O(\lambda A X^{-.12})$,
discarded angles cost $O(\lambda NX^{-5})$, and $s\ge m^2$
makes the Taylor remainder negligible. Both real brackets there
are $\gg\lambda A X^{-.07}$. The two outer-column sign choices
hold on a fixed positive proportion since the new packet still
has $X^{.68+o(1)}$ indices. This works for either parity state. The reference-zero
gain is $O(2^{-s}A/N)<1/N$ since its model factor is one.

## 2. A signed sum over primes

Put $Y=X2^{-L}$, $B=\ln m$, $R=X^k$, $Q=X^{k+\epsilon}$.
Throughout, choose $\epsilon>0$ small enough in terms of $k$
and the final slack. In $v$ use the two lists (6) of
[the power count](paired-intact-power.md#3-independent-residues-with-one-large-prime-prescribed).
Open $W$ as an average over $r\in[N,2N)$. In each list
freeze just the linear factors at $z+v'G$ on side $v'=0,1$.
Keep $\lfloor .2m\rfloor$ slots after $L$ and primes through
$X^{.2}$. The resulting variable $v_f$ satisfies
$$
                    |v-v_f|\le X^{-f+o(1)}
$$
pointwise. Indeed linear drift costs $O(Y(T+h+m)/X)$,
and truncating slots and primes costs $X^{-.2+o(1)}$
since each site has boundedly many prime divisors above
$X^{.2}$. The coefficients have total absolute mass one
after normalization. The indicator $\chi$ cancels exactly.

Use all primes $q\in[Q,2Q]$. Retain $i$ in $\mathcal A_q$
if its first site $b_i=z_i+L+1$ before subtracting $s$
is distinct modulo $q$ from every other site of all $D$
first lists, including its own other sites. For each $i$
this excludes only $O_k(mD)$ primes, a vanishing proportion.
Indeed the sites differ as integers by disjointness, and
each nonzero difference of size $O(X)$ has $O_k(1)$ prime
divisors in the band. Choose $\sigma_i=\pm1$ so the product
of $\sigma_i c_i$ with the signed phase coefficient at that
site is positive. Put
$$
 P_q=\sum_{i\in\mathcal A_q}\sigma_i
       (\mathbf1_{s\equiv b_i\bmod q}-1/q),\qquad
 U=R^{-1/2}\sum_q P_q .
$$
As $D\le X^{k+o(1)}$ and $D/Q=o(1)$, $|P_q|\le2$.
Furthermore, on the actual interval
$$
              |U|\ll_k D/\sqrt R\le X^{k/2+o(1)},              \tag{3}
$$
since each positive integer $b_i-s\ll X$ is divisible by
$O_k(1)$ of the primes.

Write $\mathbb E_*$ for the model taking independent uniform
residues of $s,r$ at every prime. Interpret $v_f$ in this
model as the conditional expectation over the row given all
the $s$ residues. In particular, $v_f^2$ uses two independent
row variables with common $s$. In the model the $P_q$ are
independent and centered with $\mathbb E_*P_q^2\le D/q$.

### Signed moments in the model

We have
$$
 \mathbb E_* v_f=0,\qquad
 \mathbb E_* v_f U\gg X^{-3k/2-\epsilon-o(1)},\qquad
 |\mathbb E_* v_f U^2|\le X^{-2k+o(1)}.                        \tag{4}
$$
For the free mean, condition on the residues at primes
dividing $h$. The two copies have identical common records
there. At every other prime the second copy is uniform and
independent of the first by invertibility in $r$. Hence each
mean product is real.

As in [the one-prime calculation](paired-intact-power.md#4-forcing-the-opposite-sign-by-one-divisibility-condition),
on the class $s\equiv b_i\bmod q$ with $i\in\mathcal A_q$,
the signed contribution from the target has main term
$\gg |c_i|Y/(ABq)$ after multiplication by $\sigma_i$, and
an upper bound $O(|c_i|Y/(Aq))$ in modulus. The baseline
and all nontarget effects together cost $O(Y/q^2)$.
Indeed the second copy remains free, and all other first
sites miss $q$. At the target, the change of phase in
turns has magnitude $(z/X)Y F_* B_* /(2q)$ with
$F_*\gg 1/B$ and $\mathbb E_*|1-B_*|=o(1)$ as there.
The free mean with $q$ removed stays bounded away from
zero by (10) there. Its squared modulus multiplies the
signed linear change up to a relative $o(1)$.

Summing with class mass $1/q$ gives
$\mathbb E_* v_f\sum_q P_q\gg Y/(B Q\ln X)$ since every
$i$ retains almost all primes and $BD/Q=o(1)$.
In $P_q^2$ the coefficients of the individual indicators
are bounded by $1+2D/q$ by disjointness. Thus
$\sum_q|\mathbb E_* v_f P_q^2|\ll Y(1/Q+D/Q^2)$.

For $q\ne q'$ only the mixed difference in the two prime
coordinates contributes by centering after the row average.
For a first copy $i$, let $L_{iq}$ denote the event of a hit
there by $q$. The mixed difference has modulus at most
$$
            O(Y^2/(qq'))\mathbf1_{L_{iq}}\mathbf1_{L_{iq'}}
$$
by the two-coordinate derivative estimate in §3 of the power
count, taking the absent coordinates as baseline. Also
$\mathbb E_* |P_q|\mathbf1_{L_{iq}}\le1/q+O(mD/q^2)$.
Only the designated target in this copy can intersect an
indicator, while the constant part costs at most $D/q$
times the hit probability. By independence the total
off-diagonal cost before dividing by $R$ is $O(Y^2/Q^2)$.
This proves (4).

### Weighted squares in the model

For $l=1,2$ we also have
$$
      \mathbb E_* v_f^2 U^{2l}
        \le X^{o(1)}(\mathbb E_* v_f^2+X^{-2k}).             \tag{5}
$$
Interpret the opened row average in $v_f$ as conditional expectation
in the row records given all $s$ records, so the squared variable
is represented by two independent row copies. Let $v_0$ omit the
probe primes in every frozen phase. This is independent of $U$.
At any one site the number of probe prime hits has bounded fourth
moment by independence and $\sum_q1/q=O(1)$. The $L^4$ cost of
omitting them is therefore $O(Y/Q)$ per exponential by the triangle
inequality over the geometrically weighted sites. Row averaging
and the normalized $c_i$ preserve this bound. Hence
$\|v_f-v_0\|_4\le X^{-k+o(1)}$. The model moments of $U$ through
order eight are $X^{o(1)}$ since any prime appearing
just once in the expansion has zero expectation, with all
higher moments bounded by constants times its variance. Cauchy
on the squared difference, and independence on $v_0^2$, prove (5).

## 3. Comparison to the actual interval

Let $\mathbb E$ denote the actual mean over the $H$ offsets.
We claim, for $j=0,1,2$ and $l=0,1,2$,
$$
 \begin{aligned}
 |\mathbb E v_f^j U^{2l}-\mathbb E_* v_f^j U^{2l}|
   &\le X^{o(1)}(D/R)^l(X^{-.2}+Q^{2l}/H),\\
 |\mathbb E v_f U-\mathbb E_* v_f U|
   &\le X^{o(1)} (D/\sqrt R)(X^{-.2}+Q/H).
 \end{aligned}                                                 \tag{6}
$$

### Keeping the weight in residue counts

On any progression of $s$ modulo $L_1\le X^{.45}$, only
$O_k(1)$ of the primes in the band are fixed. For the rest
the model still gives centered independent variables with
summed variances $O(D)$ before normalization. Therefore the
conditional model mean $\mu$ of $U^{2l}$ is $O_k((D/R)^l)$
since $D\ge1$, by the same expansion as for (5). We have
$$
 \mathbb E\big[\mathbf1_{s\equiv s_0\bmod L_1}U^{2l}\big]
       =\frac{\mu}{L_1}+O(\mu Q^{2l}\ln X/H).                  \tag{7}
$$
Indeed along this progression $U^l$ has a finite Fourier
expansion at frequencies of reduced denominator at most
$(2Q)^l$. Over a full period the sum of squared coefficient
moduli after combining equal frequencies is $\mu$, by CRT
and orthogonality. Distinct frequencies have circular spacing
at least $(2Q)^{-2l}$. In the actual sum of squares the diagonal
contributes $\mu(H/L_1+O(1))$ before division by $H$. Bound
each off-diagonal geometric sum by the reciprocal distance,
and each coefficient product by the average of the two
squared moduli. From any frequency the sum of reciprocal
distances is $O(Q^{2l}\ln X)$ by spacing. This proves (7),
including when the class contains at most one sample.

### Expansion of the frozen products

Apply the mixed differences of §3 of the power count,
opening two independent rows for $j=2$. The expansion of
$v_f^j$ into exponentials has absolute coefficient sum at
most one. Each exponential uses at most four copies and
total absolute phase coefficient $O(Y)$. Keep primes through
$\sqrt m$ and the step prime in the fixed modulus. For the
second line of (6) we can also keep one specified $q$ there.

Process high primes before middle primes, stopping just after
the selected product $D'$ first exceeds $X^{.2}$, so always
$D'\le X^{.4}$. For the branch majorants $A_{D'}$ in (8)
there we have
$$
                         \sum_{D'}D'A_{D'}=X^{o(1)}.
$$
Indeed each selected prime still costs $1/\ell$ in probability
from the unit coefficient of $s$ even after fixing both row
residues. For any fixed $0<\eta<1/2$ use $1-\eta$ in place
of $.9$ in (9) there. The two powers of $m$ in that bound
become $1-\eta+o(1)$ and $-\eta/2+o(1)$ respectively. This
gives $X^{o(1)}$ for the sum weighted by $(D')^{1-\eta}$.
Now use $D'\le X^{.4}$ and let $\eta$ tend to zero.

For the first line of (6) the full modulus is
$L_1=D' X^{o(1)}$. Apply (7) after fixing the residues
of $s$ and of the opened rows at this modulus. The row
counts have combined relative error $O(L_1/N)$, absorbed
in (7). Thus on an unstopped branch the transfer costs
at most $O((D/R)^l L_1 Q^{2l}\ln X/H)$ times the model
mean of its majorant. On a stopped branch bound the entire
weighted term by its nonnegative majorant times $U^{2l}$,
using (7) on the majorant. The extra model costs sum to
$(D/R)^l X^{-.2+o(1)}$ by the bound on $\sum D'A_{D'}$.
This proves the first line.

For the second line treat each specified class modulo $q$
separately, with $q$ in the fixed modulus. Then
$L_1=qD'X^{o(1)}\le X^{.45}=o(N)$. Relative to the model
class mass, the unweighted rounding cost in each branch
is $O(L_1/H)$ times its conditional majorant mean, by the
same argument as in §3 of the power count. After summing,
the error relative to class mass is at most
$X^{o(1)}(X^{-.2}+Q/H)$. This also holds with $q$ free.
The sum of the class masses with absolute coefficients,
including the centering terms, is $O(D/\sqrt R)$ by
$\sum_q1/q=O(1)$. This gives the second line of (6).

## 4. Lower bound on the number of positive offsets

Let $\theta=\Pr_s(v>X^{-.07})$, $Z=\theta+X^{-f}$ and
$R_1=Z+X^{-2k}$. In the following bounds $\lesssim$ allows
a factor $X^{O(\epsilon)+o(1)}$, and $\gtrsim$ the reciprocal
factor. We claim
$$
 \begin{aligned}
 \mathbb E|v|&\lesssim Z,\qquad \mathbb E vU\gtrsim X^{-3k/2},
   \qquad |\mathbb E vU^2|\lesssim X^{-2k}+X^{-f},\\
 \mathbb E U^2&\lesssim1,\qquad
 \mathbb E U^4\lesssim1+X^{4k-a},\\
 \mathbb E v^2U^2&\lesssim R_1,\qquad
 \mathbb E v^2 U^4\lesssim R_1+X^{4k-a}.
 \end{aligned}                                                 \tag{8}
$$
Indeed (6) with $H\ge D X^{a-k-\epsilon}$ gives errors
$\lesssim X^{k-a}$ unweighted, $\lesssim X^{3k/2-a}$
with $U$, and $\lesssim X^{2lk-a}$ with $U^{2l}$ for $l=1,2$.
Here $a>2k+f$ and $f>3k/2$. The cost of unfreezing is at
most $X^{-f+o(1)}$ times the mean absolute weight. For $U$
use Cauchy and for $U^4$ absorb the possible extra cost
in $X^{4k-a}$. Thus (4) gives the linear and signed square
estimates. Also $|\mathbb E v|\lesssim X^{-f}$, so
$\mathbb E|v|=2\mathbb E v_+-\mathbb E v\lesssim Z$ with
$v_+=\max(v,0)$. For the last line use (5), the unweighted
comparison for $v^2$ and $v^2\le|v|$.

Use $\mathbb E |v|U^2=2\mathbb E v_+ U^2-\mathbb E v U^2$.
The part with $v\le X^{-.07}$ in the positive term costs
at most $X^{-.07}\mathbb E U^2$. Thus (8) gives
$$
 \begin{aligned}
 X^{-3k}&\lesssim (\mathbb E vU)^2
             \le \mathbb E|v|\,\mathbb E|v|U^2,\\
 \mathbb E|v|U^2 &\lesssim X^{-f}+X^{-2k}
       +\min\left\{
         \theta^{1/2}(R_1+X^{4k-a})^{1/2},
         \ R_1^{1/2}\theta^{1/4}(1+X^{4k-a})^{1/4},
         \ R_1^{1/2}\theta^{1/2}X^{k/2}
                             \right\}.
 \end{aligned} \tag{9}
$$
For the first term in the minimum use Cauchy on $v U^2$
over the positive event. For the others split $vU$ and $U$,
using the fourth moment or supremum for the latter factor.

For clarity, suppose $\theta\le X^{-w}$, $w=u+\xi/2$, shrinking
$\xi$ if needed. Write $z_*=\min(w,f)$ and $r_*=\min(z_*,2k)$.
The bare error terms in (9) are negligible since
$z_*+\min(f,2k)>3k$. A contradiction follows if any one of
$$
 \begin{aligned}
 2z_*+w+\min(r_*,a-4k)&>6k,\\
 4z_*+w+2r_*&>12k+(4k-a)_+,\\
 2z_*+w+r_*&>7k
 \end{aligned}                                                  \tag{10}
$$
holds. Choose $\epsilon$ sufficiently small after the strict margins.
For $k\le7f/12$ the first line gives the first option in (1)
whenever it is minimal, and the second gives $12k/7$.
Here $4k<a$ and at $w=u$ one has $r_*=z_*=u$.
For $k>7f/12$ both $r_*,z_*$ equal $f$ at $w=u$. The second
line gives $12k-6f$ up to $k=3f/5$ where still $4k<a$.
Thereafter the third gives $7k-3f$. Increasing $w$ slightly
makes the relevant line strict in all cases.

This proves a fraction $\ge X^{-u-\xi/2}$ per retained gap.

## 5. Summation and the remaining case

Within each retained $\mathcal J$ the intervals of $z-s$ are
disjoint and cover $\gg D_0$ positions. The starts $z-s-2jh$
are distinct over all these choices. The entire possible
range of $z-s$ has length less than $2h$, so the start
determines $j$ and hence $\mathcal J$, then the window and
$s$. Thus §1 gives $\gg N D_0 X^{-u-\xi/2}$ starts satisfying
(2) and $g_p<1/N$, contradicting failure of the second count.

If no screened prime has an event on the middle $9/10$,
use [the late interval](paired-intact-power.md#5-the-remaining-case)
at every prime. With trivial parity the two relative bounds
hold on $\gg Nh$ starts there. With nontrivial parity the
magnitude of the centered argument in turns of $\Xi$ is
at least $1/3$ somewhere by doubling. This magnitude has
period $h_0$. On the preceding $\lfloor D_0/2\rfloor$ classes
it is at least $2^{-D_0/2}/3$. Use these classes with all
their lifts modulo $h$ and the [coupling of opposite classes](paired-intact-relative.md#2-two-gains-late-in-the-interval).
The second gain is $\gg m^{-3}2^{-D_0/2}>2^{-D_0}$ and the
first gain beats its relative bound by amplification on
$\gg ND_0$ starts. In either case the first gain is exponentially
small in $|I|$, hence below $1/N$. A vanishing scalar gives
eventual exact agreement and zero relative thresholds. This
again contradicts failure of the second count.

Finally use the [full-scan averaging argument](paired-intact-counts.md#4-the-whole-scan)
on disjoint complete intervals. Choosing a most frequent
alternative and averaging the failures adds $f$ to each
exponent up to arbitrary fixed slack. This proves the theorem.
