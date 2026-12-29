# Optimal first harmonic prediction by inspecting the actual inputs

We distinguish valuation queries **at actual physical inputs**
from arbitrary affine queries. At cost below one third of the
remaining log range, even an adaptive search through the
actual inputs leaves a uniform loss in predicting the true
omission. We determine the cost curve in this range and
test for a departure from it in the intact actual phases.
No departure is asserted. At a cost above one half of
the remaining log range, input queries can identify the
entire row by §6.

## 1. Statement

Use the original [odd pairing](paired-disjoint.md), a
legal strict gap $G$, any legal step $h=2p_*\Pi$ and any
start $t$ in the ordinary consecutive scan. Write
$$
 \begin{gathered}
    m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad w=\sqrt B,
    \qquad P=m/10,\quad\Pi=\prod_{p\le P}p,\qquad H=2h,\\
    N=\lfloor X^{.8}\rfloor,\quad N\le r<2N,\quad
    L=\lfloor\log_2(X/(m e^{w/4}))\rfloor,\qquad Z=X2^{-L}.
 \end{gathered}
$$
Here $r$ is a uniform integer row, $p$ denotes primes and
$p_*\in[m^3,2m^3]$ is prime with $p_*\nmid G+j$ for $|j|\le3m$.
Write $F_P(n)=\prod_{p\le P,\ p\mid n}(1-1/p)$,
$\chi_P(n)=\mathbf1_{(n,\Pi)=1}$ and
$\Delta_a f(t)=f(t+a)-f(t)$. Use the original terms
$$
 \begin{aligned}
 V(n)&=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d)
                =nF_P(n)-\varphi(n)-\chi_P(n),\\
 D_j(t)&=\Delta_h\Delta_G\sum_{\ell=1}^j2^{-\ell} V(t+\ell),\\
 A_i(t,r)&=D_L(t+Hr)-D_m(t+ih),\\
 Y_i(t,r)&=D_\infty(t+Hr)-D_\infty(t+ih),\qquad U_i=A_i-Y_i .
 \end{aligned}
$$
Thus $A_i$ is the finite actual turn and $U_i$ the true
omission, for either $i=0,1$.

Take $1\le D\le X^{.8-\xi}$ with $\xi>0$ fixed as in
[Adaptive Records §1](paired-intact-adaptive-records.md).
For fixed $C_0>0$ take any integer $1\le k\le\exp(C_0 w)$.
Fix $0<\epsilon<1/4$ and set
$$
      R=(\kappa-\epsilon)\ln(N/D),
       \qquad\kappa=\begin{cases}
          1/3&\text{for input queries},\\
          1/4&\text{for free queries}.
       \end{cases}
$$
At each start fix $c\in[0,R/B]$ and allow the initial residue of the row
modulo $D$ and an adaptive tree of individual valuation
queries as in Adaptive Records. Fix the prime bound $Y'$ in advance with
$\ln(2Y')=o(m)$ and $Y'\ge m^2$. On each possible branch
the queries at primes $p$, counted with repetitions, obey
$$
                    \sum_{\rm queries}\frac{\ln p}p\le c B .
$$
For **input queries** each valuation must be at one of
the actual remote addresses
$$
       t+Hr+u+\ell,\qquad u\in\mathcal U=\{0,h,G,h+G\},
                              \qquad 1\le\ell\le L .
$$
Reference addresses are independent of the row. For **free
queries** any integer affine form is allowed. The input
restriction applies to the form itself, including when
its choice depends on previous answers.

Write the optimal mean prediction for a turn $S$ as
$$
   \mathcal P_k(S;c)=\sup_{\text{trees}}
       \mathbb E_r|\mathbb E_r(e(kS)\mid\text{transcript})|,
                         \qquad e(x)=\exp(2\pi i x).
$$
It is unchanged under a constant rotation. For each prime
$p>mB^5$ define
$$
 \begin{aligned}
   J_p&=\max(0,\lfloor \log_2(kZ/p)\rfloor),\\
   a_p&=\#\{u\in\mathcal U:\quad
        u'-u\bmod p\in[1,L]\ \text{for some }u'\in\mathcal U\},\\
   \Lambda&=4\sum_{p>mB^5}J_p/p,
       \qquad A=\sum_{p>mB^5}a_p J_p/p .
 \end{aligned}
$$
Here use the least nonnegative residue. For free queries
replace $a_p$ by four. Uniformly in these choices, trial
parameters and starts, with $d=\min(c,A)$,
$$
 \boxed{\displaystyle
     \mathcal P_k(U_i;c)=
       \exp\left(-\Lambda+d+\frac A\pi\sin(\pi d/A)\right)+o(1).
                         }                                      \tag{1}
$$
Take the sine term as zero for $A=0$. Here
$$
   \Lambda=\frac{2}{\ln 2}
               \left(\frac14+\frac{\ln k}w\right)^2+o(1).
$$
The optimum to $o(1)$ uses no adaptivity.

For input queries $a_p\le3$ since one of the four offsets
modulo $p$ has cyclic distance to the next distinct offset
at least $p/4>L$ (taking distance $p$ for a singleton).
Thus at $k=1$ the uniform upper bound
for predicting the omission by these queries is
$\exp(-1/(32\ln2))+o(1)$ even with the full budget $R$.
Free queries already reach $1-o(1)$ at budget $\Lambda B$.

For a finite signed test take $k=1$. At each start let
$\Delta(t)$ be the supremum over $c,D$ and both query
rules of the absolute difference between
$\mathcal P_1(A_0;c)$ and the explicit exponential in (1).
Although the allowed affine forms need no size bound,
there are only finitely many row partitions at each scale.
One could use $A_1$ instead since these differ by a rotation.
Use the simultaneous weight and central taper of
[Four Advances §1](paired-intact-four-advances.md)
with negligible boundary ratio, writing a bar for the
normalized taper average. Set $H_i(t)=\mathbb E_r\|Y_i\|$
and $g_i(t)=\Re\mathbb E_r(e(U_i)-e(A_i))$.
For both references with this same weight,
$$
     [g_i]_\omega\ge \frac{2.57}{2\pi}\,\bar\Delta-o(1).
                                                               \tag{2}
$$
Indeed the difference of the two prediction optima is
bounded by the row mean of $|1-e(Y_i)|$, at most $2\pi H_i$.
Apply (1) and Four Advances. Both (1) and (2) concern
the original odd pairing. In particular an approximation
of the intact actual first harmonic to mean absolute error
$o(1)$ by an input tree, on a positive proportion of
starts with positive taper density, would give positive
constant gains at both references. The full evaluation by
the divisor identity is not known to meet this budget.

## 2. Conditional means on each branch

### Reduction to prime hits

Dropping the reference rotates the omitted unit by a constant.
For the remote omission put $C=10(C_0+2)$, $Y=m\exp(Cw)$,
and use just the future labels
$$
       n=t+Hr+u+L+j,\qquad u\in\mathcal U,\quad
                                 1\le j\le Cw.
$$
These addresses are all distinct. Indeed $h\gg m$ and
$p_*\nmid G+j'$ for $|j'|\le3m$, while $p_*\mid h$.
Freeze $n/X$ to $x_n=(t+u+L+j)/X$ in the Euler formula.
Keep the contributions
$$
       \pm kZ2^{-j} x_n F_P(n)
           \left(1-\prod_{\substack{P<p\le Y\\p\mid n}}(1-1/p)\right)
$$
with signs of the negative remote tail.

These replacements cost $o(1)$ in mean chord. In detail,
$F_P(n)$ is constant on the rows, the removed $\chi_P$
terms cost $O(k2^{-L})$ and the freezing costs $O(kZHN/X)$.
In the remote tails at $j\le 3m$, each prime above
$P$ other than $p_*$ has hit probability at most $1/p+1/N$.
Use $V(n)\le n\sum_{p>P,\ p\mid n}1/p$ for removed slots
and the same reciprocal majorant for deleting Euler factors.
The total remaining cost is at most a constant times
$$
  kZ\left(\frac{2^{-Cw}}P+\frac1Y+\frac1{p_*}
                                  +\frac BN+2^{-3m}\right)=o(1).
$$
Here use $\sum_{p\le5X}1/p\ll B$, and $V(n)\le n$
for the far tail after $3m$.

Use the independent prime model of Adaptive Records for
the joint law of the transcript and the required hits.
Indeed append all the future labels as valuation tests
through $Y$, at cost $O(w\ln Y)=o(m)$ absorbed by
decreasing $\epsilon$ slightly. In the input case the
number of possible forms at small primes is polynomial
in $m$, as required for the $1/3$ constant. We can
retain the actual distribution of the initial residue.
The total variation comparison suffices for mean
conditional moduli, since by duality this mean is the
supremum of correlations with unit-valued functions
of the original transcript, excluding the appended
future queries.

The probability of a hit at $P<p\le mB^5$ is
$O(w\ln B/B)=o(1)$ over all labels by Mertens.
At larger primes discard those dividing $HD$ or a
difference of distinct future labels. This costs
$O(m(1+w^2)/B)$ primes by size, hence probability
$o(1)$ summed over $O(w)$ labels by the original row
count before fixing the residue. The same probability
bound applies in the model by the joint comparison.
Each remaining prime hits at most one future label.
The probability of two primes hitting one label is
$O(1/w)$ over the labels, by independence across primes
and the reciprocal sum $O(1/w)$ in the range. Finally
deleting primes $p>kZ2^{-j}$ in each slot costs
$$
       \ll\sum_{j\ll w}\sum_{p>\max(P,kZ2^{-j})}
                        kZ2^{-j}/p^2=O(1/w)
$$
by prime counting.

Thus in the model we can use a product over the
remaining primes $p>mB^5$, at cost $o(1)$ in mean.
Each prime contributes one unless one of the following
labels hits. In that case it contributes $e(\theta_{puj})$,
where
$$
   n=t+Hr+u+L+j,\quad 1\le j\le J_p,\quad
   \theta_{puj}=\pm k Z2^{-j} x_n F_P(n)/p .                 \tag{3}
$$
Summing the reciprocal masses at each slot by Mertens,
as in [Poisson §4](paired-poisson.md), gives the
claimed value of $\Lambda$.

For input queries the label at $(p,u,j)$ can be tested
precisely if some $u'-u\bmod p$ lies in $[j,L+j-1]$.
Replace this interval by $[1,L]$ by dropping the primes
dividing any nonzero $u'-u-d'$ with $d'$ within $O(w)$
of $0$ or $L$. The union costs $O(mw/B)$ primes by size,
hence $o(1)$ total mass after multiplying by $O(w/p)$.
No offset difference other than zero itself lies within
these short ranges, by the gap and step conditions.
For each surviving prime call a future label accessible
if such a query exists. Its accessibility is independent
of $j$ in this range. Free queries allow all listed labels.

### Conditional prediction

Given a transcript in the model the prime coordinates remain
independent, since replay of the path imposes separate
conditions on each prime. Let $T$ be the set of listed labels
tested by the path, meaning that the first class of a
nonconstant reduced valuation query equals their class at the
specified prime. We claim the conditional modulus is, up
to $o(1)$ in mean,
$$
       \exp\left(-\sum_{(p,u,j)\notin T}
                        \frac{1-\cos(2\pi\theta_{puj})}p\right).
                                                               \tag{4}
$$
Sum only over the retained labels of (3).

To see this, at a prime $p$ whose query count $h_p<p/3$
has produced no first-class hit, the conditional residue
is uniform outside the tested classes. Thus its conditional
factor is
$$
     1+\sum_{(u,j)\text{ untested}}
                \frac{e(\theta_{puj})-1}{p-t_p},
$$
where $t_p\le h_p$ counts the distinct tested classes.
The logarithm of its modulus gives the corresponding terms
in (4), with total error over primes
$$
    O\left(\sum_{p>mB^5}\frac{w^2}{p^2}
                +\sum_{p>mB^5}\frac{w h_p}{p^2}\right)=o(1)
$$
by the branch budget. After any first-class hit the prime
factor is known and its modulus one. Before the count
reaches $p/3$, the conditional probability of a first
such hit at a query is at most $2/p$. The expected cost
of charging $O(w/p)$ for each such prime is therefore
$o(1)$ by the same bound on the second sum.

For primes with at least $p/3$ queries the entire exponent
in (4) for these primes is $o(1)$ by the branch budget,
since at most $O(m)$ such primes occur. At the first time the count
reaches $\lceil p/3\rceil$, either the residue modulo $p$
is known from a tested hit or the residue remains uniform
over at least $p/2$ possibilities. Thus conditionally on
this history the probability of a surviving untested label
hit there is $O(w/p)$. Sum over the first such histories
for all these primes to get a negligible probability.
On all remaining paths the factor of each such prime is
determined by the tested hits, up to an error of $o(1)$
in mean absolute value on averaging. Their known product
has modulus one. This proves (4).

## 3. Phase distribution over accessible queries

For any prescribed subset of pairs $(p,u)$, independent
of $j$, use all their retained labels $1\le j\le J_p$.
Uniformly in this subset, the measure of their
$\theta_{puj}\bmod 1$, using mass $1/p$ per label,
agrees against each fixed continuous function to $o(1)$
with the same total mass times uniform measure on the
circle. In particular this applies to the accessible set,
of mass $A+o(1)$.

Indeed fix $u$ and a nonzero integer $l$. For
$z_j=kZ2^{-j}$ let $c_j$ be the signed multiplier
$\pm x_n F_P(n)$ at this offset. It is independent of
$p$ with $1/B\ll |c_j|\ll1$. Cauchy bounds any such
subset sum at mode $l$ by
$$
 \left(\sum_{mB^5<p\le kZ}p^{-1}\right)^{1/2}
 \left(\sum_{mB^5<p\le kZ}\frac1p
         \left|\sum_{j\le J_p}e(l c_j z_j/p)\right|^2
             \right)^{1/2}.
$$
The first sum is $O(1/w)$. In the second, pairs with
$|j-j'|\le10\ln B$ cost $O(\ln B)$ by that same bound
and $J_p=O(w)$.
For $j'>j+10\ln B$ the inner prime sum is
$$
      \sum_{mB^5<p\le z_{j'}}\frac1p
                e\left(\frac{l(c_j z_j-c_{j'}z_{j'})}p\right)
                          \ll_l 1/B .
$$
This is the partial summation bound of Poisson §4.
Indeed the numerator has magnitude between $\gg z_j/B$
and $O_l(z_j)$, so the reciprocal substitution in the
integral has lower endpoint at least one, and the prime
counting error there remains $o(1/B)$ since $kZ/P$
is at most $\exp(O(w))$. Thus these pairs cost $O_l(1)$.
The Cauchy bound tends to zero. Trigonometric approximation
proves the assertion.

## 4. Optimizing the budget

Write $f(x)=1-\cos(2\pi x)$. By §3 the total exponent
cost before any queries is $\Lambda+o(1)$. Each tested
class removes its cost $f(\theta_{puj})/p$ once. The
total removed mass $\sum_T1/p$ cannot exceed $d+o(1)$,
because the budget ratio $\ln p/B$ on these primes is
between one and $1+O(1/w)$ and only accessible labels
can be tested. Consequently the removed cost on any path
is bounded by
$$
       \inf_{0\le a\le2}
       \left(ad+A\int_0^1(f(x)-a)_+\,dx\right)+o(1)
            =d+\frac A\pi\sin(\pi d/A)+o(1).
$$
Here §3 applies uniformly in $a$ by a finite mesh.
For $A>0$ the integral optimizer uses the upper fraction
$d/A$ of the values of $f$, namely the interval of
that length centered at $1/2$. This proves the upper
bound in (1).

Conversely sort all accessible retained labels in
decreasing order of $f(\theta_{puj})$. Query their
first classes in that order, via one valuation of
an allowed form per label, until the next would exceed
the budget or the list is exhausted. The tested mass
is $d+o(1)$ since individual weights vanish uniformly,
$\ln p/B=1+O(1/w)$ and $A$ stays bounded. The removed
cost attains the preceding upper bound to $o(1)$.
Indeed for this tested mass the identical variational
formula using the actual discrete measure is exact,
by taking $a$ between the last tested and first untested
values, or using the appropriate endpoint. Apply §3.
Finally (4) and expectation give the lower bound in
(1), using only this fixed list of valuation queries.

## 5. Steps and genuine gaps with no predictive advantage

For input queries, on all but $o(1)$ of the legal auxiliary
step primes at each fixed strict gap,
$$
                             A\le\Lambda/2+o(1).
$$
In fact there is a set of $1-o(1)$ of step primes in
$[m^3,2m^3]$ independent of the gap such that, for these
steps and all but $o(1)$ of the **occurrences of controlled
strict pairs** of [Gap Rate §2](paired-intact-gap-rate.md),
$$
                             A=o(1).                         \tag{5}
$$
Here superimpose legality, and count pairs with multiplicity
as in that reference. Thus even the full allowed adaptive
budget gives the same prediction as no queries in (1),
uniformly in the start and harmonic. The same pair
exceptional set works for all the stated step primes.

Indeed in computing $A$ only primes
$mB^5<p\le m\exp(C_1w)$ enter, for a sufficiently large
fixed $C_1$. Any accessibility comes from a difference of
the form $\pm h,\pm G,\pm h\pm G$. Consider the differences
involving $h=2p_*\Pi$. For each fixed $G,p$ the fraction
of step primes causing one of these lies in
$$
                       O(Bm/p)
$$
by counting all integers in the relevant residue classes
of $p_*$ and using the prime supply. Legality removes at
most $O(m^2/B)$ step primes by the same divisor count as
in Disjoint. Consequently the average contribution to $A$
from these differences is $O(Bwm\sum_{p>mB^5}p^{-2})=o(1)$.
The remaining differences $\pm G$ allow at most two accessible
columns per prime since $p>2L$. Markov proves the first
assertion, and also gives a common set of steps with $o(1)$
contribution from $\pm h$ alone.

It remains to handle all differences involving $G$ in
the controlled family. Before the final selection, its
parameter lines of Gap Rate §2 have nonzero step of size
$X^{O(1)}$, total length $X m^{O(1)}$, and number at most
$X^{1-2\delta}m^{O(1)}$ for a fixed $\delta>0$. The selected
count is at least $X m^{-O(1)}$. Discard lines of fewer than
$X^\delta$ consecutive parameters, at negligible relative cost.

On one longer line write $G_n=G_0+b_0 n$. Primes in the
above range dividing $b_0$ cost at most
$O((m/B)w/(mB^5))=o(1)$ in $A$. For all the others, fix
any step prime and put $X_p(n)=4J_p/p$ if some difference
involving $G_n$ meets the accessibility condition, zero
otherwise. It suffices to use $J_p$ at the largest allowed
harmonic. For independent uniform prime residues of $n$ the
sum has mean
$$
           O\left(wm\sum_{p>m B^5}p^{-2}\right)=o(1)
$$
since only $O(m)$ residue classes per prime are possible.
Its centered moment of any fixed even order $2l$ is
$\ll_l m^{-l+o(1)}$. Indeed repeated prime indices are
necessary in every surviving monomial, so at most $l$
distinct primes occur. There are at most $m^{1+o(1)}$
primes, and each centered factor costs $m^{-1+o(1)}$.
The same moment bound holds for uniform parameters on the
line. The product of the primes in each term is
$m^{O_l(1)}$, so CRT comparison over the line costs at
most $X^{-\delta}m^{O_l(1)}$ in total.

Markov at threshold $1/B$ for the centered sum, with $l$
large enough, pays for the entire polynomial ratio of the
total length to selected count and for all $O(m^3)$ step
primes at once. This proves (5).

### Independence at the level of the future labels

For the same typical pairs and steps the following stronger
statement holds. Fix any $C_2>0$. Keep the hit indicators
$$
             p\mid t+Hr+u+L+j,\qquad
     mB^5<p\le m\exp(C_2w),\quad 1\le j\le C_2 w,\quad
                      u\in\mathcal U .
$$
Their joint law with any input-query transcript is within
$o(1)$ in total variation of the product of their actual
marginal laws, including the initial residue as part of
the transcript.

Apply Adaptive Records §1 to the transcript and these
indicators. In the model remove the primes dividing $D$,
the endpoint exceptions of §2 and the primes for which
any listed future class is accessible by an input query.
Their total probability of any future hit is $o(1)$
by the same estimates as for (5), replacing $J_p$ by
$\lceil C_2 w\rceil$ in the whole indicated band.
Charge the deterministic hits on divisors of $D$ before
conditioning on its residue. Thus these indicators can
be set to zero.

At each remaining prime and fixed initial residue, even
revealing the **full table** of all input valuations at
this prime in the model costs $O(wm/p^2)$ in total variation
from independence of its future labels. Indeed a future
hit of probability $O(w/p)$ and an input hit of probability
$O(m/p)$ are mutually exclusive, with constant tables on
each corresponding miss. For two such random tables differing
from fixed default tables on disjoint events of probabilities
$q_1,q_2$, the total variation from the product is $2q_1q_2$
by splitting into the four cases.
Summing over primes costs $O(w/B^5)=o(1)$. The future
indicator law in this reduced model is independent of the
initial residue, because the progression index has uniform
first digit at every remaining prime and $D$ is invertible
there. Taking an adaptive transcript as a function of the
full input tables and restoring the original law proves
the assertion. Only the adaptive transcript with its
branch budget was transferred by CRT.

## 6. Reading the whole row at one half of the residual logarithm

The threshold for near-perfect first-harmonic omission
prediction with input queries is between one third and
one half of $\ln(N/D)$, by (1) and the next argument.

Fix $D\le X^{.8-\xi}$, $W=\ln(N/D)$ and $\epsilon>0$.
At branch budget $(1/2+\epsilon)W$ an adaptive tree of
input queries identifies the entire row except on
probability $o(1)$. This is uniform over all trial parameters
and even after fixing the initial residue modulo $D$.
Thus at this budget the optimal prediction tends to one
for **every** unit on the rows. This includes both the
actual and omitted first harmonics. The result does not
distinguish those units.

Indeed the total log mass of primes in
$(m/10,L]$ coprime to $D$ is at least
$$
                   .9m-\ln D+o(m).
$$
Since $\ln N=.8m\ln2+O(1)$ this exceeds $W$ by at least
$.34m$ for sufficiently large scales. Choose some of
these primes with log mass $W+O(\ln m)$ and product
strictly larger than $N/D+1$. They are coprime to $H$.
For each such prime $p$, the $p$ addresses
$t+Hr+\ell$, $1\le\ell\le p$, test all possible row
classes modulo $p$. Query in that order until the first
hit, proceeding to the next prime, and stop on exhausting
the budget. When all classes are obtained CRT determines
$r$ exactly in its original interval.

Without the budget stop, the required cost is the sum of
the individual hit indices weighted by $(\ln p)/p$.
Each hit index is uniform on $[1,p]$ up to variation
$O(p e^{-W})$, and two indices at distinct primes have the
product law up to $O(m^2 e^{-W})$, by counting on the
progression of length $e^W+O(1)$. Thus the mean cost
is $W/2+O(\ln m)$, and variance $O(W\ln m)$.
Chebyshev proves the assertion.

With log mass $(1+\eta)W$ for sufficiently small fixed
$\eta>0$ the same calculation shows that the path law
in [Adaptive Records](paired-intact-adaptive-records.md)
fails by total variation tending to one at this budget.
Indeed under the independent prime model the test finishes
with probability $1-o(1)$ too, but the chance of the
resulting complete class being consistent with any row is
$O(e^{-\eta W})$.
