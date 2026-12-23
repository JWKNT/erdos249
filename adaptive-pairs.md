# Predicting a repeated tail after seeing small prime factors

Put
$$
 a_n=\varphi(n)/2,\qquad s_r=\sum_{j\ge1}2^{-j}a_{r+j},\qquad
 F_y(r)=\sum_{0\le i<h}y_i s_{r+i}.
$$
The [affine pair estimate](affine-pairs.md) excludes most matches
on a short prescribed list of lines. Here the list can depend on
the answers to divisibility tests, including tests at the primes
used to prove separation. The total number of possible lists can
be much larger than the allowed length of any one list.

## 1. Statement

Take a progression of distinct integers $r=r_0+b t$ in $[X,5X]$,
$1\le t\le N$. Let $c>0$ be a sufficiently small absolute constant,
and choose any integer
$$
       20\ln\ln X\le h\le c\sqrt{\ln N}.
$$
Write $Z=1000h$ and $Y=e^{128h}$. Consider any deterministic rule
using the following data.

1. Read $t\bmod p$ at all primes $p\le Z$. For every prime
   $Z<p\le Y$, one may ask up to $h$ questions of the form
   $t\equiv a\bmod p$. The next prime and residue to test may
   depend on all previous answers. Stop after finitely many
   questions. Call the resulting list of answers the transcript.
2. From this transcript choose at most $e^{h/6}$ predictions.
   Each prediction may first partition $[1,N]\cap\mathbb Z$ into
   at most $N^{4/5}$ disjoint arithmetic progressions. The
   partition may be different for each prediction and transcript.
   On each part, write $t=t_0+m u$ with $m\ge1$ and $u$ running
   through consecutive integers from zero. Predict
   $r'=c_0+b'u$ with integer coefficients, allowing $b'=0$.
   Also choose two positive real weights $A,B$ and a list
   $y\in[0,1]^h$ with $\max_i y_i=1$. These can all depend on
   the part and transcript, but not further on $u$.

Extend the rule by an empty prediction list on answer sequences
that cannot occur at an actual parameter. Only answers received
so far are needed to check this condition.

**Theorem.** The number of $t$ for which any prediction has
$r'\in[X,5X]$, $r'\ne r$, and
$$
          |A F_y(r)-B F_y(r')|
                       \le\max(A,B)\,X e^{-100h}                 \tag{1}
$$
is $O(N e^{-h/3})$, uniformly in the rule. In particular a single
tail is allowed by taking $y_0=1$ and all other entries zero.

Here are several ways to use the data in the theorem.

* The first stage gives the list of primes through $Y$ dividing any $h$
  specified shifts of $r$, including the shifts defining Euler
  products on one side of the proposed match. If $p\mid b$,
  divisibility at $p$ is already known. One can choose subsequent
  shifts adaptively.
* Any rounded affine prediction $r'=\lfloor \alpha t+\beta\rfloor$
  with real coefficients chosen from the transcript is allowed.
  Indeed take integers $1\le q\le\lceil\sqrt N\rceil$ and $a$
  with $|q\alpha-a|\le1/\sqrt N$ by Dirichlet approximation.
  On each progression $t=v+qu$ the prediction minus $au$ is
  a monotone integer function changing at most
  $O(1+\sqrt N/q)$ times. This takes $O(\sqrt N)$ parts in total.
  In particular a prescribed line need only give an integer
  prediction at the points of interest.
* On $[X,2X]$ one may even test $\lfloor X f(r/X)\rfloor$
  for any twice continuously differentiable $f$ selected by the
  transcript with $|f''|\le1$. Use an interval of consecutive
  $r$ as the initial progression. On intervals of length at most
  $\sqrt X$ the linear Taylor approximation has error at most one
  after multiplication by $X$. The three rounded affine predictions
  with corrections $-1,0,1$ therefore cover the test, each using
  $O(X^{3/4})$ parts when $N\asymp X$.
* One may start by partitioning the entire range into any disjoint
  progressions of length at least $\exp((h/c)^2)$ and apply a
  different rule on each. For example take $h=C\ln\ln X$ rounded
  up with fixed $C\ge20$. One can first read all but
  $O_C((\ln\ln X)^2)$ binary digits by taking a sufficiently
  large block of low digits as a residue modulo a power of two.
  This leaves the stated divisibility queries available in the
  progression parameter. Summing the bounds gives
  $O(X(\ln X)^{-C/3})$ successes.

### Prime centers and near pairs

Use $r=P-1$ on the prime sample of
[repeated tails at primes](prime-collisions.md), translating
the interval slightly or using $X/2$ as the scale if needed.
With $N\asymp X$ we can take $h\asymp\sqrt{\ln X}$, so the
exception bound is $o(X/\ln X)$. Under rationality almost every
such prime must have $(\ln X)^{2\ln2-1-o(1)}$ other prime centers
with exactly its value of $s_{P-1}$. For any one rule as above,
almost every prime would have **all** its partners outside the
predicted list. The same conclusion holds for the binary weighted
sum at $r=P$ there, since its list has length
$O(\ln\ln X\cdot\ln\ln\ln X)=o(h)$ and the change of normalization
by two is immaterial.

The possible unit pairs in [prime weight matching](prime-weight-matching.md)
have separation $\le 2E/T=o(1)$ in their real tails. This is
smaller than the tolerance in (1). In the failure alternative
of that theorem almost every endpoint has many such partners,
so almost every endpoint would have to find them outside any
one such adaptive list. The present bound also applies to the
prime weights themselves if the weights are included in the
predictions. It does not limit the number of partners that can
be found by an unrestricted search over the other endpoints.

## 2. Counting adaptive records

Use a model in which the residues of an integer parameter at
different primes are independent and uniform. We compare counts
with the model twice. The first comparison controls a partition
that itself depends on the transcript.

### A majorant for one record

Consider a record that prescribes one residue modulo a squarefree
$D$, and excludes $s_p$ residues at each of some primes $Z<p\le Y$
coprime to $D$, with $1\le s_p\le361h$. Its model probability is
$$
               \frac1D\prod_p(1-s_p/p).                         \tag{2}
$$
There is a nonnegative majorant of its indicator, valid also
on formal residue assignments, with model expectation at most
twice (2). It is a linear combination of residue class indicators
with sum of absolute coefficients $O(N^{6/100})$.

For details use the [Selberg argument](odd-valuations.md#11-a-sieve-in-one-progression)
with $V=N^{1/100}$ and local densities $a(p)=s_p/p$. On squarefree
products of the sieving primes put $g(p)=a(p)/(1-a(p))$ and
extend $a,g$ multiplicatively. The mean logarithm of a product
under weights $g$ is $\sum_p a(p)\ln p\ll h\ln Y\le(\ln V)/2$
by the prime Mertens estimate and small enough $c$. Thus
$G=\sum_{d\le V}g(d)\ge\frac12\prod_p(1-a(p))^{-1}$.
Choose weights $\rho_l$ by
$$
     \sum_{\substack{l\le V\\ d\mid l}}\rho_l a(l)
                      =\mu(d)g(d)/G\qquad(d\le V).
$$
Inversion gives $\rho_1=1$ and $|\rho_l|\le1/a(l)\le l$.
Multiply the prescribed class indicator by the square of
$\sum_{l\le V}\rho_l 1_{\text{an excluded residue at each }p\mid l}$.
This majorizes the required indicator. Its expectation is
$$
 \frac1D\sum_{l,k\le V}\rho_l\rho_k a([l,k])
 =\frac1D\sum_{d\le V}\frac1{g(d)}
         \left(\sum_{\substack{l\le V\\d\mid l}}\rho_l a(l)\right)^2
 =\frac1{DG},
$$
using $1/a((l,k))=\sum_{d\mid(l,k)}1/g(d)$. Here $[l,k]$
denotes the least common multiple. Each product of indicators
expands into at most $lk$ single residue classes by the Chinese
remainder theorem. This gives the absolute coefficient bound
$\sum_{l,k\le V}(lk)^2\ll V^6$.

It follows that on any interval of $n$ consecutive parameter
values the record count is at most twice $n$ times (2) plus
$O(N^{6/100})$, with the same $N$ even for short intervals.
We need one more consequence. Fix a record $E$ for $t$ and
**any** partition into $J_0$ progressions $I$ as in Section 1.
Write $\Pr_I(E)$ for its model probability after substituting
$t=t_0+mu$ and using independent uniform residues of $u$.
Then
$$
         \sum_I |I|\Pr_I(E)
              \le 2N\Pr_*(E)+O(J_0 N^{6/100}),                  \tag{3}
$$
where $\Pr_*$ refers to the original model for $t$. To see
this, use the same majorant in $t$ on every part. After
substitution a residue class is either impossible or one
residue class for $u$, possibly modulo one. Its model mass
times $|I|$ differs from its actual count by at most one.
Sum over the parts, which partition the actual integers,
then compare the full integer sum of the majorant to its
original expectation by the same rounding bound. This proves
(3) even when $m$ shares factors with the moduli in $E$.

### Stopping on a large product

Stop the initial questions as soon as the product $R_1$ of
distinct primes above $Z$ at which an answer was positive
first exceeds $N^{1/100}$. Ignore repeated questions and questions
whose answers are already determined at that prime. Each resulting
transcript is a record as above. Its hit product is at most
$N^{1/100}Y$. The number of transcripts is at most
$$
       \left(\prod_{p\le Z}p\right)
                 \sum_{R\le N^{1/100}Y}R
                       \le N^{2/100+o(1)}.                     \tag{4}
$$
In fact the small residues, hit primes and corresponding residues
determine every answer, since at all other primes one always
answers negatively. Here $\exp(O(h))=N^{o(1)}$.

In the model the probability of stopping on a large product
is $O(e^{-h})$. This estimate also holds for a second sequence
of at most $360h$ new tests per prime, starting with any
independent conditional residues at the primes above $Z$ uniform
outside at most $h$ forbidden classes. Primes where the residue
is already known need no new tests and are omitted from the
second product. To see both bounds, at each prime with $p-s$
available residues generate an independent uniform rank from
$1$ to $p-s$. A fresh question at that prime succeeds just when
its rank in the list of distinct available residues tested reaches
the generated rank. This implements the correct conditional
probabilities even for interleaved adaptive questions. The hit
product is bounded by the product over primes with generated
rank at most $361h$, independent events of probability at most
$400h/p$. Hence, with $\sigma=1/\ln Y$, either product satisfies
$$
 \Pr(R>N^{1/100})
 \le N^{-\sigma/100}\prod_{Z<p\le Y}
       \left(1+\frac{400h}{p}(p^\sigma-1)\right)
 \le \exp\left(-\frac{\ln N}{100\ln Y}+O(h)\right)
 \ll e^{-h}.                                                    \tag{5}
$$
We used $p^\sigma-1\ll(\ln p)/\ln Y$ and
$\sum_{p\le Y}(\ln p)/p\ll\ln Y$, decreasing $c$ if necessary.
By (4) and the interval majorant, at most $O(Ne^{-h})$ actual
parameters stop on the first large product. Discard them.

## 3. A prediction inside one part

Fix a prediction number, using an empty prediction where the
list is shorter. For each nonstopped transcript $E$, take its
partition for this prediction. Work on one part $I$ and use the
independent model for $u$ conditional on $E$, omitting parts with
zero probability. This conditioning preserves independence.
At each prime $p>Z$, the residue is known or uniform outside
at most $h$ classes. In particular if $p\mid m$ the initial
questions at $p$ have deterministic answers after substitution
and impose no restriction on $u\bmod p$. Read all residues
$u\bmod p$ through $Z$.

On this part $r$ and $r'$ are affine functions of $u$. Restrict
to the interval where both are in $[X,5X]$, omitting $r=r'$.
A prediction identically on the diagonal is ignored. A part
with only one valid parameter costs at most one actual match.
Otherwise the two slopes are $O(X)$ and the intercepts are
$O(X^2)$, since $N=O(X)$. Divide the valid range using a common
grid on both coordinates of mesh $Xe^{-110h}$. The preimages
of the boxes are intervals, split at the diagonal if necessary.
There are $O(e^{220h})$ intervals per part.

Normalize $A,B$ to have maximum one. Put $J=180h$,
$$
 b_j=\sum_{0\le i<\min(h,j)}2^{i-j}y_i,\qquad
 f(v)=\prod_{\substack{p\le Y\\p\mid v}}(1-1/p).
$$
Then $0\le b_j\le1$ and $b_j\ge2^{-j}$ for $j\ge h$.
For a box with lower coordinates $V,V'$ (grid starting at $X$)
form the random variable
$$
 W=\sum_{j=1}^J b_j
   \left(\frac{A V}{X} f(r+j)-\frac{B V'}X f(r'+j)\right),       \tag{6}
$$
where divisibility is tested at the formal residues of $u$.
At actual parameters in this box, $W$ differs from
$2(A F_y(r)-B F_y(r'))/X$ by at most $e^{-105h}$. Indeed the
total error is
$$
 O\left(h2^{h-J}+J(e^{-110h}+J/X+(\ln X)/Y)\right).
$$
The last term bounds the omitted Euler factors by counting
prime divisors, and $\ln X\le e^{h/20}$. Thus a match requires
$|W|\le 3e^{-100h}$.

Reading the factors in (6) requires at most $2J=360h$ new
residue tests at any prime above $Z$. An affine form constant
modulo a prime needs no test there. Stop if the product $R_2$
of primes with new positive answers first exceeds $N^{1/100}$,
counting a prime only once and skipping already determined tests.
Under $\Pr_I$ conditional on $E$ this has probability $O(e^{-h})$
by (5). As in (4), for fixed $E,I$ there are at most
$N^{2/100+o(1)}$ resulting extended records. Each is a record
of the type in Section 2 in the variable $u$, since combining
all tests at a prime gives either a single residue or at most
$361h$ exclusions. Its exact residue modulus divides
$(\prod_{p\le Z}p)R_1R_2$.

## 4. Separation after the first questions

For each fixed box the conditional model probability of
$|W|\le 3e^{-100h}$ is $O(e^{-h/2})$, except in cases where
(1) is already impossible on the entire part. Here the model
uses all factors, without stopping on $R_2$.

First $s_v\gg X/h$ for $X\le v\le5X+h$ by the first term. The product through $Y$ is $\gg1/\ln Y$ by Mertens' theorem
and larger prime factors cost $O((\ln X)/Y)$ in total.
Also $s_v\le3X$ in this range. Since $\max y_i=1$ and all
entries are nonnegative, a necessary condition for (1) is
$\min(A,B)\gg h^{-2}$. If the slopes agree, interchange the
two sides if necessary so $r'=r+d$ with $d>0$. Then
$$
 F_y(r)-2^{-d}F_y(r+d)
     =\sum_{i<h} y_i\sum_{j=1}^{d}2^{-j}a_{r+i+j}\gg X/h.
$$
Consequently we must have $B-A2^{-d}\gg h^{-2}$. Indeed for
$B=1$ this difference is at least $1/2$, and otherwise $A=1$
so the displayed gap must be canceled up to the tolerance in
(1) by $(B-A2^{-d})F_y(r+d)$ with $F_y(r+d)\le3hX$. We may
discard the cases that fail these necessary bounds.

Merge identical affine arguments in (6). We can choose $2h$
arguments with nonzero slope, each having a rational root unlike
all other nonconstant arguments and each with coefficient of
absolute value at least $e^{-5h}$.

* If the second slope is zero, take $h\le j<3h$ on the first side.
* If the two slopes differ in absolute value and neither is zero,
  divide them by their positive gcd to get relatively prime
  integers $b_1,b_2$. On the side with $|b_i|>1$, take shifts
  $h\le j<5h$ for which $b_i$ does not divide the intercept
  plus $j$. There are at least $2h$. An equal root on the other
  side would imply that divisibility by cross multiplication.
* For opposite slopes of the same magnitude the arguments on
  opposite sides are positive on the interval and cannot be
  negatives of one another. Take $h\le j<3h$ on the first side.
* For equal slopes take $h\le j<3h$ on the later side. Where
  the earlier side contributes the same argument,
  $b_{j+d}=2^{-d}b_j$ and $V'\ge V$, so the merged coefficient
  has magnitude at least $b_j(B-A2^{-d})$. Without a coincident
  argument its magnitude is at least $b_j B$.

All the coefficient bounds follow from $b_j\ge2^{-j}$ and the
weight bounds above. In the prime band $e^{8h}<p\le e^{16h}$
discard primes dividing nonzero slopes or nonzero cross
determinants of the nonconstant arguments. Also discard primes
where $u\bmod p$ is fixed by $E$. This costs at most
$O(J^2\ln X+\ln N)$ primes by the polynomial size of the
coefficients and the bound on $R_1$. The remaining reciprocal
sum is $\ln2+o(1)$ by Mertens' theorem. At each remaining prime
the chosen roots are isolated. At most $h$ of the $2h$ chosen
roots are forbidden by the transcript, so the conditional chance
of no hit at any of the chosen positions in the entire band is
at most
$$
               \prod_p(1-h/p)\le e^{-h/2}.
$$

For a hit at a chosen position remove its prime, recording a
blank there. A blank means that no nonconstant argument is hit.
At fixed position and residual record, restoring an available
prime $p$ changes $W$ by $-a f/p$, where $a$ is the coefficient
of the position and $f$ its product before restoration. Constant
arguments never change. The conditional probability of this
hit relative to a blank is at most $1/(p-h-2J)\le2e^{-8h}$.
As $f\gg1/\ln Y$, different available primes give values
separated by
$$
               \gg e^{-5h}e^{-32h}/h>6e^{-100h}.
$$
Thus for this position and residual record at most one prime
can work. Sum over the residual probabilities and the $2h$
positions, allowing overcounting if several removals work.
This gives $O(h e^{-8h})$ in addition to the no-hit probability
and proves the conditional estimate.

## 5. Summing the bounds

For each box interval on a part $I$, sum the record majorant
from Section 2 over the extended records which either stopped
on $R_2$ or passed the test on (6). The sum of their model
probabilities is at most
$$
                     O(e^{-h/2})\,\Pr_I(E)
$$
by Sections 3 and 4. The main term for this interval is that
bound times twice its length. Summing lengths on $I$ costs
at most $|I|$. Now (3) shows that the main terms for a given
transcript are bounded by
$$
       O(e^{-h/2})\bigl(N\Pr_*(E)+N^{4/5+6/100}\bigr).
$$
These original transcript probabilities sum to at most one.
The total rounding errors, including singleton parts, are at
most
$$
   N^{2/100+o(1)}\,N^{4/5}\,O(e^{220h})\,
              N^{2/100+o(1)}\,O(N^{6/100})
                  \le N^{0.91}
$$
eventually. The factors count initial transcripts, parts per
transcript, box intervals, extended records and the error per
record. This also absorbs the summed error from (3). Thus one
prediction number costs $O(Ne^{-h/2})$ matches. Summing over
at most $e^{h/6}$ predictions and adding the first stopping
error proves the theorem.
