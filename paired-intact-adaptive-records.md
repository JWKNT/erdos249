# A sharp budget for adaptive valuation records

At each query we inspect the full valuation of an integer
affine form in the row index. All previous answers may enter
the next choice of prime and form. For a cost below one
quarter of the log number of rows still available after
the initial residue, the entire record follows the model
with independent prime coordinates. Above one quarter,
one prime is enough for a counterexample.

We also give a larger sufficient budget, one third, when
the menu at small primes has polynomial size. This applies
to inspections of the actual proper-divisor inputs at the
original odd pairing. The result concerns the record. It
does not distinguish the intact actual and omitted phases.

## 1. The experiment and the threshold

Take $m=1+\lfloor\log_2 X\rfloor$, $N=\lfloor X^{.8}\rfloor$
and a uniform integer row $N\le r<2N$. Choose an initial
modulus $1\le D\le X^{.8-\xi}$ with $\xi>0$ fixed. Write
$W=\ln(N/D)\asymp m$. After seeing the residue modulo $D$,
a deterministic tree makes queries
$$
                   v_p(ar+b)
$$
with integer $a,b$ and prime $p\le Y'$, where
$\ln(2Y')=o(m)$ and $v_p(0)=\infty$. Each query and the
decision to stop can depend on the preceding answers.
As in [Adaptive Pairs](adaptive-pairs.md), specify the tree
on model branches too, for instance by stopping on histories
impossible on the actual interval.

In the model retain the true distribution of the initial
residue. Given that class, write $r=r_0+Du$. For each
prime $p$ use an independent uniform $p$-adic value of $u$,
that is, independent uniform base-$p$ digits. Use the same
digits for every query at this prime.

**Theorem.** Suppose for some fixed $\epsilon>0$ that
on every branch
$$
      \sum_{\text{queries}}\frac{\ln p}{p}
                        \le (1/4-\epsilon) W.                 \tag{1}
$$
Then the complete transcript differs in total variation
by $o(1)$ from the independent prime model, uniformly
in the residue and the tree. If all nonconstant queries
have primes tending uniformly to infinity, one may replace
$1/4$ by $1/3$. This applies in particular when inspecting
only the actual addresses of [Query cost](paired-intact-query-cost.md),
even though these may have varying higher valuations at
small primes. More generally, for the $1/3$ conclusion it
suffices that after fixing the initial residue all possible
queries at primes $\le\sqrt m$ come from a menu of size
$m^{O(1)}$. This menu need only contain these small-prime
queries, with all larger-prime choices still fully adaptive.

The constant $1/4$ in the unrestricted statement is sharp.
At budget $(1/4+\epsilon)W$ there is a tree with total
variation tending to one. Indeed use $r=r_0+Du$ with
$u$ ranging over $N/D+O(1)$ consecutive integers. Having
learned the lowest $k$ bits of $u$ with value $a$, query
the $2$-adic valuation of the affine form $r-r_0-Da$,
subtracting $v_2(D)$. The answer reveals the initial zeros
and the following one, starting at bit $k$.
Stop on an infinite answer. In the model the successive
numbers of new bits are independent geometric variables
of mean two. Thus by Chebyshev, using the available
$\lfloor(1/2+2\epsilon)W/\ln2\rfloor$ queries reveals at
least $(1+\epsilon)W/\ln2$ bits with probability $1-o(1)$
in the model. The chance of these bits matching any actual
$u$ is $o(1)$ by a union bound. Every actual transcript is
consistent with some actual $u$, proving sharpness.

## 2. A path budget with concentration

Handle identically zero forms first as constants.
Strip the common power of $p$ from both coefficients after
substitution. A remaining valuation is either constant or the
length of the matching initial string of digits of $u$ and
the unique $p$-adic root of the form, starting with the
least significant digit.

Internally keep for each prime the revealed prefix of length $k_p$
and a set of excluded digits at its next position. During a query
first compare with all these data. If the matching length is
still undetermined, try the proposed next digit. On a match,
extend the prefix, clear the exclusion set and continue the
same query until the first miss. On a new miss record the
excluded digit. When at least $p/2$ digits are excluded,
reveal the actual digit internally, extend the prefix by one
and clear that set. The tree still sees only the valuation
answers.

For the small-prime menu version, first reveal internally
$\lceil C\ln m/\ln p\rceil$ digits at each $p\le\sqrt m$
with fixed $C$ greater by at least three than the exponent
of the menu size. The total log modulus is $o(m)$.
Every nonconstant reduced valuation tested there is
determined by these digits unless it matches the prefix
of the corresponding root in all revealed places.
By a union bound this happens for any test in the menu
with probability $o(1)$ in both laws. Indeed each event
costs at most $m^{-C}+O(e^{-W})$ by direct counting.
Stop on the first such test. It suffices to prove the
claim for this modified tree.

Let $k_p$ denote the revealed prefix length and $s_p<p/2$
the number of exclusions at the next digit. Put
$$
         V=\sum_p (k_p+2s_p/p)\ln p .
$$
Under the model, conditional on the internal history,
the next digit is uniform among the remaining possibilities.
All later digits remain independent and uniform. The
expected increment on an unresolved test at $p$
is at most
$$
  (\ln p)\left(\frac2p+
                \frac{p/(p-1)-2s_p/p}{p-s_p}\right)
            \le \left(3+\frac1{p-1}\right)\frac{\ln p}p.       \tag{2}
$$
Indeed a miss costs at most $2/p$ in units of $\ln p$,
including automatic reveals when the exclusion count
reaches $p/2$. With probability $1/(p-s_p)$ the
comparison matches. That gives mean $p/(p-1)$ newly
matched digits including this one, clears the old
exclusions and ends with one miss. This proves the first
bound. The second uses $p/(p-1)\le2$. A deterministic
test has zero increment.

The conditional second moment of an increment is
$O((\ln p)^2/p)$ by the same argument and the bounded
geometric second moment. Center each increment by its
conditional mean, padding after termination. These are
orthogonal martingale differences, so their sum has
variance $O(\ln(2Y') W)=o(W^2)$ by the pathwise budget.
The tree has bounded depth at each scale by (1) with
$Y'$ finite. Hence Chebyshev and (2) give
$$
                   V\le (1-\epsilon)W                         \tag{3}
$$
on model probability $1-o(1)$ under (1). For the $1/3$
versions the coefficient in (2) is at most $3+o(1)$ on
all tests making new comparisons, proving (3) there too.

We compare the probabilities of each path meeting (3)
to relative error $o(1)$. Their number will not enter.
By replay each path with internal data is exactly one class
modulo $M=\prod_p p^{k_p}$ followed by avoidance conditions
on the progression index. Indeed all earlier exclusions
within a revealed prefix are certified by those digits.
Conversely the prefixes and final excluded sets determine
each answer and internal reveal, by replay. On writing
$u=u_0+Mw'$ in the class, the next digit at each $p$ is an
invertible affine function of $w'\bmod p$.
Write $q_p=s_p/p$ for the forbidden fraction at $p$.
Let $Z_p$ indicate that the next digit lies in the
forbidden set.

## 3. A quadratic approximation to avoidance

Condition on the specified prefix class in the model, so
the $Z_p$ are independent Bernoulli variables with means
$q_p$. In any group of primes let
$$
       \mu=\sum q_p,\quad P_0=\prod(1-q_p),\quad
       H'=\sum Z_p,\quad I_0=\mathbf1_{H'=0},\qquad
       G_p=\frac{q_p-Z_p}{1-q_p}.
$$
The $G_p$ are centered with second moment $q_p/(1-q_p)$.
For an integer $J\ge0$ use
$$
       T=P_0\sum_{|A|\le J}\prod_{p\in A}G_p,\qquad
                   a=\Pr_*(H'\le J).
$$
At $H'=0$ we have $T=a$. By orthogonality
$\mathbb E_* T^2=P_0 a$. Hence
$$
            U=T^2/a^2\ge I_0,\qquad
         \mathbb E_* U=P_0/a,\qquad U-I_0\le H'U .
$$
Moreover,
$$
       \mathbb E_* H'U
         =P_0 a^{-2}\sum_p q_p(1-q_p)
                              \Pr_*(H'-Z_p=J).                \tag{4}
$$
Indeed when $Z_p=1$ we have $G_p=-1$, so in $T$
only terms of size exactly $J$ without $p$ survive
the cancellation. Apply the same orthogonality on all
other primes and sum over $p$.

Group the primes with exclusions by
$w_i/(1+\eta)<\ln p\le w_i$, where
$w_i=(1+\eta)^{-i}\ln(2Y')$, $i\ge0$, for fixed sufficiently
small $\eta>0$. In each such group take
$J_i=\lceil(1+\eta)\mu_i+R+i\rceil$ with $R\to\infty$
so slowly that $R\ln(2Y')=o(W)$. The exponential moment
bound $\mathbb E_* e^{s H'}\le\exp((e^s-1)\mu)$ at a
small fixed $s>0$ gives
$$
     1-a_i+\mathbb E_*(H'_i U_i)/P_{0,i}
                \ll_\eta e^{-c_\eta(R+i)}.
$$
Use (4) for the second term, absorbing the extra
$\mu_i$ with the exponential saving in $\mu_i$.
Consequently $\prod_i U_i$ majorizes the entire
avoidance indicator, with excess at most
$\sum_i H'_i\prod_j U_j$. By independence the model
mean of this error is $o(\prod_i P_{0,i})$.

## 4. Relative comparison on each retained path

Restore the prefix indicator modulo $M$. Both polynomials
are now linear combinations of residue indicators.
Each modulus has logarithm at most
$$
  \ln M+\sum_i (2J_i+1)w_i
        \le\ln M+2(1+\eta)^2\sum_p q_p\ln p+o(W)
        \le (1-\epsilon/2)W
$$
by (3) for sufficiently small fixed $\eta$. Indeed a power
of $Z_p$ imposes at most the one next-digit condition,
regardless of multiplicity. Thus each monomial has
expectation on actual rows equal to its model value
to relative error $O(\exp(-\epsilon W/2))$, by counting
one or more disjoint classes of the same modulus.

Absolute coefficient sums weighted by the model monomial
means cost at most $M^{-1}\exp(o(W))$ in both polynomials.
In detail, $\sum_p q_p=o(W)$ since the primes below
$\sqrt m$ number $o(m)$ and above that threshold we
use (3). Replace $G_p$ in the expansion by
$(q_p+Z_p)/(1-q_p)$ and drop all degree cutoffs for the
upper estimate. In $\prod U_i$ the absolute expansion
is then bounded by
$$
        \left(\prod_i a_i^{-2}\right)
                     \prod_p (1+Z_p)^2
$$
after using the factors $P_{0,i}^2$. Its model mean is
$O(1)\prod_p(1+3q_p)=\exp(o(W))$. The additional factor
$\sum_i H'_i$ costs at most $Y'=\exp(o(W))$.
This proves the stated coefficient estimate after restoring
the prefix. Since $\prod_iP_{0,i}\ge\exp(-2\sum_pq_p)$,
the rounding errors are $o(1)$ relative to the model path
probability. This proves the path comparison. Summing
the relative estimates, the paths outside (3) have probability
$o(1)$ in both laws, as required.

### Finite checks

The [rational checker](experiments/paired_adaptive_records.py)
tests the drift bounds (2) for 2,549 digit configurations,
enumerates all Bernoulli outcomes in an example of (4)
at all six truncation orders, and checks six prefixes in
the discrete optimization of Query Cost §4. Run it with

    python3 -B experiments/paired_adaptive_records.py

These are consistency checks. The proofs above apply for
all allowed parameters without computation.
