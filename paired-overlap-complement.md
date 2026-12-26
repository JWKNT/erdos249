# A single marked argument and its intact complement

Use the [original disjoint lists](paired-disjoint.md#1-the-statistic)
with the same positions, odd pairing, signs and sieve. Project onto
the divisors of a single argument as in the
[shared-divisor construction](paired-product-overlap.md#1-the-projection-and-the-sample).
Move the mark closer to the end and use a different positive-density
sample for each mark. For most of the possible slots, **both** the
projection and the intact complementary sum are equidistributed
modulo one on that sample, even given the joint record of the shared
divisors. The omitted projection tends uniformly to zero.

These are separate distribution estimates. They allow the actual
projection and the complementary sum to cancel each other.

## 1. Statement

Write $t=3n-3+j$, $h=6H$, $D=2h$, $e(x)=\exp(2\pi i x)$.
Fix either parity $a$ of $r\in[N,2N)$ and write $r=a+2w$.
Take $K=L$ or $m$, and $i=0,1$. Put
$$
 T=D_K(2r)-D_m(i),\qquad U=T-D_\infty(2r)+D_\infty(i).
$$
Use a sufficiently small absolute $c_0>0$ and put
$$
 d=\lfloor c_0m/\ln m\rfloor,\qquad
 I=[m-2d,m-d]\cap\mathbb Z,\qquad Y=2^{5d}.
$$
For $s\in I$ take $z_s=t+hr+s$ and
$Q_s=[2^{.75(m-s)},2^{.80(m-s)}]$. These slots lie inside both
truncations. Let $F_s,U_s$ be the projections of $T,U$ obtained
by retaining every occurrence of $\varphi(b)$ with $b\mid z_s$
in the proper-divisor sums. Thus the actual and omitted complementary
parts are $T-F_s,U-U_s$.

Use the following sample $S_s$ within the prescribed parity.

* Exactly one distinct prime in $Q_s$ divides $z_s$.
* For every other input $y$ in the same remote pair and the three
  reference starts, on both sides through slot $2m$, require
  $(z_s,y)\le X^{.3}$.

Use a joint record $R_s$ with the following entries.

* At each of these other inputs, give every positive $b\mid(z_s,y)$
  and the residues of $z_s/b,y/b$ modulo $D$. One can add up to
  $2^{d/2}$ more inputs fixed for $t,s$, each a fixed integer $y$
  or a translate $y=z_s+\Delta$ with fixed $\Delta\ne0$, always
  between $X$ and $4X$. Use a fixed label or displacement for each
  test, without reporting the numerical value of a moving input.
* At $z_s$ record the primes through $Y$ dividing it outside $Q_s$.
  At the four remote inputs at every slot $K<b\le m+\lceil 10\ln m\rceil$
  record all prime divisibilities through $Y$.
* One can include $w\bmod C$ for
  $C=D p_*\operatorname{lcm}(1,\ldots,\lfloor P\rfloor)^3$.

For a real-valued $B$ write its average conditional discrepancy as
$$
 \mathcal E_s(B)=\frac{1}{|S_s|}
   \sum_x \sup_J
   \left|\sum_{r\in S_s,\ R_s(r)=x}
             \big(\mathbf1_{B(r)\bmod1\in J}-|J|\big)\right|,
$$
where $J$ ranges over circle intervals. Thus even the target interval
can depend arbitrarily on the entire record.

**Theorem.** Uniformly for every allowed $t$, pair, step, parity,
reference and length, with $\lambda=\ln(.80/.75)$,
$$
 |S_s|=(\lambda e^{-\lambda}+o(1))N/2,\qquad
 \sup_{r\in S_s}|U_s(r)|\le X^{-.7+o(1)} .
$$
Moreover
$$
 \mathcal E_s(F_s)\ll \frac{\ln m}{m},\qquad
 \frac1{|I|}\sum_{s\in I}
 \big(\mathcal E_s(T-F_s)+\mathcal E_s(T-U-F_s+U_s)\big)
          \ll \frac{\ln m}{\sqrt d}.                          \tag{1}
$$
The bound on the right is $O((\ln m)^{3/2}/\sqrt m)$. In particular,
for each $0<\epsilon<1$ at most
$O(\epsilon^{-2}\ln^2(2/\epsilon))$ marks have conditional
discrepancy above $\epsilon$ for either complementary part. The extra test
lists can be fixed separately for each mark. All terms with
$b\nmid z_s$ remain in their original slots.

## 2. The sample and the shared record

For any other input, a common divisor $b$ must divide a fixed nonzero
integer $M$, equal to the absolute input or the displacement.
Nonvanishing for the original inputs through $2m$ follows from
[disjointness](paired-disjoint.md#2-disjointness-and-exact-cancellation)
since $p_*$ avoids $G+e$ for $|e|\le3m$. Each $b>X^{.3}$ dividing
$|M|$ divides $z_s$ on at most a fraction
$O(D/b+1/N)$ of the parity. Since $D=X^{.1/\ln2+o(1)}$ and
$\tau(|M|)=X^{o(1)}$, all the gcd restrictions together fail on
a fraction $O(X^{-.15})$, even if imposed also on the extra tests.
At each original input $y\ne z_s$ the projected sum is at most
$\sum_{b\mid(z_s,y)}\varphi(b)=(z_s,y)$. Sum geometrically starting
at the two truncations and use $V(y)\le y$ after slot $2m$ to obtain
the stated bound on $U_s$. The marked input is before both truncations.

The following simplification costs $O(1/m)$ in proportion on the
entire parity, uniformly for each $s$. Apart from these exceptions
the shared-divisor entries of the record are determined by $w\bmod C$ and the primes dividing
$z_s$ through $Y$ outside $Q_s$.

First, all possible shared primes in $Q_s$ or above $Y$ divide a
product of nonzero $M$ of logarithm $O(m(m+2^{d/2}))$. Such primes
are coprime to $D$, and each divides $z_s$ with frequency at most
$1/p+O(1/N)$. Their total exceptional proportion is
$O(m(m+2^{d/2})(2^{-.75d}+1/N))$. Also, a prime $P<p\le Y$
outside $D$ has square dividing $z_s$ with total exceptional
proportion $O(1/P+Y/N)$, summing over these primes.

For $p\le P$ let $u=\lfloor\log_p P\rfloor$. The frequency of
$v_p(z_s)>v_p(D)+3u$ is at most $p^{-3u-1}+O(1/N)$ by the step
$D$ in $w$. Since $p^u>\sqrt P$ these exceptions total
$O(P^{-3/2}\ln P+P/N)$. At $p_*$ exclude
$v_{p_*}(z_s)>v_{p_*}(D)+1$ at cost $O(p_*^{-2}+1/N)$.
Thus the part of every common divisor supported on primes dividing
$D$ divides $C$. Knowing $w\bmod C$ gives $z_s\bmod DC$.
This determines the valuations at the primes of $D$ on the good
set, and after division by that part of a common divisor gives the
quotient modulo $D$. The remaining part is squarefree, determined
by the reported primes and $M$, and invertible modulo $D$.
This proves the simplification, including the quotient tests at
the other inputs by addition of $\Delta/b$ for a translate.

At the original inputs the record gives the exact shared
contributions since $\Pi\mid D$. The sign of the marked occurrence
is positive. Hence on $S_s$
$$
                   F_s=2^{-s} V(z_s)+f_s(R_s)                 \tag{2}
$$
for a fixed real function $f_s$.

Finally the one-hit condition alone has probability
$\lambda e^{-\lambda}+o(1)$ by the prime model of Section 4, or
directly by fixed-order inclusion-exclusion. For any fixed order
the product of the primes used is $X^{o(1)}$ and the sum of
rounding errors is $X^{o(1)}/N$. The reciprocal sum is
$\lambda+o(1)$ and the sum of squared reciprocals tends to zero,
giving the Poisson probabilities by the factorial moments. This
proves the size estimate.

## 3. A reciprocal sum over primes

We need decay on the event of one hit. Every subinterval
$J\subset [B,2B]$ and $B^{.15}\le |A|/B=R\le B^{.45}$ satisfy
$$
              \left|\sum_{p\in J}\frac{e(A/p)}{p-1}\right|
                           \ll B^{-.04}.                      \tag{3}
$$
We give the proof to retain uniformity over $J$ and $A$. The
first-derivative estimate used below is $O(1/\delta)$ for a phase
with monotone derivative of constant sign and absolute value between
$\delta$ and $1/2$. Indeed telescope the differences
$e(f(n+1))-e(f(n))$, multiplying by
$1/(e(f(n+1)-f(n))-1)$. The supremum and total variation of this
factor are $O(1/\delta)$ by monotonicity of the increments.

For the sum weighted by the von Mangoldt function $\Lambda$ use
$H_0=B^{.1}$ and the convolution identity
$$
 \Lambda=\mu_{\le H_0}*\log
       -\mu_{\le H_0}*1*\Lambda_{\le H_0}
       +\Lambda_{\le H_0}
       +(\mu_{>H_0}*1)*\Lambda_{>H_0}.
$$
Here $1$ is the constant function. The formula follows from
$1*\Lambda=\log$ and $\mu*1$ being the convolution identity.
The isolated short term vanishes on $J$. In the first two terms,
after fixing the short factors with product $u\le B^{.2}$,
the phase $A/(uv)$ in the remaining variable $v\asymp B/u$
has monotone derivative of magnitude $\asymp R/(B/u)=o(1)$.
The resulting sums cost $O((B/u)/R)$ up to logarithms by partial
summation. Summing over the short variables costs $B^{1+o(1)}/R$.

In the final convolution group the two factors on dyadic intervals
of sizes $M,L_0$, with $M\ge L_0\gg B^{.1}$ and $ML_0\asymp B$.
Their coefficients are bounded by $B^{o(1)}$. Apply Cauchy–Schwarz
in the longer variable. For two values of the shorter variable
at distance $j>0$ the derivative of the difference phase in the
longer variable has magnitude $\asymp Rj/(ML_0)$, monotone and
$o(1)$ since $M\gg\sqrt B$. The restrictions from $J$ intersect
in an interval. The squared sum in the box is therefore
$$
  \ll B^{o(1)} M\left(ML_0+
            L_0\sum_{1\le j\ll L_0}\frac{ML_0}{Rj}\right)
       \ll B^{2+o(1)}(1/L_0+1/R).
$$
The resulting bound for the $\Lambda$ sum is $B^{.95+o(1)}$.
Discarding prime powers costs only $B^{.5+o(1)}$. Partial summation
against $1/((x-1)\ln x)$ gives (3).

## 4. Conditional cancellation for one or two marks

For $s\in I$ write
$$
                 H_s=\mathbf1_{S_s} W_s(R_s)e(k_s F_s),
$$
where $|W_s|\le1$ and $1\le|k_s|\le m$ is integral. Uniformly in
these choices,
$$
          |\mathbb E H_s|\ll 1/m,\qquad
          |\mathbb E H_s H_{s'}|\ll 1/m\quad(s\ne s'),        \tag{4}
$$
where the means are over the full parity. This includes conjugation
by changing the sign and weight at one mark.

By (2) absorb the known term into the weight. Apply the simplification
of Section 2 and drop the gcd restrictions, at total cost $O(1/m)$
per mark. With
$J_Z(y)=\prod_{p\le Z,\ p\mid y}(1-1/p)$,
the [proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives
$$
  V(z_s)=t\big(J_P(z_s)-J_Y(z_s)\big)
                           +O(Nh+m+1+Xm/Y).
$$
After multiplication by $k_s 2^{-s}$ the error is
$O(m2^{2d}((Nh+m+1)/X+m/Y))=o(1/m)$, since $Nh/X$ is a fixed
negative power of $X$ up to $X^{o(1)}$.

Now fix $w\bmod C$. Since $C=X^{.4/\ln2+o(1)}$ by the prime
number theorem, the remaining progression has $\gg X^{.21}$
terms. Use the [finite prime model](paired-interior.md#2-the-finite-prime-model)
at the one or two marked labels and the indicated late labels,
at most $O(\ln m)$ in total. At each prime through $Y$ not
dividing $DC$ take a uniform residue of the progression variable,
independently for different primes. At primes dividing $DC$ use
the fixed data. For every test bounded by one on these records
the error is $O(m^{-3})$.

For clarity, this last precision follows directly from the tensor
expansion in the linked proof. Group the primes by
$Y^{2^{-j-1}}<p\le Y^{2^{-j}}$ down to $P$. Each group has
expected number of nonempty prime states $O(\ln m)$ and there
are $O(\ln m)$ groups. Truncating each at $R_0=\lceil A_0\ln m\rceil$
differences gives model error $O(m^{-5})$ for a sufficiently large
absolute $A_0$, by the binomial-moment bound there. Both the tensor
and its absolute error majorant have expansions into residue
prescriptions with sum of absolute coefficients at most
$$
  \exp\big(O(A_0\ln m\,(d+(\ln m)^2))\big)\le X^{.01}
$$
if $c_0$ is sufficiently small after $A_0$ is chosen.
Rounding each prescription on the progression proves the claim.
In particular this argument works with $d$ of order $m/\ln m$.

In the model remove from the active bands the primes dividing
$DC$ or any difference of distinct labels, retaining their data
when conditioning. The differences have product of logarithm
$O(m(\ln m)^2)$, so hits at removed primes of the bands have
total probability $o(1/m)$, using that the primes of $DC$ are
below the bands. At any remaining prime in the union of the
bands the hit events for the labels are mutually exclusive.
Replace these by independent Bernoulli events of probability
$1/p$ for each label at total cost
$O((\ln m)^2\sum_{p\ge 2^{.75d}}p^{-2})=o(1/m)$.
Indeed both the multi-hit probability and the discrepancy of
the zero and singleton probabilities are $O((\ln m)^2/p^2)$
at each such prime.

Condition on everything except the hits of the first mark in
its own retained band. Both weights are fixed, as are the phase
and selection of the other mark if present. This remains valid
when the bands overlap, since the labels are different. Apart
from the negligible removed hits, the first mark must have
exactly one hit. Conditional on this event the prime is weighted
proportionally to $1/(p-1)$, with normalizing sum
$\lambda+o(1)$. Up to a constant phase the result is $e(A/p)$
with
$$
  A=k_s 2^{-s}t
      \prod_{p'\mid z_s,\ p'\le Y,\ p'\text{ outside the active band}}
          (1-1/p'),\qquad
  \frac{2^{m-s}}{O(d)}\le |A|\ll m2^{m-s}.
$$
The product refers to the fixed divisibility data in the model,
and the lower bound follows from Mertens' product estimate through
$Y$. In each dyadic subinterval of $Q_s$ with lower dyadic
endpoint $B$, one has $B^{.15}\le |A|/B\le B^{.45}$ for large
$m$, since $.75\le(\log_2 B+O(1))/(m-s)\le.80$.
By (3) the conditional mean is $o(1/m)$ after summing over the
dyadic pieces. Restoring removed primes in that sum costs
$o(1/m)$ as well. This proves (4).

## 5. The full complement

For each $1\le k\le m$ let
$$
 b_s(k,B)=\sup_{|W_s|\le1}
     \left|\mathbb E_{r\in S_s}W_s(R_s)e(k B(r))\right| .
$$
This equals the sum of the absolute Fourier sums over the fibers
divided by $|S_s|$, by choosing phases separately on each fiber.
Erdős–Turán on each fiber gives
$$
            \mathcal E_s(B)\ll 1/m+\sum_{k=1}^m b_s(k,B)/k .
$$
The first estimate in (4) proves the assertion about $F_s$.

Let $A(r)$ be any common function of modulus one. For each $s$
choose a weight attaining the supremum $b_s$ of
$|\mathbb E_{S_s} A W_s e(-kF_s)|$, rotating the result to be
nonnegative. The sample proportions are bounded below, so
Cauchy–Schwarz and (4) give
$$
 \left(\sum_s b_s^2\right)^2
 \ll
 \mathbb E\left|\sum_{s\in I}
           b_s\mathbf1_{S_s}W_s(R_s)e(-kF_s)\right|^2
 \ll \sum_s b_s^2+\frac1m\left(\sum_s b_s\right)^2
 \ll \sum_s b_s^2 .
$$
Hence $\sum_s b_s^2\ll 1$. Take $A=e(kT)$ or $A=e(k(T-U))$.
In the latter case restoring $kU_s$ changes each mean by
$O(mX^{-.7+o(1)})$. Thus for either complementary part $B_s$ and
each $1\le k\le m$ we have $\sum_s b_s(k,B_s)^2\ll1$.
By the triangle inequality in $\ell^2(I)$,
$$
 \left(\sum_s
   \left(\sum_{k=1}^J b_s(k,B_s)/k\right)^2\right)^{1/2}
                       \ll\ln(2J) \qquad(1\le J\le m).
$$
Using $J=m$ and averaging proves (1). For the exceptional count
apply Erdős–Turán through $J=\lceil C_1/\epsilon\rceil$ for a
sufficiently large constant $C_1$. Each exceptional mark must have
inner sum $\gg\epsilon$, proving the asserted bound. If $J>m$
that count already follows from $|I|\ll m$.

Under rationality $T-U$ would vanish modulo one at all sufficiently
large scales. In that case the second complementary phase in (1)
would be $-F_s+U_s$ modulo one. The estimates do not test the
joint cancellation of these two parts.

## 6. One mark per remote pair on a density-one sample

At each large integer scale there exists one ordering of $I$ for
each index $N\le r<2N$, fixed simultaneously for all the parameters
and records of Section 1. At $r$ use the first $s$ in its ordering
for which $r\in S_s$, skipping $r$ only if no such $s$ exists.
At most an $O(1/d)$ fraction are skipped in either parity. Give
the chosen index $s$ as part of the record, along with $R_s$.

On this sample the conditional discrepancy of **each** of
$F_s,T-F_s,T-U-F_s+U_s$, where now $s=s(r)$, is
$O((\ln m)/\sqrt d)$. The bound $|U_s|\le X^{-.7+o(1)}$ continues
to hold everywhere on the sample. Thus the positive-density
selection for a prescribed mark need not cost a fixed fraction
of the progression when the slot may vary.

### Number of choices

Let $M$ denote the size of the parity and let
$B(r)=\sum_s\mathbf1_{S_s}(r)$ and $b=\mathbb E B\asymp d$.
We have $\operatorname{Var} B\ll d$. Indeed each pair of distinct
one-hit indicators has covariance $O(m^{-3})$ by the model of
Section 4 at just the two labels. Their one-prime probabilities are
independent of $w\bmod C$, since the bands are above every prime
of $DC$. For overlapping bands the replacement by independent hits
costs $O(\sum_{p\ge 2^{.75d}}p^{-2})$ since $0<|s-s'|<2^{.75d}$.
The gcd exceptions have negligible cost by Section 2. This proves
the variance bound and hence the asserted fraction with $B(r)=0$.

### Choosing the orderings

Take independent uniform random permutations at the different $r$.
For fixed parameters and a fixed choice of the records, denote one
of the three statistics on $S_s$ by $Z_s$. For $1\le k\le m$
consider
$$
 V_{s,x}=\frac1M\sum_{r:\,s(r)=s,\ R_s(r)=x} e(k Z_s(r)).
$$
An index with $B(r)>0$ chooses each valid mark with probability
$1/B(r)$. Replacing this factor by $1/b$ in $\mathbb E_{\rm perm} V$
costs $O(1/\sqrt d)$ in the sum of absolute values of the coordinates,
by $\mathbb E|B-b|/b\ll 1/\sqrt d$. Therefore
$$
 \sum_{s,x}|\mathbb E_{\rm perm} V_{s,x}|
 \le \frac1b\sum_s\frac{|S_s|}M b_s(k,Z_s)+O(1/\sqrt d)
                          \ll 1/\sqrt d
$$
by Sections 4 and 5.

For each $s$ all but $O(M/m)$ indices in $S_s$ have records among
at most $X^{.60}$ possible values. To verify this, discard the
exceptions of Section 2 and fix $w\bmod C$. In the tensor argument
of Section 4, discard any realization with more than $R_0$ nonempty
states in any group. Its frequency is $O(m^{-3})$ since the absolute
error majorant there is at least one on this event. The remaining
states have at most
$$
    \prod_j (1+O((\ln m)Y^{2^{-j}}))^{R_0+1}\le X^{.01}
$$
possible joint records by the same counting bound. Restore the
$C=X^{.4/\ln2+o(1)}$ classes and use the simplification of Section 2.

On these typical coordinates the expected sum of absolute
fluctuations of $V$ is $O((|I|X^{.60}/M)^{1/2})$ by
Cauchy–Schwarz. Indeed the independent summands from different $r$
each have squared Euclidean norm at most $1/M^2$, so the sum of
the variances is at most $1/M$. The remaining coordinates have
expected total absolute mass $O(1/d+1/m)$, by discarding $B<b/2$
using the variance estimate, then bounding the selection probability
per mark by $2/b$. Thus the expected sum of $|V_{s,x}|$ is
$O(1/\sqrt d)$. Applying Erdős–Turán through $m$ as before gives
expected conditional discrepancy $O((\ln m)/\sqrt d)$, since the
actual sample has size $M(1-O(1/d))$.

Changing one ordering changes this discrepancy by at most $O(1/M)$.
Revealing the independent orderings successively, the conditional
expectation increments have mean zero given the past and absolute
value at most $C_2/M$. Their conditional exponential moments at
$u$ are bounded by $\cosh(u C_2/M)\le\exp(u^2 C_2^2/(2M^2))$
by convexity. Exponential Markov therefore bounds the probability
of exceeding the expectation by $1/\sqrt d$ by $\exp(-c M/d)$.
For a given scale all parameters affecting the statistics admit
only polynomially many choices in $X$ apart from the extra lists.
The number of extra lists over all $s$ together is at most
$(O(X))^{O(|I|(1+2^{d/2}))}=\exp(X^{o(1)})$, since each extra
input or displacement is an integer of size $O(X)$. A union bound
gives the simultaneous choice claimed above. This is an existence
argument for the orderings.
