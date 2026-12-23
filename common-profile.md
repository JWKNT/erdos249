# The common divisor on blocks of length $L\ln L$

Let $L=\ln\ln X$ and let $m$ be an integer with
$m\asymp L\ln L$. Define
$$
 G(n)=\gcd_{1\le i\le m}\varphi(n+i),\qquad
 B=L/\ln L,\qquad
 G_*(n)=\prod_{p\le B}p^{\min(v_p(G(n)),\lfloor3L\rfloor)} .
$$
Products indexed by $p$ are over primes. The truncated divisor
$G_*$ takes only $\exp(o(L))$ possible values, since the logarithm
of the number is at most $\pi(B)\ln(3L+1)=O(L/\ln L)$.

For $0\le t\le1$ let $g(t)\in[0,1]$ be the unique solution of
$$
                   1-g+g\ln g=t,
$$
using $0\ln0=0$. Define
$$
 C_0=\lim_{y\to\infty}\left(\sum_{p\le y}
              \frac{p\ln p}{(p-1)^2}-\ln y\right),\qquad
 C=C_0-\int_0^1\frac{1-g(t)}{t}\,dt,\qquad
 F=L(\ln L-\ln\ln L+C).
$$
The limit exists by partial summation of the
[prime number theorem with its error term](https://dlmf.nist.gov/27.12),
since $p/(p-1)^2=1/p+O(1/p^2)$. The integral converges since
$1-g(t)\sim\sqrt{2t}$ near zero.

**Theorem.** For a uniform integer $n\in[X,2X]$, in probability,
$$
                  \ln G(n)=F+o(L),\qquad
                  \ln G_*(n)=F+o(L).                     \tag{1}
$$
The lower bound $\ln G_*(n)\ge F-o(L)$ holds also on any interval
of length $H=X^{1-o(1)}$ in $[X,4X]$. In such intervals the number of
exceptions among **prime** centers is $o(H/\ln X)$. The latter
estimate is a count, so one needs a lower bound for primes in
the interval to interpret it as a relative error.

This refines [the leading-order estimate](rank.md#4-if-the-collisions-span-a-hyperplane).
The term involving $g$ comes from the minimum over shifts at primes
of size comparable to $B$. A separate lower-tail estimate followed
by a union bound over both shifts and primes would cost a constant
in the coefficient of $L$. We allow the exponents to depend on
the block and control the sum of their errors.

## 1. A large set of prime factors with independent records

Take
$$
              Z=\exp(L^4),\qquad Y=X^{1/L^{10}} .
$$
For every prime $Z<q\le Y$ record the shift $i$ for which $q\mid n+i$,
or a blank if none. At most one shift is possible. In a model with
independent records at the primes, use probability $1/q$ per shift.
For any event $E$ about these records, the counts in an interval of
length $H$ as above are at most
$$
  O(H)\big(\Pr_*(E)+o(1)\big),\qquad
  O(H/\ln X)\big(\Pr_*(E)+o(1)\big)                       \tag{2}
$$
for integer and prime centers respectively. The errors tend to zero
uniformly in the event. We give details because of the two different
sampling conventions.

Let $R$ be the product of primes recording a hit. The
[small-product argument](tradeoff.md#1-an-upper-comparison-for-prime-divisibility-records)
gives $O(H\exp(-cL^{10}))$ integers with $R>X^{1/4}$.
In fact some subproduct then lies in $(X^{1/4},X^{1/3}]$. For
$b=1/\ln Y$, sum $\prod_{q\mid d}(q^b-1)$ over its divisors to
get at least $X^{b/4}$. Summing instead over all $d\mid R$ through
$X^{1/3}$ has expectation at most
$$
 O(1)\prod_{Z<q\le Y}\left(1+\frac{m(q^b-1)}q\right)
 \le \exp(O(m)),
$$
by counting residue classes and using $q^b-1\ll b\ln q$.
This is enough even for the prime-center error.

Each remaining nonblank pattern prescribes a single progression
modulo $R$, including the empty pattern with $R=1$. Exclude the
$m$ shifted classes at each blank prime. In the prime case also
exclude zero at all primes through $X^\eta$ not dividing $R$, with
$\eta>0$ sufficiently small and fixed. At blank primes the zero
class is distinct from all the shifted classes.

The [elementary Selberg upper estimate](odd-valuations.md#11-a-sieve-in-one-progression)
gives a count at most a constant times $H/R$ times the product of
the local survival probabilities, plus $O(X^{6/100})$. The calculation
there works with the varying local densities $b_p/p$, since
$\sum_p b_p(\ln p)/p\ll m\ln Y+\eta\ln X$ is below
$(\ln X)/200$ for small $\eta$. The error in each progression count
is at most one per residue class, independent of $R$.
For integers the main bound is $O(H)$ times the model probability.
For primes, at each blank prime use
$1-(m+1)/q\le(1-m/q)(1-1/q)$. The extra product costs
$O(1/\ln X)$ by the Euler product, since omitting primes dividing
$R$ changes it by at most $\exp(O((\ln X)/Z))$.
There are at most $\sum_{R\le X^{1/4}}R\ll X^{1/2}$ patterns,
since $m^{\omega(R)}\le R$. Summing proves (2).

In the model one may replace the record at $q$ by independent
Poisson counts of mean $1/q$ at the $m$ shifts. The error in total
variation is $O(m^2/q^2)$ by comparing zero and one hit and bounding
the probability of two or more. The sum of these errors is $o(1)$.
Thus all high-probability assertions about the retained records
may be proved in this Poisson model.

For $2\le d\le L^2$ we use
$$
   \sum_{\substack{Z<q\le Y\\q\equiv1\bmod d}}\frac1q
       =\frac{L-O(\ln L)}{\varphi(d)}+O(L^{-10}).         \tag{3}
$$
This follows by partial summation of
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html)
as in [the block estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block).
Indeed $d\le\sqrt{\ln Z}$, $\ln\ln Y=L-10\ln L$ and
$\ln\ln Z=4\ln L$.

## 2. The primes below $\delta B$

Fix $0<\delta<1/2$. For each $p\le\delta B$ let $k_p$ be the
largest $k$ with $p^k\le L^2$. At a shift $i$ count each hit $q$
with weight $\min(v_p(q-1),k_p)$. This lower bounds the true
valuation when interpreted on the actual records. In the Poisson
model the mean and variance of this count are
$$
 \mu_p=\frac{Lp}{(p-1)^2}
       +O\left(\frac{\ln L}{p}+\frac1L\right),
       \qquad \sigma_p^2\ll L/p .
$$
Indeed sum (3) over the powers $p^k$ with weights $1$ and $2k-1$,
respectively. The omitted mean from $k>k_p$ is $O(1/L)$.

For a weighted sum of independent Poisson counts with nonnegative
weights the lower-tail probability at $\mu-u$ is at most
$\exp(-u^2/(2\sigma^2))$ by the exponential moment bound
$e^{-x}\le1-x+x^2/2$ for $x\ge0$. Thus with probability tending
to one, simultaneously at every shift and all these primes, the
retained counts are at least
$$
           \mu_p-C_1\sqrt{(L/p)\ln L}
$$
with $C_1$ an absolute constant. These lower bounds survive the
cap at $\lfloor3L\rfloor$. The sum of the errors weighted by $\ln p$
is $O(\sqrt\delta L)+o(L)$ by
$\sum_{p\le y}(\ln p)/\sqrt p\ll\sqrt y$.

For the upper estimate on $[X,2X]$ it suffices to use just the
first position. The weighted sum of absolute deviations of the
retained counts there from their means has model expectation
$O(\sqrt{L\delta B})=o(L)$ by the variance bound. For the
unrecorded contributions, we spell out the estimates also needed
in Section 3. At a uniform argument $u=n+i$ write
$$
 v_p(\varphi(u))=(v_p(u)-1)_+
       +\sum_{q\mid u,\ q\ {\rm prime}}v_p(q-1).
$$
Counting multiples gives an expected $O(1/p^2)$ for the first term.
For $p^k\le L^2$ the omitted primes through $Z$ or above $Y$
in the $k$-th layer contribute
$O((\ln L)/\varphi(p^k))$ in expectation, by partial summation of
[Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem).
In detail the reciprocal sum below $2p^k$ is $O(1/p^k)$.
Above this point integrate a constant times
$1/(t\ln(t/p^k)\varphi(p^k))$ up to $Z$ or from $Y$ to $5X$.
Higher powers cost $O(1/L)$ by
[the reciprocal estimate (8)](rank.md#41-small-prime-factors-of-one-totient).
Summing with weights $\ln p$ for $p\le\delta B$ gives $o(L)$
in expectation and hence in probability after scaling by $L$.

## 3. The transition in the minimum

Consider $\delta B<p\le L\ln L$. Keep just the first layer,
that is, the hits $q\equiv1\bmod p$ in the retained band. For a
fixed $p$ the model counts are independent across the $m$ positions,
with Poisson mean
$$
        \lambda_p=(L-O(\ln L))/(p-1)+O(L^{-10}).
$$
No independence across $p$ is needed. Write $N_p$ for the minimum
of these counts. Set $g(t)=0$ also for $t>1$.

For $\delta B\le p\le2B$, uniformly over $p$, we have
$$
 N_p/\lambda_p=g(p/B)+o(1)
                  \quad\text{in model probability}.      \tag{4}
$$
Indeed for any fixed $0<\eta<1/4$ and $0\le x\le1$ the Poisson
probability through $\lfloor x\lambda\rfloor$ is
$\exp(-\lambda(1-x+x\ln x)+O(\ln(2+\lambda)))$ by Stirling
and comparison with the last mass. Here
$\lambda_p=(1+o(1))(\ln L)/(p/B)$ and $\ln m\sim\ln L$.
Below $g(p/B)-\eta$, when nonnegative, a union bound over
$m$ trials tends to zero. At threshold
$x=\min(1,g(p/B)+\eta)$ the expected number of successes is
at least $L^{c_{\delta,\eta}}$ for some positive constant.
Both exponent margins are uniform by continuity on $[\delta,2]$.
By the binomial variance bound, at least half this many positions
succeed with probability tending to one.

For the lower bound the minimum is at most the first model count,
whose second moment is $O_\delta((\ln L)^2)$. Hence (4) gives
mean absolute error $o_\delta(\ln L)$ in the counts. The same is
true after capping at $\lfloor3L\rfloor$. Summing with weights
$\ln p$ gives $o_\delta(L)$, so (2) transfers the lower bound to
both samples.

For the upper bound on $[X,2X]$ the omitted part of the valuation
at any one shift has expectation
$$
 \ll (\ln L)/p + L/p^2 \ll_\delta(\ln L)^2/L .
$$
Use Section 2 for the first layer and sum the reciprocal bound (8)
there cited for all higher layers. Thus at each fixed $p$ an expected
$O_\delta((\ln L)^3)$ shifts have any omitted contribution.
By Markov and (2), with probability tending to one uniformly in
$p$ at least one of the many successful shifts at the upper
threshold has no omitted contribution. To pass to the weighted sum
observe that the true first-position count has second moment
$$
             \ll (L/p)^2+L/p .                            \tag{5}
$$
Indeed the squared contributions of an individual prime divisor
are bounded using the same reciprocal estimates with weights
$2k-1$. For distinct divisors $q,q'$ use the bound $O(1/(qq'))$
for the probability of simultaneous divisibility (zero if the
product exceeds the argument range). The term from $v_p(u)$
has second moment $O(1/p^2)$ after subtracting one and truncating
below at zero. Cauchy–Schwarz now bounds the exceptional contribution
to the weighted sum by $o_\delta(L)$ in mean. The upper threshold
adds $O_\delta(\eta L)$, and $\eta$ can be arbitrarily small.

For $2B<p\le L\ln L$ the expected number of zero first-layer
counts in the model is $m e^{-\lambda_p}\ge L^{0.49}$ eventually.
The probability of fewer than $L^{0.4}$ such shifts is
$O(L^{-0.49})$ by the variance bound. The proof of (2) gives
additive error $o(L^{-10})$ here, including the Poisson replacement.
The omitted contributions therefore give
$\Pr(p\mid G)=O(L^{-0.3})$ by Markov. By (5) and Cauchy–Schwarz
this whole range contributes $o(L)$ in expectation to $\ln G$.

## 4. Larger primes and the constant

Use just the first $k=\lfloor L\rfloor$ shifts. With probability
tending to one, $\gg k$ of their arguments have no prime divisor
larger than $\sqrt X$, by the
[smooth-pair argument](rank.md#42-large-common-prime-factors)
using [Matomäki and Radziwiłł, Theorem 1](https://arxiv.org/pdf/1501.04585#page=1).
For any pair of different shifts, the expected contribution from
$p>L\ln L$ to the log gcd on the event that both are smooth is
$$
          \ll 1+\sum_{p>L\ln L}\frac{L^2\ln p}{p^2}
          \ll 1+L/\ln L .
$$
Indeed primes $q,q'\le\sqrt X$ responsible for those contributions
at different shifts must be distinct since both exceed the shift
difference. Counting modulo $qq'\le X$ and summing the layers gives
this estimate as in the linked argument. Average over all pairs
and use Markov to get $o(L)$ in probability for the common part.

Combining the estimates, for either divisor in (1) we obtain the
main term
$$
  L\sum_{p\le B}\frac{p\ln p}{(p-1)^2}
       -L\sum_{\delta B<p\le B}
                    \frac{\ln p}{p}(1-g(p/B))
$$
within $O(\sqrt\delta L)+o_\delta(L)$ in probability. For the
shorter intervals only the lower estimate is asserted. The second
sum without its prefactor converges to
$\int_\delta^1 (1-g(t))\,dt/t$ by the prime number theorem. The
omitted integral is $O(\sqrt\delta)$. Letting $\delta\downarrow0$
proves the theorem. Replacing $\varphi$ by $a=\varphi/2$ in all
divisors changes their logarithms by at most $\ln2$.
