# Exact exponent for the count of large real residuals

Use [Aggregate Energy](paired-intact-aggregate-energy.md)
and the normal concentration and translated-product estimates
in [Concentration](paired-intact-aggregate-concentration.md). We retain
all shifts of one original odd comparison.
Put
$$
  m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad
  X^\delta\le D\le X^{1-\delta},\quad U=X/D,\quad
  \delta_0=1-\frac{1+\ln\ln2}{\ln2}=0.08607133\ldots .
$$
Here $\delta>0$ is fixed. The exponent $\delta_0$ is the
multiplication-table exponent. We prove the exponent here
directly, accounting for the Möbius signs and all translates.

## 1. Result

Take any interval $I$ of $\asymp X$ consecutive integers
and a bounded positive number of distinct shifts $\nu$ with
$I+\nu\subset[X,4X]$. Use arbitrary signs $\sigma_\nu$
and put
$$
       F_D(n)=\frac1U\sum_{\substack{d\mid n\\d>D}}\mu(d)n/d,
       \qquad R_D(t)=U\sum_\nu \sigma_\nu F_D(t+\nu).
$$
For the genuine eight shifts of
[Aggregate Law](paired-intact-aggregate-law.md) also put
$$
         Z_D(t)=\sum_{j\ge1}2^{-j} R_D(t+j).
$$
For $W(t)=R_D(t)$ and, on those eight shifts,
$W(t)=Z_D(t+5m)$, one has
$$
  \boxed{\begin{aligned}
   X^{-1}\#\{t\in I: |W(t)|\ge U/500\}
                         &=m^{-\delta_0+o(1)},\\
   X^{-1}\sum_{t\in I}|W(t)|&=U m^{-\delta_0+o(1)} .
  \end{aligned}}                                                 \tag{1}
$$
This controls magnitudes of the actual real residuals.
It does not imply a difference at the intact frequency one.

## 2. Upper bound

Set $c_0=1/\ln2$, $z=c_0/2\in(1/\sqrt2,1)$
and write $\omega(n)$ for the number of distinct prime
divisors. We have
$$
 \begin{aligned}
     X^{-1}\sum_{X\le n\le4X} z^{\omega(n)}|F_D(n)|
                    &\ll_\delta m^{2z-2},\\
     X^{-1}\sum_{X\le n\le4X} z^{\omega(n)}|F_D(n)|^2
                    &\ll_\delta m^{2z-2+o(1)}.                  \tag{2}
 \end{aligned}
$$
For the second bound use the proof of Concentration (3) with this $z$.
Indeed the zeta powers and their derivative estimates hold
for fixed $z$ and the last three bounds there use only
$1/2\le z\le1$.

For the first estimate take absolute values in the divisor sum,
writing $n=uv$ with $u\le4U$ the complementary divisor
and retaining its weight $u/U$. The terms with
$u\le U/m^2$ cost $O(m^{-2})$ in the average by counting
multiples. For the rest take dyadic $u\asymp A$ so that
$v\asymp X/A$. Use
$$
 z^{\omega(uv)}
  = z^{\omega(u)}z^{\omega(v)}
         \sum_{k\mid (u,v)}\mu^2(k)(1/z-1)^{\omega(k)} .
$$
For $k\le X^{\delta/4}$ the sum of $z^{\omega(u)}$ on
the multiples of $k$ here is
$\ll_\delta (A/k)m^{z-1}$, and likewise for $v$.
Indeed $z^{\omega(kl)}\le z^{\omega(l)}$ and
$\sum_{l\le y}z^{\omega(l)}\ll y\ln^{z-1}(2y)$.
To prove the latter, insert $\ln l$ and expand it
over prime powers. Chebyshev's estimate gives
$$
 \sum_{l\le y}z^{\omega(l)}\ln l
   \le \sum_{r\le y}z^{\omega(r)}\sum_{p^e\le y/r}\ln p
   \ll y\sum_{r\le y}\frac{z^{\omega(r)}}r
   \ll y\ln^z(2y)
$$
by the Euler product. Remove the logarithm above $\sqrt y$
and bound the rest trivially.
The terms $k>X^{\delta/4}$ cost $O(X^{1-\delta/4})$
before weighting and normalization on this dyad by
counting both multiples. Sum $1/k^2$ on the small range
and sum the geometric weights $A/U$ to obtain (2).

On $\omega(n)\le c_0 B$, the first line gives the bound
$$
  \frac1X\sum |F_D(n)|\ll m^{2z-2-c_0\ln z}
                        =m^{-\delta_0}.
$$
On the complementary range use Cauchy with the second
line and
$$
 \frac1X\sum_{\substack{X\le n\le4X\\\omega(n)>c_0 B}}
               z^{-\omega(n)}
      \ll m^{c_0-1-c_0\ln(z c_0)} .
$$
Indeed $z c_0>1$ and
$X^{-1}\sum_{n\le4X}c_0^{\omega(n)}\ll m^{c_0-1}$
by the squarefree divisor expansion.
The resulting exponent is
$$
  \tfrac12(2z-2+c_0-1-c_0\ln(zc_0))=-\delta_0 .
$$
Thus $X^{-1}\sum|F_D(n)|\le m^{-\delta_0+o(1)}$.
Use the triangle inequality for the original inputs,
taking $j\le20m$ in the geometric sum with subsequent
terms negligible by a trivial quadratic bound. This
proves both upper bounds in (1).

## 3. Sparse subset products

Fix $0<c<c'<c_0$ and put $k=\lfloor c B\rfloor$.
Draw $k$ independent prime labels from
$$
             \exp(B^{10})<p\le X^{1/B^2}
$$
with probabilities $1/(Lp)$, where the reciprocal sum
$L=B+O(\ln B)$ by Mertens. Independently mark each
label with probability $1/2$. The labels are distinct
with probability $1-o(1)$ by the bound on the largest
atom. Write $s$ for their product and $a$ for the
product of the marked ones, so $s=X^{o(1)}$.
With probability $1-o(1)$ the following holds:
for every other divisor $a'\mid s$, $a'\ne a$,
$$
    |\ln(a'/a)|>10B,\qquad
    |\ln(a'/a)-\ln(U/D)|>10B.                                  \tag{3}
$$

In increasing order $p_1<\dots<p_k$ we can require
$\ln p_j\ge R_j=B^5 e^{j/c'}$ simultaneously.
Indeed if $R_j>B^{10}$, the number with $\ln p<R_j$
has mean at most $(c/c'+o(1))j$ by Mertens. The
binomial upper tail at $j$ is $\le e^{-\kappa j}$
for some fixed $\kappa>0$. Sum for $j>5c'\ln B$.

At a failure of (3) let $j$ be the largest sorted index
whose inclusion in the two products differs. Fix which
of the original $k$ draws has this rank, and expose all
other labels and all marks. The $j-1$ smaller labels are
known on the event of the prescribed rank. For each of
the at most $2^{j-1}$ choices of the other product's
smaller labels, one of two intervals of length $20B$
must contain $\ln p_j$, since its coefficient is
$1$ or $-1$. On the range $\ln p_j\ge R_j$ the probability
cost for the unexposed independent draw is $O(1/R_j)$.
Indeed each unit log interval there costs $O(1/(LR_j))$
by the prime counting upper bound, and we are bounding
the joint event including the rank condition, before
conditioning on that rank. Summing over draw and rank
costs
$$
              \ll k B^{-5}\sum_{j\ge1}(2e^{-1/c'})^j=o(1).
$$
Hence the pairs $(s,a)$ satisfying (3) in this construction
have total weight
$$
                 \sum_{(s,a)}\frac1s
                     =(1-o(1))\frac{(2L)^k}{k!}.                 \tag{4}
$$

## 4. A large signed input

Let $J\subset[X,4X]$ be any interval of length $\asymp X$.
For each pair in (4) choose distinct primes $p,q$ with
$n=spq\in J$ and
$$
 d=ap\in
    \begin{cases}
       [2D,3D],& D\le\sqrt X/6,\\
       [30D,40D],& D>\sqrt X/6 .
    \end{cases}                                                \tag{5}
$$
Both primes exceed the small label range. There are
$\gg X/(s m^2)$ options by the prime number theorem,
first counting $p\asymp D/a$ and then $q\asymp X/(sp)$.
Each $n$ arises at most twice. The small primes determine
$s$, there are at most two orders of the large primes and
at most one $a$ by (3).

Among divisors in $(D,Dm^4]$ the only possibilities are
$d$ and $n/d$. Indeed a divisor in the interval must
contain exactly one of $p,q$ since $s=X^{o(1)}$.
For $a'p$ apply the first inequality of (3). For
$n/(a'p)$ membership forces
$|\ln(a'/a)-\ln(U/D)|\le4B+O(1)$ since $n\asymp X$
and $ap\asymp D$, so use the second inequality.
Thus the only possible competitor of $d$ is $n/d$.
Its magnitude relative to the term at $d$ in $F_D(n)$
is $d^2/n$, at most $1/4$ in the first range in (5)
and at least $25/4$ in the second. Both Möbius factors
are nonzero. The rest cost at most
$\tau(n)/m^4=4\cdot2^k/m^4=o(1)$, so $|F_D(n)|\ge1/80$.

By (4) and Stirling's formula such inputs number at least
$$
     \gg \frac{X(2L)^k}{m^2 k!}
          =X m^{-2+c(1+\ln(2/c))+o(1)} .
$$
Let $c$ approach $c_0$ from below. The exponent tends
to $-\delta_0$, proving the required single-input bound.

## 5. The original signs

For $R_D$ take any one shift $\nu_0$ as the distinguished
input, and apply §4 there. On those starts the absolute
sum of the other normalized terms is bounded in total
by $O(Xm^{-(3-2\sqrt2)+o(1)})$. Indeed the indicator of
the selected starts is bounded by $80|F_D(t+\nu_0)|$,
so apply Concentration (2) at each distinct shift.
Since $3-2\sqrt2>\delta_0$, the other terms have
absolute sum below $1/500$ on all but a negligible
fraction of these starts.

For $Z_D(t+5m)$ take the least shift and the first slot.
Its normalized magnitude is at least $1/160$ on
$X m^{-\delta_0+o(1)}$ starts. Every other input is
distinct from this one. Use the same product estimate
through $20m$ slots with the summable weights $2^{-j}$.
The rest is negligible pointwise. This proves both
lower bounds of (1) without changing the signs.

## 6. Modular energy at every cutoff

Here is a stronger estimate for the same two choices of $W$.
For any $H=m^{o(1)}$ with $H\ge B^2$, uniformly in
$$
                         1\le|\theta|U\le e^H ,
$$
we have
$$
     \boxed{\displaystyle
      X^{-1}\sum_{t\in I}\|\theta W(t)\|^2
                              =m^{-\delta_0+o(1)} .}             \tag{6}
$$
This gives an unconditional range of frequencies for the
large-divisor residual itself, with no exceptional cutoffs.
The upper endpoint still tends to zero for $\theta$ in
the original real units.

### A shifted divisor-incidence bound

Call $n$ active if it has a divisor $D<d\le D e^{10H}$.
For each fixed $1<c<c_0$ write
$I(c)=c\ln c-c+1$. Uniformly for $0<|a|\le3X$, one has
$$
 \begin{aligned}
  \#\{n\in[X,4X]: n\text{ active}\}
      &\le X m^{-\delta_0+o(1)},\\
  \#\{n,n+a\in[X,4X]:\omega(n)\ge c B,\ n+a\text{ active}\}
      &\le X m^{-I(c)-\delta_0+o(1)} .                         \tag{7}
 \end{aligned}
$$
Indeed the number with $\omega(n)\ge c_0B$ has the first
bound by the ordinary moment at $c_0$ in §2.
For the joint case we need
$$
  X^{-1}\sum_{n,n+a\in[X,4X]}
          c^{\omega(n)}c_0^{\omega(n+a)}
                         \le m^{c+c_0-2+o(1)} .                  \tag{8}
$$
This implies the second bound on the range
$\omega(n+a)\ge c_0 B$.

For $1\le y\le c_0$ we also need
$$
 X^{-1}\sum_{n,n+a\in[X,4X]}
 y^{\omega(n)} z^{\omega(n+a)}
 \sum_{\substack{D<d\le De^{10H}\\ d\mid n+a}}1
                         \le m^{y-1+2z-2+o(1)} .                \tag{9}
$$
The same bound applies to the single input $n+a$ without
the $n$ restriction for $y=1$. Now (9) with $y=1,c$
gives the two assertions of (7) below the threshold
$c_0B$ for the active input, by the same exponents as §2.

Here are proofs of (8)–(9). Take
$Y=X^{1/B^2}$ and $\alpha=\delta/100$.
In every factor $y^{\omega}$ with $1<y\le c_0$, retain only
primes through $Y$ not dividing $a$, and restrict the
$Y$-smooth part of its argument to at most $X^\alpha$.
These changes cost $m^{o(1)}$ as an upper bound.
Indeed the omitted prime ranges have reciprocal sum
$O(1+\ln B)$ by Mertens and splitting the divisors of
$a$ at $m^2$. Thus for each $\epsilon>0$ the omitted
factor exceeds $m^\epsilon$ on only $O_A(Xm^{-A})$
inputs for any fixed $A$, using arbitrarily large fixed
moments by squarefree expansion. The large smooth part
has proportion at most
$$
  X^{-\alpha/\ln Y}\prod_{p\le Y}(1-p^{-1+1/\ln Y})^{-1}
                     \ll\exp(-\alpha B^2+O(B)).
$$
Both exceptions are negligible by Cauchy and fixed divisor
moments, after which let $\epsilon$ tend to zero.

Expand the retained $y^\omega$ into squarefree divisors
$q\le X^\alpha$ with weights $(y-1)^{\omega(q)}$, then
remove the restrictions on smooth parts by positivity.
For (8) the two divisors are coprime since primes dividing
$a$ were excluded. CRT counting and
$\sum_q (y-1)^{\omega(q)}/q\ll m^{y-1}$ over these squarefree
divisors prove (8).

In (9) fix $d$ and a retained $q\mid n$. Since $(q,a)=1$
we need $(d,q)=1$. Write $n+a=du$ so $u$ lies in a unit
class modulo $q$. Uniformly,
$$
   \sum_{\substack{X\le du\le4X\\du\equiv a\bmod q}}
             z^{\omega(du)}
       \le z^{\omega(d)}\frac X{dq}m^{z-1+o(1)} .               \tag{10}
$$
Indeed the progression has length $\gg X^{\delta/2}$.
For $u$ retain only prime factors $p\le Y$ not dividing $dq$.
Expand $\prod_p(1-(1-z)1_{p\mid u})$ up to the least even
order $\ge100B$, an upper bound by Bonferroni. The rounding
cost is $X^{o(1)}$ since $Y^{100B+2}=X^{o(1)}$.
The independent main term divided by the progression length
is at most $m^{z-1+o(1)}$ by Mertens since
$\sum_{p\mid dq}1/p=O(1+\ln B)$, and the truncation error
is at most $\sum_{j\ge100B}(2B)^j/j!\ll m^{-10}$.
This proves (10). Summing over $q$ and over $O(H+1)$
dyadic intervals for $d$ proves (9), using §2 for the
average of $z^{\omega(d)}$.

### Applying incidence at neighboring inputs

For the geometric tail keep $1\le j\le J_0=\lceil 10 H\rceil$
slots initially. We may discard the $O(X/m^4)$ starts at
which any input through slot $20m$ has $\tau(n)>m^6$
by the first divisor moment. Thereafter the unkept slots
through $20m$ have total normalized magnitude
$O(m^6 2^{-J_0})$, and all later slots are negligible by
the quadratic bound. An inactive input has
$|F_D(n)|\le m^6 e^{-10H}$.
Thus even after multiplying by $|\theta|U\le e^H$, if
no kept input is active the result is negligible.
A union bound with the first line of (7) gives the upper
bound of (6), also for the raw sum with its fixed shifts.

For the lower bound fix $1<c<c'<c_0$ with $c$ sufficiently
close to $c_0$. Repeat §§3–4 at the same distinguished input
as in §5, widening both exclusions in (3) from $10B$ to
$20H$. In §3 take $p>\exp(H^{10})$ for the small labels
and $R_j=H^5 e^{j/c'}$. Then $L=B+o(B)$, and the failure
probability is
$$
           \ll k H^{-5}(1+H/B)\sum_{j\ge1}(2 e^{-1/c'})^j=o(1).
$$
These widened exclusions imply that among active divisors
only $d$ and possibly $n/d$ occur. Moreover the distinguished
input has $\omega(n)=k+2\ge c B$. Hence by the second line
of (7) the number of starts with any other active kept
input is at most $X m^{-I(c)-\delta_0+o(1)}$, negligible
compared with the count in §4 for $c$ sufficiently close
to $c_0$ since $I(c_0)=\delta_0>0$.

### Choosing the large prime

Keep $s,a,p$ as in (5), and vary the final prime $q$ there
over $spq\in J$. Write $\xi=1$ for the raw sum and $\xi=1/2$
for the geometric tail. With the negligible errors just
bounded, the target turn up to sign is
$$
       \theta \xi\left(\mu(d)(s/a)q+
                1_{(s/a)q>D}\,\mu((s/a)q)d\right).              \tag{11}
$$
Here $q\ne p$ and $\mu((s/a)q)=-\mu(s/a)$ throughout.
We have included the complementary divisor whenever
it exceeds $D$, even when beyond $D e^{10H}$.
The prime $q$ ranges over an interval of length $V\asymp
X/(sp)\ge X^{\delta/2}$ for large $X$. The absolute
slope times $V$ is
$$
            |\theta|\xi\frac s a V \asymp|\theta| U,
$$
bounded below by a positive constant and above by $O(e^H)$.

For a sufficiently small constant $\epsilon>0$ we may
therefore require (11) to be at distance $\ge\epsilon$
from integers at a cost of at most half the prime choices.
Indeed the preimage of the bad arcs on the two affine
pieces is covered by $O(1+|\theta|U)$ intervals of
length $O(\epsilon V/(|\theta|U))$ each. Enlarge to
this length, which exceeds $X^{\delta/3}$ eventually.
The number of primes in each is
$O_\delta(\epsilon V/(|\theta|U m))$ by the elementary
upper-bound sieve. To see this, apply the sieve in
[Literal Incidence §2](paired-intact-literal-incidence.md#2-a-single-physical-input)
with support equal to the interval length to the power
$1/8$, giving $O(L/\ln L)$ primes at length $L$,
including the possible primes below that support.
Sum the estimates and compare with $\gg V/m$ primes by
the prime number theorem.

Consequently the lower count in §4 still holds for these
selected $q$. Discard the negligible exceptions in this
section. The remaining starts have $\|\theta W(t)\|\ge
\epsilon/2$ for large $X$. Letting $c$ tend to $c_0$
gives the lower bound in (6), uniformly for the indicated
frequencies.
