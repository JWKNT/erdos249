# A square-root bound for repeating a tail at two nearby shifts

Let $a_n=\varphi(n)/2$ for $n\ge3$,
$T_n=\sum_{j\ge0}2^{-j-1}a_{n+j}$ and $W_n=2a_n+a_{n+1}$.
The recurrence gives
$$
                     4T_n-T_{n+2}=W_n.
$$
We use a prime at either of the two positions contributing to $W$.
The identity above eliminates the unknown infinite part of the
tail. Recording the prime factors of an integer in increasing
order then gives a uniform bound with no exceptional set.

## 1. Consequences at prime starts

Use primes $p\in[2.45X,2.60X]$. For any two prescribed intervals of
length one, the number of primes with $T_p,T_{p+2}$ in these
intervals is at most $X^{1/2+o(1)}$. The same holds for
$T_{p-1},T_{p+1}$. This applies in particular to simultaneous
**exact** repeats. In either case one can use intervals of length $H$
with an extra factor $1+H$. The analogous restriction on $W$
alone has the same bound.

Indeed
$$
          2W_p=2(p+1)+\varphi(p+1)-4,\qquad
          2W_{p-1}=(p-1)+2\varphi(p-1).
$$
Each of the intervals for $4T_n-T_{n+2}$ gives $O(1+H)$
possible integers on multiplying by two. Apply Section 2.

There is a simultaneous improvement outside a small proportion of
prime starts. For fixed sufficiently small $\eta>0$, discard a
fraction at most
$$
                          O(\eta\log^2(2/\eta))
$$
of the primes. The two bounds on the retained set are then
$O((1+H)X^{1/2-\eta+o(1)})$. The same exclusions work for
all the intervals. Section 3 gives a version with $\eta\to0$.

For instance in any common class of more than $X^{1/2+\epsilon}$
primes with the same $T_p$, there would be at least
$X^{\epsilon-o(1)}$ values of $T_{p+2}$ separated from one another
by at least one. The bound on the class size required here still
exceeds the guaranteed repetitions in
[the rational case](prime-collisions.md). In particular this
does not preclude rationality.

## 2. A bound uniform in the positive coefficients

Let $L=\ln X$, $B=\ln L$ and fix $C>0$. For positive integers
$A,B'$ at most $X^C$, uniformly in the integer $m$, the number of
solutions to
$$
               A n+B'\varphi(n)=m,\qquad 2X\le n\le3X
                                                                  \tag{1}
$$
is at most
$$
                          X^{1/2}\exp(O_C(L/B)).
$$
The proof also gives the same bound for exact fibers with arbitrary
positive **real** coefficients, with absolute implied constant.
Indeed any collision of two distinct inputs forces the ratio of
the coefficients to be rational with numerator and denominator
at most $3X$, by subtracting. One may rescale and use (1).

Order prime factors with multiplicity, and let $d$ be the last
initial product not exceeding $\sqrt X$, allowing $d=1$.
Write $P$ for the next prime. It exists, and
$$
                     d\le\sqrt X<dP.
$$
All Euler factors lost by replacing $n$ with $d$ come from primes
at least $P$. Put $f(d)=\varphi(d)/d$. Then
$$
  0\le f(d)-f(n)\ll L/P,\qquad
  0\le n-\frac{m}{A+B'f(d)}
             \ll \frac{B'}{A}\frac{XL}{P}
             \le \frac{B'}{A}d\sqrt X L .                        \tag{2}
$$
Independently $d\mid n$ and $\varphi(d)\mid\varphi(n)$, so
$$
                 Ad(n/d)\equiv m\pmod{B'\varphi(d)}.
$$
For a solvable congruence its gcd $g=(Ad,B'\varphi(d))$ divides
$m$ and is at most $A(d,m)$. Consequently $n$ runs in one
progression of spacing
$$
           \frac{d B'\varphi(d)}{g}
                \gg \frac{B'}A\frac{d^2}{L(d,m)}.                \tag{3}
$$
Here $d/\varphi(d)\le\zeta(2)\sum_{k\mid d}1/k\ll L$.
The ratio $B'/A$ in (2) cancels the one in (3).
The count is bounded by
$$
  \ll\sum_{d\le\sqrt X}\left(1+
              \frac{\sqrt X L^2(d,m)}{d}\right)
          \ll\sqrt X L^3\tau(m)
$$
since $(d,m)\le\sum_{k\mid d,\ k\mid m}k$.
When a solution exists $0<m\le6X^{C+1}$. To see the stated divisor
bound, primes up to $\sqrt L$ contribute at most
$(1+O_C(L))^{\sqrt L}$ to $\tau(m)$, and there are at most
$O_C(L/B)$ larger factors with multiplicity, each costing at most two.

For $0<\eta<1/10$, restrict to $n$ with **no** initial product
in $[X^{1/2-\eta},X^{1/2+\eta}]$. We then have
$d<X^{1/2-\eta}$ and $dP>X^{1/2+\eta}$, so $\sqrt X$ is
replaced by $X^{1/2-\eta}$ in the last bound of (2), and in the
count. This is independent of the coefficients.

## 3. Prefix exclusion at shifted primes

Write $n=p+u$ with $u=1$ or $-1$, and use either sign with the
same estimates. Suppose $1/L\le\eta\le\eta_0$ with a sufficiently
small absolute $\eta_0$. Put
$$
         \gamma=1/(1000\ln(2/\eta)),\qquad z=X^\gamma.
$$
We bound the fraction of primes $p$ for which some initial product
$d$ lies in the prohibited interval of Section 2.

If the largest prime in $d$ is at most $z$, the $z$-smooth part
of $p+u$ exceeds $X^{.39}$. By the truncated moment from
[prime block separation, Section 2](prime-block-separation.md#2-how-many-small-factors-need-recording),
the proportion is $O(\exp(32-.39/\gamma))=O(\eta)$.
Indeed use the single shift $u$, $\sigma=1/\ln z$ and stop
at the first divisor above $X^{.39}$, still below $X^{3/4}$.
There is just one reduced class for each divisor in the moment.
The [Brun–Titchmarsh bound](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
and the Euler product there apply without any change for $u=-1$.

Otherwise the remaining cofactor $e=n/d$ has no prime divisor
at most $z$. Also $de-u=p$ is prime. For fixed $d$ this costs at most
$$
                   \ll \frac{X}{d(\ln z)^2}\frac{d}{\varphi(d)}
                         +(X/d)^{.06}                           \tag{4}
$$
possibilities. For clarity apply
[the elementary Selberg square](odd-valuations.md#11-a-sieve-in-one-progression)
to $e$ on an interval of length $O(X/d)$ with two classes at
odd primes $l\le z$ not dividing $d$, namely $0$ and $u d^{-1}$.
At the primes dividing $d$ use just the class zero. Ignore two.
The calculation with varying numbers $r_l\in\{1,2\}$ of classes
uses $a(l)=r_l/l$ in that proof. Its mean bound only improves and
the same error holds. Its small cutoff condition is satisfied since
$X/d\ge X^{.4}$ and $\eta_0$ can be chosen small enough.
For the product bound use $1-2/l\le(1-1/l)^2$ and
$\prod_{l\le z}(1-1/l)\le 1/\sum_{k\le z}1/k$ over primes.
Each odd prime dividing $d$ costs at most $(1-1/l)^{-1}$ relative
to the squared product. This proves (4).

On any dyadic interval $D\le d<2D$ we have
$\sum 1/\varphi(d)\ll1$. Indeed expand
$d/\varphi(d)=\sum_{k\mid d}\mu^2(k)/\varphi(k)$ and use
$\sum_k1/(k\varphi(k))<\infty$.
There are $O(1+\eta L)$ such intervals covering the range of $d$.
Summing (4) and dividing by the prime count $\asymp X/L$ yields
$$
              \ll \frac{\eta+1/L}{\gamma^2}+O(X^{-.2}),
$$
as required. Take the union for $p+1$ and $p-1$.
For example, $\eta=B^{-1/2}$ gives outside a vanishing proportion
of primes the bound $X^{1/2-(1-o(1))/\sqrt B}$ at bounded interval
length.

## 4. Other projections on two consecutive sites

In place of a two-step block, let
$a_{p-1},a_p$ or $a_p,a_{p+1}$ enter with any prescribed positive
weights. By Section 2 each exact fiber still has the stated bound,
uniformly in the weights. In particular this applies to the projection
$$
   2u T_p+(2v-u)T_{p+1}-vT_{p+2}
                       =u a_p+v a_{p+1},\qquad u,v>0.
$$
The analogous expression starting at $p-1$ works too. Coefficients
and targets can be chosen after the small exceptional set is removed.
