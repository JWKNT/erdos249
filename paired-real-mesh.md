# Fine real meshes for the signed tails and two intact first harmonics

At a single fixed start, the Fourier transform of the signed real
omitted sum decays faster than any prescribed power of the
frequency over a range reaching $\exp(c\sqrt m)$. The proof uses
elementary prime sums and the exact local coprimality density. It
keeps the mutual exclusion of hits at a prime. Estimating the
cost of that dependence by an additive total variation error
would lose most of the saving.

There is also a joint first harmonic bound for **two ordinary
intact comparisons**, at the original cutoff and a shorter cutoff,
against all real twists of the original omitted sum in a growing
interval. At the first harmonic of just the original comparison
at most one twist on any widely spaced grid can have modulus above
$.71$. The twist required for the irrationality problem can be
that exception.

## 1. The estimates

Use the [disjoint lists](paired-disjoint.md#1-the-statistic),
the original strict odd pair, signs, either reference $i$ and
either $K=L,m$. Define the real sums by
$$
 \begin{aligned}
 T_k(r)&=D_k(2r)-D_m(i),\\
 U(r)&=T_K(r)-D_\infty(2r)+D_\infty(i),\\
 B_j(r)&=T_K(r)-T_{K-j}(r).
 \end{aligned}
$$
At each fixed start $t=3n-3+j_0$ ($0\le j_0\le 11$) take uniform rows on any arithmetic
progression $r=r_0+\Delta l$, $0\le l<M$, $\Delta>0$, inside
$[N,2N)$. The progression can depend on the start. For each
fixed $A>1$ there are $C=C(A)$ sufficiently large and $c=c(A)>0$
sufficiently small such that, whenever
$$
              C\ln m\le d\le c\sqrt{\ln M},
$$
one has, with $e(x)=\exp(2\pi i x)$,
$$
 |\mathbb E_r e(\lambda U(r)+\zeta r)|
      \le e^{-Ad} \qquad (|\lambda|=e^d),                       \tag{1}
$$
$$
 \begin{gathered}
 |\mathbb E_r e(a B_{\lfloor d\rfloor}(r)+\lambda U(r)+\zeta r)|
      \le e^{-Ad} \\
      (e^{-d/8}\le |a|\le e^d,\ |\lambda|\le e^d).
 \end{gathered}                                                 \tag{2}
$$
All coefficients here are real, with $\zeta$ unrestricted.
In (1) one may also insert $e(a B_{\lfloor d\rfloor})$ for
$|a|\le e^d$. Both bounds allow, inside the expectation, any
factor of modulus at most one depending on divisibility by primes
through $e^{\alpha d}$, for a fixed $\alpha=\alpha(A)>0$, over
the four remote lists from slots $K-\lfloor d\rfloor$ through
$K+\lceil(10A+100)d\rceil$. Uniformity is over all such functions.
The same proof permits a fixed number of translates $U(r+j_i)$
at distinct row shifts keeping the rows legal, with
$\max_i|\lambda_i|=e^d$ in (1). Constants can then depend on
their number. In this extension the active translates and the optional
record are taken over the corresponding union of labels. The
$B_{\lfloor d\rfloor}$ terms, when inserted, use those same shifts.

For example with $j=\lfloor d\rfloor$ the joint first harmonic
$$
 \left|\mathbb E_r e(T_K(r)-T_{K-j}(r)-U(r))\right|
                     \le e^{-Ad}                               \tag{3}
$$
uses the full length-$K$ comparison, its full signed omitted
correction and the ordinary first harmonic at the shorter length.
In the last section we derive explicit power savings for rational
approximations on the real line and a bound for the original
first harmonic over a family of omitted twists.

## 2. Elementary reciprocal cancellation

For fixed $\sigma>0$ and $B>1$, there is $\gamma>0$ such that
uniformly for $Y^{1+\sigma}\le |Q|\le Y^B$,
$$
    \sup_{Y\le Y'\le 2Y}
       \left|\sum_{Y<p\le Y'} e(Q/p)\right|
                       \ll Y^{1-\gamma}.                      \tag{4}
$$
Here $p$ denotes primes. We include a proof to allow the entire
band to be a fixed small power of the frequency.

For integers in an interval inside $[R,2R]$, a phase $f(x)$ with
$|f^{(j)}(x)|\asymp_j T/R^j$ through sufficiently many orders
$j\ge2$ has a sum $O(R^{1-\gamma'})$ if $R^{\sigma'}\le T\le R^{B'}$
for fixed positive $\sigma',B'$. Indeed for $T\le R^{3/2}$ the
second derivative bound is $O(\sqrt T+R/\sqrt T)$. Otherwise
apply van der Corput differencing through $H=\lfloor R^{1/4}\rfloor$
shifts. The shifted phases have parameter $Th/R$ for
$1\le h\le H$, by integrating the next derivative, which has
constant sign. The new parameter lies between $R^{1/2}$ and
$R^{B'-3/4}$. A bounded number of steps suffices, since each
differencing bounds the squared sum by
$O(R^2/H+(R/H)\sum_{h\le H}|S_h|)$ with $S_h$ the shifted sum.
This also proves the assertion on every clipped interval.

Use Dirichlet convolution and $V_0=Y^{1/8}$. With subscripts denoting
restriction to arguments at most $V_0$ or above it, the identity
$$
 \Lambda=\mu_{\le}*\ln -\mu_{\le}*\mathbf1*\Lambda_{\le}
                +\Lambda_{\le}+ (\mu_>*\mathbf1)*\Lambda_>
$$
follows from $\ln=\mathbf1*\Lambda$. In the first two sums fix
the product $a\le Y^{1/4}$ of the restricted arguments. The
remaining reciprocal sum on $n\asymp Y/a$ has parameter
$|Q|/Y$ and hence a power saving by the derivative estimate,
using partial summation for the logarithm. The total after
summing $a$ has a power saving, since the coefficients cost
$Y^{o(1)}$ by the divisor bound. The third term vanishes.

In a dyadic piece of the last term let $a\asymp R$, $b\asymp S$,
$RS\asymp Y$ and $R,S\gg Y^{1/8}$. Both separate coefficients
cost $Y^{o(1)}$. Apply Cauchy–Schwarz on $a$, then expand in
$b,b'$. For $|b-b'|\le S Y^{-\sigma/2}$ use the trivial bound,
at relative cost $O(Y^{-\sigma/2}+1/S)$ before taking a square root
and allowing $Y^{o(1)}$. Otherwise the phase
$Q(1/b-1/b')/a$ on the intersection interval has parameter
$\asymp (|Q|/Y)|b-b'|/S\gg Y^{\sigma/2}$, at most a fixed power
of $R$. The same derivative bound saves a power there. This proves
the desired estimate for $\Lambda$ after all dyadic summations.
Removing prime powers and partial summation give (4).

## 3. Transfer and local factors

Write $h_0=3H$, $J=\lceil(10A+100)d\rceil$, $Y=e^J$. A label
consists of one of the arguments
$$
    x=t+2h_0 r+u h_0+vG+s,\quad u,v\in\{0,1\},
          \quad K-\lfloor d\rfloor\le s\le K+J .
$$
The labels are distinct, also for the translated rows in (1),
by the original disjointness argument and $J=o(m)$. There are
$O_A(d)$ labels. Reference contributions are constants in $r$.
Retain just these slots and replace $V(x)$ by
$$
     (t+vG)\big(F_P(x)-F_Y(x)\big)-\chi(x),\qquad
     F_z(x)=\prod_{p\le z,\ p\mid x}(1-1/p).
$$
The [exact formula](paired-disjoint.md#2-disjointness-and-exact-cancellation)
bounds the total error after all multipliers by
$$
  O_A\left(e^d m^{1+o(1)}
    \left[2^{-J}+2^d\left(m/Y+(Nh_0+m)/X\right)\right]\right)
                         \le e^{-(A+3)d}.
$$
The first term is the geometric tail. In particular all four
signs are kept and no linearization of prime products is used.

For now take $\zeta=0$. Keep divisibility at primes of $2h_0\Delta$
fixed. At the other primes through $Y$ use independent uniform
residues of $l$. Any bounded test of all the recorded hits has
error $O(e^{-(A+3)d})$. Indeed use the
[grouped expansion](paired-intact-harmonics.md#3-a-finite-prime-model-for-5)
on the bands $(Y^{2^{-i-1}},Y^{2^{-i}}]$ down to $P=m/10$. Each
has model expectation $O_A(d)$ of hit primes. Truncation at
$k=\lceil C_A d\rceil$ differences costs at most
$3^{k+1}\binom{b_i}{k+1}$ in absolute mass in a group with $b_i$
hits. The model expectations of these bounds are
$(O_A(d)/(k+1))^{k+1}$, so the product of one plus the bounds,
minus one, has model expectation $O(e^{-(A+4)d})$ for $C_A$
large. The truncated product and the latter positive error
majorant have total coefficient mass $e^{O_A(d^2)}$, and each
residue prescription has modulus at most this large. Indeed the
sum of the upper logarithmic endpoints is $O_A(d)$ and the cost
of choosing labels contributes $O_A((\ln d)^2)$ inside this sum.
The Chinese remainder rounding error is at most $1/M$ per
prescription. Take $c$ small so the coefficient and modulus
bounds are at most $M^{.001}$. This proves the transfer, also
for the positive error majorant on the actual rows.

To include a linear twist write $\zeta r=\zeta r_0+\omega l$.
If $\|q\omega\|\ge M^{-1/4}$ for every $1\le q\le M^{.001}$,
each prescription against the twist costs $O(M^{-3/4})$ by
geometric summation. The same absolute error majorant still
applies. Otherwise take such a $q$ with $\|q\omega\|<M^{-1/4}$,
partition into pieces of length $\asymp M^{1/8}$, and then into
classes modulo $q$. The twist is constant up to $O(M^{-1/8})$
there. Each resulting progression has length at least $M^{.12}$,
so the preceding transfer without twists applies on each, with
its own fixed primes and ample margin. The estimates on model
averages below hold for each such progression.

## 4. Hiding a band without additive collision errors

Call a label active if it belongs to a chosen component with
$|\lambda|=e^d$ and $1\le s-K\le d/4$ in (1). In (2) use instead
the labels with $.8d\le K-s<\lfloor d\rfloor$. In either case we
have at least
$d/2$ active labels eventually. Write
$$
      \rho=e^{-4(A+4)},\qquad \alpha=\rho/2 .
$$
Hide the primes in the complete dyadic intervals in
$[e^{\alpha d},e^{d/4}]$, excluding divisors of the progression
step $2h_0\Delta$ and all nonzero differences between labels.
At most $O_A(md^2)$ primes are excluded. The discarded reciprocal
mass is $o(1)$, since $d\ge C\ln m$ with $C$ sufficiently large.
The first available dyadic interval can start strictly above
$e^{\alpha d}$ so the optional weight is determined by the
exposed data.

First suppose the hits at the hidden primes are independent
Bernoulli variables with probability $1/p$ for every label.
Condition on all exposed data. At one active label the probability
of no hidden hit is $(4\alpha+o(1))$ by Mertens' theorem.
More than $m$ hidden hits have probability $o(1)$ by the factorial
moment bound. Otherwise, with at least one hit, expose the
number in every dyadic interval, choose one hit in the highest
occupied interval uniformly, and expose all others. The remaining
prime has weights proportional to $1/(p-1)$ over available primes
of this interval, by the Bernoulli odds. This rule works separately
at each label.

At this label the varying phase is up to a constant $\pm Q/p$
where
$$
      Q=|a_s|\, 2^{-s}(t+vG)\,\varphi(R)/R
$$
and $R$ is the product of all other hit primes through $Y$ at this
label, with $a_s=\lambda$ in (1) or $a_s=a$ in (2). Even on formal
arrays $\varphi(R)/R\gg 1/\ln Y\gg_A 1/d$ by Mertens. Hence
$$
                   e^{.35d}\le Q\le e^{2d}.
$$
In (2) the lower exponent is available since
$.8\ln 2-1/8>.4$. Thus (4) applies on the occupied interval
$(U,2U]$ with $\sigma=.2$, $B=3/\alpha$. Removing the unavailable
primes and the at most $m$ other hits still leaves total weight
$\gg1/\ln U$, and the weighted exponential sum is $o(1/\ln U)$
by (4) and partial summation. The $O_A(md^2+m)$ unavailable primes
cost $o(1/\ln U)$ by the lower bound on $U$. The conditional
expectation for an active label therefore has modulus at most
$5\alpha$ after averaging over the counts. This uses only Mertens'
product and the prime count on a complete dyadic interval for
the size of the weights.

It remains to treat the true categorical model at a hidden prime.
Write $B_p=\delta_0+u/p$, $u=\delta_1-\delta_0$ as measures on one
hit bit. The joint law puts mass $1/p$ at each singleton hit and
the rest on no hit. In its tensor expansion with $u$ on a subset
of $k$ labels and $B_p$ on all remaining labels the coefficient
is $(1-k)(-1)^k p^{-k}$, as in
[the moment calculation](paired-word-recovery.md#7-a-quantitative-exceptional-fraction).
In particular singletons vanish. Each chosen subset of $k\ge2$
costs at most $(4/p)^k$ in absolute mass.

Expand across all hidden primes. Each active label untouched by
all chosen subsets still has its independent Bernoulli law and
hence contributes a factor at most $5\alpha$. A touched label
costs at most one after charging the absolute masses. If there
are $n$ labels and $l$ active ones, the bound is
$$
  (5\alpha)^l
   \prod_{p\ge e^{\alpha d}}
      \left(1+\sum_{k=2}^n\binom nk (4/(5\alpha p))^k\right)
    \le (5\alpha)^l\exp(O_A(n^2 e^{-\alpha d})).
$$
This is at most $e^{-(A+2)d}$ for large $m$. It absorbs all
dependence at a prime without a separate error of order
$e^{-\alpha d}$. The transfer and truncation prove (1)–(2).

## 5. Approximants on the real line

Take $A=10$, $R=m^C$, $Q=\exp(c\sqrt{\ln M})$, and suppose
$R\le Q$. Let $y$ be any real function of the optional record
in Section 1 taken at $d=\ln R$, and let $\eta$ be real.
For every real $b\ge1$ and $0<\delta\le1/8$ with $b/\delta\le Q$,
$$
 \Pr\{\|b U(r)-y-\eta r\|\le\delta\}
                \ll \delta(1+R/b).                             \tag{5}
$$
Indeed use the Fejér kernel of order $\lfloor1/(2\delta)\rfloor$,
which is $\gg 1/\delta$ on this arc. The Fourier estimate (1)
applies at $\lambda=k b\ge R$ since the record at $\ln R$
is included at every larger $d$. The terms $kb<R$ cost
$O(1+R/b)$ in total and the rest $O(1)$.

In particular for $1\le H\le\sqrt{Q/8}$,
$$
 \Pr\left\{\exists 1\le b\le H,\ a\in\mathbb Z:
        \left| U(r)-\frac{a+y_b+\eta_b r}{b}\right|\le Q^{-1}
     \right\}
       \ll \frac{H^2+RH}{Q},                                   \tag{6}
$$
where $b$ ranges over integers and each center may use a different
record prediction. Set $\delta=b/Q$ in (5) and sum. In particular
for $\ln M\asymp m$ and $H=Q^{1/2-\epsilon}$ this saves
$Q^{-2\epsilon+o(1)}$ for any fixed $0<\epsilon<1/2$.

For an equidistribution assertion choose $b$ with $R\le b\le Q^{1/2}$.
Erdős–Turán through $\lfloor Q/b\rfloor$ gives discrepancy
$$
               O\big(b/Q+b^{-10}\big)
$$
for $bU(r)-y-\eta r$ modulo one. In particular this bounds
the discrepancy by $O(Q^{-10/11})$ at $b=Q^{1/11}$ whenever this
choice is in range.

## 6. The two ordinary harmonics on small intervals of the real tail

Let $j=\lfloor\ln Q\rfloor$. For real intervals $I$ and circle
arcs $J$, and either $B=B_j$ or $B=B_j-U$, we have
$$
 \Pr\{U\in I,\ B\bmod1\in J\}
     = |J|\Pr\{U\in I\}+O(R(\ln Q)/Q).                         \tag{7}
$$
There is also a nonnegative smooth probability density $g$ on
the real line with $\|g^{(h)}\|_\infty\ll_h R^{h+1}$ for
$0\le h\le 8$, such that
$$
              \Pr\{U\in I\}=\int_I g(x)\,dx+O(R/Q).             \tag{8}
$$
This is a local approximation to the actual distribution. Its
density can depend on all the fixed parameters.

To prove this, choose an even nonnegative Schwartz probability density
$f$ with Fourier transform supported on $[-1/4,1/4]$, for example
the normalized square modulus of the inverse transform of a real smooth
nonzero bump on $[-1/8,1/8]$. Set $f_Q(x)=Qf(Qx)$ and convolve the
law of $U$ with $f_Q$ to obtain $g$. By (1) the $h$th derivative
is bounded by a constant times
$\int_0^R x^h\,dx+\int_R^\infty x^{h-10}\,dx$. Equation (5) at
$b=1$ bounds the mass in every interval of length $v$ by
$O(R(v+1/Q))$. Thus replacing $\mathbf1_I(U)$ by
$(\mathbf1_I*f_Q)(U)$ costs $O(R/Q)$ in mean absolute error, by
applying this interval bound at the endpoints and integrating
against $f_Q$. This proves (8).

For (7) first intersect $I$ with $[-m^2,m^2]$ since $|U|\le m^2$
by the geometric sum and $V(x)\le x$. For $1\le |k|\le Q/2$,
Fourier inversion and (2) give
$$
 \big|\mathbb E\,\mathbf1_I(U)e(kB)\big|
        \ll R/Q+Q^{-10}Q |I| \ll R/Q.
$$
Indeed all the required real twists are of modulus at most
$Q/4+|k|$. Erdős–Turán for the measure restricted to $I$ gives
(7). The same bound applies with an additional weight of modulus
at most one in the displayed Fourier estimate, depending on the
optional record at $d=\ln Q$.

In particular suppose $\ln M\asymp m$ and partition the range of
$U$ into cells of length $Q^{-\kappa}$ for fixed $0<\kappa<1$.
Let $Y$ be **any** real function of the cell and of this record.
Summing the preceding Fourier estimate over the $Q^{\kappa+o(1)}$
cells with the corresponding weight $e(-kY)$ gives
$$
  \big|\mathbb E e(T_K-T_{K-j}-U-Y)\big|
                        \ll Q^{-1+\kappa+o(1)} .
$$
The circle discrepancy of the argument has the same bound by
Erdős–Turán, also when $-U$ is omitted. Thus even a nonlinear
choice of the correction based on the real omitted sum at this
resolution does not predict the difference of these two intact
angles.

## 7. Testing the original ordinary harmonic

For any separated collection of real numbers $\lambda_i$ in
$[0,Q]$ with $|\lambda_i-\lambda_j|\ge R$ when $i\ne j$,
and any linear coefficients $\zeta_i$, put
$$
         C_i=\mathbb E_r e(T_K(r)-\lambda_i U(r)+\zeta_i r).
$$
The Gram matrix of $e(\lambda_i U(r)-\zeta_i r)$ has diagonal
one and off-diagonal absolute row sums $O(R^{-10})$ by (1)
and the spacing. Thus
$$
                      \sum_i|C_i|^2\le1+O(R^{-10}).             \tag{9}
$$
For example if $\ln M\asymp m$, for all but $O(Q^{1/2})$ of the
integer twists in $[0,Q]$ one has $\sup_{\zeta}|C_i|\le Q^{-1/5}$,
by splitting into $\lceil R\rceil$ residue classes and taking
the maximizing coefficients. If one twist has modulus one,
all others at distance at least $R$ from it have modulus at
most the inverse tenth power of that distance by (1).

The estimates are unconditional for the signed real omitted sums
and the indicated ordinary harmonic correlations. Under rationality
the twist $\lambda=1$, $\zeta=0$ has modulus one. The denominators
in (6) are much smaller than the denominator $2^m$ of the observed
comparison. Thus neither (6) nor (9) excludes exact matching at
that twist.
