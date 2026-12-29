# Large prime factors at late slots on every row progression

We estimate the first harmonic of the actual proper-divisor
sum at one late input, retaining every eligible divisor there.
The estimate is uniform over the original progressions, allows
the full record of [Slot Rank §1](paired-intact-slot-rank.md)
and covers inputs with a sufficiently large prime factor.
The remaining factorizations and the intact comparison with
all other inputs are outside this result.

In the bilinear part of Vaughan's identity the Mellin transform
at fixed frequency sees few cofactors. Removing a single prime
from the cofactor gives a spacing estimate on the real phase.
The power saved this way can be arbitrarily small, so §4 gives
a hybrid large sieve which handles the record without spending
that saving. For slots even closer to the end, §7 uses two
removed primes to obtain cancellation inside the Mellin integral.

## 1. Statement and reduction

Use any of the four remote inputs of the
[original trial](paired-disjoint.md#1-the-statistic). Thus
$m=1+\lfloor\log_2 X\rfloor$, $P=m/10$,
$\Pi=\prod_{p\le P}p$, $d_0=2h=4p_*\Pi$ and the step prime
satisfies $m^3\le p_*\le2m^3$. The proof also works with
$d_0=4\Pi$. Write $e(y)=\exp(2\pi i y)$ and use the notation
of [Slot Rank §2](paired-intact-slot-rank.md#2-factorization-and-typical-powers-of-two),
$$
 z=z_*+d_0r=gW,\qquad W=x+Hr,\qquad
 g=(z_*,d_0),\quad H=d_0/g,\quad C=g F_P(g),\quad
 N=\lfloor X^{.8}\rfloor,\quad d_0=X^{.1/\ln2+o(1)}.
$$
Here $x=z_*/g$ is a unit modulo $H$ and
$F_P(g)=\prod_{p\le P,\ p\mid g}(1-1/p)$ over primes.
Take any $N$ consecutive rows with $X\le z\le5X$, any
subinterval $I$ of those rows, and put
$$
                  Q=2^j,\qquad .887m\le j\le .941m.
$$
The record consists of $r\bmod 2^{J+1}$ and the valuations
of up to $100J$ prescribed integer affine forms of $r$ at
the primes $p\le 2^J$, capped at $1+\lfloor\log_p2^J\rfloor$.
Here $J=\lfloor c\sqrt m\rfloor$ with a sufficiently small
absolute $c>0$. For every complex function $G$ of this
record with $|G|\le1$, uniformly in all the stated choices,
$$
 \boxed{\displaystyle
  \sup_{1\le|l|\le X^{.0001}}
  \left|\frac1N\sum_{r\in I}G(r)
       \mathbf1_{P^+(W)>X^{.73}/g}
                     e(l V(z)/Q)\right|=o(1).}                 \tag{1}
$$
Here $l$ is integral and $P^+(W)$ denotes the largest prime
factor, with $P^+(1)=1$. The same conclusion holds for any further interval
restriction on this prime. Section 7 extends the range of
$j$, and §8 allows the lower cutoff $X^{.73}/g^3$. As in
[Slot Rank §7](paired-intact-slot-rank.md#7-preserving-the-spectral-estimate),
the record at the original trial can predict the true omission
to error $o(2^{-J/4})$. Thus adding either true omission to
the tested turn works through $|l|\le2^{J/4}$ when the
corresponding forms are included.

### The factorization

In (1) write $W=up$ with $p>X^{.73}/g$ prime. Then
$u\le5X^{.27}$, $p>u$, $p\nmid g$, and $(u,H)=1$.
The prime is unique. Write $\chi_0(g)=\mathbf1_{(g,\Pi)=1}$.
The exact identity $V(z)=CW-\chi_0(g)-\varphi(z)$ gives the turn
$$
       \frac{l}{Q}\big(D_u p+\varphi(gu)-\chi_0(g)\big),
             \qquad D_u=Cu-\varphi(gu).
$$
Fix $\eta=.0002$ and then any $0<\delta<\eta$. Keep only
$u$ having a prime $q$ in $[X^\delta,X^\eta]$ exactly once.
The loss in (1) has upper limit $O(1/\ln(\eta/\delta))$
for small $\delta$. Two moments of the count of such prime
divisors of $W$ before excluding repeats give mean
$\ln(\eta/\delta)+o(1)$ and variance at most the mean plus
$o(1)$ by the progression count, with rounding
$O(X^{2\eta}/N)$. Repeated powers cost $o(1)$ by the same
count. These primes cannot be $p$ or divide $d_0$.
All record and convolution parameters below are independent
of $\delta$. For every retained $u$,
$$
   X^{-\eta-o(1)}\le \frac{D_u}{gu}
       =F_P(g)-\frac{\varphi(g u/q)}{g u/q}(1-1/q)\le1 .        \tag{2}
$$
Indeed $F_P(g)\ge\varphi(gu/q)/(gu/q)\gg1/\ln X$
by Mertens.

Put $Z\asymp X/g$ for the left endpoint of the interval
of $W$, $L=HN$ and $\tau=L/Z=X^{-.055730\ldots+o(1)}$.
Insert a smooth weight $w(W)$ supported inside the chosen
interval, with $0\le w\le1$ and derivatives of order $i$
bounded by $O_i((X^{.001}/L)^i)$, equal to one off boundary
strips of width $O(LX^{-.001})$. If the interval is shorter
discard it. This costs $O(X^{-.001}+1/N)$ in (1). Write
$\mathfrak m=\prod_{p\le2^J}p^{1+\lfloor\log_p2^J\rfloor}$.
Replace the prime indicator by $\Lambda(p)/\ln p$ and impose
$(p,\mathfrak m)=1$ throughout. This is exact on primes and
the prime powers cost $O(X^{.635+o(1)}/N)$ by summing
$O(\sqrt{X/(gu)}\ln X)$ per $u$. We write $p$ also for the
new integer variable.

Apply Vaughan's identity as in Slot Rank §3 with
$$
                         U=\lfloor X^{.261}/g\rfloor .
$$
Specifically, writing $*$ for Dirichlet convolution, use
$$
 \Lambda=\mu_{\le U}*\ln-\mu_{\le U}*\Lambda_{\le U}*1
          +\Lambda_{\le U}+\mu_{>U}*\Lambda_{>U}*1.
$$
The short summand misses the range. Use Type I with initial
product $d\le U^2$ and free variable $s$, and Type II with
$p=ab$, both $a,b>U$. The Type I coefficient at $d$ is
$\mu_{\le U}(d)$ or $-(\mu_{\le U}*\Lambda_{\le U})(d)$,
with free weight $\ln s$ or $1$ respectively. Type II has
coefficients $\mu(a)$ and $(\Lambda_{>U}*1)(b)$. These
are $O(\ln X)$ since $\sum_{d\mid n}\Lambda(d)=\ln n$.

## 2. Record estimates used below

Fix $\rho=.00005$, $R=X^\rho$. Apply the odd-prime construction
of [Slot Rank §6](paired-intact-slot-rank.md#6-truncating-the-record-at-odd-primes),
including the dyadic split, in any integer
progression parameter $n$. Allow up to $101J$ supplied affine
forms of $n$ with the original caps, plus $n\bmod 2^{J+1}$.
Extend every bounded record multiplier to unobserved record
values by zero. For $|G_0|\le1$ a function of this record
the approximation $G_1(n)$ satisfies
$$
 G_1(n)=\sum_{\beta} c_\beta e(\beta n),\qquad
 \sum|c_\beta|\le R,\quad
 \operatorname{den}(\beta)\mid \mathfrak m,\quad
 \operatorname{den}(\beta)\le R .
$$
Choose $c$ sufficiently small throughout. The pointwise
positive majorant $E(n)\ge |G_0(n)-G_1(n)|$ there satisfies
$$
  \sum_{n\in I'} E(n)^2
       \ll |I'|e^{-\Omega(J)}+R                               \tag{3}
$$
on every interval $I'$. This follows by expanding the square
of the same truncated positive majorant, with at most
$\exp(O(J^2))\le R$ total absolute coefficient, and rounding
the residue counts. Its second moment in independent uniform
residues is $e^{-\Omega(J)}$ as in Slot Rank §6. The parameter
$c$ is small enough for both expansion bounds, including
$2^{J+1}$ for the dyadic cases of $G_1$.

For any unit $b_0\bmod H$ we also have
$$
   \mathbb E_{n\bmod\mathfrak m:\ (b_0+Hn,H\mathfrak m)=1}
                  |G_1(n)|\ll1 .                              \tag{4}
$$
Indeed the odd-prime coordinates are independent under this
condition, and each class modulo $p^k$ has probability at most
$2/p^k$. This changes only the constants of the same exponential
moment proof. The majorant does not depend on the dyadic case.
Forced affine levels are removed before truncating as there.

## 3. Type I

Fix $u$, $K=N/u$ and
$$
               \alpha=lD_uH/Q .
$$
By (2), the permitted $j,l$ and $u\le5X^{.27}$, eventually
$$
  |\alpha|K\ge X^{.003},\qquad
  |\alpha|\le X^{-.47},\qquad
                  U^2/K\ll X^{-.008}.                         \tag{5}
$$
For example the lower exponent before slack is
$.8+.1/\ln2-.941-.0002>.003$. For each $d$ coprime to $H$
write $s=s_0+Hn$ in the required progression, so
$r=r_0+ud n$. Use §2 directly on $n$, appending the extra
affine form $ds$ to impose $(ds,\mathfrak m)=1$. Thus the
**entire** bounded multiplier including this test has an
approximation of the stated form. We need no sharp sieve for
the coprimality condition in this branch.

The $n$ interval has length $O(K/d+1)$, and $K/d\gg X^{.008}$.
By (3) and Cauchy the error for each $d$ before logarithmic
weights is at most
$$
  O\left((K/d)e^{-\Omega(J)}+\sqrt{R K/d}\right).
$$
Since $K/d\gg X^{.008}$, summing over $d$ costs
$O(K e^{-\Omega(J)})$ including the logarithmic factors.
The smooth weight, reciprocal logarithm and possible logarithm
of $s$ have size and total variation $O(m^{O(1)})$ on their
support, so partial summation reduces the remaining estimate
to the geometric sums
$$
                \min(K/d,\|\alpha d+\beta\|^{-1}) .
$$
The frequencies $\beta$ can depend on $d$. Sum over
all $O(R^2)$ rationals of denominator at most $R$, at additional
coefficient cost $R$.

For any one $\beta$ sum on $D\le d<2D$. When
$2|\alpha|D<1/(2R)$ there is distance at least
$|\alpha|d$ from the nearest integer, so the contribution
is $O(1/|\alpha|)$. Otherwise divide the varying frequency
into unit intervals centered at integers. Its spacing is
$|\alpha|$. On each interval bound the closest term by
$K/D$ and the others by harmonic summation. This gives
$$
  \sum_{D\le d<2D}\min(K/d,\|\alpha d+\beta\|^{-1})
  \ll (1+|\alpha|D)
          (K/D+|\alpha|^{-1}\ln X)
          \ll K X^{-.0029}
$$
by (5) and $1/D\ll R|\alpha|$. These savings absorb $R^3$
and logarithmic factors. Summing over $u$ using
$\sum K\ll m N$ completes this branch.

## 4. A hybrid large sieve for characters on the record

Let $\mathcal F$ consist of all characters on the units modulo
$H\mathfrak m$ induced by some character modulo $Hd$, with
$d\mid\mathfrak m$ and $d\le R$. This is a single set, counting
each character once regardless of how many such moduli work.
For coefficients $a_n$ on $n\asymp A$ supported on the units
modulo $H\mathfrak m$ and $T\ge1$,
$$
 \boxed{\displaystyle
 \sum_{\chi\in\mathcal F}\int_{-T}^T
  \left|\sum_n a_n\chi(n)n^{iv}\right|^2dv
    \ll \big(A+HT R^2\ln(2R)\big)\sum_n|a_n|^2.}              \tag{6}
$$
The implied constant can depend on the fixed dyadic comparability
in $n\asymp A$.

To prove this, group the characters by restriction $\psi$ to
the kernel of reduction of units modulo $H$. For each $\psi$
choose one representative $\chi_\psi$ induced from $Hd_\psi$
as above. All extensions are obtained by multiplication with
characters modulo $H$, since reduction on units is surjective.
By character orthogonality on $H$, the left side before
integration is
$$
 \varphi(H)\sum_{b\bmod H}^{*}\sum_\psi
 \left|\sum_k a_{b+Hk}(b+Hk)^{iv} f_{\psi,b}(k)\right|^2,
$$
where $f_{\psi,b}(k)$ evaluates that representative on
$b+Hk$ modulo $Hd_\psi$, **zero only at nonunits of this
smaller modulus**. This convention is legitimate by the
support of $a_n$.

At fixed $b$ the $f_{\psi,b}$ are pairwise orthogonal periodic
functions of $k\bmod\mathfrak m$, with norms at most one.
For two of them the product with conjugation is supported on
units modulo $H[d_\psi,d_{\psi'}]$ with the given residue $b$.
On these units its mean is zero for distinct restrictions,
by orthogonality on the kernel at that common modulus.
Indeed the differing restrictions both factor through this
kernel and the map to it is surjective by CRT. Each function
has additive Fourier support on rationals of denominator at
most $R$, since its period divides $d_\psi$. Bessel on their
Fourier coefficient vectors thus bounds the $\psi$ sum by
$$
   \sum_{\beta\in\mathcal B}
    \left|\sum_k a_{b+Hk}(b+Hk)^{iv}e(\beta k)\right|^2 ,
$$
where $\mathcal B$ is the set of all such rationals modulo one.

To integrate, average the coefficients in logarithmic intervals
of width $1/T$. More explicitly Plancherel with the interval
$[0,1/T]$, whose Fourier transform has modulus $\gg1/T$
on $[-T,T]$ for angular frequency, bounds the integral by
$$
   O(T^2)\int_\mathbb R\sum_{\beta\in\mathcal B}
    \left|\sum_{k:\,s\le\ln(b+Hk)\le s+1/T}
                        a_{b+Hk} e(\beta k)\right|^2 ds .
$$
For each $s$ the $k$ interval has length $O(1+A/(HT))$.
Spacing $\ge R^{-2}$ and the geometric sum bound give additive
large sieve constant $O(A/(HT)+R^2\ln(2R))$, by the absolute
row sums on the Gram matrix of the characters restricted to
that interval. Each $k$ participates on a set of measure $1/T$.
Multiplying by $\varphi(H)$ and summing over $b$ gives (6).
This bound is independent of the number of divisors of $\mathfrak m$.

## 5. Type II record and coefficients

For each fixed $u$ choose $b_0\equiv x/u\bmod H$ and now
work in the integer parameter
$$
          n=(p-b_0)/H,\qquad r=(ub_0-x)/H+u n.
$$
Apply §2 in this parameter to the original multiplier. It is
important to remove the levels forced by $u$ here. In Type II
we already impose $(ab,H\mathfrak m)=1$ by support of the
two separate coefficient sequences.

Write $K=N/u$. Replacing the multiplier by $G_1$ costs
$O(K e^{-\Omega(J)})$ per $u$. In fact the total multiplicity
at $p=ab$ is at most $O(\ln X)\tau_2(p)$, where $\tau_2$
is the divisor function. On the full interval of $O(K)$
values of $n$ one has
$$
             \sum_n \tau_2(b_0+Hn)^2\ll K m^{O(1)} .
$$
To see this for $p\le5X$, remove the at most two prime factors
larger than $p^{1/3}$ with multiplicity. Greedily group the
remaining prime multiset into at most five successive products
at most $p^{1/3}$, starting a new product only upon overflow.
Six groups would have total product greater than $p$ since
each pair of consecutive groups then exceeds $p^{1/3}$.
By submultiplicativity,
$$
         \tau_2(p)^2\ll\sum_{d\mid p,\ d\le(5X)^{1/3}}\tau_2(d)^{10}.
$$
Every such $d$ is a unit modulo $H$, so summing on the
progression costs $O(K/d+1)\ll K/d$ each, since $K\gg X^{.53}$.
The Euler product majorizing $\sum_{d\le(5X)^{1/3}}\tau_2(d)^{10}/d$
is bounded by a power of $m$ by Mertens. This proves the
multiplicity bound, and (3) gives the claimed cost by Cauchy.

On the units $p\bmod H\mathfrak m$ expand the function
$$
     \mathbf1_{p\equiv b_0\bmod H}\,
                    G_1((p-b_0)/H)=\sum_{\chi\in\mathcal F}
                                           c_{u,\chi}\chi(p),
          \qquad |c_{u,\chi}|\ll 1/\varphi(H).                 \tag{7}
$$
Indeed each additive term of $G_1$ lifts from modulus $Hd$
for some $d\le R$ dividing $\mathfrak m$. The coefficient
bound follows from (4), averaging absolute values within the
one unit class. This is where the cost of summing the original
additive coefficients disappears.

## 6. The Mellin localization and the sparse real coefficients

Put
$$
  \lambda_u=2\pi lD_u Z/(uQ),\qquad T=X^{.114},\qquad
  \widehat w_u(v)=
   \int w(y)\exp(i\lambda_u y/Z)y^{-iv}\frac{dy}{y}.
$$
Then $|\lambda_u|\ll X^{.1131}$, $|\widehat w_u|\ll\tau$, and
outside $|v-\lambda_u|\le X^{.058}$ the transform satisfies
$$
       |\widehat w_u(v)|\ll_k
           \tau (X^{.0575}/|v-\lambda_u|)^k                   \tag{8}
$$
for each fixed $k$. Indeed with $s=\ln(y/Z)$ remove the
linear phase $\lambda_u s$. On this support $s=O(\tau)$,
the remaining phase $\lambda_u(e^s-1-s)$ has first derivative
$O(X^{.1131}\tau)$ and all higher derivatives $O(X^{.1131})$.
These are $O_i(X^{.0575 i})$ at derivative order $i$, and
the same derivative bound holds for the cutoff because
$X^{.001}/\tau<X^{.0575}$. Integrate by parts. The integral
of (8) on that complement is $O_A(X^{-A})$ for any fixed
$A>0$ on choosing $k$ large enough.

At each fixed $v$ and each dyadic $u\asymp A_0$ the number
of retained $u$ in the localized range is
$$
               O(A_0 X^{-\delta}).                            \tag{9}
$$
For each such $u$ take one allowed prime $q\parallel u$,
write $u=q u'$, and fix $u'\ll A_0 X^{-\delta}$. By (2)
the varying part of $\lambda_u$ at this $u'$ is
$$
          \frac{2\pi l gZ}Q\,
                 \frac{\varphi(gu')}{gu'}\frac1q .
$$
For distinct $q\le X^\eta$ the separation is at least
$X^{.059-2\eta-o(1)}>2X^{.058}$. Thus at most one such
$q$ can occur for each $u'$. This proves (9).

Dyadically split $u,a,b$ into scales $A_0,A_1,A_2$ with
$A_0 A_1 A_2\asymp Z$. As in
[Large Factor §4](paired-intact-large-factor.md), separate
the interval $ab>X^{.73}/g$ and the reciprocal logarithm in
$ab$ into products of weights on $a,b$ at cost $m^{O(1)}$
in absolute coefficient. For example use partial summation
for the reciprocal logarithm and smooth each remaining sharp
product interval in the log coordinate at width $X^{-10}$
after moving the endpoints to half-integers. The Fourier
integral has $O(\ln X)$ absolute mass and is exact on the
tested integers. Keep $w(uab)$ in the Mellin inversion.

For each separated term write $P_i(\chi,v)$ for the two
Dirichlet polynomials at $A_i$, as in Large Factor (6),
$$
 P_i(\chi,v)=\sum_{n\asymp A_i} b_i(n)\chi(n)n^{iv},
$$
where the coefficients are $O(m^{O(1)})$ and supported on
units modulo $H\mathfrak m$. Applying (7) at $p=ab$ and
Mellin inversion at $y=uab$ gives the Type II sum, up to
a factor $1/(2\pi)$, as
$$
 \int_{\mathbb R}\sum_{\chi\in\mathcal F}
   P_1(\chi,v)P_2(\chi,v)
   \sum_{u\asymp A_0}^{\rm retained}
    c_{u,\chi}\,u^{iv}
      e(l(\varphi(gu)-\chi_0(g))/Q)\,\widehat w_u(v)\,dv,       \tag{10}
$$
where $\chi_0(g)$ in the additive constant denotes Slot Rank's
coprimality indicator, independent of the character index.
The tails in (8) cost a negligible amount even trivially,
since $|\mathcal F|\le\sum_{d\le R}\varphi(Hd)\ll HR^2$.
The surviving frequencies satisfy $|v|\le T$. By (7)–(9)
the inner sum in (10) is bounded by
$O(A_0 X^{-\delta}\tau/\varphi(H))$ uniformly.
For $i=1,2$,
$$
           HT R^2\ln(2R)\ll X^{.2585}/g=o(A_i),
$$
since $A_i\gg X^{.261}/g$. Consequently (6) bounds the
integrated squared norms of the two polynomials by
$A_i^2 X^{o(1)}$. Cauchy in (10) gives
$$
               \ll \frac{A_0 A_1 A_2\tau}{\varphi(H)}
                              X^{-\delta+o(1)}
                    \ll N X^{-\delta+o(1)}.
$$
Summing over boxes and separated terms preserves this bound.
The record errors of §5 are $o(N)$ after summation. Together
with Type I, this leaves only the initial loss for missing
the tiny prime. Sending $\delta$ to zero after the scale limit
proves (1), with one fixed positive record constant $c$.

## 7. Extension through the remaining upper slots

The normalized sum in (1) tends to zero uniformly along all
sequences satisfying
$$
 .941m\le j\le m,\qquad
 1\le |l|\le X^{.0001},\qquad
 \Delta=\log_2(X|l|/2^j),\qquad
                   \Delta/(J+\ln m)\longrightarrow\infty.    \tag{11}
$$
This includes $j\le(1-\epsilon)m$ for every fixed $\epsilon>0$
with the same record constant as above, and even
$m-j\gg\sqrt m$ with ratio tending to infinity. The record width
can also be any $J\le c\sqrt m$ with $J/\ln m\to\infty$.
In particular at shorter distances one can take smaller records
with $\ln m=o(J)$ and $J=o(\Delta)$.

For the proof keep all parameters except the tiny-prime selection
of §1. Fix $0<\delta<\eta=.0002$ and let $Y=2^\Delta$.
Keep $u$ with primes in both bands
$$
       [Y^{\delta^2},Y^\delta),\qquad [Y^\delta,Y^\eta],
$$
excluding squares of any prime in the bands. All their primes
exceed $2^J$ and the prime factors of $d_0$ at large scales.
The two-moment argument of §1 costs
$O(1/\ln(1/\delta)+1/\ln(\eta/\delta))+o(1)$ on the genuine
rows. Here $Y\le X^{.0591+o(1)}$, giving ample rounding room.
Every fixed positive power saving in $Y$ absorbs any polynomial
in $m$ by (11).

Write $u=u_0u_1$, where $u_0$ is the full $2^J$-smooth part
of $u$, so $(u_1,H\mathfrak m)=1$. In both Vaughan branches
work with **one record per $u_0$**, in the parameter
$$
 y=u_1 p,\quad b_0\equiv x/u_0\pmod H,\qquad
 n=(y-b_0)/H,\qquad r=(u_0 b_0-x)/H+u_0 n .
$$
Here $b_0$ is a chosen unit representative. The multiplicity
error for expanding a record on this parameter is
$O((N/u_0)e^{-\Omega(J)})$ for fixed $u_0$. Indeed the interval
of $n$ has length $O(N/u_0)$, $N/u_0\gg X^{.53}$, and the
absolute multiplicity at $y$ is bounded by
$O(m^{O(1)})\tau_3(y)$ since the convolution has the three
coordinates $u_1,a,b$ or $u_1,d,s$. The coefficients on the
initial product $d$ already combine its factorizations.
Use $\tau_3(y)\le\tau_2(y)^2$ and the same moment calculation
as in §5, now with exponent $20$ in place of $10$ on short
divisors. Equation (3) and Cauchy suffice. One sums these costs
over $u_0$ with at most a further logarithm.

### An oscillatory cofactor bound

In both branches one may discard the additive constant
$l(\varphi(gu)-\chi_0(g))/Q$ at total cost $O(NX^{-.5})$ since
$gu\ll X^{.415}$ and $Q\ge X^{.941}$, charging it before
record approximation using the polynomial mean multiplicity
bound. For any $y_*\asymp X/g$ and interval of allowed
$u_1\asymp A$, and any completely multiplicative
weight $\omega$ of modulus at most one, we have
$$
  \left|\sum_{u_1}^{\rm retained}
     \omega(u_1)e\left(\frac{lD_{u_0u_1} y_*}{u_0u_1 Q}\right)
       \right|\ll_{\delta} A\,Y^{-c_\delta}m^{O(1)}            \tag{12}
$$
for some fixed $c_\delta>0$. The conditions include
$(u_1,H\mathfrak m)=1$, $u_0u_1\le 5X^{.27}$ and the two
band tests. The interval may enforce any desired further
range on $u_0u_1$.

To prove this remove the least hit in each band, giving
$u_1=u' q r'$ with $q$ and $r'$ in the respective bands.
For fixed $u'$ the allowed removed primes are below the
first remaining hit in their band, or the entire band if
there is none. This enforces simplicity and coprimality
to $u'$ automatically. The remaining conditions on $u'$
are fixed, with just an interval on $qr'$ linking the two
variables. The changing phase is
$$
 e\big(\gamma(1-1/q)(1-1/r')\big),\qquad
 \gamma=-\frac{l g y_*}Q\,
           \frac{\varphi(g u_0u')}{g u_0u'},\qquad
             Y^{1-o(1)}\le |\gamma|\ll Y .
$$
The last estimate uses Mertens and $\ln m=o(\Delta)$.

Restrict to dyads $q\asymp A_1$, $r'\asymp A_2$. Cauchy in
$q$ removes its weight. On expanding, distinct $r',r''$ leave
a sum over primes $q$ in an interval, with phase $e(W/q)$
up to rotation and
$$
    |W|/A_1=|\gamma|\,|1/r'-1/r''|/A_1
                     \gg Y^{1-3\eta-o(1)}.
$$
This lies between $A_1^{1/2}$ and $A_1^{3/\delta^2}$.
Thus [the reciprocal prime estimate](carry-density.md#2-an-exponential-sum-over-primes)
gives $O_\delta(A_1^{1-\sigma})$ for some $\sigma>0$.
The diagonal costs $O(A_1 A_2)$ before the outside Cauchy
factor $O(A_1)$. Consequently the double sum is
$O_\delta(A_1 A_2(A_2^{-1/2}+A_1^{-\sigma/2}))$.
There are $O(A/(A_1A_2))$ possible $u'$ and at most polynomially
many dyads in $m$. This proves (12). It also allows bounded
variation weights on the $u_1$ interval by partial summation.

### Type II in the upper range

Apply §2 on $n$ directly to the multiplier and use (7) with
$u_0$ in place of $u$ and the new $b_0$. The coefficient
$c_{u_0,\chi}$ is independent of $u_1$, and the character
at $y$ splits as $\chi(u_1)\chi(a)\chi(b)$ on the units.
Use the same two long polynomials as in (10), still imposing
$(ab,H\mathfrak m)=1$. If $u_1\asymp A$ and the long scales
are $A_1,A_2$, then $u_0 A A_1 A_2\asymp Z$. In place of
the inner sum of (10) we have
$$
      c_{u_0,\chi}\sum_{u_1}^{\rm retained}
             \chi(u_1)(u_0u_1)^{iv}\widehat w_{u_0u_1}(v).
$$
This has absolute value
$O_\delta(\tau A Y^{-c_\delta} m^{O(1)}/\varphi(H))$
by the defining Mellin integral and (12) applied **inside**
that integral. In (12) take $y_*$ to be the
integration variable of the transform. The only dependence on $v$ outside
the integral is completely multiplicative in $u_1$.
For $|v|>X^{.114}$, use (8) or direct integration by parts
since $|\lambda_u|\ll Y\le X^{.0591+o(1)}$.
By (6) the resulting bound per $u_0$ and box is
$$
              \ll_\delta (N/u_0) Y^{-c_\delta}m^{O(1)}.
$$
Here all factors denoted $X^{o(1)}$ in the final mean square
and summation in §6 are actually polynomial in $m$ by (6),
the logarithmic coefficient bound and $H/\varphi(H)\ll m$.
The total is $o(N)$ for fixed $\delta$.

### Type I in the upper range

Impose $(d, H\mathfrak m)=1$. On $n$ append the one affine
form $y=b_0+Hn$ to the record, so $\mathbf1_{(y,\mathfrak m)=1}$
is part of the exact bounded multiplier. This enforces
$(s,\mathfrak m)=1$ and handles all unit conditions required
for the new record. In particular $s$ can range freely in
its progression after expanding this multiplier. The expansion
uses the same (3) as above.

At fixed $u,d$, write $s=s_0+Hk$, so $n=n_0+u_1dk$.
Every nonconstant additive term of the approximation has
a nonintegral frequency of denominator at most $R$ in
$k$, since $(u_1d,\mathfrak m)=1$. The constant coefficient
$C_{u_0}$ depends only on $u_0$ and is $O(1)$ by the independent
residue version of (3). Replace the sum over $s$ by this
constant times $H^{-1}$ times the integral in $s$. The error
including all nonconstant terms is
$$
  O\left(m^{O(1)}R^2(1+Y\tau)\right)
       \ll m^{O(1)}R^2 X^{.0035}
$$
per $u,d$. Indeed geometric summation costs $R$ per additive
term and the weight has total variation bounded by
$O(m^{O(1)}(1+Y\tau))$. This follows directly for $w(uds)$
by the two boundary strips, and for the phase by its variation
$O(Y\tau)$ across the product support. The interval cutoff,
$1/\ln(ds)$ and the possible $\ln s$ cost at most logarithmic
factors. Ordinary integral replacement for the constant term
has the same bound. Since $u\ll X^{.27}$ and $d\le X^{.522}$,
these errors sum to $o(N)$.

In the integral put $y_*=uds$. The common measure is
$w(y_*)dy_*/H$ of mass $O(N)$, and the remaining factors are
$$
  \frac{C_{u_0}}{u_0u_1 d}
       e\left(\frac{lD_{u_0u_1} y_*}{u_0u_1 Q}\right)
$$
times the initial coefficient in $d$, the condition
$y_* /(u_0u_1)>X^{.73}/g$, the reciprocal logarithm of
$y_* /(u_0u_1)$ and possibly $\ln(y_* /(u_0u_1d))$.
The free variable is automatically positive and large since
$d\le X^{.522}/g^2$ and $ds>X^{.73}/g$.
At fixed $u_0,d,y_*$ apply (12) in dyads with partial
summation for the displayed $1/u_1$ and logarithms.
The resulting $Y^{-c_\delta}$ saving absorbs the logarithmic
sums over $u_0,d$ and all other polynomial factors of $m$.
This proves the upper-range Type I bound. Finally send
$\delta$ to zero to obtain (1) under (11).

## 8. The lower giant cutoff of Slot Rank

The conclusions of §§1,7 continue to hold on replacing the
giant condition by
$$
                    P^+(W)> X^{.73}/g^3 .                     \tag{13}
$$
One can likewise use $X^{.735}/g^3$ as in Slot Rank itself.
Here is the check for (13), also allowing a stricter imposed
interval on the largest prime.

* The threshold is $\ge X^{.297-o(1)}$, by
  $g\le X^{.1/\ln2+o(1)}$. Remove squares of primes above it
  at cost $O(X^{-.296}+\sqrt X/N)$ by divisibility counting.
  At $W=up$ impose $p>P^+(u)$ to make the representation
  unique and $(p,gu)=1$. All tiny-prime selections are still
  made in $u$. The prime powers after replacing the prime
  indicator cost at most
  $X^{.635+o(1)}g^{1/2}\ll X^{.708}$ before division by $N$.
  This uses $u\le5X^{.27}g^2\le X^{.559}$.
* In (5) the lower bound for $|\alpha|K$ is unchanged, and
  now $|\alpha|\le X^{-.18}$, which suffices in the geometric
  calculation. Still $U^2/K\ll X^{-.008}$. The number of
  $(u,d)$ in upper-range Type I remains $O(X^{.792})$.
  The phase constant in §7 now costs $O(NX^{-.23})$ since
  $gu\ll X^{.27}g^3\ll X^{.704}$.
* For the divisor moments of §§5,7 we now have
  $K,N/u_0\gg X^{.241}$ in place of $X^{.53}$. In the
  argument of §5 first remove at most four prime factors
  larger than $p^{1/5}$, then form at most nine groups of
  product at most $p^{1/5}$ by the same greedy procedure.
  This uses divisors $d\le(5X)^{1/5}$, with exponents $18$
  and $36$ on $\tau_2(d)$ respectively. Thus the required
  rounding and logarithmic moment bounds continue to hold.
* In Type I the new lower bound $p>P^+(u)$ just cuts the free
  variable to an interval at fixed $u,d$. In the integral of
  §7 and in Type II use
  $L(u)=\max(X^{.73}/g^3,P^+(u))$. This is **independent of
  both removed primes** at fixed $u_0,u'$ in (12), since
  those primes are below the threshold. Thus the integral
  condition $y_* /(u_0 u_1)>L(u)$ is still just an interval
  in their product. In Type II separate $ab>L(u)$ by Fourier
  inversion in $\ln(ab)-\ln(\lfloor L(u)\rfloor+1/2)$
  as in §6, at logarithmic absolute cost. Its extra unit
  weight on $u$ does not affect (9), and is constant in the
  two removed primes for (12). One may truncate this log
  difference to a fixed multiple of $\ln X$ before smoothing,
  since all tested powers lie in $[1,5X]$ up to constant
  factors. The hybrid large sieve and long factor scales
  are unchanged.
