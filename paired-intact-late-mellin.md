# A late slot with a bound for the remaining smooth inputs

We study the **entire actual proper-divisor sum** at one address
on every row progression of the original odd pairing. The proof
uses a prime in a middle range with a reciprocal phase, and a
weighted sieve on the remaining factor. For instance at depths
from $.887m$ through $.94m$ the bound for the modulus at frequency
one is $6.26\cdot10^{-7}+o(1)$, even with an arbitrary extra real
row frequency.

Closer to the endpoint we obtain $o(1)$ without an exceptional
set under the conditions of §1. The estimates for one address
leave open the intact comparison with all the other addresses.

## 1. Statements

Use [Twisted Slots §1](paired-intact-twisted-slots.md#1-statement).
Let $X$ be a large integer, $m=\lfloor\log_2 X\rfloor+1$,
$N=\lfloor X^{.8}\rfloor$, $P=m/10$, $\Pi=\prod_{p\le P}p$
over primes, and $d_0=4p_*\Pi$ with $m^3\le p_*\le 2m^3$
prime, or $d_0=4\Pi$. Take $r$ uniform on any $N$ consecutive
integers such that $X\le z=z_*+d_0r\le5X$. Write
$$
 \begin{gathered}
  g=(z_*,d_0),\quad H=d_0/g,\quad W=z/g=x+Hr,\quad x=z_*/g,\\
  \kappa=.1/\ln2,\qquad h_0=.2-\kappa,\qquad
       \tau=d_0N/X=X^{-h_0+o(1)} .
 \end{gathered}
$$
Here $h_0$ denotes a real exponent. We have $gH=X^{\kappa+o(1)}$
and $(W,H)=1$. Write $e(s)=\exp(2\pi i s)$,
$F(a)=\varphi(a)/a$ and $F_P(a)=\prod_{p\mid a,\ p\le P}(1-1/p)$.
By [Disjoint (2)](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$$
 V(z)=\sum_{\substack{1<b<z,\ b\mid z\\(z/b,\Pi)=1}}\varphi(b)
     = z(F_P(g)-F(z))-\mathbf1_{(g,\Pi)=1}.
$$

Fix a positive integer depth $j\le m$, a nonzero integer $l$,
and put
$$
 \begin{gathered}
   Q=2^j,\quad Y=X|l|/Q,\quad d=\log_X Y,\quad
       0<d\le .136,\quad \beta=d/2,\quad t_1=\max(h_0,\beta),\\
   n=\prod_{p^\nu\parallel W,\ p\le X^\beta}p^\nu,\qquad
   C_1=gX^{.999-2(\kappa+t_1)-2d},\qquad
   \mathcal E=\{n\le C_1\}.
 \end{gathered}                                                \tag{1}
$$
Let $I$ be any interval of the rows. All estimates are uniform
over the indicated choices, with normalization by $N$ throughout.

**Full record.** Take $\ln m=o(J)$, $J\le c\sqrt m$ with a
sufficiently small absolute $c>0$, and $J=o(\ln Y)$. Give the
[Slot Rank record](paired-intact-slot-rank.md#1-a-slot-and-the-complementary-list)
$\mathcal R$ consisting of $r\bmod 2^{J+1}$ and the valuations of
at most $100J$ prescribed integer affine forms of $r$ at every
prime $p\le2^J$, capped at $1+\lfloor\log_p2^J\rfloor$.
For every $|G|\le1$ on this record,
$$
   \boxed{\displaystyle
   \mathbb E_r\mathbf1_I\mathbf1_{\mathcal E}
              G(\mathcal R)e(lV(z)/Q)=o(1).}                   \tag{2}
$$
For $d=o(1)$ the indicator $\mathbf1_{\mathcal E}$ can be omitted.
In particular at frequency one this covers
$\ln m=o(J)$, $J=o(m-j)$, $m-j=o(m)$.

**Real frequencies.** Fix $d_*>0$ and suppose $d\ge d_*$.
For every $\eta>0$ there exist $\sigma>0$ depending on
$d_*,\eta$ and a set $\mathcal S\subset\mathcal E$ with
$\Pr(\mathcal E\setminus\mathcal S)\le\eta$ at large scales,
such that
$$
 \boxed{\displaystyle
   \sup_{\alpha\in\mathbb R,\ 1\le |k|\le X^\sigma}
    \left|\mathbb E_r\mathbf1_I\mathbf1_{\mathcal S}
       e(klV(z)/Q+\alpha r)\right|\ll X^{-\sigma}.}           \tag{3}
$$
Here $k$ is integral. Membership depends on $W,g,X,d$ and
the fixed parameters only. It is independent of $k,\alpha,I$
and the origin of the row interval. In particular one can start
with $l=1$ and use the same set at all these harmonics.
The result holds with $\varphi(z)$ in place of $V(z)$ since
the other terms in the identity for $V$ are affine in $r$.

As in [Twisted Slots §8](paired-intact-twisted-slots.md#8-records-and-consequences-for-the-paired-comparison),
(2) at $d\ge d_*$ holds also with $G$ replaced by a function
$B_{\mathcal R}(r)$ of modulus at most one on the whole row
interval at each record value, with
$$
        B_R(r)=\sum_\nu c_{R,\nu} e(\alpha_{R,\nu} r),\qquad
                    \sum_\nu |c_{R,\nu}|\le X^{o(1)},
$$
provided $J=o(\sqrt m)$. Indeed approximate this bounded table
as in Slot Rank §6 before expanding in the real frequencies.
The error majorant is independent of the additional argument $r$,
and each progression indicator has additive Fourier coefficient
sum one. Thus (3) absorbs the subpower cost, after which one
sends $\eta$ to zero. On $\mathcal S$ a sufficiently small
fixed $J/\sqrt m$ and fixed power in the coefficient bound are
also allowed for the $o(1)$ conclusion, depending on $d_*,\eta$.
The power saving in (3) is before approximating the record.


Without the indicator in (2), the modulus is at most
$\Pr(\mathcal E^c)+o(1)$, also for the extensions with
$J=o(\sqrt m)$ above. The same bound applies in (3) at
$k=1$ by taking $\eta$ arbitrarily small. Here are some
upper bounds for $\limsup\Pr(\mathcal E^c)$ from
[Late Tail §1](paired-intact-late-tail.md#1-statement).

| upper limit for $d$ | bound |
|---:|---:|
| .136 | $3.30\cdot10^{-4}$ |
| .130 | $8.65\cdot10^{-5}$ |
| .120 | $5.93\cdot10^{-6}$ |
| .1131 | $6.26\cdot10^{-7}$ |
| .100 | $5.77\cdot10^{-9}$ |
| .0601 | $1.98\cdot10^{-22}$ |

## 2. Two estimates for marked primes

### One prime with a character

Fix small $\epsilon>0$, write $\theta=\epsilon/10$, and
suppose $X^\theta\le C\le X^{.14}$. For every character
$\chi$ modulo $D\le X$ with each prime power in $D$ at
most $X^{\theta/10000}$, every subinterval of $[C,2C]$
and all real $v,\Lambda$ with
$$
           |v|\le X^{.15},\qquad
              X^{\epsilon/2}\le|\Lambda|/C\le X^{.14},
$$
we have, with a fixed $\xi>0$ depending on $\epsilon$,
$$
             \sum_{p\ \mathrm{prime}}\chi(p)p^{iv}e(\Lambda/p)
                         \ll_\epsilon C X^{-\xi}               \tag{4}
$$
on that interval. The modulus may be larger than the variable.

First consider an integer sum of $\chi(n)e(f(n))$ on any
subinterval of $[V,2V]$, $X^{\theta/8}\le V\le X$, where
$$
 f(y)=t\ln y+A/y,\qquad X^{\epsilon/3}\le
                      M=\max(|t|,|A|/V)\le X^{.16}.
$$
We show it is $\ll_\epsilon V X^{-\xi'}$ for some $\xi'>0$.
Put $\delta_0=\theta/1000$. Pack the prime powers of $D$ into
coprime factors $D_i\le X^{\delta_0}$ greedily. All but the last
can be taken at least $X^{.9\delta_0}$. Pad by ones to
$r_0=\lceil3/\delta_0\rceil$ factors. Factor $\chi$ accordingly,
extending each character by the value one at nonunits, and
restore the unit condition by inclusion-exclusion on divisors
$e_0\mid\mathrm{rad}(D)$. The terms $e_0>X^{\theta/100}$
cost $O(VX^{-\theta/100+o(1)})$ by the divisor bound.
For the others put $n=e_0 y$, $V'=V/e_0\ge X^{\theta/10}$
and $A'=A/e_0$. The periods still divide $D_i$ and the new
phase, up to a constant, has the same form and the same $M$.

Its $b$th derivative equals
$(-1)^{b-1}(b-1)!y^{-b}(t-bA'/y)$. One of $b=r_0+2,r_0+3$
has $|t-bA'/y|\gg_{r_0} M$ at each $y$. By cutting at the
signed thresholds for both linear expressions in $1/y$,
split into $O_{r_0}(1)$ pieces where one fixed such derivative
has constant sign and size $\asymp_{r_0}M/(V')^b$.
Apply van der Corput differencing $r_0$ times, with positive
shifts $h_iD_i\le L$,
$$
                       L=V'(X^{\delta_0}/M)^{1/r_0}.
$$
There are at least $X^{2\delta_0}$ choices per step and
$L\le V'$. At step $i$ the periodic weight with period $D_i$,
including its earlier translates, cancels by modulus one.
With sums normalized by $V'$ the square of each absolute sum
is bounded by a constant times the reciprocal number of shifts
plus the mean absolute normalized difference sum, by Cauchy on
shifted averages with zero extension. Thus one may discard a
power-saving fraction of shifts, here $h_iD_i<L X^{-\delta_0/(4r_0)}$.

The remaining shifts satisfy
$$
  X^{3\delta_0/4}\le M\prod_i(h_iD_i/V')\le X^{\delta_0}.
$$
For $b=r_0+3$ difference once more by ordinary shifts
up to $V'/2$, discarding those below $V'X^{-\delta_0/4}$.
Now the second derivative of the final phase is comparable
throughout the surviving interval to $M$ times the product
of all the relative shifts divided by $(V')^2$. Indeed it
is the integral of the original $b$th derivative over the
shift box, all arguments lying in the original piece.
The second derivative test gives a normalized bound
$O_{r_0}(X^{\delta_0/2}/V'+X^{-\delta_0/4})$.
Repeated Cauchy and the $X^{o(1)}$ divisor bound prove
the integer estimate.

Use [Vaughan's identity](paired-intact-giant-late.md#1-statement-and-reduction)
at $U=C^{1/5}$. In the first two terms fix the initial product
$d'\le U^2$. Apply the integer estimate with
$t=v/(2\pi)$, $A=\Lambda/d'$ and $V=C/d'$, removing any
logarithm by partial summation. The resulting power saving
survives the harmonic sum. The short term misses the interval.
In the last term split both variables into dyads
$x'\asymp R',y'\asymp S'$ with $R'S'\asymp C$ and
$R',S'\gg U$. Coefficients after separating the multiplicative
twists are $O(\ln X)$. Cauchy in $x'$ removes its weight,
and opening the square over all integers in that dyad leaves
the phase $\Lambda(1/y'-1/y'')/x'$ on an interval.
Pairs $|y'-y''|<S' X^{-\theta/20}$ cost a power-saving
fraction. Otherwise the reciprocal parameter divided by $R'$
has magnitude in $[X^{\epsilon/3},X^{.16}]$, so the integer
estimate with trivial modulus applies. Removing prime powers
and partial summation give (4).

### Two small primes

For (2) take $k=1$. In (3) work initially with
$$
          1\le |k|\le X^{\min(.00001,\epsilon/4,d_*/4)}.
$$
Put $\eta_0=.0002$ and fix $0<\delta<\eta_0$. Call $u$
marked if it has a prime in each band
$$
          [Y^{\delta^2},Y^\delta),\qquad [Y^\delta,Y^{\eta_0}]
$$
and no square of a band prime divides it. The bands exceed all
prime factors of $d_0$, and in (2) exceed $2^J$. For genuine
rows the probability that $W$ is unmarked is
$$
 O(1/\ln(1/\delta)+1/\ln(\eta_0/\delta))+o(1)
$$
as in [Giant Late §7](paired-intact-giant-late.md#7-extension-through-the-remaining-upper-slots).
Indeed the two moments of each count have rounding error
$O(Y^{2\eta_0}/N)$, the mean tends to the corresponding logarithm,
the variance is at most the mean plus $o(1)$, and squares
cost $o(1)$.

Let $(u,H)=1$ and $u\le C_1$, with all prime factors below
a prescribed cutoff containing both bands. For (2) write
$u=u_0u_1$, $u_0$ its full $2^J$-smooth part, and in (3)
take $u_0=1$. For fixed $u_0$ sum over marked $u$ with $u_1$
in any interval of $[A,2A]$. For any completely multiplicative
$|\omega|\le1$ and any $y_*\asymp X/g$,
$$
 \left|\sum_{u_1}\omega(u_1)
         e\left(\frac{kl g y_*}{Q}(F_P(g)-F(gu))\right)\right|
                 \ll_\delta A Y^{-c_\delta}m^{O(1)}           \tag{5}
$$
for some $c_\delta>0$.

As in Giant Late (12), remove the least hit in each band,
writing $u_1=u' q r'$ with $q,r'$ in the respective bands.
At fixed $u'$ they lie below any remaining hit in their band.
All conditions on them separate except an interval on $qr'$.
In fact arbitrary bounded separate weights on these two primes
are allowed. The variable phase is
$\gamma(1-1/q)(1-1/r')$, with
$$
    \gamma=-(kl g y_*/Q)F(gu_0u'),\qquad
             Y^{1-o(1)}\le|\gamma|\ll Y^{5/4},
$$
by Mertens and $\ln m=o(\ln Y)$. Split $q,r'$ into dyads
of scales $A_1,A_2$. Cauchy in $q$ removes its weight.
On opening the square, distinct $r',r''$ give a reciprocal
phase on a prime interval with parameter of absolute size
$|\gamma|\cdot|1/r'-1/r''|$. Dividing this by $A_1$ gives
a value between $Y^{1-3\eta_0-o(1)}$ and $Y^2$, hence
between $A_1^{1/2}$ and $A_1^{3/\delta^2}$. The
[reciprocal prime bound](carry-density.md#2-an-exponential-sum-over-primes)
saves a fixed power of $A_1$. The diagonal saves a factor
$A_2$ before taking the square root. Summing over
$O(A/(A_1A_2))$ possible $u'$ and the dyads gives (5).

## 3. The selection and a weighted sieve

For (2) it suffices to argue on subsequences on which $d\to0$
or $d\ge d_*>0$. In the second case and in (3) take
$0<\epsilon<\min(.00001,d_*/100)$, and put
$$
        Z_0=X^{d+\epsilon},\qquad
             \mathcal B=(X^{\beta+\epsilon},X^{d-\epsilon}]
                          \ \text{on primes}.
$$
Inside $\mathcal E$ discard hits of $W$ in the two strips
$(X^\beta,X^{\beta+\epsilon}]$ and $(X^{d-\epsilon},Z_0]$.
This costs $O_{d_*}(\epsilon)+o(1)$ by single-prime counts
and Mertens. Use two cases.

* If no prime in $\mathcal B$ divides $W$, require the two
  marks of §2 on $u=n$, the full part of $W$ through $Z_0$.
  In this case it is supported through $X^\beta$.
* If there is at least one hit in $\mathcal B$, exclude
  squares of primes above $X^\beta$. This costs a power saving,
  by $\sum_{q>X^\beta}1/q^2$ and $O(\sqrt X/N)$ rounding.

These tests define $\mathcal S$ for (3). Choose
$\epsilon,\delta$ small enough for the stated loss.
For (2) with $d\to0$ instead put $Z_0=Ym^{10}$. Use only
the first case, requiring the two marks and $u\le C_1$
for the full part $u$ through $Z_0$, allowing all primes
up to that cutoff. This changes $\mathcal E$ or the
unrestricted test by at most the mark loss plus $o(1)$.
Indeed $\mathbb E\ln u=O(\ln Z_0)+o(1)=o(\ln X)$ by summing
prime powers, with rounding $O(Z_0\ln^2 X/N)$, and
$X^{.302}\le C_1\le X^{.744}$ throughout (1).

### Phase on a short interval

Write $t=\max(h_0,d)$. Use $t'=t$ in the first case, and
$t'=t_1$ in the second. Partition in $\ln z$ by nonnegative
smooth translates of a fixed partition of unity rescaled to
width $w=X^{-t'-.0001}$, keeping bumps supported inside the
chosen row interval. There are $O(\tau/w)$ bumps and the
boundary loss is $O(w/\tau+1/N)$. Denote one bump by $B(z)$,
centered at $z_0$. Its $i$th log derivative is $O_i(w^{-i})$.

In the first case write $W=uR'$ with $u$ as above and
$P^-(R')>Z_0$, where $P^-(1)=\infty$. Up to the constant
from $\mathbf1_{(g,\Pi)=1}$ the phase $klV(z)/Q$ is
$$
       \lambda z + O(|k|Ym/Z_0),\qquad
                \lambda=kl(F_P(g)-F(gu))/Q .
$$
In the second case sum over $p\in\mathcal B$ with
$W=npR'$, $n$ supported through $X^\beta$ and
$n\le C_1$, with all prime factors of $R'$ through $Z_0$
in $\mathcal B$. Give each representation weight
$\int_0^1 s^{\omega_{\mathcal B}(R')}\,ds$, counting distinct
prime divisors in $\mathcal B$ by $\omega_{\mathcal B}$.
This totals one per retained input. Set
$$
       \lambda=kl(F_P(g)-F(gn))/Q,\qquad
                           \Lambda=kl z_0 F(gn)/Q .
$$
Again up to the constant the phase is
$$
     \lambda z +\Lambda/p+
                 \Lambda\sum_{q\mid R',\ q\in\mathcal B}1/q
                                + O_{d_*}(X^{-\epsilon/2}).     \tag{6}
$$
There are $O_{d_*}(1)$ hits, so the cross terms cost
$O_{d_*}(|k|Y X^{-2(\beta+\epsilon)})$. Freezing the corrections
costs $O_{d_*}(|k|w X^{d-\beta-\epsilon})$, and primes above
$Z_0$ cost $O(|k|Ym/Z_0)$. We may now allow squares above
$X^\beta$ using the displayed phase and weights even on
those rows, as the multiplicity is still $O_{d_*}(1)$.
All these errors have been charged on the true rows
before any sieve expansion.

### Stopping the product expansion

Write $W=c_0R'$ where $c_0=u$ or $np$. Require $(c_0,H)=1$.
For (2) put
$$
       D_0=2^J,\qquad
       \mathfrak m=\prod_{q\le D_0}q^{1+\lfloor\log_q D_0\rfloor}
                 \quad(q\ \mathrm{prime}),
$$
and for (3) put $D_0=\mathfrak m=1$. In all cases start with
$(R',H\mathfrak m)=1$, automatic on the genuine support.
In the first case take $f(q)=0$ everywhere. In the second
case, at fixed bump, $n,s$, put $f(q)=s e(\Lambda/q)$ on
$\mathcal B$ and zero elsewhere. The sieve, multiplicity
and reciprocal phase on $R'$ together contribute exactly
$$
                         \prod_{q\mid R',\ D_0<q\le Z_0} f(q)
$$
before integrating over $s$ where applicable. This product
does not depend on the chosen $p$ at fixed $R'$.

Expand each factor as $1+(f(q)-1)$ in decreasing prime order,
stopping the first time the product $a$ of selected primes reaches
$$
                         U=X^{\kappa+t'+.0004}/g .
$$
Thus $R'=ab$, $a$ squarefree on $(D_0,Z_0]$,
$(ab,H\mathfrak m)=1$, and the coefficient of $a$ is
$\prod_{q\mid a}(f(q)-1)$. Its modulus is $O_{d_*}(1)$
since only primes in $\mathcal B$ can cost more than one.
For $d\to0$ all such bounds are absolute.


* **Type I** has $a<U$, with $b$ free apart from units.
* **Type II** has $a\ge U$, $a/P^-(a)<U$, and the remaining
  weight is exactly $\prod_{q\mid b,\ D_0<q<P^-(a)} f(q)$,
  also for repeated factors.

On Type II this last weight separates into functions of $a,b$
at total absolute cost $O(m^2)$. Indeed as a function of the
integer threshold $P^-(a)$ it has $O(m)$ jumps at fixed $b$
and modulus at most one. Expand on a cycle of length
$\lceil10X\rceil$ in that threshold. In least absolute
residues the coefficient at $k'$ is $O(m/(1+|k'|))$
by summation by parts.

Here are the length bounds for both cases. Since
$2(t-t_1)\le d$, we have
$C_1\le gX^{.999-2(\kappa+t)-d}$.
Use this for $c_0=u$ and $c_0\le C_1 X^d$ for $c_0=np$.
Consequently
$$
 \begin{array}{ll}
   \mathrm{I}: &m_1=c_0a\le X^{.8-d-.0006},\\
   \mathrm{II}: &a\ge U,\qquad b\ge X/(g c_0 U Z_0)
                \ge X^{\kappa+t'+.0006-.00001+o(1)}/g .
 \end{array}                                                    \tag{7}
$$

## 4. Applying the record once

This section concerns (2) only. Split $c_0=n_0c_1$ with
$(n_0,c_1)=(u_0,u_1)$ as an ordered pair in the first case,
and $(n_0,c_1)=(n,p)$ in the second. In particular
$(c_1,H\mathfrak m)=1$. For each fixed $n_0$ choose
$b_0\equiv x/n_0\bmod H$ and write
$$
          y=c_1ab=b_0+Hh,\qquad
              r=(n_0b_0-x)/H+n_0 h .
$$
Use [Giant Late §2](paired-intact-giant-late.md#2-record-estimates-used-below)
on $h$, with $R=X^{.00005}$. For Type I impose
$(a,H\mathfrak m)=1$ and append the form $y=b_0+Hh$
to include $(y,\mathfrak m)=1$ in the bounded multiplier.
Then $b$ may range freely in its required class modulo $H$
after approximation. For Type II retain the unit conditions
on $a,b$ directly. In either case the approximant $G_1(h)$
depends only on $n_0$ and the original data. Its additive
frequencies have denominators dividing $\mathfrak m$ and at
most $R$, with coefficient sum at most $R$. Its constant
coefficient $C_{n_0}$ is $O(1)$ by the independent residue
second moment of the approximation error.

Charge the error once before separating the threshold, using
the bounded sum of bumps. At fixed $n_0$, $h$ ranges in
an interval of nominal length $N/n_0\gg X^{.056}$. The
multiplicity at $y$ is at most the ternary divisor function
$\tau_3(y)\le\tau_2(y)^2$ apart from constant factors.

For its square remove at most $19$ prime factors above
$y^{1/20}$, then form at most $39$ greedy groups of size at
most $y^{1/20}$ since consecutive groups have product larger
than this threshold. Submultiplicativity gives
$$
      \tau_2(y)^4\ll
           \sum_{b'\mid y,\ b'\le(5X)^{1/20}}\tau_2(b')^{156}.
$$
Each $b'$ is coprime to $H$, with count $O(N/(n_0 b'))$.
The Euler product majorizing the sum with weight $1/b'$ is
polynomial in $m$. By Cauchy and Giant Late (3), since
$R=o((N/n_0)X^{-.05})$ and $\ln m=o(J)$, the error is
$O((N/n_0)e^{-\Omega(J)})$. The sum over $n_0$ costs a logarithm.

We use the following two conclusions of
[Giant Late §§4–5](paired-intact-giant-late.md#4-a-hybrid-large-sieve-for-characters-on-the-record)
for Type II. On the units modulo $H\mathfrak m$ the condition
$y\equiv b_0\bmod H$ times $G_1((y-b_0)/H)$ expands on the
family $\mathcal F$ of distinct characters induced by characters
modulo $HD$ with $D\mid\mathfrak m$, $D\le R$. Each coefficient
is $O(1/\varphi(H))$ and independent of $c_1,a,b$.
For unit-supported weights $a_n$ on $n\asymp A$ and any
interval $\mathcal V$ of length $2T$, $T\ge1$,
$$
   \sum_{\chi\in\mathcal F}\int_{\mathcal V}
        \left|\sum_n a_n\chi(n)n^{iv}\right|^2\,dv
      \ll (A+HTR^2\ln(2R))\sum_n|a_n|^2.                     \tag{8}
$$
Translation of the interval just multiplies the coefficients
by $n$ to a fixed imaginary power. For (4) use inducing
characters on the marked prime, which is always a unit
and thus unaffected by the smaller modulus.

## 5. Completion of the full record estimate

In the first case use (5) on $c_1=u_1$. In the second use
(4) on $c_1=p$ with the parameter of (6). Here
$p>X^{\beta+\epsilon}$, and on each dyad
$[C,2C]$ meeting $\mathcal B$,
$X^{\epsilon/2}\le|\Lambda|/C\le X^{.14}$ by Mertens.
Write $\Delta$ for $Y^{-c_\delta}$ or $X^{-\xi}$ respectively.
Both absorb any power of $m$.

### Type I

At fixed $m_1=n_0c_1 a$ take $b$ in its prescribed class
modulo $H$. The parameter $h$ advances by $c_1 a$, coprime
to $\mathfrak m$, so every nonconstant frequency of $G_1$
remains nonintegral of denominator at most $R$. Geometric
summation, partial summation and integral replacement on
the constant term replace the sum on $b$ of the approximant
times $B(z)e(\lambda z)$ by
$$
       \frac{C_{n_0}}{H m_1}\int B(g y_*)e(\lambda g y_*)\,dy_*
                     +O(R^2(1+Yw)).
$$
The error uses total variation $O(1+Yw)$ per bump. It sums
to $o(N)$ since by (7) and the divisor bound it is at most
$$
  X^{.8-d-.0006+o(1)}R^2(\tau/w+Y\tau)
       \le X^{.7996+o(1)}.
$$

Use the marked estimate inside the integral, at fixed
$n_0,a,y_*$ and bump, with partial summation for $1/c_1$.
In the first case $\lambda$ varies with $u$ precisely as
in (5). In the second it is independent of $p$, and the
coefficient includes $e(\Lambda/p)$ for (4) with $v=0$.
The integral measure over all bumps has mass $O(HN)$
before the prefactor. Dyadic and harmonic sums thus give
$O(N\Delta m^{O(1)})$.

### Type II

Split $c_1,a,b$ into dyads of scales $A,A_1,A_2$ with
$n_0AA_1A_2\asymp X/g$. Use §4 and separate the threshold
as in §3. For the physical weight use Mellin inversion with
transform
$$
  \int B(g y_*) e(\lambda g y_*) y_*^{-iv}\,\frac{dy_*}{y_*}.
$$
The modulus is $O(w)$. Restrict $v$ to distance
$T=X^{t'+.0002}$ from zero in the first case and from
$2\pi\lambda z_0$ in the second, always a center independent
of $c_1$. The integrated tail is $O(X^{-10})$ by sufficiently
many fixed integrations by parts. Indeed in the first case
$Yw\ll1$. In the second subtract the log tangent of the phase
at $z_0$ by modulating at the center. In the scaled variable
$\ln(z/z_0)/w$ every positive derivative of the remaining
phase is $O_i(Yw^2)=O_i(1)$ since $2t_1\ge d$. We have
$Tw=X^{.0001}$. The tail cost is negligible even trivially,
using $|\mathcal F|\ll HR^2$.

At fixed $\chi,v$ sum on $c_1$ **inside the transform** with
the weight $\chi(c_1)c_1^{iv}$, using (5) or (4). In the
second case $|v|\le X^{.137}$, and the inducing modulus has
only prime powers $X^{o(1)}$. This costs $O(wA\Delta m^{O(1)})$.
Use Cauchy and (8) on the other two polynomials, since
$$
       HTR^2\ln(2R)\le X^{\kappa+t'+.0003+o(1)}/g
                         =o(\min(A_1,A_2))
$$
by (7). The result is
$O(wAA_1A_2\Delta m^{O(1)}/\varphi(H))$ per bump and box.
After $O(\tau/w)$ bumps it is
$O((N/n_0)\Delta m^{O(1)})$, including the dyadic sums
since $H/\varphi(H)\ll m$. Summing over $n_0$ completes
this estimate. Now send $\epsilon,\delta$ to zero as
applicable, proving (2).

## 6. Real twists and Type I

To prove (3) we can omit the record and use $D_0=\mathfrak m=1$.
It suffices to contradict the existence of a sequence of
normalized means of size $X^{-o(1)}$ with the initial range
of $k$ in §2. Then reduce $\sigma$ if necessary to a common
positive constant for both the saving and that range.

For a real number $\omega$ at scale $L$ use either a major
approximation or a minor condition. On a further subsequence
there is either
$$
      \omega=h/q+\gamma,\qquad (h,q)=1,\quad
                  q=X^{o(1)},\quad L|\gamma|\le X^{o(1)},     \tag{9}
$$
or some fixed $\nu>0$ with $|\omega-h/q|>X^\nu/L$ for all
integers $h$ and $1\le q\le X^\nu$. This follows by considering
$\min_{h\in\mathbb Z,\,q\ge1}\max(q,L|\omega-h/q|)$ with unrestricted
numerator. Pass to subsequences for each of the finitely
many decisions below.


### Two minor estimates

Take $E=X^\zeta$ for a small fixed $\zeta>0$. We use two
elementary implications, always taking $\zeta$ small enough
for the lower bounds on the lengths even when $E$ is
replaced by a stated fixed power of $E$.

* Suppose $M,L/M\ge E^{20}$. If $\gg M/E$ positive integers
  $a'\ll M$ have $\|\omega a'\|\ll E M/L$, then (9) holds
  with the two subpower bounds replaced by $E^6$.
  Indeed take a difference $q\ll E$ of two such values and
  put $\rho=\|q\omega\|\ll E M/L$. If $\rho=0$ we are done.
  Otherwise every good $a'$ has $\|\rho a'\|\ll E^2 M/L$.
  Counting preimages gives at most
  $O((1+M\rho)(1+E^2 M/(L\rho)))$ good values.
  All terms except the one of size $E^2 M/(L\rho)$ are
  $o(M/E)$, forcing $\rho\ll E^3/L$.
* At lengths $L_1,L_2\ge E^{100}$, a sum of
  $A_i B_j e(\omega i j)$ on intervals of lengths
  $O(L_1),O(L_2)$ with arbitrary unit-bounded weights
  costs $O(L_1L_2/E)$ unless some $1\le q\le E^{30}$
  satisfies $\|q\omega\|\le E^{30}/(L_1L_2)$. Indeed
  Cauchy in $i$ and geometric summation show that failure
  forces $\gg L_2/E^2$ positive differences $a'\ll L_2$
  with $\|\omega a'\|\ll E^2/L_1$. To see this, the sum
  over differences of $\min(L_1,\|\omega a'\|^{-1})$
  is then $\gg L_1L_2/E^2$, and the diagonal costs
  $O(L_1)$. Apply the first implication with $E^2$,
  $M=L_2$ and $L=L_1 L_2$.

### Type I with $e(\alpha r)$

Apply the decision on $\alpha$ at
$$
              L=N X^{h_0-d_1},\qquad
                    d_1=\max(d+.00001,t'+.0001).
$$
By (7), $L/m_1$ exceeds a fixed power of $X$, and $m_1$
does also because of its marked prime. The linear phase
$\lambda z$ has slope $\theta_{c_0}=\lambda d_0$ in $r$
of size $O(|k|Y\tau/N)\le X^{o(1)}/L$.

If minor, the first implication shows that on $m_1\asymp M$
all but $O(M/E)$ integers have $\|\alpha m_1\|>EM/L$,
taking $\zeta$ sufficiently small in terms of $\nu$ and
the length margins. The exceptional integers cost
$O(N X^{o(1)}/E)$ by divisor counting and summing
$O(N/m_1)$ rows over bumps of bounded overlap. For the
others use geometric summation on $b$ in its prescribed
class modulo $H$. The frequency $m_1(\alpha+\theta_{c_0})$
gives cost $O(L/(ME))$ per bump by partial summation.
This suffices since $L\tau/w\le N X^{o(1)}$.


If major use (9) with $\omega=\alpha$. On the free
progression in $b$ the rational multiplier has mean zero
unless $q\mid m_1$, since $r$ advances by $m_1$. In that
event $(q,H)=1$ and its value is $e(-h x\overline H/q)$
with the inverse modulo $q$. Replace this periodic factor
by its mean and replace the free sum by the integral
with measure $dy_* /(H m_1)$ in $y_*=m_1 b$ as in §5.
Partial sums of the mean-zero part cost $O(q)$. Hence the
total error by variation, using (7), is at most
$$
   X^{.8-d-.0006+o(1)}
          (\tau/w+|k|Y\tau+N/L)
          \le X^{.8-d-.0006+d_1-h_0+o(1)},
$$
saving a power. In the integral $e(\gamma(y_*-x)/H)$
is fixed independently of all factors. The test $q\mid m_1$
is unaffected by deleting the single marked prime in (4)
or both marked primes in the proof of (5), as they exceed
$q$. Thus §5 applies, in (5) keeping this extra test on
the remaining factor $u'$ at fixed $a$. This gives a
power saving also in the major case.

## 7. Type II with $e(\alpha r)$

Use the decision for $\omega=\alpha H$ at
$$
                           L=w^2 X/(gH^2).
$$

### Minor case

Fix $c_0$ and use dyads $a\asymp A_1$, $b\asymp A_2$
on a given physical bump. Subdivide each dyad into log
intervals of width $w$ and classes modulo $H$. The two
index lengths are
$$
              L_i=w A_i/H\gg X^{.00029},\qquad
                           L_1 L_2\asymp L/c_0
$$
by (7). There are $O(H/w)$ pairs of cells since the
first determines the second class and leaves $O(1)$
possible second log intervals. Separate the threshold
as in §3. Also $B(z)e(\lambda z)$ separates at bounded
absolute Fourier cost. Indeed the log tangent gives
exactly separated factors and the remaining bump in
$\ln(z/z_0)/w$ has bounded support and bounded derivatives
through order two since $|k|Yw^2\ll1$. Its Fourier transform
therefore has bounded integral of absolute value.

Writing the progressions as $a=a_0+Hi$, $b=b_0+Hj'$
leaves, up to separate weights, the twist
$e(\alpha H c_0 i j')$. By §6 a box costs
$O(L_1L_2/E)$ after separation unless some $q'\le E^{30}$
satisfies
$$
                  \|q'\alpha H c_0\|
                             \ll E^{30} M/L,\qquad c_0\asymp M.
$$

There are $O(M/E)$ such $c_0$. Otherwise pigeonhole $q'$
and use the first implication of §6 with $E^{32}$ and
$\omega=q'\alpha H$. Multiplying the resulting denominator
by $q'$ contradicts the minor condition on $\alpha H$.
Here both $M$ and $L/M$ exceed fixed powers by the marks
and the index lengths, so $\zeta$ can be chosen sufficiently
small throughout. The trivial cost per $c_0$ and dyadic
box before polynomial factors is
$O((\tau/w)(H/w)L_1L_2)=O(N/c_0)$. The divisor bound
for representations of $c_0$ and summation thus give the
required power saving.

### Major case

Write $\alpha H=h/q+\gamma$ as in (9), $q=q_1q_2$ with
$q_1$ supported on primes of $H$ and $(q_2,H)=1$.
The rational multiplier is $e(h W/(q H^2))$ up to a
constant. Its part modulo $q_2$ separates at subpower
cost by specifying ordinary classes for the factors.
These factors need not be units modulo $q_2$.

For the remaining part, write $h'$ for its CRT numerator
modulo $q_1 H^2$. On $W\equiv x\bmod H$, multiplication
by $z'\equiv1\bmod q_1H$ contributes the ratio
$$
                      e(h'x(z'-1)/(q_1H^2)).
$$
It is a character on that subgroup as the product of two
increments is divisible by $q_1H^2$. Extend it to a
character $\chi_*$ of the units modulo $q_1 H^2$. After
dividing by $\chi_*(W)$ the function including the class
$W\equiv x\bmod H$ depends only on $W\bmod q_1H$.
Expanding it in characters modulo $q_1H$ costs at most
$1/\varphi(H)$ per coefficient by the support. Absorb
$\chi_*$ into the separate weights.

Use §5 with the extra factor $e(\gamma y_*/H^2)$ in
the Mellin integral. This translates both centers by
$2\pi\gamma z_0/(gH^2)$, independently of $c_1$.
After removing the corresponding log tangent, the added
phase has derivatives $O_i(X^{o(1)})$ in the rescaled
variable since $|\gamma|w^2 X/(gH^2)\le X^{o(1)}$.
Thus the same truncation at distance $T=X^{t'+.0002}$
works. Use (8) with $H$ replaced by $q_1H$ and $R=1$
for the ordinary hybrid mean square at this modulus.
The extra subpower factor fits in the margin of (7).


The displacement is at most $X^{2t'+.0002+o(1)}\le X^{.273}$.
In the first case sum in $u$ by (5) inside the integral,
the extra real factor independent of $u$. A class modulo
$q_2$ of $u$ can be enforced after removing both marked
primes by specifying their classes at subpower cost.
In the second case $t'=t_1\le.068$, so $|v|\le X^{.137}$
in the translated window. The prime $p$ exceeds $q_2$.
Expand its class modulo $q_2$ in characters and apply (4)
with modulus dividing $qH^2$, whose individual prime powers
are $X^{o(1)}$. The ranges for $C$ and $|\Lambda|/C$ from
§5 still hold with our initial range of $k$, since
$|k|\le X^{.00001}$. This proves a power saving in both
cases just as in §5, even after all subpower costs.
The contradiction in §6 proves (3).

All estimates here concern one complete input. The remaining
addresses in the odd pairing cannot in general be inserted
as an arbitrary function of the record or as a real twist.
