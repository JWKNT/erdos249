# All odd numerators at one complete input

We locate the cutoff to first order in the depth of a dyadic observation
of one actual input of the [disjoint trial](paired-disjoint.md).
The numerator can be **any odd integer**, and an additional
linear frequency on the rows can be any real number. The
cutoff depends on the gcd of this input with the stride.
At every start only boundedly many addresses can lose a
fixed fraction of the depth. The common set supporting the
power saving misses at most $.000109$ of the rows in the
limit, up to an arbitrarily small fixed loss.

The proof uses a congruence count for totient labels modulo
arbitrary integers. When the frequency is very close to a
rational, an inverse estimate alone can leave too much freedom.
In those cases we sum over a small prime factor, using either
a real reciprocal phase or a rational function of this prime
at many prime moduli. We keep the original odd pairing.
These are estimates for a single input. They leave open the
intact comparison at frequency one.

## 1. Statement

Use either stride from [Twisted Slots §1](paired-intact-twisted-slots.md#1-statement).
At integer scale $X$ let
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad N=\lfloor X^{.8}\rfloor,\quad
 P=m/10,\qquad \Pi=\prod_{q\le P}q,\\
 d_0=4p_*\Pi\ \text{or}\ 4\Pi,\qquad
 h=.1/\ln2,\qquad d_0=X^{h+o(1)} .
 \end{gathered}
$$
The product is over primes and $p_*$ is a prime between
$m^3$ and $2m^3$. Take $r$ uniform on $N$ consecutive rows
and any input $z=z_*+d_0r$ in $[X,5X]$ on those rows.
Write
$$
   g=(z_*,d_0),\quad G=\log_Xg,\quad H=d_0/g,\quad
   W=z/g=x+Hr,\quad x=z_*/g,\quad \tau=d_0N/X.
$$
Use the complete proper-divisor sum
$$
  V(z)=\sum_{\substack{1<d<z,\ d\mid z\\(z/d,\Pi)=1}}\varphi(d)
      = CW-\chi_P(g)-\varphi(gW),
$$
where $C=g\prod_{q\mid g,\ q\le P}(1-1/q)$ and
$\chi_P(g)=\mathbf1_{(g,\Pi)=1}$. This is
[Disjoint (2)](paired-disjoint.md#2-disjointness-and-exact-cancellation)
since $\Pi\mid d_0$. Let $p\ge s$ be the largest two prime
factors of $W$ with multiplicities, putting $s=1$ if
absent. Use the event
$$
       \mathcal P_2=\{p>X^{.2}/g\}\ \cup\
                         \{ps\ge(X/g)^{.352}\}
$$
of [Prime Area §1](paired-intact-prime-area.md#1-statement).
In particular $\Pr(\mathcal P_2^c)\le.000109+o(1)$.

**Theorem.** Fix $0<\zeta<.04$ and $\eta>0$.
There is $\sigma=\sigma(\zeta,\eta)>0$ and a common set
$\mathcal S\subseteq\mathcal P_2$ missing at most $\eta$
of the full probability within $\mathcal P_2$, for all
sufficiently large $X$, such that
$$
 \boxed{\displaystyle
   \left|\mathbb E_r\mathbf1_{\mathcal S}\mathbf1_I(r)
           e\big(\alpha T(z)+\beta r\big)\right|
                  \ll_{\zeta,\eta} X^{-\sigma}.}                \tag{1}
$$
Here $e(t)=\exp(2\pi i t)$, $T=V$ or $\varphi$, $I$ is any
row subinterval and $\beta$ is arbitrary real. This holds
simultaneously for
$$
     \alpha=l/2^j,\qquad \zeta m\le j\le (1-G-\zeta)m,
                   \qquad l\text{ odd}.
$$
It also holds for every real $\alpha$ satisfying
$$
      \|d\varphi(g)\alpha\|\ge X^{G-1+\zeta}
                \qquad(1\le d\le X^\zeta,\ d\in\mathbb Z),      \tag{2}
$$
where $\|\cdot\|$ is distance to the nearest integer.
The estimates are uniform in the progression. The set
$\mathcal S$ uses only the input, stride and fixed
parameters, so we can choose it by a test of $z$ alone
at fixed stride and scale.

For the records $\mathcal R$ and tables $B_{\mathcal R}$
of Twisted Slots §1, the consequence on the original rows is
$$
   \left|\mathbb E_r\mathbf1_{\mathcal P_2}\mathbf1_I(r)
                B_{\mathcal R}(r)e(\alpha T(z))\right|=o(1).
$$
The frequency $\alpha$ may itself depend on the record
within the stated ranges. Removing $\mathbf1_{\mathcal P_2}$
gives the bound $.000109+o(1)$. Section 11 gives details
and consequences for adaptive observations.

[Section 12](#12-including-the-smooth-inputs) removes the
prime-factor restriction for $V$ and obtains $o(1)$ on
the **full row set** against all bounded functions of
the record for
$$
   \zeta\le j/m\le\max\left\{\tfrac14,\tfrac8{35}+\tfrac47G\right\}
                     \qquad (l\text{ odd}).
$$
In that result we can still allow additional row twists
of subpower rational denominator. It includes exact
frequency one at this input. Section 12 also treats adaptive
observations of different integer affine functions of the
input value and row index.

**Sharpness.** By [Slot Rank §2](paired-intact-slot-rank.md#2-factorization-and-typical-powers-of-two),
$v=v_2(\varphi(g))=o(m)$. Indeed the contribution of the
odd primes through $P$ is bounded by
$\sum_{k\ge1}\min(\pi(P),P/2^k)=o(m)$, and the extra
prime costs $O(\ln m)$. Hence all the dyadic frequencies
in the theorem satisfy (2) with $\zeta/2$ for large scales,
by the nonzero spacing $2^{-j}$ at each multiplier.
Conversely, at every input and
$j\ge(1-G+\zeta)m$, take any odd $l$ with
$$
          l\,\varphi(g)/2^v\equiv1\pmod{2^{j-v}}.
$$
Writing $y(W)=\varphi(gW)/\varphi(g)\le W$, we have
$$
     e(l\varphi(gW)/2^j)=e(y(W)/2^{j-v})=1+o(1)
$$
uniformly since $W\le5X/g$. For $V$ one linear twist
cancels $CW$, giving the same obstruction. It persists
on every selection of positive lower density.

It suffices to prove the theorem for (2) and $T=V$,
since $V(z)+\varphi(z)$ is affine in $r$ and we may take
$\zeta$ smaller. Sections 2–4 give the selection and two
auxiliary estimates. Sections 5–6 treat the range of a
large prime and a long cofactor, §7 the two-prime area
and §§8–10 the giant primes.

## 2. Parameters and the common selection

Take $0<\delta<\min(10^{-4},\zeta/100)$ sufficiently small
in terms of $\zeta,\eta$. Put
$$
      \epsilon=\delta^3,\qquad \gamma=\epsilon^4,\qquad
      r_0=\epsilon^2,\qquad \upsilon=r_0/10^4 .
$$
We have $\tau=X^{h-.2+o(1)}$, $H/\tau=X/(gN)$,
$(x,H)=1$ and $v_2(H)\le3$. The odd part of $H$
is squarefree with primes through $2m^3$.

On $p>X^{.2}/g$ use $W=cp$ and impose
$p\ge X^{.2+10\delta}/g$, excluding
$X^{.4-3\delta}\le p\le X^{.4+2\delta}$.
On the other part of $\mathcal P_2$ use $W=bps$ with
$p>s>P^+(b)$. Throughout require every prime factor
above $X^{\gamma^2}/2$ to occur just once in $W$.
On the cofactor $c$ or $b$ require the following
conditions, here written for $c$.

* There are prime factors in both
  $[X^{r_0},X^\epsilon]$ and $[X^{\gamma^2},X^{\gamma/3}]$.
  These will be called first and second marks, $q$ and $q_0$.
* The full part of $c$ on primes at most $X^\epsilon$ is
  at most $X^{\delta/10}$.
* We have $\omega(c)\le(\ln m)^2$ and $v_2(c)\le(\ln m)^3$.
  For every prime divisor $p'$ of $c$ **outside the first
  marking interval**, require
  $\tau_0(p'-1)\le\exp((\ln m)^3)$ and
  $v_2(p'-1)\le(\ln m)^3$, where $\tau_0$ counts divisors.

This is the selection of
[Twisted Slots §2](paired-intact-twisted-slots.md#2-selection-and-reduction-to-a-power-saving)
and [Prime Area §2](paired-intact-prime-area.md#2-a-common-selection-and-the-two-prime-sum)
with two conditions relaxed at the first mark. The same
estimates give total loss $o_{\delta\downarrow0}(1)+o_X(1)$
from $\mathcal P_2$. In particular this selection works
for all the desired frequencies and intervals.

For all divisors $n$ of retained cofactors, the integer
label
$$
    y(n)=\frac{\varphi(gn)}{\varphi(g)}
           =n\prod_{\ell\mid n,\ \ell\nmid g}(1-1/\ell)
$$
has $X^{o(1)}$ possible preimages at any fixed value.
First recover the prime divisors from the first marking
interval. There are boundedly many depending on $\epsilon$,
all simple, and each has predecessor dividing the label.
Use the ordinary divisor bound and divide out those
predecessors. For the remaining label the argument in
Twisted Slots §2 applies. Its divisor count is at most
$\exp(O((\ln m)^5))$ by the remaining restrictions. Each
possible prime divides $g$ or has predecessor dividing the
remaining label, and there are at most $(\ln m)^2$ primes
with exponents $O(m)$. This proves the preimage assertion.
We do not need any bound on $v_2(y(n))$.

Partition integers $n\asymp U$ into cells by their unit
residue modulo $H$ and intervals of width $\tau$ in
$\ln n$. Write $L=U\tau/H$. When $L\gg X^\delta$
there are $O(L)$ choices in a cell. We will use the
following ratio count for $n$ retaining a second mark.
For every prescribed interval of length $O(X^{-\gamma})$
there are at most
$$
                    O(Lm X^{-\gamma^2})                       \tag{3}
$$
choices in the cell with $y(n)/n$ in that interval.
Indeed, as in [Twisted Slots §5](paired-intact-twisted-slots.md#5-counting-the-remaining-pairs),
put $T_*=\prod_{\ell\mid n,\ \ell\nmid g,\ \ell\le X^\gamma}\ell$.
Then $y(n)/n=\varphi(T_*)/T_*+O(mX^{-\gamma})$.
At fixed $a=T_*/q_0$, distinct $q_0$ give separation
$\gg X^{-2\gamma/3}/m$ by Mertens, so at most one
is possible. The condition $a q_0\mid n$ costs
$O(L/(a q_0)+1)=O(L/(a q_0))$ by CRT and
$T_*\le X^{\delta/10}$. Summation over $a$ proves (3).

## 3. Congruences of labels at arbitrary moduli

For any fixed $0<\rho<1$, suppose $b,b'\asymp U$ are
divisors of retained cofactors with a second mark still
present, in the same cell as in §2 with $L\gg X^\delta$.
We claim that the number with
$$
                y(b)\equiv y(b')\pmod k
$$
is $\ll UL X^{-c}$ for some $c>0$, uniformly for
$X^\rho\le k\le X$.

For each such $b$ choose one $q_0$ as above, write
$b=q_0 a$, and split by $q_0\asymp P_0$,
$$
   d_1=(q_0-1,k),\qquad d_2=(y(a),k/d_1),\qquad
   K=k/(d_1d_2).
$$
Here $d_1d_2=(y(b),k)$. Take $\nu>0$ smaller than
$\min(\gamma^2,\rho)/100$ and as small as needed below.
Discard the $b$ with
$d_1d_2>X^\nu$, at cost $O(UL X^{-\nu/2})$
pairs. Indeed counting ordinary labels divisible by a divisor
of $k$ of this size gives at most
$O(X^{o(1)}(U X^{-\nu}+1))$ possibilities, including
preimages, and each has $O(L)$ partners. We have $K\ge X^{\rho/2}$.
The split costs $X^{o(1)}$ by Cauchy on counts in each cell
and each residue of the label. It suffices to bound the
same-piece pairs.

Use a divisor $M\mid K$, to be specified. Our labels reduce
after division by $d_1d_2$ to the units
$((q_0-1)/d_1)(y(a)/d_2)$ modulo $M$. Enlarge to all integer
$q_0,a$ in the corresponding dyadic ranges with $q_0,a$
units modulo $H$, the two indicated quotients integral and
units modulo $M$, keeping the formal product label.
By multiplicative orthogonality and the squared-sinc
majorant as in Twisted Slots §5 the pair count is at most
$$
 O\left(\tau\,\mathbb E_{\psi\bmod M,\chi\bmod H}
          \int_{|t|\le 1/\tau}|P_{\chi,\psi}(t)B_{\chi,\psi}(t)|^2dt\right),
$$
where averages are over all characters and
$$
 \begin{aligned}
  P_{\chi,\psi}(t)&=\sum_{q_0}\chi(q_0)\psi((q_0-1)/d_1)e(t\ln q_0),\\
  B_{\chi,\psi}(t)&=\sum_a\chi(a)\psi(y(a)/d_2)e(t\ln a).
 \end{aligned}
$$
For every $\psi$, the mean over $\chi$ of the integral of
$|B|^2$ is $O((U/P_0)^2m/H)$ as there. It thus suffices
to save a power in
$$
       \mathbb E_{\psi\bmod M}
          \sup_{\chi,\ |t|\le 1/\tau}|P_{\chi,\psi}(t)/P_0|^2 . \tag{4}
$$

When $(K,H)\ge X^{\rho/10}$ choose an odd squarefree divisor
$M$ of this gcd, coprime to $d_1$, with
$X^\nu\le M\le X^{2\nu}$. All odd primes of $H$ are small
and occur just once. Put $E=8d_1 M$ and split the $q_0$
sum by residue modulo $E$. Apply
[Activation (10)](paired-intact-activation.md#6-a-character-sum-on-a-short-interval)
to the odd part of $\chi$ away from $E$ with parameter
$\gamma^2$, choosing $4\nu$ below both its admissible exponent
and half its saving. Indeed $P_0\ge X^{\gamma^2}/2$,
$2\pi/\tau\le X^{.061}$. The errors summed over residues
save a power. In the principal main coefficient the sum
over $s=(q_0-1)/d_1\bmod M$ separates by CRT. Its normalized
factor is
$$
    M^{-1}\sum_{s\bmod M}\psi(s)\chi_M(1+d_1s),
$$
where $\chi_M$ is the part of $\chi$ at $M$. The absolute
value is at most $\operatorname{cond}(\psi)^{-1/2}$ by the
elementary Jacobi sum bound at each prime. For a nontrivial
local $\psi$ this follows by squaring, writing one input as
the other times $w$, and summing the second character on
$(1+d_1sw)/(1+d_1s)$. For $w\ne1$ this ranges over the
field except $1,w$ at nonzero $s$ with nonzero denominator.
Thus the square is at most the prime when the second
character is nonprincipal, and the original sum has modulus
one when it is principal. The remaining residue factors
have norm at most one. The proportion of $\psi$ with
conductor below $M^{1/2}$ is $O(M^{-1/2}X^{o(1)})$ by
the divisor bound. This proves (4) in this case.

### The remaining character average

Now $(K,H)<X^{\rho/10}$ and take $M=K$. Put
$S=P_0/d_1\gg X^{.98\gamma^2}$. Write $q_0=1+d_1s$.
Factor $H$ into coprime pieces $m_i\le X^{\gamma^2/20}$,
$i=1,\ldots,n$, with $n=O_\gamma(1)$, padding with ones
until $n\ge 10/\gamma^2$. Extend each local character to
a periodic modulus-one function, returning the original
zero restrictions via $\mathbf1_{(1+d_1s,H)=1}$ independent
of $\chi$. Apply the van der Corput inequality of Activation
§6 once per factor in the $s$ variable, with shifts
$h_i=m_i j_i$, $1\le j_i\le Z=\lfloor X^{\gamma^2/10}\rfloor$.
Its periodic unit and all its translates cancel at that
step. All intervals can be kept fixed at their intersections.
At the last step the phase from $e(t\ln(1+d_1s))$ is
$O_n(|t|\prod_i h_i/S^n)=O(X^{-1})$ by iterated integration.
Hence uniformly in $\psi$
$$
 \sup_{\chi,t}|P_{\chi,\psi}(t)/S|^{2^n}
    \ll_n Z^{-1}+X^{-1}
        +\mathbb E_{\mathbf j}
          \left|\frac1S\sum_s w_{\mathbf j}(s)
                     \psi(A(s))\overline{\psi(B(s))}\right|.
$$
Here the weights have modulus at most one and are independent
of $\chi,\psi,t$. The polynomials $A,B$ are respectively
the products of $s+\sum_{i\in I}h_i$ over even and odd
subsets $I\subseteq\{1,\ldots,n\}$, up to a common conjugation
choice. The supremum is limited to $|t|\le1/\tau$.

By Cauchy and character orthogonality the square of the
last term averaged over $\psi$ is bounded by a constant
times the density on the box of solutions to
$$
          A(s)B(s')-A(s')B(s)\equiv0\pmod M .                 \tag{5}
$$
Use a common enclosing interval of length $O(S)$ for
$s,s'$ and the full $Z$ ranges for the $j_i$. This is
an integer polynomial in these $n+2$ variables of bounded
degree for fixed $\gamma$. For $d=2^{n-1}$ the coefficient
of $s^{d-n}(s')^d j_1\cdots j_n$ is
$\pm(n-1)!\prod m_i=\pm(n-1)!H$. Indeed formally at infinity
$\ln(A/B)$ has vanishing terms through order $n-1$ in $1/s$
and order-$n$ coefficient $-(n-1)!\prod h_i$ by inclusion
and exclusion. This gives the same coefficient in $A-B$
at degree $d-n$. Thus the displayed coefficient has additive
order at least $X^{\rho/4}$ modulo $M$.

For completeness an integer polynomial of fixed degree
and variable count on a box of power side lengths cannot
vanish modulo $M$ at density $X^{-o(1)}$ if some coefficient
has such order. In one variable, take degree plus one
solutions in an interval of length $X^{o(1)}$ by averaging
gaps. The nonzero Vandermonde determinant is $X^{o(1)}$
and annihilates every coefficient modulo $M$. In several
variables, keep the $X^{-o(1)}$ proportion of fibers with
solution density $X^{-o(1)}$ in the last variable. Pigeonhole
the determinant, losing only a subpower. Apply induction
to each coefficient polynomial times this determinant.
All coefficients have additive order $X^{o(1)}$, a
contradiction. This proves a uniform power saving by the
usual contrary sequence argument.

Consequently (5) saves a power. Cauchy and Jensen above
prove the saving in (4) and finish the congruence count.

## 4. A short prime sum with a reciprocal phase

Let $X^{r_0}/2\le R\le 2X^\epsilon$, and
$X^{\zeta/3}\le|\lambda|\le X$, $|t|\le X$.
Let $F$ be a product of modulus-one periodic functions
whose combined modulus is $\le X^{O(1)}$ with all prime
powers $X^{o(1)}$. Each local function is required to depend
on just one prime power. Thus the factors can be grouped
over the coprime prime-power coordinates of that modulus.
Values at nonunits can be
extended to have modulus one if the original variables are
prime, since every prime divisor of the modulus is below $R$.
Then for every subinterval of $[R,2R]$
$$
       \sum_{q\ {\rm prime}} F(q)q^{it} e(\lambda/q)
                                      \ll R X^{-c}              \tag{6}
$$
for some fixed $c>0$ depending only on the fixed exponents
and the modulus size exponent.

Here is the needed integer sum bound. On any subinterval
of $x\asymp V$, $V\ge X^\kappa$ for a fixed $\kappa>0$,
use phase
$$
              f(x)=A/x+B\ln x,\quad
              X^\kappa\le D=\max(|A|/V,|B|)\le X^2.
$$
With the same type of periodic weight there is a power
saving over $V$. Group the periods into boundedly many
pieces $m_i\le X^{\kappa/20}$, padding with ones so their
number $n$ exceeds $100/\kappa$. Choose
$0<\sigma<\kappa/100$ and put
$$
               U=V(X^\sigma/D)^{1/n},
               \qquad J_i=\lfloor U/m_i\rfloor .
$$
Every $J_i$ exceeds $X^{\kappa/2}$ for large $X$.

Take $\sigma<\kappa/(10n)$ as well. The $(n+2)$nd derivative
is a constant times $x^{-n-3}((n+2)A-Bx)$.
Exclude an interval of length $O(V X^{-\sigma/4})$ where
this linear factor has absolute value $<VD X^{-\sigma/4}$.
If $|B|$ is too small compared with $D$ the interval is empty.
Apply the repeated differencing inequality of §3 separately
on each remaining interval with shifts $h_i=m_i j_i$,
$1\le j_i\le J_i$. The periodic factors cancel. The
diagonals cost powers, and apart from a power-small
proportion of shift choices all $h_i\gg U X^{-\sigma/(4n)}$.
The second derivative of the final phase is the integral
of the displayed derivative over the shift box, with constant
sign, since the full box lies in the starting interval on
the final support. Its absolute value is between constant
multiples of $X^{\sigma/2}/V^2$ and $X^\sigma/V^2$.
Dyadically subdivide the values of this derivative,
using only $O_n(\ln X)$ intervals since it is a sum
of boundedly many rational functions of bounded degree.
The ordinary second derivative estimate on each gives
$O_n(X^{\sigma/2}+V X^{-\sigma/4})$. This proves the
integer sum bound.

For (6) apply Vaughan with parameter $R^{1/4}$ and remove
the log by partial summation. Prime powers cost
$O(\sqrt R\,m^2)$. In Type I, fixing an initial product
$w\le R^{1/2}$, use the bound on the free integer with
$A=\lambda/w$, $B=t/(2\pi)$, and $V\asymp R/w$,
taking $\kappa=r_0/10$. The weight $F(wx)$ still has
the required separate periods.
In Type II use dyadic variables $x\asymp V,b\asymp B_1$,
each $\gg R^{1/4}$, $VB_1\asymp R$. Cauchy in $x$ leaves
the off-diagonal phase with $A=\lambda(1/b-1/b')$ and
$B=0$. Then $|A|/V\gg|\lambda|/R^2\ge X^\kappa$
by $\epsilon\ll\zeta$. Apply the integer estimate to
$F(bx)\overline{F(b'x)}$ on the interval intersection.
The diagonal is power small in this normalization since
$B_1\gg R^{1/4}$. The coefficients and all subdivisions
cost only $X^{o(1)}$. This proves (6).

### Reciprocal characters on the first mark

The following variation of (6) holds for any $|\lambda|\le X$,
including zero. Require a set of odd primes with product at
least $X^{\zeta/5}$ such that on each of those prime-power
coordinates the local weight on units has the form
$$
          \chi_\ell(q)\,e((A_\ell q+B_\ell\bar q)/\ell),
              \qquad B_\ell\not\equiv0\bmod\ell,              \tag{7}
$$
up to a constant unit. Here $\chi_\ell$ is a character
modulo $\ell^2$, possibly induced or principal. At all other
coordinates keep arbitrary local weights as above.

First consider integer sums at any scale
$V\ge X^\kappa$, $\kappa=r_0/10$, with such weights
(the active product may now be as small as $X^{\zeta/6}$)
and no real phase. Choose a squarefree product $F_0$ of
active primes between $X^{\kappa/30}$ and $X^{\kappa/20}$.
This is possible since all primes of the modulus are
$X^{o(1)}$. Lift the reserved factors to modulus $F_0^2$,
with the indicated local formulas on units and arbitrary
unit-modulus extensions on nonunits respecting this modulus.
At other primes group the periods into boundedly many
$m_i\le X^{\kappa/20}$, and use shifts $m_i j_i$ with
$1\le j_i\le X^{\kappa/2}$ as in §3. We may pad with
ones to have at least one shift. The remaining sum after
differencing is periodic modulo $F_0^2$.

Write $F_1\mid F_0$ for the product of primes at which
two subset sums of shifts coincide. For $\ell\mid F_0/F_1$
the normalized complete sum at $\ell^2$ is $O_n(\ell^{-1/2})$,
where $n$ is the number of shifts. At most $O_n(\ell)$
residues involve a nonunit at a translate and can be
charged directly. If the character factors modulo $\ell$,
use the ordinary additive Weil bound for the principal
character or the [mixed Weil bound, Mérai–Shparlinski–Winterhof,
Lemma 3.1](https://www.ricam.oeaw.ac.at/files/reports/22/rep22-33.pdf#page=9).
Indeed the additive rational function has a simple pole at
each negative subset sum, so cannot be a scalar times
$g^\ell-g$. All degrees are bounded in terms of $n$.
Otherwise, sum over the lifts $x+\ell z$ of each residue.
The kernel character on $1+\ell t$ is a nontrivial additive
character in $t\bmod\ell$. Thus lifts cancel unless the
signed sum of the reciprocals of the translates of $x$
vanishes modulo $\ell$. This rational function has distinct
simple poles, and therefore only $O_n(1)$ zeros. This
proves the asserted estimate in both cases.

By CRT and a final incomplete period the normalized sum is
$\ll X^{o(1)}\sqrt{F_1/F_0}+O(F_0^2/V)$. As in
[Activation §6](paired-intact-activation.md#6-a-character-sum-on-a-short-interval),
$\mathbb E\sqrt{F_1}\le X^{o(1)}$, by summing over divisors
and counting the union of the boundedly many collision
hyperplanes at each prime. The shifts range over more
than $F_0$ choices in each coordinate and their step sizes
are units at these primes. This proves a power saving
$X^{-c_0}$ for the integer estimate.

We can include the real phase of §4 with any $D\le X^2$.
For $D\le X^{c_0/2}$ use partial summation. Otherwise
use the derivative argument there with
$\min(\kappa,c_0/2)$ in place of $\kappa$.
Now repeat Vaughan as above. For the Type I periodic
factor $F(wx)$ ignore in the active set primes dividing
$w$. For the Type II factor $F(bx)\overline{F(b'x)}$
ignore primes dividing $bb'(b-b')$ when $b\ne b'$.
On all remaining active primes the reciprocal coefficient
is nonzero and (7) still holds. The rest are regarded
as arbitrary local weights, still of modulus one on
extending the original local factors at nonunits before
Vaughan. The lost product is $O(R^3)$, so at least
$X^{\zeta/6}$ remains. This proves the variation of (6).

## 5. The bilinear range and two inverse constraints

For the rest of the proof work throughout with $\alpha$
satisfying (2). Argue by contradiction for a power saving
on each selected branch. If it fails, take a sequence
with normalized sum of size $X^{-o(1)}$. In such lower
bounds polynomial losses in $m$ and boundedly many
iterations at fixed parameters are harmless. Put
$$
         \xi=\alpha C+\beta/H,\qquad \xi'=-\alpha\varphi(g).
$$
For $W=cp$ with simple largest prime $p$, the phase up to
a common constant is
$$
                   \xi cp+\xi' y(c)(p-1).
$$

First take $p,c\ge X^{.2+10\delta}/g$, with the selection
of §2. We recall the bilinear reduction in
[Twisted Slots §§3–4](paired-intact-twisted-slots.md#3-the-bilinear-range-and-an-elementary-inverse-lemma).
Take dyadic ranges $p\asymp P_1$, $c\asymp A$ giving
a large contribution. We can use just one side of
the excluded band for $p$. We have
$$
    K_*=A\tau/H\gg X^{10\delta},\quad T=P_1\tau/H\gg X^{10\delta},
    \quad AT\asymp N,\qquad A\ll X^{.8-10\delta}.
$$
In each $c$-cell use Cauchy in $p$ and enlarge the
nonnegative square to all integers in its unit class.
The geometric sums at step $H$ have frequency differences
of $F(n)=H(\xi n+\xi'y(n))$. No arithmetic of the frequency
is used at this step. Exactly as in Twisted Slots (5)–(6)
there must be $A K_* X^{-o(1)}$ pairs $c,c'$ in common
cells with $\|F(c)-F(c')\|\le(A/N)X^{o(1)}$.

This gives the starting instance of Twisted Slots (7)
with multiplier one by choosing a maximizing center in
each cell. Throughout the descent in its §4 use
$$
                  F(qn)=qF(n)-H\xi' y(n)
$$
at simple prime factors outside $g$. The change in the
first-mark restrictions causes no difficulty. After removing
the large primes as needed and then a first mark, Twisted
Slots (8)–(9) give $UL X^{-o(1)}$ pairs of quotients
$b,b'\asymp U$ in common cells, still retaining second
marks, with
$$
  \|\alpha_1(y(b)-y(b'))\|\le\lambda,\quad
  \alpha_1=D'H\xi',\quad
  \lambda=(U/N)X^{\epsilon+o(1)},\quad D'=X^{o(1)}.              \tag{8}
$$
The multiplier $D'$ is a common positive integer.
Here $U\ll X^{.6-\delta}$, $L=U\tau/H\gg X^\delta$.
Only the descent and the elementary inverse lemma of
Twisted Slots §3 are needed. In particular no denominator
estimate on $\alpha_1$ is assumed.

Take a reduced Dirichlet approximation
$\alpha_1=a/k+\theta$ with $1\le k\le X^{.6-\delta/2}$ and
$|\theta|\le 2X^{-.6+\delta/2}/k$. If $k\ge X^{.2+\delta/2}$,
count integer labels $y\ll U$ at fixed $b'$ in pieces of
length $k$. On each, the perturbation varies by at most
$2U X^{-.6+\delta/2}/k=o(1/k)$, so the total number is
$O((1+U/k)(1+\lambda k))$. After dividing by $L$ this saves
a power by Twisted Slots §5. The subpower preimage count
therefore gives a contradiction.

Otherwise $\lambda k=o(1)$ and $|\theta|Uk=o(1)$.
Hence the labels agree modulo $k$ and
$|\theta||y(b)-y(b')|\le\lambda$. By §3 we must have
$k=X^{o(1)}$, taking subsequences as needed. If
$|\theta|>X^{-.8+2\epsilon}$ then
$$
       |y(b)/b-y(b')/b'|
           \ll\tau+\lambda/(U|\theta|)\ll X^{-\gamma},
$$
so (3) contradicts the number of pairs. We conclude that
$\|d H\xi'\|\le X^{-.8+2\epsilon+o(1)}$ for some positive
integer $d=kD'=X^{o(1)}$.

Return to the close pairs of $c$ in Twisted Slots (5).
Their step frequency is $H(\xi c+\xi'y(c))$.
Multiplying by $d$ and substituting the previous bound
gives
$$
       \|d H^2\xi v\|\le A X^{-.8+2\epsilon+o(1)},
               \qquad c-c'=Hv .
$$
There are $K_* X^{-o(1)}$ such $|v|\ll K_*=A\tau/H$
because there are $O(A)$ pairs per difference. The
right side is power small by $A\ll X^{.8-10\delta}$.
The inverse lemma gives, for a common positive integer
$d_*=X^{o(1)}$,
$$
    d_*H^2\xi=b_0+\theta,\quad
    d_*H\xi'=a_0+\theta',\quad
    |\theta|\le X^{-.6+3\epsilon}/g,\qquad
    |\theta'|\le X^{-.8+3\epsilon}.                   \tag{9}
$$
Here $a_0,b_0$ are integers and $\theta$ now refers to (9).

More generally, in each inverse estimate write
$$
          d_*H^i\xi'=a_0+\theta',\qquad
          K_i=H^i/(a_0,H^i).
$$
Use $i=1$ for (9) and the giant Type I estimate in §8,
and $i=2$ for the giant Type II estimate. If
$K_i<X^{\zeta/2}$ then (2) at $d=d_*K_i$ gives
$$
        |\theta'|\ge (H^i/K_i) X^{G-1+\zeta}
$$
since $a_0 K_i/H^i$ is an integer. Larger $K_i$ will
give enough primes for (7) or a complete sum estimate.

## 6. A second Cauchy with a full common prime interval

On the original large dyadic box of $c\asymp A$, $p\asymp P_1$,
sum over every first mark $q$ of $c$ with weight the reciprocal
of their number. Keep a dyadic $q\asymp R$ making a large
contribution and put $c=qn$, $n\asymp B=A/R$. The mark
weight is $1/(1+\omega_{\rm band}(n))$ as $q$ is simple.
Partition $n$ by the usual cells modulo $H$ and width
$\tau$ in $\ln n$, of size $O(L)$,
$L=B\tau/H\gg X^{10\delta-\epsilon}$.

For fixed $n$-cell and $q$ the prime $p$ is in a fixed unit
class modulo $H$ and an enclosing interval of length
$O(P_1\tau)$. Apply Cauchy in the triples
$(n\text{-cell},q,p)$, enlarging the square to all integers
$p$ in its class and all primes $q$ in the chosen band and
dyad. There are $O((H/\tau)RT)$ triples, $T=P_1\tau/H$.
Opening the square leaves pairs $n,n'$ in a common cell.
The pairwise sum runs over the same $q,p$ with all the
original interval conditions and uses the phase
$$
       \xi H v s+\xi' Y (q-1)(p-1),\qquad
       v=(n-n')/H,\quad Y=y(n)-y(n'),\quad s=qp .              \tag{10}
$$
Indeed $y(qn)=(q-1)y(n)$ and the remaining restrictions
on $n,n'$ are independent of $q,p$, apart from the dyadic
and interval conditions, and exclusions $q\mid nn'$
which cost $O(m)$ choices of $q$ per pair and are negligible.
Here $q$ lies in the first band so the small-part bound is
an upper bound on $q$ for each $n$. The predecessor and
valuation restrictions in that band were dropped. The
inequality $p>P^+(c)$ reduces to $p>P^+(n)$ since $p>q$.

There are $O(BL)$ possible pairs, each with trivial cost
$O(RT)$. Since
$(H/\tau)RT\cdot BLRT\asymp N^2$, it suffices to save a
power on average in the pairwise sums.
The pairs with $|Y|<B X^{-\zeta/10}$ already save a power
in their count by the ratio argument of (3) applied on
the $n$-cells with the retained smaller mark. Keep the rest.
If $K_1\ge X^{\zeta/2}$ also discard pairs with
$(Y,K_1)>X^{\zeta/10}$. Their count saves a power
by §3, summing over divisors of $K_1$ above this
threshold. The second mark, preimage and cell length
conditions all hold for these $n$.

Split by $s\bmod d_*H$. There are at most $d_*$ possible
classes $s_0$ since $ns\equiv x\bmod H$. For fixed
$q$ the corresponding $p$ run on the class
$p\equiv s_0\bar q\bmod d_*H$. By (9) the rational part
of (10) gives the weight
$$
      e\left(\frac{b_0 v s_0+a_0 Y(q-1)(s_0\bar q-1)}
                      {d_*H}\right).
$$
This is a product of separate local weights as in §4 by CRT.
The real part left in the phase is, up to error
$O(X^{-.8+3\epsilon} A/H)$,
$$
           \frac{s}{d_*H}\big(\theta v+\theta' Y(1-1/q)\big).  \tag{11}
$$
For each fixed $q$ replace the $p$ sum by the integral in
$s$ with density $1/(q d_*H)$. Indeed the allowed $s$
lie in an interval of length $O(\tau RP_1)$ in a common
window of the same length from the product condition.
The phase increments per step of $p$ are
$$
       O\big(R(|\theta| B\tau/H+|\theta'|B)\big)
                    \ll A X^{-.8+3\epsilon}\ll X^{-9\delta}.
$$
Thus Riemann summation costs $O(1+T X^{-9\delta})$ per
$q,s_0$, admissible since $T\gg X^{10\delta}$.

At fixed real $s$ the interval conditions on $q$ are
just intersections of intervals, since $p=s/q$. Use
(6) for the remaining $q$ sum with $t=0$ and
$|\lambda|=|\theta' Y s|/(d_*H)\le X$. Indeed
if $K_1<X^{\zeta/2}$, then
$$
    |\lambda|\ge X^{\zeta-\zeta/10-o(1)}/K_1
                     \ge X^{\zeta/3}
$$
by the lower bound of §5 and $s\asymp X/(gB)$.
Otherwise take as active primes the odd primes of
$K_1$ outside $d_* Y$. Their product exceeds $X^{\zeta/5}$
since the odd part of $H$ is squarefree and $d_*=X^{o(1)}$.
In the rational weight the factor
$(q-1)(s_0\bar q-1)$ has reciprocal coefficient
$-s_0$, a unit modulo $H$. Thus (7) applies after CRT.
Remove the $1/q$ by partial summation. This gives
a power saving over $RT$ after integration, finishing
the bilinear case.

## 7. The two-prime area

On the extra branch of [Prime Area §§2–7](paired-intact-prime-area.md#2-a-common-selection-and-the-two-prime-sum)
use $p>s>P^+(b)$,
$W=bps$, $p\asymp A$, $s\asymp S$, $b\asymp B$
and $A\ge S$ as there. In particular
$$
 \begin{gathered}
    p\le X^{.2}/g,\quad ps\ge (X/g)^{.352},\quad S\gg X^{.152},\\
    u=.2-G-\log_X A\ge0,\quad v_s=.2-G-\log_X S\ge u,\qquad
                     u+v_s\le.048-1.648G+o(1),\\
        T=AS\tau/H\gg X^{.152},\qquad BT\asymp N .
 \end{gathered}
$$
If a sum is large on this branch, Prime Area returns to
Twisted Slots (7) with cofactor scale $B$ and both marks
present. That step is valid for arbitrary real $\alpha$
after rounding it modulo one to accuracy $X^{-4}$,
as for $\beta$ there. This costs $O(X^{-3})$ in normalized
sum magnitude and negligible errors in the resulting
linear constraints. It used neither size nor denominator
of $l/2^j$ except for the polynomial height in Prime
Area (4). Any prime removed in the descent is at most
$X^{.2}$ as there. Thus §5 here gives (9)
unchanged, with $\xi=\alpha C+\beta/H$ and
$\xi'=-\alpha\varphi(g)$. To obtain the linear estimate
for $\xi$, use pairs in the same $b$-cell from Twisted
Slots (7) by Cauchy on its dense target set. This costs
only a subpower and the initial multiplier is subpower.

Write $b=q n$, $q\asymp R$ the first mark with its
reciprocal multiplicity, and $n\asymp U=B/R$.
Smooth the following cuts inward in log coordinates,
with $a=.0001$ here. Use relative width $\tau X^{-a}$
for the physical product interval and $X^{-a}$ for
the $p,s$ dyads, the individual cutoff on $p$, the
area cutoff on $ps$, $p>s$, and $s>P^+(n)$.
Use smooth monotone transitions with derivatives at
order $k$ bounded by the corresponding inverse width
to that power times a constant depending on $k$.
On the ordering cut keep only $p>(1+X^{-a})s$.
The losses on original rows save a power. For the
physical endpoints count rows. For all other cuts
sum $1/(ps)+1/N$ on the narrow bands as in Prime
Area §2. For $s>P^+(n)$ use instead the third prime
$t=P^+(n)$ at distance $O(s X^{-a})$ below $s$
and sum $1/(pst)+1/N$ over possible triples. Rounding
costs $O(X^{.6}/N)$ since all three primes are at
most $X^{.2}$. The reciprocal mass is
$O(X^{-a}m^{O(1)})$ by integer counting on the strip.
These estimates use the original ordering and distinct
primes.

Apply §6's Cauchy in $(n\text{-cell},q,p,s)$.
For each cell and $q$, the common interval for $ps$
of length $O(\tau AS)$ and its class modulo $H$
give at most $T X^{o(1)}$ integer pairs by divisor
multiplicity. Enlarge the square to integer $p,s$
both units modulo $M=d_*H$, automatic on the original
primes. The same normalization applies with $A$ in
§6 replaced by $B$, and $T$ as here. Again write
$v=(n-n')/H$, $Y=y(n)-y(n')$ on pairs of quotients in
a common cell. We may discard $|Y|<U X^{-\zeta/10}$
and $q\mid nn'$, and for $K_1\ge X^{\zeta/2}$ also
$(Y,K_1)>X^{\zeta/10}$, as in §6.

Split into unit classes $s_0$ of $qps\bmod M$
compatible with $nqps\equiv x\bmod H$. There are
at most $d_*$ of these independently of $q$.
Put $r=s_0\bar q\bmod M$, $z=qps$.
The pair phase is
$$
       \xi Hv z+\xi' Y(q-1)(p-1)(s-1).
$$
On $ps\equiv r\bmod M$, its rational part by (9) is
$$
        \frac{b_0 v s_0+a_0Y(q-1)(p-1)(s-1)}M .
$$
Its real residual is, to a power-small error,
$$
             \frac{z}{M}
                    (\theta v+\theta'Y(1-1/q)).                \tag{12}
$$
Indeed $z\ll X/(gU)$, so this phase has size
$O(X^{.2-h+3\epsilon+o(1)})$ and replacing
$(p-1)(s-1)$ by $ps$ here costs this bound divided
by $S\gg X^{.152}$.

Complete in $p,s$ by ordinary Poisson summation modulo
$M$. For Fourier indices $i,j'$ the complete coefficient
is $1/M^2$ times a Kloosterman sum over $p\bmod M$,
$s=r\bar p\bmod M$ with linear frequencies
$i-b$, $j'-b$, where $b=a_0Y(q-1)$, up to a constant
unit. The bound is
$$
        \ll M^{-3/2} X^{o(1)}(i-b,j'-b,M)^{1/2}
$$
by the additive Weil bound of Prime Area §3 on the odd
squarefree part of $H$ prime to $2d_*$, using trivial
bounds on the remaining modulus of size $X^{o(1)}$.
The accompanying integral has absolute bound
$O(AS\tau)$ by its support. It uses the smooth
weights and (12), with extra phase $-(ip+j's)/M$.

Only $|i|\le X^{u+2a}$ and $|j'|\le X^{v_s+2a}$
are needed. Indeed in log coordinates each derivative
costs at most $O(X^a/\tau)$, including the residual
phase since $3\epsilon<a$. Integration by parts gives
arbitrary power savings outside these limits.
For $i\ne j'$ replace the gcd by $(i-j',M)$.
On the box the sum of these square roots is at most
$$
         X^{u+v_s+4a+o(1)}
$$
by summing first over nonzero differences using the
divisors of $M$. Relative to $T$ the resulting cost
is at most $X^{u+v_s+4a-(h-G)/2+o(1)}$, saving a power.

For $i=j'\ne0$ integrate at fixed $z$ in $\ln p$.
The only varying phase is $-i(p+s)/M$, whose derivative
has magnitude $\gg |i| A X^{-a}/M$ on the support.
Since $A\gg X^{.176(1-G)}$, $A/M\gg X^{.031}$.
Higher derivatives cost $O_j(|i| A/M)$, and derivatives
of weights in this coordinate cost at most $O_j(X^{ja})$
since the physical and product intervals are frozen.
Repeated integration by parts saves arbitrary powers.
For example each iteration costs
$O_j(X^{2a}M/(|i|A))$ by differentiating the inverse
phase derivative. Hence only zero indices remain.

For zero indices with $K_1\ge X^{\zeta/2}$ the complete
coefficient itself saves a power over $1/M$, since
$$
       \frac{M}{(b,M)}\ge \frac{K_1}{(Y,K_1)(q-1)}
                        \gg K_1 X^{-\zeta/10-\epsilon}.
$$
This suffices by the trivial integral bound.

For zero indices with $K_1<X^{\zeta/2}$ open the complete coefficient again.
Fix the unit residue $p_0\bmod M$, so
$s\bmod M=s_0\bar q\bar p_0$. Its rational exponential
is a product of local modulus-one weights in $q$.
In the real integral use coordinates $z,p$ with
measure $dz\,dp/(qp)$. At each fixed $z,p$ the
remaining $q$-phase in (12) has reciprocal coefficient
of size
$$
               \frac{|\theta' Y z|}{M}\ge X^{\zeta/3},
$$
as in §6, and all smooth factors as functions of $q$
have total variation $O(1)$ by monotonicity of each
transition with $s=z/(pq)$. Apply (6) and partial
summation including the weight $1/q$. Integrating in
$z,p$ costs $O(\tau RAS)$, since $z$ has its common
product interval from the row support. The coefficient
normalization and sum over $p_0$ cost at most $1/M$
in total. Summing also over $s_0$ leaves a power saving
over $RT$ as needed.

## 8. The giant prime and Type I

It remains to treat $c<X^{.2+10\delta}/g$,
so $p>X^{.8-10\delta}$ and $p>c,g$. Use
[Twisted Slots §6](paired-intact-twisted-slots.md#6-the-giant-prime-range)
with $K_c=N/c$ and write $c\asymp A=X^a$ with
$a\le.2+10\delta-G+o(1)<.201$. Let
$r_0=\epsilon^2$, $\upsilon=r_0/10^4$.
The two reserved primes are $q\ge X^{r_0}$ and the smaller
$q_0\in[X^{\gamma^2},X^{\gamma/3}]$. In particular
$a\ge r_0-o(1)$. Choose the Vaughan parameter for this dyad as
$$
              U_0=\lfloor X^{.4-a/2-\upsilon}\rfloor,
$$
so $U_0^2/K_c\ll X^{-2\upsilon}$ and
$U_0\tau/H\gg X^{.098}$. Recall $\xi=\alpha C+\beta/H$,
$\xi'=-\alpha\varphi(g)$ so the phase at $p$ is
$(\xi c+\xi' y(c))p$ up to a constant. Accordingly
$F_c=H(\xi c+\xi' y(c))$.

If a sum is large on a contrary sequence, keep a common
Vaughan box with large contribution, as in Twisted Slots §6.
Its inverse statements (10) and (11) remain valid by the
bounds on $U_0$, since only a fixed power saving in
$U_0^2/K_c$ and a fixed power lower bound on $U_0\tau/H$
are required. In Type I or II they read, respectively,
$$
    \|d H^i(\xi c+\xi' y(c))\|\le\lambda_i,\qquad
    \lambda_1=A X^{-.8+o(1)},\quad
    \lambda_2=A X^{-.6+o(1)}/g ,
$$
on $A X^{-o(1)}$ cofactors with a common $d=X^{o(1)}$.
Use the **smaller** mark $q_0\asymp R_0$ in that section's
elimination argument. For $B=A/R_0\gg X^{r_0}$ we get
$$
     \|d' H^i \xi' y(n)\|\le\lambda_i X^{o(1)}
$$
on $B X^{-o(1)}$ retained $n=c/q_0$ with $d'=X^{o(1)}$.
Since $y(n)$ has at most subpower multiplicity, apply the
elementary inverse fact of Twisted Slots §3 on integers
$y(n)\ll B$. We get
$$
         \|d'' H^i \xi'\|\le (R_0/A)\lambda_i X^{o(1)},
                    \qquad d''=X^{o(1)}.
$$
In either case multiply the initial relation for $c$ by $d''$
and substitute the last estimate. Applying the same inverse
fact to the resulting linear constraint on the dense $c$
set gives, for a common positive integer $d_*=X^{o(1)}$,
$$
     d_*H^i\xi=b_0+\theta,\qquad
     d_*H^i\xi'=a_0+\theta',\qquad
     |\theta|+|\theta'|\le
       \begin{cases}
       X^{-.8+\gamma+o(1)}&i=1,\\
       X^{-.6+\gamma+o(1)}/g&i=2.
       \end{cases}                                              \tag{13}
$$
Here $a_0,b_0$ are integers. The lower bound on $|\theta'|$
at small $K_i$ of §5 applies to (13).

Return to the full Type I sum on the dyad $c\asymp A$,
with initial product $w\le U_0^2$, $p=w z$. Write $c=q n$
over first marks with reciprocal multiplicity as in §6.
Again fix $q\asymp R$, $n\asymp A/R$, and set $s=q p$.
All $q$ constraints at fixed $n$ are intervals apart from
the $O(m)$ prime divisors of $n$, which can be ignored at
a power saving. The exact phase is
$$
   \xi n s+\xi' y(n)(q-1)(p-1).
$$
Use the same $s_0\bmod d_*H$ classes at fixed $n$, with
$ns_0\equiv x\bmod H$. Only $w$ prime to $H$ occur.
At fixed $w$, a class is possible just when
$(w,d_*H)\mid s_0$ since $q$ is a unit, and the integral
density in $s$ for the free variable $z$ is
$(w,d_*H)/(q w d_*H)$.

The rational part of (13) gives a weight as in §6 with
$n,y(n)$ replacing $v,Y$. In the real residual ignore the
term independent of $p$ at cost $O(A X^{-.8+\gamma+o(1)})$
per summand. The resulting phase is (11) with the same
replacement, using $\theta,\theta'$ of (13).
The increment per step of $z$ in its class is
$$
        O(w A X^{-.8+\gamma+o(1)})\ll X^{-\upsilon}
$$
by the choice of $U_0$ and $N/(Aw)\gg X^{2\upsilon}$,
so even after the subpower class split the Riemann errors save
a power. The possible logarithm of $z$ and reciprocal logarithm
of $p$ have size and total variation $m^{O(1)}$ both in $s$
at fixed $q$ and in $q$ at fixed $s$.

After exchanging the common $s$ integral and the prime sum,
the reciprocal coefficient has magnitude
$$
           |\lambda|=|\theta'|y(n)s/(d_*H)\le X.
$$
When $K_1<X^{\zeta/2}$ this is
$\ge X^{\zeta-o(1)}/K_1$ by $y(n)\gg n/m$ and §5.
Otherwise discard $(y(n),K_1)>X^{\zeta/10}$ at a power
saving by counting ordinary labels and applying the
preimage bound from §2, since $A/R\gg X^{\gamma^2}$
by the retained second mark. The remaining $n$ give (7)
on the odd primes of $K_1$ outside $d_* y(n)$, exactly
as in §6. The residue $s_0$ is still a unit at all
primes of $H$. Apply (6) and
partial summation. Before this saving the sum for fixed $w$
costs $O((N/w)X^{o(1)})$, since the $s$ interval has
length $O(\tau X/(gn))$, there are at most $d_*$ classes,
and the $1/q$ density sums to $O(1)$ per dyad. The resulting
power saving absorbs divisor weights and harmonic summation
over $w$. This completes Type I.

## 9. Type II and the kernel of reduction

In (13) with $i=2$ put
$$
     K=H/(H,a_0),\qquad k=\log_X K,\qquad
     0\le k\le h-G+o(1).
$$
Return to the whole Type II box, writing $p=a_1 a_2$ with
$a_i\asymp A_i\gg U_0$. Split by $u=(a_1,d_*),v=(a_2,d_*)$
and put $g_0=(uv,d_*),\ D=d_*/g_0$ exactly as in [Twisted
Slots §7](paired-intact-twisted-slots.md#7-the-remaining-real-twist-on-type-ii).
The factors $a_1/u,a_2/v$ are units modulo $DH^2$ since
$D$ divides both $d_*/u$ and $d_*/v$ and we may require
$(a_1a_2,H)=1$. The new rational weight at $w=a_1a_2=uv w'$ is
$$
  \mathbf1_{cw\equiv x\bmod H}
      e\left(\frac{(b_0 c+a_0 y(c))w}{d_*H^2}\right).
$$
On the units $w'\bmod DH^2$ it has coefficients bounded by
$1/\varphi(H)$. Under $w'\mapsto w'(1+DH t)$ the multiplier
on the support is
$$
       e((b_0+a_0 y(c)\bar c)x\bar g_0\,t/H).
$$
Thus on reduction to units modulo $DHK$ all the characters
in the expansion have the same kernel restriction, by taking
$t$ divisible by $K$. After extracting one common representative
they range over the characters modulo $DHK$. At each individual
character only one value of
$$
                          y(c)\bar c\bmod K                    \tag{14}
$$
can contribute, by the full kernel formula above. As in that
proof the common representative is absorbed into the two
coefficient sequences.

Use the smoothed window of Twisted Slots §7 with log-edge
width $\tau X^{-\upsilon}$ instead. Its error before character
expansion saves a power by the same divisor bound. At $Z\asymp X/g$
the Mellin center is now
$$
           \lambda_c=\frac{2\pi Z}{d_*H^2}
                        \left(\theta+\theta'\frac{y(c)}c\right).
$$
Writing $w_*(z)$ for the smooth cutoff of the product
$z=c a_1 a_2$ and taking $Z$ at the left endpoint of the
full physical window in $W$, define
$$
 \widehat w_c(t)=\int w_*(z)\exp(i\lambda_c z/Z)z^{-it}\frac{dz}{z}.
$$
It is $O(\tau)$ by the support.
By (13), $|\lambda_c|\le X^{.4-2h+\gamma+o(1)}$. As there
localize to
$$
     |t|\le T=X^{.4-2h+2\upsilon},\qquad
     |t-\lambda_c|\le X^{.2-h+5\upsilon}.
$$
Indeed after removing linear modulation the order-$j'$ derivatives
in log coordinate cost $O_{j'}(X^{(.2-h+3\upsilon)j'})$, by
the bounds on $|\lambda_c|\tau$, $\sqrt{|\lambda_c|}$ and
the reciprocal edge width. Repeated integration by parts gives
arbitrarily large power savings outside these windows.

For clarity, in this argument each of the two long
polynomials on the dyadic scales $V=A_i/X^{o(1)}$,
after absorbing the common representative, satisfies
$$
 \sum_{\chi\bmod M}\int_{-T}^T
   \left|\sum_{n\asymp V}\alpha_n\chi(n)n^{it}\right|^2dt
   \ll (MTV+V^2m)X^{o(1)},\qquad M=DHK.
$$
Indeed $|\alpha_n|\le X^{o(1)}$. Use character orthogonality
and bound the integral for distinct congruent inputs by
$O(V/|n-n'|)$. One may separate $1/\ln(a_1 a_2)$ first
as in Twisted Slots §6. The remaining polynomial in $c$
has terms of modulus $O(\tau/\varphi(H))$.

If at every $(\chi,t)$ at most $A X^{-s+o(1)}$ cofactors
contribute, the same Mellin inversion and hybrid mean squares
as in Twisted Slots §7 bound the box normalized by $N$ by
$$
       X^{-s+o(1)}
             \prod_{i=1,2}(1+DHK T/A_i)^{1/2}                 \tag{15}
$$
up to the preceding negligible errors. Here
$\log_X(DHK T)=.4-h-G+k+2\upsilon+o(1)$.
Define
$$
                   E=\max(0,a/4-(h+G-k)/2).
$$
The product in (15) costs at most $X^{E+2\upsilon+o(1)}$.
For a single large loss this follows by $A_i\gg U_0$.
The cost of both together has exponent
$.4-h-G+k+2\upsilon-(1-G-a)/2$ up to $o(1)$, which is
$\le E+2\upsilon+o(1)$ as well by $a<.201$ and $k\le h+o(1)$.

## 10. The cofactor polynomial

First suppose $k\ge100\upsilon$. We count the cofactors
at a fixed character using (14).

Discard cofactors $c$ with $(y(c),K)>X^\upsilon$ before
character expansion. There are $O(A X^{-\upsilon/2})$ of
them by the preimage bound and divisor summation as in §3.
We may also require the product of the simple prime factors
of $c$ outside $g$ to be at least $c X^{-\upsilon}$.
Indeed if the part on repeated prime factors exceeds
$X^{\upsilon/2}$, some square $d^2$ with $d>X^{\upsilon/6}$
divides $c$, at cost $O(A X^{-\upsilon/6}+\sqrt A)$.
If the product of simple primes from $g$ exceeds
$X^{\upsilon/2}$, use the divisor bound on $g$. These
discards cost a power in the box before smoothing, since
each cofactor has trivial bound $(N/A)X^{o(1)}$.

Put
$$
                 s=E+10\upsilon .
$$
Then $s\le a/4+11\upsilon$ and $k\ge2s$ at sufficiently
large scales. Indeed for $E>0$ we have
$$
            k-2s=h+G-a/2-20\upsilon>.043.
$$
For each remaining $c$ there is a factorization $c=b n$
where $b$ uses only simple primes outside $g$, with either
$$
  b\text{ prime},\quad b\ge X^s,\qquad\text{or}\qquad
                       X^s\le b\le X^{k-s}.                   \tag{16}
$$
If a usable prime has the required size we are done.
Otherwise when $k\ge3s$ multiply usable primes to the
first crossing of $X^s$. This is possible since
$a-\upsilon\ge s+o(1)$.

If $k<3s$, then $E>0$ and there are at most four usable
primes above $X^{k-2s}$ by the $.043$ bound and $a<.201$.
When there are any such primes, take the largest one and
adjoin primes at most $X^{k-2s}$ until crossing $X^s$.
A crossing gives (16). If it fails, the largest prime has
size at most $X^{s-r_0}$ because the small primes include
$q\ge X^{r_0}$. The total usable product would then be
at most $X^{4s-3r_0}<X^{a-\upsilon}$, impossible. When
there is no such large prime, start at the empty product and
adjoin usable primes to the first crossing.

Fix the target in (14), a dyadic $b\asymp B_1$ in (16)
and $n\asymp A/B_1$. Since $(y(n),K)\le X^\upsilon$,
condition (14) forces
$$
                  \varphi(b)\equiv z b\pmod {K'},
              \qquad K'=K/(K,y(n))\ge K X^{-\upsilon}
$$
for a single $z$ if solvable. When $b$ is prime this leaves
at most $O(1+B_1/K')$ choices, by $\varphi(b)=b-1$.
In the second case all the fractions $\varphi(b)/b$
are distinct. Indeed the largest prime of a squarefree $b$
survives in the reduced denominator, and one can remove
its known factor and repeat. Distinct such fractions in
$[0,1]$ are at distance $\gg K'/B_1^2$ by the congruence.
There are therefore $O(1+B_1^2/K')$ choices.
In either case the total after summing over the dyads
and $n$ is at most $A X^{-s+\upsilon+o(1)}$.
Use (15) with this saving, which exceeds the loss there.

### Small kernels

For $k<100\upsilon$ we have $E=0$
in (15) and in fact $DHKT\ll X^{.257}$ while
$A_i\gg X^{.299}$, so **any** fixed power saving in the
cofactor polynomial suffices.

In that polynomial use all $|t|\le T$ without the
cofactor-dependent localization, since the tails outside
this common range alone are already negligible.
We require a power saving over $\tau A/\varphi(H)$ in
$$
      \sum_c e(-\xi' y(c)) a_{c,\chi} c^{it}\widehat w_c(t).
$$
Here $\chi$ includes the common representative, and
$a_{c,\chi}$ is the coefficient of the rational weight
in §9. Write $c=q n$ again with the first mark.
Except for the negligible divisors of $n$, the $q$ range
at fixed $n$ is an interval and the weight is constant.
In the coefficient formula change $w'$ to $\bar q w'$
on the units modulo $DH^2$. Then its support condition is
$nuv w'\equiv x\bmod H$, independent of $q$. The summand
gains a factor $\chi(q)$. Its remaining exponential is
$$
     e\left(
        \frac{(b_0 n+a_0(1-\bar q)y(n))uv w'}{d_* H^2}
       \right).
$$
The denominator after canceling $(uv,d_*)$ divides $DH^2$.
This and the character are products of local periodic
weights of the type in (6). In $e(-\xi' y(c))$ the
rational part likewise gives a local weight, while the
remaining phase is $O(|\theta'|A/H^2)$, power small.

Open the defining integral of $\widehat w_c(t)$. At
fixed integration point $z\asymp X/g$, the remaining
$q$-dependence in the exponential is exactly $e(\lambda/q)$
with
$$
          |\lambda|=\frac{z\,|\theta'|\,y(n)}{d_* H^2 n}
            \le X.
$$
At $K_2<X^{\zeta/2}$ this is at least
$X^{\zeta-o(1)}/K_2$ by §5 and $y(n)\gg n/m$.
At $K_2\ge X^{\zeta/2}$ first discard
$(y(n),K_2)>X^{\zeta/10}$ by the preimage argument of
§8 applied directly in the cofactor polynomial. This
saves a power using only the trivial coefficient and
Mellin bounds. The odd primes $\ell\mid H$ with
$\ell\parallel a_0$ have product at least
$K_2/(64 K^2)$ since $K=H/(H,a_0)$ and $v_2(H)\le3$.
Take just those outside $d_* y(n)$, still of product
at least $X^{\zeta/5}$.
On each such prime the reciprocal coefficient of the
rational weight is nonzero modulo $\ell$, since $uv w'$
is a unit modulo $H$. The additive terms depend only
on $q\bmod\ell$ since $\ell\parallel a_0$, and the
remaining local character is modulo $\ell^2$. Thus (7)
applies.

In either case apply (6) with the
given $q^{it}$. Sum over $n$ and the $O(m)$ dyads,
pay the log support $\ll\tau$ of the integral, and sum
over $w'$ with the coefficient normalization. The latter
sum costs precisely $1/\varphi(H)$ by the fixed unit
class. We have the claimed power saving, so (15)
completes Type II for small $K$ as well.
Combining the three branches proves (1).

## 11. Records and adaptive binary observations

Recall the allowed record $\mathcal R$ of Twisted Slots §1.
It consists of $r\bmod D$ and, for each prime $q\le Y$,
the full valuations at $q$ of up to $h_q$ integer affine
forms of $r$, with $v_q(0)=\infty$. Assume
$$
 \ln(2D)+\ln(2Y)+\sum_{q\le Y}h_q\,\frac{\ln q}q=o(m).
$$
Take $|B_R(r)|\le1$ with Fourier coefficient sum $X^{o(1)}$
on arbitrary real row frequencies, uniformly over records.
Use [Interior Pair §9](paired-intact-interior-pair.md#9-the-record-expansion)
with size parameter $o(m)$ tending to infinity and
dominating this log budget by a factor tending to infinity.
A bounded table of $\mathcal R$ with any further arguments,
here $r,z$, expands into terms on row progressions with
total absolute weight $X^{o(1)}$ and row mean absolute
error $o(1)$. Each term uses a fixed candidate record.
Assign zero on impossible candidates.

Apply the expansion to $B_R(r)e(\alpha_R T(z))$. Each
progression indicator has a row character expansion
with coefficient sum one. Apply (1) on $\mathcal S$
and pay the error and the excluded mass using the original
bounded test. Send $\eta$ to zero for the conclusion in
§1. Fixed $\eta$ allows the larger Fourier coefficient sum
$X^{\sigma/2}$ with the same extra $\eta$. In particular
choosing maximizing frequencies and compensating phases
at each record gives
$$
 \mathbb E\sup_{\alpha,\beta}
 \left|\mathbb E_r[\mathbf1_I(r)\mathbf1_{\mathcal P_2}
             e(\alpha T(z)+\beta r)\mid\mathcal R]\right|=o(1)
$$
over the admissible frequencies. Removing
$\mathbf1_{\mathcal P_2}$ again gives $.000109+o(1)$.

### Separated and consecutive digits

For arbitrary integers $a_R,b_R$ consider the signed integer
$$
                Z=\pm T(z)+a_{\mathcal R}r+b_{\mathcal R}.
$$
At $s$ distinct positions $j$ in
$[\zeta m,(1-G-\zeta)m]$ ask the binary queries
$$
              \mathbf1_{\{\{2^{-j}Z-\lambda\}\in[1/2,1)\}}.
$$
Thus $\lambda=0$ reads the $j$th digit counting from the
right starting at one. The position and real rotation
$\lambda$ at every step may depend on the record and all
previous answers. The signed integer is fixed throughout
this procedure at each row.

For $s=o(m)$ the joint law of the record and answers
is within $.000109+o(1)$ in total variation of the
product of the record law and uniform independent answers.
On the submeasure $\mathbf1_{\mathcal P_2}$ the error
is $o(1)$, using its record marginal and original row
normalization. For $s\le c m$ with sufficiently small
$c=c(\zeta,\eta)>0$ these conclusions hold with an
extra $\eta$. All bounds are uniform in the rules.

To prove this, take a fixed record and answer string,
with its prescribed rotations. For a function $f$ on
$[0,K)\cap\mathbb Z$ put
$$
 A_K^*(f)=\sup_{0\le u\le1,\ J\ \text{interval}}\sum_{l=0}^{K-1}
   \left|K^{-1}\sum_{n\in J\cap[0,K)}
                     f(n)e(-(l+u)n/K)\right|.
$$
Construct the indicator of this answer string as a
function of $Z$, in increasing order of queried positions.
Appending a new half-period gate at $j>i$ takes a
function $f$ of period $K=2^i$ to a function $g$
of period $DK$ with $D=2^{j-i}$. We have
$$
              A_{DK}^*(g)\ll (1+\ln D) A_K^*(f).
$$
Indeed intersect the new gate with the testing interval
in $[0,DK)$. The result is the union of at most two
intervals. Split each into full blocks of length $K$
and up to two partial blocks.

On the full blocks the function is $f(n)I(a)$ at
$n+aK$ with $I$ a block-index interval indicator.
The transform at $(v+Dl+u)/(DK)$, $0\le v<D$,
splits into normalized transforms of $I$ at $(v+u)/D$
and of $f$ at $(l+(v+u)/D)/K$. Summing over $l$ then
$v$ gives the bound by the ordinary geometric sum
estimate. For a single partial block, restrict $f$ to
its subinterval and use the same calculation, with
block-index transform of modulus $1/D$.

Starting at $K=1$, the Fourier coefficient sum of one
answer string at positions $j_1<\cdots<j_s$ is thus
at most
$$
 \prod_{i=1}^s C'(1+j_i-j_{i-1})\le(C'(1+m/s))^s,\qquad j_0=0.
$$
Its mean is exactly $2^{-s}$ and every nonconstant
frequency is odd at one of the tested denominators.
Indeed each centered gate changes sign under translation
by $2^{j-1}$. In a nonempty product of centered gates
the largest tested position in that product gives this
same sign change.

Now take an arbitrary bounded test of record and answers
and subtract its average over uniform independent answers
at each record. Use the record expansion once on this
centered test, with $Z$ evaluated at each candidate
record via the free row arguments. At each fixed record
expand the $2^s$ strings as above. Every constant term
cancels and the affine correction in $Z$ gives just
an additional row frequency and a constant phase.

Choose $c$ small enough that $(2C'(1+m/s))^s\le X^{\sigma/2}$
for $1\le s\le c m$. Equation (1) then gives $o(1)$
on $\mathcal S$. For indicator tests the excluded rows
cost at most their mass. This proves the claims by taking
$\eta$ arbitrarily small for $s=o(m)$.

### How many inputs need reduced depth?

At any fixed start consider $m$ consecutive addresses
in any one column and write $g_j=(z_*+j,d_0)$. At most
$\lfloor h/\nu\rfloor$ of them can satisfy $g_j>X^\nu$
for any fixed $\nu>0$ and all large scales.
Indeed were there $k=\lfloor h/\nu\rfloor+1$ such
indices, their product of gcds would be at most
$$
           d_0\prod_{a<b}|j_a-j_b|\le d_0 m^{k(k-1)/2}.
$$
For each prime take one largest valuation, bounded by
its valuation in $d_0$, and charge every other valuation
to the corresponding pairwise difference. This upper
bound is $X^{h+o(1)}$, contradicting $X^{k\nu}$.
For the two columns at opposite ends of the short step,
the gcds have identical odd parts and differ by at most
a factor two. The same bound therefore holds for their
combined exceptional indices by inserting a harmless
$2^k$ factor in the argument.

Consequently, in all four columns simultaneously, all
but at most $2\lfloor 2h/\nu\rfloor$ of the $m$ depths
at **each** physical start have arbitrary odd harmonic
estimates at every observation position from $\nu m$
through $(1-\nu)m$, where $0<\nu<.04$. Use the preceding
count with threshold $\nu/2$ and §1 with $\zeta=\nu/2$.
Here simultaneously means separate single-input estimates
with uniform bounds. It does not assert joint equidistribution
of several addresses.

## 12. Including the smooth inputs

For every $0<\zeta<.04$ and $\delta_0>0$, on the rows
of §1 without the prime-factor restriction, there is a
common set $\mathcal S_0$ of mass $\ge1-\delta_0$
and a constant $c=c(\zeta,\delta_0)>0$ such that
$$
 \sup_{\substack{
          \zeta\le j/m\le J_G,\ l\ \mathrm{odd}\\
          I\ \mathrm{interval},\ \operatorname{den}(\theta)\le X^c}}
 \left|\mathbb E_r\mathbf1_{\mathcal S_0}(r)\mathbf1_I(r)
             e(lV(z)/2^j+\theta r)\right|
             \ll_{\zeta,\delta_0} X^{-c},
 \qquad J_G=\max\left\{\tfrac14,\tfrac8{35}+\tfrac47G\right\}.
                                                               \tag{17}
$$
Here $\theta$ is rational. In particular the full record bound
(1) in [Four factors](paired-intact-halasz.md) holds for
every odd $l$ throughout this range. The adaptive digit
conclusions of §11 hold for $Z=\pm V(z)+b_{\mathcal R}$
throughout this range with $.000109$ replaced by zero.
Indeed in the record expansion every progression modulus
is $X^{o(1)}$, so (17) applies to every resulting twist.
Pay $\delta_0$ on the excluded rows using the original test,
then send $\delta_0$ to zero in the sublinear case.
The frequencies in the record estimate may themselves
depend on the record, as at the beginning of §11.
An extension to affine terms appears at the end of this section.

### The partition

Take $Q=2^j$. Use the bilinear and giant branches of (1)
on $p>X^{.2}/g$, with parameters chosen to fit
$\zeta\le j/m\le J_G<.312$. An equality at the cutoff
costs $o(1)$ by one divisibility count. Both strides are
admissible in the arguments below. They need only the
size and prime support of $d_0$, its squarefree odd part,
and $v_2(d_0)\le3$. On the two-prime branch of
[Smooth Slots §4](paired-intact-smooth-slots.md#4-two-prime-factors-below-the-progression-threshold)
extend the removal of its event (3) through $G\le.017$
as in Four factors §2. In this case $J_G=1/4$.
Reduce $l$ modulo $Q$ to retain polynomial height.
Throughout $Q\le X^{.251}$ the proof there uses only the
first tolerance $\Delta=H/Z^2$ and the two counts for
$Q\le X^{.49}$. Both require just that the reduced denominator
of $\alpha_1$ be $Q X^{-o(1)}$, valid for every odd $l$.
In the short-denominator count choose the fixed exponent
of the power of two below $\zeta/2$, as in Twisted Slots §5.
Equivalently apply §3 above since the exact congruence has
modulus at least $X^{\zeta/2}$ and the smaller mark, preimage
bound and required cell length remain available.
The preliminary restrictions are independent of $j,l,I,\theta$.
Thus its contradiction argument gives a uniform power on
a common selection, still allowing arbitrary real twists here.

Use the partition and selections of Four factors §2 on all
remaining rows, throughout $\zeta\le j/m\le J_G$. Take
$\epsilon<\min(\eta^2,\zeta/10)$ in its notation.
Additionally require a simple prime in
$[X^{\epsilon^2},X^\epsilon]$, simplicity above
$X^{\epsilon^2}/2$, and
$$
   \omega(W),\quad \nu(W),\quad
                  \max_{p\mid W}\nu(p-1)\le (\ln m)^2 ,
          \qquad \nu=v_2 .
$$
The first two extra exclusions together cost
$O(1/\ln(1/\epsilon))+o(1)$ by the reciprocal prime
sum, second moment on the progression and square divisor
bound. The remaining conditions cost $o(1)$ by first
moments. Indeed on this branch every prime is at most
$X^{.2}$, and the sum of reciprocals over integers of
that size congruent to $1\bmod 2^{\lfloor(\ln m)^2\rfloor}$
is $o(1)$ after omitting one. The valuation at two is
immediate by a progression count or coprimality with $H$.
These conditions ensure
$\nu(U),\nu(\varphi(gU))=o(m)$ for every $U\mid W$,
using also $\nu(\varphi(g))=o(m)$ as in Four factors.
They separate at fixed color pattern since the small primes
stay together and the number above $X^\epsilon$ is fixed.
With $a_*=1-G$ exclude the band of prime exponents
within $100\eta$ of $a_*/7$, at cost $O(\eta)+o(1)$.
Make this exclusion on all the remaining rows, and
refine the fixed color and bin pattern at all thresholds,
including this band and the endpoints of (3) of Smooth
Slots when that exclusion applies. Choose parameters
successively as in Four factors to keep the total
excluded mass below $\delta_0$.

For $8/35+4G/7<j/m\le1/4$ use the partition of
Four factors §2.
On its four-mark branch Four factors §§3–6 give a power saving
before record expansion, uniformly for odd $l$ since the
only use of $l$ is the two-coordinate Fourier norm. In
§6 refining the factor classes modulo $Hd$ for the row
twist of denominator $d$ costs at most $d^2$, absorbed
for sufficiently small $c$.

For $j/m\le8/35+4G/7$ use the crossing of
[Smooth Slots §6](paired-intact-smooth-slots.md#6-ordering-the-remaining-prime-factors).
The top three prime exponents sum to at most
$4a_*/7-.005$ as there since our two-prime removal
includes theirs. Place the primes of exponent above
$a_*/7$ first, in decreasing bin order, then those
of exponent between $\epsilon$ and $a_*/7$ in fixed
order. Stop when the sum of lower endpoints reaches
$3a_*/7+10\eta$, possible by the small-part cap.

If the last prime is above the band the crossing uses
at most three primes, by their lower endpoints. If it
is below, its exponent is at most $a_*/7-100\eta$.
Thus the crossing sum is at most $4a_*/7-10\eta$ in
either case. The sum of actual exponents differs from
this lower-endpoint sum by less than $\eta$.

### Power saving in every ordinary rank case

Write $W=A U$ with the chosen factor $A$ consisting of
the primes selected by the crossing or the subset rule.
We have
$$
       \min(A,U)\gg X^{.2-G+8\eta} Q,\qquad (A,gU)=1 .
$$
In $U$ mark the smallest prime $p$ in the required tiny
band and write $U=p b_0$. Split into dyadic ranges
$p\asymp P_1$, $b_0\asymp B_*$, $A\asymp A_0$,
$U\asymp U_0=P_1B_*$. We apply (10) of Four factors §5
with this one mark. Thus at valuation $b=\nu(p-1)=o(m)$
the normalized marked sum is
$$
 Z_1=P_1^{-1}\sum_p\chi_o(p)e(t\ln p)
       \chi_1(p)\chi_2((p-1)/2^b)
$$
over **integers** in $[P_1,2P_1)$ with prescribed valuation.
For some $\delta_\epsilon>0$ we have
$|Z_1|\ll_\epsilon X^{-\delta_\epsilon}$ uniformly for
$|t|\le1/\tau$ when the conductor of $\chi_2$ exceeds
$X^{\zeta/2}$.

Indeed write $p=1+2^b u$, $L=P_1/2^b$, and let $I_1,I_2$
be dyadic conductor exponents of $\chi_1,\chi_2$.
Use $s=\lceil10/\epsilon^2\rceil$ or one larger so that
$I_1-(s+1)b\ne I_2$. Put
$$
 E=\max(I_1-(s+1)b,I_2),\qquad
 a_0=\lfloor(E-\epsilon^2m/4)/s\rfloor .
$$
Then $a_0\gg_\epsilon m$, $a_0/m\le.032\epsilon^2$.
Split the odd part of $H$ into $s$ coprime factors
$d_i\le X^{.05\epsilon^2}$ by greedy packing and padding
by ones, possible since the prime factors have size
$X^{o(1)}$ and $h<.145$. Take $s$ successive differences
with shifts
$$
         h_i=2^{a_0}d_i v_i,\qquad
            1\le v_i\le R=\lfloor X^{.1\epsilon^2}\rfloor .
$$
All shifts are at most $X^{.19\epsilon^2}=o(L)$.
At each step average translates with this step and
apply Cauchy, dropping the periodic local factor of
$\chi_o$ at $d_i$ before expanding the square. All
previous translates of this factor still have period
$d_i$. Thus each normalized square is bounded by
$O(R^{-1})$ plus a constant times the mean absolute
differenced sums normalized by $L$. Jensen gives the
same bound for $|Z_1|^{2^s}$ with the final difference
and constants depending on $s$. The real phase now
has variation $O_s(|t|\prod_i(h_i/L))=o(1)$ by integrating
its derivative, so partial summation removes it.

Put
$$
 D'=E-sa_0-\sum_i \nu(v_i)-\nu(s!).
$$
Except on a proportion $O_s(X^{-.12\epsilon^2})$
one has $D'>.1\epsilon^2m$, by summing over the
$O_s(m^s)$ valuation tuples at cost at most
$2^{-\sum\nu(v_i)}$ each. On the good set the final
dyadic product is periodic modulo $2^{D'}$ with
opposite values half a period apart.

To verify this, for an odd unit $w$ form the multiplicative
difference of order $s+1$,
$$
 \prod_{T\subseteq\{1,\ldots,s+1\}}
        \left(w+\sum_{i\in T}k_i\right)^{(-1)^{s+1-|T|}},
$$
where each $\nu(k_i)\gg_\epsilon m$. Its difference from
one has valuation exactly $\sum_i\nu(k_i)+\nu(s!)$.
Indeed each nonconstant term of the power series contains
all shifts since setting any shift to zero gives one.
The coefficient of their product is $(-1)^s s!w^{-s-1}$
by taking the formal logarithm. All other coefficients
are dyadically integral, proving the valuation.
Use $w=u$ with shifts $h_i$ then $2^{D'}$ or $2^{D'-1}$,
and $w=p$ with all shifts multiplied by $2^b$. The
strict maximum in $E$ gives the period and the sign
change since a primitive character of conductor $2^J$,
$J>2$, sends $1+2^{J-1}$ to $-1$.
Thus each interval sum costs
$O(2^{D'})\ll X^{.25\epsilon^2+o(1)}$. Dividing by
$L\ge X^{\epsilon^2-o(1)}$ and taking the successive
square roots proves the marked sum bound.

The low conductor exception for $\chi_2$ costs
$X^{-\zeta/2+o(1)}$ as a fraction. For each fixed $\chi_2$
the $\tau$-weighted integrated mean square of $Z_0$ from
Four factors §5 costs
$X^{o(1)}(B_*^{-1}+\tau/(HQ))\ll X^{o(1)}\tau/(HQ)$,
by the same orthogonality and harmonic summation.
Consequently the collision count on $U$ is
$$
    E_U\ll X^{-\min(2\delta_\epsilon,\zeta/2)+o(1)}
                         \tau U_0^2/(HQ).
$$
On $A$ the first residue alone gives
$O(\tau A_0^2/(HQ))$. The two-coordinate norm
$QX^{o(1)}$ and the bounded incidence of cells in
Four factors §6 yield a power saving against
$N\asymp\tau A_0 U_0/H$. The twist cost $d^2$
and all subdivisions are absorbed for sufficiently
small $c$. This proves (17).

### Affine corrections preserving the first Fourier coordinate

There is a useful extension of (17) to
$$
              V(z)+a r,\qquad v_2(CH+a)=o(m),\qquad a\in\mathbb Z .
$$
Here and below the little-oh budget may be prescribed by
any fixed function. The selection is unchanged. On the
largest-prime and two-prime branches the row twist already
was arbitrary. On each remaining factorization write
$H=2^v H_o$ with $H_o$ odd, $v\le3$. Substituting
$r=(A U-x)/H$ gives the kernel up to a constant
$$
        e\left(\frac{l(CH+a)AU}{HQ}
                      -\frac{l\varphi(gU)\varphi(A)}Q\right).
$$
By CRT the odd-denominator part is constant since
$AU\equiv x\bmod H$. Use first coordinates $A,U$ modulo
$2^v Q$ and totient coordinates modulo $Q$. The first
Fourier matrix has norm
$\sqrt{2^v Q\,(CH+a,2^v Q)}$ for counting measure by
orthogonality. The second has norm $\sqrt Q$. Thus the
two-coordinate bound $Q X^{o(1)}$ persists, and the
collision counts can only decrease with the finer first
coordinate. This proves the extension.

Consequently each binary query in §11 on the range of
(17) may use a different integer
$$
        Z_j=l_j V(z)+a_j r+b_j,\qquad l_j\text{ odd},
        \qquad v_j=v_2(l_j CH+a_j)=o(m).
$$
Choose the coefficients and rotations adaptively. Require
along each path that the positions $j$ are distinct and
the adjusted positions $j-v_j$ are distinct. With at most
$t$ different pairs $(l_j,a_j)$ along any path, the
joint total variation error on the full rows tends to
zero provided
$$
                   s\ln(2+t m/s)=o(m)
$$
for $s\ge1$ queries. This includes $s=o(m)$ for bounded
$t$ and $s=o(m/\ln m)$ without any restriction on $t$.
As in §11, allowing a small fixed extra error permits
replacing the $o(m)$ budget for $s\ln(2+t m/s)$ by
a sufficiently small fixed multiple of $m$.

Indeed absorb $b_j$ into the rotations and group a fixed
answer string by the distinct pairs. By §11 the product
of Fourier coefficient sums is at most
$(C'(1+t m/s))^s$ by the arithmetic-geometric mean
inequality. For each nonconstant term let $J$ be the
largest reduced position among the chosen nonconstant
frequencies. By the sign-change argument in §11 these
positions form a subset $S$ of the original probes.
The term is a character with phase
$$
   \frac{k V(z)+A' r}{2^J},\qquad
   (k,A')=\sum_{j\in S} u_j\,2^{J-j}(l_j,a_j),\quad u_j\text{ odd}.
$$
Then $k$ is odd. Take $a\equiv A'\bar k\bmod 2^J$.
The least valuation in $k CH+A'$ is attained uniquely
at the largest adjusted position in $S$. Hence
$$
          v_2(CH+a)=J-\max_{j\in S}(j-v_j)\le v_J=o(m),
$$
since this valuation is below $J$. The affine extension
of (17) applies. The product of the constant terms is
$2^{-s}$, so the proof of §11 now applies verbatim.

On the wider range of §1 the same extension of the digit
argument allows arbitrary $a_j$ and needs only distinct
ordinary positions, with the stated $.000109+o(1)$ error
for the full row set. Indeed (1) already allows the
resulting arbitrary linear twist. This remains a theorem
for a single input throughout.
