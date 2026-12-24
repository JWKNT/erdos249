# A fixed signed distance between strict returns

In [the gap walk](chen-gap-walk.md) one may replace $B^C$ in
the signed distance bound by an **absolute constant** if the
rounding requirement is dropped. More generally take any integer
$1\le F\le B$. Requiring $\operatorname{dist}(T,2\mathbb Z)\le1/F$
gives signed distance $1\le d\le C F^{2k+2}$ for at most $2k$
disjoint edges, with $C,k$ absolute. For fixed $F$, some single
positive distance works at all large scales with bounded support
depending only on $F$. All other requirements in (2) there remain,
including the strict levels, real lower bound and odd pairing.

In particular, taking $F$ to infinity arbitrarily slowly gives
arbitrarily slow growth of the upper bound on the distance.
For any prescribed $w(X)\to\infty$ one may take
$F=\lfloor\min(B,w(X)^{1/(2k+3)})\rfloor$ and obtain
$d\le w(X)$ with vanishing tolerance. This is an upper bound.
It does not imply that the chosen distances tend to infinity.

## 1. Setup

Keep the notation of [Sections 2–4](chen-gap-walk.md#2-a-family-of-strict-pairs),
with $L=\ln X$, $B=\ln L$, $Y=B^a$ for any fixed $a\ge20$ and the prime
$\ell\equiv3\pmod4$ in $(Y,2Y)$. Write
$$
 u=d_0\prod_{i\le j}z_i,\qquad C_* =\varphi(c)/G,\qquad
 b_*=\varphi(u)/G,\qquad A_*=2C_*u+cb_*,\qquad H=A_*t-cb_*.
$$
Here $d_0=2\ell d_1$ and $C_*$ is a product of rough residuals.
Likewise $b_*$ is a product of rough residuals times
$(\ell-1)\prod_{i\le j}(z_i-1)$. Every prime factor of a rough
residual exceeds $L^{100}$.

Primes on symbols denote the second tuple. Use $g=(H,H')$
and the [fixed determinant](chen-variable.md#3-a-fixed-determinant-and-its-zero-set)
$$
 \mathcal R=2C_*(1+1/c)-2C_*ub_*/A_*,\qquad
 D_0=(cA_*)(c'A_*')(\mathcal R-\mathcal R').
$$
After the fixed power deletions of the gap walk we have
$D_0\ne0$, $g\mid D_0$, $4\Vert g$. The gap has step $E/g$ with
$$
 E=cutH'-c'u't'H=A_0tt'-B_0t+C_2t',\qquad
 B_0=cuc'b_*',\quad C_2=c'u'cb_*.
$$
Use the same hierarchy of powers, $T_{\min},\delta$ as in
[Section 4.1 there](chen-gap-walk.md#41-reduction-to-almost-integral-steps).
In particular $t,t'\ge T_{\min}$, a fixed power of $X$,
$|D_0|\le T_{\min}^{.001}$, and the line length is
$O(V)$ where
$$
 V=Xg/(GHH')\asymp XGg/(cuc'u'tt'),\qquad V\ge X^\delta.
$$

Let $\mathbb E_*$ denote the sum over the two tuples **before**
$t,t'$ with weights $1/(\mathfrak P^2cuc'u')$. This has mass
$O(1)$. As in
[the uniform divisor average](chen-bounded-sums.md#4-a-uniform-divisor-average),
we can condition on the allocations and majorize by independent
reciprocal choices of ordinary slot primes, $\ell$ and auxiliary
primes. The coprimality filters have bounded cost uniformly in
the allocations, the $(s!)^2$ representations per multiplier pair
are constant, and each auxiliary range has reciprocal mass $O(1)$.
We keep $D_0\ne0$ whenever needed.

## 2. Averaging the fixed determinant and the step coefficient

For fixed $A>0$ and nonzero integer $D$ write
$$
 S_A(D)=\prod_{r\mid D,\ r>8}(1+A/r),\qquad
 D_*=D_0 c C_* u b_* c' C_*' u' b_*',
$$
with products over primes. We claim
$$
                \mathbb E_* S_A(D_*)\ll_A 1 .                 \tag{1}
$$
This gives every fixed positive moment by increasing $A$.

All products to which we apply $S_A$ have $\ln(2|D|)=O(L)$.
Primes $r>L^2$ therefore cost $1+o(1)$ uniformly.
In the remaining expansion truncate squarefree divisors at
$X^\xi$ for any fixed $\xi>0$, with error $o(1)$ uniformly.
Indeed even without the condition $d\mid D$,
$$
 \sum_{\substack{d>X^\xi\ \mathrm{squarefree}\\P^+(d)\le L^2}}
      \frac{A^{\omega(d)}}d
 \le X^{-\xi/B}\prod_{r\le L^2}(1+A r^{-1+1/B})
 \ll_A X^{-\xi/B} B^{O_A(1)} .
$$
Thus for a bounded number of independent reciprocal prime
variables on fixed power scales, if $r\mid D$ requires a
condition of relative size $O(1/r)$ among unit residues at
every $8<r\le L^2$ outside a fixed set of primes, the product
on those good primes has bounded mean. For each retained $d$,
CRT gives relative size $O(1)^{\omega(d)}/d$, and
Brun–Titchmarsh on dyadic intervals gives the same upper bound
up to a constant in reciprocal weight. Here take $\xi$ below
half the smallest power exponent. The resulting sum is bounded
by $\prod_r(1+O_A(1/r^2))$. This argument also permits extra
congruences at a coprime modulus if the combined modulus
is still below the square root of the lower endpoint. Include
the fraction of allowed unit classes at that modulus. For the
truncation error use the bound for the extra congruences alone.

First consider the factors of $D_*$ other than $D_0$. At primes
through $L^2$ they involve only $\ell,\ell-1,z_i,z_i-1$ and
their primed counterparts. For $z_i-1$ use the preceding
expansion with the class $1\bmod r$. The prime $\ell$ itself
costs a bounded factor. For $\ell-1$ truncate the expansion
instead at $Y^{1/3}$. Brun–Titchmarsh gives reciprocal probability
$\ll1/\varphi(d)$ for $d\mid \ell-1$ through this range,
even after normalizing the prime mass $\asymp1/\ln Y$.
The tail costs $Y^{-1/3+o(1)}$ pointwise by
$(1+A)^{\omega(\ell-1)}=Y^{o(1)}$. This proves bounded moments
for all these factors by Hölder.

For $D_0$, condition on everything except $z=z_j,z'=z'_j$.
Write $u=u_0z$, $b_*=b_0(z-1)$ and similarly on the other
side. Exclude primes dividing
$cC_*u_0 b_0 c'C_*'u'_0 b'_0$, already covered. Modulo any
other prime $8<r\le L^2$, $D_0$ is a nonzero polynomial of
bounded total degree in $z,z'$. Its coefficient of $z^2$ is
$$
            -2cc'C_*u_0 b_0 A_*'(z'),
$$
with $A_*'(0)=-c'b'_0$ a unit. Thus the fraction of unit
pairs with $r\mid D_0$ is $O(1/r)$ by the polynomial root
bound. The preceding expansion gives bounded moments on these
primes uniformly in the conditioning. This proves (1).
In particular the divisor sum
$\sum_{m\mid |D_0|}m/\varphi(m)^2$ has every fixed moment bounded,
by the Euler product.

For every positive integer $Q$ and fixed $\epsilon>0$ we also have
$$
                  \mathbb E_* (Q,B_0)\ll_\epsilon Q^\epsilon.      \tag{2}
$$
We refine [the slot calculation](chen-bounded-sums.md#4-a-uniform-divisor-average)
for $B_0=cuc'b_*'$. Each ordinary slot contributes
only one of its prime or its rough residual.
The prime in that slot has the form $1+2u_i v$,
where $u_i\le e^{6s}$ and $v$ has no prime factors through
$L^{100}$. Its range is $[R,R^2]$ with $R=X^{\epsilon_0/s}$.
The [slot mass](chen-short.md#1-a-larger-pool-of-primes) is
$\gg1/(Bu_i)$.
For $l>1$ dividing a residual, necessarily $l>L^{100}$.
If $l\le R^{1/3}$, Brun–Titchmarsh on dyadic intervals
with modulus $2u_i l$ gives reciprocal probability
$$
              \ll Bu_i/\varphi(2u_i l)=l^{-1+o(1)}.
$$
Indeed $u_i/\varphi(u_i)\ll B$ and $B^2=l^{o(1)}$.
For larger $l$ the integer harmonic sum gives $O(BL/l)$,
again $l^{-1+o(1)}$. For $l$ dividing the slot prime
itself the bound is $O(B e^{6s}/l)$ and $l\ge R$, which
suffices as well. When assigning a product $m_1$ to these
slots, the number of choices is at most
$(O(s))^{\Omega(m_1)}\le m_1^{o(1)}$ since each prime
factor exceeds $L^{100}$.

For the extra primes, the reciprocal probability of a
nontrivial divisor $l$ of $\ell$ is $O((\ln Y)/l)$ with
$l>Y$. For $l\mid\ell'-1$ the preceding Brun–Titchmarsh
bound gives $O(1/\varphi(l))$ for $l\le Y^{1/3}$. For
larger $l\le2Y$ count integers, giving $O((\ln Y)/l)$.
For $z_i,z_i'-1$ the same bounds hold with fixed-power
ranges, using the lower endpoint in place of $Y$ and the
integer harmonic sum $O(L/l)$ for large divisors of $z_i'-1$.
Thus for each of these boundedly many slots the estimate
is $O_\epsilon(l^{-1+\epsilon})$.
Splitting a divisor $m$ between the ordinary part and these
slots costs $O_\epsilon(m^\epsilon)$ choices by the fixed-order
divisor bound. These assignments allow prime powers split
between several factors. Hence, taking smaller exponents in
the preceding estimates,
$\mathbb E_*\mathbf1_{m\mid B_0}\ll_\epsilon m^{-1+\epsilon/2}$,
absorbing the fixed factor two. Sum with weights $m$ over
$m\mid Q$ and use $\tau(Q)\ll_\epsilon Q^{\epsilon/2}$ to obtain (2).

## 3. Averaging the line sieve conditional on divisibility

Let $\Pi$ be the product of the slopes and all pairwise
determinants of the four prime forms $p,q,p',q'$ on the
common progression of step $HH'/g$ in $2W/G$. It is nonzero
on contributing lines by
[the distinct-root argument](chen-variable.md#2-a-uniform-collision-bound)
and $\ln(2|\Pi|)=O(L)$ by the polynomial coefficient bounds.
We prove, at fixed earlier tuples with $D_0\ne0$, for
$1\le Q\le T_{\min}^{.1}$,
$$
 \sum_{t,t':\,Q\mid E}\frac g{tt'}S_A(\Pi)
  \ll_A S_{A'}(D_*) S_{A'}(Q)\tau(Q)\frac{(Q,B_0)}Q           \tag{3}
$$
for some fixed $A'=A'(A)$, on summing over contributing lines.
In particular after averaging, the left side at $Q=1$ is $O_A(1)$,
and this holds with any fixed power of the sieve factor.

Fix odd $m\mid D_0$ and impose $m\mid H,H'$,
using weight $4m$ and covering $m=g/4$ in particular.
The condition prescribes one class for each variable modulo $m$
if consistent since $(A_*,cb_*)=(A_*',c'b_*')=4$.
Among pairs of unit classes modulo $[m,Q]$ the fraction obeying
these conditions and $Q\mid E$ is at most
$$
      \frac1{\varphi(m)^2}\frac Q{\varphi(Q)}
         \frac{(Q,B_0,C_2)(m,Q)}Q .                          \tag{4}
$$
Indeed at a prime power $r^e\Vert Q$ remove the common power
$r^f$ of $A_0,B_0,C_2$ up to $e$. If $f<e$ and the resulting
$B_0/r^f$ is a unit, the equation
$(A_0t+C_2)t'=B_0t$ after division by $r^f$ determines $t'$
modulo $r^{e-f}$ given $t$ in unit classes. If $C_2/r^f$
is a unit reverse the roles. If neither is a unit, there is
no solution. Relative to the prescribed classes modulo $m$ we
lose at most $r^{\min(e,v_r(m))}$ in the determined variable.
Multiplying gives (4).

For the singular factor omit primes dividing $QD_*$ at cost
$S_A(Q)S_A(D_*)$. In particular we have omitted every prime of
$m$. At each remaining prime $8<r\le L^2$ we claim that
$r\mid\Pi$ requires one of $O(r)$ pairs of unit residues
$(t,t')\bmod r$. First $HH'=0\bmod r$ accounts for $O(r)$,
since $cb_*,c'b_*'$ are units. Otherwise passing to the
progression parameter is invertible at $r$. In the variable
$2W/G$, the roots of the two prime forms on the first side are
$$
 -2C_*-b_*(t-1)+\frac{b_*(t-1)}{ut},\qquad
 -2C_*-b_*(t-1)-\frac{2C_*}c .
$$
Their difference is $H/(cut)$, a unit. Their slopes before the
change of variable are $ut/H,c/H$, also units. The same is true
on the other side. For each fixed $t'$ each cross coincidence
gives at most two classes of $t$, since both displayed expressions
have nonzero linear Laurent coefficient $-b_*$. This proves the claim.

Apply the expansion of Section 2 to these remaining primes, taking
$X^\xi\le T_{\min}^{.01}$. The CRT modulus including $[m,Q]$
is $\le T_{\min}^{.111}$, since $m\le |D_0|\le T_{\min}^{.001}$.
Both prime variables range over intervals with upper log bounded
by a constant times lower log, as needed for summing
Brun–Titchmarsh. We get (4) times $O_A(S_A(D_*)S_A(Q))$
for the reciprocal sum with sieve factor. This argument never
requires $g$ to be determined modulo the new sieve primes.
All primes at which $g$ can obstruct invertibility were put
in $D_0$ first.

Finally
$$
  \sum_{m\mid |D_0|}\frac{m(m,Q)}{\varphi(m)^2}
                     \ll\tau(Q)S_{A''}(D_0)
$$
with an absolute $A''$. The local sum for $r\mid D_0$ is
bounded by
$1+(v_r(Q)+1/(r-1))(1-1/r)^{-2}$.
This is at most $(1+v_r(Q))(1+O(1/r))$.
Also $Q/\varphi(Q)\ll S_{A''}(Q)$ for sufficiently large $A''$.
These facts give (3). By (1), (2) and Hölder, for any fixed
$\epsilon>0$ we have
$$
 \mathbb E_*\sum_{t,t':\,Q\mid E}\frac g{tt'}S_A(\Pi)
                      \ll_{A,\epsilon} Q^{-1+\epsilon}.        \tag{5}
$$
Indeed $\tau(Q)S_{A'}(Q)\ll_{A',\eta}Q^\eta$ for every
$\eta>0$. Use (1) with exponent $1/\eta$ and apply (2)
with exponent $\eta$ to the other factor, since
$((Q,B_0)/Q)^{1/(1-\eta)}\le (Q,B_0)/Q$.
Taking $0<\eta<\min(1/2,\epsilon/3)$ suffices.

## 4. The measure on gaps

Use the [supply, rounding key and deletions](chen-gap-walk.md#2-a-family-of-strict-pairs)
with $F$ replacing $B$ only in the rounding coordinate.
Before dealing with the extra primes $\ell,\ell'$ this gives
$\gg E_0/F$ suitable edges, with $E_0=XG\mathfrak P^2/L^4$.
Indeed the two original exceptional estimates lose $o(E_0/B)$,
and the fixed power and visibility costs are unchanged.
A single site's incidence probability in any such supply of
size $\gg E_0/F$ is $O(X^{-.2})$.

On each contributing line use the nonnegative
[Fourier sieve](chen-bounded-sums.md#3-fourier-estimate-on-one-line).
Its independent mean is $O(L^{-4}S_A(\Pi))$ for some absolute
$A$ by Mertens, keeping the local omission factors explicitly.
Consequently at $\theta=\alpha E/g=h_0/h+\zeta$ in the Dirichlet
range of [the gap argument](chen-gap-walk.md#41-reduction-to-almost-integral-steps)
the line transform in the gap variable has absolute value
$$
 \ll V L^{-4}S_A(\Pi)h^{-1/2}(1+V|\zeta|)^{-1}
                           +O(VX^{-\gamma/2}).                 \tag{6}
$$
Here $0<\gamma<\delta/20$. Indeed the only further cost
in the main term is $O(C_1^{\omega(h)}/h)\ll h^{-1/2}$
from prescribing the primes of $h$ in the band truncations.
The intercept contributes a unit phase. The total error in
(6) divided by $E_0$ is $O(L^4 X^{-\gamma/2})$ by (3) at
$Q=1$ and (1).

We may discard all edges with
$|\ell-\ell'|<\delta_2Y/F^2$ for some sufficiently small
absolute constant $\delta_2>0$. Indeed their earlier-tuple
mass is $O(\delta_2/F^2)$ by Brun–Titchmarsh given $\ell$,
since $\ln(\delta_2Y/F^2)\gg\ln Y$ uniformly for large $X$.
Apply (6) at zero and then (3) at $Q=1$. Cauchy–Schwarz and
(1) give an upper count
$$
              O(E_0\sqrt{\delta_2}/F)+o(E_0/F).
$$
The implicit constant is independent of $\delta_2$, once $X$
is sufficiently large depending on it. Thus $\gg E_0/F$
edges remain. The [step estimates](chen-gap-walk.md#3-the-step-of-the-gap)
now give
$$
 \frac1{Y F^2}\ll\frac{|E|}{GHH'}\ll\frac1Y,\qquad
 \frac X{Y F^2}\ll d_e\ll\frac X Y ,                          \tag{7}
$$
since the separation of the two main terms is comparable to
$|\ell-\ell'|/Y^2$ and the power-scale errors are negligible.
In particular $A_0\ne0$.

Let $\mu$ be the uniform gap distribution on these edges.
Use their contributing lines for the sieve measure $\nu$
of [the gap-walk argument](chen-gap-walk.md#4-a-moment-bound-for-gaps),
normalized by $E_0$. Thus $\mu\ll F\nu$, with $\|\nu\|_1\ll1$
by (5) and (6). We claim for a fixed integer $k_0$ that
$$
              \int_0^1 |\widehat\nu(\alpha)|^{2k_0}d\alpha
                                  \ll F^2 Y/X.                 \tag{8}
$$

To verify this use exactly the parameter ranges of Sections
4.1–4.3 of that proof. For $2\le R\le X^\rho$ take $\rho$
sufficiently small with $X^\rho\le T_{\min}^{.001}$ and
$\rho<\gamma$. By (5) and (6), lines with $h$ or
$V|\zeta|$ exceeding $R^{1/64}$ contribute $O(R^{-1/128})$.
For all others
$$
     \|h\alpha E\|\le R^{1/32}GHH'/X,\qquad h\le R^{1/64}.
$$
Use the reduced approximant $z/Q$ of denominator at most
$X^{1-\delta/2}$ with error $\le2/(Q X^{1-\delta/2})$.
For $Q\ge T_{\min}^{.1}$ the
[large denominator estimate](chen-gap-walk.md#42-large-denominators)
gives $O(T_{\min}^{-.05})$ for the sum of $g/(tt')$ subject
to this resonance at each earlier tuple. Its proof needs only
$A_0\ne0$ and the same size bounds. We can even use the
pointwise $S_A(\Pi)\le B^{O_A(1)}$ here by Mertens,
still within $O(R^{-1/128})$.

For $Q<T_{\min}^{.1}$ the
[small denominator reduction](chen-gap-walk.md#43-small-denominators)
gives $Q\mid hE$ and, now by (7),
$$
               |\alpha-z/Q|\ll F^2 Y R^{1/32}/X.
$$
For $Q>R$ fix $h$ and apply (5) at $Q/(Q,h)>R^{63/64}$.
Summing over $h$ costs at most $R^{1/64}$, so this contribution
also fits $O(R^{-1/128})$. We obtain that transform bound
outside arcs of total length $O(F^2Y R^{2+1/32}/X)$.
Taking $k_0=\lceil1000/\rho\rceil$ and summing over dyadic
$R$ proves (8). On the arcs at $R=2$ use the constant mass
bound. On the last complement the high moment is $o(X^{-1})$.

## 5. Bounded support and a common distance

Take $k=k_0+40$. As in
[the disjoint sampling argument](chen-gap-walk.md#5-disjoint-pairs-and-the-short-distance),
draw $N=\lceil X^{.05}\rceil$ independent edges. The chance
of any repeated site is $o(1)$. The expected conditional collision
probability of two random $k$-subset sums of their gaps is
$$
                    \ll F^{2k_0+2} Y/X.
$$
Indeed more than 40 common slots cost $O_k(N^{-41})$.
Otherwise cancel the common slots, keep $k_0$ unmatched slots
on each side and condition on the other draws. Use
$\mu\ll F\nu$, positivity of the measures and (8) by Fourier
inversion to bound any specified difference.
Some site-disjoint draw therefore gives
$\gg X/(Y F^{2k_0+2})$ distinct sums, by Markov and
Cauchy–Schwarz. All these sums lie in an interval of length
$O(X/Y)$ by (7). Subtract two consecutive distinct sums at
minimum distance and cancel common slots to obtain the claim.

For fixed $F$ let $C_F$ be a fixed integer upper bound on this
distance and take $D_F=\operatorname{lcm}(1,\ldots,C_F)$.
The same extraction works after excluding any fixed number
of previously used sites by the incidence bound. Repeat it
$C_F D_F$ times with disjoint sites. Some distance $d$ occurs
at least $D_F$ times and $D_F/d$ of these walks give signed
distance $D_F$. The translated-prime sieve in the gap-walk
proof applies to this fixed list. The number and length of
the walks can depend on $F$, while $D_F$ is independent of $X$.
This argument gives no fixed distance for vanishing tolerance.
