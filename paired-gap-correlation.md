# An interior pair of proper-divisor terms against the omitted phases

We obtain cancellation for **both sides of a single interior offset**
of the actual lists against products of omitted phases. One side can
even retain its entire list. On the other side we can include the
first $(2-o(1))\ln m$ terms and the last $o(\sqrt m)$ terms at the
same time, averaging over all starts. We have no estimate for the
intact phase on both sides.

## 1. Statement

Use the [disjoint lists](paired-disjoint.md#1-the-statistic) with
$P=m/10$, $m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$, $e(x)=\exp(2\pi i x)$,
and the same $V,L$ and interval $I$ of consecutive $t=3n-3+j$.
For integers $a$ define
$$
 U_k^*(a)=e\left(-\sum_{h\ge1}2^{-k-h} V(a+k+h)\right),
 \qquad k\in\{L,m\}.
$$
Thus each omitted phase $e(D_k(2r)-D_\infty(2r))$ is a product of
four translates of $U_k^*$ or its conjugate. References can be
included in exactly the same way.

For $.1m\le i\le.9m$ use the following
[four-prime selection](paired-power.md#1-the-remaining-sum).
An integer $z$ passes if it has a prime in each of the intervals
specified by the following values of $(\log_2 p)/m$, and the
largest prime in each interval occurs to the first power:
$$
 (.005,.010],\quad (.010,.015],\quad (.015,.020],\quad
 (1-i/m+.010,1-i/m+.020].
$$
Write $J_i(z)$ for its indicator. The actual signed factor at
offset $i$ and base $a$ is
$$
 B_{G,i}(a)=e\left(2^{-i}\big(V(a+G+i)-V(a+i)\big)\right).
$$

**Power estimate on a positive proportion of starts.** Let $R=m^{o(1)}$ be a positive integer bound.
At every sufficiently large integer scale there are $X^{1-o(1)}$
strict center pairs from [the controlled-gap family](paired-gap-primes.md),
representing at least $X^{1/2+\delta-o(1)}$ distinct gaps for a fixed $\delta>0$, such that the following
holds simultaneously. Use their original two signed positions with
odd pairing. For every $i$ in the stated range and every integer $c$
with $I+c\subset [2X,3X]$, put
$$
 \mathcal T=\{t\in I:J_i(t+c+i)=1\}.
$$
We have $|\mathcal T|\gg X$. For some absolute $\eta>0$ and every
integer $1\le|v|\le X^\eta$,
$$
 \left|\frac1{|\mathcal T|}\sum_{t\in\mathcal T}
         B_{G,i}(t+c)^v
         \prod_{j=1}^r U_{k_j}^*(t+c_j)^{\epsilon_j}\right|
                       \le X^{-\eta}.                               \tag{1}
$$
Here $0\le r\le R$, $\epsilon_j=\pm1$, $k_j\in\{L,m\}$, with
arbitrary integer shifts satisfying $I+c_j\subset[2X,3X]$.
The shifts may depend on the gap. They include all the original
progression indices, on both sides and for every allowed step.

In particular the actual signed factor has discrepancy
$O(X^{-\eta/2})$ on the circle by the Erdős–Turán inequality.
The same holds after multiplication by any fixed number of omitted
phases to discrepancy $O(1/R+X^{-\eta/2})$ when $R\to\infty$,
by taking the allowed powers. The main feature of (1) is the
power error against a product, even with its translates chosen
after the pair.

**Estimate on all starts.** For the same family of pairs, fix any
integers $D,R_0\ge B^6$ with $D R_0\le c_0m$ for a sufficiently
small absolute $c_0>0$. Uniformly for all the above $i,c$,
integers $1\le|v|\le 2^D$, and real $\gamma_j$,
$$
 \left|\frac1{|I|}\sum_{t\in I} B_{G,i}(t+c)^v
      e\left(\sum_{j=1}^s\gamma_j V(t+b_j)\right)\right|
 \ll \frac{DR_0}m\left(1+\ln\frac{m}{DR_0}\right)^2,             \tag{1a}
$$
where $s\le R_0$, $|\gamma_j|\le 2^D/X$ and
$I+b_j\subset [X,4X]$. The shifts and coefficients may depend on $G$.
Thus $D=R_0=\lceil B^6\rceil$ gives $m^{-1+o(1)}$ on all starts.
Taking $D,R_0$ proportional to $d$ gives $o(1)$ for any
$B^6\le d=o(\sqrt m)$, allowing any $O(d)$ slots in the last
$d$ offsets on both sides, and any fixed number of omitted phases
after truncation. The discrepancy tends to zero too, by applying
the estimate to every fixed harmonic.

In both bounds the factor $e(v2^{-i}V(t+c+G+i))$ may be replaced
by $g(t+c+G)$ for any $|g|\le1$ from a prescribed family of at most
$m^{O(1)}$ functions chosen **before** selecting the pairs, for
each $i,v$. In particular one can keep the entire upper list
$e(v\sum_{h=1}^{L}2^{-h}V(t+c+G+h))$. Section 6 includes the
first $(2-o(1))B$ offsets on the lower side in (1a) with an
additional $o(1)$ error. The estimates with the roles of the sides
reversed hold as well if the base of the marked side lies in
$[2X,3X]$ throughout.

**Longer end blocks on a progression.** For any $\epsilon>0$,
Section 7 gives $\exp(-\Omega(\sqrt m))$ cancellation with the entire upper
list and the first and last $\gg_\epsilon\sqrt m$ offsets plus
one interior offset on the lower side, on at least $X^{1-\epsilon}$
starts. The estimate still allows omitted phases.

## 2. Spectral bound at one argument

Use a cyclic group $\mathbb Z/M\mathbb Z$ with $M=16X$ and
normalized Fourier coefficients
$\widehat f(j)=M^{-1}\sum_a f(a)e(-ja/M)$.
Define
$$
 f(a)=\mathbf1_{[2X,3X]}(a)J_i(a+i)e(-v2^{-i}V(a+i)),
 \qquad
 g(a)=\mathbf1_{[X,7X/2]}(a)e(v2^{-i}V(a+i)),
$$
using representatives in $[0,M)$. There is a fixed $\nu>0$ such that
$$
             \|\widehat f\|_\infty\le X^{-\nu},
                   \qquad 1\le|v|\le X^\nu.                      \tag{2}
$$
Indeed use the [single-site estimate](paired-power.md#2-power-saving-at-the-deleted-argument)
with linear twists. In its proof use $b=i$, $|\beta|=2^{-i}$
instead of $2^{-i-3}$, and $2^{m-1}\le X<2^m$. These constant
factors do not change any of the powers. The mixed coefficient
estimate first gives a denominator bound $2^{O(\xi m)}$ at
threshold $2^{-\xi m}$. Absorbing $|v|$ multiplies that bound
by at most $X^\nu$. Choose $\xi$ and then $\nu$ sufficiently small
so the enlarged bound is at most $2^{.001m}$ and $\nu<\xi/2$.
The count in the fourth prime is unchanged.

To pass from $\varphi$ to $V$, use
$V(z)=zF_P(z)-\chi(z)-\varphi(z)$
from [the disjoint construction](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Since all selected primes exceed $P$, both $F_P(z)$ and $\chi(z)$
are constant at fixed $s_0,w$ in the proof of the single-site estimate.
Thus the extra term is merely another linear twist there.
Finally the product of four selected primes is at most $2^{.965m}$,
and their product reciprocal sum is bounded below by an absolute
constant by Mertens' theorem. Counting multiples in any translate
of $I$ and using bounded representation multiplicity gives
$|\mathcal T|\gg X$ as claimed. Repeated powers are negligible by
summing $O(X/p^2)$ over $p>2^{.005m}$ with $p^2\le4X$.

## 3. A majorant for strict gaps

We use one positive measure $\lambda$ on $\mathbb Z/M\mathbb Z$
for gap averages. It has total mass at most $X^{o(1)}$, and gives
at least mass $1/X$ for each occurrence of a strict center pair
in a selected family of size $X^{1-o(1)}$. More precisely each
gap has mass at least its multiplicity divided by $X$.

In fact the mass is $m^{O(1)}$ and there are at least
$X m^{-O(1)}$ selected pairs. For $\exp(B^2)\le T_*\le X^{\delta}$
with $0<\delta<.01$ as in the center construction, we have
$$
 \left|\sum_G\lambda(G)e(\alpha G)\right|\le m^{O(1)}T_*^{-1/2}          \tag{3}
$$
at all frequencies $\alpha=j/M$ except at most $O(T_*^2)$ of them.

Here is the construction. Take the groups from
[the gap proof](paired-gap-primes.md#1-lines-of-equal-weighted-sums)
with $Q=3Q_X2^{\lceil1.08\log_2m\rceil}$ and use one ordered
pair with both slots active or both inactive, larger center first,
from each group. This is possible since the group sizes tend to infinity.
The number of groups
is $\ge Xm^{-O(1)}$ and the depths giving odd pairing are supplied by
[the original argument](strict-rectangles.md#2-prescribing-the-gap-divisor-and-the-odd-position).
The following facts concern the covering progressions before
primality is tested. With the notation of the gap proof,
$c,d,c',d',g_0\le m^{O(1)}$ and each of $\ell,\ell'$ is
$1$ or a prime between $X^{.09}$ and $X^{1/2-\delta}$ for a
fixed $\delta>0$. The common value of $T$ in that proof gives
a progression of gaps with nonzero integral step
$$
   b=\frac{cd\ell H'-c'd'\ell'H}{g_0},\qquad
              H=2d\ell+c\varphi(\ell).
$$
The numerator is nonzero by
[the slope exclusions](paired-gap-primes.md#2-removing-large-sets-of-slope-divisors).
Use the whole parameter interval from the gap proof for each such
line, without primality restrictions, giving mass $1/X$ per point
of the progression. The six parameters and the common $T$ determine
the two centers, so this covers every required occurrence with
multiplicity.

Fix the four multipliers, $g_0$, the activity status of the slots
and dyadic ranges $\ell\asymp D$, $\ell'\asymp D'$ (take $D=1$
for an inactive slot, and likewise for $D'$). Write $Z=DD'$.
There are $m^{O(1)}$ such choices. The progression lengths are
$\ll Xm^{O(1)}/Z$ by the interval bound in the gap proof.
There are $O(Z)$ progressions per choice, proving the mass bound.

For fixed choices let $r_b$ be the number of progressions with
step $b$. We claim
$$
 0<|b|\le Zm^{O(1)},\qquad \sum_b r_b^2\le Zm^{O(1)}.             \tag{4}
$$
For inactive slots this follows at once. With both active put
$$
 A=cd(c'+2d')-c'd'(c+2d),\qquad C=-cdc',\qquad E=c'd'c.
$$
If $A=0$, then $cd/(c+2d)=c'd'/(c'+2d')$. Both fractions are
reduced since $c,c'$ are odd and the corresponding multipliers
are coprime. The common numerator and denominator give the common
product and sum of $\{c,2d\}$ and $\{c',2d'\}$, and parity fixes
the order. Such active matches were already discarded in
[the gap proof](paired-gap-primes.md#1-lines-of-equal-weighted-sums).
A mixed active and inactive match with these same multipliers
could have constant step as the active prime varies. The selection
above excludes this case entirely.

Thus $A\ne0$ and
$$
 g_0b=A\ell\ell'+C\ell+E\ell',\qquad
 (A\ell+E)(A\ell'+C)=Ag_0 b+CE .
$$
Neither factor vanishes by the lower bounds on the active primes.
The right sides vary injectively with $b$ and have magnitude
$\le Zm^{O(1)}$. Hence (4) follows by the signed divisor count
and $\sum_{n\le y}\tau(n)^2\ll y(1+\ln y)^3$, obtained by
$\tau^2\le\tau_4$ and harmonic summation.

By the geometric sum bound, (4) and Cauchy–Schwarz, the square
of the contribution of this choice to (3) is at most
$$
 \frac{m^{O(1)}}Z \sum_{1\le b\le Zm^{O(1)}}
     \min\left(1,\frac{Z}{X\|b\alpha\|}\right).                 \tag{5}
$$
Use a reduced Dirichlet approximation $a/q$ with $q\le X/T_*$
and $|q\alpha-a|\le 2T_*/X$ (also $|\alpha-a/q|\le 1/q^2$).
Those allowing $q<T_*$ occupy $O(T_*^2)$ points $j/M$ on the
circle, by counting $O(1+T_*/q)$ points per numerator.
For $q\ge T_*$ and $Z=1$, all the displayed $b$ are below $q/2$,
so $\|b\alpha\|\ge1/(2q)$, as required. For $Z>1$, split into
blocks of $\lfloor q/2\rfloor$ consecutive $b$. Frequencies in a
block are separated by $1/(2q)$ by the same argument. Summing
reciprocally bounds (5) by
$$
 m^{O(1)}(q^{-1}+Z^{-1}+Z/X+q/X)\ll m^{O(1)}/T_*
$$
since $X^{.18}/4\le Z\le X^{1-2\delta}$. This proves (3).

### Number of distinct gaps

Fix $G$ and the four multipliers. With both slots inactive
a nonzero step gives at most one occurrence. With both active,
fix also $\ell'$ and use the [fixed-gap factorization](chen-gap-fiber.md#2-fixing-just-one-of-the-two-smaller-primes).
Indeed $n=d\ell q-1$ and
$$
       T=(2/c+1/d)n+1+1/d-\ell-q
        =\big(2/c'+(1-1/\ell')/d'\big)(n-G)
          +(1-1/\ell')/d'-\ell'+1 .
$$
Thus $\ell+q=U\ell q+V_0$ with $V_0$ fixed and
$U=d(2/c+1/d-2/c'-1/d'+1/(d'\ell'))$. By $A\ne0$ the part of
$U$ independent of $\ell'$ has magnitude at least $m^{-O(1)}$,
so $|U|\gg m^{-O(1)}$. Consequently
$(U\ell-1)(Uq-1)=1-UV_0\ne0$ on solutions, by the size of both
primes. Clearing the common denominator gives a nonzero integer
product of magnitude $X^{O(1)}$. The divisor bound gives $X^{o(1)}$
choices for $\ell,q$ and hence the centers. Summing over the
multipliers and $\ell'$ bounds multiplicity by
$X^{1/2-\delta+o(1)}$ per gap. This proves the stated distinct
count for any surviving set of $Xm^{-O(1)}$ pairs.

## 4. Uniform correlations along the strict gaps

Here is the consequence needed below. Let $B^{12}\le W\le m$ and
$\nu_0>0$ fixed. Suppose $|f|,|g|\le1$ on the cyclic group and
$\|\widehat f\|_\infty\le\exp(-\nu_0W)$. There is a constant
$\kappa>0$ depending only on $\nu_0$ and the fixed center parameter
$\delta$ such that, apart from $O(X\exp(-\kappa W))$ selected pairs,
$$
 \frac1M\left|\sum_{\substack{a\in J\\a\equiv b\bmod d}}
       f(a)g(a+G)\right|\le\exp(-\kappa W)                      \tag{6}
$$
for every interval $J\subset[0,M)$ and every residue class with
$d\le\exp(\kappa W)$. This holds simultaneously for up to
$\exp(\kappa W)$ prescribed function pairs at this $W$.

Indeed fix any $\xi\in\mathbb R$ and let
$C_G(\xi)=M^{-1}\sum_{0\le a<M} f(a)g(a+G)e(\xi a)$.
Its expansion in $G$ has coefficients
$u_j=\widehat g(j)\widehat{(f e(\xi\,\cdot))}(-j)$, so
$\sum|u_j|\le1$ by Parseval. Also $\sum|u_j|^2\le
O(m^2)\exp(-2\nu_0 W)$, since the cyclic Fourier coefficients of
$e(\xi a)$ have absolute sum $O(m)$ uniformly by the geometric
bound. Choose $T_*=\exp(\epsilon W)$ with fixed sufficiently small
$\epsilon>0$. Expanding the square and using (3) gives
$$
 \sum_G\lambda(G)|C_G(\xi)|^2
 \ll m^{O(1)}(T_*^{-1/2}+T_*^2\exp(-2\nu_0W))
 \le \exp(-c_1 W)
$$
for fixed $c_1>0$. Each exceptional difference $j-j'$ costs at
most $\sum |u_j|^2$ by Cauchy–Schwarz.

The interval indicator has Fourier coefficients bounded in
absolute value by $O((1+\min(j,M-j))^{-1})$ independently of $J$.
Expand the class indicator in its $d$ characters, with weights
of magnitude $1/d$. Therefore the $\lambda$-integral of the
supremum on the left of (6) is at most
$$
  O(m^{O(1)}\exp(2\kappa W-c_1 W/2))
$$
by summing over $d\le\exp(\kappa W)$ and all character numerators,
using the preceding estimate also for every interval frequency
added to the character. Take $\kappa<c_1/12$, sum over the
function pairs, apply Markov and use the lower mass per occurrence.
This proves (6), also for $-G$ by reflection.

## 5. Power error with the omitted phases

Apply (6) with $W=m$ and (2), decreasing the bound on $|v|$ to
$X^\eta$ with $\eta$ sufficiently small. All choices of $i,v,g$
fit simultaneously. Change variable to $a=t+c$, so no summation
over shifts $c$ is needed. All the other shifts give translated
arguments on the interval $I+c$.

In fact we can insert any phase
$$
                 e\left(\sum_s \gamma_s V(a+b_s)\right),\qquad
        X\sum_s|\gamma_s|\le m^{1+\sigma},                    \tag{7}
$$
for any fixed $0<\sigma<1$ and any finite number of
terms with arguments in $[X,4X]$ on this interval. For (1), truncate
the omitted lists after $3m$ additional offsets at total error
$X^{-3+o(1)}$ by $V(z)\le z$. Then $X\sum|\gamma_s|\le R X2^{-L}
=m^{1+o(1)}$. This also permits adding any fixed number of complete
blocks from $m-(1+\sigma/2)\log_2 m$ through $m$, with bounded
multipliers.

We detail uniformity in the shifts of (7). By
$V(z)=zF_P(z)-\chi(z)-\varphi(z)$, dropping the $\chi$ terms
costs $O(m^{1+\sigma}/X)$. Partition $a$ into its residue classes
modulo $Q=\prod_{p\le m^\theta}p=\exp(o(m))$, with fixed
$\sqrt\sigma<\theta<1$. On each class both
products $F_P(a+b_s),\varphi(a+b_s)/(a+b_s)$ are a fixed small-prime
factor times $\exp(-z_l)$, using separate coordinates $l$ for
each product and slot. Here each $z_l$ sums
$\rho_p=-\ln(1-1/p)$ over the remaining relevant primes dividing
$a+b_s$. Thus the weight is
$$
                 \exp\left(i\sum_l c_l(a)\exp(-z_l)\right),
 \qquad |c_l|+X|c'_l|\le y_l,\qquad \sum_l y_l\ll m^{1+\sigma},
$$
with real affine coefficients. The $i$ in the exponential denotes
the imaginary unit.

Use the [stopped expansion](paired-smooth-means.md#3-a-finite-expansion-with-a-stopping-rule)
over primes $p>m^\theta$ with threshold $D_*=\exp(\kappa m/2)$.
In detail, the translation by the vector of $\rho_p$ at the hit
coordinates is the identity plus its difference from the identity.
Expand these choices in increasing prime order, splitting each
difference by $a\bmod p$. Stop a branch when the product $d$ of
its selected primes first exceeds $D_*$, retaining all later
translations intact. Every branch is supported on a class modulo
$Qd$. The sum of uniform absolute bounds of the stopped terms,
and of the suprema plus total variations of the completed
coefficients, for this one fixed class modulo $Q$, is
$$
                         \le D_*^\epsilon\exp(o(m))             \tag{8}
$$
for any fixed $0<\epsilon<1$ provided $\sigma<\theta\epsilon$.

To see this, assign each difference by directional differentiation
to one of its hit coordinates, which fixes the residue of $a$
at that prime. As in [the derivative estimate](paired-smooth-means.md#4-the-total-cost-of-the-expansion),
an assignment of $k_l$ primes to each coordinate costs at most
$\prod_{p\mid d}\rho_p\prod_l T_{k_l}(y_l)$ with
$\sum_{k\ge0} T_k(y)w^k/k!=\exp(y(\exp w-1))$.
This uses nonnegativity of all remaining translations. Insert
$(D_*/d)^\epsilon$ for completed terms. Dropping distinctness
when summing ordered assignments gives $w^{k_l}/k_l!$ at each
coordinate, with
$w=\sum_{p>m^\theta}\rho_p p^{-\epsilon}\ll_\epsilon m^{-\theta\epsilon}$.
The resulting exponential factor is
$\exp((\exp w-1)\sum y_l)=\exp(o(m))$. Differentiating once in
$a$ for variation costs $O((\sum y_l)\exp w)$ after integration,
by the product rule. For stopped terms use the majorant on the
product before the final prime and sum the latter separately.
This differentiates one generating function and costs at most
$O((\sum y_l)\exp(w)\sum_{p\le4X}\rho_p)$, also polynomial in $m$.
These are exactly the bounds in (8).

A completed term has $Qd\le\exp(\kappa m)$, so summation by parts
uses (6). For a stopped term use $O(1/D_*+1/M)$ for the normalized
size of its supporting progression. Choose $\epsilon=\theta$
and sum (8) over the $Q$ classes. This leaves an
exponential saving in $m$ depending on $\sigma$. For (1) take
$\sigma=1/4$ and use the lower bound for $|\mathcal T|$ and a
final decrease of $\eta$.

## 6. Removing the restriction on the marked argument

### A three-prime selection of density tending to one

For $B^{12}\le W\le c_2m$ with a sufficiently small absolute $c_2$,
use the primes in
$$
                      \mathcal P_W=[\exp W,X^{.001}].
$$
For $2X\le a\le3X$ set $z=a+i$. Require at least three distinct
prime divisors of $z$ in $\mathcal P_W$. Write $p>q>u$ for the
three largest and require them to occur only once each. Write
$z=s p q u$ and impose also
$$
              \omega(s)\le B^2,\qquad \tau(\varphi(s))\le\exp(3 B^5),
                                                                  \tag{9}
$$
where $\omega$ counts distinct prime divisors and $\tau$ counts
divisors. Denote the indicator by $J_W^*(z)$.

The total number of excluded $a$ is
$$
                  \ll X\frac Wm(1+\ln(m/W))^2 .                 \tag{10}
$$
Indeed, prescribe a product $b$ of zero, one or two primes in the
interval and count multiples of $b$ avoiding every other prime
of the interval. Apply the [elementary upper sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
to the quotient by $b$ with level $X^{.04}$, restricting the
squarefree indices in its $y_k$ to products of the primes to be
avoided. Its normalizing sum $J$ satisfies $J\gg m/W$. Before
the level restriction the sum is $\prod_p(1-1/p)^{-1}\gg m/W$
by Mertens, and the mean of $\ln k$ under these weights is
$\sum_p(\ln p)/p\le .002\ln X$ eventually. Hence the level keeps
a positive proportion by Markov. The sieve bound is
$O(XW/(bm)+X^{.16})$. Sum over $b\le X^{.002}$ using
$\sum_b1/b\ll(1+\ln(m/W))^2$. Repeated prime factors in the
interval cost $O(X\exp(-W))$ by counting multiples of squares.

For (9), the number of $z\le4X$ with $\omega(z)> B^2$ is
$O(X\exp(-\Omega(B^2\ln B)))$ by the factorial moment of order
$\lfloor B^2\rfloor$ and Mertens. Those having a prime divisor $l$
with $\tau(l-1)>\exp(B^3)$ number at most
$$
       4X\exp(-B^3)\sum_{2\le n\le4X}\tau(n-1)/n
                              \ll X\exp(-B^3)m^2 .
$$
For remaining $z$, every divisor $s$ satisfies (9) by
$\tau(\varphi(s))\le\prod_{l^j\parallel s}j\tau(l-1)$ and $j=O(m)$.
This proves (10).

### Spectral bound with the new selection

In (2) replace $J_i$ by $J_W^*$. We claim that for an absolute
$\nu_0>0$,
$$
                 \|\widehat f\|_\infty\le\exp(-\nu_0 W),
                   \qquad 1\le |v|\le\exp(\nu_0 W).              \tag{11}
$$
Use dyadic boxes of lower endpoints $S_0,P_0,Q_0,U_0$ in $s,p,q,u$
meeting our ranges and with $S_0P_0Q_0U_0\asymp X$.
For fixed $s$ the remaining cofactor condition is that all its
prime factors in $\mathcal P_W$ are below $u$. Before expanding
the constraints, substitute $\varphi(s)(p-1)(q-1)(u-1)$ for
$\varphi(z)$ and $F_P(s),\chi(s)$ for $F_P(z),\chi(z)$.
Extend these formulas formally off the support. The order conditions
$p>q>u$ and the interval condition on $z$ can be expanded as
interval indicators in $p-q,q-u,z$, at a total Fourier cost
$m^{O(1)}$ using a cyclic modulus $2^{2m}$. Thus besides the
multiplicative phase the twists are linear in $p,q,u$ separately
and linear in $z$.

If the absolute sum in the three prime variables, after these
expansions for a fixed choice of characters and $s$, exceeds
$\exp(-\xi W)P_0Q_0U_0$, the [three-variable inverse estimate](paired-deletion.md#4-three-variables-and-the-constant-term)
as used in Section 2 gives
$$
      \|a'2^{-i}\varphi(s)\|\le \Delta/(P_0Q_0),\qquad
                  1\le a'\le\Delta,\qquad\Delta\le\exp(W/10).
$$
Here $\xi>0$ is a sufficiently small absolute constant and
$\nu_0<\xi/2$. This absorbs $|v|$ since the inverse bound before
absorption is $\exp(O(\xi W))$. The three side lengths are at
least $\exp(W)/2$, so the size requirements hold.

For fixed $a'$ the number of integers $y\le 2S_0$, $y\ge1$, with
$\|a'2^{-i}y\|\le\Delta/(P_0Q_0)$ is
$$
             \ll S_0\left(\Delta/(P_0Q_0)+\Delta/2^i\right).
$$
Indeed $S_0\gg X^{.997}\gg2^i$, and the reduced denominator lies
between $2^i/\Delta$ and $2^i$. For each such $y$ there are at most
$\exp(O(B^7))$ possible $s$ with $\varphi(s)=y$ satisfying (9).
Every prime divisor $l$ of $s$ has $l-1\mid y$, giving at most
$\exp(3B^5)$ choices. Choose at most $B^2$ of them, with exponents
$O(m)$. Since $W\ge B^{12}$ and $i\ge.1m$, after summing over $a'$
there are $O(S_0\exp(-W))$ exceptional $s$ on taking $c_2$ small.
Use the trivial bound on those slices and the inverse estimate
by contraposition on the rest. The boxes and all expansions cost
only $m^{O(1)}$, proving (11).

### Keeping the late offsets

Take $W=C D R_0$ with a sufficiently large absolute $C$, then choose
$c_0$ small enough that $W\le c_2m$. Apply (6) with (11). All
choices of $i,v,g$ fit simultaneously since $D=o(W)$. The losses
of pairs in (6), summed also over all $D,R_0$, are
$o(Xm^{-A})$ for every fixed $A$, so the same selected family
works in (1) and (1a).

Change variables to $a=t+c$ as before. For each argument
$x_j=t+b_j$ replace $V(x_j)$ by
$$
                   x_j(F_P(x_j)-F_Y(x_j))-\chi(x_j),
                          \qquad Y=2^{3D}.
$$
The phase error is $O(R_0 m2^{-2D})$, using $O(m)$ distinct prime
factors. The resulting exponential is determined by the joint
record of the primes through $Y$ dividing the $x_j$, together with
$a$ as a real variable. On each record it is an affine phase of
modulus one and total variation $O(R_0 2^D)$ on $I+c$.

Here are details of the [record expansion](paired-interior.md#2-the-finite-prime-model)
in this setting. Group primes into
$Y^{2^{-h-1}}<p\le Y^{2^{-h}}$ down to two. There are $O(B)$
groups. At a prime the state is blank or one of at most $R_0$
nonempty states, each specifying a single residue of $a$.
Write the point mass at each nonempty state as the point mass at
blank plus their difference. Expand the tensor product within each
group through $k=\lceil C_3R_0\rceil$ differences. For $b$ nonempty
states the total absolute error in that group is at most
$E_h=3^{k+1}\binom b{k+1}$, by summing $1+\sum_{j\le k}2^j\binom bj$
when $b>k$. Over all groups the error is bounded by
$\prod_h(1+E_h)-1$. In independent uniform prime residues, each
group has mean count $O(R_0)$ by Mertens. Hence each expected
$E_h$ is at most $\exp(-2R_0)$ for large $C_3$ by the factorial
moment bound. Independence across groups gives an overall
expected error $O(\exp(-R_0))$.

Both this error majorant and the truncated point mass expand
in single-class prescriptions with total absolute coefficients
and moduli at most
$$
            \prod_h(1+10R_0 Y^{2^{-h}})^{k+1}
                               \le\exp(C_4 R_0 D),
$$
since $D\ge B^6$. Each prescription has its independent frequency
up to $O(1/X)$ on $I+c$ by the Chinese remainder theorem. This
proves the same error estimate in actual mean up to
$O(X^{-1}\exp(C_4R_0 D))$. For the truncated terms on each formal
record, use its affine phase (extend by the same product formulas
even for inconsistent records) and apply (6) by summation by parts.
Take $C$ large enough that $C_4R_0D\le\kappa W/4$. The variation
factor costs $\exp(o(W))$. The resulting normalized estimate with
the indicator $J_W^*$ is
$$
                 \ll \exp(-c_3\min(D,R_0))
$$
for some $c_3>0$. Removing the indicator costs (10) divided by
$|I|$, proving (1a). In particular the family covers the original
shifts on both sides, which have arguments in $[X,4X]$. Omitted
phases can be truncated after $d$ additional terms at error
$O(m^{1+o(1)}2^{-d})$ in the example following (1a).

### Including the first offsets

Let $h_0=\lfloor2B-B^{4/5}\rfloor$. In (1a) we can also multiply
by any subproduct of
$$
             \prod_{h=1}^{h_0}e(-v2^{-h} V(a+h))
$$
with additional error $O(\exp(-c_4 B^{3/5}))$, $c_4>0$.
For each $h$ the divisibility $2^{h_0}\mid\varphi(a+h)$ fails
on at most $O(X\exp(-\Omega(B^{3/5})))$ starts. This follows by
[the prefix estimate](two-unit-return.md#3-keeping-the-entering-prefixes-divisible)
applied to just the single divisibility test at each prime
$(\ln X)^{20}<l\le X^{1/B^4}$. Independent probabilities $1/l$
give mean $2B+O(\ln B)$ and summed second moments $O(B)$ for the
marks $v_2(l-1)$, as the change from $1/(l-2)$ is bounded in both
sums. The same exponential Markov and factorial moment argument
applies. Thus after the union bound we may drop these $\varphi$
terms, leaving $(a+h)F_P(a+h)-\chi(a+h)$.

For these early positions alone use the preceding point mass
expansion in one group of primes through $P$, through
$\lceil B^3\rceil$ differences. The mean number of nonempty states
is $O(B\ln B)$ in independent residues, so the mean absolute error
is $\exp(-\Omega(B^3\ln B))+X^{-1}\exp(O(B^4))$. The expansion
has total absolute coefficients and moduli at most $\exp(O(B^4))$.
Each formal record contributes a linear twist $e(\alpha a)$
up to a constant. The list of twists is fixed before choosing the
pairs, of size $\exp(O(B^4))$ including all subproducts at given
$i,v$. Apply (6) also with $f$ multiplied by these twists, using
(11) with a harmless $O(m)$ loss from cyclic Fourier expansion.
The additional congruences combine with the late ones by the
Chinese remainder theorem, with the product of moduli as an upper
bound. The expansion costs $\exp(o(W))$. More precisely, first
replace the early product by its expansion against the exact late
weight. The error in subsequently approximating the late weight
costs at most $\exp(O(B^4))$ times the preceding late error, still
negligible since $\min(D,R_0)\ge B^6$. Remove $J_W^*$ only at the
end against the exact weights. This proves the assertion.

The unrestricted upper list in this argument depends on the
translated variable $a+G$. The estimates do not allow inserting
the intervening lower offsets as an arbitrary weight in $a$.
Controlling those offsets in the intact pair remains open.

## 7. Both end blocks of order $\sqrt m$ on a progression

Fix $\epsilon>0$ and an integer $A\ge 0$. Choose $\lambda>0$
sufficiently small in terms of $\epsilon,A$ and put $d=\lfloor\lambda\sqrt m\rfloor$. The same family
can be chosen to have the following additional property. Take
any set $E$ of positive offsets with $\sum_{h\in E}h\le d^2$,
for example $E=\{1,\dots,d\}$. There is a class $a\bmod Q$ with
$Q\le X^{\epsilon/2}$, depending only on the scale and $E$, on
which (1) with the following changes holds. Restrict $\mathcal T$
further to $a=t+c$ in that class, leaving at least $X^{1-\epsilon}$
starts. Keep the same $B_{G,i}(a)$, and include the factors
$$
       \prod_{h\in E}B_{G,h}(a)\,
       \prod_{m-d\le h\le L} B_{G,h}(a).
$$
Raise the resulting product to any power $1\le |v|\le2^d$.
One can insert up to $d$ arbitrary terms $e(\gamma_j V(t+b_j))$
with $X|\gamma_j|\le 2^{3d}$ and $I+b_j\subset[X,4X]$.
Up to $A$ omitted factors $U_k^*$ as in (1), even raised to
integer powers of magnitude at most $2^d$, are also allowed. The normalized bound is
$\exp(-\Omega(d))$. As before the entire upper endpoint may
replace its indicated factors, by taking a prescribed function
$g(a+G)$ in (6). In particular **every** offset from $1$ to $L$
can be kept on the upper side, together with both end blocks and
one offset in $[.1m,.9m]$ on the lower side.

Here is the proof. Use $\lambda$ small enough that $d^2<.1m$.
For each $h\in E$ take a distinct odd prime $p_h>m$ with
$2^h\mid p_h-1$ and $\ln p_h=O(h+B)$.
Indeed take a reduced class $1+u2^h$ modulo $2^{h+\lceil4\log_2 m\rceil}$
with $m<u\le 2m$ and apply the [least-prime theorem used for
congruence prescriptions](paired-periodic-lift.md). At most
$|E|\le2d$ previously chosen primes can block a candidate class.
Impose $p_h\mid a+h$ by the Chinese remainder theorem. This gives
$2^h\mid\varphi(a+h)$ on one class of modulus
$$
                 Q=\prod_{h\in E}p_h\le\exp(O(d^2)).
$$
Decrease $\lambda$ so $Q\le X^{\min(.0001,\epsilon/2)}$.
The count of $\mathcal T$ in the class is $\gg X/Q$ by the
four-prime count of Section 2, omitting from the four intervals
the at most $2d$ primes of $Q$. The reciprocal sums still have
constant lower bounds, each product times $Q$ is at most
$X^{.966}$, and the global repeated-prime error $O(X2^{-.005m})$
is negligible.

Take (6) at $W=m$ with the four-prime mask. Use $g(a+G)$ for the
upper factors. Truncate the omitted phases after $4d$ further terms
at error $O(m^{1+o(1)}2^{-3d})$ for a fixed number of them.
For the remaining terms record hits of all primes through
$Y=2^{6d}$ on $O(d)$ arguments, including all $a+h$ for $h\in E$.
The implied constant can depend on $A$. The early lower positions
reduce exactly
to $(a+h)F_P(a+h)-\chi(a+h)$ in the phase by the congruences.
The later or inserted positions are approximated by the formula
of Section 6 with $F_Y$, at total phase error $O(md2^{-3d})$.
All of these estimates use the absolute coefficient bound
$2^{3d}/X$ at those later positions.

Use the point mass expansion of Section 6 on the chosen class,
taking the data at primes dividing $Q$ as fixed. At the other
primes the progression parameter still gives uniform residues in
the independent model. The expansion and its nonnegative error
bound cost $\exp(O(d^2))$ in total absolute coefficients and
moduli, using truncation order a large constant times $d$ in
each prime group. The mean error on the class is
$O(\exp(-c d)+(Q/X)\exp(O(d^2)))$ for some $c>0$. This error can
be used on the selected subset since its relative density in
the class is bounded below.

On each formal record the early exponential has linear frequency
$$
                     -v\sum_{h\in E}2^{-h}F_P(a+h),
$$
where the products are evaluated on the formal record. The
possible frequencies lie in a prescribed set of size $\exp(O(d^2))$
independent of $G$ and the other shifts. Indeed, at each prime
group the support of the expansion has at most the truncation
order of primes with nonblank states outside $Q$. Each such prime has at most
$|E|+1$ states on the early labels alone. Counting just these
projected records gives the same product bound as in Section 6.
Primes in $Q$ have their early states fixed. Include all choices
of $E$ at cost at most $(m+1)^{2d+1}$, and allow (6) for $f$
multiplied by every one of these linear twists, using (2).
The upper functions encoding the corresponding blocks also fit
in this bound. The remaining phase has variation $O(d2^{3d})$.
Each term is supported on a class modulo at most
$Q\exp(O(d^2))$. Applying (6) by summation by parts and dividing
by the selected count costs at most
$Q\exp(O(d^2)-\kappa m)$. Choosing $\lambda$ sufficiently small
for all these fixed constants leaves the asserted estimate.

This larger set of retained offsets comes at the cost of selecting
a progression inside the four-prime sample. In particular it gives
no information about arbitrary choices of the missing middle terms.
