# Fixed positive thresholds for each reference separately

Keep all $N$ rows in the [original odd pair](paired-disjoint.md)
at frequency one. Write $g_{i,p}=C_i^{o,p}-C_i^p$ for the
omitted cosine mean minus the actual one and $g_p=\min_i g_{i,p}$.
The sum of row discrepancies at a prime is bounded by the
excess above **any fixed gain below $3\rho/4$**, plus an
exponentially small multiple of the maximum simultaneous
gain. The two references are tested separately. The times
when they exceed the threshold can differ. Two primes suffice
to control every legal step, with a factor $M$. The majority
estimate removes $M$ outside any fixed positive fraction.

## 1. Statement

Keep $I,J,\sigma,\alpha,G,h_0,M,N,T$ as in [the excess proof](paired-intact-excess.md),
$D=NM$, $h_p=p h_0$. Put
$$
  F_{i,p}=\sum_{t\in I}(g_{i,p}(t)-c)_+
       +2^{-\sigma|I|}G_p^+,\qquad G_p^+=\max_{t\in I}(g_p(t))_+,
  \qquad F_p=\min(F_{0,p},F_{1,p}),
$$
where $0<c<3\rho/4$ is fixed. In particular one can take $c=.62$.
For the signed differences $R$ in the excess proof put
$$
 L_J^*=\max_{1\le d\le 2M,\ 1\le v\le8D}
                         \sum_{t\in J}\|R(t;d,v)\|,
$$
and use $L_J$ when $v$ must be even.

* For every legal prime $p$ and every original row $r$,
$$
 \sum_{t\in J}\|x_{r,0}^p(t)\|\ll F_p,\qquad
 \sum_{t\in J}\max_i\|x_{r,i}^p(t)\|\ll F_{1,p}.               \tag{1}
$$
* For **every two distinct legal primes** $p,q$,
$$
      L_J\ll M(F_p+F_q),\qquad
      L_J^*\ll M(F_{1,p}+F_{1,q}).                            \tag{2}
$$
Consequently, except possibly at the prime minimizing each
respective cost, that cost times $M$ controls all the tests.
The exceptions can differ between the two inequalities.
* Outside at most an $\epsilon$ fraction of primes one has
$$
                L_J\ll_\epsilon F_p,\qquad
                L_J^*\ll_\epsilon F_{1,p}.                   \tag{3}
$$
These results give simultaneous position costs as in §7 of
[the angular theorem](paired-intact-angular.md). For
$L_J^*$ simply average in that factorization over **all**
integers from $0$ to $8D$ for the second shift. Use the
bounds on a slightly larger fixed interior still deleting
more than $\sigma|I|$ at the ends. All implicit constants
can depend on $c,\alpha,\sigma$.

## 2. Detecting a large chord at a fixed prime

Fix $p,i$, abbreviate $h=h_p$, and set
$$
    f(t)=D_\infty^t(0)\bmod1,\qquad
    w_r(t)=D_L^t(2r)-D_\infty^t(2r)\bmod1 .
$$
Here $L$ in the subscript is the original short cutoff.
Then $f(t+1)=2f(t)$ exactly, and
$$
 C_i^p(t)=\Re\mathbb E_r e(w_r(t)+f(t+2rh)-f(t+ih))+o(1).
$$
For any fixed number of ordinary advances $k$ this becomes
$$
 C_i^p(t+k)=\Re\mathbb E_r e(2^k(w_r(t)+f(t+2rh)-f(t+ih)))+o(1).
                                                               \tag{4}
$$
Indeed $D_L$ doubles modulo the entering scaled slot.
The mean chord cost of that slot is $o(1)$ uniformly over
the original rows at each base by
[the offset calculation](paired-poisson.md#5-offsets-and-the-comparison-with-the-observed-lists).
Bound the reference tail separately by $O(1/\ln m)$.

Fix $c<c'<3\rho/4$, $K=\#\{t\in I:g_{i,p}(t)>c'\}$.
Choose $\delta>0$ small enough that
$$
                 a=\rho-c'-3\delta>\rho/4.
$$
Take a large fixed integer $J_0$ to be specified. Call a start
regular if the tested gain is at most $c'$ through the next
$2J_0+3$ ordinary advances, including the initial time.
On the fixed interiors used below the number of failures
is $O_{J_0}(K)$.

Whenever $s,s'=s+2kh$ are both regular and $|k|\le\delta N$,
the reference directions $f(s+ih),f(s'+ih)$ have both
projections at least $a$ onto the same complex remote mean,
and likewise after each of those advances. More precisely
each projection is the real part after rotating the mean
by the conjugate of the reference. This uses the uniform
omitted means, the small reference tails and the sliding
bound $2|k|/N$. At an advance $j$ one can use as the common
remote sample the $2^j$ powers of the remote values at $s$
by (4). Write $d_j$ for the circular distance between the
two reference directions at that time.

First, $d_j<.4$ for $0\le j\le2J_0+2$. Suppose otherwise.
Rotate the distribution of remote unit values so the shorter
bisector at time $j$ is one, and write $X$ for the real
part of a sample. Averaging the two projections gives
$$
         \cos(\pi d_j)\mathbb E X\ge a,\qquad
         \cos(2\pi d_j)(2\mathbb E X^2-1)\ge a
$$
using the squared sample at the next time. The case
$d_j=1/2$ is already excluded by the first bound.
For $d_j\ge .4$ we have
$\mathbb E X\ge a/\cos(.4\pi)>.67$ and hence the
second expression is at most $1-2(.67)^2<.11$ if positive.
This contradicts $a>\rho/4$.

It follows that the initial difference belongs within
$O(2^{-2J_0})$ to
$$
      \mathcal C=\{0\}\cup
            \{\pm 2^{-j}/3:0\le j\le2J_0+1\}.                \tag{5}
$$
In fact up to the first distance $\ge1/4$ the distances
double. Thereafter, through the penultimate step, each
distance stays above $1/4$ since the next is above $.2$
and a distance in $(.2,.25]$ would give one at least $.4$.
On that part $d_{j+1}=1-2d_j$, with fixed point $1/3$.
Solving backwards proves (5). If the initial distance is
$\ge1/4$ the difference is within $O(2^{-2J_0})$ of
$\pm1/3$ itself.

### The remote rows rule out the last case

Suppose $s,s+2kh$ are regular, $|k|\le\delta N$, and
the fraction of nonregular starts
$$
                         s+(2r-i)h,\qquad N\le r<2N,
$$
is at most a small fixed $\zeta$. These are the reference
starts whose directions are the remote $f(s+2rh)$.
The fraction condition fails for at most
$O_{J_0,\zeta}(K)$ choices of $s$ in any fixed interior
by translating each $r$ and averaging. We claim
$$
                   \|f(s+2kh+ih)-f(s+ih)\|<1/4.              \tag{6}
$$

Indeed the remaining case from (5) places the reference
directions within $O(2^{-2J_0})$ of $z+1/3,z-1/3$
for some $z$ in turns. At the first $J_0$ advances the average
of their two projections is therefore, up to
$O(2^{-J_0})+o(1)$,
$$
 \tfrac12\mathbb E_r\big[-\Re e(2^j(w_r(s)+f(s+2rh)-z))\big].
$$
This uses $2^j$ invertible modulo three.
Split the rows into a bounded number of consecutive intervals
of diameter $\le\delta N$, each of length $\gg_\delta N$.
In each with a regular remote reference pick one such
direction $z_*$. All other regular directions there belong
to $z_*+\mathcal C$ up to $O(2^{-2J_0})$ by (5).
Thus averaging the projections over $0\le j<J_0$ gives
$$
 a\le \frac12\mathbb E_r
    \max_{u\in\mathcal C} V_{J_0}(w_r(s)+z_*-z+u)
            +O(\zeta+2^{-J_0})+o(1),
 \qquad V_n(x)=-\frac1n\sum_{j<n}\Re e(2^jx).
$$
Here $z_*$ can be arbitrary on entirely nonregular intervals,
whose mass is charged to $\zeta$.

Uniformly in $x$, $V_n(x)\le1/2+O(1/n)$ by summing
$X_{j+1}=1-2X_j^2$ for $X_j=-\Re e(2^jx)$ and applying
Cauchy. On Haar measure $\int |V_n|^4\ll n^{-2}$
by counting $2^a+2^b=2^c+2^d$ for the complex sum.
Consequently the integral of the displayed maximum is
$O(J_0^{-1/4})$ on Haar measure by (5). On each row
interval the empirical $w_r$ distribution converges to
$\rho\delta_0+(1-\rho)\,dx$ by the Poisson theorem,
uniformly also for the translates of this continuous test
by compactness for fixed $J_0$. This proves
$$
                  a\le\rho/4+O(J_0^{-1/4}+\zeta)+o(1),
$$
impossible on choosing $J_0$ large and $\zeta$ small.
This proves (6).

## 3. Summing along the ordinary doubling orbits

For fixed $|k|\le\delta N$, (6) bounds the number of
positions with $\|R(t;p,2kp)\|\ge1/4$ by $O_c(K)$ on
any fixed interior, by translating the base through $ih$.
Indeed the distance there is the one in (6) at $s=t-ih$.
All required shifts are $O(T)$ and fit inside $I$.
On the remaining positions the distance doubles exactly
at the next ordinary start. Charging each to the first
large distance costs $O(1)$ per large position, and the
run reaching the right boundary costs exponentially little
on a smaller fixed interior. Any integer $|k|\le20N$ is
a bounded sum of shifts from the initial range. Hence on
any fixed interior $J'$ and each such $k$,
$$
 \sum_{t\in J'}\|R(t;p,2kp)\|\ll K+2^{-c_{J'}|I|}.            \tag{7}
$$
We can absorb the final term if $K\ge1$.

Here is the detail removing it at $K=0$. It works whether
the retained reference was zero or one. Fix
$\sigma<\tau<\alpha$ and let $J'$ be an enlargement of $J$
still deleting a fraction greater than $\tau$ at both ends.
For $h=h_p$, write $Q_p=2^h$,
$y(t)=\operatorname{ctr} R(t;p,2p)$ and
$B_p(t)=R(t;p,p)$. By (6) the real $y$ doubles without
wrap throughout arbitrary fixed interiors and is exponentially
small there by looking farther ahead. Also
$$
  (Q_p+1) B_p(t)=y(t)\pmod1,\qquad
  \ell(t)=B_p(t)-y(t)/(Q_p+1)\pmod1
$$
has order dividing $Q_p+1$, doubles, and changes sign at
$t+h$. The exact formulas become
$$
 x_{r,0}^p(t)=-H_r y(t),\qquad
 x_{r,1}^p(t)=\ell(t)-(H_r-1/(Q_p+1))y(t)\pmod1,
 \qquad H_r=(Q_p^{2r}-1)/(Q_p^2-1).
$$
If $y=0$, all the even differences in (7) vanish there.
Otherwise the argument in
[§2 of the relative theorem](paired-intact-relative.md)
applies to this **single** prime, with $Q_p$ in place of
the common $Q$ and the opposite sign convention for the
parity term. More explicitly take a late interval starting
$\lceil\tau|I|\rceil$ after $\max J'$, of length a fixed
small positive fraction of $|I|$. The reference-zero
last-row sine gives a gain at least $|y(t)|/(N\sqrt m)$
on its signed event. If $\ell=0$ the same event gives
$|y(t)|/(2N\sqrt m)$ at reference one. Otherwise couple
the classes modulo $2h$ from
[§§3–4 of the joint proof](paired-intact-joint.md).
The reference-one gain at one member is
$\gg m^{-3}/(Q_p+1)$ outside the excluded events.
The errors $O(2^{8T}|y(t)|)$ are exponentially smaller
than this throughout the late interval. Thus
$$
       G_p^+\ge \frac{2^{\tau |I|}}{2N\sqrt m}|y(\max J')|.
$$
For positive $k\le20N$ the multiplier to $R(t;p,2kp)$
is at most $2^{80T}$. For negative $k$ translate the
starting point by $2kh$ first. The factor $|I|2^{80T}$
and $2N\sqrt m$ are absorbed in $2^{(\tau-\sigma)|I|}$.
This proves, for every such $k$ on slightly enlarged
interiors still deleting more than $\sigma|I|$,
$$
                  \sum_t\|R(t;p,2kp)\|\ll F_{i,p}.           \tag{8}
$$
Here we used $(c'-c)K\le F_{i,p}$. In particular the
right side in (8) may be replaced by $F_p$.

To include the odd term at the same prime use
$B_p(t)$ above in §3 of the excess proof. The error in
$g_{1,p}(t)=\Re(W_{1,p}(1-e(B_p(t))))+\text{error}$
has total absolute value $O(F_p)$ by (8). Pick any
threshold $c''$ strictly between $c$ and $3\rho/2$.
The number of gains at reference one above $c''$ is
$O(F_{1,p})$. The no-hit argument through $t+h$ uses
$(Q_p+1)B_p=R(t;p,2p)$ and (8), proving
$\sum_{t\in J}\|B_p(t)\|\ll F_{1,p}$. This proves (1).

## 4. Two distinct primes suffice with a factor $M$

We detail a circle-valued transfer. Let $H$ translate
physical starts by $h_0$, $D_s=H^s-1$, and put
$z(t)=2^t(2^G-1)S\bmod1$. Fix two distinct primes $p,q$.
Set $U=F_p+F_q$. We know on suitable fixed enlargements
of $J$ that
$$
      \sum_t\|D_pD_{2kp}z(t)\|+
      \sum_t\|D_qD_{2kq}z(t)\|\ll U\qquad (|k|\le20N).
                                                               \tag{9}
$$
All steps in this section are $O(T)$ in physical size.
At each use on a translated interval take a slightly larger
fixed interior for the preceding assertion. Only a bounded
number of such enlargements is needed.

For $|a|\le 4q$, $|b|\le2p$ set
$$
                     C_{a,b}=D_{ap}D_{2bq}z.
$$
For any $|s|\le20pq$,
$$
              \sum_t\|D_s C_{a,b}(t)\|\ll M U.               \tag{10}
$$
Indeed express $s=2k p+l q$ with $|l|\le p$,
$|k|\le 11q$, by coprimality. In the $2kp$ difference
expand $D_{ap}$ using $|a|$ signed steps $p$ and apply (9),
paying a further factor two for $D_{2bq}$. In the $lq$
difference expand $D_{lq}$ in $|l|$ steps and use (9)
with $k=b$ at $q$, paying a factor two for $D_{ap}$.
No product of the two expansion lengths occurs.

On $A=\mathbb Z/(2q)$, $B'=\mathbb Z/p$ use the canonical
nonnegative representatives to define $C_{a,b}(t)$.
In each variable its additive defect has total angular
distance $O(MU)$ summed in $t$, uniformly at every choice
of the two summands and the other variable. Indeed the
unreduced addition formula in $a$ translates the second term
by $ap$, and likewise in $b$ by $2bq$. Use (10). The discarded
multiple across the endpoint costs $O(MU)$ since
$D_{2qp}D_{2bq}z$ uses $2|b|$ shifts of the $q$ estimate
with $k=p$, and $D_{ap}D_{2pq}z$ uses $|a|$ shifts of
the $p$ estimate with $k=q$.

We use the following elementary stability fact. For any
$C:A\times B'\to\mathbb R/\mathbb Z$ and the coprime
orders above,
$$
           \mathbb E_{a,b}\|C_{a,b}\|\ll
       \mathbb E_{a,a',b}\|C_{a+a',b}-C_{a,b}-C_{a',b}\|
       +\mathbb E_{a,b,b'}\|C_{a,b+b'}-C_{a,b}-C_{a,b'}\|.
                                                               \tag{11}
$$
Write $u$ for the right side. For each $b$ choose
$\gamma_b\in\widehat A$ so
$\mathbb E_a\|C_{a,b}-\gamma_b(a)\|$ is bounded by
a constant times the first defect averaged at this $b$.
For large defect use zero. For small defect take a Fourier
coefficient of $f(a)=e(C_{a,b})$ of modulus at least $1/2$,
which exists by expanding
$\mathbb E_{a,a'} f(a)f(a')\overline{f(a+a')}$.
Transforming the translated equation at this frequency
and averaging in the remaining shift proves the bound,
using $4\|x\|\le|1-e(x)|\le2\pi\|x\|$.

Consequently $\Pr_{b,b'}(\gamma_{b+b'}\ne\gamma_b+\gamma_{b'})
=O(u)$ since each nonzero character has mean distance
from zero at least $1/(2\pi)$. Suppose this failure rate is
$\delta<1/10$, since otherwise (11) is immediate. For each
fixed $b$ the random difference $Z_b(x)=\gamma_{b+x}-\gamma_x$
is constant with probability $\ge1-2\delta$ over uniform
$x$. Indeed compare $Z_b(x)$ and $Z_b(x+y)$ for independent
uniform $x,y$ using the addition tests at $(b+x,y),(x,y)$.
The two inputs to $Z_b$ are independent. Calling the most
frequent value $\Gamma_b$, we have
$\Gamma_{b+b'}=\Gamma_b+\Gamma_{b'}$ by
$Z_{b+b'}(x)=Z_b(x)+Z_{b'}(x+b)$ and $6\delta<1$.
Coprimality forces this homomorphism to vanish. Thus
$\gamma_b=0$ outside an $O(\delta)$ fraction by the
original failure rate, proving (11).

Apply (11) at each $t$ and sum to get
$\mathbb E_{a,b}\sum_t\|C_{a,b}(t)\|\ll M U$.
This also holds **at each fixed pair**. In the first
variable express $a=(a-a')+a'$ and average over $a'$,
using the uniform summed defect. Use the same procedure
for the second variable. It also holds for the translated
or signed representatives in range by the same endpoint
bounds. Thus
$$
           \sum_t\|D_{ap}D_{2bq}z(t)\|\ll M U
                         \quad (|a|\le 2q,\ |b|\le p).        \tag{12}
$$
This argument needs only the integral size of each
individual defect. Taking a maximum of the defects at
each $t$ before summation could lose additional powers
of $M$.

To finish take $d\le2M$ and even $v\le8D$. Write
$d=a p+b q$ with $|a|\le q$, $|b|\le p$ using a
representative of $a$ with $|a|\le q/2$. For $D_{ap}D_v$
use $v=2k p+2l q$ with $|l|\le p$, $|k|\le 6N$.
The first term costs $O(MU)$ by (9), the second by
(12). For $D_{bq}D_v$ make a **different** such choice
with the primes interchanged. This proves the first
inequality of (2).

For the full $L_J^*$ use §2 of the excess proof and
its argument (5), controlled by the bound for even
tests on a larger fixed interior and
$\#\{g_{1,p}>c''\}\ll F_{1,p}$. This gives the second
part of (2). Taking one of $p,q$ to minimize the cost
proves the asserted one-exception conclusions.

## 5. No growing loss on every positive proportion

Apply (2) of
[the majority factorization](paired-intact-majority.md)
with every original row and any fixed positive-density
family of primes. By (1), on a slightly enlarged interior,
$$
                      L_J\ll_\epsilon\mathbb E_p F_p
$$
for every such family of relative size at least $\epsilon$.
Using the least costs as that family proves the first
part of (3). The second follows by the same odd-term
argument as at the end of §4. For this use the even bound
on a larger fixed interior, splitting the exceptions.
Thus (3) also holds with $\sum_t\mathbf1_{g_{i,p}>c}$
in place of the positive excess, up to a constant, by
$g_{i,p}\le2$.

These bounds are compatible with exact agreement at every
prime and zero on both sides. They do not imply a fixed
positive gain at the same start for the two references.
