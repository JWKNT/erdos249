# Every-start slot cancellation with a large prime factor through .888m

The contribution of a slot to the [disjoint trial](paired-disjoint.md#1-the-statistic)
is a signed multiple of the original sum over proper divisors.
Here we keep the entire slot on the rows where its input has a large
prime factor. Comparing two possible small primes in a cofactor
eliminates its totient. The remaining linear congruence can be counted
uniformly in the physical start.

## 1. Statement and notation

Let $X$ be a large integer and put
$$
 m=\lfloor\log_2 X\rfloor+1,\quad P=m/10,\quad
 \Pi=\prod_{p\le P}p,\quad N=\lfloor X^{.8}\rfloor,\quad
 \lambda=.1/\ln2 .
$$
Use $D=4p_*\Pi$ with $p_*$ any prime in $[m^3,2m^3]$, or $D=4\Pi$.
The former is exactly six times the step of the disjoint trial,
the spacing in any one of its four remote columns.
In either case $D=X^{\lambda+o(1)}$ by the prime number theorem,
$v_2(D)=3$ and all prime factors of $D$ are at most $2m^3$.
Let $r$ be uniform among any $N$ consecutive integers with
$X\le z=z_*+Dr\le5X$, for any integer $z_*$. Write
$$
 g=(z_*,D),\quad H=D/g,\quad x=z_*/g,\quad W=z/g=x+Hr,\quad
 \tau=DN/X .
$$
Thus $(x,H)=1$, $g\le X^{.145}$ and $\tau/H=gN/X$.
Write $P^+(n)$ for the largest prime factor with $P^+(1)=1$.
Use $e(t)=\exp(2\pi i t)$ and let $\|t\|$ denote the distance to
the nearest integer.

Define the sum at this address by
$$
 V(z)=\sum_{\substack{d\mid z,\ 1<d<z\\(z/d,\Pi)=1}}\varphi(d)
     =z F_P(g)-\chi(g)-\varphi(z),\qquad
 F_P(g)=\prod_{p\le P,\ p\mid g}(1-1/p),\quad
 \chi(g)=\mathbf1_{(g,\Pi)=1}.
$$
Indeed, factoring off the entire part of $z$ supported on primes
through $P$ and summing totients on divisors of the remaining
factor gives $z F_P(z)$ before endpoint removal. Here $\Pi\mid D$,
so $F_P(z)=F_P(g)$ and $\chi(z)=\chi(g)$.
Put $C=gF_P(g)$. This is integral, $g/m\ll C\le g$ by comparison
with the product over all integers from 2 to $\lfloor P\rfloor$,
and $v_2(C)=o(m)$ uniformly. Apart from the factor at 2 the valuation
is bounded by $\sum_{3\le p\le P}v_2(p-1)$. At each of the first
$\lceil 2\log_2\ln m\rceil$ levels use $\pi(P)$ as an upper bound
on the count, and at every higher level $a$ use $P/2^a$.

Supply the same record $\mathcal R(r)$ as in
[Slot Rank §1](paired-intact-slot-rank.md#1-a-slot-and-the-complementary-list).
With $J=\lfloor c\sqrt m\rfloor$ for a sufficiently small absolute $c>0$,
give $r\bmod 2^{J+1}$ and the valuations of at most $100J$ prescribed
integer affine forms of $r$ at all primes $p\le 2^J$. Cap each valuation
at $1+\lfloor\log_p 2^J\rfloor$, including when the form vanishes.

**Theorem.** Let $I$ be any interval of rows. For each positive integer
$u$ one may also prescribe any interval $I_u$ of possible primes,
including the whole line. Write $p=P^+(W)$ and $Q=2^j$. Uniformly for
all the above choices, every complex multiplier $|f|\le1$ of the
record, and integers $.04m\le j\le .888m$, $1\le|l|\le X^{.0001}$,
$$
 \boxed{\displaystyle
 \mathbb E_r\,\mathbf1_{r\in I}\,
      \mathbf1_{\{p>X^{.201}/g,\ p\in I_{W/p}\}}\,
          f(\mathcal R(r))e(l V(z)/Q)=o(1).
 }                                                              \tag{1}
$$
In particular one may raise the cutoff to $X^{.73}/g$ or
$X^{.735}/g^3$. Negative $l$ allows either original sign.
The estimate is normalized by the full $N$. It leaves the
rows with $P^+(W)\le X^{.201}/g$ untreated and does not bound
the phase of the intact list of slots.

We can discard repeated largest primes on this range at cost
$O(X^{-.056}+\sqrt{5X}/N)$, since $p>X^{.056}$ and
the probability of $p^2\mid W$ for each such prime is
$\le p^{-2}+1/N$. Thus $W=up$ with $p>P^+(u)$ and $p\nmid g$.
On every remaining row
$$
 V(z)=D_u p+\varphi(gu)-\chi(g),\qquad D_u=C u-\varphi(gu).
$$
We first handle $p>X^{.603}/g^3$ in §§2–4, and then the
intermediate primes in §5.

## 2. Removing exceptional cofactors

On $p>X^{.603}/g^3$ we have
$$
 u\le 5X^{.397}g^2\le 5X^{.687}.
$$
Put
$$
       M_1=X^{.8},\qquad M_2=X^{.6}g,\qquad
       \delta=.00002,\quad \beta=.000001.
$$
Call $u$ bad if for $i=1$ or $2$ and some integer $1\le k\le X^\delta$
one has
$$
             \left\|\frac{k l H^i D_u}{Q}\right\|
                             \le X^\delta u/M_i.                \tag{2}
$$
The probability on this branch with a bad $u$ is $o(1)$, uniformly.
Make all removals before expanding the bounded record weight.

Take $0<\alpha<\beta$ fixed, eventually sending
$\alpha\downarrow0$. Require some simple prime factor
$q\in(X^\alpha,X^\beta]$ of $W$, necessarily a factor of $u$.
Its absence costs at most $1/\ln(\beta/\alpha)+o(1)$ by
Chebyshev. Indeed the count of distinct prime factors in this band
has mean $\ln(\beta/\alpha)+o(1)$ and variance at most that
plus $o(1)$ by the reciprocal prime sum and one- and two-prime
counting on the progression. Each divisibility costs $O(1/N)$
in rounding, for total error $O(X^{2\beta}/N)$ in the first
two moments.
Squares cost $O(X^{-\alpha}+X^\beta/N)$, since all such primes
are coprime to $D$.

Fix $i$, write $u=aq$ with $q\nmid a$, and take $U\le u<2U$
dyadically. At fixed $a$ if at most one $q$ can satisfy (2)
for **any** allowed multiplier, the total reciprocal cost of
these isolated choices is $O(X^{-\alpha}\ln X)$ for this
dyad. Otherwise take two different such primes $q,q'$,
possibly with different multipliers $k,k'$. Multiply their
two relations by $k'(q'-1)$ and $k(q-1)$, respectively,
and subtract. The terms involving $\varphi(ga)$ cancel because
$\varphi(gaq)=\varphi(ga)(q-1)$. Thus
$$
      \left\|\frac{Ta}{Q}\right\|\le w,\qquad
      T=K |l| H^i C |q-q'|,\quad K=kk'\le X^{2\delta},
          \qquad w=X^{.000043}U/M_i.                           \tag{3}
$$
Indeed the initial error is $O(X^{2\delta+\beta}U/M_i)$.
Using $G=\log_X g$ and $s_1=\lambda$, $s_2=2\lambda-G$ gives
$$
 X^{s_i-o(1)}\le T\le X^{s_i+.000141+o(1)},\qquad
 (T,Q)\le X^{.000141+o(1)}.                                   \tag{4}
$$

For fixed $K,q,q'$ the count of $1\le a\le2U$
satisfying (3), divided by $U$, is bounded by either of
$$
 O\left(w+\frac{(T,Q)}Q+\frac{wQ}U\right),
              \qquad
 O\left(w+\frac TQ+\frac{wQ}{TU}\right).                      \tag{5}
$$
Counting complete periods modulo $Q/(T,Q)$ plus
a partial period naively adds $1/U$. If $(T,Q)/Q>w$, the
only permitted residue is zero, so positive integers $a$
cost at most $2U(T,Q)/Q$ with no additive term. Otherwise
$1/U\le wQ/U$. The second estimate counts intervals around
multiples of $Q/T$. Positive multiples meeting the range
number $O(UT/Q)$ since $w<1/2$, and the zero multiple
contributes at most $wQ/T$ positive integers.

Use the first estimate for $j\le .5m$. Then
$w\ll X^{-.057}$, $(T,Q)/Q\le X^{-.0398+o(1)}$
and $wQ/U\ll X^{-.0999}$. Above $.5m$ use the second.
Here $T/Q\ll X^{-.21}$ and
$$
   \frac{wQ}{TU}\le
    \begin{cases}
     X^{.000043+.888-.8-\lambda+o(1)}, & i=1,\\
     X^{.000043+.888-.6-2\lambda+o(1)}, & i=2 .
    \end{cases}
$$
The second exponent is below $-.00049$ before the $o(1)$
loss. Summing over $K,q,q'$ costs at most
$X^{2\delta+2\beta}=X^{.000042}$. Since each occurrence
costs at most $1/U$ in reciprocal weight, all paired
possibilities together cost $O(X^{-.0004})$ per dyad.
The reciprocal weight bounds the proportion of rows up to
an absolute constant, since for fixed $u$ the number of
rows with $u\mid W$ is at most $N/u+1\ll N/u$.
Sum dyads, then let $\alpha\downarrow0$ to prove the claim.
The isolated-prime estimate has no multiplier loss and the
record budget below is independent of $\alpha$.

## 3. Vaughan bounds at every remaining cofactor

Uniformly in a cofactor $u$ outside (2) with $(u,H)=1$ and every rational
$t$ of denominator $\le X^{.000001}$, write
$$
    \alpha_i= l H^i D_u/Q+t H^{i-1}u,\qquad
    Y=X/(gu),\quad R=\tau Y/H=N/u,\quad
    \rho=.00001,\quad R_i=M_i/u .
$$
The two scales satisfy
$$
 R_1\asymp R\gg X^{.403}/g^2,\qquad
 R_2\asymp\tau^2Y/H^2\gg X^{.203}/g.
$$
For each $i$ choose a reduced Dirichlet approximation
$a_i/q_i$ to $\alpha_i$ with
$$
 q_i\le R_i X^{-\rho},\qquad
 |q_i\alpha_i-a_i|\le2X^\rho/R_i,\qquad
 |\alpha_i-a_i/q_i|\le 1/q_i^2 .
$$
Use denominator cap $\lfloor R_i X^{-\rho}\rfloor$.
If $q_i\le X^\rho$, multiplying by the denominator of $t$ gives
(2) since $.000001+\rho<\delta$. Hence $q_i>X^\rho$.

For $i=1,2$ and $1\le L\le R_i X^{-\rho}$, or a fixed constant
multiple of this upper bound, one has
$$
 \sum_{1\le v\le L}\min\left(R_i/L,1/\|v\alpha_i\|\right)
                         \ll R_i X^{-\rho+o(1)}.                \tag{6}
$$
Indeed in blocks of at most $\lfloor q_i/2\rfloor$ consecutive
indices the frequencies have separation $\ge1/(2q_i)$.
When $L<q_i/2$ they also have that separation from zero,
so the cost is $O(q_i\ln(2q_i))$. Otherwise the cost is
$O((1+L/q_i)(R_i/L+q_i\ln(2q_i)))$, which suffices by
the two bounds on $q_i$.

We claim for any interval inside $[Y,5Y]$ of length
$O(\tau Y)$ that
$$
 \sum_{\substack{p\ {\rm prime\ in\ interval}\\
              p\equiv x/u\bmod H}}
              e\left(lD_u p/Q+t(up-x)/H\right)
                     \ll R X^{-\rho/2+o(1)}.                  \tag{7}
$$
Consider first the sum weighted by the von Mangoldt function
on all integers in this class and interval. With
$V_0=\lfloor X^{.201}/g\rfloor$, Vaughan's identity gives
$$
 \Lambda=\mu_{\le V_0}*\log-\mu_{\le V_0}*\Lambda_{\le V_0}*1
             +\Lambda_{\le V_0}+\mu_{>V_0}*\Lambda_{>V_0}*1 .
$$
Here $*$ denotes Dirichlet convolution, $1$ the constant function
and subscripts restrict the supported arguments. This follows from
$\Lambda*1=\log$ and $\mu*1=\mathbf1_{n=1}$. On this branch
$Y\gg X^{.603}/g^3$, so $V_0=o(Y)$ and the short term misses
the interval. In the first two convolutions
fix the initial product $v\le V_0^2$ with $(v,H)=1$.
The remaining variable is on one progression of length
$O(R/v)$ with step frequency $v\alpha_1$. On each dyad
$v\asymp L$ use (6) with $i=1$ and upper argument $2L$.
This gives $R X^{-\rho+o(1)}$ in total, since
$V_0^2/R_1\ll X^{-.001}$ and the logarithmic and divisor weights
cost $X^{o(1)}$ by partial summation.

In the last convolution use factors $a,b>V_0$ with
$a\asymp A,b\asymp B$, $AB\asymp Y$, with separate coefficients
$\mu(a)$ and $\sum_{d\mid b,d>V_0}\Lambda(d)\le\ln b$. Put
$$
 L_A=\tau A/H,\qquad L_B=\tau B/H .
$$
Both are $\gg X^{.001}$ and $L_A L_B\asymp R_2$.
After Cauchy in $a$, the pair $b,b'$ must satisfy
$b'-b=Hv$ with $|v|\ll L_B$ to share an $a$.
The sum over $a$ is on one progression in the intersection
of the two product intervals. Its length is $O(L_A)$ and
its step frequency up to sign is $v\alpha_2$. Thus the
squared box contribution is bounded by
$$
 X^{o(1)} AB\left(L_A+\sum_{1\le v\ll L_B}
                \min(L_A,1/\|v\alpha_2\|)\right)
          \ll R^2 X^{-\rho+o(1)}
$$
by (6), since $AB L_A L_B\asymp R^2$. The diagonal
cost is absorbed by $L_B\gg X^{.001}$. Sum the dyads, remove
prime powers at cost $O(\sqrt Y m^2)$, and remove the log
weight by partial summation, uniformly for all subintervals.
Indeed $\sqrt Y/R\ll X^{-.1015}g^{1/2}\ll X^{-.029}$ by the lower bound
on $Y$. This proves (7).

## 4. Approximation of the records

We give the version of [Slot Rank §6](paired-intact-slot-rank.md)
needed for both branches. Allow up to $200J$ forms in the record.
For $E=X^{.000001}$ a multiplier $|f|\le1$ admits an approximation
$\sum_t c_t e(tr)$ with rational denominators at most $E$ and
$\sum_t|c_t|\le E$. On **any** interval of $L$ integers the sum of
the absolute errors is
$$
                        O\big(L e^{-\Omega(J)}+E\big).
$$
The constants are uniform in the forms and the multiplier.

To see this, fix the dyadic class of $r$, which includes the capped
valuations at 2. At each odd prime strip the forced common valuation
of both coefficients of each form up to its cap. Forms already
at the cap are fixed. For any remaining form and any positive extra
depth $a$ within the remaining cap, reaching that depth either is
impossible or requires one class modulo $p^a$. Write $B_{p,a}(r)$
for the event that at least one form reaches extra depth $a$.

View evaluation at a record as integration against a product of
point masses, one per odd prime. At $p$ approximate the vector of
extra depths by truncating every entry at $a$ and call the resulting
point mass $\nu_{p,a}$. Expand the exact point mass in the telescoping
sum of $\Delta_{p,0}=\nu_{p,0}$ and the successive differences
$\Delta_{p,a}=\nu_{p,a}-\nu_{p,a-1}$. The latter have total variation
at most $2\mathbf1_{B_{p,a}(r)}$ and depend only on $r\bmod p^a$.
Extend $f$ by zero to any unrealized record vectors.

Group odd primes by $2^{w/2}<p\le2^w$ for $w=J,J/2,J/4,\ldots$
while $w\ge1$. In each block keep all products of differences with
$\sum_p a_p<K$, where $K=\lceil C_0 J\rceil$ for a sufficiently
large absolute $C_0$. The block error in total variation is at most
$$
 B_w(r)=\sum_{\sum_p a_p=K}
        \prod_{p:\,a_p>0} 2\mathbf1_{B_{p,a_p}(r)} .
$$
Indeed expand one prime at a time. When the depth budget remaining
is $a>0$, collect the tail at that prime as the exact mass minus
$\nu_{p,a-1}$, of variation at most $2\mathbf1_{B_{p,a}(r)}$, and
leave all later coordinates exact. The total error is thus bounded
by $\prod_w(1+B_w(r))-1$ by expanding the product around the exact
block masses.

On uniform residues at all the relevant prime powers the blocks are
independent by the Chinese remainder theorem. The mean of $B_w$ is
bounded by
$$
 2^{-K}\prod_{p\ {\rm in\ block}}
       \left(1+400J\sum_{a\ge1}(2/p)^a\right)
       \le 2^{-K}\exp(O(J)),
$$
by the bounded reciprocal prime sum in each block. Thus the mean
of the total majorant is $e^{-\Omega(J)}$. Expanding this majorant
or the retained products costs $\exp(O(J^2))$ in total absolute
coefficients of residue indicators, with moduli also at most
$\exp(O(J^2))$. In detail there are at most
$(K+1)2^{wK}$ depth vectors per block by listing up to $K$ primes
with repetition. For a vector its weight is bounded by $2^K$
and the modulus by $2^{wK}$. Multiply over blocks using
$\sum w\le2J$, and if needed sum over the $2^{J+1}$ dyadic classes.
Rounding each class count on an interval costs at most one. The
error majorant works simultaneously for every dyadic class.
A residue indicator has Fourier coefficient sum in absolute
value equal to one. Taking $c$ sufficiently small so all these
$\exp(O(J^2))$ costs are at most $E$ proves the approximation.

For $p>X^{.603}/g^3$ the approximation error is charged just once
on the original rows after the removals of §§1–2. The small prime
in §2 was only used to estimate the number of bad rows. For
fixed $u$ the remaining conditions are interval cuts on $p$ in
$[Y,5Y]$ and the class $x/u\bmod H$. The row interval restricts
$p$ to length $O(\tau Y)$ and $tr=t(up-x)/H$ in (7).
The constant phase from $\varphi(gu)-\chi(g)$ has modulus one.
Summing (7) costs $O(N\ln X)$ in total $R$, and
$E X^{-\rho/2+o(1)}\ln X=o(1)$. This proves (1) on this branch.

## 5. One prime above the progression scale

It remains to estimate the part of (1) on
$$
                   X^{.201}/g<P^+(W)\le X^{.603}/g^3.     \tag{8}
$$
In this intermediate region use Cauchy directly on the
largest prime.

Remove repeated largest primes and require a simple mark
$q\in(X^\alpha,X^\beta]$ under the same conventions as §2.
Use the least such simple prime, specifying the decomposition
$$
                 W=q p b,\qquad p=P^+(W).
$$
The conditions $(q,gb)=1$ and minimality of $q$ involve only
$q,b$, since $p>X^{.201}/g>X^{.056}$, and the condition
$p>P^+(b)$ is an interval restriction on $p$ at fixed $b$.
We have the exact identity
$$
             V(z)=Cqpb-\varphi(gb)(q-1)(p-1)-\chi(g).
$$
Use dyads $q\asymp Z$, $p\asymp A$, $b\asymp B$,
$ZAB\asymp X/g$, and put
$$
      L_A=\tau A/H,\qquad L_B=\tau B/H .
$$
On contributing boxes $L_A\gg X^{.001}$,
$L_B\gg X^{.197}g^3/Z$ and
$L_A L_B\asymp X^{.6}g/Z$. Indeed
$B\gg X^{.397}g^2/Z$ by the upper bound in (8).

For each such box sum over $q,p$ on the outside and $b$
on the inside. Apply Cauchy in the outside variables, with
first factor $O(ZA)$ in the squared bound, and extend the
nonnegative square to all integers $p$ in the dyad using
the displayed polynomial formula on the extra terms.
After expanding, $b,b'$ have to be coprime to $H$ and satisfy
$b-b'=Hv$, $|v|\ll L_B$ to have a common $p$.
The inner $p$ sum is in one class modulo $H$ in an interval
of length $O(\tau A)$, with step frequency
$$
 \xi_{q,b,v}=\frac{lH}Q
       \left(CqHv-(q-1)
             (\varphi(gb)-\varphi(g(b-Hv)))\right).             \tag{9}
$$
All interval restrictions, including $p>\max(P^+(b),P^+(b'))$
and $p\in I_{qb}\cap I_{qb'}$, are preserved. The sum also contains
the product of the first record multiplier with the conjugate
of the second. The normalization is
$$
                ZA\cdot ZB L_B L_A\asymp N^2.                 \tag{10}
$$

Call a triple $q,b,v$ exceptional if
$\|k\xi_{q,b,v}\|\le X^\delta/L_A$ for some integer
$1\le k\le X^\delta$. For each $b$ there are
$$
            O\big(L_B+Z L_B X^{-.0004}\big)                   \tag{11}
$$
such $q,v$, including the diagonal. Indeed the diagonal costs
$O(Z)\ll L_B$. For fixed $v\ne0$ an isolated $q$ costs
one choice, independently of $k$. Otherwise use two primes
$q,q'$ with multipliers $k,k'$, and take the linear
combination in §2. The totient difference cancels,
yielding, with $K=kk'$,
$$
     \left\|\frac{K l H^2 C(q-q') v}{Q}\right\|
                            \le X^{.000043}/L_A .
$$
Apply (4)–(5) with $i=2$, $|v|\ll L_B$ in place of $a\le2U$
and $w=X^{.000043}/L_A$. In particular $w\ll X^{-.000957}$,
and in both terms involving $w/U$ the replacement is
$$
     w/L_B\ll X^{.000043+\beta-.6}/g .
$$
Thus through $.5m$ the term $wQ/L_B$ is $\ll X^{-.0999}$,
and above it the corresponding real-interval term is at most
$X^{.000043+\beta+.888-.6-2\lambda+o(1)}$.
The cost of $K,q,q'$ remains at most $O(X^{.000042})$.
The resulting bound for the paired choices is $O(L_B X^{-.0004})$,
which proves (11).

For exceptional triples use just $O(L_A)$ on the inner sum
with the original bounded multipliers. This is before any
record expansion. For the others write $p=p_0+H i$.
Both row indices $(q b p-x)/H,(q b'p-x)/H$ are integral
affine forms of $i$. Consequently the product of the
record multipliers, with the second conjugated, depends on
at most $200J$ affine forms in $i$ with the same valuation caps,
plus $i\bmod 2^{J+1}$.
Apply §4 to this interval in $i$ directly.
The approximation error in the unnormalized sum is
$$
            O\big(L_A e^{-\Omega(J)}+X^{.000001}\big).
$$
The main expansion, including the dyadic classes, has total absolute
weight and denominator bound at most $X^{.000001}$.
For a rational twist $s$ of denominator $k\le X^{.000001}$
we have
$$
      \|\xi_{q,b,v}+s\|
           \ge \|k\xi_{q,b,v}\|/k
                         > X^{\delta-.000001}/L_A.
$$
Geometric summation therefore bounds the expanded main sum by
$O(L_A X^{-.000018})$. By (10)–(11) the normalized squared
contribution of a box is at most a constant times
$$
             Z^{-1}+X^{-.0004}+e^{-\Omega(J)}+X^{-.000018}.
$$
Here $Z\gg X^\alpha$ at fixed $\alpha$. This absorbs $O(m^3)$
dyadic boxes after taking square roots. Let $\alpha\downarrow0$
after passing to the limit exactly as in §2, proving (1).

## 6. Size of the remaining smooth branch

The [every-start largest-prime law (1)](paired-intact-large-factor.md)
applies to both $D=4p_*\Pi$ and $D=4\Pi$ and to any starting
row as in §1. Indeed [Large Factor §§2–5](paired-intact-large-factor.md#2-counting-prescribed-large-factors)
use a unit progression with stride $R=H$, initial point
$\asymp X/g$ and interval length $HN$. Their scale relations
(3) are unchanged. The product of the full powers of repeated
prime factors of $H$ divides $8$ and every prime factor is at
most $2m^3$ in either case.

Set $G=\log_X g$ and take $x=(.201-G)/(1-G)$ in that law.
This lies in a fixed compact subinterval of $(0,1)$.
For the Dickman function $\mathcal D$, equal to one on $[0,1]$
with $t\mathcal D'(t)=-\mathcal D(t-1)$ for $t>1$, we obtain
$$
 \Pr_r(P^+(W)\le X^{.201}/g)
    =\mathcal D\left(\frac{1-G}{.201-G}\right)+o(1)
        \le \mathcal D(1/.201)+o(1)<.000381+o(1)
$$
by monotonicity. Taking all $I_u$ unrestricted in (1) and using
the triangle inequality on these remaining rows proves
$$
 \boxed{\displaystyle
 \left|\mathbb E_r\,\mathbf1_{r\in I}\,
 f(\mathcal R(r))e(l V(z)/Q)\right|
 \le .000381+o(1).}
$$
This applies to the entire slot at all the stated depths and
harmonics. The smooth branch itself has only been bounded by its mass.

Here is an integer certificate. On a mesh of spacing $1/n$,
bound the integrand $\mathcal D(t-1)/t$ on each segment by
its endpoint values and round outwards. Use the mesh point
just to the left of $1000/201$.

~~~python
from collections import deque
n = 10**6
s = 10**15
d = deque([(s,s)]*(n+1))
for i in range(n+1,1000*n//201+1):
    a,b = d[-1]
    x,y = d.popleft()
    z,w = d[0]
    d.append((a-(y+i-2)//(i-1), b-z//i))
assert d[-1][1] == 380788133878
~~~
