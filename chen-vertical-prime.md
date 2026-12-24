# Descent through a variable prime and a prescribed gap divisor

We extend the [descent through powers of three](chen-vertical.md)
and its [simultaneous cycles](chen-vertical-cycle.md) to a prime
that may grow with the scale. In the range $P\asymp\ln\ln X$ we
can make every gap, even after all the divisions, a multiple of
$2^P-2$. This uses a congruence on the lines of equal weight.
It leaves the separate allowance for rounding the real tails intact.

## 1. Parameters and conclusions

Write $L=\ln X$, $B=\ln L$, $Q=B^2/\ln B$ and
$R_0=\lfloor2B-B^{4/5}\rfloor$. Let $P$ be any prime with
$$
             P\equiv3\pmod4,\qquad 3\le P\le L.
$$
We keep $P_j$ for the integer prefixes and write
$a_j=\varphi(j)/2$, $T_j=\sum_{k\ge0}2^{-k-1}a_{j+k}$.
Fix $\sigma,\eta,\epsilon>0$ with $\sigma+\eta+\epsilon<2$
and $0<\tau<\zeta(2)\sigma^2/2$. Take any integer
$$
                          1\le A,\qquad A\ln P\le\tau Q.
$$
Let $N$ be odd, divisible by $P$, with
$$
        \ln N=o(B\ln B),\qquad \ln\gcd(N,P-1)=o(B).           \tag{1}
$$
One can always use $N=P$. For $P=o(B\ln B)$ we can use
$N=2^{P-1}-1$ by Fermat's theorem.

In any prescribed interval of length
$H_0=\lfloor X\exp(-c_0L/B)\rfloor$ in $[2.49X,2.51X]$,
for sufficiently small fixed $c_0>0$, there are $X^{1-o(1)}$
disjoint pairs $n>v$ with
$$
 n+1=P^A b,\qquad v+1=P^A b',\qquad P\nmid bb',\qquad
                            2N\mid b-b'.
$$
The [array of visible drops](chen-vertical.md#1-an-array-of-visible-drops)
holds with $P$ in place of three and the following increment law.
For $x_i=P^i b$, $y_i=P^i b'$ and
$D_i=a_{x_i}-a_{y_i}$, $D_*=a_n-a_v$,
$$
    2D_*+D_A=0,\qquad D_*=-\frac{P-1}{2}P^{A-1}D_0\ne0,
    \qquad D_i=(P-1)P^{i-1}D_0\quad(1\le i\le A).             \tag{2}
$$
In particular the original levels are $m,r,m+2$,
where $r=1+v_2(D_*)\le R_0-\eta B$ and $m>R_0$.
Each lower row $0\le i<A$ drops from above $R_0$ to
$r+\mathbf1_{i>0}$ and then has at least
$\lfloor\eta B/2\rfloor$ one-bit increases.
We retain the individual prefix and neighboring divisibilities,
real lower bounds, visibility and odd pairings there, with
$X_i=X/P^{A-i}$. We can still prescribe equality of any tag
on individual centers of cardinality at most
$2^{(2-\sigma-\eta-\epsilon)B}$.

All estimates are uniform with the indicated fixed margins and
fixed rates in (1). Section 5 gives a slightly larger range
for the particular divisor $2^P-2$.

## 2. The prime factors and the compatible multipliers

Use the [short-gap slot construction](chen-short.md#1-a-larger-pool-of-primes)
with an odd $s=\sigma B+O(1)$ and the fixed exponents there,
including the margins in the [fixed-gap proof](chen-gap-fiber.md#1-the-centers-and-the-uniform-estimate).
Omit $P$ from the [allocation](chen-divisors.md#5-an-improvement-using-repeated-small-primes).
If $P\le s^2$ this deletes at most $O((\ln s)^2)$ in its
logarithmic estimate. Every slot prime has the form
$x=1+2u_i v_i$ in $[R,R^2]$, $R=X^{\epsilon_0/s}$, with
$P\nmid u_i$ and every prime factor of $v_i$ above $L^{100}$.
Write $c$ for the first product and $d$ for twice the second.
As usual
$$
   \varphi(c)=GC,\qquad \varphi(d)=GD,\qquad G=2^s G_o.
$$
Here $C,D$ are products of residuals $v_i$. In particular
$P\nmid cdGCD$. Require also $(D,N)=1$. This costs $o(1)$
of the reciprocal mass. Indeed for each prime $r>L^{100}$
dividing $N$ the per-slot probability of $r\mid v_i$ is
$O(BL/r)$ by the slot count, and there are $O(B\ln B)$
such primes at most.

We will need many slots $x$ of the first product $c=c_0x$
with
$$
                          1+c_0 x^2\not\equiv0\pmod P.         \tag{3}
$$
Here are details ensuring this uniformly. For each allowed class
$x\equiv a\pmod P$, $a\ne0,1$, the reciprocal weight in one
slot is
$$
                    \asymp\frac1{B\varphi(2u_i)(P-2)}.
$$
Indeed in the [slot sieve](chen-short.md#1-a-larger-pool-of-primes)
the initial progression now has modulus $2u_iP$. The local factor
at $P$ is removed from the survival product, since $P\nmid v_i$
is automatic. The other densities are unchanged, so the product
is $\asymp1/B$. Use the upper and lower linear sieve at parameter
three as there. The additional modulus factor $P\le L$ still
leaves every modulus below $(\ln R)^{400}$ eventually, and the
Siegel–Walfisz error is negligible even per class. The same
bounds hold after deleting any $L^{O(1)}$ individual primes
from the slots.

For $P$ above a sufficiently large absolute constant, fixing
all other slots leaves at most two forbidden classes in (3).
The expected proportion of bad slots in $c$ is therefore
$O(1/P)$, before the pair coprimality filters. Discard products
with more than half their slots bad. This retains a fixed positive
proportion of the mass, uniformly for each pair of allocations.
The original coprimality failures still cost $o(1)$.
For the bounded primes $P$ instead require all first-product
slots to be $-1\bmod P$. The cost is $O(s)$ in the logarithm.
The original filters still cost $o(1)$ in relative mass by
their individual slot bounds, and (3) holds in every slot
since $s$ is odd. These restrictions are permutation
invariant, so every retained multiplier pair still has $(s!)^2$
ordered representations.

Put $d^+=P^A d$ and $S_0=P^{A-1}$. The reciprocal mass
$\mathfrak P=\sum 1/(cd^+)$ over the retained pairs satisfies
$$
 \mathfrak P\ge\exp(-O(B^2)),\qquad
 \ln(G\mathfrak P/L^2)\ge
       (\zeta(2)\sigma^2/2-\tau+o(1))Q.                       \tag{4}
$$
For two independent multiplier pairs under these weights the
congruence
$$
             C(1+1/c)\equiv C'(1+1/c')\pmod{S_0}              \tag{5}
$$
has probability $\ll B^{O(1)}/S_0$. Indeed at least half the
ordered representations of the first pair have a good last
slot. Bound the mass of these representations before the
coprimality and majority filters, retaining the class restriction
in the bounded-prime case. Fix the other slots and allocations.
The last slot must give a prescribed value of
$(x-1)(1+1/(c_0x))$ modulo $S_0$, since $C=C_0(x-1)/(2u_i)$
with $C_0,2u_i$ units at $P$. If $S_0>1$ there are at most
two roots modulo $P$, by clearing the denominator. Each good
root lifts uniquely by (3), since the derivative is
$1+1/(c_0x^2)$. Together with $x\equiv1\pmod{2u_i}$ this
gives reciprocal weight $O(1/\varphi(2u_i S_0))$ by
Brun–Titchmarsh on dyadic subintervals, as
$2u_i S_0=X^{o(1/B)}$. Dividing by the slot weight proves the
bound. For $S_0=1$ it is immediate.

## 3. Local supply and the lines

Take the three auxiliary primes $z_i$ of the
[large multiplier count](chen-short.md#2-large-primes-in-the-chen-multipliers),
with the extra restriction $z_i\not\equiv1\pmod P$.
Their reciprocal masses are still bounded above and below by
positive constants. In the original class $9\bmod16$ the
extra restriction retains fraction $(P-2)/(P-1)$ up to $o(1)$
by Siegel–Walfisz. The other exclusions cost $o(1)$ as before.

Use the [localized prime estimate](chen-interval.md#2-a-prime-estimate-at-the-shorter-length)
directly, as in [the localized descent](chen-vertical.md#6-locating-the-top-pair).
In its bad conductor list no $f$ has $f/(f,P^A)\le L^{500}$.
Indeed such $f$ has $\ln f=O(B^2)$, so with $c_0$ small the
same classical region excludes nonexceptional zeros up to
$(X/H_0)L^{1000}$. An exceptional primitive real conductor
would be squarefree at $P$ and thus at most $P L^{500}\le L^{501}$.
Siegel's estimate with exponent $1/1000$ excludes its zero
in the stated strip, since $L^{-501/1000}\gg B/L$ with ratio
tending to infinity. Exclude all primes other than two and $P$
dividing bad conductors from the slot and auxiliary prime choices.
For either slope $h=c,d^+z_1z_2z_3$ this gives
$f/(f,h)>L^{500}/2$ for every bad conductor. Thus the proof
uses no omitted exceptional prime in the variable sieve moduli
and imposes no condition $P\ne p_*$.

The [interval Chen count](chen-interval.md#3-the-short-interval-chen-count)
now supplies $\gg H_0\mathfrak P/L^2$ centers
$$
             n=cp,\qquad n+1=d^+z_1z_2z_3 w
$$
in the given interval, with $p$ prime and $w$ of the prime
or semiprime type there. Indeed the factor $P^A=X^{o(1)}$
changes no fixed exponent margin and has bounded local factor.
Both $P$ and its exact exponent are known, and the other factor
ranges still give unique representations. Keep the more numerous
type. The [individual tests](chen-vertical.md#2-modifying-the-supply)
apply at $n-j$ and $(n+1)/P^h\pm j$ for
$1\le j\le R_0$, $1\le h\le A$. One omits also the prime
divisors of $1\pm jP^h$ for the latter tests. These numbers are
nonzero with logarithmic size $O(B^2)$. The same $O(B^3)$
tests cost a negligible fraction of the supply.

Use the [progression notation](chen-vertical.md#3-lines-and-the-extra-common-factor)
with $j=2$, $t=z_3$, $q=w$ for prime type or $j=3$,
$w=tq$, $t<q$ for semiprime type. To distinguish the cofactor
$b$ in Section 1 write
$$
 Z_* =\prod_{i\le j}z_i,\quad u=P dZ_*,\quad
 b_0=(P-1)D\prod_{i\le j}(z_i-1),\quad
 A_0=2Cu+cb_0,\quad H=A_0t-cb_0.
$$
Thus
$$
 cp+1=S_0utq,\qquad T=2W(n)/G=2C(p-1)+S_0 b_0(t-1)(q-1),
 \qquad W(n)=2a_n+a_{n+1}.
$$
Equality of $T$ implies (5). We have $(Cu,cb_0)$ free of odd
prime factors. Indeed $P\nmid cb_0$ by construction, and every
odd prime factor of $P-1$ is smaller than every odd prime
factor of $Cu$ other than $P$. The remaining coprimalities
follow from the original exclusions. Also $v_2(u)=1$ and
$v_2(b_0)=1+3j$, so $(A_0,cb_0)=4$, $4\Vert H$ and $P\nmid A_0$.

Consequently the determinant and distinct-root arguments of
[Section 3 of the descent](chen-vertical.md#3-lines-and-the-extra-common-factor)
apply unchanged with $P,S_0,b_0$ in place of $3,S,b$ there.
In particular $S_0$ is coprime to the reduced denominator
$cA_0/4$ of $2C(1+1/c)-2S_0Cub_0/A_0$. The Laurent
coefficient comparison recovers $u$ with the known factor $P$,
and the factors $P-1,S_0$ have size $X^{o(1)}$ in all
coefficient bounds. Outside $O(X^{1-\delta_1})$ exceptions,
for a fixed $\delta_1>0$, we have the four distinct prime
roots, $t\ne t'$ and
$$
 g=(H,H')\mid D_0^*,\qquad 0<|D_0^*|\le T_{\min}^{1/10}.
$$
Here $D_0^*$ is the fixed determinant from that proof, independent
of $t,t'$, and $T_{\min}$ is the lower cutoff for those primes.
The diagonal and short-line deletions there still have fixed
power savings since all new factors have size $X^{o(1)}$.

## 4. Charging the extra gap congruence

For $0\le k\le3B$ we bound the number of ordered pairs of distinct
centers satisfying
$$
 W(n)=W(v),\qquad 2^k\mid C(p-1)-C'(p'-1),\qquad N\mid b-b'.
$$
Writing $\tau_0$ for the divisor function, the bound is
$$
 \ll \frac{H_0G\mathfrak P^2}{L^4 2^k N}
        B^{O(1)}\tau_0(N)^5\gcd(N,P-1) .                       \tag{6}
$$
The exceptional count in Section 3 fits this bound by (4).

On the common progression of step $S_0HH'/g$ in $T$, the
two additional conditions specify at most one residue class
of the integer parameter modulo
$$
   \frac{2^k}{J}\cdot\frac{N}{(N,D_b)},\qquad
   J=(2^k,E/g),\qquad
   E=Cut\,c'b_0'(t'-1)-C'u't'\,cb_0(t-1),
$$
where
$$
 F_b=c(u/P)tH'-c'(u'/P)t'H,\qquad D_b=F_b/g.
$$
Indeed the steps in the two differences are $S_0E/g$ and $D_b$.
The latter follows by dividing the step in $n-v$ by $P^A$.
Both are integral even when $P\mid g$. The two moduli are
coprime. Uniformly on the sample,
$$
        W(n)/n=1+\frac{P-1}{4P}+O(s/R),                        \tag{7}
$$
because $2P^A$ is the entire part of $n+1$ supported on primes
below $R$. As usual choose $c_0$ so small that $Xs/R=o(H_0)$.
Thus $T$ varies over length $O(H_0/G)$. The bound for the
number of parameters, including rounding, becomes
$$
 \ll \frac{H_0G}{cd^+ c'd^{+\prime}2^kN}
         \frac{S_0gJ\gcd(N,D_b)}{Z_* Z_*'tt'}.
$$
Even without the factors in the last numerator this upper
length has a fixed power margin, by the
[original length bound](chen-vertical.md#3-lines-and-the-extra-common-factor)
and $N=X^{o(1)}$. The four-form upper sieve costs
$B^{O(1)}/L^4$ relative to this length. One may pad to the
upper length and omit the prime factors of $2N$ in addition
to the original exceptional primes. The factors omitted still
divide a nonzero integer of size $X^{O(1)}$, so Mertens gives
the same loss. Primality is only needed at the original points.

Fix both multiplier pairs and the auxiliary primes through $z_j$.
We claim
$$
    \sum_{t,t'}\frac{gJ\gcd(N,D_b)}{tt'}
           \ll B^{O(1)}\tau_0(N)^2 (N,b_0),                    \tag{8}
$$
summing on the contributing lines.
Expand the odd part of $g$ by divisors $m\mid D_0^*$, the
factor $J$ by $2^i$ with $0\le i\le k$, and the last gcd
by $h\mid N$. We may use weights $4m$, $2^i$, $h$ respectively.
We need only the necessary conditions
$$
                  m\mid g,\qquad 2^{i+2}\mid E,\qquad h\mid F_b.
$$
In particular we do not divide by $g$ modulo $h$.

The first condition fixes both $t,t'$ modulo $m$ since $m$
is odd and $(A_0,cb_0)=(A'_0,c'b'_0)=4$. With $t'$ fixed,
the second fixes $t$ modulo $2^{\max(0,i-3j)}$ as in the
[descent sum](chen-vertical.md#3-lines-and-the-extra-common-factor).
As an affine function of $t$, $F_b$ has constant term
$c'(u'/P)t'cb_0$. All odd prime factors of $c,c',u'/P,t'$
exceed $N$ since $N<R$. Hence this
constant has gcd $(h,b_0)$ with $h$. When the congruence is
soluble, the gcd of its linear coefficient with $h$ divides
$(h,b_0)$. So $t$ is fixed modulo $h_1=h/(h,b_0)$ as well.

For $t'$ use Brun–Titchmarsh modulo $m$, and for $t$ use it
modulo $2^{\max(0,i-3j)}\operatorname{lcm}(m,h_1)$.
These moduli are at most $T_{\min}^{1/10}X^{o(1)}$.
Any occupied classes are reduced because the primes are
larger than the moduli. Summing the reciprocal weights on
the fixed power ranges gives at most
$$
         B^{O(1)}\frac{(m,h)(h,b_0)}{2^i m^2h},
$$
using $d/\varphi(d)\ll B$ for positive integers $d\le X^{O(1)}$.
After inserting the weights the $i$ sum costs $O(B)$ and
$$
 \sum_{m\mid D_0^*}\frac{(m,h)}m
    \le\sum_{d\mid h}\frac{\varphi(d)}d
                        \sum_{l\mid D_0^*}\frac1l
    \ll B\tau_0(h).
$$
Summing over $h\mid N$ proves (8).

By $(D,N)=1$,
$$
      (N,b_0)\le (N,P-1)\prod_{i\le j}(N,z_i-1).
$$
At each auxiliary scale the reciprocal sum with one such
factor is $O(\tau_0(N))$. Indeed expand the gcd by divisors
$d\mid N$ and use Brun–Titchmarsh in the class $1\bmod d$,
of reciprocal weight $O(1/\varphi(d))$. We may drop all
auxiliary restrictions when bounding these sums. The other
tuple has bounded auxiliary reciprocal sums without this factor.
Thus (8) costs at most $B^{O(1)}\tau_0(N)^5(N,P-1)$ after
summing the auxiliary choices. Finally (5) cancels the
factor $S_0$ up to $B^{O(1)}$, proving (6).

## 5. Matching and the size of the divisor

Use $W(n)$, $b\bmod N$ and the prescribed tag as key.
By (7) and $G\mid2W(n)$ the number of keys is
$$
               \ll (H_0/G)N2^{(2-\sigma-\eta-\epsilon)B}.
$$
This is negligible compared with the supply by (4).
Every fixed positive fraction of the supply gives at least
a constant times
$$
       \frac{H_0G\mathfrak P^2}{L^4 N}
                  2^{-(2-\sigma-\eta-\epsilon)B}
$$
off-diagonal matches. With $k=\lfloor R_0-\eta B-s\rfloor$,
(6) is negligible in comparison, since
$\ln\tau_0(N)=o(B)$ by (1) and the elementary divisor bound.
The [real separation and matching argument](chen-vertical.md#5-simultaneous-matching-and-visibility)
works even discarding the extra congruence for the real
exceptional sets. Its saving $\exp(-\Omega(L^{1/5}))$ absorbs
$N2^{O(B)}$. The arguments in the smaller rows are still
integral affine functions along each line, since $P^A$ divides
$n+1$ and $v+1$ there. Each scale is $X^{1-o(1)}$.
The same disjoint matching and visibility argument applies by
(7). Both $b,b'$ are even so the gap is divisible by $2N$.

Now $P\nmid bb'$ gives (2) by multiplicativity, and
$v_2(P-1)=1$ gives exactly the levels stated in Section 1.
The neighboring divisibilities supply the one-bit increases.
All the physical odd pairings follow as in the original descent.

More generally the proof only needs $\ln N=O(B\ln B)$ and
$$
        5\ln\tau_0(N)+\ln\gcd(N,P-1)
                         \le(\epsilon\ln2-\epsilon')B
$$
for a fixed $\epsilon'>0$. Thus $N=2^{P-1}-1$ works up through
$P\le c B\ln B$ for any fixed $c<\epsilon/(5\ln2)$.
Indeed $\ln\tau_0(N)\le(\ln2+o(1))\ln N/\ln\ln N$
for $N\to\infty$. To see this, put $Z=\ln N$.
The primes through $Z/(\ln Z)^3$ contribute
$O(Z/(\ln Z)^2)$ by bounding the logarithm of each exponent
plus one by $O(\ln Z)$. The remaining exponents sum to at most
$Z/(\ln Z-3\ln\ln Z)$, and $e+1\le 2^e$.
This proves the stated range, including bounded $P$ by direct
use of (1).

## 6. Simultaneous cycles and the odd position

The [four-link cycles](chen-vertical-cycle.md) hold throughout
this range with
$$
 q_i=P^{A-i},\qquad X_i=X/q_i,\qquad
 \lambda_1=P-1,\qquad \lambda_i=P\quad(2\le i\le A).
$$
All physical positions are carried from one row to the next
by a common map $z\mapsto Pz+c_i$ at that step. Every gap
at every row is a multiple of $2N$. We may still use the
factorial tag $b\bmod\lfloor\sqrt B\rfloor!$ and the
[simultaneous rounding tags](chen-vertical-pair.md#2-simultaneous-rounding-and-a-test-on-a-single-row)
on any sufficiently small constant times $B/\ln B$ rows.
In particular we may take $P\sim c_1 B$ for **any** fixed
$c_1>0$ and use $2N=2^P-2$ simultaneously. Such primes exist
by the prime number theorem modulo four.

Here are the uniformity checks for the cycle. In each original
matching the [fixed-gap estimate](chen-gap-fiber.md#2-fixing-just-one-of-the-two-smaller-primes)
still gives $\gg X^{1/2+\delta}$ distinct gaps for some fixed
$\delta>0$. The only possible repeated prime in the fixed second
multiplier is $P$ with known exponent $A$, so the prime supports
in the degenerate-product argument recover the multipliers as
before. Its size factor $P^A=X^{o(1)}$ fits the strict margins.
Use disjoint early and late lists of gaps $h,g$, choose
primes $p_i\equiv3\bmod4$ independently in the rows as in
[the cycle selection](chen-vertical-cycle.md#2-keeping-the-same-four-links),
and set $u_i=p_i+g/q_i$, $v_i=p_i+h/q_i$.
The same record $(g-h,u_0,\ldots,u_A)$ has at least
$X^{2\delta-o(1)}$ preimages for some choice of record,
since $(A+1)\ln L=o(L)$. This gives the common affine rule,
the legal unit signs with odd pairing and the simultaneous
levels there. The increment ratios follow from (2).

Include the factorial tag from now on.
Use the same [cycle integers](chen-vertical-cycle.md#3-computing-two-integers)
$C_i$. The irrationality criterion there also holds uniformly.
For clarity take
$$
 H_Y=2\lceil Y\exp(-c_0\ln Y/\ln\ln Y)\rceil,\qquad
 X=P^jY,\quad j\ge0,\quad j+1\le A,\quad i=A-j.
$$
Impose the parameter bounds above at $X$. Use the two intervals
of the [aligned construction](chen-vertical-cycle.md#4-a-common-range-for-the-comparisons)
with length $P^j H_Y$ and first start $P^j\lceil2.5Y\rceil$.
Here $\ln X=\ln Y+O(Q)$ and $X_i=Y$, so the intervals meet
the localization requirement. For rational $S$ all $C_i$ vanish
eventually by the factorial divisibility. For irrational $S$,
at unbounded $Y$ and every integer scale through $Y+H_Y$
with its own parameters, every such comparison has
$$
                   |C_i-\lambda_i C_{i-1}|>2^{8H_Y},
$$
where on each scale $H_Y$ is evaluated at that scale.
Indeed $|C_{i-1}|\le4\cdot2^{18H_Y/P}$ and
$\lambda_i\le P\le L$, so failure still implies
$|C_i|\le2^{8H_Y+1}$. The two early and two late depths
on row $i$ have the same separation and spans as there.
The resulting approximation at a failing scale has the same
base $\lceil2.5Y\rceil$, multiplier at most $2^{2H_Y}$ and
error at most $2^{-5H_Y}$. The consecutive-failures argument
therefore applies even when $P$ varies between failures.

Separately, the [single odd position](chen-vertical-pair.md#1-choosing-the-positions)
works at scales $X$ nearest to $2P^s/3$ for integers $s>A+1$
satisfying the parameter conditions. Here $s$ is a new exponent,
unrelated to the number of slots. Take $U=P^s$, $V=U-(n-v)$
and divide both by $P^{A-i}$ on row $i$. Even at the bottom
both are divisible by $P$ since $P\mid N$. They are odd,
and the smaller is strictly between the larger divided by $P$
and the larger. Thus it has another odd prime factor, giving
even half-totient, whereas the power of $P$ has odd half-totient
since $P\equiv3\bmod4$. The depth formulas and legality follow
as there. This also allows $P\sim c_1 B$ by taking
$s=\lfloor\exp(P/c_1)/\ln P\rfloor$ as $P$ grows through
primes $3\bmod4$.

These are simultaneous arithmetic conditions and an irrationality
criterion. They do not establish a nonzero cycle integer on
an unbounded sequence of scales.
