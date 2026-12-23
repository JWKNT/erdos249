# The first shifted row of a translated unit

Use the [classification](multipliers.md)
and write $d(n)=\varphi(n)/n$. Take
$$
 x=Av,\quad y=Bw,\quad a=d(A),\quad b=d(B),\quad a+b=1,
 \quad s\in\{1,-1\},\quad c=\varphi(A)+\varphi(B)+2s-1,
$$
$$
 p=ax+by-c=\varphi(A)(v-1)+\varphi(B)(w-1)+1-2s.
$$
Here $v,w,p$ are odd primes and $v\nmid A$, $w\nmid B$.
We suppose the three positions are distinct. Then
$$
 F_j=\frac s2(\varphi(x+j)+\varphi(y+j)-\varphi(p+j)),\qquad F_0=1.
$$
Either $A,B$ are positive powers of two, or
$\operatorname{rad}(A)=2p_0$, $\operatorname{rad}(B)=p_0R$
with $p_0\equiv3\pmod4$ prime and $B$ odd. In particular $A$ is even.
Put
$$
 h=y-x,\qquad U=x+1,\quad V=y+1,\quad T=p+1=U+bh-c.
$$

The following results concern $F_1$ alone. They apply regardless of
the weighted residue test.

* For all multipliers and both signs, $s F_1>0$ in the usual
  column range below the bound in §1. Eventually both signs
  occur in every locally admissible family (§2).
* If both rows use fixed multiples of primes, at most one shape $h$
  can give an exact zero at two distinct translations (§3).
* With fixed $A,B$, for **every** shape with $|h|\ge X/Z$,
  $Z=\exp(\sqrt{\ln X\ln\ln X})$, only $O(X/Z^\kappa)$
  translations can even have $|F_1|\le X/Z^{16}$ (§5).
  Here $\kappa>0$ is absolute.
* For **every** shape, the number of prime translations giving
  $F_1=0$ is $O(X(\ln\ln X)^{12}/(\ln X)^6)$ (§6).
  In particular no single shape gives the $\gg X/(\ln X)^3$
  translations at exact zero that would be needed to retain the
  full count per shape of the original construction.

In the last two results $x,y,p\asymp X$, with fixed comparison
constants. Neither result excludes isolated exact zeros.

## 1. Uniform finite sign obstruction

If $x,y,p\in[K+3,2K+2]$ and
$$
 \max(U,V)<H=2\prod_{5\le q\le47}q=204963260862830470
 \qquad(q\text{ prime}),
$$
then **$s F_1>0$**. The dyadic case has a
[stronger bound](../dyadic_triples/README.md#why-the-next-odd-shifts-do-not-vanish-in-this-range).
Indeed $T$ is even, so $\varphi(T)\le T/2$. In the nondyadic
case $c\ge1$ and $0<V/U<2$. It suffices to show
$$
 d(U)>a/2,\qquad d(U)+2d(V)>a/2+b,                    \tag{1}
$$
by linear interpolation in $V/U$. If $3\mid T$ the same test
works with the right sides multiplied by $2/3$.

Here and below the lower bound for $d$ on integers of bounded
size follows by taking the smallest allowed distinct primes.
Since $U$ is odd and $H<\prod_{3\le q\le47}q$,
$$
 d(U)\ge\prod_{3\le q\le43}(1-1/q)>.2834.
$$
Write $V_o$ for the odd part of $V$. The odd integer $V_o\operatorname{rad}(B)$ is below
$H^2/2<\prod_{3\le q\le97}q$. As $(V,B)=1$,
$$
 2b\,d(V)\ge\prod_{3\le q\le89}(1-1/q)>.243.
$$
For $p_0\ge43$ we have $b=(p_0+1)/(2p_0)\le22/43$, and
$.2834+.243\cdot43/22>(1+22/43)/2$. This proves (1).

If $p_0=3$, both $U,V$ avoid 3. The product over primes $5$ through
$47$ of $1-1/q$ exceeds $.4161$, and through $43$ it exceeds
$.4251$. These bound $d(U),2d(V)$ respectively from below since
$U<H$ and $V_o<H/2$. Their sum exceeds $5/6$, as required.

For $p_0=7,31$, both $\varphi(A),\varphi(B)$ are multiples
of three. The sign $s=-1$ would force $p=3$, impossible here,
and the other sign forces $3\mid T$. The weakened test holds by
the first two product bounds, since $b\le4/7$.
To see that no cases were omitted, write $n=(p_0-1)/2$.
The classification gives $n\mid R$ with $R$ squarefree and
$2n\varphi(R)=(n+1)R$. Thus $n$ is squarefree and
$1+\omega(R)\le v_2(n+1)$. The remaining possibilities
$p_0=11,19,23$ would give $n=5,9,11$, respectively. The first
two are excluded immediately, and the third would give $R=11$,
which fails the equation.

### 1.1. Much larger thresholds for some shapes

Suppose every odd prime dividing $h$ divides $cAB$. This includes
**all** shapes for $A=2,B=4,s=-1$, where $c=0$. Under the same
column restrictions, $sF_1>0$ whenever $\max(U,V)$ is below the
corresponding threshold in this table.

| Multipliers | Threshold |
|---|---:|
| Dyadic | $10^{1500000}$ |
| Nondyadic with $p_0=3$ | $10^{1700}$ |
| All other nondyadic | $10^{350}$ |

Cancel from $d(U),d(V),d(T)$ the factors $1-1/q$ common to all
three, meaning those from primes dividing all three arguments.
Call the remaining products $u,v',t'$. Any odd prime dividing
$U,V$ divides $h$ and is coprime to $AB$, hence divides $c$.
It therefore divides $T=U+bh-c$, since the denominator of $b$
divides $B$. Consequently the remaining odd prime factors of
$U,V$ are disjoint. Put $\tau=1$ in the dyadic case and
$\tau=1/2$ otherwise. Then $uv'/\tau$ is the product of $1-1/q$
over a set of distinct odd primes of product $\le UV$. If
$p_0=3$, the set also omits 3.

Write $r=V/U\in(1/2,2)$. By AM–GM, nonpositivity of $sF_1$ gives
$$
  \frac{uv'}\tau\le
       \frac{(t')^2(a+br-c/U)^2}{4r\tau}.
$$
Always $t'\le1/2$, and for $p_0=7,31$ we have $t'\le1/3$
because $3\mid T$ while $3\nmid V$ (indeed $3\mid B$).
The maximum of $(a+br)^2/r$ on $[1/2,2]$ is $(1+b)^2/2$,
by convexity and $b\ge a$. Thus in the dyadic case the displayed
upper bound is at most $(9/128)(1+2/U)^2<.0704$ for $U\ge10^4$
using $c\ge-1$. Smaller $U$ is already covered by §1.
In the nondyadic case $c>0$, so the upper bound is at most
$(1+b)^2/16$ or, for $p_0=7,31$, $(1+b)^2/36$. This gives
$<.174$ for $p_0=3$ and $<.143$ in the other nondyadic cases.

All these bounds contradict the smallest-primes estimate. For
clarity, the following are integer-certified lower bounds for
$\prod_{3\le q\le z}q$ and $\prod_{3\le q\le z}(1-1/q)$.

| $z$ | Product of primes | Density product |
|---:|---:|---:|
| 2,000 | $10^{712}$ | $.14734$ |
| 10,000 | $10^{3490}$ | $.12176$ |
| 8,000,000 | $10^{3149146}$ | $.07064$ |

In the middle row omit 3, dividing the prime product by 3
and multiplying the density by $3/2$. In each case the applicable
prime product exceeds $UV$. To reproduce the bounds, run
[primorial.py](primorial.py) with Python 3. It rounds each prime
down to a power of ten for the first product and rounds the
second product down after each multiplication at 15 decimal places.

## 2. Both signs at large scales

For $s=-1$ the condition $3\nmid\gcd(\varphi(A),\varphi(B))$
is necessary for unbounded prime triples. It also suffices for
local admissibility. Use $v=w=1$ modulo every prime except 3,
where one variable with nonzero coefficient is set to 2 instead.
For $s=1$ take $v=w=1$ everywhere.

In every admissible case the
[sign prescription argument](profiles.md)
works for all fixed multipliers. Here are the changes. For fixed
$d,Q$ take $L_0$ larger than $10(d+1)$ and all prime divisors
of $AB\varphi(A)\varphi(B)$. Put
$\delta=\frac1{16}\prod_{q\le L_0}(1-1/q)$. For any
$|\tau_j|\le\delta$, prescribe the three densities at shift
$j$, $1\le j\le d$, to approximate
$$
       a(4\delta+2s\tau_j),\quad b(4\delta+2s\tau_j),\quad 4\delta .
$$
The small-prime products start above the targets in the specified
local classes. At larger primes the three parallel families of
lines have distinct directions, and the $d+1$ lines in each
family are distinct. Thus the same separate prime blocks impose
both the density targets and $Q\mid F_j$. The target values
give $F_j/p=\tau_j+O_{A,B,d}(1/X)$ before approximation errors,
by $ax+by=p+c$.

Use the box and translation parameter in
[the multiplier proof](multipliers.md#2-sufficiency-and-the-weighted-midpoint).
The prime counts in [the approximation proof](profiles.md#2-controlling-the-remaining-prime-factors)
apply unchanged up to constants depending on the fixed multipliers.
In particular the large-prime local factors are $1+O(1/q^2)$,
and each shifted form has $q$ zeros modulo $q$ on the two-variable
grid. The six-form second moment and endpoint averaging there
and in the multiplier proof depend on the gradients and slopes,
which are unchanged by the choice of sign. Negating the weighted
sum preserves the midpoint modulo $2^m$. Consequently the same
lower-precision theorem holds with arbitrarily small fixed errors
in $F_j/p$ and the stated divisibilities. The distinction between
a fixed error and a shrinking window matters in §§5–6.

## 3. The obstruction to prime formulas on both rows

Suppose $U,V,T$ themselves are fixed multipliers $D,E,G$ times
primes coprime to those multipliers. If $F_1=0$ on two distinct
translations of one shape, comparing the linear expressions gives
$$
 \alpha+\beta=\gamma,\qquad
 (\beta-b\gamma)h+c\gamma=\varphi(D)+\varphi(E)-\varphi(G),
 \quad (\alpha,\beta,\gamma)=(d(D),d(E),d(G)).
$$
But $\beta-b\gamma=a\gamma-\alpha\ne0$. Indeed products of
the numbers $1-1/q$ over finite multisets of primes determine the
multiset uniquely. Cancel common factors and compare valuations at
the largest prime remaining. Here $a\gamma$ involves 2 because
$A$ is even, whereas $D\mid U$ is odd. Thus at most **one**
shape $h$ can work twice with these fixed multipliers.

## 4. Recording and recovering divisors

Fix $A,B,s,h$ and count $x$ with $x,y,p\asymp X$. We only need
consider $bh\in\mathbb Z$. Each of $N_1=U,N_2=V,N_3=T$ is
$x$ plus a different fixed integer. This section adapts the
[prime reinsertion argument](../../prime-clusters.md) to a moving
linear combination and allows the recovered divisor to be composite.

Put $L=\ln X$. For a cutoff $W$ record all primes $q\le W$ dividing
one or more $N_i$, with the nonempty subset of indices hit as label.
Write $M$ for their squarefree product. Every record prescribes at
most one class modulo $M$, even if we ignore all absence conditions.
Also
$$
 \sum_{\rm records}\frac1M
 \le\prod_{q\le W}(1+7/q)\ll(\ln W)^7.                \tag{2}
$$
The three partial products $\prod_{q\mid N_i,q\le W}(1-1/q)$
approximate $d(N_i)$ with errors $O(L/W)$ and are $\gg1/\ln W$,
by Mertens' estimates.

If $M>X^{1/2}$, some $N_i$ has a $W$-smooth divisor $>X^{1/6}$.
Each possible divisor $m\ll X$ divides $N_i$ at $O(X/m)$ integers.
Thus the exceptional count is
$$
 \ll X\exp\left(-\delta L/6+
               e^{\delta\ln W}(\ln\ln W+O(1))+O(1)\right),
 \qquad 0<\delta<1/4.                                \tag{3}
$$
Indeed use Rankin's bound with the product
$\prod_{q\le W}(1-q^{-1+\delta})^{-1}$ and Mertens' reciprocal
prime sum. The higher powers in its logarithm cost $O(1)$ uniformly.

Suppose $M\le X^{1/2}$ and a divisor $D\mid M$ consists entirely
of primes hitting the same single index $i$, with
$D_0\le D\le D_1$. Let $X^{1/2}\le H'\le X$ and assume
$$
       (H'/X+L/W)\ln W=o(D_1^{-2}).                   \tag{4}
$$
Then the number of $x$ admitting such a divisor and satisfying
$|F_1|\le H'$ is
$$
                      \ll X(\ln W)^7/D_0.             \tag{5}
$$
To see this, split the range into $O(X/H')$ intervals of length
$H'$. Remove $D$ from the record, leaving product $M'=M/D$.
For each fixed interval, residual record and index $i$, replace
$x$ in each $N_k$ by the left endpoint and use the residual
products for $d(N_k)$, multiplying the $i$th product by $d(D)$.
The error in the expression for $2sF_1$ is $O(H'+XL/W)$.
Since the coefficient of $d(D)$ has magnitude $\gg X/\ln W$,
(4) determines $d(D)$ to within $o(D_1^{-2})$. Different squarefree
$D$ give different ratios by §3, and unequal fractions with
denominators at most $D_1$ are separated by at least $D_1^{-2}$.
Thus there is at most one completion. Its class modulo
$M'D\le X^{1/2}$ gives $O(H'/(M'D_0))$ integers in the interval.
Sum by (2) for the residual records and then over the intervals.

## 5. A shrinking window for separated shapes

Let $Z=\exp(\sqrt{L\ln L})$. If $|h|\ge X/Z$, then
$$
     \#\{x: |F_1|\le X/Z^{16}\}\ll X/Z^\kappa            \tag{6}
$$
for an absolute $\kappa>0$. This requires only the linear relation
$p=x+bh-c$, distinct positions and $x$ even, with $F_1$ defined
by the totient combination whether or not the prime conditions hold.

Take $W=Z^{20}$ and $\delta=(\ln L)/(4\ln W)$ in (3).
The positive term in the exponent is $O(L^{1/4}\ln L)=o(\ln Z)$,
and $\delta L/6=(\ln Z)/480$, so we can restrict to $M\le X^{1/2}$.

The product of primes with nonsingleton labels divides
$\Delta=\prod_{i<k}|N_i-N_k|\ll X^3$, a fixed positive integer
for this shape. If this product exceeds $Z$, count the possible
squarefree products $m\mid\Delta$ with $Z<m\le X^{1/2}$. Each prime
allows at most three classes of $x$. The total count is
$$
 \ll X Z^{-1/4}\prod_{q\mid\Delta}(1+3q^{-3/4})
 \le X Z^{-1/4}\exp(O(L^{1/4})).
$$
For the final inequality sum $q^{-3/4}$ trivially up to $L$
and use $O(L)$ prime divisors above it.

Now consider just primes $q\le Z^6$. If those hitting any one
index alone have product at least $Z$, multiply them successively to
obtain a divisor $Z\le D\le Z^7$. Equation (5) with $H'=X/Z^{16}$
handles every such $x$ since (4) holds. In the remaining records
through $Z^6$ the total product $R'$ is at most $Z^4$, one factor
$Z$ for shared primes and three for the singletons. Denote the
partial densities through $Z^6$ by $\alpha,\beta,\gamma$.
They have common denominator $R'$ and satisfy
$$
  |(\alpha+\beta-\gamma)U+(\beta-b\gamma)h+c\gamma|
                                  \ll XL/Z^6.         \tag{7}
$$
If the slope vanishes, §3 still gives $\beta-b\gamma=a\gamma-\alpha
\ne0$ because $U$ is odd. Its absolute value is at least $1/(AR')$.
Consequently $|h|\ll_A XL/Z^2$ (with fixed $c$), a contradiction.
Otherwise the slope has magnitude at least $1/R'$, so each such
record confines $x$ to an interval of length $O(XL/Z^2)$. It also
prescribes a residue modulo $R'\le Z^4$, giving $O(XL/(R'Z^2))$
integers. Summing by (2) proves (6), for example with $\kappa=1/1000$.
The same argument works for every positive odd shift $j=O(X)$,
since adding $j$ in place of 1 preserves both the linear relation
and the odd first argument.

Summing (6) over shapes and counting the $O(X/Z)$ short shapes
trivially bounds the total number of ordered pairs $(x,y)$ in
the shrinking window by $O(X^2/Z^\kappa)$.

### 5.1. A criterion that also covers small gaps

Let $z$ be the largest odd prime dividing exactly one of
$h,bh-c,ah+c$, or 1 if none. Put
$$
 P(M,z)=\prod_{3\le q\le z,\ q\nmid M}(1-1/q).
$$
For prime triples, the same estimate (6) holds **without any
lower bound on the gap** whenever
$$
    P(A,z)+\tau P(B,z)>1/2,                            \tag{8}
$$
with $\tau$ as in §1.1. The right side can be replaced by $1/3$
when $3\mid T$ and $3\nmid V$. Also, under the same strict
inequality, no fixed next-row prime multipliers as in §3 can
give two sufficiently large translations of this shape with $F_1=0$.

In fact suppose $\alpha+\beta=\gamma$ in (7) or §3, and
cancel the factors corresponding to primes in all three supports.
In §3 take the next-row primes odd, as holds for large translations
with fixed multipliers. If an odd prime remains, the largest must
occur in exactly two supports. Occurrence in only one would give
that term strictly smaller valuation there than both other terms.
In (7), for a prime up to the common cutoff, membership in a
support is exactly divisibility of the corresponding argument.
Hence the largest remaining odd prime divides exactly one
pairwise difference and is at most $z$. In §3 the same holds
for large translations, when all three next-row primes exceed
all fixed multiplier factors. The two terms on the left after
cancellation are therefore at least $P(A,z),\tau P(B,z)$.
The right side is at most $1/2$ as $U$ is odd and $T$ even,
or $1/3$ in the stated special case (for §3 take the primes
larger than 3). This contradicts (8).

For example (8) holds for dyadic shapes with $z<79$, for
$p_0=3$ with $z<149$ and for all other nondyadic shapes with
$z<23$, by the odd prime products through $73,139,19$
respectively. In particular when $A=2,B=4,s=-1$,
$bh-c=ah+c=h/2$, so $z=1$ for every shape.

## 6. Every shape, including bounded gaps

Return to prime triples. Put $Y=\exp(L/(1000\ln L))$. Uniformly
in the shape,
$$
 \#\{x:|F_1|\le X/Y^3\}\ll X\frac{(\ln\ln X)^{12}}{(\ln X)^6}.
                                                               \tag{9}
$$

First consider overlaps of the current and shifted positions. In
the nondyadic case $y,p$ are odd and $x,y$ are both multiples
of $p_0$, so only $p=x\pm1$ is possible. In the dyadic case
we can also swap $x,y$. If $p=x+1$, then $U=p$ and
$\varphi(U)-\varphi(T)\ge p-1-(p+1)/2\gg X$.
If $p=x-1$, then $T=x$ and $h=(c-1)/b$ is fixed. The argument
in §5 goes through without the lower bound on $|h|$ because the
slope in (7) cannot vanish. Indeed $\gamma=d(A)$ for large $X$,
as $T=Av$ and $v>Z^6$. In the dyadic case $\alpha,\beta$ have
odd denominators, whereas $d(A)=1/2$. In the nondyadic case
neither $U$ nor $V$ is divisible by $p_0$, whereas the denominator
of $d(A)=(p_0-1)/(2p_0)$ is divisible by $p_0$. Thus these shapes
satisfy the stronger bound (6), which suffices since $Y^3>Z^{16}$
eventually.

For six distinct positions set $W=Y^4$ and $\delta=1/\ln W$
in (3). The count with $M>X^{1/2}$ is $O(X/L^{30})$ since
$\delta L/6=(1000/24)\ln L$. Consider primes $L^{20}<q\le Y$.
Those dividing $\Delta$ cost $O(XL/L^{20})$ integers if they
hit even one of $U,V,T$, by summing $O(X/q)$ over $O(L)$ primes.
Any other prime in this range hitting one of them hits it alone.
In each dyadic interval $Q<q\le2Q$ starting at $Q=L^{20}$,
use (5) with $D=q$, $D_0=Q$, $D_1=2Q$ and $H'=X/Q^3$.
Condition (4) follows from $L^{20}\le Q\le Y$ and $W=Y^4$.
Summing over the intervals costs $O(XL^7/L^{20})$.

All remaining integers avoid these primes at *all six* positions,
since $x,y,p$ are primes times fixed multipliers. Omit from the
sieve any prime dividing a nonzero pairwise difference among the
six positions. This omits $O(L)$ primes larger than $L^{20}$,
so it costs a bounded factor in the sieve product. For the
remaining primes the six forbidden classes are distinct. The
upper bound by Mertens' theorem is
$$
 \ll X\prod_q(1-6/q)+O(X^{1/2})
 \ll X\left(\frac{\ln(L^{20})}{\ln Y}\right)^6+O(X^{1/2}).
$$
For completeness truncate inclusion-exclusion at the least even
$k\ge100\ln L$. The CRT errors total at most
$\sum_{m\le Y^k}m=O(X^{1/2})$ since the number of forbidden classes
modulo any squarefree product $m$ is at most $m$. For the main term
the discarded series is absolutely bounded by
$\sum_{j>k}\mu^j/j!=O(L^{-30})$ with
$\mu=\sum_q6/q\le7\ln L$ for large $X$. This error in the density
is absorbed by the product, which is $\gg L^{-6}$.
This proves (9).
