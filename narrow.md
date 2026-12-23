# A limitation on proportional cancellations at logarithmic depth

Consider the setup of [the affine obstruction](affine-limit.md).
Write $a_n=\varphi(n)/2$ for $n\ge3$. Let $M_v$ be finitely many distinct
nonconstant integer-valued functions on any parameter set with a chosen
point $o$, and let $N_v=M_v(o)\ge3$. Give the functions signs
$y_v\in\{1,-1\}$. Put
$$
 A_v=\gcd_\omega |M_v(\omega)-M_v(o)|,\qquad
 F_j=\sum_v y_v a_{N_v+j},\qquad W=\sum_{j=1}^d 2^{d-j} F_j.
$$
Within a sum, group the arguments $M_v+j$ by proportionality as
functions, allowing any positive rational ratio. A class is
exceptional when its contribution to the sum at $o$ is nonzero.
For $W$ this allows matching different shifts against each other.
Call two functions members of the same slope group if their difference
is constant. For affine functions on successive integer parameters
these are just ordinary slopes, with $A_v$ the absolute slope.

Fix $0<\delta<1$. Suppose the $N_v$ are in $[R,(1+\eta)R]$.
For any fixed occupied column $v$ with
$$
                        \ln A_v\le(1-\delta)d,                \tag{1}
$$
the following hold for all large $d$.

* If $\eta\le c_\delta\sqrt{\ln d}/d$, then for at least
  $\delta d/(4\ln d)$ shifts $1\le j\le d$, the class of $M_v+j$
  is exceptional in $F_j$.
* Fix an integer $s\ge1$. Suppose every slope group has at most
  $s$ columns. If
  $$
        \eta+d/R\le \frac{c_{\delta,s}}{d}
                    \left(\frac{\ln d}{\ln\ln d}\right)^{1/3},
  $$
  then for at least $\delta d/(4\ln d)$ shifts $1\le j\le d$,
  the class of $M_v+j$ is exceptional in $W$.
  These are **distinct** exceptional classes, since two translates
  of one nonconstant function are proportional only if equal.

Section 5 improves the second width bound to
$c_{\delta,s}\sqrt{\ln d}/(d\ln\ln d)$.
The constants $c_\delta,c_{\delta,s}$ are sufficiently small and
positive. There is no bound on the number of distinct slopes or on
the size of the parameter set. For any $\delta<1-\ln 2$, (1) allows $A_v\le 2^d$ for all $d$,
and the result applies to narrow prime-endpoint constructions with
$d=\lceil\log_2 X\rceil$ and slopes $O(X)$. It applies equally to a
block of $d$ consecutive shifts starting later, by translating all
columns first. Section 6 gives a support obstruction with no width or slope
multiplicity restriction. None of these bounds excludes cancellation
**between** classes using the actual totient values.

## 1. The common divisors and the remaining prime factors

Fix $v$ as above and put $A=A_v$, $N=N_v$. Write
$$
           g_j=\gcd(A,N+j),\qquad T_j=(N+j)/g_j .
$$
The gcd of the values of $M_v+j$ is $g_j$. Therefore every member of
its class is
$$
                    (r/g_j)(M_v+j),\qquad r\in\mathbb Z_{>0}.
$$
Indeed the denominator of a reduced rational multiplier must divide
all values. In the first case put $B=c_\delta\sqrt{\ln d}$, in the
second $B=c_{\delta,s}(\ln d/\ln\ln d)^{1/3}$. In both cases
$$
                   |r-g_j|\le B g_j/d.                        \tag{2}
$$
For the first case compare the evaluation points after adding the
same $j$, and for the second use the ratio bound
$(R(1+\eta)+d)/R$. When $g_j<d/B$ the only possible $r$ is $g_j$.
For $F_j$ its coefficient is the nonzero sign $y_v$. For $W$ it
is a signed sum of distinct powers of two including $2^{d-j}$,
so again nonzero. Distinct powers occur since the functions are
distinct and equality is as functions. Therefore this class is
exceptional in either case.

At every prime power $p^a\mid A$, at most $1+\lfloor(d-1)/p^a\rfloor$
arguments $N+j$ are divisible by it. Consequently
$$
              \prod_{j=1}^d g_j\le A(d-1)! .
$$
In particular, with $w_j=\max(0,\ln(d/g_j))$, (1) implies
$$
                 \sum_{j=1}^d w_j\ge\delta d-O(\ln d).         \tag{3}
$$
Suppose for contradiction that there are fewer than
$\delta d/(4\ln d)$ exceptional shifts for this column.
Then all except at most this many $g_j$ are at least $d/B$, so
$$
                 \sum_{j=1}^d\ln g_j\ge d\ln d-O(d\ln B).
                                                                    \tag{4}
$$

Define $t_j=\prod_{p\le2d,\ p\mid T_j}p$. We claim that
$$
                    \sum_{j=1}^d \ln t_j\ll d\ln B.          \tag{5}
$$
In fact
$$
     \sum_j\sum_{p\le2d,\ p\mid N+j}\ln p
     \le\sum_{p\le2d}(d/p+1)\ln p\le d\ln d+O(d)
$$
by [the standard prime estimates](carry-density.md#2-an-exponential-sum-over-primes).
The part of $\sum_j\ln g_j$ not already counted by its distinct
primes through $2d$ is $O(d)$. The primes $p>2d$ appearing in these divisors all divide $A$ and
each hits at most once, so even counting their powers costs at most
$\ln A$. For repeated factors use
$$
          \sum_{p^a\mid A,\ a\ge2}(d/p^a+1)\ln p
                              \ll d+\ln A .
$$
Finally any prime through $2d$ counted in both $g_j$ and $t_j$
has $p^2\mid N+j$, so the total overcount is at most
$\sum_{p\le2d}(d/p^2+1)\ln p=O(d)$. These estimates and (4)
prove (5).

Shifts with exceptional classes account for at most $\delta d/4$
in (3). On the rest $w_j\le\ln B$. By (5) the shifts among these
with
$$
                         \ln t_j> C_\delta(\ln B)^2
$$
cost at most $\delta d/4$ for a sufficiently large fixed
$C_\delta$. Thus nonexceptional shifts with $d/B\le g_j\le d$
and $t_j\le\exp(C_\delta(\ln B)^2)$ must account for at least
$\delta d/3$ of (3) eventually.

## 2. Reducing a cancellation to a short totient relation

Divide the possible $g=g_j$ in $[d/B,d]$ into ranges
$$
                d2^{-i-1}<g\le d2^{-i},\qquad
     0\le i\le \lfloor\log_2 B\rfloor,\qquad
                       h=\lfloor B2^{-i}\rfloor.
$$
Put $t=t_j$. For $|u|\le h$, $r=g+u$ is positive and at most $2d$
for large $d$. We have
$$
 \frac{\varphi(r T_j)}{\varphi(T_j)}
               =r\prod_{p\mid r,\ p\nmid t}(1-1/p).           \tag{6}
$$
Hence nonexceptionality implies
$$
   \sum_{|u|\le h} b_u(g+u)
             \prod_{p\mid g+u,\ p\nmid t}(1-1/p)=0.           \tag{7}
$$
In the first case the $b_u$ are ternary, with $b_0=\pm1$,
since each member of the class can occur only once at a fixed
shift.

In the second case normalize by the largest power of two appearing
anywhere in this class. Each $b_u$ is a sum of at most $s$ signed
terms $2^{-a}$ at distinct integers $a\ge0$, because all terms for
the same $u$ come from one slope group. Some $b_u$ includes a term
of magnitude one, hence has absolute value at least $2^{1-s}$ by
binary dominance. We allow ourselves to mark any such $u$.

Take a large fixed $T$ to be chosen later. In the first and second
cases respectively use
$$
  \ln Y=TB\quad\text{or}\quad \ln Y=TB^2\ln\ln d,\qquad U=Y^4 .
$$
In the second case truncate each $b_u$ to exponents
$a\le \lceil8\log_2 Y\rceil$, calling the result $b'_u$.
It still has an entry of absolute value at least $2^{1-s}$.
In the first case put $b'_u=b_u$. In both cases set
$$
                  f_u(t)=\prod_{p\le U,\ p\mid g+u,\ p\nmid t}
                                   (1-1/p).
$$
After dividing (7) by $g$ we obtain, for large $d$,
$$
             \left|\sum_{|u|\le h} b'_u f_u(t)\right|\le Y^{-3}.
                                                                 \tag{8}
$$
Indeed $|b_u|\le2$, the coefficient truncation costs at most
$2Y^{-8}$ per term, the relative size correction is $O(h/g)$,
and each product loses $O((\ln d)/U)$ from omitted primes.
Here $Y=d^{o(1)}$ and $Y$ dominates any fixed power of $\ln d$.

## 3. Counting the integers $g$ admitting a relation

We count (8) with the existential choices of the integer $t$ and
the list $(b'_u)$ on each range. Their combined number is at most
$$
               \exp(C_\delta(\ln B)^2+C_s h L_0),             \tag{9}
$$
where $L_0=1$ in the first case and $L_0=\ln\ln d$ in the second.
Here $C_s$ is absolute in the first case. In the second, each
coefficient uses at most $s$ signed exponents among $O(\ln Y)$
possible ones, so the bound holds with $C_s$ independent of $T$
once $d$ is large depending on $T,s$.

Use [the upper comparison for prime records](tradeoff.md#1-an-upper-comparison-for-prime-divisibility-records).
For clarity, let $D=d2^{-i}$ and $X=\lfloor D/3\rfloor$.
The integer $g-h-1$ is in $[X,5X)$, and the arguments $g+u$
use the shifts $1,\ldots,2h+1$. We may enlarge the sample to all
of this interval. The product of primes up to $2h+1$ is
$\exp(O(B))\le X^{1/100}$, and
$$
           (2h+1)\ln U\le a\ln X
$$
for the small absolute constant $a$ in that comparison. Indeed the
left side is $O(TB^2)$ or $O(TB^3\ln\ln d)$ respectively and we
choose the constant in $B$ sufficiently small after fixing $T$.
Thus the fraction of $g$ in question, with denominator $D$, is
at most a constant times the probability in the independent
prime-residue model plus
$O(\exp(-\ln X/(8\ln U))+X^{-1/3})=o((\ln B)^{-4})$.
The comparison is applied once to the whole event, before any
union bound.

Define
$$
                 \ln Z=2C_\delta(\ln B)^2+2C_s h L_0 .
$$
Then $Z$ exceeds both $2(2h+1)$ and every $t$ in (9). Take $T$
large enough that $Z<Y$. In the first case mark the argument
$g$ itself. In the second we must allow any $g+u$ with
$|b'_u|\ge2^{1-s}$. For each candidate marked argument, the
probability that it has no prime factor in $(Z,Y]$ is
$$
                    \prod_{Z<p\le Y}(1-1/p)\ll\ln Z/\ln Y .
$$
The union bound here costs a factor $m=1$ in the first case and
$m=2h+1$ in the second, regardless of (9).

For the other possibility, remove a hitting prime $p$ of the
marked argument in this band and replace its record by a blank.
For fixed $t,(b'_u)$ and marked $u$ the change upon reinsertion
is $-b'_u f_u(t)/p$, with the product computed before reinsertion.
Distinct candidate primes have changes separated by
$\gg_s Y^{-2}/\ln U$ since the product is at least the full
prime product through $U$. Thus at most one reinsertion can
satisfy (8). Its probability relative to the blank is at most
$2/Z$, since there are $2h+1$ possible hits. Summing over
residual records, the $m$ candidate marks and (9), this costs
$O(m Z^{-1/2})=o((\ln B)^{-4})$.

Consequently the required number of integers $g$ in this range
is at most
$$
      D\left(O\left(m\frac{\ln Z}{\ln Y}\right)
                         +o((\ln B)^{-4})\right).            \tag{10}
$$
In the first case $m\ln Z/\ln Y\ll_\delta
(2^{-i}+(\ln B)^2/B)/T$. In the second it is
$\ll_{\delta,s}(2^{-2i}+(\ln B)^2/B)/T$.
All these estimates are uniform in the ranges.

## 4. The log-weighted count

Equal $g_j=g$ recur at distances divisible by $g$, so any single
$g$ can account for at most $1+d/g\ll 2^i$ positions. Each has
weight $w_j\le(i+1)\ln2$. Multiplying (10) by these bounds
and summing gives at most
$$
 \frac{O_{\delta,s}(d)}{T}\sum_{i\ge0}(i+1)2^{-i}+o(d)
$$
for the total remaining weight. In the first case the implied
constant is independent of $s$. Fix $T$ so large that this is
less than $\delta d/3$ eventually, then take the constant in $B$
small as required by the comparison. This contradicts Section 1.

For perspective, the obstacle shown here concerns an attempt to
cancel all shifts within proportional classes on short intervals.
An odd current pairing and vanishing $W$ would contradict rationality
along unbounded depths $d$ if the support size times the largest
endpoint were $o(2^d)$ and the smallest endpoint tended to infinity. Indeed, for an odd denominator part $q$
we would eventually have an odd integer
$q\sum_v y_v\sum_{j\ge1}2^{-j} a_{N_v+j}$ as soon as the
smallest endpoint tends to infinity, and $W=0$ would bound its
absolute value by $o(1)$. This argument leaves open cancellations involving
different classes, including other uses of multiplicativity.

## 5. A longer weighted window by varying the precision

In the case of $W$, still with at most $s$ columns per slope group,
the same conclusion holds with
$$
               B=c_{\delta,s}\frac{\sqrt{\ln d}}{\ln\ln d},
                     \qquad \eta+d/R\le B/d.                \tag{11}
$$
We test a succession of precisions. Unless a marked prime can
distinguish the sum from zero, the list of appreciable coefficients
must at least double each time. This limits how many tests we need.

Keep the setup of Sections 1 and 2 through (7), including the
normalization by the largest power. On range $i$ change the cutoff
for $t=t_j$ to
$$
                    \ln t\le C_\delta (i+1)\ln B .
$$
This is legitimate by (5), since $w_j\le(i+1)\ln 2$ there, so
the total discarded weight for violating this bound is at most
$O(d/C_\delta)$ over all ranges together.

Write $L=\ln\ln d$, and put
$$
 \Delta=T B L,\qquad r_0=\lceil\log_2(2h+1)\rceil,
 \qquad Y=\exp(\Delta/8),\qquad U=\exp(4(r_0+2)\Delta)
$$
for a sufficiently large fixed $T$. Apply the same upper comparison
as in Section 3 with cutoff $U$. The size condition is now
$(2h+1)\ln U\ll T B^2 L^2$, which is admissible by (11) on
choosing $c_{\delta,s}$ small enough after $T$. The comparison
error remains $o((\ln B)^{-4})$ uniformly in the ranges.
Define $f_u(t)$ as before. By (7),
$$
           \left|\sum_{|u|\le h} b_u f_u(t)\right|
                         \le e^{-2(r_0+2)\Delta}.
$$
Indeed the truncation of prime factors and the replacement of
$(g+u)/g$ by one cost $O(h(\ln d)/U+h^2/g)$, and
$\ln U=o(\ln d)$.

For $0\le r\le r_0+1$, write
$$
      \theta_r=2^{-s}e^{-r\Delta},\qquad
      m_r=\#\{u:|b_u|\ge\theta_r\}.
$$
We have $m_0\ge1$. For the first $r$ with $m_{r+1}<2m_r$
we must have $0\le r\le r_0$ and $m=m_r\ge2^r$. Discard
coefficients below $\theta_{r+1}$ in magnitude and truncate
the others to exponents $a\le\lceil 2(r_0+2)\Delta/\ln2\rceil$.
The resulting list $b'_u$ has fewer than $2m$ nonzero
coefficients, at least $m$ of magnitude $\ge\theta_r/2$, and
$$
           \left|\sum_{|u|\le h} b'_u f_u(t)\right|
                              \le 10 h\theta_r e^{-\Delta}.   \tag{12}
$$
For fixed $r,m$ the number of possible lists and choices of $t$
is at most
$$
                \exp(C_\delta(i+1)\ln B+C_s m L).
$$
In fact the logarithms of both the number of sites and the
number of possible exponents are $O(L)$, and there are at most
$s$ exponents per retained site.

Set $\ln Z=2C_\delta(i+1)\ln B+2C_s m L$. Then $2(2h+1)<Z<Y$
for sufficiently large $T$, and $Z$ exceeds every allowed $t$.
If a site with $|b'_u|\ge \theta_r/2$ has a hitting prime in
$(Z,Y]$, the change upon reinsertion has spacing
$\gg\theta_r/(Y^2\ln U)>20 h\theta_r e^{-\Delta}$.
Consequently the model probability of this case for any of the
lists in (12) is $O(h Z^{-1/2})$. We may choose $C_s$ sufficiently
large in the count so that this, even summed over all $r,m$,
is $o((\ln B)^{-4})$.

Otherwise some $m$ sites all have no hit in the band. This event
does not require any enumeration of lists. By independence at
different primes and the distinctness of the sites modulo
$p>Z$, its probability is at most
$$
 \binom{2h+1}{m}\prod_{Z<p\le Y}(1-m/p)
 \le \left(\frac{C h\ln Z}{m\ln Y}\right)^m
 \le \left(\frac{C_{\delta,s}(i+1)2^{-i}}{T}\right)^m .
$$
Here $1-m/p\le(1-1/p)^m$ and $\ln B\ll L$.
Take $T$ large so that the base is at most $1/2$ on every range.
Summing first over $m\ge 2^r$, then $r\ge0$, costs
$O_{\delta,s}((i+1)2^{-i}/T)$. These events, including (12),
are specified by the records only. As in Section 3 we pay the
comparison error just once per dyadic range.

We now have (10) with the parenthesis there replaced by
$O_{\delta,s}((i+1)2^{-i}/T)+o((\ln B)^{-4})$.
The sum $\sum_{i\ge0}(i+1)^2 2^{-i}$ converges, so Section 4
gives the same contradiction with $T$ sufficiently large, proving
(11).

## 6. A support bound at arbitrary width

For fewer exceptional classes, [the anchor count](anchor-count.md) strengthens the square root bound below to nearly one column per shift.

There is also a width-independent argument for $W$. Allow any number
$k\ge1$ of occupied columns and any number of offsets per slope.
Assume $\ln A_v\le C d$ for each $v$, where $C>0$ is fixed.
If $W$ has fewer than $d/4$ exceptional classes, then
$$
                             k\gg_C \sqrt d .
$$
If instead every reduced ratio $A_w/A_v$ has denominator at most
$D$, the bound is $k\gg d/\ln(2D)$, with no assumption on the
absolute sizes of the $A_v$. In particular the latter bound is
$\gg_C d/\ln d$ for any construction with $A_v=P/e_v$ and
positive integers $e_v\le d^C$.

For real $x$ take the upper envelope
$$
      J(x)=\max_v j_v(x),\qquad j_v(x)=A_v x-N_v .
$$
It is continuous and strictly increasing. For each $1\le j\le d$
take $x_j$ with $J(x_j)=j$, and fix any maximizing $v=v(j)$
using one consistent tie order. Its set of $j$ is an integer
interval for each $v$, since the conditions against other lines
are linear inequalities in $x$. Another term $(w,j')$ in the
class of $(v,j)$ must have $j'=j_w(x_j)\le j$. Indeed the
proportionality ratio is $A_w/A_v$, as is seen by subtracting
the values at $o$ and taking gcds. Thus $x_j=(N_v+j)/A_v$
is common to the class. In particular these $d$ classes are
distinct.

Suppose this class cancels. At least one other term $(w,j')$
has 2-adic valuation, including the binary weight, no larger
than the valuation of the $(v,j)$ term. Otherwise that term
would have unique least valuation. Write $A_w/A_v=h'/h$
in lowest terms. Then $h\mid g_j=\gcd(A_v,N_v+j)$ and
$$
  0\le j-j'\le v_2(\varphi(N_v+j))-v_2(\varphi(N_w+j'))
                       \le\log_2 h .
$$
The last inequality follows by writing the arguments as $h t,h't$
and noting that $\varphi(h t)/\varphi(t)$ is a positive integer
at most $h$, and the analogous ratio for $h'$ is integral.
We have $A_w\ne A_v$, since equality would require $h=1$
and $j'=j$, making the two functions identical.

For any fixed partner $w$ and fixed integer gap $l$, the equation
$J(x)-j_w(x)=l$ can supply at most two such points $x_j$.
The left hand side is convex. Three points of equality force
constancy between the outer points, and at any interior point
of such an interval all maximizing lines have slope $A_w$.
Thus only the two ends of a level interval could count.
Consequently at most $2k(1+H)$ of the classes can cancel with
these gaps at most $H$. Taking $H=\log_2 D$ proves the
reduced-ratio assertion.

Under the other hypothesis, apply the factorial bound to each
interval of $j$ maximizing a given line. For an interval of length
$m\ge1$ it gives a product of gcds at most $A_v(m-1)!$.
Multiplying yields
$$
                   \sum_{j\le d}\ln g_j\le C k d+d\ln d .
$$
Thus at least half the shifts have $\ln g_j\le 2(Ck+\ln d)$.
At least $d/4$ of these classes cancel. Taking
$H=2(Ck+\ln d)/\ln 2$ above gives $d\ll_C k(k+\ln d)$,
proving the claim.
