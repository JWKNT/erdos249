# A full interval of normalized tail limits along powers

Put $a_n=\varphi(n)/2$ for $n\ge3$,
$s_n=\sum_{i\ge1}2^{-i}a_{n+i}$,
$V_n=2s_n/n$ and $f(k)=\varphi(k)/k$.
Let $b$ be $2$, $27$, or any prime at least five. Fix any finite set $\mathcal C$ of positive
integers and write
$$
        U_c=\sum_{i\ge1}2^{-i}f(cb+i),\qquad
        W_c=2^{-c}f(c(b+1))\qquad(c\in\mathcal C).
$$

**Theorem.** For every $z\in[0,1]$ and every $\epsilon>0$,
a set of positive lower density of positive integer exponents $j$
satisfies
$$
       \max_{c\in\mathcal C}
       |V_{cb^j}-(U_c-(1-z)W_c)|<\epsilon .                     \tag{1}
$$
One can also require $j\equiv1\bmod H$ for any fixed positive
integer $H$. In particular $V_{2^j}$ has an interval of limit values of
length $1/3$. At $n=27^j$ the pair $(V_n,V_{2n})$ has a line
segment of limit values with first coordinate length $3/14$ and
slope $1/2$.

For prime bases the [unit and prime power construction](prime-power-units.md)
uses this extra congruence to prescribe **all the low bits** on
two pairs of adjacent positions.

**Adjacent consequences.** At $n=27^j$ take $A=5,B=4$, or at
$n=2\cdot27^j$ take $A=11,B=14$. For each choice separately,
each strict sign and each $\epsilon>0$, a positive lower density
of $j$ give
$$
    A a_n-B a_{n-1}\equiv1\pmod2,\qquad
                    0<\pm(A s_n-B s_{n-1})<\epsilon n .        \tag{2}
$$
These tests therefore achieve an exact one-bit midpoint with
fixed coefficients at these powers. They have the usual
[odd current pairing](adjacent-criterion.md#1-a-common-depth-and-a-single-real-phase)
at $\gg n/\ln n$ legal depths. At $n=2^j$, the unit difference
$s_n-s_{n-1}$ also reaches both signed windows in (2), with no
midpoint claim for these unit weights.

If $S=\sum_{r\ge1}2^{-r}\varphi(r)$ is rational with odd denominator
part $q$, let $h_n=q s_{n-1}$ and
$g_n=\gcd(h_n,a_n)=\gcd(h_n,h_{n+1})$ at all sufficiently large
indices. For every fixed $D>0$, a set of positive lower density
of $j$ satisfies **simultaneously**
$$
                g_{27^j}<27^j/D,\qquad
                g_{2\cdot27^j}<27^j/D.                         \tag{3}
$$
One may also require these estimates for $j,j+1,\ldots,j+k$
simultaneously for any fixed $k$. Thus a common fixed bound
on the reduced denominators of the adjacent ratios cannot hold,
even on any one of these finitely many dilations chosen separately
at each exponent. This does not prove that either gcd reaches one.
The absolute real error in (2) need not be bounded, let alone
tend to zero.

The main idea is to select exponents that are zero or one at
each prime power. At all but one forward shift this forces every
large prime hit into a set with convergent reciprocal sum. The
exceptional shift can lose an arbitrary fraction of its product.

## 1. A small order estimate

For a nonzero rational $a\ne\pm1$, write $d_r(a)$ for its
multiplicative order modulo a prime $r$ away from its numerator
and denominator. For every fixed $C>0$,
$$
             \sum_{r:\ d_r(a)\le \sqrt r(\ln r)^C}\frac1r
                              <\infty .                         \tag{4}
$$
Here and below sums and products indexed by $r$ are over primes.

Here is an elementary proof. On $X<r\le2X$ put $L=\ln X$,
$B=\ln L$. Orders below $\sqrt X/L^3$ occur for
$O_a(X/L^7)$ primes: writing $a=u/v$ in lowest terms, they
divide the nonzero product of $u^i-v^i$ up to this cutoff, whose
absolute value has logarithm $O_a(X/L^6)$. The other orders
in (4) give divisors of $r-1$ between $\sqrt X/L^3$ and
$\sqrt X L^{C+1}$.

Put $Y=X^{1/B^3}$ and let $w(n)$ count distinct odd primes
through $Y$ dividing $n$. First count integers $r\in(X,2X]$
with no such prime divisor and $w(r-1)\ge 3B/2$. In the
independent model of uniform residues at those primes, the
avoidance costs $O(1/\ln Y)$ by Mertens' theorem. Conditional
on avoidance, $w(r-1)$ is a sum of independent indicators of
mean $B+O(\ln B)$ in total, since their probabilities are
$1/(p-1)$. Its upper tail costs $O(\exp(-cB))$ for some
absolute $c>0$ by the exponential Markov inequality.

For $w(r-1)<3B/2$ write $r-1=de$ with $d$ in the displayed
divisor range. Cover $d$ by $O_C(B)$ dyadic intervals
$[D,2D)$ and use $1\le e\le 2X/D$ in each. In the independent
model of uniform residue pairs, require $de+1$ to have no odd
prime divisor through $Y$. This costs $O(1/\ln Y)$ since
the excluded probability at $p$ is $(p-1)/p^2$.
Conditional on avoidance, $w(de)$ has independent indicators
with probabilities $(2p-1)/(p^2-p+1)$, hence mean
$2B+O(\ln B)$. The lower tail costs $O(\exp(-cB))$.

For clarity, in each model record either of the two indicated
hits at each prime or a blank. The joint record laws transfer
to the integer interval or box with total variation error
$O(\exp(-B^2))$. Indeed for $l=\lceil B^2\rceil$ the sum
of model probabilities of prescriptions of $l$ hits is at most
$(C_1 B)^l/l!$. The probability of a fixed list of at most $l$
hits differs from the model by $O(Y^l X^{-1/3})$ by CRT and
counting complete periods in each variable, since each side has
length at least $X^{1/3}$. There are at most $(3Y)^l$ such lists.
For patterns with fewer than $l$ hits use inclusion-exclusion
through total order $l-1$ to exclude further hits. The error
is bounded by prescriptions of $l$ hits extending the pattern.
On summing over patterns each list occurs at most $2^l$ times,
and the order-$l$ sum bounds the probability of more hits too.
Both $2^l(C_1 B)^l/l!$ and $2^l(3Y)^lY^l X^{-1/3}$ are
$O(\exp(-B^2))$. This proves the comparison.

The total number of primes in these two counts is
$O_C(XB^4 e^{-cB}/L)$, since each box has $O(X)$ points.
Their reciprocal contributions are summable over dyadic $X$,
proving (4).

## 2. Exponents that are locally zero or one

For now fix a finite set $Z$ of odd primes. For every integer
$d\ge1$, define $e_Z(d)$ modulo $d$ by CRT. At each prime power
exactly dividing $d$, take zero if the prime is in $Z$, one
otherwise. This prescription is compatible under taking divisors.
For $r\nmid b$ put
$$
 d_r=d_r(b),\qquad u_r=b^{e_Z(d_r)}\bmod r ,
$$
and for $r\mid b$ put $u_r=0$. Define
$$
 F_{c,i}(Z)=\prod_{r:\ c u_r+i\equiv0\bmod r}(1-1/r),\qquad
 V_c(Z)=\sum_{i\ge1}2^{-i}F_{c,i}(Z).
$$
Products here are decreasing limits of finite products.
For $Z=\varnothing$ we have $u_r=b\bmod r$ and $V_c(Z)=U_c$.

Suppose $r\nmid 2bci$ and $cu_r=-i\bmod r$. Write
$d_r=d_0d_1$ where $d_0$ is supported on $Z$ and
$\gcd(d_1,\prod_{p\in Z}p)=1$. Then
$$
             d_r(-i/c)\mid d_1,\qquad
             d_r(-i/(cb))\mid d_0 .                             \tag{5}
$$
Indeed the first residue equals $b^{e_Z(d_r)}$, the second
$b^{e_Z(d_r)-1}$. For $i\ne c,cb$, the two rational numbers
are different from $\pm1$, and one order in (5) is at most
$\sqrt r$. Thus **independently of $Z$** the possible hits
at this shift lie in a set of primes with convergent reciprocal
sum by (4). At $i=cb$ the second order is two, impossible since
$d_0$ is odd.

For $i=c$, the relevant odd primes $r\nmid bc$ are exactly
those with
$$
                   d_r=2m,\qquad m\text{ supported on }Z .     \tag{6}
$$
Indeed $u_r=-1$ if and only if $u_r$ has order two, and its
order is exactly $d_1$. These primes also have convergent
reciprocal sum for fixed finite $Z$. Those with $d_r\le\sqrt r$
are covered by (4). For the rest $r=1+k d_r$ with $k\le d_r$.
For each possible order $d$ the sum of $1/(1+kd)$ over
$1\le k\le d$ is at most $(1+\ln d)/d$. The sum of this
quantity over $d$ supported on a fixed finite set of primes
converges by the geometric series at those primes.

## 3. Approximating these products at actual exponents

For each fixed finite $Z$, each finite list of $c$ and each
$\eta>0$, a positive lower density of exponents $j$ satisfies
$$
                 \max_c|V_{cb^j}-V_c(Z)|<\eta .                 \tag{7}
$$
Fix first a finite number of forward shifts. Let $R$ tend
to infinity and take
$$
 D=\operatorname{lcm}(1,2,\ldots,\lfloor R\rfloor,
                 2^{\lceil2\log_2 R\rceil}),\qquad
                 j\equiv e_Z(D)\pmod D.
$$
Then $\ln D=O(R)$ by Chebyshev's bound. All hits through $R$
are as prescribed. We show for each fixed $c,i$ that the mean
cost $\sum_{r>R,\ r\mid cb^j+i}1/r$ on this progression tends
to zero, taking the upper limit over $1\le j\le N$ first.

Primes beyond $N^2$ contribute $O_{b,c,i}(1/N)$ by counting
prime factors. For $R<r\le N^2$ write
$g=d_r/\gcd(d_r,D)$. The hit, if possible, fixes one class
of the progression parameter modulo $g$, of frequency at most
$1/g+O(D/N)$. The rounding errors total $o_R(1)$ as $N\to\infty$.
Above $\exp(C_2 R)$ for a sufficiently large absolute $C_2$,
discard the primes with $d_r\le\sqrt r$ using (4). All others
have $1/g\le D/\sqrt r\le r^{-1/4}$, with negligible total
cost. Through $\exp(C_2 R)$ those with $g>(\ln R)^2$ contribute
$O(1/\ln R)$ by Mertens' theorem.

For the remaining $g\le(\ln R)^2$ suppose first $i\ne c,cb$.
On writing $d_r=g d'$ we have $d'\mid D$. Hence the orders of
$(-i/c)^g$ and $(-i/(cb))^g$ divide complementary coprime
factors of $d'$ by the proof of (5) applied to the base $b^g$.
One of $d_r(-i/c),d_r(-i/(cb))$ is therefore at most
$g\sqrt{d'}\le\sqrt r(\ln r)^2$. This costs $o(1)$ by (4).

If $i=c$, a hit requires $d_r=2m$ with $m$ odd and $m\mid j$,
since $j$ is odd. Any prime of $m$ at most $R$ must belong
to $Z$, by the prescribed class of $j$. Larger prime divisors
of $m$ are impossible since they would divide $g$. Thus (6)
applies and its reciprocal tail tends to zero. If $i=cb$,
then $b^{j-1}=-1\bmod r$ and $2^{\lceil2\log_2 R\rceil}\mid j-1$.
This forces $r\equiv1$ modulo that same power of two. Through
$\exp(C_2 R)$ even summing over all positive integers greater
than one in that progression costs $O(1/R)$.

This proves the mean estimate. The omitted Euler factors
change each retained term by at most their reciprocal sum. Apply
Markov's inequality on the progression and use §2 to discard
the corresponding limiting tails above $R$. Finally,
$$
        V_n=\sum_{i\ge1}2^{-i} f(n+i)+O(1/n)
$$
by $\sum i2^{-i}=2$, so a sufficiently long fixed list of
terms proves (7).

## 4. Varying the exceptional shift

For large $Y$ add to $Z$, initially empty, the odd primes
$\ell>Y$ in increasing order, stopping after any finite number
of steps. All local residues at $r\le Y$ remain unchanged.
By (5) and convergence in (4), first on finitely many terms
and then using geometric tails, uniformly throughout this process
$$
 V_c(Z)=U_c-(1-z_Z)W_c+o_{Y\to\infty}(1),\qquad
 z_Z=\prod_{\substack{r\nmid 2b,\ d_r=2m,\ m>1\\
                                m\text{ supported on }Z}}(1-1/r).
                                                                    \tag{8}
$$
Indeed the only newly affected primes at $i=c$ satisfy (6)
with $m>1$ and are larger than $Y$, hence do not divide any
of the fixed $c$.

For every fixed $Y$, $z_Z$ tends to zero as we keep adding
primes. For $b=2$ use primes $r\equiv3\bmod8$ and
$r\equiv2\bmod\ell$ for odd primes $\ell\le Y$.
For $b=27$ use $r\equiv7\bmod36$ and the same conditions
for $5\le\ell\le Y$. These are reduced classes of fixed
modulus. In both cases $r\equiv3\bmod4$ and $b$ is a quadratic
nonresidue by quadratic reciprocity. Thus $d_r$ has exactly
one factor of two. In the second case $v_3(r-1)=1$ and the
order of $27=3^3$ divides $(r-1)/3$, so it is prime to three.
For a prime base $b\ge5$, assume $Y>b$. Impose $r=3\bmod4$.
Modulo $b$ choose a unit other than one that is a quadratic
nonresidue if $b=1\bmod4$, or a quadratic residue if
$b=3\bmod4$. Such a choice exists since $(b-1)/2\ge2$.
For all other odd primes $\ell\le Y$ take $r=2\bmod\ell$.
Again $b$ is a nonresidue at $r$, and $r-1$ has exactly one
factor of two and no odd prime factors through $Y$.

In all cases the odd prime divisors of $d_r$ exceed $Y$. Apart
from the finitely many primes dividing $b+1$, each of these
primes eventually appears in (8). Their reciprocal sum diverges
by the prime number theorem for fixed progressions.

The change in $z_Z$ at a single step tends to zero uniformly
as $Y\to\infty$. In fact when adding $\ell$ the newly included
primes have $\ell\mid d_r$ and no prime factor of $d_r$ exceeds
$\ell$. Through $r\le\exp(\sqrt\ell)$ the progression
$r\equiv1\bmod\ell$ costs $O(1/\sqrt\ell)$ in reciprocal sum.
Above this cutoff, the orders through $\sqrt r$ cost $o(1)$
by (4). The other orders cost at most
$$
        \sum_{\substack{d>\exp(\sqrt\ell/2)\\
                          p\mid d\Rightarrow p\le\ell}}
                         \frac{1+\ln d}{d}=o(1).
$$
To see the last bound put $\sigma=1/\ln\ell$. On this range
$(1+\ln d)d^{-\sigma/2}\ll1/\sigma$ and
$d^{-\sigma/2}\le\exp(-\sigma\sqrt\ell/4)$.
The sum of $d^{-1+\sigma}$ over the indicated smooth numbers
is at most $\prod_{p\le\ell}(1-p^{-1+\sigma})^{-1}
\ll(\ln\ell)^{O(1)}$ by Mertens and $p^\sigma\le\mathrm e$.
This proves the small-change claim. Consequently we can
approximate any $z\in[0,1]$ in (8) by a finite choice of $Z$,
and then (7) proves (1). Taking $Y>H$ and $R>H$ ensures
$H\mid D$ and $e_Z(D)=1\bmod H$, giving the additional
congruence assertion.

## 5. Applications

At $n=c\cdot27^j$ for $c=1,2$ we have $a_n=27^j/3$ odd, so
$A$ odd and $B$ even give the one-bit midpoint. Also
$$
         \frac{4(A s_n-B s_{n-1})}{n}
                 =(2A-B)V_n-\frac{2B}{3c}.
$$
For the two pairs in (2) the target values are $4/9$ and $7/12$
respectively. The first six terms of $U_1,U_2$ at $b=27$
are $38182981/66454080$ and $46167841/75095790$, respectively.
The remaining sums are each at most $1/64$.
With $W_1=3/14$ and $W_2=3/28$, the targets are strictly
inside their respective intervals. Apply (1) on either side.
At $b=2$, $c=1$, the analogous partial sum is $8249/13440$,
and $W_1=1/3$. Thus $1/2$ is interior and the unit difference
assertion follows from $2(s_n-s_{n-1})=s_n-a_n$.

For (3) use $s_{n-1}/a_n=1/2+(3c/4)V_n$.
When $g_n\ge27^j/D$ this ratio, equal to $h_n/(q a_n)$,
has reduced denominator at most $qD/3$. Its size is bounded
by an absolute constant. Only finitely many values need to be
avoided, and the limiting expression is nonconstant in $z$.
The same holds for $n=c\cdot27^{j+t}$ for any fixed $t\ge0$,
by using the coordinate $c\cdot27^t$ in (1). Choosing $z$
off this finite list and then a sufficiently small neighborhood
proves the simultaneous assertion.
