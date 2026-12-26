# Mean square of the even–odd discrepancy with a variable auxiliary prime

Keep the [disjoint-list construction](paired-disjoint.md#1-the-statistic)
and its original strict odd pair. We enlarge the interval for the auxiliary
prime. Averaging this prime and the initial position gives an upper bound
with half the leading constant in the [uniform estimate](paired-product-upper.md).
The [matching lower bound](paired-product-variable.md) concerns the same
modified step.

## 1. Statement

Use
$$
  B=\ln m,\qquad b=\ln2,\qquad R=m/\sqrt B,\qquad
  Q=\exp(CR),\qquad C\ge1\ \text{fixed}.
$$
Choose $w=p_*$ uniformly among primes in $[Q,2Q]$ dividing none of
$G+j$ for $|j|\le3m$. There are $\asymp Q/\ln Q$ choices by the prime
number theorem, since the log of the product of the excluded integers
in absolute value is $O(m^2)$. Write
$$
 H_0=4\prod_{5\le p\le P}p,\qquad H=wH_0,\qquad g_0=6H_0,
                  \qquad P=m/10 .
$$
The enlargement preserves disjointness and the scan since
$Q=X^{o(1)}$, $H=X^{.1/b+o(1)}$ and $N=\lfloor X^{.8}\rfloor$.
Take $t=3n-3+j$ uniformly on the original consecutive interval $I$,
independently of $w$. Put $Y=X2^{-L}=m\exp(\sqrt B/4+O(1))$,
$e(x)=\exp(2\pi i x)$ and
$$
 U_t(r)=e(D_L(2r)-D_\infty(2r)),\qquad
                  S_U(t)=\sum_{r=N}^{2N-1}(-1)^rU_t(r).
$$

**Theorem.** For every allowed gap, uniformly in that choice,
$$
 \left(\mathbb E_{w,t}|S_U(t)|^2\right)^{1/2}
       \le \exp\big((b/10+o(1))R\big).                           \tag{1}
$$
There is no hypothesis on $S$ in (1). Markov's inequality, for example
allowing an extra factor $m$ in the root mean square, gives the same
upper bound with the average over $t$ only for all but a proportion
$o(1)$ of auxiliary primes. For every $w,t$ the absolute
value is at most $\exp((b/5+o(1))R)$ by the
[uniform estimate](paired-product-upper.md#1-bounds). That proof only
uses that the varying primes do not divide $6H$, all primes through
$P$ divide $6H$ and the arguments stay in range. If $S$ is rational,
both estimates apply also to the actual phases $e(D_L(2r))$ by
[affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation).
The mean square argument below uses the enlarged choice of $w$.

## 2. Removing the fixed factor at the auxiliary prime

The first $3m$ omitted slots suffice at a total cost $O(NY2^{-3m})=o(1)$.
For $s=(u,v,h)$, $u,v=0,1$, $1\le h\le3m$, set
$$
 a_s=t+6Hr+3uH+vG+L+h,\qquad
 F_s=F_P(t+vG+L+h),\qquad \epsilon_s=(-1)^{u+v}.
$$
Here $F_P(a)=\prod_{p\le P,\ p\mid a}(1-1/p)$ and $F_s=F_P(a_s)$.
Put
$$
 \rho_p=-\ln(1-1/p),\qquad
 z_s=\sum_{\substack{p\le4X,\ p\nmid6H\\p\mid a_s}}\rho_p,\qquad
             f_s=1-\mathbf1_{w\mid a_s}/w .
$$
The $f_s$ are independent of $r$. By the
[identity for $V$](paired-disjoint.md#2-disjointness-and-exact-cancellation),
the truncation of $U_t(r)$ is
$$
       e\left(-\sum_s\epsilon_s 2^{-L-h} a_s F_s
                          (1-f_s\exp(-z_s))\right).
$$
The terms $\mathbf1_{(a_s,\Pi)=1}$ cancel between the two values of $u$.
We will replace the truncated phase by
$$
   U^0_t(r)=e\left(-\sum_s c_s(t)(1-\exp(-z_s))\right),\qquad
       c_s(t)=\epsilon_s2^{-L-h}(t+vG)F_s .                      \tag{2}
$$
This leaves the original divisibility conditions at $p\nmid6H$ intact.

The change in the alternating sum is $o(1)$ uniformly. To account
for the length $N$, interpolate the argument of $e$ by adding to
the one in (2) a complex parameter $\zeta$ times the difference
between the truncated and replacement arguments. That difference
is an affine combination of $1,\exp(-z_s)$ whose coefficients,
including $N$ times their derivatives in $r$ with $z$ held fixed,
have total absolute value
$$
                O(\xi),\qquad \xi=Y(Q^{-1}+(NH+m)/X).
$$
For a slot at $h$ the bound for its individual coefficient is
$O(2^{-h}\xi)$. On $|\zeta|\le1/\xi$, the interpolated exponential
is bounded by an absolute constant for all nonnegative coordinates
$z_s$. The coefficients of the $\exp(-z_s)$ in its exponent and $N$
times their derivatives are $O(Y2^{-h})$.

Thus the [stopped expansion](paired-smooth-means.md#3-a-finite-expansion-with-a-stopping-rule)
and [its optimized bound](paired-product-upper.md#2-the-optimized-exponent)
give $\exp((b/5+o(1))R)$ for the alternating sum on this disk. Indeed
the derivative bounds only acquire the constant bound on the
exponential and a fixed multiplier in the slot majorants. The support
of each term is a progression of odd step, on which alternating
partial sums have absolute value at most one. The same bound follows
by the calculation in Section 3 below with stopping threshold $N$.
By Cauchy's coefficient estimates the difference between $\zeta=1$
and $\zeta=0$ costs $O(\xi)\exp((b/5+o(1))R)=o(1)$.

## 3. Expansion by the product of selected primes

Partition $I$ into progressions modulo $g_0$, independently of $w$.
Work on one of them, writing $t=t_0+g_0 l$, $0\le l<T$, where
$T=X^{1-.1/b+o(1)}$. The factors $F_s$ are constant here, so the
coefficients $c_s$ in (2) are affine in $l$. At a prime $p\nmid6H$
each divisibility test $p\mid a_s$ specifies just one residue of
$l+wr\bmod p$.

Use the [stopping rule](paired-smooth-means.md#3-a-finite-expansion-with-a-stopping-rule)
on (2) with threshold
$$
                     D=N\exp(.4R)=X^{.8+o(1)} .
$$
In increasing prime order write each translation by the contribution
to $z$ as the identity plus its difference from the identity. At primes
where the difference is selected, specify the residue of $l+wr$.
Stop a term on the first selected product $d>D$, leaving later
translations intact. For completed terms $d\le D$, together the
contributions are
$$
          \sum_{\substack{d\le D\\ (d,6H)=1}}\ \sum_{a\bmod d}
               C_{d,a}(l)\,\mathbf1_{l+wr\equiv a\bmod d}.       \tag{3}
$$
The functions $C_{d,a}$ may depend on $w$ and $t_0$. For a function
on $[0,T-1]$ denote the supremum of its absolute value plus its total
variation by $\|\cdot\|_*$. We will use majorants $M_d$ independent of
$w,t_0$ satisfying
$$
 \begin{aligned}
 \sum_{a\bmod d}\|C_{d,a}\|_* &\le M_d,\\
 \sum_{d\le D}M_d &\le \exp((b/5+o(1))R),\\
 \max_{d\le D} M_d &\le \exp(o(R)).                              \tag{4}
 \end{aligned}
$$
We can take $M_d=0$ outside squarefree products of primes above $P$,
including the empty product among allowed indices. For the stopped
terms we only need a sum of uniform absolute bounds, which is also
at most $\exp((b/5+o(1))R)$.

### Total mass

Here are details ensuring the majorants work simultaneously for all
$w$. Take $y_s=C_1Y2^{-h}$ for a fixed sufficiently large $C_1$.
Write each difference as an integral of a directional derivative. The
[derivative bound](paired-smooth-means.md#4-the-total-cost-of-the-expansion)
assigns each selected prime to one slot, fixing its residue. When
$k_s$ primes are assigned to each $s$, the contribution is bounded by
$$
   \prod_{p\mid d}\rho_p\prod_s T_{k_s}(y_s),\qquad
     \sum_{j\ge0} T_j(y)\frac{x^j}{j!}=\exp(y(\exp x-1)).
$$
This is uniform even with the other translations retained. For
variation, differentiating in $l$ before applying the differences adds
a sum of factors proportional to $c'_s(1-\exp(-z_s))$. The constant
part costs $O(Y)$ in total after integration in $l$, since
$T|c'_s|\ll y_s$. The $\exp(-z_s)$ part uses the corresponding
generating function at that slot multiplied by $\exp x$, by the
product rule. Summing the bounds over assignments for each fixed
product gives majorants independent of $w$, since the actual residues
do not enter these bounds. We may include the prime $w$ in the
majorants even though it is absent from the expansion.

For $\epsilon=(\sqrt B/4+2\ln B)/\ln P$ put
$$
            x=\sum_{P<p\le4X}\rho_p p^{-\epsilon}
                     \ll P^{-\epsilon}/\epsilon .
$$
Then $Yx=o(R)$. Insert $(D/d)^\epsilon$ on completed terms.
After ordering the primes at each slot and then dropping distinctness,
the sum of weights for the counts $k_s$ costs at most
$\prod_s x^{k_s}/k_s!$. Thus the total bound including variation is
$$
       D^\epsilon(1+O(Y\exp x))\exp((\exp x-1)\textstyle\sum_s y_s)
                       \le \exp((b/5+o(1))R).
$$
For stopped terms use the majorant only on the product before
the last selection. That prime costs $\sum_{p\le4X}\rho_p=O(\ln X)$.
The increase from $T_j$ to $T_{j+1}$ at its assigned slot
differentiates the generating function there, giving the additional
factor $\sum_s y_s\exp x=O(Y)$ on summing over assignments of the
last prime. These polynomial factors in $m$ preserve the bound.

### Mass at one product

We can take the minimum of the preceding majorant and the following
one at each $d$. Let $k$ be the number of prime factors of $d$, so
$k\le\ln D/\ln P=O(m/B)$. Split the slots at
$h_*=\lceil 5\log_2 m\rceil$. For any selected prime the translation
is a product $E_1E_2$ of translations on slots with $h\le h_*$ and
$h>h_*$ respectively. Write
$$
            E_1E_2-1=(E_1-1)+E_1(E_2-1).
$$
For the first summand there are at most $4h_*$ possible residues.
Use two translations, including the identity, in its absolute bound.
For the second summand only differentiate on the late slots and use
the resulting assignment to specify the residue. All translations
commute and keep the coordinates nonnegative.

For any fixed set of $j$ primes of the second type their total cost
for the supremum is at most
$$
         (2/P)^j j!\,[x^j]\exp\left((\exp x-1)
                                   \sum_{s:\,h>h_*} y_s\right).
$$
Here $[x^j]$ denotes the coefficient of the indicated power. Indeed
the assignments with counts $k_s$ have multiplicity $j!/\prod_s k_s!$.
The sum of the late $y_s$ is $o(1)$, so the coefficient is bounded by
a constant by evaluation at one and nonnegativity. Variation costs
at most an extra factor $O(1+Y)$ by the same evaluation with a possible
extra $\exp x$ at one slot. Also $(2/P)^j j!\le1$ eventually since
$j\le k=O(m/B)$. After summing over choices of types we therefore
have a bound
$$
          O(1+Y)(8h_*+1)^k
                    =\exp(O(B+m\ln B/B))=\exp(o(R)).
$$
This proves (4).

## 4. The stopped terms

Each stopped term is supported on one class of $l+wr$ modulo its
product $d>D$. For a given $l$ there is at most one $r$ in the
length-$N$ sum since $(d,w)=1$. For uniform $l$ the probability of
any such occurrence is at most $N(1/d+1/T)$ by a union bound.
Multiplying the square root of this probability by the uniform bound
for the term and summing over stopped terms gives a root mean square
at most
$$
    \exp((b/5+o(1))R)\sqrt{N/D+N/T}=o(1).
$$
Here $b/5<.2$ and $N/T$ saves a power of $X$. The estimate holds
separately for each $w$.

## 5. Frequencies of the completed terms

Expand the congruence in (3) by additive characters. Summing with
the alternating sign over $r$ gives a sum over $d\le D$, $(d,6H)=1$
and $0\le j<d$ of terms
$$
       e(\alpha l)\,B_{d,j}(l)\,\frac1d
             \sum_{r=N}^{2N-1} e((w\alpha+1/2)r),
 \qquad \alpha=j/d,\qquad
       B_{d,j}(l)=\sum_{a\bmod d} C_{d,a}(l)e(-ja/d).
$$
In particular $\|B_{d,j}\|_*\le M_d$. For each $d$ relabel $j$ by
the unique odd integer $a$ in $(-d,d]$ satisfying
$$
                         2wj\equiv d+a\pmod{2d}.
$$
This is a bijection since $(w,d)=1$ and $d$ is odd. The geometric
sum divided by $d$ has modulus at most $1/|a|$, since the distance
of $w\alpha+1/2$ to an integer is $|a|/(2d)$. Thus each frequency
has a coefficient function of norm at most
$$
                             b_{d,a}=M_d/|a|.                     \tag{5}
$$
By partial summation the absolute mean of the product of one term
and the conjugate of another over $l$ is at most a constant times
$$
 b_{d,a}b_{d',a'}\min\left(1,\frac1{T\|\alpha-\alpha'\|}\right),     \tag{6}
$$
using distance to the nearest integer and taking the minimum as one
for identical frequencies.

Put $A=\exp(R/2)$. First take $|a|>A$. At fixed $d$, the sum of
the minimum in (6) over $j'$ at that same $d$ is at most
$1+O(d\ln(2d)/T)=O(1)$ by the spacing $1/d$. Hence by
$2xy\le x^2+y^2$ the mean square for that $d$ is
$O(\sum_{|a|>A} b_{d,a}^2)=O(M_d^2/A)$. The sum of the root mean
squares is at most
$$
              O(A^{-1/2})\sum_d M_d=o(1).
$$

## 6. Averaging the auxiliary prime

It remains to consider $|a|\le A$. The total of (5) over these
indices is $O(\ln(2A))\sum_d M_d\le\exp((b/5+o(1))R)$. For all pairs of indices satisfying
$$
                              a/d\ne a'/d',                      \tag{7}
$$
the average of the minimum in (6) will save enough to use this total
bound twice. Terms with $w\mid dd'$ are absent and can be given
weight zero.

First suppose $d,d'>2A$. Write $2wj=cd+a$ with odd $c$ and similarly
for $j'$. Then
$$
                 \alpha=\frac{c}{2w}+\frac{a}{2wd}.
$$
If $c\ne c'\bmod 2w$, the centers are separated on the circle by at
least $1/w$ and the two perturbations are each less than $1/(4w)$.
Thus the minimum is $O(Q/T)$. In the other case we must have
$w\mid ad'-a'd$ by reduction modulo $w$. Under (7) this is a nonzero
integer of size at most $2AD$. It has $O(m/\ln Q)$ prime divisors
in $[Q,2Q]$. The probability over the allowed $w$ is $O(m/Q)$.

If $\min(d,d')\le2A$, distinct frequencies have distance at least
$1/(2AD)$ by clearing denominators. Equality of frequencies would imply
$a/d=a'/d'$ since this ratio is uniquely determined in $(-1,1]$ by
$2w\alpha-1$ modulo two. This excludes equality under (7). Thus
the total contribution of (7) to the mean square over $l,w$ is
$$
          \ll (Q/T+m/Q+AD/T)\exp((2b/5+o(1))R)=o(1),             \tag{8}
$$
using $C\ge1$ and $D/T=X^{-.2+.1/b+o(1)}$. The bounds (5) were
independent of $w$, so this count needs no independence of the actual
coefficients and the divisibility condition on $w$.

Finally group the indices with equal rational $a/d$. Use dyadic bands
$K\le |a|<2K$ up to $A$. Within a band any given rational has $O(K)$
representations since $a$ determines $d$. Cauchy–Schwarz gives
$$
 \sum_{x\in\mathbb Q}
     \left(\sum_{\substack{a/d=x\\K\le|a|<2K}} b_{d,a}\right)^2
   \ll K \sum_{d\le D}\sum_{K\le |a|<2K}\frac{M_d^2}{a^2}
   \ll \sum_{d\le D} M_d^2 .
$$
By the triangle inequality in the norm over $x$, summing the bands
costs $O(\ln^2(2A))$ in the squared bound. Hence the remaining
contribution to the mean square is at most
$$
 O(\ln^2(2A))\sum_{d\le D}M_d^2
     \ll \ln^2(2A)\,\left(\max_{d\le D}M_d\right)\sum_{d\le D}M_d
     \le \exp((b/5+o(1))R)
$$
by (4). Together with (8) and the previous negligible errors this
proves (1) on each progression modulo $g_0$. Averaging those estimates
with the relative sizes of the progressions proves the theorem.

## 7. Shorter intervals with the original auxiliary prime

Return to **any** admissible $p_*\in[m^3,2m^3]$ and take
$$
       0<\theta<\frac{1-.1/b}2,\qquad
       N_\theta=\lfloor X^\theta\rfloor,\qquad
       S_{U,\theta}(t)=\sum_{N_\theta\le r<2N_\theta}(-1)^r U_t(r).
$$
For each fixed $\theta$ and every [controlled gap](paired-gap-primes.md),
$$
   \left(\mathbb E_{t\in I}|S_{U,\theta}(t)|^2\right)^{1/2}
                  =\exp\big((\theta b/8+o(1))R\big).             \tag{9}
$$
At $X^{1-o(1)}$ starts the absolute value is at least
$\exp((\theta b/8-o(1))R)$. The upper bound in (9) holds for every
allowed gap. Under rationality both conclusions hold also for the
actual length-$L$ phases by the same affine cancellation.

### Upper bound

Use progressions $t=t_0+6H l$ of lengths $T=X^{1-.1/b+o(1)}$.
In Section 2 keep $f_s$ inside the phase and freeze just $a_s$
in the linear factor at $t+vG$. The total error including truncation
is at most
$$
     O\left(N_\theta Y(2^{-3m}+(N_\theta H+m)/X)\right)=o(1)
$$
by the strict upper bound on $\theta$. Since $f_s$ is independent of
$l,r,u$, the result is (2) with $c_s$ replaced by $c_s f_s$.
Indeed the extra constant terms in the exponent cancel between the two
values of $u$. The divisibility tests for the remaining primes now
depend on $l+r$.

Take $D=N_\theta\exp(.4R)$. Section 3 gives (3) with $l+r$ in
place of $l+wr$. The estimates of (4) and the total stopped mass
apply with $\theta b/4$ in place of $b/5$ since $\ln D=\theta b m+o(m)$.
As in Section 4 the stopped terms have root mean square at most
$$
      \exp((\theta b/4+o(1))R)\sqrt{N_\theta/D+N_\theta/T}=o(1).
$$
For the completed terms use Section 5 with multiplier one in place
of $w$. Group identical frequencies $\alpha=j/d$. Their indices
have the same rational $a/d$ by $2\alpha-1\equiv a/d\bmod 2$ and
$a/d\in(-1,1]$. Thus if $b_\alpha$ is the sum of (5) over that
group, the dyadic estimate at the end of Section 6, now up to $D$,
gives
$$
       \sum_\alpha b_\alpha^2\ll \ln^2(2D)\sum_{d\le D}M_d^2
                           \le\exp((\theta b/4+o(1))R).
$$
Distinct frequencies are separated modulo one by at least $D^{-2}$.
The minimum in (6) therefore has off-diagonal row sums
$O(D^2\ln(2D)/T)=o(1)$. Using $2xy\le x^2+y^2$ proves the mean
square upper bound without averaging the prime. We also have the
uniform bound $|S_{U,\theta}(t)|\le\exp((\theta b/4+o(1))R)$ by
Section 3 with threshold $N_\theta$, since on each completed
progression the alternating signs sum to at most one in absolute
value and each stopped term occurs at most once.

### Lower bound

Fix $0<\sigma<\theta$ and $\max(.8,2\theta)<\zeta<1-.1/b$. Use
$Z=\lfloor X^\zeta\rfloor$, $k=\lfloor\sigma b m/B\rfloor$ and
the products of [the full-length argument](paired-product-full.md#2-counting-usable-products).
Apply its bad-completion count with $N_\theta$ in the numerator
of the test instead of $N$. The same count holds since
$d=X^{\sigma+o(1)}=o(N_\theta)$ and $\ln N_\theta=O(m)$.

For the [twisted coefficient](paired-product-full.md#3-many-frequencies-at-the-same-start)
use the **original** $N=\lfloor X^{.8}\rfloor$ without changing
any of its model estimates. For each retained start $t$ write
$s=t+6H(N-N_\theta)$. The exact translation
$$
                    U_s(N_\theta+z)=U_t(N+z)
$$
gives the coefficient on the desired range. The starts $s+6Hz$,
$0\le z<Z$, are still in $I$ because $(N+Z)H=o(X)$. This uses no
Poisson estimate for shorter intervals.

Slide the sum as in [Section 4 of that argument](paired-product-full.md#4-sliding-a-full-sum)
using $N_\theta$ terms. Replacing $[r,Z+r)$ by $[0,Z)$ for
$0\le r<N_\theta$ now gives a total normalized error at most
$O(N_\theta^2/Z)$ even by the triangle inequality. This saves a
power of $X$. The geometric multiplier has modulus
$\gg d\exp(-.25k)$ by the new bad-completion test. Thus the sliding
sum has normalized coefficients of modulus $\ge\exp(-O(k))$.
[Combining the frequencies](paired-product-full.md#5-combining-the-frequencies)
works unchanged as $X^{2\sigma+o(1)}=o(Z)$, and gives
$$
      \mathbb E_{s\in I}|S_{U,\theta}(s)|^2
                      \ge\exp(k\sqrt B/4-O(k)).
$$
Letting $\sigma$ approach $\theta$ proves (9). The uniform bound
above and discarding values below half the mean square give the
assertion on the number of starts.
