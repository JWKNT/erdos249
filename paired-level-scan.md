# Actual real frequencies on the whole consecutive scan

Use a common original gap, step, row and reference, $h=3H$, the full
consecutive scan $I$, and the **real** sum
$$
 A(t)=D_L(t+2rh)-D_m(t+ih)
$$
of the [disjoint test](paired-disjoint.md#1-the-statistic),
where $D_K(u)$ means the sum of length $K$ at absolute start
$u$ and $t=3n-3+j$ in that notation.
In particular the real representative in this formula is taken
before any reduction modulo one. Write $B=\ln m$ and
$e(x)=\exp(2\pi\mathrm i x)$. Let $\Phi$ be the standard
normal distribution function. At any fixed $0<p<1$ put
$$
    k_0=\lfloor 2B+\sqrt{6B}\,\Phi^{-1}(p)\rfloor,\qquad
    M_k=\left|\mathbb E_{t\in I} e((1-2^{-k})A(t))\right| .
$$
Choose $J=J(X)\to\infty$ with $J=o(\sqrt B)$. Define
$$
 z=(1-p)^8,\qquad f=8p(1-p)^7,\qquad
                       \mu=\frac{f}{1+f-z^2}.
$$

**Theorem.** Uniformly in the arithmetic parameters,
$$
           \boxed{\quad
         \frac1J\sum_{j=0}^{J-1}M_{k_0-j}
                        \le 1-.84402\mu+o(1).\quad}             \tag{1}
$$
Every term uses **all** starts and every threshold has the
same limiting single-site hit probability $p$.
For example the right hand constant is below

* $.73997$ at $p=1/8$, the maximizer of the singleton probability,
* $.71756$ at $p=.023$.

In the second case there is an absolute fixed $J_0$ such that
at all sufficiently large scales **every** trial has some
$k\in[k_0-J_0,k_0]$ with $M_k<.718$. In fact the mean over
that fixed list is below $.718$. No start-dependent choice
of $k$ is needed. Any distribution of trials may be averaged
first, giving the same bound for one common $k$ in that average.
Section 7 shows that the estimate also holds for conditional
moduli with the sign of the twist chosen separately in each
record of prime divisibilities.

There is a distinction between a fixed quantile and a single
prescribed integer threshold. Section 6 gives a stationary
example with modulus above $.86$ at the latter, under the
flag and singleton laws alone. Thus those laws alone cannot
prove the desired $.83498887\ldots$ bound for an arbitrary
prescribed level. The theorem uses their simultaneous
realization across nearby levels of the actual lists.

**Stronger bound and comparison.** Section 8 improves (1) to
**below $.688$ at $p=1/50$**, including for a sufficiently long
but fixed list of consecutive levels at all large scales.
For either sign $1\pm2^{-k}$ at every one of the indicated
levels the corresponding omitted mean is $\rho+o(1)$,
$\rho=\exp(-1/(8\ln2))=.83498887\ldots$. Indeed
$|U_L|\ll m\exp(\sqrt B/4)$ and $2^{-k}=m^{-2\ln2+o(1)}$
with $2\ln2>1$, so the change to the omitted phase is
uniformly $o(1)$. Its ordinary mean is given by the
[omitted law over starts](paired-first-slot.md#3-the-omitted-law-survives-selection)
without any selection. Thus these are separations on the
original odd pair, with all terms retained. The gap is at
nonintegral real frequencies. The proof allows the ordinary
first harmonic to agree with the omitted prediction.

## 1. The arithmetic giving the marked transitions

Define
$$
 \begin{aligned}
 H_a(t)&=(1-E_G)(1-E_h)V(t+a),\\
 F(t)&=H_1(t+2rh)-H_1(t+ih),\\
 W(t)&=e(A(t)),\\
 T_j(t)&=e((1-2^{j-k_0})A(t)),\\
 E_b V(t)&=V(t+b).
 \end{aligned}
$$
Exact subtraction gives
$$
 A(t+1)-2A(t)=-F(t)+2^{-L}H_{L+1}(t+2rh)
                                   -2^{-m}H_{m+1}(t+ih).
$$
The affine cancellation in
[the disjoint identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives $-F(t)=\sum_{a=1}^8\epsilon_a\varphi(t+c_a)$ with
$c_a$ the eight translates in $F$ and the corresponding signs.
Indeed the step in the difference of the two references
is $(2r-i)h$, and both this step and $h$ are multiples
of the sieving primorial.

For each fixed $d>0$ we therefore have the **real** identity
up to a uniform small error,
$$
  2^{j-k_0}\big(A(t+d)-2^d A(t)\big)
       =2^j Z_d(t)+o(1),\qquad
 Z_d(t)=2^{-k_0}\sum_{v=0}^{d-1}2^{d-1-v}
                    \sum_{a=1}^8\epsilon_a\varphi(t+v+c_a).    \tag{2}
$$
Here $0\le j<J$. Even the trivial bound $V(u)\le u$
suffices since $2^{J-k_0} X2^{-L}=m^{1-2\ln2+o(1)}=o(1)$.
In using (2) we keep the factors $W(t),W(t+d)$ unaltered.

Mark a site if $v_2(\varphi(t+c_a))<k_0$. A transition has
type $0,1,*$ as it has zero, one, or at least two marks.
On any fixed number of consecutive transitions the $8$-tuples
of marks converge to independent Bernoulli variables of
probability $p$ at each site. We will use the following
conditional fact. Fix any pattern on such a finite window and
choose a segment of $d$ transitions with exactly one marked
site in the segment. Conditional on the whole pattern,
$Z_d(t)$ on this segment is asymptotically Haar modulo one.
For each fixed nonzero integer $a$ this includes
$$
        \mathbb E\left[e\left(a(2^j-2^l)Z_d\right)
                   \mid\text{pattern}\right]=o(1)
             \qquad (0\le j,l<J,\ j\ne l) .                   \tag{3}
$$

Here are details of the use of the
[dyadic bit argument](paired-dyadic-bits.md#2-one-site-supplies-the-bits).
All the finitely many offsets in the pattern are distinct
by the original separation and the auxiliary prime condition.
At each use $U=\sum_{2<\ell\le X^{1/B^{24}},\,\ell\mid n}
v_2(\ell-1)$ with $n$ the site argument, summing over primes.
These scores couple within $O(\ln B)$ to independent compound
Poisson variables of rate $B+O(1)$ with geometric marks of
law $2^{-l}$ at $l\ge1$. The same error covers
$v_2(\varphi(n))-U$ with probability $1-o(1)$. This is the
cited coupling for a fixed number of shifts. The change
between $\ln\ln X$ and $B$ is bounded. The centered and
normalized variables converge to independent standard normals,
since the first two raw mark moments are $2,6$.
Use the recorded pattern at cutoff $k_0$ instead, discarding
all scores within $4R$ of it, where
$J+\ln^2 B=o(R)$ and $R=o(\sqrt B)$. This costs $o(1)$.

In the selected segment only the marked totient can contribute
to $Z_d$. Factor its argument $n=b p_1 p_2 p_3$ using the
three largest prime factors as in
[Section 3 there](paired-dyadic-bits.md#3-three-prime-factors-and-short-boxes).
On the retained set $v_2(\varphi(b))\le k_0-3R$ at the
marked site. Enforce this as a restriction on $b$.
In (3) the effective denominator exponent is
$$
 k_0-v_2(\varphi(b))-(d-1-v)-v_2(|a|)-\min(j,l)\ge 2R
$$
for large scales, and is $\le 3B$. Use the odd-prime hit
record on all pattern labels, so the pattern restriction
inside the prime boxes is allowed. In the
[record and dyadic estimates](paired-dyadic-bits.md#4-expanding-the-record)
take the common dyadic modulus exponent $\lceil3B\rceil$
instead of the shorter adaptive exponent. This is still
$O(B)$ and its modulus is $X^{o(1)}$. The large sieve and
the three-variable bound in Sections 5–6 there are unchanged.
For a single harmonic the dyadic factor is
$O(\sqrt B\,2^{-R})$. The
[sum over the boxes](paired-dyadic-bits.md#6-the-dyadic-calculation)
costs at most a fixed power of $B$, and the replacement and
boundary errors tend to zero. Equivalently the three prime
reciprocal sums above $X^{1/B^8}$ each cost $O(\ln B)$
after summing the cofactor count. The moving numerator in
(3) only changes its odd part and the indicated valuation.
This gives (3) uniformly. Fixed harmonics of $Z_d$ alone
are covered in exactly the same way.

## 2. Two consecutive levels, with the original phase retained

Fix one pattern and one segment of Section 1. Write $t$ for
its left endpoint. Under this conditioning set
$$
  x_j=-2^{j+d-k_0}A(t),\qquad
  y_j=-2^{j-k_0}A(t+d),\qquad
  w=W(t),\quad v=W(t+d).
$$
Then
$$
 T_{j+d}(t)=w e(x_j),\qquad T_j(t+d)=v e(y_j),\qquad
 y_j-x_j=-2^j Z_d(t)+o(1).
$$
Both $x_j$ and $y_j$ double exactly as $j$ increases.
Although $w,v$ may depend on the entire arithmetic, their
values do not vary with $j$.

For any fixed nonzero integer $a$ and continuous test
$g(w,v)$, (3) and the Gram bound give
$$
 \frac1J\sum_{j<J}
       |\mathbb E[g(w,v)e(a2^j Z_d)\mid\text{pattern}]|^2=o(1).
                                                                    \tag{4}
$$
Indeed the normalized Gram operator is bounded by
$1/J+\max_{j\ne l}|\langle e(a2^jZ_d),e(a2^lZ_d)\rangle|$.
Thus the mean over $j$ of the discrepancy in any fixed
continuous test of $(w,v,y_j-x_j)$ against the product of
the law of $(w,v)$ and Haar measure tends to zero, even
with the absolute value inside the $j$ average.
Approximate by trigonometric polynomials. This also holds
uniformly on compact families of continuous tests by a
finite net. The argument only uses weak tests against
$w,v$, which need not be discrete or recorded.

At every level choose a unit rotation $a_j$ making
$\mathbb E_{t\in I}a_j T_j(t)$ nonnegative real. Set
$L_j(t)=\Re(a_j T_j(t))$. Section 4 proves the following
two-time estimate in turns. If $z$ is Haar and $x$ is
arbitrary, and $\alpha_0,\beta_0,\alpha_1,\beta_1$
are four arbitrary real rotations, then
$$
   \mathbb E\,\frac{2F_0+F_1}{3}<1.15598,\qquad
 F_i=\cos(2\pi(2^ix+\alpha_i))+
           \cos(2\pi(2^i(x+z)+\beta_i)).
                                                                    \tag{5}
$$
Use the continuous function of $z$ and the rotations
obtained by maximizing the integrand over $x$.
For our two successive levels, the rotations include
$w,v$ and $a_{j+d},a_j,a_{j+d+1},a_{j+1}$. They form
a compact family as functions of $w,v$. Hence (4) permits
integration in a fresh Haar $z$ first at mean cost $o(1)$.
Apply (5) and sum over $0\le j<J-d-1$. Up to endpoint errors
$O_d(1/J)$ this proves
$$
 \frac1J\sum_{j<J}\mathbb E[L_j(t)+L_j(t+d)\mid\text{pattern}]
                                       \le1.15598+o(1).           \tag{6}
$$
Crucially the two matched endpoints use different level
indices before summation. A pointwise substitution at a
single index would not give (6).

## 3. Matching the starts through the zero transitions

Use a fixed window of $D$ consecutive start vertices.
Consider all pairs of vertices whose intervening transitions
contain exactly one mark in total. Choose a matching by the
following rule, depending only on the flags.

Contract strings of zero transitions into successive groups
of vertices. At a type $1$ transition match as many unused
vertices in the group on its left to vertices in the group
on its right as possible. At type $*$ do nothing. Fix an
arbitrary deterministic order for these choices. Each pair
meets precisely the hypothesis of (6). Apply (6) on each
finite pattern, giving each unmatched vertex the bound one.
Average the window base over the scan, changing end terms
by $O(D/|I|)$. The type law converges to the independent
model, so it remains to calculate the matching density in
that model.

Group sizes $L$ are independent geometric variables on
$1,2,\ldots$ with success parameter $1-z$. The separating
transition is of type $1$ independently with probability
$c=f/(1-z)$. After matching to its left, the number of
vertices of a group still available to its right has the law
of $L$ with probability $u$ and zero otherwise. This description
holds by memorylessness, starting at the left edge with $u=1$.
If the preceding number was $a$, then conditional on a type $1$
transition the next group has a positive remainder with probability
$z^a$. Thus the recursion for $u$ is
$$
      u'=1-c+c(1-u+u\mathbb E z^L)=1-\frac{c}{1+z}u.
$$
It converges to $u_*=(1-z^2)/(1-z^2+f)$. The mean number of
matches added by each group tends to $(1-u_*)\mathbb E L$,
since each unused remainder was formed by subtracting that
many matches from the group size. The limiting mean per
vertex is $1-u_*=\mu$. To see this directly for a window
of $D$ vertices, take $\lfloor D/\mathbb E L\rfloor$ whole
groups in the infinite process. The mean absolute error in
total length is $O_p(\sqrt D)$ by finite variance. Adding
or deleting final vertices changes the greedy matching
count by at most the number of vertices changed.

There are finitely many patterns at fixed $D$, each with
positive limiting probability when specified by its binary
marks. First pass to large scales with $D$ fixed, then let
$D$ tend to infinity. A matched pair saves $.84402$ over
the bound two. This proves (1). For the fixed-list conclusion
one can instead choose $D$ sufficiently large, then choose
the continuous-test approximation and $J_0$ sufficiently
large to absorb the $1/J$ and endpoint errors, and take
$X$ large last. Alternatively a failure for every fixed
list gives a diagonal sequence of failures with
$J\to\infty$ arbitrarily slowly, contradicting (1).

## 4. A small integer certificate for the two-level bound

Here is a direct verification of (5), allowing independent
rotations. Write angles in radians in this
section. Absorb the first two rotations into $x,z$, preserving
the Haar law of $z$. Put $w=x+z/2$. The desired bound follows
from a bound for
$$
 \max_{a,b}\int_0^{2\pi}\max_w
      \frac{4\cos(z/2)\cos w+2\cos(z+b)\cos(2w+a)}3
                                                     \frac{dz}{2\pi}.
$$
At each $z$ the two choices $w,w+\pi$ give identical second
terms, so we can use the absolute value of the first product
on a half-grid in $w$.

Take $W=256$ points per full turn in $w$, $Z=128$ in $z$,
and $K=128$ in each of $a,b$. The upper error is at most
$$
      \pi^2\left(\frac2{W^2}+\frac2{3K^2}+\frac1{2Z^2}\right)
$$
before integer rounding. Indeed the absolute second derivatives
of the original smooth expression in $w,a,b,z$ respectively are
bounded by $4,2/3,2/3,1$. Use unbiased adjacent rounding on
the circle of each maximizing angle, keeping all the other
choices fixed when comparing to the grid maximum. For $z$
use the same interpolation at the maximizing $w$, then
integrate. The maximized expression is periodic across the
endpoints of $z$ by replacing $w$ by $w+\pi$. Each rounding
variance is at most $\pi^2$ divided by the square of its mesh
size in points.

The cosine table scaled by $Q=10^6$ has error below $2/Q$
including truncation by the Taylor estimate through degree
21 and $3.1415926535<\pi<3.1415926536$. Products and the
displayed coefficients cost below $9/Q$. The largest absolute
sum is at most $6ZQ^2<2^{63}$. The check gives the integer
$443501745927540$ and the upper bound $1.15597871596$.

Run `python3 -B experiments/paired_level_scan.py` with NumPy
installed to [check the grid and all constants](experiments/paired_level_scan.py).

For a shorter proof one can omit this certificate, using
$4/\pi$ in place of $1.15598$ by maximizing the one-time
expression directly at fixed $z$. This already gives below
$.757$ at $p=.023$.

## 5. A fixed denominator with varying odd numerators

At $k=k_0$ define $A_a=|\mathbb E_{t\in I} e((1-a2^{-k})A(t))|$.
For any sequence $M\to\infty$ and arbitrary initial integer $b$,
$$
        \frac1M\sum_{j<M} A_{b+2j}^2\le (1-\mu)^2+o(1).        \tag{7}
$$
This uses one fixed quantile denominator. In particular on
any growing interval of odd numerators the mean modulus is
below $.666$ at $p=.023$ for sufficiently large scales.

Take any subsequential weak limit $\lambda$ of the law of
$2^{1-k}A(t)$ modulo one. Its **total atomic mass** is at most
$1-\mu$. Indeed fix a window of $D$ vertices and pass to a
further limit of all its phases and flags. Every vertex has
marginal $\lambda$ by translation. On any matched pair of
Section 3, the second phase minus $2^d$ times the first is
Haar conditional on the pattern by (2) and (3). Hence the
two phases cannot both belong to the countable set of atoms
of $\lambda$ except with probability zero. This costs at
least one nonatomic occurrence per matched pair. Take
expectations and let $D\to\infty$ to prove the claim.
The use of the limiting law avoids any inference about exact
finite-scale point masses.

Expand the left side of (7) with two independent starts.
Drop the bounded phase involving $b$ in absolute value.
The normalized geometric sum is at most one everywhere and
is $O(1/(M\epsilon))$ outside distance $\epsilon$ from the
diagonal in the two phases above. Take the limit superior
first, using the closed $\epsilon$-neighborhood of the diagonal,
then let $\epsilon\downarrow0$. The resulting upper bound is
the sum of squared atom masses of $\lambda$, at most
$(1-\mu)^2$. This proves (7) uniformly in $b$.

## 6. A limitation at a single prescribed level

There is a stationary model with independent activity flags
and Haar singleton jumps, even conditional on the entire
flag pattern, in which the mean at a single prescribed
threshold exceeds $.86$ for **every** $p$. It respects zero
jumps in the absence of hits. The model does not use the
arithmetic fact that the sites are totients.

Use independent Bernoulli flags of probability $p$ at each
of eight sites per transition on the two-sided integer line.
Let $H_t$ indicate an odd number of active sites, and let
$q=\Pr(H_t=1)=(1-(1-2p)^8)/2\le1/2$.
Let $U$ be uniform on $[-1/2,1/2]$ independent of these flags.
Use a stationary fair sign $s_t$ obeying
$s_{t+1}=(-1)^{H_t}s_t$, obtained by taking $s_0$ independent
and fair. Define $b_t\in[0,1/2]$ by the backward contractions
$$
 b_t=\begin{cases}
      b_{t+1}/2&H_t=0,\\
      (1-b_{t+1})/2&H_t=1.
     \end{cases}
$$
There is a unique bounded solution as a function of the future
flags, by uniform contraction. Put $x_t=s_t b_t U$. Then
$$
                   x_{t+1}-2x_t=-H_t s_t U.
$$
Every active singleton jump is conditionally Haar.
One can even split each jump over its active sites, assigning
opposite signs of the common $U$ in pairs and retaining one
signed copy for an odd count, absorbing the prescribed signs
of the sites. Each active marginal is then conditionally Haar.
This supplies the window laws used in (2)–(3) at the single
prescribed threshold.

Since $b_{t+1}$ is independent of $H_t$,
$$
 \mathbb E b_t=\frac q{1+2q},\qquad
 \mathbb E b_t^2=\frac{q}{3(1+2q)}\le\frac1{12}.
$$
Thus
$$
  \Re\mathbb E e(x_t)\ge
       1-2\pi^2\mathbb E b_t^2\mathbb E U^2
           \ge 1-\frac{\pi^2}{72}>.86 .
$$
In particular a proof for a single preassigned integer $k$
needs further information on the joint jumps, or a genuinely
different arithmetic input.

## 7. Conditional means and choice of sign

Let $W(t)$ be **any** unit complex function independent of the
level index $j$, including the original $e(A(t))$. Use the
following records $\mathcal R_j$ on $I$, with the choices
of offsets, modulus and partition allowed to vary with $j$.
Write $T=m^{1/2-\epsilon}$ for fixed $0<\epsilon<1/2$
and $Z=X^{1/B^{24}}$.

* Take the cell of a partition into at most $e^{3T}$ consecutive
  intervals and the residue modulo any integer $D\le Z$.
* On $O(B)$ fixed translates of $t$ record all odd prime hits
  through $Z$. On $O(T)$ additional fixed translates record
  all prime hits through $e^{4T}$.

Then the bound (1) holds with $M_{k_0-j}$ replaced by
$$
 \mathbb E_t\max_{\sigma=\pm1}
    \left|\mathbb E\left[
      W(t)e(\sigma 2^{j-k_0}A(t))\mid\mathcal R_j
    \right]\right|.                                             \tag{8}
$$
For instance one may include the divisibilities used to estimate
the omitted tails. The result also holds with $A(t)$ inside
the twist replaced by its nearest integer, by a uniform $o(1)$
change.

To prove this, first insert a bounded record weight in (3).
It can use the union of any fixed number of the displayed
records at translated vertices, in addition to the pattern
record. The proof of (3) still applies. Indeed the joined
partition has $O(e^{3T})$ intervals, the combined modulus
is at most $Z^{O(1)}$, and the two counts of tested residues
per prime are still $O(B)$ above $e^{4T}$ and $O(T)$ below.
The expansion through $\lceil B^4\rceil$ and
$\lceil TB^3\rceil$ selected primes in the respective ranges
in [Section 4 of the bit proof](paired-dyadic-bits.md#4-expanding-the-record)
still uses odd conductors at most
$$
 Z^{\lceil B^4\rceil+O(1)}
 e^{4T(\lceil TB^3\rceil+1)}\le X^{1/B^{18}} .
$$
Take the common dyadic exponent to be the maximum of
$\lceil3B\rceil$ and the valuation of the combined modulus.
Even this enlarged dyadic modulus is $X^{O(1/B^{24})}$,
a subpower of every box prime. The dyadic factor depends
only on the effective denominator, which is unchanged.

Consequently (4) allows an extra unit multiplier $g_j$
measurable on the joined record of the four vertices and
levels in (5). Use the vectors $g_j e(a2^j Z_d)$ in the
Gram argument. Their correlations now have weight
$g_j\overline{g_l}$, which uses at most eight records.
Thus for any fixed continuous function of $w,v$, finitely
many such record rotations and the difference $y_j-x_j$,
one may still integrate the difference against Haar measure
at mean cost $o(1)$. Indeed in each trigonometric monomial
the factors in the record rotations form just one such
$g_j$. The other factors involving $w,v$ are fixed in $j$.

Finally (8) is realized by choosing a sign and a unit rotation
in each record. At any endpoint, if that sign reverses the
sign used in Section 2, conjugate the entire rotated phase
there. Its real part stays unchanged. The resulting rotation
includes $W$ or $\overline W$ according to a recorded binary
choice, so the continuous test argument just given applies
on the finite union of sign choices. The two-time bound (5)
is uniform in all rotations. Equations (6) and (1) follow
with these conditional choices by the same matching.

## 8. Unequal costs for the two endpoints

For a fixed flag pattern and any pair of vertices joined through exactly
one mark, let $a,b$ be subsequential limiting mean losses $1-L_j$
at the two endpoints, over the conditional starts and all levels. Pass to a common subsequence for the finitely many vertices and patterns in the window.
Take $L_j$ with the rotations realizing the desired objective,
including Section 7 if used. Then with $\delta=.15598$,
$$
      a+b\ge1-\delta,\qquad 2a+b\ge1,\qquad a+2b\ge1 .          \tag{9}
$$
The first is (6). To see the second, align the two
levels as in Section 2, writing the complex terms as
$c_j U_j$ and $d_j U_j Z_j$ with $U_{j+1}=U_j^2$ and
$Z_j=e(-2^j Z_d(t))+o(1)$. The unit rotations include the original
phases. For $\ell_j=1-\Re(c_j U_j)$ the identity
$$
         U_j=(c_j/2)U_{j+1}+\overline{c_j}/2+\ell_j U_j
$$
is exact. Iterate $H$ times and multiply by $d_jZ_j$.
The constant terms disappear on averaging by the Gram estimate
with at most $O(H)$ joined records, since $H$ is fixed. The
remaining terms have absolute total bounded by
$2^{-H}+\sum_{h<H}2^{-h}\ell_{j+h}$. Endpoint shifts cost
$O((H+d)/J)$. Thus $1-b\le 2a$ on letting $H\to\infty$.
Interchanging endpoints conjugates the ratio and proves the third
bound. Thus when one endpoint carries at least twice the weight
of the other the resulting lower bound on weighted loss is sharp
for the two-trajectory model. Take the heavier trajectory constant
and the other Haar.

### All-start loss

Contract the zero runs as in Section 3, with group sizes $L_i$.
Assign each group the minimum loss $a_i$ of its vertices. Every
pair across a singleton boundary obeys (9), so these minima do too.
Use a path on groups with only the singleton edges present.
Let $\tau_{s,t}$ be the minimum weight of a vertex cover with
weights $sL_i$ on even groups and $tL_i$ on odd groups. Then
$$
 \sum_i L_i a_i\ \ge\
     \delta(\tau_{1,2}+\tau_{2,1})+(1-3\delta)\tau_{1,1}.
$$
Indeed clip losses to one, preserving (9) and only decreasing the left side. For $x\in[0,1]$
select even groups with $a_i\ge x$ and odd groups with
$a_i\ge g(x)=\max(1-2x,1-\delta-x,(1-x)/2)$. This covers
every edge. Integrate its cost with weights $L_i$ on evens and
$|g'(x)|L_i$ on odds. The slopes are $-2,-1,-1/2$ on intervals
of lengths $\delta,1-3\delta,2\delta$. The integrated cost is exactly the sum of the clipped losses with weights $L_i$, by the substitution $y=g(x)$ on the odd groups.

For the integral over $x$, the initial interval has weights
$(1,2)$, the middle one has $(1,1)$ and the last interval has
$(1,1/2)$, half of $(2,1)$. Taking the minimum cover cost
separately on each gives the displayed inequality.

For integer capacities the minimum cover weight is the number
of matches obtained by greedily pairing unused capacity across
each present edge. Indeed replace groups by twins and edges by
complete bipartite graphs and use the bipartite matching theorem.
Greedy is optimal by moving matches from the next edge to the
first available one, proceeding from left to right.

The limiting $\tau_{1,1}$ per vertex is $\mu$. For either alternating
choice write
$$
 c=f/(1-z),\quad D=1+z+z^2,\quad G=z^2/D,\quad
 u=\frac{1-c(1-G)}{1-2c^2z/D^2},\qquad
 \nu=\frac{1-u+cu(1-G)}2 .
$$
The limiting cost per vertex is $\nu$. In fact at a single-capacity
group the residual is geometric $L$ with probability $u$ and zero
otherwise, by memorylessness. At the following double-capacity
group it is $2L'$ or $(2L'-L)_+$ with probabilities $1-cu,cu$,
where $L,L'$ are independent. Their generating functions at $z$
are respectively $G$ and $G+2z/D^2$ by geometric summation. Indeed at $L'=s$, averaging
$z^{(2s-L)_+}$ gives $[1+(2s-1)(1-z)]z^{2s-1}$.
Averaging this over $s$ gives $G+2z/D^2$.
Hence the next positive-residual probability at a single-capacity
group is $1-c+c(G+2cu z/D^2)$, a contraction with the displayed
fixed point. Matches arriving at these two kinds of groups have
limiting means $(1-u)\mathbb E L$ and $cu(1-G)\mathbb E L$.
Truncation to a fixed number of vertices costs $O_p(\sqrt{\text{length}})$
in expectation as in Section 3, since a vertex carries at most
two units.

Consequently the right hand side of (1) can be replaced
by
$$
        1-(1-3\delta)\mu-2\delta\nu+o(1).
$$
The constant is $.68795051\ldots$ at $p=1/50$,
$.68796738\ldots$ at $p=.023$ and $.71580448\ldots$ at $p=1/8$.
The same fixed-list consequence follows by diagonalization.
This is a bound for the perturbed frequencies only.
