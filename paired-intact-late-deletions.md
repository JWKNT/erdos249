# The intact signed comparison together with every choice of late deletions

There are common starts where both original signed gains are
nonnegative and **all nonempty changes** in a family of late
proper-divisor deletions give a fixed positive gain. The family
allows an independent choice at every late address. For example
one may delete any subset of the largest literal terms there,
or any subset of the entire inputs.

This is a comparison at frequency one in the original odd
pairing. The empty choice is the intact test. Its gains may
still be zero. Under exact agreement the strict margins at
all nonempty choices are explained by the removed terms alone.

## 1. Statement

Use [Many](paired-intact-many.md) and
[Model](paired-intact-model.md), with their original scan,
gap $G$ and legal step primes $p$. Write
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,\quad
 \Pi=\prod_{q\le P}q,\quad h_0=2\Pi,\quad M=m^3,\quad h=ph_0,\\
 N=\lfloor X^{.8}\rfloor,\quad T=NMh_0,\qquad
 L=\left\lfloor\log_2\frac{X}{m e^{\sqrt B/4}}\right\rfloor,\qquad
 e(x)=\exp(2\pi\mathrm i x).
 \end{gathered}
$$
Products and sums indexed by $q$ below use primes.
With $\Delta_a f(x)=f(x+a)-f(x)$ set
$$
 \begin{aligned}
 V(n)&=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),&
 Z_K(t)&=\sum_{j=1}^K2^{-j}\Delta_G V(t+j),&
 D_K(t)&=\Delta_h Z_K(t),\\
 A_i&=D_L(t+2rh)-D_m(t+ih),&
 U_i&=A_i-D_\infty(t+2rh)+D_\infty(t+ih),
                      && i=0,1 ,
 \end{aligned}
$$
with $r$ uniform on $N\le r<2N$. Thus $U_i$ is the true
omission for the intact comparison.

Fix $1<c_-<c_+<2$ and any positive integer $D$. An address
is a triple $(u,v,j)$ with $u,v\in\{0,1\}$ and
$$
          c_-\le c_j=\frac{\ln(X2^{-j})}{B}\le c_+ .
$$
These $O(B)$ late slots are inside the depth $L$.
A prescription $S$ independently assigns an action
$0,1,\ldots,D,\infty$ at each address. At the remote input
$n=t+2rh+uh+vG+j$ remove the indicated terms of $V(n)$.

* Action $0$ keeps all terms.
* Action $d\in[1,D]$ removes the $d$ largest actual
  $\varphi(a)$ among the summands, taking all if fewer exist.
* Action $\infty$ removes the entire input.

Use the signed weight $(-1)^{u+v}2^{-j}$ for the removed
terms, writing $R_S$ for their total weighted turn. In a
separate version one can use the $d$ largest terms with
prime complement $n/a\le X2^{-j}$ in the middle action,
again taking all such terms when there are fewer than $d$.
These are deterministic rules at each address. The
prescription names actions and does not depend on the row.

Write
$$
  C_{i,S}^p(t)=\Re\mathbb E_r e(A_i-R_S),\qquad
  g_{i,S}^p(t)=\Re\mathbb E_r e(U_i)-C_{i,S}^p(t).
$$
Use $S=0$ for the intact trial. No reference or omission
is changed. Put
$$
   \rho=e^{-1/(8\ln2)},\quad \beta=\sqrt\rho,\quad
   v_-=1-1/c_-,\qquad \delta=.008\,v_- .
$$

**Theorem.** For any interval $I$ of $\omega(T)$ consecutive
starts in the scan, all but $o(1)$ in proportion of the
legal primes have a start $t\in I$ such that
$$
      \boxed{\displaystyle
            g_{i,0}^p(t)\ge0,\qquad
            \min_{S\ne0}g_{i,S}^p(t)\ge\delta,\qquad i=0,1 .}   \tag{1}
$$
The intact inequalities can be made strict if the series is
irrational. On intervals $|I|\ge\varepsilon mT$ the intact
bounds of [Signed Mean (1)](paired-intact-signed-mean.md#1-statement)
can be required at the same start, with that theorem's
exceptional-prime convention and constants allowed to depend
also on $c_-,c_+,D$.

We prove a stronger conditional assertion. Suppose a fixed
positive proportion $\mathcal P$ of the legal primes satisfies,
at every start in $I$,
$$
       \max_i C_{i,0}^p(t)\ge\rho-o(1)
           \quad\text{or}\quad
       \max_{i,S\ne0} C_{i,S}^p(t)\ge\rho-\delta-o(1) .          \tag{2}
$$
Then on every fixed strict concentric fraction of $I$, at
**every** legal prime, we have
$$
       \sup_{i,S\ne0}|C_{i,S}^p(t)|
                              \le \rho(1-v_-)+o(1).            \tag{3}
$$
In fact, writing $u_S=\prod_{(u,v,j):\,S(u,v,j)\ne0}1/c_j$,
we obtain the uniform profile
$$
 \begin{aligned}
 \mathbb E_r e(A_i-R_S)&=u_S\mathbb E_r e(A_i)+o(1),\\
 g_{i,S}^p(t)&=(1-u_S)\rho+u_S g_{i,0}^p(t)+o(1).
 \end{aligned}                                                 \tag{3a}
$$
Thus on that interior the first alternative of (2) holds at
each $p\in\mathcal P$. Conversely, a deviation bounded away
from zero in (3a) even at one interior start, step and prescription
along a sequence would force both intact and modified gains
bounded below by positive constants at common starts for all
but any prescribed fixed positive proportion of the legal
primes along that sequence. The intact constant can depend
on that proportion.
All errors are uniform.

## 2. Late prime observations

At a local vertex of [Many §1](paired-intact-many.md#1-the-vertices-on-the-common-progression)
use the labels $(v,j)$ for $n=t+xh_0+vG+j$.
The two vertices $x,x+p$ of an edge give the full addresses
of §1. Use vertex units
$$
          z_x=e(Z_\infty(t+xh_0)),\quad
          a_x=e(Z_L(t+xh_0)),\quad w_x=a_x\overline{z_x}.
$$
The remote phase on an edge before any deletion is
$\overline{a_x}a_{x+p}$. The local removal multiplier is
the exponential of minus the removed turn with local sign
$-1$ at $v=0$ and $+1$ at $v=1$. Conjugate it at the left
endpoint just as for $a_x$.

We use the following law on a block of $L_0=\lfloor X^{.2}\rfloor$
vertices of either parity, and on the common remote intervals
in Many §2. Allow finitely many translates with offsets $O(M)$
satisfying Many (3), i.e. distinct offsets $d$ with
$|G+(d-d')h_0|>3m$ for every pair. The following data have
a product limit across vertices.

1. The omission $w$ has law $\beta\delta_1+(1-\beta)\operatorname{Haar}$.
2. At any fixed finite number of different labels, record
   each hit $q\mid n$, $P<q\le Y_j=X2^{-j}$, by the cost
   $\ln q/B-c_j$ and the exponential of its unsigned turn
   $2^{-j}\varphi(n/q)$. The limiting point process has
   Poisson intensity $dx/(c_j+x)$ on $[1-c_j,0]$ and
   independent Haar angles. The processes at different labels
   are independent of one another and of the omission. Here
   and below pass to limits of the exponents $c_j$ as needed.
3. Each local action in the limit removes the first $d$
   marks in increasing cost, or all for action $\infty$.
   The exponentials are multiplied using the corresponding
   local signs. A label has no marks with probability $1/c_j$.

This law also applies on the original row progression to the
two remote vertices with both endpoints kept, including
independence of the remote omission. We detail the estimates
because we also require uniformity for a growing family.

### Prime records and their independence

Observe divisibility by $P<q\le m^4$ at every late label and
at the two gap sides of slots $L+1,\ldots,L+\lceil10B\rceil$
at every vertex in use. There are $O(B)$ labels. Primes
dividing the progression step have fixed reports, the only
one above $P$ on the original row progression being $p$.
On any progression of at least $X^{.01}$ terms the other
reports are within $o(1)$ in total variation of independent
uniform residues at the primes. Classes at a common prime
are merged where coincident.

Indeed the independent sum of hit probabilities is $O(B)$.
In a bounded test write each prime insertion operator as
its miss operator plus the difference from a miss. Stop
the expansion after $\lceil B^2\rceil$ differences on each
branch, leaving the other primes unexpanded. At order $a$
a term is bounded by $2^a$ and requires all $a$ primes to
hit. At the stopping order this costs at most
$2(O(B))^a/a!$ in either law by the CRT, since each product
of that many primes is $X^{o(1)}$. Earlier terms use a total
absolute coefficient count at most
$(1+O(B)m^4)^{a+1}=X^{o(1)}$ in progression indicators.
Rounding frequencies proves the assertion.

At any fixed number of selected labels we can further free
their prime hits to independent Bernoulli variables of means
$1/q$, independent of the **entire** remaining report, at
cost $o(1)$. Remove first the primes below $mB^4$ and those
dividing nonzero differences between any labels. The latter
above $mB^4$ have reciprocal sum $O(B^{-3})$ since the total
log size of the differences is $O(B^2m)$. Mertens bounds
the remaining cost per selected label by $O(\ln B/B)$.
At all other primes these selected classes are distinct
from one another and from all remaining reports. Replacing
the mutually exclusive hits by independent Bernoulli hits
at the selected labels costs $O(B\sum_{q>P}q^{-2})=o(1)$.
For this argument the selected labels only need to be
distinct from all other inputs. The remaining report can
contain coincidences.

### Accuracy on the actual summands

Put $F_y(n)=\prod_{q\le y,q\mid n}(1-1/q)$ and let $V_y$
use the cutoff $y$ on the complementary divisor in $V$.
The record through $m^4$ suffices up to a deterministic
$o(1)$ in all removal multipliers **summed over the whole
late range**, and in the omission. For whole inputs use
$$
   V_y(n)=n F_y(n)-\varphi(n)-\mathbf1_{\text{no prime }
                                     q\le y\text{ divides }n}
$$
from [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation)
and replace $V_P$ by $V_P-V_{m^4}$. Since
$V_{m^4}(n)\ll X m/m^4$, the error is $O(m^{c_+-3})$ per
late label. The omission error is
$O((Xm/m^4)2^{-L}+X2^{-L-\lceil10B\rceil})=o(1)$.
Freeze linear factors at the block base, at additional cost
$O((B m^{c_+}+X2^{-L})T/X)=o(1)$ since $T/X=X^{-.055\ldots+o(1)}$.

For the top $d$ rule take the first $d$ prime hits through
$m^2$, or through $Y_j$ in the visible-only rule. Indeed the
order for prime complements follows from
$$
         \varphi(n/q)=\varphi(n)/(q-\mathbf1_{q^2\nmid n}).
$$
Larger primes and all composite complements have absolute
turn $O(m^{c_+-2})$ since composite complements exceed $P^2$.
At most $d$ selected terms can change. Replace the unsigned
turn at each chosen prime by $2^{-j}n F_{m^4}(n)/q$, at
cost $O(m^{c_+-2})$ by the denominator formula. Freeze the
linear factor as above. Even after summation over all labels
these errors are $o(1)$. In all these record approximations
any fixed number of primes in $[M,2M]$ may also be omitted at
cost $O(Bm^{c_+-3}+X2^{-L}/M)=o(1)$.

To obtain the individual mark laws one can ignore all prime
complements above $Y_j$ at expected absolute cost
$$
       \ll Y_j\bigg(\sum_{q>Y_j}q^{-2}
                   +1/M+B/X^{.01}\bigg)=o(1)
$$
by counting multiples. Here a fixed prime of the original
step contributes the $1/M$ term. For composite complements
through $4X$ coprime to the step the cost is
$$
      \ll Y_j\sum_{P^2<g\le4X}
                      \frac1g\bigg(\frac1g+\frac1{X^{.01}}\bigg)
                     =o(1).
$$
Those divisible by the step prime cost
$O(Y_j\ln X/M)=o(1)$. Thus whole inputs and top $d$ terms
have the limiting interpretation in item 3. This last
approximation is for fixed numbers of individual labels.

At a visible prime replace the unsigned turn further by
$a/q$, where $a=2^{-j}(t+vG+j)F_P(n)$ uses the block base
and is fixed. By Mertens $Y_j/B\ll a\ll Y_j$. The error is
bounded uniformly at all hits by
$$
       O\left(m^{c_+-2}+Y_j T/X+
                (Y_j/P)\sum_{q>P,\ q\mid n}1/q\right).
$$
The reciprocal sum has expectation
$O(1/(P\ln P)+1/M+B/X^{.01})$. Thus the error is $o(1)$
in mean. The number of visible hits has bounded expectation,
so first taking bounded counts and then sending the count
bound to infinity justifies replacement in every continuous
test of a fixed number of labels.

### The reciprocal prime sum

For a fixed nonzero integer $\ell$ and any subinterval of
$(P,Y_j]$ the sum of $e(\ell a/q)/q$ there is $o(1)$ uniformly.
Primes above $Y_j B^{-110}$ cost $O(\ln B/B)$ by Mertens.
On lower dyadic intervals $(V,2V]$ put $T_0=|\ell a|/V$. Then
$B^{100}\le T_0\le V^{1-\eta}$ for $\eta=(2-c_+)/2$.
On every subinterval we have
$$
             \sum_q e(\ell a/q)\ll V B^{-6}.                      \tag{4}
$$
This suffices by partial summation over $O(B)$ intervals.

Here is a proof of (4) to specify the full frequency range. Work
first with the von Mangoldt weight $\Lambda$ on the integers.
Set $U=V^{.1}$ and split $\mu=\mu_1+\mu_2$ and
$\Lambda=\Lambda_1+\Lambda_2$ at $U$, subscript one denoting
the part $\le U$. The exact identity
$$
       \Lambda=\mu_1*\log-\mu_1*\Lambda_1*\mathbf1
                   +\Lambda_1+\mu_2*\mathbf1*\Lambda_2
$$
follows from $\mu*\mathbf1$ being the convolution identity and
$\log=\mathbf1*\Lambda$. In the first two terms fix the small
factor $d\le U^2$ and sum over the remaining integer $l\asymp V/d$.
The second derivative estimate for $\ell a/(dl)$ gives
$$
            O(\sqrt{T_0}+(V/d)/\sqrt{T_0})
$$
on any subinterval since the absolute second derivative is
$\asymp T_0/(V/d)^2$. A logarithm costs $O(B)$ by partial
summation. The coefficient in the second convolution is bounded
by $\sum_{b\mid d}\Lambda(b)=\ln d$. Together this gives
$O(B^2(U^2\sqrt{T_0}+V/\sqrt{T_0}))$. The third term vanishes.

In the last convolution split the two factors
$\mu_2*\mathbf1$ and $\Lambda_2$ dyadically, using $D$ for the
smaller scale and $E$ for the larger. Then $DE\asymp V$,
$D\gg V^{.1}$ and $E\gg V^{1/2}$. The coefficient sequences
$a_d,b_l$ have squared sums $O(DB^3)$ and $O(EB^3)$ on these
intervals by the divisor bound
$\sum_{n\le x}\tau(n)^2\ll x(1+\ln x)^3$, immediate from
$\tau(n)^2\le\tau_4(n)$. Use Cauchy in the longer variable
and expand the square over $d,d'$. On the diagonal the inner
long sum costs $O(E)$. For $h=|d-d'|>0$ the phase is
$\ell a(1/d-1/d')/l$ and the second derivative estimate costs
$$
           O\left(\sqrt{T_0 h/D}
                          +E\sqrt{D/(T_0 h)}\right)
$$
on the common interval cut out by the two product restrictions.
For each $h$ sum $|a_d a_{d'}|$ at cost $O(DB^3)$. Thus the
absolute sum on this box is bounded by
$$
         O\left(V B^3
             \left(D^{-1/2}+T_0^{1/4}/\sqrt E+T_0^{-1/4}\right)
               \right).
$$
There are $O(B^2)$ boxes and $T_0^{1/4}/\sqrt E\ll V^{-\eta/4}$,
so these estimates give the required saving even with the
logarithmic factors. Remove the proper prime powers at cost
$O(\sqrt V B^2)$ and use partial summation to remove $\ln q$.
This proves (4).

### The limiting laws and large groups

The intensity measure in the independent hit model is
$$
        \sum_{P<q\le Y_j}\frac1q\delta_{(\ln q/B-c_j,e(a/q))}.
$$
It tends to the asserted product of the cost intensity and
Haar measure by Mertens and (4) at every fixed frequency.
For a continuous nonnegative test $f$ the logarithm of the
Laplace transform of the process differs from the integral
of $\exp(-f)-1$ against this measure by
$O(\sum_{q>P}q^{-2})=o(1)$ in the Bernoulli model. This proves
the marked Poisson limit. Distinct costs have no ties in the
limiting law. The joint omission law of Many §1 and the
independence of the remaining reports give all the assertions
of items 1–3.

Write $X_1,\ldots,X_D,X_\infty$ for the vector of removal
multipliers at one label. Every fixed nonconstant joint
character of this vector has mean of modulus at most
$1-\epsilon_D+o(1)$, where
$$
         \epsilon_D=\Pr\{\operatorname{Poisson}(\ln c_-)
                                                    \ge D+1\}>0.
$$
Indeed, conditional on costs with at least $D+1$ hits,
these are independent Haar units. The first $D$ are
successive cumulative products of independent Haar units,
and the last has an additional independent factor. In
particular the bound applies to the ratio of any two
different actions, including action zero.

We will use the following consequence. For any fixed number
$J$ of labels with such nonconstant characters, the modulus
of the mean of their product against an arbitrary test of
modulus at most one of all **remaining** reports is bounded
by $(1-\epsilon_D)^J+o(1)$, provided the selected inputs are
distinct from all the rest. This follows from the freeing
argument above. For a group of labels with size tending to
infinity, the coordinatewise product of its vectors tends to
a vector of independent Haar units, independent of the data
at all other groups and of the omission. Indeed in a joint
character with a nonzero frequency vector at this group,
extract $J$ labels and use deterministic record approximation
on the rest. Then send $J$ to infinity. The no-hit flag for
the whole group tends to zero in probability by testing
$J$ labels. Any fixed prefix of the group may also be kept
as individual data by extracting beyond that prefix.
All these conclusions are uniform by subsequences. This
proves in particular that
$$
              \mathbb E_r e(U_i-R_S)
                              =\rho u_S+o(1)                   \tag{5}
$$
uniformly in $S$. For bounded sets of active labels use
independence from the omission and the product no-hit
probability. For a growing set use the character bound after
grouping by action and $u_S\to0$.

## 3. Uniform moving means and choice of prescriptions

We refer to numbered equations in Many by a prefix M.
Use bins of width $M/B^4$ and retain prime sets of size
$n=M^{1-o(1)}$ in a bin, as in the reduction of Many §4.
Fix the block base $t$ and one parity $e$ for the indices
$0\le j<L_0$. For a prescription $S$ let $F_S(x),G_S(x+p)$
be the respective left and right endpoint multipliers and
put $D_{p,S}(x)=F_S(x)G_S(x+p)$. The moving and block means are
$$
 \begin{aligned}
 M_p^S(j)&=\mathbb E_r
       D_{p,S}(j+2rp)\overline{a_{j+2rp}}a_{j+(2r+1)p},\\
 b_{p,e}^S&=\mathbb E_{j\equiv e}M_p^S(j).
 \end{aligned}
$$
We claim
$$
        \mathbb E_{p,j\equiv e}\max_S
                        |M_p^S(j)-b_{p,e}^S|=o(1).             \tag{6}
$$
We also need a bound on how many distinct prescriptions can
be chosen to supply large projections as $p$ varies.

### Uniformity in every prescription

As in Many §2, $M^S_p(j)$ is uniformly within $O(L_0/N)$
of a $2p$-periodic sequence on the starting block, uniformly
in $S$. For each prime and each residue $a$ on the fixed
parity modulo $2p$, choose a prescription $S_{p,a}$ and a unit
$c_{p,a}$ so that
$$
       \Re c_{p,a}(M_p^{S_{p,a}}(j)-b_{p,e}^{S_{p,a}})
$$
attains the maximum of $|M_p^S(j)-b_{p,e}^S|$ up to
$O(L_0/N)$ throughout that residue on the block. On the
common remote interval $J=[2NP_0,4NP_0)$ of (M6), with
$P_0$ the bin's left endpoint, define
$$
 \begin{aligned}
       C_p(a,x)&=c_{p,a}D_{p,S_{p,a}}(x),\\
       K_p(x)&=C_p(x\bmod 2p,x)-\mathbb E_a C_p(a,x),
 \end{aligned}
$$
where the latter expectation is uniform over the $p$
residues of the fixed parity. The left side of (6), now
with a maximum over all prescriptions, equals
$$
          \Re\mathbb E_{p,x\in J}
                          K_p(x)\overline{a_x}a_{x+p}+o(1),    \tag{7}
$$
using fixed parity on $J$. Indeed for the term with $M_p$
use the multiplicities of (M6), observing that $j$ and
$x=j+2rp$ have the same residue. For the term with $b_{p,e}$
use the same multiplicities in each prescription's block mean, with
bounded-summand error uniform in the prescription, then average the
outer residue. The residue distribution in the starting
block is uniform up to total variation $O(M/L_0)$.

Apply Cauchy in $x$ to eliminate $a_x$, expand over $p,q$,
put $k=q-p$ and translate to $y=x+p$. For
$\mathcal P_k=\{p:p,p+k\text{ in the bin's prime set}\}$,
$n_k=|\mathcal P_k|$, the square of the absolute average in
(7) is at most
$$
 \frac1{n^2}\sum_k
   \left(\mathbb E_y\left|
       \sum_{p\in\mathcal P_k}
                  K_p(y-p)\overline{K_{p+k}(y-p)}
                        \right|^2\right)^{1/2}+o(1).          \tag{8}
$$
Here $y$ has the other parity in $J$. Translation costs
$O(M/|J|)$ and the common factor
$a_y\overline{a_{y+k}}$ was removed by Cauchy.

For $k\ne0$ the inner squared mean is
$O(n_k)+o(n_k^2)$ uniformly. To see this take two distinct
indices $p,p'$ after expansion. The two unordered pairs of
primes are distinct and have an unshared prime. Remove all
at most four of these primes from the multiplier reports as
above. The remaining $O(B)$-label reports on the involved
vertices are independent up to $o(1)$ in total variation of
the residues at these primes, which themselves are uniform
and independent up to $o(1)$. In fact first split into all
residue classes of these primes, with product at most
$(2M)^4$. There are still at least $X^{.01}$ terms on each
progression. The proof of §2 gives the same independent
report law on every such progression, with exactly the
same coincident label classes merged. All residue classes
have asymptotically uniform weights in total variation.
Conditional on the remaining reports, the factor with
the unshared prime has mean zero over its own residue by
construction of $K_p$. Thus every such cross term costs
$o(1)$. This proves the squared mean bound independently of
the number of prescriptions.

Now $k=0$ costs $O(1/n)$ and
$\sum_k\sqrt{n_k}/n^2\ll\sqrt M/n=o(1)$. Hence (8) tends
to zero and proves (6) simultaneously for the whole family.


### Large projections force nearby prescriptions

Take any prime subset $\mathcal P'$ of size $n'=M^{1-o(1)}$
in the bin. At fixed base and parity choose a prescription $S_p$
at each such prime with $|b_{p,e}^{S_p}|\ge\rho-\delta-o(1)$.
Write $L_p,R_p$ for the action strings in the two
endpoints of $S_p$. For every fixed positive integer $J_1$,
with independent uniform $p,q$ in $\mathcal P'$,
$$
       (\rho-\delta)^2\le
           \Pr\{d_H(L_p,L_q)\le J_1\}
                     +(1-\epsilon_D)^{J_1/2}+o(1).                        \tag{9}
$$
The same holds with $R$ instead of $L$. Here $d_H$ is Hamming distance. The estimate is
uniform over bases, subsets, and the entire prescription choices.

Indeed by (M6) with dual phases $\gamma_p$ the modulus of
$$
          \mathbb E_{p\in\mathcal P',x\in J}
                    \gamma_p\overline{a_x}a_{x+p}
                              F_{S_p}(x)G_{S_p}(x+p)
$$
is at least $\rho-\delta-o(1)$. Apply (8) on this prime set with
$K_p(x)=\gamma_p D_{p,S_p}(x)$, now without residue
centering. Each pair $q=p+k$ has a factor
$$
              F_{S_p}(y-p)\overline{F_{S_q}(y-p)}
$$
on the single translated vertex $y-p$, involving exactly
the labels where the two left prescriptions differ, with a
nonconstant character at each one. Its other factors involve $y,y+k$.
In an off-diagonal term after squaring, the second pair
introduces just one further vertex $y-p'$.

All the labels at $y-p$ are distinct from those on these
other vertices, except possibly for $O(n_k)$ pairs $p,p'$
at fixed $k$. Indeed the differences $p,q$ are legal so
$|G-ph_0|,|G-qh_0|>3m$ by the step exclusions. For $p-p'$
one has to exclude equality and at most one further
difference up to sign, as in (M3).

For a nonexceptional pair and $d_H(L_p,L_q)>J_1$,
extract $J_1$ distinct labels of that difference. The proof
of §2 shows that this mixed mean has modulus at most
$(1-\epsilon_D)^{J_1}+o(1)$, since all the other factors use reports of
other inputs and only $O(B)$ labels occur. The same estimate
holds if it is the other pair that has large difference.
Write $m_k$ for the number of $p$ at difference $k$ with
$d_H(L_p,L_{p+k})\le J_1$. The inner squared mean in (8)
is therefore bounded by
$$
         m_k^2+((1-\epsilon_D)^{J_1}+o(1))n_k^2+O(n_k).
$$
Take square roots, sum and divide by $(n')^2$ as in (8).
This proves (9). To bound the right prescriptions start with
$y=x+p$, then apply Cauchy to eliminate $a_y$, interchanging
the roles of the two endpoints. In this case the shifts use
$-p$ instead of $p$ and the separation check is identical.

### A small set of choices suffices for freezing time

Choose $J_1$ so that $(1-\epsilon_D)^{J_1/2}<.1$. Equation (9) implies
that at least half of the prime subset has its left prescription
within $J_1$ changes of one fixed left prescription, by averaging over
$q$. Within that half apply the right-prescription estimate again.
At least a quarter of the original subset now has both
prescriptions within $J_1$ changes of two fixed prescriptions. There are only
$B^{O_{D,J_1}(1)}$ such pairs of prescriptions since there are $O(B)$
labels.

For each base, parity and arc endpoint in §4 below, the
selected prescriptions satisfy the hypothesis of (9) unless the
arc is missing. Use a single fixed choice for a missing arc.
On the remaining primes
iterate the preceding clustering argument, removing the
covered quarter each time, until fewer than $n/B$ primes
remain. As long as the algorithm runs the subset size is
$M^{1-o(1)}$, so (9) applies uniformly. This takes
$O(\ln B)$ rounds. Thus for every fixed base and selector
there are at most $B^{O_{D,J_1}(1)}$ actual choices outside
a proportion $1/B$ of primes.

## 4. Covering the reference directions

Assume (2). At an initial base, prime and parity form a
union of closed arcs of possible reference directions,
$$
           \Re(b_{p,e}^S\overline x)\ge\tau_S,\quad |x|=1,
           \qquad \tau_S=\rho-\delta\mathbf1_{\{S\ne0\}}-o(1).
$$
Take the common error tending slowly to zero. By (6) and the
reference tail bound in Many (M2), at a sampled vertex on
either parity one of the two complete reference directions
lies in this union with probability tending to one. This
applies whenever the block lies in $I$.

For two directions in the union, let $2\theta\le\pi$ be
their angular distance and $S_1,S_2$ the supplying
prescriptions. Write $b=2/\pi$. In the limiting law there
are three cases for the removal products on an edge.

* Neither prescription has an active mark, with probability $U$.
* They give the same nonempty product, with probability $C$.
* Their ratio is Haar conditional on the hit counts, with
  probability $D'=1-U-C$.

Here and below these assertions are along convergent
subsequences. To justify the classification, at each endpoint
group the local labels according to their pair of actions.
Pass to a subsequence where each group has a fixed size or
size tending to infinity. For a bounded group preserve all
the individual data from §2, and for a growing group use
the independent aggregate Haar units there. Thus in a
bounded group a prescription picks an initial set of marks
at each label. In a growing group each nonzero action picks
its own aggregate unit. Any product difference uses a Haar
factor from the symmetric difference. The no-hit probability
in a bounded group is the product of the individual no-hit
probabilities, and it is zero in a growing group. This proves
the classification uniformly by subsequences. In particular
$1-U\ge v_-$ whenever at least one prescription is nonempty.

Average the two projections and apply the triangle inequality
to the combined summand. The common actual phase disappears.
The modulus of the half sum of the two rotated deletion
multipliers is $\cos\theta$ in the first two cases and has
mean $2/\pi$ in the last. By §2 this works uniformly on
the remote rows, and hence on the block as well. Thus in
the limit
$$
          .83097<\rho-\delta
                 \le (U+C)\cos\theta+D'b.                      \tag{10}
$$
Indeed $.83498<\rho<.835$ and $v_-<1/2$. Since $b<.637$,
(10) gives $U+C>(.83097-.637)/(1-.637)>.53$ and
$\cos\theta>.83097>\cos(.59)$.

The entire union has diameter below $1.18$ radians, so
it lies in a closed arc of that diameter with both endpoints
in the union. Indeed lift about any one point over a range
of length below $\pi$. Denote the midpoint direction of this
covering arc by $\xi$ and its half-angle by $\vartheta$.
For each endpoint fix one supplying prescription, called its
selector. Use deterministic choices and put
$$
                    b_{p,e}=\rho\,\xi\sec\vartheta .
$$
For a missing arc use arbitrary dummy data with bounded
coefficients, costing a negligible error. Each covered
direction now has projection at least $\rho$ against
$b_{p,e}$. Its modulus can slightly exceed one, but only the
angle cap $\vartheta\le.59$ is needed in the support estimates
of Many.

Order the two selectors so that the first supplies
$\xi e^{-\mathrm i\vartheta}$. Write $D_1,D_2$ for their
deletion multipliers on an edge. In the edge projection use
the dual direction $\overline\xi$ and replace the ordinary
deletion multiplier by
$$
            H=\frac{e^{\mathrm i\vartheta}D_1+
                         e^{-\mathrm i\vartheta}D_2}
                           {2\cos\vartheta}.                    \tag{11}
$$
Indeed each endpoint projection has the lower bound
$\tau_{S_i}$. Their sum divided by $2\cos\vartheta$ bounds
$|b_{p,e}|$ from above up to at most $\delta\sec\vartheta$
when a selector is nonempty and zero otherwise, in the limit.
Since the former case has $V_e=1-U_e\ge v_-$, the excess
is at most $(.008/.83097)V_e<.0097 V_e$ when $V_e>0$.

## 5. Localized blocks and the selector data

Use the localized sampling of [Many §8](paired-intact-many.md#8-localization-to-one-initial-residue-modulo-the-full-primorial).
Take $t=t_0+J'h_0$ with $\Pr(J'=j)$ proportional to
$\exp(-\tau |j|/(NM))$ and $\tau=.00001$, at any root $t_0$
at distance $\omega(T)$ from both ends of $I$. Independently
sample a translation $l$ uniformly on $[2NP_0,4NP_0)$,
and use translated base $t+lh_0$. Boundary errors are $o(1)$.
Work in the joint limit of all integer ordinary-time shifts
of the two bases. As in Many §4 use a block of length $L_0$
at the translated base, sampling its index $j$ uniformly.
The prime is uniform on the bin's retained set.

In the upper estimate for the mean of the initial $|b_{p,e}|$
use (11) on the central translated edge, with the initial
selectors and dual directions. Adjust the initial parity
by $l$ as in (M8). Explicitly, for the edge starting at
parity $e=j\bmod 2$ on the translated block the initial
data are those for parity $(e+l)\bmod2$. The bound follows
from (M6) for the two terms of (11) and translating the
sampled index $l$ to $l+j$ at cost $O(L_0/(NM))$, just as
in (M8). In the support condition (M9) use the covering
coefficients of the **translated** block. No agreement between
the two blocks' selections is assumed.

### Keeping the selectors fixed before sampling the vertices

For given $t,l$ partition the primes by the two initial
selector pairs for both parities at every ordinary shift
$k$ with $|k|\le\lfloor\sqrt B\rfloor$. First discard any
prime exceptional in the clustering assertion of §3 for
one of these choices. This costs $O(1/\sqrt B)$, and the
remaining number of classes is
$B^{O_{D,J_1}(\sqrt B)}=M^{o(1)}$. Sample a class
proportionally to size and within it sample a uniform prime.
One may discard classes of size below the bin size divided
by the square of a diverging upper bound of order $M^{o(1)}$
for the number of classes. Thus every retained class has
size $M^{1-o(1)}$. Averaging over classes leaves the joint
law of the two bases and the prime unchanged up to $o(1)$
in total variation.

Given these bases and class, all four initial selectors are
fixed at each ordinary shift in the window. Split them into
left and right local lists. At each vertex group local labels
by their tuple of actions in these eight lists. There are
boundedly many groups. Use the laws of §2 for these groups,
which refine the grouping of §4 without changing the three
edge cases there. In particular an empty product at a group
requires no hit anywhere in that group if a nonzero action
is assigned. One may store the group sizes in
$\mathbb N\cup\{\infty\}$, with the one-point compactification,
the individual exponents and counts in padded lists, and
the aggregate products and no-hit flags as separate coordinates.
Individual angles fit in padded lists as well. The compact
parameter space records the actions of each group and the
exponents and sizes. At an infinite group the finite prefixes
are independent of its limiting aggregate products, by
extraction beyond each fixed prefix. For a bounded group
individual counts and marks give the aggregate products.
This gives continuous convergence of the mark laws along
each converging parameter sequence. Use arbitrary bounded
data outside the time window.

### Conditional laws on the translated path

Use the empirical types $T_j^r$ of Many §4 within the
chosen prime class. In the initial type include the parity
and full time trajectory of the group parameters. In the
neighbor data at every level include all the vertex marks
above along with $z_j,w_j$. Include the translated coefficients
$b_{p,e}$, the initial dual directions, arc angles and the
two parities' selection instructions in the coefficient
tuple. All of these use compact spaces. The same prime within
the class is used at all shifts and in all neighbor entries
of the empirical tuple.

For clarity we detail why the assertions of Many §4 still
hold. The centered product estimate (M7) applies to the
tuple of the omission and vertex marks. Its proof uses
only the product law at finitely many translates satisfying
(M3), given here by §2. The centering uses the product law
at the common group parameters on the block. Conditional
on the prime class and bases, every array is fixed before
drawing the prime and $j$. All applications of (M7) are
uniform by passing to converging subsequences of the group
parameters. The moment proof there thus gives the stated
omission and mark law given a vertex's type, with no assertion
of independence from its own complete phase. Conditional
on the nine types and coefficients, the nine vertices'
complete phases, omissions and mark tuples have the product
of their separate conditional laws given their own types.
Indeed the law of the others through any fixed level and of
the coefficients is a marginal of the next empirical level at
the first vertex, exactly as in Many. Translating to any of the
nine possible first vertices costs $O(M/L_0)$.

Translations along the path preserve the law of configurations
within the path, and two steps preserve the parity and all
selector instructions. Moreover the next ordinary time is
an invertible reindexing on the type data. For each fixed
shift both times lie inside the frozen window eventually.
Thus the conditional supports of the $z_j$ evolve by squaring
as in Many §8. No stationarity in ordinary time is asserted.
The support condition (M9) holds with the translated covering
coefficients by (2), (6), coverage and the conditional product
law, using all triples of consecutive vertices. This transfers
all the geometric restrictions in Many §5.

## 6. Projection bounds on an edge

At each ordinary time $k$ write $\vartheta_0,\vartheta_1$
for the initial covering half-angles reindexed by remote
parity, and $\theta_0,\theta_1$ for those on the translated
block. Write $Q_k^{\rm in},Q_k^{\rm out}$ for the respective
expectations of the sums of their squares. Then
$$
        Q_k^{\rm in}\ge \sigma Q_k^{\rm out},\qquad
                     \sigma=\exp(-8\tau).                      \tag{12}
$$
Indeed the coefficients are computed by the same rule on
the two blocks. Translating $J'$ by $l\le8NM$ changes its law
by a density ratio at most $\sigma^{-1}$. This applies after
averaging the class choices, which restores the original prime
law. A parity permutation does not affect the sums.

Index the probabilities of §4 by the parity of the translated
edge, conditioning on the initial selector parameters. Put
$$
   V_e=1-U_e,\quad
   \bar V=(V_0+V_1)/2,\quad \bar C=(C_0+C_1)/2,\quad
   s=U_0U_1,\quad P_e=D'_e(b\sec\vartheta_e-.673)_+ .
$$
Here $C_e$ denotes a common nonempty product probability.
All these quantities are coefficient or type-parameter data
preserved under translation along the path, with the two
parities recorded. The classifications of §4 remain valid
given the types and coefficients by §5.

### Lower bound for the initial modulus

Let $B_{*,k}$ denote the expected average of the two initial
virtual moduli. We have
$$
        B_{*,k}\ge\rho+.20025 Q_k^{\rm in}
                                 +\tfrac12\mathbb E(P_0+P_1).
                                                               \tag{13}
$$
To see this put $x=\cos\vartheta_e$, $r=.83097$, $b_0=.637$.
By (10), $D'_e\le (x-r)/(x-b_0)$. We claim
$$
       r(1/x-1)-\frac{x-r}{x-b_0}(b_0/x-.673)_+
                                      \ge .825(1-x).
$$
When the positive part vanishes this is immediate. Otherwise
multiply by $x(x-b_0)$. The difference becomes
$x(.825x^2-1.508495x+.68958008)>0$ since the discriminant
of the quadratic is negative. Finally
$.825(1/2-.59^2/24)>.4005$, so the cosine Taylor bound gives
$.825(1-x)\ge .4005\vartheta_e^2$. Average over both parities
and recall $|b_{p,e}|=\rho\sec\vartheta_e$ on the initial block.

### Upper bound using the two incident edges

Use the conditional supports $S_i$ of the complete phases and
the quantities $H_i,\lambda_i,R_i$ of Many §5. In particular
$\lambda_i=\beta+(1-\beta)H_i$. At a small support of diameter
at most $1.18$ we have $H_i<.37$ and $\lambda_i<.946$. At any
support $H_i\le 2(.59+\cos .59)/\pi<.905$ and $\lambda_i\le1$.
No two large supports can be within two steps of each other.
Put $k_0=.0646$ as in (M13). We claim
$$
 \begin{aligned}
 B_{*,k}\le{}&
    \mathbb E(\lambda_0^2-s k_0 R_0^2)
        -(\rho-.673-.0097)\mathbb E\bar V\\
        &\hspace{20mm}-.14\mathbb E\bar C
                  +\tfrac12\mathbb E(P_0+P_1).
 \end{aligned}                                                 \tag{14}
$$

Given the types and coefficients, at **each** vertex require
no visible hits on any local labels used by either selector
of either incident edge. At the two endpoints of the central
edge the probability of this joint requirement is at least
$s$. Indeed the central edge contributes both its prescriptions.
The two neighboring edges have identical instructions since
their parity agrees. Together they contribute at the central
vertices just the right and left lists of the opposite parity.
Repeated labels can only increase the no-hit probability.

Use exactly mass $s$ from this event by conditional thinning
independent of the vertex data. On it (11) is one, and
conditional on the local requirement the omission still has
the same mixture law. Apply (M10) with atom draws $\zeta_i$
from the complete vertex phase at omission one conditional on
the local requirement and type. They lie in the original
supports $S_i$. The draws at each vertex are consistent across
both incident edges because the conditioning has been chosen
once for both. Keep the original supports throughout, including
their diameter evolution. Thus on mass $s$ the projection
is bounded above by $(\lambda_i^2+\lambda_{i'}^2)/2$ for the
two endpoints minus the double-atom loss in (M10). On all
remaining invisible mass use this same upper bound without
the loss, conditioning on the hit counts. Those counts do
not change the omission law. The inequality (M13) applies
to the double-atom loss with weight $s$, since all translations
used to derive it are along the path. Its contribution to
the upper bound is thus at most $-\mathbb E s k_0R_0^2$.
When $s=0$ the loss is omitted and no atom conditioning is
needed.

On a common nonempty product, choose an endpoint containing
a common active factor by a deterministic rule using counts
and selector instructions. Given these data, the multiplier
on this endpoint times its omission is Haar. Its product
with the complete phase therefore has mean of modulus at
most $H_i$ by the definition in Many §5, even allowing arbitrary
dependence between that phase and its own marks. The other
endpoint has mean of modulus at most $\lambda_{i'}$, also
when it has an active factor. The conditional product law
then bounds the projection by $H_i\lambda_{i'}$. Compare this
directly with the upper bound on the invisible mass before the
double-atom loss. The saving is at least
$$
  \frac{\lambda_i^2+\lambda_{i'}^2}{2}-H_i\lambda_{i'}
     =\tfrac12(\lambda_i-\lambda_{i'})^2
       +\beta(1-H_i)\lambda_{i'}\ge \rho(1-H_i).
$$
Integrate the counts first. The probabilities of selecting either
endpoint depend only on the group parameters and parity.
With these fixed the probability that a specified endpoint
is large is at most $1/2$ since translating by two steps
preserves the data and the two vertices at distance two
cannot both be large. Hence on this case the selected $H_i$
has mean at most $(.905+.37)/2=.6375$. The mean saving is at
least $.3625\rho>(\rho-.673)+.14$, since $.6375\rho<.533$.

On the last case the expected modulus of (11) is
$b\sec\vartheta_e$ given the counts and type parameters,
by the Haar ratio. This part costs at most $.673 D'_e+P_e$.
Here use $(\lambda_i^2+\lambda_{i'}^2)/2\ge\rho$. Combining
the last two cases, since $V_e=C_e+D'_e$, we save at least
$(\rho-.673)V_e+.14 C_e-P_e$ in the mean. Include the error
$.0097 V_e$ from (11), and average over parities to get (14).

## 7. A weighted angular inequality and localization

Write $d$ for the central support diameter and $d'$ for its
diameter at the next ordinary time. Use the potential
$V(d)=.056(d^2-2\pi d)/3$ of Many §6, unrelated to the
proper-divisor sum. Put
$$
 F(s)=
 \begin{cases}
   .22(1-s),&1/2\le s\le1,\\
   .25-.28s,&1/4\le s\le1/2,\\
   .2922-.4488s,&0\le s\le1/4.
 \end{cases}
$$
The variant of (M14) verified in §9 gives
$$
 \lambda_0^2-\rho+V(d')-V(d)-s k_0R_0^2
 \le \big(.600(\theta_0^2+\theta_1^2)+F(s)\big)
                         \mathbf1_{\{d>1.18\}}.               \tag{15}
$$
Moreover
$$
        (\rho-.673-.0097)\bar V+.14\bar C-F(s)/3
                                \ge .0002\bar V .              \tag{16}
$$
Since $\rho-.673-.0097>.1522$, it suffices to show
$3(.152\bar V+.14\bar C)\ge F(s)$. If $s\ge1/2$, use
$F(s)=.22(1-s)$ and $1-s\le2\bar V$. Otherwise assume
$U_1\le U_0$, so $U_1\le\sqrt s$. With $a=U_1(1-U_0)$ we have
$$
    2\bar V=1-s+(1-U_0)(1-U_1),\qquad
    2\bar C\ge .53-U_1=.53-s-a
$$
by (10). For $s\le1/4$ we have $U_1\le1/2$, so
$(1-U_0)(1-U_1)\ge a$. Using just $.1\bar C$ gives
$$
 3(.152\bar V+.14\bar C)
      \ge 1.5\big(.152(1-s)+.1(.53-s)\big)
       =.3075-.378s\ge .2922-.4488s .
$$
For $1/4\le s\le1/2$ we have $U_1\le1/\sqrt2$, hence
$(1-U_0)(1-U_1)\ge .4a$. Use $.06\bar C$ since
$.4\cdot .152>.06$, giving
$$
 3(.152\bar V+.14\bar C)
      \ge 1.5\big(.152(1-s)+.06(.53-s)\big)
       =.2757-.318s\ge .25-.28s .
$$
This proves (16).

Let $P_k^*=\mathbb E[-V(d)]$ at the translated block at time
$k$, and let $R_k^*$ denote the expected nonnegative slack
in (15). At most one large support occurs in three consecutive
positions, with the coefficient data fixed. Therefore the
expected right side of (15) is at most
$.2Q_k^{\rm out}+\mathbb E F(s)/3$. Use (12)–(16) to obtain
$$
 P_{k+1}^*\ge P_k^*
     +(.20025\,\sigma-.2)Q_k^{\rm out}
                +.0002\mathbb E\bar V+R_k^* .                \tag{17}
$$
Only the **unweighted** potential has been shifted in ordinary
time. Here $.20025\,\sigma>.2$.

The bounded sequence $P_k^*$ is nondecreasing. Thus as
$k\to+\infty$ all three increments on the right tend to zero.
The expected slack of (M14) tends to zero as well, by boundedness
of $R_0$, $1-s\le2\bar V$ and the vanishing angle squares.
The original strict inequality has uniform positive slack for
diameter bounded away from zero, as used in Many §8. Thus
$d\to0$ in probability and $P_k^*\to0$. By nonnegativity
and monotonicity $P_k^*=0$ at every time, and (17) gives
$Q_k^{\rm out}=\mathbb E\bar V=0$. Hence both initial selectors
are empty almost surely on each parity. By (13)–(14) the
initial angles vanish too.

Equality now holds in the projection estimate with initial
modulus $\rho$. The conditional supports are singletons and
the conditional omission means are $\beta$. The multiplier
(11) is one. Thus for the central edge, with $g_e$ the dual
midpoint direction, $g_e\overline z_i z_{i+1}=1$ almost surely.
This gives (M18) with the localized sampling and the indicated
initial directions. Averaging back over selector classes
restores the uniform prime law, and the directions used here
depend only on the initial base, parity and prime.

## 8. Recovering all the row classes

Apply the difference argument following (M18) with the
localized weights as in Many §8. Translations of the base by
$O(NM)$ in units of $h_0$ cost bounded density ratios on
nonnegative errors. This gives
[Model (4)](paired-intact-model.md#1-local-shift-invariance-and-a-genuine-periodic-model)
uniformly at every interior root and all required even
shifts. As in Many §4 any failure on the original
positive-density prime set would persist in a narrow bin
of size $M^{1-o(1)}$ after discarding bins containing fewer
than a proportion $B^{-6}$ of that set.

Use Model §1 from its (4) through (8), which requires only
this local invariance. With $t_j=t+jh_0$ and
$f_q(t_j)=e(D_\infty(t_j))$ at step $qh_0$, the periodic
model $F_q$ satisfies
$$
    \mathbb E_{|j|\le ANM}|f_q(t_j)-F_q(t_j)|^2=o(1)
$$
for every fixed $A>0$ at every legal prime $q$. Apply this
on an enlarged segment and average over $j+2rq$ to obtain
the same conclusion for the mean of
$$
            E(j)=\mathbb E_r
                      |f_q(t_{j+2rq})-F_q(t_j)|^2 .
$$
The model has period two in $j$. Thus $E(j)$ changes by
at most $4/N$ per $2q$ steps. A fixed excursion on a class
modulo $q$ costs $\gg N$ indices on that class on a slightly
larger segment. Hence all but $o(q)$ classes have $E(j)=o(1)$
uniformly throughout the segment, as in Model §2.

On each such good class, (5) and Cauchy give (3)
simultaneously for every nonempty prescription. The intact
remote mean is $\rho F_q(t_j)+o(1)$ before reference rotation.
Thus for $q\in\mathcal P$ the first alternative in (2) holds
throughout each good class. This suffices for the derivation
of Model (10), which uses the pointwise hypothesis only
on the good classes, with a fixed enlargement of the segment.
Model §3 through (11) now gives $E(0)=o(1)$ at every interior
root for **every** legal prime. Applying (5) again proves (3).
More precisely, replace the complete remote phase by its
constant model unit in the mean, at cost $o(1)$ by Cauchy.
The complete reference contributes another constant rotation.
Thus the modified and intact means are the same unit times
$\rho u_S$ and $\rho$ respectively up to $o(1)$, proving
(3a). A fixed violation along a sequence implies the stated
converse since failure on a fixed positive prime fraction
with proposed intact lower constants tending to zero would
give (2) on that fraction.

If (1) fails on a fixed positive proportion of the legal
primes, then (2) holds there since the genuine omitted means
are uniformly $\rho+o(1)$ by [Poisson](paired-poisson.md).
The same implication holds if strict intact gains are required
under irrationality. By (3) all modified inequalities then hold
throughout the middle half of $I$. Apply the
[Simultaneous theorem](paired-intact-simultaneous.md)
on that interval to contradict failure. For the Signed Mean
version suppose the conclusion fails for a fixed allowed
exceptional fraction with the proposed lower coefficient
tending slowly to zero along a sequence. All factors it
multiplies are bounded, so (2) follows again. Apply (3)
and then Signed Mean on the middle half with half the
allowed exceptional fraction and half the interval constant.
Its fixed positive coefficient contradicts failure.

This proves the theorem assuming (15). In the case of exact
agreement (5) alone accounts for every modified margin in
(1). These comparisons do not establish a nonzero discrepancy
in the unmodified reading.

## 9. Verification of the angular inequality

On $[0,1/4]$, $[1/4,1/2]$ and $[1/2,1]$ both sides of (15)
are affine in $s$. At $s=0$ a large support satisfies the claim by the high
polynomial of (M15), valid on the whole range. The potential
increment is at most $.056\pi^2/3$, so subtracting
$.600(\theta_0^2+\theta_1^2)$ leaves at most
$$
             .1035+.056\pi^2/3+.1065^2/(4\cdot.647)<.2922.
$$
For $s=1/4,1/2,1$ we use rational bounds. For all $s$ with
$d\le1.18$, the proof of (M14) for small supports is
unchanged. For $d>1.18$ put $x=\theta_e$, $y=\theta_{1-e}$,
$\eta=\max(x,y)$ and let $r$ be any value in (M12). These
variables satisfy
$$
  0\le x,y\le.59,\quad 0\le r\le\pi,\quad
  r\le d\le r+2y,\quad d'\ge D(d),D(r),\qquad
  D(v)=2\min(v,\pi-v).
$$
It suffices to substitute $(r-2x-2y)_+$ for $R_0$ and check
every such $r$, which includes the minimizer. Use the bounds
(M15) for $\lambda_0^2-\rho$,
$$
 \begin{cases}
   .0502 d+.00076 d^2-.0009 d^3, &d<\pi-\eta,\\
   .1035+.1065\eta-.047\eta^2, &d\ge\pi-\eta .
 \end{cases}
$$
Both polynomials are increasing on their respective ranges.
The drift satisfies
$$
 V(d')-V(d)
 \le\frac{.056}{3}
   \min\big((2r-\pi)^2-(\pi-d)^2,\ 3d^2-2\pi d\big).
$$
The first expression inside the minimum uses $d'\ge D(r)$,
the second uses $d'\ge D(d)$. Both are increasing in $d$
on $[1.18,\pi]$.

Run [the integer verifier](experiments/paired_late_potential.py) by
`python3 experiments/paired_late_potential.py`.
It subdivides boxes in $x,y,r$ by bisection of the longest
side. It uses $S=10^7$ integer units per radian and
$31415926\le S\pi\le31415927$. In a box use the largest
possible bound on $d$, namely the smaller of $\pi$ and
$r+2y$, additionally intersecting with $d\le\pi-\eta$ on
the low branch. Replace $\pi$ in this upper bound by its
upper endpoint, $r,y$ by their upper endpoints and $\eta$
in the subtraction by its lower endpoint. Discard boxes
violating the lower bounds on $d$. For the drift use the
largest possible $|2r-\pi|$ in the box, the lower bound
$\max(0,\pi_{\rm low}-d_{\rm upper})$ for $\pi-d$, and
$\pi_{\rm low}$ in the negative linear term. For the two
subtracted costs use the lower bounds of
$(r-2x-2y)_+$ and $x^2+y^2$. For the high branch polynomial
use $\eta_{\rm upper}$. Thus the bound throughout a terminal
box is an upper bound using exact integer arithmetic in units
of $1/(3\cdot10^5 S^3)$. The six runs, counting the root,
internal boxes and terminal boxes, are

| Branch | $s$ | Required upper bound after subtracting $.600(x^2+y^2)$ | Tested boxes |
| --- | --- | --- | --- |
| Low | $1$ | $0$ | 15171 |
| Low | $1/4$ | $.18$ | 319 |
| Low | $1/2$ | $.11$ | 367 |
| High | $1$ | $0$ | 18061 |
| High | $1/4$ | $.18$ | 1503 |
| High | $1/2$ | $.11$ | 1373 |

The check uses only the displayed inequalities and no empirical arithmetic data.
