# Harmonics of an intact comparison and the transition under an omitted twist

We use the [disjoint lists](paired-disjoint.md) with their original
lengths, signs, strict odd pair, full progression and either reference.
There are no deletions. Along a sequence of starts and harmonics
we get a bounded sum of squared biases on the actual length-$L$
comparison. We can also vary the power of the omitted phase separately
at every start. The transition when that power nearly cancels the
harmonic has an explicit profile. At exact cancellation the bias of
the full series remains unknown.

## 1. The comparisons

Use the consecutive interval $I$ of $t=3n-3+j_0$ from the
[alternating estimate](paired-alternating.md). Put $h=3H$,
$B=\ln m$, $\lambda=\ln 2$, $e(x)=\exp(2\pi ix)$ and
$$
 d=\lfloor c_0\sqrt m\rfloor
$$
for a sufficiently small absolute $c_0>0$. Take any $t$ with
$[t-d,t]\subset I$ and let $0\le j<d$. A superscript $s$ on
a list denotes its starting exponent $s\in I$. For either reference
$i=0,1$ let
$$
 \begin{aligned}
 A_j(r)&=D_L^{t-j}(2r)-D_m^{t-j}(i),\\
 F_j(r)&=D_\infty^{t-j}(2r)-D_\infty^{t-j}(i),\\
 U_j(r)&=D_L^{t-j}(2r)-D_\infty^{t-j}(2r),\\
 u_j&=D_m^{t-j}(i)-D_\infty^{t-j}(i).
 \end{aligned}
$$
Thus $A_j=F_j+U_j-u_j$. Let $r$ be uniform on the original
interval $[N,2N)$ or any fixed arithmetic progression in it of
at least $X^{.4}$ terms with positive $P$-smooth step, $P=m/10$.

Fix any integer $v$, put $k_j=2^jv$ and consider
$$
 M_j(b,\xi)=\mathbb E_r e\left(k_j A_j+
                     (b-k_j)(U_j-u_j)+\xi r\right)
                       \qquad(b\in\mathbb Z,\ \xi\in\mathbb R).
$$
At $b=k_j$ this is the ordinary harmonic of one **unmodified**
length-$L$ comparison, with an optional linear twist. At other $b$
the second term twists by the corresponding omitted phase.

**Large effective frequencies.** There is an absolute $C$ such that
$$
 \sum_{0\le j<d}\,
 \sup_{\substack{m^C\le |b|\le e^d\\ \xi\in\mathbb R}}
                 |M_j(b,\xi)|^2\ll1 .                             \tag{1}
$$
In particular, for $1\le |v|\le\exp(d/4)$, (1) applies without
any omitted twist throughout $\lceil C B/\lambda\rceil\le j<d$.
For $v=1$ at least one intact comparison in every such interval
of starts has modulus $O(m^{-1/4})$ at its indicated harmonic,
uniformly over the linear twist. For any $0<\alpha<1/4$, at most
$O(m^{2\alpha})$ of the indicated $j$ have modulus above $m^{-\alpha}$.
With $v$ and the progression fixed, averaging (1) in $t$ and
translating by $j$ gives the same
bounded sum of squares averaged over a **common** start in $I$,
since the endpoints cost $O(d^2/X)$.

**Transition.** Put
$$
 R(0)=1,\qquad
 R(b)=\exp\left[-\frac2\lambda
             \left(\frac14+\frac{\ln |b|}{\sqrt B}\right)^2\right]
                       \quad (b\ne0).
$$
Uniformly in the above tests,
$$
 \frac1d\sum_{0\le j<d}
 \sup_{|b|\le e^d}
 \left|e(bu_j) M_j(b,0)-R(b)\,\mathbb E_r e(vF_0(r))\right|^2=o(1).
                                                                    \tag{2}
$$
One may insert the same arbitrary weight $|W(r)|\le1$ into both
expectations in (2). The assertions do not require a choice of
$v$ before the start or gap is known.

Consequently the mean square tends to zero even with the supremum
over $e^{T}\le|b|\le e^d$ for every $T/\sqrt B\to\infty$, $T\le d$.
For $b\ne0$ with $\ln|b|/\sqrt B\to s<\infty$, (2) gives the
fixed multiplier $\exp[-2(1/4+s)^2/\lambda]$. In particular the
width of the transition is sharp if $S$ is rational, since then
$F_0(r)$ is integral throughout at every sufficiently large scale.
At $b=0$ the equality
$$
                      M_j(0,0)=\mathbb E_r e(vF_0(r))              \tag{3}
$$
holds exactly with no assumption. We have no cancellation estimate
for (3), nor for the individual first harmonic $v=1,j=0,b=1$.

## 2. Reduction to correlations of two omitted sums

Shifting a start by one drops a slot with integer coefficient after
doubling the infinite sum. Therefore $2^j F_j\equiv F_0\pmod1$, and
$$
 e(bu_j)M_j(b,\xi)=\mathbb E_r e(vF_0(r))e(bU_j(r)+\xi r).         \tag{4}
$$
We use the following elementary form of Bessel's inequality.
For a family of functions $f_j$ on the progression, if
$\sum_{j'}|\mathbb E_r f_j\overline{f_{j'}}|\le H_0$ in every row,
then
$$
              \sum_j|\mathbb E_r W_0 f_j|^2\le H_0
                 \qquad (|W_0|\le1).
$$
Indeed expand the squared norm of a linear combination, bound
$2|z_jz_{j'}|\le |z_j|^2+|z_{j'}|^2$ and dualize. In particular
we can choose $b,\xi$ separately for every $j$ before using the
row bound. The weight $e(vF_0)$ in (4) can be absorbed into $W_0$.

Here are the correlation estimates we need. All constants $c>0$
below may decrease. Let $j>j'$, $s=j-j'$, $w=\ln|b|$ and
$w'=\ln|b'|$.

* If $100B\le w,w'\le d$ or $\sqrt B\le w,w'\le 100B$,
  $$
    \left|\mathbb E_r e(bU_j-b'U_{j'}+\xi r)\right|
      \ll \exp\left(-c\min(s,w)\frac{w}{B+w}\right)              \tag{5}
  $$
  for all real $\xi$. We will prove this in Sections 3 and 4.
* For fixed $A\ge1$, $1\le|b|,|b'|\le\exp(A\sqrt B)$ and
  $s\ge\lceil(A+2)\sqrt B/\lambda\rceil$,
  $$
   \left|\mathbb E_r(e(bU_j)-R(b))
           \overline{(e(b'U_{j'})-R(b'))}\right|
                \ll_A(\ln B)/\sqrt B.                           \tag{6}
  $$

For (6) the one-point means are the
[omitted-prime estimate](paired-poisson.md#1-statements).
For the joint mean use its proof with the two lists at once.
More explicitly, truncate each sum to
$K=\lceil(A+2)\sqrt B/\lambda\rceil$ slots and linearize the prime
products as in [Section 2 there](paired-poisson.md#2-reduction-to-individual-large-primes).
The mean absolute error is still $O_A(\exp(-\sqrt B))$ by addition.
All $8K$ arguments are distinct. On the same side of both shifts
$h,G$, the two blocks are disjoint by $s\ge K$. Other differences
are nonzero by $h\gg m$, $p_*\mid h$ and the exclusions
$p_*\nmid G+a$ for $|a|\le3m$. The differences have the form
$\delta h+\delta'G+\delta''s+a$ with $|a|<K$ and each $\delta$
in $\{-1,0,1\}$, so there are still only $O(K)$ distinct differences.
Thus [the sieve comparison](paired-poisson.md#3-which-primes-can-have-two-labels)
discards collision primes at the same $O_A((\ln B)/\sqrt B)$
cost, using $8K$ labels in its expansion. In the independent
model the logarithm of the product through first order in $1/p$
is the sum of the two one-list logarithms up to
$O(K^2\sum_{p>P}p^{-2})$. This proves the joint estimate
$R(b)R(b')+O_A((\ln B)/\sqrt B)$ and hence (6).

## 3. A finite prime model for (5)

Take $D=d$ in the first range of (5) and $D=\lceil100 B\rceil$
in the second. Thus $100B\le D\le d$ at all sufficiently large
scales. Keep $K=\lceil10D\rceil$ slots in each of $U_j,U_{j'}$,
with labels
$$
 x_{a,u,z,f}=t-a+2hr+uh+zG+L+f,
 \qquad a\in\{j,j'\},\quad u,z\in\{0,1\},\quad 1\le f\le K.
$$
Merge any identical arguments. Distinct arguments at the same
absolute offset are separated as in Section 2. The signs in $U_a$
are $-(-1)^{u+z}$ and the weight is $2^{-L-f}$.
At $Y=\exp(10D)$ use
$$
 V(x)=(t+zG)(F_P(x)-F_Y(x))-\mathbf1_{(x,\Pi)=1}
          +O(Nh+m+Xm/Y),\qquad
 F_Z(x)=\prod_{p\le Z,\ p\mid x}(1-1/p).                         \tag{7}
$$
Here $\Pi=\prod_{p\le P}p$. This follows from the
[proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
and the bound $O(m)$ on the number of prime divisors of $x$.
The factors at primes through $P$ are constant in $r$.
The total error in the phase, including truncation after $K$
using $V(x)\le x$, is at most
$$
 O\left(e^D X2^{-L}\left((Nh+m)/X+m/Y+2^{-K}\right)\right)
                         \ll e^{-4D},
$$
since $X2^{-L}\le2m e^{\sqrt B/4}$ and $Nh/X=X^{-.2+.1/\ln2+o(1)}$.

On any progression $r=r_0+qn$ in $[N,2N)$ with at least $X^{.06}$
terms, keep the data for primes dividing $2hq$ fixed, and at
every other prime $p\le Y$ take $n\bmod p$ independently uniformly.
The mean of any function of the divisibility data bounded by one
differs from this model by $O(e^{-3D})$.

For detail, follow the [finite-model expansion](paired-interior.md#2-the-finite-prime-model).
Group the primes by
$Y^{2^{-l-1}}<p\le Y^{2^{-l}}$, down to $P$. In each group the
expected count of primes hitting a label is $O(D)$ by Mertens'
theorem. A prime state is blank or specifies one residue hitting
one or more labels. Expand its point mass as that at blank plus
the difference of the actual and blank point masses. Keep products
through $R=\lceil C_1D\rceil$ differences per group, with $C_1$
large absolute. If $b_l$ primes in a group have nonblank states,
the discarded mass in total variation is at most
$E_l=3^{R+1}\binom{b_l}{R+1}$, by bounding the retained terms
and the original mass when $b_l>R$. The total error is bounded by
$\prod_l(1+E_l)-1$. Its model expectation is $O(e^{-4D})$ by
independence and $\mathbb E E_l\le (O(D)/(R+1))^{R+1}$, since
there are $O(B)$ groups.

Both this positive error bound and the expansion against the test
function use single-residue prescriptions with total absolute
coefficients and individual moduli at most
$$
 \prod_l(1+C_2 D Y^{2^{-l}})^{R+1}
       \le \exp(O(D^2))\le X^{.005}.
$$
Indeed in every nonempty group $\ln(Y^{2^{-l}})\ge\ln P$,
which absorbs $\ln(C_2D)$ up to a constant. Choose $c_0$ small
after $C_1$. Each prescription's rounding cost is at most the
reciprocal of the progression length, proving the comparison.

We may omit the twist in proving (5) on these progressions.
To restore it on the original progression of length $M\ge X^{.4}$,
write $\xi r=\xi_0+\alpha n$. If $\|l\alpha\|\ge X^{-.1}$ for
every $1\le l\le X^{.005}$, each prescription against the twist
costs $O(X^{.1}/M)$ by a geometric sum, besides the preceding
untwisted error bound. Otherwise write $\alpha=b_0/l+\tau$,
$|\tau|<X^{-.1}/l$ at one such denominator. Partition the $n$
interval into lengths between $X^{.08}$ and $2X^{.08}$ up to
rounding, then into classes modulo $l$. Each resulting progression
has at least $X^{.06}$ terms. The twist is constant up to
$O(X^{-.02})$ there. Apply the untwisted bound on each and average.

## 4. A band of primes in the earlier list

In the model of Section 3, the first
$$
                         J=\min(s,\lfloor w/10\rfloor)
$$
slots in the earlier list $U_j$ have no overlap with the later
list $U_{j'}$. Use just the $J$ labels with $u=z=0$ at these
slots. Consider primes in
$$
                  [m e^{.75w},m e^{.80w}].
$$
Remove primes dividing $2hq$ or a nonzero difference between any
two of the $O(D)$ distinct arguments, retaining their hits as
conditioning data. These integers together have logarithmic size
$O(mD^2)$, so the removed reciprocal sum is
$O(D^2e^{-.75w})=O(e^{-.6w})$. For this last bound either
$D\ll B$ and $w\ge\sqrt B$, or $D^2\ll m$ and $w\ge100B$.

At each retained prime all label hits are mutually exclusive with
probability $1/p$ each. Replace them by independent Bernoulli
variables of parameter $1/p$ per label. The total error on bounded
tests is $O(D^2\sum_{p\ge m e^{.75w}}p^{-2})=O(e^{-.6w})$, by
counting double hits and comparing the masses of zero and one hit.
Condition on all data except these new hits at the $J$ selected
labels. The remaining variables are independent across labels.

At one selected label the fixed product of the factors $1-1/p$
in $F_Y$ is $\gg1/B$, except on a set of probability $O(e^{-m})$
for the collection. Indeed the factors through $P$ give $\gg1/B$,
there are $O(m)$ prime divisors of $2hq$, and outside these each
label has mean $O(B)$ further hits. The factorial moment of order
$m$ bounds the probability of more than $m$ further fixed hits by
$(O(B)/m)^m$, allowing the union bound. The product from $O(m)$
primes above $P$ is bounded below by an absolute constant.

The reciprocal sum over the retained band is
$$
 \ln\frac{B+.80w}{B+.75w}+O(1/(B+w)+e^{-.6w})
                         \asymp w/(B+w).
$$
Thus the conditional probability of exactly one remaining hit
at this label is $\gg w/(B+w)$. Given this event the prime has
weights proportional to $1/(p-1)$. By (7) the varying phase is,
up to a constant, $\pm A_f/p$ where
$$
 A_f=|b|2^{-L-f}t\,(\text{fixed product}),\qquad
                     e^{.1w}\le A_f/p\le p^{1/2}
$$
for large $m$. Indeed the lower bound uses $f\le w/10$,
$.2-(\ln 2)/10>.1$ and the factor $1/B$. The upper follows
from $.25w+\sqrt B/4+O(1)\le (B+.75w)/2$.

For completeness, the mean of $e(\pm A_f/p)$ on this event has
modulus at most $1-c$ with an absolute $c>0$. Split the band
into $O(w)$ dyadic pieces $[M,2M)$, allowing shortened end pieces.
For any fixed small $\eta>0$ an arc of length $\eta$ has preimage
in at most $O(A_f/M)$ intervals of length $O(\eta M^2/A_f)$,
by monotonicity and the derivative. Enlarge the intervals to this
common length with a suitable absolute multiplier, so it is
$\gg_\eta M^{1/2}$. The
[elementary upper sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
on intervals gives $O(\eta M/\ln M)$ primes in their union.
The implied constant is absolute for all sufficiently large $m$
at fixed $\eta$, since each interval has logarithm at least
$(\ln M)/3$. Thus the weight in the arc is $O(\eta w/(B+w))$
before normalization. Choose $\eta$ so that each arc carries at
most half the normalized mass and project onto the direction of
the mean.

Averaging over the one-hit event and its complement therefore
saves a factor $1-cw/(B+w)$ per selected label. Multiply over the
$J$ labels and restore the errors. All additive errors are absorbed
in the right side of (5), decreasing $c$ if needed. This proves (5).

## 5. Summing the rows

If $w,w'\ge T\ge100B$, (5) gives the row bound
$$
                     O(1+d e^{-cT})
$$
by summing the geometric decay in $s$ up to $T$ and using the
constant bound $O(e^{-cT})$ thereafter. Apply Section 2 to
$f_j=e(b_jU_j+\xi_j r)$ with a maximizing choice in each row,
taking $T=C B$ with $C$ sufficiently large. This proves (1).

For $\sqrt B\le T\le100 B$ and $T\le w,w'\le100B$ the same
argument gives row bound
$$
            O\left(1+\frac BT+d\exp(-cT^2/(B+T))\right).
$$
The group with $w\ge100B$ contributes a separate
$O(1+d e^{-c'B})$ by the preceding argument. We can split the
supremum between these two ranges by adding the two bounds.
In particular (4) gives cancellation in mean square over $j$
for $\ln|b|\ge T$ if $T/\sqrt B\to\infty$, including a supremum
over the linear twist.

Finally fix $A\ge1$ and use (6) for the centered functions
$e(b_jU_j)-R(b_j)$ with $1\le|b_j|\le\exp(A\sqrt B)$. The row
sum is $O_A(\sqrt B+d(\ln B)/\sqrt B)$ since the remaining
$O_A(\sqrt B)$ nearby indices have bounded entries. By (4) this
bounds the sum of the squared suprema in (2) in this range.
At $b=0$ the difference is identically zero. For the larger
frequencies apply the uncentered results with $T=A\sqrt B$,
using also $R(b)\le e^{-2A^2/\lambda}$ there. After dividing
by $d$ and taking the upper limit, the remaining bound is
$O(e^{-c'' A^2})$. Let $A$ tend to infinity to finish (2).

The factor at exact cancellation in (3) is precisely the unknown
one in (2). The proof controls the other factors even for an
arbitrary common weight in (4), so it cannot rule out the value
one for that factor.

## 6. Including the ordinary first harmonic and exact cancellation

There is a sharper joint bound that includes $j=0$ at frequency
one. Put $v=1$, $J_0=\lceil B^2/\lambda\rceil$ and
$$
 F=\mathbb E_r e(F_0),\qquad
 M=e(u_0)M_0(1,0),\qquad \rho=R(1).
$$
Then
$$
 |F|^2+\frac{|M-\rho F|^2}{1-\rho^2}
 +\sum_{J_0\le j<d}\sup_{\substack{\exp(B^2)\le |b|\le e^d\\
                                   \xi\in\mathbb R}}
                   |M_j(b,\xi)|^2\le 1+o(1).                     \tag{8}
$$
In particular, for **only the actual intact comparisons**,
$$
 |M_0(1,0)|^2+
 \sum_{J_0\le j<d}\sup_{\xi\in\mathbb R}
                   |M_j(2^j,\xi)|^2\le 1+o(1).                 \tag{9}
$$
Indeed the first two terms in (8) sum to
$|M|^2+|F-\rho M|^2/(1-\rho^2)$. Under rationality $F=1$, so
(8) allows no positive limiting mass in the other terms.
The estimate does not force such mass.

### Correlations at the higher frequencies

For $j>j'$ in (5) and $B^2\le w\le d$ we can strengthen the
right side to
$$
 \left[C_3\left(\frac{\ln w}{w}\right)^{1/3}\right]^{4J}
                 +O\left(e^{-c B^{4/3}}\right),\qquad
                 J=\min(s,\lfloor w/10\rfloor).                 \tag{10}
$$
Here we allow any $|b'|\le e^d$, including $b'=0$. Take $D=d$
throughout Section 3. Use **all four** labels in each of the
first $J$ slots of $U_j$. At each such label hide the hits in
the union of complete dyadic intervals $(P_0,2P_0]$ contained in
$$
       [Z,e^{.8w}],\qquad Z=\exp(K_1 w^{2/3}(\ln w)^{1/3})
$$
for a sufficiently large absolute $K_1$. As before, remove primes
dividing $2hq$ or differences between distinct arguments. Their
number is $O(m D^2)$ and their reciprocal sum within this band
is $O(mD^2/Z)$. The replacement by independent Bernoulli variables
at the remaining primes costs $O(D^2/Z)$. All these errors are
$O(e^{-cB^{4/3}})$.

The probability of no hidden hit at one label is
$O((\ln w/w)^{1/3})$, by Mertens' product theorem. The probability
of more than $m$ hidden hits is $O(e^{-m})$ by the factorial
moment bound. Otherwise, when there is at least one hit, expose
the hit counts in all the dyadic intervals. From the highest
occupied interval choose one of its hits uniformly and expose all
other hits. Given this information, the hidden prime has weights
proportional to $1/(p-1)$ over the available primes of the
interval. This follows by taking the Bernoulli odds and using the
fixed hit count there. The choices are independent across labels.

The varying phase at this label is $\pm Q/p$ up to a constant.
As in Section 4, $Q$ equals $|b|2^{-L-f}(t+zG)$ times the
product of all the exposed factors in $F_Y$. Even over formal
arrays this product is $\gg 1/\ln Y$ by Mertens' theorem.
Hence, since $f\le w/10$ and $w\ge B^2$,
$$
                  e^{.9w}\le Q\le e^{1.1w}.
$$
Use [Yuta Suzuki, Lemma 7, p. 14](https://arxiv.org/pdf/1811.02556v2#page=14)
with parameter $18$. For $P_0<P'\le2P_0$ the bound is
$$
 \sum_{P_0<p\le P'}e(Q/p)
 \ll P_0\left((\ln Q)^{-18}+(P_0/Q)^{1/2}\right)(\ln Q)^5
 \ll P_0 w^{-13}.
$$
The required inequality
$\ln P_0\ge B(18)(\ln Q)^{2/3}(\ln\ln Q)^{1/3}$ follows from
the choice of $K_1$, and $P_0/Q\le e^{-.1w}$.
Partial summation with weight $1/(p-1)$ gives $O(w^{-13})$.
At most $O(mD^2+m)$ primes are unavailable, from the removals
and the already exposed hits in this interval. Their weight is
$o(w^{-13})$ since $P_0\ge Z$. The total available weight is
$\gg1/\ln P_0\gg1/w$ by the prime number theorem. Thus the
conditional mean has modulus $O(w^{-12})$.

Average over the counts, using the trivial bound on zero hits or
more than $m$ hits. Multiplication over the $4J$ labels and the
linear twist argument of Section 3 give (10). If $b'=0$ or $1$
and $j'=0$, the same proof applies with $s=j$.

### The enlarged family of functions

Use the functions $1$, $(e(U_0)-\rho)/\sqrt{1-\rho^2}$ and
$e(b_jU_j+\xi_jr)$ at $J_0\le j<d$, choosing the latter to maximize
each term of (8). By the one-point estimate the first two have
squared norms $1+o(1)$ and inner product $o(1)$. Every higher
index has inner product $O(e^{-c B^{4/3}})$ with each of those
two by (10), since $j\ge J_0$ and $\ln|b_j|\ge B^2$.
The remaining off-diagonal absolute row sums are $o(1)$ by (10).
Indeed up to distance $\lfloor B^2/10\rfloor$ the main terms sum
as a geometric series of ratio $O((\ln B/B^2)^{4/3})$, and beyond
this distance each is $O(e^{-c B^2})$. All errors still tend to
zero after multiplication by $d$. Apply the row bound of Section 2
against $e(F_0)$ and use (4). This proves (8).

## 7. Conditional estimates on the intact comparisons

The bound (9) survives after supplying information about the prime
factors on both sides of the common cutoff. For each
$u,z\in\{0,1\}$ use inputs
$$
                  t+2hr+uh+zG+L+f .
$$
Let $\mathcal P$ record divisibility by every prime through
$\exp(10d)$ when $1\le f\le\lceil10d\rceil$, and through
$\exp(B^{4/3})$ when $1-d\le f\le0$. By (7) and the tail estimate
there, $\mathcal P$ determines $U_0$ up to $O(e^{-4d})$.
Write $M_{j|\mathcal P}(b,\xi)$ for the comparison in Section 1
with conditional expectation given this record.

For every $v$ we have
$$
 \sum_{j\in\{0\}\cup[J_0,d)}
 \sup_{\xi\in\mathbb R}\mathbb E_{\mathcal P}
     \sup_{b\in\mathcal B_j}|M_{j|\mathcal P}(b,\xi)|^2
                         \le 1+o(1),                             \tag{11}
$$
where
$$
 \mathcal B_0=\{b\in\mathbb Z:|b|\le e^d\},\qquad
 \mathcal B_j=\{b\in\mathbb Z:e^{B^2}\le|b|\le e^d\}
                                 \quad(j\ge J_0).
$$
Thus the linear twist may be chosen separately per index and
the omitted twist separately on every record. In particular
$$
 \mathbb E_{\mathcal P}|\mathbb E_r(e(A_0)\mid\mathcal P)|^2+
 \sum_{J_0\le j<d}
 \mathbb E_{\mathcal P}|\mathbb E_r(e(2^j A_j)\mid\mathcal P)|^2
                            \le 1+o(1).                          \tag{12}
$$
If $S$ is rational then $e(A_0)=e(U_0-u_0)$, so the first term
in (12) is $1-o(1)$.

### Proof

Choose $b_j=b_j(\mathcal P)\in\mathcal B_j$ and fixed $\xi_j$
arbitrarily. Let
$$
                 f_j=e(b_j U_j+\xi_jr).
$$
For $j>j'$ among the indices in (11) and arbitrary complex
$g$ determined by the record with $|g|\le1$, the following version
of (10) will suffice.
$$
 |\mathbb E_r g f_j\overline{f_{j'}}|
   \le h_{j-j'}\mathbb E_r |g|+O(e^{-cB^{4/3}}),\qquad
 h_s=\left[C_4\left(\frac{\ln B}{B^2}\right)^{4/3}\right]^{
                                \min(s,\lfloor B^2/10\rfloor)}. \tag{13}
$$
In fact take the full array of inputs with $1-d\le f\le\lceil10d\rceil$
in the model of Section 3 with $D=d$. This still has $O(d)$ labels.
All approximations there are uniform for record-dependent choices
of $b_j,b_{j'}$ since their magnitudes are bounded by $e^d$.

In that model make the independent Bernoulli replacement for all
primes above $\exp(B^{4/3})$ up to $\exp(10d)$, except divisors
of $2hq$ or of differences of distinct arguments. The replacement
costs $O(d^2\exp(-B^{4/3}))$. This choice precedes the choice
of the hidden band. Now condition on $\mathcal P$ and the data
at the excepted primes. The first $J$ slots hidden in Section 6
have absolute offsets $f\le0$ since $J\le j-j'\le j$.
Their hidden band lies strictly above $\exp(B^{4/3})$, even
at $w=B^2$. Thus the hit variables to be hidden are still mutually
independent with unchanged laws, although the choice of band
now depends on $\mathcal P$. The bound in Section 6 holds for
each such conditioning. Its main term is at most $h_{j-j'}$.
After averaging we get that main bound times the model expectation
of $|g|$. Transfer both expectations using Section 3 and the
Bernoulli replacement error. This proves (13) without linear twists
on every progression used in Section 3. For the linear twist, the
minor-frequency estimate there absorbs the whole sum in the error.
In the other case average the bounds on the subprogressions,
which restores the original $\mathbb E_r|g|$.

Put $W=e(vF_0)$ and $z_j=\mathbb E_r(W f_j\mid\mathcal P)$.
By (4) the conditional comparison has modulus $|z_j|$.
For $S_1=\sum_j\mathbb E_r|z_j|^2$ we have
$$
 S_1^2=\left|\mathbb E_r W\sum_j\overline{z_j}f_j\right|^2
       \le \mathbb E_r\left|\sum_j\overline{z_j}f_j\right|^2
       \le (1+o(1))S_1+o(1).
$$
Indeed the diagonal is $S_1$. For the other terms use (13) with
$g=\overline{z_j}z_{j'}$, then
$2|z_jz_{j'}|\le |z_j|^2+|z_{j'}|^2$ and
$\sum_{s=1}^d h_s=o(1)$. The accumulated additive error is
$O(d^2 e^{-cB^{4/3}})=o(1)$. Thus $S_1\le1+o(1)$, giving (11)
upon maximizing, and (12) follows by taking $b_j=2^j$, $v=1$.

One consequence concerns the conditional distribution of the
actual comparison itself at these dyadic multipliers. For $j$
uniform on $[J_0,d)$ the mean over $j$ and $\mathcal P$ of the
circle discrepancy of $2^j A_j$ given $\mathcal P$ is
$O((\ln m)m^{-1/4})$. Indeed use the Erdős–Turán inequality
through harmonic $d$. For each $1\le v\le d$ choose $b_j=2^jv$
in (11) for $j\ge J_0$. The mean absolute conditional bias at
that harmonic is $O(d^{-1/2})$ by Cauchy–Schwarz.

## 8. Shortening just the remote list at a single start

Equivalently, for fixed $t$ as in Section 1, set
$$
       T_j(r)=D_{L-j}^t(2r)-D_m^t(i)\qquad (0\le j<d).
$$
Equation (12) holds with $T_j$ in place of $2^j A_j$ everywhere.
Indeed shifting forward $j$ slots and deleting the integral
contributions gives
$$
  2^j A_j\equiv D_{L-j}^t(2r)-D_{m-j}^t(i)
                   =T_j+D_m^t(i)-D_{m-j}^t(i)\pmod 1.
$$
The last two terms are independent of $r$. This also preserves
circle discrepancy when it is taken over all arcs. Hence the mean
conditional discrepancy of the ordinary comparison $T_j$ for
$J_0\le j<d$ is $O((\ln m)m^{-1/4})$, with the same record that
determines the omitted phase at length $L$ to $O(e^{-4d})$.
Under rationality that record does not determine the omitted
phase at the shorter length to the same accuracy. In particular
one cannot extrapolate the discrepancy estimate to $j=0$.
