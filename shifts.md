# A one-sided multiplicity condition for eleven columns

The [eleven-column test](eleven-test.md) now follows without a label multiplicity assumption.

Use the notation and $H=\exp(\sigma(\ln K)^{1/9})$ of
[the conditional nine-column adjustment](eleven.md).
Here take all prime endpoints $e=p$ or $2p$ in
$$
                   2.002K<e<2.998K
$$
and count the multiplicities of $L_e=W(e-K-1)$ on this full
set. Call $e$ heavy if that multiplicity exceeds $H$.
We impose **no multiplicity hypothesis on the right labels**.

**Theorem.** Put $V=\ln\ln K$ and $Q=\exp(C V^2\ln V)$ for
a sufficiently large absolute $C$. If the number of heavy
endpoints is at most $K/Q$, then for
every integer $|z|\le0.99K$, for all sufficiently large $K$,
one can adjust by $z$ modulo $M$ on at most nine signed columns,
avoiding two prescribed positions. All endpoint indices lie in
$[2.002K-1,2.998K+1]$. No current parity is imposed here.

Thus the [two-position approximation](folded-pair.md)
gives an eleven-column midpoint solution if the indicated
condition holds at a depth in one of its sufficiently large
fixed-endpoint intervals, choosing parity at the end as detailed below. A failure
to get eleven columns at all large depths
under irrationality would force many repeated **left** labels
at each depth in those intervals. The theorem does not exclude those
repetitions.

The main idea is that a repeated right label at a prime endpoint
gives two copies of the preceding label for the *next*, usually
composite, endpoint. We use that endpoint as a free adjustment.
An estimate for almost all differences of two primes is given
in Section 3 to make the rate of the exceptional set explicit.

[A three-color restriction](colors.md) constrains which repetitions
can occur together if an adjustment fails.

## 1. A supply of free adjustments

We may assume $0\le z\le0.99K$ by reversing signs. Retain
endpoints with the three physical columns
$$
       e-K-1,\qquad e-K,\qquad e-K+1
$$
all allowed and having even current entries, and discard
overlapping triples. This costs $O(K(\ln\ln K)^2/(\ln K)^2)$
endpoints. Indeed the [original sieve argument](halfway.md#3-exact-small-adjustments)
works also with $K-1$ in place of $K,K+1$. For overlaps we
have two prime forms $p,p\pm2$ or $p,2p\pm1$, up to bounded
exceptions. These have the same upper bound.

Use prime representations (2) from [the earlier note](eleven.md)
in the smaller endpoint window $(2.03K,2.97K)$. We may require
that for every endpoint $e$ of these triples,
$$
                             a_{e+1}\le K/10 .               \tag{1}
$$
Indeed choose fixed disjoint finite lists of primes $>3$, one
per role, with product of $(1-1/p')$ below $1/20$ on each
list. For the prime $p_i$ of role $i$ impose $b_i p_i+1=0$
modulo its list, where $b_i=1$ or $2$ is the endpoint type.
This enforces (1) since $e+1<3K$. The other two prime variables
can be made nonzero modulo each imposed prime while satisfying
the signed-sum equation, since at most two classes of one free
variable are excluded. Hence we may impose fixed classes modulo
the full product on all variables, compatible with that equation
and reduced. Apply [the same three-form theorem](https://arxiv.org/pdf/math/0606088#page=10)
after restricting the two free variables to those classes.
The coefficients remain fixed, the area remains $\gg K^2$,
and at primes dividing the modulus all forms are nonzero.
At every other prime the original local conditions are unchanged.
The finitely many sign patterns, endpoint types and residue
choices allow uniform constants. Thus there are
$\gg K^2/(\ln K)^3$ triples for one choice of roles, even after
the initial discards by (3) of [the earlier note](eleven.md).

Suppose a nine-column correction is impossible. We may delete
all triples using a heavy left endpoint, at cost
$O(K^2/Q)$. By the proposition of the earlier
note, all but $O(K^2/H)$ of the remaining triples have at least
two heavy right endpoints, using right multiplicities on the
retained smaller window. By its second moment bound (3),
there are then $\gg K/\ln K$ distinct such endpoints $e$
satisfying (1).

For each of them the residue $w_e=a_{e+1}$ is available using
three columns. Use $W(e-K+1)$ and subtract two copies of $R_e$.
These can be chosen on distinct right columns away from any
bounded list of positions, since the multiplicity is above $H$.
The first column is disjoint from every retained left and right
column. This uses
$W(e-K+1)-2W(e-K)\equiv a_{e+1}\pmod M$.

## 2. Completing a ternary adjustment

Outside $O(K/(\ln K)^4)$ exceptional positive
integers $n\le 3K$, each value of $\varphi(n)$ occurs at most
$\exp(O(V^2\ln V))$ times among the remaining integers. Here is an
elementary proof. With $\Omega$ counting prime factors with
multiplicity, we have
$$
   \sum_{m\le3K}\frac{(3/2)^{\Omega(m)}}m
      \le\prod_{p\le3K}(1-3/(2p))^{-1}
      \ll(\ln K)^{3/2}.
$$
Thus we may insist that $\Omega(n)\le 30V$ and
$\Omega(p-1)\le30V$ for every $p\mid n$, by summing the
reciprocal weights of violations and counting multiples
($1/p\le1/(p-1)$). Then $\Omega(\varphi(n))=O(V^2)$. For
fixed $\varphi(n)$, write it as a product of $m\le30V$ factors
$p-1$ for the distinct primes $p\mid n$ and a final factor
$\prod_{p\mid n}p^{v_p(n)-1}$. There are at most
$(m+1)^{O(V^2)}$ ordered factorizations for a given $m$,
by allocating each prime factor with repetition to a bin.
They determine $n$ by multiplying the final factor by the
product of the other factors each increased by one. This proves
the claimed multiplicity bound.

Apply this to $e+1$. Thus among our free adjustments we have
$\gg K/\ln K$ choices with multiplicity per $w_e$ at most
$\exp(O(V^2\ln V))$. Take $C$ large enough that
this multiplicity bound is at most $Q^{1/100}$. By Section 3,
outside $O(KQ^{-1/40})$ even exceptions $h$, each
$|h|\le1.98K$ has at least $KQ^{-1/4}$ representations
$$
                 h=p_1-p_2
$$
using prime endpoints $f=b_1p_1,g=b_2p_2$ from the full window.
Indeed for $|h|\le0.8K$ take both prime intervals
$(2.002K,2.998K)$. For $0.8K<h\le1.98K$ take this first
interval and $(1.001K,1.499K)$ as the second, reversing them
for negative differences of this size. The overlap length
after translation is always $\gg K$.

For $h=2(z-w_e)$ these exceptions, including $h=0$, cost only
$O(KQ^{-1/40}\exp(O(V^2\ln V)))=o(K/\ln K)$ choices of $e$.
The complementary primes are now chosen on the **full** window,
without the initial discards and without current parity. For each
remaining $e$ omit the endpoints $f,g$ that are heavy on the
left. This costs at most $O(K/Q)$ pairs for this
$e$, since either prime determines the other. Omit also choices
for which the five columns
$$
            e-K+1,\quad f-K-1,\quad f-K,\quad g-K-1,\quad g-K
$$
are not distinct or hit the two prescribed positions. This costs
$O(1)$ per $e$. Indeed $e-K+1$ was allowed by construction.
For the overlap between $f,g$, the only issue is $|f-g|\le1$.
For the same endpoint type this is impossible for nonzero even
$h$, and for different types the equation $p_1-p_2=h$ then
leaves $O(1)$ choices.

There remain $\gg K^2 Q^{-1/4}/\ln K$ ordered triples $(e,f,g)$.
Color all allowed physical columns independently with five colors
and keep a choice where at least a fraction $5^{-5}$ of triples
use the five indicated colors in order. For the surviving triples
let $s=-L_f+L_g$. The residues $s$ for which $2s$ cannot be
realized by four distinct columns from the two corresponding
left pools number at most $M/H^4$, by Section 1 of
[the earlier note](eleven.md). Indeed from each such residue
choose a representative pair. Each physical column occurs in
$O(K)$ chosen pairs. For each such residue the pairs intersect
pairwise and thus form a star, yielding at most $H$ pairs by
left lightness. A pair determines $w_e=z-(p_1-p_2)/2$, so the
total number of lost triples is at most
$$
              (M/H^3)\exp(O(V^2\ln V))=o(K^2Q^{-1/4}/\ln K).
$$
Here the endpoint types are determined by the prime ranges,
or can be fixed in advance at bounded cost.

For a surviving usable triple, take the four columns for $2s$
and the two right columns for $R_f-R_g$, giving $z-w_e$.
Their colors avoid one another and the column at $e-K+1$.
Now choose the two copies of $R_e$ avoiding these seven positions
and the prescribed ones. This is the desired nine-column
adjustment.

For the midpoint application, start with the two fixed endpoints
of [the folded pair](folded-pair.md#4-returning-to-the-original-columns).
Choose $K$ from the interval there and apply this adjustment
to its fixed residual, using the initial two positions as the
prescribed ones. Vary the depth $K'$ within that interval
with $|K'-K|\le0.0001K$, retaining a length $\gg K$ subinterval.
Keep every endpoint $v$ fixed and use column $v-K'$.
The new endpoints remain in $[2K'+3,3K'+2]$ and their labels
are unchanged because only the final $\log_2 M$ entries matter.
The original two endpoints already satisfy the column condition
throughout. Exactly one current entry can be made odd by the
[same fixed-support sieve](dilated-split.md#4-adjacent-depths-with-exactly-the-same-vector)
used for consecutive tests. All eleven or fewer endpoints are
distinct, so this gives the asserted midpoint consequence.

## 3. Differences of primes on proportional intervals

We supply the almost-all estimate used above. Write
$Q=\exp(C V^2\ln V)$ as before. For fixed intervals $I,J$ with
endpoints comparable to $K$ and lengths $O(K)$, exclude
$O(KQ^{-1/40})$ even integers $h=O(K)$. Every remaining $h$
with $|I\cap(J+h)|\gg K$ has at least $KQ^{-1/4}$
representations $h=p_1-p_2$ by primes in $I,J$.
Here the fixed constants in the interval and overlap conditions
are uniform. It suffices to consider $h\ne0$.

The following is the circle method for two primes. We include
the treatment of a possible exceptional zero, since a saving of
every fixed power of $\ln K$ by itself would not absorb the
multiplicity bound from Section 2. Write $e(t)=\exp(2\pi i t)$
in this section.

### 3.1. The one possible exceptional character

By the zero-free region at the start of
[Thorner and Zaman](https://arxiv.org/pdf/2108.10878v2#page=1),
among primitive characters of conductors at most $Q^2$ there is
at most one with a real zero
$\beta\ge 1-1/(70\ln Q)$. Indeed two would induce such zeros
modulo the least common multiple, at most $Q^4$, in the stated
zero-free region. If present write $\chi$ for this primitive real
character and $D$ for its conductor. For $q\le Q^2$ and a
reduced class $u\bmod q$, uniformly for $x\asymp K$ we have
$$
 \sum_{\substack{p\le x\\p\equiv u\bmod q}}\ln p
  =\frac1{\varphi(q)}
   \left(x-\mathbf1_{D\mid q}\chi(u)x^\beta/\beta\right)
    + O(K\exp(-(\ln K)^{1/2})),                           \tag{2}
$$
with the secondary term omitted if no such character exists.
This follows from Corollary 1.4 there with interval length $x$.
Its main term is at least $x^{1-o(1)}$ by (1.2) and (1.7)
there, using $1-\beta_1\gg q^{-1/2}$ for any exceptional
zero. The error exponent has magnitude
$\gg(\ln K)^{3/5}/(\ln\ln K)^{1/5}$. Any secondary zero
farther than $1/(70\ln Q)$ from one contributes less than the
displayed error. The case $q=1$ follows by using the odd
class modulo two.

If $D\le Q^{1/10}$, use the positive prime weights
$$
      w(p)=(1-\chi(p)p^{\beta-1})^{-1}.
$$
In the absence of such a small exceptional conductor, use
$w(p)=1$. The weights are $O(Q^{1/20})$ by $1-\beta\gg D^{-1/2}$.
For $A=I,J$, set
$$
      S_A(\alpha)=\sum_{p\in A}w(p)(\ln p)e(\alpha p),
       \qquad U_A(t)=\int_A e(tu)\,du .
$$
Define major arcs $|\alpha-a/q|\le Q/K$ on the circle for
$q\le Q$, $(a,q)=1$. They are disjoint for large $K$.
When $D$ is small, (2) on classes modulo $[q,D]\le Q^2$
and partial summation on $A$ give
$$
        S_A(a/q+t)=\frac{\mu(q)}{\varphi(q)}U_A(t)
                                    +O(K Q^{-20}).          \tag{3}
$$
Indeed on each reduced class the weight cancels the density
$1-\chi(u)x^{\beta-1}$ exactly. The weight for either fixed
character sign is monotone on the interval and bounded by
$O(Q^{1/20})$. The variation cost including $e(tx)$ is
$O(Q^{1+1/20})$, and summing over at most $Q^2$ classes is
absorbed by the error in (2). Reduction onto the units modulo
$q$ has equally sized fibers, giving the Ramanujan sum $\mu(q)$.

If $w=1$, (3) holds with the additional term
$$
   -\mathbf1_{D\mid q}
    \frac{\sum_{r\bmod q}^{*}\chi(r)e(ar/q)}{\varphi(q)}
       \int_A x^{\beta-1}e(tx)\,dx                         \tag{4}
$$
only when $D>Q^{1/10}$ exists. The star restricts to units.
The numerator is bounded by $\sqrt D$. Indeed remove the
condition of coprimality with $q/D$ by Möbius inversion. For
a divisor $b\mid q/D$ coprime to $D$, the sum on multiples
of $b$ is zero unless $q/b=D$ by summing complete periods of
$\chi$, and terms with $(b,D)>1$ vanish. The remaining primitive
Gauss sum has magnitude $\sqrt D$.

### 3.2. Mean-square errors

On any major arc the integrals in (3) and (4) are
$O(K/(1+K|t|))$ by integration by parts. Thus replacing
$S_I\overline{S_J}$ on all the major arcs by
$\mu(q)^2 U_I(t)\overline{U_J(t)}/\varphi(q)^2$
costs squared $L^2$ error
$$
 \ll K^3 Q^{-10}
   + K^3 D^2\sum_{\substack{q\le Q\\D\mid q}}\varphi(q)^{-3}
 \ll K^3 Q^{-1/15}.                                       \tag{5}
$$
The second term applies only for $D>Q^{1/10}$. Indeed
there are $\varphi(q)$ arcs per denominator and
$\int_{\mathbb R}(K/(1+K|t|))^4dt\ll K^3$.
For the last estimate use $q/\varphi(q)\ll\ln(2q)$.

On minor arcs, if $w=1$, the standard
[Vaughan bound for exponential sums over primes](https://people.dmi.unipr.it/alessandro.zaccagnini/psfiles/didattica/circle.pdf#page=11)
gives $S_I(\alpha)\ll KQ^{-1/2}(\ln K)^4$.
In detail it bounds unweighted log-prime sums up to $x\asymp K$
by
$$
   O\big((Kq^{-1/2}+K^{4/5}+(Kq)^{1/2})(\ln K)^4\big)
$$
when $|\alpha-a/q|\le q^{-2}$ for a reduced approximation.
Dirichlet approximation with denominators through
$\lceil K/Q\rceil$ gives $q>Q$ by the definition of the arcs.

For $D\le Q^{1/10}$ split $w(p)$ as $w_0(p)+\chi(p)w_1(p)$,
using the half sum and half difference of the weights at the
two signs. Their suprema and total variations are $O(Q^{1/20})$.
Expand $\chi$ in additive characters modulo $D$, with sum of
absolute Fourier coefficients at most $\sqrt D$ by Parseval.
For each translated phase $\alpha+r/D$, Dirichlet approximation
as before gives $q>Q/D$, since a smaller denominator would put
$\alpha$ on a major arc. Hence partial summation gives
$S_I(\alpha)\ll KQ^{-1/3}$, since
$-9/20+1/20+1/20<-1/3$. Also
$\int_0^1|S_J(\alpha)|^2d\alpha\ll K Q^{1/10}(\ln K)^2$
by orthogonality. In either case the minor arcs therefore
contribute less than the bound (5) to the squared error.

### 3.3. Recovering the counts

By Bessel's inequality, outside $O(KQ^{-1/30})$ exceptional
integers $h$, the Fourier coefficient at $h$ of
$S_I\overline{S_J}$ equals
$$
 |I\cap(J+h)|
          \sum_{q\le Q}\frac{\mu(q)^2c_q(h)}{\varphi(q)^2}
                          +O(KQ^{-1/60}),                  \tag{6}
$$
where $c_q(h)=\sum_{r\bmod q}^*e(rh/q)$. In fact (5) accounts
for the exceptional set at error threshold $KQ^{-1/60}$.
Extending each $t$ integral to $\mathbb R$ gives the overlap
length by Fourier inversion and costs in total
$O((K/Q)\sum_{q\le Q}1/\varphi(q))\ll (K/Q)(\ln Q)^2$.

For $h\ne0$ the completed series in (6) is absolutely convergent.
For $h$ even its product is bounded below by
$2\prod_{p>2}(1-(p-1)^{-2})>0$. To bound the discarded tails use
$|c_q(h)|\le(q,h)$ for squarefree $q$. Summing over
$0<|h|\ll K$ gives a total absolute tail
$$
 \ll K\sum_{q>Q}\frac{\tau(q)}{\varphi(q)^2}
             \ll K Q^{-1+o(1)},
$$
by summing multiples of divisors of $q$, where $\tau$ is the
divisor function. Thus a further $O(KQ^{-1/2})$ exceptions
suffice for a fixed positive lower bound on the truncated series.

For the remaining even $h$ with overlap $\gg K$, the weighted
count is $\gg K$. Each individual weight including the logarithms
is $O(Q^{1/10}(\ln K)^2)$, proving the asserted estimate.
