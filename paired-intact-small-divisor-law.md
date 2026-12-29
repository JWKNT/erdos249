# A Poisson law for deleting small proper divisors

Keep all prime powers and every divisor supported on the
sieving primes. Of the remaining proper divisors, delete
**all** those through $m\exp(c\sqrt{\ln m})$ at every
occurrence, where $c\ge0$ is fixed and $m$ is the bit
length. The change of the remote list has independent
increments in the limit. The clock is
$$
                   \tau(c)=\frac{2e^{-\gamma_E}}{\ln2}\,c^2
$$
with Euler's constant $\gamma_E$. At time $\tau$ the change
modulo one has mass $e^{-\tau}$ at zero and the rest uniform.
The limiting process is independent of the true omission.

This uses the original odd pairing at every legal gap and
step. The arithmetic here is at the **small divisor** end
of the actual finite lists, in the first $O(\ln m)$ slots.
The true omission changes by at most $X^{-1+o(1)}$ if we
make the same deletions there. We give a bound on both intact
gains using the measured response to these deterministic
cutoffs. It does not force a positive intact gain.

## 1. Statements

Use [Disjoint](paired-disjoint.md) with $m=1+\lfloor\log_2 X\rfloor$,
$B=\ln m$, $b=\ln2$, $T=\sqrt B$, $P=m/10$,
$\Pi=\prod_{p\le P}p$, $h=2p_*\Pi$, $H=2h$ and $N=\lfloor X^{.8}\rfloor$.
Take the consecutive starting scan $t\in I$ and the original
$N$ uniform rows $N\le r<2N$. Put
$$
   V(n)=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),
       \qquad D_j(x)=\Delta_h\Delta_G
                    \sum_{a=1}^j2^{-a}V(x+a).
$$

At every remote input in $D_L$ drop the terms with
$d\le m e^{cT}$ for which $d$ has a prime factor above $P$
and is not a prime power. Write $D_L^c$ for the result. Define
$$
 \begin{aligned}
 Z_c&=(D_L-D_L^c)(t+Hr),\\
 A_i&=D_L(t+Hr)-D_m(t+ih),\\
 Y_i&=D_\infty(t+Hr)-D_\infty(t+ih),\qquad U_i=A_i-Y_i
                 \quad(i=0,1).
 \end{aligned}
$$
Here $e(x)=\exp(2\pi\mathrm i x)$. Use the taper and notation
of [Two Edges](paired-intact-two-edges.md), so $\bar F$ is a
central tapered mean and $[F]_\omega$ the weighted mean there.

Fix $0=c_0<c_1<\cdots<c_d=C$ independently of $X$. Give a
record $\mathcal R$ consisting of

* $r$ modulo any prescribed $P$-smooth $D\le X^{.7}$, enlarged
  by taking the least common multiple with
  $D_0=\prod_{p\le e^{(C+1)T}}p^{1+\lfloor (C+1)T/\ln p\rfloor}$,
* all divisibilities by primes through $m^6$ in the four
  remote columns at slots $L+1,\ldots,L+\lceil10B\rceil$.

**Theorem.** We have $\mathbb E_{t,r}|e(Z_0)-1|=o(1)$.
For fixed integers $k_j$ put $W_j=Z_{c_j}-Z_{c_{j-1}}$,
$\Delta_j=\tau(c_j)-\tau(c_{j-1})$. Then
$$
 \boxed{\displaystyle
 \mathbb E_{t\in I}\sup_{|g|\le1}\left|
 \mathbb E_r g(\mathcal R)
 \left(e\left(\sum_j k_j W_j\right)-
          \exp\left(-\sum_{j:k_j\ne0}\Delta_j\right)\right)
 \right|=o(1).}                                                  \tag{1}
$$
The functions can vary with $t$. All errors are uniform in
the legal gap and step. In particular for each such pair we
can use the central taper in (1), since its normalized density
is bounded. These are the finite dimensional Fourier coefficients
of independent increments with Poisson numbers of uniform
circle jumps, with elapsed times $\Delta_j$.

Both $e(U_i)$ are functions of this record to uniform $o(1)$,
as in [Many Cofactors §4](paired-intact-many-cofactors.md).
Indeed for recorded slots use
$V(n)=nF_P(n)(1-\prod_{p>P,\ p\mid n}(1-1/p))-\chi(n)$
from [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Freeze $n$ in the size factor at $r=0$, use that $\Pi\mid H$
and ignore primes above $m^6$. The cost including all later
slots is
$$
 O\left(X2^{-L}\left(NH/X+m^{-5}+2^{-10B}\right)\right)=o(1).
$$
Reference terms are constant in $r$. If we apply the deletions
also to the omitted remote terms the change is bounded by
$O(2^{-L}(me^{CT})^2)=X^{-1+o(1)}$, even summing trivially
over all possible small divisors.

## 2. The smooth parts in a short interval

Let $S(n)=\prod_{p\le P}p^{v_p(n)}$ and put
$w_f(n)=(f-\ln S(n))_+$. For each fixed $0<c\le C$,
$f=cT$, each fixed row and each column $\sigma=uh+vG$,
$u,v\in\{0,1\}$, take $n=t+Hr+\sigma+a$ with $1\le a\le6B+1$.
Uniformly in these parameters for fixed $c$,
$$
 \mathbb E_t w_f(n)=e^{-\gamma_E}c^2/2+o(1),\qquad
 \mathbb E_t w_f(n)w_f(n+l)=(e^{-\gamma_E}c^2/2)^2+o(1)
                   \quad(0<|l|\le10B).                         \tag{2}
$$
Indeed we can work in the uniform residue model modulo
$\Pi D_0=X^{.1/b+o(1)}$ at negligible error, since
$D_0=X^{o(1)}$ and the scan has length $\asymp X$. The
residues determine all small values of $S$ up to $10e^{CT}$,
distinguishing them from any larger values.
The first expectation in this model is
$$
  \prod_{p\le P}(1-1/p)\sum_{s\le e^f}\frac{f-\ln s}{s}
       \sim \frac{e^{-\gamma_E}}{B}\frac{f^2}{2}
$$
by Mertens' theorem. Likewise
$\Pr(S\le10e^{CT})=O(1/T)$ and $\Pr(S=1)=O(1/B)$.

For the pair, require first that neither number has a
prime factor in $(e^f,P]$. This event concerns separate
primes from those remaining and has probability
$$
 \prod_{e^f<p\le P}(1-2/p)
   \sim\left(\prod_{e^f<p\le P}(1-1/p)\right)^2\asymp 1/B.
$$
Under this condition omit primes through $10B$ from both
logarithms. This costs $O(f\ln B)$ in conditional expected
product by the Lipschitz bound and
$\sum_{p\le10B}(\ln p)/(p-1)=O(\ln B)$, hence $o(1)$
after weighting. For $10B<p\le e^f$ the valuations cannot
both be positive. Their joint law differs from two independent
copies in total variation by $O(p^{-2})$ since each marginal
is positive with probability $1/p$. Replacing all these pairs
costs $O(f^2\sum_{p>10B}p^{-2})$ conditionally, again $o(1)$
after weighting. Reinserting small primes for two independent
numbers at the same cost proves (2).

Since $\mathbb E w_f^2=O(T)$, summing the covariances proves
for any interval $J$ of slots in $[1,6B]$,
$$
 \frac1B\sum_{a\in J}
   \mathbf1_{S(n)\ge2}w_{cT}(n)
    =\frac{|J|}{B}\frac{e^{-\gamma_E}c^2}{2}+o_{L^1(t,r)}(1).
                                                                    \tag{3}
$$
The exclusion of $S=1$ costs only $O(T/B)$ in mean.
For $c=0$ this is immediate.

## 3. Separating early and late divisibilities

For large $m$, $me^{CT}<P^2$. Every deleted term thus
has $d=sp$ with exactly one prime $p>P$, to exponent one,
and $2\le s\le10e^{CT}$. At an occurrence, $(n/d,\Pi)=1$
forces $s=S(n)$. Conversely for this $s$ any prime
$$
                   P<p\le me^{cT}/s,\qquad p\mid n              \tag{4}
$$
gives a deleted proper divisor at cutoff $c$. Its contribution
to $Z_c$ is
$(-1)^{u+v}2^{-a}\varphi(s)(p-1)$.
Slots $a>6B$ cost $O(2^{-6B}(me^{CT})^2)=o(1)$ uniformly.

Fix $t$ and condition on $r$ modulo $D'=[D,D_0]$, with
brackets here denoting least common multiple. At all early
sites $1\le a\le6B$, this determines $S(n)$ or the fact
that it exceeds $10e^{CT}$, since $\Pi\mid H$. Call a site
active if $2\le S(n)\le10e^{CT}$. There are $O(T)$ active
sites in expectation over $t,r$, by §2.

Use the following model in each class. For each $P<p\le m^6$
other than $p_*$ choose $r\bmod p$ uniformly and independently.
Primes dividing $H$ are fixed. All early tests (4) and late
tests in the record have this joint law up to $o(1)$ in
total variation, uniformly in the class.

Indeed merge tested residues at each prime. Their summed
probabilities are $O(B)$ by Mertens' theorem. Every
intersection of up to $q=\lceil B^2\rceil$ distinct hits has
error $O(D'/N)$ by the Chinese remainder theorem, including
zero error for incompatible residues. For a function of
modulus at most one on the hit set, use its subset expansion
through degree $q-1$. Degree $j$ coefficients cost at most
$2^j$ by inclusion-exclusion. With $h'$ hits the error is
zero if $h'<q$ and otherwise bounded by
$2\cdot3^q\binom{h'}q$, since
$\binom{h'}j\le\binom{h'}q\binom qj$ for $j\le q$.
The total error in expectations is at most
$$
       (O(B))^q/q!+m^{O(q)}D'/N=o(1).
$$

We can now replace all early tests by independent Bernoulli
variables of means $1/p$, also independent of the late tests,
at $o(1)$ cost averaged over $t,r$.

* First ignore early primes through $mB^6$ in both models.
  Their total probability is $O((\ln B)/B)$ per active
  site, hence $o(1)$ on average.
* For larger primes, ignore on the early side any prime
  dividing a difference of two distinct site labels
  $\sigma+a$ among all the early and late sites.
  These differences are nonzero by disjointness, and
  the log of the product of their absolute values is
  $O(B^2m)$. The sum of reciprocals of such primes above
  $mB^6$ is $O(B^{-5})$, negligible even over $O(B)$ sites.
* Elsewhere the tested early residues are disjoint from
  each other and from the late residues. Keeping the joint
  late law, making the indicated replacements has total
  variation cost $O(B^2/p^2)$ per prime by comparing zero,
  single and multiple hits among the distinct residues.
  These errors sum to $o(1)$.

## 4. The first slots and the clock

At each active site the summed hit probability is $O(1/T)$
and through cutoff $c=0$ only $O(1/B)$. Thus the latter
cutoff is negligible in probability. Also we may restrict
the early calculation to
$$
                  B^{3/4}<a<B/b-B^{3/4}.
$$
Indeed the expected hits in the two boundary regions
$a\le B^{3/4}$ and $|a-B/b|\le B^{3/4}$ total
$O(B^{-1/4})$, by §2 and the independent model. Beyond
those regions each remaining hit contributes at most
$\exp(CT-bB^{3/4})$ in absolute value, and the expected
number through $6B$ is bounded.

For an interior active site and a nonzero fixed integer $k$,
uniformly on any subinterval $\mathcal J\subset(P,me^{CT}/s]$,
$$
 \sum_{p\in\mathcal J}\frac1p
       e\left(\frac{k(-1)^{u+v}\varphi(s)(p-1)}{2^a}\right)
                          =o(B^{-2}).                           \tag{5}
$$
In fact the reduced denominator $q$ is at least
$2^{B^{3/4}-O(T)}$ and at most $m\exp(-bB^{3/4})$.
For $P\le x\le me^{CT}$ the
[Vaughan bound used in Bootstrap](bootstrap.md)
for the logarithmically weighted sum through $x$ is
$$
             \ll (x/\sqrt q+\sqrt{xq}+x^{4/5})(\ln x)^4 .
$$
This saves arbitrary powers of $B$ relatively, giving (5)
by partial summation. Meanwhile Mertens' estimate gives
$$
       \sum_{P<p\le me^{cT}/s}\frac1p
          =\frac{w_{cT}(n)}{B}+O_C(1/B)                        \tag{6}
$$
on each active site, by expanding the log of the log and
clipping the main term at zero.

Conditional on the residue class and the late model, multiply
the Bernoulli factors for the early sites. The logarithm
obtained by adding their principal logarithms has total
quadratic error $O(B\sum_{p>P}p^{-2})=o(1)$.
For each band with $k_j\ne0$, (5) removes the oscillating
part and (6) evaluates the remaining negative mass.
The errors in (6) sum to $O_C(T/B)$ in mean. Thus this log is
$$
 -\frac1B\sum_{\sigma,a}\mathbf1_{S(n)\ge2}
     \sum_{j:k_j\ne0}(w_{c_jT}(n)-w_{c_{j-1}T}(n))
            +o_{L^1}(1)
       =-\sum_{j:k_j\ne0}\Delta_j+o_{L^1}(1)
$$
by (3), with four columns and $(1/b+o(1))B$ interior
slots. Exponentiation on the closed left half-plane is
Lipschitz. The estimates held with an arbitrary bounded
test of the residue and late data, which proves (1).

## 5. The intact gains and a bound across cutoffs

Write $F_{i,t}(v)=\mathbb E_r e(A_i-Z_c)$ for $v=\tau(c)$,
using the original reference. For any fixed finite set
$\mathcal V$ of nonnegative times, both **intact** gains
satisfy
$$
 \boxed{\displaystyle
 [g_i]_\omega\ \ge\ \frac{2.525}{2\pi}
     \overline{\max_{v\in\mathcal V}
     |F_{i,t}(v)-\rho e^{-v}|}-o(1).}                           \tag{7}
$$
Indeed $g_i=\mathbb E_r\Re(e(U_i)-e(A_i))$ and
$[g_i]_\omega\ge2.525\overline{\mathbb E_r\|Y_i\|}-o(1)$
by [Two Edges](paired-intact-two-edges.md). Replacing $A_i$
by $U_i$ changes any response by at most $2\pi\mathbb E_r\|Y_i\|$,
and on the latter list the responses are $\rho e^{-v}+o_{L^1}(1)$
by (1) and [Poisson](paired-poisson.md) with
$\rho=\exp(-1/(8b))$.

There is a simultaneous bound even when the observer
knows the record. Put
$$
   R(v)=\mathbb E[e(A_i-Z_c)\mid t,\mathcal R],
                    \qquad v=\tau(c).
$$
Take $v_j=\tau(c_j)$, $a_j=e^{-\Delta_j}$. Under either
uniform or centrally tapered sampling of $t$,
$$
 \boxed{\displaystyle
 \mathbb E\left(|R(0)|^2+
     \sum_{j=1}^d\frac{|R(v_j)-a_j R(v_{j-1})|^2}{1-a_j^2}
             \right)\le1+o(1).}                                 \tag{8}
$$
To see this, take the vectors $e(Z_{c_j})$ on the conditional
row space. By (1) their conditional Gram entries are
$\exp(-|v_j-v_l|)+o_{L^1}(1)$, since the supremum there
gives the mean absolute conditional error. Retain the first
vector and subtract $a_j$ times the previous original
vector from vector $j$, dividing the result by
$\sqrt{1-a_j^2}$. The new Gram matrix is the identity up
to $o_{L^1}(1)$ in operator norm by direct multiplication,
as the grid is fixed. Testing against the unit vector
$e(A_i)$ proves (8). The same proof works with any
unit-modulus target.

For a grid with consecutive spacings at least $h_0>0$,
the original Gram matrix has absolute row sums at most
$\coth(h_0/2)+o_{L^1}(1)$, so also
$$
     \sum_{j=0}^d\mathbb E|R(v_j)|^2\le\coth(h_0/2)+o(1).        \tag{9}
$$
For instance, with $h_0=1$, at most $2.164/\delta^2$
of the cutoffs can have $\mathbb E|R(v_j)|\ge\delta$
at any sufficiently large scale. This also bounds the
number of exceptions for the unconditioned row means,
simultaneously for both references since their moduli
agree. The size of the menu is arbitrary but fixed.

Under exact agreement $e(A_i)=e(U_i)$, one would have
$R(v_j)=e(U_i)e^{-v_j}+o_{L^1}(1)$ for every fixed grid.
This saturates (8) using the initial term alone. The
unresolved issue is to force a response incompatible with
that curve on the genuine arithmetic.
