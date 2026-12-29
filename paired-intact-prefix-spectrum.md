# The row Fourier spectrum of actual prefixes and their missing slots

At every start, gap and step there is a sharp threshold for
the number of row frequencies needed to approximate a complete
four-column suffix in the range of §2. If the actual prefix
ends at depth $j_0$, write $d=\ln(X2^{-j_0})$. The threshold is
$$
                  \exp\big((8/\ln2+o(1))d^2\big).
$$
It can be any fixed power $X^\lambda$ with $0<\lambda<.8$.
The same threshold holds when multiplying the negative suffix
unit by the true omission unit. This gives a test for positive
signed gain at the original frequency one using the spectrum
of a single uninterrupted actual prefix.

There is also **unconditional cancellation of the actual units**
for most depths in every growing window satisfying (6) below.
For example this holds at all but $o(\sqrt m)$ of the last
$\lfloor c\sqrt m\rfloor$ cuts through the original cutoff $L$,
even against arbitrary bounded row functions of Fourier cost
$X^{o(1)}$. The exceptional cuts can include $L$. None of these
results proves a strict gap for the intact sum.

## 1. Notation

Use [Routes §1](paired-intact-routes.md#1-result-at-the-original-cutoffs)
at any physical start $t$, original strict gap $G$ and legal
step $h$. Thus
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\qquad B=\ln m,\qquad P=m/10,\qquad
 \Pi=\prod_{p\le P}p,\qquad h=2p_*\Pi,\qquad m^3\le p_*\le2m^3,\\
 N=\lfloor X^{.8}\rfloor,\qquad
 L=\lfloor\log_2(X/(m e^{\sqrt B/4}))\rfloor,\qquad
 x=t+2hr,\qquad N\le r<2N .
 \end{gathered}
$$
Products and sums indexed by $p$ are over primes, and $p_*$
is prime. With $\Delta_a V(n)=V(n+a)-V(n)$ put
$$
 \begin{aligned}
 V(n)&=\sum_{\substack{1<b<n,\ b\mid n\\(n/b,\Pi)=1}}\varphi(b),&
 D_j(x)&=\sum_{l=1}^j2^{-l}\Delta_h\Delta_G V(x+l),\\
 A_i&=D_L(x)-D_m(t+ih),&
 O_i&=A_i-D_\infty(x)+D_\infty(t+ih),\\
 H_i(t)&=\mathbb E_r\|A_i-O_i\|,&
 g_i(t)&=\Re\mathbb E_r(e(O_i)-e(A_i)),\qquad i=0,1 .
 \end{aligned}
$$
Here $e(u)=\exp(2\pi\mathrm i u)$, $\|u\|$ is distance to
the nearest integer and the mean is uniform on all $N$ rows.
Both references, the original odd pairing and the original
row weights are unchanged in these signed gains. By
[Poisson (1)](paired-poisson.md#1-statements) and the
$O(1/B)$ reference tail in [Disjoint (5)](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$\mathbb E_r e(O_i)=\rho+o(1)$ with
$\rho=\exp(-1/(8\ln2))=.83498887\ldots$.

For row functions use normalized $L^2$ and
$$
 \widehat f(s)=\mathbb E_r f(r)e(-sr/N),\qquad
 \mathcal L_S(f)=
     \max_{\substack{E\subseteq\mathbb Z/N\\|E|\le S}}
           \left(\sum_{s\in E}|\widehat f(s)|^2\right)^{1/2}.
$$
Thus for a unit $f$ the minimum squared error of approximation
by $S$ of the $N$ ordinary Fourier coordinates is
$1-\mathcal L_S(f)^2$. Frequency sets may be chosen separately
at every start and trial.

## 2. The estimates

### A complete suffix

Take $j_0<L$ and
$$
  d=\ln(X2^{-j_0}),\qquad R=\frac{8d^2}{\ln2},\qquad
  B=o(d),\qquad R\le(.8-\eta)\ln X
$$
for any fixed $0<\eta<.8$. Write $Z=D_L(x)-D_{j_0}(x)$.
For $f=e(\pm Z)$ or $e(O_i-Z)$, at any fixed $\epsilon>0$,
$$
 \boxed{\displaystyle
 \mathcal L_S(f)^2=
   \begin{cases}
          o(1),& S\le \exp((1-\epsilon)R),\\
          1-o(1),& S\ge \exp((1+\epsilon)R).
   \end{cases}}                                               \tag{1}
$$
In particular for $0<\lambda<.8$, taking $j_0$ nearest to
$\log_2 X-\sqrt{\lambda\ln X/(8\ln2)}$ gives
$R=(\lambda+o(1))\ln X$.

For the actual prefix write $p_S=\mathcal L_S(e(D_{j_0}(x)))$.
At the smaller budgets in (1) the intact comparison satisfies
$$
       g_i(t)\ge \rho-\sqrt{1-p_S^2}-o(1),\qquad
       p_S\le\sqrt{4\pi H_i(t)}+o(1).                         \tag{2}
$$
Thus $p_S\ge.551$ forces both gains strictly positive with
a fixed margin. At the larger budgets in (1) we have
$p_S\ge1-\sqrt{4\pi H_i(t)}-o(1)$. In particular under exact
agreement $H_i(t)=0$ the actual prefix itself has transition (1).

### A single physical input

Use one input $n=x+uh+vG+j$, $u,v\in\{0,1\}$,
$1\le j\le L$, and
$$
     d=\ln(X2^{-j}),\qquad B=o(d),\qquad d=o(\ln X),\qquad
     T=2^{-j}V(n),\qquad \sigma=(-1)^{u+v}.
$$
Let $F_2$ be the distribution function of a nonnegative
variable with moment generating function
$$
            \exp(2J(z)),\qquad
        J(z)=\int_0^1(e^{za}-1)\,\frac{da}{a}.
$$
This is the sum of two independent copies of the variable
in [Late Variation §2](paired-intact-late-variation.md#2-an-independent-model-and-its-limiting-density).
For $\ln S/d\to\theta\in(0,\infty)$,
$$
       \mathcal L_S(e(\pm T))^2,\quad
       \mathcal L_S(e(O_i\pm T))^2
                                       \ \longrightarrow\
                                               F_2(\theta/2). \tag{3}
$$
For $0<\theta\le2$ the limiting norm is
$f_1(0)\theta/(2\sqrt2)$, where $f_1$ is the density in
Late Variation, constant on $(0,1)$ and bounded by $.583$.
This follows by convolution. The upper bound in (3) also
holds for $w e(\pm T)$ with $|w|\le1$ an arbitrary function
of prime hits through $m^5$ at $O(B)$ prescribed physical
inputs (translates of $x$ in $[X,5X]$). The choices can depend on the trial and start.

For the finite actual remainder $M=D_L(x)-\sigma T$,
$$
    \left|\mathcal L_S(e(M))-\sqrt{F_2(\theta/2)}\right|
                           \le\sqrt{4\pi H_i(t)}+o(1).           \tag{4}
$$
If $p=\mathcal L_S(e(M))$ and $q=\sqrt{F_2(\theta/2)}$,
$$
  g_i(t)\ge\rho-
      \begin{cases}
       1,&p\le q,\\
       pq+\sqrt{(1-p^2)(1-q^2)},&p>q
      \end{cases}-o(1).                                      \tag{5}
$$

### Actual prefixes in a moving window

For an interval $\mathcal J$ of consecutive depths $j\le L$
put $d=\max_{\mathcal J}\ln(X2^{-j})$. Assume
$$
      |\mathcal J|\to\infty,\quad B=o(d),\quad d=o(\ln X),
          \qquad \ln C=o(\min\{\ln X,|\mathcal J|d\}),\quad C\ge1 .
                                                                    \tag{6}
$$
Allow arbitrary bounded functions on the rows of the form
$$
             A(r)=\sum_\nu c_\nu e(\beta_\nu r),\qquad
       \sum_\nu|c_\nu|\le C,\qquad |A(r)|\le1 ,
$$
with real frequencies, chosen separately at each depth.
For any common row vector $V_0$ with $\|V_0\|_2\le1$,
$$
    \boxed{\displaystyle
     \frac1{|\mathcal J|}\sum_{j\in\mathcal J}
      \sup_A\big|\mathbb E_r V_0(r) A(r)e(D_j(x))\big|^2=o(1).} \tag{7}
$$
All estimates are uniform in the trial and start. Each depth
in (7) keeps all four actual columns through that depth.
The common multiplier may include either complete reference
rotation or the true omitted unit. Taking $A$ to be any
function of $r\bmod q$ of modulus at most one costs at most $\sqrt q$
by Parseval. This also gives the corresponding conditional
mean estimate averaged in absolute value over the row classes.

## 3. The prime model and transfer to the rows

We work with a band of $k$ distinct labels, each giving one
physical input $n_l=x+u_lh+v_lG+j_l$, $u_l,v_l\in\{0,1\}$,
with sign $\pm1$.
Write $d_l=\ln(X2^{-j_l})$, $d=\max_l d_l$. The bands
needed below have
$$
 \begin{gathered}
 1\le j_l\le L,\qquad B=o(d),\qquad d=o(\ln X),\qquad k=O(d),\\
 \sum_l d_l\asymp kd,\qquad
 a=\frac{\sum_l d_l}{\ln X}\le .2-\delta_0
 \end{gathered}                                                \tag{8}
$$
for some fixed $\delta_0>0$. In particular $k=O(\sqrt{\ln X})$.
All the inputs are distinct by
[Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation).
We consider the unit of the signed sum of $2^{-j_l}V(n_l)$,
possibly times a small-record unit $w$ as in (3). A general
$|w|\le1$ for the upper bound follows by convex averaging
over units. The physical labels in the small record are
prescribed translates of $x$ in $[X,5X]$.

Put $Y_l=e^{d_l}m^4$ and
$F_Y(n)=\prod_{p\mid n,\ p\le Y}(1-1/p)$.
Use prime hits through $Y_l$ at each label. With $n_l^0$
its input on the first row, replace its turn by
$$
             2^{-j_l} n_l^0(F_P(n_l)-F_{Y_l}(n_l)).
$$
The total error is
$O(k(m^{-3}+e^d Nh/X))=o(1)$ uniformly, by the exact
product formula of Disjoint (2). Indeed each input has
$O(m)$ prime factors, the discarded endpoint costs $2^{-j_l}$
and $h=X^{.1/\ln 2+o(1)}$. Small primes through $P$
are fixed by the stride. The same holds for $p_*$.

For $w=e(O_i)$ use a short approximation. Give the small
record only at the first $\lceil2\sqrt B\rceil$ slots after
$L$ of all four columns, with cutoff $Y_0=m e^{\sqrt B}$
and the same freezing of linear factors. Keep the reference
constant exact. The expected absolute error from primes
above $Y_0$ on these slots is
$$
              \ll X2^{-L}(1/Y_0+B/N+1/p_*).
$$
Indeed use the product formula and a single congruence count
at each prime, paying the distinguished prime separately.
The omitted slots beyond this window through $3m$ satisfy
the same bound with $P$ in place of $Y_0$ and an extra
factor $2^{-2\sqrt B}$, by Disjoint (4).
Both bounds tend to zero, as do the freezing error and
geometric tail. Thus the unit is approximated to $o(1)$
in row $L^2$. Denote the frozen unit including any such
multiplier by $f$.

### Total variation of the reports

Use one independent uniform residue of $r$ per random
prime in the reports, merging coincident hit classes.
Call this law $\nu$, and the uniform row law $\mathbb P$.
All random primes exceed $P$. Write $a_p$ for the
probability of any hit at $p$ under $\nu$, and $H$ for
the product of the distinct random hit primes. Then
$$
      \mathbb E_\nu\ln H\le \sum_l\ln Y_l+O(B^2+k)
                             =(a+o(1))\ln X
$$
by $\sum_{p\le z}(\ln p)/p=\ln z+O(1)$ and (8).
The variance is $O((d+B)\ln X)=o((\ln X)^2)$ by
independence. The same two moment estimates hold on
the actual rows by expansion through pairs of primes.
There are $X^{o(1)}$ terms including all hit classes and
log factors, and each CRT rounding costs at most $1/N$.

Choose fixed $\delta>0$ small with $4a+4\delta<.8$
uniformly. Thus $H\le X^{a+\delta}$ except on $o(1)$
mass in either law. At each retained pattern prescribe
the positive classes, giving one residue modulo the
specified product of hits. On the remaining primes
majorize all misses together by the square in
[Late Variation §3](paired-intact-late-variation.md#3-a-lower-bound-for-complete-records)
with support $U=X^{a+\delta}$. Explicitly for the hit
indicator $I_p$ put
$$
       Y_p'=(a_p-I_p)/(1-a_p),\qquad w_p'=a_p/(1-a_p).
$$
Extend by products on squarefree indices $b$ supported
on the remaining primes. The square
$(\sum_{b\le U}Y_b'/\sum_{b\le U}w_b')^2$ is one on
all misses. Its independent mean is $1/\sum_{b\le U}w_b'$
by orthogonality. Multiplying the denominator by the
probability of all those misses gives the probability
of a hit product at most $U$ on the remaining primes,
at least $1-\nu(H>U)=1-o(1)$. The independent upper
cost per pattern is therefore at most $1+o(1)$ times
its true model probability.

For rounding use the estimate, for fixed $C_1>0$ and
bounded $v>0$, over squarefree products,
$$
  \sum_{b\le X^v} (C_1(k+B))^{\omega(b)}
       \le X^v\prod_{p\le X^v}(1+C_1(k+B)/p)
       \le X^{v+o(1)},                                       \tag{9}
$$
where $\omega(b)$ counts distinct primes. This follows
from $k=O(\sqrt{\ln X})$ and Mertens. Each prime allows
$O(k+B)$ hit classes and the coefficients per residue in
$Y_p'$ are bounded since $a_p=o(1)$. Use (9) separately
for the positive prescription and the two support indices
of the miss square. Each compatible product is one CRT
class, so the total rounding cost is
$X^{3a+3\delta+o(1)}/N=o(1)$. Thus any record event has
row probability at most its model probability plus $o(1)$.
By complementation the two laws on the reports differ
by $o(1)$ in total variation.

## 4. The squared norms in the independent expansion

For each prime let $\mathbb E_p$ average over its residue.
The expansion
$$
 f=\sum_D f_D,\qquad
 f_D=\prod_{p\mid D}(1-\mathbb E_p)
                 \prod_{p\nmid D}\mathbb E_p f
$$
is orthogonal over squarefree products of reporting primes.
Since $f$ is a unit, the masses $\|f_D\|_{L^2(\nu)}^2$
define a probability distribution on $D$. For squarefree
$A$ let $\nabla_A$ take one difference between two
independent samples of each coordinate in $A$, keeping
all other coordinates common. Then
$$
 C_A:=\sum_{A\mid D}\|f_D\|_{L^2(\nu)}^2
      =2^{-\omega(A)}\mathbb E|\nabla_A f|^2
      \le\prod_{p\mid A}4a_p .                                \tag{10}
$$
The identity follows by applying the variance identity
at each prime in $A$. The mixed difference is at most
$2^{\omega(A)}$ in modulus and vanishes unless at least
one of each pair of samples gives a hit.

### One label with the small primes fixed

Take a single label, write $Y=e^d m^4$ and fix all tests
through a threshold $P_*\ge m^5$ with $\ln P_*=o(d)$.
Use only the remaining primes in the orthogonal expansion.
They give independent tests with hit probabilities $1/p$.
For every choice of the fixed tests, the law of
$\ln D/d$ converges to $F_2$, also in its first two
moments. This holds uniformly over these choices.

Indeed for real $z$ put $b(p)=p^{z/\ln Y}-1$ and
extend by products on squarefree indices. The moment
generating function of $\ln D/\ln Y$ at $z$ is
$\sum_A b(A)C_A$. The absolute sum at degree
$\omega(A)=s$ is at most $(4J(|z|)+o(1))^s/s!$
by (10) and partial summation of Mertens' formula.
For any fixed $0<\xi<1/4$ we may restrict to
$$
                \mathcal P=\{p:Y^\xi<p\le Y^{1-\xi}\}
$$
at total cost $O_z(\xi)+o(1)$, by summing $|b(p)|/p$
at the two ends and using the same exponential majorant.

For $A$ supported there, let $R_0$ be the random set of
hit primes above $P_*$ in a baseline sample. Put
$\gamma=\pm 2^{-j} n^0 F_Y(n)$ evaluated at that sample
with all the fixed prime factors included. Then
$$
 C_A=\frac1A\mathbb E_\nu\mathbf1_{p\notin R_0\ (p\mid A)}
 \left|\sum_{S\mid A}(-1)^{\omega(S)}
     e\!\left(-\gamma\prod_{p\mid S}(1-1/p)\right)
 \right|^2.                                                    \tag{11}
$$
Indeed the two samples in (10) must disagree at each
prime of $A$. The resulting factor per prime is
$p^{-1}(1-p^{-1})$, supplied by the prefactor and the
baseline miss. The small multiplier and the $F_P$
term cancel from the square.

At each fixed degree remove the miss requirement from
(11) at total cost $o(1)$ after weighting by $b(A)$,
since $\sum_{p\in\mathcal P}|b(p)|/p^2=o(1)$ and all
other weights have bounded absolute sum. The diagonal of
the expanded square gives $2^s$. To handle any other term
order the primes and choose an index in the symmetric
difference of the two subsets. With the baseline and the
other primes fixed its phase depends on this prime $p$
through $u/p$ with
$$
                e^d/\ln Y\ll_s |u|\ll_s e^d .
$$
The lower bound follows from Mertens even if all the
baseline tests hit. On dyadic segments of scale $Q$ here,
$|u|/Q$ lies between two fixed positive powers of $Q$,
since $\ln Y\sim d$. Apply
[Carry Density Lemma 1](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation with $b(p)/p$. This gives
$O_{\xi,s,z}(Q^{-c_\xi})$ for some $c_\xi>0$,
including the exclusions of the other $s-1$ primes.
The sum over segments is $o(1)$, and the remaining
reciprocal weights have bounded mass.

The contribution within $\mathcal P$ at each fixed
degree $s$ is consequently
$$
   \frac{2^s}{s!}\left(\sum_{p\in\mathcal P}\frac{b(p)}p\right)^s
                +o(1).
$$
Repeated indices cost $o(1)$ as before. Summing and then
letting $\xi\downarrow0$ gives $\exp(2J(z))$.
Since $\ln Y\sim d$, this proves the asserted convergence,
including moments by the uniform exponential bounds.

## 5. Many labels

Now set
$$
 P_*=m^5\exp(\sqrt{Bd}),\qquad
 D_{\rm low}=\prod_{p\mid D,\ p\le P_*}p,\qquad
 R_b=4\sum_l d_l.
$$
Then $\ln P_*=o(d)$ and $\ln P_*/B\to\infty$.
For $w=1$ or the approximated omission unit,
$$
 \mathbb E\ln D_{\rm low}\ll k\ln P_*+B=o(kd)
$$
by (10). Indeed the additional reports for the omission
cost only $O(\sqrt B\sum_{P<p\le Y_0}(\ln p)/p)=O(B)$.
An arbitrary small record in (3) can instead cost $O(B^2)$
in this estimate.

For the distribution of $D/D_{\rm low}$ one may condition
on the small primes and then average the resulting
large-prime distributions. This is Parseval on the small
coordinates after any fixed projection on the large ones.
For $k=1$, §4 therefore gives
$$
         \Pr(\ln D\le zd)\longrightarrow F_2(z)
         \qquad(z>0)                                         \tag{12}
$$
for $w=1$ or the approximated omission. For an arbitrary
small-record unit the upper bound $F_2(z)+o(1)$ still
holds by dropping $D_{\rm low}$.

For $k\to\infty$, $w=1$ or the approximated omission,
we claim
$$
                    \frac{\ln D}{R_b}\to 1/2
                    \quad\text{in probability}.               \tag{13}
$$

### Replacing the large tests by independent tests per label

For $p>P_*$ dividing a difference between two inputs
the total reciprocal mass over such primes is at most
$O(k^2\ln X/(P_*\ln P_*))$, by the product of the nonzero
differences. Thus the probability of any hit there in
either model is $O(k^3\ln X/(P_*\ln P_*))=o(1)$.
At each other prime the positive classes are disjoint.
Replacing them by independent Bernoulli tests, one per
reporting label, costs $O(k^2/p^2)$ in total variation,
by bounding double hits and the change in single hits.
The sum of these errors is $o(1)$.

Couple the old and new hit lists separately at each prime
and use one joint coordinate per prime, keeping all small
primes unchanged. Each function has the same projected
norms as on its own space, since averaging at a prime
uses only its marginal. The units coincide except on mass
$o(1)$, giving $o(1)$ difference in $L^2$. Projection onto
any collection of supports contracts this difference.
Thus the corresponding probability laws of the supports
differ by $o(1)$ in total variation.

### Concentration in the independent tests

Fix the lower coordinates. The conditional unit now
factors into a unit per label up to a constant unit.
With individual tests as separate coordinates the
squared norms give the product of the individual support
laws. Grouping all tests at one prime takes the union
of the supports there, because the constant projection
of the group is the joint constant projection and all
nonempty choices form its orthogonal complement.
By (10) each label includes $p$ with probability at most
$4/p$. Hence with probability $1-O(k^2/P_*)$ the union
has no duplicates, so we can add the individual
logarithms.

For fixed $\xi>0$ the labels with $d_l\ge\xi d$ satisfy
§4 uniformly, since $\ln P_*=o(d_l)$. Their sum of
logarithms has conditional mean
$2\sum_{d_l\ge\xi d}d_l+o(kd)$ and variance $O(kd^2)$.
The remaining labels have expected sum
$O(\xi kd+kB)$ by (10). Chebyshev's inequality on the
first sum and Markov's on the second, followed by
$\xi\downarrow0$, prove (13) by (8) and the bound on
$\ln D_{\rm low}$.

## 6. Approximation by rational frequencies

We first compare the two norms for any subcollection of
the $f_D$ with $D\le D_{\max}=X^{2a+\delta}$. Each $f_D$
is a linear combination of products of centered factors
$$
              \mathbf1_{r=c\bmod p}-1/p,\qquad p\mid D ,
$$
one hit class per prime, with coefficients at most
$2^{\omega(D)}$ in absolute value. Indeed after averaging
outside $D$, expand around the state of all misses using
finite differences in the hit indicators. Centering at
all primes of $D$ leaves only terms involving all of them.
There are $O(k+B)$ hit classes per prime. Thus expansion
into congruence classes costs at most
$(C_1(k+B))^{\omega(D)}$ in absolute coefficients.
By (9), all inner products between such partial sums
under $\nu$ and $\mathbb P$ agree to within
$O(X^{4a+2\delta+o(1)}/N)=o(1)$.

Write $P_0=\sum_{D\le D_{\max}} f_D$. Then
$\|f-P_0\|_{L^2(\nu)}=o(1)$ in the applications. For
$k\to\infty$ this is (13), since $R_b=4a\ln X$.
For $k=1$ with any allowed multiplier it follows from
$\mathbb E\ln D=O(d+B^2)=o(\ln X)$ by (10).
The residual is also $o(1)$ in row $L^2$. Indeed
on the finite record space write
$\mathbb P=\mu+\mu_1$, $\nu=\mu+\mu_2$ with $\mu$ the
pointwise minimum. The excess masses are $o(1)$ by §3.
Subtracting the common squared norm gives
$$
 \|P_0\|_{L^2(\mu_1)}^2
     =\|P_0\|_{L^2(\mu_2)}^2+o(1)=o(1),
$$
using $|f|=1$ and the small model residual. The result
follows by adding back the common part. We can also
restore the original unfrozen unit on the rows by §3.

Each centered factor has only nonzero frequencies modulo
$p$, with coefficients of modulus $1/p$. Thus $f_D$
uses only reduced fractions $b/D\bmod1$, each with
coefficient at most
$$
                 D^{-1}(C_1(k+B))^{\omega(D)}                 \tag{14}
$$
in modulus. Distinct fractions are orthogonal under $\nu$
by CRT, so the sum of their squared moduli over any set
of denominators is exactly the model squared norm.

**Approximation lemma for growing bands.**
Under (8) with $k\to\infty$, for
$w=1$ or $e(O_i)$, the original signed band unit times
$w$ is approximated in row $L^2$ to $o(1)$ by a polynomial
$$
  \sum_D\sum_{\substack{0\le b<D\\(b,D)=1}}
           c_{b,D}\,e(br/D),\qquad
  \sum_{b,D}|c_{b,D}|^2=1+o(1),\qquad
  |c_{b,D}|\le D^{-1+o(1)} .                                  \tag{15}
$$
The denominators are squarefree with
$$
   D\le D_{\max},\qquad \ln D=R_b/2+o(R_b),\qquad
   \ln D_{\rm low}=o(R_b),\qquad P_*=m^5 e^{\sqrt{Bd}}.
$$
Indeed retain these supports in $P_0$, taking the relative
errors tending to zero sufficiently slowly by (13) and
the small-prime estimate in §5. The discarded norms are
$o(1)$ in both laws by the inner product comparison.
For (14) the log loss per prime is $O(B)$. The primes
of $D$ through $P_*$ all exceed $P$ and contribute
$O(\ln D_{\rm low})=o(R_b)$ to the loss. The rest cost
$O(B\ln D/\ln P_*)=o(R_b)$, proving (15).
The same proof works with any $P_*\ge m^5$ satisfying
$B=o(\ln P_*)$ and $\ln P_*=o(d)$.

## 7. Counting the row frequencies

For any reduced fractions separated by $\Delta$ on the
circle, the sum over them of the moduli of their row
means after any common additive twist is
$$
                   \ll 1+\frac{\ln(2N)}{N\Delta}
$$
when $\Delta\ge N^{-1}$. This follows by summing the
geometric bound $\min(1,1/(2N\|\beta\|))$ in order of
the twisted distance to an integer. In particular every
real-frequency exponential has discrete Fourier $\ell^1$
norm $O(\ln(2N))$ on the rows.

### Growing bands and the complete suffix

In (15) the fractions have spacing at least the reciprocal
of the square of the maximum denominator. Thus we may take
$\Delta=\exp(-R_b+o(R_b))$, with $N\Delta$ exceeding a
fixed positive power of $X$ by (8). Each discrete Fourier
coefficient of the polynomial is bounded by
$\exp(-R_b/2+o(R_b))$, using (15). Hence for
$S\le\exp((1-\epsilon)R_b)$ the projection norm is $o(1)$,
even allowing for the row $L^2$ error.

Conversely the number of fractions is at most
$\exp(R_b+o(R_b))$. By Cauchy and (15) the discrete
Fourier $\ell^1$ norm of the polynomial is at most
$$
             \exp(R_b/2+o(R_b))\ln(2N)
                           =\exp(R_b/2+o(R_b))
$$
since $B=o(R_b)$. Keeping the $S$ largest coefficients
of any vector gives $\ell^2$ error at most its $\ell^1$
norm divided by $\sqrt S$. This proves approximation of
the unit to $o(1)$ for $S\ge\exp((1+\epsilon)R_b)$.
Here and below budgets above $N$ may keep all coefficients.

For the suffix of (1), $k=4(L-j_0)$ and, using the
$d$ of that statement,
$$
   \sum_l d_l=4\sum_{j=j_0+1}^L\ln(X2^{-j})
             =(2/\ln2+o(1))d^2 .
$$
Indeed the arithmetic progression ends at
$B+O(\sqrt B)$ and $B=o(d)$. Thus (8) holds and
$R_b=(1+o(1))R$, proving (1).

### One input

For $k=1$ the coefficient bound (14) is $D^{-1+o(1)}$
uniformly since all the primes exceed $P$. For fixed
$z>0$ put $P_z=\sum_{D\le e^{zd}}f_D$, eventually a
subsum of $P_0$. Its squared norm in either law is
$F_2(z)+o(1)$ by (12) and §6, with an upper bound for
arbitrary small-record units.

For $z>\theta/2$, split $P_0-P_z$ dyadically into pieces
with $M_0<D\le2M_0$. Spacing $(4M_0^2)^{-1}$ gives a
bound for each discrete Fourier coefficient of a piece of
$$
      O\!\left(M_0^{-1+o(1)}
                 (1+M_0^2\ln(2N)/N)\right)=O(M_0^{-1+o(1)}).
$$
This uses $D_{\max}^2\le X^{.8-c}$ for fixed $c>0$.
Summing gives $\exp(-zd+o(d))$, negligible even after
multiplication by $\sqrt S$. Let $z\downarrow\theta/2$
to get the upper bound in (3).

For $0<z<\theta/2$, the discrete Fourier $\ell^1$ norm
of $P_z$ is at most $\exp(zd+o(d))$ by summing (14)
over at most $D$ fractions per denominator and using
$\ln\ln(2N)=o(d)$. Thus the projection of $P_z$ on
its largest $S$ frequencies approximates $P_z$ to $o(1)$
in row $L^2$. For the unit $f$,
$$
 \langle f,P_z\rangle_{\mathbb P}
     =\langle P_0,P_z\rangle_{\mathbb P}+o(1)
     =\|P_z\|_{L^2(\nu)}^2+o(1)
$$
by §6. Cauchy's inequality on those frequencies gives
$\mathcal L_S(f)\ge \|P_z\|_{L^2(\nu)}-o(1)$.
For $w=1$ or the approximated omission let
$z\uparrow\theta/2$ and restore the exact units. This
proves (3) by continuity.

## 8. Consequences for the intact comparison

Write $D_L(x)=M'+Z'$ with either
$(M',Z')=(D_{j_0}(x),Z)$ or $(M',Z')=(M,\sigma T)$.
Since $|e(s)-1|^2\le4\pi\|s\|$,
$$
   \big\|e(M')-e(D_m(t+ih))e(O_i-Z')\big\|_2
                           \le \sqrt{4\pi H_i(t)} .
$$
The functional $\mathcal L_S$ is Lipschitz with constant
one in this norm and invariant under constant unit rotations.
Hence (1) and (3) give the discrepancy assertions of (2)
and (4), including the larger budget assertion after (2).

Let $E$ be maximizing for $e(M')$, put
$p'=\mathcal L_S(e(M'))$, and let $q'$ be the projection
norm of $e(-Z')$ on $E$. Then
$$
 |\mathbb E_r e(A_i)|
     =|\langle e(M'), e(-Z')\rangle|
     \le p'q'+\sqrt{(1-p'^2)(1-q'^2)}
$$
by Cauchy on $E$ and its complement. For fixed $p'$ the
bound increases up to $q'=p'$ and has maximum one there.
Using the upper bounds on $q'$ from (1) and (3) and the
true omission mean in §1 proves the gain bounds (2)
and (5). In particular $\sqrt{1-.551^2}<\rho$.

## 9. Actual prefixes over windows

To prove (7) retain first the initial $1-\xi$ fraction
of the consecutive depths in $\mathcal J$, for fixed
$0<\xi<1/2$. All retained values $\ln(X2^{-j})$ are
$\gg_\xi d$. Choose integers $l\to\infty$ with
$$
       l=o(|\mathcal J|),\qquad ld=o(\ln X),\qquad
                          \ln C=o(ld).
$$
Indeed (6) allows $l$ strictly between the orders
$\max(1,\ln C/d)$ and $\min(|\mathcal J|,\ln X/d)$.
Since $|\mathcal J|=O(d)$, also $l=o(d)$. Split the
retained interval into progressions modulo $l$, then
into blocks of fixed size $K$ along each progression.
Incomplete blocks cost at most $Kl=o(|\mathcal J|)$
depths.

On a complete block take arbitrary allowed $A_j$ and
write $v_j=A_je(D_j(x))$. For any two distinct depths
in the block, the difference of the actual phases is
a band satisfying (8), with $4l\le k\le4Kl$ and
$R_b\asymp_{\xi,K}ld=o(\ln X)$. By §7 its unit has
vanishing projection norm for any $\ln S=o(ld)$.
The product $A_j\overline{A_{j'}}$ has modulus at
most one and discrete Fourier $\ell^1$ norm
$O(C^2\ln(2N))=\exp(o(ld))$. We may therefore choose
$\ln S=o(ld)$ so its largest $S$ coefficients give
$o(1)$ error in $L^2$. Cauchy on the selected frequencies
and the residual gives $\langle v_j,v_{j'}\rangle=o(1)$.

Thus the Gram matrix on this block has norm at most
$1+o(1)$ for fixed $K$, since all diagonal entries are at
most one. Consequently
$$
     \sum_{j\ \text{in block}}
         |\mathbb E_r V_0(r)v_j(r)|^2\le 1+o(1).
$$
The choices at each depth can approach their individual
suprema. Averaging gives an upper bound
$1/K+\xi+o(1)$ in (7). Letting $K\to\infty$ and
$\xi\downarrow0$ proves the claim. This argument retains
a common multiplier across the block. Taking a different
true complementary suffix at each depth would require
an additional estimate.
