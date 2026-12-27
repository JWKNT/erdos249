# Signed gains relative to the mean row discrepancies

Both original references can match or improve on their true
omitted cosines in
the **full signed averages** at the same start. The lower bounds
depend on the actual discrepancies of the rows at that start.
All $N$ rows have their original equal weights. The result uses
frequency one with no changes to the lists.

## 1. Statement

Use the [disjoint test](paired-disjoint.md#1-the-statistic)
with its legal strict gap $G$ and consecutive physical starts
$t=3n-3+j_0$, where $4\mid n$, $.852X\le n\le.878X$ and
$0\le j_0\le11$. In particular $m^{1.08}\le G\le .075X$.
Put
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad b=\ln B,\quad
 P=m/10,\quad \Pi=\prod_{q\le P}q,\quad h_0=2\Pi,\\
 M=m^3,\quad N=\lfloor X^{.8}\rfloor,\quad D=NM,\quad T=Dh_0,
 \qquad L=\left\lfloor\log_2\frac{X}{m e^{\sqrt B/4}}\right\rfloor .
 \end{gathered}
$$
Products indexed by $q$ use primes. A legal step is $h=ph_0$,
with $M\le p\le2M$ prime and $p\nmid G+j$ for $|j|\le3m$.
Write $e(x)=\exp(2\pi\mathrm i x)$, $\|x\|$ for distance to
the nearest integer, and $\Delta_a F(t)=F(t+a)-F(t)$. Put
$$
 V(n)=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),
 \quad Z_K(t)=\sum_{j=1}^K 2^{-j}\Delta_G V(t+j),
 \qquad D_K(t)=\Delta_h Z_K(t)
$$
for $K=L,m,\infty$. Use $r$ uniform on $N\le r<2N$. At $i=0,1$
define
$$
 \begin{aligned}
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_{r,i}(t)&=D_\infty(t+2rh)-D_\infty(t+ih),
       & U_{r,i}(t)&=A_{r,i}(t)-Y_{r,i}(t),\\
 g_{i,p}(t)&=\mathbb E_r\big[\cos(2\pi U_{r,i}(t))
                                 -\cos(2\pi A_{r,i}(t))\big],\\
 H_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|,
       & J_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|^2 .
 \end{aligned}
$$
The dependence of the turns and both discrepancies on $p$ is
understood. In particular negative row gains enter $g_{i,p}$ with
their signs.

**Theorem.** Fix $0<\eta<1$ and $0<\varepsilon\le1$. There
is a constant $c_{\eta,\varepsilon}>0$ such that for all
sufficiently large scales, every legal gap,
and every interval $I$ of at least $\varepsilon mT$ starts in the scan,
all but at most an $\eta$ proportion of the legal primes have
a start $t\in I$ satisfying **both** inequalities
$$
 \boxed{\displaystyle
       g_{i,p}(t)\ge c_{\eta,\varepsilon}
       \left(H_0(t)+J_i(t)+\Lambda(t) H_i(t)\right),
                       \qquad i=0,1 .}                       \tag{1}
$$
The start can depend on the prime. One may use the explicit
uniform coefficient
$$
 \Lambda_*=
     \frac{B}{m b^{3/2}}\exp\big(-\sqrt{2(\ln 2)b}\big)
                   =\frac{B^{1-o(1)}}m                        \tag{2}
$$
in place of $\Lambda(t)$ after adjusting $c_{\eta,\varepsilon}$. In the
stronger version of (1) put
$$
 \begin{aligned}
 u&=\big\lceil\sqrt{2b/\ln2}\big\rceil,\qquad
 k=\lfloor B/b\rfloor,\qquad
 F_P(n)=\prod_{q\le P,\ q\mid n}(1-1/q),\\
 \Phi(t)&=\max_{1\le j\le u,\ v=0,1}
                 2^{-j} F_P(t+vG+m+j),&
 \Lambda(t)&=\frac{k\Phi(t)}{um}.
 \end{aligned}                                                \tag{3}
$$
Thus one constant linear coefficient applies to the first
discrepancy in **both** gains. At the second reference the extra
linear term for its own discrepancy has a smaller coefficient.
The proof does not give a constant linear coefficient on $H_1$
in general. It does give one when $H_1\ll H_0$ at the resulting
start. Section 8 gives another case where the full linear estimate
holds. Section 9 shows a limitation of any argument using only
the exact shape of the complete discrepancies and the true
omissions.

There is also a tradeoff for shorter intervals. For example,
with $|I|\ge 200mT/B$ the conclusion holds with $m^{-2/5}H_0$
in place of the first $H_0$ term in (1), and a constant depending
only on $\eta$. This retains both $J_i$ and $\Lambda H_i$ at
their full strength. See the end of §7.

By [the complete phase formula](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$Y_{r,i}(t)$ modulo one equals
$-2^t(2^G-1)(2^h-1)(2^{2rh}-2^{ih})S$, where
$S=\sum_{n\ge1}2^{-n}\varphi(n)$. Thus both gains in (1) are
positive for irrational $S$. Under rationality the complete
discrepancies eventually vanish identically. The bounds allow
this case.

## 2. The remote mean and its periodic approximation

Here are the results from the preceding notes used below. Define
$$
 \begin{aligned}
 z(t)&=e(Z_\infty(t)),&
 w(t)&=e(Z_L(t)-Z_\infty(t)),&
 w_p(t)&=w(t+h)\overline{w(t)},\\
 \mathcal A_p f(t)&=\mathbb E_r f(t+2rh),&
 W_p(t)&=\mathcal A_p w_p(t),&
 T_i(t)&=D_\infty(t+ih)-D_m(t+ih).
 \end{aligned}
$$
In particular $T_i$ is a real tail. Write
$M_p=\mathcal A_p e(D_L)$ for the finite remote mean.
The actual cosine mean is $C_i^p(t)=\Re(M_p(t)e(-D_m(t+ih)))$.
The omitted mean is $\Re(e(T_i) W_p)$.

* By [the omission law](paired-poisson.md) and the
  [reference tail bound](paired-disjoint.md#2-disjointness-and-exact-cancellation),
  $W_p=\rho+o(1)$ and $T_i=O(1/B)$ uniformly, where
  $\rho=\exp(-1/(8\ln2))$. The distribution of the remote omission
  $D_L-D_\infty$ on any list of $N$ consecutive points of stride
  $2h$ in the working range tends to
  $\rho\delta_0+(1-\rho)\,dx$ modulo one.
* By [the imaginary-part estimate](paired-intact-simultaneous.md#1-a-nearly-real-remote-omission-on-most-steps),
  we can discard fewer than an $\eta/2$ proportion of the legal
  primes so the rest satisfy $|\Im W_p(t)|=o(m^{-1})$ uniformly.
* We use [the periodic model](paired-intact-model.md) in the
  following form. For a family of at least a fixed positive
  fraction of the legal primes, suppose
  $\max_i C_i^p(t)\ge\rho-o(1)$ throughout $I$.
  Write $Q=2^{h_0}$. There is an integer $K$ with
  $$
   Z^*(t)=e\left(\frac{2^t K}{(Q-1)(Q^2-1)}\right),\quad
   F_p(t)=Z^*(t+h)\overline{Z^*(t)},\quad
   \Xi(t)=e\left(\frac{2^t K}{Q+1}\right)
  $$
  such that on any fixed strict concentric fraction of $I$,
  $M_p(t)=\rho F_p(t)+o(1)$ uniformly. For primes of the
  family $e(D_\infty(t))=F_p(t)+o(1)$ wherever
  $|1-\Xi(t)|$ stays bounded below. Here and below
  $F_P(n)$ with uppercase $P$ denotes the small-prime product.
  The model applies since $|I|/T\to\infty$. Exactly
  $$
      F_p(t+2h_0)=F_p(t),\quad
      F_p(t+h)=\Xi(t)F_p(t),\quad
      \Xi(t+h_0)=\overline{\Xi(t)}.                           \tag{4}
  $$

Suppose (1) fails along a sequence of scales with the proposed
constant decreasing to zero, say $c_X\to0$, and more than an
$\eta$ proportion of primes having no successful start.
All right sides are $o(1)$, so at every start the reference
witnessing failure has $C_i^p\ge\rho-o(1)$. Apply the periodic
model and then discard primes for the imaginary-part estimate.
Denote the remaining family by $\mathcal P$. It has size
$\gg_\eta M/\ln M$ by the prime number theorem and the
$O(m^2/B)$ exclusions from the legality condition. All prime
averages below are uniform on this family.

Use
$$
 \begin{gathered}
 U(t)=z(t)/Z^*(t),\qquad x_p(t)=U(t+h)\overline{U(t)},\qquad
 l_p=|1-x_p|,\qquad d_p=1-\Re x_p=l_p^2/2,\\
 Q_i(t)=\overline{\Xi(t)}^{\,i}\overline{x_p(t+ih)},
                  \qquad L_i(t)=|1-Q_i(t)|.
 \end{gathered}
$$
The unit complex value $U$ here is distinct from the omitted
turns $U_{r,i}$. The exact relations are
$$
 x_p(t+1)=x_p(t)^2,\qquad
 e(Y_{r,i}(t))=x_p(t+2rh)Q_i(t).
$$
The first follows from integrality of the departing slot.
At the witnessing reference $Q_i=1+o(1)$ by the model and the
reference error. Consequently, uniformly on strict interiors,
$$
              \min(l_p(t),l_p(t+h))=o(1).                   \tag{5}
$$
Indeed this follows immediately when $\Xi(t)=1+o(1)$. On any
subsequence with $|1-\Xi(t)|$ bounded below use the last
conclusion of the periodic model at $t$.

## 3. A signed reference tail with two counting estimates

The purpose of the following selection is to bound the linear
effect of the extra rotation $\Xi$ in the second reference.
We use it only to test the alleged failures. All row averages
in (1) retain every row.

First we verify $\Lambda(t)\gg\Lambda_*$. Over $u$ consecutive
inputs the number divisible by a prime $q$ is at most $u/q+1$.
Hence by Mertens' product theorem
$$
 \prod_{j=1}^u F_P(t+m+j)
  \ge\prod_{q\le P}(1-1/q)^{1+u/q}
  \gg B^{-1}e^{-C_0 u}
$$
for an absolute $C_0$, using $\sum_q |\ln(1-1/q)|/q<\infty$.
Taking the geometric mean with the factors $2^{-j}$ gives
$$
        \Phi(t)\gg 2^{-(u+1)/2}e^{-b/u}
                     \gg \exp(-\sqrt{2(\ln2)b}).
$$
This gives (2) and in particular $m^{-1}=o(\Lambda_*)$.

For each $p\in\mathcal P$ we will construct an indicator $S_p(t)$.
At a selected start require
$$
 \begin{gathered}
    |T_i(t)|\le m^{-1/2}\quad (i=0,1),\qquad
    |T_1(t)|\ge 10a\Lambda(t),\\
    \operatorname{sgn}T_1(t)=-\operatorname{sgn}\Im\Xi(t)
 \end{gathered}                                               \tag{6}
$$
with a sufficiently small absolute $a>0$, assigning a fixed
sign in case of equality. Set
$$
            \nu=\frac{\ln2}{3B},\qquad
            \kappa=\frac{\nu^k}{k!}=m^{-2+o(1)} .
$$
The estimates we need are
$$
 \begin{aligned}
  \mathbb E_r S_p(y-2rh)&=(1+o(1))\kappa,\\
      \sum_{j\in J} S_p(t+jh_0)&\le10M\kappa
             \quad (J\text{ any interval of }M\text{ indices}).
 \end{aligned}                                                \tag{7}
$$
They hold uniformly whenever the arguments used are in the
working range. The first estimate remains valid on restricting
$r$ to any interval of at least $N/m$ consecutive rows in the
original list. The second is a deterministic local bound even
though the reverse list in the first is much longer.

### Choosing the primes

Choose the lexicographically first pair $(j,v)$ maximizing (3)
at $t$. It stays fixed under shifts by $h_0$. In $T_1$ the
slot $m+j$ on side $v$ has two endpoints
$$
             z=t+eh+vG+m+j,\qquad e=1,2.
$$
Choose $e$ giving the requested sign in (6). This choice
stays fixed under shifts by $2h$ by (4).

Take primes $q\in[C\,u m,2C\,u m]$, with $C$ a sufficiently large
absolute constant. Exclude all dividing a difference between
distinct labels
$$
     e'h+v'G+m+j',\quad 0\le e'\le2,\quad v'=0,1,\quad
                          1\le j'\le10u .
$$
All differences are nonzero by legality. There are $O(u)$
distinct differences and they have logarithmic size $O(m)$.
The excluded primes thus have reciprocal sum $O(1/(CB))$.
The whole interval has reciprocal sum $(\ln2+o(1))/B$ by
the prime number theorem. Trim the remaining list to a set
$\mathcal Q_p$ of reciprocal sum $\nu+O(1/m)$ by stopping on
first reaching $\nu$. This list is independent of $t$ and all
its primes are coprime to $2h$.

Write $J^*(z)$ for the indicator that at least $k$ distinct
members of $\mathcal Q_p$ divide $z$. We first require $J^*(z)=1$
at the chosen endpoint.

### Joint counts on the reverse list

For $t=y-2rh$, the chosen $z$ is affine in $r$ with slope $-2h$.
For $d=1,2,3$ distinct translates $z_i=z+n_i h_0$, $|n_i|\le5M$,
we claim
$$
      \mathbb E_r\prod_{i=1}^d J^*(z_i)=(1+o(1))\kappa^d.       \tag{8}
$$
Here the shifts are fixed as $r$ varies. We allow the stated
restriction of $r$ throughout the counting argument.

To prove this, count subsets of the dividing primes of orders
$k_i=k$, allowing also one order $k+1$. The expected product
of these binomial counts is
$$
               (1+o(1))\prod_i\nu^{k_i}/k_i!.
$$
Indeed disjoint selections give this by the Chinese remainder
theorem. Repeats in the expansion of the ordered powers of the
reciprocal sum cost a relative $O(k^2/(m\nu))=o(1)$, and the
$O(1/m)$ error in that sum also costs $o(1)$ relatively.
The total rounding error is $m\exp(O(B^2))/N$ from the number
of prescriptions and the minimum sample size. A prime actually shared between inputs must
divide $n_i-n_j\ne0$ for some pair. There are at most two
possible such primes per pair, since $(C\,u m)^3>10M$. For each
fixed pattern of sharing, a prime common to $e'=2$ or $3$
inputs costs at most $O((k/\nu)^{e'}/q)=o(1)$ relatively.
This follows by deleting its place in each of the corresponding
selections and counting the common congruence once. There are
only boundedly many patterns and the same rounding bound applies.
Finally, if $H$ primes divide an input, then
$$
   0\le {H\choose k}-\mathbf1_{H\ge k}
                         \le (k+1){H\choose k+1}.
$$
Telescoping the product gives relative error $O(\nu)=o(1)$.
This proves (8).

### Imposing the local bound

At a candidate start $t$ form the set of distinct integers
$$
 \mathcal L_t=\{t+n h_0+e'h+vG+m+j:
                         |n|\le M,\ e'=1,2\}.
$$
Require
$$
                 \sum_{z'\in\mathcal L_t} J^*(z')
                                  \le10M\kappa .              \tag{9}
$$
On the reverse list, conditional on $J^*(z)=1$, the sum has mean
at most $1+(4M+2)(1+o(1))\kappa$ and variance
$O(M\kappa)+o(M^2\kappa^2)$ by (8). In fact the differences from
$z$ are fixed multiples of $h_0$, and all the errors in (8) are
uniform. Since $M\kappa\to\infty$, the additional condition costs
$o(\kappa)$ in the original probability.

In an interval of $M$ consecutive $h_0$-spaced arguments with a
surviving start $t$, every chosen input lies in $\mathcal L_t$.
These inputs are distinct since a change of endpoint shifts the
index by $p\ge M$. Thus (9) gives the second bound in (7).

### Verifying the sign

Condition on any prescribed $k$ prime divisors of the chosen
input. Use the exact formula
$$
 V(n)=n F_P(n)\left(1-
            \prod_{q>P,\ q\mid n}(1-1/q)\right)
                         -\mathbf1_{(n,\Pi)=1}.
$$
The selected primes alone at that input give a contribution to
$T_1$ of the requested sign and magnitude
$\gg k\Phi(t)/(C\,u m)$, since $2^{-m}z\gg1$ and the sum of their
reciprocals is $o(1)$. They cannot reappear on another label
through slot $10u$. Their remaining cost there and later is
$O(k2^{-10u}/(um))=o(\Lambda_*)$. Their total cost at the
other reference is $O(k/(um))=o(m^{-1/2})$.

The other primes above $P$ contribute in mean absolute value
at most
$$
           O\left(\frac1{m B}+\frac1p+
                          \frac{(2C\,u m)^k m B}{N}\right)
                         =o(\Lambda_*).
$$
Indeed the variation of the Euler product is at most the sum
of the removed reciprocals. Except at the step prime, count
each of the other divisibilities by CRT at conditional probability
$\le 1/q+O((2C\,u m)^k m/N)$. Sum the reciprocal squares for the
main term and the reciprocals up to $4X$ for the rounding error.
Use slots through $3m$ after the cutoff, with geometric error
thereafter from $V(n)\le n$. The indicator terms are negligible.
Thus by Markov, imposing (6) loses $o(1)$ conditionally on every
prescription if $a$ is small enough. Summing the binomial counts
costs $o(\kappa)$ unconditionally. Define $S_p$ by the chosen
hit, (9) and (6). This completes (7) without an independence
assumption between these three conditions.

## 4. The inequality at the selected starts

Let
$$
 V_i(t)=e(T_i(t)) W_p(t),\quad
 R_p(t)=\Re\big(w_p(t)(1-x_p(t))\big),\quad
 \Gamma_p=\mathcal A_p(w_p(x_p-1)).
$$
Using (4), the finite remote mean divided by $F_p(t)$ is
$W_p(t)+\Gamma_p(t)$. In particular
$$
  -g_{i,p}(t)=\Re\big(e(T_i)Q_i\Gamma_p+V_i(Q_i-1)\big),
   \qquad -\Re\Gamma_p=\mathcal A_p R_p .
$$
On $S_p(t)=1$ we have $\Re V_i>.8$,
$|\Im V_i|\ll m^{-1/2}$ and
$\Im V_1\Im\Xi\le-10a\Lambda(t)|\Im\Xi|$. For the latter
use $W_p=\rho+o(1)$, $|\Im W_p|=o(\Lambda_*)$ and (6).
Consequently
$$
   \Re(V_i(Q_i-1))\le
       -.3 L_i^2-a\Lambda(t)L_i+O(m^{-1/2})l_p(t+ih).         \tag{10}
$$
Indeed the real part is
$-(\Re V_i)L_i^2/2-\Im V_i\Im Q_i$,
$|\Im Q_i+i\Im\Xi|\le l_p(t+ih)$, and
$L_i\le |\Im Q_i|+L_i^2/2$. Here $i$ in front of
$\Im\Xi$ is the integer reference index.

At a witnessing reference, $e(T_i)Q_i=1+o(1)$ and
$|\Gamma_p|\le\mathcal A_p l_p$. The exact expression for
$e(Y_{r,i})$ in §2 and the triangle inequality give
$$
 H_0+J_i+\Lambda(t)H_i
   \ll \mathcal A_p l_p+l_p(t)+L_i^2+\Lambda(t)L_i .
$$
Thus the strict failure of (1) with $c_X\to0$ allows the
last two terms times $O(c_X)$ to be absorbed by (10).
It follows that at each selected start
$$
  \mathcal A_p R_p(t)\le o(1)
        \big(\mathcal A_p l_p(t)+l_p(t)+l_p(t+h)\big).         \tag{11}
$$
The small multiplier is uniform, with no prescribed rate.
Introduce
$$
 u_0(t)=\min(1,|1-w(t)|),\qquad
 E_p(t)=2\big(u_0(t)+u_0(t+h)\big)l_p(t).
$$
Then $R_p\ge d_p-E_p$, since
$|w_p-1|\le 2(u_0(t)+u_0(t+h))$. We will average (11) on
a region where the integrated $d_p$ dominates the integrated
$E_p$ and the two local chord errors.

## 5. Controlling short intervals

We record two tools for this comparison. The first is the
[local endpoint estimate](paired-intact-simultaneous.md#4-a-local-bound-against-arbitrary-neighbors).
On any $M$ consecutive indices $j$ with $t_j=t+jh_0$,
for **arbitrary** unit values $U_j$ at the required sites,
$$
 \mathbb E_{j,p} u_0(t_j)|U_{j+p}-U_{j-p}|
      \le .076\,\mathbb E_{j,p}|U_{j+p}-U_{j-p}|+o(1).       \tag{12}
$$
This is (6) there with the identity function. The coefficient
is bounded by
$(2/3+4(1-\sqrt3/2)/\pi)/(16\ln2)<.076$.
The proof there uses only $p\in[M,2M]$ and
$|\mathcal P|\gg_\eta M/\ln M$, so it applies to our family.
In particular the error is uniform over all the intervals.

The second tool makes the additive error in (12) useful even
when only a small number of sites have large chords. At a fixed
ordinary offset, take $U_j=U(t_j)$ as in §2. For fixed $\theta>0$
call an interval of $M$ consecutive indices active if for some
$j$ in it and some $p\in\mathcal P$ at least one of
$l_p(t_j),l_p(t_{j-p})$ exceeds $\theta$. We claim that on an
enlargement by $O_{\eta,\theta}(M)$ sites at each end,
$$
                \sum_j\mathbb E_p d_p(t_j)
                                    \gg_{\eta,\theta} M.       \tag{13}
$$

Here is the argument, using the two elementary estimates about
primes from [the periodic model](paired-intact-model.md).
For any vertex and any $q\in\mathcal P$, (5) supplies a move
by $q$ or $-q$ preserving its value up to $o(1)$. Make two
such moves with arbitrary primes $q,r$. These endpoints occupy
$\gg_\eta M$ sites by the
[prime collision bound](paired-intact-model.md#3-filling-every-omitted-class-using-two-other-primes).
Indeed the four signed distributions for two independent draws
have sums of squared atom masses $O_\eta(1/M)$. An adaptive
choice of signs is dominated by their sum. Apply this at
the two ends of the chord longer than $\theta$. On the
enlargement by $7M$ there are $\gg_\eta M^2$ ordered pairs
with values differing by at least $\theta/2$.

For completeness, let $\psi$ equal one on this enlargement and
decrease linearly to zero over $A M$ further sites on each
side, for a sufficiently large fixed $A$. For every
$|v|\le15M$, Parseval and the multiplier estimate following
(A) of the periodic model give
$$
 \begin{split}
 \sum_j |(\psi U)_{j+v}-(\psi U)_j|^2
   &\ll_\eta \mathbb E_p
              \sum_j |(\psi U)_{j+p}-(\psi U)_j|^2\\
   &\ll \sum_{j\in\mathcal J}\mathbb E_p d_p(t_j)+M/A ,
 \end{split}
$$
where $\mathcal J$ is the support enlarged by $2M$.
The multiplier bound is
$\mathbb E_p|e(p\xi)-1|^2\gg_\eta\min(1,M^2\|\xi\|^2)$.
The taper error uses $\sum_j|\psi_{j+p}-\psi_j|^2\ll M/A$.
Summing in $v$ and using the pair count proves (13) after
choosing $A$ large enough. These estimates hold whenever the
enlargements fit in the controlled interior.

## 6. A weighted comparison at each interior root

Take any $t_0$ in the middle half of $I$. Write
$y=t_0+jh_0+s$. Put $\delta=10/\varepsilon$ and use
$$
 \begin{gathered}
  |j|\le mD/\delta,\qquad 0\le s\le m^2,\qquad
  A(j,s)=\exp(\psi(j/D)-.01s),\\
  \psi(z)=-\delta\big(\sqrt{m+z^2}-\sqrt m\big).
 \end{gathered}
$$
Denote the sum with this weight and uniform prime average by
brackets, and put $W=[l_p]$. The entire range, including all
the shifts below, fits inside the middle four fifths of $I$
for large scales. Strips of any fixed width in $D$ units next
to either end in $j$ contribute $O(D e^{-.9m})$ to sums of
bounded quantities. The total weight in $j$ at one $s$ is
$O(mD e^{-.01s})$. We allow dependence on $\varepsilon$
throughout the estimates with these weights.

### Growth under ordinary doubling

For $l=l_p(y)$ and $l'=l_p(y+1)$ we have
$l'=2l\sqrt{1-l^2/4}$, so $2l-l'\le l^2$. Summing and
shifting $s$ one step gives
$$
 [d_p]\ge\tfrac12(2-e^{.01})W-O(D e^{-.009m^2})
              \ge .49 W-O(D e^{-.009m^2}).                    \tag{14}
$$
For small fixed $\theta>0$, chords $l\le\theta$ contribute
at most
$$
        O(\theta^{1-.01/\ln2})W+O_\theta(D e^{-.009m^2})       \tag{15}
$$
to $W$. Indeed advance by $k'=\lfloor\log_2(1/(4\theta))\rfloor$
ordinary times. The angle does not wrap and the chord grows
by a factor $\gg2^{k'}$, while the weight cost is $e^{.01k'}$.
Only a terminal strip in $s$ is lost.

### The omission error

Tile each fixed-$s$ interval of $j$ by consecutive blocks of
$M$ sites, with partial end blocks absorbed in the strip cost.
By (13), $d_p\le l_p$, and bounded overlap of the enlargements,
the total weight of sites in active blocks is
$$
                   O_{\eta,\theta}(W+D e^{-.9m}).             \tag{16}
$$
The weight changes by a relative $o(1)$ across every enlarged
block. End enlargements that reach outside the summation
range cost only the stated strip error.

Translating the second endpoint by $p$ indices, we get
$$
 [E_p]=2\big[u_0(y)(l_p(y)+l_p(y-h))\big]
                       +o(W)+O(D e^{-.9m}).
$$
On active blocks replace the sum in parentheses by
$|U(y+h)-U(y-h)|$ with error $o(1)$ per site by (5) at
$y-h$. Apply (12) on each entire active block and reverse
the replacement. By (16) the total of all additive errors
is $o_{\eta,\theta}(W)+O_{\eta,\theta}(D e^{-.9m})$.
The sum without $u_0$ of the two incident chords on
these blocks is at most $(2+o(1))W+O(D e^{-.9m})$.
On inactive blocks both chords are at most $\theta$, so (15)
applies also to the translated chord. Since $4\cdot .076=.304$,
choosing $\theta$ small and then increasing the scale yields
$$
                    [E_p]\le .32 W+O_\eta(D e^{-.9m}).         \tag{17}
$$

### The local reference error

We need the following bound with the **same** $\kappa$ as
in the reverse average,
$$
         [S_p(y)(l_p(y)+l_p(y+h))]
                       \ll_\eta \kappa W+D e^{-.9m}.          \tag{18}
$$
Translate the second chord to its own initial vertex, at a
relative weight cost $1+o(1)$ and a negligible end strip.
For each chord advance to the first ordinary time when its
length is at least $.4$, including the current time. If this
takes $v$ steps its initial length was $O(2^{-v})$, by doubling
the lifted arguments below that threshold. Its final site is
in an active block for $\theta=.3$.

For fixed $v$ and $p$ the selector at the original argument
is now a translate of $S_p$ by $-v$ or $-h-v$. The second
estimate in (7) bounds its sum on the entire active block
by $10M\kappa$. The set of active blocks uses all primes
together. Thus even after dropping the restriction to the
particular chords that first reach $.4$ at this advance, the
charge is bounded by a constant times
$\kappa 2^{-v}e^{.01v}$ times the active mass in (16).
Sum the geometric series in $v$. Chords that never reach
$.4$ by the final $s$ cost $O(D e^{-.009m^2})$, since their
lengths are $O(2^{s-m^2})$. This proves (18).

### Combining the estimates

To compensate for the shift in each remote average use
$$
    b_p(j)=\left(\mathbb E_r
            \exp\big(-(2rp/D)\psi'(j/D)\big)\right)^{-1}.
$$
This lies in $[e^{-8\delta},e^{8\delta}]$. Multiply (11) by
$S_p b_p(j) A(j,s)$ and sum, using $R_p\ge d_p-E_p$.
The local terms are $o(\kappa W)+O_\eta(D e^{-.9m})$ by (18).

In a remote term change variables to the receiving site
$y=t_0+jh_0+s$. Except in end strips the ratio of the
incoming weight to $A(j,s)$, before multiplying by $S_p$, is
$$
  b_p(j-2rp)\frac{A(j-2rp,s)}{A(j,s)}
     =(1+o(1)) b_p(j)\exp\big(-(2rp/D)\psi'(j/D)\big).
$$
Indeed $2rp/D\le8$ and $|\psi''|\le\delta/\sqrt m$.
The right side without $1+o(1)$ averages to one by definition.
After multiplying by $S_p(y-2rh)$ the average is
$(1+o(1))\kappa$, uniformly. To see this partition the rows
into $\lfloor\sqrt m\rfloor$ nearly equal intervals. The
exponential varies by a relative $o(1)$ on each interval
by $|\psi'|\le\delta$, so the subinterval version of (7)
applies. The missing and extra end strips cost $O(D e^{-.9m})$.
Consequently
$$
   (1-o(1))\kappa [d_p]
    \le (1+o(1))\kappa [E_p]+o(\kappa W)+O_\eta(D e^{-.9m}).
$$
Even after division by $\kappa=m^{-2+o(1)}$ the last cost
is $O_\eta(D e^{-.8m})=o(1)$, since
$D=\exp((.8\ln2+o(1))m)$. As $.32<.49$,
(14) and (17) imply $W=o(1)$. A chord of any fixed positive
length at $t_0$ would give $W\gg M$ by (13). We conclude
$$
       x_p(t_0)=1+o(1)
           \qquad (p\in\mathcal P,\ t_0\text{ in the middle half of }I)
                                                                  \tag{19}
$$
uniformly.

## 7. Both gains at one start

Fix any retained prime and write $x_p(t)=e(v(t))$ with
$v(t)$ centered in $[-1/2,1/2)$. By (19) this lift doubles
as a real number throughout the middle half of $I$. It is
therefore either zero throughout or of one fixed sign.
Let $R=2N-1$. On the middle quarter we have
$$
 \begin{aligned}
       e(Y_{r,i}(t))&=\overline{\Xi(t)}^{\,i}e(a_{r,i}(t)),\\
       a_{r,i}(t)&=(2^{2rh}-2^{ih})v(t).
 \end{aligned}                                                \tag{20}
$$
All the $a_{r,i}$ are $O(2^{-c|I|})$ for some $c>0$ by taking
the additional ordinary advances still available before the
right end of the middle half. In particular
$$
   |a_{r,i}|\le 2^{1-2(R-r)h}|a_{R,i}|,\qquad
          \tfrac12 |a_{r,0}|\le |a_{r,1}|\le |a_{r,0}|.
$$
All the nonzero terms have the same sign $\sigma$, taken to
be $+1$ if all vanish.

On any progression of $N$ starts of stride $2h$ in the
middle quarter, a positive proportion have
$$
                \sigma\sin(2\pi U_{R,i}(t))>.1
                                 \qquad(i=0,1) .              \tag{21}
$$
This is the omission law of §2 on the translated progression
of last-row inputs, with the two $O(1/B)$ reference tails.
At each such start Taylor expansion in (20) at reference
zero gives
$$
 N g_{0,p}(t)=2\pi a_{R,0}\sin(2\pi U_{R,0})
                  +O(2^{-2h}|a_{R,0}|+|a_{R,0}|^2).
$$
In particular $g_{0,p}\gg |a_{R,0}|/N\gg H_0$.

If $\Xi$ is identically one the same expansion gives
$g_{1,p}\gg H_0$ there and $H_1\le H_0$.
If $\Xi$ is nontrivial, some residue modulo $2h_0$ has its
argument of norm at least $1/3$ in turns. Otherwise the
centered arguments would double without wrapping throughout
a period. Choose the progression in (21) in a class modulo
$2h$ above that residue. Such progressions fit since
$2Nh\le 4T$. Throughout it, writing $\Xi(t)=e(\xi)$,
$$
        g_{1,p}(t)=\rho(1-\cos(2\pi\xi))+o(1)>1.25
$$
by (20) and $3\rho/2>1.25$. In either case the two bounds
contradict the assumed failure of (1) for $c_X\to0$.
This proves the theorem.

### Shorter intervals

Uniformly for $1\le\delta\le B/20$ and $|I|\ge10mT/\delta$,
we may replace the right side of (1) by
$$
           c_\eta\big(e^{-8\delta}H_0+J_i+\Lambda H_i\big).
$$
Indeed in the contradiction proof the local coefficient on
$l_p(t)+l_p(t+h)$ in (11) is then
$O(m^{-1/2})+O(c_X e^{-8\delta})$ by (10).
Use this $\delta$ throughout §6. The weight still varies by
a relative $o(1)$ across $O_{\eta,\theta}(M)$ sites, since
$\delta/N=o(1)$. The constants in (14)–(18) remain uniform.
After multiplying by $b_p(j)\le e^{8\delta}\le m^{2/5}$ the
local coefficient still tends to zero. All end strips including
this multiplier have weight $O(D e^{-.9m})$ since
$\delta\sqrt m+O(\delta)=o(m)$. In the remote terms the
Taylor and partition errors are $O(\delta/\sqrt m)=o(1)$
relatively. This proves (19) as before and the same argument
at the last row gives the contradiction. Taking $\delta=B/20$
gives the stated shorter interval.

## 8. When both linear coefficients can be fixed

The proof identifies a necessary condition for failure of
the stronger assertion
$$
                 g_{i,p}(t)\ge c\,(H_0(t)+H_i(t)),
                                    \qquad i=0,1.             \tag{22}
$$
Suppose that with $c=c_X\downarrow0$ a fixed positive fraction
of primes has no such start. The model in §2 still applies.
Its parity factor must be **nontrivial** for all sufficiently
large scales on that sequence, yet satisfy
$$
              \min_{0\le t<2h_0}|1-\Xi(t)|\longrightarrow0 .
$$
In particular a bounded order for the root of unity
$\Xi(0)$ is impossible.

Indeed if $\Xi\equiv1$ along a subsequence, then
$L_i(t)=l_p(t+ih)$ for both references. In this case
$H_i\ll \mathcal A_p l_p +l_p(t+ih)$ directly and
$\Re(V_i(Q_i-1))\le o(1)l_p(t+ih)$ since
$\Re V_i>0$ and $\Im V_i=o(1)$. Thus (11) holds at **every**
start on the controlled interior. Use $S_p=1$, $\kappa=1$,
in §§5–7. This gives (19) and then (22) at the starts of
(21), a contradiction.

If instead $|1-\Xi(t)|$ stays uniformly bounded below on a
subsequence, (19) follows at once from the periodic model.
The nontrivial case of §7 then gives (22), again a contradiction.

For general nontrivial $\Xi$ the term linear in $L_1$ in (10) uses
the signed reference tail. That tail is uniformly $O(1/B)$.
The argument therefore leaves open a fixed positive linear
coefficient for both references without an additional condition.

## 9. A limitation even with a common scalar across all steps

One can test how much follows from the exact frequency formula
in §1 and the true omissions alone. Keep **all** $U_{r,i}(t)$
unchanged, but allow $S$ in that formula to be an arbitrary real
$S_*$. Thus in this section only, use
$$
 \begin{gathered}
 \alpha=-(2^G-1)S_*,\\
 Y_{r,i}(t)=2^t(2^h-1)(2^{2rh}-2^{ih})\alpha\pmod1,
 \qquad A_{r,i}=U_{r,i}+Y_{r,i},
 \end{gathered}                                               \tag{23}
$$
and form $g_{i,p},H_i,J_i$ by the same definitions.
All the doubling identities for the complete discrepancies are
preserved. The same scalar is used at all starts, rows and
steps.

**Example.** At every sufficiently large scale and every legal
gap one can choose $S_*$ so that a proportion $1-o(1)$ of
the legal primes satisfy, at **every** start in the full scan,
$$
      H_0,H_1>0,\qquad
          \min_{i=0,1}\frac{|g_{i,p}|}{H_i}\ll\frac1B .         \tag{24}
$$
One can even use a single irrational $S_*$ at unbounded scales
with one prescribed legal gap per scale. Thus a fixed linear
coefficient for both references would have to use some further
property of the actual series. The example makes no assertion
that its $A_{r,i}$ are phases of the finite divisor sums.

### A periodic component and displaced increments

Choose primes $q\in[B/(200\ln 2),B/(100\ln 2)]$ and
$K'\in[\sqrt m,2\sqrt m]$, and put
$$
 R=4q,\qquad a=R/2,\qquad H=RK'.
$$
Thus $H\mid h_0$, $h_0/R$ is odd and
$m^{.02}\le 2^R\le m^{.04}$. Recalling $Q=2^{h_0}$, set
$$
 \alpha_0=\frac{K_0}{(Q-1)(Q^2-1)},\qquad
                K_0=\frac{Q+1}{2^R+1}\in\mathbb Z .
$$
By (4), the contribution of $\alpha_0$ to (23) is exactly
$-i\xi(t)$ modulo one for reference index $i$, where $\xi(t)$
is the centered representative of $2^t/(2^R+1)$.

Take an even $P$-smooth integer $A_*\sim M$, for instance
$$
       A_*=l\lfloor M/l\rfloor,\qquad
                    l=2^{\lfloor .99\log_2 M\rfloor}.
$$
The other factor is $O(m^{.03})$. Restrict attention to
legal $p$ with $A_*+1<p<2A_*$. This excludes $O(l+1)$
primes, a negligible proportion.
For $j\ge0$, $0\le\tau<h_0$, define
$$
 \begin{aligned}
   c(j,\tau)&=\#\{n\ge1:n A_*\le j,\quad
                         \tau\equiv a-Rn\pmod H\},\\
   \alpha_1&=\sum_{j\ge0}\sum_{0\le\tau<h_0}
                   2^{-jh_0-\tau-1}c(j,\tau).
 \end{aligned}
$$
Use $\alpha=\alpha_0+\alpha_1$ modulo one. The series converges
absolutely and its coefficients are integers.

For $t=jh_0+\tau$ let $q_d=\lfloor(\tau+d)/h_0\rfloor$.
A nonnegative real representative of
$2^t(2^h-1)\alpha_1$ modulo one is
$$
 X_p(t)=\sum_{d\ge0}2^{-d-1}
    \#\{n\ge1:j+q_d<n A_*\le j+q_d+p,\quad
                        \tau+d\equiv a-Rn\pmod H\}.          \tag{25}
$$
Indeed the prefixes are integral, translation by $h$ adds
$p$ to the first index and $H\mid h_0$. Each count is zero
or one since the congruence fixes $n$ modulo $K'$ whenever
it has a solution and $K'A_*>p$. The only possible terms
have $d=d_0+vR$, $v\ge0$, with $d_0\in[0,R)$ congruent to
$a-\tau$ modulo $R$. Denote the indicator for $d=d_0$ by
$B_p(t)$ and write $w_*=2^{-d_0-1}$. Thus
$$
 X_p(t)=w_* B_p(t)+O(w_*2^{-R}),\qquad
 Y_{r,i}=X_p(t+2rh)-X_p(t+ih)-i\xi(t)\pmod1 .                 \tag{26}
$$

### Sampling on smooth residue classes

At fixed $t$, $X_p(t+2rh)$ depends only on $r$ modulo $K'A_*$.
In (25) shifting $j$ by $K'A_*$ just shifts each possible
$n$ by $K'$, and $n\ge1$ is automatic from the lower endpoint.
For each given $v\ge0$ the term at $d=d_0+vR$ is present in
a proportion $\asymp1/K'$ of rows. Indeed the admissible
$j+2rp+q_d$ form one interval of length $p$ modulo $K'A_*$.
The stride has gcd two with $K'A_*$, so a full orbit has
$p/2+O(1)$ hits and length $K'A_*/2\ll m^{3.5}\ll N$.
In particular the groups with $B_p(t+2rh)=1$ and $0$ have
circular separation at least $w_*/2$ in (26), since
$w_*\le1/2$. The triangle inequality gives $H_i\gg w_*/K'$
for either reference.

By §2 the proportion failing $|\Im W_p|\le1/m$ anywhere
is $o(1)$, since its upper limit is bounded by every fixed
positive number. Discard these primes. On each row class
the conditional mean of $w_p(t+2rh)$ differs from $W_p(t)$
by $O(m^{-6})$. To see this apply the
[full record calculation](paired-intact-joint.md#2-the-omitted-remote-mean-on-each-class-modulo-h)
at the same $t$ to both samples. The fixed divisibilities
through $P$ and at $p$ agree. The additional factor $K'A_*$
in the stride is $P$-smooth, so the product model at every
other prime is unchanged. The sample sizes are at least
$N/(2K'A_*)$, which still makes the counting error
$\exp(O(B^3))K'A_*/N$ negligible. The same linear factors
can be frozen in both samples within $O(Nh)$, and the
truncation errors are still $O(m^{-6})$.
Since $T_i=O(1/B)$, the conditional mean of $e(U_{r,i})$
has imaginary part $O(1/B)$. On each class $Y_{r,i}$ is
constant. Taking the real part after multiplying this
conditional mean by $1-e(Y_{r,i})$ gives
$$
             |g_{i,p}|\le 2\pi^2 J_i+O(H_i/B).                 \tag{27}
$$

### One small ratio at every start

If $d_0\ge R/10$, then $J_0/H_0\ll w_*\ll 2^{-R/10}$
by (26). Otherwise $\tau\bmod R=a-d_0\in(.4R,.5R]$, so
$$
               2^{-.6R-1}\le|\xi(t)|\le 2^{-.5R}.
$$
This uses $2^R\equiv-1\pmod {2^R+1}$ and $R\mid h_0$.

* If $B_p(t+h)=0$, then off $O(1/K')$ of the rows we have
  $Y_{r,1}=-\xi(t)+O(w_*2^{-R})$ modulo one. Hence
  $H_1\gg|\xi(t)|$ and
  $J_1/H_1\ll |\xi(t)|+1/(K'|\xi(t)|)$.
* If $B_p(t+h)=1$, then $B_p(t)=0$ since $K'A_*>2p$.
  The displacement $-Rn$ in (25) ensures that
  $$
            w_*2^{-2R}\le X_p(t)\ll w_*2^{-R}.
  $$
  Indeed let $n$ give the hit at $t+h$, and put
  $z=n A_*-j-q_{d_0}\in(p,2p]$. If $z\le p+A_*$ use
  $n-1$ at $d_0+R$ in (25). Then $z-A_*\in(p-A_*,p]$.
  If $z>p+A_*$ use $n-2$ at $d_0+2R$, since
  $z-2A_*\in(p-A_*,2p-2A_*]\subset(1,p)$.
  These choices preserve the congruence and the increase
  in $q_d$ is at most one. Off $O(1/K')$ of the rows
  all three terms $v=0,1,2$ are absent remotely, so
  $X_p(t+2rh)\ll w_*2^{-3R}$. It follows that
  $H_0\gg X_p(t)$ and
  $$
     J_0/H_0\ll X_p(t)+\frac{w_*^2}{K' X_p(t)}
                    \ll 2^{-R}+2^{2R}/K'.
  $$

In every case the indicated ratio is $m^{-\Omega(1)}$.
This proves (24) by (27).

Finally all the inequalities in (24), with an enlarged
absolute constant, persist on an open interval of $\alpha$
by continuity and finiteness at each scale. Given any open
interval for $S_*$, at sufficiently large scales
$S_*\mapsto -(2^G-1)S_*\bmod1$ maps it onto the circle.
Inductively choose increasing scales and nested closed
subintervals with nonempty interior on which (24) holds,
excluding the next rational at each stage. Their intersection
gives the claimed irrational choice.
