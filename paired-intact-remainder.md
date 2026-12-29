# First harmonics of the entire remaining sum

Split the actual proper divisors as in [Early Band](paired-intact-early-band.md).
There the sublist has a small first harmonic at every start.
Here we bound the first harmonic of **the whole complement**,
in mean absolute value on every short block of consecutive starts.
We can keep the original true omissions, both references and all
the original rows. The comparison still uses the original odd
pairing.

The uncertainty about a single initial turn costs at most one
bit per time. New prime factors at the moving cutoff give nearly
uniform rotations before that turn is disclosed. The entropy bound
below allows the direction of the test to depend on a fine word
of the initial turn. We also give a stronger bound without that
disclosure.

Neither estimate forces separation for the intact sum. Two
sublists with small first harmonics can cancel exactly after
subtracting the true omission.

## 1. The result

Use the [original trial](paired-disjoint.md#1-the-statistic)
at an integer scale $X$. In particular
$$
 \begin{gathered}
  m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad
  P=m/10,\quad \Pi=\prod_{q\le P}q,\quad h=2p_*\Pi,\quad
  d_0=2h,\quad N=\lfloor X^{.8}\rfloor,\\
  L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor,
  \qquad W=\lfloor c\sqrt{\ln X}\rfloor,\qquad
  Y=e^W,\qquad K=\lfloor W/10\rfloor .
 \end{gathered}
$$
Products over $q$ are over primes. Use any legal strict gap
$G$ of that trial, so $m^{1.08}\le G\le .075X$, and any
$p_*\in[m^3,2m^3]$ prime not dividing any $G+j$ with
$|j|\le3m$. Take any block $t+s$, $0\le s<K$, inside
the consecutive scan $3n-3+j$ with $4\mid n$,
$.852X\le n\le .878X$ and $0\le j\le11$. The row $r$ is uniform on $N\le r<2N$.
Write $\mathcal U=\{0,h,G,G+h\}$ and $\sigma_u=+1$ at $0,G+h$,
$-1$ at $h,G$. Use
$$
 F_z(n)=\prod_{\substack{q\le z\\q\mid n}}(1-1/q),
 \qquad \chi_z(n)=\mathbf1_{\text{no prime through }z\text{ divides }n},
 \qquad V_z(n)=nF_z(n)-\varphi(n)-\chi_z(n).
$$
By [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation)
this sums $\varphi(d)$ over $1<d<n$, $d\mid n$, with all prime
factors of $n/d$ exceeding $z$. Put
$$
 D_l(x)=\sum_{j=1}^l 2^{-j}\sum_{u\in\mathcal U}\sigma_u V_P(x+u+j)
                 \qquad(l=L,m,\infty).
$$
At $x=t+s$, for $i=0,1$, set
$$
 \begin{aligned}
 A_{i,s}&=D_L(x+d_0r)-D_m(x+ih),\\
 U_{i,s}&=A_{i,s}-D_\infty(x+d_0r)+D_\infty(x+ih).
 \end{aligned}
$$
Thus $U_{i,s}$ always denotes the true omission of the **full**
actual comparison. Fix $.1\le a<.1+.8\ln2$. Define $E_{i,s}$
by using the following terms at each input of $A_{i,s}$ with
the identical weights, signs and depths. Use
$$
       \begin{cases}
       V_Y(n),&j\le W,\\
       V_{am}(n),&j>W .
       \end{cases}                                             \tag{1}
$$
This is exactly $A_i-B_i^*$ of Early Band. Optionally assign
the final $W$ slots of each list in full to $B_i^*$, as in
[Early Band §7](paired-intact-early-band.md#7-restoring-the-final-slots-in-full),
using zero there in (1).

Write $e(x)=\exp(2\pi\mathrm i x)$ and use, for example,
$$
       Z_{i,s}= k E_{i,s}+\ell_0 U_{0,s}+\ell_1 U_{1,s}
$$
with integer $1\le |k|\le \exp(o(W))$ and real
$|\ell_0|,|\ell_1|\le e^{.2W}$. All estimates hold uniformly
in the indicated ranges for a sufficiently small fixed $c>0$.
Write $n_*=K-1$.

**Theorem.** We have
$$
 \frac1{n_*}\sum_{s=1}^{n_*}
              \left|\mathbb E_r e(Z_{i,s})\right|
                  \le \boxed{.686}+o(1).                \tag{2}
$$
The numerical constant is verified in §6. One can
equivalently average over all $K$ times, at cost $O(1/K)$.

For $k=1$ and $\ell_0=\ell_1=0$ both references have
**block mean signed gain above $.1489$** for (1) against
the true omitted cosine. Indeed the [omitted mean](paired-poisson.md)
is $\rho+o(1)$ with $\rho=\exp(-1/(8\ln 2))>.83498$.
Since the reference terms are row-independent, the two
row moduli coincide. Thus on at least $.14$ of the times
both complementary cosine means are at most $.8$, for all
large $X$.

There is also a conditional estimate. The record $R$ of §§2–3
below gives the low binary residue of the row and the prime
incidences through $Y$ on the early and terminal parts of each
remote list, with at most one prime name hidden per entering
input. Let $Q_s$ be the four names hidden at time $s$, including
null symbols. Define
$$
 \begin{aligned}
 z_{u,j}&=t+d_0r+u+j,\\
 F_s^*&=\sum_{u\in\mathcal U}\sigma_u
                 \sum_{j=1}^L2^{-j} V_{am}(z_{u,s+j}),\\
 b&=K+\lceil\log_2(2+|k|)\rceil+\lceil\ln K\rceil,\qquad
 J=\lfloor 2^b\{F_0^*\}\rfloor .
 \end{aligned}
$$
One may include a common message $M$ of entropy $o(K)$ bits.
Use the two histories
$$
  \mathcal H_s=(R,Q_1,\ldots,Q_{s-1},M),
              \qquad\mathcal H_s^+=(\mathcal H_s,J).
$$
For any fixed target loss $\epsilon>0$ in the hiding rule, (2)
holds with $\mathbb E_r|\mathbb E_r[e(Z_{i,s})\mid\mathcal H_s]|$
inside the time average and an additional $O(\epsilon)$ on
the right. For the larger history, for every fixed $\lambda>0$,
$$
 \begin{aligned}
 \frac1{n_*}\sum_{s=1}^{n_*}
   \mathbb E_r|\mathbb E_r[e(Z_{i,s})\mid\mathcal H_s^+]|
   &\le
 \frac{\ln I_0(\lambda)+(\ln 2) H_r(J\mid R)/n_*}{\lambda}
                            +O(\epsilon)+o_\lambda(1),\\
 I_0(\lambda)&=\int_0^1\exp(\lambda\cos(2\pi x))\,dx .
 \end{aligned}                                                  \tag{3}
$$
Here $H_r$ is Shannon entropy in bits. The choice $\lambda=2.4$
and $H_r(J\mid R)\le b=K+o(K)$ give the bound $.75336$
for sufficiently small loss and large scale. Indeed
$(\ln I_0(2.4)+\ln2)/2.4=.75335209\ldots$, by summing
$\sum_{j\ge0}1.2^{2j}/(j!)^2$ through $j=12$ and bounding
the remainder by twice the next term. For (2) itself there
is no loss parameter, by letting $\epsilon$ decrease after
the large-scale limit.

Sections 7–9 give further observations and a version with
additional entire inputs assigned to the sublist. In particular
the estimates allow conditioning at each time on the exact first
$\lfloor .95 W\rfloor$ fractional bits of the real readings
$A_{i,s}/X$ and $W$ fractional bits of the true omissions.

## 2. Comparing prime observations with independent residues

We give the details to keep track of conditioning. The proof
uses a comparison law $\mathbb Q$ for the prime observations and
the original row law $\mathbb P$ restricted and renormalized
after discarding $o(1)$ mass. If $\mathcal X$ denotes all the
observations before hiding, we will have, in natural units,
$$
              D_{\rm KL}(\mathbb P_{\mathcal X}\Vert
                            \mathbb Q_{\mathcal X})=o(K).       \tag{4}
$$
For the unmodified complement this follows already from small
total variation error, by discarding observations on which the
true probability exceeds twice the comparison probability.

Give $r\bmod 2^{2W+2}$. At $z_{u,j}$ observe divisibility by
every prime through $Y$ at positions
$$
 1\le j\le W+K,\qquad L-W<j\le L+K+\lceil 1.5W\rceil .          \tag{5}
$$
All the physical addresses are distinct. Indeed $G,h>3m$
in the trial and $|G-h|>3m$ by legality at $p_*$. At primes
dividing $d_0$ the answers are fixed. Given the dyadic class,
all other observations come from at most $20W$ distinct
residue classes per prime on a progression of length
$X^{.8-o(1)}$. Replace its free integer by independent uniform
residues at the primes. Take the dyadic class itself uniform
as well, at total variation cost $O(2^{2W+2}/N)$.

Here is the counting estimate used for the replacement,
as in [Early Band §2](paired-intact-early-band.md#2-a-distribution-estimate-for-many-simultaneous-prime-observations).
For any fixed $\eta>0$, on progressions of length at least
$X^\eta$ with primes dividing the step removed, the joint
observation law has total variation error $e^{-\Omega(W)}$
for small enough $c$ depending on $\eta$. Indeed group the primes
$P<q\le Y$ according to
$W2^{-j-1}<\ln q\le W2^{-j}$. The sum of hit probabilities
per group is at most $C W$ by Mertens. For a sufficiently
large even $D\asymp W$ discard patterns with more than $D$
hits in any group. The independent cost per group is bounded
by $(CW)^D/D!$, and the actual cost by twice that, by counting
$D$ simultaneous hits using the Chinese remainder theorem.
For a retained pattern impose all hits and expand the exclusions
of further hits in each group by inclusion-exclusion through
order $D$. These upper bounds are nonnegative and their product
majorizes the pattern indicator. In the independent law the
relative excess per group is $e^{-\Omega(W)}$, since the next
term is at most $(CW)^{D+1}/(D+1)!$ and avoiding the remaining
hits has probability at least $\exp(-2CW)$.

Over all retained patterns the expanded terms have moduli
$\le\exp(4DW)$, with at most
$(40W)^{O(D\ln W)}=\exp(o(W^2))$ descriptions per modulus
by marking each prime as a prescribed or expansion hit and
assigning it its class. For small $c$ their total number
is $\le X^{\eta/2}$. Rounding every progression count therefore
costs $O(X^{-\eta/2})$. Summing the upper excesses suffices
for total variation. This proves the estimate, including when
some of the primes are already frozen by the step.

For the next replacement fix a large integer $J_0$ depending
on $\epsilon$ and use the bands
$$
     .3\cdot 2^{-j-1}W<\ln q\le .3\cdot 2^{-j}W,
                 \qquad 0\le j<J_0 .
$$
Write $\beta=.3\cdot2^{-J_0}>0$. Exclude from these bands the
prime divisors of $d_0$ and of every nonzero difference of
addresses in (5). The excluded reciprocal sum is
$O(m^3 e^{-\beta W})$ by the total logarithm of these integers.
For the remaining band primes the classes at distinct addresses
are different. In the independent model replace their single
categorical observations by independent Bernoulli hits at
**all** addresses, with probability $1/q$ each. This costs
$O(W^2\sum_{q>e^{\beta W}}q^{-2})=e^{-\Omega_\epsilon(W)}$
by comparing the no-hit, single-hit and multiple-hit probabilities.
This defines $\mathbb Q$. Under this law the dyadic class and
the non-dyadic observations are independent. Formula (4)
follows by the discard described above.

## 3. A new rotation at most times

At each entering input $z=z_{u,W+s}$, $1\le s<K$, find the
first band with exactly one eligible prime hit there. Disclose
that band, hiding its unique prime name. If there is no such
band use a null symbol and keep the complete observation.
The record $R$ gives everything in (5) and the dyadic residue
with just these names concealed. The tuple $Q_s$ gives the
hidden names at time $s$. Under $\mathbb Q$ they are independent
across all columns and times given $R$. Within the indicated
band a name has probabilities $\pi_q$ proportional to
$1/(q-1)$. At each address the probability of a non-null
name is at least $1-\epsilon$ for large $J_0$ and then large
$X$. Indeed the reciprocal sum per band is $\ln 2+o(1)$,
so the single-hit probabilities are bounded below, independently
across bands. The probability under $\mathbb Q$ that more than
$8\epsilon K$ names are null is $e^{-\Omega_\epsilon(K)}$
by the exponential moment bound for independent indicators.
This probability is $o(1)$ under $\mathbb P$ by (4). In general
an event of $\mathbb Q$-probability $q$ and $\mathbb P$-probability
$p$ has $p\ln(1/q)\le D_{\rm KL}+\ln 2$ by grouping into
the event and its complement.

Put $D(n)=V_{am}(n)-V_Y(n)$ and
$$
 T_{u,s}=2^{-W}D(z_{u,W+s})\pmod1,\qquad
 T_s=\sum_u\sigma_u T_{u,s}.
$$
These turns are determined by $R,Q_s$. Evaluate the products
in their formula by odd inversions modulo $2^W$, combining
the possible prime two with the even argument first. The same
rule defines the turns in the independent model. At a non-null
input let $F_0$ denote the product of $(1-1/p)$ over all other
recorded prime divisors at that input. Then
$$
          T_{u,s}=\text{known turn}+2^{-W} z F_0\bar q
                                                   \pmod1       \tag{6}
$$
where $\bar q$ is the inverse of the unknown name. This uses
$q>am$ and $\chi_Y(z)=0$. Call the non-null input regular if
the sum of $v_2(p-1)$ over the other odd primes in $F_0$ is
at most $W/10$.

Averaging over the uniform dyadic class, with the odd prime
observations outside the hidden name fixed, for
$1\le l\le e^{\beta W/20}$ one has at each regular input
$$
 \mathbb E_{\rm dyadic}
      \left|\sum_q\pi_q e(l z F_0\bar q/2^W)\right|^2
                   =\sum_q\pi_q^2\ll e^{-\beta W}.             \tag{7}
$$
Indeed for $q\ne q'$ the valuation of the coefficient of the
dyadic variable in the difference numerator is at most
$v_2(l)+3+W/10+\log_2(e^{.3W})<W$, since $v_2(d_0)=3$ and
$v_2(\bar q-\bar q')=v_2(q-q')$ at the needed precision.
There is a whole number of periods. Markov and a union bound
show that except on $\mathbb Q$-probability
$e^{-\Omega_\epsilon(W)}$ in $R$, all these means have
modulus at most $e^{-\beta W/5}$. The exceptional records
have $\mathbb P$-probability $o(1)$ by (4).

In the true row law the nonregular valuation tests cost
$o(K)$ addresses in expectation. For primes through $P$ their
total valuation over the tested addresses is bounded by
$$
          4\sum_{2<q\le P}(K/q+1)v_2(q-1)=o(W^2).
$$
For the first part even $O(K\ln^2 P)$ suffices. For the
second use the prime number theorem for the first
$\lceil 2\log_2\ln m\rceil$ valuation levels, then the
integer count $P/2^l$ at higher levels. The step prime
adds $O(K\ln m)$. All other primes through $Y$ contribute
at most
$$
 O\left(K\sum_{2<q\le Y}v_2(q-1)(1/q+1/N)\right)=o(W^2)
$$
in expectation. Indeed for a fixed number of levels use
Mertens, and above level $L_0$ bound the reciprocal sum
by $O(2^{-L_0} W)$ by counting all integers in the classes
$1\bmod 2^l$ starting with $1+2^l$. Let $L_0$ tend to
infinity after $X$.

Call a time good when there is a regular non-null address and
the record is outside the Fourier exceptions above. This is an
$R$-measurable condition. We have proved
$$
 \begin{aligned}
 \mathbb E_{\mathbb P}\#\{s\text{ bad}\}&=O(\epsilon K)+o(K),\\
 \left|\mathbb E_{\mathbb Q}[e(lT_s)\mid R]\right|
       &\le e^{-\beta W/5}\qquad
             (s\text{ good},\ 1\le|l|\le e^{\beta W/20}).
 \end{aligned}                                                  \tag{8}
$$
Only one address is needed for the second assertion by the
conditional independence. In particular the conditional
$\mathbb Q$-law of $kT_s$ is uniformly close to Haar measure
against all bounded functions on the circle with bounded
Lipschitz constant. This follows by uniform trigonometric
approximation, for example convolution with a fixed Fejér
kernel of sufficiently high degree, and then (8).

## 4. One word suffices for the whole block

The terminal data in $R$ determine the true remote omissions
in real units to $O(e^{-.9W})$. Indeed in the first
$\lceil1.5W\rceil$ omitted slots replace $\varphi(z)/z$ by
$F_Y(z)$ at cost $O(m/Y)$, by counting prime divisors. In the
linear factor replace $z$ by its value at $r=N$ at cost
$O(d_0N)$ before weighting. The total cost is
$$
 O\left(2^{-L}(Xm/Y+d_0 N+ X2^{-1.5W})\right)
        =O(e^{-.9W})
$$
since $X2^{-L}=e^{o(W)}$ and $d_0N/X=X^{-.2+.1/\ln2+o(1)}$.
This includes the geometric end by $V_P(z)\le z$. The
references are constants over the rows. If the last $W$ slots
are assigned to the sublist, their contribution to $F_s^*$
can also be subtracted using $R$, with error
$O(2^{W-L}(Xm/Y+d_0N))=O(e^{-.29W})$.

The initial word $J$ predicts $kF_s^*$ modulo one at every
time, given $R$. Indeed
$$
   F_s^*-2F_{s-1}^*\equiv
       2^{-L}\sum_u \sigma_u V_{am}(z_{u,L+s})\pmod1
$$
by integrality, and the same terminal estimate predicts this
right side to $O(e^{-.9W})$. Including amplification by $2^K$
the error is $O(|k|2^K(2^{-b}+e^{-.9W}))=o(1)$. Every
$D$ contribution at relative slot $j<W$ is known modulo one
from $R,Q_{<s}$ at time $s$. At slot $W$ the signed $D$
contribution is $T_s$. Consequently
$$
       Z_{i,s}\equiv 2^s k F_0^*+c_s-kT_s+o(1)\pmod1,
                      \qquad c_s\text{ known from }\mathcal H_s .
                                                               \tag{9}
$$
Also $2^s k F_0^*$ is known to $o(1)$ given $J$. The same
representation holds with an arbitrary rotation measurable
from the indicated history added to $c_s$. All approximation
errors here are uniform on retained rows.

For $\mathcal D_s=\mathcal H_s$ or $\mathcal H_s^+$ define
the random quantity
$$
    d_s=D_{\rm KL}\big(\mathbb P(Q_s\mid\mathcal D_s)
                              \Vert\mathbb Q(Q_s\mid R)\big).
$$
The chain rule and (4) give
$$
 \sum_{s=1}^{n_*}\mathbb E_{\mathbb P}d_s
   \le
 \begin{cases}
   o(K),&\mathcal D_s=\mathcal H_s,\\
   (\ln2) H_r(J\mid R)+o(K),&\mathcal D_s=\mathcal H_s^+ .
 \end{cases}                                                   \tag{10}
$$
In detail, without the messages the conditional divergences sum
to the divergence in (4) less the divergence of $R$ alone, by
independence given $R$ under $\mathbb Q$. Adding messages costs
their conditional mutual information with the name vector
given $R$, bounded by their conditional entropy. Conversion from
bits costs the factor $\ln 2$. After restriction to mass
$1-o(1)$, the upper bound on message entropy increases by
$o(K)$, by conditioning on the discard and using the original
$O(K)$ bound. In the final estimates we can return from
$\mathbb P$ to the original row law at cost $o(1)$, since
an expected conditional modulus is the supremum of integrals
against bounded measurable rotations.

## 5. The entropy estimate with the initial word given

Take $\mathcal D_s=\mathcal H_s^+$. At each history choose a
rotation to align the conditional mean in (9). Including the
prediction using $J$, the resulting real test is
$\cos(2\pi(kT_s+\alpha))$ up to $o(1)$ for some known
$\alpha$. For probability measures $P',Q'$ the bound
$$
 \mathbb E_{P'} f
       \le D_{\rm KL}(P'\Vert Q')+\ln\mathbb E_{Q'}\exp f
$$
follows by nonnegativity of divergence from the probability
law proportional to $\exp(f)\,dQ'$. Use the two conditional
laws in $d_s$ and set $f$ equal to the rotated cosine times
$\lambda$. At good times (8) gives
$$
 \lambda\left|\mathbb E_{\mathbb P}
        [e(Z_{i,s})\mid\mathcal H_s^+]\right|
                 \le d_s+\ln I_0(\lambda)+o_\lambda(1).
$$
At bad times replace $\ln I_0(\lambda)$ by $\lambda$.
Now sum using (8) and (10). This proves (3).

## 6. Optimizing over the unknown initial turn

Take $\mathcal D_s=\mathcal H_s$ and align each conditional
mean in (9), including its rotation in $c_s$. Under $\mathbb P$
couple $c_s-kT_s$ successively to independent uniform
turns $\xi_s$. On good times the expected sum of the circular
errors is $o(K)$. Here are details. By (8) any interval
probability under $\mathbb Q$ for $c_s-kT_s$, with $c_s$ held
fixed, differs from its length by $o(1)$, uniformly in the
interval and rotation. This follows by approximating interval
indicators above and below by bounded Lipschitz functions at
any fixed tolerance. By Pinsker's inequality the corresponding
error given the history in $\mathbb P$ is at most
$o(1)+\sqrt{d_s/2}$. Draw $R,M$ first, then at each step
use the quantile map of the conditional turn on $[0,1)$
applied to a fresh uniform $\xi_s$. This gives pointwise
error at most that same bound, since the distribution function
lies within it of the identity. Draw $Q_s$ from its conditional
law given the history and the resulting turn. At bad times
use the true conditional law and an independent uniform.
At the end draw the row from its conditional law. This
generates the true restricted law and the claimed error bound
by (10) and Cauchy.

We may therefore upper bound the sum of the conditional
moduli by
$$
   \mathbb E\sup_{x\in\mathbb R/\mathbb Z}
       \sum_{s=1}^{n_*}\cos(2\pi(2^s x+\xi_s))
                 +O(\epsilon K)+o(K).                         \tag{11}
$$
Indeed the error at each bad time is at most two, and at
good times use the Lipschitz bound. Taking the supremum
permits the actual initial turn $kF_0^*$ with **arbitrary**
dependence on the uniforms.

### Backward recursion

Write $f_0=0$ and recursively on the circle set
$$
 f_{j+1}(x)=\max_{2u=x}\{f_j(u)+\cos(2\pi(u+\xi_{j+1}))\}.
$$
By surjectivity of doubling, the supremum in (11) is
$\sup f_{n_*}$. Every $f_j$ is $2\pi$-Lipschitz by induction
using matching inverse branches. Put
$$
 A_j(u)=\tfrac12(f_j(u)+f_j(u+1/2)),\qquad
 B_j(u)=\tfrac12(f_j(u)-f_j(u+1/2)).
$$
For the rest of this calculation use $A=A_j$ and $D=B_j$
as functions on the circle, unrelated to the arithmetic
readings, and write derivatives explicitly. Then
$$
 f_{j+1}(2u)=A(u)+|D(u)+\cos(2\pi(u+\xi_{j+1}))| .
$$
We have
$$
          |D|\le M_*=\tfrac12\sum_{l\ge1}
                         (1-\cos(\pi/2^l))<.6974 .             \tag{12}
$$
In fact, translate a maximizing backward path ending at $u$
by $\pm 2^{-l-1}$ at depth $l$ back from the endpoint.
Both translated paths end at $u+1/2$. Their average loss at
that depth is at most $1-\cos(\pi/2^l)$. Apply the comparison
also in reverse. For the numerical bound sum through $l=6$
and use $1-\cos z\le z^2/2$ afterwards.

For $|p|\le M_*$ and uniform $\xi$ put
$$
  \Phi(p)=\mathbb E|p+\cos(2\pi\xi)|
    =\tfrac2\pi(\sqrt{1-p^2}+p\arcsin p).
$$
Then $|\Phi'|\le .492$ and
$0\le\Phi(p)-2/\pi\le .334p^2$. Indeed
$\Phi'(p)=(2/\pi)\arcsin p$, so both bounds follow at
$.6974$ from the positive series for $\arcsin$, using
the integrated series in the second bound. One may sum
through degree $31$ and bound the remaining series by the
first omitted term divided by $1-.6974^2$. It follows that
the expected increase of the spatial mean in one step is
at most $2/\pi+.334\,\mathbb E\int D^2$.

### Second moments

Use normalized Lebesgue measure on the circle and put
$$
 a_j=\mathbb E\int |\partial_u A|^2/(4\pi^2),\qquad
 d_j^*=\mathbb E\int |\partial_u D|^2/(4\pi^2),\qquad
 v_j=\mathbb E\int D^2 .
$$
The half-translation preserves $A$ and negates $D$. Thus
the derivatives are orthogonal, and $v_j\le d_j^*$ by the
circle Poincaré inequality. Differentiating the Lipschitz
recursion almost everywhere and integrating gives
$$
 a_{j+1}+d_{j+1}^*
 \le\frac18+\frac14(a_j+d_j^*+2(.492)\sqrt{a_j d_j^*}).       \tag{13}
$$
Indeed the derivative of the cosine has squared mean
$2\pi^2$. All cross terms involving that derivative vanish
by reflection in $\xi_{j+1}$, and the sign in the other
cross term averages to $\Phi'(D)$. The factor $1/4$ comes
from doubling.

To estimate $v_{j+1}$, compare the recursion at $u$ and
$u+1/4$. Write $p=D(u)$, $q=D(u+1/4)$ and let
$C,S$ be the cosine and sine at $2\pi(u+\xi_{j+1})$.
Since $p^2+q^2\le2M_*^2<1$, we have
$$
 \begin{aligned}
 \mathbb E_\xi |p+C||q-S|&=(1+p^2+q^2)/\pi,\\
 \mathbb E_\xi (|p+C|-|q-S|)^2&=(1-2/\pi)(1+p^2+q^2).
 \end{aligned}
$$
For the first identity, averaging the signs conditional on
the magnitudes gives the product of
$\max(|p|,|C|)$ and $\max(|q|,|S|)$. Their positive corrections
to $|C|,|S|$ have disjoint supports. The base integral is
$1/\pi$ and one correction is
$(2/\pi)\int_0^{|p|}(|p|-z)\,dz$, with the analogous other
correction. Expanding the square gives the second identity.

The expected squared integral of $A(u)-A(u+1/4)$ is at
most $a_j$, since $A$ has period $1/2$ and hence
$\int(A-\int A)^2\le \int|\partial_u A|^2/(16\pi^2)$.
The conditional mean difference $\Phi(p)-\Phi(q)$ has
modulus at most $.334M_*^2$. Expanding the square for the
next half-difference and using Cauchy yields
$$
 v_{j+1}\le\frac{1-2/\pi}4(1+2v_j)
                    +\frac{a_j}4+\frac{.334M_*^2}2\sqrt{a_j}. \tag{14}
$$

Take any subsequential limit $a',d',v'$ of the joint time
averages of $a_j,d_j^*,v_j$ starting at $j=0$. All sequences
are bounded by the Lipschitz estimate. From (13) and Cauchy,
$$
          3(a'+d')\le .5+.984\sqrt{a'd'},\qquad v'\le d'.
$$
If $v'\ge .1475$, solving the quadratic in $\sqrt{a'}$ gives
$$
 \sqrt{a'}\le
 \frac{.492\sqrt{d'}+\sqrt{1.5-(9-.492^2)d'}}{3}
                         <\sqrt{.0465},
$$
since the right hand side is decreasing on its domain above
$.1475$. But (14), Jensen and $M_*^2<.487$ then give
$$
 v'\le
 \frac{(1-2/\pi)/4+.0465/4+(.334)(.487)\sqrt{.0465}/2}
                {1-(1-2/\pi)/2}<.1475 ,
$$
a contradiction. The expected spatial mean of $f_{n_*}$
is therefore at most $(2/\pi+.334(.1475)+o(1))n_*$.
Its supremum exceeds its mean by $O(1)$ by the uniform
Lipschitz bound. Since $2/\pi+.334(.1475)<.686$,
(11) proves (2) with its stated conditional version.

## 7. Exact leading digits of the real readings

In (2)–(3) one can also give, for both references at the
current time $s$ and the preceding times, the floor values
$$
        \left\lfloor2^{\lfloor .95W\rfloor}A_{i,s}/X\right\rfloor,
          \qquad \left\lfloor 2^W U_{i,s}\right\rfloor .       \tag{15}
$$
These are ordinary real floors. The first quantity uses the
scale of the real input, so it does not disclose precise
fractional digits of $A_{i,s}$ itself.

Use $R,Q_{<s}$ to approximate the remote terms of $A_{i,s}/X$
through the first $W-1$ slots. All incidences needed there
are known. Replace $V_P(z)$ by $z(F_P(z)-F_Y(z))$ and
freeze $z$ in the linear factor as in §4. Including the
later slots, the error is
$O(2^{-W}+m/Y+d_0N/X)=o(e^{-.68W})$. For $U_{i,s}$ use the
same replacement through the first $\lceil1.5W\rceil$ omitted
slots with error $o(e^{-.97W})$ by the calculation in §4.
The reference terms are known.

We check proximity to floor boundaries in the original row
sample. At each fixed time use the independent residue estimate
of §2 *before hiding*, without the Bernoulli replacement. At one
remote column and the first $\lfloor .05W\rfloor$ slots of
the relevant list or tail use primes
$e^{.43W}<q\le e^{.46W}$, excluding divisors of $d_0$ and
of address differences as in §2. There is a hit with
probability $1-e^{-\Omega(W)}$ by the fixed positive reciprocal
sum and independence. For an upper bound sum over the chosen
slot and prime, changing its hit to a miss. The weight of
the hit compared to that miss is $1/(q-v_q)\le 2/q$,
where $v_q\le20W$ classes are tested at that prime.
This leaves the normalized unmarked law with no further
factor. At fixed unmarked record and slot the predicted
real quantity after inserting the hit has the form
$$
               a_0+b_0/q,\qquad e^{-.036W}\le |b_0|\le e^{o(W)}.
$$
Indeed all other Euler factors have product $\gg1/W$
by Mertens, the relative slot weight is at least $2^{-.05W}$,
and $1\le X2^{-L}\le e^{o(W)}$ in the tail case. The coefficients
are fixed over the possible inserted names, since each starts
as a miss and can hit only that address.

Let $d$ be the relevant bit count and $\gamma=e^{-.68W}$
or $e^{-.97W}$ respectively. On any interval of unit
logarithmic length with lower endpoint $Q$ in the prime range,
at most $O(1+2^d |b_0|/Q)$ boundaries of the floor grid
matter. By differentiation the preimage of each boundary's
$\gamma$-neighborhood has logarithmic length
$O(\gamma Q/|b_0|)$. Even counting all integers, its total
reciprocal cost over the boundaries is thus
$$
         \ll (1+2^d |b_0|/Q)
                (\gamma Q/|b_0|+1/Q)=e^{-\Omega(W)}.
$$
Here $.95\ln2<.68$, $\ln2<.97$ and $\ln2<2(.43)$.
This absorbs summation over the intervals, slots and times.
Consequently the predictions determine all the floors except
on $o(1)$ probability. Conditional test directions can use
the predicted floors at an overall $o(1)$ cost, by bounding
the error on this exceptional event. This argument also works
for the marked version below, since the floor error is bounded
directly on the original, unrestricted rows.

## 8. Including additional complete inputs

Here are optional changes allowing further inputs in the
sublist, thereby removing them from the complement. Fix
$0<\eta<.1$ and take $c$ sufficiently small depending on
$\eta$. Put $J_1=\lfloor\eta m/8\rfloor$. Choose at most
$h_*$ marked addresses $z=z_{u,j}$ among $1\le j\le J_1$
with $h_*^2 B=o(W)$. The choice may use the entire actual row.
For such $z$ set
$$
   g_z=(z,d_0),\qquad R_z=z/g_z,\qquad
   b_z=R_z/P^+(R_z),\qquad M_0=\operatorname{lcm}_{z\ {\rm marked}} b_z ,
$$
where $P^+$ denotes the largest prime divisor. Require
$M_0\le X^{.8-\eta}$ with the empty lcm equal to one.
At each time remove from (1) all the terms at marked inputs
that occur, or any subset specified by $R$ and the common
message $M$. Apply this rule only to the remote columns.
Every original term at the restored inputs now lies in the
sublist. The modified complement obeys (2) and (3), with
the additions to the record and comparison law below. As
in §1 use an additional $O(\epsilon)$ in (2) for selections
specified by the record for one fixed hiding rule. The
unconditional version without this loss applies in particular
to restoring all marked addresses, since their choice can be
fixed independently of the hiding rule.

Give the marks by their indices and $b_z$, and use the
larger dyadic residue $r\bmod 2^{2J_1}$ in §2. Never hide
a prime at a marked address. In the band exclusions of
§2 include all nonzero differences among (5) and the
candidate marks. All these differences are nonzero after
merging coincident indices. This removes $O(m^3e^{-\beta W})$
reciprocal mass at most. We may discard $o(1)$ of the rows
so that at all candidate marks
$$
      \tau(R_z)\le m^4,\qquad v_2(R_z)\le W/100 ,
$$
with $\tau$ the divisor count. Indeed $R_z$ runs on a unit
class modulo $d_0/g_z$, so each divisor condition has
probability $\le 1/d+1/N$. Sum through $O(\sqrt X)$ and
double to get $\mathbb E\tau(R_z)\ll m$, then use Markov
and the union bound. Also $P^+(R_z)\gg X^{.055+\eta}$ on a
mark by the lcm restriction and $g_z\le X^{.145}$. Such a
prime is simple off $o(1)$ mass at all candidates by summing
$1/q^2+1/N$ for the possible squares through $4X$.
The known data thus give all prime factors through $Y$
at each mark, and the exact totient residue modulo
$2^{J_1}$ from $\varphi(g_z b_z)(P^+(R_z)-1)$.
For the quotient modulo $2^{J_1}$ dividing the reduced
form by $b_z$ costs at most $W/100$ further binary places.
The affine parts of $V_Y,V_{am}$ use at most one further
place for the factor at two. Hence every marked correction
is known in (9).

To verify (4) include all candidate labels of marks and
$b_z$ with the indicated count and lcm bounds,
$\tau(b_z)\le m^4$, $v_2(b_z)\le W/100$ and compatible
divisibilities $b_z\mid R_z$. The comparison uses only these
divisibilities on the rows, dropping the primality test on
the quotient and the preliminary tests on $R_z$.
These divisibilities give a class of rows
modulo $M_0$. The sum $Z_*$ of the class probabilities over
labels satisfies
$$
                1\le Z_*\le \exp(O((1+h_*^2)B))=e^{o(K)}.
$$
Indeed include the empty label. For a fixed $M_0$,
$\tau(M_0)\le m^{4h_*}$ and each $b_z$ divides it.
The index choices cost $m^{O(1+h_*)}$. Sum $O(1/M_0)$
harmonically for the classes.

Use the comparison experiment choosing a label with
probability its class probability divided by $Z_*$, then
a uniform row on that class. Call this law $\mathcal L$.
The original row law after the preliminary discard, before
renormalization, is bounded on labels and rows by
$Z_*\mathcal L$. In the comparison experiment make the
independent replacements of §2 conditional on each label.
Use a uniform dyadic residue on the indicated class modulo
$2^{v_2(M_0)}$. Its variation error is
$O(M_0 2^{2J_1}/N)=O(X^{-\eta/2})$ and the remaining
progression length is $\gg X^{\eta/2}$.
Primes dividing $M_0$ have their hits fixed before the
dyadic choice and are removed from the independent tests.
Among the eligible band primes such divisors cannot hit
any unmarked entering site, by the difference exclusions.
Their excluded reciprocal mass is $O(m e^{-\beta W})$.
The resulting law $\mathbb Q$ on observations including labels
has total variation distance $e^{-\Omega_\epsilon(W)}$
from $\mathcal L$. Discard observations where $\mathcal L$
has mass greater than twice the $\mathbb Q$-mass. Their
$\mathcal L$-probability is at most twice the variation
error, so their original probability is $o(1)$. After
normalization $\mathbb P$ on observations is bounded by
$3Z_*\mathbb Q$, proving (4).

In (7) the extra valuation of the dyadic stride is
$v_2(M_0)\le W/100$, well within the strict inequality.
The exceptional valuation count in §3 still uses the original
row law. At most $h_*=o(K)$ further addresses lose their
hidden name. Thus (8) still holds. The proof in §§4–6
now needs no other changes.

## 9. A conditional test with just the leading sign concealed

There is a useful intermediate result when far more of the
entering rotation is disclosed. In addition to $\mathcal H_s$
give at **all** times, including future times, the words
$$
        \lfloor 2^d\{2kT_j\}\rfloor,\qquad 1\le j<K ,
                                                               \tag{16}
$$
where $d\to\infty$ and $d=o(W)$. Thus among the leading
$d+1$ fractional bits of $kT_j$ only the first is concealed.
Write $\mathcal F_{s-1}$ for this enlarged history, and
$\mathcal F_{n_*}$ for the last history including also
$Q_{n_*}$. Then
$$
 \frac1{n_*}\sum_{s=1}^{n_*}
 \mathbb E_r|\mathbb E_r[e(Z_{i,s})\mid\mathcal F_{s-1}]|
                        \le .75+O(\epsilon)+o(1).              \tag{17}
$$
This permits either version of (1), including §8.

To see this, on a good time the $\mathbb Q$-law of $kT_s$
given $R$ assigns any arc of length $2^{-d-1}$ probability
$2^{-d-1}(1+o(1))$. For detail convolve an indicator enlarged
at each end by $\gamma=\exp(-\beta W/100)$ with the Fejér
kernel of degree $\lfloor\exp(\beta W/40)\rfloor$.
Dividing by $1-O(1/(\gamma\exp(\beta W/40)))$ gives an
upper bound by the elementary kernel tail estimate. Use (8)
and also apply the bound to the complementary arc. The total
error is $e^{-\Omega_\epsilon(W)}$. Thus after disclosure
of (16) the two antipodal arcs have probabilities
$1/2+o(1)$ conditionally and the mean of
$\omega_s=e(-kT_s)$ is $o(1)$. Independence across times
given $R$ persists after the separate disclosures. Consequently
(10) holds with the enlarged record in place of $R$ for
the smaller history, since (16) consists of functions of
$R,Q_s$ taken separately at each time. Pinsker, (8) and
Cauchy now give
$$
 \frac1{n_*}\sum_s\mathbb E_{\mathbb P}
   |\mathbb E_{\mathbb P}(\omega_s\mid\mathcal F_{s-1})|
                              =O(\epsilon)+o(1).               \tag{18}
$$

For clarity work under $\mathbb P$ and put
$X_s=e(k2^s F_0^*)$, so $X_{s+1}=X_s^2$. Write
$$
 \begin{aligned}
 a_s&=|\mathbb E(X_s\mid\mathcal F_{s-1})|,\qquad
 b_s=|\mathbb E(\omega_s\mid\mathcal F_{s-1})|,\\
 w_s&=\mathbb E(X_s\mid\mathcal F_s),\qquad
 u_s=\mathbb E(|w_s|^2\mid\mathcal F_{s-1}).
 \end{aligned}
$$
Since $\omega_s$ is $\mathcal F_s$-measurable, conditional
Cauchy after centering gives
$$
 \begin{aligned}
 |\mathbb E(\omega_s X_s\mid\mathcal F_{s-1})|
  &\le a_sb_s+\sqrt{1-b_s^2}\sqrt{u_s-a_s^2}\\
  &\le b_s/4+\sqrt{u_s-a_s/2+1/16}.
 \end{aligned}
$$
For the second line subtract $b_s/4$ and apply Cauchy to
the two coordinates. Also
$|\mathbb E(X_s^2\mid\mathcal F_s)-w_s^2|\le 1-|w_s|^2$
by the second centered moment. Thus $|w_s|^2\le(1+a_{s+1})/2$.
Average the bound using Jensen. The terms in $a_s$ telescope,
leaving at most $3/4+O(1/K)$ from the square root. This
proves (17) by (9) and (18).

The unresolved term in (9) for the intact reading is exactly
the early contribution that was subtracted. Reinstating it
cancels $-kT_s$, the term to which both the entropy and
backward optimization estimates apply. Thus the argument
does not prove a positive gain for $A_{i,s}$.
