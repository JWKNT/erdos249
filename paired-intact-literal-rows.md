# Literal bands at every physical start

At the divisor scale $X^{.35}$ the first two factorial moments
and joint digits at the hits hold even jointly with the true
omission. The moments and digits reach $X^{.4}$, the square root
of the row count. At smaller powers more marked moments give a
deterministic comparison of two literal deletion sets. Their
average signed gain can be forced above $.19836$ at reciprocal
cost $O((\ln m)/m)$, even if one set is empty.

The start $t$ is fixed arbitrarily on the original scan.
The only averaging is uniform over rows $N\le r<2N$.
Write $m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$, $P=m/10$,
$\Pi=\prod_{p\le P}p$, $h=2p_*\Pi$, $N=\lfloor X^{.8}\rfloor$,
$e(x)=\exp(2\pi\mathrm i x)$.
Keep all parameters, signs, references and phases $A_i,U_i$
of [Literal Band](paired-intact-literal-band.md), taking
$g_i(E)=\Re\mathbb E_r(e(U_i)-e(A_i-Z_E))$. In particular
$\rho=\exp(-1/(8\ln 2))$. Write $H=2h$ for the row stride,
$\sigma=.1/\ln 2$ so $H=X^{\sigma+o(1)}$, and set
$$
 0<\delta<.4,\quad D=X^\delta,\quad M=\lfloor\log_2 D\rfloor,
 \quad y_d=4\delta e^{-\gamma_E}\frac mB(d/D-1).
$$
Here $\delta$ is fixed. Let $E(J)=\{d:y_d\in J\}$ for a fixed
bounded finite union $J$ of intervals. This still costs
$(e^{\gamma_E}/(4\delta))|J| B/m+o(B/m)$ in reciprocal sum.
A label $\ell$ consists of column $b\in\{0,h,G,G+h\}$ and depth
$1\le j\le L$. Its input is $n_\ell=t+b+j+Hr$.
Write $Z_E$ for the signed turn removed at all four remote
columns through $L$ using the same integer set $E$ at every
position. Both original references are unchanged.
A hit requires $d\mid n_\ell$, $d\in E(J)$ and
$(n_\ell/d,\Pi)=1$ as in the actual proper-divisor sum.
Its mark is $\varphi(d)/2^j$ modulo one, optionally with the
original sign. Here and below the omitted list retains all terms.

## 1. Results

First take $\sigma<\delta<.4$, e.g. $\delta=.35$.
For any fixed $k$ with $k\delta<.8$, count ordered tuples of $k$
hits at distinct labels through $M$, using arbitrary fixed sets
$J_1,\ldots,J_k$. With multiplicity, the mean tuple count is
$\prod_i |J_i|+o(1)$ and the tuple of marks has product Haar law
on this mass. Both assertions are uniform at every start and trial.
One can also test against the true omission unit, obtaining product
law with its usual $\rho\delta_1+(1-\rho)d\theta$ law. The same-label
off-diagonal pairs have expected total $o(1)$, giving the literal
second factorial moment and joint digits on all ordered distinct pairs.

The general case $0<\delta<.4$ has the same conclusions after
excluding divisors supported on primes dividing $H$. This exception
is necessary since one slot can have most of a divisor forced by
the stride. All exceptional terms through the full depth $L$ can
be kept in $Z_E$. They act by a common rotation in the following
results. In both cases restrict the same-label statement to the
retained divisors.

Suppose $(K+1)\delta<.8$ and $K\ge2$ is an integer. Set $E=E(J)$,
$F=E(J')$, $\lambda=|J\triangle J'|$, and
$$
 p_K(\lambda)=\sum_{a=1}^{K-1}
      \frac{\lambda^a}{a!}
      \max\left(0,\sum_{u=0}^{s_a}\frac{(-\lambda)^u}{u!}\right),
 \qquad s_a=\max\{u\le K-a:u\text{ odd}\}.
$$
Every subsequential limit of $e(Z_E-Z_F)$ dominates
$p_K(\lambda)$ times Haar, including jointly with the omission unit
of either reference (product measures). Thus at each fixed start
$$
 \begin{aligned}
  |\mathbb E_r e(Z_E-Z_F)| &\le 1-p_K(\lambda)+o(1),\\
  (g_i(E)+g_i(F))/2
    &\ge \rho-1+(1-2/\pi)p_K(\lambda)-o(1).
 \end{aligned}                                                    \tag{1}
$$
For example $K=5$, $\delta=.13$, $\lambda=1$ gives $p_K=1/2$
and signed gain above $.01667$. For fixed $\lambda$,
$p_K(\lambda)\to1-e^{-\lambda}$ as $K\to\infty$, by the exponential
series and dominated convergence. Thus any fixed gain strictly below
$\rho-2/\pi=.198369\ldots$ is available, still at reciprocal order
$B/m$, by taking $\lambda$ sufficiently large first and then $K$
large and $\delta$ small. The family argument of Literal Band §1
applies verbatim after scaling the interval lengths by $\lambda$.
These pairwise comparisons allow the intact gain itself to vanish.

## 2. Smooth parts on the row progression

Write $A_\ell=\prod_{p\mid H}p^{v_p(n_\ell)}$, $g_\ell=(t+b+j,H)$,
$u_\ell=v_{p_*}(n_\ell)$, and $a_\ell=A_\ell/p_*^{u_\ell}$.
Every eligible divisor is of the form
$$
 d=a_\ell p_*^e v,\qquad 0\le e\le u_\ell,\qquad (v,H)=1,\qquad v\mid n_\ell.
                                                               \tag{2}
$$
Indeed the quotient must be coprime to every prime through $P$.
Call $v>1$ ordinary and $v=1$ exceptional.
For $\sigma<\delta$ an exceptional hit is negligible, uniformly.

Here are the precision details. Put $T=\exp(m/\sqrt B)=X^{o(1)}$.
Outside probability $\ll \exp(-.4m/\sqrt B)$, even after union over
all labels, one has
$$
                           A_\ell/g_\ell\le T.
$$
For every possible $w=A_\ell/g_\ell$, the condition
$w\mid n_\ell/g_\ell$ specifies one class of rows modulo $w$
since all extra powers occur at primes not dividing $H/g_\ell$.
The number of $H$-smooth integers through $5X$ is $\exp(O(m/B))$
by Rankin with exponent $1/B$, bounding the Euler product separately
at $p\le\sqrt m$ and $p>\sqrt m$. The sum of their reciprocal weights
above $T$ is $\le T^{-1/2}\prod_{p\mid H}(1-p^{-1/2})^{-1}$
with logarithm $\le-.5\ln T+O(\sqrt m)$. Rounding costs
$\exp(O(m/B))/N$. The same estimates absorb any fixed power of the
divisor bound $\exp(O(m/B))$, obtained by separating primes through
$\sqrt m$ in the elementary divisor product. Also
$\mathbb E(1+u_\ell)^c=O_c(1)$ for fixed $c$, by the single class
bound for every additional power of $p_*$. This prime divides $H$
once and can divide the input at only one depth per column.

To impose specified exact $A_\ell$ at any fixed number of labels,
first require $A_\ell\mid n_\ell$ and use inclusion and exclusion
on the additional divisibilities by each prime of $H$. This costs
$X^{o(1)}$ congruences, all at primes dividing $H$. Hence, for any
$k$ labels (possibly with repetitions), impose their smooth parts and
also the smooth parts at any bounded number of other labels. For fixed
$v_i$ as in (2) the mean for these constraints and $v_i\mid n_i$
is the actual smooth-part probability times
$$
             \frac{\mathbf 1_{\mathrm{compatible}}}
                       {[v_1,\ldots,v_k]}
$$
up to $X^{o(1)}/N$ by CRT. Here brackets denote lcm and compatibility
means $(v_i,v_j)\mid n_i-n_j$ for all pairs. The error is summable
even with arbitrary bounded weights on the displayed data. There
are at most $D^k X^{o(1)}$ terms including all labels, smooth parts,
exponents and divisors. Thus total errors are power small for
$k\delta<.8$. The argument works also when multiplying the test by
an arbitrary bounded function of those additional smooth parts.

Potential exceptional hits subject to $A_\ell/g_\ell\le T$ require
$g_\ell\ge D/(2T)$. There are boundedly many such labels. Within
each column the pairwise gcds of the $g_\ell$ divide nonzero depth
differences $\le m$. Thus any fixed $q$ such gcds have product
$\le H m^{\binom q2}$ by the lcm bound. Take $q\delta>\sigma$.
Consequently the full exceptional contribution through $L$ may be
included as a rotation determined by these extra smooth parts,
with negligible error as above.

## 3. The ordinary incidences

Put $\eta=B/m$. First consider a label with $g_\ell\le T$ and
$p_*\nmid n_\ell$, called regular. At most $O(B^{3/2})$ labels
are irregular, since in each column
$\sum_j\ln g_\ell\le\sum_{p^a\mid H} (m/p^a+1)\ln p\ll m B$.
In the retained range of §2 the ordinary $v$ at a regular label
run through a band of the form
$$
   \mathcal V(Y,J)=
   \{v>1:(v,H)=1,\ v\in Y(1+\eta e^{\gamma_E}J/(4\delta))\},
                  \qquad Y=D/a_\ell=X^{\delta+o(1)} .
$$
More generally, with $Y=D/(a_\ell p_*^e)$, this is the set for
each choice of $e$ at any label. Uniformly for $Y\ge X^c$
and $Y\le 2D$, for any fixed $0<c<\delta$,
$$
          \sum_{v\in\mathcal V(Y,J)}\frac1v
             =\frac{|J|}{4\delta m}+o(1/m).                     \tag{3}
$$
Indeed the density of integers coprime to $H$ is
$e^{-\gamma_E}(1+o(1))/B$ by Mertens, and interval rounding
costs $2^{\omega(H)}=X^{o(1)}$. For any smaller $Y$ the sum is
$O(\eta)$ by trivial counting since $v>P$. If $v=1$ is also
allowed the uniform bound is $O(1)$.

For $k$ distinct labels use §2 conditionally on all their
smooth parts. For regular labels the sum over $v_1,\ldots,v_k$
may be replaced by independent reciprocal weights with total
error $o(m^{-k})$, even for bounded tests. Indeed every shared
prime in a compatible tuple divides
$\Delta=\prod_{i<j}|n_i-n_j|\ne0$ with $\ln\Delta=O_k(m)$.
Write $s_i$ for the full part of $v_i$ on these shared primes.
For a prime $p\mid\Delta$, $p\nmid H$, allow all vectors of
exponents of maximum $a\ge1$ at weight $p^{-a}$. Including the
zero vectors this has product mass
$$
    \prod_{p\mid\Delta,\ p>P}
       \left(1+\sum_{a\ge1}(a+1)^k p^{-a}\right)
        =1+O_k(1/B),
$$
since there are $O_k(m/B)$ such primes. The mass with
$[s_1,\ldots,s_k]>X^{\delta/4}$ is $O(X^{-\delta/(4B)})$
by weighting with $[s_1,\ldots,s_k]^{1/B}$ and using
$\sum_{p\mid\Delta,\ p>P} p^{-1+1/B}\ll_k 1/B$.
After removing $s_i$, drop all coprimality requirements except
with $H$ in the positive upper sum. The remaining reciprocal
sums at $Y_i/s_i$ are $O(1)$ always, and $O(1/m)$ by (3) for
regular labels outside that tail. This bounds all compatible
shared tuples. For the independent product weights, tuples sharing
any prime (including incompatible tuples) also have negligible
mass. At two regular labels sum the product of the two bounds
$O(\eta/p+1/Y_i)$ and $O(\eta/p+1/Y_j)$ over $P<p\ll\min(Y_i,Y_j)$.
This gives $O(\eta^2/P)+X^{-\delta+o(1)}=o(m^{-2})$.
Apply (3) at the remaining labels.

If $b\ge1$ labels are irregular, discard the large-lcm tail as
before. Regular labels still cost $O_k(m^{-(k-b)})$. At one
irregular label it suffices to save $O_k(\eta)$, allowing $O(1)$
at the others. If $v_i/s_i>1$ there, the interval length and
roughness give this immediately. If $v_i/s_i=1$, then $s_i$
itself belongs to $\mathcal V(Y_i,J_i)$. Configurations with a
shared-prime exponent at least two cost $O_k(1/P)$ by summing
the corresponding Euler tails. Otherwise single out one prime
$p\mid s_i$ and fix all other shared primes first. The remaining
$p>P$ lies in an interval of relative length $O(\eta)$ and costs
$O_k(1/p)$, with total $O_k(\eta)$ even summed over all integers
there. Sum the other configurations by the same Euler bound.
This proves a bound $O_k(\eta m^{-(k-b)})$ for the contribution
with $b$ irregular labels. Averaging the choices of the exponents
$e$ costs a bounded factor by Hölder and §2. Since there are only
$O(B^{3/2})$ irregular labels, the aggregate contribution of tuples
involving any is $o(1)$.

It follows by (3) and $4M\sim4\delta m$ that the mean tuple
count through $M$ is as stated. The ordinary hits at $M<j\le L$
cost $O(\eta)$ in mean absolute turn, by the one-label bound
$O(\eta)$ and summing $O(2^{-j}D)$.

## 4. Repeated labels and replacing counts by indicators

For two distinct ordinary hits at one label and the same fixed
$e$, use the same band, or the union of their bands.
In the CRT model write $v=gx,w=gy$, $(x,y)=1$. Then
$1/[v,w]=1/(gxy)$ and both $x,y>P$ since neither can be
one in a band of ratio less than two. All three factors are
coprime to $H$. Uniformly in $Y\le2D$, this mass is bounded by
$$
 \sum_{g\le 2Y,\ (g,H)=1}\frac1g
       \left(\sum_{x\in\mathcal V(Y/g,J)}\frac1x\right)^2
                    \ll \frac1{mB}.
$$
Indeed for $Y/g\ge m^3$ the inner sum is $O(\eta/B)$ by
the elementary sieve in
[Literal Incidence §2](paired-intact-literal-incidence.md).
The outer sum is $O(m/B)$ by the Euler product through $2D$.
The remaining $g$ have harmonic mass $O(B)$ and inner sum
$O(\eta)$. The total at each label including the diagonal is
therefore $O(\eta)$ and at regular labels $O(1/m)$.
Cross terms between different $e$ cost $O(\eta)$ per choice
by Cauchy, since these masses are second moments on the CRT
probability space of the rough divisibilities. Only $O(1)$ labels
admit such terms, and the choices have bounded moments by §2.
This proves the same-label assertion.

Consider also $k$ distinct regular labels, one carrying two
distinct hits, with $(k+1)\delta<.8$.
In §3 now take only primes shared across distinct labels into
the $s_i$, including all their powers in each coordinate.
Away from the same negligible tail, each other label still
costs $O(1/m)$. At the repeated label, if the two shared parts
are equal, the remaining factors are distinct, so the preceding
bound is $O(1/(mB))$ after dividing their common scale.
If different, Cauchy and the diagonal bound cost $O(1/m)$
and there is at least one shared prime, saving $O(1/B)$.
For the large-lcm tail one may use $O(1)$ second moments,
allowing also a possible remaining factor one. The total
is $O_k(m^{-k}/B)$ plus negligible errors.

Consequently in all tested tuples of $k$ distinct regular labels
with $(k+1)\delta<.8$, one may keep just one ordinary hit per
occupied label at total cost $o(1)$, selecting it deterministically
in the union of the bands. Indeed every discarded tuple is
charged to a tuple with one extra distinct hit at one label.
The actual unit changes by $o(1)$ in mean chord, from the pair
estimate alone. All ordinary hits on irregular labels can be dropped
throughout by §3.

## 5. Uniform interior digits

For every regular label in the interior
$cm\le j\le (\delta-c)m$, $0<c<\delta/2$, every retained
$a=a_\ell$ and fixed nonzero integer $l$,
$$
  \sum_{v\in\mathcal V(D/a,J)}\frac1v
       e\left(\frac{l\varphi(a)\varphi(v)}{2^j}\right)=o(1/m)
                                                              \tag{4}
$$
uniformly. Here $Y=D/a=X^{\delta+o(1)}$.
The reduced denominator $Q$ is a power of two between
$X^{c/2}$ and $YX^{-c/2}$ since $a\le T^2$.
The rational phase is $C\varphi(v)/Q$, $(C,Q)=1$.

Fix $0<\epsilon<\delta/4$. With reciprocal weights on
$\mathcal V(Y,J)$ all but relative mass
$O(1/\ln(\delta/(3\epsilon)))+o(1)$ have a prime factor
$p\in[X^\epsilon,X^{\delta/3}]$. Indeed under the normalized
weights the count of these primes has mean
$\ln(\delta/(3\epsilon))+o(1)$ and variance at most the mean
plus $o(1)$, by Mertens and counting one or two divisibilities
using the sieve by all primes of $H$. The total rounding error
is $X^{-\delta/3+o(1)}$ after normalization, by partial
summation of the reciprocal weights. Repeated factors in that
interval have negligible mass by the same one-prime counts
with $p^2$.

Take the smallest such prime, writing $v=pu$. Require that
all eligible factors of $u$ in this prime interval exceed $p$.
This counts the desired integers, apart from the negligible
cases with repetitions. Now $\varphi(v)=(p-1)\varphi(u)$.
We may replace the weight $1/v$ by $1/Y$ at relative absolute
cost $O(\eta)$ in the total mass.
Split $p,u$ into dyadic intervals of scales $R,U$, so
$RU\asymp Y$ and both lengths are at least $X^{\epsilon}/2$.
For each $u$ the remaining range of $p$ is a fixed bounded
union of intervals with primality imposed, since the minimal
factor requirement just gives an upper cutoff.

Drop the exceptional $u$ with $\Omega(u)>100B$ or any
$\Omega(p'-1)>100B$ for prime $p'\mid u$. By
[Literal Digits §3](paired-intact-literal-digits.md)
their number is $O(Um^{-30})$, and on the rest each $\varphi(u)$
has at most $\exp(O(B^2\ln B))$ preimages. By Cauchy over primes
$p$ and extending the outer square to all integers, the squared
unweighted sum on one box is at most
$$
  O(R)\sum_{u,u'}\min\left(R,
          \left\|C(\varphi(u)-\varphi(u'))/Q\right\|^{-1}\right)
  \ll X^{o(1)} R U(1+U/Q)(R+Q\ln Q).
$$
Indeed use the geometric sum on the intersections of the
allowed intervals, and at fixed $u$ count $u'$ per totient
residue by multiplicity. After dividing by $(RU)^2$, this
saves a fixed power of $X$ since $Q\ll RU X^{-c/2}$. Summing the
$O(m^2)$ boxes, then sending $\epsilon$ to zero, proves (4).

Use (4) in the independent reciprocal model of §3 and sum over
distinct regular labels. Removing the two boundary strips costs
$O_k(c)$ by (3), then let $c$ decrease to zero. Every nonzero
fixed vector character has a coordinate with the cancellation
(4). Fourier approximation now proves the product Haar assertion,
including box tests by boundary approximation. Bounded factors
depending on the labels, their smooth parts, any fixed number of
additional smooth parts from §2, and the sign or interval of each
hit are allowed in these centered character estimates, by
partitioning the fixed bands. Thus the exceptional terms really
can be retained as rotations of the ordinary sum of marks.

## 6. Independence from the true omission

For $1\le |q|\le\exp(C\sqrt B)$ use [Poisson](paired-poisson.md)
with
$$
    z=|q|X2^{-L}\le 2m e^{(C+1/4)\sqrt B},\quad
    U_0=m e^{(C+2)\sqrt B},\quad
    K_0=\lceil(C+2)\sqrt B/\ln2\rceil.
$$
The reference error after $m$ is $O(1/B)$ in turns, so we use
only fixed $q$ for the full omission $U_i$. The varying $q$
statement here concerns just the remote omission. The following
argument permits any bounded hit weight from the data of §2.

Work with $k$ distinct regular labels. Restrict to pairwise
coprime $v_i$ and discard $v_i$ having a prime factor in
$(P,U_0]$. These restrictions cost $o(1)$ in total tuple mass,
by §3 and (3) applied to each scale $Y_i/p$ with the factor
$1/p$, since $\sum_{P<p\le U_0}1/p=o(1)$.
For one omitted input $n$ and $w=P$ or $U_0$, we have
$$
 \mathbb E_r\sum_{\rm tuples}
            \sum_{p\mid n,\ p>w}1/p
    \ll 1/w+1/p_*+m^{-2}+o(X^{-c_1})                         \tag{5}
$$
on the retained tuples for some $c_1>0$. Indeed $p_*$ contributes
at most $1/p_*$. Primes above $m^3$ cost $O(m^{-2})$ pointwise.
At other primes not dividing any $v_i$, CRT gives the extra $1/p$
probability, with rounding errors still power small after the
polynomial number of terms. For $p\mid v_i$ the tuple already
costs an extra $O(1/p)$, using (3) at $Y_i/p$ as before.
For distinct primes in $(P,U_0]$ CRT gives the product probabilities
whenever both divide $n$.

Consequently the reduction in Poisson §2 to the first $K_0$
slots and primes $(P,U_0]$, linearized at each division, costs
$o(1)$ in total mean chord under the tuple measure. In detail,
the discarded slots through $3m$ cost $O(z2^{-K_0}/P)$ from
(5), further slots exponentially little, removed primes on the
retained slots cost $O(z(U_0^{-1}+m^{-2}))$, and linearization
costs $O(z/P^2)$ by the two-prime estimate. The small-prime
Euler factors are fixed for the whole row progression, and the
linear prefactor can be frozen as in Poisson §2 at power-small
cost.

The prime collisions and small-prime exclusions in Poisson §3
cost the same $o(1)$, by CRT at each such prime. For its expansion
(7) take degree $\lceil B\rceil$. This costs only $X^{o(1)}$
additional terms, and all primes used are coprime to $H\prod v_i$.
For each prescription CRT thus gives exactly the independent label
probabilities times the tuple mass up to power-small total rounding
errors, also for the positive bound on stopped terms in (7).
The common model product in Poisson §4 is
$\exp(-2(1/4+\ln|q|/\sqrt B)^2/\ln2)+o(1)$.
Hence inserting the true omitted character at fixed nonzero $q$
in any of these tuple tests simply multiplies its expectation by
$\rho$ up to $o(1)$. This proves the asserted independence in
continuous tests. It also holds after the replacement in §4 under
its hypothesis, since the unit is bounded.

## 7. From tuples to a lower Haar component

Ignore the negligible errors of §§2–4, including ordinary terms
deeper than $M$. Use one selected ordinary hit per occupied regular
label in the symmetric difference, through $M$, and let $R$
count these labels. Give each selected hit the column sign times
its sign in the symmetric difference. Let $W$ be the unit
corresponding to all exceptional terms through $L$ in $Z_E-Z_F$.
For a set $S$ of selected hits write $Z(S)$ for their signed
turn. For any bounded nonnegative continuous test $f$ of two units,
and $1\le a<K$, write
$$
 \mathbf1_{R=a}\,
    f(W e(Z(\mathrm{all})),e(U_i))
 \ \ge\
 \sum_{\substack{S\subseteq\mathrm{all}\\|S|=a}}
   f(W e(Z(S)),e(U_i))
   \sum_{u=0}^{s_a}(-1)^u\binom{R-a}{u}.
$$
This is pointwise by the odd Bonferroni inequality.
For given $u$ the tested configurations on the right are ordered
tuples of $a+u$ distinct labels divided by $a!u!$, the first $a$
being tested and the last $u$ used only for incidence.
By §§3–6 their expectation tends to
$$
 \frac{\lambda^{a+u}}{a!u!}
       \int f\,d\bigl(\mathrm{Haar}\otimes
              (\rho\delta_1+(1-\rho)\mathrm{Haar})\bigr).
$$
Indeed in each nonzero character of the first unit, (4) applies
to at least one selected mark even with the bounded rotation $W$,
and for zero character this rotation disappears. Discard negative
lower bounds and sum over $a$ to get the indicated Haar component.
This argument allows the same bounded continuous test uniformly
over all rotations in either argument by finite nets.

The modulus bound in (1) follows. Pointwise the average of the
two real observed units is at most $|\cos(\pi(Z_E-Z_F))|$.
Its integral on the Haar part equals $2/\pi$ and elsewhere it
is at most one. The omitted mean is $\rho+o(1)$ by Poisson.
This proves the signed bound.

One can also conclude at the exact frequency one that
$$
 \Re\mathbb E_r e(U_i)(1-e(\pm(Z_E-Z_F)))
       \ge \rho p_K(\lambda) -(1-\rho)(1-p_K(\lambda))-o(1)
       =p_K(\lambda)+\rho-1-o(1).
$$
Indeed the Haar product part has mass $p_K(\lambda)$, so the
mixed character expectation has modulus at most $1-p_K(\lambda)$.

## 8. Sharp moments at the row square root

Take now $D=X^{.4}\exp(o(m))$ with $D=o(BX^{.4})$,
$\delta=.4$ in the coordinate $y_d$, and
$M=\lfloor\log_2 D\rfloor$ as before. The first and second
factorial moments and the one- and two-mark product laws of §1
hold, including $D=X^{.4}$. Here the continuous mark tests allow bounded weights
depending on the labels, with no extra smooth observations. If moreover $D=X^{.4}\exp(-f)$ where
$B=o(f)$ and $f=o(m)$, the joint law with the true omission
holds too.

Change the way one imposes the smooth conditions in §2.
Write $g=(n_\ell,H/p_*)$ and $a_\ell=g w$ with $w$
supported on primes of $g$. To count one hit with
$d=g w p_*^e v$ we require exactly this value of $a_\ell$
and only $p_*^e\mid n_\ell$ at the step prime, not the
next-power exclusion there. We may restrict to
$g w p_*^e\le H T$ by the same tail bound as in §2.
Since all step-prime exponents are summed at the end,
their total weight at fixed row is still at most $1+u_\ell$.
For each $g,w,e$ we need at most $2^{\omega(g)}$ congruences
for the smooth conditions, since primes through $P$ not
dividing $g$ cannot divide the input. Also
$Y=D/(g w p_*^e)\ge X^{.25}$ on this range, so there are
$O(Y/m)$ possible $v$ by the same count as (3).
Thus the total number of terms summed over all labels
for a single hit is at most a constant times
$$
     \frac Dm\sum_{\ell}
        \frac{2^{\omega(g)}}{g}\prod_{p\mid g}(1-1/p)^{-1}
                        \ll D/B .                               \tag{6}
$$
The geometric sum over $e\ge0$ has bounded cost.

To verify (6), the summand after $D/m$ is
$$
      \ll\prod_{\substack{5\le p\le m^{.1}\\p\mid n_\ell}}
                                   2/(p-1).
$$
Fix a column. Let $d$ be the product of the primes on the right,
$c(d)=\prod_{p\mid d}2/(p-1)$ for squarefree $d$ supported
in this range. If $d>m^{.2}$ take a subproduct $d'$ between
$m^{.2}$ and $m^{.3}$ greedily. The total contribution of
these labels is
$$
       \ll m\sum_{d'\ge m^{.2}} c(d')/d'
          \ll m^{.9},
$$
by counting multiples of $d'$ and the convergence of
$\sum c(d')/\sqrt{d'}$ on all squarefree integers
with prime factors at least five.
For $d\le m^{.2}$ the possible inputs divided by $d$ lie in
an interval of length $O(m/d)$ and avoid all primes
$5\le p\le m^{.1}$ not dividing $d$. Apply the elementary
Selberg bound of Literal Incidence §2 at $z=m^{.1}$ with
these primes, giving
$$
        \ll\frac{m}{d B}\prod_{p\mid d}(1-1/p)^{-1}+O(m^{.4}).
$$
Indeed the full denominator $\sum_{v\le z}\mu^2(v)/\varphi(v)$
is $\gg B$, and deleting the primes dividing $6d$ reduces it
by at most a factor $\prod_{p\mid6d}(1-1/p)^{-1}$ by splitting
off those prime factors from each summand. Multiplying by $c(d)$
and summing proves (6), since
$\sum_d c(d)\prod_{p\mid d}(1-1/p)^{-1}/d$ converges.

Total CRT rounding in §2 now costs
$O((D/B+D^2/B^2)/N)=o(1)$, also for same-label pairs.
The main terms are unchanged since every exponent $e\le u_\ell$
still corresponds to one hit in (2), up to the negligible tail.
Thus §§3–5 apply directly. For the assertion involving the
omission, CRT errors in §6 are multiplied by fixed powers of
$m$ if we stop the Poisson expansion at a sufficiently large
fixed degree and let this degree increase after taking limits.
This is harmless under $B=o(f)$.
