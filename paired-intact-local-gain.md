# A local signed comparison with all the original rows

The [signed comparison](paired-intact-signed-mean.md) gives
simultaneous gains at a common physical start, proportional
to the actual discrepancies. We reduce the required interval
length from order $mT$ to $O(T\log^*_2m)$, with the same orders
of gain. The leading constant is sharp in a
[model with an arbitrary common scalar](paired-intact-length-model.md).
Section 5 gives a tradeoff for shorter intervals and §6
improves the second linear term for controlled gaps.

Here $m$ is the bit length, $T=Nm^3h_0$ is comparable
to the distance to the remote rows and $\log^*_2m$ is the
number of applications of $\log_2$ needed to reach a value at
most one.

The point is to use the large chords **at future times** to
discard bad local references at the source. A block of $m^3$
sites contains at most one point of a reverse row progression
at a given step. A single large chord anywhere in that block
costs a fixed amount per site after averaging the steps.
This gives repeated exponential improvement of a local
density bound with only $O(T)$ more room per repetition.

## 1. Statement

Use all definitions of [Signed Mean §1](paired-intact-signed-mean.md#1-statement).
In particular $M=m^3$, $D=NM$, $h_0=2\Pi$, $h=ph_0$ and
$T=Dh_0$. The row discrepancies are the complete turns $Y_{r,i}$
modulo one. Write $H_i,J_i$ for the row means of $\|Y_{r,i}\|$
and $\|Y_{r,i}\|^2$. The signed gain $g_{i,p}$ is the true
omitted cosine mean minus the actual cosine mean. Both means
use all $N$ rows at frequency one and the original odd pairing.

**Theorem.** For fixed $0<\eta<1$ and $0<\epsilon<1$ there is $c_{\eta,\epsilon}>0$
such that at all sufficiently large scales, for every legal
strict gap and every interval $I$ of at least
$(4-2\eta+\epsilon)T\log^*_2m$ consecutive physical starts inside the scan,
all but at most an $\eta$ proportion of legal step primes
have a start $t\in I$ with
$$
   \boxed{\displaystyle
      g_{i,p}(t)\ge c_{\eta,\epsilon}
      \big(H_0(t)+J_i(t)+\Lambda(t)H_i(t)\big)
                   \qquad(i=0,1).}                            \tag{1}
$$
Here $\Lambda(t)$ is defined by (3) of Signed Mean, and
can in particular be replaced by
$$
    \Lambda_*=\frac{B}{m b^{3/2}}\exp(-\sqrt{2(\ln 2)b}),
                  \qquad B=\ln m,\quad b=\ln B
$$
after changing $c_{\eta,\epsilon}$. The start may depend on the prime.
The inequalities allow all discrepancies to vanish.

Suppose otherwise along a sequence with proposed constants
tending to zero. Use the reductions in
[Signed Mean §2](paired-intact-signed-mean.md#2-the-remote-mean-and-its-periodic-approximation).
They require only $|I|/T\to\infty$. Retain a family $\mathcal P$
of $\gg_{\eta,\epsilon} M/\ln M$ failing primes satisfying the imaginary
part estimate, further restricting to a band
$P_0\le p\le1.01P_0$ by pigeonhole. We can require
$$
    p\le \alpha M,\qquad \alpha=\min(2,2-\eta+\epsilon/10).
$$
Indeed by the prime number theorem the proportion above
$\alpha M$ is at most $\max(0,\eta-\epsilon/10)+o(1)$
since legality excludes $O(m^2)$ primes. Keep the loss from
the imaginary part estimate below $\min(\eta,\epsilon/10)/2$.
Use $\sigma=\epsilon/100$ and allow all constants to depend
on $\eta,\epsilon$.
All prime averages below are over this family. Use the
periodic model and notation $x_p,l_p,d_p,T_i,\mathcal A_p$
of that proof. In particular
$$
  x_p(t+1)=x_p(t)^2,\quad l_p=|1-x_p|,\quad d_p=l_p^2/2 .
$$

For a set of possible centers $J$ define
$$
 \delta(J)=\sup_{y\in J}\frac1D
       \sum_{|j|\le\sigma D/2}\mathbb E_p l_p(y+jh_0).
$$
On the concentric interval $J_0$ of length $(1-\sigma)|I|$, rounded
inwards, $\delta(J_0)=o(1)$ by
[the model estimate (8)](paired-intact-model.md#2-most-classes-modulo-each-step)
and Cauchy. In that estimate the parameter denoted by $T$ is our $D$.

## 2. Two tests for the sources

Write $R_p,E_p$ as in
[Signed Mean §4](paired-intact-signed-mean.md#4-the-inequality-at-the-selected-starts),
so that $R_p\ge d_p-E_p$. We use two indicators $S_p$ on
the possible source starts of a row average. They have the
following properties, uniformly on the working interior.
The parameters $\kappa$ and $e_0$ depend on the choice.

1. On any interval of at least $N/m^7$ consecutive rows
   within $[N,2N)$, for $y$ fixed the mean of
   $S_p(y-2rh)$ is $(1+o(1))\kappa$.
2. At every start with $S_p(t)=1$,
   $$
     \mathcal A_p R_p(t)\le o(1)\mathcal A_p l_p(t)
          +C(l_p(t)+l_p(t+h))+C e_0.                         \tag{2}
   $$

For the first test take
$$
    S_p=\mathbf1_{\max_i |T_i|\le m^{-.98}},
            \qquad \kappa=1,\qquad e_0=m^{-1.96}.
$$
The first property follows by Markov and the mean absolute
[tail bound on reverse lists](paired-intact-simultaneous.md#2-a-fixed-fraction-of-favorable-tests-for-every-remote-row),
which is $O(1/(m\ln m)+1/p+m^8B/N)$. For the second property
use the argument at a witnessing reference in Signed Mean §4.
In place of its (10) we only need
$$
    \Re(V_i(Q_i-1))\le -.4 L_i^2+O(m^{-.98}) L_i .
$$
This holds because $\Re V_i>.8$ and $|\Im V_i|\ll m^{-.98}$
on the test, by the imaginary part estimate on the retained
primes. The failure of (1) costs
$$
       o(1)\big(\mathcal A_p l_p+l_p(t)+L_i^2+\Lambda(t)L_i\big)
$$
as there. Absorb the quadratic and complete the square in
the linear term using $\Lambda(t)\ll m^{-.98}$. This proves (2).

For the second test use [the prime selection of Signed Mean §3](paired-intact-signed-mean.md#3-a-signed-reference-tail-with-two-counting-estimates),
with $k$ in the selection reduced to $k'=\lfloor B/(10b)\rfloor$.
In this case
$$
       \kappa=\frac{(\ln2/(3B))^{k'}}{k'!}=m^{-.2+o(1)},
                        \qquad e_0=0.
$$
Indeed $k'/k\to1/10$, so the lower bound on the signed tail
retains a fixed multiple of the original $\Lambda(t)$. The
binomial counts and error estimates there apply verbatim with
the smaller $k'$, including on the stated subintervals since
the CRT rounding cost is still $\exp(O(B^2))/N$. We may omit
the test on the local count there. The second property is (11)
of Signed Mean.

## 3. A local improvement step

Let $J\subset J_0$ have length at least $40T$. Define $J'$
by removing $\lceil(2\alpha+5\sigma)T\rceil$ sites at the
left and $\lceil5\sigma T\rceil$ sites at the right.
There are constants $c_0,C_0>0$ such that for either
test of §2, whenever an integer $1\le A\le 3m$ satisfies
$$
                          A^2\delta(J)\le c_0\kappa ,           \tag{3}
$$
we have
$$
         \boxed{\displaystyle
            \delta(J')\le C_0\big(e_0+\kappa^{-1}2^{-A}\big).} \tag{4}
$$

Fix $t_0\in J'$ and write $y=t_0+jh_0+s$ with
$0\le s\le m^2$. Choose real spatial indices $a,a'$ with
$$
 \begin{gathered}
 a'-a=25D,\qquad a\le-\sigma D,\qquad a'\ge\sigma D,\\
 [t_0+(a-(2\alpha+3\sigma)D)h_0,\
        t_0+(a'+3\sigma D)h_0]\subset J .
 \end{gathered}
$$
Here intervals are taken with their real endpoints. Such a
choice is possible by the two margins at $t_0$ and the length
of $J$. We will use the source and receiving ranges
$$
 \mathcal S_p=[a-2Np-\sigma D,a'-4Np+\sigma D],
 \qquad \mathcal R=[a-\sigma D,a'+\sigma D]
$$
in the $j$ coordinate. Every source shift by $2rp$ lands in
$\mathcal R$. A source $t=y-2rh$ will be used only if
$S_p(t)=1$ and
$$
   l_p(t+v),\ l_p(t+h+v)\le .4\qquad(0\le v\le A).              \tag{5}
$$
Call this smaller indicator $\widetilde S_p$. On (5), the
two initial chords have lengths $O(2^{-A})$ by exact doubling
of their small lifted arguments. Thus the additive error in
(2) is $O(2^{-A}+e_0)$.

**Uniform removal on reverse rows.** For any fixed
$j\in\mathcal R$, $s$ and $p$, the fraction of all rows
with $j-2rp\in\mathcal S_p$ failing (5) is at most
$$
                         C_{\eta,\epsilon} A\delta(J).                    \tag{6}
$$
Indeed tile the $h_0$-spaced indices near $y+v$ by blocks of
$M$ consecutive integers. Both chords are incident at
$t+h+v=y+v-(2r-1)ph_0$. As $r$ varies there is at most
one such point per block. If (5) fails at time $v$ the block
is active for threshold $.4$ in the terminology of
[Signed Mean §5](paired-intact-signed-mean.md#5-controlling-short-intervals).
By (13) there, each such block costs $\gg_{\eta,\epsilon} M$ in the
sum of $\mathbb E_p d_p$ on an enlargement by $O_{\eta,\epsilon}(M)$
indices. These enlargements overlap boundedly. Their union
lies between spatial indices $a-(2\alpha+2\sigma)D$ and
$a'+2\sigma D$ since $M=o(D)$. Cover it with $O(1/\sigma)$
intervals of radius $\sigma D/2$ with integer center indices
$k$ there. The physical centers $t_0+kh_0+s+v$ are in $J$.
Since $d_p\le l_p$, at most $O_{\eta,\epsilon}(D\delta(J)/M)$ blocks
are active. Sum over $v$ and use $D/M=N$ to prove (6).

### From sources to a common receiving weight

Use [the compact weights](paired-intact-simultaneous.md#5-compact-estimates-in-two-coordinates)
with slope $A'/D$, where $A'=2A/\sigma$. Explicitly, use
$$
 \begin{aligned}
 B_p(j)&=\exp\big(-A'\,\operatorname{dist}
                        (j,[a-2Np,a'-4Np])/D\big),\\
 V_p(j)&=\frac1{2Np}\int_0^{2Np}\exp\big(-A'\,
                \operatorname{dist}(j-u,[a,a'-2Np])/D\big)\,du,
               \qquad V=V_{P_0}.
 \end{aligned}
$$
The common weight $V$ satisfies $V/1.01\le V_p\le V$.
For $j\le(a+a')/2$ only the left endpoint matters in the
integral and the integrand decreases weakly with $u$. Varying
the averaging length gives both inequalities. For the other
half use reflection. For $|j|\le\sigma D/2$ we have
$V(j)\ge\sigma/8$ since the integrand is one on an interval
of length at least $\sigma D/2$.

Uniformly on $\mathcal R$ we have
$$
 .97\kappa V(j)-e^{-2A}\le
 \mathbb E_r \mathbf1_{\mathcal S_p}(j-2rp)
       B_p(j-2rp)\widetilde S_p(y-2rh)
                  \le 1.01\kappa V(j).                        \tag{7}
$$
Indeed before (5) and the range restriction the weighted mean is
$(1+o(1))\kappa V_p(j)$. Partition the rows into intervals
of lengths between $N/m^7$ and $2N/m^7$. Apply §2 on each,
using the relative variation $O(A/m^7)$ there. The Riemann
sum has relative error $O(A/N)$ since the logarithm of
the integrand is $A'/D$-Lipschitz. Moreover
$$
           \max_r B_p(j-2rp)\ll A V_p(j).
$$
An interval of length at least $D/A'$ next to a maximizer of
the integrand has values at least $e^{-1}$ times its maximum,
using the longer direction inside the integration interval.
By (6), the relative cost of (5) is at most
$O_{\eta,\epsilon}(A^2\delta(J)/\kappa)$, below $.01$ by taking $c_0$
small enough. Restricting to $\mathcal S_p$ costs at most
$e^{-2A}$ in absolute terms by the definition of $B_p$.
This proves (7).

### The weighted inequality

Use the brackets
$$
  [f]=\sum_{j\in\mathcal R}\sum_{s=0}^{m^2} V(j)e^{-.01s}
                      \mathbb E_p f_p(t_0+jh_0+s),
               \qquad W=[l].
$$
The same estimates as (14) and (17) of
[Signed Mean §6](paired-intact-signed-mean.md#6-a-weighted-comparison-at-each-interior-root)
give
$$
 [d]\ge .49 W-O(D e^{-.009m^2}),\qquad
 [E]\le .32 W+O_{\eta,\epsilon}(D e^{-A}).                               \tag{8}
$$
Here are the weight details. The first bound uses only the
ordinary time weights and $\sum_j V(j)=O(D)$. For the second,
$V$ changes by a relative $o(1)$ across each fixed multiple
of $M$ sites, since $AM/D=o(1)$, and the strips of width
$O_{\eta,\epsilon}(M)$ at the ends have weights $\le e^{-A}$.
Thus the same blocking applies. At each $s$ the total
weight in blocks active at a fixed small threshold $\theta$,
summed also with the weights in $s$, is
$O_{\eta,\epsilon,\theta}(W+D e^{-A})$ by (13) of Signed Mean.
After translating the second endpoint, use (5) of that note
to combine the two incident chords into the single distance
between the neighbors up to $o(1)$ per site. Its (12) on
each active block gives at most $(4\cdot.076+o(1))W$
plus the boundary error. On inactive blocks use its (15)
for each incident chord. Taking $\theta$ small gives the
second inequality of (8).

Sum (2) with weights $B_p(j)e^{-.01s}\widetilde S_p$
over source indices $j\in\mathcal S_p$, $0\le s\le m^2$ and
average over $p$. In the remote terms change variables to
receiving sites. Use (7) on
the nonnegative quantities $d_p,E_p,l_p$, giving
$$
    .97\kappa[d]\le 1.01\kappa[E]+o(\kappa W)
                    +O_{\eta,\epsilon}\big(D(e^{-A}+2^{-A}+e_0)\big).
$$
By (8) and $.97\cdot.49>1.01\cdot.32$ this bounds $W/D$
by the right side of (4), since $e_0=0$ whenever $\kappa$
is different from one. The $s=0$ part of $W$
dominates $\sigma/8$ times the sum defining the density at
$t_0$. This proves (4).

## 4. Iteration and the simultaneous gains

Use successive intervals $J'$ as in §3, starting with $J_0$.
With the first test take
$$
       A=\left\lfloor\min\{3m,\sqrt{c_0/\delta(J)}\}\right\rfloor ,
$$
using $3m$ at zero density. As long as the input density
is small enough, (4) gives for some fixed $C,c>0$
$$
     \delta(J')\le C\left(m^{-1.96}+
                       \exp(-c/\sqrt{\delta(J)})\right).
$$
Indeed if the minimum is $3m$, its exponential error fits
in the first term. Thus for $u=\delta^{-1/4}$, with infinity
allowed, the next value satisfies
$$
                  u'\ge \min\{m^{.47},\exp(u)\}
$$
once $u$ and $m$ are large enough. This follows since
$\exp(cu^2/4)$ dominates every constant multiple of $\exp(u)$.
The starting value tends to infinity. In at most $\log^*_2m$
iterations the density is at most $m^{-1.88}$.

Now use the second test with $A=\lfloor m^{.6}\rfloor$.
Then $A^2\delta(J)\le m^{-.68}=o(\kappa)$, so (4) gives a
density exponentially small in $m^{.6}$. Use the second
test once more with $A=3m$. This yields
$$
                  D\delta(J')\ll_{\eta,\epsilon} D\,m^{.2+o(1)}2^{-3m}
                              =o(1).
$$
All applications fit. Indeed the interval length consumed
after forming $J_0$ is at most
$$
          (\log^*_2m+2)((2\alpha+10\sigma)T+2).
$$
Here $2\alpha+10\sigma\le4-2\eta+.3\epsilon$. Thus from
$|J_0|\ge(1-\sigma)|I|-2$ and the hypothesis of §1, the
final interval still has length $\gg_\epsilon |I|$.
In particular its length divided by $T$ tends to infinity.

A single chord bounded away from zero at any such center
would contradict this last estimate by (13) of Signed Mean.
Hence $x_p(t)=1+o(1)$ uniformly there for every retained
prime. This gives (19) of that note on the final interval. Its
[final doubling argument](paired-intact-signed-mean.md#7-both-gains-at-one-start)
applies there. On the middle half of that interval the residual angles double without wrapping and are
exponentially small in $|I|$. The last remote row therefore
dominates the first gain to linear order, and its omitted sine
has the required sign on a positive fraction of a progression
of $N$ starts. The second gain follows there either by the
same comparison or by choosing the progression where the
parity angle has norm at least $1/3$. This contradicts failure
of (1) and proves the theorem.

## 5. Shorter intervals at a reduced first coefficient

For any $0<\lambda\le1$, possibly varying with the scale, put
$$
 n=\left(\log^*_2 m-\log^*_2(1/\lambda)\right)_+ .
$$
There are $C,c>0$ depending only on $\eta,\epsilon$ such that
on every scan interval of length
$$
                  |I|\ge \big(C+(4-2\eta+\epsilon)n\big)T
$$
the conclusion of §1 holds with
$$
           g_{i,p}(t)\ge c\left(\lambda H_0(t)+J_i(t)
                                      +\Lambda(t)H_i(t)\right)
                           \qquad(i=0,1).                     \tag{9}
$$
For instance taking $\lambda$ to be the reciprocal of any
fixed iterate of $\log_2$ applied to $m$ only requires
$O(T)$ length, with the implied constant allowed to depend
on the number of iterations.

If the assertion fails, take a sequence with $C$ tending
to infinity and $c$ to zero. We again have $|I|/T\to\infty$.
The previous argument applies to the weaker target, with
one extra estimate at the first step. In the first test
of §2 the cost of the witnessing failure is at most
$$
        o(1)\big(\mathcal A_p l_p +\lambda l_p(t)
                               +L_i^2+\Lambda(t)L_i\big)
$$
since $H_0\ll \mathcal A_p l_p+l_p(t)$ and both $J_i$
and $\Lambda(t)H_i$ can be bounded using the remote
average and $L_i$ alone. Thus after completing the square
the entire local error in (2) is $O(m^{-1.96}+\lambda)$.
Apply the weighted argument of §3 once with $A=3m$,
omitting (5). Inequality (7) then needs no density
hypothesis (3), since it uses only the original test
and range restriction. It follows that
$$
                    \delta(J')\ll m^{-1.96}+\lambda .
$$
The original $o(1)$ density bound also persists on $J'$.
Thus $u=\delta(J')^{-1/4}\to\infty$ and
$$
         \log^*_2 u\ge
          \min\{\log^*_2m,\log^*_2(1/\lambda)\}-O(1),
$$
unless the density is zero, in which case there is nothing
to iterate. This uses that any fixed positive power, times
a positive constant, eventually exceeds a logarithm.
Since $\exp(u)\ge2^u$, the first test in §4 needs at most
$n+O(1)$ further iterations. The two final steps and the
contradiction are unchanged. The remaining length divided
by $T$ tends to infinity by the strict margin in the
per-step cost and the divergent choice of $C$.

## 6. A larger coefficient for controlled gaps

For any [controlled gap](paired-gap-primes.md) satisfying
(1) there, both §1 and §5 hold with $\Lambda(t)$ replaced by
$$
       \Lambda_{\rm c}(t)=\frac{k}{m}\Phi(t)
         \gg \frac{B}{mb}\exp\big(-\sqrt{(\ln2)b}\big).
$$
Here $k=\lfloor B/b\rfloor$ and
$\Phi(t)=\max_{1\le j\le u_*,\,e=0,1}
 2^{-j}F_P(t+eG+m+j)$ with $u_*=\lceil\sqrt{2b/\ln2}\rceil$.
The product $F_P$ is defined in (3) of Signed Mean.

To verify the lower bound put $v=\lceil\sqrt{b/\ln2}\rceil$.
We claim
$$
       \prod_{e=0}^1\prod_{j=1}^v F_P(t+eG+m+j)
                                \gg B^{-1}\exp(-C'v).
$$
Primes $q\le B^4$ occur at most $2+2v/q$ times each,
costing $O(\ln b)+O(v)=O(v)$ in the negative logarithm by
Mertens' theorem. For $B^4<q\le P$ each prime can occur only
once per side. The product from first occurrences is
$\gg 1/B$. A second occurrence forces $q\mid G+d$ with
$|d|<v$, so those primes have total reciprocal sum
$O(v/B^3)$ by the controlled-gap condition. Taking the
geometric mean with the weights $2^{-j}$ proves
$\Phi(t)\gg 2^{-(v+1)/2}\exp(-b/(2v))$, as required.

For the second test of §2 choose the primes for the signed
tail in $[2m,4m]$. Exclude divisors of the nonzero integers
$$
               a p h_0+eG+d,\qquad
                |a|\le2,\quad |e|\le1,\quad |d|\le10u_* .
$$
For $a=0$ the excluded reciprocal sum is $O(u_*/B^3)$ by
the hypothesis. For $a\ne0$ each candidate prime $q$ in
the band specifies at most one class of $p$ modulo $q$ per
relation. Counting integers and dividing by the number of
legal primes bounds the proportion in the class by $O(B/q)$.
The mean excluded reciprocal sum is thus
$\ll u_* B\sum_{q\ge2m}q^{-2}=o(1/B)$.
Discarding $o(1)$ of the step primes makes this cost $o(1/B)$
uniformly on the rest, by Markov. This leaves sufficient
reciprocal mass to trim to $(\ln2)/(3B)+O(1/m)$ as before.

The $k'$ prescribed divisors at the chosen input now give
a signed contribution $\gg k'\Phi(t)/m$. Their combined
cost past slot $10u_*$ after the cutoff is
$O(k'2^{-10u_*}/m)=o(k'\Phi(t)/m)$ by the lower bound above.
The other conditional errors from Signed Mean §3 are unchanged.
Only the one-input count in its (8) is needed since we omit
the local count restriction. This proves the second test for
the larger coefficient. The first test still uses
$\Lambda_{\rm c}(t)\ll m^{-.98}$. The remainder of the proof
of both conclusions is identical.
