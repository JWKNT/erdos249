# The intact actual and omitted angles together with Möbius probes

Use [Aggregate Law](paired-intact-aggregate-law.md) for
any fixed legal row, gap, step and reference. Let $I$ be
its start interval, $m=1+\lfloor\log_2 X\rfloor$,
$B=\ln m$, $P=m/10$ and
$L=\lfloor\log_2(X/(m e^{\sqrt B/4}))\rfloor$.
Use the exact original angles
$$
  A_t=D_L(t+2rh)-D_m(t+ih),\qquad
  Y_t=D_\infty(t+2rh)-D_\infty(t+ih),\qquad U_t=A_t-Y_t,
$$
where $D_K(t)=\Delta_h\Delta_G\sum_{j=1}^K 2^{-j}V(t+j)$,
$V$ is the true proper-divisor sum of
[Disjoint](paired-disjoint.md) and $\Delta_c f(t)=f(t+c)-f(t)$.
Thus $U_t$ is the actual omitted turn. We retain the intact
odd pairing and its two different cutoffs $L,m$.

## 1. A uniform estimate on the original starts

Take $X^\delta\le D\le X^{1-\delta}$,
$W=X/D$, $K=\lfloor\log_2 W\rfloor$, $Q=2^K$.
Use the signed Möbius residual and tail $R_D,Z_D$ of
[Modular](paired-intact-aggregate-modular.md) with the eight original signs.
Set
$$
       C_t=Q^{-1}\sum_{j=1}^K 2^{K-j} R_D(t+j),\qquad
       Z_t=Z_D(t+K)/Q,\qquad C_t+Z_t=Z_D(t).
$$
For arbitrary real $\beta$ and an arbitrary periodic real
function $p(t)$ of integer period $1\le J\le X/m$, put
$$
      f_t=k A_t+l U_t+u C_t+v Z_t+\beta 2^{t-\min I}+p(t).
$$

**Theorem.** There exists $\epsilon>0$ such that, for
any fixed $0<b<1$ and arbitrary integers $k,l,u,v$
satisfying
$$
      1\le|k+l|\le X^\epsilon,\qquad |u-v|\le\exp(m^b),
$$
we have
$$
  \boxed{\displaystyle
  X^{-1}\sum_{t\in I}\|f_t\|^2
       \gg \min\left(1,\frac{\sqrt B+\ln |k+l|}{B}\right) .}    \tag{1}
$$
The constants and error thresholds can depend on $\delta,b$.
No cutoff is exceptional. In particular this applies directly
at frequency one to the actual angle by taking $k=1,l=0$
and to its omission by taking $k=0,l=1$.
The test with $k=1,l=-1$ is excluded. The difference then
doubles modulo one and can be removed exactly by the nuisance
coefficient $\beta$.

For $k+l=0$ and $1\le |u-v|\le\exp(m^b)$ we instead have
the lower bound $m^{-.088}$ for large $X$ by Modular §§6–7,
taking a fixed bound on the number of shifts and allowing
the period $J=o(X)$ there.

## 2. One entering proper-divisor slot

We give the input to (1). Consider any fixed bounded positive
number of distinct shifts $\nu$ with
$t+\nu\in[X,4X]$ on a consecutive interval $I'$ of length
$\asymp X$. Use arbitrary real coefficients $a_\nu$ of
modulus at most one with some $|a_{\nu_0}|=1$.
For $m e^{\sqrt B/4}\le Z\le X^{\epsilon_0}$ with
$\epsilon_0>0$ sufficiently small for the shift count,
put $R=\ln(Z/m)$. Then
$$
        X^{-1}\sum_{t\in I'}
          \left\|\frac ZX\sum_\nu a_\nu V(t+\nu)\right\|^2
                          \gg \min(1,R/B).                     \tag{2}
$$

For $n=t+\nu$ the exact identity in Disjoint (2) is
$$
   V(n)=n F_P(n)\left(1-\prod_{p>P,\ p\mid n}(1-1/p)\right)
                  -\mathbf1_{(n,\Pi)=1},
      \qquad F_P(n)=\prod_{p\le P,\ p\mid n}(1-1/p).
$$
In the normalized sum discard the bounded last term and
omit primes above $Y=Z^2$. The mean absolute error is
$O(Z B/X+Z/Y)$ by summing $(1/p+O(1/X))/p$
over $Y<p\le4X$. Partition $I'$ into intervals of length
$\lfloor X/Y\rfloor$, dropping one final interval at cost
$O(1/Y)$ in bounded tests. Freeze $t/X$ in each at its
left endpoint, at additional cost $O(Z/Y)$.
All these costs are $o(B^{-1/2})$ for a bounded Lipschitz
test, including the square of circular distance.

Use the independent prime model for the divisibilities
at primes through $Y$. A model configuration selects a
uniform residue of $t$ modulo each prime. Its report gives
the identities of all divisible shifts at each prime, and
$D_*$ is the product of primes having a hit. In every
retained interval the true probability of **each** such
report with $D_*\le X^{.1}$ is at least half its model
probability. We prove this claim below. For the moment it
allows lower bounds on nonnegative test means using this
part of the independent model.

### A prime whose contribution is visible
Take the primes in
$$
      \mathcal P=\{m e^{R/4}<p\le m e^{R/2}\}
$$
excluding divisors of nonzero differences of shifts.
The removed reciprocal mass is $O(e^{-R/4})$ since
there are $O(m)$ such prime divisors.
By Mertens with error $O(1/\ln x)$ the remaining mass is
$$
            \ln\frac{B+R/2}{B+R/4}+O(1/B)
                          \asymp \min(1,R/B).
$$
Different shifts correspond to different residues at
each retained prime. In the model the probability of no
hit in $\mathcal P$ is bounded below by a positive constant.
The probability of exactly one hit there, at site $\nu_0$
and at a specified prime $p$, is the preceding probability
times $1/(p-r)$ where $r$ is the number of shifts.

Outside $\mathcal P$ require the product of primes with hits
to be at most $X^{.05}$. This has probability at least half
for small enough $\epsilon_0$ by Markov, since the expected
logarithm is at most
$r\sum_{p\le Y}\ln p/p\ll_r\ln Y$.
Both the no-hit and the chosen single-hit scenarios then
have $D_*\le X^{.1}$.
At fixed outside data the difference of their normalized
turns, up to sign, is
$$
       \frac Zp \frac{t_{\rm left}+\nu_0}X F_*,
       \qquad
       F_*=\prod_{\substack{p'\le Y,\ p'\notin\mathcal P\\
                     p'\ {\rm hits\ the\ site\ }\nu_0}}
                                      (1-1/p').
$$
As a function of the frozen $t_{\rm left}/X$ this has slope
between a constant times $e^{R/2}/\ln Y$ and $Z$ by Mertens.
The lower bound tends to infinity and the mesh is $O(1/Y)$.
Averaged over retained intervals its squared circular
distance therefore tends uniformly to $1/12$ by integration
and a Riemann sum, with mesh error $O(Z/Y)$.
The triangle inequality bounds this distance squared
by twice the sum of the two individual squared distances.
Weight these comparisons by the probabilities of the
respective single hits. Their total weight is bounded by
a constant times the no-hit probability. Thus the model
mean on the allowed reports has the required lower bound.
Applying the report-probability claim in each interval
and then restoring the small approximation errors proves (2).

### Proof of the report-probability claim

Fix a report of positive model probability and prescribe
the hit residues, which are unique. The remaining condition
is to avoid at most $r$ classes at each miss prime,
with fewer than $p$ classes at $p$. Write $g(p)$ for
the proportion forbidden and $V_0=\prod(1-g(p))$
over miss primes. The model mass is $V_0/D_*$, with
$V_0\gg_r(\ln Y)^{-r}$ by Mertens.

Group the miss primes in blocks
$Y^{2^{-j-1}}<p\le Y^{2^{-j}}$, $j=0,1,\ldots$, ending
when the upper bound drops below 2. Each block has
$\sum g(p)\le C_r$ and avoidance probability
$V_j=\prod(1-g(p))\gg_r1$ in the model.
Choose even orders $K_j=2(K_0'+j)$ for a sufficiently
large fixed $K_0'$. Let $U_j$ be the avoidance expansion
in the forbidden-hit indicators through order $K_j$
and let $E_j$ be the unsigned elementary sum at order
$K_j+1$. If $A_j$ is the true avoidance indicator,
then $0\le A_j\le U_j$ and $U_j-A_j\le E_j$.
Consequently a lower bound for the desired indicator is
$$
           \prod_j U_j-\sum_j E_j\prod_{i\ne j}U_i .             \tag{3}
$$
In the independent model the mean of (3) is at least
$3V_0/4$. Indeed the mean of $U_j$ is at least $V_j$
and that of $E_j$ is at most $C_r^{K_j+1}/(K_j+1)!$.
Take $K_0'$ large enough that the sum of the latter
bounds divided by $V_j$ is below $1/4$.

The product of miss primes in any expansion term is
at most
$$
               Y^{C_r'},\qquad
            C_r'=\sum_{j\ge0}(K_j+1)2^{-j}.
$$
By shrinking $\epsilon_0$ make this at most $X^{.05}$.
For each squarefree product $d$ in this range we have at
most $O(1+\ln\ln Y)$ possible summands of (3) containing
exactly it, with at most $r^{\omega(d)}=X^{o(1)}$
choices of residues. Multiply (3) by the prescribed
hit indicator. CRT gives its model mean up to
$O(X^{.05+o(1)} Y/X)$ on the interval, by one rounding
per term. This is negligible against $V_0/D_*$.
This proves the claim.

## 3. Combining the two inputs

Write $D_K(t)=\Delta_h\Delta_G\sum_{j\le K}2^{-j}V(t+j)$
as in §1. Shifting once and subtracting twice the original
value gives
$$
  A_{t+1}-2A_t\equiv
    2^{-L}\Delta_h\Delta_G V(t+2rh+L+1)
       -2^{-m}\Delta_h\Delta_G V(t+i h+m+1)\pmod1 .
$$
The same identity holds for $U_t$ since $Y_t$ doubles
modulo one. The recurrence of Modular §6 for $C_t,Z_t$
therefore gives
$$
 f_{t+1}-2f_t\equiv
     (k+l)(A_{t+1}-2A_t)
                 +\frac{u-v}{Q}R_D(t+K+1)+p_1(t)\pmod1,
$$
with $p_1$ periodic of period $J$. Subtract from this
the same expression shifted by $h_0=jJ$ with
$1\le j\le65$ chosen so that all 16 resulting $V$ inputs
are distinct. Within the original eight this follows by
the gap and step conditions of Disjoint. The translation
is $o(X)$ so we can work on the common interval.

Apply (2) with
$Z=|k+l|X2^{-L}$ and signs of modulus one at the
remote inputs and $2^{L-m}$ at the references.
Taking $\epsilon$ small enough gives $Z\le X^{\epsilon_0}$.
Thus the proper-divisor part alone has normalized sum
of squared distances at least
$$
         \gg \min(1,(\sqrt B+\ln |k+l|)/B).
$$
The large-divisor part has negligible norm on this scale.
Indeed each of the at most 16 signed residual inputs has
mean square circular distance $\le m^{-(1-b)\delta_0+o(1)}$
after multiplication by $(u-v)/Q$. This follows from
the upper bound in Modular (8) with
$\ln(|u-v|W/Q)\le m^b+O(1)$, using Large (6) for
$\ln(|u-v|W/Q)<B^2$ and zero if $u=v$.
Use the triangle inequality in the Euclidean norm of
the circular distances. The cost of both differences
on $f_t$ is at most a factor 6 in this norm, proving (1).

## 4. A mixed law for the original aggregate

Use exactly the record and the independent fair bits of
Modular §6, taking the record period $J\le X/m^{1.2}$
and $\ln M\le X/m^{.11}$. For any angle list $F$ let
$F_*=\sum_{t\in I}\xi_t F_t$, and put
$B_*=\sum_t \xi_t2^{t-\min I}$.
On every atom of probability at least $\exp(-X/m^{.095})$,
$$
 \left|\mathbb E\left(
        e(k A_*+l U_*+u C_*+v Z_*+\beta B_*)\mid\mathcal R
                    \right)\right|\le \exp(-X/m^{.09})          \tag{4}
$$
for arbitrary integers $k,l,u,v$ with
$$
     |k+l|\le X^\epsilon,\quad |u-v|\le\exp(m^b),
               \quad(k+l,u-v)\ne(0,0),
$$
and arbitrary real $\beta$.
Indeed the conditional Fourier inversion of Modular §6
applies directly by (1) and the $k+l=0$ estimate there.

In particular the conditional pair $(A_*,C_*)$ has
box discrepancy $O(\exp(-m^b))$ by Erdős–Turán–Koksma.
One may replace either reading by the corresponding
$U_*$ or $Z_*$. For $A_*$ or $U_*$ alone the conditional
interval discrepancy is $O(X^{-\epsilon})$.
The joint test (4) compares with assigning independent
uniform rotations to $(A_*,U_*)$ in the same direction
and to $(C_*,Z_*)$ in opposite directions. It still leaves
the actual difference $A_*-U_*$ unrestricted and therefore
does not prove an intact gain.

## 5. Sharp lower bound at the original first harmonic

For $a_t=k A_t+l U_t+u C_t+v Z_t$ write
$$
      Z=|k+l|X2^{-L},\qquad R=\ln(Z/m).
$$
Suppose $k+l\ne0$, $\ln|k+l|=o(B)$ and
$|u-v|\le\exp(m^b)$ as above.
With the same interval $I$ and any integer period
$1\le J\le X/m$ we have
$$
 \boxed{\displaystyle
   \inf_{\beta,\ p\text{ of period }J}
       \frac1{|I|}\sum_{t\in I}
         \|a_t+\beta 2^{t-\min I}+p(t)\|^2
                         =(1+o(1))\frac R{9B}.}                 \tag{5}
$$
In particular the right side is asymptotic to
$1/(36\sqrt B)$ at frequency one for $A_t$ alone
and for $U_t$ alone. The infimum in (5) allows
arbitrary dyadically advancing angles, including any
possible actual discrepancy. The estimate still permits
$A_t=U_t$ modulo one.

### Sparse individual contributions

Put $\lambda=R/B$, so $\lambda\to0$ and
$\lambda\gg1/\sqrt B$.
Write $g_t=a_{t+1}-2a_t\bmod1$. We will also use the
case of differences $a_{t+h_1}-a_{t+h_2}$ over their
common domain, where the shifts are nonnegative and
$o(X)$. In the latter case define $g_t$ from this
difference instead. Fix a positive integer $w$.
There are $r=4$ remote inputs in the first case and
$r=8$ in the second. In the second case require that
all eight remote offsets differ pairwise by more than
$4w$. The first case satisfies this automatically for
all large $X$.

On the interval of these $g_t$, write $\mathbb E$ for
uniform averaging, extending any sequences by zero at
the ends when evaluating products across a lag.
There is a real sequence $x_t\in[-1/2,1/2]$ supported
on events $E_t$ with
$$
 \begin{aligned}
     \mathbb E\|g_t-x_t\|^2 &=o(\lambda),\\
     \Pr(E_t)&=r\lambda+o(\lambda),&
     \mathbb E x_t^2&=r\lambda/12+o(\lambda),\\
     \Pr(E_t\cap E_{t+j})&=o(\lambda)
                       \qquad(0<|j|\le 2w).
 \end{aligned}                                                   \tag{6}
$$
In this display the events denote the indicated properties
of a uniformly sampled start.

Indeed by §3 the normalized Möbius terms cost $o(\lambda)$
in mean square circular distance. The reference entries of
the original recurrence have expected absolute cost
$O(|k+l|/(mB))=o(\lambda)$ by Disjoint (4), averaging over
starts. For the remaining $r$ signed inputs use primes in
$$
                    m B^2\le p\le Z/B^2.
$$
Remove any divisor of a nonzero difference among the
remote offsets with translates through $[-w,w]$.
These offsets are all distinct. The removed primes have
reciprocal sum $O_w(1/B^2)$ by counting $O_w(m)$ prime
divisors, so their total hit probability is $o(\lambda)$.
For the same reason of probability cost, discard hits at
$P<p<m B^2$ and $Z/B^2<p\le Z B^2$, using the prime
counting bound $O(\ln B/B)$ on their reciprocal mass.
Ignore all larger primes at mean absolute cost
$O(Z/(Z B^2)+Z B/X)=o(\lambda)$ as in §2. As before the
bounded coprimality term is negligible.

The remaining primes have reciprocal sum
$$
 \ln\frac{B+R-2\ln B}{B+2\ln B}
                            +o(\lambda)=(1+o(1))\lambda .
$$
Let $E_t$ indicate exactly one hit among these primes
at the $r$ inputs. For distinct primes, CRT costs at
most $1/(p p')+O(1/X)$ for any two prescribed hits.
For the same prime, two distinct inputs cannot both
be hit. This proves the probability estimates of (6)
and shows that the probability of two or more hits is
$o(\lambda)$.

Off $E_t$ take $x_t=0$. On $E_t$ for the unique hit
$p\mid t+\nu$ take the signed centered representative
of
$$
                  \frac Zp\frac{t+\nu}{X}F_P(t+\nu)
$$
with the corresponding sign from the recurrence.
This gives the first estimate of (6) by the product
identity of §2. To compute the mean square, sum over
single hit conditions separately at cost $o(\lambda)$
by the same pair estimate. At each such condition use
the residue classes modulo $\Pi p$, so the factor $F_P$
is fixed. In $t/X$ the turn has slope at least
$B^2 F_P(t+\nu)\gg B$ in modulus, using Mertens.
Its maximum slope is $Z=m^{1+o(1)}$ and the mesh is
$\Pi p/X\le X^{-.85}$ for large $X$. Integrating and
using a Riemann sum, the mean squared distance on each
class is $1/12+o(1)$ uniformly. This proves (6).

### Cost of an isolated contribution

Suppose circle angles $y_j$, $-w\le j\le w$,
satisfy
$$
         y_{j+1}-2y_j=\mathbf1_{j=0}x\pmod1
                            \qquad(-w\le j<w).
$$
Then
$$
              \sum_{|j|\le w}\|y_j\|^2
                            \ge \tfrac13\|x\|^2-o_{w\to\infty}(1)
$$
uniformly in $x$. Otherwise by compactness and diagonal
extraction a doubly infinite counterexample with finite
sum would exist. Its future values must be eventually
zero since they tend to zero and double from $j=1$
onward. If some $y_j$ with $j\ge1$ is nonzero then
the last such value gives cost $1/4$ by itself.
Otherwise $y_1=0$ and for $j\le0$ the individual costs
are at least $4^{j-1}\|x\|^2$, which sum to the required
bound. For any fixed $w$ the lower bound changes by
$o_{\epsilon\downarrow0}(1)$ if the recurrence is
allowed error at most $\epsilon$ at each step, by the
same compactness argument.

Consequently any sequence of angles satisfying
$y_{t+1}-2y_t=g_t$ on the given interval has
$$
         \sum_t\|y_t\|^2
                 \ge |I|(r\lambda/36-o(\lambda)).              \tag{7}
$$
Indeed restrict to centers $t$ with $E_t$ and no other
event at distance at most $2w$, avoiding the endpoints.
These disjoint windows lose only $o(\lambda)$ in mean
by (6). At fixed $w$ and $\epsilon>0$, windows with
any $g_{t+j}-x_{t+j}$ exceeding $\epsilon$ in circular
distance also cost $o(\lambda)$ by (6). Apply the last
bound to the remaining windows, using $\mathbb E x_t^2$
in (6). Let the scale tend to infinity, then $\epsilon$
to zero and $w$ to infinity. In the difference case
the separation must hold for each fixed window size
used in this argument.

### Periodic reports and the upper bound

Take $f_t=a_t+\beta 2^{t-\min I}+p(t)$ and any fixed
integer $d\ge2$. Use $d$ translates $h_i=i q J$,
$0\le i<d$, choosing $1\le q\le\sqrt m$ such that the
remote offsets of different translates are separated
by more than $m^{1/4}$. This is possible since
each pair forbids $O(1+m^{1/4})$ choices. All translates
are $o(X)$. For each pair $i\ne j$, the periodic term
cancels from $f_{t+h_i}-f_{t+h_j}$ and the other added
term doubles modulo one, so (7) applies with $r=8$.
Use the common interval of starts for the $d$ translates
throughout. For each start, taking real centered representatives
and using the real sum of squared differences gives
$$
       \sum_{i<j}\|f_{t+h_i}-f_{t+h_j}\|^2
                              \le d\sum_{i<d}\|f_{t+h_i}\|^2.
$$
Summing and using (7) gives the lower bound
$(1-1/d)\lambda/9-o(\lambda)$ in (5).
Let $d$ increase after the scale limit.

For the matching upper bound take $p=0$.
Use (6) in the original four-input case and lift $g_t$ to
a real representative $g'_t$ with
$|g'_t-x_t|=\|g_t-x_t\|$.
Choose the terminal angle zero and solve
$y_{t+1}-2y_t=g'_t$ backwards in the reals.
The result equals $a_t+\beta2^{t-\min I}$ modulo one
for an appropriate $\beta$.
In the resulting formula
$$
         y_t=-\sum_{j=0}^{\max I-t-1} 2^{-j-1}g'_{t+j}
$$
replacing $g'$ by $x$ costs $o(\sqrt{|I|\lambda})$ in
Euclidean norm by (6). Truncating at $w$ terms then costs
$O(2^{-w}\sqrt{|I|\lambda})$. For fixed $w$ the mixed
products at all distinct lags in the truncated square
have normalized cost $o(\lambda)$ by (6). The diagonal
cost is at most
$$
       \sum_{j\ge0}4^{-j-1}\left(4\lambda/12+o(\lambda)\right)
                         =\lambda/9+o(\lambda).
$$
Let $w$ grow after the scale limit. Circular distance
is bounded by absolute real value, proving (5).

## 6. Exact optimum for the first harmonic over all starts

With the same hypotheses as (5) put
$$
       d_*=\sum_{j\ge1}
              \left(1-\frac{\sin(\pi/2^j)}{\pi/2^j}\right)
            =.49712271759\ldots .
$$
Then
$$
 \boxed{\displaystyle
    \sup_{\beta,\ p\text{ of period }J}
       \left|\frac1{|I|}\sum_{t\in I}
             e(a_t+\beta 2^{t-\min I}+p(t))\right|
               =1-(4d_*+o(1))\frac R B .}                      \tag{8}
$$
This is the constant from [Sweep (4)](paired-intact-sweep.md#1-results).
Here the average is over the full start interval at **every**
fixed row, with arbitrary periodic corrections and the
additional normalized Möbius readings.
For the original $A_t$ this gives an unconditional upper bound
$1-(d_*+o(1))/\sqrt B$ on the first harmonic modulus.
This remains above the omission mean.

To prove (8), minimize the mean of
$g(x)=1-\cos(2\pi x)$, since $p$ can absorb a constant.
Use the same proof as §5 with isolated cost
$$
          G(x)=\sum_{j\ge1} g(\|x\|/2^j).
$$
Indeed $G(x)\le \pi^2/6<2$ by the quadratic majorant for
$g$. A nonzero future in an infinite path with finite
cost still gives a final half turn, now costing 2.
Otherwise the backward costs are at least $G(x)$
in total by monotonicity of $g$ on $[0,1/2]$.
The same compactness argument therefore applies with
$G(x)$ in place of $\|x\|^2/3$.
This function is Lipschitz and its integral on the
circle is $d_*$. The Riemann argument in (6) now gives
$\mathbb E G(x_t)=r\lambda d_*+o(\lambda)$.
For periodic corrections use
$$
      \sum_{i<j}g(f_{t+h_i}-f_{t+h_j})
                           \le d\sum_{i<d}g(f_{t+h_i}),
$$
which is the same squared difference inequality on the
complex units, using $2g(x)=|e(x)-1|^2$.
This gives the lower bound on the cosine loss.

For the matching upper bound, the backward construction
and its Euclidean approximations still work since
$\sqrt{g}$ is Lipschitz. At fixed truncation length $w$,
the probability of more than one nonzero input is
$o(\lambda)$ by (6). Hence the mean cosine loss of the
truncated solution is at most
$\mathbb E G(x_t)+o(\lambda)$ by summing the individual
costs. Take $r=4$ and let $w$ grow after the scale
limit to prove (8).

## 7. Simultaneous power range for all four readings

For some fixed $\epsilon>0$ one can take
$$
             |k+l|\le X^\epsilon,\qquad |u-v|\le X^\epsilon
$$
in (1) and (4), subject to the respective nonvanishing
conditions. Thus every retained atom in §4 has conditional
box discrepancy $O(X^{-\epsilon})$ for each of the indicated
pairs of aggregate readings.

Also for $\ln|k+l|=o(B)$ with $k+l\ne0$, the lower bound
in (5) and the upper bound in (8) still hold throughout
$|u-v|\le X^{o(1)}$. We only claim these one-sided estimates
in the extended range.

### An incidence estimate conditional on a prime hit

Let $H\ge B^2$, $T=\ln X/H\to\infty$ and put $B_*=\ln T$.
Use any prime $p\le m^2$, any residue $a\bmod p$ and
uniform $n$ on that class in an interval of length
$\asymp X$ inside $[X,4X]$. Then uniformly
$$
    \Pr(\exists d\mid n:\ D<d\le D e^{10H})
                          \le T^{-\delta_0+o(1)}.              \tag{9}
$$
Use $c_0,z,\delta_0$ of Modular §1.
For $a=0$ write $n=p n'$ and consider the windows at
$D$ and $D/p$ for $n'$, with scale $X/p$ and
$\delta$ reduced by half. The first incidence bound in
Modular (3), in the uniform form of its §5, suffices.
Thus assume $a\ne0$.

Put $Y=e^H$, $V_*=X^{1/B_*^2}$,
$\omega_*=\#\{q\mid n:Y<q\le V_*,\ q\text{ prime}\}$.
The probability of $\omega_*\ge c_0 B_*$ is at most
$T^{-\delta_0+o(1)}$. Indeed, for $k=\lfloor(c_0-1) B_*\rfloor$,
all products of $k$ tested primes are $X^{o(1)}$. Hence
$$
   \mathbb E\binom{\omega_*}k
      \le \frac{(B_*+O(1))^k}{k!}+O(X^{-1+o(1)})
$$
by CRT and Mertens. Divide by $\binom{\lfloor c_0B_*\rfloor}k$
and use Stirling's formula.

For $b$ the full $Y$-smooth part of $n$, we can discard
$b>\exp(H B_*^2)$ at probability $T^{-A}$ for every fixed
$A$ and large scales. First discard any $q^j\mid n$ with
$q\le Y$ prime and $q^j>Y^2$. At each $q\ne p$ use just
the first such power. The probability cost is
$O(1/Y+pY/X)$. Otherwise $\ln b$ equals
$$
           S=\sum_{q\le Y,\ q\ne p}\sum_{q^j\le Y^2}
                        (\ln q)\mathbf1_{q^j\mid n}
$$
over these primes and positive exponents.
For $k'=\lfloor B_*\rfloor$ the mean of $S^{k'}$ is
at most twice the mean in the model of independent
prime valuations with $\Pr(v_q\ge j)=1/q^j$.
Indeed all resulting least common multiples are at most
$Y^{2k'}=X^{o(1)}$ and coprime to $p$.
In the model $\mathbb E\exp(S/H)\ll1$ by the smooth-part
Euler product of Modular §5. Thus the true moment is
$\ll k'!H^{k'}$, giving the stated discard by Markov.

To finish, on the event of (9) with $b$ retained, write
$n=bdu$ with $d,u$ both $Y$-rough and
$D e^{-H B_*^2}\le d\le D e^{10H}$, stripping the small
factors off the witnessing divisor. For fixed $b,d$ coprime
to $p$, the $u$ lie in one unit class modulo $p$ with
$\gg X^{\delta/2}$ terms. Apply the randomized upper
sieve of Modular §5 to
$$
  \mathbf1_{u\text{ is }Y\text{-rough}}
       \prod_{Y<q\le V_*,\ q\nmid d}
                     (1-(1-z)\mathbf1_{q\mid u}).
$$
Its mean is at most $H^{-1} T^{z-1+o(1)}$, since omitting
$p$ costs at most a factor two and the omitted primes of
$d$ have reciprocal sum $O(m/Y)$. The same bound applies
to the mean of $\mathbf1_{d\text{ is }Y\text{-rough}}
z^{\omega_*(d)}$ on each full dyadic range of $d$ used.
The product of these two weights equals $z^{\omega_*}$
on each admitted factorization. Sum first over $u$, then
over $d,b$. The number of dyadic ranges and the harmonic
mass of $b$ are each $O(H B_*^2)$. Consequently the mean
of $z^{\omega_*}$ on the retained event, without renormalizing,
is at most $T^{2z-2+o(1)}$. On $\omega_*<c_0 B_*$ divide
by $z^{c_0 B_*}$ to prove (9).

### Combining the readings at small and large $R/B$

Suppose first $|u-v|\le X^{o(1)}$. Put
$$
    H=\max(B^2,\ln(1+|u-v|W/Q)),\qquad T=\ln X/H.
$$
Then $T\to\infty$. At one residual input $n$, outside
the event of (9) and $\tau(n)>m^6$,
$$
            \left|\frac{u-v}Q r_D(n)\right|
                           \le 4 m^6 e^{-9H}.
$$
Here $\tau$ denotes the divisor function, and the exceptional
divisor counts have global probability $O(m^{-5})$.

In the regime $\ln|k+l|=o(B)$ use (6) first with $u=v=0$.
For any fixed $w$ and a center in $E_t$, condition only
on its indicated prime divisibility at the indicated remote
input. For each residual input in the window through
$[-w,w]$ this is a single residue class modulo the hit
prime $p\le Z/B^2\le m^2$. Thus (9) applies, even if
the class is zero. The sum of the single hit probabilities
is $O(\lambda)$ by §5. A union bound therefore removes
only $o(\lambda)$ of all starts to ensure that every
residual term throughout each remaining such window is
negligible, also for the pair differences used in §5.
Here the large divisor counts are discarded globally.
Hence the isolated-window lower bounds in §§5–6 hold
unchanged after restoring the residuals. This proves
the claimed one-sided extensions.

To obtain a fixed simultaneous power range for (1),
argue by contradiction. If no such range and uniform
constant exist, take scales tending to infinity with both
$|k+l|,|u-v|\le X^{o(1)}$, $k+l\ne0$, and ratio of the
left side to the stated lower bound tending to zero.
Along any subsequence with $R/B\to0$ the preceding
extension of (5) contradicts this. Otherwise $R/B$ is
bounded below away from zero. Use (2) and the two
differences of §3. Now (9), or the unconditional incidence
bound of Modular §5, makes the residual error $o(1)$
in mean squared circular distance, enough since the
proper-divisor bound is of constant order. This too is
a contradiction. Finally for $k+l=0$ apply Modular (9)
directly at its fixed power range. Reducing $\epsilon$
if necessary and repeating the Fourier inversion in §4
proves the extension of (4) and the box discrepancy.

## 8. Error at the first harmonic

In the range $1\le|k+l|\le\exp(C\sqrt B)$, $|u-v|\le\exp(m^b)$
of §§5–6 with $C$ fixed, (5) and (8) have absolute errors
$O_{C,b,\delta}(1/B)$ from their displayed main terms
$R/(9B)$ and $1-4d_*R/B$, respectively. In particular, uniformly
over all rows, trials and periods $J\le X/m$,
$$
 \boxed{\displaystyle
  \sup_{\beta,\ p\text{ of period }J}
    \left|\frac1{|I|}\sum_{t\in I}
                  e(A_t+\beta 2^{t-\min I}+p(t))\right|
                  = 1-\frac{d_*}{\sqrt B}+O(1/B).}            \tag{10}
$$

### An approximation keeping the full interval of primes

Use the one-list or two-list corrections $g_t$ of §5,
now requiring the remote offsets to be separated by $>4B$
in both cases. The interval may be shortened by $o(X)$.
At each of the $r=4,8$ remote inputs $n=t+\nu$ test
every prime $P<p\le Z$. Let $E_t$ mean that there is at
least one hit. Take $x_t=0$ except at exactly one hit,
where we take the same signed centered value as in (6).

For either
$$
     g(y)=\|y\|^2\quad\text{or}\quad g(y)=1-\cos(2\pi y)
$$
write $G(x)=\sum_{j\ge1}g(\|x\|/2^j)$ and $d_g=\int_0^1G(x)dx$,
so $d_g=1/36$ or $d_*$, respectively. We have
$$
 \begin{aligned}
    \mathbb E\|g_t-x_t\|&\ll 1/B,\\
    \Pr(E_t\cap E_{t+a})&\ll1/B\qquad(1\le |a|\le 2B),\\
    \mathbb E G(x_t)&= r d_g R/B +O(1/B).                      \tag{11}
 \end{aligned}
$$
Indeed $\sum_{P<p\le Z}1/p=R/B+O(1/B)$ by Mertens.
Distinct-prime double hits at any two specified inputs
cost $O(1/B)$ by CRT. For same-prime double hits the input
difference is nonzero and has $O(m/B)$ prime divisors
above $P$, again costing $O(1/B)$. This proves the middle
bound and the same estimate on the second factorial moment
of hits at a single time. The discarded primes above $Z$
cost $\ll \sum_{p>Z}Z/p^2+Z B/X\ll1/B$ in mean by the
prime counting bound. The references and Möbius terms
cost $o(1/B)$ in mean by §3 and Cauchy. This proves the
first bound exactly as in (6).

For the last bound, sum over individual hit conditions using
the second factorial moment. On $p\mid n$ and a fixed
residue of $n\bmod\Pi$, integration in $t/X$ gives mean
$d_g+O(p/(Z F_P(n)))$, since that is the reciprocal slope
and the interval has length $\asymp X$. The Riemann and
residue rounding costs are power small as in §5. The average
of $1/F_P$ over the residues modulo $\Pi$ is
$\prod_{q\le P}(1+1/(q(q-1)))\ll1$ over primes $q$.
Thus the total error in the hit sum is
$O(\sum_{P<p\le Z}1/Z)=O(1/B)$.

Replacing the recurrence input $g_t$ by $x_t$ changes any
optimum mean cost by $O(1/B)$. Indeed correct a path in
either direction by solving the difference recurrence
backwards with terminal value zero and least-absolute
representatives of the input differences, as at the end of §5.
The mean absolute change of the path is bounded by the
mean absolute change of the inputs. Both costs are Lipschitz.

### Pair interactions

Consider a path with recurrence input $x_t$, so each correction
outside $E_t$ vanishes exactly. For each center $t$ with $E_t$
take the radius $w_t$ to be the minimum of $\lfloor B\rfloor$,
the distance to the ends of the path, and
$\lfloor (|a|-1)/2\rfloor$ for all nonzero lags with $E_{t+a}$.
Thus the centered windows are disjoint. On each such window
of radius $w$ the total path cost is at least
$$
                       G(x_t)-O(2^{-w}).
$$
To verify this for $w\ge3$, if
$\|y_{t+1}\|\le 4\cdot 2^{-w}$, the backward costs dominate
the first $w$ terms defining $G(x_t-y_{t+1})$, which
suffices by Lipschitz continuity and geometric decay.
Otherwise forward doubling reaches a distance $\ge1/4$
with its next value still in the window. For the cosine
cost these two values cost at least $2$ by
$3-c-2c^2\ge2$ for $c\in[-1,0]$. For squared distance,
writing $s$ for the first distance, the sum is
$s^2+(1-2s)^2\ge1/5$. These exceed the maxima of $G$,
bounded by $\pi^2/6$ and $1/12$ respectively.
The bounded small radii are immediate.
By (11),
$$
    \mathbb E\mathbf1_{E_t} 2^{-w_t}
      \ll 2^{-B}+1/X+
              \sum_{1\le a\le2B}2^{-a/2}\Pr(E_t\cap E_{t+a})
      \ll 1/B .
$$
This proves the mean lower bound $r d_g R/B-O(1/B)$.

For the matching upper bound take the backward solution
of §5 with inputs $x_t$. The separate contributions to
its mean cost sum to at most $\mathbb E G(x_t)$.
The absolute excess is bounded by a constant times
$$
        \sum_{a\ge1} 2^{-a}\mathbb E |x_t x_{t+a}|\ll1/B
$$
by (11). Indeed for squared distance majorize by the
ordinary square. For the cosine use bounded second
derivative to bound the mixed contribution from each
pair by a constant times the product of the two turns.
Summing the geometric coefficients over earlier times
gives the stated weights.

Finally take $d=\lceil\sqrt B\rceil$ translates in §5,
choosing $q\le\sqrt m$ so the remote separation exceeds
$4B$. Each pair excludes $O(B)$ choices and $d^2B=o(\sqrt m)$.
The common domain loses $O(d/\sqrt m)$ in relative length.
The factor $1-1/d$ in the periodic correction argument
therefore changes the main term by only $O(1/B)$. This
proves both assertions and (10).
