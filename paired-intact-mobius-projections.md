# Conditional projection bound on a dense family of Möbius cutoffs

Use [Aggregate Law §1](paired-intact-aggregate-law.md)
with all signs, step and gap unchanged, now the full original
scan of [Weighted §1](paired-intact-weighted.md). Use
$h=2p_*\Pi$ there and write $e(x)=\exp(2\pi\mathrm i x)$.
Let
$$
   \theta_{p}(t,r)=-2^t(2^h-1)(2^G-1)(2^{2rh}-2^{ih})
                   \sum_{d\le p}\frac{\mu(d)2^d}{(2^d-1)^2}.
$$
Put $H=2h$, $m=1+\lfloor\log_2 X\rfloor$,
$P=m/10$, $N=\lfloor X^{.8}\rfloor$.
Write $U_i$ for the true omission, $A_i$ the actual intact
turn and $Y_i=A_i-U_i$. At each cutoff the full large-divisor
remainder $Z_p$ there satisfies $\theta_p-Y_i\equiv Z_p$.
The initial comparison stays at harmonic one.
At each strict gap we give a lower bound for the original
signed gain by a sum of squared projections of the
**actual first harmonic**. The true omitted phases have
vanishing total energy on these tests. Positivity of the
actual energy in the limit remains open.

## 1. A conditional bound at every start

At **every** legal gap there exists a set $\mathcal P$
of primes $P<p\le.796m$, $p\nmid G$, with
$|\mathcal P|\gg m/\ln m$, depending on the gap only,
such that the following holds at every start $t$, for
both references and every legal step. At each prime
$q\le Y=\exp(o(m/\ln m))$ give the exact residue of $r$
when it lies in a prescribed set of $h_q$ classes, and
otherwise only the miss. Use a common report $\mathcal R$
with
$$
              \sum_{q\le Y} h_q\frac{\ln q}q=o(m),\qquad
              h_p\le p/2\quad(p\in\mathcal P).
$$
For $p\in\mathcal P$ put $J_p=1$ on a miss at $p$ and
zero otherwise, counting an untested prime as a miss.
Allow arbitrary real twists $\xi_p(\mathcal R)$.
At each fixed common integer $1\le |k|\le X^{.01}$
and any $|F(r)|\le2$,
$$
   \sum_{p\in\mathcal P}\mathbb E_r J_p
      |\mathbb E_r[F e(-k\theta_p+\xi_p r)\mid\mathcal R]|^2
            \le\mathbb E_r |F|^2+o(1).                        \tag{1}
$$
The error is uniform at prescribed rates for the budgets.
The frequencies and $F$ may vary at every start.

For $F=e(A_i)$, $k=1$ this gives an intact first-harmonic
upper bound against all these rational phases even with
report-dependent linear twists. One may give the first
$O(\sqrt{\ln m})$ slots of true omissions up to the prime
cutoffs of [Poisson §2](paired-poisson.md), except
delete the tests at $\mathcal P$. Thus all $J_p=1$ and
the omissions can still be predicted to $o(1)$ in mean
chord. Indeed deleted hits have total probability
$O(\sqrt{\ln m}\,|\mathcal P|/m)=o(1)$ by direct residue
count at stride $H$, the reference tail is uniformly
$o(1)$ and the small factors are deterministic in $r$.
Then the same family estimates apply to the conditional
phases $e(-Z_p)$ by taking $F=e(Y_i)$.
In particular on these reports for all but $O_\epsilon(1)$
such primes the conditional Fourier amplitude of the full
remainder at every chosen real twist has mean square
at most $\epsilon$ (the exceptions may depend on $t$).
Here the assertion for $Z_p$ is exact and needs no
approximation of the omission.

### The unmodified comparison

Take $k=1$ throughout. At fixed $t$ define
$$
   \mathcal E_i(t)=\sup_{\mathcal R,(\xi_p)}
       \sum_{p\in\mathcal P}\mathbb E_r J_p
       |\mathbb E_r[e(-Z_p+\xi_p r)(1-e(-Y_i))
                                \mid\mathcal R]|^2 .
$$
Thus $F=e(Y_i)-1$ in (1), and one may also multiply the
inner test by $e(U_i)$ using $F=e(A_i)-e(U_i)$.
With $\omega_*$ the bounded common weight in
[Weighted §8](paired-intact-weighted.md),
$$
   \mathbb E_{t,r}\omega_*(t)
       [\cos(2\pi U_i)-\cos(2\pi A_i)]
        \ge \frac{1.424}9\,\mathbb E_t\mathcal E_i(t)-o(1).
                                                               \tag{2}
$$
Indeed (1) bounds $\mathcal E_i$ by the row mean of
$2(1-\cos(2\pi Y_i))+o(1)$. The latter, on averaging
over $t$, is at most $9\mathbb E_{t,r}\|Y_i\|+o(1)$
as follows. For $x=\|Y_i(t,r)\|$ put
$T(x)=\|2x\|=\|Y_i(t+1,r)\|$. Then
$$
  1-\cos(2\pi x)\le\tfrac92x+
        \tfrac13(\sqrt3\pi-\tfrac92)(x-T(x)).
$$
On $[1/4,1/2]$ the right side is the tangent at $1/3$
of the concave left side. On $[0,1/4]$ use convexity of
the left side and equality at zero. The correction
telescopes over starts. Apply Weighted (9) with the full
scan as $I_0$, for which the normalized boundary cost is
$O(Nh/X)=o(1)$.

### Measuring the actual harmonic alone

Put $p_0=\min\mathcal P$ and $B_p=\theta_p-\theta_{p_0}$.
For $|F|\le2$ define
$$
 \mathcal D_t(F)=
   \sup_{\mathcal R,(\xi_p)}\sum_{p\in\mathcal P\setminus\{p_0\}}
       \mathbb E_r J_p
     |\mathbb E_r[F e(-B_p+\xi_p r)\mid\mathcal R]|^2 .
$$
Take all suprema at prescribed rates as in (1). We prove
$$
 \begin{gathered}
    \mathcal D_t(e(U_i))=o(1)\quad\text{uniformly in }t,\\
  \boxed{\displaystyle
     \mathbb E_{t,r}\omega_*(t)
        [\cos(2\pi U_i)-\cos(2\pi A_i)]
       \ge \frac{1.424}9\,\mathbb E_t
                       \mathcal D_t(e(A_i))-o(1).}
 \end{gathered}                                                \tag{3}
$$
Thus in this bound the measured sum uses only the original
actual phase, against explicitly given Möbius intervals and
linear twists. No reference or remote slot is removed.
The two assertions also hold for the simultaneous torus
tests in §4 with sums over boundedly many cutoffs.

## 2. Isolating one jump in each difference

The prime logarithmic mass on $(P,.796m]$ excluding
divisors of $G$ is $\ge(.696-\ln2+o(1))m$ by PNT and
$G<X$. Partition into subintervals of length $.0001m$.
Use all these primes in one such interval $I$ of largest
remaining mass. This gives the required $\mathcal P$.
Put
$$
       W=\prod_{q>P:\ aq\in I\text{ for some }1\le a\le7}q
$$
over primes. Then $\ln W\le(.0001\sum_{a\le7}1/a+o(1))m$
by PNT, so $W\le X^{.0005}$. Every squarefree integer
$d\in I$ divides $HW$, since $d<P^2$ for large $X$.

For two distinct cutoffs $p<p'$ from $\mathcal P$ write
$r=u+Wv$, $0\le u<W$. At fixed $u$ the phase
$k(\theta_{p'}-\theta_p)+\xi r$ is affine modulo one in $v$
because
$$
    2^{HWv}\equiv 1+(HW/d)v(2^d-1)\pmod{(2^d-1)^2}.
$$
The only $d$ in the difference divisible by $p'$ is
$d=p'$. All other slope contributions are constant
as $u$ varies in one class modulo $W/p'$, since they
depend just on $2^{Hu}$ modulo $2^d-1$. The prime
$p'$ contributes the slope
$$
          k2^{t+p'+Hu}(2^h-1)(2^G-1)\frac{HW/p'}{2^{p'}-1}.
$$
Thus at fixed $\xi$ and fixed $u\bmod W/p'$, any two
distinct slopes have difference of denominator
$\le 2^{p'}-1$ and $\ge X^{.089}$ for large $X$.
Indeed $p'\nmid hG$, $p'\nmid H(u-u')$ for distinct
residues, and every prime factor of $2^{p'}-1$ exceeds
$p'$. So in the product $H$ only $p_*$ may cancel
against that denominator. Even removing $|k|p_* W$
leaves the stated lower bound.

Call $u$ exceptional for this frequency if the resulting
slope $\alpha_u$ obeys
$$
              \|d'\alpha_u\|\le X^{-.798}
               \quad\text{for some }1\le d'\le X^{.00031}.
$$
In each class modulo $W/p'$ there is at most one such
residue. Indeed multiplying the difference of two by
both candidate denominators gives a noninteger of
distance $\ge(2^{p'}-1)^{-1}\gg X^{-.796}$ from the
integers, contradicting the bound $2X^{-.79769}$.

## 3. Conditional projection

We use [Affine Budget §4](paired-intact-affine-budget.md)
on the report. Include full residues through $m/\sqrt{\ln m}$
at cost $X^{o(1)}$. Take the threshold $X^{.0001}$ on
the log-budget expansion there. Its absolute approximation
error is $o(m^{-A})$ for every fixed $A$ on bounded
tables with free arguments, in both models. Indeed for
the independent model the log hit product above the
small-prime cutoff is a sum of independent variables
bounded by $\ln(2Y)$ with mean $o(m)$. Its tail above
$.0001\ln X$ is $\exp(-\Omega(m/\ln(2Y)))$ by the
exponential moment of parameter $1/\ln(2Y)$, uniformly on
subfamilies. Thus the relative errors in the positive
squares and total unlisted mass are $o(m^{-A})$.

For actual unlisted mass use a high moment of the log
hit product. At $l=\lceil (A+2)\ln m\rceil$ its $l$-th
moment transfers with negligible error by $Y^l=X^{o(1)}$
and $X^{o(1)}$ possible terms including coefficients.
The independent moment root is $o(m)$: use the same
exponential bound on tails above any fixed $\eta m$,
integrating the exponential against $l x^{l-1}$
there. This gives the required unlisted bound by Markov.
The remaining CRT errors are power small by the modulus
bound $X^{.0003+o(1)}$ and the divided absolute coefficient
sum $X^{o(1)}$. Thus positivity gives the stated assertion.
The same expansion and accuracy permit multiplication
by any bounded function of $r\bmod W$, by splitting
terms into $W$ residues at negligible rounding cost.

Put $T_p=e(k\theta_p-\xi_p r)$ and
$g_p=J_p\mathbb E_r[F\overline{T_p}\mid\mathcal R]$.
For $p<p'$ apply §2 with $\xi=\xi_p-\xi_{p'}$ chosen
from the report in
the cross term $\mathbb E_r\overline{g_pT_p} g_{p'}T_{p'}$.
On nonexceptional residues it costs $o(m^{-A})$ for every
fixed $A$. Indeed the expansion term imposes a progression
in $v$ of step $\le X^{.00031}$ or no solutions.
Geometric summation costs $O(X^{.798}/N)$ on each and
the total coefficient cost including the $W$ residues
is at most $X^{.0008+o(1)}$.

On the exceptional residues discard the phase and use
the transfer of the bounded table with absolute weights
$|g_p g_{p'}|$ and the exceptional indicator.
In the independent model, given the report and all
residues modulo $W/p'$, whenever $g_{p'}\ne0$ the
residue at $p'$ is uniform on at least $p'/2$ choices.
At most one is exceptional. Transfer the absolute weights
back to see that each cross term has modulus at most
$$
       \frac2{p'}\mathbb E_r |g_p g_{p'}|+o(m^{-A}).
$$
Therefore, setting $S=\sum_p\mathbb E_r |g_p|^2$,
$$
 \mathbb E_r|\sum_p g_p T_p|^2
                \le(1+O(|\mathcal P|/m))S+o(1).
$$
Since $S=\mathbb E_r F\overline{\sum_p g_p T_p}$,
Cauchy proves (1).

### Proof of (3)

Taking $p_0,p$ in the cross-term argument and an aligning
unit selected by the report gives
$$
   \mathbb E_r J_p
       |\mathbb E_r[e(-B_p+\xi_p r)\mid\mathcal R]|
                 \le 2/p+o(m^{-2}).
$$
Indeed only the miss at the larger prime was needed.
This also bounds the squared amplitude in mean. Enlarge
the report by the omission report of §1 with all primes
in $\mathcal P$ excluded from the added fields. This
preserves every $J_p$ and can only increase the sum of
squares for fixed tests, by conditional Jensen. A
report-measurable unit approximating $e(U_i)$ therefore
has total tested energy $O(|\mathcal P|/m)+o(1)=o(1)$.
The approximation error costs $o(1)$ in mean square, so
its entire tested energy is also $o(1)$ by (1) after
multiplying the common input by $e(\theta_{p_0})$.
This proves the first assertion. The same use of (1)
on $e(A_i)-e(U_i)$, triangle inequality on the square
roots and the doubling estimate for (2) give (3).

## 4. Many simultaneous probes and terminal reports

In (1) replace the twist $e(\xi_p r)$ by any
$f_{p,\mathcal R}(r\Theta_{p,\mathcal R})$ in
[Torus §1](paired-intact-torus.md), of modulus at most
one and Lipschitz cost $\Lambda$ with
$K\ln(m\Lambda)=o(m)$. Then (1) holds with its sum
over any prescribed bounded number of primes from
$\mathcal P$, uniformly, assuming only $Y=X^{o(1)}$
and the same log budget and miss conditions. Thus for each
fixed tolerance $\epsilon>0$, all but $O_\epsilon(1)$
of the cutoffs at each start have left summand at most
$\epsilon$, even optimizing these choices separately at
every report. For example this applies directly to
the full remainder $e(-Z_p)$ when $F=e(Y_i), k=1$.
The signed conclusions (2) and (3) hold with suprema
over such families of any fixed bounded size.

One may include the prime divisibilities in all four later
remote columns and true omission slots, at cutoffs
$m^{10}2^{(m-j)_+}$ after depth $m-s$, $s=o(\sqrt m)$.
The log budget holds and $h_p=o(p)$ uniformly on
$\mathcal P$ for these tests. This includes each
individual turn there to $o(1)$ total error by
the frozen Euler products of [Bellman §5](paired-intact-bellman.md).
Through the omission use $O(\ln m)$ additional slots and
discard the remaining tail in absolute value by $V(n)\le n$.
For these reports alone $\Pr(J_p=0)=o(1)$, so the
miss restriction can be dropped in any bounded list.

As in §3 it suffices to show every tested pairwise cross
term with $p<p'$ and indicator $J_{p'}$ is $o(1)$.
The diagonal terms only decrease since the extra tests
have modulus at most one. Use product Fejér approximation
as in Torus §2 to degree $R=\lceil m^3\Lambda\rceil$,
retaining the unit bound on the combined test at
$o(1)$ uniform error. All modes use vectors of size
$\le R$ in $O(K)$ coordinates and have total coefficient
cost $X^{o(1)}$.

### Reduction to an operator estimate

Give full residues through $m/\sqrt{\ln m}$ as well as
modulo $W/p'$ by conditioning, each choice imposing
a class modulo their lcm $Q$. Since $p'$ is a miss,
the remaining report primes are coprime to $p' Q$.
Use Affine Budget §4 on these primes at threshold
$M=X^{o(1)}$ with $\ln M$ sufficiently larger than
the expected log hit product and one. Unlisted mass
is $o(1)$ in both models by Markov and one-prime CRT.
Thus as in Torus §2, replace each pattern by its
positive square with total error $o(1)$, even with
other bounded arguments.

For a fixed candidate let $A\le M$ be the product
of the prescribed hits. These tests together with
the original class fix $r$ modulo $AQ$.
Write the real square root $T/S$ of the remaining
weight in Torus §2 in the additive Fourier basis as
$$
                    \sum_{\lambda\in\mathcal L}
                              c_\lambda e(\lambda r).
$$
The frequencies are rational modulo one of
denominator $\le M$ coprime to $A Q p'$, because each
square-root monomial is supported on such a modulus.
Use combined coefficients at each frequency. There are
$X^{o(1)}$ frequencies and $\|c\|_2^2$ is exactly the
independent model mean of $(T/S)^2$ by orthogonality.

Set $Q_*=p' AQ$. For each residue at $p'$ consistent
with the miss let $u$ be the representative modulo
$Q_*$ satisfying all the given classes, $r=u+Q_*v$.
There are at least $p'/2$ such $u$. By §2 the phase
of the cutoff difference on this progression has the
form $\gamma_u+\alpha_u v$ with
$$
    \alpha_u=\alpha_*+c_*2^{i_u}/M_*,\qquad
    M_*=2^{p'}-1,\quad i_u=Hu\bmod p',
       \quad M_*/(c_*,M_*)\ge X^{.088}.
$$
Indeed $Q_*$ is $W$ times an $X^{o(1)}$ integer, and
$u$ varies only modulo $p'$. The exponents $i_u$ are
distinct in $[0,p')$.

Let $f$ be the candidate Fejér test, $\Theta$ its
frequency vector. Define matrices
$$
 (L_u)_{\lambda,\mu}=
  \mathbb E_{v:N\le u+Q_*v<2N}
       f(\Theta r)e(\gamma_u+\alpha_u v+(\mu-\lambda)r).
$$
Then $\|L_u\|_{\rm op}\le1+o(1)$.
Indeed multiplication by the bounded factor contracts
$L^2$ and the Gram matrix for the rational characters
on this progression is $I$ up to an operator error
$X^{-.799+o(1)}$ by geometric summation. Distinct
progression frequencies are separated by $1/M^2$
and the progression length is $\gg X^{.7995}$.

We claim $\|\mathbb E_u L_u\|_{\rm op}=o(1)$ uniformly.
This suffices by evaluating on the vector $c$. Indeed
each $v$ progression has actual weight
$(1+O(Q_*/N))/Q_*$, allowing uniform averaging over $u$
with negligible errors. After multiplication by the
class and hit probabilities and the probability of the
miss, the sum of the $\|c\|_2^2$ over candidate
assignments is at most $1+o(1)$ by the positive expansion.

### Proof by traces

Discard all entries of each matrix unless there is
a mode $a$ of the test with
$$
     \|\alpha_u+Q_*(\mu-\lambda+a\cdot\Theta)\|
                                            \le X^{-.798}.
$$
The discarded part has operator norm $o(1)$ uniformly,
indeed exponentially small, by the progression length,
the $X^{o(1)}$ matrix dimension and total Fourier cost
$X^{o(1)}$. Write $M_u$ for the retained matrix.

Partition the possible exponents $i_u$ into a bounded
number of intervals of length at most $.04m$. For fixed
$\eta>0$ intervals with fewer than $\eta m$ residues
contribute $O(\eta)$ in operator norm. On each remaining
interval of size $P_*\ge\eta m$ (counting residues) let
$M_0$ be the average of $M_u$. For small fixed $\delta>0$
take $n=\lfloor\delta P_*\rfloor$ and use
$$
  \|M_0\|_{\rm op}^{2n}\le
             \operatorname{Tr}((M_0 M_0^*)^n).
$$
Expand as an expectation over $2n$ independent uniformly
sampled residues from this interval.
Each trace is at most $X^{o(1)}(1+o(1))^{2n}=X^{o(1)}$
in modulus by the operator bounds. A nonzero trace
requires a closed path of retained entries. Their
frequency differences telescope, so with alternating
signs $\epsilon_j$ there is a vector $a$ with
$\|a\|_\infty\le2nR$ in $O(K)$ dimensions such that
$$
   \left\|\frac{c_*}{M_*}
      \sum_{j=1}^{2n}\epsilon_j2^{i_{u_j}}
          +Q_* a\cdot\Theta\right\|\le 2n X^{-.798}.
$$
There are $X^{o(1)}$ possible vectors.

If fewer than $n$ of the $2n$ samples occur exactly
once, there are at least $n/2$ repeated draws after the
first in their classes. This event has probability
at most $2^{2n}(2\delta)^{n/2}$ by exposing sequentially.
Otherwise fix the equality pattern and all values except
the singletons of the more numerous sign. Their number
$h$ is at least $n/2$ and their unordered set is uniform
on at least
$$
              \binom{P_*-2n}{h}
                \ \ge ((1-2\delta)/(2\delta))^{n/2}
$$
possibilities. For each $a$ at most one set can satisfy
the displayed estimate, by denominator spacing and binary
uniqueness. Indeed subtracting two solutions leaves a
rational of denominator dividing $M_*$ at distance at most
$4nX^{-.798}<1/M_*$ from an integer. After removing the
common power of two, a unit modulo $M_*$, the difference
of the two binary sums is nonzero of size $<X^{.041}$.
It cannot be a multiple of $M_*/(c_*,M_*)$. This bounds the
trace by $X^{o(1)}(C\delta)^{n/2}$ with absolute $C$.
Take the $2n$th root and let first $\delta$, then $\eta$
go to zero. This proves the claim and §4.
