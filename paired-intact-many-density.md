# Marking complete inputs on almost all rows and starts

The [Many Cofactors](paired-intact-many-cofactors.md) construction
can mark $k=\lfloor\sqrt m/\ln m\rfloor$ complete inputs of a
remote column on a fraction $1-o(1)$ of the trials. The same
physical marks work through each block of consecutive starts.
Every block origin works. The part of each marked cofactor
supported on primes through $m$ can be bounded by $m^2$.

We obtain an alternative at frequency one. Either both
weighted intact gains exceed $.242$ or both gains with the
marks changed exceed $.242$ for every admissible choice of
changes on the entire successful set. The two averages use
different weights, specified below. In particular one can
delete all the marked inputs at once. The conclusion permits
exact agreement for the intact readings.

## 1. Statements

Use [Many Cofactors §1](paired-intact-many-cofactors.md#1-marks-disclosures-and-results)
at any legal gap and step, with the original odd pairing and
all $N$ rows. Thus $m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$,
$H=2h$, and $t=t_0+s$, $0\le s<w$, in a full block of starts.
The usual $w=\lfloor\epsilon m/k\rfloor$ with fixed
$0<\epsilon\le .01$ works. More generally we allow integers
$$
  k\longrightarrow\infty,\qquad kw\le .01m,\qquad
                         \frac{w}{\sqrt{mB}}\longrightarrow\infty .
$$
Fix one remote column $\sigma=uh+vG$, $u,v\in\{0,1\}$.
Seek $k$ positions $j_d\in[.4m,.75m]$ with gaps $\ge5w$
satisfying
$$
 \begin{gathered}
 z_d=t_0+Hr+\sigma+j_d=a_d p_d,\qquad
         2^w\le a_d\le 2^{2w},\quad p_d\text{ prime},\\
 \prod_{p\le m} p^{v_p(a_d)}\le m^2,\qquad
 p_*\nmid a_d,\qquad q\mid a_d\text{ for some prime }m<q<m^2 .
 \end{gathered}                                                 \tag{1}
$$
The product runs over primes. Let $E$ denote success on a
full block and be false on partial blocks. Use any one
selection on success, fixed through the block.

**Supply.** At each fixed row, all but $o(X)$ starts $t$
of the scan $I$ have success simultaneously for every
block origin modulo $w$ and every column. The estimates
are uniform in the row and legal gap and step. In particular
$\overline{\Pr_r(E)}=1-o(1)$ for the central taper, and
$[\Pr_r(E)]_\omega=1-o(1)$ under the bounded weight of
[Adaptive Pair (1)](paired-intact-adaptive-pair.md#1-statement).

**Gains.** Here assume also $w B^3=o(m)$, as for the
parameters of Many Cofactors. Use its record $\mathcal R$,
including its permitted extra message. Choose the integer
vector $\ell$ from the record at each start with
$|\ell_d|\le 2^w$ and at least one odd entry. Use
$$
             P_s=\sum_d\ell_d 2^{s-j_d}V(z_d)
$$
on $E$ and leave unsuccessful rows unchanged. With
$e(x)=\exp(2\pi\mathrm i x)$ and $c(x)=\Re e(x)$ define
$$
 \begin{aligned}
 G_{\rm int}&=\min_{i=0,1}[g_i]_\omega,\qquad
       g_i=\mathbb E_r(c(U_i)-c(A_i)),\\
 G_{\rm ch}&=\inf_{\ell}\min_{i=0,1}
       \overline{\mathbb E_r\big(c(U_i)-
                      c(A_i-\mathbf1_E P_s)\big)} .
 \end{aligned}
$$
Thus the intact statistic uses the extra bounded weight
and the changed statistic uses just the taper. For the same
$F=F_0=F_1$ as in Many Cofactors Theorem 2 and
$\rho=\exp(-1/(8\ln 2))$ we have
$$
 \begin{aligned}
   G_{\rm int} &\ge \frac{2.29}{2\pi}\bar F-o(1),\qquad
        G_{\rm ch}\ge \rho-\bar F-o(1),\\
   \max(G_{\rm int},G_{\rm ch})&>.242
                     \qquad\text{for all sufficiently large }X .
 \end{aligned}                                                \tag{2}
$$
The constant in the second line uses a refinement of the
first line. If either weighted intact gain tends to zero,
the changed first harmonics tend to zero in tapered mean
absolute value for every choice, uniformly. Both changed
gains then equal $\rho+o(1)$ even under the extra weight.
These assertions use all successful rows without selecting
a smaller class. They hold for any choice of block origin.

## 2. Reduction to short intervals

Write $A=\ln X$ and $R=5w$. We will show that outside
$o(X)$ integers $x_0\in[2X,2.9X]$ there is a number
$x_0<n\le x_0+R$ with the factorization and restrictions
on $a,p$ in (1). For each $t$ in the original scan take
$$
        x_0=t+Hr+\sigma+\lceil .41m\rceil+10wi,\qquad
                             0\le i<3k .
$$
These bases lie in the indicated range since $NH=o(X)$
and $G\le .075X$. At fixed row and column each window
is empty for at most $o(X)$ starts. By averaging, all
but $o(X)$ starts have at least $k$ occupied windows.
The conclusion holds simultaneously in all four columns
by a union bound.

Discard the $O(w)$ scan endpoints. For any origin the
anchor containing $t$ is now $t-s$ for some $0\le s<w$.
At this anchor the very same occupied inputs have slot
indices larger by $s$. Their positions remain in
$[.4m,.75m]$ since $30wk\le .30m$ and $w=o(m)$, and
distinct windows ensure spacing $\ge5w$. This proves
the supply from the short-interval estimate, including
its weighted form since the total taper mass is $\asymp X$.

The proof of the short-interval estimate adapts the
second moment argument of
[Selected Inputs §3](paired-intact-selected-inputs.md#3-supply-in-the-short-selection-interval).
We require one large prime and several smaller prime factors.
We exclude every unmarked prime through $m$ from the
remaining multiplier. The reciprocal mass lost this way
must be retained twice in the estimate for distinct inputs.

## 3. Positive weights with a restricted multiplier

Fix a smooth nonnegative nonzero $W_0\le1$ compactly supported
in $(1,2)$. Let $W(p)$ be the sum of $W_0(p/Y)$ over complete
dyadic intervals $(Y,2Y]$ inside
$$
                 [8X 2^{-2w},\, X2^{-w}/2].
$$
Here $p$ is prime unless stated otherwise. Put
$$
 \begin{gathered}
   \mathcal L=\{p:p\le m\}\cup\{p_*\},\qquad
   D_0=\prod_{p\in\mathcal L}p,\qquad
   \delta_0=\prod_{p\in\mathcal L}(1-1/p)\asymp 1/B,\\
   \alpha=\delta_0\sum_p\frac{\ln p}{Ap}W(p)
                    \asymp \frac{w\delta_0}A,\qquad
       \tau=R\alpha\asymp \frac{w^2}{mB}\longrightarrow\infty .
 \end{gathered}
$$
The comparisons follow by Mertens and the prime number
theorem since there are $\asymp w$ dyadic intervals at
scale $X^{1-o(1)}$. For $X\le ap\le4X$ this support
forces $2^{w+1}\le a\le2^{2w-1}$.

Set
$$
 \xi_1=e^{-10}(\ln\tau)/1000,\qquad
 \zeta_i=e^{10+2i^2+1}\xi_i,\qquad
 \xi_{i+1}=100(i+1)^4\zeta_i .
$$
Stop at the first $I_1$ with $\xi_{I_1}\ge200\ln A$.
In band $i\ge1$ take all primes in complete dyadic
intervals within $(e^{\xi_i},e^{\zeta_i}]$, excluding
intervals meeting $[m,m^2]$ or containing $p_*$. If
intervals on both sides of $[m,m^2]$ remain, keep only
the side of larger reciprocal prime mass. Use one more
band numbered zero consisting of the primes $m<q<m^2$.
Write $\lambda_i$ for the sum of reciprocal primes
in band $i$. We have $\lambda_0\asymp1$ and
$\lambda_i\gg1+i^2$, $\lambda_i\ge1$ for $i\ge1$.
Indeed before the exclusions the mass in band $i\ge1$
is $10+2i^2+1+o(1)$ by Mertens. The excluded intervals
cost at most $\ln2+o(1)$ and then we keep at least half.
Also $I_1=O((\ln\ln A)^{1/3})$ and
$\sum_{i\le I_1}\zeta_i\le(\ln A)^{1+o(1)}=o(w)$
by the cubic growth of $\ln(\xi_i/\xi_1)$ and the
stopping rule.

Define
$$
   f(a)=\sum_{\substack{a=d\prod_{i=0}^{I_1}q_i\\(d,D_0)=1}}
             \prod_{i=0}^{I_1}\lambda_i^{-1},
    \qquad c_n=\sum_{ap=n}\frac{\ln p}{A}W(p) f(a),
$$
where each $q_i$ is a prime in its band. Every positive
weight in $[X,4X]$ has the required factorization.
Indeed the smooth part of $a$ consists of exactly one
prime from each band below $m$. If $j$ is the last such
band, the prime from it is at most $m$ and the others
have logarithms summing to at most
$\sum_{1\le i<j}\zeta_i\le \xi_j\le \ln m$. If there is
no such band the smooth part is one. Band zero supplies
the required medium prime and $p_*$ is absent.

## 4. Cofactor moments and the integrated Selberg bound

Omit band $i\ge1$ in the definition of $f$ to form $f_i$,
leaving the restriction $(d,D_0)=1$ unchanged. Set
$g=f_i$ when $u=0$. For $i\ge2$, a retained dyadic
interval $(Y,2Y]$ of band $i-1$ and an integer
$1\le u\le C e^{10i^2}$ put
$$
   g(a)=\sum_{\substack{p_1\cdots p_u\mid a\\Y<p_j\le2Y}}
          f_i(a/(p_1\cdots p_u))
$$
with the $p_j$ ordered primes, repetitions allowed.
This $u$ denotes a power in the moment calculation.
For $W_1(a)=a/\varphi(a)$ we have
$$
  \sum_{a\le e^{4w}}\frac{g(a)^l W_1(a)^8}{a}
    \ll w\delta_0 \exp(O(u\ln(2+u)))\qquad(l=1,2),             \tag{3}
$$
and similarly for $f$ at $u=0$.

Extend to the Euler product on primes through $e^{4w}$
with local weights $p^{-v}W_1(p^v)^8$. Its mass is $O(w)$
by Mertens. After normalization the prime indicators are
independent with probabilities $1/p+O(1/p^2)$. The mass
of the empty pattern at all primes of $\mathcal L$ is
$O(\delta_0)$ as a fraction of the total. Relative to
this pattern, each required band below $m$ contributes
from its unique prime with exponent one a ratio
$$
       \sum_{p\text{ in band }j}
               \frac{W_1(p)^8}{p\lambda_j^l}
                 \le \lambda_j^{1-l}(1+O(1/\lambda_j)).
$$
This costs a bounded product over the bands. Primes above
$m$ outside $\mathcal L$ are unrestricted in $d$.
For a required band there the factor is $\omega_j(a)/\lambda_j$,
where $\omega_j$ counts distinct primes in that band.
Its first and second moments are $\le1+O(1/\lambda_j)$
by factorial moments, again giving bounded product.

When $u>0$, modify this calculation in band $i-1$. If
above $m$, its extra multiplicity costs at most
$\omega_Y(a)^u$, where $\omega_Y$ counts distinct primes
in $(Y,2Y]$. Cauchy with the bounded fourth moment of
$\omega_{i-1}/\lambda_{i-1}$ and $\mathbb E\exp(\omega_Y)\ll1$
bounds the extra cost by $\exp(O(u\ln(2+u)))$.
If below $m$, its pattern must contain exactly $u+1$
prime factors counted with multiplicity, one marked and
all others from $(Y,2Y]$. Bound the $l$-th power of the
multiplicity by the first power times $((u+1)!)^{l-1}$.
Summing the ordered choices directly gives a ratio at most
$$
    ((u+1)!)^{l-1}\!
       \left(\sum_{p\text{ in band }i-1}
             \frac{W_1(p)^8}{p\lambda_{i-1}^l}\right)
       \left(\sum_{Y<p\le2Y}\frac{W_1(p)^8}p\right)^u .
$$
We used submultiplicativity of $W_1$. This proves (3).

Let $M=X\exp(o(w))$ and consider coefficients supported on
$n=ap\asymp M$, $W(p)>0$, with $|d_n|\ll g(a)$. Such a
representation is unique since $p=X^{1-o(1)}$ and $a\le e^{4w}$.
Writing $C_u=\exp(O(u\ln(2+u)))$ we claim
$$
 \begin{aligned}
   \sum_n|d_n|^2 &\ll C_u M\alpha,\\
   \sum_{s\le V'}\sum_n |d_n d_{n+s}|
               &\ll C_u V'M\alpha^2\qquad(1\le V'\ll M).
 \end{aligned}                                                \tag{4}
$$
In the second line $s$ is positive. The first follows by
$O(M/(aA))$ prime choices per cofactor and (3) at $l=2$.
For the second write $a'p'-ap=s$ and $d=(a,a')$, so
$d\mid s$. At fixed $a,a',s$ the line of possible $p,p'$
has coprime slopes $a'/d,a/d$ and parameter length
$O(Md/(aa'))$. At every prime $l\le M^{.0001}$ not dividing
$2aa'$ there are two forbidden classes, or one if $l\mid s/d$.
By the [Selberg square (7)](paired-intact-selected-inputs.md#2-counting-residue-classes-with-exclusions)
with support $M^{.005}$ and Mertens, the count is
$$
     \ll \frac{Md}{aa'A^2}W_1(a)^2 W_1(a')^2 W_1(s/d)+O(M^{.03}).
$$
Indeed the total of the local hit probabilities times
$\ln l$ is at most $.0002\ln M+O(1)$. Away from the
excluded primes use $1-2/l\le (1-1/l)^2$, and for a
single class the extra factor is $W_1(l)$. The rounding
error summed over cofactors is $M^{.03+o(1)}$ per shift,
since $a,a'\le X^{o(1)}$ and $\sup g(a)\le
(1+O(A))^{I_1+1+u}=X^{o(1)}$. Now
$\sum_{s\le V',\,d\mid s}d W_1(s/d)\ll V'$ by the divisor
expansion of $W_1$ and $\sum_{l\ge1}1/(l\varphi(l))<\infty$.
Use (3) at $l=1$ to sum $g(a)W_1(a)^2/a$ at cost
$O(w\delta_0 C_u)$. We retain this density once for
each cofactor, proving (4).

For $V\ge1$ this implies
$$
      \int_{-V}^V\left|\sum_n d_n n^{-1-it}\right|^2 dt
                 \ll C_u\left(\alpha^2+V\alpha/M\right).       \tag{5}
$$
Majorize by a constant times the integral with weight
$(\sin(t/V)/(t/V))^2$ over the line. Its transform is $O(V)$
and restricts differences to $O(M/V)$.

## 5. The high-frequency second moment

Here and in §§6–7, $t$ denotes the Fourier variable.

Use a smooth cutoff $\psi$ supported in $(1/2,6)$ and equal
to one on $[1,4]$. Set
$$
        S(t)=\sum_n c_n\psi(n/X)n^{-1-it},\qquad
                      V_0=\exp(3A^{1/3}).
$$
For $V_0\le V\le X^{1.01}$ we prove
$$
       \int_{V_0\le|t|\le V}|S(t)|^2dt
                        =o(\alpha^2)(1+VR/X).                 \tag{6}
$$

Use the band argument proving Selected Inputs (12). We
give details to make clear why $\tau\to\infty$ suffices.
For each complete dyadic interval $(Z,2Z]$ in
an auxiliary band $i\ge1$, use
$$
     U_{Z,v}(t)=\sum_{Z<q\le2Z,\ q\ {\rm prime}}
            q^{-1-it}e(v\ln(q/Z)/4),\qquad v\in\mathbb Z .
$$
Extract one prime from band $i$ in $S$ and expand the cutoff
in $\ln(q/Z)$ by a period-four Fourier series as there.
This gives $S=\lambda_i^{-1}\sum_{Z,v} U_{Z,v}H_{Z,v}$,
where $H_{Z,v}$ is supported on $a p\asymp X/Z$ with
coefficients bounded before the reciprocal weight by
$O((1+|v|)^{-5}f_i(a))$ on $W(p)>0$. The extraction is
exact by the definition of $f$, leaving $f_i$ on the
remaining cofactor.

Set $\gamma_i=(1-1/(i+1))/1000$. Call band $i$ small
when all $|U_{Z,v}|\le Z^{-\gamma_i}(1+|v|)^2$ in it.
If band one is small, (5) for $H_{Z,v}$ gives after
summation an $L^2$ norm
$O(e^{-\gamma_1 \xi_1})\alpha\sqrt{1+VR/X}$ since
$Z\le e^{\zeta_1}\le\tau=R\alpha$. If the first small band
is $i\ge2$, the preceding band fails for some $Y,z$.
Insert the majorant
$$
          Y^{u\gamma_{i-1}}(1+|z|)^{-2u}|U_{Y,z}|^u
                  \ge1,\qquad u=\lceil\ln Z/\ln Y\rceil .
$$
Here $u\le 1+\zeta_i/\xi_{i-1}\le C e^{10i^2}$.
The polynomial $U_{Y,z}^u H_{Z,v}$ splits into $O(1+u)$
dyadic pieces of scales $M\gg X$ with $M=X\exp(o(w))$.
The coefficients are bounded by
$O((1+|v|)^{-5}g(a))$ for the cofactor $a$ of the
new product by the definition of $g$ in §4. Thus (5)
applies directly. After summing the $v,z$ costs, the
norm bound for given $Y,Z$ is at most a constant times
$$
     \alpha\sqrt{1+VR/X}\cdot
       Z^{-\gamma_i}Y^{u\gamma_{i-1}}\exp(O(u\ln(2+u))).
$$
We used a union over the possible preceding failures.
As in Selected Inputs the product after the dot is
$\le Z^{-c/i^2}$ for an absolute $c>0$. Indeed
$\gamma_i-\gamma_{i-1}=1/(1000i(i+1))$,
$u\ln Y\le \ln Z+\zeta_{i-1}\le(1+1/(100 i^4))\ln Z$,
and $u\ln(2+u)\ll i^2(\ln Z)/\xi_{i-1}=o((\ln Z)/i^2)$
uniformly. Sum first over $Z$ and then the $O(\zeta_{i-1})$
choices of $Y$. The remaining sum over $i$ is
$O(\sum_{i\ge2} i^2 \zeta_{i-1}e^{-c \xi_i/i^2})=o(1)$.
Removing the dyads meeting the medium band only reduced
the numbers of summands and preserved the mass bounds.

The remaining set $E_*$ lies in $V_0\le|t|\le X^{1.01}$
where the last band fails. It has measure $\le X^{.02}$.
Indeed for fixed $Z,v$ there take $d=\lfloor A/\ln Z\rfloor$.
Then $Z^d=X^{1-o(1)}$, $d!\le X^{1/200}$ and
the squared coefficient sum of $U_{Z,v}^d$ including
reciprocal weights is at most
$d!(\sum_{Z<q\le2Z}q^{-2})^d\le X^{-1+1/200+o(1)}$.
Its length is $X^{1+o(1)}$. Ordinary mean value, or
expansion with the harmonic off-diagonal bound as in
Selected Inputs, gives failure measure
$\ll X^{.01+1/200+.002+o(1)}(1+|v|)^{-4d}$.
This proves the claim by summation.

## 6. The single giant prime on the exceptional set

We show $\int_{E_*} |S|^2\ll_C A^{-C}$ for any fixed $C$,
completing (6). Restrict $a\le e^{4w}$ and expand $\psi$
by Fourier inversion in the logarithmic variable.
The sum over $a$ costs $O(w)$ by (3).
On the giant factor replace $\ln p$ restricted to primes
by $\Lambda(p)$ on integers, at pointwise cost
$X^{-1/2+o(1)}$ from higher powers, harmless on $E_*$.
It suffices to treat each cutoff $W_0(p/Y)$ with
$Y=X^{1-o(1)}$.

Set $M_1=\mu_{\rm Mob}\mathbf1_{[1,K]}$ with $K$ a power of
two in $[2\sqrt X,4\sqrt X)$. Use the exact convolution
$$
           \Lambda=2M_1*\log-M_1*M_1*\mathbf1*\log
                                 \qquad(n\le2X),
$$
obtained by expanding
$(\mu_{\rm Mob}-M_1)^{*2}*\mathbf1*\log$, supported
above $K^2$. Before expanding $W_0$ split the factors
into full dyadic intervals or the singleton one. Keep
only boxes meeting the product support. There are
$O(A^4)$ boxes, each of product scale $X^{1-o(1)}$.
Expand $W_0$ by Fourier inversion in the logarithmic
variable too.

For either Fourier shift exceeding $V_0/10$ in modulus,
rapid transform decay suffices. Indeed for arbitrary
shifts the product of the polynomials in the box has
squared integral $A^{O(1)}$ over the translated set.
More generally for a scale $Z\ge X^{.43}$ through $O(X)$
and coefficients bounded by $O(A d_4(n))$ this follows
as in [Cover (6)](paired-mobius-cover.md#3-high-frequencies).
The normalized kernel $Z^{-1}\sum_{n\asymp Z} n^{iv}$ at
frequency difference $v$ is
$O((1+|v|)^{-1}+X^{-.03})$. For $|v|\le X^{.15}$ compare
with the integral. Up to $X^{.75}$ use the second derivative
estimate $O(\sqrt{|v|}/Z+1/\sqrt{|v|})$ and above that
through $3X^{1.01}$ the third derivative estimate
$O(|v|^{1/6}Z^{-1/2}+|v|^{-1/6})$. Thus the absolute
kernel has integral $O(A)$ in either variable since
$|E_*|\le X^{.02}$. Schur's test gives the claim with
reciprocal weights $1/n$ by $d_4^2\le d_{16}$ and
elementary divisor summation.

On the retained shifts the frequency $t'$ lies between
$V_0/2$ and $2X^{1.01}$ in modulus. If the longest
factor scale $Z_1$ exceeds $X^{.56}$, it has coefficient
one or $\ln n$. Up to $|t'|=X^{.10}$ its reciprocal
weighted sum is $O(A(1/|t'|+|t'|/Z_1))$ by integral
comparison, with squared integral $O_C(A^{-C})$ on
this range. At larger frequencies the second derivative
bound is $O(A(\sqrt{|t'|}/Z_1+1/\sqrt{|t'|}))=O(X^{-.045})$,
enough on $E_*$. All other factors cost only powers of $A$.

Otherwise $X^{.24}\le Z_1\le X^{.56}$. The complete
dyadic polynomial of the longest factor with coefficients
$\mu_{\rm Mob},1$ or $\ln n$ and reciprocal weights
is $O(\exp(-(\ln Z_1)^{1/10}))$ by
[Teräväinen, Lemma 8](https://arxiv.org/pdf/1510.06005#page=9).
Here $\exp((\ln Z_1)^{1/3})\le |t'|\le Z_1^{10}$ as
required. The remaining factors form a polynomial of
scale $\ge X^{.43}$ and the preceding kernel argument
bounds its squared integral by $A^{O(1)}$. This proves
the required exceptional-set estimate by the triangle
inequality in $L^2$, including the Fourier shifts.

## 7. Low frequencies and the short windows

For $|t|\le V_0$ mark one prime per band as in §3 and
sum over the remaining multiplier $d$. It must avoid
$\mathcal L$. Replace its reciprocal-weighted sum
at scale $Z=X/(p\prod q_i)\ge2^{w-o(w)}$ by $\delta_0$
times the unrestricted integral. To verify an exponentially
small error, use inclusion and exclusion through
$r_0=\lfloor w/(100\ln m)\rfloor$ primes. Each product
$d'$ through order $r_0+1$ is at most $(m^4)^{r_0+1}\le e^{.05w}$.
In the restricted sum over multiples of $d'$ integral
comparison gives $1/d'$ times the unrestricted integral
plus $O((1+|t|)/Z)$. There are at most $e^{.05w}$
such products. For the complex sum bound the absolute
truncation error by the order $r_0+1$ sum of positive
terms with no oscillation, using the binomial identity
for partial alternating sums. This costs at most a constant
times
$$
       \frac{(\sum_{\ell\in\mathcal L}1/\ell)^{r_0+1}}
                  {(r_0+1)!} \le e^{-c w}
$$
for some absolute $c>0$, by Mertens and
$\ln r_0\ge(.5-o(1))\ln m$. Indeed all $d'$ are much smaller
than $Z$ so each positive reciprocal-weighted sum is
$O(1/d')$. The same bound holds for the truncation in
$\delta_0$. The resulting total error $O(e^{-c' w})$
for some $c'>0$ suffices even after integration over
$|t|\le V_0$.

Thus $S(t)$ equals the Fourier transform at $t$ of
$x\mapsto\alpha\psi(e^x/X)$ with kernel $\exp(-itx)$
up to $O(\alpha e^{-c''w})$ for some fixed $c''>0$.
Indeed the unrestricted integral in $d$ gives exactly
the common transform without $\alpha$, after substituting
$x=\ln(dp\prod_i q_i)$. The prime factors contribute
their reciprocal weights, and
$\sum_{\mathbf q}\prod_i(\lambda_i q_i)^{-1}=1$.

Take a smooth function $0\le J\le1$ supported compactly
in $(-1/3,0)$ with integral greater than $.29$.
Put $\delta=R/X$. By Plancherel,
$$
  \int_{\ln(2X)}^{\ln(3X)}
   \left|\sum_n\frac{c_n}{n\delta}
           J\left(\frac{x-\ln n}\delta\right)
                           -\alpha\int J\right|^2dx=o(\alpha^2).
$$
The cutoff is one on this range and at all contributing
inputs. Use the preceding estimate through $V_0$, then
(6) up to $1/\delta$ and on dyadic blocks above it,
using the rapid decay of $\widehat J(\delta t)$.
Beyond $X^{1.01}$ use the same decay and the trivial
bound on $S$ from (3). The continuous comparison
transform above $V_0$ is negligible by smoothness.

For $x\in[\ln x_0,\ln(x_0+1))$ a contributing $n$ lies
in $(x_0,x_0+R]$. Indeed $n>e^x$ and
$n<(x_0+1)e^{\delta/3}$ with $x_0$ bounded away from
$3X$ by a fixed fraction in the original trial. Its weight
apart from $c_n$ is at most $1/(2R)$.
The intervals for distinct integers $x_0$ are disjoint with lengths
$\asymp1/X$. Thus a window with total weight
below $\tau/2$ forces discrepancy at least $.04\alpha$
on its entire logarithmic interval. The mean square
bound excludes all but $o(X)$ such windows, as required.

## 8. Conditional uniformity and gains on the whole successful set

Assume $wB^3=o(m)$ as in the gains statement.
We can also allow the residue modulus $D$ in the record
to be as large as $X^{.02}$. We will use the following
version of [Many Cofactors (2)](paired-intact-many-cofactors.md).
At each fixed nonzero integer $a$,
$$
   \frac1w\sum_{s<w}\sup_{\ell,\,|f|\le1}
       \left|\mathbb E_r\mathbf1_E f(\mathcal R)e(a P_s)\right|
                                                =o(1)          \tag{7}
$$
uniformly in every full block. As there, $f$ and $\ell$
are functions of the record and can vary with $s$.

To verify this use [Many Cofactors §§3–4](paired-intact-many-cofactors.md#3-a-progression-for-each-possible-list).
The only needed changes are the following.

* In its (6) the sum over lists is still $\exp(O(kB))=\exp(o(w))$
  since $kB/w\le .01mB/w^2\to0$. The product of the cofactor
  parts above $m$ is at most $2^{2wk}\le X^{.021}$.
* In its (7) the truncation degree $\lceil wB^2\rceil$ has
  logarithmic modulus cost $O(wB^3)=o(m)$. Including the
  residue and cofactor conditions gives total modulus
  $\le X^{.041+o(1)}$. The relative CRT rounding error
  remains $O(X^{-.75})$, and the binomial tail estimate
  is unchanged. The first nonzero coefficient in the
  geometric sum still gives the slope bound when all
  coefficients are multiplied by $a$. Indeed the ratio of
  the bound for the later slots to the leading lower bound
  is $O(m^{11}2^{-3w})$ by spacing. The slope times the
  enlarged modulus remains $o(1)$ by $j_d\ge.4m$ and
  $w=o(m)$, and the slope times $N$ in absolute value is
  still at least $X^{.19}$ by $j_d\le.75m$.
* In its (8) the vector before multiplying by $a$ is nonzero
  by the first time with an odd entry, so the product argument
  applies unchanged. The permitted message size is still
  $\exp(o(w))$. The record still determines each omitted unit
  to uniform error $o(1)$ by the terminal approximation there.

In particular (7) also holds with $P_s-U_i$ in place of
$P_s$. By trigonometric approximation, for every fixed
continuous function $J$ of period one,
$$
 \frac1w\sum_{s<w}\sup_{\ell,\theta}
   \left|\mathbb E_r\mathbf1_E
       \left(J(P_s-U_i+\theta(\mathcal R))-\int_0^1 J(x)\,dx\right)
   \right|=o(1),                                               \tag{8}
$$
where the rotations can be arbitrary functions of the record.
The same applies without $U_i$. All higher harmonics here
test the marks and omissions. The intact unit always has
frequency one.

For clarity write
$$
 F(t)=\sup_{\ell,\,|f|\le1}
     \left|\mathbb E_r\mathbf1_E f(\mathcal R)e(A_i-P_s)\right|,
                \qquad h_{\min}=\min_i\bar H_i ,
$$
with $F(t)=0$ on partial blocks and
$H_i(t)=\mathbb E_r\|A_i-U_i\|$. The reference affects
only the constant rotation at each start, so $F$ does
not depend on $i$. By (7) and the chord bound,
$\bar F\le 2\pi h_{\min}+o(1)$. This uses the fact that
the taper varies by relative $o(1)$ across a block.
By [Adaptive Pair (1)](paired-intact-adaptive-pair.md#1-statement)
we have $G_{\rm int}\ge 2.29h_{\min}-o(1)$. For any
allowed simultaneous change the modulus of its full
row mean is at most $F(t)+\Pr_r(E^c)$, using $f=1$.
Thus the tapered mean of this modulus is at most
$\bar F+o(1)$ by the supply. The omitted cosine mean
is $\rho+o(1)$ uniformly by [Poisson (1)](paired-poisson.md)
and [Disjoint (5)](paired-disjoint.md). This proves the first
line of (2) and the assertion when either weighted intact
gain tends to zero, since the extra weight is bounded and
at least one.

### Refinement by a circle inequality

Put
$$
 J(x)=\max_{y\bmod1}\big(c(x-y)-5\|y\|\big).
$$
This function is continuous and has integral less than $.064$.
To see this, let $r=\|x\|$ and
$a=\arcsin(5/(2\pi))/(2\pi)$. The triangle inequality on
the circle and motion along a shortest arc give
$$
       J(x)=\max_{0\le v\le r}\big(c(v)+5v\big)-5r .
$$
Indeed a residual distance $v>r$ cannot improve on doing
nothing. The function $c(v)+5v$ increases up to $a$, decreases
to $1/2-a$ and increases again up to $1/2$. The corresponding
formula for $J$ is $c(r)$ for $r\le a$ and the larger of
$c(r)$ and $c(a)-5(r-a)$ thereafter.

Integrating with just the line for $r\ge a$ gives
$$
 \frac5{2\pi^2}+(1-2a)c(a)-5(1/2-a)^2<.05671 .
$$
At $r=.46$ the line still exceeds $c(r)$ and at $r=1/2$
the cosine exceeds the line by less than $.163$. Since
the cosine is convex on $[.46,1/2]$, the extra integral
counting both sides is at most $.04\cdot .163$ by the
triangle bound. This proves the claim. For the numerical
inequalities one may use $3.14159<\pi<3.14160$,
$.14646<a<.14648$, $.6055<c(a)<.6057$ and $c(.46)<-.9685$.
The bounds on $a,c(.46)$ follow by the alternating sine
and cosine series through degree ten and the first omitted
term, using $c(.46)=-c(.04)$. Also $c(a)=\sqrt{1-(5/(2\pi))^2}$.

In $F$ it suffices to take unit $f$ and maximize real
parts, by aligning the conditional means on each record.
Write $f=e(-\theta)$. By the definition of $J$,
$$
       c(A_i-P_s-\theta)
          \le J(P_s-U_i+\theta)+5\|A_i-U_i\| .
$$
Averaging (8) with this $J$ gives $\bar F\le .064+5h_{\min}+o(1)$.
Consequently the maximum in (2) is at least
$$
 \max\{2.29h_{\min},\ \rho-.064-5h_{\min}\}-o(1)
       \ \ge\ \frac{2.29(\rho-.064)}{2.29+5}-o(1)>.242 .
$$
Here $\rho>.8349$. This proves the second line of (2).

## 9. A pointwise alternative and a single possible exceptional subset

Fix the selection and the record. At all but $o(X)$ starts
the two individual signed gains are at least $.1983$
simultaneously for **every subset of marks except possibly
one**. Subsets here are sets of indices within the common
ordered list, with the original sign used for deletion.
The empty subset is included. Further, at each of these
starts either both intact gains are at least $.1983$ or
both gains are at least $.1983$ for every allowed change
depending on the record. These are ordinary row means.

Indeed let $P,P'$ denote deletions for two distinct subsets,
extended by zero on $E^c$. The coefficient vector of $P-P'$
on $E$ has an odd entry, with all entries $0,\pm1$.
Alternatively one may take zero and any allowed change.
By (8) without $U_i$, applied to $J(x)=|1+e(x)|$, and
by the supply, outside $o(X)$ starts we have uniformly
in the two choices and all constant rotations $\theta$,
$$
          \mathbb E_r |1+e(P-P'+\theta)|=4/\pi+o(1).
$$
This follows by Markov on the average of the supremum
errors, so the number of subsets causes no loss. Aligning
the two complex means separately and using the triangle
inequality gives
$$
     |\mathbb E_r e(A_i-P)|+|\mathbb E_r e(A_i-P')|
                                      \le 4/\pi+o(1).
$$
The moduli are the same for both references. The claimed
alternatives now follow since $\rho-2/\pi>.1983$ and
the omitted means are $\rho+o(1)$. No argument here
excludes the empty subset from being exceptional.
