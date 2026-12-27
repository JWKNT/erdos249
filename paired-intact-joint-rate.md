# The second linear coefficient at the sharp interval length

The [local signed comparison](paired-intact-local-gain.md)
bounds both original cosine gains at one start. Its coefficient
on the discrepancy of reference one can be increased when
many primes have large signed contributions after counting
their hits on **both** sides of the gap. We give a finite formula
for this coefficient. It uses only the gap, the start, small
Euler factors and congruences at primes up to $m(\ln m)^3$.
It is independent of the step prime.

The result keeps the leading interval length constant $4-2\eta$,
including the tradeoff for a reduced coefficient on reference
zero. In the model with one free common scalar, neither a
smaller leading constant nor a uniformly diverging multiple
of the new coefficient works. The negative results concern
the model. They give no exception for the totient series.

## 1. The trial and the bounds

Use the [disjoint trial](paired-disjoint.md#1-the-statistic).
Thus $X$ is an integer scale and
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\qquad B=\ln m,\qquad b=\ln B,
 \qquad P=m/10,\qquad \Pi=\prod_{q\le P}q,\qquad h_0=2\Pi,\\
 M=m^3,\qquad N=\lfloor X^{.8}\rfloor,\qquad
 D=NM,\qquad T=Dh_0,\qquad
 L=\left\lfloor\log_2\frac{X}{m e^{\sqrt B/4}}\right\rfloor .
 \end{gathered}
$$
Throughout, $p,q$ denote primes. Fix any legal strict gap $G$.
Thus $G=3g$ with $4\mid g$, $m^{1.08}\le G\le .075X$, and
$\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor)$
divides $g$. Use the legal $p\in[M,2M]$, which satisfy
$p\nmid G+j$ for $|j|\le3m$, and set $h=ph_0$. The starts
$t=3n-3+j_0$, with $.852X\le n\le.878X$, $4\mid n$ and
$0\le j_0\le11$, form the consecutive scan.

Write $e(x)=\exp(2\pi\mathrm i x)$, $\|x\|$ for distance
to the nearest integer and $\Delta_a f(t)=f(t+a)-f(t)$.
Use all the original entries
$$
 \begin{aligned}
 F_P(z)&=\prod_{q\le P,\ q\mid z}(1-1/q),&
 V(z)&=\sum_{\substack{1<d<z,\ d\mid z\\(z/d,\Pi)=1}}\varphi(d),\\
 Z_k(t)&=\sum_{j=1}^k2^{-j}\Delta_G V(t+j),&
 D_k(t)&=\Delta_h Z_k(t),\qquad k=L,m,\infty .
 \end{aligned}
$$
For $i=0,1$ take the uniform mean over $N\le r<2N$ and put
$$
 \begin{aligned}
 A_{r,i}&=D_L(t+2rh)-D_m(t+ih),\\
 Y_{r,i}&=D_\infty(t+2rh)-D_\infty(t+ih),&
 U_{r,i}&=A_{r,i}-Y_{r,i},\\
 H_i(t)&=\mathbb E_r\|Y_{r,i}\|,&
 J_i(t)&=\mathbb E_r\|Y_{r,i}\|^2,\\
 g_{i,p}(t)&=\mathbb E_r
       \big(\cos(2\pi U_{r,i})-\cos(2\pi A_{r,i})\big).
 \end{aligned}
$$
Every row has its original sign and weight.

### A finite formula

Set $J=\lceil4B\rceil$. For $v=0,1$, $1\le j\le J$ and
$P<q\le mB^3$ form
$$
 \begin{aligned}
 w_{v,j}(t)&=2^{-j}F_P(t+vG+m+j)\frac{t+vG}{2^m},\\
 A_q(t)&=\frac m q\max_{c\bmod q}
       \left|\sum_{\substack{v,j\\vG+j\equiv c\bmod q}}
                                      (-1)^v w_{v,j}(t)\right|.
 \end{aligned}                                                   \tag{1}
$$
There is at most one summand per side in a class. For $x>0$ put
$$
 \begin{aligned}
 R_t(x)&=\sum_{\substack{P<q\le mB^3\\ A_q(t)\ge x}}\frac1q,
 & K(t)&=\max_{x>0,\ R_t(x)>0}
                    \frac{x}{b+\ln(1/R_t(x))},\\
 \Lambda_{\rm a}(t)&=\frac Bm K(t).
 \end{aligned}                                                   \tag{2}
$$
It suffices to take the maximum over the positive values in
(1). The denominator measures the cost of prescribing several
prime hits with contributions at least $x/m$. The same
quantity controls the upper tail when sampling the rows.

### Signed comparison

Fix $0<\eta,\epsilon<1$. There are positive $c,C$ depending
only on $\eta,\epsilon$ with the following property. For
$0<\gamma\le1$, possibly depending on $X$, write
$$
          n_\gamma=
          \big(\log_2^*m-\log_2^*(1/\gamma)\big)_+ ,
$$
where $\log_2^*$ counts iterations to reach a value at most one.
At every sufficiently large scale, for every legal strict gap
and every interval $I$ in the scan with
$$
              |I|\ge\big(C+(4-2\eta+\epsilon)n_\gamma\big)T ,
$$
all but at most an $\eta$ proportion of the legal primes have
a start $t\in I$ with
$$
 \boxed{\displaystyle
        g_{i,p}(t)\ge c\big(\gamma H_0(t)+J_i(t)
                              +\Lambda_{\rm a}(t)H_i(t)\big)
                             \qquad(i=0,1).}                    \tag{3}
$$
The start may depend on the prime. In particular for
$\gamma=1$ one can use length $(4-2\eta+\epsilon)T\log_2^*m$
by first using $\epsilon/2$. The inequalities allow exact
agreement of the two lists with their omissions. If the
totient series is irrational then (5) below shows that
all $H_i$ are positive, so both gains obtained are strict.

For orientation, put
$$
 a_0=\frac{B}{mb},\qquad u=\lceil\sqrt{2b/\ln2}\rceil,\qquad
 \Phi(t)=\max_{1\le j\le u,\ v=0,1}2^{-j}F_P(t+vG+m+j).
$$
At every gap we have
$$
 a_0\,\frac{\Phi(t)}{u}\ll
 a_0\max_{1\le j\le u,\ v=0,1}
                   \frac{2^{-j}F_P(t+vG+m+j)}{j}
         \ll\Lambda_{\rm a}(t)\ll a_0\Phi(t).                   \tag{4}
$$
In particular the lower bound in (4) includes
$a_0\Phi(t)/(1+\ln(1/\Phi(t)))$ up to an absolute constant.
For [controlled gaps](paired-gap-primes.md) satisfying (1)
there, $\Lambda_{\rm a}(t)\asymp a_0\Phi(t)$, uniformly in $t$.

### Scope of sharpness

In the common-scalar model keep **all true omissions**
$U_{r,i}$ fixed. Use a real $S_*$ and substitute
$$
 \alpha=-(2^G-1)S_*,\qquad
 Y_{r,i}\equiv 2^t(2^h-1)(2^{2rh}-2^{ih})\alpha\pmod1,\qquad
 A_{r,i}=U_{r,i}+Y_{r,i}.                                      \tag{5}
$$
The [exact identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives the original turns for $S_*=\sum_{n\ge1}2^{-n}\varphi(n)$.
For arbitrary $S_*$ the resulting finite turns need not be
those of a proper-divisor table. The positive assertion (3)
also holds uniformly in this model, as verified in §4.

At every sufficiently large scale and every legal gap a single
$S_*$ gives, for $1-o(1)$ of the legal primes, at **every**
start of the scan, positive $H_0,H_1$ and at least one of
$$
        \min_i |g_{i,p}|\ll H_0/B,\qquad
        |g_{1,p}|\ll\Lambda_{\rm a}(t)H_1 .                     \tag{6}
$$
Thus if $\gamma B\to\infty$, replacing $\Lambda_{\rm a}$
in (3) by any uniformly diverging multiple fails in this
model even on the full scan. In particular this applies
whenever $n_\gamma\to\infty$. In that regime the leading
length constant is also necessary, even for the term
$\gamma H_0$ alone. Sections 5–8 prove these assertions
and give a further restriction on coefficients independent
of $t$. Sharpness here does not preclude a better bound
at some individual starts.

## 2. Size of the coefficient

The [geometric mean bound of Signed Mean §3](paired-intact-signed-mean.md#3-a-signed-reference-tail-with-two-counting-estimates)
gives $\Phi(t)\gg \exp(-\sqrt{2(\ln 2)b})\gg 2^{-u}$.
Indeed $\prod_{j=1}^u F_P(t+m+j)\gg B^{-1}e^{-C_0u}$
by counting at most $1+u/q$ multiples of $q$ and using
Mertens' theorem. Take the geometric mean after including
the factors $2^{-j}$. Thus $w_{v,j}\ll\Phi$ even for $j>u$.
In particular $A_q\ll\Phi$. Prime summation gives
$R_t(x)\ll b/B<1$, proving the last inequality of (4).

To prove the middle inequality extend the two sequences
$f_j=w_{0,j}$ and $g_j=w_{1,j}$ by zero off $[1,J]$.
Let $D_*=\max_{1\le j\le J}\max(f_j,g_j)/j$.
For $q>2J$ with no overlap in (1), the maximum before
multiplication by $m/q$ is at least $D_*$. Otherwise
$G\equiv d\bmod q$ for a unique $|d|<J$ and this maximum
is $\|f-\tau_d g\|_\infty$ on the integers, where
$(\tau_d g)_j=g_{j-d}$. The support of the two aligned
sequences has span below $q$.

At most one integer $d$ gives a maximum below $D_*/3$.
Indeed two such shifts give a nonzero difference $v$ with
$$
     \|f-\tau_v f\|_\infty,\quad \|g-\tau_v g\|_\infty
                                      < 2D_*/3
$$
by the triangle inequality. At the maximizing index $j$
iterate the corresponding bound towards the left at most
$j$ times until the sequence is zero. This contradicts
the value $jD_*$ there. Exclude the prime divisors of
$G-d$ for this one possible exceptional shift, if it exists.
Here $G-d\ne0$ since $G>J$. In $[20m,40m]$ this
loses at most $(\ln2+o(1))m/B$ primes, leaving
$\gg m/B$ by the prime number theorem. For these primes
$A_q\ge D_*/120$. Their reciprocal mass is $\gg1/B$,
proving (4) since $(t+vG)/2^m\asymp1$. A maximizing slot
of $\Phi$ satisfies $j\le\log_2(1/\Phi)$.

If a reciprocal mass $\gg1/B$ of primes in a fixed band
$[C_1m,C_2m]$ above $P$ avoids all $G+d$ for $|d|\le10u$,
a maximizing slot of $\Phi$ has no opposite term there
except possibly one of size $O(2^{-10u})=o(\Phi)$.
This proves $\Lambda_{\rm a}\asymp a_0\Phi$ in that case.
For controlled gaps take $[2m,4m]$, since the excluded
mass is $O(u/B^3)$. In particular
[Local Gain §6](paired-intact-local-gain.md#6-a-larger-coefficient-for-controlled-gaps)
gives the uniform lower bound $a_0\exp(-\sqrt{(\ln2)b})$
up to a constant there.

Here are two useful ways of reading (2). Sorting the
amplitudes in decreasing order $A_{(r)}$, one has
$$
 K(t)\asymp \max_r
          \frac{A_{(r)}(t)}{b+\max(0,\ln(m/r))}.
$$
Indeed the first $r$ primes in that order have reciprocal
mass between $r/(mB^3)$ and $\min(10r/m,1)$. Use the last
rank at a tie. Also, writing $\mathcal Q$ for the primes
in (1),
$$
        K(t)=\max_{\varnothing\ne E\subseteq\mathcal Q}
           \frac{\min_{q\in E}A_q(t)}
                {b+\ln(1/\sum_{q\in E}q^{-1})}.
$$
Indeed at a fixed minimum one can add every prime whose
amplitude is at least that minimum. Consequently changing
all amplitudes by at most $\delta$ changes $K$ by at most
$\delta/b$.

For a maximizing $x$ in (2) put $\rho_*=R_t(x)$ and
$d_*=b+\ln(1/\rho_*)$. By (4),
$$
 \begin{gathered}
 b\le d_*\ll ub,\qquad \rho_*\ge\exp(-O(ub))=m^{-o(1)},\\
      K\gg e^{-\sqrt{2(\ln2)b}}/(bu),\qquad
   m^{-1}=o(\Lambda_{\rm a}),\qquad
   \Lambda_{\rm a}\ll m^{-.98}.
 \end{gathered}                                                 \tag{7}
$$
All bounds are uniform. They remain valid if the linear
prefactors $t+vG$ in (1) are frozen at $t_0+vG$ within
$O(T)$ of $t$, leaving the Euler factors unchanged. This
changes each amplitude by $O(T/X)$, negligible against any
fixed negative power of $m$, since
$T=X^{.8+.1/\ln2+o(1)}$.

## 3. A signed reference tail on a prescribed fraction of rows

Write
$$
 \begin{aligned}
 T_i(t)&=D_\infty(t+ih)-D_m(t+ih),&
 w_p(t)&=e\big(D_L(t)-D_\infty(t)\big),\\
 \mathcal A_p f(t)&=\mathbb E_r f(t+2rh),&
 W_p(t)&=\mathcal A_p w_p(t).
 \end{aligned}
$$
The $T_i$ are real. The true omitted mean is
$\Re(e(T_i)W_p)$. We use the estimates of
[Signed Mean §2](paired-intact-signed-mean.md#2-the-remote-mean-and-its-periodic-approximation),
$$
 T_i=O(1/B),\qquad W_p=\rho+o(1),\qquad
 \rho=\exp(-1/(8\ln2)).
$$
Except for $o(1)$ of the legal primes we may further require
$|\Im W_p|\le1/m$ everywhere. Indeed the upper limit of the
excluded proportion is bounded by every fixed positive constant
by the [imaginary part estimate](paired-intact-simultaneous.md#1-a-nearly-real-remote-omission-on-most-steps).

For each $p$ exclude from the choices of $q$ in (1) those
dividing some
$$
             e' p h_0+vG+d,\qquad
   1\le |e'|\le2,\qquad |v|\le1,\qquad |d|\le J .
$$
We can discard a further $o(1)$ of the legal $p$ so that each
remaining $p$ costs at most $m^{.1}$ exclusions. For a given
$q$ and relation the congruence for $p$ specifies one class,
of frequency $O(B/q)$ by counting integers and using
$\gg M/B$ legal primes. The expected number of exclusions
is $O(BJ\sum_{P<q\le mB^3}1/q)=O(Bb)$. Use Markov's
inequality. The reciprocal mass lost for each retained $p$
is $O(m^{-.9})$.

Fix a center $t_0$ and consider starts within $40T$ of it in
the scan. Let $\zeta(t)\in\{-1,1\}$ be any function of
$t\bmod 2h_0$. For each retained $p$ there is an indicator
$S_p(t)$ supported on
$$
 \max_i |T_i(t)|\le m^{-1/2},\qquad
             \zeta(t)T_1(t)\ge \Lambda_{\rm a}(t)/50            \tag{8}
$$
such that on **every** interval of at least $N/m^7$ consecutive
rows inside $[N,2N)$ with $t=y-2rh$ in this range,
$$
             \mathbb E_{\text{interval}} S_p(y-2rh)
                         =(1+o(1))m^{-.2}.                    \tag{9}
$$
The error is uniform in $t_0,y,p$ and the choice of signs.
The indicator may be chosen afresh at each center.

### The congruences

Freeze only the linear prefactors of (1) at $t_0$ as in §2.
Use these frozen quantities for all choices, breaking ties by
the least index or least nonnegative residue. Along each
reverse list the $F_P$ are constant at each label. Thus the
amplitudes, the maximizing $x$ of (2), $\rho_*,d_*$ and
$\zeta$ are all fixed. Set
$$
     k=\lfloor B/(10d_*)\rfloor,\qquad
               \nu=(m^{-.2}k!)^{1/k}.
$$
By (7), $k\to\infty$ uniformly, $k\ge B/(20d_*)$ eventually,
and
$$
            e^{-4d_*}\le\nu\le B e^{-2d_*}
                         =\rho_*^2/B=o(\rho_*).
$$
The primes with $A_q\ge x$ left after the exclusions have
reciprocal mass $(1+o(1))\rho_*$. Take them in increasing
order up to mass $\nu+O(1/m)$, possible since $1/q<10/m$.

For each such prime choose a maximizing class $c_q$ of (1).
Prescribe
$$
                    t+m+e_q h+c_q\equiv0\bmod q,\qquad
                    e_q\in\{1,2\}.
$$
With $e_q=1$ the signed sum in (1) is the linear contribution
to $T_1$ multiplied by $q$, up to the prefactor approximation.
With $e_q=2$ its sign is reversed, by $\Delta_h\Delta_G$.
Choose $e_q$ to give sign $\zeta$. No other endpoint among
$0,h,2h$ can have a hit through slot $J$ at this prime by the
exclusions. Any coincident hit across the gap at the chosen
endpoint is included in the signed sum.

Require at least $k$ prescribed hits. Each hit specifies one
residue of $r$ modulo $q$, since $q\ne p$ and $q>P$.
If $H$ is their total number, on each interval of (9) the
binomial moments at $\ell=k,k+1$ satisfy
$$
        \mathbb E_{\text{interval}}\binom H\ell
                   =(1+o(1))\frac{\nu^\ell}{\ell!}.
$$
Indeed repeats in the ordered power of the reciprocal sum
cost $O(k^2/(m\nu))=o(1)$ relatively, and the rounding in the
mass costs $O(k/(m\nu))$. The Chinese remainder theorem gives
an absolute counting error at most $m^7\exp(O(B^2))/N$, negligible
even at order $k+1$. Now
$$
       0\le\binom Hk-\mathbf1_{H\ge k}
                               \le(k+1)\binom H{k+1}
$$
gives probability $(1+o(1))m^{-.2}$, since $\nu=o(1)$.

### Retaining the sign

Condition on any prescribed $k$ of these hits. For $z>1$
we have the exact identity
$$
 V(z)=zF_P(z)\left(1-\prod_{q>P,\ q\mid z}(1-1/q)\right)
                                  -\mathbf1_{(z,\Pi)=1}.
$$
This follows by summing the totients of the divisors containing
the full part of $z$ supported on primes up to $P$, and removing
the endpoints. Keep slots $1\le j\le J$ after the cutoff $m$.
The later slots cost $O(2^{-J})$ by $V(z)\le z$, and the
indicator terms cost $O(2^{-m})$. With just the $k$ selected
primes in the product, replacing the Euler loss by the sum of
the reciprocals costs $O(k^2/m^2)$ after weighting. Replacing
$z/2^m$ by $(t_0+vG)/2^m$ in the linear term costs
$O(k(T+m)/(mX))$. The resulting signed contribution satisfies
$$
      \zeta(t) T_1^{\rm lin}(t)\ge\frac{kx}{m}
                           \ge \frac1{25}\Lambda_{\rm a}(t),
      \qquad |T_0^{\rm lin}(t)|\ll k/m,
$$
by $k\ge B/(20d_*)$ and stability under freezing.

All other primes above $P$ together change either tail in conditional
mean absolute value by at most
$$
        O\left(\frac1{mB}+\frac1p+
                     \frac{m^7(mB^3)^k B}{N}\right)
                                 =o(\Lambda_{\rm a}(t)).       \tag{10}
$$
Indeed the change of a product is bounded by the sum of the
added reciprocals. The step prime costs $O(1/p)$. At any
other unprescribed prime $q>P$ each label has conditional hit
probability at most $1/q+O(m^7(mB^3)^k/N)$, by counting on the
progression given by the prescription. Use
$\sum_{q>P}q^{-2}\ll1/(mB)$ and $\sum_{q\le4X}q^{-1}\ll B$
and sum the geometric weights. The coefficient on the right
of (10) is constant up to relative $o(1)$ on the interval.
Every deterministic error above is $o(\Lambda_{\rm a})$ as
well. Markov's inequality shows that (8) loses $o(1)$
conditionally. Summing over all the $k$-subsets loses
$o(m^{-.2})$ in total. Taking $S_p$ to require both the
hit count and (8) proves (9).

## 4. Proof of the signed comparison

We prove (3) simultaneously for the original trial and (5).
To include (5), replace the vertex turns for this section by
$$
       Z_\infty^\alpha(t)=2^t\alpha,\qquad
       Z_k^\alpha(t)=Z_\infty^\alpha(t)+Z_k(t)-Z_\infty(t)
                                         \qquad(k=L,m).
$$
Taking the same differences gives exactly (5) modulo one.
Every omission at every vertex, including its real tail, is
unchanged. The complete vertex $z(t)=e(Z_\infty^\alpha(t))$
still has modulus one and $z(t+1)=z(t)^2$. We suppress the
superscript for either choice of vertices.

Here is why the earlier inputs used below admit this change.
In [the many-prime argument](paired-intact-many.md#1-the-vertices-on-the-common-progression)
the finite vertex is $z(t)w(t)$ with
$w(t)=e(Z_L(t)-Z_\infty(t))$ unchanged. The remote mean is
the same average of products of adjacent finite vertices.
The reference approximation (2) there uses only $T_i=o(1)$.
Its §§1–3 use the joint laws of $w$ and estimates against
arbitrary bounded vertex data. The additional input on $z$
in §§4–8 is the squaring identity for its conditional support,
which follows from the same exact doubling. The
[periodic model](paired-intact-model.md) then uses the
localized estimates there, commuting differences of $z$,
doubling and the unchanged omitted means. Finally the
[short interval estimates](paired-intact-signed-mean.md#5-controlling-short-intervals)
use the true $w$ against arbitrary unit values and the
two incident chords described below. Thus none of these
inputs changes under the substitution.

Suppose (3) fails along a sequence with proposed $c=c_X\to0$
and $C\to\infty$. Then $|I|/T\to\infty$. Among the failing
primes retain only those of §3, further restricting to
$$
        P_0\le p\le1.01P_0,\qquad
        p\le\alpha M,\qquad \alpha=\min(2,2-\eta+\epsilon/10).
$$
We can keep $\gg_{\eta,\epsilon} M/\ln M$ primes. Indeed the
proportion above the last cutoff is at most
$\max(0,\eta-\epsilon/10)+o(1)$ by the prime number theorem,
since legality removes only $O(m^2)$ primes. Then use a bounded
number of bands. All prime averages in this section refer to
the retained family. Write $\sigma=\epsilon/100$ and allow
constants in this section to depend on $\eta,\epsilon$.

### The remote mean and the two tests

At every start and for each retained prime at least one
reference witnesses strict failure of (3). Its finite cosine
mean is at least $\rho-o(1)$ since the omitted mean tends
uniformly to $\rho$ and the proposed lower bound is $o(1)$.
We recall the precise inputs from
[the periodic model](paired-intact-model.md) and
[Signed Mean §2](paired-intact-signed-mean.md#2-the-remote-mean-and-its-periodic-approximation).
With $Q=2^{h_0}$, there is a common integer $K_0$ giving
$$
 \begin{aligned}
 Z^*(t)&=e\left(\frac{2^tK_0}{(Q-1)(Q^2-1)}\right),&
 \Xi(t)&=e\left(\frac{2^tK_0}{Q+1}\right),\\
 F_p(t)&=Z^*(t+h)\overline{Z^*(t)},&
 x_p(t)&=e(D_\infty(t))\overline{F_p(t)} .
 \end{aligned}
$$
On each fixed strict concentric fraction of $I$ the finite
complex remote mean $\mathcal A_p e(D_L)$ equals
$\rho F_p+o(1)$. Wherever $|1-\Xi|$ stays bounded below,
$x_p(t)=1+o(1)$ uniformly. Exactly,
$$
 \begin{gathered}
    \Xi(t+h_0)=\overline{\Xi(t)},\qquad F_p(t+2h_0)=F_p(t),
       \qquad F_p(t+h)=\Xi(t)F_p(t),\\
    x_p(t+1)=x_p(t)^2,\qquad
    e(Y_{r,i}(t))=x_p(t+2rh)Q_i(t),\qquad
    Q_i(t)=\overline{\Xi(t)}^{\,i}\overline{x_p(t+ih)} .
 \end{gathered}
$$
In the original trial doubling follows from the integrality
of the departing slot. Write $l_p=|1-x_p|$, $L_i=|1-Q_i|$. At any witnessing
reference $Q_i=1+o(1)$ by the remote estimate and $T_i=o(1)$.
Hence $\min(l_p(t),l_p(t+h))=o(1)$, using also the estimate
where $|1-\Xi|$ stays bounded below.

For intervals $\mathcal J$ put
$$
 \delta(\mathcal J)=\sup_{y\in\mathcal J}
        \frac1D\sum_{|j|\le\sigma D/2}\mathbb E_p l_p(y+jh_0).
$$
On the middle fraction $1-\sigma$ of $I$, rounded inwards
and denoted by $\mathcal J_0$, we have $\delta(\mathcal J_0)=o(1)$
by [(8) of the periodic model](paired-intact-model.md#2-most-classes-modulo-each-step)
and Cauchy's inequality. We use the model on a slightly larger
fixed interior so that all shifts of size $O(T)$ fit.

Define
$$
 \begin{aligned}
 R_p&=\Re(w_p(1-x_p)),&
 \Gamma_p&=\mathcal A_p(w_p(x_p-1)),&
 V_i&=e(T_i)W_p .
 \end{aligned}
$$
Then $-\Re\Gamma_p=\mathcal A_p R_p$, $|\Gamma_p|\le\mathcal A_p l_p$
and
$$
          -g_{i,p}=\Re\big(e(T_i)Q_i\Gamma_p+V_i(Q_i-1)\big).
$$
By $\|z\|\asymp |1-e(z)|$, the triangle inequality and
$l_p^2\le2l_p$, the right side of (3) at the witnessing
reference is at most
$$
      O(c_X)\big(\mathcal A_p l_p+\gamma l_p(t)
                          +L_i^2+\Lambda_{\rm a} L_i\big).
$$
As $e(T_i)Q_i=1+o(1)$ there, the strict failure gives
$$
 \mathcal A_p R_p
    \le o(1)\big(\mathcal A_p l_p+\gamma l_p(t)
                  +L_i^2+\Lambda_{\rm a}L_i\big)
                                +\Re(V_i(Q_i-1)).             \tag{11}
$$

We need two indicators on source starts. For each, its mean on
the reverse intervals in (9) will be $(1+o(1))\kappa$, and on
its support we will have
$$
 \mathcal A_p R_p(t)
     \le o(1)\mathcal A_p l_p(t)
                  +O\big(l_p(t)+l_p(t+h)+e_0\big).             \tag{12}
$$

* For the first indicator require $\max_i|T_i|\le m^{-.98}$,
  with $\kappa=1$ and $e_0=m^{-1.96}$. The count follows by
  Markov's inequality from (10) with no prescriptions, adding
  the same geometric and indicator errors. Here
  $\Re V_i>.8$, $|\Im V_i|\ll m^{-.98}$, so
  $\Re(V_i(Q_i-1))\le-.4L_i^2+O(m^{-.98})L_i$. Use (7) and
  complete the square in (11). This proves (12) and also
  the stronger version with additive error $O(\gamma+e_0)$
  in place of the entire last term.
* For the second use (8)–(9) with
  $\zeta=-\operatorname{sgn}\Im\Xi$, choosing $+1$ at zero.
  This sign has period $2h_0$. Take $\kappa=m^{-.2}$, $e_0=0$.
  We have $|\Im V_i|\ll m^{-1/2}$ and
  $-\Im V_1\Im\Xi\ge c_1\Lambda_{\rm a}|\Im\Xi|$ for some
  absolute $c_1>0$, by (8), $W_p=\rho+o(1)$ and
  $|\Im W_p|\le1/m=o(\Lambda_{\rm a})$. Hence, with some
  absolute $c_2>0$,
  $$
     \Re(V_i(Q_i-1))
       \le -.3 L_i^2-c_2\Lambda_{\rm a} L_i
                         +O(m^{-1/2})l_p(t+ih).
  $$
  Indeed the left side is $-(\Re V_i)L_i^2/2-\Im V_i\Im Q_i$.
  Use $|\Im Q_i+i\Im\Xi|\le l_p(t+ih)$ with $i$ the reference
  index, and $L_i\le|\Im Q_i|+L_i^2/2$. For $i=0$ the linear
  term fits into the error since $L_0=l_p(t)$. This proves
  (12) by absorbing the terms involving $L_i$ in (11).

### The local estimate and its iteration

We now use the improvement step of
[Local Gain §3](paired-intact-local-gain.md#3-a-local-improvement-step).
For $\mathcal J\subset\mathcal J_0$ of length at least $40T$,
remove $\lceil(2\alpha+5\sigma)T\rceil$ starts from the left
and $\lceil5\sigma T\rceil$ from the right to get $\mathcal J'$.
For either test the step gives constants $c_0,C_0>0$ such that
for integers $1\le A\le3m$,
$$
  A^2\delta(\mathcal J)\le c_0\kappa
       \quad\Longrightarrow\quad
  \delta(\mathcal J')\le C_0(e_0+\kappa^{-1}2^{-A}).            \tag{13}
$$
We explain the applicability to a test depending on the center.
The proof estimates the density separately at each
$t_0\in\mathcal J'$. Its receiving indices are in an interval
of length $(25+2\sigma)D$ containing zero, with ordinary
offsets $0\le s\le m^2$. Even before its source restriction
the reverse shifts are at most $8T$. Thus (9) covers all
rows used at this center, including those used in the count
before the restriction. The proof only needs (12) and this
reverse count from the two tests.

In more detail, the source restriction to
$l_p(t+v),l_p(t+h+v)\le .4$ for $0\le v\le A$ costs
$O(A\delta(\mathcal J))$ of all reverse rows in the source
range by (6) of Local Gain. It makes both initial chords
$O(2^{-A})$ by doubling. The ratio of the largest to the
average source weight before the restriction is $O(A)$.
Thus the relative loss is $O(A^2\delta(\mathcal J)/\kappa)$.
The reverse count on subintervals of length at least $N/m^7$
gives the common receiving weight to the accuracy in (7)
of that proof. Its weighted chord and omission estimates (8)
are independent of the test. The strict inequality
$.97\cdot.49>1.01\cdot.32$ then gives (13), with $e_0=0$
whenever $\kappa<1$. With the stronger first-test version
of (12), omit the chord restriction once and take $A=3m$.
No density hypothesis is then needed, and the same estimate
gives $\delta(\mathcal J')\ll\gamma+m^{-1.96}$ as in
[Local Gain §5](paired-intact-local-gain.md#5-shorter-intervals-at-a-reduced-first-coefficient).

Apply this last step first to $\mathcal J_0$. The density
still tends to zero by inclusion. Write $u_1=\delta^{-1/4}$
for the current density, with infinity allowed at zero. Then
$$
      \log_2^* u_1\ge
           \min(\log_2^*m,\log_2^*(1/\gamma))-O(1),
$$
since a fixed positive power times any fixed positive constant
eventually exceeds a logarithm. Use the first test in (13)
with $A=\lfloor\min(3m,\sqrt{c_0/\delta})\rfloor$, taking
$3m$ at zero. The next density is at most
$C'(m^{-1.96}+\exp(-c'/\sqrt\delta))$ for fixed $c',C'>0$.
Thus the next value of $u_1$ is at least
$\min(m^{.47},\exp(u_1))$ once $u_1$ is large. In at most
$n_\gamma+O(1)$ further steps $\delta\le m^{-1.88}$.

Use the second test with $A=\lfloor m^{.6}\rfloor$, possible
since $m^{1.2-1.88}=o(\kappa)$. The density becomes exponentially
small in $m^{.6}$. The second test once more at $A=3m$ gives
$$
                D\delta\ll Dm^{.2}2^{-3m}=o(1).
$$
The cost per step is at most $(2\alpha+10\sigma)T+2$ and
$2\alpha+10\sigma\le4-2\eta+.3\epsilon$. Since
$(1-\sigma)(4-2\eta+\epsilon)>4-2\eta+.3\epsilon$ and
$C\to\infty$, the final length divided by $T$ tends to infinity.

### Finishing at one start

By the [active block estimate (13) of Signed Mean](paired-intact-signed-mean.md#5-controlling-short-intervals),
a single chord bounded away from zero at a remaining center
would force $\gg M$ in a sum of $\mathbb E_p l_p$ within
$O(M)$ indices, impossible by $D\delta=o(1)$. Thus $x_p=1+o(1)$
uniformly on the final interval. Its centered argument in
turns doubles there without wrapping.

For clarity, take the middle quarter of this interval and
let $R'=2N-1$. With $v(t)$ the centered argument, put
$a_{r,i}(t)=(2^{2rh}-2^{ih})v(t)$. Then
$e(Y_{r,i})=\overline{\Xi(t)}^{\,i}e(a_{r,i})$.
The real $a_{r,i}$ are exponentially small in the final
length, since the remote shifts are $O(T)$ and many ordinary
advances remain. They have one sign $\sigma'$ throughout,
chosen $+1$ if zero, and
$$
     |a_{r,i}|\le 2^{1-2(R'-r)h}|a_{R',i}|,\qquad
     |a_{r,0}|/2\le|a_{r,1}|\le|a_{r,0}|.
$$
On any progression of $N$ starts with stride $2h$ there,
a positive fraction have
$\sigma'\sin(2\pi U_{R',i})>.1$ for both references by
[the omission law](paired-poisson.md) on the translated
last-row inputs and $T_i=o(1)$. The Taylor expansion there
gives
$$
 N g_{0,p}=2\pi a_{R',0}\sin(2\pi U_{R',0})
             +O(2^{-2h}|a_{R',0}|+|a_{R',0}|^2).
$$
Thus $g_{0,p}\gg H_0$. If $\Xi$ is trivial, the same
calculation gives $g_{1,p}\gg H_0$ with $H_1\le H_0$.
Otherwise some residue modulo $2h_0$ has argument of norm
at least $1/3$, since smaller norms would force exact real
doubling throughout a period. Use a progression above that
residue. Then $g_{1,p}=\rho(1-\Re\Xi)+o(1)>1.25$ there.
These progressions fit since $2Nh\le4T$. In either case
$J_i\le H_i/2$ and (7) give a start satisfying (3) for
$c_X\to0$, a contradiction.

## 5. Upper tails on every sampling progression

The coefficient in (2) also controls the size of a reference
tail outside a set of very small density along every remote
list. Here the sampling step and the tested step may be
different. Use any legal primes $p,p'$ and denote the tail
at step $p'h_0$ by $T_1^{p'}$. For each fixed $A>0$ there
is $C_A$ for which, uniformly in the integer $y$,
$$
 \Pr_r\left(t=y+2rph_0\text{ is in the scan and }
      |T_1^{p'}(t)|>C_A\Lambda_{\rm a}(t)\right)\ll_A m^{-A}.
                                                                    \tag{14}
$$
No exclusions from §3 are needed.

If the list meets the scan, freeze the linear prefactors in
(1) at one such start. All starts on the list are within
$4T$ of that start, and $F_P$ at each label is constant.
Use the frozen $A_q,K$ until the last comparison. For
$P<q\le m^2$ let $I_q$ indicate divisibility of at least one
of the $4J$ inputs
$$
            t+m+j+vG+e'p'h_0,\qquad
            1\le j\le J,\quad v=0,1,\quad e'=1,2 .
$$
This specifies at most $4J$ residue classes of $r\bmod q$
since $p>m^2$. Except with probability smaller than every
fixed inverse power of $m$, there are at most
$k_0=\lceil B^2\rceil$ hit primes in each of the bands
$(P,mB^3]$ and $(mB^3,m^2]$. In fact in either band the
binomial moment at order $k_0$ is at most
$$
   \frac{(4J\sum_q 1/q)^{k_0}}{k_0!}
                    +\frac{(4Jm^2)^{k_0}}{N},
$$
with the prime sum over the band. The sum is $O(1)$ by
Mertens' theorem, and the rounding cost is $\exp(O(B^3))/N$.

On the remaining rows in the scan,
$$
         |T_1^{p'}(t)|\le
              \frac2m\sum_{P<q\le mB^3} A_q I_q+O(1/m).       \tag{15}
$$
Indeed at each endpoint of a first-band hit the whole
linear contribution is bounded by $A_q/m$, including
collisions across the gap. Two endpoints give the factor
two. The multiplication and freezing errors are
$O(B^4/m^2+B^2(T+m)/(mX))$. The second band costs
$O(B^2/(mB^3))$, and primes above $m^2$ cost $O(1/m)$ by
counting $O(m)$ factors at each input and summing the
geometric weights. Use the same indicator and slot truncation
bounds as in §3.

By the definition of $K$, for $z>0$,
$$
       \sum_{A_q/K\ge z}\frac1q
                              \le \min(O(b/B),B e^{-z}).
$$
It follows that
$$
          \sum_{P<q\le mB^3}\frac{4J}{q}
                              e^{A_q/(4K)}\ll b\sqrt B=o(B).
$$
For $A_q/K<2b$ use $e^{b/2}=\sqrt B$ and the full mass.
On the successive unit intervals with lower endpoints $2b+j$
use mass at most $B e^{-2b-j}$.

On outcomes with at most $k_0$ first-band hits the exponential
of $\sum A_qI_q/(4K)$ is exactly the expansion of
$\prod_q(1+I_q(e^{A_q/(4K)}-1))$ through degree $k_0$.
All coefficients are nonnegative, so the unrestricted mean
of that truncated expansion bounds the restricted integral.
The product of independent means is at most $\exp(o(B))$
by the preceding sum. Counting congruences termwise gives
total additional error $\exp(O(B^3))/N$, since
$\max_q A_q/K\ll bu$ by (4) and there are at most $4J$
choices per prime. Markov's inequality therefore gives
$\sum A_qI_q\le 4(A+3)BK$ except with probability
$O_A(m^{-A})$. As $BK\to\infty$, (15) and stability under
freezing prove (14), for example with $C_A=20(A+3)$.

Mark a physical start in the scan if the inequality inside
(14) holds for **some** legal test prime $p'$, using $A=3000$.
By a union bound over $p'$ and the indicated translations,
for every legal sampling prime $p$ and every $t$ we have
$$
 \Pr_r\big(t+2rh+a'h_0+b'\text{ marked for some }
          |a'|,|b'|\le m^{108}\big)\ll m^{-600}.               \tag{16}
$$

## 6. A single scalar with sparse corrections

We now work in (5). The construction modifies the
[periodic example of Signed Mean §9](paired-intact-signed-mean.md#9-a-limitation-even-with-a-common-scalar-across-all-steps)
at marked starts. The corrections will give a lower bound
on the first local increment when a large $T_1$ would
otherwise interfere. Their effect on remote increments will
be small by (16).

Choose an integer $R\mid h_0$ and an integer $a$ so that
$$
    H=h_0/R\text{ is odd and divisible by }5,\qquad
    m^3\le2^R\le m^6,\qquad .49R\le a\le.51R .
$$
For now take $R=4q$ with prime
$q\in[.75\log_2m,1.5\log_2m]$ and $a=R/2$. In §8 we will
use other choices of $R$ and $a$. Choose $K'\mid H$ divisible
by five with $m^{100}\le K'\le m^{101}$. For example take
five times a product of $101$ distinct primes in $[P/2,P]$.
Put
$$
  Q=2^{h_0},\qquad K_0=\frac{Q+1}{2^R+1},\qquad
  \alpha_0=\frac{K_0}{(Q-1)(Q^2-1)}.
$$
Since $H$ is odd, $K_0$ is integral. The contribution of
$\alpha_0$ to $Y_{r,i}$ in (5) is exactly $-i\xi(t)$ modulo
one, with $\xi(t)$ the centered representative of
$2^t/(2^R+1)$. Indeed modulo $Q^2-1$ we have $Q^{2rp}=1$,
$Q^p=Q$, and $(Q^p-1)/(Q-1)\equiv1\bmod(Q+1)$ for odd $p$.

Use the even $P$-smooth integer
$$
             A_*=\ell\lfloor M/\ell\rfloor,\qquad
                     \ell=2^{\lfloor .99\log_2 M\rfloor}.
$$
The second factor is $O(m^{.03})$, and $A_*\sim M$.
Retain only legal $p$ with $A_*+1<p<2A_*$ and
$|\Im W_p|\le1/m$ everywhere. This costs $o(1)$ of the
primes, using §3 and $\ell=o(M/\ln M)$.

### The pairs of indices

For $t=jh_0+\tau$ with $0\le\tau<h_0$, set
$$
 \begin{aligned}
  d_0&=(a-\tau)\bmod R,\quad 0\le d_0<R,&
  s(t)&=(\tau+d_0-a)/R\bmod H,\\
  q_d&=\lfloor(\tau+d)/h_0\rfloor,& w_*&=2^{-d_0-1}.
 \end{aligned}
$$
We specify a set $\mathcal C$ of pairs $(n,s)$ with
$n\ge1$ and $s\bmod H$. Start with all pairs
$s+n\equiv0\bmod K'$. At each marked $t$ take $n$ least
with $nA_*>j+2$ and add $(n,s(t)+v)$, where $1\le v\le5$
is chosen so $n+s(t)+v\equiv0\bmod5$. For each added pair
$(n,s)$ outside the initial set, also add
$$
                       (n-i,s+5+i),\qquad i=1,2 ,
$$
recursively. Use set union. At each generation the sum of
indices increases by five modulo $K'$. Every chain stops
at the initial set within $K'/5$ generations. Each starting
$n$ here is $\gg X/(Mh_0)\gg K'$, so all first coordinates
remain positive. Every pair satisfies $n+s\equiv0\bmod5$.
For any pair with $n>2$, both predecessors $n-i$ occur
with a delay of at most seven in the second coordinate.
For an initial pair simply use $(n-i,s+i)$.

Define the integer counts and the scalar by
$$
 \begin{aligned}
 c(j,\tau)&=\#\{n\ge1:nA_*\le j,\quad \tau\equiv a\bmod R,
                         \quad(n,(\tau-a)/R)\in\mathcal C\},\\
 \alpha_1&=\sum_{j\ge0}\sum_{0\le\tau<h_0}
                       2^{-jh_0-\tau-1}c(j,\tau),&
 \alpha&=\alpha_0+\alpha_1 .
 \end{aligned}
$$
The series converges absolutely since $c(j,\tau)\le j/A_*$.
Choose $S_*$ with $-(2^G-1)S_*=\alpha$ modulo one.
A nonnegative representative of $2^t(2^h-1)\alpha_1$
modulo one is
$$
 X_p(t)=\sum_{v\ge0}w_*2^{-vR}
     \sum_{j+q_d<nA_*\le j+q_d+p}
                 \mathbf1_{(n,s(t)+v)\in\mathcal C},
                   \qquad d=d_0+vR .                          \tag{17}
$$
Indeed the prefixes before $t$ and $t+h$ give integers.
Subtracting the counts in the two tails leaves the stated
interval. Reducing $\tau+d$ modulo $h_0$ changes the second
coordinate by a multiple of $H$.

Each inner count is zero or one since the candidate $n$
are fixed modulo five and $5A_*>2p$. Denote the count at
$v=0$ by $B_p(t)$. Thus
$$
 \begin{aligned}
 X_p(t)&=w_* B_p(t)+O(w_*2^{-R}),\\
 Y_{r,i}(t)&\equiv X_p(t+2rh)-X_p(t+ih)-i\xi(t)\pmod1 .
 \end{aligned}                                                 \tag{18}
$$
There are three useful local consequences.

1. $B_p(t)$ and $B_p(t+h)$ cannot both be one. Their
   disjoint adjacent intervals together have length $2p<5A_*$.
2. If $B_p(t+h)=1$, then $X_p(t)\ge w_*2^{-7R}$. Indeed
   for its $n$ put $z=nA_*-j-q_{d_0}\in(p,2p]$. Take
   $i=1$ if $z\le p+A_*$, otherwise $i=2$. Then
   $p-A_*<z-iA_*\le p$. Use the predecessor $n-i$ at its
   delay of at most seven. The increase of $q_d$ is at most
   one, and $p-A_*>1$.
3. At a marked $t$, $X_p(t)\ge w_*2^{-5R}$ for all retained
   $p$. Its added pair has $j+2<nA_*\le j+2+A_*\le j+p$,
   and $q_d\le1$ at that delay.

## 7. Verifying the example on the full scan

Let $X_p^0$ denote (17) for just the initial set. For every
$t$ in the scan and every retained $p$,
$$
      \mathbb E_r|X_p(t+2rh)-X_p^0(t+2rh)|
                                       \ll w_*m^{-500}.        \tag{19}
$$
Indeed a changed count at $v\le200$ must come from some marked
$t'$ whose initial addition has first index within $2K'$ of
the changed index and whose $s(t')$ differs from $s(t)$
modulo $H$ by at most $7K'+205$. By (17) and the rule
for the initial addition, the spatial coordinates of $t'$
and $t+2rh$ differ by $O(K'A_*)$. Their ordinary coordinates
differ by $O(K'R)$ modulo $h_0$, since $d_0<R$ at either
start. Allowing a wrap, their difference therefore has the
form $a'h_0+b'$ with $|a'|,|b'|\le m^{108}$. Apply (16).
The remaining tail at $v>200$ costs $O(w_*m^{-603})$.

For the initial set, the remote lift depends only on
$r\bmod K'A_*$. In fact shifting the spatial coordinate by
$K'A_*$ shifts the candidate $n$ by $K'$ and preserves the
congruence. For each $v$ the admissible spatial coordinates
$j+2rp+q_d$ form one interval of length $p$ modulo $K'A_*$.
Since the stride $2p$ has gcd two with this modulus, there
are $p/2+O(1)$ hits in each full orbit of length $K'A_*/2$.
The latter is $O(m^{104})=o(N)$, so each count equals one
on a proportion $\asymp1/K'$ of all rows. Consequently
$$
 \begin{gathered}
     \mathbb E_r X_p(t+2rh)\ll w_*/K',\qquad
     \mathbb E_r X_p(t+2rh)^2\ll w_*^2/K',\\
                          H_i(t)\gg w_*/K'\qquad(i=0,1).
 \end{gathered}                                                 \tag{20}
$$
The first two bounds use (19) and $X_p\ll w_*$. For the
third, initially the groups with first count one and zero
have circular separation at least $w_*/2$, by (18) and
$w_*\le1/2$. Relative to any fixed local value the mean
distance is thus $\gg w_*/K'$ by the triangle inequality
between the two groups. Changing only the remote lift costs
$O(w_*m^{-500})$ by (19).

### Conditional omission means

On each class $r\bmod K'A_*$ we have
$$
       \mathbb E\big(e(U_{r,i})\mid r\bmod K'A_*\big)
                             =e(T_i)W_p(t)+O(m^{-6}).
$$
This is the smooth progression calculation of
[Signed Mean §9](paired-intact-signed-mean.md#sampling-on-smooth-residue-classes).
Here are details for the larger polynomial modulus. Use
$k_1=\lceil20B\rceil$ omitted slots after $L$, keeping primes
up to $m^{10}$ in the exact product for $V$. The geometric
error is $O(m^{1+o(1)}2^{-k_1})$ since $X2^{-L}=m^{1+o(1)}$.
Each sample has length at least $N/(2K'A_*)$. The mean error
from larger primes is
$$
       O\big(m^{1+o(1)}(m^{-10}+BK'A_*/N)\big)
$$
by counting each extra congruence as in (10). In the full
and restricted samples freeze the linear factors at the same
values, costing $O(m^{1+o(1)}Nh/X)$.

The $F_P$ and divisibility by $p$ are fixed and identical.
For every other retained prime above $P$ the stride is
invertible, because $K'A_*$ is $P$-smooth. Model the record
of hit labels at each such prime by a uniform residue, using
independent residues at distinct primes. Both samples have
the same model, including coincidences of labels. The mean
of any test of absolute value at most one differs from the
model by $o(m^{-10})$ by
[the full record estimate](paired-intact-joint.md#2-the-omitted-remote-mean-on-each-class-modulo-h).
Indeed the sum of nonempty probabilities is $O(B)$ with
$O(B)$ possible nonempty records per prime. Expanding by
inclusion and exclusion through order $\lceil B^2\rceil$
costs $\exp(O(B^3))K'A_*/N$ in rounding. At order
$k_0=\lceil B^2\rceil$ the remainder is bounded in mean
by $(1+3^{k_0})(O(B))^{k_0}/k_0!$ plus the same type of
rounding error. These bounds give the claimed conditional
estimate.

Keeping both local lifts unchanged, replace only the remote
one by $X_p^0$. Then $Y_{r,i}$ is constant on each class.
For a conditional complex mean $Z$ use
$$
       |\Re(Z(1-e(Y)))|
          \le 2\pi^2\|Y\|^2+2\pi|\Im Z|\|Y\|,\qquad |Z|\le1 .
$$
Here $|\Im Z|\ll |T_i|+1/m$. Undoing the replacement changes
the gain and each moment by $O(w_*m^{-500})$ by Lipschitz
continuity. This is $o(H_i/m)$ by (20), proving
$$
              |g_{i,p}|\ll J_i+(|T_i|+1/m)H_i .               \tag{21}
$$

### The alternatives at each start

For $d_0\ge R/10$, (18) gives $J_0/H_0\ll w_*\ll m^{-.3}$,
so (21) gives $|g_{0,p}|\ll H_0/B$. Otherwise
$\tau\bmod R=a-d_0\in(.39R,.51R]$, whence
$$
             2^{-.61R-1}\le|\xi(t)|\le 2^{-.49R}
$$
by $2^R\equiv-1\bmod (2^R+1)$.

Suppose $B_p(t+h)=1$, or $t$ is marked and $B_p(t)=0$.
In either case $B_p(t)=0$ and the local consequences of
(18) give, with $x=X_p(t)$,
$$
         w_*m^{-42}\le x\ll w_*m^{-3},\qquad
         H_0\gg x,\qquad J_0\ll x^2+w_*^2/K'.
$$
Indeed the remote first moment in (20) is $o(x)$.
Thus $J_0/H_0\ll m^{-3}$ and again $|g_{0,p}|\ll H_0/B$.

In the remaining cases $B_p(t+h)=0$, so
$X_p(t+h)\ll w_*2^{-R}=o(|\xi|)$. Equations (18) and (20)
give
$$
    H_1\asymp|\xi|,\qquad J_1\ll|\xi|^2+w_*^2/K',\qquad
                         J_1/H_1\ll m^{-1.47}.
$$
At an unmarked start (21), (7) and the marking threshold
give $|g_{1,p}|\ll\Lambda_{\rm a}(t)H_1$. At a marked start
we must have $B_p(t)=1$, so $H_0\gg w_*$ by (20). Hence
$$
        |g_{1,p}|\le2\pi H_1\ll 2^{-.39R}H_0\ll H_0/B .
$$
This proves (6), simultaneously on the full scan for the
same $1-o(1)$ proportion of legal primes. In particular
(20) gives the uniform lower bound $H_i\gg m^{-107}$.

## 8. Length and coefficients independent of the start

### The length tradeoff

Suppose $n_\gamma\to\infty$. Then $\gamma B^{1/4}\to\infty$.
Otherwise on a subsequence
$\log_2^*(1/\gamma)\ge\log_2^*(B^{1/4}/C')=\log_2^*m-O(1)$
for some fixed $C'$, a contradiction. This proves the
assertion about $\gamma B$ in §1. In particular (6) rules
out any uniformly diverging multiple of $\Lambda_{\rm a}$
in this regime.

For the length, at every fixed proposed $c>0$ one can
arrange in the common-scalar model an interval of length
$$
                (4-2\eta)n_\gamma T+O_{\eta,c}(T)
$$
such that at more than an $\eta$ proportion of legal primes
every start satisfies
$$
                  H_0>0,\qquad \min_i|g_{i,p}|<c\gamma H_0 .
                                                                    \tag{22}
$$
We give the parameter choices in
[the length construction](paired-intact-length-model.md#6-a-fixed-proposed-gain-coefficient)
to verify uniformity for varying $\gamma$.

Use fresh notation $n_*=\log_2^*m$, $h_*=\log_2^*(1/\gamma)$,
$a_0'=1$, $a_{j+1}'=2^{a_j'}$. Choose an odd prime $R$ between
$C_c(1+\log_2(1/\gamma))$ and twice this number with $C_c$ a
large fixed integer, and a prime $K_0$ between $3R$ and $6R$.
Put $J_*=h_*+C'_c$, $L_*=n_*-2-J_*=n_\gamma-O_c(1)$.
Take $C'_c$ so large that $a_{J_*}'\ge120R^2$ for every
$h_*$. This is possible since $1/\gamma\le a_{h_*}'$.
In the notation of [Length Model §2](paired-intact-length-model.md#2-periods-for-successive-intervals-of-indices),
use $P_\ell=5RK_\ell$ with primes
$2^{2P_\ell}<K_{\ell+1}<2^{2P_\ell+1}$. Then
$P_0\le30R^2$ and induction gives
$$
                P_\ell\le a_{J_*+\ell}'/4,\qquad
                       P_{L_*}\le\log_2 m .
$$
Indeed $5R\,2^{1+a_j'/2}\le a_{j+1}'/4$ for $j\ge J_*$
by the starting bound. Hence all periods divide $h_0$.

Take $p_\bullet$ the smallest of the
$\lfloor\eta|\mathcal P|\rfloor+1$ largest legal primes, with
$\mathcal P$ here the full legal set. The interval in that
construction has length $(L_*d-3)Mh_0$ with
$d=\lfloor 2Np_\bullet/M\rfloor-4$. Since
$p_\bullet/M=2-\eta+O(1/\ln M)$ and $n_*=o(\ln M)$ this
gives the length above. Its estimates in §§3–6 give
$H_0\gg1/m$ and
$$
  \frac{\min_i |g_{i,p}|}{H_0}
         \ll 2^{-R/2}+2^{-P_0}+m/N+|\Im\mathbb E_r e(U_{r,0})|
$$
for every legal $p\ge p_\bullet$. The constant is independent
of $R$. By [the quantitative omission law](paired-poisson.md#1-statements)
and $T_0=O(1/B)$, the last term is
$O((\ln B)/\sqrt B)=o(\gamma)$. Taking $C_c$ sufficiently
large proves (22). This gives the leading length obstruction
when $n_\gamma\to\infty$. We make no
claim of an optimal length when $n_\gamma$ stays bounded.

### A further upper restriction for a uniform coefficient

For $\gamma=1$ there is a smaller obstruction than the
uniform upper bound $O(a_0)$ in (4). For all sufficiently
large $m$ put
$$
       V_*=\ln\ln b,\qquad
       \lambda_*=a_0\exp(-\sqrt{2(\ln2)V_*}).
$$
For any $\lambda>0$ independent of the start with
$\lambda/\lambda_*\to\infty$, one scalar at each scale
and gap makes
$$
       \sup_{t\text{ in the scan}}\min_{i=0,1}
               \frac{|g_{i,p}(t)|}{H_0(t)+\lambda H_i(t)}
                      =o(1)                                   \tag{23}
$$
for $1-o(1)$ of the legal primes, with $H_0,H_1>0$.
This is an upper restriction only. The uniform positive
lower bound from (4) is smaller.

We will choose the ordinary residue $a$ in §6 so that
$\Phi(t)$ is small whenever $d_0$ is small. Set
$$
 \begin{gathered}
 c_3=\ln2,\qquad A'=\sqrt{2c_3 V_*},\qquad
 E=\min\big(\tfrac14\ln(\lambda/\lambda_*),A'/4\big),\\
    \Delta=A'-E,\qquad d=\lfloor\sqrt E\rfloor,\qquad
    Q_0=\prod_{\substack{q\le b/2\\q\ne5}}q .
 \end{gathered}
$$
Here $E,d\to\infty$. The prime number theorem gives
$Q_0=\exp((1/2+o(1))b)\le B^{.6}$. Crucially $Q_0\mid G$
by strictness, since $b/2<\sqrt{\ln\ln X}$ eventually.
Consequently a divisibility imposed at one side of the
gap also holds at the other side.

There is a residue $s_*\bmod Q_0$ such that
$$
       t\equiv s_*-j'\bmod Q_0,\quad 0\le j'\le d
                  \quad\Longrightarrow\quad \Phi(t)\le e^{-\Delta}.
                                                                    \tag{24}
$$
Indeed the available mass
$\sum_{q\mid Q_0}-\ln(1-1/q)$ is $V_*+O(1)$ by Mertens'
theorem. For each integer $k$ from $1-d$ through
$\lceil\Delta/c_3\rceil$ take disjoint sets of primes of
mass at least $(\Delta-c_3\max(1,k))_+$. Filling each request
greedily costs at most $\ln2$ in excess per request. Thus the
total needed is at most
$$
                 \Delta^2/(2c_3)+d\Delta+O(\Delta+d).
$$
This is less than the available mass by a quantity tending
to infinity since
$V_*-\Delta^2/(2c_3)=(2A'-E)E/(2c_3)$ and $d=o(E)$.
For each assigned prime require $s_*+m+k\equiv0\bmod q$.
Choose the remaining residues arbitrarily and use CRT.
At $t$ as in (24), slot $j\ge1$ uses $k=j-j'$ on **both**
sides. Since $j\ge\max(1,k)$ the assigned factors give
$2^{-j}F_P(t+vG+m+j)\le e^{-\Delta}$. Beyond the assigned
range $2^{-j}$ alone suffices. This proves (24).

Now take $R=2Q_0 q$ with prime $q$ between
$3\log_2m/(2Q_0)$ and twice that value. Thus $q\gg B^{.4}$
exceeds $b$, and $R\mid h_0$ with $h_0/R$ odd and divisible
by five. Choose $a$ nearest $R/2$ in class $s_*\bmod Q_0$.
It is within $.01R$ for large $m$. These choices meet all
conditions of §6, including the availability of $K'$.
Keep the same marks from §5.

If $d_0>d$, use (18) and (21) to get
$|g_{0,p}|/H_0\ll2^{-d}+1/B=o(1)$. If $d_0\le d$, then
$d_0<R/10$ and $t\equiv s_*-d_0\bmod Q_0$, so (24) holds.
The estimates in §7 using $H_0/B$ are unchanged. In the
remaining case we have
$$
       |g_{1,p}|\ll\Lambda_{\rm a}(t) H_1
                  \ll a_0 e^{-\Delta} H_1
                   = \lambda_* e^E H_1=o(\lambda H_1).
$$
This proves (23).

### A scalar on unbounded scales

Each of the examples above persists on a nonempty open
interval of $\alpha$ at a fixed scale after allowing a
factor two of slack in its estimates. This follows from
continuity, finiteness and the positive lower bounds for the
denominators involved. Given any open interval for $S_*$,
the map $S_*\mapsto -(2^G-1)S_*\bmod1$ covers the circle
at all sufficiently large scales. As in
[Length Model §5](paired-intact-length-model.md#5-the-signed-gains),
take nested closed nondegenerate intervals of scalars
preserving the chosen example at each successive scale,
excluding the next rational each time. This gives a single
irrational $S_*$ along a subsequence, with any prescribed
legal gap at each scale. One may alternate the examples on
different subsequences. None of these constructions identifies
the free scalar with the actual totient series.
