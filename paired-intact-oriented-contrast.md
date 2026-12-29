# A residue contrast outside the actual list

Use the first omitted input of one column to prescribe two row
residues at each prime. The mixed difference between these
residues detects the **true omission** at frequency one.
It gives an exponentially smaller response to any product
of the complete inputs in a terminal band together with
one unmodified input in the first $.11m$ slots. The choice
of the early slot, terminal coefficients and an additional
periodic multiplier may depend on the tested primes.

This gives a necessary property of the whole measured list
for agreement, and a lower bound for both intact signed gains
from its measured responses. The test keeps the original odd
pairing, every row and the two actual references. The response
of all the actual inputs together is uncontrolled.

## 1. Statements

Use the [original trial](paired-intact-routes.md#1-result-at-the-original-cutoffs)
at any legal gap $G$, step $h$ and start $t$. Put
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad T=\sqrt B,
 \quad P=m/10,\quad \Pi=\prod_{p\le P}p,\quad
 H=2h=4p_*\Pi,\quad N=\lfloor X^{.8}\rfloor,\\
 L=\left\lfloor\log_2\frac X{m\exp(T/4)}\right\rfloor,\quad
 Y=X2^{-L},\qquad e(y)=\exp(2\pi i y).
 \end{gathered}
$$
Here $p_*$ is the legal step prime of size $\asymp m^3$.
The row $r$ is uniform on $N\le r<2N$. With $x=t+Hr$
use the original labels and units
$$
 \begin{aligned}
 V(z)&=\sum_{\substack{1<d<z,\ d\mid z\\(z/d,\Pi)=1}}\varphi(d),\\
 D_j(x)&=\sum_{s=1}^j2^{-s}\Delta_h\Delta_G V(x+s),\\
 f_t(r)&=e(D_L(x)),\qquad w_t(r)=e(D_L(x)-D_\infty(x)).
 \end{aligned}
$$
These differ from the two original readings at either
reference only by constant rotations.

### The test

Write $\Sigma=\{0,h,G,G+h\}$ and put
$$
  n=\lfloor N^{.01}\rfloor,\quad Q=\frac{\ln n}{4T},\quad
  Y_0=Y B^{10},\qquad
  k=\left\lfloor\frac{\ln n}{2\ln Y_0}\right\rfloor .
$$
Use the pool of primes in $(Y_0,2Y_0]$ prime to $H$
at which each of $0,5m$ has circular distance at least
$B^4$ from every **different** member of $\Sigma$ modulo
the prime. Its size $\mathcal L\asymp Y_0/B$ follows
by prime counting. Indeed for each tested difference
there are $O(B^4)$ shifts to avoid. The shifted nonzero
integers are $O(X)$ in modulus so exclude $O(m B^4)$
primes in total. Nonvanishing follows from the gap and
step separation in [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation)
for the differences involving both, or simply $G,h>10m$
for the other positive offsets. The prime pool is common
to the whole scan.

Let $D$ be a product of $k$ distinct pool primes, with
uniform distribution on these products. In particular,
$$
        D=n^{1/2}\exp(o(Q))\le X^{.0041},\qquad
        \ln\binom{\mathcal L}k=(1/2+o(1))Q .
$$
Indeed $k\sim\ln n/(2B)$, $\ln(\mathcal L/k)=T/4+O(\ln B)$
and $k\ln B=o(Q)$. Put
$$
 \begin{aligned}
    z_*&=t+Hr+L+1,\\
    J_D(r)&=\prod_{p\mid D}p
       (\mathbf1_{p\mid z_*}-\mathbf1_{p\mid z_*+5m}),\\
    \mathcal C_D(a)&=\mathbb E_r J_D(r)a(r).
 \end{aligned}
$$
Each prime tests two distinct residues. Thus uniformly
$\mathbb E_r|J_D(r)|\le 2^k(1+D/N)$.

### Theorem

For every $D$ and every sufficiently large scale,
$$
        |\mathcal C_D(w_t)|\ge\eta,\qquad
                 \eta=\exp(-15k\ln B)=\exp(-o(Q)).               \tag{1}
$$
Put $L_0=\lfloor B^2\rfloor$. Consider the following possible factors.

* The early input $M$ is
  $e(\pm2^{-s}V(x+\sigma+s))$ with $\sigma\in\Sigma$,
  $1\le s\le .11m$. For $1\le s\le Q/10$ allow any
  $F(V(x+\sigma+s)\bmod2^s)$ with $|F|\le1$ as well.
* The terminal product is
  $$
       U=e\left(\sum_{\sigma\in\Sigma}
             \sum_{L-L_0\le j\le L}
                 c_{\sigma,j}2^{-j}V(x+\sigma+j)\right)
  $$
  with arbitrary real $|c_{\sigma,j}|\le m^{.52}2^{j-L}$.
* The factor $P_*(r)$ has modulus at most one and
  integer period $d_*\le\exp(.005Q)$.

Then uniformly in the trial, for all sufficiently large scales,
$$
      \boxed{\displaystyle
      \mathbb E_D\sup_{M,U,P_*}|\mathcal C_D(M U P_*)|
                         \le\exp(-.04Q).}                        \tag{2}
$$
The supremum allows the three factors to depend on $D$.
Any of them may be omitted. For example, the terminal product
can use all four columns with their original signs through
the last $\lfloor .75B\rfloor$ slots, as $.75\ln 2<.52$.
Both parts concern exact values of $V$ including the exclusion
of the divisor one. In (2) no bound for a product of two
different early inputs is asserted.

### What this detects in the intact list

Put
$$
       \delta(t)=(\eta-\mathbb E_D|\mathcal C_D(f_t)|)_+ .
$$
For any row, all the primes of any contributing $D$ divide
$z_*(z_*+5m)\ll X^2$. That product has $O(m/B)=O(k)$ prime
divisors in the pool. Hence
$$
      \max_r\mathbb E_D|J_D(r)|
               \le n^{1/2}\exp(-Q/2+o(Q))                       \tag{3}
$$
by counting at most $\exp(O(k))$ such subsets. At either
reference $i=0,1$ compare $f_t$ with $e(D_\infty(t+ih))w_t$.
Their mean absolute difference is at most $2\pi H_i(t)$,
where $H_i(t)=\mathbb E_r\|D_\infty(x)-D_\infty(t+ih)\|$.
By (1) and (3),
$$
        H_i(t)\ge n^{-1/2}\exp(Q/2-o(Q))\,\delta(t).
$$
Thus for the original signed gains $g_i$ and the single
bounded weight $\omega$ of [Routes §1](paired-intact-routes.md#1-result-at-the-original-cutoffs),
$$
 \frac{\sum_I\lambda\omega g_i}{\sum_I\lambda\omega}
 \ge n^{-1/2}\exp(Q/2-o(Q))
                   \frac{\sum_I\lambda\delta}{\sum_I\lambda}
 -O\left(\frac{Nh\exp(-R_0/(C_0Nh))}{\sum_I\lambda}\right).
$$
Here $\lambda$ is the taper at distance $R_0$ of that result.

Exact agreement on the rows at either reference would give
$|\mathcal C_D(f_t)|\ge\eta$ for every $D$, and (2) would
then force
$$
        \inf_{M,U,P_*}\mathbb E_r|f_t-M U P_*|
                    \ge n^{-1/2}\exp(Q/2-o(Q))
$$
by (3). This is only a necessary condition. Quantifying
the actual joint response remains open.

## 2. The response of the true omission

Use [Wiener §§2–4](paired-intact-wiener.md) with $j=L$,
$J=\infty$ and $\nu=1$. Keep the first $3m$ omitted slots.
In the independent-prime model take the mixed difference
at each $p\mid D$ between the residue hitting $z_*$ and
the residue hitting $z_*+5m$, averaging all other prime
residues and integrating the continuous row variable.
On the diagonal the two residues give precisely the factors
of $J_D$. In additive characters the test is supported
on primitive numerators of denominator $D$, with coefficients
of modulus at most $2^k$. Thus by Wiener (4) replacing
the response by that mixed difference costs at most
$2^k D N^{-1+o(1)}$, including the geometric tail.

We detail why the proof of Wiener (7) applies. Take the
label $z_*$ with its positive coefficient $A_0$ at the
left endpoint in the Euler-product exponential of Wiener §2.
The deterministic factors in the stride give
$Y/B\ll A_0\ll Y$ by Mertens. In particular
$$
        k=o(A_0),\quad A_0/Y_0=o(1),\quad
        k/m=o(1),\quad kY/Y_0^2=o(1).
$$
At these primes no other label in the first $100B$ slots
is hit by either residue, by the pool separation. Changing
the residue may affect more distant labels in either
direction. Their total absolute coefficient sum is
$\epsilon_0\ll Y2^{-100B}$. In the derivative bound for
the difference on a subset $S$ of primes, the change in
the logarithmic Euler variable at a label is $0$ or
$\pm\rho_p$, where $\rho_p=-\ln(1-1/p)$. Hence the same
bound $\prod_{p\in S}\rho_p\, T_{|S|}(\epsilon_0)$ of
Wiener §4 holds in modulus with the same Touchard polynomial.
Only the total size of the distant coefficients enters.

Consequently the mixed difference is
$H_{\{1,\ldots,k\}}(A_0)$ of Wiener (5) times the model
mean with these primes suppressed, up to $o(1)$ inside
the latter factor. Indeed the coefficient at the selected
label before forcing the hits has mean relative deviation
$O(HN/X+1/m)$, which multiplied by $k$ tends to zero.
This is exactly the logarithmic derivative and product
rule argument there, requiring no maximizing property
of the selected label. The suppressed mean differs from
the full mean by $O(kY/Y_0^2)=o(1)$, and the full mean
has modulus bounded below by a positive constant as at
the end of Wiener §4. The mixed difference therefore has
modulus at least $(c A_0)^k/D$ for an absolute $c>0$.
Since $p\le 2Y B^{10}$, this proves (1).

## 3. Reducing the terminal inputs to progressions

On the support of $J_D$, the primes dividing $D$ miss
every argument $x+\sigma+j$ in $U$. Indeed these
arguments are within $1+L_0$ of $z_*+\sigma$, and
for $\sigma=0$ their differences from $z_*$ range
from $-1-L_0$ to $-1$. Use
[Disjoint (2)](paired-disjoint.md#2-disjointness-and-exact-cancellation)
in the form
$$
          V(z)=z F_P(z)-\mathbf1_{(z,\Pi)=1}-\varphi(z),
          \qquad F_P(z)=\prod_{p\le P,\ p\mid z}(1-1/p).
$$
As in [Wiener §2](paired-intact-wiener.md#2-the-model-and-a-bound-for-all-numerators-at-one-denominator),
the coefficients of the Euler-product exponential have
total size $m^{1.52+o(1)}$ even on replacing each $|c_{\sigma,j}|$
by its individual bound. Freeze the explicit affine dependence in those
coefficients and the constant term at $r=N$. The supremum
error $m^{1.52+o(1)}HN/X$ remains power-small after multiplication
by $\mathbb E_r|J_D|$.

Apply the stopped expansion of Wiener §2 and
[Smooth Means §§2–4](paired-smooth-means.md) with
threshold $\exp(.09Q)$ and primes of $D$ suppressed.
Every term has a prime assignment to terminal labels,
hence one row class modulo a squarefree $d'$ prime to
$HD$. The catalogue of all assignments to primes prime
to $H$, using a fixed prime order, works simultaneously
for every $D$ by retaining only $(d',D)=1$. The sum of
the uniform absolute coefficient bounds in this common
catalogue is at most $\exp(.0477Q+o(Q))$. Indeed with
$\epsilon=.53$ the Touchard estimate there bounds it by
$$
  \exp(.09\epsilon Q)m^{O(1)}
  \exp\big(m^{1.52+o(1)}(\exp(v_0)-1)\big),\qquad
  v_0=\sum_{P<p\le 5X}\rho_p p^{-\epsilon}\ll_\epsilon m^{-\epsilon}.
$$
The last exponential has log $o(Q)$ since $1.52-.53<1$.
This estimate counts the first stopping prime as in Wiener §2.

Stopped terms with $d'>\exp(.09Q)$ cost at most
$2^k(1/d'+D/N)$ times their bounds by CRT, regardless of
the remaining unexpanded primes. Completed terms have
constant coefficients. Expand $P_*$ in residue indicators
and combine its period with $d'$. The total cost of
summing over all possible $d_*$ and their residue classes
is at most $\exp(.01Q)$. Thus (2) follows if for every
fixed class $r_0\bmod E$ with $E\le\exp(.095Q)$ and
$2^{v_2(E)}\le\exp(.005Q)$ we show
$$
  \mathbb E_D\sup_M
  |\mathbb E_r J_D(r)\mathbf1_{r\equiv r_0\bmod E} M(r)|
                          \le\exp(-.099Q).                       \tag{4}
$$
Indeed for each completed term the resulting class is
independent of $D$, $d'$ is odd, and after taking absolute
values we may drop the restriction $(d',D)=1$.
The total exponents on the stopped and completed parts
are at most $.0477-.09+o(1)$ and $.0477+.01-.099+o(1)$
respectively, both below $-.04$.

More generally replace $.52$ by any fixed $0<c<1$ in
the coefficient bound. Then (2) holds with $.04$ replaced
by $.04(1-c)$. Indeed take threshold $\exp(.085Q)$ and
$\epsilon=(1+c)/2$, so the exponents become at most
$-.0425(1-c)+o(1)$ and $-.004-.0425(1-c)+o(1)$.

## 4. Primitive multiplicative characters

Fix $\sigma,s$ and write $z=x+\sigma+s$. Exclude the
pool primes dividing
$$
      E(\sigma+s-L-1)(\sigma+s-L-1-5m).
$$
The last two factors are nonzero since $s\le .11m$,
$L\sim m$, and every nonzero $\sigma$ exceeds $10m$.
There are $O(m/B)$ excluded primes. If at least $k/5$
members of $D$ are excluded their total probability is
$$
         \le 2^k \left(\frac{O(m/B)}{\mathcal L-k}\right)^{k/5}
                  \le \exp(-.1Q+o(Q)).
$$
Pay the trivial bound $\mathbb E_r|J_D|\le2^{k+1}$ here.
Otherwise condition on the exact excluded subset, of product
$D_0$, and expand its tests into at most $2^k$ progressions,
each with coefficient of magnitude $D_0$. Write $d=D/D_0$.
The family of $d$ in this conditional average has size
$$
                  \mathcal N\ge\exp(.4Q+o(Q))
$$
by the prime pool estimate of §1.

On intersecting a progression with the class modulo $E$
we may assume it is nonempty and write $r=r_*+E_0 b$,
$E_0=[E,D_0]\le X^{.0041}$. Put
$$
  g=(t+Hr_*+\sigma+s,HE_0),\qquad H'=HE_0/g,\qquad
  u=z/g=u_*+H'b,\qquad M_0=N/E_0 .
$$
Here $b$ runs over $\asymp M_0$ consecutive integers,
and $(u_*,H')=1$. We use normalization $1/M_0$ to absorb
the factor $D_0\le E_0$.

Each remaining prime $p\mid d$ has $(p,HE_0)=1$ and
both tested residues give **nonzero** distinct classes of
$u\bmod p$. The contrast $J_d$ therefore vanishes unless
$(u,d)=1$. On expanding it into multiplicative characters
of $u$ modulo $d$ we use only primitive characters $\zeta$,
since the sum over each local unit group is zero. The
coefficients are bounded by $2^k d/\varphi(d)=\exp(o(Q))$.

Since $\Pi\mid HE_0$, any prime through $P$ dividing
$z$ divides $g$. Hence
$$
  V(z)= C u-\varphi(g) V_g(u)-\mathbf1_{(g,\Pi)=1},
   \qquad C=gF_P(g),\qquad V_g(u)=\varphi(gu)/\varphi(g).
$$
Here $V_g$ is integral multiplicative and $C$ integral.
We have $u\asymp X/g$ and its interval has length
$O(\tau X/g)$ with $\tau=HN/X=X^{.1/\ln 2-.2+o(1)}$.

For the next sections take a fixed harmonic
$e(lV(z)/M_2)$, where $M_2$ divides $2^s$ and $l$ is
odd after reduction, allowing $M_2=1$. We prove a bound
$\exp(-.39Q+o(Q))$ on the conditional mean over $d$ of
the absolute normalized sum against $J_d$. Our length
parameters are
$$
     G_*=\log_X g\le .149,\qquad
     \delta=.327-G_*,\qquad T_0=X^{.058}.
$$
In particular
$$
      \log_X H'+.058+.0082+.11
                      \le .3252-G_*<\delta .
$$

## 5. A bilinear estimate with dyadic residues

Suppose $A\ge X^\delta/2$ and partition integers $a\asymp A$
by $a\bmod M_2$ and an arbitrary additional label $\kappa(a)$.
Denote the parts by $S$. For any complex coefficients,
$$
 \int_{-T_0}^{T_0}
     \sum_{\omega\bmod H'}\sum_{d}\sum_{\zeta\bmod d}^{*}
       \sum_S\left|\sum_{a\in S}\alpha_a\omega(a)\zeta(a)a^{iv}
            \right|^2\,dv
     \ll \frac{m A\exp(.005Q)}{M_2}\sum_a|\alpha_a|^2 .         \tag{5}
$$
Here $\omega,\zeta$ are characters, with the star requiring
primitive characters. First restrict $a$ to any interval
of length $O(A/T_0)$ in its range and omit $a^{iv}$.
Orthogonality in $\omega$ permits treatment of one
progression modulo $H'$ at a time at a factor $\varphi(H')$.
Together with the part $S$ this gives a subset of a
progression with stride
$$
      K=[H',M_2]\ge H'M_2/(8\exp(.005Q)),
$$
since $2^{v_2(H)}=8$, $D_0$ is odd and (4) restricted
the dyadic part of $E$. This stride is prime to every $d$.
In each sum over $\zeta$ use the usual
additive expansion of primitive characters with Gauss
sum of modulus $\sqrt d$.
In detail, for squarefree $d$ this follows one prime
at a time by orthogonality and vanishing of the mean
of each local character. Extend the square sum to all
characters in the expansion and apply orthogonality
again. The result is bounded by the squared additive
sums on all primitive fractions of denominator $d$,
as $\varphi(d)/d\le1$. Multiplication by $K$ permutes
these fractions, and over all $d$ their spacing is at
least $X^{-.0082}$. By the geometric sum bound, each
row of the Gram matrix of the additive exponentials
on this progression has absolute sum at most
$$
 O\big(1+A/(KT_0)+mX^{.0082}\big).
$$
This bounds the squared operator norm by Cauchy.
Multiplying by $\varphi(H')$ costs at most $O(m A\exp(.005Q)/(T_0M_2))$
overall by the exponent margin of §4.
To obtain (5), apply Plancherel to the short sums
on $\ln a\in[y,y+1/T_0]$. The Fourier transform of the
interval kernel has modulus $\gg1/T_0$ throughout
$|v|\le T_0$ in radian units, and each diagonal weight
$|\alpha_a|^2$ occurs for length $1/T_0$ in $y$.
This proves (5).

For use with (5), smooth the endpoints of the $u$
interval in $\ln u$ at width $\tau X^{-.001}$ by
convolving with a smooth bump of integral one and that
support scale. In the original sums this changes only
$$
             O\big(2^k(X^{-.001}+d/M_0)\big)
$$
in normalized absolute mean, by counting the two-state
hits directly. The Mellin integral has density $O(\tau)$
and tail beyond $T_0$ of arbitrarily small power size
by repeated integration by parts, since
$\tau X^{-.001}T_0\gg X^{.001}$.

For a product $u=a b$ with both lengths $A_1,A_2$
dyadic and $\ge X^\delta/2$ and $A_1A_2\asymp X/g$,
consider arbitrary separated coefficients of magnitudes
at most $m^{O(1)}$, independent of $d$. Allow also a kernel on the two
part labels in (5), of counting-measure operator norm
at most $M_2\exp(.0025Q+o(Q))$. Open congruence
$u\equiv u_*\bmod H'$ by the characters $\omega$ and
the contrast by $\zeta$ as above. Then the conditional
mean over $d$ of the absolute value of the normalized
sum is bounded by
$$
 \frac{\exp(.0075Q+o(Q))\tau}{M_0\mathcal N\varphi(H')}
            A_1 A_2\le\exp(-.39Q+o(Q)).                       \tag{6}
$$
Indeed first pay the kernel norm and pair the two sums by Cauchy and use (5) on each.
Here $\tau X/(gM_0)=H'$ and $H'/\varphi(H')\ll m$.
In (6) the interval cutoff is the smoothed one and all
other conditions are incorporated into the coefficients.

## 6. The multiplicative phase in the balanced products

Put $R=X^\delta$. First discard integers $u$ containing
a prime power $p^\nu>R$ with $\nu\ge2$. Their normalized
cost on each progression with the contrast is $O(X^{-.08})$.
Indeed only primes coprime to $dH'$ can contribute.
Sum $O(2^k(p^{-\nu}+d/M_0))$ over these powers up to
$5X$, using $\delta\ge .178$, $E_0d\le ED\le X^{.0041}$
and $\#\{p^\nu\le t:\nu\ge2\}\ll\sqrt t\ln(2t)$.

If all prime factors are at most $R$, collect whole
powers in increasing order until their product first
reaches $a\ge R$. Then $a\le R^2$ and $b=u/a\gg R$ since
$$
           3\delta<1-G_*-.018.
$$
This unique decomposition is specified by the separate
size and prime-power tests, the condition that deleting
its largest prime to full multiplicity leaves $a$ below
$R$, and $P^+(a)<P^-(b)$.
The last comparison separates by additive Fourier expansion
of an interval on differences of prime sizes modulo
$\lceil20X\rceil$, with absolute coefficient sum
$O(\ln X)$ by the geometric sum bound.
We have $V_g(u)=V_g(a)V_g(b)$.
In the coprime split take
$$
  M_3=M_2/(M_2,\varphi(g)),\qquad
             \kappa(a)=V_g(a)\bmod M_3 .
$$
The phase kernel (up to a unit) is the tensor product
$$
        e(lC x x'/M_2)\cdot
        e(-l(\varphi(g)/(M_2,\varphi(g))) y y'/M_3).
$$
Its norm is $\sqrt{M_2(M_2,C)M_3}$ by orthogonality.
Here $\ln(M_2,C)\le .005Q+o(Q)$.
Indeed $g\mid HE_0$ and $C=gF_P(g)$ imply
$$
      v_2(C)\le 3+v_2(E)+\sum_{2<p\le P}v_2(p-1).
$$
Brun–Titchmarsh gives $O(P/\ln P)$ for the sum after
summing over $2^j\le\sqrt P$. Higher powers cost
$O(\sqrt P)$ by counting integers. Hence (6) applies
including the dyadic length splits and the prime comparison
at total loss $\exp(o(Q))$.

If $p=P^+(u)>R$ and $a=u/p\ge R$, use the same estimate
with comparison $P^+(a)<p$ and balanced factors $a,p$.

## 7. Regrouping the large prime

It remains to treat $u=a p$ with $a<X^\delta$, where
$p\gg X^{1-G_*-\delta}=X^{.673}$.
Thus $p\nmid g$ and $V_g(u)=V_g(a)(p-1)$.
Replace the prime sum by the corresponding sum over integers
$p$ weighted by $\Lambda(p)/\ln p$, with $\Lambda$ the
von Mangoldt function. Retain the phase linear in $p$.
The added prime powers were bounded in §6, with each
such power counted at most once per $u$ for that power.
With $J=10$ and $\mu_0=\mu\mathbf1_{[1,(10X)^{1/J}]}$
we have on $p\le5X$
$$
       \Lambda=\sum_{j=1}^J(-1)^{j-1}\binom Jj
                       \mu_0^{*j}*1^{*(j-1)}*\ln .
$$
Indeed apply $\delta_1-(\delta_1-\mu_0*1)^{*J}$ to $\Lambda$
by convolution, with $\delta_1$ the convolution identity.
The $J$th power is supported above $10X$.

Dyadically split all variables including $a$. The product
of the lower endpoints is $\asymp X^{1-G_*}$ on every
box contributing. If these endpoints can be partitioned
into two sets of products at least $X^\delta$ each, write
the partition as $u=(a b)c$ with $p=bc$.
Use $1/\ln p$ separated by $\int_0^\infty (bc)^{-w}\,dw$,
with integrable decay from the product of the lower
endpoints of the $p$ variables. The first half carries
labels
$$
        ab\bmod M_2,\qquad z=(Ca-\varphi(g)V_g(a))b\bmod M_2 .
$$
The other half has just $c\bmod M_2$. Up to the
first-side-only unit from $\varphi(g)V_g(a)$, the phase
is $e(l z c/M_2)$. Its kernel has norm $M_2$ since
the additive Fourier matrix is repeated in $M_2$ row
blocks. Thus the bilinear estimate (6) applies.

The grouped variable $ab$ may have several labels for
one value. This causes only $\exp(o(Q))$ cost because
each product has at most $\exp(O_J(m/B))$ underlying
factorizations. Indeed the primes up to $\sqrt m$
contribute at most $O_J(\sqrt m\ln m)$ to the log count
by counting exponent allocations. The large primes
have total multiplicity $O(m/B)$ and one may mark the
factor for each occurrence. Thus we may split into at
most $\exp(o(Q))$ disjoint-label sequences by the
ordinal of a representation. The same holds on the
other side. The grouped lengths occupy only boundedly
many dyadic ranges in each box, with constants depending
on $J$.

If no such partition exists, there is a variable whose
complementary product is $O_J(X^\delta)$ and whose
own lower endpoint exceeds $X^\delta$. Indeed if all
endpoints were smaller, collect factors successively
to the first product at least $X^\delta$ and use
$3\delta<1-G_*-.018$. Otherwise take one large factor
and use the failure of a partition.
This factor is neither $a$ nor a truncated Möbius variable.
It has weight one or a logarithm. Write it as $c$,
$p=bc$. If $(ab,dH')>1$ the sum vanishes. Otherwise
$c$ must belong to one class modulo $H'$. On fixing
its progression index modulo $M_2$ the phase is constant.
In the remaining index the contrast has period $d$,
mean zero and absolute sum at most $2^k d$ per period.
This bounds every partial sum, so partial summation includes
the interval weight and logarithmic factors at polynomial
cost in $m$. Summing over $a$ and the remaining factors
of product $b$, and dividing by $M_0$, costs at most
$$
     X^{\delta+o(1)} M_2\,2^k\,d/M_0
                     \le X^{\delta+.11+.0041-.8+o(1)}.
$$
Here the number of factor representations is bounded as
above. This proves the claimed $\exp(-.39Q+o(Q))$
conditional mean bound for any fixed harmonic.

Finally, restoring all the progression choices in §4
costs a factor at most $2^k=\exp(o(Q))$. On $s\le Q/10$
expand any allowed $F$ on the residues modulo $2^s$.
Each Fourier coefficient has modulus at most one, so
the cost for the supremum is at most a factor $2^s\le
\exp(.07Q)$ by summing over the harmonics. On larger
$s$ use just the two signs. For the excluded-prime
exception of §4 the trivial estimate already covers the
supremum simultaneously. Summing over the $O(m)$ choices
of $\sigma,s$ now proves (4) and completes (2).
