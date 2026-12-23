# Smaller signed errors at powers of one fixed base

In the [fixed-base setup](power-rate.md), write
$$
 f(n)=\frac{\varphi(n)}n,\qquad
 s_n=\sum_{i\ge1}2^{-i}\frac{\varphi(n+i)}2,\qquad
 V_n=\frac{2s_n}n,\qquad
 U_c=\sum_{i\ge1}2^{-i}f(cb+i),\quad W_c=2^{-c}f(c(b+1)).
$$
Take $b=2,27$ or a fixed prime at least five. Fix positive integers
$c,H$, constants $\eta,\gamma>0$ and a compact subset of
$(U_c-W_c,U_c)$.

**Theorem.** For every $0<\alpha<3/2$, either sign, and every
target $\rho$ in this compact set, at least $P^{1-\eta}$
exponents $j$ satisfy
$$
        j\equiv1\pmod H,\qquad
             0<\pm(V_{cb^j}-\rho)<(\ln P)^{-\alpha} .          \tag{1}
$$
This holds in **every** interval of $P\ge(\ln\ln N)^{1+\gamma}$
consecutive integers in $[N,2N]$ once $N$ is sufficiently large,
uniformly in $\rho$.

In particular take $n=31^j$, $H=120$ and $\rho=15/31$. Then
$$
 \frac{3s_n-2s_{n-1}}n= V_n-\rho,\qquad
 \frac{s_{2n}-s_{2n-1}}n=\frac{V_{2n}-\rho}{2}.
$$
Each pair **separately** attains (1) for its normalized error.
Both have exact one-bit midpoints and admit odd current pairing
by [the prime-power construction](prime-power-units.md). The
second uses the smallest nonzero integer weights. The same result
holds at any prescribed fixed bit with a suitable prime base,
including [the six explicit examples](prime-power-units.md#4-explicit-bases-for-the-separate-windows).
The bound for absolute error still grows.

The [previous estimate](power-adjustment.md) pays for the
entire mean loss at omitted primes. Here we weight down the
rare exponent classes suffering a large loss at any single
unprescribed prime of the exponent modulus. We subtract the
remaining mean **before** choosing the exponent class. This
lets the variance determine the accuracy.

## 1. Grouping the omitted primes

It suffices to prove the theorem for $1<\alpha<3/2$. Choose
$0<\epsilon<3-2\alpha$ and put
$$
 R=\lfloor\theta\ln P\rfloor,\quad L=\ln R,\quad
 Q=\exp(600L^2),\quad J=\lceil100 L\rceil,\quad T=R^{-2+\epsilon}.
$$
Use a multiple $D$ of $D_0=\operatorname{lcm}(1,\ldots,R)^6$
with $\ln D\le\ln D_0+R$ and prime factors at most $R^3$.
Choose $\theta>0$ so small that
$$
       D\le P^\sigma,\qquad 0<\sigma<\min(\eta,\gamma/(1+\gamma)).
$$
We will choose $D$ in Section 3. Until then all bounds are
uniform in such $D$.

For primes $r\nmid b$ put $d_r=\operatorname{ord}_r b$ and
$g_r=d_r/(d_r,D)$. Retain primes dividing $b$ and primes
with $g_r=1$. The retained product for a class $u\bmod D$ is
$$
 F_i(u)=\prod_{\substack{r\ \mathrm{retained}\\r\mid cb^u+i}}(1-1/r),
 \qquad V_{c,D}(u)=\sum_{i\ge1}2^{-i}F_i(u),
$$
using a positive representative. All omitted primes exceed $R$.

For each prime $R<q\le R^2$ with $q\nmid D$, group the
omitted $r\le Q$ with $g_r=q$. For $z\bmod q$ put
$$
 G_{i,q}(u,z)=\sum_{\substack{r\ \mathrm{in\ group}\ q\\
                              r\mid cb^j+i}}\frac1r,\qquad
 G_q(u,z)=\sum_{i=1}^J G_{i,q}(u,z),
 \quad j\equiv u\bmod D,\quad j\equiv z\bmod q .
$$
The test is determined since $d_r\mid Dq$. For each $i\le J$
a given $r$ can contribute at most at one $z$, since
$b^D$ has order $q$ modulo $r$ and $r>c$. Writing $E_q$
for the uniform mean over $z$, we have
$$
 \sum_z G_q(u,z)\le J\sum_{\substack{1<r\le Q\\r=1\bmod q}}\frac1r
              \ll L^3/q,\qquad E_q G_q\ll L^3/q^2 .             \tag{2}
$$
The upper sum may even include composite integers.

Define the weights, their means and the weighted expectations by
$$
 w_q(u,z)=(1-G_q(u,z)/T)_+,\qquad
 m_q=E_q w_q,\qquad E_q^* h=E_q(w_q h)/m_q .
$$
Here $x_+=\max(x,0)$. By (2),
$$
 1-m_q\ll L^3 R^{-\epsilon}=o(1),\qquad
 \Lambda=\sum_q(1-m_q)\ll L^3 R^{1-\epsilon},\qquad
 \prod_q m_q\ge\exp(-2\Lambda).
$$
The correction to the retained model is
$$
 H_q(u,z)=\sum_{i=1}^J2^{-i}F_i(u)G_{i,q}(u,z),\qquad
 \mu(u)=\sum_q E_q^* H_q .
$$
We have $0\le\mu(u)\le\sum_q E_q^* G_q\ll L^3/R$.

## 2. How much the correction moves

For $Z$ a set of odd prime divisors of $D$ take $u=e_Z(D)$,
zero at the prime powers of $D$ supported on $Z$, one at the
rest. If $Z$ changes by toggling a set $S$ of odd prime divisors,
write $u'$ for the new class. Then
$$
 |\mu(u')-\mu(u)|\ll
             \frac{L^5}{R}\sum_{\ell\in S}\frac1\ell+R^{-20}.  \tag{3}
$$
The factor $1/R$ will matter at the last stages.

Indeed for the retained products we have
$$
 \sum_{i\le J}2^{-i}|F_i(u')-F_i(u)|
             \ll L^2\sum_{\ell\in S}1/\ell+R^{-20}.
$$
A changed prime $r\le Q$ has some $\ell\in S$ dividing $d_r$,
so count integers $r=1\bmod\ell$. Above $Q$ apply
[the large-prime loss estimate (3)](power-rate.md#2-a-uniform-bound-for-changing-a-single-prime-coordinate)
at both states with smoothness bound $R^3$. Its exponential term
is $R^{-600/18}$ times a power of $L$. Multiply the last
display by the bound $O(L^3/R)$ on the total weighted mean
of the $G_q$ to cover the change in the $F_i$.

For the other part, write $x(z)=(G_{i,q}(u,z))_{i\le J}$
and $y(z)$ for the new vector. The map
$x\mapsto(1-\|x\|_1/T)_+x$ on nonnegative vectors is
$2$-Lipschitz in the sum norm. To see this, subtract the
two values using the smaller vector in norm for the term
involving the weight difference, or take zero if both norms
exceed $T$. Moreover the normalizing means differ by at most
$E_q\|x-y\|_1/T$, both are at least $1/2$, and the weighted
mean vector has norm at most $T$. The normalized mean vectors
thus differ by $O(E_q\|x-y\|_1)$ in this norm.
A changed prime in group $q$ again has $\ell\mid d_r$ for
some $\ell\in S$. At each shift it costs at most $2/(rq)$
in the uniform mean. Summing first over all grouped primes,
using $q>R$, bounds this part by
$O(JL^2 R^{-1}\sum_{\ell\in S}1/\ell)$. This proves (3).

## 3. Choosing a class for the corrected model

We claim that for any target $\rho'$ in a slightly enlarged
compact interior interval we can choose $D$ and $u=e_Z(D)$
as above with $u=1\bmod H$ and
$$
               V_{c,D}(u)-\mu(u)=\rho'+o(R^{-\alpha}).         \tag{4}
$$
Here are the changes to the [sparse construction, Sections 2–4](power-adjustment.md#2-choosing-the-exponent-modulus).
Choose $0<\nu<1-2\alpha/3$ and use stages
$$
 \beta_1=1,\qquad a_s=0.60\beta_s,\qquad
 \beta_{s+1}=1+a_s-\nu,\qquad\lambda_s=R^{1-\beta_s}.
$$
Stop at the first $s_*$ with $a_{s_*}>\alpha$. This is a fixed
finite number since $\beta_s$ increases to $2.5(1-\nu)$.
In particular $0.40\beta_s<1$ and $a_s>\beta_s-1$.

Keep $\delta,K,M,w_\ell$ as in that proof. Allow $E$ on the
full range $R^\delta<\ell\le R$, and $B_s$ as before on
$R^{a_s}<\ell\le R^{\beta_s}$. The selections are disjoint,
with probabilities $w_\ell$ and $\lambda_s w_\ell$ respectively.
Use the resulting $D$ throughout all the crossings.

* The auxiliary factors of the orders used at stage $s$ have
  product at most $R^{0.40\beta_s}<R$, so all are eligible.
  The variance argument for [the kept reciprocal mass (4)](power-adjustment.md#2-choosing-the-exponent-modulus)
  uses $a_s>\beta_s-1$. The expected cost of appending primes
  above $R$ to $D_0$ is still $o(R)$ in logarithm. Also
  $\sum_{\ell\in B_s}1/\ell\le L\lambda_s$ simultaneously with
  probability $1-o(1)$ by Mertens and Markov.
* In the [bound on lost hits](power-adjustment.md#3-controlling-the-other-shifts)
  replace $4w_\ell$ by $(1+s_*)w_\ell$, still at most
  $\ell^{-(K-1)\ln L/L}$ for $\ell>R^\delta$. The estimate
  $d_0\ge R^{a_s-0.01}$ there holds by taking its $\xi$
  small enough for $a_s\le1.5$. The margin
  $2a_s-0.02-\beta_s\ge0.18$ is unchanged. For large primes
  use smoothness $R^3$ as in Section 2 above.
  Thus we can fix a selection for which the same simultaneous
  net decreases hold, with the extra reciprocal bounds.
* Appending a whole $B_s$ changes $\mu$ by at most
  $O(L^6\lambda_s/R+R^{-20})$ by (3), negligible compared with
  the guaranteed decrease $\gg\lambda_s L^{-K\beta_s-2}$.
  A single prime $\ell$ still costs $O(L^2/\ell+R^{-20})$
  in the corrected model. In the preliminary crossings up to
  $M=L^{10(K+10)}$, the uniform perturbation $O(L^3/R)$ is
  smaller than the allowed $O(L^{-2})$ from including $E$.
  In particular the last preliminary jump is still
  $o(L^{-K-2})$ using $\ell>M^{1/5}$.

As in [the crossing argument](power-adjustment.md#4-reaching-the-target)
stop immediately before each crossing. The error after stage $s$
is $O(L^2 R^{-a_s})$, smaller than the next guaranteed decrease
since $\beta_{s+1}-1=a_s-\nu$. This gives (4), with all changed
primes above $H$.

## 4. Passing to actual exponents

Fix this $D,u$ and write $j=u+Dt$. The interval for $t$
contains $(1+o(1))P/D$ consecutive integers. Give them weights
$$
              W(t)=\prod_q w_q(u,j\bmod q).
$$
Use $\mathbb E$ for the uniform mean on these integers and
$\mathbb E_W$ for the mean after normalization by $\mathbb E W$.
Compare with the product law of independent $z_q$ with means
$E_q^*$, denoting its expectation by $\mathbb E_*$.

For every fixed $A>0$ and every test $0\le h\le1$ of at most
two prime coordinates,
$$
 \mathbb E W=(1+o(1))\prod_q m_q,\qquad
            \mathbb E_W h=\mathbb E_*h+O_A(R^{-A}).           \tag{5}
$$
Indeed apply the upper and lower Bonferroni inequalities to
$\prod_q(1-(1-w_q))$ at successive even and odd cutoffs
$s\asymp R^{1-\epsilon/2}$. These hold for fractional weights
by viewing $1-w_q$ as probabilities of independent events at
fixed $t$. Each term, including $h$, has period at most
$(R^2)^{s+3}=\exp(o(R))$ in $t$ and there are $\exp(o(R))$
terms. Thus replacing all averages by complete-period means
costs $\exp(o(R))D/P$. Those means are independent uniform
means by CRT. The difference of consecutive truncations there
is at most $\Lambda^s/s!$ if $s$ is the higher degree, by
dropping $h$. Both errors are smaller than any fixed power
of $1/R$ even after division by $\prod_q m_q\ge e^{-2\Lambda}$,
since $\Lambda=o(s)$ and $\ln(P/D)\gg R$. This proves (5).

We also need an upper bound for an arbitrary progression in $t$,
with no restriction on its modulus $g>1$:
$$
 \Pr_W(t=t_0\bmod g)
       \ll g^{-1+o(1)}+\exp(o(R))D/P .                         \tag{6}
$$
Drop the factors with $q\mid g$ and apply the upper truncation
to the rest. For each term, enumerate the residues of its
prime coordinates. Together with the event these specify one
class modulo $g$ times their product, so each rounding costs
$O(D/P)$ **independently of $g$**. The combined rounding after
normalization still fits the second term of (6). In the complete
means the event is independent of the remaining factors. Thus
the upper bound before normalization, apart from rounding, is
$$
         \frac1g\left(\prod_{q\nmid g}m_q+O(\Lambda^s/s!)\right).
$$
In particular the truncation error also has the factor $1/g$.
The omitted normalizers cost at most
$\prod_{q\mid g}m_q^{-1}\le\exp(O(L^3 R^{-\epsilon}\ln g))$.
This proves (6) uniformly.

## 5. The remaining primes

For each $i\le J$, the weighted expected reciprocal sum of
omitted primes outside the groups which divide $cb^j+i$ is
$$
                         \ll R^{-2+o(1)}.                       \tag{7}
$$
Primes above $N^2$ cost $O(1/N)$ pointwise by counting factors.
Every other hit lies in at most one class modulo $g_r$ in $t$.
The second term of (6) costs in total
$\exp(o(R))(D/P)\ln\ln N$, negligible by our choice of $\sigma$
and the lower bound on $P$.

For the first term of (6), primes $r>\exp(CR)$ for sufficiently
large fixed $C$ give an exponentially small contribution. Indeed
if $d_r>r^{1/3}$ then $g_r\ge r^{1/6}$, and the remaining primes
have exponentially small reciprocal sum by [the order product bound](power-rate.md#1-retaining-the-primes-with-fully-prescribed-order).
Through $\exp(CR)$ those with $g_r>R^2$ cost at most
$O(L R^{-2+o(1)})$ by Mertens.

When $g_r\le R^2$ the order $d_r$ is $R^3$-smooth, so $r>Q$
costs $O(R^{-20})$ by the smooth-order bound used in Section 2,
applied to $b$. For $r\le Q$ consider two cases.

* If some prime $\ell\le R$ divides $g_r$, then
  $r=1\bmod\ell^{6\lfloor\log_\ell R\rfloor+1}$ since $D_0\mid D$.
  The modulus exceeds $R^{7/2}$, giving a total reciprocal cost
  $O(L^2R^{-5/2})$ by counting integers.
* Otherwise $g_r$ must be one prime $q>R$. The only ungrouped
  case has $q\mid D$, so $q^2\mid r-1$. Including the frequency
  bound gives $O(L^2\sum_{q>R}q^{-3+o(1)})=R^{-2+o(1)}$.

This proves (7).

## 6. Fluctuations about the corrected value

Put $G=\sum_q G_q$ and $H'=\sum_q H_q$. On the support of the
independent weighted law, $0\le H_q\le G_q\le T$. Thus
$$
 \mathbb E_* H'=\mu(u),\qquad \mathbb E_*G\ll L^3/R,\qquad
 \max(\operatorname{Var}_*G,\operatorname{Var}_*H')
                     \ll T L^3/R=L^3 R^{-3+\epsilon}.
$$
These first and second moments transfer by (5) with negligible
error. Indeed there are at most $O(R^4)$ terms on expansion
and each is bounded by one for large $R$ by (2). It follows that
$$
 \mathbb E_W|H'-\mu(u)|=o(R^{-\alpha}),\qquad
                  \mathbb E_W G^2\ll L^6/R^2 .
$$

For each shift the difference between the loss from the grouped
Euler factors and the sum of their reciprocals is bounded by
half the square of that sum, by the first two Bonferroni bounds.
After multiplication by the retained products and geometric
weights this gives error at most $G^2/2$. The other omitted
primes cost (7) in weighted mean. The shifts after $J$ and the
replacement of $V_n$ by $\sum_{i\ge1}2^{-i}f(n+i)$ cost
$O(2^{-J}+1/n)$ with $n=cb^j$. Consequently
$$
       \mathbb E_W|V_{cb^j}-(V_{c,D}(u)-\mu(u))|
                                  =o(R^{-\alpha}).
$$
Use (4) at $\rho'=\rho\pm\tfrac12(\ln P)^{-\alpha}$.
By Markov's inequality (1) holds with weighted probability
$1-o(1)$. Every weight is at most one and the total weight is
$\gg(P/D)\exp(-2\Lambda)\ge P^{1-\sigma-o(1)}$ by (5).
This gives the claimed count.
