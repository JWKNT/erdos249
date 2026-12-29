# An explicit profile for the prime harmonics

Split the actual proper divisors as in
[Prime Resonance](paired-intact-prime-resonance.md).
A short average over consecutive starts estimates almost all
the selected prime coefficients of the first sum, including
their arguments. The estimate is an explicit product of
three geometric sums. Unless the original full comparison
gives both signed gains by a constant, the second sum must
give the same profile with a known scalar attenuation after
the usual alignment. The length of the short average is
bounded independently of the scale.

This complements the simultaneous lower bounds at individual
starts in [Matching Harmonics](paired-intact-matching-harmonics.md).
All row coefficients use the first harmonic of the original
odd pairing. We do not prove the failure of the predicted
profile for the second sum.

## 1. Statement

Use Prime Resonance §1 with any legal step and gap, writing
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,\quad
 \Pi=\prod_{q\le P}q,\quad H=2h,\quad N=\lfloor X^{.8}\rfloor,\\
 I=[2.557X,2.633X]\cap\mathbb Z,\quad x=t+Hr,\quad N\le r<2N,\\
 L=\lfloor\log_2(X/(m\exp(\sqrt B/4)))\rfloor,\qquad
 J=\lfloor .6m\rfloor,\qquad Q=\lfloor m\sqrt N\rfloor .
 \end{gathered}
$$
Use the prime pool $\mathcal P=(Q,(1+\epsilon)Q]\cap\mathbb P$
for a small fixed $\epsilon>0$. Split
$$
 V(n)=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}
                                    \varphi(d)=A(n)+C(n),
$$
where $A$ keeps exactly those terms with $n/d$ supported on
$\mathcal P$. Use $e(y)=\exp(2\pi\mathrm i y)$ and put
$$
 \begin{aligned}
 D_j(U)&=\sum_{s=1}^j 2^{-s}\Delta_h\Delta_G U(x+s),\\
 b&=e(D_L(A)),\qquad g=e(D_L(C)),\qquad f=bg,\\
 w&=e(D_L(V)-D_\infty(V)),\qquad \rho=\exp(-1/(8\ln2)),\\
 F_a(t,\theta)&=\mathbb E_r a(t,r)e(-\theta r),\qquad
 V_0(t)=1-|\mathbb E_r f\bar w|^2.
 \end{aligned}
$$
All row averages are uniform. Choose a unit $\gamma_t$ per
start with $\mathbb E_r|f-\gamma_t w|^2\le2V_0(t)$.
One may take the direction of $\mathbb E_r f\bar w$
when nonzero. The formulas use the remote sums before the
row-constant reference rotations.

At a primitive fraction $\theta=a/p$, put
$\theta'=a\overline H/p\bmod1$, where $\bar H$ is inverse
modulo $p$. For any fixed $K_0>0$ use
$$
 \begin{aligned}
 \mathcal F_{K_0}
    &=\{a/p:p\in\mathcal P,\ 1\le a<p,\ \|\theta'\|\le K_0/m\},\\
 \beta_\theta&=-\frac1p(1+e(\theta'h))(1+e(\theta'G))
                                      \sum_{s=1}^J e(\theta's),\\
 \mathscr F_a(\theta)&=\mathbb E_{t\in I}
                 e(-\theta't)F_a(t,\theta),\qquad
 a^{[D]}(t,r)=\frac1D\sum_{j=0}^{D-1}a(t+j,r).
 \end{aligned}
$$
Distances are on the circle. Extend the same definitions to
the bounded number of starts just beyond $I$ as needed.

**Theorem.** The following bounds over $\mathcal F_{K_0}$ hold
with absolute leading constants.
$$
 \begin{aligned}
 \sum_\theta|\mathscr F_{\bar b}(\theta)-\beta_\theta|^2
                        &\ll\epsilon^2+o(1),\\
 \sum_\theta|\mathscr F_{\bar\gamma g}(\theta)
                                  -\rho\beta_\theta|^2
                        &\ll\epsilon^2+\mathbb E_t V_0(t)+o(1).
 \end{aligned}                                                 \tag{1}
$$

Moreover fix $0<\delta<1/2$. Take $D$ sufficiently large
depending on $K_0,\delta$ and $\epsilon>0$ sufficiently small,
all fixed. At all but a fraction $\delta$ of starts in $I$
and then on all but a fraction $\delta$ of $\mathcal F_{K_0}$,
$$
 \begin{aligned}
    \left|F_{(\bar b)^{[D]}}(t,\theta)
                      -e(\theta't)\beta_\theta\right|
                               &\le\delta/\sqrt N,\\
    \left|F_{(\bar\gamma g)^{[D]}}(t,\theta)
                      -\rho e(\theta't)\beta_\theta\right|
                               &\le\delta/\sqrt N.           \tag{2}
 \end{aligned}
$$
Only the second assertion in (2) requires $\mathbb E_t V_0(t)$
sufficiently small depending on the fixed parameters.
If that condition fails, both original normalized signed
gains are $\gg 1$ by [Routes §1](paired-intact-routes.md)
with the common taper centered on $I$, as in Prime Resonance §4.
One can also use the purely finite rotation given by the
direction of $\mathbb E_r f$ (or $1$ if zero). Indeed
$\mathbb E_r w=\rho+o(1)$ uniformly by
[Poisson §1](paired-poisson.md), so the change of direction
from the original $\gamma_t$ is $O(\sqrt{V_0(t)})+o(1)$
by Cauchy. This just changes an absolute constant.

By the prime number theorem $\#\mathcal F_{K_0}\asymp_{K_0}\epsilon N$. Clearly $|\beta_\theta|\ll 1/\sqrt N$. Also $|\beta_\theta|\ge c_\delta/\sqrt N$ on all
but a fraction $\delta$ of $\mathcal F_{K_0}$, with
$c_\delta>0$ also depending on $K_0$. Indeed for
$u=\theta'\in[-K_0/m,K_0/m]$, the slot sum divided by $J$
has modulus converging uniformly to $|\operatorname{sinc}(.6m u)|$
with $\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)$.
Exclude short neighborhoods of the finitely many zeros.
Also $hu$ is equidistributed modulo one over these meshes
since $m\ll h\ll Q$ with both ratios diverging.
For $Gu$ the same follows from geometric sums at every fixed
nonzero harmonic $k$ outside primes dividing $kG-a$ with
$|a|\le m^{1.05}$. There are only $O_k(m^{1.05})$ such
primes by size, since $G\ge m^{1.08}$.
Thus the neighborhoods of $-1$ for both factors cost as
little as desired.

Thus by taking the tolerance in (2) smaller than the
desired exceptional fraction one gets coefficients of
order $1/\sqrt N$ on almost the whole set. At each start
the corresponding omission transforms for $A,C,V$, at
both signs of $\theta$, are $\le N^{-3/4}$ except on a
vanishing fraction. Indeed their norms on the Fourier grid
are $N^{o(1)}$ by Prime Resonance §2. The spacing
$\gg Q^{-2}$ gives $O(m^2)$ test frequencies per arc
of length $1/N$, so expansion in the grid basis and a
geometric sum give an absolute sum $\le N^{o(1)}$
over all the test frequencies. This applies also to bounded
averages and row-constant unit rotations.

## 2. Marking the primes

Delete from the *testing* pool all primes dividing any
nonzero difference of two of the $4L$ labels. Those labels
are distinct by [Disjoint §2](paired-disjoint.md). This
costs $O(m^2)$ primes by size. Denote the remaining set by
$\mathcal P'$. The sums $A,C$ keep the original pool.

Use all four columns $\sigma\in\{0,h,G,h+G\}$ with signs
$\varepsilon_\sigma$. For a label $n_s=x+\sigma+s$, on
$p\mid n_s$ write $z=n_s/p$ and
$B_{ps\sigma}=e(\varepsilon_\sigma 2^{-s}\varphi(z))$.
Put
$$
 L_t'=\sum_{p\in\mathcal P',\sigma,1\le s\le J}
          \mathbf1_{p\mid n_s},\quad
 \lambda=4J\sum_{p\in\mathcal P'}1/p\asymp\epsilon,\quad
 T_t=\lambda-L'_t.
$$

In joint $L^2(t,r)$ one has
$$
 \begin{aligned}
 Z_t&=\sum_{p\in\mathcal P',\sigma,1\le s\le J}
                 \mathbf1_{p\mid n_s}\overline{B_{ps\sigma}},\\
 \bar b&=1-L_t'+Z_t+O_{L^2}(\epsilon)+o_{L^2}(1),\\
 \bar\gamma_t g&=w\bar b+O_{L^2}(\sqrt{\mathbb E_t V_0(t)}).
 \end{aligned}
$$
Indeed the first factorial moment of $L_t'$ is $\lambda+o(1)$
and the second is $O(\epsilon^2)+o(1)$, by counting modulo
$p$ or $pq$ in $t$ and using $Q^2=o(X)$. The same prime
cannot hit twice. A square of a pool prime, or any deleted
prime at any of these slots, occurs on a fraction
$O(m^3/Q)$, negligible even against $L_t'\le8m$.
At a unique simple hit $A(n_s)=\varphi(n_s/p)$ by Prime
Resonance (2). The other arguments through $J$ contribute
zero. The total phase after $J$ costs $O(2^{-J}X/Q)=o(1)$
since at most two pool factors occur and $A(n)\ll X/Q$
throughout. On multiple hits use
$(1+L_t')^2\ll L_t'(L_t'-1)$. Finally $g=f\bar b$ gives
the last estimate.

Over all primitive fractions $\xi=c/q$ with $q\in\mathcal P'$,
$$
 T_t=\sum_\xi\beta_\xi e(\xi't+\xi r),\qquad
 \sum_\xi|\beta_\xi|^2\le\lambda,\qquad
 \sum_{\xi\notin\mathcal F_K}|\beta_\xi|^2\ll\lambda/K
 \quad(K\ge1).
$$
Use the additive characters for divisibility, Parseval at
each prime on the $4J$ distinct residues, and the geometric
bound $4/(q\|\xi'\|)$ outside the indicated arc.

We use the usual additive large sieve. For frequencies
separated by $\Delta$ the operator from normalized $L^2$
on an integer interval of length $M$ to the vector of
normalized Fourier coefficients has squared norm at most
$1+1/(M\Delta)$. In particular $\mathscr F$ has bounded
norm from joint $L^2$, by applying this in $t$ at fixed $r$
and using the spacing $\gg Q^{-2}$ of the $\theta'$.

## 3. Class expansion and a twisted totient estimate

Write $Y=X2^{-L}$.

At fixed $r$ write $W$ for $1,w$, or the product of any
bounded number of fixed translates of $w$ and their conjugates.
We can approximate $W$ to error $O(m^{-3})$ in $L^2(t)$ on each interval of the partition below by
a sum of $X^{o(1)}$ bounded multiples of interval and congruence
indicators modulo $d\le X^{o(1)}$. The same error bound holds
in $L^2(t)$ **on a prescribed marked class** $p\mid x+\sigma+s$,
uniformly. Indeed retain $\lceil10B\rceil$ omitted slots and
primes through $m^6$ there, freezing the affine size factors on
intervals of lengths $\asymp X/m^6$ partitioning $I$.
Freeze at one endpoint and $r=N$ since $HN=o(X/m^6)$. The uniform error is $O(m^{-3})$
by $Y=m^{1+o(1)}$ and the bound of $O(m)$ prime divisors per
argument, dropping the negligible $d=1$ endpoint correction
from the Euler formula as well. Expand the remaining unit by inclusion and exclusion
about all misses, retaining interactions through degree
$D=\lceil B^3\rceil$ in the hit primes. A hit can reveal its full
residue class. With $Z$ the number of hits, exactness holds for
$Z\le D$, and the pointwise error otherwise is bounded by
$2\cdot3^D\binom ZD$ by extending each subset to size $D$.

The independent hit mean summed over primes is $O(B\ln B)$
by Mertens. The squared majorant in the model has expectation
$\ll e^{O(B\ln B)-D}$ by bounding $\binom ZD^2\le4^Z$
and inserting an exponential tilt with sufficiently large fixed
constant for $Z\ge D$. Its physical expectation on either
interval or marked progression differs by $O(X^{-.5})$ by
CRT, since the squared expansion uses $\exp(O(B^4))$ terms
including coefficients, moduli $\exp(O(B^4))$ coprime to the
marked $p$, and the shorter progression has length
$X^{.6+o(1)}$. This proves the approximation.

On each interval the approximant has form
$$
             \widetilde W=\sum_\chi c_\chi e(\chi(t+Hr)),
         \quad \sum|c_\chi|\le X^{o(1)},\quad
                     \sum|c_\chi|^2\ll1 .
$$
Indeed the residue class moduli are squarefree and
$\le X^{o(1)}$, and the coefficients are independent of $r$. Merge equal frequencies modulo one.
The squared sum bound follows by orthogonality in $t$ up
to $X^{-1+o(1)}$ total error using geometric sums.

Fix $\eta>0$ small and $k\ne0$ a fixed integer. On a marked
class $p\mid x+\sigma+s$, with $z=(x+\sigma+s)/p$, for
$\eta m\le s\le(.6-\eta)m$ we have
$$
            \mathbb E_{t\mid p\mid n_s}
                      W e(k 2^{-s}\varphi(z))=o(1).           \tag{3}
$$
Here $z$ runs through an interval of consecutive integers of
length $\asymp X/Q$ and $W$ is as above.
For fixed $0<\eta'<\eta$ discard $z$ with $\Omega(z)>B^2$ or
largest prime $q$ repeated or outside
$[X^{\eta'},X^{.6-\eta'}]$, at cost $O(\eta')+o(1)$.
For the lower exclusion use the mean logarithm of the part
supported through $X^{\eta'}$, as in Prime Resonance §3.
For the upper exclusion sum the reciprocal weights of
larger primes through $5X/Q$ using Mertens and count multiples.
The mean of $\Omega$ is $O(B)$ by counting prime powers.
Repeated primes above $X^{\eta'}$ have negligible density.
Then substitute the approximation for $W$.

For a single class modulo $d$ in that approximation split
$z=qD$ with $q>P^+(D)$ into dyadic intervals $q\asymp M_1$,
$D\asymp M_2$ and prescribe residues of both variables modulo
$d$. There are only $X^{o(1)}$ choices. Here $M_i\ge
X^{\eta'-o(1)}$, $M_1M_2\asymp X/Q$.
The phase is $k2^{-s}(q-1)\varphi(D)$. Here $\Omega(D)\le B^2-1$.
Each value of $\varphi(D)$ for the
admissible $D$ has at most $X^{o(1)}$ preimages. Indeed choose an
ordered exponent list of length $\le B^2$ with entries through
$B^2$. The corresponding ordered factorization of $\varphi(D)$
into $q^{a-1}(q-1)$ determines the primes $q$ given the list.
For any integer $\le5X$ the primes $\le\sqrt m$ in it have at
most $(2m)^{O(\sqrt m B^2)}$ allocations of their valuations.
Larger prime factors have total multiplicity $O(m/B)$ and at
most $(B^2)^{O(m/B)}$ allocations. These and the exponent lists
cost $X^{o(1)}$ altogether.

Apply Cauchy to the $q$ sum and bound
the inner squared sum over all integers in its class.
After expanding in $D,D'$ the remaining restrictions on $q$
give intervals. Thus with $P_1=2^s/(2^s,kd)$ the squared
bilinear sum is at most
$$
 \begin{aligned}
 M_1 M_2 X^{o(1)}\sum_{|v|\ll M_2}
                \min(M_1,\|kd v/2^s\|^{-1})
 &\ll M_1 M_2 X^{o(1)}(1+M_2/P_1)(M_1+P_1\ln P_1)\\
 &\ll (M_1 M_2)^2 X^{-\eta'+o(1)} .
 \end{aligned}
$$
Indeed each difference $v=\varphi(D)-\varphi(D')$ has
multiplicity at most $M_2 X^{o(1)}$ and
$X^{\eta-o(1)}\le P_1\le X^{.6-\eta}$.
After summing all classes and sending $\eta'$ to zero
we obtain (3).

## 4. Averaging over all starts

Take $W=1$ or $w$ and $Z^*_t=W Z_t$. We claim
$$
             \sum_{\theta}|\mathscr F_{Z^*}(\theta)|^2
                                      \ll\epsilon^2+o(1).      \tag{4}
$$
Indeed for each fixed positive integer $d$,
$$
       |\mathbb E_{t,r} Z^*_{t+d}\overline{Z_t^*}|
                                      \ll\epsilon^2+o(1).
$$
Expand both marked sums. Discarding $O(d)$ end slots
has vanishing $L^2$ cost by the second moment bound
of Prime Resonance. Reindex the shifted slots to have
the same physical arguments. Products at distinct primes
cost $O(\epsilon^2)$ by CRT in $t$, and at the same prime
the slots must now coincide. On these matched slots the
phase is $e(-\varepsilon_\sigma(2^d-1)2^{-s}\varphi(z))$.
Use (3) with multiplier $W(t+d)\overline{W(t)}$ on
$\eta m\le s\le(.6-\eta)m$, bound the endpoints trivially
by $O(\eta)$ and let $\eta\downarrow0$. The leading
$O(\epsilon^2)$ constant from the distinct-prime sum
is absolute, independent of $d$.

Now replace $Z_t^*$ by the mean of its first $D_1$ translates
in $t$, with $D_1$ arbitrarily large but fixed. Its mean
square is $O(\epsilon/D_1+\epsilon^2)+o(1)$ by the previous
argument. The transform changes by $o(1)$ in $\ell^2$,
because its multiplier at every frequency is $1+O(D_1 K_0/m)$
as $\|\theta'\|\le K_0/m$. Boundary terms are negligible
by the uniform $O(m)$ hit count, Cauchy and the large sieve.
Apply the large sieve on the translated average and let
$D_1\to\infty$ to prove (4).

Finally take $W=1$ or $w$. For
$\mathscr F_{W(1-L'_t)}$ replace $W$ by the class expansion
of §3 at each fixed $r$, with cost $o(1)$ in $\ell^2$ since
$L'_t\ll m$ uniformly. Consider any class of modulus $d$
with an interval restriction. At frequency $\theta=a_0/p$
the contribution without a pool hit indicator but with the factor
$e(-\theta't-\theta r)$ costs $O(p/X)$ by geometric summation
in $t$, since $d$ is coprime to $p$. After imposing a pool
hit $q\mid n_s$ with $q\ne p$, the same estimate is
$O(1/(X\|qd\theta'\|))$. Summed over $q$ this costs
$O(p\ln p/X)$ since $q$ runs over an interval of length
less than $p$ and the residues are distinct.
For $q=p$ (possible only if $p\in\mathcal P'$) the phase on that progression is exactly
$e(\theta'(\sigma+s))$, and the class mass on the
progression is $1/p$ times the original class mass
up to $O(1/X)$ by CRT. Summing over the polynomially
many slots and $X^{o(1)}$ terms of the class expansion gives
$$
      \mathscr F_{W(1-L'_t)}(\theta)
           =\beta_\theta(\mathbb E_{t,r} W+O(m^{-3}))
                  +X^{-.6+o(1)}+\text{an error of }
                             \ell^2\text{ norm }o(1)
$$
where the power term denotes a uniform error bound and
$\beta_\theta$ is set to zero on deleted primes at this step.
Restoring those values costs $o(1)$ in $\ell^2$ since the
squared sum there is $\ll_{K_0} m^2(Q/m)N^{-1}$.
Since $\sum |\beta_\theta|^2\le\lambda+o(1)$ by §2 and
$\mathbb E_{t,r} w=\rho+o(1)$, the decompositions of §2 and (4) prove (1).

## 5. Shifted neighboring pairs

For fixed $K\ge\max(K_0,1)$ take $\mathcal F_K$ as in §1.
Let $\chi=b'/d'$ be any rational with squarefree denominator
$d'\le X^{o(1)}$. Reduce $H\chi=b_1/d\bmod1$, so $(d,H)=1$.
For $1\le W\le X^{.01}$,
$$
 \#\{(\theta,\xi)\in\mathcal F_K^2:
       \theta=a/p,\ \xi=c/q,\ p\ne q,\
       \|\theta-\xi-H\chi\|\le W/N\}
                               \ll_K\epsilon^2 W N.           \tag{5}
$$
Indeed choose the nearest lift of $b_1/d$ and put
$j=d(aq-cp)-b_1pq$. Then $0<|j|\ll d Wm^2$ and
$(j,dpq)=1$. At each $p,q,j$ the numerators are determined.
As in Prime Resonance §5 we get
$$
   \|j\overline{dHq}/p\|,\ \|j\overline{dHp}/q\|\le K/m,\qquad
         \|j\overline{dpq}/H-b_1\bar H/d\|\le3K/m .
$$
Indeed the four CRT coordinates of $j/(dHpq)$ sum to this
fraction modulo one and the $d$ coordinate equals $-b_1\bar H/d$.
Omit the latter at $d=1$. At fixed $p,j$ this allows
$O_K(\varphi(H)/m)$ unit classes of $q$ modulo $H$, since
$H/(H,j)\ge X^{.134+o(1)}$. Also $q$ is prescribed in
one unit class modulo $d$ by $j\equiv-b_1pq\bmod d$.

For each such class modulo $Hd$ use (11) of Prime Resonance
with this modulus replacing $H$ both in the progression and
in the first inverse condition. Retaining the interval length
factor $\epsilon$ yields
$$
          O_K\left(\epsilon Q/(m^2\varphi(Hd))
                                      + X^{.24+o(1)}\right).
$$
Thus the number of $q$ for each $p,j$ is
$O_K(\epsilon Q/(m^3\varphi(d)))$, since
$.24+.1/\ln2<.4$ and $d=X^{o(1)}$.
There are $O(Wm^2\varphi(d))$ choices of $j$ by coprimality
and $O(\epsilon Q/m)$ choices of $p$. This proves (5).

Write $K_N(x)=\mathbb E_r e(xr)$. Consequently
$$
 \sum_{\theta,\xi\in\mathcal F_K}^{*}
           |K_N(\xi+H\chi-\theta)|^2\ll_K\epsilon^2 N,        \tag{6}
$$
where the star omits $\xi=\theta$ if $H\chi$ is integral.
For neighbors at distance $\le X^{.01}/N$ all pairs in
this sum have $p\ne q$, since equal denominators give
distance zero only in the omitted case, and otherwise
distance $\ge1/(pd)$. Sum (5) dyadically with weight
$O(W^{-2})$. For larger distances use the spacing
$\gg Q^{-2}$ at each fixed $\theta$, giving
$O(1+Q^2 W/N)$ choices of $\xi$ at distance $\le W/N$.
These bands contribute $o(N)$ even without the prime saving.

## 6. Short averages

From $\mathcal F_{K_0}$ delete frequencies with prime
outside $\mathcal P'$ and any with another within $1/N$.
By (5) this costs $O_{K_0}(\epsilon^2 N)+o(N)$ terms.
Call the remaining set $\mathcal H$. On $\mathcal H$ the row
analysis operator has bounded norm uniformly.

For $W=1$ or $w$ put $\mu_W=1$ or $\rho$, respectively. We claim
$$
 \mathbb E_t\sum_{\theta\in\mathcal H}
   |F_{W(1-L'_t)}(\theta)-\mu_W e(\theta't)\beta_\theta|^2
                \ll \epsilon/K+O_K(\epsilon^2)+o(1).          \tag{7}
$$
Indeed $1-L'_t=1-\lambda+T_t$. The contribution of the
first two terms times $W$ to this estimate has squared norm
$o(1)$ by the primitive numerator transfer (3) of Prime
Resonance, whose proof gives the stronger bound
$\sum_{a=1}^{p-1}|F_W(a/p)|\le N^{-1/2+o(1)}$ per prime,
including the case $W=1$ by geometric sums.

Replace $W$ in $W T_t$ using §3. The cost is $o(1)$ in
joint $L^2$ since $T_t=O(m)$ pointwise.

The frequencies $\xi'+\chi$ in $\widetilde W T_t$ are
distinct modulo one and separated by at least
$Q^{-2}X^{-o(1)}$, since the single large prime determines
the prime denominator and its numerator in $\xi'$.
The large sieve on the start interval therefore permits
truncation in $T_t$ to $\xi\in\mathcal F_K$ at squared cost
$O(\epsilon/K)$ as the omitted coefficient sum of squares
is $O(\lambda/K)$ by §2. This also suffices on the row
transform by its bounded norm on $\mathcal H$.

On the retained terms the row transform at $\theta$ is
$$
   \sum_{\xi,\chi}\beta_\xi c_\chi e((\xi'+\chi)t)
                                    K_N(\xi+H\chi-\theta).
$$
For the starred terms of (6) apply the same large sieve
in $t$, then sum in $\theta$. The mean squared sum is
$O_K(\epsilon^2)$ by (6), $\sum|c_\chi|^2\ll1$ and
$\max|\beta_\xi|\ll N^{-1/2}$. The omitted terms give
$$
          \beta_\theta e(\theta't)
                       \sum_{H\chi\in\mathbb Z}c_\chi e(\chi t).
$$
The last sum equals $\mathbb E_r\widetilde W+O(N^{-1+o(1)})$
by geometric summation, hence equals $\mu_W+o_{L^2(t)}(1)$
by Poisson and the approximation. Summing over $\theta$
and combining start intervals proves (7).

Finally the argument in §4 gives squared norm
$O(\epsilon/D+\epsilon^2)+o(1)$ for $(W Z)^{[D]}$ on $t,r$,
so its row transform satisfies the same bound on
$\mathcal H$. Apply §2's isolated-hit decomposition and (7)
to each of the $D$ shifts and average, losing $o(1)$
from translating $e(\theta't)$ by bounded shifts.
For each list in (2) the expected squared error summed over
$\mathcal H$ is therefore bounded by
$$
         O(\epsilon/D+\epsilon/K)+O_K(\epsilon^2)+o(1)
$$
plus $O(\mathbb E_t V_0(t))$ only in the second case.
Since $\#\mathcal F_{K_0}\asymp_{K_0}\epsilon N$, choose
$D,K$ large, then $\epsilon$ small, then the variance
threshold small. Markov proves (2).
