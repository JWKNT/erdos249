# Matching prime harmonics at each fixed start

Consider the two complementary sums of
[Prime Resonance](paired-intact-prime-resonance.md)
at any trial of
[Fixed Resonance](paired-intact-fixed-resonance.md).
If the complete list nearly agrees with the omission up
to a rotation, many of the large coefficients of these
sums must match. Their frequencies are opposite and their
products have positive real part after applying the same
rotation. This holds at each single start, both on the
original grid and on the selected prime fractions.

## 1. Statement and marked averages

Use exactly the notation and settings of Fixed Resonance §1.
Write
$$
 \begin{aligned}
 b&=f_A,\quad g=f_C,\quad f=bg=f_V,\quad w=w_V,\\
 V_0&=1-|\mathbb E_r f\bar w|^2,\quad
 \rho=\exp(-1/(8\ln2)),\quad Y=X2^{-L}.
 \end{aligned}
$$
Let $\zeta$ be any unit with
$\mathbb E_r |f-\zeta w|^2\le 2V_0$, for instance the
direction of $\mathbb E_r f\bar w$ when nonzero.

**Theorem.** Fix $\epsilon>0$ sufficiently small. At
every trial with $V_0\le c_\epsilon$ for a sufficiently
small fixed $c_\epsilon>0$, each of $\mathcal F,\mathcal B$
in Fixed Resonance with sufficiently large fixed $K,K'$
contains $\gg_\epsilon N$ frequencies $\theta$ such that
$$
 \begin{aligned}
 \Re(\bar\zeta F_b(-\theta)F_g(\theta))&\gg_\epsilon 1/N,\\
 \min(|F_b(-\theta)|,|F_g(\theta)|)&\gg_\epsilon N^{-1/2},\\
 \max_{\pm,W\in\{A,C,V\}}|F_{w_W}(\pm\theta)|
                         &\le N^{-3/4}.
 \end{aligned}
$$
This leaves open whether the required matching occurs.
The proof uses the original odd pairing and frequency one.
The main new estimate is cancellation of the marked
cofactor phase over the first $.54m$ slots, restricted to
cofactors with a prime factor above $X^{.2}$.

See also [Prime Profile](paired-intact-prime-profile.md)
for individual coefficient estimates averaged over starts.

### The marks

Use all four columns $\sigma\in\{0,h,G,h+G\}$ with signs
$\varepsilon_\sigma$. Write $J=\lfloor.6m\rfloor$,
$J_1=\lfloor.54m\rfloor$. For
$y=t+\sigma+s$, $p\mid y+Hr$, $1\le s\le J$, put
$$
 z=(y+Hr)/p,\quad B_{ps\sigma}=e(\varepsilon_\sigma 2^{-s}\varphi(z)),
 \quad \lambda=4J\sum_{p\in\mathcal P'}1/p\asymp\epsilon .
$$
Denote $\lambda^{-1}\mathbb E_r\sum_{p,s,\sigma}
\mathbf1_{p\mid y+Hr}$ applied to a quantity by
$\mathbb E_*$, using the test exclusions $\mathcal P'$
of Fixed Resonance §5. We have $\mathbb E_*1=1+o(1)$.
Let $\mathcal G$ be the event
$$
                  s\le J_1,\qquad P^+(z)>X^{.2}.
$$
We claim
$$
 \begin{aligned}
 \mathbb E_*\mathbf1_{\mathcal G^c}&\le .2+o(1),\\
 \mathbb E_*\mathbf1_{\mathcal G^c}|w-1|^2
                         &\le .2\cdot2(1-\rho)+o(1),\\
 \mathbb E_*\mathbf1_{\mathcal G} B_{ps\sigma} W&=o(1)
                   \qquad(W=1,w,\bar w).
 \end{aligned}                                                  \tag{1}
$$

Approximate $w$ in marked mean absolute error $o(1)$
by retaining only hits at the omitted labels with primes
$P<\ell\le Y2^{-j}$ at slots $L+j$. Indeed in the
Euler formula of Fixed Resonance §3 the discarded prime
hits through $3m$ omitted slots cost in conditional mean
$$
 \ll\sum_{P<\ell\le Y}1/\ell+Y\sum_{\ell>Y}1/\ell^2
            +Y(QB/N+1/Q+1/p_*)=o(1)
$$
over primes. A hit at $\ell$ costs $O(Y2^{-j}/\ell)$
and has probability at most $1/\ell+O(Q/N)$ under a
selected $p$ except at $p$ itself and the step prime $p_*$,
which have been counted separately. The later slots
and the divisor-one endpoints cost $o(1)$ as well.
The resulting list is a function of $r\bmod D_0$ for
$D_0=\prod_{P<\ell\le Y}\ell$ over primes, after freezing
the real coefficients as in Fixed Resonance §3.

In any of (1), up to arbitrarily small error this function
or the squared distance from 1 can be replaced by an expansion
into residue classes $r\equiv r_0\bmod D$ with coefficients
$c(D,r_0)$ such that
$$
       (D,H)=1,\qquad D\le m^{O(1)},\qquad
                 \sum_{D,r_0}|c(D,r_0)|/D=O(1).
$$
Indeed use the mixed differences of Fixed Resonance §3 with
a sufficiently large **fixed** degree cutoff. The sum of
local hit probabilities is bounded since
$\sum_{P<\ell\le Y}\ln(Y/\ell)/\ell=O(1)$ over primes.
Thus the expected absolute error is bounded by
$O(C^k/k!)+o(1)$ at cutoff $k$, uniformly under any fixed
mark, by CRT since the products at this degree are polynomial.
The same counting applies to the absolute coefficient sum
displayed above.

For the first two bounds of (1) condition on $p,\sigma,s$
and the hit. Exclude slots with $\ln(y,H)>\sqrt m$ as in
Fixed Resonance §1. On any class in the expansion,
the variable $z$ runs on one progression of stride $HD$
and length $X^{.4+o(1)}$. For fixed small $\delta>0$ put
$$
 S(z)=\sum_{\ell\le X^{.2-\delta}}
               \nu_\ell(z)\ln\ell/\ln X
$$
over primes. Its mean and variance on this progression are
$.2-\delta+o(1)$ and $(.2-\delta)^2/2+o(1)$ respectively.
Indeed the primes dividing $HD$ contribute $o(1)$ to the
mean by the fixed part $(y+Hr_0,HD)\le e^{O(\sqrt m)}$
and geometric tails. Higher powers of the other primes
contribute $o(1)$ as in Fixed Resonance §2. The whole sum
is bounded. For the remaining first powers use CRT for
pairs at total rounding cost $X^{-2\delta+o(1)}$ and
partial summation with Mertens.

Under the single hit but before conditioning on the
expansion, the probability of a factor in
$(X^{.2-\delta},X^{.2}]$ is $O(\delta)+o(1)$ by the same
count. Outside this event $P^+(z)\le X^{.2}$ implies
$S(z)=.6+o(1)$.
Majorize this indicator off the exception by
$(1+o(1))(S-.15)^2/.45^2$. Its quadratic part has
mean $1/9+O(\delta)+o(1)$ on every class of the expansion.
Thus against weight 1 or $|w-1|^2$ this bound is multiplied
by the corresponding hit mean, which is $1$ or
$2(1-\rho)+o(1)$ by Prime Resonance (3). Here apply the
signed expansion to the weight **after** using the
nonnegative quadratic majorant. Let the expansion error
and $\delta$ tend to zero. Since $J_1/J\to .9$ this gives
both first bounds of (1).

## 2. A common progression for the largest prime

For the last bound of (1), fix one column and one class
$r_0\bmod D$ occurring in the expansion. Write
$M=HD$. We prove uniformly in this choice
$$
 \sum_{s\le J_1}\sum_{p\in\mathcal P'}
   \sum_{\substack{N\le r<2N,\ r\equiv r_0\bmod D\\
                 p\mid y+Hr,\ P^+(z)>X^{.2}}}
    e(\varepsilon_\sigma 2^{-s}\varphi(z))=o(mN\sqrt N/(QD)).
                                                               \tag{2}
$$
Here $Q=m\sqrt N+O(1)$ and $\#\mathcal P'\asymp_\epsilon\sqrt N$.
Take a fixed small $\eta>0$, say below $.0001$, and a
fixed large $C$. Discard $s<\eta m$, the slots
$|s/m-\gamma|\le\eta$, and those with
$\ln(y,H)>C B$, at relative cost $O(\eta+1/C)$ by
Fixed Resonance §1 and counting in the given residue.
On the remaining slots
$$
           g_s=(y+Hr_0,M)\le m^{O(1)} .
$$
Discard also $X^{.2}<P^+(z)\le X^{.2+\eta}$ at relative
cost $O(\eta)+o(1)$ by Mertens on each progression in $z$.
Put $q=P^+(z)>X^{.2+\eta}$ and write
$$
                         z=g_s d q.
$$
The square case $q\mid d$ costs $o(1)$ relatively.
Indeed then $q\ll X^{.3}$, so the count on each
progression summed over these $q$ is negligible by counting
multiples of $q^2$. We may therefore enforce $q>P^+(d)$.

We can discard $d<X^\eta$ at relative cost $O(\eta)+o(1)$.
At fixed $p,s$ and $d$ the prime $q$ must lie on an
interval of length $HN/(p g_s d)$ in one unit class
modulo $M/g_s$ since $(d,M/g_s)=1$ is necessary.
Brun–Titchmarsh bounds its count by
$$
    \ll \frac{N}{pDmd} \frac{M/g_s}{\varphi(M/g_s)} .
$$
Summing over admissible $d\le X^\eta$ costs
$O(\eta m\varphi(M/g_s)/(M/g_s))$ in the harmonic sum.
Indeed with $v=1+1/(\eta\ln X)$ its upper bound is
$e\zeta(v)\prod_{\ell\mid M/g_s}(1-\ell^{-v})$ over primes.
The product is $(1+o(1))\varphi(M/g_s)/(M/g_s)$ since
$\sum_{\ell\mid M}(\ln\ell)/\ell\ll B$.

Split by dyadic $g_s\asymp G_0$, then $d\asymp R$ and
$q\asymp U$. Take $\beta=\log_X R$, $\theta=\log_X U$,
so that
$$
 \beta+\theta=.6+o(1),\quad
 \theta\ge.2+\eta-o(1),\quad\beta\ge\eta-o(1).
$$
In each such box the equality $p g_s d q=y+Hr$ is equivalent to
$$
 p d q\equiv (y+H r_0)/g_s\bmod M/g_s,\qquad
                 y+HN\le p g_s d q< y+2HN .
$$
Fix $d$. Partition the $q$ interval, including the lower
bound $q>P^+(d)$, into $\ll1/(\tau\kappa)$ intervals of
length at most $\tau\kappa U$, for a small fixed $\kappa>0$.
Replace $q$ in just the inequalities on the product by
a representative of its interval. This costs $O(\kappa)+o(1)$
in relative terms summed over all boxes, by counting
original $p$ hits on the given class $r\bmod D$ in the
enlarged strips of width $O(\kappa N)$ at the ends.
Now for $q$ in one interval and a fixed class $q\bmod M$,
the number $a_s$ of admissible primes $p$ depends only on
$s$ and these fixed data. It is bounded by
$$
      L_0\ll B\tau Q G_0/(m M)
$$
by Brun–Titchmarsh in an interval of length $O(\tau Q)$
on one unit class modulo $M/g_s$. We used
$M/\varphi(M)\ll B$ here by Mertens. We must bound
$$
    \sum_{\substack{q\ \mathrm{prime}\\\text{interval and class}}}
      \sum_s a_s\,e(\varepsilon_\sigma 2^{-s}(q-1)
                                       \varphi(g_s d)).
                                                               \tag{3}
$$
This is the point of removing $g_s$ first. Within the
dyadic ranges the common variable $q$ now lies on the
same progression for all slots, even when the original
$y$ have different gcds with $H$.

## 3. A fourth moment on that progression

Extend each interval if needed to length $\tau\kappa U$
for upper bounds. Its progression has length
$R_1\asymp \tau\kappa U/M=X^{\theta-.2+o(1)}$ and contains
$O_\eta(BR_1/m)$ primes by Brun–Titchmarsh if the
fixed class is a unit. Ignore other classes, since $q>M$.
We show that except on $o(Rm^{-10})$ integers $d$ in the
box, the absolute value of (3) is
$$
              \ll_{\eta,C,\kappa}
                     B^{O(1)} R_1 L_0 m^{-1/4}.                \tag{4}
$$
Partition the selected slots into $O(B)$
groups by first taking windows of length $\eta m/100$,
then classes modulo $\lceil C_1 B\rceil$ within each,
for a sufficiently large constant $C_1$ depending on
the polynomial bounds for $D$ and $g_s$.
Write
$$
             \varphi(g_s d)=k_s\varphi(d),
             \qquad k_s\in\mathbb Z,\quad 1\le k_s\le g_s .
$$
For each group expand the fourth absolute moment of the
inner sum over all integers $q$ in the extended interval
with the fixed class. The paired terms contribute
$O(R_1 L_0^4 m^2)$. In every other term the frequency
on this progression is, up to sign,
$$
             M K\varphi(d)/2^u,\qquad
         0<|K|\le X^{\eta/100+o(1)},\quad \nu_2(K)=O(B),
$$
where $u$ is the largest index remaining after canceling
opposite equal slots and $K$ is an integer.
Indeed at this largest slot the coefficient is one
of $\pm k_u,\pm 2k_u$. All smaller slots give multiples
of $2^{\lceil C_1 B\rceil}$ after putting over denominator
$2^u$. Thus the displayed valuation and nonvanishing
hold by choosing $C_1$ large enough. There are only
$m^{O(1)}$ possibilities for $u,K$ even allowing all
the polynomially bounded $k_s$ at the four slots.
Put $\Delta=X^{-(\theta-.2)+\eta/10}$. We claim
$$
                       \|MK\varphi(d)/2^u\|>\Delta              \tag{5}
$$
outside the stated exceptional count. To see this first
count integers $n\le 2R$ replacing $\varphi(d)$ by $n$.
If $u/m\le\gamma-\eta$ then the reduced denominator
$A_0$ lies between $2^u m^{-O(1)}$ and $2^u$.
Thus the count is $O((1+R/A_0)(1+A_0\Delta))=O(RX^{-c})$
for some $c>0$ depending on $\eta$. Here
$A_0\Delta/R\le X^{\gamma-.4+\eta/10+o(1)}$ and
$u\ge\eta m$. If $u/m\ge\gamma+\eta$, counting on
monotone intervals instead gives
$$
          O\big((1+R M|K|/2^u)(1+2^u\Delta/(M|K|))\big)
                                                  =O(RX^{-c}).
$$
Indeed $M|K|/2^u\le X^{-\eta/2}$ and
$2^u\Delta/(RM)\le X^{.54-.4-\gamma+\eta/10+o(1)}$.

Outside the exceptional $d$ with $\Omega(d)>B^2$ each
$\varphi(d)$ has $X^{o(1)}$ preimages. Indeed fix the
ordered list of exponents of primes in $d$, with length
and entries at most $B^2$. Allocate the factors of
$\varphi(d)$ among the corresponding $\ell^{a-1}(\ell-1)$,
each of which determines $\ell$ given $a$. The primes
$\le\sqrt m$ in $\varphi(d)$ have at most
$(2m)^{O(\sqrt m B^2)}$ allocations of their exponents.
The larger primes have total multiplicity $O(m/B)$
and at most $(B^2)^{O(m/B)}$ allocations. Together with
the exponent lists this gives the assertion.
The exception count is $\ll R\exp(-c'B^2)$ by summing
$(3/2)^{\Omega(d)}/d$ through $5X$, whose Euler product
is $e^{O(B)}$. Hence a union bound proves (5).
Now each unpaired term contributes
$O(L_0^4/\Delta)=o(m^{-10}R_1L_0^4)$ by the geometric
bound. Thus the fourth moment per group is
$O(R_1 L_0^4 m^2)$. Hölder with the prime count and
summation over the groups gives (4).

For the exceptional $d$ use the trivial bound
$O(R_1 m L_0)$ in (3). Sum (4) and this error over
the progression classes and intervals, where the
sum of the $R_1$ is $O(U)$. Each dyadic box now costs
$$
      \ll B^{O(1)} R U \frac{\tau QG_0}{M m^{5/4}}
             \ll B^{O(1)}\frac{N}{D m^{5/4}},
$$
since $R U Q G_0\asymp X$.
There are $O(m B)$ boxes since there are $O(B)$
choices of dyadic $G_0$. Sending $\kappa,\eta,1/C$
to zero proves (2). This completes (1).

## 4. The distances on the two actual parts

Put
$$
       D_b=\bar b-1,\qquad C_g=\bar\zeta g-w,
$$
where $\zeta$ is the same aligning unit as in Fixed Resonance
§7. Write $v_s=1$ for $s\le J_1$ and $v_s=1/4$ otherwise.
Use the test
$$
 T=\sum_{p\in\mathcal P',\sigma,1\le s\le J}
           v_s(1/p-\mathbf1_{p\mid y+Hr}).
$$
Define
$$
     d_v=\mathbb E_* v_s(1-\Re B_{ps\sigma}),\qquad
     d=\mathbb E_* (1-\Re B_{ps\sigma}).
$$
By (1),
$$
 d_v\ge .8-o(1),\qquad d\le 4d_v-2.4+o(1),\qquad
 \mathbb E_* |w-1|^2|1-B_{ps\sigma}|^2\le .793+o(1).             \tag{6}
$$
The second bound uses $4v_s-1\ge3\mathbf1_\mathcal G$.
For the third, the product is
$2|w-1|^2(1-\Re B_{ps\sigma})$. On $\mathcal G$ the
mixed term cancels in mean by (1). The upper bound is
therefore $4(1-\rho)\cdot1.2+o(1)$ by Prime Resonance (3)
and the second bound of (1).
Consequently
$$
 \begin{aligned}
  \Re\mathbb E_r T D_b &= \lambda d_v + O(\epsilon^2)+o(1),\\
  \mathbb E_r |D_b|^2 &= 2\lambda d + O(\epsilon^2)+o(1),\\
  \mathbb E_r |D_b|^2|w-1|^2 &\le .793\lambda + O(\epsilon^2)+o(1).
 \end{aligned}                                                  \tag{7}
$$
Indeed the late part of $b$ after $J$ is $1+O(1/m)$ by
Prime Resonance (2). Fixed Resonance §5 gives
$O(\epsilon^2)+o(1)$ cost for all repeated or multiple
hits, including their first moment. Its proof works on
each column with any of the four marked addresses because
the testing prime exclusions cover all labels.
Excluded test primes alone have total probability $o(1)$.
On the remaining marked rows $b=B_{ps\sigma}+O(1/m)$.

Now $\mathbb E_r|C_g-wD_b|^2\le 2V_0$. Using
$|1-.75 w|^2=.0625+.75|1-w|^2$ gives
$$
 \mathbb E_r|D_b-.75 C_g|^2
    \le \lambda(.5 d_v+.29475)+O(\epsilon^2)+O(\sqrt{V_0})+o(1).
                                                               \tag{8}
$$
Here $.125d+.75\cdot.793\le .5 d_v-.3+.59475+o(1)$.

## 5. A test with separated frequencies

We claim a symmetric restricted test $T'$ with the following
properties. All terms are on $\mathcal F$ with distinct
frequencies separated by $L_1/N$, where $L_1$ can be an
arbitrarily large fixed constant. Individual coefficients are
$O(N^{-1/2})$. Their squared sum is at most
$(.90625+o(1))\lambda$, and $\|T-T'\|_2$ can be made
arbitrarily small compared to $\sqrt\lambda$ by choosing
fixed parameters then $\epsilon>0$ sufficiently small.

First smooth the weights $v_s$ by convolving with four
uniform probabilities on $1\le s\le\lfloor\delta m\rfloor$
for small fixed $\delta>0$, using zero outside the original
range. The change affects $O(\delta m)$ slots and has
squared row norm $O(\delta\lambda)+o(1)$ by the same
hit and collision bounds as for (7). The new weights
have squared sum at most the old squared sum. By Parseval
on each prime, since the marked labels are distinct modulo
that prime, the total squared coefficient sum is at most
$$
         \lambda\big(J_1/J+(1-J_1/J)/16\big)
                    =(.90625+o(1))\lambda.
$$
Coefficients satisfy Fixed Resonance (13) with constants
depending only on $\delta$ by the fourfold convolution
and $m/p\ll N^{-1/2}$.
For $1\le K\le 2m$ the number of **distinct** pairs in
$\mathcal F_K$ of Fixed Resonance §6 at distance $\le L_1/N$
is $O_{L_1}(\epsilon^2 K^2 N)$. Indeed in Prime
Resonance §5 the first prime has $O(\epsilon Q/m)$
choices. The determinant has $O_{L_1}(m^2)$ choices.
The second prime has $O(K^2\epsilon Q/m^3+X^{.385})$
choices, retaining the $\epsilon$ from the interval
length and one linear factor $K$ from each of the two
arc restrictions. The diagonal count is $O(\epsilon KN)$.
By the interval-maxima bound in Fixed Resonance §7,
discarding frequencies outside $\mathcal F_K$ costs
arbitrarily little in squared row norm compared to
$\lambda$ for sufficiently large fixed $K$. Indeed on any
dyadic band $\mathcal F_W\setminus\mathcal F_{W/2}$ the cost
is $O_{\delta}(\epsilon W^{-6})$. On the retained band
discard all those with a different neighbor at distance
$\le L_1/N$. Both the number of such frequencies and
their count of distinct close pairs are $O_{K,L_1}(\epsilon^2 N)$,
so the discarded squared norm is $O_{\delta,K,L_1}(\epsilon^2)$.
This proves the claim.

Let $\mathcal F'$ be the retained frequencies. By making
$L_1$ large, the operator from coefficients on $\mathcal F'$
to the corresponding sum of exponentials on the rows
has norm at most $1.001$ in mean square norm on rows and
counting $\ell^2$ on coefficients. Indeed majorize the row
interval by convolving an enlargement by $\lceil aN\rceil$
on each side with the uniform kernel of that radius.
The resulting Gram majorant has diagonal entries
$\le1+3a$ and sum of absolute off-diagonal entries in
each row $O_a(L_1^{-2})$, by the two geometric bounds and
separation. Take $a$ small and then $L_1$ large.
The same norm bound holds for the adjoint.

## 6. Extracting positive products

Now
$$
 \Re\mathbb E_r T'D_b -
    1.001 \sqrt{(.90625+o(1))\lambda}\,\|D_b-.75 C_g\|_2
                                                   >.001\lambda .
                                                               \tag{9}
$$
Indeed use (7), (8), first choosing the test errors and
$\epsilon$ small and then $V_0$ sufficiently small. For
$d_v\ge .8$ we have
$$
  d_v -1.001\sqrt{.90625(.5d_v+.29475)}>.004
$$
by monotonicity and evaluation at $.8$.
Put
$$
          \Delta_\theta=(|F_{D_b}(\theta)|
                       -|F_{D_b-.75 C_g}(\theta)|)_+ .
$$
In expanding the first term of (9), use
$|F_{D_b}|\le |F_{D_b-.75 C_g}|+\Delta_\theta$.
The first contribution costs at most the subtracted
term of (9) by the adjoint bound from §5 and Cauchy.
As the coefficients of $T'$ are $O(N^{-1/2})$, we obtain
$$
                  \sum_{\theta\in\mathcal F'}\Delta_\theta
                                             \gg_\epsilon\sqrt N .
$$
The same lower bound holds on $\mathcal B$. Insert the
row taper from Prime Resonance §7 in $\mathbb E_r T'D_b$
at cost below $.0002\lambda$ by Cauchy and $|D_b|\le2$.
The tapered test has norm at most
$1.001\sqrt{(.90625+o(1))\lambda}$, maximal grid coefficient
$O_\epsilon(N^{-1/2})$ and norm outside $\mathcal B$
as small as needed by choosing $K'$ large. Apply the
same inequality on the grid, using Parseval and Cauchy
to absorb the omitted grid entries at cost below
$.0002\lambda$.

By Prime Resonance §7 applied also to the constant list,
replacing $F_{D_b}$ by $u=\overline{F_b(-\theta)}$ and
$F_{C_g}$ by $v=\bar\zeta F_g(\theta)$ changes either
sum by at most $N^{o(1)}$, by Lipschitz continuity.
The resulting quantities
$$
         \Delta'_\theta=(|u|-|u-.75v|)_+
                         \le\min(|u|,.75|v|)
$$
have bounded sum of squares by §5 or Parseval.
The three omissions have absolute coefficient sums
at most $N^{o(1)}$ on either of these symmetric sets.
Discarding the $N^{3/4+o(1)}$ possible frequencies
with a large omission at either sign thus costs
$o(\sqrt N)$ by Cauchy. Both sets have $O(N)$
elements, so another Cauchy application gives
$\gg_\epsilon N$ remaining entries with
$\Delta'_\theta\gg_\epsilon N^{-1/2}$.
Since
$$
    1.5\Re(\bar u v)=|u|^2+.75^2|v|^2-|u-.75v|^2
                                      \ge(\Delta'_\theta)^2
$$
at these entries, the theorem follows.
