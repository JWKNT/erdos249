# Large even–odd discrepancies from a product of primes

The [smooth-class estimate](paired-smooth-means.md) bounds differences
of unnormalized sums of the omitted phases by $X^{o(1)}$. One might
hope for a bound polynomial in the bit length $m$. Here we show that
**even modulus two** can give discrepancies greater than every such
polynomial. We also obtain an unconditional alternative for the actual
lists and the low cosine readings. The new lower bound is compatible
with $X^{o(1)}$.

## 1. Statements

Use the [disjoint progression](paired-disjoint.md#1-the-statistic)
with its original strict odd pair and [controlled gap](paired-gap-primes.md).
The extra gap condition we need is that the primes $(\ln m)^4<p\le m^2$
dividing any one $G+j$, $|j|\le m$, number $O(\ln m)$.
The results are uniform in **every** admissible auxiliary prime $p_*$.
Write
$$
 \begin{aligned}
 B&=\ln m,\quad Y=X2^{-L},\quad k=\left\lfloor .005m/B\right\rfloor,
       \quad t=3n-3+j,\quad h_0=3H,\quad e(x)=\exp(2\pi i x),\\
 A_t(r)&=e(D_L(2r)),\qquad U_t(r)=e(D_L(2r)-D_\infty(2r)).
 \end{aligned}
$$
In particular $\ln(Y/m)=\sqrt B/4+O(1)$, and $k/\sqrt m\to\infty$.
Let $I$ be the usual consecutive interval of $t$. For a sequence $f$
on $N\le r<2N$ put
$$
       \mathcal D(f)=\max_{1\le l\le N}
                  \left|\sum_{r=N}^{N+l-1}(-1)^r f(r)\right|.
$$
Requiring even $l$ changes the maximum by at most one for the phases
we use.

**Theorem.** There is an absolute $c>0$ with the following properties
at every sufficiently large scale.

1. For $X^{1-o(1)}$ starts $t\in I$, $\mathcal D(U_t)\ge\exp(ck)$.
   The same conclusion holds for the finite proper-divisor phase
   $e(D_L(2r)-D_{L+3m}(2r))$.
2. Either $\mathcal D(A_t)\ge\exp(ck)$ for $X^{1-o(1)}$ starts, or for
   each reference $i$ there are at least $X^{.992}$ starts in $I$ with
   $C_i\le .8$.
3. Under rationality the first alternative in part 2 holds eventually
   and the second is impossible. Both the lower bound and the
   $X^{o(1)}$ upper bound then concern the actual length-$L$ lists.

The key arithmetic point is the presence of a Fourier coefficient
at a rational frequency very close to $1/2$. Dividing by the distance
to $1/2$ cancels its denominator. The remaining numerator contains
a product of $k$ local factors. We handle the interaction of primes
on the same slot before taking the product lower bound.

## 2. A Fourier coefficient close to the alternating frequency

Choose $k$ distinct primes from
$$
             [Y/40,(1+\eta)Y/40],
$$
where $\eta>0$ is a small fixed constant. Write $\mathcal P$ for
these primes, $d$ for their product and $\alpha=(d+a)/(2d)$,
where $a$ will be a positive odd integer at most $\exp(.05k)$,
coprime to $d$. Thus $d=X^{.005/\ln2+o(1)}$. The primes exceed $P=m/10$ and are smaller
than $p_*$ for large $m$. We require no prime selected to divide
a difference of two distinct positions
$$
        u h_0+vG+h,\quad u,v\in\{0,1\},\quad 1\le h\le H_1,
$$
where $H_1$ is a large fixed integer. Differences are nonzero by
$p_*\nmid G+j$ for $|j|\le3m$ and the size of $G,h_0$. Their
product has log size $O_{H_1}(m)$, so the prime number theorem
leaves $\gg_\eta Y/\ln Y$ choices, more than enough.

We show that for $X^{1-o(1)}$ starts in $2.57X\le t\le2.62X$,
$$
          d\left|\mathbb E_{N\le r<2N} U_t(r)e(-\alpha r)\right|
                             \ge\exp(.2k)                       \tag{1}
$$
for a suitable $a$ depending on $t$. Partial summation with $e(-ar/(2d))$
bounds the left side by $(d/N+\pi a)\mathcal D(U_t)$, so this suffices
for part 1. Truncating the omitted sum to $3m$ slots changes a
single phase by $O(Y2^{-3m})$, by $V(a)\le a$.

Use slots $s=(u,v,h)$, $1\le h\le3m$, and write
$$
 \begin{aligned}
 a_s(r)&=t+2h_0 r+u h_0+vG+L+h,\quad x=t/X,\\
 F_s&=\prod_{p\mid 2h_0,\ p\mid a_s(0)}(1-1/p),\\
 c_s&=(-1)^{u+v}Y2^{-h}(x+vG/X) F_s .
 \end{aligned}
$$
All prime products use distinct primes. For $p\le4X$ not dividing
$2h_0$, let $I_{p,s}(y)=\mathbf1_{p\mid a_s(y)}$ and sample
$y_p\bmod p$ independently and uniformly. Define
$$
 \mathcal U=e\left(-\sum_s c_s
           \left(1-\prod_p(1-I_{p,s}(y_p)/p)\right)\right),
 \qquad
 \chi_p(y)=e\left(-\frac{a\overline{2d/p}\,y}{p}\right)
                 \quad(p\mid d),
$$
with the inverse taken modulo $p$. Then $e(-\alpha r)=
\prod_{p\mid d}\chi_p(r)$ by the Chinese remainder theorem.
We will use
$$
 d\,\mathbb E_r U_t(r)e(-\alpha r)
        =d\,\mathbb E\left[\mathcal U\prod_{p\mid d}\chi_p(y_p)\right]
                                   +o(1).                        \tag{2}
$$

Indeed use the [sieve identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
and replace $a_s(r)/X$ by $x+vG/X$ in linear factors, keeping all
divisibility tests unchanged. The cost per phase is
$O(Y(NH+m)/X)=X^{-.055\ldots+o(1)}$. The $\chi$ term of the sieve
identity and the difference between $F_P$ and $F_s$ cancel in $u$.
The resulting expression is exactly $\mathcal U$ evaluated at
$y_p=r\bmod p$. On each class modulo $d$ absorb the selected
prime factors into the coefficients. The remaining primes are
coprime to $d$, so the [stopped expansion and its coefficient bound](paired-smooth-means.md#3-a-finite-expansion-with-a-stopping-rule)
give error $X^{o(1)}$ in each **unnormalized** class sum against
the corresponding conditional model mean times $N/d$. Indeed we
have just removed primes from that expansion and decreased the
coefficient bounds, with zero variation in $r$. The total error
in (2) is therefore
$$
 O(dY2^{-3m}+dY(NH+m)/X)+d^2X^{o(1)}/N=o(1).
$$
The same reasoning without the character and the
[omitted-prime estimate](paired-poisson.md#1-statements) give
$\mathbb E\mathcal U=\rho+o(1)$, $\rho=\exp(-1/(8\ln 2))$.

## 3. Choice of the small prime factors

Fix a sufficiently small constant $\varepsilon>0$. On a proportion $X^{-o(1)}$
of residue classes of $t\bmod \Pi p_*$ we have
$$
 F_{u,0,1}\ge1-\varepsilon,\qquad
 F_{u,v,h}\le\varepsilon\quad ((v,h)\ne(0,1),\ 1\le h\le H_1).     \tag{3}
$$
These factors do not depend on $u$. To see this, exclude primes
through a sufficiently large fixed bound $Z_0$ from $t+L+1$.
For each of the other finitely many slots $(v,h)$ take a disjoint
batch of primes $B^4<q\le B^{C_0}$ avoiding $vG+h-1$, and
prescribe $q\mid t+vG+L+h$.
Choose the fixed $C_0$ sufficiently large that the batches can each
have reciprocal sum at least $\ln(1/\varepsilon)$. Indeed the total
reciprocal sum tends to $\ln(C_0/4)$ by Mertens' theorem, and the
controlled gap condition excludes only $O_{H_1}(B)$ primes. For large
$m$ all these primes lie below $P$. Their product is
$\exp(O(B^{C_0}))=X^{o(1)}$, so imposing the conditions costs at most
that factor. At the remaining primes the expected sum of reciprocal
prime divisors of $t+L+1$ is at most $\sum_{q>Z_0}q^{-2}$.
Taking $Z_0$ large enough proves (3) by Markov's inequality and
$1-\prod(1-a_i)\le\sum a_i$ for $0\le a_i\le1$.

## 4. Simultaneously large local factors

For a prime $p\in\mathcal P$ write
$$
         S_p=\sum_{y\bmod p}\chi_p(y)
                   e\left(-\sum_s c_s I_{p,s}(y)/p\right).
$$
We claim that for $X^{1-o(1)}$ starts as in (1) we can choose $a$ as in Section 2 with
$$
       \sum_{p\mid d}\ln |S_p|\ge .3 k,\qquad
       \min_{p\mid d}|S_p|\gg 1/B.              \tag{4}
$$
Fix one class in (3). Remove the common unit factor
$\chi_p(y_0)$ from $S_p$, where $y_0$ is the root for $(0,0,1)$.
Writing $y=y_0+v'$ makes every divisibility condition independent
of $t$. The resulting function $s_p(x)$ is defined for real
$x\in J=[2.573,2.577]$, since only the $c_s$ now vary.

For $\psi=20x$ one has, for some $|\zeta_p|=1$,
$$
  s_p(x)=g_{\zeta_p}(\psi)+O_{C^2}(\varepsilon+\eta+2^{-H_1}),
  \qquad g_\zeta(\psi)=(e(-\psi)-1)(1-\zeta e(\psi)).            \tag{5}
$$
Here the error includes the first two derivatives in $x$.
Indeed the character sums to zero. The two distinguished slots
have distinct roots separated by $-\overline 2\bmod p$. Their
contribution after subtracting one in the exponential is
$e(-w)-1+\zeta_p(e(w)-1)$, where
$w=Y x F_{0,0,1}/(2p)$ and $\zeta_p=\chi_p(-\overline 2)$.
We have $w=\psi+O_{C^2}(\eta+\varepsilon)$. The sum over all other
slots of the sizes and first derivatives of $c_s/p$ is
$O(\varepsilon+2^{-H_1})$. Each slot occurs at just one residue,
so summing these bounds also controls collisions with later slots,
by the product rule and the bounded sum of the derivatives of all
slot phases. This gives (5).

For the next argument allow $a$ to vary modulo each $p$ independently,
including residue zero. In defining $S_p$ subtract one from the
exponential inside the sum, which only changes the value at the zero
residue of $a$. Thus (5) holds for every residue. The number $\zeta_p$
runs through all $p$th roots of unity. For $x\in J$ the first factor
of $g_\zeta(20x)$ has modulus at least $1.98$. Wherever the product
has small modulus the derivative in $x$ is therefore bounded away from
zero uniformly. This is still true for the perturbation in (5).
By the uniform second derivative bound, subdividing $J$ into a fixed
number of sufficiently short intervals gives
$$
             \Pr_{x\in J}(|s_p(x)|<u)\ll u\qquad(0<u\le1)         \tag{6}
$$
uniformly for every choice of $a\bmod p$. Indeed on any interval
containing a point of small modulus a real projection of the derivative
is bounded below, by projecting onto its direction at that point.

Consequently the logarithms are uniformly integrable. Averaging over
$x\in J$ and uniform residues $a\bmod p$ gives
$$
                    \mathbb E_{x,a}\ln |s_p(x)|>.5 .             \tag{7}
$$
To check this, truncate the log from below first, using (6) for
both the product and its perturbation. For the truncated function,
the perturbation costs arbitrarily little by choosing $H_1$ large
and $\eta,\varepsilon$ small. The root-of-unity averages for the
unperturbed product converge to the integral over the unit circle,
uniformly in $x$ by continuity. That integral with the log truncated
from below is at least $\ln 1.98$, since
$\int_0^1\ln|1-e(v)|\,dv=0$. The latter follows by integrating the
power series of $\ln(1-r e(v))$ and letting $r\uparrow1$, using
integrability of the logarithmic singularity.

Let $\lambda=.05$, fix a sufficiently small constant $\kappa>0$,
and call $a\bmod p$ bad if $p\mid a$ or $|s_p(x)|<\kappa/B$.
Let $b_p(x)$ be the proportion of bad residues and set
$\ell_p=\max(\ln(\kappa/B),\ln|s_p(x)|)$. For every $x$ one has
$b_p(x)<.1$ eventually, since (5) then confines the bad roots other
than the excluded zero residue to a small arc. Moreover,
$$
        \mathbb E_x\sum_p b_p(x)\ll k\kappa/B+k/Y
$$
by (6), now summing over $\mathcal P$. By (7) and the bound
$\ell_p\le2$, a fixed positive proportion of $x$ have
$\sum_p\mathbb E_a\ell_p\ge.4k$. Choosing $\kappa$ small enough
and using Markov's inequality, a fixed positive proportion have
this property together with
$$
              b_{\rm tot}=\sum_p b_p(x)\le \lambda k/(1000B).
$$

For such $x$, under independent residues the event of no bad
residues has probability at least $\exp(-2b_{\rm tot})$.
Conditioning on this event only raises the expected sum of the
$\ell_p$, apart from a possible loss $O(k\ln B/Y)$ due to
excluding zero. We transfer both the probability and the integral
of $\sum\ell_p$ on this event to odd $1\le a\le\exp(\lambda k)$.

In detail, truncate inclusion-exclusion before degree
$R=\lfloor\lambda k/(3B)\rfloor$. At a point with $v$ bad entries
the error is bounded by $\binom vR$, whose independent mean is
at most $(e b_{\rm tot}/R)^R$, with $e$ here Euler's number.
The Chinese remainder theorem gives total rounding error for
these terms including degree $R$ of
$$
         O\left(e^{-\lambda k}\sum_{j\le R}(kY)^j\right)
                       \le e^{-\lambda k/4}
$$
for large $m$, since each prescribed combination of residues
at odd primes has probability error $O(e^{-\lambda k})$.
Multiplying by a specified $\ell_p$ costs at most $O(Y\ln B)$
in the rounding estimate by recording one additional residue, and
$O(\ln B)$ in the binomial error by its uniform bound. Even after
summing over the $k$ marks all errors are $o(\exp(-2b_{\rm tot}))$,
since $R\gg k/B$ and $b_{\rm tot}/R\le .004$ eventually.
Thus there exists an actual odd $a$ in range avoiding all bad
residues and giving a sum of logs at least $.35k$.

Finally round $x$ to the nearest $t/X$ in $J$ from the fixed
class modulo $\Pi p_*$. The mesh is $X^{-.855\ldots+o(1)}$.
By (5) the first derivatives are bounded, so this loses $o(1)$
in the sum of logs and preserves the lower bounds on all moduli
up to a factor two. The positive measure of eligible $x$ yields
$\gg X/(\Pi p_*)$ distinct grid points per class. Summing over (3)
proves (4).

## 5. Interactions among the selected primes

Fix parameters satisfying (4), in particular $|S_p|\ge c/B$ and
$\prod_{p\mid d}|S_p|\ge\exp(.3k)$. For a vector $\tau$ indexed by the
slots, define the unnormalized sum over selected residues
$$
 \mathcal T(\tau)=
 \sum_{(y_p\bmod p)_{p\in\mathcal P}}
 \left(\prod_{p\in\mathcal P}\chi_p(y_p)\right)
 e\left(-\sum_s c_s\tau_s
              \left(1-\prod_{p\in\mathcal P}(1-I_{p,s}(y_p)/p)\right)\right).
$$
The vector $\mathbf 1$ has every entry one. We first prove
$$
               |\mathcal T(\mathbf 1)|\ge\exp(.3k-o(k)).
$$
The difficulty is that even after summing over the residues of each
prime, interactions on a common slot can have a large total cost.
We will bound their contribution to the logarithm.

The following argument also works for complex $\tau$ with
$$
          \sum_{s=(u,v,h)}2^{-h}|\tau_s-1|\le c_0/B
$$
for a sufficiently small fixed $c_0>0$. Define
$$
 W_p(y;\tau)=\chi_p(y)e\left(-\sum_s c_s\tau_s I_{p,s}(y)/p\right),
 \qquad S_p(\tau)=\sum_{y\bmod p}W_p(y;\tau).
$$
Thus $S_p(\mathbf1)=S_p$. Since $|c_s|\ll Y2^{-h}$ and $p\asymp Y$,
each $|W_p(y;\tau)|$ is bounded by two eventually. Also
$$
 |S_p(\tau)-S_p|\ll\sum_s2^{-h}|\tau_s-1|.
$$
Indeed use the integral of the derivative along the segment from
$\mathbf1$ to $\tau$ and $\sum_{y\bmod p} I_{p,s}(y)=1$ for each slot.
Taking $c_0$ small enough makes the change at most $|S_p|/2$.

Expand the exponent of $\mathcal T$. The terms of degree one in the
indicators have been included in $W_p$. For each subset
$J\subseteq\mathcal P$ of size $j\ge2$ and slot $s$, the remaining product has
a factor
$$
   1+b_{J,s}(\tau)\prod_{p\in J}I_{p,s}(y_p),\qquad
   b_{J,s}(\tau)=e\left(\frac{(-1)^j c_s\tau_s}{\prod_{p\in J}p}\right)-1 .
$$
There is an absolute $C$ such that
$$
                   \sum_s|b_{J,s}(\tau)|\le C^j Y^{1-j}.
$$
In fact $\sum_s|c_s\tau_s|\ll Y$ and each argument of $e$ is
uniformly small. Both this estimate and the bounds on $W_p$ and
$|S_p(\tau)-S_p|$ hold also for all real $0\le\tau_s\le1$, though
the lower bound on $|S_p(\tau)|$ then need not hold.

### Connected subsets

Normalize the factor at each vertex $p$ by $S_p(\tau)$ and expand
the remaining product. A term selects a set of pairs $(J,s)$,
regarded as edges $J$ with slot labels $s$ on the prime vertices.
Two intersecting edges belong to the same component, and we take
the transitive closure of this rule. Different components use
disjoint variables, so their normalized sums multiply. An isolated
vertex contributes one.

Let $z_\tau(A)$ be the normalized sum from connected edge sets
with union exactly $A\subseteq\mathcal P$, $l=|A|\ge2$, using
only the vertices in $A$. For a fixed edge set, each participating
vertex has its residue specified by any incident edge. Inconsistent
specifications give zero. Hence the sum over the residues costs at
most $(C_1B)^l$ times the product of the $|b_{J,s}(\tau)|$, since
each normalized vertex weight is $O(B)$. In particular there is no
factor $p$ for the number of possible residues.

Connectivity implies $\sum_{(J,s)}(|J|-1)\ge l-1$, since an edge
can merge at most $|J|$ components. Insert the majorant
$u^{\sum(|J|-1)-(l-1)}$ with $u=Y/l>1$ and then allow all subsets of
the possible labelled edges on $A$. The product bound $1+x\le e^x$
for $x\ge0$ gives
$$
 \begin{aligned}
 |z_\tau(A)|
 &\le (C_1B)^l u^{1-l}
       \exp\left(\sum_{j=2}^l\binom lj C^j Y^{1-j}u^{j-1}\right)\\
 &\le (C_2 B)^l(l/Y)^{l-1}.
 \end{aligned}
$$
The exponent is at most $l\sum_{j\ge2} C^j/j!$. In particular
$$
 \max_{p\in\mathcal P}\sum_{A\ni p,\,|A|\ge2}2^{|A|}|z_\tau(A)|
     \le \sum_{l=2}^k \binom{k-1}{l-1}(2C_2 B)^l(l/Y)^{l-1}
     \ll \frac{k B^2}{Y}=o(1).
$$
Indeed $\binom{k-1}{l-1}\le (e k/(l-1))^{l-1}$ gives a geometric
majorant, and $k\ll m/B$, $Y\ge m\exp(\sqrt B/4)$.
Write $\theta=C_3 kB^2/Y$ for a uniform upper bound in this display.

### Controlling the product

For $V\subseteq\mathcal P$ let $Z_\tau(V)$ be the sum of products of
$z_\tau(A)$ over all unordered families of pairwise disjoint subsets
$A\subseteq V$ of size at least two, including the empty product one.
By the component decomposition,
$$
          \mathcal T(\tau)=Z_\tau(\mathcal P)
                          \prod_{p\in\mathcal P}S_p(\tau).
$$
For $p\in V$ separate the terms according to the component of $p$,
giving
$$
 Z_\tau(V)=Z_\tau(V\setminus\{p\})
       +\sum_{\substack{p\in A\subseteq V\\ |A|\ge2}}
                    z_\tau(A)Z_\tau(V\setminus A).
$$
Every $Z_\tau(V)$ is nonzero and the ratios
$Z_\tau(V)/Z_\tau(V\setminus\{p\})$ differ from one by at most
$\theta$. Indeed start with $Z_\tau(\varnothing)=1$. After division
by $Z_\tau(V\setminus\{p\})$ the induction hypothesis bounds the
ratio multiplying each $z_\tau(A)$ by $2^{|A|-1}$ in modulus, by
deleting the other vertices one at a time. This proves the claim
since $\theta<1/2$ eventually.

Multiplying the ratios along any deletion order gives a logarithm
of $Z_\tau(\mathcal P)$ bounded in modulus by $2k\theta=o(k)$, taking
the branch near one for each ratio. This proves the desired lower
bound at $\tau=\mathbf1$. The argument supplies analytic logarithms
along complex variations in the specified range, since all the sums
are finite and all denominators are nonzero.

## 6. Averaging over all other primes

Let $\mathcal E$ consist of primes through $4X$ dividing neither
$2h_0$ nor $d$. Fix their residues temporarily and set
$$
 \tau_s=\prod_{p\in\mathcal E}(1-I_{p,s}(y_p)/p),\qquad
 D_0=\sum_s 2^{-h}(1-\tau_s).
$$
Here $0\le\tau_s\le1$. We show
$$
    \left|\frac{\mathcal T(\tau)}{\mathcal T(\mathbf1)}-1\right|
                       \le \exp(C_4 kB D_0)-1
$$
for a fixed constant $C_4$.

When $0<D_0\le c_0/(2B)$ interpolate by
$\tau(z)=\mathbf1+z(\tau-\mathbf1)$ on the disk
$|z|\le c_0/(B D_0)$. Section 5 applies throughout this disk.
The analytic logarithm of
$\mathcal T(\tau(z))/\mathcal T(\mathbf1)$ that vanishes at zero
has modulus $O(k)$. Indeed each $S_p(\tau(z))/S_p$ stays within
$1/2$ of one, and the component sums contribute $O(k\theta)$ by
their analytic logarithms. By the Cauchy coefficient estimates and
the geometric series, the logarithm at $z=1$ has modulus $O(kB D_0)$
since the radius is at least two. Exponentiating proves the bound,
which is immediate for $D_0=0$.

For $D_0>c_0/(2B)$ normalize the real attenuated sum at each vertex
by the **original** $S_p$. The connected estimates of Section 5
remain valid with these denominators, using the bounds for real
attenuations. Each isolated vertex now contributes $S_p(\tau)/S_p$,
of modulus at most $1+O(BD_0)$. Bounding all component products
absolutely and dropping disjointness costs at most $\exp(k\theta)$
since the sum of all absolute connected weights is at most $k\theta$.
Thus
$$
  \left|\frac{\mathcal T(\tau)}{\mathcal T(\mathbf1)}\right|
       \le (1+C_5 B D_0)^k\exp(3k\theta),
$$
including division by $Z_{\mathbf1}(\mathcal P)$. As
$kB D_0>c_0 k/2$, the desired bound follows by increasing $C_4$.

Now average over the independent residues at $\mathcal E$.
We have $D_0\le\sum_{p\in\mathcal E} V_p$ with
$$
 V_p=\frac1p\sum_s2^{-h} I_{p,s}(y_p),\qquad
      0\le V_p\le4/p,\qquad \mathbb E V_p\le4/p^2.
$$
Since $kB=O(m)$ and every such $p$ exceeds $P=m/10$,
$C_4 kB V_p$ is bounded by a fixed constant. On this bounded
nonnegative interval $\exp(x)-1\ll x$. Hence
$$
 \mathbb E\left|\frac{\mathcal T(\tau)}{\mathcal T(\mathbf1)}-1\right|
   \le \prod_{p\in\mathcal E}\mathbb E\exp(C_4 kB V_p)-1
   \le \exp\left(O\left(kB\sum_{p>P}p^{-2}\right)\right)-1
   \ll 1/B
$$
by the prime counting upper bound.

Finally put $\mathcal U_0=e(-\sum_s c_s(1-\tau_s))$.
Conditioning on the residues at $\mathcal E$ and summing over the
selected residues gives exactly
$$
        d\,\mathbb E\left[\mathcal U\prod_{p\mid d}\chi_p(y_p)\right]
                  =\mathbb E_{\mathcal E}\big[\mathcal U_0
                                                   \mathcal T(\tau)\big].
$$
Indeed $1-\tau_s v=(1-\tau_s)+\tau_s(1-v)$ and the factor $d$
cancels the normalization of the selected residue sums. Also
$$
   \mathbb E|\mathcal U-\mathcal U_0|
     \ll \sum_s |c_s|\sum_{p\in\mathcal P}p^{-2}
     \ll k/Y=o(1),
$$
by the probability $1/p$ of each selected divisibility. Thus
$\mathbb E\mathcal U_0=\rho+o(1)$ by Section 2. The right side of
the conditioning identity is consequently
$\mathcal T(\mathbf1)(\rho+o(1))$. By (4) and Section 5 its modulus
is at least $\exp(.3k-o(k))$, which exceeds $\exp(.2k)$ for
large scales even after the additive $o(1)$ in (2).

## 7. Transfer to the observed first harmonic

For $t$ satisfying (1) write
$$
       f_{i,s}(t)=\Pr_{N\le r<2N}
                    (C_i(t+(2r-i)h_0+s)\le .8).
$$
The [comparison by consecutive blocks](paired-second-order.md#6-counting-starts-below-the-leading-constant)
works unchanged after multiplying both the observed and omitted
terms by $e(-\alpha r)$. Indeed it bounds the mean absolute error
of replacing $e(D_\infty(2r))$ by one common unit factor. Thus for
each $i$ separately,
$$
 \left|\left|\mathbb E_r A_t(r)e(-\alpha r)\right|
       -\left|\mathbb E_r U_t(r)e(-\alpha r)\right|\right|
   \ll 2^{-m}+\sum_{s=0}^{m-1}2^{-s}f_{i,s}(t).
$$
The starting interval in Section 2 ensures that all these translated
exponents lie in $I$, since $Nh_0=o(X)$.

If the first modulus is at least $\exp(.2k)/(2d)$, partial summation
as in Section 2 gives $\mathcal D(A_t)\ge\exp(.1k)$ for large $m$.
If this occurs for at least half the starts constructed in Section 4,
the first alternative follows. Otherwise for at least half those
starts the weighted sum on the right is $\gg\exp(.2k)/d$ for each
$i$. Sum over these $t$ and use injectivity of the translation for
each fixed $r,s$. Since $\sum_s2^{-s}\le2$, we find at least
$X^{1-.005/\ln2-o(1)}>X^{.992}$ low starts separately for each $i$.

Under rationality $e(D_\infty(2r))$ is independent of $r$ at all
sufficiently large scales by [affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Thus $\mathcal D(A_t)=\mathcal D(U_t)$ there. Also $C_i=\rho+o(1)>.8$
uniformly by the Poisson estimate. This proves part 3.

## 8. Larger products with the linear factors retained

Fix $.8\le\zeta<1-.1/\ln2$ and $0<\sigma<\zeta/2$, put $k=\lfloor\sigma(\ln 2)m/B\rfloor$ and
take $Z=\lfloor X^\zeta\rfloor$. This permits $Z=N$ if
$\sigma<.4$. With the other definitions of Sections 2–4 unchanged,
for every admissible product, start and odd $a$ satisfying (4),
$$
       d\left|\mathbb E_{N\le r<N+Z} U_t(r)e(-\alpha r)\right|
                                  \ge \exp(.2k).                 \tag{8}
$$
The prime supply and the construction of (4) apply verbatim, since
$k\asymp_\sigma m/B$. Now $d=X^{\sigma+o(1)}$ and $d^2/Z$ saves
a power of $X$. Also $ZH=o(X)$, so the arguments remain below $4X$.

In the independent model retain the affine dependence on $r$ by replacing
$c_s$ by $c_s b_s(r)$, where
$$
 b_s(r)=\frac{a_s(r)}{t+vG}=1+O(\xi),\qquad
 \xi=\frac{ZH+m}{X}=X^{\zeta+.1/\ln2-1+o(1)}.
$$
Write $\mathcal U_r$ for the resulting model. To restore the exact sieve
identity there is also a deterministic factor
$$
 K(r)=e\left(-\sum_s(-1)^{u+v}2^{-L-h}
     \left[a_s(r)(F_P(a_s(0))-F_s)-\chi(a_s(0))\right]\right),
 \qquad \chi(a)=\mathbf1_{(a,\Pi)=1}.
$$
The factors other than $a_s(r)$ inside the brackets are independent
of $u$, so $K(r)=1+O(YH/X)$ and it is constant in $r$.
Apply the stopped expansion on each class modulo $d$ as in Section 2,
now using the [variation bound](paired-smooth-means.md#4-the-total-cost-of-the-expansion)
on the interval of length $Z$. The suprema of the coefficients and
$Z$ times their derivative bounds are still $O(Y2^{-h})$ per slot,
even after conditioning on selected residues. Thus
$$
 d\,\mathbb E_{N\le r<N+Z} U_t(r)e(-\alpha r)
  =\frac1Z\int_N^{N+Z} K(r)\,
      d\,\mathbb E\!\left[\mathcal U_r\prod_{p\mid d}\chi_p(y_p)\right]dr
         +O(dY2^{-3m})+d^2 X^{o(1)}/Z .
$$
Both errors are $o(1)$.

For each real $r$ in the integral set $\tau'_s=b_s(r)\tau_s$ with
$\tau_s$ as in Section 6. The conditional model after summing over
the selected residues and multiplying by $d$ is
$$
       e\left(-\sum_s c_s b_s(r)(1-\tau_s)\right)
                                       \mathcal T(\tau').
$$
Uniformly in $r$, the leading unit factor differs from
$\mathcal U_0$ of Section 6 by $O(Y\xi)=o(1)$.
The ratio estimate of that section applies with
$D'=\sum_s2^{-h}|\tau'_s-1|\le D_0+O(\xi)$.
Indeed the small-$D'$ argument already allows complex perturbations.
For larger $D'$ the absolute component bounds work on the entire
real box $0\le\tau'_s\le2$, since the vertex exponentials still have
modulus one and $\sum_s|c_s\tau'_s|\ll Y$.
It follows that
$$
 \mathbb E_{\mathcal E}\left|\frac{\mathcal T(\tau')}
                                    {\mathcal T(\mathbf1)}-1\right|
       \le \exp(O(kB\xi)+O(1/B))-1=o(1).
$$
Here $kB=O(m)$ still suffices for the exponential moment bound.
The estimate $\mathbb E_{\mathcal E}\mathcal U_0=\rho+o(1)$ uses the
unweighted model on the original interval as in Section 6, independently
of the new length. Consequently the integrand is
$\mathcal T(\mathbf1)(\rho+o(1))$ uniformly, with the same complex
factor $\mathcal T(\mathbf1)$ throughout. Its modulus is at least
$\exp(.3k-o(k))$ by Section 5. This proves (8).
