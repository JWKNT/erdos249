# A full slot against arbitrary functions of the marked prime and its cofactor

In [Matching Harmonics](paired-intact-matching-harmonics.md)
the two complementary sums must have many matching
coefficients if the complete list agrees with its omission.
Here we test the contribution at exactly the address hit
by a selected prime. Even after we give separate arbitrary
weights to the prime and its cofactor, the **whole** input
at the address has vanishing first harmonic. This still
holds after deleting the part supported on the selected
primes. The other addresses in the list would therefore
need to provide the dependence described in §1. A bound
on their joint contribution remains open.

## 1. Statement and consequences

Use [Fixed Resonance §1](paired-intact-fixed-resonance.md)
at any physical start $t$ with the original row interval,
gap $G$, odd pairing and step $h$. Use the testing pool
$\mathcal P'$ of its §5, and write
$$
 \begin{gathered}
 H=2h,\quad \gamma=.1/\ln2,\quad \tau=HN/X=X^{\gamma-.2+o(1)},
 \quad N=\lfloor X^{.8}\rfloor,\quad Q=\lfloor m\sqrt N\rfloor,\\
 \sigma\in\{0,h,G,h+G\},\quad y=t+\sigma+s,\quad n=y+Hr,\quad
 g_0=(y,H),\\
 I_p=p\mathbf1_{p\mid n},\quad z=n/p\quad(p\mid n),\qquad
 \int F\,d\mu=\mathbb E_{p\in\mathcal P',r} I_p F(p,r).
 \end{gathered}
$$
The mass of $\mu$ is $1+o(1)$. For fixed $\eta>0,C_0>0$
assume
$$
         \eta m\le s\le(.8+\gamma-\eta)m,
                      \qquad g_0\le m^{C_0}.
$$
In particular the gcd exclusion costs at most
$O(m/C_0)$ slots per column by Fixed Resonance §1.

**Theorem.** Take $U=V$ or $C$ and allow any integer
$1\le |u|\le X^{o(1)}$ with a prescribed subpower budget.
Then uniformly in the above parameters,
$$
 \sup_{\omega,\alpha,b}
 \left|\int \alpha_p b_z e\left(u2^{-s} U(n)+\omega r\right)
                  \,d\mu\right| = o(1) .                       \tag{1}
$$
Here $\omega$ is any real number and $\alpha_p,b_z$ are
any complex numbers of modulus at most one. In particular
the cofactor weight may test the deleted sum $A(n)$,
since $A(n)=\varphi(z)$ except on mass $o(1)$ by
Fixed Resonance §5. We may also multiply the integrand
by the true omission $w$ or its conjugate.

For each fixed tolerance there is a set $\mathcal S$
of marked pairs $(p,r)$ missing at most that tolerance
in $\mu$-mass, on which (1) with the integral restricted
to $\mathcal S$ has a bound $O(X^{-c})$ with $c>0$.
This selection may depend on the address and tolerance,
but is simultaneous for $U,u,\omega,\alpha,b$ and the
omission multipliers. It suffices to prove this power
bound without the omission, since $w$ has grid Fourier
coefficient sum $X^{o(1)}$ by [Wiener §2](paired-intact-wiener.md).

### The product of the other addresses

Write $f=f_V$, $g=f_C$ as in Fixed Resonance and
$V_0=1-|\mathbb E_r f\bar w|^2$.
With $\varepsilon_\sigma$ the sign of the column take
$$
    M_s=e(\varepsilon_\sigma 2^{-s}V(n)),\quad
    R_s=f\overline{M_s},\quad
    R_s^C=g\,e(-\varepsilon_\sigma 2^{-s}C(n)).
$$
The last two lists omit just this address.
A test $T$ here can be any linear combination of
$\alpha_p b_z e(\omega r)$ with total absolute coefficient
sum $\le X^{c/3}$, using the exponent at tolerance $.01$.

For sufficiently small fixed $\epsilon$ in the prime pool,
if $V_0$ is sufficiently small depending on $\epsilon$,
then except for at most $.01m$ slots per column,
$$
             \min\left(\int|R_s-T|\,d\mu,\
                        \int|R_s^C-T|\,d\mu\right)>.8         \tag{2}
$$
at every allowed address for every such test. If
$V_0\le c_\epsilon/m$ for a sufficiently small fixed
$c_\epsilon$, no slot exceptions are necessary.

Indeed take a unit $\zeta$ with
$\mathbb E_r|f-\zeta w|^2\le 2V_0$. Except on at most
$.01m$ slots per column, $\int |f-\zeta w|^2d\mu\le.0001$.
The sum of these integrals over slots is
$O_\epsilon(m\sqrt{V_0})$ by Cauchy and Fixed Resonance
§5. Its second moment proof applies throughout this range
and in every column since the exclusions cover all
$4L$ labels.
For the smaller threshold, use the bound
$O_\epsilon(m)$ on the marked density on rows at each
single address, since at most two pool primes divide $n$.

Test $R_s-T$ against $\mathbf1_{\mathcal S}M_s\bar w$.
The first contribution has modulus at least $.97$
by Cauchy and the second is $o(1)$ by the power bound.
We have $R_s=R_s^C$ when no other address is hit by
the pool. The cost of other hits is $O(\epsilon)+o(1)$
by Fixed Resonance §5. This proves (2).

### Strategy

For the lower range $s\le(.6+\gamma-\delta)m$ with
any fixed small $\delta>0$, we factor $z=dq$ and work
on short intervals in the variables $p,q$. A large
sum forces many pairs of $q$ to have a dyadic relation
between their totients. Varying the large primes of
$d$ eliminates the arbitrary linear frequency from
this relation. For $q$ prime this already suffices.
For composite $q$ the lowest slots require a separate
count of coincidences modulo a power of two. We obtain
it by repeated differencing of multiplicative character
sums. Section 7 uses a different argument with small
prime factors for the upper range, determining the
choice of $\delta$.

## 2. Prime factors and rectangles

Conditioned on $p$ and its hit, $z$ runs over one
progression of stride $H$ and length $X^{.4+o(1)}$.
Keep only $z$ with no pool prime, losing $o(1)$ by
Fixed Resonance §5. By [Prime Resonance (2)](paired-intact-prime-resonance.md)
we have
$$
 C(n)=p(zF_P(g_0)-\varphi(z))-\mathbf1_{(y,\Pi)=1},
                  \qquad V(n)=C(n)+\varphi(z).
$$
Thus it suffices to use $C$ throughout, since the
extra phase can enter $b_z$.

In §§2–6 take $0<\eta,\delta<.01$ and $s$ in the
lower range of §1. Fix a small $0<\kappa<.001$,
$a=\min(\kappa,\eta,\delta)/100$, and $\xi>0$
sufficiently small compared with $a$. The following
restrictions cost arbitrarily little mass by taking
$\kappa,\xi$ sufficiently small in this order.

* Discard $X^{.2}<P^+(z)\le X^{.2+\kappa}$ at cost
  $O(\kappa)+o(1)$ by progression counting and Mertens.
  Here $P^+$ denotes the largest prime.
* Keep only $z$ whose part $d'$ supported on primes
  through $X^\xi$ satisfies $d'\le X^a$, and with
  all larger primes simple. The expected log of that
  part is $\le(\xi+o(1))\ln X$ by Fixed Resonance §2.
  The repeated factors cost $o(1)$ by counting multiples
  of squares of primes through $O(X^{.3})$.
* Require at least one prime divisor of $z$ in each
  of $(X^{\xi^2},X^\xi]$ and $(X^\xi,X^{.01}]$. Each
  count has mean $\ln(1/\xi)+O(1)$ and variance at most
  its mean plus $o(1)$ by CRT for pairs, so Chebyshev
  suffices. Require also $\nu_2(\varphi(z))\le\xi m/10000$
  at cost $o(1)$ by the valuation and atom bounds of
  Fixed Resonance §2.

Write $z=dq$. When $P^+(z)>X^{.2+\kappa}$ put $q=P^+(z)$.
Otherwise begin with the least prime divisor $l$ of
$z$ above $X^\xi$ and multiply by the remaining primes
in decreasing order, stopping at the first product $q$
exceeding $X^{.24}$. This is possible by the bound on
$d'$. In this case
$$
       X^{.24}<q\le X^{.44},\quad q=l v,\quad v\ge X^{.23}.
$$
In both cases $(d,q)=1$ and
$$
  d=d'l_1\cdots l_j,\qquad X^\xi<l_1<\cdots<l_j
$$
with $l_i$ primes. Using $U$ locally for a size, take dyadic $d\asymp R,q\asymp U$,
so $Q R U\asymp X$. Write $\theta=\log_X U$.

Partition $[U,2U)$ into equal intervals of length
$\asymp\kappa\tau U$, independently of $d$. For each
$d$ and one such interval, restrict the prime $p$
to the subinterval where
$$
               y+HN\le pdq<y+2HN
$$
for every $q$ in the interval. This final restriction
costs $O(\kappa)+o(1)$ by counting hits in boundary
strips of width $O(\kappa N)$ in the original rows.
Use also the classes of $p,q$ modulo $H$ with
$pqd\equiv y\bmod H$. For each class of $q$ prime
to $H$, at most $g_0$ classes for $p$ are possible,
since $(d,H)=g_0$.

The resulting sums on pairs of progressions for $p,q$
are over rectangles with sides bounded by
$$
      R_p\asymp\tau Q/H=X^{.2+o(1)},\qquad
      R_q\asymp\tau U/H=X^{\theta-.2+o(1)} .
$$
Include the factor $p/(2Q)$ in the weights. All weights
split, are bounded by one in modulus and are allowed
to be zero. In particular all restrictions on $z$ are
carried by the $q$ weight at this fixed $d$.
The joint phase is
$$
 e\big(p(\lambda_1 d q+\lambda_2\varphi(d)\varphi(q))\big),
  \qquad \lambda_1=u2^{-s}F_P(g_0)+\omega/H,\quad
                   \lambda_2=-u2^{-s}.
$$

## 3. Varying the divisors of $d$

Write $\|x\|$ for distance to the nearest integer.
We use the following elementary inverse estimate.
If $\|\alpha h+\beta\|\le\Delta$ for at least $\rho L$
integers in an interval of length $L$, and
$\rho/(L^{-1}+\Delta)$ is sufficiently large, then
there is a positive integer $k\ll1/\rho$ with
$$
                    \|k\alpha\|\ll \Delta/(\rho^2 L).
$$
Indeed two such integers have difference $k\ll1/\rho$,
so $D=\|k\alpha\|\le 2\Delta$. If $D>0$, counting
on monotone intervals in the classes modulo $k$ gives
$$
 \rho L\ll k(1+LD/k)(1+\Delta/D)\ll k\Delta/D+L\Delta.
$$
This proves the estimate.

Suppose no power bound holds for the selection of §2.
Take a sequence with normalized sum of modulus $X^{-o(1)}$.
We can take one case of the factorization of $q$ and
one pair of lengths $R,U$ with this lower bound since
only polynomially many choices in $m$ occur. There are
$O_\kappa(H/\tau)$ choices of interval and class for
$q$, with $O(Rg_0)$ rectangles per choice. The total
trivial bound after normalization is at most
$$
       \ll_\kappa \frac{Q}{N|\mathcal P'|}
           \frac H\tau R g_0 R_p R_q\ll m^{O(1)}
$$
since $QRU\asymp X$. Thus a proportion $X^{-o(1)}$ of
the interval and class choices each have $R X^{-o(1)}$
values of $d$ admitting a sum of modulus
$R_p R_q X^{-o(1)}$ in some class of $p$.

On such a rectangle apply Cauchy in $p$ and bound
the resulting sums over full progression intervals
by the geometric bound. Thus at least $R_q^2 X^{-o(1)}$
ordered pairs $q_1,q_2$ in that interval and class,
both with nonzero weights, satisfy
$$
 \| H(\lambda_1 d(q_1-q_2)+\lambda_2\varphi(d)V_*)\|
                  \le X^{o(1)}/R_p,\qquad
              V_*=\varphi(q_1)-\varphi(q_2).                   \tag{3}
$$
Indeed the sum of the absolute geometric bounds over
these pairs before imposing (3) is at least
$R_p R_q^2 X^{-o(1)}$. Since the interval and class
are determined by $q_1$, we conclude by double counting
that there are at least
$$
           (H/\tau)R_q^2 X^{-o(1)}=(\tau/H)U^2 X^{-o(1)}
                                                               \tag{4}
$$
distinct pairs, each satisfying (3) for $R X^{-o(1)}$
values of $d$.

Fix one such pair. For fixed $d'$ and dyadic ranges
$L_i$ of the primes $l_i$ call the box dense if a
proportion $\ge X^{-o(1)}$ of the tuples counted in
all integers are admissible and satisfy (3). Take
the threshold sufficiently small that the dense
boxes carry $\ge R X^{-o(1)}$ such $d$. This is
possible since the sum of $\prod_i L_i$ over boxes
is $O_\xi(R m^{O_\xi(1)})$ by $d'\prod_i L_i\asymp_\xi R$.
Empty tuples are allowed.

On these tuples the argument of (3) is a multilinear
polynomial in the $l_i$ since
$\varphi(d)=\varphi(d')\prod_i(l_i-1)$. Apply the
inverse estimate on every fiber in the last variable
having a proportion $\ge X^{-o(1)}$ of admissible
integers. By averaging there is a proportion $X^{-o(1)}$
of such fibers. This removes the last variable by
keeping its linear coefficient, introduces an integer
multiplier $X^{o(1)}$ that can again be fixed by
pigeonholing, and divides the error by the length of
the removed variable up to subpower loss. Iterating a
bounded number of times shows that on each dense box,
for some $1\le k\le X^{o(1)}$,
$$
 \|k H(\lambda_1 d'(q_1-q_2)+\lambda_2\varphi(d')V_*)\|
                    \le X^{-.8+\theta+a+o(1)}.
$$
Here $R_p\prod_i L_i\gg X^{.8-\theta-a+o(1)}$.

Two dense boxes have distinct values of $\varphi(d')/d'$.
Otherwise all these $d$ are divisible by one common
prime at least $X^{\xi^2}$, contradicting their count.
Indeed the largest prime dividing the reduced denominator
of $\varphi(d')/d'$ is $P^+(d')$. Cross-multiplying the
two inequalities to eliminate $\lambda_1$ now gives
$$
       \| H K V_* /2^s\|\le \Delta=X^{-.8+\theta+2a+o(1)},
         \qquad 1\le |K|\le X^{2a+o(1)} .                    \tag{5}
$$
Here $K$ is the product of $u$, the two multipliers
and the nonzero determinant
$d_1'\varphi(d_2')-d_2'\varphi(d_1')$.

## 4. Counting the pairs

When $q$ is prime, $V_*=q_1-q_2=Hh'$ with $|h'|\ll R_q$.
There are at most $O(U)$ possibilities for $q_1$, so by
(4) at least $R_q X^{-o(1)}$ distinct $h'$ arise.
Fixing $K$ by averaging gives
$$
            \|H^2 K h'/2^s\|\le\Delta
$$
at density $\ge X^{-2a-o(1)}$. Since
$R_q\ge X^{\kappa+o(1)}$ and $\theta\le .6+o(1)$,
the inverse estimate of §3 gives $1\le k\le X^{2a+o(1)}$
with
$$
       \|H^2Kk/2^s\|\le X^{4a+o(1)}\Delta/R_q
                             =X^{-.6+6a+o(1)}.
$$
For $s\le.5m$ this forces integrality, impossible as
$\nu_2(H)=3$ and $|Kk|\le X^{4a+o(1)}$.
For $s>.5m$ the argument has absolute value less
than $1/2$ but at least $X^{-.6+\gamma+\delta+o(1)}$,
again impossible.

For composite $q$ we have $.24-o(1)\le\theta\le.44$
and for each $q_1,V_*$ there are only $X^{o(1)}$
choices of $q_2$. Indeed $\Omega(q_2)\le 1/\xi$, so
[Matching Harmonics §3](paired-intact-matching-harmonics.md)
applies. When $s>.35m$ the number of integers
$|V_*|\ll U$ satisfying (5) for a given $K$ is
$$
           \ll (1+UH|K|/2^s)(1+2^s\Delta/(H|K|)).
$$
After summing over $K$, the four terms have exponents
bounded up to $o(1)$ by
$$
   2a,\quad \theta+\gamma+4a-.35,\quad
             \theta-.2-\delta+4a,\quad 2\theta-.8+4a .
$$
All are strictly less than $\theta-.2$ with fixed
margins. Taking all $O(U)$ possibilities for $q_1$
still contradicts (4).

Finally if $s\le .35m$, then $\Delta<2^{-s}$.
Thus (5) forces $2^s\mid HKV_*$ and
$\nu_2(V_*)\ge s-(2a+o(1))m> 3\lambda m$,
where $\lambda=\xi/10000$. The bound
$\nu_2(\varphi(q_i))\le\lambda m$ in §2 therefore
forces the odd parts of the two totients to coincide
modulo $A_0=2^{\lfloor\lambda m\rfloor}$. The count
in §6 will contradict (4) in this remaining case.

## 5. Mixed character cancellation for one medium prime

In §§5–6 use $\lambda,A_0$ from §4 and use $a$
locally for a valuation.
Let $\chi$ be any multiplicative character modulo $H$,
$\psi$ a multiplicative character on the odd units modulo
$A_0$ with conductor $2^k\ge\sqrt{A_0}$.
For
$$
 X^\xi/2\le L_0\le X^{.01},\quad
              1\le a\le\lambda m,\qquad |t'|\le \tau^{-1},
$$
we have for some fixed $c>0$
$$
 \left|\sum_{\substack{l\asymp L_0\\\nu_2(l-1)=a}}
        \chi(l)\psi((l-1)/2^a) l^{it'}\right|\ll L_0 X^{-c}.   \tag{6}
$$
Here $l$ runs over **integers** in an interval and characters
are extended by zero to nonunits. The character in the
second position has odd argument. We give details of a
differencing proof.

Write $l=1+2^a n$ with $n$ odd, on an interval of
scale $L'=L_0/2^a$. The dyadic part of $\chi(l)$ is
periodic with period 8. Partition the odd part of $H$
into coprime factors $H_1,\ldots,H_b$ of size
$\le X^{\xi/8}$, allowing factors 1, with
$b=\lceil10/\xi\rceil$. This is possible by greedily
grouping the prime factors, all $\le 2m^3$. Apply $b$
successive differencings in $n$, using positive shifts
$h_i=8H_i v_i$, $1\le v_i\le X^{\xi/8}$. In detail, the
squared magnitude of the normalized sum at each stage
is bounded by $O(X^{-\xi/8})$ plus a constant times the
mean magnitude of the normalized shifted correlations.
Here all normalizations are by $L'$. This follows from
Cauchy on summing translates with shifts $8H_i v_i$,
using zero extension and total range $O(L')$.
Consequently a power saving on the average of the
final correlations suffices.

Each character component $\chi\bmod H_i$ cancels at its
differencing step, leaving only unit restrictions on
shifted arguments. After all steps the odd-modulus
restrictions admit expansion in residue indicators of
odd moduli $d\mid H$ with at most
$(1+2^b)^{\omega(H)}=X^{o(1)}$ terms, by inclusion and
exclusion, since each prime forbids at most $2^b$ residues.
The log phase from $l^{it'}$ after differencing is
$O_b(\tau^{-1}(X^{\xi/4}/L')^b)=O(X^{-1})$ by the bound
for the $b$th derivative of the logarithm.

Outside a power-small fraction of shifts we have
$\nu_2(h_i)\le k/(10b)$ for all $i$. For these shifts
the remaining complete dyadic mean on odd $n\bmod 2^k$
is the mean of
$$
     \psi\left(\prod_{S\subseteq[1,b]}
                      (n+c_S)^{(-1)^{|S|}}\right),\qquad
                 c_S=\sum_{i\in S}h_i .
$$
Indeed the 8-periodic piece cancels. This mean controls
each incomplete sum on the odd-modulus class, with an
additional error $O(2^k/L')$ after normalization, by full
periods along that progression.

Let $v=\lceil k/2\rceil$. Averaging the translates
$n+2^v t$ over $t\bmod 2^{k-v}$ makes each contribution
zero unless
$$
         \sum_S \frac{(-1)^{|S|}}{n+c_S}
                             =0\bmod 2^{k-v}.                  \tag{7}
$$
Indeed $\psi(1+2^v a')=e(h a'/2^{k-v})$ with $h$
odd by primitivity, and products linearize modulo $2^k$.
After clearing all denominators, the polynomial in (7)
has degree $\le D_1=2^b$, with a coefficient of valuation
$\le k/5$ for large $X$. Its leading coefficient is
$\pm b!\prod_i h_i$ since
$\sum_S(-1)^{|S|}c_S^j$ vanishes for $j<b$ and equals
$(-1)^b b!\prod h_i$ for $j=b$, by expansion at infinity.

Thus all roots lie in at most $D_1$ classes modulo
$2^{\lfloor k/(10D_1^2)\rfloor}$. Otherwise take
$D_1+1$ roots in different classes. The Vandermonde
determinant on them has valuation less than $k/10$.
By the adjugate identity every coefficient multiplied
by this determinant vanishes modulo $2^{k-v}$, a
contradiction. This gives a power saving for the
dyadic mean, proving (6).

## 6. Totient collisions for composite factors

Across all the intervals of relative width $\tau\kappa$
and all classes modulo $H$, the total number of ordered
pairs of the eligible composite factors $q_1,q_2$
in the same interval and class having
identical odd parts of $\varphi(q_i)$ modulo $A_0$ is
$$
                       \ll (\tau/H) U^2 X^{-c'}                 \tag{8}
$$
for some $c'>0$. Here and below a partition of the
whole dyadic interval $[U,2U)$ is used for this count.
Indeed by Cauchy on the counts within each interval,
class, and totient residue, we may sum separately the
cases with fixed dyadic lengths $L_0,R_0$ of $l,v$
and fixed valuations $a=\nu_2(l-1)$, $a'=\nu_2(\varphi(v))$
at polynomial cost in $m$.

In a fixed case extend $l$ to all integers with the
given valuation and $v$ to all integers with the given
totient valuation. For the extended pairs use
$(l-1)\varphi(v)$ in place of the original totient.
We need only count pairs of products in the same class
modulo $H$ and with $|\ln(q_1/q_2)|\le \tau$.
By character orthogonality on both moduli and
majorizing this log interval by
$$
      C\tau\int_{-1/\tau}^{1/\tau}
             (1-\tau|t'|)\exp(it'\ln(q_1/q_2))\,dt',
$$
with a sufficiently large absolute $C$, we get an upper
bound
$$
 \ll \frac{\tau}{\varphi(H)\varphi(A_0)}
      \sum_{\chi,\psi}\int_{-1/\tau}^{1/\tau}
                         |L_{\chi,\psi}(t') V_{\chi,\psi}(t')|^2\,dt'.
$$
The original products are units modulo $H$ and the
odd parts are units modulo $A_0$. Here $L$ is the sum in (6), and
$$
 V_{\chi,\psi}(t')=
     \sum_{v\asymp R_0,\ \nu_2(\varphi(v))=a'}
                   \chi(v)\psi(\varphi(v)/2^{a'}) v^{it'}.
$$
For each $\psi$ the sum in $\chi$ and integral of
$|V|^2$ is $O(mR_0^2)$ by Fixed Resonance §4 since
$H/\tau=X^{.2+o(1)}\ll R_0$. Use (6) for all but
a fraction $O(A_0^{-1/2})$ of $\psi$, and $|L|\ll L_0$
otherwise. This proves (8), contradicting (4) in the
last case of §4.

## 7. Extending the upper cutoff

It remains to treat
$$
          (.6+\gamma-\delta)m\le s\le(.8+\gamma-\eta)m
$$
for some sufficiently small fixed $\delta>0$ depending
on $\eta$ and the permitted loss in mass. We prove this
directly using $z=n/p$, without the previous factorization.
All auxiliary exponents in this section are chosen anew.

### A gap in the prime factors

For any prescribed small loss in mass there is a fixed
finite set of small exponents $a\in(0,\eta/10)$, and a
fixed $\xi>0$, such that on the remaining marks one can
choose $a$ from this set so that
$$
    z=R z',\quad R\le X^{a/1000},\quad
    P^-(z')>X^a,\quad X^\xi<P^+(R)\le X^{a/2}.                  \tag{9}
$$
Here $R$ is the full part of $z$ supported on primes
through $X^a$.

Indeed fix a large integer $K$ and take $K^2$ exponents
$a$ with disjoint bands $(X^{a/K},X^a]$, all sufficiently
small depending on $K$. On any one of the $p$-hit
progressions in $z$, of stride $H$ and length
$X^{.4+o(1)}$, the probability of missing a given band
is $1/K+O(K^{-5})$, and of missing two is
$1/K^2+O(K^{-5})$. Use Bonferroni through sufficiently
many fixed degrees depending on $K$, approximating both
models by CRT counts. The independent prime model gives
the stated totals by Mertens, its factorial tails controlled
by $(3\ln K)^j/j!$. All products in the approximation are
$\le X^{.1}$ by taking the exponents sufficiently small.
Thus the number of missed bands has mean $\sim K$ and
variance $O(K)$.

The expected logarithm of the part supported through
$X^{a/K}$ times the indicator of missing the band is
$O(a\ln X/K^2)$. Indeed for first powers of primes
coprime to $H$ impose that divisibility in the same
upper Bonferroni estimate, summing with log weights.
Higher powers and primes of $H$ have total expected cost
$o(\ln X)$ by Fixed Resonance §2. Thus the expected
number of missed bands with $R>X^{a/1000}$ is $O(1)$.
Chebyshev and Markov show that at least one missed band
has the required size bound except on probability $O(1/K)$.
Finally require a prime above $X^\xi$ but below the
smallest band as in §2, choosing $\xi$ sufficiently small.
This proves (9).

### Consequences of a large sum

Choose one eligible exponent by any deterministic rule
on $z$. Keep $z$ without pool prime, and use the rectangle
reduction of §2 with $z$ in place of $q$ and no $d$
variable. More explicitly, let $Z=X/Q$ and use equal disjoint
intervals of length at most $\kappa\tau Z$ partitioning
$[Z,5Z]$, with $O(1/(\kappa\tau))$ intervals. In each,
keep the $p$ interval for which all $z$ obey the product
inequalities, losing only $O(\kappa)+o(1)$ again. On
each interval the classes of $p,z$ modulo $H$ must
satisfy $pz\equiv y\bmod H$. At most $(y,H)$ classes of
$p$ are possible per class of $z$.

Suppose a power saving fails. Take a sequence realizing
a relative sum of size $X^{-o(1)}$, with one fixed choice
of $a$ as above. Thus a proportion $X^{-o(1)}$ of the
$O(H/\tau)$ interval and class choices for $z$ give
rectangles with sum of modulus at least $R_p R_z X^{-o(1)}$
for some class of $p$, where
$$
           R_p=\tau Q/H=X^{.2+o(1)},\qquad
           R_z=\tau Z/H=X^{.4+o(1)} .
$$
As before divide the summand by $2Q$ before this
comparison. This follows from the bound by rectangular
volumes and $(y,H)\le m^{C_0}$.

In each such interval and class, Cauchy in $p$ and the
geometric sum as in §3 give a common phase $\beta$ with
$$
      \|\alpha z+\lambda_0\varphi(z)-\beta\|
                          \le X^{-.2+o(1)}
$$
for at least $R_z X^{-o(1)}$ choices of $z$, where
$\alpha=\omega+Hu2^{-s}F_P(g_0)$ and
$\lambda_0=-Hu2^{-s}$. Write $Z_i$ for the left endpoint
of this interval. Put $B_0=|\lambda_0| Z$ so that
$$
   X^{-.2+\eta+o(1)}\le B_0\le X^{\delta+o(1)} .
$$
Choose $\delta$ smaller than $a/1000$ for every selected
exponent. By (9),
$\varphi(z)=Z_i\varphi(R)/R+O_\eta(Z X^{-a})$,
since $z'$ has at most $1/a$ prime factors and
$\tau=o(X^{-a})$. Thus
$$
 \|\alpha z+\lambda_0 Z_i\varphi(R)/R-\beta\|
                            \le B_0 X^{-a/2}.                 \tag{10}
$$
Here and below constants in the earlier error may also
depend on the chosen exponents.

### At most one ratio

For a fixed $R$ the $z$ are in a single progression of
stride $H d_R$, $d_R=R/(R,H)$. By
$$
             \sum_{R\le X^{a/1000}}^{*}\frac1{d_R}
                    \le (y,H)\sum_{R\le X^{a/1000}}\frac1R
                    \le m^{O(1)}
$$
where the sum restricts to possible $R$, one $R$ has
at least $(R_z/d_R)X^{-o(1)}$ such values. Hence §3
gives a positive integer $k\le X^{o(1)}$ with
$$
      \|k d_R\alpha H\|\le X^{o(1)} B_0 X^{-a/2} d_R/R_z.
$$
Consequently on taking the difference of **any** two
instances of (10), the linear term differs from a rational
of denominator $d=k d_R\le X^{a/1000+o(1)}$ by at most
$B_0 X^{-a/2+o(1)}$. So if two distinct ratios occur,
$$
 \left|\lambda_0 Z_i\left(\frac{\varphi(R_1)}{R_1}
                 -\frac{\varphi(R_2)}{R_2}\right)-j/d\right|
                          \le B_0 X^{-a/2+o(1)},              \tag{11}
$$
with $|j|\ll d B_0$.

There are $\le X^{.01a}$ possible choices of
$R_1,R_2,j,d$. For each, the distinct ratios differ by
at least $X^{-.002a}$. The left endpoints $Z_i/Z$ are
uniformly spaced with mesh $O(\tau)$, so the fraction
permitted by (11) is $O(X^{-.49a})$. A union bound
discards a power-small fraction of intervals. On every
other interval and each class there is at most one
ratio. But as in §3 this forces a common prime at least
$X^\xi$ dividing all selected $z$ there. It is coprime
to the stride $H$, contradicting the lower count
$R_z X^{-o(1)}$. This proves the extension.
