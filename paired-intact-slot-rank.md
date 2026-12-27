# Cancellation for an entire unmodified slot on every row progression

This argument uses the ordinary first harmonic of $V$ itself,
with **all** eligible proper divisors at one address. The main
comparison is between the spectral norm of a Fourier matrix
and the rank of the matrix for a product of two totients.
The typical power of two in just one factor saves enough
after summing the factorization ranges.

## 1. A slot and the complementary list

Use the [disjoint trial](paired-disjoint.md#1-the-statistic) and
$N\le r<2N$, $N=\lfloor X^{.8}\rfloor$.
Write $h=3H_{\rm trial}$ and $d_0=2h$, so
$d_0=X^{.1/\ln2+o(1)}$, $v_2(d_0)=3$, $\Pi\mid d_0$,
and all prime factors of $d_0$ are at most $2m^3$.
Recall that $m=\lfloor\log_2 X\rfloor+1$, $P=m/10$,
$\Pi=\prod_{p\le P}p$ and
$$
 V(z)=\sum_{\substack{d\mid z,\ 1<d<z\\(z/d,\Pi)=1}}\varphi(d)
     =zF_P(z)-\chi(z)-\varphi(z),\qquad
 F_P(z)=\prod_{p\le P,\ p\mid z}(1-1/p),\quad
 \chi(z)=\mathbf1_{(z,\Pi)=1}.
$$
The formula follows by factoring off the entire part supported
on primes through $P$ and using $\sum_{d\mid u}\varphi(d)=u$
on the remaining factor.

For **every** physical start and every one of the four
remote columns take any slot
$$
                      .001m\le n\le .04m.
$$
Write $z=z_*+d_0r$ for its true input, and $e(x)=\exp(2\pi i x)$.
Then uniformly in these choices,
$$
 \boxed{\displaystyle
  \sup_{1\le |l|\le X^{.0001}}
       \left|\mathbb E_r e(l 2^{-n}V(z))\right|=o(1).}          \tag{1}
$$
Here $l$ is integral. In fact this holds with an arbitrary
fixed residue of $z$ modulo $d_0$ and any interval of
$N$ consecutive rows with $X\le z\le5X$. It also holds with
an interval indicator on the rows inserted, with normalization
still by $N$. There is no good-start restriction.

**Additional observations.** For a sufficiently small absolute
$c>0$, put $J=\lfloor c\sqrt m\rfloor$. The bound (1) still holds
with any multiplier of modulus at most one depending on the
following record. At each of at most $100J$ prescribed integer
affine forms of $r$, give all valuations at primes $p\le2^J$,
capped at $1+\lfloor\log_p 2^J\rfloor$. Supply also
$r\bmod 2^{J+1}$, which already determines the valuations
at 2 up to their cap. The multiplier can depend arbitrarily
on the whole record.
Sections 6–7 prove this extension. Section 8 permits prescribed
odd divisibilities and corresponding restrictions on $V$.

For either reference $i=0,1$ consider the two genuine comparisons
$$
         A=D_L^t(2r)-D_m^t(i),\qquad
         Y=D_\infty^t(2r)-D_\infty^t(i).
$$
At a position above let $V_n=\sigma2^{-n}V(z)$ including the
original sign $\sigma$. For either $Z=A$ or $Y$ the Gram bound
for two unit vectors on the original rows gives
$$
       |\mathbb E e(lZ)|^2+
       |\mathbb E e(l(Z-V_n))|^2\le1+o(1).                    \tag{2}
$$
Indeed the inner product has modulus $o(1)$ by (1), so the
largest eigenvalue of their Gram matrix is $1+o(1)$. Test
against the constant one. For $1\le |l|\le2^{J/4}$ one can
also choose $Z$ **independently** in the two terms of (2).
The mixed inner product then has an additional factor
$e(\pm l(A-Y))$, which the record predicts to
$o(1)$ by §7.

Thus if either original modulus is at least $.832$ at the
ordinary harmonic, **each** single-address deletion above
has both moduli below $.555$ for large scales. Every
other coefficient in the deleted list is unchanged.
If the complete mixed reading is integral, these deleted
lists have modulus $o(1)$ in both versions at every harmonic
through $2^{J/4}$. In particular this holds under rationality
at sufficiently large scales by the
[complete comparison identity](paired-disjoint.md#2-disjointness-and-exact-cancellation),
since the order of two modulo the odd denominator then
divides the gap. These estimates leave open a bound for
the intact cosine means on their own.

## 2. Factorization and typical powers of two

Put
$$
 g=(z_*,d_0),\qquad H=d_0/g,\quad x=z_*/g,\quad W=z/g=x+Hr,
 \qquad C=gF_P(g),\quad \tau=d_0N/X .
$$
Here $g\le X^{.145}$, $\tau=X^{-.2+.1/\ln2+o(1)}$ and
$\tau/H=g N/X$. The class of $W$ modulo $H$ is a unit.
As $\Pi\mid d_0$, $F_P(z)=F_P(g)$ and
$\chi(z)=\chi(g)$. In particular $C$ is integral.
When $W=u v$ with $v$ coprime to $gu$, the exact formula is
$$
              V(z)=C u v-\varphi(gu)\varphi(v)-\chi(g).       \tag{3}
$$
The valuation $v_2(C)=o(m)$ uniformly. Besides the factor
at 2 it is bounded by
$\sum_{3\le p\le P}v_2(p-1)$. For the first
$\lceil 2\log_2\ln m\rceil$ levels bound each count by
$\pi(P)$, and for the others by $P/2^j$ at level $j$.
This gives $o(m)$.

Fix $0<\epsilon<.01$, eventually arbitrarily small. Put
$$
  D_*=\lfloor 1.48\ln m\rfloor,\qquad
  M(w)=\sum_{m^4<p\le X^\epsilon,\ p\mid w}
                      (1+\mathbf1_{p\equiv1\bmod4}).
$$
Then
$$
                      \Pr(M(W)<D_*)=o_\epsilon(1).            \tag{4}
$$
Indeed the mean is $(1.5+o(1))\ln m$ by reciprocal prime
summation and the two odd classes modulo 4, and the variance
is $O_\epsilon(\ln m)$. For the latter, hit probabilities
at one or two distinct primes differ from independent ones
by $O(1/N)$, totaling $O(X^{2\epsilon}/N)$. The equal leading
reciprocal masses of the two classes follow also by taking
$s=1+1/\ln Y$ in
$\sum_p\chi_4(p)p^{-s}=\ln L(s,\chi_4)+O(1)=O(1)$.
The alternating series converges to $\pi/4$ at one, and
partial summation using the prime counting upper bound makes
the replacement by $\sum_{p\le Y}\chi_4(p)/p$ at bounded cost.

Whenever all prime divisors of $v$ exceed $X^\epsilon$,
the event retained in (4) depends only on $u$. It implies
$$
                v_2(\varphi(gu))\ge v_2(C)+D_*.               \tag{5}
$$
Indeed $v_2(\varphi(g))\ge v_2(C)$, and all counted primes
are coprime to $g$. Impose the retained event, paying its
complement once. Also discard any square of a prime exceeding
$X^\epsilon$ in $W$, at cost $O(X^{-\epsilon}+\sqrt X/N)$
by the same single-prime count for square powers.

## 3. A single very large prime

First consider
$$
              p=P^+(W)>X^{.735}/g^3 .
$$
The right side exceeds $X^{.300}$ for large scales.
Here $P^+$ denotes the largest prime factor, with $P^+(1)=1$.
Fix $u=W/p$. Require $p>P^+(u)$, $M(u)\ge D_*$ and
the square condition of §2 on $u$. The exponent in (1)
becomes, up to a constant depending on $u$,
$$
          2^{-n} l D_u p,\qquad D_u=C u-\varphi(gu).
$$
Discard rows with $2^{\lfloor D_*/2\rfloor}\mid W$ at cost
$o(1)$ since $W$ has a reduced progression, and then impose
$v_2(u)<\lfloor D_*/2\rfloor$ in this branch. By (5),
$v_2(D_u)=v_2(C)+v_2(u)$ there. Consequently the reduced
denominator of $l D_u H/2^n$ is a power $Q$ satisfying
$$
                         X^{.0008}<Q\le 2 X^{.04}.             \tag{6}
$$

Here are details verifying the prime estimate at the full
stride. Put $Y=X/(gu)$ and $R=\tau Y/H=N/u$. The relevant
primes are in an interval in $[Y,5Y]$ of length $O(\tau Y)$
in the class $x/u\bmod H$. For every such interval,
provided $Y\gg X^{.735}/g^3$, one has
$$
   \sum_{p\ {\rm prime}} e(lD_u p/2^n)\ll R X^{-c_1}          \tag{7}
$$
restricted to that interval and class, with $c_1>0$ fixed.
Use Vaughan's elementary identity with
$U=\lfloor X^{.245}/g\rfloor$,
$$
 \Lambda=\mu_{\le U}*\log-\mu_{\le U}*\Lambda_{\le U}*1
             +\Lambda_{\le U}+\mu_{>U}*\Lambda_{>U}*1 .
$$
It follows from $\Lambda*1=\log$ and $\mu*1=\mathbf1_{n=1}$.
Here the subscripts restrict the supported arguments.
The short term misses the interval. In the first two terms
fix the initial product $d\le U^2$, necessarily a unit
modulo $H$. The remaining variable is on one progression.
The unweighted geometric sum has size $O(2^n)$ except when
$Q\mid d$, where it is $O(R/d+1)$. The same bounds with
logarithmic losses suffice by partial summation for the
log weight. Thus the cost apart from powers of $m$ is at most
$$
           O(U^2 2^n+R/Q),\qquad
           R\gg X^{.535}/g^2,\quad U^2 2^n\ll X^{.53}/g^2 .
$$
In the last term replace $p$ by $a b$ with $a,b>U$ and
coefficients $\mu(a)$ and
$\sum_{d\mid b,d>U}\Lambda(d)\le\ln b$. Use dyadic boxes
$a\asymp A$, $b\asymp B'$, $AB'\asymp Y$. Both
$\tau A/H,\tau B'/H\gg X^{.045}$.
After Cauchy in $a$, two values $b,b'$ must satisfy
$b'\equiv b\bmod H$ and $|b-b'|\ll\tau B'$
to have a common $a$. The inner $a$ sum is on one
progression, in an interval of length $O(\tau A)$.
It is $O(2^n)$ except for $Q\mid b-b'$, when the bound is
$O(\tau A/H)$. For each $b$ there are at most
$O(1+\tau B'/(HQ))$ exceptional $b'$, since
$(Q,H)\le8$. The square of the box sum is thus at most
$$
     O\left(m^2 R^2\left(
       \frac{2^n H}{\tau A}+\frac H{\tau B'}+\frac1Q
                                   \right)\right),
$$
which saves a fixed power. The number of boxes is polynomial
in $m$. Prime powers cost $O(\sqrt Y m^2)$, acceptable
since $\sqrt Y/R\ll X^{-.1675}g^{1/2}$. Remove the log
weight by partial summation. In particular one can take
$c_1=.0002$ in (7), since the squared relative saving before
powers of $m$ is at least $X^{.0008}$ in the bilinear estimate.
This proves (7), uniformly also
under the additional prime cutoffs and interval restrictions.
Summing over $u$ costs at most $O(mN)$ in total $R$.
The branch contributes $o(1)$ to (1).

## 4. Separated factorizations in the remaining range

All prime factors are now at most $X^{.735}/g^3$.
The expected logarithm of the part of $W$ supported through
$X^\epsilon$ is at most $(\epsilon+o(1))\ln X$.
Indeed each contributing prime is coprime to $H$ and at
power $p^j$ costs at most $1/p^j+O(1/N)$ in probability.
Sum by reciprocal primes and powers as in §2. Consequently
one may discard rows with this part above $X^{.1}$ at cost
$10\epsilon+o(1)$. On those retained the product of the
primes above $X^\epsilon$ exceeds $X^{.25}$.

Give every prime above $X^\epsilon$ a color among $K_0$
colors. There is a choice for which repeated colors on
two distinct such prime divisors of $W$ occur on at most
$O(\epsilon^{-2}/K_0)$ of all rows. Indeed independent
uniform colors have this expected bound since $W\le5X$.
Fix a choice with this bound and omit the exceptional rows.
The number $K_0$ is fixed for fixed $\epsilon$, and can be
made arbitrarily large.

Order the remaining primes first by whether they exceed
$X^{.25}$, putting those that do **first**, then by color.
Take the first primes up to and including the crossing of
$X^{.25}$ by their product $v$, and put $u=W/v$.
Then
$$
    (gu,v)=1,\qquad v\ge X^{.25},\qquad u\gg X^{.265}.        \tag{8}
$$
In fact if a prime above $X^{.25}$ occurs the first one
suffices and $u\gg X^{.265}g^2$. Otherwise $v\le X^{.5}$
and $u\gg X^{.5}/g$.

This describes a disjoint union of a bounded number
(depending only on $\epsilon,K_0$) of separated conditions
on $u$ and $v$, apart from their product interval and
congruence. Specify the set of colors present, the side of
$X^{.25}$ for each and the last color used in $v$.
Require $v$ to be the product of exactly the indicated
distinct large primes in its initial segment, with
$v\ge X^{.25}$ and $v$ divided by the prime of the last
color below $X^{.25}$. At $u$ require exactly the other
large primes, also simple. Enforce the upper cutoff
$X^{.735}/g^3$ on both factors separately. All restrictions
on small primes are at $u$. This proves uniqueness in both
directions, with no varying comparison between prime
factors of $u$ and $v$.

## 5. Spectral norm and rank on a box

Fix a small constant $0<\xi<1/10$. Split $u$ into intervals
$[A,(1+\xi\tau)A)$ by a geometric grid. In each use only
the common interval of $v$ for which the product $uv$
belongs to the desired interval of $W$ for all real $u$
in the box. The omitted rows have $W$ within
$O(\xi\tau X/g)$ of a boundary, hence cost
$O(\xi+1/N)$ overall, since representations are unique.
This argument also allows the subinterval in (1).
Write $B'=X/(gA)$. The $v$ interval is contained in
$[B'/2,5B']$ and has length $O(\tau B')$. In a nonempty
box (8) yields the length parameters
$$
   T_1=\xi\tau A/H\gg_\xi X^{.065},\qquad
   T_2=\tau B'/H\gg X^{.05}.
$$

Fix a unit $a$ modulo $H$ and use the two progressions
$u\equiv a$, $v\equiv x/a\bmod H$. Form the matrix
$$
                   F_{uv}=e(l C u v/2^n)
$$
on the full intervals along those two progressions.
After multiplication by row and column unit factors, this is
the Fourier matrix $e(c'ij/q)$ on intervals of integer
indices, where
$$
  q=2^{n-v_2(lCH^2)},\qquad (c',q)=1,\qquad
                          X^{.0008}<q\le2X^{.04}.
$$
In particular
$$
                    \|F\|_{\rm op}\ll\sqrt{T_1T_2/q}.        \tag{9}
$$
Indeed the full $q$ by $q$ matrix has norm $\sqrt q$ by
orthogonality, and repeating residues in the two coordinates
costs the square roots of the two maximal multiplicities
$O(T_i/q)$, even when the actual $v$ interval is shorter.

Let $a_u,b_v$ be the separated indicators from §4 and put
$$
       L_{uv}=a_u b_v e(-l\varphi(gu)\varphi(v)/2^n).
$$
By (5) the active rows have $l\varphi(gu)$ divisible by
$2^{v_2(lC)+D_*}$. There are consequently at most
$2^{n-v_2(lC)-D_*}$ distinct nonzero rows. Thus
$$
     \operatorname{rank} L\le 64 q 2^{-D_*},\qquad
     \|L\|_{\rm F}\ll\sqrt{T_1 M_a},
$$
where $M_a$ counts the allowed $v$ in the second progression,
and $64$ covers $v_2(H)\le3$. By the singular value
decomposition and Cauchy, the sum of the entrywise product
of $F$ and $L$ is bounded by
$$
     \|F\|_{\rm op}\sqrt{\operatorname{rank} L}\,\|L\|_{\rm F}
        \ll 2^{-D_*/2} T_1\sqrt{T_2 M_a}.                    \tag{10}
$$
Conjugating a matrix to use the usual Hermitian inner
product does not affect these norms.

As $a$ ranges over the units, the $v$ classes are distinct.
All allowed $v$ have no prime factor through $X^\epsilon$.
Consequently
$$
                \sum_a M_a\ll_\epsilon \tau B'/m
                                     = H T_2 O_\epsilon(1/m).
$$
For completeness, take $L_0=X^{\epsilon/2}$ and let
$G=\sum_{d\le L_0}\mu^2(d)/\varphi(d)$. This is
$\gg\ln L_0$, since removing multiples of squares $a^2$,
$a\ge2$, from the harmonic sum costs at most the fraction
$\sum_{a\ge2}a^{-2}<1$. On the squarefree indices through
$L_0$ solve by inversion
$$
     \sum_{d:j\mid d}\lambda_d/d=\mu(j)/(G\varphi(j)).
$$
Then $\lambda_1=1$ and $|\lambda_d|\le d$, by the inversion
formula and the definition of $G$. Extend the weights by zero.
The square $(\sum_{d\mid v}\lambda_d)^2$ equals one for every
allowed $v$. Summing over the whole interval of length $L_v$
gives the upper bound
$$
     L_v\sum_{d,e}\frac{\lambda_d\lambda_e}{[d,e]}
                      +O(L_0^4)\ll \tau B'/\ln L_0 +L_0^4 .
$$
Indeed $1/[d,e]=(de)^{-1}\sum_{j\mid(d,e)}\varphi(j)$ gives
the quadratic form $1/G$. The rounding cost is negligible
since $\tau B'\gg X^{.19}$. This proves the count without
a distribution theorem on the classes modulo $H$.

Sum (10) over $a$ by Cauchy. The result for the box is
$$
     \ll_\epsilon 2^{-D_*/2}m^{-1/2} H T_1 T_2
      \ll_\epsilon 2^{-D_*/2}m^{-1/2}\xi\tau N .
$$
There are $O(m/(\xi\tau))$ boxes. Thus the total normalized
sum over any one fixed color pattern is
$$
                  O_\epsilon(m^{1/2-.74\ln2})=o(1),
$$
using $1/2-.74\ln2<0$. The number of patterns is fixed
before passing to the limit. This completes the estimate
for the nonexceptional part of the second branch.

Combining §§2–5 bounds the limsup in (1) by
$10\epsilon+O(\epsilon^{-2}/K_0)+O(\xi)$ with absolute
implied constants. First let $K_0\to\infty$, then
$\epsilon,\xi\downarrow0$. This proves (1) without the additional record.

## 6. Truncating the record at odd primes

Write $D=2^{J+1}$ and split the multiplier in §1 according
to $w=r\bmod D$. Fix $w$ for the moment as a parameter.
The remaining multiplier $G_{0,w}(r)$ depends on the odd
records and has modulus at most one. We construct an
approximation $G_{1,w}$ using only odd denominators.
Suppressing the index $w$, for $T=X^{.00001}$ it satisfies
$$
    G_1(r)=\sum_{\alpha} c_\alpha e(\alpha r),\qquad
      \sum_{\alpha}|c_\alpha|\le T,
      \qquad \operatorname{den}(\alpha)\le T,                 \tag{11}
$$
and $\mathbb E_r|G_0-G_1|=o(1)$ over the original rows.
The denominator means the reduced denominator modulo one.
We need a further bound after a bilinear substitution.
For $a,b$ units modulo $H$ with $ab\equiv x\bmod H$, write
$$
  r(i,j)=\frac{(a+Hi)(b+Hj)-x}{H}
         =\frac{ab-x}{H}+bi+aj+Hij.
$$
Let $M$ be the product over the recorded primes of $p$
to its cap exponent. With $i,j$ independent uniform
modulo $M$ we require
$$
                     \|G_1(r(i,j))\|_2\le 1+o(1).            \tag{12}
$$
The parameters here can include any fixed choices of $a,b,w$
and any of the original forms used in the record. The pointwise
error majorant below is independent of $w$. Thus the mean
approximation on actual rows remains valid with $w=r\bmod D$.

We give the proof of both bounds. At each prime first remove
the levels forced by the gcd of the two coefficients of each
affine form. A constant record, including any identically
zero form, can simply be kept. At any positive additional
depth $k$ a possible test in $r$ uses just one residue
modulo $p^k$ since an affine form still capable of hitting
has invertible slope. In independent uniform residues of
$r$ the chance of a hit at that depth among all forms is
$O(J/p^k)$. In the bilinear model of (12) it is
$O(J(k+1)/p^k)$. For $p\mid H$ the derivative $b+Hj$ is
a unit. Otherwise one prescribes a product of two independent
uniform residues modulo $p^k$. Group the first residue by
valuation $s<k$. The chance for that valuation and a successful
second residue is at most $p^{-s}p^{-(k-s)}$. The zero
residue for the first factor costs $p^{-k}$, as claimed.

Divide the primes into blocks $2^{w/2}<p\le2^w$ for
$w=J,J/2,J/4,\ldots$ until $1\le w<2$. At each prime
evaluate a test of the record first with zero additional
levels and then add successive differences as the additional
cap increases. At depth $k$ the difference has norm at most
two and vanishes unless some label hits at that depth.
In each block retain mixed differences of total depth less
than $R=\lceil C_0J\rceil$, with $C_0$ a sufficiently large
absolute constant. The error in this block is bounded by
$$
  E_w=\sum_{\sum_p k_p=R}
           2^{\#\{p:k_p>0\}}
              \prod_{p:k_p>0}
              \mathbf1_{\text{some label hits at depth }k_p}.
$$
Terms beyond the available depth are omitted. To see the
bound, order the primes, stop at the first coordinate where
the sum of depths reaches or passes $R$, and telescope that
coordinate from the first excluded depth to its last depth.
This costs at most two and requires a hit at the first
excluded depth. Leave later coordinates exact. Products of
the block truncations therefore have error at most
$\prod_w(1+E_w)-1$, by expanding each truncated operator as
the exact one plus its error.

In either independent model of the preceding paragraphs,
use $z_0=3/2$. In the square of $E_w$, for two positive
or zero depths with maximum $k>0$, the corresponding event
requires a hit at depth $k$. There are $2k+1$ such depth
pairs. Therefore
$$
 \mathbb E E_w^2
 \le z_0^{-2R}\prod_{p\text{ in the block}}
  \left(1+O(J)\sum_{k\ge1}
              (k+1)^2(z_0^2/p)^k\right)
                   \le z_0^{-2R}\exp(O(J)).
$$
The last estimate uses $p\ge3>z_0^2$ and bounded reciprocal
prime mass in each block. By independence over blocks and
the triangle inequality the total error in $L^2$ is at most
$\prod_w(1+\|E_w\|_2)-1=e^{-\Omega(J)}$. This proves (12).

For the retained expansion and the positive error bound,
the total modulus of any one term is at most
$2^{R\sum_w w}=\exp(O(C_0J^2))$. The number of terms
including all residue choices and norm factors is at most
$\exp(O(C_0J^2))$ as well. Indeed in each block one can
encode the positive depths by a list of at most $R$ primes
with repetitions, and sum the logarithmic costs over $w$.
One can expand a periodic term into residue indicators at
its own modulus, whose normalized Fourier coefficient sums
are each one. Choose $c$ in $J$ small enough for these
bounds to give (11). The expected positive majorant on
the actual rows differs from its independent-residue mean
by at most $\exp(O(C_0J^2))/N$, by rounding each residue
count. This proves the asserted approximation in mean.

## 7. Preserving the spectral estimate

Make the exclusions in §§2–5, including the boundary omissions,
with the original multiplier still present. They cost the same
upper bounds since the multiplier has modulus at most one.
On the retained rows replace it by $G_{1,w}(r)$ with
$w=r\bmod D$, paying the error of §6 once by uniqueness
of the factorization.

In §3 use (11) and expand each indicator of $r\bmod D$
by finite Fourier inversion. This inserts additive twists
$e((\alpha+b/D)(up-x)/H)$ at total coefficient cost $DT$,
since a single class has Fourier coefficient sum one. On
the prime progression the step frequency $lD_uH/2^n$ acquires
the summand $(\alpha+b/D)u$. Its denominator remains a multiple
of $Q$ since $\operatorname{den}(\alpha)$ is odd and $D\mid Q/2$.
It is at most $QT$. Thus in both geometric sum estimates in
§3 one need only replace the bound $O(2^n)$ by $O(2^n T)$.
The possible exceptional differences still require divisibility
by $Q$. The power saving $X^{-.0002}$ in (7) remains valid
with this change and absorbs the cost $DT=X^{.00001+o(1)}$.

In §5 use the Fourier matrix multiplied entrywise by
$G_{1,w}(r(i,j))$ with $w=r(i,j)\bmod D$, keeping $L$
unchanged. We prove (9) for this new matrix. Consider first
the kernel on two copies of the finite group
$\mathbb Z/q\mathbb Z\times\mathbb Z/M\mathbb Z$ with
probability counting measure. Suppressing the separate
row and column factors of modulus one in §5, its form is
$$
      e(c'ij/q) K_{i\bmod D,\,j\bmod D}(s,t),
    \qquad K_{a',b'}(s,t)=G_{1,r(a',b')\bmod D}(r(s,t)),
$$
where $(i,s)$ and $(j,t)$ are the two group arguments.
Each odd-coordinate operator $K_{a',b'}$ has norm at most
$1+o(1)$ by the Hilbert–Schmidt bound (12).

The norm of the full kernel is at most $(1+o(1))/\sqrt q$.
Indeed $D^2\mid q$. For a test $f(j,t)$ put
$$
  f_{b'}(i,t)=\frac1q\sum_{j\equiv b'\bmod D}
                              e(c'ij/q) f(j,t),
$$
where $j$ runs modulo $q$. At $i$ the output is the sum
over $b'$ of $K_{i\bmod D,b'} f_{b'}(i,\cdot)$.
Replacing $i$ by $i+q/D$ keeps $i\bmod D$ fixed and
multiplies the summand at $b'$ by $e(c'b'/D)$.
These are distinct characters of the translation group.
Thus the summands are orthogonal over $i,s$. By the odd
operator bounds and Parseval, the squared output norm is
at most
$$
   (1+o(1))\sum_{b'}\|f_{b'}\|_2^2
                    =(1+o(1))\|f\|_2^2/q.
$$
In particular disclosing the first $J+1$ dyadic digits
of the row costs no factor in the spectral estimate.

Expand this kernel in orthonormal characters, conjugating
the characters in the second argument. The coefficient matrix
has the same operator norm. Each $e(\alpha r(i,j))$ in
(11) is separately periodic in $i,j$ modulo the odd
denominator of $\alpha$. Thus, on restricting to integer
$i,j$ in the box, the only frequencies on either side are
$$
     b/q+\beta\pmod 1,\qquad 0\le b<q,\qquad
      \operatorname{den}(\beta)\le T\quad\text{odd}.
$$
Different group frequencies give different frequencies here by
coprimality, and their circular distances are at least
$1/(qT^2)$. To evaluate the kernel on the intervals, multiply
its coefficient matrix on the two sides by the matrices
of these character values and their adjoints. On an interval
of length $L'$ each such evaluation matrix has squared norm
at most
$$
                 L'+O(qT^2\ln(2qT)).
$$
Indeed the Gram entries off the diagonal are geometric sums
bounded by the reciprocal distances. Ordering frequencies
by circular distance bounds each absolute row sum by the
displayed quantity. Here $qT^2\ln(2qT)=o(\min(T_1,T_2))$.
Consequently the resulting operator norm on the two intervals
is $O(\sqrt{T_1T_2/q})$, proving (9) with the multiplier.
All the remaining estimates of §5 are unchanged.

Finally the true omitted angle is controlled by these records.
At any incoming remote site $w$ use
$$
          V(w)=w(F_P(w)-F_{2^J}(w))-\chi(w)
                                      +O(Xm2^{-J}).
$$
The error follows by summing reciprocal prime factors above
$2^J$. The prime 2 in the products and in the coprimality
test has fixed status on this progression. Freeze the prefactor
$w$ at the first row, costing $O(d_0N)$ at each incoming
site. Use the first $2J$ omitted positions in each of the
four remote columns. The tail beyond them costs
$O(X2^{-L-2J})$ by geometric summation using $V(w)\le w$.
Since $X2^{-L}\le m^{O(1)}$, the total angular error is
$$
          O\big(m^{O(1)}(2^{-J}+d_0 N/X)\big)=o(2^{-J/4}).
$$
The reference correction is constant in the row variable.
This proves the asserted mixed version of (2).

The same record can supply the true contribution through
proper divisors $d\le2^J$ simultaneously. Use the first
$20J$ slots at the four remote columns. Each divisibility
test and the complementary eligibility are determined by
the capped valuations, including the extra level when a
prime power divides $d$. All these $d$ are proper and the
later weighted terms cost $O(2^{-20J}2^{2J})$. The initial
and omitted records together fit within $100J$ labels.
Thus the cancellation (1) persists against the exponential
of any linear combination of this low contribution and the
true omission with coefficients bounded by $2^{J/4}$.

## 8. Prescribing odd divisibility and the powers of two it supplies

Let $B$ be supported on primes above $P$, with
$$
            B\le X^{.015},\qquad \log_2 B\le n-.001m.          \tag{13}
$$
Suppose the class $B\mid z$ is compatible with the trial.
On this class take the **conditional** uniform row average.
For $B_1\mid B$ with $(B_1,B/B_1)=1$, retain just the original
summands with $B_1\mid d$, writing
$$
        V_{B_1}(z)=
        \sum_{\substack{d\mid z,\ 1<d<z,\ B_1\mid d\\
                             (z/d,\Pi)=1}}\varphi(d).
$$
Then (1) holds for $V_{B_1}(z)$ on this class, still with
the record multipliers of §1. In particular all the retained weights
are divisible by $2^{w(B_1)}$, where
$$
                    w(B_1)=\sum_{p\mid B_1}v_2(p-1).
$$
The bound is uniform even for growing $w(B_1)$ under (13).
The version with $B_1=1$ uses the entire original slot.

Here are the details. Put $L_1=B/(B,d_0)$, and on the
chosen class write $r=r_0+L_1s$. The new stride is
$d'=d_0 L_1$, the new length is $N'=N/L_1+O(1)$ and the
new fixed gcd is $g'=(z_*+d_0r_0,d')$. We have
$B\mid g'$ and
$$
         g'=L_1 g_1,\qquad 1\le g_1\le d_0\le X^{.145},
       \qquad H'=d'/g'=d_0/g_1 .
$$
Use $W'=z/g'$ and $\tau'=d'N'/X\asymp\tau$, so
$\tau'/H'\asymp g_1 X^{-.2}$.
For every $p\mid B$ the exponent in $d'$ is exactly $v_p(B)$
because above $P$ the original stride has at most the simple
factor $p_*$. Thus the chance of an additional exponent
in $z$ is at most $1/p+O(1/N')$. The sum of these probabilities
is $o(1)$ since $\omega(B)=O(m/\ln m)$ and $p>P$.
Outside this exception the condition $B_1\mid d$ is equivalent
to avoiding all primes of $B_1$ in the complementary divisor.
We may therefore work with this latter version on the whole
class, by changing a bounded test on only $o(1)$ of the rows.

Write $F(B_1)=\prod_{p\mid B_1}(1-1/p)$ and
$C_0=g'F_P(g')$. The new formula (3) for $W'=uv$ is
$$
          C_0 F(B_1)u v-\varphi(g'u)\varphi(v)
                               -\mathbf1_{(g',\Pi B_1)=1}.
                                                               \tag{14}
$$
This uses the same divisor identity as §1 with the larger
set of forbidden complementary primes. The coefficient
$C'=C_0 F(B_1)$ is integral and
$$
 v_2(C')=v_2(C_0)+w(B_1)\le o(m)+\log_2 B,
              \qquad v_2(\varphi(g'))\ge v_2(C').
$$
Indeed $g'$ has the same bound on its power of two as $d_0$,
the odd primes above $P$ that divide $g'$ contribute nothing
to $v_2(C_0)$, and the small-prime sum was bounded in §2.
The additional powers of two in $C'$ are supplied also by
$\varphi(g')$, so there is no loss of $D_*$ in (5).

For precision we verify the remaining size conditions in
the proof. In (4) omit primes dividing $d'$ from $M(w)$.
The added excluded primes above $m^4$ have reciprocal mass
$O(m^{-3})$. The rounding errors in §2 remain negligible
because $N'\gg X^{.785}$. Omit also rows of $W'$ containing
a prime above $X^\epsilon$ dividing $g'$, at cost
$O(m(X^{-\epsilon}+1/N'))$ by single-prime counting.
This ensures $(g'u,v)=1$ when using the large primes of §4.
Any such restriction on factors can be imposed on $u,v$
separately. Condition (13) gives the lower bound
$X^{.0008}$ for both dyadic denominators as before.

Use the threshold $X^{.735}/g_1^3$ and the Vaughan parameter
$\lfloor X^{.245}/g_1\rfloor$ in §3. Primes above the threshold
are coprime to $d'$ since its prime factors are at most
$\max(2m^3,B)$. For $Y=X/(g'u)$ the relevant length is now
$R=\tau'Y/H'=N'/u\gg X^{.535}/g_1^2$ in this branch.
The two lengths in the bilinear estimate are again at least
a constant times $X^{.045}$. All powers in §3, including
the saving with (11), thus remain valid.

In the other branch $v\ge X^{.25}$ and, when it consists
of just one prime above $X^{.25}$,
$$
                   u\gg X^{.265}g_1^2/L_1\ge X^{.25}.
$$
Otherwise $u\gg X^{.5}/g'\gg X^{.34}$. The retained product
of large primes is still sufficient for the construction
since $W'\gg X^{.84}$. Both length parameters in §5 are
$\gg_\xi X^{.05}$, sufficient also for §7. The
records of the original row are just records of affine forms
in the new row $s$. This completes the proof for the stated
products of entire prime powers.

### Simultaneous sums at nested odd divisors

For fixed $k$ prescribe a chain
$$
             1=B_0\mid B_1\mid\cdots\mid B_k=B
$$
using entire prime powers, with each
$w(B_j)-w(B_{j-1})\to\infty$. Then the $k+1$ turns
$2^{-n}V_{B_j}(z)$ have joint limiting product Haar law
on $B\mid z$. Every fixed nonzero joint Fourier coefficient
tends to zero even with the multiplier of §1. The same holds
for the disjoint sums obtained by taking consecutive differences
and the last member of the chain, since that is an invertible
integer transformation. In particular, the unmodified slot
and one such prescribed sublist are asymptotically independent.

Indeed let the fixed integer coefficients be $a_0,\ldots,a_k$
and let $j$ be the first nonzero index. In (14) the new
coefficient of $uv$ is the integer
$C''=C_0\sum_i a_i F(B_i)$. Its exact valuation for all
large scales is
$$
                   v_2(C'')=v_2(C_0)+w(B_j)+v_2(a_j),
$$
by the strict separation of the valuations. The coefficient
of the product of totients is now $-\sum_i a_i$. Thus the
power of two available in that term exceeds $v_2(C'')$
by at least $D_*-O_a(1)$ on the retained event, counting
a zero product coefficient as having infinite valuation.
The estimates of §§3 and 5 use only this gap and the
denominator bounds, both of which persist. This proves the
joint claim.

The term linear in $z$ in the divisor identity is essential
here. It supplies the Fourier matrix in §5. In the full
remote differences its slope can cancel between addresses,
so the single-slot estimate leaves open cancellation for
their recombination.
