# Joint concentration of a Chen increment and its real tail

Write $L=\ln X$, $B=\ln L$, and let $a_i,P_i,W_i,T_i$ be as in
[the two-edge test](chen-edges.md). For an oriented edge
$e=[n]-[v]$ with $n>v$ and $W_n=W_v$, set
$$
       A(e)=a_n-a_v,\quad P(e)=P_{n-1}-P_{v-1},\quad
       T(e)=T_n-T_v=(T_{n+2}-T_{v+2})/4.
$$
Extend by linearity and use $m=1+v_2(P)$ for entering levels.

**Claim.** For absolute $c>0$ and $C<\infty$, at every sufficiently
large scale one can have all the conclusions of
[the bounded-sum construction](chen-bounded-sums.md#1-statement)
with at most $C$ edges, and additionally
$$
              |T(y)|\le X\exp(-c\sqrt L).                      \tag{1}
$$
In particular $M=2^{\lceil\log_2(XL^{1.2})\rceil}$ divides
$P(y)$ and $0<|A(y)|\ll X$, with
$|T(y)|/2^{m(y)}\ll L^{-1.2}\exp(-c\sqrt L)$.
Visibility of the sum, or just ruling out $T(y)=0$ on
unbounded scales, is still open. The separate edges are
visible strict drops with nonzero errors.

The new estimate is a high moment for **two frequencies**.
It gives the full saving in the width of a real window in
counting matched increments of sums. We only impose the
narrow window on the final difference. This avoids needing
a lower sieve bound for two individual centers in such a window.

## 1. Inputs and normalization

Use the two samples of
[Sections 2–5 of the bounded-sum proof](chen-bounded-sums.md#2-the-two-samples-and-the-majorants).
In particular $s=\lfloor B/8\rfloor$, $\epsilon=10^{-4}$,
$G_1,G_2$ have gcd $2^s$, and all lines used in both samples
are regular. In this note $D=c\sqrt L$ is a real window
exponent, and $e(x)=\exp(2\pi i x)$ when applied to numbers.

Recall the notation on a line within one sample, suppressing
the sample index. The parameter is $z\in I$, $|I|\ll V$,
$X^\delta\le V\le X^{O(1)}$ for a fixed $\delta>0$. The two
centers are affine functions $n(z),v(z)$ in $[2.4X,2.7X]$.
Each of $n,n+1,v,v+1$ is a fixed positive integer times a
prime form, and the four roots are distinct. The increment
is an integral affine form with step
$$
             H_1=(G/2)E_*/g,\qquad
             L^{-2\epsilon}\ll |H_1|V/X\ll1 .                 \tag{2}
$$
Here $H_1$ denotes the step of the current line on either
sample. The lower bound follows from (6) of
[the slope proof](chen-sums.md#4-matching-lines-with-a-nonnegligible-slope),
and the upper bound follows directly from $|E_*|\ll HH'$.
Give each line weight $\pi=V/(E_0L^4)$ as in
[(2) of the bounded-sum proof](chen-bounded-sums.md#2-the-two-samples-and-the-majorants).
The total of $\pi$ is $B^{O(1)}$. We will use
$$
          \sum_{\mathrm{lines}\, :\, h\mid E_*}\pi\ll B^{O(1)}L^{.0002}h^{-3/4}
              \quad(1\le h\le X^\rho),                        \tag{3}
$$
where the sum is over lines with the indicated divisibility
and $\rho$ is a sufficiently small fixed positive number.

To check (3), use the small denominator calculation in
[Section 5 there](chen-bounded-sums.md#5-from-individual-progressions-to-the-whole-sample),
with $Q_*=h$. Before averaging over the earlier tuples the
$g/(tt')$ sum is
$\ll B^{O(1)}\tau(h)(h,a,b)/h$. In
[the divisor average](chen-bounded-sums.md#4-a-uniform-divisor-average)
the same proof gives
$$
                 \mathbb E_*(h,a)^{.8}\ll L^{1.6\epsilon}h^{.01}.
$$
Indeed the two removed factors cost $O(L^{1.6\epsilon})$ at this
power, and the remaining sum is bounded by
$\sum_{l\mid h}l^{.8-.9}\le\tau(h)$. Use
$(h,a,b)/h\le((h,a)/h)^{.8}$ and $\tau(h)\ll h^{.01}$.
This proves (3). All moduli fit by reducing $\rho$ as in
that section.

Set $J=\lceil100D\rceil$ and $Z=\exp(100D)$. In each line
form the variable
$$
  R(z,r)=\frac14\sum_{j=2}^{J+1} 2^{-j}
      \left(\frac{n(z)+j}{X}F_r(n+j)-
            \frac{v(z)+j}{X}F_r(v+j)\right),
$$
where $r$ is a divisibility record at primes through $Z$,
and $F_r$ multiplies $1-1/p$ for each recorded divisor of
that slot. Use the actual prefactors at $z$. On the true
record, $|R-T(e)/X|\ll 2^{-J}+L/Z=o(e^{-D})$ by the
[tail truncation](chen-edges.md#21-comparison-including-the-small-prime-tests).
For a fixed record the derivative of $R$ is $O(1/V)$.
Indeed both slopes of the centers are $O(X/V)$ by the step
formulas $cut/H\asymp G$ and common step $HH'/g$ for $2W/G$.

## 2. A nonnegative majorant with record labels

We give the Fourier argument for the finite joint measure on
$(A,R)$. It is important to retain the full integer step in $A$
when passing to a finite record.

At each prime $p\le Z$ take an independent uniform residue of
the line parameter. Record the hits on the $2J$ tail slots
and the four prime forms. Include deterministic zeros
automatically, leaving them out of all hit counts.
At $p\le8J+20$ record the whole residue. Above this threshold
at most $2J+4$ residue classes give nonempty hits. Write $r_*$
for the true record of a residue vector.
For each record $r$ with at most $b$ occupied primes in each
band above $8J+20$, let $U_r$ be the product majorant in
[the band comparison](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers).
Explicitly, use the bands $(Z^{2^{-i-1}},Z^{2^{-i}}]$ cut at
$8J+20$. Prescribe the small residues and all positive hits,
and on each band with $Y'$ other actual hits multiply by
$\sum_{l=0}^b(-1)^l\binom{Y'}l$. Take $b$ the least even
integer at least $C_3 D$ for a sufficiently large absolute
$C_3$. Set $U_r=0$ for records overflowing this cap.
Write $\mathbf1_r$ for the indicator that $r_*=r$.
The following strengthening in the independent model is useful.
$$
          \left\|\sum_r |U_r-\mathbf1_r|\right\|_2
                            \le e^{-50D}.                       \tag{4}
$$
Indeed in a band with $Y$ occupied primes and $Y\le b$ the
majorants there are exact. If $Y>b$, their total is at most
$4^Y$, by summing over subsets of the occupied primes and
bounding the alternating sum by $2^Y$. The mean of $Y$ is
$O(D)$, so $\mathbb E[16^Y\mathbf1_{Y>b}]\le
2^{-b}\mathbb E[32^Y]\le\exp(-120D)$ on increasing $C_3$.
The band product is independent, and there are $O(\ln D)$
bands. On no overflow the discrepancy vanishes. On overflow
its square is at most twice one plus twice the product of
the squared total bounds. Summing over the first overflowing
band proves (4).

Retain records $r$ in which the four prime forms survive all
primes through $Z$. For the primes $Z<p\le X^\sigma$ use the
nonnegative four-form sieve weight $w_>(z)$ from
[Section 3 of the bounded-sum proof](chen-bounded-sums.md#3-fourier-estimate-on-one-line),
with these lower primes omitted. Each term at a prime excludes
four residue classes, skipping slope and determinant divisors.
Use a sufficiently small fixed $\sigma$. On the line put mass
$$
        \frac{1}{E_0}w_>(z)U_r(z)
            \quad\text{at }(A(z),R(z,r))                       \tag{5}
$$
for integer $z\in I$ and every retained record. Sum over all
lines to obtain $\nu$. Its definition depends on the sample.

Here are quantitative conventions on expansion sizes. First
choose $\rho$ as in Section 4 below, then take $\eta>0$
sufficiently small compared with $\rho,\delta$. Choose
$\sigma$ and $c$ small enough that the expansion of
$w_>\sum_r U_r$ into signed single residue tests, keeping the
record labels, has both term count and moduli $\le X^\eta$.
Indeed the band construction costs $\exp(O(D^2))$ in both
counts and the larger sieve costs $X^{O(\sigma)}$. The same
budget suffices for the factorial moment tests
$\binom Y{b+1}$ on each band. Consequently the number of
overflowing true parameters is $O(V e^{-50D}+X^\eta)$ per
line, by rounding their CRT tests. By (2) of the bounded-sum
proof their removal costs $o(E_0 L^{-1})$ edges in total.
After this deletion the uniform edge distribution $\mu$,
with the truncated true record value as its second coordinate,
satisfies $\mu\le O(L^\lambda)\nu$, where $\lambda$ is the
small fixed exponent of the original bounded-sum construction.
All its retained edges are still individually visible and strict.

## 3. The transform on one major arc

Use frequency $\alpha$ for $A$ and $t$ for $R$, with
$|t|\le e^D$, and put $w=2+|t|$. Suppose
$$
       \alpha=a/Q+x/X,\qquad (a,Q)=1,\quad Q\le X^{2\rho},
                     \quad |x|\le X^\rho .
$$
Write $d=Q/(Q,H_1)$ and reduce $aH_1/Q$ modulo one to
$c'/d$. The contribution of the line to $\widehat\nu(\alpha,t)$
is, up to a phase of modulus one,
$$
    \pi\bigl(F_d(c';x,t)+O(X^{-\delta/2})\bigr),
$$
where
$$
 F_d(c';x,t)=\frac{L^4}{V}\int_I e(xH_1 z/X)
  \mathbb E\left[e(c'Z_*/d) w_>(Z_*)
                \sum_{r\ \mathrm{retained}}U_r(Z_*) e(tR(z,r))
         \right] dz.                                          \tag{6}
$$
In (6) $Z_*$ denotes the independent uniform residues at
all relevant prime powers, including those of $d$. It is
unrelated to the product of auxiliary primes in the line
parametrization. Indeed on each CRT term of (5) split into
classes modulo $d$ and use the common integral in $z$ with
discrepancy $O(1+|x|+|t|)$ per class by partial summation.
The total normalized error is $O(L^4 X^\eta Q(1+|x|+|t|)/V)$,
which suffices for small $\rho,\eta$.

For $j\ge1$ write
$$
  B_j(d)=\mathbf1_{d\ \mathrm{squarefree}}
             \prod_{p\mid d}\min(1,C_4 j/p)^{1/2},\qquad
  j_l=\lceil 16\ln w\rceil+l \quad(l\ge0)
$$
with $C_4$ sufficiently large absolute. We claim the following
uniform bounds, where the sum over $c'$ is over reduced residues.
$$
 \begin{aligned}
   \sum_{c'\bmod d}^{*}|F_d(c';x,t)|^2 &\le L^{o(1)},\\
   |F_d(c';x,t)| &\le L^{o(1)}\sum_{l\ge0}e^{-l/4} B_{j_l}(d),\\
   |F_d(c';x,t)| &\le L^{o(1)}\min(1,L^{2\epsilon}w/|x|),\\
   |F_d(c';x,t)| &\le L^{o(1)}w^{-4}
                            \quad(w\ge e^{\sqrt B}).
 \end{aligned}                                                 \tag{7}
$$

First separate the primes above $Z$. Their factor depends only on
the part $d_>$ of $d$ supported there and the induced character
by CRT. It is zero unless $d_>$ is squarefree with sieved prime
factors. By the band calculation of
[(4) of the one-line estimate](chen-bounded-sums.md#3-fourier-estimate-on-one-line)
it is at most
$$
             (\ln Z/L)^4 C^{\omega(d_>)}/d_>
$$
up to a constant. Its sum of squared magnitudes over the induced
numerators is thus $O((\ln Z/L)^8)$, since
$C^{2\omega(d_>)}/d_>\ll1$.
The small-prime factor has forcing cost
$P_0\ll B^{O(1)}(\ln Z)^{-4}$ for simultaneous survival,
as in [the conditioned model](chen-edges.md#21-comparison-including-the-small-prime-tests).
The term with $U_r$ replaced by $\mathbf1_r$ is therefore
$P_0$ times an expectation under independent uniform residues
avoiding at most four forbidden roots per prime. We include
all surviving records in this comparison, taking $U_r=0$
on overflow. Zero survival can be ignored. The use of (4)
for the error costs at most
$e^{-50D}$ before multiplying by $L^4$.

For the first bound in (7), project the conditional law to the
small part $d_\le$ of the denominator. Its density relative
to uniform is at most $\prod_{p\mid d_\le,\ p>8}(1-4/p)^{-1}$
times an absolute factor, hence $B^{O(1)}$ since $d\le X^{2\rho}$.
A phase of modulus one does not increase this bound. Use Parseval
on these residues together with (4), since conditional expectation
onto the residues modulo $d_\le$ contracts the unconditioned
$L^2$ norm of the error. Multiplying by the large-prime estimate
and taking the integral proves the assertion.

For the second bound start with the true term, replacing the sum
in $R$ by the first $j$ shifts. Conditional on the hit patterns
of those slots, the residue at a small prime $p$ is either
specified at a hit or uniform away from at most $2j+4$ classes.
Deterministic slots contribute no information. Thus for $p\gg j$
the expected absolute conditional additive character at that
prime is $O(j/p)$, since the chance of a hit is $O(j/p)$.
At prime powers with exponent at least two the character has
mean zero over the lifts. By independence the bound for the
character twisted by any bounded function of these patterns
contains the factor $B_j(d_\le)$. Write the full phase as the
phase through $j_0$ and the successive differences at
$j=j_l\le J$, truncating $j_0$ at $J$ when needed. The
differences have magnitude $O(w2^{-j_l})\ll e^{-l/2}$.
For the error from (4) use the full record. For each fixed $z$
this error in the twisted record sum is a function of $r_*$
since every $U_r$ is determined by $r_*$. At $p>8J+20$ the
unconditioned second moment of the conditional character
given this record is $O(J/p)$, and at smaller primes use one.
Cauchy–Schwarz with (4) therefore costs
$e^{-50D} B_J(d_\le)$, with zero contribution from nonsquarefree
denominators. This fits the series in (7) since $J\le100D+1$.
The factor above $Z$ satisfies the same product bound after
its mean is removed. The third bound follows directly from
integrating the linear phases in (6) for each record, using
(2) and $|R'(z,r)|\ll 1/V$ when $|x|\gg L^{2\epsilon}w$,
and the trivial mean bound otherwise.

For the fourth bound, if $\ln d>w^{\alpha_0/2}$ for a fixed
small $\alpha_0>0$, the second already suffices. Indeed the
terms $l>24\ln w$ contribute $O(w^{-6})$. For the earlier terms
the primes $p\le(C_4 j_l)^2$ carry only $O((\ln w)^2)$ of
the logarithm of squarefree $d$, and the rest give
$\le p^{-1/4}$ each. Otherwise use
[the marked-prime proof](chen-edges.md#22-fourier-decay-at-every-relevant-scale)
in the surviving model, leaving the primes dividing $d$ out
of the free band $(w^{\alpha_0},w^{1/2}]$. Their omitted
reciprocal mass is at most $w^{-\alpha_0/2}$, and the character
is fixed off the band. The proof there yields $O(w^{-4})$
here. For precision, keep the first $\lceil14\ln w\rceil$
shifts to make the phase truncation error $O(w^{-7})$.
Choose $\alpha_0$ sufficiently small to make the missed-hit
probability $O(w^{-6})$ and choose the fixed number of marks
so their total power saving exceeds six. The unchanged
determinant exclusion gives a power saving for every marked
prime sum, since only $O(\ln w)$ slots are tested, and the
factor $1/4$ in $R$ is constant. The regularity condition of
the input lines applies as in that proof. The contribution
of (4) is negligible. This proves (7).

## 4. Minor arcs and the joint moment

Take $\rho$ sufficiently small for
[the resonant step calculation](chen-bounded-sums.md#5-from-individual-progressions-to-the-whole-sample)
and $\rho<\delta/100$. The only arcs needed for a sample are
$$
 \left|\alpha-\frac aQ\right|\le X^{-1+\rho},\qquad
       (a,Q)=1,\qquad Q/(Q,G/2)\le X^\rho.                     \tag{8}
$$
All fractions here are on the circle. Outside (8),
$|\widehat\nu(\alpha,t)|\ll X^{-\rho/500}$ uniformly in
$|t|\le e^D$.

In fact approximate $\theta=\alpha H_1$ on each line by
$c'/d+\zeta$ with $d\le V/X^\gamma$ and
$|\zeta|\le2X^\gamma/(Vd)$ as in
[the one-line proof](chen-bounded-sums.md#3-fourier-estimate-on-one-line).
We may take $\gamma=\delta/30$. The total $\pi$ weight of lines
with $d,V|\zeta|\le X^{\rho/64}$ is
$\ll L^{o(1)}X^{-\rho/300}$ outside (8). This is precisely the
arithmetic estimate in Section 5 cited above, applied at
$R=X^\rho$. Its exceptional radius
$O(L^{2\epsilon}X^{\rho/32}/X)$ is smaller than (8).
Bound these lines trivially using (6) at zero frequency for
their masses. On any other line expand (5). The phase twist
from $tR$ costs at most $O(w)$ by partial summation for each
term. On a class of modulus $l\le X^\eta$ with $d\nmid l$
the geometric sum costs $O(d)$ as before. For $d\mid l$
we necessarily have $V|\zeta|>X^{\rho/64}$ if
$\eta<\rho/64$, and $l|\zeta|<1/2$. The cost is then
$O(1/|\zeta|)\ll V X^{-\rho/64}$ before the twist.
Take $\eta<\rho/5000$ and sum $\le X^\eta$ terms.
This proves the minor arc bound. Taking $Q=1,x=t=0$ in (6)
also shows $\|\nu\|_1\le L^{o(1)}$.

We claim that for any sufficiently large fixed integer $k_0$,
$$
  \int_{-e^D}^{e^D}\int_0^1
     |\widehat\nu_1(\alpha,t)\widehat\nu_2(\alpha,t)|^{2k_0}
                        d\alpha\,dt\ll L^{.11}/X .              \tag{9}
$$
The complement of either set (8) contributes $o(X^{-1})$
for $k_0>1000/\rho$. The two rational centers must coincide on
any intersection, since each denominator is $\le X^{\rho+o(1)}$.
Write
$$
       q_i=Q/(Q,G_i/2),\quad
       h_i=(q_i,E_*/g),\quad d_i=q_i/h_i
$$
for one line in sample $i$. These $d_i$ are the reduced
denominators in (6). For fixed $q_1,q_2$ there are at most
$s+1$ choices of $Q$, since
$$
        [q_1,q_2]=Q/(Q,2^{s-1}),\qquad
        Q/[d_1,d_2]\le2^{s-1}h_1h_2,                           \tag{10}
$$
where brackets denote least common multiples. This uses the
coprime odd parts of the two supplies.

At a common arc discard the power-saving error of (6).
Its total contribution is $o(1/X)$ by taking powers of the
absolute error separately and bounding the other transform
by $L^{o(1)}$. Denote by $F_i(a)$ the resulting transform,
including line weights and constant phases, at fixed $x,t,Q$.
Define
$$
 \begin{aligned}
       K(q)&=\sum_{h\mid q} h^{-1/4},\\
       U_j(q)&=\sum_{h\mid q}h^{-3/4} B_j(q/h),\qquad
       U(q)=\sum_{l\ge0}e^{-l/4}U_{j_l}(q).
 \end{aligned}
$$
From (3) and the second bound of (7),
$|F_i(a)|\le L^{.0002+o(1)} U(q_i)$.
Furthermore
$$
        \sum_{a\bmod Q}^* |F_1(a) F_2(a)|^2
               \le L^{.0008+o(1)} 2^s K(q_1)^2 K(q_2)^2 .     \tag{11}
$$
Indeed fix a pair of lines. As $a$ runs through the reduced
numerators, the two local numerators are the reductions
of $a$ times units modulo $d_1,d_2$. Each pair of local
values occurs at most $Q/[d_1,d_2]$ times by CRT.
Use (7) to bound the sum of squares by $L^{o(1)}$ times
this multiplicity. Use the triangle inequality for the
Euclidean norm over $a$ and sum over line pairs. By (10)
the square-root loss beyond $2^{(s-1)/2}$ is only
$\sqrt{h_1 h_2}$. For each $h_i$ the sum of line weights is
bounded by (3), since $h_i\mid E_*$. This proves (11).

A useful summable estimate is
$$
                      \sum_{q\ge1} K(q)^2 U(q)^8\ll w^{1/10}.   \tag{12}
$$
For fixed $j$, $K$ and $U_j$ are multiplicative and at $p^b$,
$b\ge1$, one has
$$
 K(p^b)\le(1-2^{-1/4})^{-1},\quad
 U_j(p^b)\le p^{-3(b-1)/4}
      \left(p^{-3/4}+\min(1,C_4 j/p)^{1/2}\right).
$$
Consequently the Euler product for $K^2 U_j^8$ is
$\le\exp(O(j/\ln(2j)))$. Each local factor through $C_4j$
is bounded absolutely, and the rest have logarithms bounded
in sum by $O(\sum_{p>C_4j}(j/p)^4)=O(j/\ln(2j))$ by the
prime counting upper bound. Apply convexity to the weighted
sum over $l$ and use $j_l\le16\ln w+l+1$. Since
$\exp(O(j/\ln(2j)))\ll\exp(j/1000)$, this gives (12).

To finish (9), use two powers of each transform for (11),
eight for (12), and for one transform use two further powers
for decay in $x$ and one for decay in $t$, by the last two
bounds of (7). Bound all other powers by $L^{o(1)}$.
At each $t$, summing over $q_1,q_2,Q$ and the reduced numerators
and integrating in $x$ gives an upper bound
$$
  \frac{L^{.004+o(1)} 2^s}{X}\,
       w^{1/5} L^{2\epsilon} w
       \begin{cases}
           1 & w<e^{\sqrt B},\\
           w^{-4} & w\ge e^{\sqrt B}.
       \end{cases}
$$
We used $d\alpha=dx/X$ and integrated the squared bound
$\min(1,L^{2\epsilon}w/|x|)$ over the real line.
The integral of the remaining $w$ factors over $t$ is
$L^{o(1)}$, and $2^s\le L^{(\ln2)/8}$. This proves (9).

## 5. Distinct increments in the same narrow tail bin

Take $k=k_0+40$ and $\lambda=1/(1000k)$ in the edge selection.
All constants needed in the moment estimate precede this choice.
Use $N=\lceil X^{.05}\rceil$ independent draws from each of
the two remaining edge samples as in
[the distinct-site argument](chen-bounded-sums.md#6-a-fixed-moment-and-distinct-sites).
The probability that all sites are distinct tends to one.
For each selection of $k$ slots in each sample consider
the pair of labels
$$
           \left(A_{\rm sum},\
                 \left\lfloor e^D T_{\rm sum}/X\right\rfloor\right).
$$
For two independent uniform selections from the same draws,
the expected conditional collision probability is
$O(L^{.13}/(Xe^D))$.

Indeed more than 40 common indices in either sample have
probability $O_k(N^{-41})=o(1/(Xe^D))$. Otherwise condition
on the index sets, cancel overlaps and fix all but $k_0$
remaining terms on each side from each sample. A collision
requires a prescribed integer difference and a window of
radius $2e^{-D}$ for the difference of the truncated real
variables. Replace the independent measures by the nonnegative
majorants (5) at a cost $O_k(L^{4k_0\lambda})$. Use Fourier
inversion for the integer difference and a constant multiple
of $(\sin(\pi u)/(\pi u))^2$ at the centered real difference
times $e^D/5$. This majorizes the window and has Fourier
transform bounded by $O(e^{-D})$ supported on $|t|\le e^D$.
After absolute values (9) proves the estimate.

By Markov one can therefore choose disjoint draws giving
$\gg Xe^D/L^{.13}$ different pairs. On the other hand,
the labels
$$
         \left(P_{\rm sum}\bmod M,\
                    \left\lfloor e^D T_{\rm sum}/X\right\rfloor\right)
$$
have at most $O_k(e^D M/2^{R_0})=o(Xe^D/L^{.13})$ possible
values, since every entering prefix is divisible by
$2^{R_0}$ and $M/2^{R_0}=XL^{1.2-2\ln2+o(1)}$.
Two sums thus have the same prefix residue and real bin but
different increments. Subtract and cancel to obtain the required
strict return on at most $4k$ disjoint edges. The individual
edge properties and odd pairing follow as in the bounded-sum
proof. This proves (1).
