# The nonlinear term at an early input

Use the [original odd pairing](paired-disjoint.md). The linear
term in $V(z)=zF_P(z)-\chi(z)-\varphi(z)$ cancels in the
comparison at every common slot. Here we prove cancellation
for **the totient itself** at a single prescribed remote input
in a range of early slots. The result has no restriction on the
start, beyond taking account of the power of two already forced
by the progression. This complements the
[middle digit estimate](paired-intact-chirp.md).

## 1. Statement

Use [the slot argument](paired-intact-slot-rank.md) at
any fixed start. Thus $z=z_*+d_0r\in[X,5X]$, $N\le r<2N$,
$$
 g=(z_*,d_0),\quad H=d_0/g,\quad x=z_*/g,\quad W=z/g=x+Hr,
 \quad \tau=d_0N/X.
$$
In particular $g\le X^{.145}$, $v_2(H)\le3$, the odd part
$H_o$ of $H$ is squarefree supported on primes through $2m^3$,
$(x,H)=1$, $\tau=X^{-.055730\ldots+o(1)}$ and $\tau/H=gN/X$.

**Theorem.** Assume $n_0=n-v_2(\varphi(g))=o(m)$, $n_0/\ln m\to\infty$.
Define $Q=2^{n_0}$ and $T=\varphi(z)/2^{v_2(\varphi(g))}$.
Take $J\to\infty$ with $J^2=o(n_0)$. Give the entire record
$\mathcal R$ of §1 of the slot argument. This includes the capped valuations
at primes through $2^J$ of up to $100J$ prescribed integer
affine functions of $r$, along with $r\bmod 2^{J+1}$.
For integers $s\le n_0$ with $s/(J^2+\ln m)\to\infty$, put
$k=n_0-s$. Then
$$
 \mathbb E_{\mathcal R}\left\|
   \mathcal L\left(\lfloor2^k\{T/Q\}\rfloor\mid\mathcal R\right)
                   -\operatorname{Unif}(\{0,\ldots,2^k-1\})
 \right\|_{\rm TV}=o(1).                                      \tag{1}
$$
Also the supremum of $|\mathbb E_r G(\mathcal R)e(lT/Q)|$
over $|G|\le1$ and all odd $l$ is $o(1)$, even with a row
interval indicator inserted. The effective depth matters.
If $v_2(\varphi(g))\ge n$ the harmonic is identically one.

## 2. A short sum for a marked factor

Fix a sufficiently small $\epsilon>0$. Let
$X^\epsilon/2\le P'\le X^{.01}$. Let $\chi$ be any
multiplicative character modulo $H_o$ and $\psi$ any
nonprincipal character of modulus $2^b$ with $b=o(m)$.
Uniformly on subintervals $I$ of $[P',2P']$ we claim
$$
 \left|\sum_{\substack{t\in I\\ t\equiv3\bmod4}}
        \chi(t)\psi((t-1)/2)t^{i\lambda}\right|
        \ll_\epsilon P' X^{-c_\epsilon},\qquad
              |\lambda|\le X^{.06},                           \tag{2}
$$
for a constant $c_\epsilon>0$. In this lemma $t$ ranges
over integers. We will use it for an upper bound on pairs
of equal residues, enlarging the set of marked primes to the
whole interval. No cancellation among the primes themselves
is presumed.

### Differencing

Put $U=P'$. Take a fixed number $k$ of weights $w_i$,
bounded by one with periods $d_i$, and a function $|f|\le1$.
For $D\le U$ take $M_i=\lfloor D/d_i\rfloor\ge1$.
Use independent shifts $s_i=d_i h_i$ with $1\le h_i\le M_i$
uniform and write $\partial_s f(t)=f(t+s)\overline{f(t)}$.
Then
$$
 \left|U^{-1}\sum_{t\in I} f(t)\prod_i w_i(t)\right|^{2^k}
 \ll_k \sum_i M_i^{-1}
      +\mathbb E\left|U^{-1}\sum_{t\in I'}
          \partial_{s_k}\cdots\partial_{s_1} f(t)\right|,     \tag{D}
$$
where $I'$ keeps every shifted argument in $I$. For one
step average the sum over translates by $d_i h$ and apply
Cauchy on their union of length $O(U)$, removing the common
factor $w_i$. Expanding the square, the diagonal costs
$O(1/M_i)$ and each positive difference has multiplicity
at most $M_i$. The remaining weights after differencing
retain their periods. Iterate and use Jensen for (D).

### The untwisted sum

First let $\lambda=0$. If the conductor of $\chi$ is at
most $X^{\epsilon/10}$, impose the additional unit conditions
by inclusion and exclusion over divisors of $H_o$ coprime
to this conductor.
On multiples of such a divisor write $t=d y$. In $y$
the induced character from the conductor and the dyadic
factor (including $t\equiv3\bmod4$) have coprime periods.
The latter sums to zero over $2^{b+1}$ since $(t-1)/2$
runs over all odd classes modulo $2^b$. Each complete
period thus contributes zero and the remainder costs
$X^{\epsilon/10+o(1)}$. There are only $X^{o(1)}$ divisors.

Otherwise take a product $R$ of prime factors of the conductor
between $X^{\epsilon/100}$ and $X^{\epsilon/50}$, possible by
the bound on the individual primes. The character on $R$
is nonprincipal at every prime there. Leave this factor as
$f$ in (D). Split the remaining modulus $H_o/R$ greedily
into blocks of size at most $X^{\epsilon/50}$ and include
the period $2^{b+1}$ as another block. The number of blocks
is bounded in terms of $\epsilon$, since each finished odd
block apart from the last is at least $X^{\epsilon/100}$.
Use their periods as the $d_i$ and take $D=U$. All are coprime
to $R$ and each $M_i\gg R$, so the joint law of the shifts
modulo $R$ is dominated by $O_k(1)$ times uniform measure.

The last normalized sum in (D) equals $|I'|/U$ times
the complete average modulo $R$, up to $O(R/U)$.
The complete average factors over the primes $p\mid R$.
For uniform shifts modulo $p$, with probability $1-O_k(1/p)$
all $2^k$ subset sums are distinct. Indeed each collision
is one nontrivial linear equation. In that case the local
sum is bounded after normalization by $(2^k-1)/\sqrt p$ by the
[Weil bound for multiplicative characters, Theorem 1.5](https://math.ucr.edu/~mcc/paper/DubProc.pdf#page=2).
For a local character of order $a>1$, use powers $1,a-1$
on the linear factors at the subset sums, according to the
conjugations. Their distinct roots have multiplicities prime
to $a$. In the collision case use one as upper bound.
Independence across primes for the comparison measure gives
$$
            \prod_{p\mid R}O_k(p^{-1/2})=R^{-1/2}X^{o(1)} .
$$
Here $R$ has $O(m/\ln m)$ distinct primes. Inserting this
in (D) proves a power saving. By partial summation it persists
for $|\lambda|\le X^\zeta$ for some
$0<\zeta<\epsilon/100$.

### Larger real frequencies

Split **all** of $H_o$ into blocks as above, include the
dyadic block and pad with periods one to
$k=\lceil 200/\epsilon\rceil$ blocks. In (D) now take
$$
         f(t)=t^{i\lambda},\qquad
         D=U(X^{\zeta/2}/|\lambda|)^{1/k}.
$$
All $M_i$ exceed $X^{\epsilon/2}$ for large scales.
Outside a proportion $O_k(X^{-\zeta/(4k)})$ of the choices
each shift is at least $D X^{-\zeta/(4k)}$.
On the interval of overlap the phase after differencing,
in radians, has monotone derivative of constant sign and
absolute value
$$
 \asymp_k |\lambda|\prod_i s_i/U^{k+1},
 \qquad\text{between constant multiples of}\quad
       X^{\zeta/4}/U\quad\text{and}\quad X^{\zeta/2}/U.
$$
Indeed apply the integral formula for iterated differences
to $\lambda/t$. The upper bound is $o(1)$. The sum is
therefore $O_k(UX^{-\zeta/4})$ by the first derivative test.
Explicitly, for phase $\theta(t)$ sum the consecutive
differences of $\exp(i\theta(t))$ against
$1/(\exp(i(\theta(t+1)-\theta(t)))-1)$. The latter weights
have supremum and total variation $O_k(UX^{-\zeta/4})$
by monotonicity of the phase increments. This proves (2)
after one more application of (D).

## 3. Uniform valuation control

Fix $0<\epsilon<.003$. Choose $B$ with $\ln m=o(B)$ and $B=o(s)$. On the physical
sample
$$
     \Pr(v_2(\varphi(gW))-v_2(\varphi(g))>B)=o(1).              \tag{3}
$$
Indeed the difference is bounded by
$v_2(W)+\sum_{p\mid W,\ p\text{ odd}}v_2(p-1)$.
The first term has bounded mean by the unit progression.
For $p\le X^{.3}$ the extra mean is $O(\ln m)$ since
rounding costs $O(mX^{.3}/N)$ and
$$
       \sum_{p\le Y,\ p\text{ odd}} v_2(p-1)/p\ll1+\ln\ln Y .
$$
To see this, sum over levels $j\ge1$. Through $2^{2j}$
the reciprocal sum at $1\bmod2^j$ is $O(j/2^j)$ by counting
integers larger than one. Above $2^{2j}$ Brun–Titchmarsh and
partial summation give $O((1+\ln\ln Y)/2^j)$. There are at
most four prime divisors above $X^{.3}$. With
$j=\lceil4\log_2 m\rceil$ the count of rows with any such
divisor equal to $1\bmod2^j$ is
$\ll N m2^{-j}+X^{.7}$. Indeed write $W=bp$ and sum over
$b\le5X^{.7}$. The prime has a prescribed class modulo $H$,
an interval of length $\le HN/b$, and $(H,2^j)\le8$.
This gives $o(N)$ exceptional rows, with remaining large
prime contribution $O(\ln m)$. Markov proves (3).

Impose the cutoff on individual factors as below. Every
excluded row violates the bound in (3), and the converse
is unnecessary. This keeps the two factors separate and
the giant prime unrestricted.

## 4. Two medium primes and a separated factorization

Reserve the giant branch $P^+(W)>X^{.735}/g^3$ for §6.
On the other branch use the following exclusions on the
original progression.

* The cost of any square at a prime $>X^{\epsilon^2}$ is
  $O(X^{-\epsilon^2}+\sqrt X/N)$.
* Require at least two primes
  $X^{\epsilon^2}<p\le X^\epsilon$, $p\equiv3\pmod4$ in $W$.
  For fixed $\epsilon$ their mean tends to
  $\frac12\ln(1/\epsilon)$ by reciprocal prime summation
  and their variance is at most the mean plus $o(1)$.
  All are units modulo $H$, and rounding at pairs costs
  $O(X^{2\epsilon}/N)$. Chebyshev gives loss
  $O(1/\ln(1/\epsilon))$ as $\epsilon\to0$.
* Color all primes $>X^{\epsilon^2}$ with $K_0$ colors and
  require no repeated color among these divisors. Some
  deterministic coloring loses $O(\epsilon^{-4}/K_0)$
  of all rows, by independent coloring and
  $\omega_{>X^{\epsilon^2}}(W)=O(\epsilon^{-2})$.

Let the first qualifying medium prime by color be $p_v$
and the second $p_u$. Put $p_v$ in $v$, keeping all other
primes through $X^\epsilon$ in $u$. Order the larger primes
by putting those above $X^{.25}$ first, then by color.
Adjoin to $p_v$ the shortest initial segment of these larger
primes for which $v\ge X^{.25}$. Put $u=W/v$. Discard only
failures to cross, at cost $\le10\epsilon+o(1)$ since the
part supported through $X^\epsilon$ then exceeds $X^{.1}$
by $W\ge X/g$. Use the log moment of
[§4 of the slot argument](paired-intact-slot-rank.md#4-separated-factorizations-in-the-remaining-range).
Do not impose the size bound on that part in the actual sum,
since it would couple $p_v$ with $u$.

If a prime above $X^{.25}$ occurs, the first one suffices,
so $v\le X^{.735+\epsilon}/g^3$ and
$u\ge X^{.265-\epsilon}g^2$. Otherwise $v\le X^{.5}$ and
$u\ge X^{.5}/g$. Thus both factors are at least $X^{.25}$,
both have a simple designated medium prime, $(gu,v)=1$, and
$$
       T=U(u)V_1(v),\quad
       U(u)=\varphi(gu)/2^{v_2(\varphi(g))},\quad V_1(v)=\varphi(v).
$$
Require $v_2(U),v_2(V_1)\le B$ separately,
as allowed by §3.

These choices give a bounded number of patterns at fixed
$\epsilon,K_0$. Specify the present colors, each one's
category (qualifying medium, other medium, above $X^\epsilon$
through $X^{.25}$, or above $X^{.25}$), and the last color
in the initial segment. On both factors separately require
exactly their assigned simple colored primes, respecting the
giant cutoff. On $v$ forbid every other prime, and test
both the crossing and its failure after removing its last
prime. Each product counted is a physical input with a
unique decomposition. Only
$uv\in\mathcal I_W$ and $uv\equiv x\bmod H$ are joint
conditions, where $\mathcal I_W$ is the original product
interval, possibly shortened by an interval on rows.

Use the narrow geometric grid of ratio $1+\xi\tau$ for $u$
with $0<\xi<.1$ fixed, retaining only the common $v$ interval
for each box as in §5 of the slot argument. This costs
$O(\xi+1/N)$ by uniqueness. Group boxes in ranges $u\asymp A$
of ratio two. Their $v$ values satisfy $v\asymp A'=X/(gA)$.
Each $v$ interval has length $O(\tau A')$. Any one $v$
lies in $O_\xi(1)$ boxes since the allowable $u$ interval
for that $v$ has relative length $O(\tau)$. Classes
$a\bmod H$ of $u$ pair bijectively with $x/a\bmod H$ of $v$.

## 5. Counting equal residues on both sides

For an integer frequency $l$ put $q=Q/(l,Q)$ and suppose
$q\ge2^{s/2}$. In one pattern and dyadic range count ordered
pairs $w,w'$ on one side of the same narrow box with
$w\equiv w'\pmod H$ and $F(w)\equiv F(w')\pmod q$.
Here $w=u$ or $v$, $F=U$ or $V_1$, and $Y=A$ or $A'$. Sum
over boxes and classes, calling the result $E_F$. Then
$$
                E_F\ll_{\epsilon,\xi}
                     m^{O(1)}\frac{\tau Y^2}{H}\frac{2^B}{q}.
                                                               \tag{4}
$$

Split each collision class by $f=v_2(F(w))\le B$ and by
the dyadic range $[P',2P')$ of its designated medium prime
$p$. This costs polynomial factors in $m$ by Cauchy.
Write $w=ap$ with $p$ simple. Exactly
$$
       F(w)=F(a)(p-1),\quad v_2(F(a))=f-1,\qquad
       F(w)/2^f=(F(a)/2^{f-1})((p-1)/2).
$$
Drop equality at the 2-part of $H$. For an upper count
replace the prime by any integer $t\in[P',2P')$,
$t\equiv3\pmod4$, $(t,H_o)=1$, retaining the factor
$(t-1)/2$. Require $a\asymp Y/P'=:Y_0$, $(a,H_o)=1$ and
$v_2(F(a))=f-1$. No oddness or squarefree condition on $a$
is needed. The products to be compared for equality are
$at\bmod H_o$ and $(F(a)/2^{f-1})((t-1)/2)\bmod K$ with
$K=q/2^f$.

Pairs in one box have $|\ln(at)-\ln(a't')|\ll\tau$ and
multiplicity $O_\xi(1)$ over boxes. Choose a large constant
$C_0$ exceeding four times the constant in this bound, also
large enough that $|\ln(a/a')|/C_0\le1/2$ on the enlarged
cofactor range. Use $R=\lfloor1/\tau\rfloor$ and
$$
  F_R(v)=\left|R^{-1}\sum_{j=0}^{R-1}e(jv)\right|^2
        =\sum_{|j|<R}\omega_j e(jv),\qquad
  \omega_j=R^{-1}(1-|j|/R).
$$
The kernel $F_R(\ln(at/(a't'))/C_0)$ is at least $4/\pi^2$
on the counted pairs and nonnegative on all others.
Using character orthogonality on both unit groups and
expanding the kernel bounds the count up to constants by
$$
  \frac{1}{\varphi(H_o)\varphi(K)}
    \sum_{\chi\bmod H_o,\ \psi\bmod K}\sum_{|j|<R}
       \omega_j |P_{\chi,\psi}(\lambda_j)
                   C_{\chi,\psi}(\lambda_j)|^2,
  \qquad \lambda_j=2\pi j/C_0.
$$
Here $P_{\chi,\psi}$ is the sum in (2), applied with
$\epsilon^2$ as its lower exponent and $|\lambda_j|\le X^{.06}$.
The other factor is
$$
    C_{\chi,\psi}(\lambda)=
       \sum_a\chi(a)\psi(F(a)/2^{f-1})a^{i\lambda}.
$$
For each $\psi$ take the maximum of $|P_{\chi,\psi}|$
over the other indices. The remaining sum satisfies
$$
\begin{aligned}
 \frac1{\varphi(H_o)}\sum_{\chi,j}\omega_j
                |C_{\chi,\psi}(\lambda_j)|^2
 &\le\sum_{a\equiv a'\bmod H_o}
               F_R(\ln(a/a')/C_0)\\
 &\ll Y_0\left(1+\sum_{d\ge1}
    \min\{1,(Y_0/(R H_o d))^2\}\right)
 \ll \tau Y_0^2/H .
\end{aligned}
$$
Indeed expand the square, average the characters and sum
over $j$ first. Then drop phases of modulus one and use the
geometric sum with $|a-a'|=H_o d$. We used
$Y_0\gg X^{.25-\epsilon}$, $RH_o\ll X^{.2+o(1)}$ and
$H/H_o\le8$.
The principal $\psi$ costs $O(P'^2)$ for the maximum squared.
All other $\psi$ together cost $O_\epsilon(P'^2 K X^{-2c_{\epsilon^2}})$
by (2), negligible since $K\le Q=X^{o(1)}$.
Now $1/\varphi(K)=2^{f+1}/q$, proving (4).

Within a box and compatible pair of classes collect residues
of $U,V_1$ modulo $q$. The remaining matrix is
$e((l/(l,Q))ij/q)$ on the full residue groups, of counting
norm $\sqrt q$. The squared norms of the multiplicity
vectors are the collision counts. Cauchy over boxes and
the matching classes therefore bounds the sum by
$$
          \sqrt{q E_U E_{V_1}}
                \ll_{\epsilon,\xi} m^{O(1)} N 2^B/\sqrt q,
                                                               \tag{5}
$$
using $\tau AA'/H=N$. Dyadic ranges and fixed patterns are
harmless. An additional requirement $r\equiv r_0\bmod d$
costs at most $d^2$ in this bound. Refine both classes
modulo $Hd$ so that $(uv-x)/H$ is determined modulo $d$.
For each pair of refinement indices the collision counts
are bounded by the unrefined ones. No coprimality with $d$
is needed.

## 6. The giant branch

Here $p=P^+(W)>X^{.735}/g^3>X^{.300}$ eventually.
Exclude any repetition of $p$, using the square count in §4.
Retain $W=up$ with $p>P^+(u)$ and $v_2(U(u))\le B$. This
cuts on $u$ alone apart from the prime endpoint, with the
valuation loss covered by (3). Now $T=U(u)(p-1)$.
At fixed $u$ the prime is in an interval in $[Y,5Y]$ of
length $O(\tau Y)$, where
$$
      Y=X/(gu)\gg X^{.735}/g^3,\quad
      R=\tau Y/H=N/u\gg X^{.535}/g^2 .
$$
Any bounds from the slot, the largest prime condition and
the giant cutoff simply shorten this interval.

If $r\equiv r_0\bmod d$, $d=2^{o(s)}$, one needs
$up\equiv x+Hr_0\bmod Hd$. With $(u,H)=1$ this is empty
or one class of $p$ modulo $H'=Hd/(u,d)$. Nonunit
classes contain no prime of this size, since all prime
factors of $H'$ are at most $2m^3+d$. Write $R'=\tau Y/H'$.
The reduced denominator of $l U(u)H'/Q$ is
$$
           Q_1=q/(q,U(u)H')\ge q/(8d\,2^B).
$$
For every interval above,
$$
 \left|\sum_{p\ {\rm prime\ in\ class}} e(lU(u)p/Q)\right|
       \ll m^{O(1)} R\left(X^{-.01}+
                              d\,2^{B/2}/\sqrt q\right).       \tag{6}
$$

To verify this repeat [§3 of the slot argument](paired-intact-slot-rank.md#3-a-single-very-large-prime)
with $H'$ and parameter $L=\lfloor X^{.245}/g\rfloor$.
In Vaughan's identity the short term misses the interval.
For the first two terms the geometric sum on fixing the
first product $a\le L^2$ is $O(Q)$ unless $Q_1\mid a$,
in which case it is $O(R'/a+1)$. The divisor multiplicities
and log weights cost powers of $m$ after summation,
using $\tau_0(Q_1)\ll m$ for the divisor function at
a power of two. Thus the cost is
$m^{O(1)}(L^2 Q+R'/Q_1)$, with $L^2 Q/R'\ll X^{-.045+o(1)}$.

In the last term both factors have size $A',B'\gg L$
in a dyadic box. The squared bilinear bound, apart from
powers of $m$, is
$$
 (R')^2\left(\frac{QH'}{\tau A'}
            +\frac{H'}{\tau B'}+\frac{(Q_1,H')}{Q_1}\right).
$$
Indeed after Cauchy two second factors sharing a first
factor differ by $O(\tau B')$ and agree modulo $H'$.
Exceptional pairs also agree modulo $Q_1$, so their count
per second factor is $O(1+\tau B'(Q_1,H')/(H'Q_1))$.
The first-factor sum is otherwise $O(Q)$ on its interval
in one class. Here $\tau L/H'\gg X^{.045-o(1)}$ and
$(Q_1,H')\le8d$. Prime powers cost
$O(\sqrt Y m^2)$, negligible by $\sqrt Y/R\ll X^{-.1675}g^{1/2}$.
Partial summation proves (6). The total $R$ over $u$ is
$O(mN)$, so (6) suffices even at the small effective depths
considered here.

## 7. Records and high bits

All exclusions have been made independently of $l$ and of
the record. Their total probability has limsup at most
$$
      O\left(\epsilon+1/\ln(1/\epsilon)
              +\epsilon^{-4}/K_0+\xi\right).                 \tag{7}
$$
Let $\mathcal E$ denote the retained sample. For every
$d\le 2^{O(J^2)}$, fixed class and $q=Q/(l,Q)\ge2^{s/2}$,
(5) and (6) imply
$$
 \left|\mathbb E_r\mathbf1_{\mathcal E}
    \mathbf1_{r\equiv r_0\bmod d} e(lT/Q)\right|
        \ll_{\epsilon,\xi,K_0}
                  m^{O(1)}2^{B+O(J^2)}\sqrt{(l,Q)/Q}.         \tag{8}
$$
All intervals may use the original normalization.

For bounded functions of the record use
[the odd-prime truncation](paired-intact-slot-rank.md#6-truncating-the-record-at-odd-primes)
with the dyadic row tag expanded by residue indicators.
It gives a linear combination of at most $2^{O(J^2)}$
residue tests of moduli at most $2^{O(J^2)}$ with coefficient
sizes at most $2^{O(J^2)}$. The error is bounded pointwise
by a common nonnegative function of mean $o(1)$ on the original
rows. This is valid uniformly in extra parameters of the test.
In particular when the bounded test is a trigonometric
polynomial in an external angle $y$, the coefficients of
the residue tests are trigonometric polynomials in $y$ of
the same degree, with these supremum bounds. This follows
from the linear record differences in the cited construction.
The truncation error must be charged once on the original
sample, before any sum over frequencies. With a single
frequency (8) proves the claimed cancellation after (7)
is made arbitrarily small.

For (1), choose any union of $2^{-k}$-cells separately for
each record. Enlarge at each endpoint by
$w=2^{-k-s/4}$ on the circle, convolve the resulting union's
indicator with the normalized Fejér kernel of order
$M=\lfloor2^{k+s/2}\rfloor$, and divide by $1-O(1/(Mw))$
using the standard tail bound. The resulting polynomial
majorizes the selected union and is bounded by two.
Its Haar integral differs from the union's length by
$O(2^{-s/4})$ uniformly.

Subtract that polynomial's Haar mean before applying the
record truncation, retaining zero constant coefficient.
For each resulting residue test its coefficient polynomial
has Fourier $\ell^2$ norm at most $2^{O(J^2)}$ by Parseval.
For $0<|l|<M$ the hypothesis on $q$ in (8) holds and
$$
               \sum_{0<|l|<M}(l,Q)/Q
                     \ll (1+\ln M) M/Q\ll m2^{-s/2}
$$
by grouping according to the 2-adic valuation. Cauchy and
(8), summed over the residue tests, therefore cost
$m^{O(1)}2^{B+O(J^2)-s/4}=o(1)$, with constants at fixed
$\epsilon,\xi,K_0$. This bounds the expected excess over
the desired uniform probability by $o(1)$ plus (7).
The maximizing union can be chosen separately on each
record, which gives conditional total variation.
First send $K_0\to\infty$, then $\epsilon,\xi\downarrow0$.

## 8. The true omission and the rest of the nonlinear sum

For either reference use the [original turns](paired-intact-point.md)
$A=D_L^t(2r)-D_m^t(i)$, $Y=D_\infty^t(2r)-D_\infty^t(i)$
and $U_*=A-Y$. Put $b=\ln m$ in this section.
In addition to $\mathcal R$ allow the following data, for any
positive integers $a\to\infty$ with $a^2=o(s)$.
Set
$$
       K=8\lceil a+\sqrt b\rceil,\qquad Y_*=m\exp(K).
$$
At the four remote inputs of every slot $L+j$, $1\le j\le K$,
give all prime incidences for $P<p\le Y_*$, where $P=m/10$.
Write $\mathcal R^+$ for the enlarged record. Both conclusions
of §1 still hold with $\mathcal R^+$, and there is an estimator
$\widehat U$ determined by this record with
$$
                   \mathbb E|U_*-\widehat U|=o(2^{-2a}).       \tag{9}
$$

For (9) include the fixed reference tail exactly. Use
[the omitted-prime calculation](paired-poisson.md#2-reduction-to-individual-large-primes)
without linearizing the product. The prime $p_*$ in the
step can be included at every retained input even if
$p_*>Y_*$, since its incidence is constant in the row.
For all other primes above $P$ each incidence has probability
at most $1/p+1/N$. Thus the expected sum of reciprocal prime
divisors above $Y_*$, excluding $p_*$, is
$O(1/Y_*+b/N)$. For the discarded slots through $L+3m$ the
same sum above $P$, including $p_*$, is $O(1/P+b/N+1/p_*)$.
At each retained site $w$ use
$$
   V(w)=wF_P(w)\left(1-\prod_{p\mid w,\ p>P}(1-1/p)\right)-\chi(w)
$$
with the indicated product truncated as above and with $w$
in the prefactor replaced by its value at $r=N$.
Both $F_P$ and $\chi$ are fixed along the progression.
Since $X2^{-L}\le 2m\exp(\sqrt b/4)$, the total mean error
is at most a constant times
$$
 m e^{\sqrt b/4}
 \left(Y_*^{-1}+b/N+\tau+2^{-K}/P+2^{-3m}\right)+2^{-L},
$$
using $V(w)\le w$ at the far end. This proves (9).

For $K>b$ the conditional estimates follow directly from
§7 with $J$ enlarged to $J+\lceil4K\rceil$, still with
square $o(s)$. All extra incidences are in that record.
For $K\le b$, expand a bounded record test
by successive differences as in §7. Treat the extra
incidences as a separate block. At prime $p\ne p_*$ they
are supported on a union of at most $4K$ classes modulo $p$.
In independent uniform residues their number $D$ of hit
primes has mean
$$
       \mu\le 4K\sum_{P<p\le Y_*}1/p
             \ll K\ln(1+(K+O(1))/b)\ll K^2/(b+K)
$$
by partial summation. Take an integer $R$ with
$1+\mu=o(R)$ and $R(b+K)=o(s)$.
Stop at order $R$ exactly as in
[the occurrence expansion](paired-poisson.md#3-which-primes-can-have-two-labels).
The pointwise error majorant for this block is
$2^R\binom DR$. Its second moment tends to zero, since
$\binom DR\le 4^{-R}5^D$ and $\mathbb E25^D\le\exp(24\mu)$.
The same second moment bound up to $o(1)$ holds on the
physical rows by expanding the **square of the binomial**
and using CRT. There are at most $(2+8KY_*)^{2R}=2^{o(s)}$
weighted tests and rounding costs $O(1/N)$ per test.

The original odd-prime error majorant also has second moment
$o(1)$ on rows, by the block second moments of
[§6 of the slot argument](paired-intact-slot-rank.md#6-truncating-the-record-at-odd-primes)
and the same CRT transfer for squares. There are only
$2^{O(J^2)}$ weighted tests before squaring. Thus even
when the blocks share primes, the sum of the two error
majorants and their product has mean $o(1)$ by Cauchy.
This bounds the joint error by applying the two expansions
on separate record coordinates, extending the test arbitrarily
with the same bound to incompatible data. All retained
tests together cost $2^{O(J^2)+o(s)}=2^{o(s)}$ in number,
coefficients and moduli. This changes $O(J^2)$ to $o(s)$
in (8) and the final Parseval estimate, as required.

### Removing just one totient

The selected slot is common since $n\le n_0+\log_2 g<L$.
At every common slot the signed comparison cancels the
affine and constant terms in $V$ by
[the disjoint identity](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Thus if the selected input has sign $\sigma$ in the
proper-divisor expression, its nonlinear contribution is
$P_z=-\sigma2^{-n}\varphi(z)$. Define
$$
             H(Z)=\mathbb E|\mathbb E[e(Z)\mid\mathcal R^+]|.
$$
If either $|\mathbb E e(A)|$ or $|\mathbb E e(Y)|$ is at
least $.832$, then at all sufficiently large scales
$$
              \max\{H(A-P_z),H(Y-P_z)\}<.4193.                 \tag{10}
$$
Indeed (9) permits interchanging the two intact conditional
norms, or the two norms after deletion, up to $o(1)$.
Equation (1), taking $s'=\lfloor n_0/2\rfloor$ as the slack
if necessary, makes $P_z$ conditionally
uniform against each fixed continuous test on the circle.
Now use
[the two-rotation inequality](paired-intact-slot-digits.md#6-a-test-on-the-rest-of-the-actual-list)
with $P_z$ in place of the entire address.

If $Y$ is integral on all rows, the first $k=n_0-s$ bits
of $\{Y-P_z\}$ have the conditional total variation property
(1) for $k\to\infty$, and so do the first $a$ bits of
$\{A-P_z\}$ when $k-a\to\infty$. For the sign change in
the first assertion apply the proof of (1) with $-l$
if needed. For the second, translate by $\widehat U$ on
each record. For a union of $2^{-a}$-cells, the translated
endpoints cost $O(2^{a-k})$ on rounding outwards to the
fine grid. Enlarge first by $2^{-3a/2}$ to allow for (9),
at additional Haar cost $O(2^{-a/2})$ and exceptional
probability $o(1)$ by Markov. This proves the assertion
uniformly over the record-dependent choices of unions.

These are restrictions on the sum of all the other terms.
They still allow exact compensation at frequency one.
