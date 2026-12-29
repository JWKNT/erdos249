# Exact Fourier support and Hankel rank at every physical start

The intact first harmonic has $N^{1-o(1)}$ nonzero Fourier
coefficients and Hankel rank $N^{1-o(1)}$ at **every** start,
gap and step. The support estimate persists after a sparse
filter, and the rank estimate has a version allowing errors
on arbitrary rows. Both estimates have explicit, very small
thresholds on complex magnitudes.

The argument uses the actual integer labels. A cyclotomic
automorphism fixes the Fourier grid and changes the phase by
a terminal window. Divisibility forces this window to be trivial
on several long progressions, while it is nontrivial elsewhere.
Each progression imposes a restriction on the possible roots
of a linear recurrence.

These estimates leave open a numerical separation at frequency
one. In particular the coefficient thresholds are too small to
contradict the [Wiener norm of the omission](paired-intact-wiener.md).

## 1. Results

Use the original odd pairing and the notation of
[Routes §1](paired-intact-routes.md#1-result-at-the-original-cutoffs).
Write $m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$, $P=m/10$,
$\Pi=\prod_{q\le P}q$ over primes, $h=2p_*\Pi$, $d_0=2h$,
$N=\lfloor X^{.8}\rfloor$, $e(x)=\exp(2\pi i x)$.
For every physical start $t$, strict gap $G$ and legal step use
$$
 \begin{aligned}
   D_j(x)&=\sum_{l=1}^j 2^{-l}\Delta_h\Delta_G V(x+l),\\
   f(b)&=e(D_j(t+d_0(r_0+b))),\qquad 0\le b<M,\\
   \widehat f(s)&=M^{-1}\sum_{b=0}^{M-1} f(b)e(-sb/M).
 \end{aligned}
$$
Take any $M\ge X^{.7}$ consecutive rows inside $[N,2N)$,
starting at $r_0$, and $.9m\le j\le m$. This includes $j=L$
on the entire original row interval. Both original reference
units differ from that list by constant rotations, which do
not affect the statements below.

For $0\le s<j$, $v\in\mathcal C=\{0,h,G,G+h\}$ put
$$
 \begin{gathered}
 g_{s,v}=(t+j-s+v,d_0),\qquad \nu(n)=v_2(\varphi(n)),\\
 A=\min_{s,v}\{s+\nu(g_{s,v})\},\qquad
 W=B(A+B),\qquad d=2^{j-A-1}.
 \end{gathered}
$$
Uniformly $A\ll\sqrt{m/B}$ and $W\ll\sqrt{mB}$ by §2.

**Fourier support.** Take any sum
$P_0(s)=\sum_{i=1}^k c_i e(d_i s/M)$ with distinct $d_i\bmod M$
and nonzero complex coefficients. For absolute $c>0$ sufficiently
small and $1\le k\le cm/W$,
$$
 \boxed{\displaystyle
   \#\{s\bmod M:P_0(s)\ne0,\quad
                  |\widehat f(s)|\ge M^{-2k^2d}\}
                    \ge M\exp(-C kW).}                        \tag{1}
$$
Here and below $C$ denotes a sufficiently large absolute
constant. For $k=1$ this gives the full-grid count.
For $a\mid M$ with $a\le cm/W$, it gives the count with
$k=a$ in **each** residue class modulo $a$, by expanding
its indicator. It also applies outside any $u$ cosets of
proper subgroups whose union is not the whole grid, provided
$2^u\le cm/W$. Use a product of two-term factors vanishing
on the respective cosets.

**Hankel rank.** For a complex list $y$ on these rows write
$$
      \mathcal H(y)=(y(a+b))_{0\le a,b<\lfloor M/2\rfloor}.
$$
Allow $E\le M\exp(-C_0 W)$ arbitrary exceptional rows,
with $C_0$ sufficiently large. If $|y(b)-f(b)|\le M^{-4d}$
on every other row, then
$$
 \boxed{\displaystyle
       (E+1)\operatorname{rank}\mathcal H(y)
                           \ge M\exp(-C W).}                  \tag{2}
$$
In particular the same lower bound divided by $E+1$ applies
to the number of terms needed to approximate the list at this
precision by exponentials of arbitrary real frequencies. Each
exponential contributes a matrix of rank at most one.

## 2. Terminal valuations and the conjugate

The [proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
is
$$
  V(n)=nF_P(n)-\chi_P(n)-\varphi(n),\qquad
  F_P(n)=\prod_{q\le P,\ q\mid n}(1-1/q),\quad
  \chi_P(n)=\mathbf1_{(n,\Pi)=1}.
$$
The difference by $h$ of the first two terms is independent of
the row since $\Pi\mid h$. Thus after removal of a constant
unit the list is
$$
       f(b)=e\left(2^{-j}\sum_{s,v}
                    \epsilon_v 2^s\varphi(n_{s,v}(b))\right),
 \qquad n_{s,v}(b)=t+d_0(r_0+b)+j-s+v,                        \tag{3}
$$
where the signs $\epsilon_v=\pm1$ include the minus on
$\varphi$. Work with this rotated list throughout the proof,
rotating any approximating list by the same unit.

For odd primes set $w(q)=v_2(q-1)$. We use
$$
 \sum_{2<q\le z}\frac{w(q)}q\ll1+\ln\ln z,\qquad
 \sum_{2<q\le z} w(q)\ll z/\ln z\qquad (z\ge3).               \tag{4}
$$
The sums run over primes. The first follows from
[Weighted prime sums](prime-poisson.md#1-weighted-prime-sums).
For the second, sum counts in the classes $1\bmod 2^a$,
using Brun–Titchmarsh for $2^a\le\sqrt z$ and counting
integers for the larger powers. On the column $v=0$
and $0\le s<J=\lceil\sqrt{m/B}\rceil$ the fixed power
of two costs $O(J)$ and $p_*$ costs $O(B)$ in total.
Consequently
$$
 \sum_{s<J}\nu(g_{s,0})
       \ll J+B+\sum_{2<q\le P} w(q)(J/q+1)
       \ll J\ln B + m/B .
$$
Averaging proves the asserted bound on $A$.

Set $R=\lceil C_1 B\rceil$ with a sufficiently large absolute
$C_1$, $K=A+R$ and $H=2^{j-K}$. By divisibility all values
of (3) are $2^{j-A}$th roots of unity. As $v_2(M)\le .8m<j-K$
for large $X$, there is a cyclotomic automorphism $\sigma$
raising these roots to $1+H$ and fixing $e(1/M)$. Indeed
combine $1+H\bmod 2^{j-A}$ and $1\bmod M$ into a unit
modulo their least common multiple. Thus
$$
       F=\sigma f-f=f(f^H-1),\qquad
               \operatorname{supp}\widehat F
                 \subseteq \operatorname{supp}\widehat f.    \tag{5}
$$
Also on any Hankel submatrix the rank for $\sigma f$ equals
that for $f$ by the determinant criterion.
In $f^H$ only the addresses
$$
              s+\nu(g_{s,v})<K                               \tag{6}
$$
need attention. There are at most $4K$ of them and every one
needs at most $R$ extra powers of two in its totient to make
its term integral. Fix one address $*$ attaining $A$.

## 3. Zero progressions and a nonzero row

We work either with the list (3) or with its $k$ cyclic
translates by the distinct $d_i$ of (1). In the latter case
restrict to an interval of at least $M/(k+1)$ rows between
wrap points, so that all inputs are affine functions with
slope $d_0$ and distinct intercepts. This uses
[disjointness](paired-disjoint.md#2-disjointness-and-exact-cancellation)
on the original rows. The gcds $g_{s,v}$ are unchanged by
the translations. In the case of one untranslated list we may
use any fixed positive fraction of the rows.

For each address in (6) in each translate choose a distinct
prime
$$
             2^{3R}/R^3<p\le2^{3R},\qquad p\equiv1\bmod 2^R .
$$
Avoid all divisors of $M d_0$ and all nonzero differences of
intercepts. There are enough primes even to repeat this
choice $m+1$ times with disjoint prime sets. Indeed the
[prime pool estimate for powers of two](harman.md#1-the-prime-input-including-powers-of-two)
with endpoint $2^{3R}$ supplies $\gg 2^{2R}/R$ primes, and
the exclusions and requests cost $m^{O(1)}$ with a fixed
exponent independent of large $C_1$.

Forcing each prime to divide its input fixes one row
progression by CRT. Its modulus $D$ satisfies
$$
            (D,M)=1,\qquad \ln D\ll k K R\ll k W .             \tag{7}
$$
Every $f^H$ on the chosen translates is now one, so all
the corresponding $F$ values vanish. Choose $c$ in (1)
sufficiently small that the resulting progression on the
interval has length at least $X^{.65}$.

Next remove the one divisibility at the address $*$ on
the first translate. Let $D'$ be the remaining modulus,
$U$ the new progression length, and $n_*$ the target input.
The other terms are still suppressed in the terminal window.
We claim
$$
              \Pr(\nu(n_*)-\nu(g_*)<R)\ge1/2 .                \tag{8}
$$
This makes the first translated $F$ nonzero, with all other
translated values still zero.

Indeed $(n_*,d_0D')=g_*$ since no prime forced at another
address divides the target. Higher powers of the fixed odd
primes add nothing to $\nu$. The extra contribution at two
has bounded expectation by counting on the progression,
since $D'$ is odd and $v_2(d_0)=3$. For the other odd
primes through $U$ each hit has probability at most $1/q+1/U$,
so by (4) their expected contribution is $O(B)$.
There is at most one prime divisor $q>U$. Write
$n_*=g_* a q$, where $a\ll X/U$ is coprime to
$d_0 D'/g_*$. For fixed $a$ the prime is in one unit
class modulo $d_0D'/g_*$ in an interval of length at most
$U d_0D'/(a g_*)$. Requiring $2^{\lfloor R/3\rfloor}\mid q-1$
gives at most
$$
                   O(U2^{-\lfloor R/3\rfloor}/a+1)
$$
candidates, since the fixed modulus has two-part at most
eight. Summing over $a$ and dividing by $U$ gives
$O(m2^{-\lfloor R/3\rfloor}+X/U^2)=o(1)$.
Now choose $C_1$ large and apply Markov to the other
contributions. This proves (8).

## 4. Exact support after a sparse filter

Apply the row filter $Y(b)=\sum_i c_i F(b+d_i\bmod M)$.
By §3 this is nonzero somewhere, and vanishes on a full
class modulo $D$ over the interval between wrap points.
The number of consecutive progression indices giving
zeros is at least $M\exp(-O(k W))$ by (7). Its Fourier
support is contained in
$$
          \{s\bmod M:P_0(s)\ne0,\ \widehat f(s)\ne0\}.        \tag{9}
$$
On the progression the Fourier expansion of $Y$ is a sum
of exponentials with distinct bases $e(Ds/M)$, since
$(D,M)=1$. A nonzero combination of $a$ such exponentials
cannot vanish on $a$ consecutive indices by the Vandermonde
determinant. This proves the count in (1) for exact nonzeros.
The filter coefficients can be arbitrary complex numbers
since conjugation preceded filtering.

## 5. Sparse sums on reduced residue systems

Let $n$ be odd and let $P_1(a)$ be a sum of at most $k$
additive characters modulo $n$ with arbitrary complex coefficients.
If nonzero somewhere on $(\mathbb Z/n)^\times$, then
$$
          \#\{a\in(\mathbb Z/n)^\times:P_1(a)\ne0\}
                                        \ge\varphi(n)/k^2 .                         \tag{10}
$$
No restriction on $k$ relative to the prime factors is needed.

We induct on $n$, using the product of prime power coordinates
by CRT. When one of them is $p^e$ with $e>1$, write a
uniform unit as $w+p b$ with
$w=1,\dots,p-1$ and $b\bmod p^{e-1}$ independent. The terms
group by their exponent modulo $p^{e-1}$, into the distinct
characters of $b$. Discard groups whose coefficient vanishes
identically on the remaining domain, including $w$. Of the
$t$ remaining groups choose one with at most $k/t$ terms.
After removing a common unit factor depending on $w$, its
coefficient is an additive character sum on the same domain
with the power $p^e$ replaced by $p$. By induction this group
is nonzero on a proportion at least $t^2/k^2$. Whenever it is
nonzero, complete cyclic uncertainty in $b$ gives a proportion
at least $1/t$ of nonzero values of $P_1$. This proves the
induction step for $e>1$. The elementary uncertainty bound
follows by Cauchy on the Fourier expansion and Parseval.

It remains to remove a prime coordinate $w=1,\dots,p-1$.
Write
$$
              P_1(w,y)=\sum_{a=0}^{p-1}e(aw/p)G_a(y)
$$
with $y$ the remaining unit coordinates. The $p$ functions
$G_a$ are not all equal. Let $\mu$ be the multiplicity of the
most frequent function, including the possibility of zero.
If $\mu\ge p/2$, subtract it from all the coefficients, leaving
$t=p-\mu$ nonzero functions and preserving $P_1$ for $w\ne0$.
Some difference uses at most $k/t$ original terms. Indeed
take the smallest term count among the $t$ exceptions and
the smallest among the $\mu$ equal functions. Their sum times
$t$ is at most $k$. By induction that difference is nonzero
on a proportion at least $t^2/k^2$ of $y$. For each such $y$
at least $p/t$ of the $p$ choices of $w$ give nonzero values
by uncertainty. After deleting $w=0$ the surviving fraction
is at least $(p/t-1)/(p-1)\ge1/t^2$.

If $\mu<p/2$ and $p\ge5$, choose $\lfloor p/2\rfloor$ disjoint
pairs of unequal functions, by arranging equal functions
contiguously and pairing indices at distance $\lfloor p/2\rfloor$.
One pair difference uses at most $k/\lfloor p/2\rfloor$ terms.
For each $y$ where it is nonzero, at least one $w\ne0$ gives
$P_1(w,y)\ne0$ since the coefficients are not constant.
Use induction with $\lfloor p/2\rfloor^2\ge p-1$.
For $p=3$ the three functions are distinct and the two smallest
term counts sum to at most $2k/3$. Use $(3/2)^2>2$.
With the trivial case $n=1$ this proves (10).

## 6. Height bound on each orbit

Let $\mathbb K=\mathbb Q(e(1/2^{j-A}))$, of degree $d$.
All values of (3) are algebraic integers in $\mathbb K$.
Partition the grid into orbits of the automorphisms of
$\mathbb K(e(1/M))$ fixing $\mathbb K$. Since $v_2(M)<j-A$,
an orbit fixes the two-part of the character and runs through
the primitive characters of a fixed odd order $n$ on the
odd part. This follows from CRT. In particular the orbit is
parametrized by the units modulo $n$ and $P_0$ restricts on
it to an additive sum of at most $k$ terms in this parameter.

The Fourier support of $f$ is a union of whole orbits.
For one such orbit $O$ of size $a$ the product
$$
                    \prod_{s\in O} M\widehat f(s)
$$
is a nonzero algebraic integer in $\mathbb K$. Its absolute
norm is at least one. Each of the other $d-1$ conjugates has
magnitude at most $M^a$ since each factor is a sum of $M$
roots of unity. Hence
$$
           \sum_{s\in O}-\ln|\widehat f(s)|\le ad\ln M .
$$
By (10), if $P_0$ survives anywhere on $O$, at least $a/k^2$
points survive. On at least half the surviving points we
therefore have $|\widehat f(s)|\ge M^{-2k^2d}$.
Summing over orbits proves (1) from §4. The threshold avoids
a factor from the degree of the odd part of the grid.

## 7. Avoiding the exceptional rows

We construct a large Hankel submatrix entirely avoiding the
$E$ exceptional rows of the list in (2). Use §3 with one
untranslated list, on sequence indices $[M/6,M/4]$.
Obtain $m+1$ pairwise coprime moduli $D_i\le\exp(C_2 W)$
and zero progressions for $F$. Removing one prime from
$D_1$ as in (8) gives a class modulo $D'\mid D_1$ with
at least $c_2 M/D'$ nonzero $F$ values on this interval.

If $E=0$ take $p=1$. Otherwise choose a prime $p$ in
$[m^5(E+1),2m^5(E+1)]$ avoiding all $D_i$. This is possible
by the prime number theorem since the number of excluded
primes is $O(mK)$. Discard all classes modulo $p$ containing
an exceptional row. At most
$$
                 E\left(M/(pD')+1\right)=o(M/D')
$$
indices on the class modulo $D'$ are lost by CRT, taking
$C_0$ in (2) larger than $C_2$. Thus there is a class
$\beta\bmod p$ avoiding all exceptions with $F$ nonzero
somewhere in the indicated interval. Take $0\le\beta<p$.

Set $U=M/p$ and $n_0=\lfloor U/2\rfloor-2$. We have
$U\ge\exp((C_0-o(1))W)$, since $W\ge B^2$.
For a list $z$ take the submatrix
$$
           \mathcal B(z)=(z(\beta+p(a+b)))_{0\le a,b<n_0}
$$
of $\mathcal H(z)$, using rows $\beta+pa$ and columns $pb$.
On the list $F(\beta+p l)$ the interval $U/8\le l\le U/3$
contains a nonzero entry. For every $i$ it also contains
a full class of zeros modulo $D_i$ because $(p,D_i)=1$.
The lower bound on $U$ ensures that these progressions are
long even when $E$ is large.

## 8. Many distinct recurrence roots

We claim $r=\operatorname{rank}\mathcal B(F)\ge U\exp(-C_3 W)$
for a sufficiently large $C_3>C_2$. Otherwise dependence of
the first $r+1$ columns, after discarding zero end coefficients,
gives
$$
       \sum_{b=0}^q c_b F(\beta+p(t_0+a+b))=0,\qquad
       0\le a<n_0,\quad t_0+q\le r,\quad c_0 c_q\ne0.
$$
Here $t_0\ge0$. The recurrence block covers $[U/8,U/3]$.
The case $q=0$ contradicts the nonzero entry there.
Otherwise the recurrence extends this block in both directions,
giving throughout that interval
$$
   F(\beta+p l)=\sum_{\gamma\in\Gamma}P_\gamma(l)\gamma^l,
          \qquad \sum_\gamma(1+\deg P_\gamma)\le q .
$$
The distinct bases are nonzero roots of the characteristic
polynomial, and all polynomials displayed are nonzero.
This is the standard basis of solutions $l^j\gamma^l$
through one less than each root multiplicity.

Each zero progression of §7 has at least $r+1$ consecutive
indices in its own progression parameter. In that parameter
the exponential polynomial has recurrence order at most
$q$ with nonzero end coefficients, so vanishes identically.
Therefore for every $\gamma$ and each $i$ there is a
different $\gamma'$ in $\Gamma$ with
$(\gamma/\gamma')^{D_i}=1$. Otherwise the polynomial at
base $\gamma^{D_i}$ on that progression could not cancel.

Put $D=\prod_{i=1}^{m+1}D_i$. Fix a nonempty equivalence
class of bases under multiplication by $D$th roots of
unity. Relative to one base, these form a subset of
$\mathbb Z/D$. By CRT the neighbor for index $i$ differs
exactly in the $i$th coordinate of $\prod_i\mathbb Z/D_i$.
Any nonempty subset with such neighbors in $u$ directions
has at least $2^u$ elements. Indeed at least two last-coordinate
values occur, and every nonempty slice satisfies the same
condition on the remaining coordinates. Induction proves
the assertion. But $2^{m+1}>M\ge q$, a contradiction.

By (5), $s=\operatorname{rank}\mathcal B(f)\ge r/2$.
Take a nonsingular $s$-rowed minor. Its determinant is an
algebraic integer in $\mathbb K$. Each of its other $d-1$
conjugates is bounded by $s^{s/2}$ by Hadamard's inequality.
Thus the absolute determinant is at least
$$
                         s^{-s(d-1)/2}.                       \tag{11}
$$
If the corresponding minor for $y$ had rank less than $s/2$,
at least half of the singular values of the minor for $f$
would be at most $s M^{-4d}$, the operator norm bound on the
perturbation. Indeed one can restrict to the kernel of the
minor for $y$. All other singular values are at most $s$.
This would bound the determinant above by $s^s M^{-2ds}$,
contrary to (11). Consequently $\mathcal H(y)$ has rank
at least $s/2\ge U\exp(-C_3 W)/4$. Since
$p\le 2m^5(E+1)$, this proves (2).

## 9. Numerical growth at the conjugate harmonics

With $\|z\|_{\mathrm A}=\sum_s|\widehat z(s)|$, the same
construction gives, for **every odd integer** $l$,
$$
 \boxed{\displaystyle
    \|f\|_{\mathrm A}\,\|f^{1+lH}\|_{\mathrm A}
            \ge \|f^{lH}\|_{\mathrm A}
            \ge \sqrt M\exp(-O(W)).}                          \tag{12}
$$
The first inequality follows by convolution using
$f^{lH}=f^{1+lH}\overline f$. In particular if the original
norm is $M^{o(1)}$ as predicted by agreement at $j=L$,
the conjugates at $1+lH$ have norm $M^{1/2-o(1)}$.

Take the progression of modulus $D'$ and length $U$ from
(8) for the single list, writing $b=b_0+D'n$. For
$Z=f^{lH}$ we have
$$
              1-\Re\mathbb E_n Z(b_0+D'n)\gg 2^{-2R}.
$$
Indeed on the event in (8) the remaining turn has denominator
dividing $2^R$ and is nonintegral even after multiplication by
$l$. Now take $Q=\sqrt U/4$ and primes
$$
      Q/(\ln Q)^2<q\le Q,\qquad q\equiv1\bmod 2^R .
$$
By the same prime pool estimate there are
$\gg Q/(2^R\ln Q)$ such primes. All are coprime to $d_0D'$
since every prime factor there is polynomial in $m$.
Each $q$ forces $Z=1$ on the single class $n_q\bmod q$
where $q$ divides the target. Expanding
$q\mathbf1_{n\equiv n_q\bmod q}-1$, with rounding
$O(q/U)=o(2^{-2R})$, gives
$$
       \sum_{a=1}^{q-1}|\mathbb E_n Z(b_0+D'n)e(-an/q)|
                            \gg 2^{-2R}.
$$
The fractions $a/q$ are separated on the circle by at least
$1/Q^2$. Hence for every real $y$, geometric summation gives
$$
               \sum_{q,a}|\mathbb E_n e((y-a/q)n)|\ll\ln U .
$$
Expand $Z$ on the original $M$-grid and use this bound with
$y=D's/M$. Summing the preceding lower bound gives
$\|Z\|_{\mathrm A}\gg\sqrt U/(2^{3R}(\ln U)^2)$,
which proves (12) by (7).

For a direct lower bound at frequency one take
$R=\lfloor c_5\sqrt m\rfloor$ with $c_5>0$ sufficiently
small, keeping $K=A+R$ and $H=2^{j-K}$.
In §§2–3 and the preceding argument for a single list the
CRT cost is now $\ln D\ll KR$. The progression still has
length at least $X^{.65}$. All chosen primes for the
initial forcing have size $\exp(O(\sqrt m))$, so remain
below the last pool, and the argument of (8) still applies.
Thus $\ln\|f^H\|_{\mathrm A}\gg m$. By submultiplicativity,
$$
             \ln\|f\|_{\mathrm A}\gg m\,2^{-j+c_5\sqrt m}.
$$
This is far smaller than the predicted log norm at $j=L$.

## 10. What the terminal information permits

The low bits of the integer labels and the local doubling
identities alone allow numerical norms very close to those
of the omission. For example take $j_0=\lceil .91m\rceil$,
$a=\lfloor .35m\rfloor$, $J=\lfloor .1m\rfloor$. Work on a
block of $J+1$ consecutive physical starts and all cuts
$j_0\le j\le m$. Here use the original unrotated convention.
For $x=t+d_0(r_0+b)$ round $-D_\infty(x)$ to the nearest
multiple $\theta(b)$ of $2^{a-j_0}$ and put
$$
       \widetilde f_{j,v}(b)=e(D_j(x+v)+2^v\theta(b)),
                         \qquad 0\le v\le J.
$$
At denominator $2^j$ the numerator agrees with the actual
one modulo $2^{a+j-j_0+v}$. The ratios between cuts at a
start are unchanged. Ordinary advance doubles the added
phase, so the entering slot in the doubling relation remains
exactly the actual one.

Since $D_\infty(x+v)\equiv 2^vD_\infty(x)\pmod1$, the
uniform distance to the true omission
$e(D_j(x+v)-D_\infty(x+v))$ is at most $\pi 2^{a-j_0+v}$.
Multiplying by $\sqrt M$ bounds the Wiener norm of the
difference by $O(X^{-.05})$ by Parseval. Yet the terminal
powers, field containment after rotation and divisibility
tests used above all persist for these lists. Thus (1),
(2) and (12) still hold. These artificial lists need not
come from the earlier arithmetic labels, and this construction
only respects the recurrence on the indicated block.
Excluding such behavior for the true lists remains open.
