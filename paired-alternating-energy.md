# Comparing smooth alternating energies at lengths $X^\theta$

We compare two arrays from the [original odd pairing](paired-disjoint.md).
The first uses only finite proper-divisor lists. The second uses their
true omitted tails. We average squares of smooth alternating sums
on complete progressions of rows, with no reduction modulo one
after the sums are formed.

At lengths of order $T=\lfloor X^\theta\rfloor$, $0<\theta\le .01$,
we obtain a root mean square lower bound of order
$1/\sqrt{T\ln m}$ for the actual centered readings at depth $m$.
The leading term in the energy comparison is the sum of the
omitted energy and the energy of the actual difference. The relative
error is $O(T^{-.01})$. [Section 7](#7-the-original-mixed-lengths-at-frequency-one)
also treats the original mixed lengths at frequency one, using
a specified real representative.

The [cyclic comparison](paired-cyclic-energy.md) at logarithmic lengths
has no additive error relative to the difference energy. Using the same translation method
with the least common multiple of all denominators up to $T^{.99}$
would exceed the present scan. Here we use local averages to transfer the integer
changes at consecutive starts to a product of independent prime
residues. For each large squarefree denominator we take a mixed
difference in **every prime dividing it**. This kills every term at a
smaller denominator and makes a squared error bound available by
integrality.

The comparison permits exact agreement between the two arrays.
We do not prove irrationality.

## 1. Statement

Use the consecutive starts $t=3n-3+j\in I$ of
[Alternating §1](paired-alternating.md#1-statement), with the gap $G$,
step $H$ and auxiliary prime $p_*$ from
[Disjoint §1](paired-disjoint.md#1-the-statistic). We keep every
allowed strict pair, both original signs and the odd pairing. Write
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad P=m/10,\quad
 \Pi=\prod_{p\le P}p,\quad U=p_*\Pi,\\
 h=3H=2U,\qquad D=2h,\qquad N=\lfloor X^{.8}\rfloor .
 \end{gathered}
$$
All products indexed by $p$ run over primes. For clarity, with
$\Delta_a f(x)=f(x+a)-f(x)$, we use
$$
 V(x)=\sum_{\substack{1<d<x,\ d\mid x\\(x/d,\Pi)=1}}\varphi(d),
 \qquad
 D_k^t(\ell)=\sum_{j=1}^k 2^{-j}\Delta_h\Delta_G V(t+\ell h+j).
$$
Use either reference $i=0,1$ and put, for $N\le r<2N$,
$$
 \begin{aligned}
 u_t(r)&=\operatorname{ctr}(D_m^t(2r)-D_m^t(i)),\\
 v_t(r)&=D_m^t(2r)-D_\infty^t(2r)-D_m^t(i)+D_\infty^t(i),\\
 w_t(r)&=u_t(r)-v_t(r).
 \end{aligned}
$$
Here $\operatorname{ctr}$ takes the representative in $[-1/2,1/2)$.
In particular $2^m u_t(r)$ is an integer, and $v_t$ is the negative
of the omitted tail of the comparison.

Fix $0<\theta\le .01$ and let
$$
 T=\lfloor X^\theta\rfloor,\quad Q=T^{60},\qquad
 W(x)=\sum_{j=0}^4(-1)^j\binom4j(x-j)_+^3 .
$$
Use independent uniform averages over even integers $s\in[T,2T]$
and integers $q\in[1,Q]$. For a vector $f$ on the rows and an array
$(f_t)_{t\in I}$ define
$$
 \begin{aligned}
 S_{s,q}f(r)&=\sum_{j=0}^{4s}(-1)^j W(j/s)f(r+jq),\\
 E(f)&=\frac1N\mathbb E_{s,q}
               \sum_{N\le r<2N-4sq}|S_{s,q}f(r)|^2,\qquad
 \mathcal E(f)=\mathbb E_{t\in I'} E(f_t).
 \end{aligned}
$$
We allow **every interval $I'\subseteq I$ of at least $T^{.021}$
consecutive starts**, including the full scan. Each sum defining
$E$ stays inside the original $N$ rows. The spline weights are
used as displayed, with no extra factor from clearing denominators.

**Theorem.** Uniformly in all these choices at fixed $\theta$,
with $\eta=.01$,
$$
 \boxed{\begin{aligned}
 \mathcal E(u)&=\mathcal E(v)+\mathcal E(w)
  +O\big(T^{-\eta}(\mathcal E(v)+\mathcal E(w))\big),\\
 \mathcal E(v)&\asymp\frac1{TB}.
 \end{aligned}}                                                \tag{1}
$$
For a pointwise version put $A_t(f)=f_{t+1}-2f_t$ and let
$\mathcal Z(f)$ denote either $A_t(f)$ or $A_t(f)-A_{t'}(f)$
for distinct $t,t'$. All involved starts must lie in $I$.
Write
$$
 F(y)=\prod_{\substack{p\mid U\\p\mid y}}(1-1/p),\qquad
 f_*=\max_{\nu=0,1} F(t+m+1+\nu G),
$$
also maximizing over $t,t'$ in the two-start case. Then
$$
 \boxed{\begin{aligned}
 E(\mathcal Z(u))&=E(\mathcal Z(v))+E(\mathcal Z(w))
  +O\big(T^{-\eta}(E(\mathcal Z(v))+E(\mathcal Z(w)))\big),\\
 E(\mathcal Z(v))&\asymp\frac{f_*^2}{TB}.
 \end{aligned}}                                                \tag{2}
$$
Constants may depend on $\theta$. Formula (1) still holds with
a relative $o(1)$ error when $|I'|/\ln T\to\infty$.

Thus some fixed progression and spline have actual root mean
square over $I'$ at least $c/\sqrt{TB}$. Moreover the two arrays of
smooth measurements at $t,t+1$ determine $t$ even with root mean
square errors at most $c/(B\sqrt{TB})$ in each, for small fixed
$c>0$. Indeed $f_*\gg1/B$ by Mertens' theorem. By (2) two candidate
starts would have their arrays of first changes separated by at
least a fixed multiple of $1/(B\sqrt{TB})$, contradicting the
triangle inequality. The errors here use the norm in $E$.

## 2. Spectral estimates for the spline averages

In the proof only, use cyclic translations of the $N$ rows, with
normalized inner product $\langle\cdot,\cdot\rangle$. Put
$$
 K=\frac1T\mathbb E_{s,q} S_{s,q}^* S_{s,q},
 \qquad \mathcal H(f)=\langle f,K f\rangle .
$$
For bounded inputs this quadratic form differs from $E(f)/T$ by
$O(T^2 Q/N)=O(T^{-18})$, also for the bilinear forms. Indeed at
most $8TQ$ rows per sum wrap around, each contributing $O(T)$
after the factor $1/T$. We use $N\gg T^{80}$ throughout.
The operator norm is $O(T)$ by the absolute sum of the weights.
Its multiplier is the restriction to cyclic frequencies of
$$
 g(\alpha)=\frac1T\mathbb E_{s,q}|V_s(q\alpha)|^2,\qquad
 V_s(y)=\sum_{j=0}^{4s}(-1)^j W(j/s)e(jy),
 \qquad e(y)=\exp(2\pi\mathrm i y).
$$
For $a=\|y-1/2\|$, with $\|\cdot\|$ distance to the nearest integer,
$$
 \mathbb E_s|V_s(y)|^2\ll T^2(1+Ta)^{-8},
 \qquad \text{with }\asymp\text{ for }a\le1/4.                \tag{3}
$$
The generating polynomial in $z=-e(y)$ is
$s^{-3}z(1+4z+z^2)((1-z^s)/(1-z))^4$, by summing the series for
$\sum_{j\ge1}j^3z^j$ before taking the fourth difference.
On $|z|=1$ the quadratic factor has modulus between 2 and 6.
This gives the upper bound and $V_s(1/2)=6s$.
For $0<a\le1/4$ the average of $|1-e(sa)|^8$ is comparable to
$\min(1,Ta)^8$. For small $Ta$ this follows by the sine bounds.
For $Ta$ in any compact subinterval of $(0,\infty)$ use the
positive limiting integral of the Riemann sums. For large $Ta$
the mean of $e(sa)$ over even $s$ is $O(1/(Ta))$ by the geometric
sum since $\|2a\|=2a$. Apply Jensen to the second moment.
This proves (3).

Put $J=\lfloor T^{.99}\rfloor$. Outside the arcs of radius $10/Q$
around rationals of denominator $\le J$,
$$
                       g(\alpha)\gg T^{-.07}.                  \tag{4}
$$
Indeed approximate by a reduced $b/d$ with $d\le Q/4$ and
$|\alpha-b/d|\le5/(dQ)$ by Dirichlet approximation. Here $d>J$.
On each full block of $d$ strides the points form a rotated grid
up to $5/Q$. There are $\gg\max(1,d/T)$ points within
$O(1/d+1/T)$ of $1/2$. Apply (3) to those points and use full
blocks on at least half of the strides. This gives a lower bound
of order $\min(1,(d/T)^7)$.

For odd $d\le T^4$ and $(a,d)=1$ we have
$$
 \begin{aligned}
 g(a/d)&=g_d+O(Td/Q),\\
 g_d&=\frac{1}{Td}\sum_{b\bmod d}\mathbb E_s|V_s(b/d)|^2
             \ll \min(1,(d/T)^7),\\
 g_d&\gg1\qquad(T\le d\le2T).
 \end{aligned}                                                \tag{5}
$$
The error is the cost of the incomplete period. On the odd
grid the distances to $1/2$ are positive half-integer multiples
of $1/d$, with multiplicity at most two. Summing (3) gives the
upper bound, and keeping the closest point gives the lower bound.

## 3. Local projection of integers and its moments

Let $C$ be any integer vector on the cyclic rows with $|C|\le2$.
Use all windows of length $M_0=T^{52}$ in those rows. On the
window starting at $r_0$, write $C_j=C(r_0+j)$ and put
$$
 c_{a,d}=\frac1{M_0}\sum_{0\le j<M_0}C_j e(-aj/d),\qquad
 Y(x)=\sum_{d\le J}\sum_{a\bmod d}^* c_{a,d} e(ax/d).
$$
The star means reduced numerators, including zero at $d=1$.
The conjugate terms make $Y$ real. We can evaluate $Y$ on the
window at $x=j$ or use an independent uniform residue $x$
modulo $\operatorname{lcm}(1,\ldots,T^4)$. The latter law is a
product, with one independent coordinate at each prime, uniform
modulo its largest power through $T^4$. Denote this expectation
by $\mathbb E_*$, and take $r_0,j$ uniform in their respective
ranges. We claim
$$
 \begin{aligned}
 D_0&=\mathbb E_{r_0,j}|C_j-Y(j)|^2
       \ll T^{.07}\mathcal H(C)+T^{-16},\\
 \mathbb E_* |Y|^{24}+\mathbb E_j |Y(j)|^{24}
       &\le T^{o(1)}\qquad\text{on each window}.
 \end{aligned}                                                \tag{6}
$$

### Approximation on short windows

The Gram matrix of the reduced exponentials on the window differs
from the identity by $O(T^4/M_0)$ in operator norm. There are at
most $O(T^2)$ frequencies, spacing at least $T^{-2}$, so each
off-diagonal entry is $O(T^2/M_0)$ by geometric summation.
Thus $Y$ differs from the orthogonal projection of $C_j$ on the
window by $O(T^4/M_0)$ in root mean square. Indeed orthogonal
projection inserts the inverse Gram matrix on the coefficients,
which have bounded Euclidean norm by the same Gram estimate.

By (4) the total cyclic Fourier energy of $C$ outside the low arcs
is $O(T^{.07}\mathcal H(C))$. For a frequency $\alpha$ on an arc
replace $e(\alpha j)$ by $e(aj/d)$ at the center of the arc,
retaining the initial phase $e(\alpha r_0)$. For each $j$ the
error in doing this for all low arcs has mean square
$O((M_0/Q)^2)$ over $r_0$ by cyclic orthogonality. The resulting
sum on each window lies in the projection space. Since orthogonal
projection minimizes the error, this proves the first bound in (6).
We also have $D_0\ll1$ by the Gram estimate alone.

### Square sums with some prime residues fixed

Write $Y=\sum_{d\le J} Y_d$ by exact denominator. Write $\tau$
for the divisor count and $\mu$ for the Möbius function.
For any $b\le J$ and fixed residue $x$ modulo $b$,
$$
 \sum_{\substack{e\le J/b\\(e,b)=1}}
       \mathbb E_{x'\bmod e}|Y_{be}(x,x')|^2\ \ll\ \tau(b)^2 . \tag{7}
$$
The two arguments specify one residue by the Chinese remainder
theorem. Define the Ramanujan sum
$$
 R_b(v)=\sum_{c\bmod b}^* e(cv/b)
       =\sum_{\substack{l\mid b\\l\mid v}}\mu(b/l)l .
$$
Every reduced fraction of denominator $be$ is uniquely the sum
modulo one of reduced fractions of denominators $b,e$. Hence
$$
 Y_{be}(x,x')=\sum_{a\bmod e}^* e(ax'/e)
     \frac1{M_0}\sum_{0\le j<M_0} C_j e(-aj/e)R_b(x-j).
$$
Expand $R_b$. For each $l\mid b$, restrict $j$ to $j\equiv x\bmod l$,
with normalization $l/M_0$. The squared Fourier coefficients of
this restricted list, summed over the indicated reduced fractions
$a/e$, have sum $O(1)$. Indeed multiplication by $l$ permutes these
fractions, and the progression has length $\gg M_0/J$, so the
same Gram estimate applies with error $O(T^4J/M_0)$.
Use Parseval in $x'$ and add the Euclidean norms over $l\mid b$
to obtain (7).

### The 24th moment

The number $k$ of distinct primes in $d\le J$ satisfies
$k=O(\ln T/\ln\ln T)$ by $k!\le d$. Fix $k\ge1$. Randomly color
the primes independently and uniformly in $k$ colors and retain
only those $d$ with $k$ distinct prime factors of different colors.
Each such denominator before coloring has retention probability
$k!/k^k=T^{-o(1)}$. Thus the original partial sum is the average
of the retained sums divided by this probability. It suffices to
prove the moment bound for each coloring. Split further by the
list of exponents ordered by color. There are at most
$\binom{\lfloor\log_2 J\rfloor}{k}=T^{o(1)}$ such lists since the
sum of exponents is at most $\log_2 J$. The constant term costs
$O(1)$ separately.

For a fixed list each summand is indexed by one prime in each of
$k$ groups. It depends on those $k$ residue coordinates alone and
has zero mean in each coordinate, by primitivity. For a subset $S$
of the colors, write $\mathbf p_S$ for the chosen prime indices
in those colors, and $x_S$ for the corresponding residues. With
$A$ an absolute constant, the $L^{24}$ norm of the sum is bounded
by $A^k$ times the sum, over $S$, of
$$
 \left\{\sum_{\mathbf p_S}\mathbb E_{x_S}
   \left(\sum_{\mathbf p_{S^c}}\mathbb E_{x_{S^c}}
                  |Y_{d}(x_S,x_{S^c})|^2\right)^{12}
                                      \right\}^{1/24}.          \tag{8}
$$
A tuple outside the retained set contributes zero.

We give the independent sum argument for (8). For independent
centered vectors $V_i$ in a real Hilbert space,
$$
 \Big\|\sum_i V_i\Big\|_{L^{24}}\le A
 \left(\left(\sum_i\mathbb E|V_i|^2\right)^{1/2}
       +\left(\sum_i\mathbb E|V_i|^{24}\right)^{1/24}\right).
$$
Expand the twelfth power of the squared norm. Any term with a
singleton index has expectation zero. In each surviving pattern
of multiplicities $a_i\ge2$, bound inner products by products
of norms and sum over distinct indices by allowing them to vary
independently in the resulting product of moments. After scaling
so that both sums on the right are at most one, each sum
$\sum_i\mathbb E|V_i|^a$ with $2\le a\le24$ is at most one by
interpolation. There are boundedly many patterns.

Condition on all groups except the first and apply this inequality
to the sum over its prime indices. In the squared-sum term take
the direct sum of the residue $L^2$ spaces over these indices as
part of the Hilbert space at the next step. In the 24th-moment
term apply the next inequality for each fixed index and residue,
combining the bounds by Minkowski in their joint $L^{24}$ norm.
The zero means in the remaining groups persist in both steps.
Proceeding through the groups gives (8), with $S$ indexing the
choices of the 24th-moment term.

The inner square sum in (8) is uniformly $T^{o(1)}$ by (7) for the
product $b$ of the chosen powers in $S$, since $\tau(b)\le T^{o(1)}$.
Its first moment summed over the outside indices is $O(1)$ by (7)
at $b=1$. In both cases the retained tuples give a subset of the
allowed denominators without repetitions. Thus (8) is $T^{o(1)}$,
as are $2^k$ and $A^k$. This proves the product moment bound.

Finally the sum of absolute Fourier coefficients of $Y$ is
$O(T)$ by (7) at $b=1$ and Cauchy–Schwarz. In expanding $Y^{24}$
each product has period at most $T^{24}$. Its mean over the window
differs from the product mean by $O(T^{24}/M_0)$ for the bare
character. The total error is $O(T^{48}/M_0)$. This proves (6).

## 4. Testing the integer vector against large squarefree denominators

Set $R=T^4$. On any window not crossing the cyclic cut let
$n(j)=b+Dj$ be an affine argument with $1\le n(j)\le4X$. Use
$$
 \Psi(j)=\sum_{J<d\le R} \Psi_d(j),\qquad
 \Psi_d(j)=\alpha_d R_d(n(j)),\qquad |\alpha_d|\ll d^{-2},
$$
where the sum is restricted to squarefree $d$ coprime to $D$.
The choice of $b$ and real coefficients may vary by window.
Set the entire test to zero on windows crossing the cut.
We claim
$$
  |\mathbb E_{r_0,j} C_j \Psi(j)|
       \le T^{-.99+o(1)} D_0^{.60} + O(T^{-5}).                 \tag{9}
$$

### Overlapping divisibilities

For these products of distinct primes we have
$|R_d(n)|\le\prod_{p\mid d}(1+p\mathbf1_{p\mid n})$.
Expanding the product and writing $d=al$ gives
$$
 \sum_{J<d\le R}d^{-2}\prod_{p\mid d}(1+p\mathbf1_{p\mid n})
 \le \sum_{\substack{a\le R,\ a\mid n\\(a,D)=1}}
            \frac1a\sum_{l>J/a} l^{-2}
 \ll J^{-1}\sum_{\substack{a\le R,\ a\mid n\\(a,D)=1}}1 .       \tag{10}
$$
The left sum has the same restrictions as in (9). On the physical
window this is $T^{-.99+o(1)}$ pointwise by the divisor bound
and fixed $\theta>0$. On the product of residues it is
$T^{-.99+o(1)}$ in $L^{51}$, even with additional factors
$C_0^{\omega(d)}$ on the left for any fixed $C_0>1$, where
$\omega(d)$ counts distinct prime factors. Indeed these factors
are $T^{o(1)}$. The 51st moment of the last divisor count is bounded by
$$
    \sum_{a_1,\ldots,a_{51}\le R}\frac1{[a_1,\ldots,a_{51}]}
      \le \sum_{l\le R^{51}}\frac{\tau(l)^{51}}{l}=T^{o(1)}
$$
by uniformity of the affine argument modulo each least common
multiple of divisors coprime to $D$. We dropped the coprimality
restrictions after taking probabilities.

### Retaining proximity to integers

Let $B_0(y)=\prod_{a=-2}^2(y-a)$ and let $F_0$ be the unique
polynomial of degree at most nine satisfying $F_0(a)=a$ and
$F_0'(a)=0$ at those five integers, by Hermite interpolation.
On physical rows,
$$
 |B_0(Y)|^2+|F_0(Y)-C_j|
             \ll |Y-C_j|^2(1+|Y|)^8.
$$
By (6) and Hölder, averaging the right side over windows and rows
costs at most $T^{o(1)}D_0^{7/11}$. Indeed remove
$|Y-C_j|^{14/11}$ and use the 24th moment on the remaining factors.
By (10) we may replace $C_j$ by $F_0(Y)$ in (9) with the allowed
error.

For the averages of $B_0(Y)^2$ and $F_0(Y)\Psi$ we can now replace
the window law by the product law at cost $O(T^{-10})$. The absolute
coefficient sums are $O(T^{10})$ and $O(T^9\ln R)$ respectively,
and the periods in the expansions are at most $T^{10}$ and
$T^9 R$. As at the end of §3, multiply each bound for coefficients
by the corresponding period bound divided by $M_0$.
In particular, with the average over $r_0$ implicit in the norms,
$$
 \|B_0(Y)^2\|_{L^{51/50}(*)}
              \le T^{o(1)}D_0^{.60}+O(T^{-8}).                \tag{11}
$$
Here we interpolate the $L^1$ bound with the $L^{24/10}$ bound
from (6). The exponent $(7/11)(50/51-10/24)/(1-10/24)$ exceeds
$.60$, and $D_0\ll1$.

### Mixed differences over the primes of a denominator

On the product let $C^*(x)$ be the nearest of $-2,-1,0,1,2$ to
$Y(x)$, breaking ties arbitrarily. The interpolation conditions give
$$
  |F_0(Y)-C^*|+|Y-C^*|^2\ll |B_0(Y)|^2.
$$
By (10), (11) and Hölder we may replace $F_0(Y)$ by $C^*$.

For each $d$, take independent copies of the full prime-power
coordinates at primes dividing $d$. For a subset $A$ of these primes
let $x^A$ use the copied coordinates at $A$ and the original ones
elsewhere. Define
$$
 \Delta_d^* f(x)=\sum_{A\subseteq\{p:p\mid d\}}
                           (-1)^{|A|} f(x^A).
$$
Taking expectation over the copies as well, we have
$$
 \mathbb E_* C^* \Psi_d=\mathbb E_* (\Delta_d^* C^*) \Psi_d,
 \qquad \Delta_d^* Y=0 .
$$
The first identity uses mean zero of $\Psi_d$ in each of its prime
coordinates. For the second, $d$ is squarefree and $d>J$. Every
summand of $Y$ therefore misses at least one prime of $d$.
Integrality gives
$$
 |\Delta_d^* C^*|\le |\Delta_d^* (C^*-Y)|^2
    \ll 2^{\omega(d)}\sum_{A\subseteq\{p:p\mid d\}}
                                |B_0(Y(x^A))|^2 .
$$
Multiply by $|\Psi_d(x)|$ and exchange originals and copies at $A$
in the expectation of each summand. This leaves $|B_0(Y(x))|^2$
times the conditional mean of $|\Psi_d(x^A)|$ given $x$, which is
at most
$$
       O\left(2^{\omega(d)}d^{-2}
               \prod_{p\mid d}(1+p\mathbf1_{p\mid n(x)})\right)
$$
since at any swapped prime the corresponding factor has mean two.
Summing over $A,d$, (10) with $C_0=8$ and (11) prove (9).

Combining with (6) gives the useful form
$$
  |\mathbb E_{r_0,j} C_j \Psi(j)|
        \ll T^{-.10}\big(\mathcal H(C)+T^{-2}\big).             \tag{12}
$$
Indeed substitute $D_0\ll T^{.07}(\mathcal H(C)+T^{-2})$ in (9).
The worst ratio to $\mathcal H(C)+T^{-2}$ occurs at the floor
$T^{-2}$, and $-.99+.07\cdot.60-2\cdot.60=-2.148$.

## 5. The omitted kernel

Take $V_0$ equal to $v_t$ or $\mathcal Z(v)$ from §1.
For every integer vector $C$ with $|C|\le2$, we prove
$$
 \begin{aligned}
 \mathcal H(V_0)&\ll T^{-2}/B,\qquad
 \mathcal H(\mathcal Z(v))\asymp f_*^2T^{-2}/B,\\
 |\langle C,K V_0\rangle|&\ll
                  T^{-.022}(\mathcal H(C)+T^{-2}).
 \end{aligned}                                                 \tag{13}
$$
The choice of $C$ can depend arbitrarily on $V_0$.

### Reduction to squarefree moduli

The reference terms are constant in the row index, so the
spline kills them exactly. Use the [entering-slot identity](paired-alternating-lattice.md#3-a-lower-bound-from-the-endpoints).
At $A_t(v)$ the remote terms are
$$
             2^{-m}\Delta_h\Delta_G V(Dr+t+m+1).
$$
Indeed in the difference between consecutive negative tails only
the first slot remains. At $v_t$ the remote terms are
$$
            -2^{-m}\sum_{j=1}^{3m} 2^{-j}
                     \Delta_h\Delta_G V(Dr+t+m+j)+O(2^{-3m}),
$$
by $V(x)\le x$ and $2^m>X$. In all cases we need a linear
combination of slots $2^{-m}V(Dr+\gamma)$ with bounded sum of
absolute coefficients. All retained inputs lie between $2X$ and
$4X$ for large $X$.

Fix a slot, write $n=Dr+\gamma$, $f_\gamma=F(\gamma)$ and
$b_\gamma=(DN+\gamma)/2^m$. By
[Disjoint (2)](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$$
 V(n)=nF_P(n)-\mathbf1_{(n,\Pi)=1}-\varphi(n),\qquad
 \varphi(n)=n f_\gamma
        \sum_{\substack{k\mid n\\(k,D)=1}}\frac{\mu(k)}k ,
$$
where $F_P(n)=\prod_{p\mid n,\ p\le P}(1-1/p)$.
All the factors at primes of $D$ are constant in $r$.
Up to a bounded affine function of $r$ and the error estimated
below, the slot equals
$$
 -b_\gamma f_\gamma
   \sum_{\substack{1<d\le R\\(d,D)=1}} c_d R_d(Dr+\gamma),
 \qquad
 c_d=\sum_{\substack{k\le R,\ d\mid k\\(k,D)=1}}
                                \frac{\mu(k)}{k^2}.             \tag{14}
$$
Indeed use $R=T^4$ in truncating the Möbius sum. The error in
the slot is $O(T^{-4+o(1)})$ pointwise, since
$\tau(n)\le T^{o(1)}$. Replacing $n/2^m$ by $b_\gamma$ in the
remaining sum costs
$$
 \ll (DN/X)\ln R=X^{-.2+.1/\ln 2+o(1)}\ll T^{-5},
$$
using $D=X^{.1/\ln2+o(1)}$ and $\theta\le .01$.
Expand the remaining divisibilities into additive characters,
collect reduced denominators and remove the constant term.
This proves (14). The coefficients vanish off squarefree
denominators, and $|c_d|\asymp d^{-2}$ on the indicated squarefree
set, by the term $k=d$ and $\sum_{l\ge2}l^{-2}<1$.

The spline kills affine functions on nonwrapping rows by the
order-four zero at $y=0$ in (3). On wrapping rows the bounded
affine terms cost $O(T^2 Q/N)$ in $\mathcal H$. Thus the entire
discarded vector has $\mathcal H$ at most $T^{-7+o(1)}$ by the
operator norm bound on the nonaffine errors.

### Action of the kernel and the mixed term

Applying $K$ to the right side of (14) multiplies each $R_d$
by $g_d$ up to an overall $O(T^{-5})$ error in normalized
Euclidean norm. On rows at least $16TQ$ from either end the
operation is ordinary convolution and (5) applies to every
character. The sum of absolute Fourier coefficients is $O(\ln R)$
so the incomplete-period error is $O((TR/Q)\ln R)$.
On the remaining rows the trivial bound $O(T\ln R)$ suffices,
since $\sqrt{TQ/N}\ll T^{-9.5}$. These bounds hold for any
subset of denominators.

After collecting common frequencies, the characters in (14)
have distinct reduced frequencies $Da/d$ with spacing at least
$R^{-2}$. Thus the energy of any such combination is the sum
of the squared Fourier coefficients times $g_d$, up to error
$$
                 O\big((\ln R)^2R^2/N+T^{-5}\ln R\big).
$$
The first term bounds all off-diagonal products by geometric
summation and the second is the multiplier error.

There are $O(Y_0/B)$ eligible rough integers in $[Y_0,2Y_0)$
when $Y_0\ge P$, by the elementary sieve in
[Alternating §3](paired-alternating.md#3-two-estimates-used-in-the-mean-square).
Hence the diagonal sum at one slot is
$$
 \ll f_\gamma^2\sum_{\substack{1<d\le R\\(d,D)=1}}
                   d^{-3}\min(1,(d/T)^7)
 \ll \frac{f_\gamma^2}{T^2 B}.
$$
For $d\le J$ it is $O(T^{-2-.05}/B)$ since $J^5/T^7\le T^{-2-.05}$.
This proves the upper bounds in (13), by the triangle inequality
for the square root of the energy and $f_\gamma\le f_*$ on all
input sites of $\mathcal Z(v)$.

In the mixed term against $C$, Cauchy–Schwarz in the positive
form therefore bounds the contribution from $d\le J$ by
$$
             O\left(T^{-.025}(\mathcal H(C)+T^{-2})\right).
$$
The entire discarded vector at (14) satisfies the same estimate
by its energy bound. On $J<d\le R$ apply (12) to each slot of
(14) multiplied by $g_d$, using $g_d\ll1$. The affine argument
on a nonwrapping window is $n(j)=Dr_0+\gamma+Dj$.
Each row is sampled equally often in all cyclic windows,
and ignoring those crossing the cut costs $O((M_0/N)\ln R)$
since $C$ is bounded. The multiplier error costs $O(T^{-5})$.
Adding the slot bounds with their original weights proves the
last line of (13).

### Lower bounds from the original offsets

Take squarefree $T<d\le2T$ coprime to $D$ such that all distinct
$\gamma$ in the combination remain distinct modulo $d$. This
can be done even with all $3m$ slots of $v_t$ present. Indeed
inclusion-exclusion over $U$ gives density $\asymp1/B$ by Mertens
with rounding cost $O(2^{\omega(U)})=X^{o(1)}$ in the count.
Squares of primes $>P$ cost $O(T/P)$, and each of $O(m^2)$
nonzero differences has $T^{o(1)}$ divisors. Thus there are
$\gg T/B$ retained denominators.

First use $\mathcal Z(v)$. After combining coincident physical
sites, the largest absolute coefficient among the signed
$b_\gamma f_\gamma$ is $\gg f_*$. Indeed prior to differencing
by $h$ and multiplying by $b_\gamma\asymp1$, the signed masses at
$t+m+1,t+G+m+1$, and possibly their two $t'$ counterparts, have
equal signs in any collision. Since $f_{\gamma+h}=f_\gamma$,
telescoping in steps of $h$ recovers any initial mass from at
most eight nonzero differences. Denote the resulting grouped
coefficients, including $b_\gamma$, by $a_\gamma$. For each
retained $d$, orthogonality gives
$$
 \sum_{a\bmod d}\left|\sum_\gamma a_\gamma e(a\gamma/d)\right|^2
                 = d\sum_\gamma |a_\gamma|^2\gg d f_*^2.
$$
Discarding nonunits costs $O(d f_*^2/B)$ since each summand
is $O(f_*^2)$ and $\sum_{p\mid d}1/p=O(1/B)$ by $p>P$ and
$\omega(d)\ll m/B$. Multiplication by $g_d|c_d|^2\gg d^{-4}$
and summation now give $\gg f_*^2/(T^2 B)$.
All errors are negligible in the square root of this energy
since $f_*\gg1/B$. This proves (13).

For $v_t$ retain all $3m$ slots. Their $12m$ translates are
distinct by $h>3m$ and the exclusion of $p_*\mid G+e$ for
$|e|\le3m$. Since $b_\gamma\asymp1$, their squared amplitude
sum is comparable to
$$
       F_{**}(t)^2=\sum_{\substack{1\le j\le 3m\\\nu=0,1}}
                       4^{-j}F(t+m+j+\nu G)^2 .
$$
This is $\gg B^{-2}$ from the first slot. Sum absolute amplitudes
through $j=\lceil3\log_2 B\rceil$, then use the geometric bound
on the rest to get a total $O((\ln B)F_{**}(t))$. Removing the
nonunits therefore costs a relative $O((\ln B)^2/B)$ on the
retained band. For the upper bound apply Parseval at every
denominator $d>J$ except $T^{o(1)}$ exceptions where two physical
offsets coincide modulo $d$. At each exception the squared sum
over numerators is $O(d(\ln B)^2 F_{**}(t)^2)$, giving total
cost $O(T^{-2.97+o(1)}F_{**}(t)^2)$ using $d>J$. At $d\le J$
use the earlier power saving. Returning to the complete progressions
gives the pointwise estimate
$$
                          E(v_t)\asymp F_{**}(t)^2/(TB).        \tag{15}
$$

## 6. Transfer to the actual labels

Integrality of the departing slots of the infinite sums gives
$$
 A_t(w)=u_{t+1}-2u_t-(v_{t+1}-2v_t)\in\mathbb Z
$$
on every row. Indeed $w_t(r)$ is congruent modulo one to
$D_\infty^t(2r)-D_\infty^t(i)$, which doubles modulo one when
$t$ increases by one. Moreover $|A_t(w)|\le1$ since $|u|\le1/2$
and $|v|=O(1/B)$ uniformly by
[Disjoint (5)](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Thus $|\mathcal Z(w)|\le2$. Use (13) with $C=\mathcal Z(w)$
and expand the square of $\mathcal Z(u)=\mathcal Z(v)+C$.
The term $T^{-2}$ in (13) is $O(B^3\mathcal H(\mathcal Z(v)))$,
and $B^3=T^{o(1)}$. The cyclic boundary error is negligible,
proving (2).

To average (15), note that $\mathbb E_{t\in I'} F(t+m+1)^2\gg1$.
In fact $\mathbb E_{t\in I'}[-\ln F(t+m+1)]$ is bounded by
$$
             2\sum_{p\mid U}p^{-1}(1/p+1/|I'|)\ll1
$$
by counting on the interval. This holds when $|I'|/\ln T\to\infty$
as well. Apply Jensen and use the first slot in (15) to get
the claimed order of $\mathcal E(v)$ in (1).

To estimate the mixed term in (1) write
$$
 w_t=-\sum_{j=0}^{k-1}2^{-1-j} A_{t+j}(w)+2^{-k}w_{t+k},
                       \qquad k=\lceil10\log_2 T\rceil .
$$
Use this identity on all but the last $k$ starts of $I'$.
In the mixed form against $v_t$ the remainder costs $O(T2^{-k})$.
Apply (13) to each $C=A_{t+j}(w)$ against the same $V_0=v_t$,
and use
$$
 \mathcal H(A_{t+j}(w))
     \le2\mathcal H(w_{t+j+1})+8\mathcal H(w_{t+j}).
$$
After averaging over $I'$ the contribution on these starts
is bounded by
$$
    O\left(T^{-.022}\left(\mathbb E_{t\in I'}\mathcal H(w_t)
                         + T^{-2}\right)+T2^{-k}\right),
$$
since all the energies are nonnegative and the coefficients
form a geometric sum.

For the last $k$ starts use
$$
      2|\langle w_t,Kv_t\rangle|\le
              T^{-.01}\mathcal H(w_t)+T^{.01}\mathcal H(v_t).
$$
The second term costs $O(T^{.01}k/(|I'|T^2B))$ after averaging
over $I'$, which is $o(T^{-.01}/(T^2B))$. This proves (1) after
multiplication by $T$ and removal of the cyclic boundary error.
When $|I'|/\ln T\to\infty$ use $(k/|I'|)^{1/2}$ in place of
$T^{-.01}$ on the last $k$ starts, with its reciprocal on the
omitted term. This gives the stated relative $o(1)$ error.

## 7. The original mixed lengths at frequency one

The same comparisons apply to a **real lift** of the original
mixed comparison using only finite inputs on the actual side.
Let
$$
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor,
 \qquad Z=2^{m-L}=T^{o(1)},
$$
and put
$$
 \begin{aligned}
  u_t^{\rm mix}(r)&=u_t(r)+D_L^t(2r)-D_m^t(2r),\\
  v_t^{\rm mix}(r)&=v_t(r)+D_L^t(2r)-D_m^t(2r).
 \end{aligned}
$$
Then $e(u_t^{\rm mix}(r))=e(D_L^t(2r)-D_m^t(i))$ exactly,
$v_t^{\rm mix}$ is the true negative mixed tail, and the real
difference is still $w_t$. The first equation uses the depth-$m$
reading to fix the branch. The resulting lift need not be centered.

**Mixed comparison.** The energy identities in (1), (2) hold
with $u^{\rm mix},v^{\rm mix},w$ in place of $u,v,w$ and the
same relative errors. For the omitted energies one has
$$
 \begin{aligned}
 \mathcal E(v^{\rm mix})&\asymp\frac{Z^2}{TB},&
 E(\mathcal Z(v^{\rm mix}))&\asymp\frac{Z^2 (f_*^{\rm mix})^2}{TB},\\
 E(v_t^{\rm mix})&\asymp\frac{Z^2 F_{**}^{\rm mix}(t)^2}{TB}.
 \end{aligned}
$$
Here $f_*^{\rm mix}$ and $F_{**}^{\rm mix}$ use $t+L$ instead
of $t+m$ in their arguments, and likewise for $t'$.

Indeed §5 applies to $V_0=v_t^{\rm mix}/Z$ and
$V_0=\mathcal Z(v^{\rm mix})/Z$, moving each remote slot from
depth $m$ to depth $L$. The coefficients on these slots become
exactly the previous ones after division by $Z$. The references
are constant in the row variable, so they disappear in the
spline sums. This proves the omitted estimates as before.
Multiplying back by $Z$ costs only $T^{o(1)}$ in the last line
of (13) and in the cyclic boundary estimates. The integers used
in §6 are unchanged. On the last $k$ starts use the same
Cauchy bound from §6 with $v_t^{\rm mix}$ and its new energy
scale. This proves the comparison.

These alternating sums act on the displayed real representatives.
They give no direct inequality for the two cosine means. Under
rationality, [Alternating §1](paired-alternating.md#1-statement)
gives $w_t=0$ eventually, so both the centered and mixed
comparisons would permit equality throughout.
