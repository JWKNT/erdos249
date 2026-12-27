# A mean square over starts after removing one whole slot

In the [activation window](paired-intact-activation.md), removing
one common slot gives a root mean square below **.643** for the
ordinary complex row mean, at a large family of strict pairs.
The same holds for the mean after subtracting the true omitted
turns. The square is taken before averaging over starts. In
particular at more than $2.2\%$ of the starts both ordinary
cosine means are below $.65$.

The proof uses two independent rows. An active totient can
give cancellation either on a row or on one side of the gap.
The latter estimate allows every competing term on the opposite
side. We combine the four ways to obtain cancellation by
Bessel's inequality.

Section 7 bounds the **unchanged** first harmonic in terms of
the one-deletion measurements. A sufficiently large measurement
would force positive gains for the unchanged lists. We do not
establish such a measurement.

## 1. Statement

Use the [original odd pairing](paired-disjoint.md) with the
notation of [activation §1](paired-intact-activation.md#1-the-masks-and-bounds).
Thus $m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$, $N=\lfloor X^{.8}\rfloor$,
$h=2p_*\Pi$, $L=\lfloor\log_2(X/(m\exp(\sqrt B/4)))\rfloor$,
$D=\Delta_h\Delta_G$ and $e(x)=\exp(2\pi i x)$.
Average $t$ over the original consecutive scan and $r$ over all
$N\le r<2N$. With the original proper-divisor table $V$ put
$$
 Z_K^S(x)=\sum_{\substack{1\le j\le K\\j\notin S}}2^{-j}V(x+j),
 \qquad
 A_i^S=DZ_L^S(t+2rh)-DZ_m^S(t+ih),\quad i=0,1 .
$$
Use $F_i^S$ for the complete turn with both cutoffs replaced
by infinity. For $S\subset[1,L]$ the true omission
$U_i=A_i^S-F_i^S$ is independent of $S$. Write
$$
 A(S)=\mathbb E_t|\mathbb E_r e(A_i^S)|^2,\qquad
 F(S)=\mathbb E_t|\mathbb E_r e(F_i^S)|^2.
$$
Both moduli are identical for the two references, since changing
the reference rotates by a unit independent of $r$.

Use the family of strict center pairs in
[the gap majorant §3](paired-gap-correlation.md#3-a-majorant-for-strict-gaps),
counted with multiplicity. At every sufficiently large scale
there are $\ge Xm^{-O(1)}$ such pairs. For fixed $0<p<1$ let
$\mathcal J_p$ be any interval of $d\to\infty$ consecutive
integers, $d=o(\sqrt B)$, satisfying
$$
             j=2B+\Phi^{-1}(p)\sqrt{6B}+o(\sqrt B)
                       \quad(j\in\mathcal J_p),
$$
where $\Phi$ is the standard normal distribution function.

**Theorem.** At all but a vanishing proportion of those strict
pairs, simultaneously for every legal step prime, the following
hold.

* For all but $o(d)$ indices $j\in\mathcal J_{.18}$,
  $$
               \max(A(\{j\}),F(\{j\}))<.413 .                    \tag{1}
  $$
* For all but $o(d)$ indices $j\in\mathcal J_{.277}$,
  $$
     A(\{j\})<.164,\qquad F(\{j\})<.186,                         \tag{2}
  $$
  **or** at that step each reference separately has gain $>.62$
  at $\gg X$ starts of the unchanged test. In the latter
  alternative, outside any fixed positive proportion of the
  legal steps at the same gap, $\gg X$ starts have simultaneous
  unchanged gain bounded below by a positive constant.

The exceptional indices may depend on the pair and step. Gain
means the omitted cosine mean minus the actual cosine mean.
The starts for the two separate gains may differ. The
numerical consequences of (1) in the introduction use
$.413<.643^2$ and $1-.413/.65^2>.022$. The estimates concern
a typical single deletion at many strict pairs. The
[activation bound](paired-intact-activation.md) gives $.695$
at almost every start for every legal pair.

## 2. Two rows and four line sums

Use independent rows $r,r'$ at the same start. Put
$$
 \begin{aligned}
 y_{j,u,v}(r)&=t+(2r+u)h+vG+j,\qquad u,v\in\{0,1\},\\
 W_j(r)&=e\left(2^{-j}\sum_{u,v}(-1)^{u+v}
                                        \varphi(y_{j,u,v}(r))\right),\\
 V_j&=W_j(r)\overline{W_j(r')},\\
 T_A&=e(A_i^\varnothing(t,r)-A_i^\varnothing(t,r')),\qquad
 T_F=e(F_i^\varnothing(t,r)-F_i^\varnothing(t,r')) .
 \end{aligned}
$$
By [activation (3)](paired-intact-activation.md#2-when-a-totient-term-can-contribute),
the reference terms and affine corrections cancel, giving
$$
       A(\{j\})=\mathbb E T_A V_j,\qquad
       F(\{j\})=\mathbb E T_F V_j,                              \tag{3}
$$
where $\mathbb E$ now averages $t,r,r'$. The two symbols $V_j$
and $V(x)$ denote the deletion factor and the original table,
respectively.

At slot $j$ call an address $x$ active when
$$
           S_x=\sum_{\substack{m^{10}<q\le Y\\q\mid x}}
                 v_2(q-1)<j,\qquad Y=X^{1/B^5},
$$
summing over primes. An inactive totient term is integral in
turns. Count active addresses in a $2$ by $2$ array, with rows
$r,r'$ and columns $v=0,1$. Each entry counts the two possible
$u$. For entries $(a,b)$ and $(c,f)$ in the two rows put
$$
        s_j=(a+b,c+f,a+c,b+f),\qquad
        \text{capping each coordinate at two}.
$$
We call this tuple the signature. Two signatures are incompatible
if the sum in some coordinate is one. For any fixed number of
distinct positions, the signatures have asymptotically the
independent laws obtained from eight independent Bernoulli($p$)
sites per position. This follows at fixed $t$ by the
[score law](paired-intact-activation.md#2-when-a-totient-term-can-contribute)
on the two independent rows.

Two estimates suffice. For each incompatible pair $s,s'$,
$$
     \mathbb E_{j\ne k}
     \left|\mathbb E\mathbf1_{s_j=s,\ s_k=s'}V_j\overline{V_k}\right|
                                                           =o(1). \tag{4}
$$
Here the indices are uniform distinct choices in the window.
If $s$ has a coordinate equal to one then also
$$
     \mathbb E_j
     \left|\mathbb E\mathbf1_{s_j=s}V_j Z\right|=o(1),
     \qquad
     Z\in\{1,T_U\},\quad T_U=T_A\overline{T_F}.                 \tag{5}
$$
We prove these with the same strict-pair and step quantifiers
as the theorem. Expand each signature condition into its finitely
many individual activity patterns.

**A row sum equal to one.** Freeze $t$ and the other row.
Across the indicated positions on this row just one totient
can contribute. Use [activation (6)](paired-intact-activation.md#3-from-one-active-address-to-one-whole-slot)
at this site. Its common record supplies all other activity indicators on this
row and approximates the true omission to $o(1)$ uniformly.
The conditional norm there bounds the contribution even after
taking absolute values before averaging the winning position.
All factors on the frozen row are bounded by one. This proves
the required estimates in this case for every legal gap.

**A column sum equal to one.** Now freeze $r,r'$ and average in
$t$. The coincidence $r=r'$ costs $1/N$. All other rows give
distinct addresses at the selected positions by the disjointness
of the original trial. Let $x$ be the winning address on the
specified side of the gap. The expression on that side is
$$
              f(x)=w(x)\mathbf1_{S_x<j} e(l2^{-j}\varphi(x))
                         \quad(l=\pm1) .                        \tag{6}
$$
If the winner is at $k$, exchange the index names. The weight
$w$ imposes the other activity conditions on this side and can
include its part of the omission. The reference terms of $T_U$
cancel. All the competing terms on the opposite side, including
their true angular phases, make up a function $g(x+G)$ or
$g(x-G)$, $|g|\le1$. Both functions are fixed before choosing
$G$. For a near winner put the scan condition into $f$. For
a far winner put it into $g$ using $x-G$, and restrict $x$
only to $[X,4X]$. Extend by zero on the group of order $M=16X$.

For (5) approximate the omission on the winning side by taking
the first $\lceil5\log_2m\rceil$ terms beyond $L$ at each
vertex and using
$$
     V(y)=y(F_P(y)-F_{m^4}(y))-\chi_P(y)+O(Xm^{-3})
$$
as in [activation §2](paired-intact-activation.md#2-when-a-totient-term-can-contribute).
In the leading real argument use the midpoint of a cell of $x$
of length $X/m^4$, adding the fixed offset. This contributes
$O(2^{-L}X/m^4)=o(1)$, and the total approximation error
is $o(1)$ uniformly. Thus $|w|\le1$ and it only needs the
interval label of $x$ in a partition of size $m^{O(1)}$,
its parity and membership of $x$ in $O(B)$ specified classes
at each odd prime through $Y$. This includes the signs of
all angular factors in (6).

We next prove the needed strict-gap estimate. The small
denominators in this proof require care because the weight of
an active totient at frequency one is near the typical
two-adic valuation.

## 3. Fourier estimates for one active address

Use normalized Fourier coefficients on the group of order $M$.
For $f$ in (6) and every fixed small $\theta>0$ we show
$$
 \begin{gathered}
       f=f_{\rm err}+f_{\rm maj}+f_{\rm min},\\
       \|f_{\rm err}\|_1\ll\theta+o(1),\qquad
       \|f_{\rm maj}\|_2=o_\theta(1),\qquad
       \|f_{\rm min}\|_2\le1,\quad
       \|\widehat f_{\rm min}\|_\infty\le e^{-10B^2}.           \tag{7}
 \end{gathered}
$$
All norms use probability measure. Write $x=d_0\ell$ with
$\ell$ its largest prime factor. Set $H=\exp(1000B^2)$,
and form the shorter score
$$
       S_x^\dagger=\sum_{\substack{H^4<q\le Y\\q\mid x}}v_2(q-1)
$$
over primes. Retain $f^*$ on the conditions
$$
 \ell>X^\theta,\quad \ell\nmid d_0,\quad v_2(d_0)\le B^{1/4},
 \quad j-v_2(\varphi(d_0))>3,\quad
       |S_x^\dagger-v_2(\varphi(d_0))|\le B^{3/8}.              \tag{8}
$$
The discarded part is $f_{\rm err}$. Indeed the expected
logarithm of the part supported on primes through $X^\theta$
is $O(\theta\ln X)$ by summing $\ln q$ over prime powers,
and repeated larger primes cost $O(X^{-\theta})$. The power
of two has bounded expected valuation. By the
[weighted prime sums](prime-poisson.md#1-weighted-prime-sums),
the expected contribution missing from $S_x^\dagger$ in
$v_2(\varphi(x))$ is $O(\ln B)$, since the additional lower
cutoff has $\ln\ln(H^4)=O(\ln B)$. Also the activations with
$v_2(\varphi(x))>j-B^{1/4}$ have probability $o(1)$ by
[activation (4)](paired-intact-activation.md#2-when-a-totient-term-can-contribute),
or the same score proof with $x$ uniform on $[X,4X]$.
For large $X$ the score primes are below $X^\theta$, so on
the retained largest-prime branch $S_x^\dagger$ is a score
of $d_0$. This proves the error bound. On that branch
$\varphi(x)=\varphi(d_0)(\ell-1)$.

### 3.1. Replacing a prime by a unit in the Fourier calculation

For fixed $d_0$ put $T=X/d_0\gg X^\theta$. The eligible
primes $\ell$ lie in $[T,4T]$ with
$\ell>\max(P^+(d_0),X^\theta)$, where $P^+(1)=1$.
On each interval label the test depends on $\ell$ through
$\ell\bmod 2^j$ and the prime hits through $Y$. A hit at an
odd prime requires one of $O(B)$ reduced classes of $\ell$
after removing deterministic answers. All tests in (8) are
then fixed. Use the uniform unit model at the modulus
$$
            2^j\prod_{2<q\le Y} q
$$
over primes, allowing an additional factor specified below.
All prime divisors of the modulus are smaller than the sampled primes.

We give the quantitative estimates for this replacement.
The bounded test has an approximation $P_0$ and a positive
error majorant $E_0$ satisfying $\mathbb E_* E_0\le e^{-10^5 B^2}$
under the unit-group average $\mathbb E_*$. Both polynomials are
supported on characters of conductor at most
$\mathcal H=X^{C/B^3}$ for a sufficiently large absolute
constant $C$. Indeed use the subset expansion of
[activation (5)](paired-intact-activation.md#2-when-a-totient-term-can-contribute)
with $\lceil C'B^2\rceil$ in place of $H_0$, keeping the
dyadic coordinates fixed. The number $u$ of primes hitting
any recorded class is a sum of independent indicators in
the unit model, with total mean $O(B^2)$ by Mertens. Thus
$\mathbb E\binom{u}{s}\le (C''B^2)^s/s!$ and
$2\cdot 3^s\binom us$ has the desired small mean at
$s=\lceil C'B^2\rceil+1$ by choosing $C'$ large enough.
Each term uses at most $s$ primes through $Y$, giving
$2^j Y^s\le\mathcal H$ for suitable $C$. The Fourier
coefficients on the unit group of both polynomials are
bounded by their $L^1$ norms, at most $1+o(1)$. Adjoining
a factor $c\le\mathcal H^{1010}$ to the modulus and
multiplying the test by $e(bd_0\ell/c)$ only increases
the conductor bound to $c\mathcal H$. The original error
majorant and its mean bound still apply.

Here is the estimate on primes used with these polynomials.
Let $I\subset[1,4]$ be an interval, let $\psi$ be its
indicator convolved with a fixed nonnegative smooth bump
of integral one rescaled to width $e^{-10^5 B^2}$, and take
$|\gamma|\le\mathcal H^{1010}$. For any such polynomial $P_0$ we have
$$
 \begin{aligned}
 \frac{\ln T}T\sum_{\ell\ {\rm prime}}
         P_0(\ell)e(\gamma\ell/T)\psi(\ell/T)
   &=\int \psi(v)e(\gamma v)\frac{\ln T}{\ln(Tv)}
       \left(\mathbb E_* P_0
             -(Tv)^{\beta-1}\mathbb E_* P_0\overline{\chi_*}
       \right)dv\\
   &\hspace{1em}+O_\theta(e^{-10^4B^2}).
 \end{aligned}                                                  \tag{9}
$$
The second term is omitted unless an exceptional primitive
real character with real zero $\beta$ occurs and lifts to
the modulus. Each integral coefficient is $O((1+|\gamma|)^{-1})$
by bounded variation, including for intervals shorter than
the smoothing width.

For completeness, apply the [primitive twist proof](prime-transfer.md#1-a-summable-estimate-for-primitive-twists)
with height and conductor cutoff $Q=T^{B^{-5/2}}$, extracting
the possible exceptional zero as in
[the pivot prime estimate](paired-intact-pivot.md#2-prime-count-and-exclusion-of-a-possible-exceptional-conductor).
All required conductors are below $Q$ for large $X$. In the
smoothed explicit formula use the weight
$\psi(v)e(\gamma v)\ln T/\ln(Tv)$. Its Mellin transform is
bounded in the fixed strip, with bound
$O_\theta(T^{O_\theta(B^{-3})}(1+|\Im s|)^{-8})$ by eight
integrations by parts. The low zeros with real part at least
$1/2$ in the layer
$j'\le(1-\Re s)\ln T<j'+1$ number
$O(\exp(7.5B^{-5/2}(j'+1)))$ over all primitive characters
by the log-free density estimate used there. Each contributes
$O(e^{-j'})$. After the possible exceptional zero the
Landau–Page bound starts the layers at $c_0 B^{5/2}-1$
for an absolute $c_0>0$. Their total is therefore
$O(e^{-c_1 B^{5/2}})$ for some $c_1>0$. Above height $Q$
the local zero count and the transform decay give
$O_\theta(Q^{-2})$ even after summing over the $O(Q^2)$
characters. Zeros below real part $1/2$, prime powers and
the shifted contour cost $T^{-1/2+o(1)}$ in total, as in
the cited proof. Each primitive character induces at most
one character on the ambient unit group. These estimates
give (9) from the pole and the possible exceptional zero.

For an original bounded test, smooth the interval before
inserting $P_0$. The boundary cost by integer counting is
$O((e^{-10^5 B^2}+1/T)\ln T)$ in the normalization of (9).
Use (9) with $E_0$ at $\gamma=0$ for the replacement error,
since both group coefficients are bounded by its mean.
We can also put the original test into the two group
coefficients instead of $P_0$. The total error in the
formula is then $O_\theta(e^{-9000B^2})$. This precision
holds after restricting the permitted $d_0$ arbitrarily.
Summing over $m^{O(1)}$ intervals per $d_0$ and using
$\sum_{d_0}T/\ln T\ll_\theta X$ still leaves error
$O_\theta(e^{-8000B^2})$ in the normalized mean.

### 3.2. Large denominators

To bound $\mathbb E_x f^*(x)e(\xi x)$ first suppose there is
no reduced approximation
$$
       \xi=b/c+\delta,\qquad c\le\mathcal H^{1010},\quad
                   |\delta|X\le\mathcal H^{1010}.               \tag{10}
$$
For each $d_0$ use the initial approximation $P_0$ on each
interval. The positive majorant bounds its error also against
$e(\xi x)$, using (9) on $E_0$ at zero with a fixed nonnegative
smooth majorant of $[1,4]$ independent of the cell. The same
proof of (9) works for such a weight supported in $[1/2,5]$.
Each character factors through a modulus $a\le
\mathcal H$. Expanding it in additive characters modulo $a$
with coefficients of absolute value at most one gives
$O(\mathcal H^3)$ terms in total, with prime phases
$e((d_0\xi+u/a)\ell)$.

Take Dirichlet approximation through
$\lfloor T/\mathcal H^{100}\rfloor$ for the new frequency.
If the reduced denominator $q$ is at least $\mathcal H^{100}$,
the [Vaughan bound used in the bootstrap](bootstrap.md)
gives
$$
            O\big((T/\sqrt q+T^{4/5}+\sqrt{Tq})(\ln T)^5\big)
$$
for the prime sum over any such interval by differencing
endpoints and partial summation. This saves every factor above.
A smaller denominator requires, with $R=\mathcal H^{101}$,
$$
            \|w d_0\xi\|\le 2R d_0/X
                       \quad\text{for some }1\le w\le R,         \tag{11}
$$
by taking $w=aq$.

There are $O(D_0/R^2)$ such $d_0$ on each dyad
$[D_0,2D_0)$ with $D_0\le4X^{1-\theta}$. If $D_0\le R^6$,
one solution would give (10). Otherwise, given $D_0/R^2$
solutions, some $w$ occurs at least $D_0/R^3$ times with
$\|w d_0\xi\|\le\Delta=4RD_0/X$. Two have difference
$1\le s\le3R^3$, giving $\alpha=\|sw\xi\|\le2\Delta$.
If $\alpha=0$ this gives (10). For $\alpha>0$, count along
classes of $d_0$ modulo $s$, with lifted step of magnitude
$\alpha$. The number over all classes is
$$
   O\big(s(1+D_0\alpha/s)(1+\Delta/\alpha)\big)
                    =O(s\Delta/\alpha+D_0\Delta).
$$
The second term is negligible. Hence
$\alpha\ll sR^3\Delta/D_0\ll sR^4/X$, again giving (10)
at denominator $sw$. The claimed count follows. Even bounding
the original test by one, these $d_0$ cost $O(m/R^2)$ by
counting $O(X/d_0)$ candidates each. Thus the original
Fourier coefficient is $\ll_\theta e^{-100B^2}$ outside (10).

### 3.3. Reducing to a dyadic order

On (10), use (9) with $\gamma=\delta X$ and include
$e(bd_0\ell/c)$ in the unit-group calculation. If
$|\delta|X>H$, the integral bound suffices. For either
coefficient of (9) to survive one must have
$$
         v_2(c)=j-v_2(\varphi(d_0))+v_2(d_0).                   \tag{12}
$$
Indeed the active phase has linear coefficient in $\ell$ of
reduced dyadic denominator $2^{j-v_2(\varphi(d_0))}$ since
$l=\pm1$. Its depth exceeds three by (8). If the depth of
the other coefficient is different, the combined depth is
the larger one. Averaging over the odd residues of $\ell$
at two then gives zero, even with the exceptional character,
whose component there factors through modulus eight.

Suppose $c>H$ and write $c_0$ for its odd part. Then (12)
and (8) give $c_0\ge\exp(900 B^2)$. The $d_0$ with
$(d_0,c_0)>c_0^{1/8}$ cost at most
$$
    O\left(m\sum_{\substack{u\mid c_0\\u>c_0^{1/8}}}1/u\right)
                         \le m c_0^{-1/8+o(1)}
$$
by the divisor bound. Otherwise the odd additive denominator
$c'=c_0/(d_0,c_0)$ is at least $c_0^{7/8}$. A prime power
$q^v\parallel c'$ with $v>1$ makes the two group coefficients
zero by averaging over the last digit at $q$. All hits there
depend only on reduction modulo $q$, and the real component
at an odd prime factors through that prime.

When $c'$ is squarefree, condition at each prime $q\mid c'$
on the hit data. The conditional average of the local additive
factor times the real or principal character has mean absolute
value at most
$$
                \min(1,(O(B)+\sqrt q)/(q-1)).
$$
In fact the complete unit sum is bounded by $\sqrt q$ by
the Gauss sum bound, and removing and reporting the hit
classes adds at most twice their number. The estimates multiply
by independence in the unit group even for a bounded function
of all the records together. The primes through $B^{1.8}$
have product $\exp(o(B^2))$, and each larger prime contributes
at most $q^{-1/4}$ eventually. Either coefficient is therefore
$\ll e^{-100B^2}$. This fits the interval count.

For $\widehat f^*(\nu)=\mathbb E_x f^*(x)e(-\nu x/M)$ we
have now proved the last bound of (7) outside the arcs
$$
          -\nu/M=b/c+\delta\bmod 1,\qquad
                  c\le H,\qquad |\delta|X\le H .               \tag{13}
$$
On these arcs the part of the coefficient on $d_0$ failing
(12) is $O_\theta(e^{-8000 B^2})$ by (9). We still need to
control the sum of the squares of the remaining coefficients.

## 4. The energy of the resonant frequencies

The arcs (13) contain $O(H^3)$ frequencies, each with a
unique reduced approximant by rational spacing. Group them
by $u=v_2(c)$. Write $P_u$ for any trigonometric polynomial
on the cyclic group with frequencies in the corresponding
group. Uniformly in $u$ and $P_u$,
$$
 \mathbb E_{x\bmod M}|P_u(x)|^2
  \mathbf1_{\{|S_x^\dagger-(j-u)|\le 2B^{3/8}\}}
                                 =o(1)\|P_u\|_2^2.              \tag{14}
$$
Evaluate the score on integer representatives $1,\ldots,M$.
For a proof normalize $\|P_u\|_2=1$ and compute every fixed
moment of $(S_x^\dagger-2B)/\sqrt{6B}$ with weight $|P_u|^2$.

Each product of divisibility indicators is one divisibility
by $D_0\le Y^{O(1)}=X^{o(1)}$, coprime to all denominators
through $H^2$. The difference of two frequencies divided by
$M$ is within $2H/X$ of a rational of denominator $\le H^2$.
If that rational is nonintegral, summing along multiples of
$D_0$ costs $O(H^2)$ by the geometric sum bound since
$2D_0 H/X=o(H^{-2})$. If it is integral, comparison along
the progression to $1/D_0$ times the full sum costs $O(H)$
by partial summation against the slow phase. Thus in the
normalized mean all off-diagonal terms cost $O(H^2/M)$ per
divisibility and frequency pair, while the diagonal gives
$1/D_0+O(1/M)$. The absolute coefficient sum of $|P_u|^2$
is $O(H^3)$ by Cauchy and Parseval. The moment terms cost
$X^{o(1)}$ in number and size, so the total error is $o(1)$.

The resulting moments are those of the independent model
with hit probabilities $1/q$, up to $o(1)$. By the
[weighted prime sums (3)](prime-poisson.md#1-weighted-prime-sums)
the mean is $2B+O(\ln B)$, the variance $6B+O(\ln B)$ and
each higher fixed cumulant $O(B)$ before standardizing.
Indeed the sum of $v_2(q-1)^k/q$ on this range is
$B\sum_{a\ge1}a^k2^{-a}+O_k(\ln B)$, and terms with
denominators $q^2$ cost $O_k(1)$. The normal limit by
moments holds for every sequence of normalized polynomials.
This implies (14) by the continuity of the limit and shrinking
standardized width of the indicated bands.

On the support of $f^*$, (12) implies membership in the band
of (14) by (8). Let $E_u$ denote the condition (12) for a
given $u$. These conditions are disjoint. For any unit-norm
polynomial $P=\sum_u P_u$ on (13), the last estimate of §3
gives
$$
 \begin{aligned}
  |\langle f^*,P\rangle|
   &\le o(1)+\sum_u|\langle f^*\mathbf1_{E_u},P_u\rangle|\\
   &\le o(1)+
       \left(\sum_u\|f^*\mathbf1_{E_u}\|_2^2\right)^{1/2}
       \left(\sum_u o(1)\|P_u\|_2^2\right)^{1/2}=o(1).
 \end{aligned}
$$
The nonresonance errors times $O(H^{3/2})$ still tend to zero.
This proves the projection $f_{\rm maj}$ of $f^*$ onto (13)
has norm $o(1)$. Its orthogonal complement $f_{\rm min}$
has the Fourier bound proved in §3, completing (7).

## 5. Cancellation along the strict gaps

The [gap majorant (3)](paired-gap-correlation.md#3-a-majorant-for-strict-gaps)
gives a positive measure $\lambda$ on the cyclic group of
order $M$. It has total mass $m^{O(1)}$, with at least $1/X$
per occurrence of a selected strict pair. At $T_*=\exp(B^2)$,
the sums $\sum_G\lambda(G)e(\nu G/M)$ are bounded by
$m^{O(1)} T_*^{-1/2}$ except for $O(T_*^2)$ frequencies.

For any $g$ of modulus at most one fixed before the gap,
the correlation $\mathbb E_x f_{\rm min}(x)g(x\pm G)$
as a function of $G$ has Fourier coefficients with absolute
sum $\le1$ and square sum $\le e^{-20B^2}$ by Parseval and
(7). When expanding the square against $\lambda$, each
exceptional frequency difference costs at most $e^{-20B^2}$
times the total mass by Cauchy. Hence
$$
 \sum_G\lambda(G)
    |\mathbb E_x f_{\rm min}(x)g(x\pm G)|^2
      \ll m^{O(1)}(e^{-B^2/2}+e^{2B^2}e^{-20B^2}).              \tag{15}
$$
The other two contributions to the correlation are
$O(\theta)+o_\theta(1)$ uniformly by (7).

For any fixed error tolerance, choose $\theta$ sufficiently
small. Then (15) gives $\mathbb E_x f(x)g(x\pm G)$ within that
tolerance of zero outside $O(X e^{-.4B^2})$ selected pairs,
counted with multiplicity. The normalization from group to
scan averages costs only a fixed factor. At fixed $r,r'$
all tests in §2 together number $m^{O(1)}$, including every
step prime, both windows, activity patterns, choices of one
or two slots and omission factors. They are fixed before the
gap. Take a union at fixed rows and then average the exceptional
counts over those rows. The selected family has size
$\ge Xm^{-O(1)}$, so at almost every pair the fraction of bad
row pairs is $o(1)$ by Markov's inequality. Letting the fixed
tolerance decrease to zero sufficiently slowly proves (4)–(5)
for every legal step simultaneously. No union over the
$N^2$ row pairs was taken.

## 6. The weighted Bessel bound

For each signature $s$ let $\pi_s$ be its probability under
the eight independent Bernoulli trials. Take any subset
$\mathcal J'\subset\mathcal J_p$ of relative density bounded
away from zero and form the vectors in $L^2(t,r,r')$
$$
      Y_s=\frac1{\pi_s}\mathbb E_{j\in\mathcal J'}
                                \mathbf1_{s_j=s} V_j.
$$
By the two-slot score law, the frequency of $s$ divided by
$\pi_s$ tends to one in $L^2$, so $\|Y_s\|_2\le1+o(1)$.
Incompatible signatures have inner product $o(1)$ by (4).
All errors are uniform over such subsets at a fixed positive
lower density.

A clique means a set of pairwise incompatible signatures.
For any clique $C$ and any $T$ of $L^2$ norm at most one,
$$
        \sum_{s\in C}|\mathbb E T Y_s|^2\le\|T\|_2^2+o(1)
$$
by the maximum absolute row sum bound on the Gram matrix.
Cover a family $\mathcal S$ of signatures by $n$ cliques
with repetitions, each $s$ occurring $d_s>0$ times.
Summing the inequalities and using Cauchy gives
$$
     \left|\sum_{s\in\mathcal S}\pi_s\mathbb E T Y_s\right|^2
           \le K^2\|T\|_2^2+o(1),\qquad
               K^2=n\sum_{s\in\mathcal S}\pi_s^2/d_s .         \tag{16}
$$
The [integer checker](experiments/paired_intact_activation_rms.py)
constructs two covers with $n=2000$ and verifies
$$
 \begin{array}{c|c|c}
 p&\mathcal S& K^2\\ \hline
 .18 &\text{all 35 signatures}& <.170534<.413^2\\
 .277 &\text{at least one coordinate equal to one}&
                                  <.169617<.412^2 .
 \end{array}
$$
It enumerates the $3^4$ possible arrays with their binomial
weights and checks every candidate clique directly by the
incompatibility rule. Greedy selection only finds the covers.
No optimality assumption is needed. The final computations
use rational arithmetic.

Use the first cover with $T=T_A$ or $T=T_F$. By (3) the sum
before squaring in (16) is exactly the average over $\mathcal J'$
of the respective one-deletion mean squares. Were (1) violated
on a positive fraction, restricting to a positive fraction
violating one fixed bound would contradict (16). This proves (1).

## 7. Bounds involving the intact first harmonics

At $p=.277$ write
$$
        A_*=A(\varnothing),\quad F_*=F(\varnothing),\quad
        a=(1-p)^8,\quad b=\rho^2,\qquad
        \rho=\exp(-1/(8\ln2)).
$$
Let $c$ be the probability that **no** signature coordinate
is one, so
$$
 c=\sum_{v=0}^8 c_v p^v(1-p)^{8-v},\qquad
           (c_v)=(1,0,4,0,22,40,28,8,1).
$$
The counts sum $\prod_{i=1}^4\binom2{n_i}$ over arrays of four
entries $n_i$ with the specified total and line restrictions.
In particular $c<.18592$ and $c-(1-b)a<.1636$, since $b<.70$.

For all but $o(d)$ indices of the second window one has
$$
 \begin{aligned}
 |A(\{j\})-a A_*|
    &\le c-a+.412\sqrt{\mathcal D_+}+o(1),\\
 |F(\{j\})-a F_*|
    &\le c-a+.412\sqrt{1-F_*^2}+o(1),\\
 \mathcal D &= 1-A_*^2-\frac{(F_*-b A_*)^2}{1-b^2},
                  \qquad \mathcal D_+=\max(0,\mathcal D).
 \end{aligned}                                                  \tag{17}
$$
In particular the actual measurements alone give the following
upper bound on the intact complete first harmonic. Put
$u_j=(|A(\{j\})-aA_*|-(c-a))_+/.412$. Then
$$
            F_*\le b A_*+
             \sqrt{(1-b^2)(1-A_*^2-u_j^2)_+}+o(1).              \tag{18}
$$
The estimated quantity is the mean square of the complex
row mean at frequency one for the actual turns minus the
true omissions, with **no deletion**.

To prove (17), use the second cover of §6. By (5) the linear
functionals $T\mapsto\mathbb E T Y_s$ for these signatures are
$o(1)$ on $1$ and $T_U$. The Gram matrix on these two vectors
has diagonal entries one and off-diagonal entries
$$
            \mathbb E T_U
             =\mathbb E_t|\mathbb E_r e(U_i)|^2=b+o(1)
$$
by the [omitted mean](paired-intact-activation.md#1-the-masks-and-bounds).
Also $\mathbb E T_A=A_*$ and
$\mathbb E T_A\overline{T_U}=F_*$. Thus in (16) we may replace
$T_A$ by its component orthogonal to $1,T_U$, whose squared
norm is $\mathcal D+o(1)$. For $T_F$ remove just its component
on $1$, leaving squared norm $1-F_*^2$.

The all-zero signature has $V_j=1$ and its vector $Y_s$
tends to $1$ in $L^2$ by the same frequency estimate as in
§6. All other uncovered signatures have total mass $c-a$,
so their contribution costs at most $c-a+o(1)$. This proves
(17) for averages on any positive-density $\mathcal J'$.
Restricting to positions violating either side by any fixed
margin gives (17) for individual positions outside $o(d)$.
Equation (18) follows by rearranging the first bound, using
$\mathcal D\ge-o(1)$.

Finally $\mathcal D\le 1-F_*^2$, and
$|A_*-bF_*|\le\sqrt{(1-b^2)(1-F_*^2)}+o(1)$ by the same
Gram matrix. So $F_*$ sufficiently close to one forces both
strict bounds in (2), with fixed slack. Conversely, a violation
of (2) outside the exceptional indices forces $1-F_*\gg1$.
By averaging the independent copies and using the triangle
inequality,
$$
    1-F_*\le 2\mathbb E_{t,r}|e(F_0^\varnothing(t,r))-1|,
$$
where $F_0^\varnothing$ is the original reference-zero turn.
Some fixed row therefore satisfies
$\sum_t\|F_0^\varnothing(t,r)\|\gg X$, still on deleting a
sufficiently small fixed fraction at the scan ends. Apply
[the fixed threshold theorem (1)](paired-intact-threshold.md)
with threshold $.62$ and
[the total excess theorem (1)](paired-intact-excess.md).
The former gives both separate counts at this prime. The
latter gives a total excess $\gg X$ outside the indicated
fraction of primes, hence a fixed positive simultaneous gain
on $\gg X$ starts at each such prime by boundedness.
This proves the alternative in §1. The case $F_*=1$ remains
possible under the bounds.
