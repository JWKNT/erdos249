# A sharper bound on a common window of fresh scans

There is a common window of integer scales on which the larger
reference score, averaged over step primes near the two endpoints,
is below **$.842887$** for all but boundedly many distinct strict
gaps. The window is one of the two in
[Fresh scans §1](paired-intact-fresh.md#1-trials-and-bounds)
at each sufficiently large prime cutoff. The estimate with
the choice of reference made separately on each row is **$.843009$**.
Both retain the original strict pairs and the original odd pairing.

We use the same eight-site projection as in Fresh scans. We
increase the coefficient of the step variance from $.684$ to
$.834$ by allowing a cubic error where one of the two fields
is small. To absorb that error we estimate the sum and difference
of the fields together, using a strengthened inequality under
doubling. The resulting one-site bound is sharp.

## 1. Statements

Let $p$ tend to infinity through primes, $X_0=2^{10p-1}$
and $\xi=10^{-10}$. Take all integer scales on each side
$$
 \mathcal X_-=[(1-\xi)X_0,X_0),\qquad
 \mathcal X_+=[X_0,(1+\xi)X_0].
$$
Use any family of common strict gaps with $G=o(X_0)$ uniformly,
as in Fresh scans (2). In particular one may take the
[unconditional supply there](paired-intact-fresh.md#supply-of-common-fresh-positions).
We use its notation, with $m_-=10p-1$, $m_+=10p$,
$M_s=m_s^3$ and $h=\ell H_s$ at a legal step prime
$\ell\in[M_s,2M_s]$ on side $s$. For the
[original divisor sums](paired-disjoint.md#1-the-statistic)
write
$$
 B_k(t)=\sum_{j=1}^k 2^{-j}V(t+j),\qquad D_k=\Delta_h\Delta_G B_k,
 \qquad A_i=D_{L_X}(t+2rh)-D_{m_s}(t+ih).
$$
Keep the full physical scan $I_X$ and all rows
$N_X\le r<2N_X$, $N_X=\lfloor X^{.8}\rfloor$. With
$e(x)=\exp(2\pi\mathrm i x)$, take $C_i(r)=|\mathbb E_t e(A_i)|$.
The scores at $(s,G,\ell)$ are
$$
 \max_{X\in\mathcal X_s}\max_{i=0,1}\mathbb E_r C_i(r)
     \quad\text{or}\quad
 \max_{X\in\mathcal X_s}\mathbb E_r\max_{i=0,1} C_i(r),
$$
called fixed reference and row choice, respectively.
In particular the maximizing scale may depend on the prime.

The conclusions hold separately for either of the following
changes of row score.

* For any fixed nonzero integer $k$ use
  $\sup_F|\mathbb E_t e(k A_i+F(t))|$, with a fixed degree bound
  and arbitrary real polynomials separately on each residue
  modulo $h$ as in Fresh scans §1.
* With $\rho=\exp(-1/(8\ln2))$ use
  $$
    \mathbb E_t\left[\cos(2\pi A_i)
       +.413699\,\rho^{-2}1_{E_i}(1-\cos(2\pi Y_i))\right],
      \qquad Y_i=D_\infty(t+2rh)-D_\infty(t+ih).                \tag{1}
  $$
  Here $E_i$ requires $\|(B_{L_X}-B_\infty)(v)\|\le10^{-7}$
  at all eight sites $v\in t+\{ih,2rh\}+\{0,h\}+\{0,G\}$.
  This includes the ordinary signed mean by dropping the
  nonnegative added cost.

At the lower and upper endpoints take the legal primes in
$[M_s,(1+\epsilon)M_s]$ and $[(2-\epsilon)M_s,2M_s]$,
respectively, with $1/\ln M_s\le\epsilon\le10^{-5}$ as in
Fresh scans. Give their statistics weights $w,1-w$.
A mean on any interval uses uniform legal primes.
A rank means the $K$th largest value. Full means and ranks
use the entire legal prime range. The interval maximum in the
last row is over all subintervals of length at least
$M_-/\ln M_-$, taking the mean in each.

**Theorem.** Use the indicated prime statistic $T_s(G)$ on
each side. For a sufficiently large fixed $K$ and all
sufficiently large $p$, write $T_s^*$ for the $K$th largest
$T_s(G)$ over the distinct gaps, if there are at least $K$.
Then
$$
              \alpha T_-^*+(1-\alpha)T_+^*<B.                 \tag{2}
$$
In particular on at least one side $T_s(G)<B$ except at
fewer than $K$ numerical gaps. The side can depend on $p$,
the family and the chosen assertion. Any prime rank in the
table may also be replaced by a mean. The last two columns
are parameters for the proof.

| Lower side | Upper side | Reference | $w$ | $\alpha$ | $B$ | $g$ | $d$ |
|---|---|---|---:|---:|---:|---:|---:|
| Endpoint means | Endpoint ranks | Fixed | $2/3$ | .3543 | .842896 | .834 | .3230 |
| Endpoint means | Endpoint ranks | Row | $2/3$ | .3913 | .843019 | .5638 | .3590 |
| Endpoint means | Endpoint ranks | Fixed | .634 | .3542 | **.842887** | .834 | .3202 |
| Endpoint means | Endpoint ranks | Row | .634 | .3912 | **.843009** | .5638 | .3560 |
| Endpoint ranks | Endpoint ranks | Fixed | $2/3$ | .5000 | .843386 | 0 | .4670 |
| Endpoint ranks | Endpoint ranks | Row | $2/3$ | .5544 | .843578 | $-.199$ | .5230 |
| Full mean | Full mean | Fixed | | .3880 | .843663 | .834 | .5483 |
| Full mean | Full mean | Row | | .4184 | .843811 | .5638 | .5918 |
| Interval maximum | Full rank | Fixed | | .4009 | .844083 | .834 | .6717 |

All the thresholds exceed the rational prediction
$\rho=.83498887288\ldots$. For example, in the third row with
endpoint means, on the successful side take any nonexceptional gap. Choose
a scale and a reference at each prime. The ordinary signed mean
over those trials is below $\rho$ if the same weighted mean of
$\rho^{-2}1_{E_i}(1-\cos(2\pi Y_i))$ reaches $.0191$.
No such lower bound is assumed or proved here.

The [integer verifier](experiments/paired_intact_fresh_blocks.py)
checks the constants and the two potential tables. Run
`python3 -B experiments/paired_intact_fresh_blocks.py`
with NumPy from the repository root. Decimals used in bounds
are exact rationals.

## 2. The projected product and the step variance

Suppose (2) fails with $K\to\infty$ and $p$ sufficiently
large along the counterexamples. Draw the side with weights
$\alpha,1-\alpha$, then a uniform gap among the $K$ highest scores on that side,
and likewise use uniform draws among the first $K$ for
each prime rank. This can only increase the quantity being
bounded. Use the specified means in the other cases.
The gap masses on each side and the prime masses given each
side and gap tend uniformly to zero. For the interval means,
Fresh scans §2 gives $\gg M_s/\ln^2 M_s$ legal primes even in
the shortest interval. The separation, common
scan and projection arguments of
[Fresh scans §§2–4](paired-intact-fresh.md#3-projection-onto-common-conditional-means)
therefore apply with $a=4$. In particular no overlap between
the two selections of gaps is required.

Here is the input from that projection. Set
$$
 u=\rho^{1/4},\quad \tau=4u^3(1-u),\quad
 S=1+\rho,\quad s_0=1-\rho,\quad \lambda=s_0/\tau-1 .
$$
At each site of the cyclic scan and for each draw of the atom
units there is a law of two units $R,R'$ with Haar ratio.
Use the same law through $J$ successive powers of two and put
$$
 A=\mathbb E R^{2^j},\qquad C=\mathbb E (R')^{2^j},\qquad
 U=|u+(1-u)A|^4,\qquad V=|u+(1-u)C|^4.
$$
From now on $V$ denotes this second real field. The fields
are common to all trials, and lie in $[(2u-1)^4,1]$ with
$(2u-1)^4>.69129$. Write $b=(2r-i)h$. It suffices to bound
the mean over starts, trials, powers and draws of
$$
   \left(\prod_{v\in\{0,G\}+\{0,h\}}
                    U(t+v)V(t+b+v)\right)^{1/4}.              \tag{3}
$$
For the enlarged signed cost (1) we justify this in §6.
The change to the common intervals and the cutoff error
together cost less than $3\cdot10^{-7}+o(1)$. All other
errors can be made arbitrarily small by taking the scale
limit first at fixed projection tolerance and $J$, then
refining the tolerance and increasing $J$.

Apply AM–GM between the two gap translates in (3) and
reindex on the cyclic scan. This leaves the mean of
$$
       \sqrt{U(t)U(t+h)V(t+b)V(t+b+h)}.
$$
Write $x,y$ for the respective arithmetic means of the two
pairs, and $a_1,a_2$ for their variances. Set $c_*=.834$.
Dividing by $xy$ and using AM–GM gives
$$
 \begin{aligned}
 \sqrt{(x^2-a_1)(y^2-a_2)}
 &\le xy-\tfrac12((y/x)a_1+(x/y)a_2)\\
 &\le xy-\tfrac{c_*}2(a_1+a_2)+\mathcal E,
 \end{aligned}                                                \tag{4}
$$
where $\mathcal E$ is the sum of the two positive-part
errors. For the first,
$$
 \tfrac12(c_*-y/x)_+a_1
       \le\frac{2(\rho-y)_+^3}{27c_*^2\cdot.845}.              \tag{5}
$$
Indeed when $x\ge.845$ put $r_0=1-x$, so $a_1\le r_0^2$.
Use $c_*<\rho$ and maximize $r_0^2(\rho-y-c_*r_0)_+$.
When $x<.845$ use $a_1\le(x-.691)^2$ and increase $x$
to $.845$ in $(c_*-y/x)_+(x-.691)^2$. At that point
$(x-.691)^2\le(1-x)^2$ and the same proof applies.

For a real $a$ let $a_-=\max(0,-a)$ and put
$$
 X_1=(\Re A)_-,\qquad X_2=(\Re C)_-,\qquad
             J_0(x)=x(1-.064x).
$$
We have $(\rho-U)_+\le\tau J_0(X_1)$ and the corresponding
bound for $V$. Indeed $U\ge (u-(1-u)X_1)^4$, and for
$r_1=(1-u)/u$ the quadratic coefficient in this lower bound
after division by $\tau$, even allowing for the cubic term,
is at least $3r_1/2-r_1^2>.064$. Thus by (5), symmetry,
Jensen and translation invariance the mean of $\mathcal E$
is at most the spatial mean of
$$
              \mathcal E_0=.000461\big[J_0(X_1)^3+J_0(X_2)^3\big],
                                                                  \tag{6}
$$
since $2\tau^3/(27c_*^2\cdot.845)<.000461$.

## 3. The Fourier estimate

For a cyclic frequency $\theta$ put
$$
 y=2\pi\ell H_s\theta,\qquad z=|\sin(y/2)|,\qquad
 \Phi=\mathbb E_{s,G,\ell}(1-z^2)\mathbb E_r
                       \exp(\mathrm i(2r-i)y),\qquad
 D_\theta=2c_*\mathbb E_{s,G,\ell}z^2 .
$$
These correspond to the product of means in (4) and to the
variance subtraction, as in
[Fresh scans §5](paired-intact-fresh.md#5-the-two-stride-multipliers)
with $Q_G=1$. We claim
$$
                   |1-2\Phi|\le1+D_\theta+d+o(1).             \tag{7}
$$
Use the [general form of that estimate](paired-intact-fresh.md#other-endpoint-weights-and-variance-coefficients)
with $c_*=.834$. The lower-side gain $g$ in the nonzero
residue case can be $.834$ with fixed reference and $.5638$
with row choice for endpoint means, since
$.834-8/(3\pi^2)>.5638$. The identical gain calculation
works with full or interval means. It uses only the prime
equidistribution there on intervals of length at least
$M_-/\ln M_-$. With lower ranks and row choice the tangent
at $.2873$ to the concave cubic
$2[.637z(1-z^2)-.834z^2]$ is below $.199$ on $[0,1]$,
as required.

In detail, with $\beta=1-\alpha$ the three remaining
inequalities of Fresh scans (10) are
$$
 |1-2\alpha Z|\le1+d,\quad
 |1-2\beta Z|\le1+d+\alpha g,\quad
 |1-2\alpha-2\beta Z|\le1+d .                                  \tag{8}
$$
For $K(x)=\int_1^2 \exp(\mathrm i x v)\,dv$ the kernels $Z$
to test are
$$
 wK(x)+(1-w)K(2x),\qquad
 \int_1^2 K(xv)\,dv,\qquad K(x)
$$
for the endpoint, full mean and last cases respectively.
The last case permits convex combinations of $K(x)$, since
the intervals can vary with the gap. The endpoint widths
cost at most $.00006$ in $Z$ for $|x|\le4$.
For $|x|>4$ the endpoint modulus including this variation is
bounded by $.417$, and the other two moduli by $1/2$.

The verifier tests (8) on $[0,4]$ at spacing $1/12000$.
Use conjugation for negative arguments. All three kernels
have derivative bounded by 3. Write $z_j=(2^{j+1}-1)/(j+1)$.
The coefficients of $(\mathrm i x)^j/j!$ are respectively
$z_j(w+(1-w)2^j), z_j^2, z_j$. The error through degree 60
is at most $16^{61}/61!<10^{-9}$ by the integral remainder.
The checks include the nearest-mesh error, the endpoint
variation and the tails. This proves (7).

By Parseval as in Fresh scans (11), the average in (4)
including (6) is at most the mean of
$$
  \frac{(U+V)^2}4+\frac d4\left((U-S/2)^2+(V-S/2)^2\right)
                 +\mathcal E_0                                 \tag{9}
$$
up to $o(1)$. Indeed the coefficient $D_\theta/4$ on
$|\widehat U|^2+|\widehat V|^2$ is paid by (4), and at zero
frequency (7) holds with $d=0$.

## 4. A sharp bound on (9)

At one site let
$$
 \nu=4/11,\quad \gamma=\Re(A+C)-1,\quad
 D=1-(\Re A)^2-(\Re C)^2-\nu((\Im A)^2+(\Im C)^2).
$$
Bessel gives $|A|^2+|C|^2\le1$ by the Haar ratio. Thus
$0\le D\le1$. Also $|\gamma+1|\le4/\pi$ by integrating
$|1+e(x)|$, so $-2.274\le\gamma\le .274$.
The inequality proved in §5 is
$$
        \mathbb E_{0\le j<J}(\gamma+.044\gamma^2-.066D)
                                                \le O(1/J).   \tag{10}
$$

**Claim.** For $.32\le d\le.70$, averaging (9) over these
powers gives at most
$$
                         \frac{S^2}4+\frac{d s_0^2}8+O(1/J).   \tag{11}
$$
The constant is attained by $R=1$ and $R'$ Haar or the reverse.

Put
$$
 P_A=\Re A+\lambda((\Re A)^2+\nu(\Im A)^2)
$$
and similarly $P_C$. We have $U\le \rho+\tau P_A$ and
$V\le\rho+\tau P_C$. Indeed, in expanding the fourth power
the cubic and quartic terms after division by $\tau$ are
bounded above by $(r_1^2+r_1^3/4)|A|^2$. The real quadratic
coefficient after this bound is $\lambda$, and the imaginary
one is $r_1/2+r_1^2+r_1^3/4<\nu\lambda$.

Set
$$
 L=\tau/(2S),\qquad \kappa=Ld/2,\qquad
 \beta_0=1-2(1+\lambda)\kappa,\qquad q=\gamma-\lambda D .
$$
The sum of the first two terms of (9) increases in each of $U,V$
on the relevant range. Substitute the two upper bounds,
subtract the constant in (11) and divide by $\tau S/2$.
Since $P_A+P_C=1+\lambda+q$, the result is
$$
 q+(L+\kappa)q^2+\kappa[(P_A-P_C)^2-(1+\lambda)^2].
$$
Cauchy gives
$$
 (P_A-P_C)^2\le[2(1-D)-(1+\gamma)^2]
       \left([1+\lambda(1+\gamma)]^2+.00146D\right).           \tag{12}
$$
In fact the first factor is $(\Re A-\Re C)^2$ plus
$2\nu((\Im A)^2+(\Im C)^2)$. The square of the imaginary
correction $\lambda\nu((\Im A)^2-(\Im C)^2)$ divided by the
latter summand, taken as zero if it vanishes, is at most
$\lambda^2\nu D/(2(1-\nu))\le .00146D$ by Bessel.

Use the enclosures
$$
 .07132<\lambda<.07133,\quad .04196<L<.04197,\quad
 .0067<\kappa<.0147,\quad \tau S/2>.1413 .
$$
After (12) the terms containing $D$ are at most
$$
 D[-\lambda+(L+\kappa)(2\lambda\cdot2.274+\lambda^2)-1.64\kappa]
       \le -.066\beta_0 D,
$$
since $2(1-1.274\lambda)^2-.00292>1.64$. The terms left are
$$
 \begin{aligned}
 &\beta_0\gamma+[L+\kappa(1-f(\gamma))]\gamma^2,\\
 &f(y)=1+6\lambda+4\lambda^2+
                  (2\lambda+4\lambda^2)y+\lambda^2 y^2 .
 \end{aligned}
$$
The increasing polynomial $f$ exceeds $1.103$ throughout
$[-2.274,.274]$ and $1.259$ on $[-1.2,.274]$. Hence
$$
 \tfrac{\tau S}2[.044\beta_0-L-\kappa(1-f(\gamma))]>
 \begin{cases}
 .00044 & \gamma\ge-1.2,\\
 .00028 & \gamma<-1.2 .
 \end{cases}                                                  \tag{13}
$$

To absorb (6) note that $J_0(x)^3\le .821x^2$ on $[0,1]$
by monotonicity of $x(1-.064x)^3$. We always have
$X_1^2+X_2^2\le\gamma^2$, since $X_1+X_2\le|\gamma|$ as
soon as one is positive. We also have $X_1^2+X_2^2\le1$
by Bessel. Thus (13) times $\gamma^2$ covers (6) in both
ranges. This bounds (9) minus the constant in (11) by
$$
         \tfrac{\tau S}2\beta_0(\gamma+.044\gamma^2-.066D).
$$
Equation (10) proves the claim.

For the numerical comparisons the verifier uses
$.83498887288<\rho<.83498887289$ and
$.95591697108<u<.95591697110$, by the rational logarithm
and exponential series of
[Sharp grid §4](paired-grid-sharp.md#4-rational-certificate)
and fourth powers. All rows satisfy
$$
        S^2/4+d s_0^2/8+3\cdot10^{-7}< B .
$$
This contradicts the assumed failure of (2), once (10)
and the signed reduction are established.

## 5. The angular inequality

We give the changes to the potential argument of
[Sharp grid §§2–4](paired-grid-sharp.md#2-a-potential-on-laws)
needed for (10). At the current power write the two units
$R^{2^j},(R')^{2^j}$ as $R_1=e(x)$ and $R_2=e(x+z)$.
Lift $z$ to the circle of length 16 by adjoining four
independent uniform bits at the initial time. Let $T$ double
both coordinates and let $\Sigma(x,z)=(x+z,-z)$ interchange
the units. The marginal of $z$ remains uniform. With $B_0$
the potential below, put
$$
 \begin{aligned}
 G_0&=\Re(R_1+R_2-e(z))-1,\\
 D_0&=G_0+B_0-B_0\circ T,\qquad
 E_0=B_0\circ T-B_0\circ\Sigma\circ T .
 \end{aligned}
$$
At each time choose the orientation maximizing the expectation
of $B_0$. It suffices that some $v\in[0,1]$ satisfies
$$
             \mathbb E(D_0+vE_0)+.044\gamma^2-.066D\le0.       \tag{14}
$$
Indeed $\mathbb E G_0=\gamma$, the extra terms are symmetric,
and the terminal maximum dominates the convex combination
of the two terminal expectations. Telescoping proves (10)
since $|B_0|\le3$.

Use $M=64$, $N=2M$ locally. The potential is affine on
the triangles of mesh $1/M$ with diagonal of constant $x+z$.
The initial and terminal potentials are affine on the finer
triangles of mesh $1/N$. The verifier produces an integer
table and checks it independently of the construction.

### Near the equality line

Identify complex pairs with four real coordinates in order,
set $w=(A,C)$, $e_1=(1,0,0,0)$ and define
$$
 Q(a,b,c,d)=.066(a^2+c^2)+.024(b^2+d^2)+.044(a+c)^2.
$$
Then
$$
       .044\gamma^2-.066D
                 =-.066\mathbb E|R_1-1|^2+Q(w-e_1).
$$
Suppose $Q(w-e_1)\le .308(.063)^2$. Set
$Y=(R_1-1,R_2-e(z))$, $s=|R_1-1|$ and $q=w-e_1$.
Thus $\mathbb E Y=q$ and $Q(Y)\le .308s^2$. By Cauchy
for the bilinear form $L_Q$ of $Q$,
$$
 2L_Q(q,Y)-Q(q)\le .308(s^2-(s-.063)_+^2).
$$
This is the maximum of $2a\sqrt{.308}s-a^2$ for
$0\le a\le\sqrt{.308}\cdot .063$. Taking expectations,
we see that (14) with $v=0$ follows from the pointwise bound
$$
       D_0\le\psi(s)=.066s^2-.308(s^2-(s-.063)_+^2).
$$

At fine vertices $x=i/N$ with $i\ne0$ the verifier checks
this with a margin of $20.5/M^2$ for $i=1,N-1$ and
$4.1/M^2$ elsewhere. At $x=0$ both sides vanish.
For interpolation only an upper bound on the second
derivative of $\psi(s)$ is needed. With $y=2\pi x$ and
$s=2\sin(y/2)$ on $[0,2\pi]$, that derivative in $y$ is
$-.484\cos y\le0$ below $s=.063$ and
$.132\cos y+.308\cdot.063\sin(y/2)\le .152$ above.
The first derivative is continuous. Thus away from the
zero column the interpolation error is at most
$3.152\pi^2/(8M^2)$ using the three cosines of $G_0$.
On a triangle touching zero the extra function is concave,
so the zero-column estimate of
[Sharp grid §3](paired-grid-sharp.md#3-the-two-inequalities-for-the-table)
applies with its same margin.

### The remaining region

Round $Nx,N(x+z)$ on the fine grid by adding the same uniform
number from $[0,1)$ and taking floors $i,i+r$. As proved in
Sharp grid §3, this preserves the potential expectations,
makes the ratio row $r$ uniform modulo $16N$ and moves each
of $A,C$ by at most $\delta=\pi^2/(2N^2)<.000302$.
For the rounded pair $\widehat w$ we have
$\|\widehat w\|_2\le1$ by Bessel and
$$
    Q(\widehat w-e_1)\ge .308(.063-\delta)^2>.001209220
$$
by the triangle inequality for $\sqrt Q$. The rounding error
in (14) is less than
$$
        2\delta(1+.088\cdot.275)+4\delta\cdot.066<.000710.
$$
Here the derivative of $\gamma+.044\gamma^2$ has modulus at
most $1+.088\cdot.275$ on the enlarged range. The diagonal
quadratic has operator norm $.066$ on the unit ball.

For $\omega=(a,b,c,d)$ let $H(\omega,v)$ be the uniform
mean over fine rows of the maximum over fine columns of
$$
 D_0+vE_0+
 2(.066a\Re R_1+.024b\Im R_1+.066c\Re R_2+.024d\Im R_2)
       +.088(a+c-1)(\Re(R_1+R_2)-1).
$$
Write
$$
 K_0(\omega)=\min_{0\le v\le1}H(\omega,v)
       -.066(1+a^2+c^2)-.024(b^2+d^2)-.044(a+c-1)^2 .
$$
At $\omega=\widehat w$ this bounds the rounded left side
of (14) for a minimizing $v$, by evaluating each maximum
at the actual column. The verifier proves $K_0\le-.000710$
on the above region, so (14) follows.

To see the coverage, $K_0(\omega)+Q(\omega-e_1)$ is convex.
Indeed $H$ is jointly convex and minimizing it over an
interval preserves convexity in $\omega$. Test dyadic cubes
of side $h/64$ in the unit ball's bounding box, using $b\ge0$
by simultaneous complex conjugation, using the checked
central symmetry of the potential. We omit cubes certified
outside the ball or within the excluded ellipsoid. For the
latter, convexity of $Q$ permits checking just the corners.
Independent rounding of each coordinate to the two endpoints
gives a cost at most $.088(h/64)^2$ in interpolating $K_0$,
since one fourth of the trace of $Q$ is $.067$.
Alternatively we test the convex sum directly at the corners
against $.001209-.000710$ and use the lower bound on $Q$
only at the point of interest. The computation accepts
7968 cubes and uses 14812 distinct corners.

### Integer errors

The unit for the angular tables is $10^{-6}$. The functions
for the basic grid, the cosine and the upper bound on $D_0$
are those of [Sharp grid](experiments/paired_grid_sharp.py).
For $\psi$ the code uses an integer square root and the
approximate cosine. The error in $s^2$ is below 12 units,
and the slopes of $\psi$ as a function of $s^2$ have modulus
below $.25$. The extra 20 units in the check suffice even
though $\psi$ need not be monotone.

At each far corner any tested $v$ gives an upper bound on
the minimum. These are multiples of $1/128$ and their terms
are rounded up. The ten units added there cover three floors
and cosine errors below two units each in the linear terms,
since the four coordinates have modulus at most one and
$|a+c-1|\le3$. The bound on $D_0$ has already been rounded
up. Its magnitude is at most 11, and that of $E_0$ at most 6.
All the scaled values of $128E_0$ and the entries before row
summation fit signed 32 bits. The sums and coefficient products
use signed 64 bits. Only the checked table enters the proof.

## 6. Paying for the signed cost

In the notation of
[Fresh scans §4](paired-intact-fresh.md#4-the-atom-and-the-remaining-fields),
$Z$ is the product of the eight atom draws with the trial
conjugations. The projected product for the observed phase is
$Z^{2^j}P_j$, where $P_j$ is a product of eight factors in
the closed disk of center $u$ and radius $1-u$. Its modulus
is (3). For any such factors, even chosen anew at each power,
we prove
$$
 \mathbb E_{0\le j<J}\big[|P_j|-\Re(Z^{2^j}P_j)\big]
    \ge .413699\,\mathbb E_{0\le j<J}(1-\Re Z^{2^j})-O(1/J).
                                                                  \tag{15}
$$

Use radians. Put $r_0=1-u$, $D_*=8\arcsin(r_0/u)<.37$ and
$$
 R_0(y)=u\cos y-\sqrt{r_0^2-u^2\sin^2 y},\qquad
 m(d)=R_0(d/8)^8,\quad 0\le d\le D_* .
$$
The smallest radius in the disk at angle $y$ is $R_0(y)$.
Its logarithm is convex on the allowed interval, since the
derivative $u\sin y/\sqrt{r_0^2-u^2\sin^2 y}$ is increasing.
Jensen therefore gives $|P_j|\ge m(d)$ for $d=|\arg P_j|$.
For $x=|\arg Z^{2^j}|$ the loss on the left of (15) is at least
$$
            f(x)=\min_{0\le d\le D_*}m(d)(1-\cos(x-d)).
$$
This follows from $\sin x\sin d\ge0$. The next absolute
angle is $T_*(x)=2\min(x,\pi-x)$.

Take $N=4096$ locally. The verifier supplies a bounded
piecewise linear function $B_*$ with mesh $\pi/N$ on $[0,\pi]$
such that at all nodes of the fine mesh $\pi/(2N)$,
$$
       f(x)-.4137(1-\cos x)+B_*(x)-B_*(T_*(x))\ge0 .
$$
Each fixed-$d$ expression inside this minimum has second
derivative at most $1.414$ between fine nodes, where both
potential terms are affine. The minimum therefore satisfies
the same lower chord bound, with error at most
$1.414(\pi/(2N))^2/8<2.61\cdot10^{-8}$.
For $x\ge .3$ this is covered by decreasing $.4137$ by
$10^{-6}$. For $x<.3$ the whole fine interval lies in
$[0,D_*]$, where $f=0$ and the remaining expression is
concave. Telescoping proves (15).

Here the unit is $10^{-8}$. For each fine grid node $x$ and
each candidate cell of $d$ with left endpoint $d_j=j\pi/(2N)$,
use the lower bound on $m(d_j)$ and replace $x-d$ by
$(x-d_{j+1})_+$ in the cosine cost. Both are lower bounds
by monotonicity, and $0\le j<970$ covers the range. The
degree-28 cosine series and the bracket for $\pi$ give error
below two units, including integer conversion. The lower
sine uses $y-y^3/6$ at a lower bound for $y$. The lower
bound for $u$ and upper bound for $1-u$ give an upper
radicand, and the square root rounds up. A negative upper
radicand rules out that cell. The potential is verified
at every fine node, with value zero at zero and minimum
$-13556214$ in integer units. The array products are bounded
by $3\cdot10^{16}$ in magnitude.

Finally the all-atom event has mass $\rho^2$, on which
the projected complete product is $Z^{2^j}$. By (15) the
normalized cost in (1) on this event is paid before any
averaging over trials. The additional mass from the eight
actual cutoffs costs at most
$$
 2\cdot.413699\,\rho^{-2}
        \big[(u+2\cdot10^{-7}(1-u))^8-\rho^2\big]<7\cdot10^{-8}.
$$
The score in (1) has magnitude at most $2.2$. The relative
symmetric differences in Fresh scans §2, at most $67\xi+o(1)$
for the scan and $4\xi+o(1)$ for the rows, therefore cost
less than $4\cdot10^{-8}+o(1)$ together. This is within
the allowance of §4 and completes the proof.
