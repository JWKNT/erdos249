# Directed shifts and the atom in the original row averages

For every legal step and gap the signed mean of reference zero is
**below $.8476574$** for sufficiently large scales. A nonnegative
quantity computed from the finite divisor sums lowers this bound
further. On the rows where both short and long sums nearly agree
at each end, this quantity measures the disagreement of the two ends.

The argument keeps the [original disjoint trial](paired-disjoint.md#1-the-statistic)
at frequency one. It strengthens the [directed estimate](paired-intact-radial.md)
by rotating the two coordinates of a local law separately and by
including a mixed term in a sharp inequality for simultaneous
doubling. The bound still exceeds the omitted mean
$p=\exp(-1/(8\ln 2))=.83498887288\ldots$.

## 1. Statement

Use $m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$, $\Pi=\prod_{\ell\le m/10}\ell$
over primes, $h=2p_*\Pi$ for the legal step prime $p_*$, and the
original gap $G$. Set
$$
 N=\lfloor X^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
$$
For $\Delta_a F(s)=F(s+a)-F(s)$ put
$$
 V(s)=\sum_{\substack{1<d<s,\ d\mid s\\(s/d,\Pi)=1}}\varphi(d),
 \qquad D_k(s)=\Delta_h\Delta_G\sum_{j=1}^k2^{-j}V(s+j),
 \qquad f=D_\infty .
$$
Let $t$ be uniform on an interval $I$ of consecutive physical starts
$3n-3+j_0$ in the scan, where $4\mid n$, $.852X\le n\le .878X$
and $0\le j_0\le11$. Assume $Nh=o(|I|)$. Independently take $r$
uniform on the integers in $[N,2N)$. Use $e(x)=\exp(2\pi\mathrm i x)$,
$s=t+ih$, $s'=t+2rh$ and
$$
 C_i(t)=\Re\mathbb E_r e(D_L(s')-D_m(s)),\qquad i=0,1 .
$$

Write $q=1-p$, $J=(1+p^2)/2$. For a finite measure of the loss
on the atom use the distance $\|\cdot\|$ to an integer and define
$$
 b_*(s)=\mathbf 1_{\{\|D_m(s)-D_L(s)\|\le B^{-1/2}\}},\qquad
 H_i=p^{-2}\mathbb E_{t,r}\, b_*(s)b_*(s')
             [1-\Re e(D_m(s')-D_m(s))].
$$
This auxiliary quantity evaluates both lengths at both ends.
The original $C_i$ still uses exactly its prescribed two lengths.

**Theorem.** Uniformly along all sequences of legal choices as above,
for all sufficiently large scales,
$$
             \boxed{\mathbb E_t C_0(t)+.63428 H_0<.8476574.}      \tag{1}
$$
For $0\le\xi\le1$ write
$\mathcal C=\mathbb E_t[(1-\xi)C_0(t)+\xi C_1(t)]$,
$H=(1-\xi)H_0+\xi H_1$ and
$$
 c_* = .1389345,\qquad \xi_*=1-c_*/2=.93053275,\qquad
 c=\min(c_*,2(1-\xi)).
$$
Then
$$
 \boxed{\displaystyle
 \mathcal C\le J-\frac{q^2 c}4-
 \begin{cases}
  .63428 H,&0\le\xi\le\xi_*,\\
  .62872 H,&\xi_*<\xi\le1
 \end{cases}
 +o(1).}                                                        \tag{2}
$$
In particular $\mathcal C<.847657459$ eventually through $\xi_*$.
The term $J-q^2c/4$ is attained for $\xi\ge\xi_*$ in the model
with one free complete scalar at the given step and gap (§6).

The true omitted mean is $p+o(1)$ by the
[Poisson estimate](paired-poisson.md#1-statements) and the
[reference tail bound](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Thus $H_0\ge .01998$ would place the original reference-zero
mean strictly below the omitted mean. The proof gives no such
lower bound for $H_0$.
All comparisons here concern signed means over starts.

## 2. The atom and its two neighbors

For each $s$ form the empirical law $\mu_s$ of the pair
$$
           (X_1,X_2)=(e(D_L(s+2kh)),e(f(s+2kh))),
       \qquad 0\le k<\lfloor\sqrt N\rfloor
$$
with uniform integer $k$. Use a random $i$ with $\Pr(i=1)=\xi$,
independent of $t,r$, and put $\ell=(2r-i)h$. A subscript $+$ or
$-$ denotes translation by $\ell$ or $-\ell$ from the common base
$s$. After averaging over $t$ we may use $s$ uniform on $I$,
periodizing all these translates at cost $O(Nh/|I|)$. If the two
empirical means are $\alpha,\beta$, then
$$
                \mathcal C=\Re\mathbb E\alpha_+\bar\beta+o(1).
$$
In fact $D_m-f=O(1/B)$ on these inputs. Inserting independent
smoothing shifts $k,k'$ at the two ends shifts $t$ by $2k'h$ and
$r$ by $k-k'$, costing $O(\sqrt N h/|I|+1/\sqrt N)$. The same
smoothing applies to any bounded product of functions at the two
ends, including the terms defining $H$.

Pass to any subsequential weak limit of the three random laws
$(\mu_-,\mu_s,\mu_+)$. We may also take $\xi$ convergent.
Each marginal law has, almost surely, ratio distribution
$$
                   X_2/X_1\ \sim\ p\delta_1+q\,d\theta ,
$$
where $d\theta$ is Haar probability. Indeed the short progression
can be rebased at $s-2Nh$ and rows starting at $N$, away from a
boundary of relative size $O(Nh/|I|)$. The Poisson estimate then
gives every fixed nonzero Fourier coefficient. The three laws
have the same marginal distribution by translation. Their joint
distribution is invariant under pushing all three forward by
$(x,y)\mapsto(x^2,y^2)$. To see this, translate $s$ by one.
The second coordinate squares exactly by integrality. The first
has the additional turn $2^{-L}\Delta_h\Delta_G V(s+2kh+L+1)$,
of mean chord $o(1)$ by the
[entering-slot estimate](paired-poisson.md#5-offsets-and-the-comparison-with-the-observed-lists).
The cyclic boundaries cost $o(1)$.

The finite indicator $b_*$ selects exactly the atom in this limit.
Here is a check for its shrinking width. With $R=\lceil B\rceil$
the kernel
$$
             R^{-2}\left|\sum_{j=0}^{R-1}e(jx)\right|^2
$$
has mean $p+o(1)$ for $x=f-D_L$ on the short progression, by the
uniform Fourier estimate up to $R$. It is at most one everywhere
and $O(1/B)$ when $b_*=0$, since then $\|x\|\ge B^{-1/2}/2$
eventually. Thus the selected mass is at least $p-o(1)$.
Any weak limit of the selected submeasure is supported on $X_1=X_2$
and dominated by the limiting law, so it equals the entire mass
there. This argument applies jointly at the three sites by compactness.
In particular products of the smoothed selected means also pass to
the limit.

At a site let $m_0$ be the conditional mean of the common unit on
the atom. Let $a,b$ be the conditional means of $X_1,X_2$ off the
atom, where their ratio is Haar. For readability, in formulas below
all expectations and means refer to a fixed subsequential limit.
Then $H=1-\Re\mathbb E m_{0,+}\overline{m_0}$. Draw $u_-,u,u_+$
independently conditional on the three laws, from their respective
atoms. Put
$$
 \begin{aligned}
 D&=1-\mathbb E(|a|^2+|b|^2),&
 W&=1-\mathbb E|m_0|^2,\\
 g&=\Re\mathbb E[(a+b)\bar u]-1,&
 R_0&=\Re\mathbb E a\bar b,\\
 g'&=\Re\mathbb E[a\bar u_-+b\bar u_+]-1,&
 R'&=\Re\mathbb E[a\bar b\,\bar u_-u_+].
 \end{aligned}
$$
The atom and its complement push forward separately under squaring,
since ratio $-1$ has zero mass. In particular $u_+\bar u$ has a
squaring-invariant law. Expanding the two empirical means and
translating one mixed term gives the exact limiting identity
$$
 \mathcal C=p^2(1-H)+pq(1+g')+q^2\Re\mathbb E a_+\bar b.          \tag{3}
$$

## 3. Two consequences of squaring

**A local inequality.** Let $\nu$ be a random probability law of
units $U,V$ whose ratio is Haar within almost every law. Suppose the
distribution of $\nu$ is invariant under simultaneous squaring
pushforward. Write $A=\mathbb E_\nu U$, $C=\mathbb E_\nu V$,
$d=1-|A|^2-|C|^2$, $\gamma=\Re(A+C)-1$, $R_0'=\Re A\bar C$.
Then
$$
            \boxed{\mathbb E(\gamma-.102d+.032 R_0')\le0.}      \tag{4}
$$
Equality holds at either $(A,C)=(1,0)$ or $(0,1)$. Sections 8–9
prove (4) by a bounded potential and an integer certificate.
For $Z=V/U$, orthogonality of $1,\bar Z$ gives
$d=\mathbb E_\nu |U-A-C\bar Z|^2\ge0$. Also
$R_0'-\gamma=(d+|A+C-1|^2)/2$.

Apply (4) to the central law off its atom, rotating the first
coordinate by $\bar u_-$ and the second by $\bar u_+$. Freeze
these draws before taking either mean. This preserves the Haar
ratio and the squared norms. The resulting random law has the
required invariance by §2. Thus
$$
    D\ge0,\qquad g'\le .102D-.032 R',\qquad g'\le D/12 .        \tag{5}
$$

**A chord bound.** For any unit $Z$ with squaring-invariant law,
$$
                 \mathbb E|Z-1|\le1.54\mathbb E(1-\Re Z).        \tag{6}
$$
On $[0,1]$ set $f_0(x)=2\sin(\pi x)-1.54(1-\cos(2\pi x))$ and
$F(y)=\sum_{j\ge1}f_0(y/2^j)$. This converges uniformly. For
$0\le x\le1/2$, $f_0(x)=F(2x)-F(x)$. For $1/2\le y\le1$ put
$v=2y-1$, $\alpha_j=\pi/2^{j+1}$. Then
$$
 \begin{aligned}
 F(y)-F(1-y)
 &=\sum_{j\ge1}
   [4\cos(\alpha_j)\sin(v\alpha_j)
    -3.08\sin(2\alpha_j)\sin(2v\alpha_j)]\\
 &\le (5.22622-1.54\cdot3.39454)v\le0 .
 \end{aligned}
$$
Use $\sin(vt)\le vt$ in the positive terms and concavity
$\sin(vt)\ge v\sin t$ in the negative ones. The two constants
bound $\sum 4\alpha_j\cos(\alpha_j)$ from above and
$\sum(1-\cos(4\alpha_j))$ from below. The first eight terms
suffice with tails bounded above by $\pi/128$ and below by zero,
respectively. Thus $f_0(x)\le F(\|2x\|)-F(x)$ on $[0,1/2]$.
Taking $x$ to be the distance of the argument of $Z$ in turns
from an integer proves (6).

Both $\mathbb E|u_+-u|$ and $\mathbb E|u_--u|$ are at most
$1.54H$. Hence
$$
           |g-g'|\le 3.08H,\qquad |R'-R_0|\le1.54H.             \tag{7}
$$
The latter follows by inserting the central unit between the two
rotations and using $|a\bar b|\le1/2$ by Bessel.

## 4. The directed operator

On the cyclic interval $I$ let $\mathcal U$ average the translates by
$\ell$. Suppose $0<z<1$, $K\ge1-z$ and
$\|\mathcal U-z\,\mathrm{Id}\|_{2\to2}\le K+o(1)$. Apply this to
$$
       x=a-m_0/2,\qquad y=b-m_0/2,\qquad
       M_0=|\mathbb E x|^2+|\mathbb E y|^2.
$$
These fields can be used first on the finite cycle. Use the selected
empirical first moment divided by $p$ for $m_0$, and the two
complementary moments divided by $q$ for $a,b$. By §2 the fields
are bounded and all products here have the asserted limits.
The constant frequency has multiplier $1-z$, so Cauchy and
the arithmetic-geometric mean inequality give
$$
 \Re\mathbb E x_+\bar y\le
  K\frac{\mathbb E(|x|^2+|y|^2)}2+z\Re\mathbb E x\bar y
                       -\frac{K-1+z}{2}M_0 .
$$
The half sum of squared norms equals $1/4-D/2-g/2-W/4$ and
the diagonal real inner product equals $R_0-1/4-g/2-W/4$.
Restoring $a,b$ adds $(1+g')/2-(1-H)/4$ to the left side.
Put
$$
      c=1+z-K,\qquad P_0=p/q+(1-z-K)/2,\qquad
      T_0=p^2-q^2[1/4+1.54(K+2z)].
$$
Substitution in (3) gives
$$
 \begin{aligned}
 \frac{J-\mathcal C}{q^2}
 &\ge (p^2/q^2-1/4)H+c/4+KD/2-P_0g'-zR'\\
 &\quad+\frac{K+z}{2}(g-g')+z(R'-R_0)
             +\frac{K+z}4 W+\frac{K-1+z}2 M_0 .
 \end{aligned}
$$
By (7),
$$
 J-\mathcal C\ge T_0 H+q^2
  \left[\frac c4+\frac K2D-P_0g'-zR'
              +\frac{K+z}4 W+\frac{K-1+z}2M_0\right].           \tag{8}
$$

### The uniform rows

Use the $c$ of (2), taking a limit of the weights if necessary.
Choose
$$
         P_0=(p/q+c/2)/1.032,\qquad z=.032P_0,\qquad K=1+z-c .
$$
These satisfy the preceding definitions. At a Fourier frequency
with angle $\theta$ per shift by $h$ the multiplier of $\mathcal U$
is $\mathbb E_{r,i}\exp(\mathrm i(2r-i)\theta)$. By geometric
summation its only possible nonzero limits are
$$
 \lambda\Phi(s),\qquad \Phi(s)=\int_1^2\exp(\mathrm i s u)\,du,
                  \qquad \lambda=1,\ 1-2\xi ,
$$
from $\theta=j\pi+s/(2N)+o(1/N)$ modulo $2\pi$ for $j=0,1$.
For negative $\lambda$ we have $|\lambda|+z\le1-c+z=K$.
For nonnegative $\lambda$ convexity reduces the claim to
$|\Phi(s)-z|\le K$.

We have $0<z<z_*=.15905937$ and $K>K_*=1.02012485$ on the
entire range. By convexity it suffices to use $z=z_*$, $K=K_*$,
since $|\Phi|\le1$. For $s^2>6$ use $2/|s|+z_*<K_*$. For
$0\le v=s^2\le6$ a lower bound for $K_*^2-|\Phi(s)-z_*|^2$ is
$$
 K_*^2-z_*^2-\sum_{j=0}^8\frac{2(-v)^j}{(2j+2)!}
       +2z_*\sum_{j=0}^7\frac{(2^{2j+1}-1)(-v)^j}{(2j+1)!}.
$$
Use the cosine Taylor bounds in the integrals for $\Re\Phi$ and
$|\Phi|^2=2\int_0^1(1-u)\cos(su)\,du$. On each of the 384
intervals $v=(i+w)/64$, $0\le w\le1$, the checker verifies that
every degree-eight Bernstein coefficient exceeds $.0000006$.
In this basis $w^j$ has coefficients $\binom{k}{j}/\binom8j$,
$0\le k\le8$. Positivity follows since the basis functions are
nonnegative and sum to one. This proves the operator bound by
Parseval.

Combining (8) with (5) now yields
$$
  J-\mathcal C\ge q^2c/4+T_0H+
             .00008333D+.00802W+.00243M_0 .                   \tag{9}
$$
Indeed $q^2(K/2-.102P_0)>.00008333$ and the three coefficients
of $D,W,M_0$ are smallest at $c=c_*$. We have $T_0>.63428$
there and $T_0>.62872$ throughout. This proves (2).
At $\xi=\xi_*$ approached from either side the limiting coefficient
is still at least $.63428$, so the subsequence argument is uniform
also at this endpoint.

## 5. A further saving for reference zero

Here $\xi=0$. Since $J-q^2c_*/4<.847657459$, (9) gives (1)
whenever $D\ge .00072$. To handle smaller $D$ use an odd cycle
on the short laws. Color a site by $X_0=\mathbf1_{\{|a|\ge|b|\}}$,
and put $w=\min(|a|,|b|)$. Pointwise,
$$
 |a_+||b|\le X_{0,+}(1-X_0)+(1-X_{0,+})w_++X_0w .
$$
The last two terms have total expectation $\mathbb E w$.

For any binary coloring of the finite cycle, the probability of
equal colors at displacement $2rh$ is at least $2/13-o(1)$.
Put $k=\lceil N/13\rceil$. Couple three uniform integers from
$[13k,19k]$ to sum to $48k$. Indeed for $j=3k$ take $u$ uniform
on $[0,2j]$, $v=(u+j)\bmod(2j+1)$, $w'=3j-u-v$ and add
$13k$ to each. The third integer before addition visits first
the even then the odd values of $[0,2j]$. Couple two uniform
integers from $[22k,26k]$ to the same sum by reflection. Take
the first three steps positively and the last two negatively,
multiplying each by $2h$. This closes a five-edge walk, with
at least one equal-color edge. After averaging the initial site,
each row is used with total weight at most
$\max(3/(6k+1),2/(4k+1))\le13/(2N)$. The $O(1)$ rows beyond
the actual interval cost $o(1)$. This proves the probability
claim. Equal marginals then give
$\mathbb E X_{0,+}(1-X_0)\le1/2-1/13$ in the limit.
For the passage to the limit apply the finite bound first with
threshold $|a|-|b|\ge-\delta$ at continuity points of the limiting
difference, then let $\delta\downarrow0$. This includes ties.

For the minor coordinate we use the Haar support inequality
$$
                    (1+|a|^2)(1+|b|^2)\le2 .
$$
Here are details. For $0\le t\le1$, after separate constant
rotations of the coordinates the triangle inequality gives
$$
 |a|+t|b|\le\int |1+t e(\theta)|\,d\theta
   =\sum_{j\ge0}\binom{1/2}j^2t^{2j}\le1+t^2/4+.024t^4 .
$$
Expand for $t<1$ and pass to $1$, where the integral is
$4/\pi<1.274$. The proposed region in the nonnegative quadrant
is convex, since $\sqrt{(1-x^2)/(1+x^2)}$ is concave on $[0,1]$
by differentiation. Its boundary at $x=1-t^2/4$ has height at
least $t(1/2+.024t^2)$, as follows by squaring. Thus its support
in direction $(1,t)$ dominates the last bound. Symmetry and
downward closure give the claim in all directions.

Consequently $w^2\le\sqrt2-1$ and
$1-|a|^2-|b|^2\ge w^2(1-w^2)/(1+w^2)\ge(\sqrt2-1)w^2$.
Using (3) and $g'\le D/12$ gives
$$
 J-\mathcal C\ge p^2H_0+q^2
       [1/13-\sqrt{1+\sqrt2}\sqrt D-pD/(12q)] .
$$
For $D\le .00072$ the bracket exceeds $.03487$, proving (1)
with strict slack. All arguments apply along arbitrary subsequences.

## 6. Attainment in the model with a free scalar

Fix the scale, step and gap. By the
[complete identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
the difference $f(s')-f(s)$ modulo one is
$(2^{s'}-2^s)\alpha$ for $\alpha=-(2^G-1)(2^h-1)\sum_{n\ge1}2^{-n}\varphi(n)$.
The common periodic term cancels because $s'-s$ is a multiple
of $h$. In the model let $\alpha$ be freely chosen and keep every
true omission $w_k(s)=D_k(s)-f(s)$. Thus for the comparisons we
can use the complete unit $e(2^s\alpha)$ and the cutoff unit
$e(2^s\alpha+w_k(s))$. The scalar can vary with the scale.

On even blocks of length $h$ prescribe a complete unit $B_s=1$,
and on odd blocks prescribe $B_s=e(-w_L(s))$. Smoothing by
$2kh$ preserves the block parity. Thus the local means of the
remote and complete units are $(p,1)$ and $(1,p)$ respectively,
up to mean $o(1)$ by the Poisson estimate. Translation by $2rh$
preserves parity, and translation by $(2r-1)h$ reverses it.
The two limiting averages are $p,J$, since the block parities
have equal limiting proportions.

These prescriptions can be realized up to mean $o(1)$ by a
single doubling orbit on the interval. Indeed the mean circular
distance of $B_{s+1}$ from $B_s^2$ is $o(1)$ by the entering-slot
bound of §2 and the $O(1/h)$ proportion of block boundaries.
For the ordinary mean in $s$ one may first insert the short
smoothing shifts, costing $O(\sqrt N h/|I|)$ at the boundary.
Extend $I$ by $O(Nh)$ to include all inputs, fix the final unit
and recur backwards by choosing the square root of the next
unit nearest to the prescription. Each error in turns is at most
half the sum of the next error and the one-step discrepancy.
Summing gives mean error $o(1)$, which also suffices in the original
averages since $Nh=o(|I|)$. The first unit determines a choice of
$\alpha$. The resulting mixture tends to
$J-q^2(1-\xi)/2$, attaining the leading term in (2) for
$\xi\ge\xi_*$. This makes no claim that the totient series
realizes these phases.

## 7. A variant with unequal row weights

Keep reference zero. Let $a_N=\lceil N e^{-10000}/4\rceil$,
$b_N=\lfloor N/4\rfloor$. Choose an integer $d$ from
$[a_N,b_N]$ with probability proportional to $1/d$. Take $r=N+d$
with probability $2/3$ and $r=2N-d$ with probability $1/3$.
With probability $.00001$ replace this entire choice by a uniform
row. All weights are between two positive constant multiples of
$1/N$ for sufficiently large $N$. With these weights in both the
mean and the definition of $H_0$, we have
$$
             \mathbb E_t C_0^{\rm wt}(t)+.64235 H_0^{\rm wt}
                                      <.846902 .                \tag{10}
$$
The omitted mean remains $p+o(1)$ by approximation of the fixed
rescaled density in $L^1$ by interval step functions. This variant
changes the original row average.

The total variation cost of translating the row index by
$O(\sqrt N)$ is $o(1)$, by monotonicity of $1/d$ and $a_N\gg N$.
Hence (8) applies. For the multiplier take $\theta\in[-\pi,\pi]$
per shift by $2h$ and $w=e^{\mathrm i N\theta}$. The multiplier
is within $.00044+o(1)$ of some $s(2w+w^2)/3$, $0\le s\le1$.
Indeed in the sum for $\mathbb E\exp(\mathrm i d\theta)$ keep
only $d\le1/|\theta|$ and replace those exponentials by $1$,
giving $s$. The unnormalized error on this portion is at most
$1$. On the remainder geometric summation and partial summation
bound the sum by $\pi$. The normalizing sum tends to $10000$.
The conjugate sum has the same $s$, the zero frequency uses
$s=1$, and the final uniform component adds at most $.00002$.

Take $z=.1368$, $K=.8721$. By convexity in $s$ and completing
the square in $\Re w$,
$$
 \max_{|w|=1}|(2w+w^2)/3-z|^2
 \le (1/3+z)^2+4/9+\frac{(4(1/3-z)/3)^2}{16z/3}
 <(K-.00044)^2 .
$$
Use also the [two-angle inequality (14)](paired-intact-step-average.md#6-simultaneous-doubling-and-the-final-bounds).
For any two units of Haar ratio, with
$\gamma_j=\Re\mathbb E(U^{2^j}+V^{2^j})-1$, it bounds the mean
of $\gamma_j+.18\gamma_j^2$ over $0\le j<n$ by
$.00470+O(1/n)$. Apply it to the separately rotated laws in §3,
average over the laws and let $n\to\infty$. Invariance gives
$g'\le .00470$. With $A_0=z/.032$ we have $P_0>A_0$ and
$K/2=.102 A_0$. Using (5) in (8) now gives the upper bound
$$
 J-q^2[(1+z-K)/4-(P_0-A_0)\cdot.00470]-T_0 H_0^{\rm wt}
$$
in the limit. The constant is below $.846902$ and
$T_0>.64235$, proving (10).

## 8. A potential proving the local inequality

We give the details of (4). For a single law write $U=e(u)$,
$V=e(u+v)$ and lift $v$ to $\mathbb R/16\mathbb Z$ by adjoining
an independent uniform integer part in $\{0,\ldots,15\}$.
Let $T(u,v)=(2u,2v)$ and $S(u,v)=(u+v,-v)$, so both preserve
the uniform second marginal and commute. For the bounded function
$B_0$ constructed in §9, set
$$
 \mathcal B(\nu)=\max\{\mathbb E_\nu B_0,\mathbb E_\nu B_0\circ S\},
 \qquad
 \mathcal W=\frac{\gamma-.102d+.032R_0'}{1.032}.
$$
The desired pointwise inequality for a lifted law with uniform
second marginal is
$$
          \mathcal W+\mathcal B(\nu)\le\mathcal B(T_*\nu).       \tag{11}
$$
Iterate without resampling the extra bits. At each time the
projected laws still have the original stationary distribution.
Averaging and telescoping (11) proves (4) since $|\mathcal B|\le3$.

Orient the law by $S$ if needed to attain the initial maximum
in the first coordinate. This preserves $\mathcal W$. Write
$\mathfrak c(u)=\Re e(u)$ and
$$
 \begin{aligned}
 G_0&=\mathfrak c(u)+\mathfrak c(u+v)-1-\mathfrak c(v),\\
 D_0&=G_0+B_0-B_0\circ T,\qquad
 E_0=B_0\circ T-B_0\circ S\circ T .
 \end{aligned}
$$
It suffices to find $\tau\in[0,1]$ with
$$
 \mathbb E_\nu(D_0+\tau E_0)
       +\frac{.032(R_0'-\gamma)-.102d}{1.032}\le0.              \tag{12}
$$
Indeed $\mathbb E_\nu G_0=\gamma$ and the terminal maximum
dominates the convex combination with weights $1-\tau,\tau$.

Use a coarse mesh of spacing $1/M$, $M=64$, with $M$ columns
and $16M$ rows, interpolated on triangles with diagonals of
constant $u+v$. Let $n=2M$. On each triangle of spacing $1/n$
all three potential terms are affine, since doubling maps it to
a coarse triangle and $S$ permutes the three families of grid
lines. The fine vertices are $(u,v)=(i/n,r/n)$, $0\le i<n$,
$0\le r<16n$.

### Near a constant coordinate

Suppose $|A-1|+|C|\le.21$ and put $m_1=|U-1|$. By orthogonal
projection and the identity following (4),
$$
 \begin{aligned}
 d&\ge\mathbb E_\nu(m_1-.21)_+^2,\\
 R_0'-\gamma&\le \mathbb E_\nu m_1^2-d/2 .
 \end{aligned}
$$
Indeed $|U-A-C\bar Z|\ge(m_1-.21)_+$ and
$\mathbb E_\nu m_1^2=d+|A-1|^2+|C|^2$. Thus $\tau=0$ suffices
if everywhere
$$
 D_0\le\psi(u)=
       \frac{.118(|e(u)-1|-.21)_+^2-.032|e(u)-1|^2}{1.032}.
$$
At $u=0$ both sides vanish. At other fine vertices the verifier
requires $D_0\le\psi(u)-m_i/M^2$, with $m_i=20.5$ for
$i=1,n-1$ and $4.1$ otherwise.

To interpolate, take a random vertex $(u',v')$ of a fine triangle
with its barycentric probabilities in a local lift. Each of
$u',v',u'+v'$ has variance at most $1/(4n^2)$. The derivative of
$\psi$ is Lipschitz with constant at most
$(.236+.064)4\pi^2/1.032$. Indeed on $[0,1]$ use
$|e(u)-1|=2\sin(\pi u)$ and differentiate on each side of the
cutoff, where the first derivatives match. Thus away from triangles
touching $u=0$ the interpolation error in $G_0-\psi$ is at most
$(3+.3/1.032)\pi^2/(8M^2)<4.1/M^2$.

On a triangle touching zero, the positive part vanishes throughout
and the coefficient of $\mathfrak c(u)$ in $G_0-\psi$ is
$1-.064/1.032$. Write $\eta=\Pr(u'\ne0)$. In the difference
$\mathfrak c(u'+v')-\mathfrak c(v')$, replacing $v'$ by $v$ costs
at most $4\pi^2\eta/n^2$ in expectation by the mixed derivative.
Interpolating the two remaining cosines in $u'$ costs at most
another $4\pi^2\eta/n^2$, since the variance is at most $\eta/n^2$.
The total is at most $20\eta/M^2$, covered by the vertex margins.

### The remaining laws

Suppose $|A-1|+|C|>.21$. Round $nu,n(u+v)$ by adding the same
independent uniform number in $[0,1)$ and taking floors $i,i+r$.
Reduce the indices cyclically. Each of $nu,nv,n(u+v)$ rounds
without bias to adjacent integers, so these are precisely the
barycentric probabilities on the fine triangle. The conditional
distribution of $r$ depends only on $v$, making $r$ uniform
modulo $16n$. All potential expectations are preserved.
Taylor's inequality gives an error at most $\pi^2/(2n^2)$ in
each of the means $A,C$. The rounded ratio has mean zero, so
the pair $w=(a_1,b_1)$ of rounded means lies in the unit ball
and $\|w-(1,0)\|_2\ge(.21-\pi^2/n^2)/\sqrt2>.147$.

Put
$$
 \begin{aligned}
 F(w)&=.102(|a_1|^2+|b_1|^2)+.032\Re(a_1\overline{b_1}),\\
 L_w&=\frac1{1.032}\Re\big[
 (.204\overline{a_1}+.032\overline{b_1}-.032)e(u)
 +(.204\overline{b_1}+.032\overline{a_1}-.032)e(u+v)\big].
 \end{aligned}
$$
The second finite check proves, throughout the indicated part of
the ball,
$$
 \min_{0\le\tau\le1}\frac1{16n}\sum_{r=0}^{16n-1}
 \max_{0\le i<n}(D_0+\tau E_0+L_w)(i/n,r/n)
               -\frac{.070+F(w)}{1.032}\le-.000733 .            \tag{13}
$$
At the rounded means the expectation of $L_w$ minus the subtracted
term is exactly the correction in (12) with rounded moments.
Thus (13) implies (12) for those moments with margin $.000733$.
Each complex component of the gradient of $F$ has modulus at most
$.236$ on the ball. The change in $\mathcal W$ costs at most
$(1+.236)\pi^2/(1.032n^2)<.000722$, proving (12) in this case
as well.

## 9. Reproducing the certificate

From the repository root run
`python3 -B experiments/paired_intact_sharp_shifts.py`
with NumPy installed. The [checker](experiments/paired_intact_sharp_shifts.py)
imports the [shared grid functions](experiments/paired_grid_sharp.py).
It checks the multiplier, chord sums and constants with rational
arithmetic, then constructs a candidate table and verifies it
independently. The run passes the near test and covers the far region
with **4,413 cubes and 9,140 distinct corners**.

The table uses units of $1/Q$ with $Q=10^6$. The
[grid rules](paired-grid-sharp.md#4-rational-certificate) supply
the coarse interpolation indices and the cosine enclosures.
In particular the shared check enforces central symmetry,
$|B_0|\le3$ and $B_0(0,v)=0$. A cosine entry has error below
two units from the degree-20 Taylor estimate, the bound
$3.1415926535<\pi<3.1415926536$ and flooring. The interpolated
potential is rounded upwards and six units cover all cosine
errors in $D_0$. The terminal difference $E_0$ is exact. In
$\psi$ the positive term uses the integer square root of a lower
bound for the squared chord in units of $1/Q^2$. The negative
term uses an upper bound for the squared chord.

For (13) the function before subtracting the last term is convex
in $w$, by joint convexity before minimizing over $\tau$. On a
four-dimensional cube of side $l$, round each real coordinate
independently to its endpoints, preserving its mean. This preserves
the mixed term in $F$ in expectation. The sum of the four variances
is at most $l^2$, so a corner margin of
$.099l^2>(.102/1.032)l^2$ suffices. Simultaneous conjugation
preserves (13) by central symmetry. Eight initial cubes in separate
orthants cover $\Im a_1\ge0$. Cubes lying outside the unit ball
or wholly within radius $.147$ of $(1,0)$ may be skipped. The
others must pass with the interpolation margin or be subdivided.

At every tested corner, coordinates are multiples of $1/64$ in
$[-1,1]$. Each trial $\tau$ in multiples of $1/128$ gives a valid
upper bound. The linear coefficients have total absolute value at
most $4(.204+.032+.032)/1.032<1.04$, so twelve added units suffice
for their two floors and the cosine errors. The signed multiple
of $E_0$ and the row average are rounded upwards, the subtracted
cost downwards. Since $|E_0|\le6$ and the upper table for $D_0$
has absolute entries at most $11Q$, the pointwise additions and
$128QE_0+127$ fit signed 32-bit arithmetic. The trigonometric
numerators and row sums use signed 64-bit arithmetic, with
absolute values below $10^{12}$. All rational constants use
unbounded Python integers. For the separate two-angle estimate
used only in §7, see the [step-average certificate](paired-intact-step-average.md#7-the-two-angle-certificate).
