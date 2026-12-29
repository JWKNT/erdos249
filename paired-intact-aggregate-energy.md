# Exact covariance of the Möbius residuals in the original trial

All shifts of the original odd pairing are retained.
We compute the scale of the real tail from
[Aggregate Law](paired-intact-aggregate-law.md), including joint
covariances at many distinct cutoffs. The key property is that
**different shifts have negligible absolute products** on the
mean-square normalization. To prove it, we count medium primes
under the probability measure biased by the square of the
residual. Its typical count doubles at the biased input and
stays unchanged at every other shift.

## 1. Statement

Put $m=1+\lfloor\log_2 X\rfloor$ and
$$
     r_D(n)=\varphi(n)-\sum_{\substack{d\mid n\\d\le D}}\mu(d)n/d
            =\sum_{\substack{d\mid n\\d>D}}\mu(d)n/d.
$$
Let $I$ be an interval of $\asymp X$ consecutive integers.
Use any bounded number of distinct integer shifts $\nu$ with
$I+\nu\subset[X,4X]$. Take arbitrary cutoffs with
$$
 X^\delta\le D_i\le X^{1-\delta},\qquad
 |\ln(D_i/D_j)|\ge\eta\quad(i\ne j),\qquad U_i=X/D_i ,
$$
where $\delta,\eta>0$ are fixed. Their number may grow up to
the full range allowed by separation. For arbitrary complex
coefficients put
$$
      f_\nu(t)=\sum_i a_{\nu,i}\,r_{D_i}(t+\nu)/U_i,\qquad
      J_\nu=(I+\nu)/X.
$$
We use the associated real intervals in integrals.

There is an explicit continuous kernel $\kappa$ with
$\kappa(0)>0$ such that, uniformly in the given ranges,
$$
 \begin{aligned}
   \frac1X\sum_{t\in I\setminus E}\left|\sum_\nu f_\nu(t)\right|^2
      &=\sum_\nu\left(\int_{J_\nu}x^2\,dx\right)
          \sum_{i,j} a_{\nu,i}\overline{a_{\nu,j}}
                            \kappa(\ln(U_i/U_j))
             +o(1)\sum_{\nu,i}|a_{\nu,i}|^2\\
      &\asymp \sum_{\nu,i}|a_{\nu,i}|^2.                       \tag{1}
 \end{aligned}
$$
Here $|E|\le X/m^{12}$, or $|E|\le X/m^{10}$ with a bounded
number of cutoffs. In fact at distinct shifts
$$
       \sum_{t\in I}|f_\nu(t)f_{\nu'}(t)|
          =o(X)\sum_{\nu,i}|a_{\nu,i}|^2.                       \tag{2}
$$
All constants may depend on $\delta,\eta$, the shift count
bound and the fixed lower bound for $|I|/X$.

For [Aggregate Law §1](paired-intact-aggregate-law.md), take
the eight actual shifts of $\mathcal B$ with their original
signs $\sigma_\nu$. Put $S_X=\sum_\nu\int_{J_\nu}x^2\,dx$.
In particular, for every single cutoff $D$ in the range,
$$
 \boxed{\begin{aligned}
     \sum_{t\in I\setminus E}
            \left|\sum_\nu\sigma_\nu r_D(t+\nu)\right|^2
                &=X(X/D)^2\big(\kappa(0)S_X+o(1)\big),\\
     s^2&=\frac{X(X/D)^2}{12Q^2}\big(\kappa(0)S_X+o(1)\big).
 \end{aligned}}                                                \tag{3}
$$
The second line gives the unconditional variance of the real
aggregate tail in that note. These estimates are compatible
with exact agreement of the intact actual and omitted angles.

## 2. The covariance kernel

Define, with products over primes,
$$
 \begin{aligned}
  \lambda(a)&=\mu(a)\prod_{p\mid a}p/(p+1),\\
  S(A,B)&=\sum_{\substack{a<A,\ b<B\\(a,b)=1}}\lambda(a)\lambda(b),\\
  \kappa(z)&=\frac1{\zeta(2)}
      \int_0^\infty t S(e^{z/2}/t,e^{-z/2}/t)\,dt .
 \end{aligned}
$$
For $1\le A\le B$ and any fixed $N>0$ we have
$$
                    S(A,B)\ll_N AB/\ln^N(2B).                 \tag{4}
$$
This holds also with a factor $(ab)^{-s}$, $0\le s\le1$,
or with the extra requirement $(ab,q)=1$ for a product $q$
of at most two primes. Indeed at fixed $a$ the inner weight
$\lambda(b)1_{(b,aq)=1}$ is $\mu*f_{aq}$ where $f_c$ is
multiplicative with $f_c(p^j)=1$ for $p\mid c$ and
$1/(p+1)$ otherwise, $j\ge1$. Use
[the Davenport bound recalled by Green and Tao, p. 542](https://annals.math.princeton.edu/wp-content/uploads/annals-v175-n2-p03-p.pdf#page=2)
$$
              \sup_\theta\left|\sum_{n\le y}\mu(n)e(n\theta)\right|
                     \ll_N y/\ln^N(2y),\qquad e(x)=e^{2\pi i x}.
$$
At $\theta=0$ this estimates the inner sum before the
extra factor $b^{-s}$ by
$$
 \ll_N \frac{B}{\ln^N(2B)}
      \sum_d\frac{f_{aq}(d)}{d^{3/4}}
    \ll_N \frac{B}{\ln^N(2B)}\mathcal F(aq),
 \qquad \mathcal F(c)=\prod_{p\mid c}(1-p^{-3/4})^{-1}.
$$
Use the bound through $d=\sqrt B$ and the trivial estimate
above it with a saving $B^{-1/8}$. Partial summation permits
$b^{-s}$ at the same cost. Finally $\mathcal F(aq)\ll\mathcal F(a)$
which has bounded average by expansion and convergence of
$\sum_p p^{-1-3/4}$. This proves (4).

With $(ab)^{-s}$ inserted write $\kappa_s$ for the kernel.
Bound (4) implies rapid decay
$\kappa_s(z)\ll_N(1+|z|)^{1-N}$ uniformly in $s$
for $N>1$, by integrating up to $t=e^{-|z|/2}$.
It gives continuity and $\kappa_s\to\kappa$ by dominated
convergence. For $s>0$ direct integration gives
$$
  2\zeta(2)\kappa_s(z)=
      \sum_{(a,b)=1}\frac{\lambda(a)\lambda(b)}{(ab)^{1+s}}
                           e^{-|z-\ln(a/b)|}.
$$
Thus
$$
     \int_\mathbb R\kappa(z)\,dz
        =\lim_{s\downarrow0}\frac1{\zeta(2)}
                      \prod_p\left(1-\frac2{p^s(p+1)}\right)=0. \tag{5}
$$
Furthermore for any $\eta$-separated points $z_i$,
$$
     \sum_{i,j}b_i\overline{b_j}\kappa(z_i-z_j)
                             \asymp_\eta \sum_i |b_i|^2 .       \tag{6}
$$
The upper bound follows from the bounded absolute row sums.
For the lower bound the exponential kernel gives
$$
  2\zeta(2)\kappa_s(z)=\frac1\pi\int_{\mathbb R}
    e^{\mathrm i y z}
    \prod_p\left(1-\frac{2\cos(y\ln p)}{(p+1)p^s}\right)
                 \frac{dy}{1+y^2}.
$$
The product is bounded below by a positive absolute constant
times $|\zeta(1+s+\mathrm i y)|^{-2}$, since the local ratios
are $1+O(p^{-2})$ with positive uniform lower bounds. Hence
on $1\le y\le1+2L$ the spectral density is uniformly bounded
below in terms of $L$. Integrate
$|\sum_i b_i e^{\mathrm i y z_i}|^2$ against a triangular bump
of height one on that interval. The diagonal coefficient is
$L$ and the absolute off-diagonal row sums are
$\ll\sum_{j\ge1}1/(L(j\eta)^2)\le L/2$ for large fixed
$L=L(\eta)$. Let $s\downarrow0$ to obtain (6).

## 3. Uniform moment estimates on one input

Let $q$ be a product of at most two distinct primes between
$m^{1.1}$ and $m^L$, with $L>1.1$ fixed. Allow $q=1$.
We need two types of normalized covariance, on intervals
$J\subset[1,4]$.

* Use $Y=X$ and cutoffs $D_i$ as in §1. Restrict to a unit
  residue class modulo $q$ and give weight $q$.
* Use $Y=X/q$ and cutoffs $D_i/d$, $d\mid q$. Impose no
  residue restriction and give weight one, but retain only
  summands of $r_{D_i/d}$ with the divisor variable coprime
  to $q$.

Write $D'_1,D'_2$ for any two cutoffs in one test, possibly
using different $d$ in the second type, and set $W_j=Y/D'_j$.
Write $r'_j$ for the corresponding functions and $q_0=q$ or
$1$ for the weight. We claim that
$$
 \frac{q_0}{Y W_1 W_2}
      \sum_{\substack{n/Y\in J\\\text{residue if imposed}}}
        r'_1(n)r'_2(n)
     =\kappa(\ln(W_1/W_2))\int_J x^2\,dx+\text{error}.          \tag{7}
$$
On any two lists of $\eta$-separated log scales the matrix
of errors has operator norm $o(1)$, uniformly.

### Removing large variables

Write $u,v$ for the complementary divisors of $n$ in the two
terms. Thus $u=ga,v=gb,(a,b)=1$ and $n=gabh$.
The summand is
$$
       g^2 ab\,\mu(a)\mu(b)\mu^2(h)1_{(h,ab)=1},
       \qquad ga<xW_1,\quad gb<xW_2,\quad x=n/Y.
$$
In the second case require $(hab,q)=1$.
Remove $\max(a,b)>Z=X^{\delta/4}$ at normalized cost
$O(m^{-30})$. To see this, take dyadic ranges of sizes
$A,B,H$ in $a,b,h$, splitting also at $Z$, and by symmetry
sum first over $b>Z$. Its size conditions form an interval,
with a possible prescribed residue modulo $q_0$ and
$(b,c)=1$ for $c=ah$ or $ahq$. For fixed $N=\lceil100+2L\rceil$
we have on this interval and residue
$$
              \left|\sum_{(b,c)=1}b\mu(b)\right|
                       \ll_{\delta,L} B^2 m^{-N}\mathcal F(c).
$$
Indeed the unweighted function is $\mu$ convolved with the
indicator of integers supported on the primes of $c$. Use
Davenport as in §2 and partial summation for the weight $b$.
A prescribed residue has an additive expansion with absolute
coefficient sum one, even after fixing a convolution factor
through $\sqrt B$. The corresponding upper scales for the
remaining variable exceed a fixed power of $X$. Use the trivial
bound above $\sqrt B$ with the same $B^{-1/8}$ saving as before.

Now $g\ll Y/(ABH)$, $BH\gg D'_1$, $AH\gg D'_2$ and
$\mathcal F(c)\ll\mathcal F(a)\mathcal F(h)$.
Thus this dyad including the residue weight contributes
$$
    \ll q_0 m^{-N}A^2 B^2 H\left(\frac Y{ABH}\right)^3
    \ll q_0 m^{-N}Y W_1 W_2 .
$$
Sum over $O(m^3)$ dyads and use $q_0\le m^{2L}$.

### Counting the squarefree multiplier

Let $J'\subset J$ impose both inequalities in $x$.
For $a,b\le Z$ with $J'$ nonempty,
$H'=Y/(gab)\ge D'_1/(4b)\ge X^{.6\delta}$.
In the first case discard $(gab,q)>1$. The count of eligible
$h$ with $h/H'\in J'$ is
$$
  \frac{H' |J'|}{q_0 \zeta(2)}
      \prod_{p\mid ab}\frac p{p+1}
      \begin{cases}
       \prod_{p\mid q}(1-p^{-2})^{-1},&\text{first case},\\
       \prod_{p\mid q}p/(p+1),&\text{second case}
      \end{cases}
    +O(\sqrt{H'}\tau(ab)),
$$
with $(ab,q)=1$ always. Expand
$\mu^2(h)=\sum_{d^2\mid h}\mu(d)$, use inclusion-exclusion
for the coprimality to $ab$ and, in the second case, to $q$.
In the first case the residue on $h$ is a unit class.
The tail of the square-divisor main series costs $O(\sqrt{H'})$.

After multiplication by $q_0g^2ab$ the absolute errors total
$$
    \ll q_0 X^{-.3\delta}Y \sum_{g\le4\min(W_1,W_2)} g
              \sum_{a\le4W_1/g,\ b\le4W_2/g}\tau(a)\tau(b)
    \ll q_0 X^{-.3\delta} m^3 Y W_1 W_2 .
$$
Restore $a,b>Z$ and all other removed ranges in the main
term only. The difference between the full and truncated
double sums at given $g,x$ is zero unless one argument
exceeds $Z$. Then (4) bounds both by $O_{\delta,N}(m^{-N})$
times the product of the original arguments. Summing over $g$
costs a further $O(m)$ on the normalized scale.

The resulting main term, apart from the displayed constant
factor over $p\mid q$, is
$$
    \frac1{\zeta(2) W_1 W_2}
      \int_J\sum_{g\ge1}g S(xW_1/g,xW_2/g)\,dx ,
$$
with $(ab,q)=1$ imposed inside $S$ and $(g,q)=1$ in the
first case only.
By (4) with $N=3$, this is $O((1+|\ln(W_1/W_2)|)^{-2})$.
Indeed sum over dyadic ranges of $x\max(W_1,W_2)/g$,
which is at least the larger scale ratio on nonempty terms.
For bounded log ratios remove all prime restrictions and
extra local factors with absolute normalized error
$O(m\sum_{p\mid q}1/p)=o(1)$ by counting multiples in
$g,a,b$ separately. Use $\sum_{g\le4X,\,p\mid g}1/g\ll m/p$.
The substitution $t=g/(x\sqrt{W_1 W_2})$ gives Riemann sums
for the main term of (7). Away from $t=0$ only boundedly many
step endpoints occur for bounded log ratios. The omitted tail
is uniformly small by the same dyadic estimate. This proves
uniform entrywise convergence there since $W_i\ge X^{.9\delta}$.

By log separation the large-ratio tails have uniformly small
absolute row and column sums. On bounded ratios each row and
column has only boundedly many entries, and the earlier
rounding and dyadic errors are negligible even summed over
$O_\eta(m)$ entries. This proves the operator estimate of (7).

## 4. Averaging a translated kernel

Fix $L>1.1$ as above and use primes $m^{1.1}<p\le m^L$
except divisors of nonzero shift differences. Write
$\lambda_*=\ln(L/1.1)$. Their reciprocal sum is
$\lambda_*+o(1)$ by Mertens and the $O(m)$ total number
of excluded primes. For $\eta$-separated $z_j$ we have
$$
     \sup_x\sum_j
       \left|\sum_p \frac1p\kappa(x-z_j-\ln p)\right|=o(1).    \tag{8}
$$
The same holds for the reflected variable. First restore
excluded primes at negligible cost by bounded absolute row
sums under translation. Replace $\kappa$ by a continuous
compactly supported function $K$ with integral zero, to
arbitrarily small error in (8). Truncate the rapidly decaying
tails smoothly and correct the integral by a fixed compact
bump, using (5).

Put $B=\ln m$. The prime number theorem by partial summation
gives, uniformly in $y$,
$$
    \sum_p\frac1p K(y-\ln p)=
           \int_{1.1 B}^{L B} K(y-u)\,\frac{du}u +o_K(1/B).
$$
Indeed on each bounded-length interval in log coordinates
the reciprocal prime sum equals the integral with absolute
error $o(1/B)$. Approximate $K$ by step functions. At most
$O_K(1+B)$ indices $j$ matter by separation. Outside bounded
neighborhoods of the two endpoints the integral is
$O_K(B^{-2})$ by subtracting the constant density at the
center of the translate and using $\int K=0$. The boundedly
many endpoint terms cost $O_K(1/B)$ each. This proves (8).

## 5. Separating the shifts

Normalize $\sum_{\nu,i}|a_{\nu,i}|^2=1$. Fix a shift $\nu_0$
and define $N(t)=\sum_p1_{p\mid t+\nu_0}$ with the eligible
primes of §4. Put
$$
     \mathcal M_\nu(F)=X^{-1}\sum_{t\in I}F(t)|f_\nu(t)|^2,\qquad
     b_\nu=\begin{cases}2,&\nu=\nu_0,\\1,&\nu\ne\nu_0.\end{cases}
$$
Write $L_\nu$ for the corresponding main-term summand of (1).
Then
$$
 \begin{aligned}
      \mathcal M_\nu(1)&=L_\nu+o(1),\\
      \mathcal M_\nu(N)&=b_\nu\lambda_* L_\nu+o(1),\\
      \mathcal M_\nu(N(N-1))&=b_\nu^2\lambda_*^2 L_\nu+o(1).
 \end{aligned}                                                  \tag{9}
$$
Here $L$ stays fixed. The first line follows from (7) with
$q=1$. At every other shift $\nu\ne\nu_0$ the next two
lines use the unit-class version of (7) with $q=p$
and $q=p_1p_2$ for ordered distinct pairs, since the nonzero
shift difference is coprime to $q$.

For $\nu=\nu_0$ write $t+\nu_0=qv$. Let $r'_D$ retain
only summands with the divisor variable coprime to $q$.
Splitting a squarefree divisor into its primes in $q$ and
the remaining part gives exactly
$$
          r_{D_i}(qv)
                   =\sum_{d\mid q}\mu(d)(q/d)r'_{D_i/d}(v).
$$
After dividing by $U_i$, each summand has the normalization
of the second case of §3. Hence
$$
 q\mathcal M_{\nu_0}(1_{q\mid t+\nu_0})
    = \left(\int_{J_{\nu_0}}x^2\,dx\right)
      \sum_{d,e\mid q}\mu(d)\mu(e)
          \sum_{i,j}a_{\nu_0,i}\overline{a_{\nu_0,j}}
            \kappa(\ln(U_i/U_j)+\ln(d/e))+o(1)
$$
uniformly by (7). The diagonal $d=e$ contributes $2L_{\nu_0}$
for one prime and $4L_{\nu_0}$ for two. Sum with weights
$1/q$. For each off-diagonal term choose a prime belonging
to exactly one of the two divisors. Average it first with
the other prime fixed if present. By (8) the averaged matrix
has vanishing operator norm from its absolute row and column
sums. Omitting a fixed other prime from the first average
costs $o(1)$ by the uniform absolute sums of the translated
kernel. Thus all off-diagonal terms disappear on averaging.
The sum of weights at ordered distinct pairs is
$\lambda_*^2+o(1)$, proving (9).

It follows that
$$
        \mathcal M_\nu((N-b_\nu\lambda_*)^2)
                       =b_\nu\lambda_* L_\nu+o(1).
$$
For $A=\{N>3\lambda_*/2\}$ and $\nu\ne\nu_0$ this gives
$$
    \mathcal M_{\nu_0}(1_{A^c})\le8 L_{\nu_0}/\lambda_*+o(1),
     \qquad
    \mathcal M_\nu(1_A)\le4 L_\nu/\lambda_*+o(1).
$$
Apply Cauchy to the absolute product on $A$ and on $A^c$.
Its average is $O(\lambda_*^{-1/2})+o_L(1)$ with leading
constant independent of $L$ by (6). Let $X$ tend to infinity
and then $L$ tend to infinity. This proves (2), and gives (1)
without deletions by (6) and the first line of (9).

## 6. Rare deletions and the real tail

Set $T_U(n)=\sum_{u\le4U,\,u\mid n}u$.
Then $|r_D(n)|\le T_U(n)$ for $n\le4X$ and $U=X/D$.
For any fixed $\gamma>0$,
$$
       \sum_{n\le y}\tau(n)^\gamma\ll_\gamma y(\ln(2y))^{2^\gamma-1}.
$$
Indeed $\tau^\gamma=\mathbf1*f$ with $f$ multiplicative,
$f(p^j)=(j+1)^\gamma-j^\gamma\ge0$, so bound
$\sum_{d\le y} f(d)/d$ by the Euler product. The harmonic sum
of $\tau^\gamma$ is $\ll_\gamma(\ln(2y))^{2^\gamma}$.
Using $g,a,b,h$ as in §3 and submultiplicativity gives
$$
 \begin{aligned}
  \sum_{n\le4X}T_U(n)^2\tau(n)^\gamma
  &\le\sum_{g\le4U}\sum_{a,b\le4U/g}
       g^2 ab \tau(g)^\gamma\tau(a)^\gamma\tau(b)^\gamma
                            \sum_{h\le4X/(gab)}\tau(h)^\gamma\\
  &\ll_\gamma XU^2 m^{4\cdot2^\gamma-3}.
 \end{aligned}
$$
The three inner sums cost the average bound and the sum
over $g$ the harmonic bound.

For boundedly many cutoffs take $\gamma=.8$. Since
$4\cdot2^{.8}-3<.8\cdot4.98$, the sum of $T_U^2$ over
$\tau(n)>m^{4.98}$ is $o(XU^2)$, and elsewhere deleting
$X/m^{10}$ terms costs $o(XU^2)$ by $T_U\le4U\tau$.
For growing families take $\gamma=1.1$ and threshold $m^{5.99}$.
Now $4\cdot2^{1.1}-3-1.1\cdot5.99<-1$, so the squared
normalized cost of the tail is $o(X/m)$ at each scale,
summable over $O_\eta(m)$ scales. Elsewhere
$\sum_i T_{U_i}(n)/U_i\ll_\eta \tau(n)$ by a geometric
series for each divisor. Thus the cost of the remaining
$X/m^{12}$ deletions for the sum of squares is still $o(X)$.
Cauchy against the coefficients proves (1) including deletions.

For the original trial, the first line of (3) follows from
(1). Put $R_D(t)=\sum_\nu\sigma_\nu r_D(t+\nu)$ and
$Z_D(t)=\sum_{l\ge1}2^{-l}R_D(t+l)$. With $K=5m$ and
$Q=2^K$ the exact variance in Aggregate Law is
$$
              s^2=\frac1{4Q^2}\sum_{t\in I}Z_D(t+K)^2.
$$
For any fixed $l_0$ truncate the series there through $l_0$
and use (1) at all $8l_0$ translates. They are distinct
since the original shifts differ by more than $m$.
The real interval integrals change by $O((K+l_0)/X)$.
Through $20m$ further translates the omitted norm is
$O(2^{-l_0}\sqrt X\,U)$ by (1) individually and the
triangle inequality, with later terms negligible by
geometric decay and a trivial quadratic bound on the inputs.
Letting $l_0$ grow after $X$ and using
$\sum_{l\ge1}2^{-2l}=1/3$ gives the second line of (3).
This variance concerns the unconditioned real aggregate tail.
It does not show a difference at the original signed comparison.
