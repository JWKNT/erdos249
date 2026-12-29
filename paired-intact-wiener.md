# The sum of absolute row Fourier coefficients

The true omission has a growing Fourier coefficient sum at
**every** legal trial. Its logarithm has two universal terms,
then a smaller term controlled by the small prime factors in
the first omitted slots. We give the same estimates on finite
intervals of slots, down to a single slot. This implies a
lower bound of the same order in the logarithm for the
**intact actual lists** at one of every two consecutive
starts. We retain the odd pairing and the two references.

The lower bound uses products of primes with nearly as many
bits in the product as in the row count. We estimate the
absolute sum at each of these denominators by taking a high
order mixed difference in the prime factors of one input.
The Fourier energy on these denominators can be very small.

## 1. Statement and intact consequences

Use [Routes §1](paired-intact-routes.md#1-result-at-the-original-cutoffs)
at any legal gap $G$, step $h=2p_*\Pi$ and start $t$. Write
$$
 \begin{gathered}
  m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad b=\ln 2,\quad
  P=m/10,\quad \Pi=\prod_{p\le P}p,\quad N=\lfloor X^{.8}\rfloor,\\
  x=t+2hr,\qquad N\le r<2N,\qquad e(y)=\exp(2\pi i y),\\
  F_P(n)=\prod_{p\le P,\ p\mid n}(1-1/p),\quad
  D_j(x)=\sum_{l=1}^j 2^{-l}\Delta_h\Delta_G V(x+l).
 \end{gathered}
$$
Products are over primes. For a row list $f$ use the Wiener norm
$$
    \|f\|_A=\sum_{s\bmod N}|\mathbb E_r f(r)e(-sr/N)|,\qquad
    \mathcal W(f)=B\log_N\|f\|_A .
$$
For fixed $u>0$ take
$$
   j=\left\lfloor\log_2\frac{X}{m\exp(u\sqrt B)}\right\rfloor,
         \quad Y=X2^{-j},\qquad a_j(t,r)=e(D_j(x)).
$$
In particular $j=L$ at $u=1/4$. For a positive integer
$J$ or $J=\infty$, put
$$
 \begin{aligned}
      w_J(t,r)&=e(D_j(x)-D_{j+J}(x)),\\
      \delta_J(t)&=\min_{\substack{1\le l\le J\\ v=0,1}}
                \{bl-\ln F_P(t+vG+j+l)\},\\
      T_u&=u\sqrt B+\tfrac12\ln B .
 \end{aligned}
$$
The four columns have only two different small-prime
records at each slot since $\Pi\mid h$.

**Theorem.** For $\nu=1,2$ and $\delta=\delta_J(t)$,
uniformly in $J$ and in the trial,
$$
 \boxed{\displaystyle
 T_u-\delta-O(1)\ \le\ \mathcal W(w_J^\nu)
     \ \le\ T_u-\delta+O(1+\ln\min(J,1+\delta)).}               \tag{1}
$$
For $J=\infty$ the upper error uses $\ln(1+\delta)$.
Constants can depend on $u$. Taking any bounded rounding
change in $j$ is harmless. We have $\delta\le\ln B+O(1)$
by Mertens. For $\delta_\infty$ the uniform bound improves
to $\sqrt{2b\ln B}+O(1)$, and the same scan contains
both $\delta_\infty=b$ and
$\delta_\infty\ge\sqrt{b\ln B}-O(1)$, as shown in §6.

**Actual lists.** At any consecutive starts $t,t+1$,
$$
 \boxed{\displaystyle
   2\mathcal W(a_j(t,\cdot))+\mathcal W(a_j(t+1,\cdot))
                        \ge T_u-\delta_1(t)-O(1).}             \tag{2}
$$
Indeed integrality of $V$ gives
$$
   a_j(t+1,r)=a_j(t,r)^2\,\overline{w_1(t,r)}^2.
$$
Solve for $w_1^2$ and use submultiplicativity of the
Wiener norm by convolution. Hence at one of the two starts
$\mathcal W(a_j)\ge(u/3-o(1))\sqrt B$. At one fixed start
and any two finite cuts $j,j+J$ we likewise have
$$
     \mathcal W(a_j)+\mathcal W(a_{j+J})
                                 \ge T_u-\delta_J(t)-O(1)
$$
by applying (1) to $a_j\overline{a_{j+J}}$.

At $j=L$, the units $a_j,w_\infty$ differ by constant
rotations from respectively $e(A_i)$ and $e(U_i)$
at each reference. Thus (2) applies to the original
frequency-one finite lists, while (1) governs their
actual omissions. Under exact agreement $e(Y_i)=1$,
the two norms would be equal, forcing (1) also on the
finite lists. Even the same conclusion at a different
$j$ follows when $e(D_\infty(x))$ is constant over the
rows. There is no contradiction here and no unconditional
strict gain is shown.

## 2. The model and a bound for all numerators at one denominator

Use [Smooth Means §§2–4](paired-smooth-means.md)
with stopping threshold $N$ and no freezing. We recall the
details needed for our uniform bounds. Write $w=w_J^\nu$.
Keep slots through $\min(J,3m)$, at cost $O(Y2^{-3m})$
in sup norm by $V(n)\le n$. Each label $\alpha=(d,v,l)$,
$d,v\in\{0,1\}$, now has argument
$$
 n_\alpha=t+2hr+dh+vG+j+l\in[X,5X].
$$
By [Disjoint (2)](paired-disjoint.md#2-disjointness-and-exact-cancellation)
we have
$V(n)=nF_P(n)-\mathbf1_{(n,\Pi)=1}-\varphi(n)$.
Use the independent-prime model with uniform row residues
$\mathbf R=(R_p)$ at all primes $p\le5X$ not dividing $2h$,
and fixed divisibility at primes of $2h$. A hit at $\alpha$
means $p\mid n_\alpha$ at $r=R_p$. Then the truncated
unit on the diagonal $R_p=r\bmod p$ is
$$
 \begin{aligned}
 W(r,\mathbf R)&=\exp\left(i c_0(r)+
                          i\sum_\alpha c_\alpha(r)e^{-z_\alpha}\right),\\
 z_\alpha&=\sum_{p\ {\rm hitting}\ \alpha}\rho_p,\qquad
                              \rho_p=-\ln(1-1/p),\\
 c_\alpha(r)&=2\pi\nu(-1)^{d+v}2^{-j-l} n_\alpha
              \prod_{\substack{p\mid 2h\\p\mid n_\alpha}}(1-1/p).
 \end{aligned}
$$
The real affine $c_0$ collects the terms from
$nF_P(n)-\mathbf1_{(n,\Pi)=1}$. For the real variable
$r\in[N,2N]$ in this formula keep the fixed factors
from the row progression. All coefficients have total
supremum sum $O(Y)$ and total variation sum $O(YNh/X)$.
For $y_\alpha=\sup_r|c_\alpha(r)|$, more precisely
$$
       \sum_\alpha y_\alpha \ll Y e^{-\delta} H,\qquad
                       H=\min(J,1+\delta).
$$
Indeed each $y_\alpha\ll Y\min(e^{-\delta},2^{-l})$.

Expand each variable prime by its translation operator
minus identity, selecting one residue on each difference.
Stop a branch once the product of selected primes first
exceeds $N$. A completed term is an affine-parameter
function on one residue class, and a stopped term is
supported on at most one row. Let $\mathscr C$ be the
sum of coefficient bounds including suprema and total
variations of completed terms and uniform absolute bounds
on stopped coefficients. By Smooth Means (7)–(8),
for $0<\epsilon<1$,
$$
 \mathscr C\le N^\epsilon m^{O(1)}
     \exp\left((\exp v_0-1)\sum_\alpha y_\alpha\right),\qquad
         v_0=\sum_{p\le5X,\ p\nmid 2h}\rho_p p^{-\epsilon}.
$$
Indeed each selected prime can be assigned to a label
uniquely determining the residue. If $k_\alpha$ primes are
assigned to $\alpha$, the sup bound for this assignment is
$$
       \prod_{p\ {\rm selected}}\rho_p
                   \prod_\alpha T_{k_\alpha}(y_\alpha),\qquad
       T_k(y)=\sum_{l=0}^k{k\brace l}y^l
$$
with Stirling numbers of the second kind. The generating
function is $\exp(y(\exp v-1))$. Insert the bound
$N^\epsilon\prod p^{-\epsilon}$ on the completed product
or the product before the stopping prime. Summing over
assignments gives the exponential above. The extra prime
and the $r$ derivative use at most polynomial factors in $m$
as in Smooth Means, since $Y=m^{1+o(1)}$ and $v_0=O(1)$
for the following choice.

Set $\epsilon=(T_u-\delta+\ln H)/B$. Then
$\epsilon\sim u/\sqrt B$, and dyadic prime counting gives
$$
    v_0\ll\frac{e^{-\epsilon B}}{\epsilon B},
       \qquad v_0\sum_\alpha y_\alpha\ll m/B.
$$
Thus
$$
     \mathscr C\le N^{(T_u-\delta+\ln H+O(1))/B}
                 \le N^{(u+o(1))/\sqrt B}.                    \tag{3}
$$
A completed term costs at most $O(\ln^2 N)$ times its
coefficient bound in Wiener norm. Indeed a residue indicator
has cost $O(\ln N)$ by expanding it in real frequencies
and applying the geometric bound on the grid. The other
factor costs at most $O(\ln N)$ times its supremum plus
variation by partial summation. A stopped term costs at
most its absolute bound even with all remaining prime
factors retained, since a singleton indicator has norm one.
The discarded tail costs $O(\sqrt N Y2^{-3m})$ by Parseval.
This proves the upper bound of (1).

For a squarefree product $D$ of model primes let
$\widehat W_r(a/D)$ be its model Fourier coefficient on
the CRT character which on the diagonal $R_p=r$ realizes
$e(ar/D)$. Let brackets indicate integration in the
continuous variable $r$ over the length-$N$ row interval
divided by $N$. With stars indicating primitive numerators,
$$
 \sum_{a\bmod D}^*
 \left|\mathbb E_r w(r)e(-ar/D)-[\widehat W_r(a/D)]\right|
                     \le D N^{-1+(u+o(1))/\sqrt B} .                      \tag{4}
$$
Indeed a completed term on one class modulo $d$ has
zero model coefficient unless $D\mid d$. When $D\mid d$
the character is constant on that class, and the
unnormalized row sum agrees with the model integral up to
the coefficient bound including its variation. Otherwise
the row sum costs this bound times $O(1/\|ad/D\|)$ by
partial summation. Over primitive $a$ these factors sum
to $O(D\ln(2D))$ by reducing modulo $D/(D,d)$.
A stopped term costs at most its bound in each unnormalized
sum, since its model support has probability $<1/N$.
Now sum by (3), accounting for the negligible geometric
tail. This proves (4).

## 3. Large mixed differences of one Euler factor

Suppose $A_0>0$, $k\to\infty$, $k=o(A_0)$, and let $p_j$
for $1\le j\le k$ satisfy $\max_j A_0/p_j=o(1)$.
For subsets $S$ put
$$
 D_S(A)=\sum_{T\subseteq S}(-1)^{|S|-|T|}
          \exp\left(iA\prod_{j\in T}(1-1/p_j)\right),
 \qquad H_S(A)=e^{-iA}D_S(A).
$$
For real $A_0/2\le A\le 1.1 A_0$ and $I=\{1,\ldots,k\}$,
$$
 \begin{aligned}
   |D_I(A_0)|&\ge (1-o(1))^k\prod_{j=1}^k A_0/p_j,\\
   |D_S(A)/D_I(A)|&\le\prod_{j\in I\setminus S}(C p_j/A_0),\\
   \frac{d}{dA}\ln H_I(A)&=(1+o(1))k/A .
 \end{aligned}                                                \tag{5}
$$
The last approximation is complex, so in particular the
modulus is increasing. The bounds are uniform.

For the proof work on the complex disk $|A-A_0|<.8A_0$.
Put $g_j=\exp(-iA/p_j)-1$, $w_j=(1+g_j)/g_j$.
For a subset $e$ with $|e|\ge2$ write
$\eta_e=\exp(iA\prod_{j\in e}(-1/p_j))-1$.
Expand the exponential of the Euler product by writing
each interaction on $e$ as $1+\eta_e$ if all its labels
are selected. In the alternating sum the singleton
factors on the incident vertices are forced. Consequently
$$
       H_S=\left(\prod_{j\in S}g_j\right) Z_S,\qquad
       Z_S=\sum_{\mathcal E}
         \prod_{e\in\mathcal E}\eta_e
         \prod_{j\in\cup\mathcal E}w_j ,
$$
over families of distinct edges $e\subseteq S$, including
the empty family. Group such families by connected components,
where edges are connected by shared vertices. Let $z_V$
be the sum over connected families with union $V$.

For any one vertex $j$,
$$
    \sum_{\substack{V\subseteq I,\ j\in V\\ |V|\ge2}}
                       2^{|V|}|z_V|\ll k/A_0.                 \tag{6}
$$
Indeed $|w_j|\ge1$ and
$|\eta_e|\prod_{j\in e}|w_j|\le C_1^{|e|}A_0^{1-|e|}$.
For a connected family on $n$ vertices,
$\sum_e(|e|-1)\ge n-1$ by adding its edges in connected
order. Insert the majorant
$(A_0/n)^{\sum_e(|e|-1)-(n-1)}$ and drop connectedness.
Thus
$$
   |z_V|\le(n/A_0)^{n-1}
      \exp\left(\sum_{r=2}^n\binom nr C_1^r n^{1-r}\right)
       \le(n/A_0)^{n-1}e^{C_2 n}.
$$
Multiplying by $2^n\binom{k-1}{n-1}$ and summing proves
(6) since $k/A_0=o(1)$.

For $j\in S$ the component containing $j$ gives
$$
 Z_S=Z_{S\setminus\{j\}}+
          \sum_{V\subseteq S,\ j\in V,\ |V|\ge2} z_V Z_{S\setminus V}.
$$
Induction proves that every quotient $Z_S/Z_{S\setminus\{j\}}$
is $1+O(k/A_0)$ throughout the disk. Indeed all smaller
quotients have modulus at least $1/2$, so in the sum
the ratio after dividing by $Z_{S\setminus\{j\}}$ is at
most $2^{|V|-1}$, and (6) applies. Thus $\ln Z_I$ has
an analytic branch bounded by $O(k^2/A_0)$ by summing
logs of these quotients. Its derivative on the indicated
real interval is $O(k^2/A_0^2)$ by Cauchy's estimate.
Now $|g_j|=(1+o(1))|A|/p_j$ and $g_j'/g_j=(1+o(1))/A$.
This proves (5).

## 4. Extracting an absolute coefficient sum at each denominator

Set
$$
  Q=YB^3,\quad Q'=Y\exp(\sqrt B),\quad
  \eta=(u+10)/\sqrt B,\quad
  k=\left\lfloor(1-\eta)\ln N/\ln Q'\right\rfloor.
$$
Choose a minimizing $v,l$ in the definition of $\delta$
and take $\alpha_0=(v,v,l)$. Thus $l\ll\ln B$ and the
coefficient $A_0=c_{\alpha_0}(N)$ is positive with
$$
                  Y/B\ll A_0\asymp Ye^{-\delta}.
$$
Use all primes in $[Q,Q']$ except those dividing the stride
or a difference between this argument and a distinct label
of the first $\lceil100B\rceil$ slots. These differences
are nonzero by legality, and their total logarithmic size
$O(Bm)$ excludes only $O(m)$ primes. Mertens gives
$$
                    \sum_{p\ {\rm retained}} 1/p\asymp B^{-1/2},
$$
since $\ln Q=B+u\sqrt B+3\ln B+O(1)$ and
$\ln Q'=B+(u+1)\sqrt B+O(1)$, and the excluded reciprocal
mass is $O(m/Q)$. For every product $D=\prod_{j=1}^k p_j$
of distinct retained primes,
$$
         \sum_{a\bmod D}^* |[\widehat W_r(a/D)]|
                       \ge c^k A_0^k/D                        \tag{7}
$$
for a fixed constant $c>0$.

Take the mixed difference in these $k$ prime residues,
in each case between the class hitting $\alpha_0$ and
a class missing all labels, which exists since $Q/m\to\infty$.
Average in the other model primes and integrate in $r$.
This has modulus bounded above by $2^k$ times the left
side of (7) by Fourier expansion. A mode must use exactly
these primes to survive. Both chosen classes at each
prime are independent of the continuous variable $r$.

For the lower bound, first fix the other residues and $r$.
Take $A=c_{\alpha_0}(r)e^{-z_{\alpha_0}}$ with all $k$
selected primes initially missing. Thus
$$
       0<A\le A_0(1+O(Nh/X)),\qquad
       \mathbb E|A/A_0-1|\ll Nh/X+1/m ,
$$
since $\sum_{p>P}\rho_p/p\ll 1/m$. In particular
$k=o(A_0)$ and $k\mathbb E|A/A_0-1|=o(1)$.
On forcing hits at the prime labels $T\subseteq I$,
the result is a product of the chosen-label factor
$\exp(iA\prod_{j\in T}(1-1/p_j))$ and a unit $E(T)$.
The latter varies with $T$ only through labels after
$\lceil100 B\rceil$, of total absolute coefficients
$\epsilon_0\ll Y2^{-100B}=o(1)$.

For $S\subseteq I$ write $\Delta_S E(T)$ for the
alternating difference on $S$ with the disjoint set $T$
already fixed as hits. By the derivative bound in Smooth
Means (7) and summing all slot assignments,
$$
     |\Delta_S E(T)|\le\left(\prod_{j\in S}\rho_{p_j}\right)
                           T_{|S|}(\epsilon_0),
$$
where $T_k(y)=\sum_{l=0}^k{k\brace l}y^l$. Indeed dropping
the restriction on which labels are hit by each forced
residue gives the multivariate derivative sum from the
generating function $\exp(\epsilon_0(e^w-1))$.
Consider first $A\ge A_0/2$. By the discrete product rule
the full difference equals
$$
  \sum_{S\subseteq I}D_{I\setminus S}(A)\Delta_S E(I\setminus S)
               =D_I(A)(E(I)+o(1)).
$$
In fact (5) bounds the relative absolute contribution of
nonempty $S$ by
$$
 \sum_{j=1}^k\binom kj (C'/A_0)^j T_j(\epsilon_0)
 \le\exp\big(\epsilon_0(\exp(C' k/A_0)-1)\big)-1=o(1).
$$
We have $E(I)=E(\varnothing)+o(1)$ uniformly.
If $A<A_0/2$ instead, apply the derivative bound to
the full product. Its mixed difference is bounded by
$$
 \left(\prod_{j\in I}\rho_{p_j}\right)T_k(A_0/2+\epsilon_0)
                                     =o(|D_I(A_0)|)
$$
by (5) and $T_k(y)\le(y+k)^k$ for $y\ge0$. The latter
follows from $T_{k+1}=y(T_k+T_k')\le(y+k)T_k$ by
nonnegative coefficients.

On $A\ge A_0/2$ the ratio $H_I(A)/H_I(A_0)$ has modulus
at most $1+o(1)$ by monotonicity in (5) and
$kNh/X=o(1)$. It differs from one by $o(1)$ in mean
by the logarithmic derivative bound and the estimate on
$\mathbb E|A/A_0-1|$. The event $A<A_0/2$ has probability
$o(1)$. Thus the averaged mixed difference is
$$
       H_I(A_0)\big([\mathbb E W_\varnothing]+o(1)\big),
$$
where $W_\varnothing=e^{iA}E(\varnothing)$.

Suppressing these $k$ primes changes $[\mathbb E W]$ by
$O(kY/Q^2)=o(1)$, by telescoping the Euler factors and
using probability $1/p_j$ at each affected label.
To see $|[\mathbb E W]|\gg_u1$, first freeze $r=N$ in the
affine factors at cost $O(YNh/X)=o(1)$. Replace
$e^{-z_\alpha}$ by $1-z_\alpha$ at total cost
$O(Y/P^2)=o(1)$ in mean, since
$\mathbb E z_\alpha^2\ll P^{-2}$ by independent residues
and $\rho_p\le2/p$. In the resulting linear part truncate to
$l\le (u+2)\sqrt B/b$ and $p\le U=m e^{(u+2)\sqrt B}$,
at cost $O(Y(e^{-(u+2)\sqrt B}/P+1/U))=o(1)$ by
$\sum_{p>Q_0}\rho_p/p\ll1/Q_0$.
Up to a constant rotation, the remaining mean is a product
of local expectations at these primes. Each differs from one
by $O_u(\sqrt B/p)$ by counting the active labels, and
$\sum_{P<p\le U}1/p=O_u(B^{-1/2})$. The product is bounded
below in modulus as claimed. Together with (5) this proves (7).

## 5. Combining the denominators

Let $\mathcal D$ be the set of all chosen denominators.
By $|\mathcal D|\le\binom{\lfloor Q'\rfloor}{k}$ and
$\ln k=B-\ln B+O(1)$,
$$
        |\mathcal D|\le N^{(u+1+o(1))/\sqrt B}.
$$
For each primitive numerator,
$$
            |\widehat W_r(a/D)|\le D^{-1} .
$$
Indeed average first over the $k$ primes. At each one
subtract the all-miss value since the character there
is nonconstant. For a tuple of hit classes use the
derivative bound from (7) of Smooth Means, now on all slots.
Summing over the hit classes costs no extra factor per
assignment since each label fixes the residue uniquely.
Thus the coefficient is bounded by
$$
 D^{-1}\left(\prod_{p\mid D}\rho_p\right)T_k(CY)
          \le D^{-1}\big(2(CY+k)/Q\big)^k\le D^{-1}.
$$

For each $D$ discard any reduced $a/D$ within $1/N$ of
a reduced fraction for some other chosen $D'$. Per pair
this discards $O(DD'/N)$ numerators. Indeed differences
on the circle are multiples of $(D,D')/(DD')$ with
multiplicity at most $(D,D')$, and zero is impossible.
Thus for any $D\in\mathcal D$ the discarded absolute
model sum is at most
$$
       O\Big(\sum_{D'\in\mathcal D} D'/N\Big)
              \le N^{(-9+o(1))/\sqrt B}
$$
since $D'\le N^{1-\eta}$. This and the transfer error (4)
are negligible relative to (7), as
$(c A_0/Q')^k\ge N^{-(1+o(1))/\sqrt B}$.

The remaining frequencies are separated by $1/N$. Thus
$$
     (c A_0)^k\sum_{D\in\mathcal D}\frac1D
       \ll\sum_{a/D\ {\rm remaining}}|\mathbb E_r w(r)e(-ar/D)|
       \ll \ln(2N)\|w\|_A .
$$
For the last bound expand $w$ on the row grid and sum
the geometric bound by separation for each grid frequency.
To sum $1/D$, choose the $k$ primes in sequence, excluding
previous choices. At each stage the excluded reciprocal
sum is $\le k/Q=o(B^{-1/2})$, leaving $\gg B^{-1/2}$
by §4. Dividing by $k!$ gives
$$
   \ln\|w\|_A \ge
       k\big(\ln A_0-\tfrac12\ln B-\ln k-O(1)\big)-O(B)
        = k\big(T_u-\delta-O(1)\big).
$$
Here $\ln A_0=B+u\sqrt B-\delta+O(1)$. As
$kB/\ln N=1+O_u(B^{-1/2})$, this gives the lower bound
of (1).

## 6. Variation over the scan

Put $d=\delta_\infty(t)$. In one column sum $-\ln F_P$
through $l\le d/b$. Primes above $d/b$ occur at most once,
so their total cost is at most $\ln B+O(1)$ by Mertens.
For the others, by counting multiples, the cost is
$O(\sum_{p\le d/b}(d/p+1)/p)=O(1+d)$.
The sum is at least
$\sum_{l\ge1}(d-bl)_+=d^2/(2b)+O(d)$.
Thus $b\le d\le\sqrt{2b\ln B}+O(1)$.

To attain $d=b$ impose $t+j+1\equiv1\bmod\Pi$.
To attain $d\ge D_*=\sqrt{b\ln B}-C$ for a large
fixed $C$, assign disjoint sets of primes in
$(D_*/b,P]$ to each of the two columns $v=0,1$ and each
$1\le l\le D_*/b$, giving each position total
$\sum_p\rho_p\ge D_*-bl$ in its assigned set.
Greedy assignment loses at most $O(1/D_*)$ per position,
while the total requirement is $D_*^2/b+O(D_*)$ and the
available mass is $\ln B-O(1+\ln\ln(2+D_*))$ by Mertens.
Thus sufficiently large $C$ suffices. Require each
$t+vG+j+l$ to vanish modulo its assigned primes.
These congruences have a solution by CRT. Coincidences
between columns modulo some primes can only help.

Both constructions occur in every interval of $\Pi$ consecutive
starts, hence inside the scan since $\Pi=o(X)$. The upper
and lower estimates (1) thus force fluctuations of order
$\sqrt{\ln B}$ in $\mathcal W(w_\infty)$ even for a fixed
gap and step.
