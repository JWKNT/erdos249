# The constant term in the logarithmic row Fourier norm

With the original rows and odd pairing, use [Wiener](paired-intact-wiener.md)
and [Profile](paired-intact-wiener-profile.md) for the true
omission and for any consecutive list of slots starting at
the same point. We determine the constant term from a
weighted prime sum. The effective restriction on a Fourier
denominator $D$ involves both its size and its number of
prime factors. No separation for the intact actual prefix
is proved here.

## 1. Statement

Use $m,B,b,u,j,Y,N,J,w_J,\mathcal W$ of Wiener §1 and
allow any fixed nonzero integer $\nu$ as in Profile.
Write $w=w_J^\nu$ and put
$$
 T=\sqrt B,\qquad Y_*=m\exp(uT),\qquad K=\frac{\ln N}B,
                     \qquad c_*=\frac{\ln N}m .
$$
Keep the affine radian coefficients $c_\alpha(r)$ of Wiener
§2 through $\min(3m,J)$ slots, including the multiplier $\nu$.
Set $c_\alpha^0=c_\alpha(N)$ and
$$
 A=\max_{\rm columns}
   \int_0^1\left|\sum_{l\le\min(J,\lceil100B\rceil)}
                            c^0_{\mathrm{column},l}e(lz)\right|\,dz .
$$
Use primes $Y B^{10}<p\le5X$ not dividing $2h$. Delete
those for which any two of the distinct column offsets
$0,h,G,G+h$ are within $B^4$ of each other modulo $p$.
Call the remaining set $\mathcal P$. For $p\in\mathcal P$
let $r_{\alpha,p}$ be the row residue at the hit of
label $\alpha$, and write
$$
      M_p=\frac1p\sum_{a=1}^{p-1}
             \left|\sum_\alpha c_\alpha^0 e(-a r_{\alpha,p}/p)\right|,
  \qquad y_p=\frac{\ln(p/Y_*)}T.
$$
Define
$$
   Z=T\sum_{p\in\mathcal P}
                  \frac{M_p}{Y_* p}\exp(-2u y_p).
$$
Then uniformly at all trials,
$$
  \boxed{\displaystyle
   \mathcal W(w)=uT+\ln T+\ln(Z/c_*)+1-2u^2+o(1).}              \tag{1}
$$
In particular $Z\asymp_u A/Y_*$ and the term $\ln Z$
is allowed to vary with the physical trial. [Section 6](#6-removing-the-average-over-primes)
evaluates this term using only the small factors in a short
list of slots. The resulting prediction is independent of
the legal step. [Section 7](#7-a-finite-test-for-the-original-signed-gains)
uses deviations on either side to test both signed gains.

## 2. The prime weights

By Profile we have $M_p\asymp A$ throughout $\mathcal P$,
and $Y/B\ll A\ll Y$, $\sum_\alpha|c_\alpha^0|\ll A\ln B$.
The deleted primes above $YB^{10}$ have reciprocal sum
$o(1/T)$ by the product of the $O(B^4)$ shifted
differences, all nonzero by legality.
For $d$ a squarefree product of model primes define
$$
 L(d)=2\ln d-\omega(d)B,\qquad
 s=\frac{uT+\ln T+\ln(Z/c_*)-2u^2}{B}.
$$
The total prime weight satisfies
$$
   W=\sum_{p\in\mathcal P}(M_p/p)e^{-s L(p)}=K(1+o(1)).          \tag{2}
$$
Indeed Mertens gives $\sum_{p\in\mathcal P,1<y_p<2}1/p\gg1/T$
and $\sum_{p\in\mathcal P,l\le y_p<l+1}1/p\ll1/T$ uniformly
for integers $l\ge0$. Thus $Z\asymp A/Y_*$ and $\ln Z=O(\ln B)$.
Replacing $2u$ by $2sT=2u+o(1)$ in the exponential in $Z$
changes it by a relative $o(1)$, by the same bounds on
the tails and $M_p\asymp A$. Consequently
$$
 W=(1+o(1))\,e^{-s(B+2uT)}Y_*Z/T=(1+o(1))c_*m/B.
$$
For the probability law $\mu_p=(M_p/p)e^{-sL(p)}/W$
we have
$$
 \max\mu_p\ll T/(YB^{10}),\quad
 \overline L=\sum_p\mu_p L(p)=B+O(T),\quad
            \sum_p\mu_p(L(p)-B)^2=O(B).                       \tag{3}
$$
These follow from $L(p)=B+2T(u+y_p)$ and the same
exponential bound over the unit intervals in $y_p$.

## 3. Completed terms at small effective denominators

Use the expansion of Wiener §2, retaining the actual drift.
For a squarefree $D\le N$ let $F_D$ be the whole completed
term with this prime set, summed over the possible residues.
Define
$$
 V_p=\begin{cases}
   1+\ln(CY/p),&p\le A,\\
   (A\ln B)/p,&p>A,\ p\notin\mathcal P,\\
   M_p/p,&p\in\mathcal P ,
 \end{cases}
$$
using a fixed $C$ with $CY\ge A$. The bound needed is
$$
         \|F_D\|_A\le e^{o(K)}
                      \prod_{p\mid D}C_1^{\mathbf1_{p\notin\mathcal P}}V_p .
                                                                  \tag{4}
$$
In particular **no fixed constant per prime** in $\mathcal P$
is allowed. We detail the refinement of Profile here.

Work first on the product of the residues modulo $p\mid D$,
and use its Fourier coefficient sum as the algebra norm.
Uniformly allow a complex row parameter within $2N$ of the
interval, since the total drift of the $c_\alpha$ and the
affine constant then costs $O(YNh/X)=o(1)$. For $p\le A$
separate the hit residues of any of the first
$\max(0,\lceil\log_2(Y/p)\rceil)$ slots. On these residues
take the difference at $p$ as two separate terms with the
residue indicator, of cost $O(V_p)$ including all choices.
For the other part set the remaining hit indicators to
zero on these separated residues. This gives the required
difference there since it vanishes when all hits are zero.
All fixed factors from separated choices change the coefficient
vector by $\ll (\sum|c_\alpha^0|)k/P=o(A)$ in absolute sum,
where $k=\omega(D)\le (1+o(1))K$. They are real factors
in $[0,1]$, so the constant phase remains bounded on
the complex parameter domain.

For remaining primes $p\in S$ use the mixed derivative
integral on $0\le x_p\le1$ of $\exp(iG)$, where up to its
constant
$$
            G=\sum_\alpha c_\alpha\prod_{p\in S}
                                (1-x_p I_{p,\alpha}/p).
$$
Here $I_{p,\alpha}$ is the hit indicator or zero as above,
and $c_\alpha$ incorporates any fixed factors. Put $v_p=1$
for $p\le A$ and $v_p=V_p$ otherwise.
For singleton derivatives,
$$
 \|\partial_p G\|\le
   \begin{cases}
      (1+o(1))v_p,&p\in\mathcal P,\\
      C_2 v_p,&p\notin\mathcal P .
   \end{cases}                                                 \tag{5}
$$
For small $p$ this uses the sum $O(p)$ of remaining
coefficients at that prime, and
$\prod_{q\in S}(1+1/q)=1+O(k/P)$. For $\mathcal P$
the term with original coefficients and no other
multipliers has norm $(M_p+O(A\ln B/p))/p$ by Fourier
expansion, including the zero frequency. The other terms
cost $o(A/p)$ as the change of coefficients is $o(A)$
and $k\ln B/P=o(1)$. In the remaining range use the
absolute sum bound on coefficients.

We obtain
$\|\exp(iG)\|\le e^{o(K)}C_3^{|S\setminus\mathcal P|}$.
Indeed along a coordinate path from zero use (5)
for $p\in\mathcal P$ where $v_p=o(1)$. For other $p$
the crude derivative bound can cost more than one
when $A<p<A\ln B$. In this range use instead the same
single-column argument as in Profile without separating
columns. In the sum of the four column polynomials
bound the discrete absolute mean of each by $A+o(A)$
after demodulation, by grid sampling with variation
$O(BY)$ and $p>A\gg Y/B$. Restoring the later slots,
other multipliers and coefficient changes costs $o(A)$.
Thus $\|\partial_pG\|\ll A/p\ll1$ throughout this range.
Subtract the value of $G$ at zero and apply the norm
bound on the exponential series.

Any block $E\subseteq S$ of size $l\ge2$ satisfies
$$
        \|\partial_E G\|\ll
     \frac{\min(Y,\min_{p\in E}p)}{\prod_{p\in E}p}
         \le C_4^l m^{1-l}\prod_{p\in E} v_p .
$$
If the smallest prime is at most $A$, cancel it and use
$\min(p,A)\gg m$ at the others. Otherwise use
$Y/A^2\ll1/m$ and $A\gg m$.
In the mixed derivative of $\exp(iG)$ sum over partitions.
Extract $\prod v_p$ and the constants of (5) at all primes.
Each nonsingleton block of size $l$ then costs at most
$(C_5/m)^{l-1}$. The sum of the partition weights is
at most $(1+C_5 k/m)^k=e^{o(K)}$ by inserting one index
at a time. This proves the product-space version of (4)
after summing over the separated choices.

Cauchy's estimate on radius $N$ gives the same bound for
the integral of the norm of the derivative in $r$.
On the row grid each character restricted to a partial
interval costs $O(\ln N)$ by geometric summation.
Apply partial summation and absorb this factor to prove (4).

For primes outside $\mathcal P$,
$$
        \sum_{p\notin\mathcal P}V_p e^{-sL(p)}=o(K),            \tag{6}
$$
summing only model primes. Indeed for $p\le A$, dyadic
prime counts give $O(A(1+\ln B)P^{-s}/B)$ since
$\ln(Y/A)\le\ln B+O(1)$ and $e^{-sL(p)}\ll P^{-s}$.
For $A<p\le Y B^{10}$ the reciprocal sum is
$O(\ln B/B)$. Above this range use the deleted-prime
count, whose reciprocal cost is $O(m B^4/(Y B^{10}))$.
These suffice since $A P^{-s}\asymp_u m/T$.

Put $H=B^{1/4}$. For completed terms with
$L(D)\le\ln N+KH$ insert the majorant
$e^{s(\ln N+KH-L(D))}$ into (4). Summing over all
squarefree products and using (2),(6), the total norm
is bounded by
$$
         \exp(s\ln N+K+o(K)),                                \tag{7}
$$
since $sH=o(1)$.

## 4. Discarding the larger effective denominators

The stopped sum has norm at most
$N^{(u/2+o(1))/T}$ by Profile. The geometric tail is
negligible. For the remaining completed terms with
$L(D)>\ln N+KH$, group by $k=\omega(D)$ and dyadic
$D\in[D_0,2D_0)$. Write $F$ for one group sum. There are
at most
$$
            D_0\exp(-kB+O(K\ln B))
$$
denominators in the group. Indeed sum $2D_0/D$ over the
group and use $(\sum_{P<p\le N}1/p)^k/k!$, with reciprocal
sum $O(B)$ and $k\le(1+o(1))K$.

At fixed $D$ the sum of absolute coefficient bounds over
all possible residue tuples is at most $(CY)^k/D$
by the derivative estimate of Wiener §5. Each residue
tuple occurs at most $2N/D$ times. Hence
$$
    \sum_r |F(r)|\le
         e^{O(K\ln B)}N e^{-kB}Y^k/D_0.
$$
Furthermore
$$
                  \|F\|_\infty\le e^{O(K)}Y^k/D_0 .
$$
To prove this last assertion at a fixed row, assign each
prime to a hit label as in Smooth Means (7). At each label
there are at most $C'K$ possible primes, by the size of
the physical argument. Thus, with $y_\alpha=\sup|c_\alpha|$
and $j_\alpha$ the assignment counts, we obtain the bound
$$
 \frac{2^k}{D_0}
   \sum_{\sum j_\alpha=k}\prod_\alpha
       \frac{(C'K)^{j_\alpha}}{j_\alpha!}T_{j_\alpha}(y_\alpha)
        =\frac{(2C'K)^k}{D_0 k!} T_k\left(\sum_\alpha y_\alpha\right)
$$
as an upper estimate. This drops all distinctness
requirements between labels and uses the generating
function in Wiener §2. Now $T_k(CY)\le(CY+k)^k$ and
$(C'K)^k/k!\le e^{C'K}$.

By Cauchy and Parseval,
$$
 \begin{aligned}
   \|F\|_A
     &\le \left(\|F\|_\infty\sum_r|F(r)|\right)^{1/2}\\
     &\le\exp\big(kuT-\tfrac12(2\ln D_0-kB-\ln N)
                           +O(K\ln B)\big).
 \end{aligned}
$$
Since $D\le N$ and $L(D)>\ln N+KH$, we have $k\le K$
and $2\ln D_0-kB-\ln N>KH-O(1)$. There are $m^{O(1)}$ groups, so their total contribution
to (7) is negligible.
This proves the upper bound of (1).

## 5. A matching lower bound

Choose $k=\lfloor(\ln N-5KH)/\overline L\rfloor$ using (3),
so $k=K(1+O(1/T))$ and $k\le K$. Use the products of
$k$ distinct primes of $\mathcal P$ with
$$
              \ln N-6KH\le L(D)\le \ln N-4KH.                 \tag{8}
$$
Then
$$
           \sum_{D\ {\rm in}\ (8)}\prod_{p\mid D}\frac{M_p}{p}
                  \ge \exp(s\ln N+K-o(K)).                    \tag{9}
$$
For the proof, sample successively without replacement from
$\mu$ of §2, renormalizing on unused primes at each draw.
The total mass removed at any stage is at most
$K\max\mu_p\ll T K/(YB^{10})=o(B^{-10})$.
By Cauchy and (3), each conditional mean of $L(p)$ differs
from $\overline L$ by $o(1)$, and each conditional variance
is $O(B)$. Subtracting the conditional means gives orthogonal
increments. Since $kB=o((KH)^2)$ and $\overline L=o(KH)$,
Chebyshev gives (8) with probability $1-o(1)$. The
renormalizations cost at most $e^{o(K)}$ cumulatively.
Thus
$$
     \sum_{D\ {\rm in}\ (8)}\prod_{p\mid D}\mu_p
                           \ge \frac{e^{-o(K)}}{k!}.
$$
Multiply by $W^k e^{s(\ln N-6KH)}$, and use
$\ln(W^k/k!)=K+o(K)$ by (2) and Stirling. This proves (9).

At any such $D$, Profile (5) gives a lower bound for
the sum of absolute model coefficients at primitive
numerators, after integration in $r$, of
$$
                    e^{-o(K)}\prod_{p\mid D}(M_p/p).
$$
This is at least $e^{-O(K\ln B)} Y^k/D$. Each individual
model coefficient has modulus at most $(CY)^k/D^2$
by Wiener §5. The row transfer error summed over all
these numerators is bounded above by
$$
                   \frac D N\exp\big(K(uT+O(\ln B))\big)
$$
by the proof of Wiener (4), retaining the first estimate
in its (3). Relative to the lower bound this costs
at most
$$
   \frac{D^2}{N} e^{-kB}\exp(O(K\ln B))=o(1)
$$
since $(K-k)uT=O(K)$ and (8) holds.

For each such $D$ discard reduced fractions within $1/N$
of a reduced fraction with any other denominator $D'$ of
(8). This affects at most $O(DD'/N)$ numerators per pair
as in Wiener §5. Put $D_+=\exp((\ln N+kB-4KH)/2)$.
There are at most $D_+\exp(-kB+O(K\ln B))$ choices of
$D'$ by the count in §4. By the individual coefficient
bound above, the relative loss in absolute model sum
at any $D$ is at most
$$
  \exp(O(K\ln B))\sum_{D'} D'/N
        \le \exp(O(K\ln B))D_+^2 e^{-kB}/N=o(1).
$$
The surviving fractions are separated by $1/N$, as
$D_+\le N$. Thus by Wiener §5 the sum of absolute
row correlations at these fractions is at most
$O(\ln N)\|w\|_A$. Combining with (9) gives
$\ln\|w\|_A\ge s\ln N+K-o(K)$. Together with (7)
this proves (1).

## 6. Removing the average over primes

For the original strict gap the formula simplifies to the
integral of a short polynomial, with **no dependence on the
legal step** in the main term. Use
$$
 P_v(z)=\sum_{1\le l\le\min(J,\lceil100B\rceil)}
           2^{-l}F_P(t+vG+j+l)e(lz),\qquad
 \mathcal A=\int_0^1\int_0^1
              |P_0(z)-(1+G/t)e(y)P_1(z)|\,dz\,dy.
$$
Then
$$
 \boxed{\displaystyle
 \mathcal W(w_J^\nu)=
   \ln(Y/m)+\frac12\ln B+1-2u^2+
       \ln\left(\frac{4|\nu| t}{u c_* X}\mathcal A\right)
                                               +o(1).}         \tag{10}
$$
In this formula $Y=X2^{-j}$ includes all rounding.
By Fourier inversion on the two variables and
Mertens we have $\mathcal A\gg1/B$.

To verify (10), reindex the character sum in $M_p$
by multiplying its numerator by $2h\bmod p$ as in Profile.
The common modulation disappears. Up to a uniform additive
$O(m^{-3}+Nh/X+2^{-100B})$ after division by $2\pi|\nu|Y$,
the function inside the absolute value on the prime grid is,
apart from the fixed sign of $\nu$,
$$
            \frac tX(1-e(hz))
                 (P_0(z)-(1+G/t)e(Gz)P_1(z)).
$$
Indeed the extra Euler factor of the step prime changes
a coefficient by a relative $O(m^{-3})$, all shifts by
$h$ preserve the small factors and the change of physical
prefactors costs $O(Nh/X)$.

There is no nontrivial relation
$$
        a+b'h+cG=0,\qquad |a|,|b'|,|c|\le B^5.
$$
Indeed $\gcd(h,G)$ is divisible by all primes through
$\lfloor\sqrt{\ln\ln X}\rfloor$ by the
[strict pair condition](paired-one.md#1-the-test).
It exceeds $B^5$ for large scales, forcing $a=0$.
Then $p_*\mid h$, $p_*\nmid G$ and $p_*\ge m^3$
force $c=0$, hence also $b'=0$.
Temporarily omit all primes dividing any such nonzero
form. There are $O(m B^{15})$ of them, with reciprocal
sum $o(B^{-C})$ for every fixed $C$ over our range.

Replace $hz,Gz$ in the absolute value by separate circle
variables. The resulting function has uniformly bounded
Lipschitz constant, by geometric decay. Convolve with
Fejér kernels of degree $\lfloor B^5\rfloor$ on all
three variables, with uniform error $O(B^{-5}\ln B)$
by the first absolute moment estimate. On each remaining
prime grid the average after substitution equals the integral
over the three variables for the approximating polynomial,
by absence of any of the indicated congruences. The omitted
zero mode in the grid average costs $O(1/p)$.
Since $\int_0^1|1-e(z)|\,dz=4/\pi$, this gives
$$
          M_p=(1+o(1))\frac{8|\nu| Yt}X\mathcal A .
$$
Finally $T\sum_{p\in\mathcal P}e^{-2u y_p}/p\to1/(2u)$
by Mertens on fixed subintervals of $y_p>0$ and the
exponential tail bound of §2. Thus
$Z=(1+o(1))\,4|\nu|Yt\mathcal A/(u Y_* X)$,
proving (10).

## 7. A finite test for the original signed gains

Set $\nu=1,J=\infty$ in (10), and call the right side
without the error $F(t)$. For any fixed $\epsilon>0$ consider
the finite test
$$
              |\mathcal W(a_j(t,\cdot))-F(t)|>\epsilon .        \tag{11}
$$
This tests the original uninterrupted prefix at $j=L$
when $u=1/4$. Use a start $t$ in the scan at distance
at least $Nh\ln^2 X$ from either end.
For sufficiently large scales, if (11) holds, the weighted
means of both original signed gains at this trial satisfy
$$
        \langle g_i\rangle_\omega
                   \gg (Nh)^{-1} N^{2(F(t)-\epsilon/2)/B},
                             \qquad i=0,1.                    \tag{12}
$$
Use the normalized version of [Weighted §8](paired-intact-weighted.md#8-a-larger-coefficient-from-the-signed-transfer)
with common finite weight and taper centered on the interval
$[t-2Nh,t+2Nh]$. In particular a violation (11) at unbounded
scales would give strict gains even if the violation came
from a Fourier norm smaller than predicted. We have no
such unconditional violation.

Indeed write $z_r=e(D_\infty(t+2hr))$ and
$V_0(t)=1-|\mathbb E_r z_r|^2$. Put $M=N^{(F(t)-\epsilon/2)/B}$.
By (10) and (11), for every unit $c$ we have
$$
       \|a_j(t,\cdot)-c w_\infty(t,\cdot)\|_A\ge M
$$
for large scales by the reverse triangle inequality.
Choose $c$ minimizing the row squared error. This error
equals $2(1-|\mathbb E_r z_r|)\le 2V_0(t)$, and is at least
$M^2/N$ by Cauchy and Parseval.

For each translate $t+2hl$, $|l|\le N$, we have
$H_i(t+2hl)\gg V_0(t+2hl)$ by taking the original reference
as center, using $1-\cos(2\pi x)\le2\pi\|x\|$ and
$1-|v|^2\le2(1-\Re v)$ for $|v|\le1$.
Moreover
$$
             \sum_{|l|\le N}V_0(t+2hl)\gg N V_0(t).
$$
To prove this, write each variance as half the mean of
$|z_r-z_s|^2$ over pairs in its translated window.
Every original pair with $|r-s|\le3N/4$ remains in at least
$N/4$ translated windows. The sum over these pairs controls
the whole original sum by the squared triangle inequality
averaged over an intermediate index in the middle third
of the original window. This proves the bound.

The taper therefore gives each $H_i$ total weight
$\gg M^2$ before normalization. The normalized endpoint
error in Weighted is smaller than every power of $X^{-1}$
by the distance hypothesis. The normalizing mass is $O(Nh)$
by summing the two geometric tails. This proves (12).
