# Two-prime loops at every large scale with a prescribed midpoint

Use $a_n=\varphi(n)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod2^m$.
The [two-prime experiment](two-prime-loops.md) asks for one
translated pair with a nonzero weight modulo three and a path
back along edges whose half-totients are divisible by three.
Here we prove existence with a **one-edge return** and a larger
real error. We can prescribe the output bit and choose the signs of
the real difference and the integer sum independently.

## 1. Result and the remaining gap

Fix $0<\lambda<1/12$ and $\eta>0$. There is $c>0$ such that,
for every sufficiently large $X$ and
$$
       1\le m\le d=\lfloor c\sqrt{\ln X}\rfloor,\qquad
       \delta=2^{-d},
$$
there are at least $X^{1-\eta}$ **disjoint** choices of
prime pairs $p,q$ with all the following properties.
Each pair uses four indices $p-1,p+1,q-2,q$ in $[2.4X,2.7X]$.

* $p<q$, both primes are $2\bmod3$ and
  $3\mid a_{p+1}$ and $3\mid a_{q-1}$.
* The two starting labels satisfy $A_d(p-1)=A_d(q-2)=0$.
  The return labels are $A_d(p+1)=0$ and $A_d(q)=2^{m-1}$.
* Both $s_{p-1}-s_{q-2}$ and $s_{p+1}-s_q$ have the same
  prescribed strict sign, with absolute values below $X\delta$.
* The integer
  $$
       W=2a_p+a_{p+1}-2a_{q-1}-a_q                            \tag{1}
  $$
  has either prescribed strict sign independently of the real
  differences, and $|W|\asymp X^{1-\lambda}$.

Indeed the edge from $p+1$ to $q$ is the translate by two
of the pair $p-1,q-2$. Its prime offsets are one and two.
The return is the shift-zero edge from $q$ to $p+1$. For
$k=m-1$ both pairs agree at precision $k$, and the sum is
$$
 \begin{aligned}
       W&=4(s_{p-1}-s_{q-2})-(s_{p+1}-s_q),\\
       W&\equiv 2\pmod3,\qquad W\equiv-2^{m-1}\pmod{2^d}.
 \end{aligned}                                                   \tag{2}
$$
Thus $v_2(W)=m-1$, and the return pair gives the exact
midpoint at $m$ with coefficients $+1,-1$.
At $\gg X/\ln X$ legal depths $K\in[X,1.05X]$ the current
pairing $a_{p+1-K}-a_{q-K}$ is odd by
[the two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
One can require a **common depth** for the stated number of
disjoint pairs.

The power saving in (1) is for the **integer sum**. The real
bound $X2^{-d}$ is still much larger than $2^m$.
In fact (2) forces the larger of the two absolute differences
to be at least $2^{m-1}/5$ for any loop of this shape. Thus
the construction proves an infinite family with the arithmetic
pattern, without establishing the small-error condition for
irrationality.

## 2. Two independent prime samples

Write $L=\ln X$. Choose a fixed integer $P_0\ge103$ so large that
$$
    \gamma_+=\prod_{r\le P_0}(1-1/r)<0.12,\qquad
    \gamma_-=\tfrac12(1-1/103),
$$
where products over $r$ are over primes. The first choice is
possible by divergence of the sum of prime reciprocals.
Use two samples, indexed by $b=1,-1$. Denote their prime
variable by $z$ and their tail endpoint by $z+h$, where
$h=1$ for $b=1$ and $h=0$ for $b=-1$.

| Sample | $z$ | Residue modulo $2^{d+1}$ | Residues at odd primes $r\le P_0$ |
|---|---|---|---|
| $b=1$ | $p$ | $1$ | $-1$ at all |
| $b=-1$ | $q$ | $1+2^m$ | $-1$ except $1$ at $103$ |

Each $z+b$ therefore has a fixed set of prime divisors
through $P_0$ with Euler product $\gamma_b$, using subscripts
$+,-$ for the two samples. The factor $7\mid p+1$ and the
factor $103\mid q-1$ give the required divisibility by three.

For every nonzero integer $i$ with $|i|\le d+1$ choose a
different auxiliary prime $r_i$ and impose
$$
  2^{80d}<r_i\le 2^{80d+1},\qquad
  r_i\equiv1\bmod2^{d+1},\qquad z\equiv-i\bmod r_i.             \tag{3}
$$
Section 4 chooses these primes independently of the centers of
the two sampling intervals. They force $2^d\mid a_{z+i}$
by multiplicativity and hence all the claimed labels. Call
the combined modulus $D$ and prescribe no further factors
of $z+b$ up to $X^\lambda$. More precisely require
$$
     r\mid z+b,\quad P_0<r<X^\lambda
                 \quad\Longrightarrow\quad r=r_b .             \tag{4}
$$
For large $X$ no other auxiliary prime can divide $z+b$.
There are $O_\lambda(1)$ remaining prime factors, so
$$
     a_{z+b}=\tfrac12 z\,\gamma'_b+O_\lambda(X^{1-\lambda}),
                   \qquad \gamma'_b=\gamma_b(1-1/r_b).
$$
The constants are uniform. Keeping the auxiliary factor in
$\gamma'_b$ matters for the power saving.

We prove the following sampling assertion in Sections 4–6.
It holds uniformly for intervals
$[Xv,X(v+\tau)]\subset[2.4X,2.7X]$ with $\tau=X^{-\lambda}$.
There is a fixed $\rho_*>0$ such that for any fixed compact
subinterval of $(0,\rho_*)$ and any $\rho$ in that subinterval,
at least $X^{1-\lambda-\eta}$ primes in the interval meet the
conditions of this section and satisfy
$$
             |2s_{z+h}/(z+h)-\rho|<\delta/100 .                 \tag{5}
$$
Here $c$ can be reduced in terms of $\lambda,\eta$.

## 3. Setting the two signs

Set $U=1+\gamma'_+/2$ and $V=1/2+\gamma'_-$. By (1),
$$
                    W=Up-Vq+O_\lambda(X^{1-\lambda}).
$$
Let $\sigma,\xi\in\{-1,1\}$ be the desired signs of $W$ and
the tail differences, respectively. Use left endpoints satisfying
$$
         2.45\le v_p\le2.455,\qquad v_q=(Uv_p-\sigma C\tau)/V ,
$$
where $C$ is fixed sufficiently large compared with the uniform
error constant and $U+V$. Then $\sigma W\asymp X\tau$.
The limiting ratio $U/V$ is strictly between $206/205$ and $1.066$,
so these intervals are separated and inside the required range
with room for the shifts.

Fix $0<\rho_0<\rho_*/2$ and apply (5) with
$$
       \rho_p=\rho_0+\xi\delta/4,\qquad
       \rho_q=v_p\rho_0/v_q.
$$
Both targets stay in a compact subinterval of $(0,\rho_*)$.
Since $\tau=o(\delta)$ this gives
$$
          X\delta/5<\xi(s_{p+1}-s_q)<X\delta/2 .
$$
Equation (2) gives the other sign and bound as well.
Every combination of primes from the two samples works.
Matching the two lists without repetition gives disjoint
quadruples since the intervals are separated and
two different primes within a sample are congruent modulo three,
so they cannot differ by two. Moreover, use a grid of $v_p$
with spacing $2\tau$ in the indicated range. The corresponding
$v_q$ have spacing greater than $2\tau$, and the entire $q$
range lies above the entire $p$ range. Thus we can combine
$\gg X^\lambda$ disjoint samples. Using (5) with $\eta/2$
in place of $\eta$ gives $\gg X^{1-\eta/2}$ disjoint pairs.
Each admits $\gg X/L$ legal depths of odd pairing. Averaging
over the depths gives $\gg X^{1-\eta/2}/L\ge X^{1-\eta}$
pairs at one depth for sufficiently large $X$.

## 4. Prime estimates uniform in the interval

Here are details of (5). We combine the
[short-interval argument](fixed-unit.md#7-shorter-intervals-of-centers),
[auxiliary primes](gap-two-labels.md#1-choosing-auxiliary-primes-with-small-total-character-sums)
and [roughness sieve](rough-transfer.md#5-sieving-the-remaining-primes).
We specify the uniformities because the choice of interval
in Section 3 depends on the auxiliary primes.

Choose constants $s>2$, $\nu>s\lambda$ and $\epsilon>0$ with
$$
           (12/5+\epsilon)(2\nu+\lambda+\epsilon)<1,
           \qquad s\lambda+2\epsilon<\nu .
$$
This is possible since $5\lambda<5/12$. Put $Q=X^\nu$,
$H=X^{\lambda+\epsilon}$. Let $\psi$ be fixed, smooth,
nonnegative, supported inside $(0,1)$ and of integral one. Use
$$
 \mathcal P_v(F)=\frac1X\sum_{z\ {\rm prime}}
       (\ln z)\tau^{-1}\psi((z/X-v)/\tau)F(z).
$$
For each primitive character $\chi$ of conductor $f\le Q$ let
$B_\chi=\sup_v|\mathcal P_v(\chi)-\mathbf1_{f=1}|$. Then
$$
   \sum_{f\le Q}\sum_{\chi\bmod f}^{*} B_\chi\ll 1,\qquad
   \sum_{f\mid 2^{d+1}a}\sum_{\chi\bmod f}^{*} B_\chi=o_a(1)
                 \quad(a\ge1\text{ fixed}).                     \tag{6}
$$

For clarity, in the [smoothed explicit formula](prime-transfer.md#1-a-summable-estimate-for-primitive-twists)
the Mellin transforms throughout a fixed vertical strip are
bounded by $C_j(1+\tau |t|)^{-j}$ for any fixed $j$, uniformly
in $v$ by integration by parts. The pole term is independent
of $v$. The prime-power, contour, origin and low-real-part
errors of [the interval proof](fixed-unit.md#7-shorter-intervals-of-centers)
sum to $O(Q^2X^{-1/2}\tau^{-1}L^2)=o(1)$. The tail above
height $H$ costs $O_j(Q^2 HL(\tau H)^{-j})=o(1)$ for large $j$.
All these are sums of individual bounds uniform in $v$.
For the remaining zeros use
[Klurman, Mangerel and Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17).
The group $i\le (1-\Re\rho)L<i+1$ above real part $1/2$
has at most $O(\exp((12/5+\epsilon)(2\nu+\lambda+\epsilon)(i+1)))$
zeros in total, using the cutoff $1/2$ if necessary.
Each contributes $O(e^{-i})$ uniformly in $v$.
This proves summability even with the supremum **inside**.

For the second sum of (6), $\ln f=O_a(\sqrt L)$.
The [zero-free region in Thorner and Zaman (2.4)](https://arxiv.org/html/2108.10878v2)
gives $(1-\Re\rho)L\to\infty$ uniformly through height $H$,
apart from a possible real exceptional zero. All possible
primitive real conductors here divide $8a$, so that finite set
cannot supply zeros approaching one. Thus only a vanishing tail
of the convergent sum contributes.

As a result $\sum_r\sum_{r\mid f,\ f\le Q}\sum_\chi^*B_\chi\ll L$
over primes $r$. Choose the auxiliary primes in (3) so that
each inner sum for $r=r_i$ is at most $2^{-30d}$. Indeed
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
for the power-of-two modulus gives $\gg2^{79d}/d$ candidates,
as in the [auxiliary prime calculation](gap-two-labels.md#1-choosing-auxiliary-primes-with-small-total-character-sums).
At most $O(L2^{30d})$ are lost by (6).
This choice works for every $v$, and
$\ln D=O(d^2)$. Take $c$ small enough that
$D\le X^{\min(\epsilon,\eta/3)}$.

## 5. The tail distribution before the last sieve

Let $J=32d$, $Y=2^{32d}$, $T=2^{2d}$. Restrict first to
the class modulo $D$ with weight $I_D=\varphi(D)$ on it
and zero elsewhere. Let $I$ indicate that $z\ne-b\bmod r$
for $P_0<r\le Y$. None of the auxiliary primes lies here.
Under independent uniform unit residues at these primes,
$$
          \omega=\mathbb E I=\prod_{P_0<r\le Y}(1-1/(r-1))
                                 \asymp1/\ln Y .
$$
Write $\mathbb E$ for this uniform model, retaining the fixed
small residues from Section 2. Define
$$
   V^{(0)}=\sum_{j=1}^J 2^{-j}
       \prod_{\substack{r\le Y\\ z+h+j\equiv0\bmod r}}(1-1/r).
$$
On actual primes this differs from $2s_{z+h}/(z+h)$ by
$O(1/X+2^{-J}+L/Y)=o(\delta)$ by counting factors.
Let $V_\infty$ be the infinite version in the model where each
prime above $P_0$ independently avoids $0,-b$ in the variable
$z$. Its products are positive almost surely since each hit
has probability at most $1/(r-2)$.

For any function $|G|\le1$ of the records up to $Y$ we use
the [record comparison](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient).
The records include the forbidden class and all the tail hit
classes $-h-j$, with the full residues at the small primes
as in that comparison. Fixed small residues are substituted
in advance. There are polynomials $P_G,B_G$ on the remaining
unit group with
$$
        |G-P_G|\le B_G,\qquad \mathbb E B_G\ll e^{-2J},
            \qquad \text{conductors}\le\exp(O(J\ln Y))
                                                   \le X^\epsilon .
$$
The final inequality holds by decreasing $c$.
Multiplication by $I_D$ on the coprime modulus preserves
the maximum Fourier coefficient and increases the conductor
bound by at most $D$. Thus (6) gives
$$
   |\mathcal P_v(I_D G)|\ll e^{-2J}
                          +\max_\chi|\mathbb E G\overline\chi|.   \tag{7}
$$
Indeed each primitive character lifts uniquely to the combined
modulus if it occurs, and the sample primes divide none of it.
Every coefficient of the error polynomial is bounded by its mean.

We need the bounds, with $e(u)=\exp(2\pi i u)$,
$$
 \begin{aligned}
 \omega^{-1}|\mathcal P_v(I_D I e(t V^{(0)}))|
                   &\ll (1+|t|)^{-4} && (|t|\le T),\\
 \omega^{-1}\mathcal P_v(I_D I e(t V^{(0)}))
                   &\longrightarrow\mathbb E e(t V_\infty)
                                      && (t\text{ fixed}).
 \end{aligned}                                                     \tag{8}
$$
For the first use (7) and
[the uniform twist proof](rough-transfer.md#2-a-uniform-twist-bound).
Here are the checks for the shifted version. For large $|t|$
the inner cutoffs $\lceil12\log_2|t|\rceil,|t|^{12}$ fit
inside $J,Y$. At a marking prime $|t|^\alpha<r\le |t|^{1/2}$
all inner hit classes are distinct units different from $-b$,
since $h+j\ne b$ for both samples. A hit still has conditional
probability $1/(r-2)$. A nontrivial character sums over blank
residues with modulus bounded by one plus the inner shift count.
The restoration of a marked hit at $j$ changes just the
$j$-th product, with phase $-t2^{-j}F_j^{\rm rest}/r$,
where $F_j^{\rm rest}$ is that product before restoration.
These are exactly the local conditions and weights in the
cited proof. Its bound is $O(\omega(1+|t|)^{-4})$ before
division by $\omega$, and $e^{-2J}/\omega=o(T^{-4})$.

For the second assertion first replace the exponential by a
bounded function $F$ of finitely many residues, $|F|\le1$.
Use the polynomial approximation to $IF$ and expand after
multiplying by $I_D$. All coefficients are $O(\omega)$.
The nonprincipal twists whose primitive conductor contains
an auxiliary prime contribute $O(\omega d2^{-30d})$ by (3)
and the choice after (6). Take $R_0$ fixed beyond $P_0$ and
the primes in $F$. For a twist nontrivial at some
$R_0<r\le Y$ the coefficient is
$O(\omega/R_0+e^{-2J})$ since the conditional local mean of
that character has modulus $1/(r-2)$. Their total contribution
obeys this same bound by (6). The remaining nonprincipal
twists have conductor dividing $2^{d+1}$ times a fixed number
and thus contribute $o_{R_0}(\omega)$ in total by (6).
The principal term after normalization tends to the expectation
in the infinite model. The error polynomial costs
$O(e^{-2J}/\omega)$ after normalization. Let $R_0$ tend to infinity.

Truncating the tail at fixed $N$ shifts and primes through
a fixed $R_0>P_0$ costs $O(2^{-N}+1/R_0)$ in model mean
absolute error. By (7) applied to $I$ times this bounded
nonnegative error between truncations, the same estimate
holds on the normalized prime sample up to $O(e^{-2J}/\omega)$.
Thus (8) follows uniformly in $v,m$.

The limiting density $g_b$ is continuous and positive on a
common interval $(0,\rho_*)$ by
[the density argument](rough-transfer.md#3-positivity-on-the-full-open-interval).
Indeed the twist bound gives continuity. In either sample
the essential supremum is positive. For any smaller positive
target, scale the first $N$ products by a common multiplier
in $[0,1]$ with $2^{-N}$ below the target. The crossing and
averaging argument in that proof gives some interior multiplier
with positive density there. It is approximated by prescribing
$z=-h-j\bmod r$ on a separate interval of large primes
for each $j\le N$. These classes are allowed since $h+j\ne b$.
The uniform density bound and convergence follow from the
same marking calculation excluding those intervals and the
first $N$ shifts. Take $\rho_*$ below both essential suprema.

Take a smooth nonzero $0\le f\le1$ supported in
$(-1/200,1/200)$ and put $G=I f((V^{(0)}-\rho)/\delta)$.
Fourier inversion with (8) gives
$$
       \mathcal P_v(I_D G)
           =\omega\delta\left(g_b(\rho)\int f+o(1)\right)
           \gg\omega\delta .                                    \tag{9}
$$
Indeed the normalized integral has factor
$\widehat f(\delta t)e(-t\rho)$ against the transform in (8).
The part through $T$ converges by dominated convergence,
uniformly in $\rho$ by bounding the absolute integral of
the error. Beyond $T$ the cost is
$O(\delta^{-1}(\delta T)^{-3})=o(1)$ by the mass bound at
$t=0$. Positivity is uniform on the indicated compact set.
A positive weight gives (5) by the truncation error.

## 6. Removal of the other prime factors

For squarefree $l\le X^{s\lambda}$ supported on primes
$Y<r<X^\lambda$ coprime to $D$ put
$$
           \mathcal P_{v,l}(F)=\mathcal P_v(F\mathbf1_{z=-b\bmod l}).
$$
For $P=P_G$ or $B_G$ the character expansion gives
$$
     \sum_l\left|\mathcal P_{v,l}(I_D P)
             -\frac{\mathcal P_v(I_D P)}{\varphi(l)}\right|
                      \ll L/\sqrt Y .                            \tag{10}
$$
In detail, coefficients of $I_D P$ are bounded by two and
conductors by $X^{2\epsilon}$. The principal character modulo
$l$ supplies the main term. Every other character there has
primitive conductor $g\mid l$ with $g>Y$. After multiplication
the conductor is at most $X^{2\epsilon+s\lambda}\le Q$.
Each primitive product determines its two primitive factors
uniquely by the disjoint prime supports. The total coefficient
weight of that product across the sum over $l$ is at most
$$
          2\sum_{l\le X^{s\lambda},\ g\mid l}1/\varphi(l)
                        \ll L/\varphi(g)\ll L/\sqrt Y
$$
by the [progression sum estimate](rough-transfer.md#5-sieving-the-remaining-primes).
Thus (6) proves (10).

Using $\mathcal P_v(I_D B_G)\ll e^{-2J}$, the same left side
with $G$ in place of $P$ is
$$
          O(L/\sqrt Y+Le^{-2J})=o(\delta/L).
$$
Apply the [lower linear sieve, Theorem 2 and (13)](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)
to these nonnegative weights with level $X^{s\lambda}$.
At the remaining primes the local density is $1/(r-1)$.
Their product of survival factors is
$\asymp\ln Y/\ln(X^\lambda)$ by Mertens' theorem, since
omitting the auxiliary primes changes it by a factor $1+o(1)$.
To implement the cited formulation with a density at **every**
prime, give each omitted prime $r<X^\lambda$ an independent
artificial exclusion of probability $1/r$. This is a finite
product space. Split each weight among copies indexed by the
auxiliary outcomes, and number the copies by distinct integers.
For $l$ from the original sieve and $j$ supported on the
omitted primes, the remainder at $lj$ equals the original
remainder at $l$ divided by $j$. Summing the extra factors
costs $O(\ln Y)$ by Mertens' theorem, since the omitted
primes above $Y$ are auxiliary primes. The artificial survival
factor is $\asymp1/\ln Y$. Even after dividing by this factor
the error $O((\ln Y)^2(L/\sqrt Y+Le^{-2J}))$ is $o(\delta/L)$.
Since $s>2$ gives a positive lower sieve function, (9) now
leaves actual mass $\gg\delta/L$. Each prime has weight at most
$O(\varphi(D)L/(X\tau))$. The count is therefore
$$
             \gg \frac{X\tau\delta}{\varphi(D)L^2}
                         \ge X^{1-\lambda-\eta}
$$
for sufficiently large $X$ after absorbing the implied constant.
This proves the sampling assertion with (4) and completes
the construction.
