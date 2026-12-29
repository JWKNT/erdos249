# Moving a sparse remote discrepancy to the reference

A selection taking a vanishing proportion of the rows at
each start can account for at most **half** the original
discrepancy, up to taper and boundary errors. If the rows
are also sparse at each remote endpoint, the proportion
is negligible. This holds even for selections made after
seeing all the phases. We also transfer discrepancy on
the selected rows to large **intact** signed gains.

## 1. The two row proportions

Use [Charge §1](paired-intact-charge.md) with its central
plateau, legal step $h$, $N=\lfloor X^{.8}\rfloor$,
$T=Nh$, and either reference $i=0,1$. Write
$$
   x=t+2rh,\quad s=x-ih,\qquad f(t)=D_\infty(t)\bmod1,
   \qquad Y_i(t,r)=f(x)-f(t+ih)=A_i(t,r)-U_i(t,r)\bmod1.
$$
The row mean uses all $N\le r<2N$ of the original odd
pairing. An overline averages over the consecutive scan
$I$ with normalized taper $\lambda(t)$ and, for functions
of $(t,r)$, over rows as well. Put
$$
   H_i(t)=\mathbb E_r\|Y_i(t,r)\|,\qquad
   g_i(t)=\mathbb E_r(c(U_i)-c(A_i)),\qquad c(u)=\cos(2\pi u).
$$
Here $\|\cdot\|$ is distance to the nearest integer.
For any $0\le w(t,r)\le1$, extended by zero off the scan, put
$$
 p=\sup_t\mathbb E_r w(t,r),\quad
 q=\sup_x\mathbb E_r w(x-2rh,r),\qquad
 E_i(w)=\overline{w(t,r)\|Y_i(t,r)\|}.
$$
Thus $p$ holds the original start fixed and $q$ holds
the remote site fixed. Write $C\ge1$ for the taper
constant, $\mathcal B=T e^{-R_0/(CT)}/\sum_I\lambda$
for the boundary cost of Charge, and $b=e^{4/C}$. Then
$$
 \boxed{\displaystyle
    E_i(w)\le\left(\frac{bq}{1+bq}+O(p)\right)\bar H_i
                                +O(p\mathcal B).}                \tag{1}
$$
The constants are absolute. Since $q\le1$, taking $C=m$,
the bit length of $X$, gives coefficient $1/2+o(1)$ for
$p=o(1)$, with boundary cost below every inverse power of
$X$. With uniform scan weights and $w$ supported at least
$10T$ from the ends one may take $b=1$ and omit the
boundary term.

For example, take any sublist of the remote occurrences
of one genuine divisor index $d=X^{1/2+o(1)}$ through all
the original slots. Each slot has row probability at most
$1/N+(2h,d)/d$, by counting solutions to the divisibility
congruence. Thus $p\le X^{-1/2+.1/\ln2+o(1)}$, even
without requiring the complementary quotient to be rough.
The half bound applies also to the union of $X^{.35}$
such indices. If in addition a reference occurrence of
one prescribed index of that size is required, the same
one-index estimate holds for $q$ on reversing the row
progression. For such a simultaneous pair, (1) bounds
$E_i(w)$ by $X^{-1/2+.1/\ln2+o(1)}(\bar H_i+\mathcal B)$.


## 2. Reversing the comparison

Write $B_i(t)=N^{-1}\sum_{k=0}^{8N}H_i(t+kh)$,
extending $H_i$ by zero off $I$. Thus $\bar B_i\ll\bar H_i$
since shifts by at most $8T$ change the taper by a bounded
factor. For $t$ at least $9T$ from the ends and **each**
fixed row $r$ we claim
$$
          \mathbb E_a\|Y_i(s,a)+Y_i(t,r)\|
                       \ll H_i(t)+B_i(t).                        \tag{2}
$$
Here $a$ runs over the original row interval independently.

Indeed put $z_{r,a}=f(t+(2r+2a-i)h)$ and $y=f(t+ih)$.
Then the left side is $\mathbb E_a\|z_{r,a}-y\|$. Inserting
$f(t+2ah)$ gives
$$
 \mathbb E_{r,a}\|z_{r,a}-y\|
          \le H_i(t)+\mathbb E_a H_i(t+(2a-i)h).
$$
At fixed $r$ this still bounds the mean over the middle
half of the rows $a$, up to a constant factor. Indeed
the full average gives each such sum $r+a$ probability
$\gg 1/N$. To reach every $a$, compare with a row $a'$
in the middle half. The two remote samples at starts
$s+(2a-i)h$ and $s+(2a'-i)h$ overlap in at least $N/5$
entries. Their reference values are $z_{r,a},z_{r,a'}$,
respectively. Averaging the triangle inequality through
the common entries gives
$$
    \|z_{r,a}-z_{r,a'}\|\le
          5\big(H_i(s+(2a-i)h)+H_i(s+(2a'-i)h)\big).
$$
The mean of this bound is $O(B_i(t))$, proving (2).

In particular, restricting the new sample to the complement
with weight $1-w(s,a)$,
$$
 (1-p)\|Y_i(t,r)\|\le
   \mathbb E_a(1-w(s,a))\|Y_i(s,a)\|+O(H_i(t)+B_i(t)).
$$
Multiply by $w(t,r)$ and average. The error costs
$O(p\bar H_i)$ and the discarded ends cost $O(p\mathcal B)$.
Reverse the translations $t\mapsto s$ on the first term.
The multiplier at $s$ is at most
$b\mathbb E_r w(s-(2r-i)h,r)\le bq$. Thus
$$
       (1-p)E_i(w)\le bq(\bar H_i-E_i(w))
                            +O(p\bar H_i+p\mathcal B).
$$
Use $pE_i(w)\le p\bar H_i$ to obtain (1).
The same proof gives the uniform interior variant.


## 3. Large signed gains near the marked references

Write $\rho=e^{-1/(8\ln2)}$ and keep just the starts with
large gain as detected by the two original finite lists,
$$
 F_i(v)=g_i(v)\mathbf1_{\{\rho-\mathbb E_a c(A_i(v,a))>.8\}},
                       \qquad F_i(v)=0\quad(v\notin I).
$$
Then $F_i\ge0$ for large scales, and
$$
 \boxed{\displaystyle
   \overline{w(t,r)\sum_{j=0}^T 2^{-j}F_i(s+j)}
     \ge (4\rho-o(1))E_i(w)
                -O(p\bar H_i+p\mathcal B).}       \tag{3}
$$
In fact by [Poisson (1)](paired-poisson.md) and the
reference tail bound, $\mathbb E_a e(U_i(v,a))=\rho+o(1)$
uniformly, with $e(u)=\exp(2\pi\mathrm i u)$. In
$\Re\mathbb E_a e(U_i(s,a))(1-e(Y_i(s,a)))$ replace
$Y_i(s,a)$ by $-Y_i(t,r)$ using (2). This gives
$$
      g_i(s)=\rho(1-c(Y_i(t,r)))+
           O\big(o(1)\|Y_i(t,r)\|+H_i(t)+B_i(t)\big).
$$
When $\|Y_i(t,r)\|\ge1/4$, the cosine loss is at least
one. Since $\rho>.8$, if the threshold in $F_i$ fails,
$H_i(t)+B_i(t)$ must be bounded below by a fixed positive
constant. Consequently
$$
 F_i(s)\ge(\rho-o(1))(1-c(Y_i(t,r)))
             \mathbf1_{\{\|Y_i(t,r)\|\ge1/4\}}
                         -O(H_i(t)+B_i(t)).
$$
For any turn $u$ one has
$$
   (1-c(u))\mathbf1_{\{\|u\|\ge1/4\}}+2\|2u\|\ge4\|u\|.
$$
Below $1/4$ this is equality. For $1/4\le a=\|u\|\le1/2$
use $3-c(a)\ge8a$ by equality at $1/2$ and $2\pi<8$.
Iterate through $T$ advances, using that $Y_i(t,r)$
doubles modulo one on advancing $t$ by one. The omitted
remainder is $O(2^{-T})$. Multiply by $w$ and average as
in §2, discarding the starts within $10T$ of the ends.
For $0\le j\le T$ the shifts by $j$ increase the taper
by at most $e^{1/C}$, and
$2^{-T}\bar w\le p\mathcal B$, proving (3).


## 4. A common weight

Take the fixed $C$ sufficiently large and $p=o(1)$. Put
$[F]_\omega=\overline{\omega F}/\bar\omega$ and let
$1\le\omega_0\le K_0$ be the common weight from
[Four Advances §1](paired-intact-four-advances.md).
For each fixed $K>0$ there is one weight $1\le\Omega\ll_K1$
for both references satisfying
$$
 \boxed{\displaystyle
   [g_i]_\Omega\ge 2.56\bar H_i+K E_i(w)-O_K(\mathcal B).}       \tag{4}
$$
Only $w$, the finite lists and taper are used. Moreover,
for every turn change $Z(t,r)$ vanishing modulo one off
$w=1$, put
$$
  g_i^Z=\mathbb E_r(c(U_i)-c(A_i-Z)),\qquad
  J_i=\mathbb E_r(c(U_i)-c(U_i-Z)).
$$
Simultaneously for all such changes the same weight gives
$$
 [g_i^Z]_\Omega\ge 2.56\bar H_i+[J_i]_{\omega_0}
                   +K E_i(w)-O_K(p\bar w+\mathcal B).          \tag{5}
$$

Extend the exponential taper to all integers. For each $i$
use the weight
$$
   \chi_i(v)=\mathbb E_r\sum_{j=0}^T
      2^{-j}\frac{\lambda(t)}{\lambda(v)}w(t,r),
                         \qquad t=v-(2r-i)h-j.
$$
Thus $0\le\chi_i\le2e^{5/C}$ and $\bar\chi_i\le2\bar w$.
For all integers $y$ we have $\mathbb E_a\chi_i(y+2ah)\ll p$.
Indeed for each $j$ bound the taper ratio and group the
double sum by $a-r$. This gives fewer than $2N$ sums each
of total weight at most $Np$. Consequently
$\overline{\chi_i B_k}\ll p\bar H_k$ for either $k$, by
reversing the translates in $B_k$ and summing the weights
in a bounded number of blocks of step $2h$ and length
at most $N$.

For $v$ at least $9T$ from the ends we also have
$$
   g_i(v)\ge -o(1)H_i(v)-O(B_i(v)).
$$
In fact $\mathbb E_{a,a'}\|f(v+2ah)-f(v+2a'h)\|\ll B_i(v)$
by the same overlap argument as in §2, comparing both
rows with a middle row. Thus we may replace $Y_i(v,a)$
by an independent row $Y_i(v,a')$ in the formula for
$g_i$ of §3 at this cost. The independent expression
is $\rho\,\mathbb E_a(1-c(Y_i(v,a)))+o(1)H_i(v)$.

It follows, using (3) after reversing translations, that
$$
 \begin{aligned}
 \overline{(\chi_0+\chi_1)g_i}
  &\ge\overline{\chi_i F_i}-o(\bar H_i)-O(p\bar H_i+\mathcal B)\\
  &\ge(4\rho-o(1))E_i(w)-o(\bar H_i)-O(\mathcal B).
 \end{aligned}
$$
Use $\Omega=\omega_0+A(\chi_0+\chi_1)$ with a fixed $A$
large enough that $4\rho A-4\pi K_0>(K_0+1)K$.
Four Advances gives $[g_i]_{\omega_0}\ge
2.57\bar H_i-O(\mathcal B)$. Since
$\bar\Omega=\bar\omega_0+O_A(\bar w)$ and $\bar w\le p$,
this proves (4).

For (5), the base weight incurs error at most
$4\pi K_0 E_i(w)$ in unnormalized mean when replacing
$g_i^Z-g_i$ by $J_i$, by the cosine Lipschitz bound.
On the added weight the entire change costs
$O_A(p\bar w)$ since $|g_i^Z-g_i|\le2p$. The change in
normalization of the $J_i$ term also costs $O_A(p\bar w)$
since $|J_i|\le2p$. The choice of $A$ now gives (5).

The intact bound (4) permits vanishing discrepancy. These
transfers do not establish irrationality.
