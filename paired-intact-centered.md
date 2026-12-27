# More prescribed-row starts by centering the omitted angles

In [Programmed](paired-intact-programmed.md) we choose primes
that divide particular inputs just beyond the observed lists.
A prime assigned to one column can also divide inputs in other
columns. We allow these additional contributions to have a large
mean, compute that mean before choosing any angles, and subtract
it from the targets. Two ingredients make this possible.
Each desired angle has a random real lift of mean one. We then
arrange the prime assignments so only a bounded multiple of the
number of columns requires independent rounding.

## 1. The improved counts

Use the strict pairs, cells, test and prescriptions in
[Programmed §1](paired-intact-programmed.md#1-the-count).
Recall that $X$ is the first integer scale of a cell, $x$ is any
scale in that cell and
$$
 \begin{gathered}
   m=\lfloor\log_2 x\rfloor+1,\qquad B=\ln m,\qquad
   Z=m\exp(\sqrt B/4),\qquad P=m/10,\\
   H=2\prod_{q\le P}q,\qquad M=m^3,\qquad
   T=MH\lfloor X^{.8}\rfloor,\qquad
   I=[2.56X,2.63X]\cap\mathbb Z,\\
   N=\lfloor x^{.8}\rfloor,\qquad R=2N-1,\qquad
   L=\lfloor\log_2(x/Z)\rfloor,\qquad
   d=\lceil\log_2N\rceil .
 \end{gathered}
$$
Products indexed by $q$ are over primes. For a pair with
gap $F$ the legal step primes are $p\in[M,2M]$ with
$p\nmid F+j$ for $|j|\le3m$. Set $h=pH$.
Define
$$
 \boxed{\displaystyle
   n_1=(Z/B)^{2/3},\qquad
   K_1=m^2n_1=\frac{m^{8/3}\exp(\sqrt B/6)}{B^{2/3}},
                      \qquad W_2=\lfloor H/n_1\rfloor .}
$$

**Theorem.** Fix $0<\eta,\delta<1$ and a positive integer
$b_0$. There is $c=c(\eta,\delta,b_0)>0$ such that in
arbitrarily late cells at least a $1-\delta$ proportion of
the retained strict pairs have the following property. For
all but at most an $\eta$ fraction of a pair's legal step
primes, at every scale of the cell and for every prescription
of rows $\mathcal L_p(t)\subset[N,R-1]$ satisfying
$$
       \#\{(t,a):t\in I,\ a\in\mathcal L_p(t),\ t+2ah=z\}
                         \le b_0\qquad(z\in\mathbb Z),
$$
there are at least $cK_1X/T$ starts in $I$ separated by
at least $W_2$ at which both original signed gains satisfy
$$
     g_{i,p}(t)\ge c\left(H_0(t)+H_1(t)+
             \max_{a\in\mathcal L_p(t)}\|Y_{a,0}(t)\|
                       +\|Y_{R,0}(t-d)\|\right),\qquad i=0,1.
                                                               \tag{1}
$$
Use zero for an empty maximum. Allowing prescribed rows
through $R$ at $t$ itself, the same conclusion holds with
count $cK_1$. Both assertions hold for the same pairs and
primes throughout the cell. The starts may depend on the
scale and prescription.

This gains a factor $(Z/B)^{1/6}$ in both counts of
Programmed, reducing the separation by the same factor up
to rounding. Every gain and discrepancy uses the same
unmodified lists as there. The inequalities allow equality
when the discrepancies vanish.

### What remains to prove

Use §§2–4 of Programmed with $n_1,K_1,W_2$ in place of
$n_0,K_0,W_1$. The marked intervals still meet each
residue modulo $H$ in at most one site. Their total length
in the contrary sequence is $o(m^2HX/T)=o(N)$ per prime
since $K_1W_2\le m^2H$. The bound (13) there becomes
$o(K_1)$, with $K_1=o(M/B)$ and $K_1H=o(T)$, as needed
for the earliest vertex in §4. There are $o(K_1)$ boxes
of length $H$ containing an exceptional vertex on the
chosen tile, and $o(m^2H)$ exceptional vertices in total.
After averaging over primes, the two counts on the aligned
nonzero boxes are therefore
$$
         o(K_1m/M)=o(n_1),\qquad o(m^2Hm/M)=o(H).
$$
The covered ordinary offsets still have polynomially many
components. Since $H=\exp((.1+o(1))m)$, take the free
interval there to have length at least $\exp(.099m)$
and let $\mathcal I$ be its first half.

We prove [Programmed (16)](paired-intact-programmed.md#5-choosing-signs-in-the-omitted-sums)
for this larger set of columns. To state precisely what
we need, let $y_*$ be the vertex selected in §4 there and
take any set $\mathcal S$ of $n=o(n_1)$ even indices in
$[-5N,5N]$ with arbitrary real weights $c_i$ such that
$\sum_{i\in\mathcal S}|c_i|=1$. In the rest of this
proof $i,j$ index columns. Write $e(z)=\exp(2\pi\mathrm i z)$,
$\Delta_a f(y)=f(y+a)-f(y)$ and
$$
 \begin{aligned}
    V(z)&=\sum_{\substack{1<d'<z,\ d'\mid z\\(z/d',H)=1}}
                                           \varphi(d'),\\
    D_k(y)&=\sum_{a=1}^k2^{-a}\Delta_h\Delta_F V(y+a),\\
    w_p(y)&=e(D_L(y)-D_\infty(y)).
 \end{aligned}
$$
Using $H$ instead of $\Pi$ in the coprimality test is
equivalent since $H=2\Pi$ and $2\mid\Pi$. We will show
that some $s\in\mathcal I$ satisfies
$$
              \sum_{i\in\mathcal S}c_i
                         \Im w_p(y_*+ih+s)>.5.                \tag{2}
$$
Then §§6–7 of Programmed apply directly. In particular the
number of removed row choices at the last deletion there
is $O(HK_1)=o(N)$, and the overlapping rational approximations
in its endpoint case do not involve the column count.

## 2. The contribution of one assigned prime

Put
$$
        Q=m\sqrt{n_1}=\frac{mZ}{Bn_1},\qquad
        \mathcal Q=\{q\text{ prime}:Q\le q\le2Q\},\qquad
        D'=\lceil B\rceil .
$$
In particular $Q=m^{4/3+o(1)}$, $Z/Q=o(1)$ and
$n Q/Z=o(m/B)$. At an offset $s\in\mathcal I$ the inputs
in column $i$ are $z_{i,u,v,a}+s$ where
$$
        z_{i,u,v,a}=y_*+(i+u)h+vF+L+a,\qquad
                        u,v=0,1,\quad a\ge1 .
$$
Write $\epsilon_{uv}=(-1)^{u+v+1}$ for the sign at this
label in $D_L-D_\infty$. For every $j$ designate
$$
                  z_j=z_{j,1,0,1},\qquad
                  A_j=2^{-L-1}z_j\asymp Z .
$$
Thus the designated sign is positive even for negative
weights. All the labels through $a=3m$ are distinct.
On opposite sides of the gap equality would force
$p\mid F+e$ for $|e|\le3m$. On the same side $h>3m$
and the evenness of $i$ makes $i+u$ determine $i,u$.

We first impose $y_*+s+L+1\equiv1$ modulo the primorial
through $.098m$. Put
$$
    A_{i,u,v,a}=2^{-L-a}z_{i,u,v,a}
           \prod_{\substack{\ell\le .098m\\\ell\mid vF+a}}
                                                  (1-1/\ell)
$$
with $\ell$ prime. This uses all the small factors through
$.098m$ since their product of primes divides $h$.
In particular $A_{j,1,0,1}=A_j$.
Except on the event of a hit at a prime in $(.098m,P]$
these coefficients include the full small-prime product,
with the linear numerator frozen at $s=0$. We bound the
probability of such a hit through $D'$ in §6.

Assigning a prime $q\in\mathcal Q$ to $j$ means requiring
$q\mid z_j+s$. Use the expansion of
$$
 V(z)=zF_P(z)
        \left(1-\prod_{\substack{\ell>P\\\ell\mid z}}(1-1/\ell)\right)
                               -\mathbf1_{(z,H)=1},\qquad
 F_P(z)=\prod_{\substack{\ell\le P\\\ell\mid z}}(1-1/\ell)
$$
from [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation).
The first-order contribution of the assignment in column
$i$ through slot $D'$ is
$\mathbf1_{i=j}A_i/q+f_{ij}(q)$, where
$$
 f_{ij}(q)=
 \sum_{\substack{u,v=0,1,\ 1\le a\le D'\\ z_{i,u,v,a}\ne z_j}}
      \epsilon_{uv}\frac{A_{i,u,v,a}}q
                     \mathbf1_{q\mid z_{i,u,v,a}-z_j}.
$$
To control the nonlinear terms define also
$$
 g_{ij}(q)=\frac Zq
 \sum_{\substack{u,v=0,1,\ 1\le a\le3m\\ z_{i,u,v,a}\ne z_j}}
           2^{-a/2}\mathbf1_{q\mid z_{i,u,v,a}-z_j}.
$$
These deterministic coefficients do not depend on any
other assignments. For uniform $q\in\mathcal Q$ each
incidence in these sums has probability $O(m/Q)$ by
the prime number theorem. Indeed a nonzero difference is
$O(X)$, so has $O(m/B)$ prime divisors in the range, and
$|\mathcal Q|\gg Q/B$. Geometric summation gives
$$
 \begin{gathered}
        |f_{ij}|\ll g_{ij},\qquad 0\le g_{ij}\ll Z/Q,\\
        \mathbb E_q g_{ij}\ll Zm/Q^2,\qquad
                  \mathbb E_q g_{ij}^2\ll Z^2m/Q^3.
 \end{gathered}                                                  \tag{3}
$$
The square estimate follows by multiplying the first
moment bound by the pointwise upper bound.

For each $j$ retain a subset $\mathcal Q_j\subset\mathcal Q$
of at least half the primes on which
$$
                  \sum_i |c_i|g_{ij}(q)^2\ll Z^2m/Q^3 .       \tag{4}
$$
This follows from (3) by Markov's inequality.
The sets $\mathcal Q_j$ may overlap. All upper bounds
in (3) continue to hold for the uniform law on each
$\mathcal Q_j$, with at most a twofold loss.

## 3. Fractional assignments with a common mean lift

Write
$$
 \bar r_j=\mathbb E_{q\in\mathcal Q_j}q^{-1},\quad
 b_{ij}=\mathbb E_{q\in\mathcal Q_j} f_{ij}(q),\quad
 \beta_i=\sum_{j\in\mathcal S}\frac{b_{ij}}{A_j\bar r_j}.
$$
The $\beta_i$ are known before choosing any of the angles.
They may be large. For $\sigma_i=\operatorname{sgn}c_i$,
using either sign at zero, put
$$
                  \alpha_i=\{\sigma_i/4-\beta_i\}
$$
where braces denote the fractional part. Independently at
each $j$ take a random real lift $\lambda_j$ equal to
$\alpha_j$ with probability $\alpha_j$ and to $\alpha_j+1$
otherwise. We have
$$
       0\le\lambda_j\le2,\qquad \mathbb E\lambda_j=1,\qquad
              \lambda_j+\beta_j\equiv\sigma_j/4\pmod1 .         \tag{5}
$$
The same expectation at every column is what permits using
the predetermined corrections $\beta_i$.

For each prime $q$ allow an assignment to any $j$ with
$q\in\mathcal Q_j$, or to no column. Start with fractional
assignments
$$
     t_{qj}=\frac{\lambda_j}{A_j\bar r_j|\mathcal Q_j|}
                    \mathbf1_{q\in\mathcal Q_j}.
$$
Since $1/(2Q)\le\bar r_j\le1/Q$ we have
$\sum_j t_{qj}\ll nB/Z=o(1)$ at each prime. Give the
remaining weight to the unused option. For each $j$ the
sum $\sum_q t_{qj}$ is $O(Q/Z)$. For a fractional or
integral assignment $t$ use the linear forms
$$
 \begin{aligned}
 L_i(t)&=\sum_{q,j}t_{qj}
           \left(f_{ij}(q)+\mathbf1_{i=j}A_i/q\right),\\
 G_i(t)&=\sum_{q,j}t_{qj}
           \left(g_{ij}(q)+\mathbf1_{i=j}Z/q\right).
 \end{aligned}
$$
The sums are over the allowed assignments to columns.
For our starting assignment (3) shows
$$
      G_i(t)\ll1+n m/Q,\qquad
      L_i(t)=\lambda_i+\sum_j\lambda_j\frac{b_{ij}}{A_j\bar r_j}.
                                                               \tag{6}
$$
Each coefficient in the sum on the right is $O(m/Q)$.
Independence and (5) give
$$
       \mathbb E|L_i(t)-\lambda_i-\beta_i|^2
                                \ll n m^2/Q^2=o(1)             \tag{7}
$$
since $Q^2=n_1m^2$. We next pass to an actual assignment
while retaining (7) in weighted mean.

## 4. Preserving the main terms before rounding

For fixed lifts consider the product of the simplices of
choices for all primes, including the unused choice at
each prime. Intersect this product with the affine
constraints preserving all $L_i(t)$, $G_i(t)$ and each
column mass $\sum_q t_{qj}$. There are at most $3n$
constraints. The resulting polytope is compact and
nonempty. Choose a vertex $v$ deterministically given
the lifts.

At most $3n$ primes have fractional choices at $v$.
Otherwise at each such prime take a direction transferring
weight between two positive entries. These directions have
disjoint supports, so some nonzero linear combination
satisfies the homogeneous form of all the constraints.
Both signs of a sufficiently small perturbation along that
combination are feasible, contradicting extremality.

Independently round each fractional prime to one choice
with probabilities equal to its entries at $v$. Denote
the resulting assignment by $t'$. In every realization
the number of used primes is at most
$$
                 \sum_{q,j}t_{qj}+3n
                     \ll nQ/Z=o(m/B).                        \tag{8}
$$
Conditional on the lifts the means of $L_i(t')$ and
$G_i(t')$ are exactly $L_i(t)$ and $G_i(t)$. For the
variances we have
$$
 \begin{aligned}
 &\sum_i |c_i|\big(\operatorname{Var}(L_i(t')\mid\lambda)
                     +\operatorname{Var}(G_i(t')\mid\lambda)\big)\\
 &\qquad\ll n Z^2 m/Q^3+
           (Z/Q)^2\sum_i|c_i|\sum_q v_{qi}\\
 &\qquad\ll n Z^2m/Q^3+Z/Q=o(1).
 \end{aligned}                                                 \tag{9}
$$
Indeed sum the variances over the at most $3n$ independent
choices. For each prime and each allowed assignment to a
column, the weighted sum of squares of the $f_{ij},g_{ij}$
parts is $O(Z^2m/Q^3)$ by (4). For the two designated terms
use $O((Z/Q)^2)$ times the probability of assignment to
the corresponding column and its weight $|c_i|$. Here we
used $(a+b)^2\le2a^2+2b^2$ to separate the parts. Summing
the designated terms uses the preserved column masses
$\sum_q v_{qi}=\sum_q t_{qi}\ll Q/Z$. The last estimate
uses $n_1 Z^2m/Q^3=Z^2/(m^2\sqrt{n_1})=o(1)$.

Combining (6)–(9) and taking expectation over the lifts,
$$
 \begin{aligned}
 \sum_i|c_i|\mathbb E|L_i(t')-\lambda_i-\beta_i|^2&=o(1),\\
 \sum_i|c_i|\mathbb E G_i(t')^2&\ll(1+n m/Q)^2 .
 \end{aligned}                                                 \tag{10}
$$
This is the only use of a polytope. Simply sampling the
full number of primes independently would incur the
variance cost from many more than $3n$ choices.

## 5. The Euler products at the assigned primes

For each $q$ used by $t'$ impose the single congruence
$q\mid z_j+s$ at its assigned column. The primes are
distinct and exceed $P$. Together with the primorial
condition in §2 these congruences have modulus with
logarithm at most $.098m+o(m)$ by (8) and the prime
number theorem. Conditional on $t'$, take $s$ uniformly
among their common solutions in $\mathcal I$. There
are at least $\exp(.0005m)$ such solutions for large $m$.

For each label $z=z_{i,u,v,a}$ let $R_z$ denote the sum
of reciprocals of all used primes dividing $z+s$. This
depends only on $t'$, by the difference test in §2.
We have
$$
       \sum_{\substack{u,v=0,1\\1\le a\le3m}}
                    2^{-a/2} Z R_{z_{i,u,v,a}}\le G_i(t').
                                                               \tag{11}
$$
Indeed a designated incidence costs $2^{-1/2}Z/q$
in this sum and is covered by $Z/q$ in $G_i$.
All others are counted in $g_{ij}$.

For each label the difference between $R_z$ and
$1-\prod(1-1/q)$ over the same primes lies in
$[0,R_z^2/2]$ by the two-term inclusion-exclusion bounds.
All coefficients at slot $a$ have magnitude $O(Z2^{-a})$.
The total error from this approximation in column $i$
is therefore $O(G_i(t')^2/Z)$ by squaring (11).
Its weighted expected sum is $o(1)$ by (10), since
$$
         (1+n m/Q)^2/Z\ll(1+n_1)/Z=o(1).
$$
The total contribution of these primes at slots
$D'<a\le3m$ is $O(2^{-D'/2}G_i(t'))$ by (11),
using the upper bound $R_z$ on the product difference.
By (10) and Cauchy's inequality the weighted expected
sum is again $o(1)$, since
$$
    2^{-D'/2}(1+\sqrt{n_1})
               =m^{1/3-(\ln2)/2+o(1)}=o(1).
$$
Freezing the linear numerators in the products at $s=0$
costs $O(H2^{-L})=o(1)$ in each column. The indicators in
the exact formula for $V$ cost $O(2^{-L})$ in total per
column, and the tail after slot $3m$ is negligible by
$V(z)\le z$.

Thus, when the small-prime factors through $D'$ have their
prescribed values, the contribution of the used primes
differs from $L_i(t')$ by errors whose absolute bounds have
weighted expected sum $o(1)$. These bounds can be averaged
before restricting to any good event.

## 6. The unassigned primes and the sign test

For any prime $q>.098m$ outside the used set, the conditional
probability of a hit at one label is at most
$1/q+\exp(-.0005m)$ by uniformity on the progression
of solutions. For primes in $(.098m,P]$ the offsets in
all columns and both $u$ values reduce to the same
$2D'$ possible labels through $D'$, since $q\mid h$.
The probability of any such hit is at most
$$
          2D'\sum_{.098m<q\le P}1/q+o(1)
                 =2\ln(.1/.098)+o(1)<.041                    \tag{12}
$$
by the prime number theorem and partial summation.
Off this event the small-prime factors through $D'$ used
in §2 are exact.

For a single column put $z_a'=x2^{-L-a}$. As in
[Programmed (18)](paired-intact-programmed.md#the-remaining-primes)
the probability of any unassigned prime hit with
$P<q\le z_a'$ is at most
$$
        4\sum_{a\ge1}\sum_{P<q\le z_a'}1/q+o(1)
                 =\frac1{8\ln2}+o(1)<.181 .                  \tag{13}
$$
Indeed $\ln(z_a'/P)=\sqrt B/4-a\ln2+O(1)$, and its
positive part divided by $B$ differs from the inner sum
by $O(1/B)$ on each of the $O(\sqrt B)$ nonempty slots.
The total progression rounding error is $O(Z e^{-.0005m})$.
For unassigned primes above $\max(P,z_a')$ through slot
$3m$, the expected absolute contribution per column is
$$
       \ll\sum_{a\le3m}\frac{z_a'}{\max(P,z_a')B}
                             +Z B e^{-.0005m}=o(1).
$$
Here we sum reciprocal squares and reciprocal first powers
of primes up to $O(X)$. The estimate applies with the used
prime factors already present since inserting more factors
changes the product by at most their reciprocal sum.

By (5) the intended angle $\lambda_i+\beta_i$ has
signed imaginary part $\sigma_i\Im e(\lambda_i+\beta_i)=1$.
The first line of (10) implies a weighted expected absolute
angle error $o(1)$ for the linear terms, by Cauchy. Off
the two exceptional events (12) and (13), use this bound
and §5 with the Lipschitz estimate for the sine, accounting
also for the remaining large primes. On the exceptional
events use the lower bound $-1$ on the signed imaginary
part in the affected column. Since $\sum_i|c_i|=1$,
$$
 \mathbb E\sum_i c_i\Im w_p(y_*+ih+s)
                 \ge 1-2(.041+.181)-o(1)>.54 .
$$
This proves (2) for a single ordinary offset $s$. All
estimates are uniform along the contrary sequences in
§1, so the application of Programmed §§6–7 proves the
two counts with fixed positive coefficients.
