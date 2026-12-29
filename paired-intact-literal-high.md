# Global deletions at the size of the first omitted terms

A single set of divisor values in $(2^L,2^{L+1}]$ suffices for
positive signed gains at both references. Use the same set on
the entire scale, keeping every row, the original odd pairing,
frequency one and the two original references. With **one deleted
occurrence in mean**, both signed gains averaged over starts
exceed $.46710$ at each fixed row. The number of deletions has
a limiting Poisson law. Conditional on exactly one deletion,
both gains tend to the unchanged omission mean, about $.835$.
Extending the same deletion
to the true omission changes the omitted unit by $o(1)$ in mean.

The argument extends [Literal Process](paired-intact-literal-process.md)
to indices of size $X^{1-o(1)}$. It uses a high moment over
the depth of a literal summand, so prime variables in its
factorization can be replaced by unrestricted integers in
a nonnegative upper bound. Logarithmic prime weights allow
the use of CRT on the complementary smaller primes.
The result allows agreement between
the unmodified actual and omitted units.

## 1. Statement

Use [Literal Band §1](paired-intact-literal-band.md) at any
legal step and gap. Put
$$
 \begin{gathered}
   m=1+\lfloor\log_2 X\rfloor,\qquad B=\ln m,\qquad
   P=m/10,\qquad \Pi=\prod_{p\le P}p,\qquad
   N=\lfloor X^{.8}\rfloor,\\
   L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor,
       \qquad D=2^L,\qquad Q=X/D .
 \end{gathered}
$$
Here $p$ denotes a prime. Write $x=t+2rh$ for the remote
start, with $t$ uniform in the consecutive scan and
$N\le r<2N$. For a set $E$ keep the original signs in
$$
 Z_E=\Delta_h\Delta_G\sum_{j=1}^L2^{-j}
          \sum_{\substack{d\in E,\ d\mid x+j\\((x+j)/d,\Pi)=1}}
                        \varphi(d).
$$

Write $A_i,U_i$ for the actual turn and true omission at
reference $i=0,1$ and $e(v)=\exp(2\pi\mathrm i v)$.

**Theorem.** For every fixed $b>0$ there are sets
$E\subset(D,2D]\cap\mathbb Z$ such that for every trial
and every fixed row,
$$
 \begin{aligned}
   \sum_{d\in E}1/d&=(b/4+o(1))B/m,\qquad
   \mathbb E_t\#\{\text{deleted occurrences}\}=b+o(1),\\
   \mathbb E_t e(A_i-Z_E)&=e^{-b}\mathbb E_t e(A_i)+o(1),\\
   \Re\mathbb E_t(e(U_i)-e(A_i-Z_E))
       &\ge \rho-e^{-b}-o(1),\\
   \rho&=\exp(-1/(8\ln2)),\qquad\gamma=\ln2 .
 \end{aligned}                                                \tag{1}
$$
The limiting lower bound is positive for $b>1/(8\ln2)$.
The change in the omitted unit has mean absolute value
$O(1/B)$ even if the entire interval $(D,2D]$ is deleted
after $L$ in the four remote columns.

More generally fix $0<\epsilon<.1$. At each trial prescribe a
family of at most $\exp(X^{1-\epsilon})$ functions $|F(t,r)|\le1$
and, at each $t$, a family of at most $\exp(X^{.8-\epsilon})$
functions $|F'(t,r)|\le1$. One may choose the sets in (1)
so that with $K$ the number of deleted occurrences, one has
for each fixed integer $a$ and uniformly for $|z|=1$
$$
 \begin{gathered}
    W=z^K e(a Z_E),\qquad
    H=\exp(b(z\mathbf1_{a=0}-1)),\\
    \sup_{r,F}|\mathbb E_t F(W-H)|=o(1),\qquad
    \mathbb E_t\sup_{F'}|\mathbb E_r F'(W-H)|=o(1).
 \end{gathered}                                              \tag{2}
$$

Take $a=-1,z=1,F=e(A_i)$ and use
[Literal Band (4)](paired-intact-literal-band.md) for
the omission mean at every fixed row. This gives the
phase conclusions of (1). Taking the coefficient of $z^k$
in (2) with $a=0$ gives the mass $e^{-b}b^k/k!$ for
each fixed $k\ge0$, also against the prescribed tests.
For $k\ge1$ every fixed nonzero mark harmonic has zero
limiting coefficient. Thus at every fixed row, conditional
on $K=k\ge1$, the deleted mark tends to Haar measure
and both signed gains tend to $\rho$, by including
$F=1,e(A_i),e(U_i)$ in the family. These extra tests cost
nothing since multiplying the family size by a bounded
factor is harmless.

## 2. The full and selected counts

A hit at a remote input $n$ means $n=dq$ with $D<d\le2D$
and $(q,\Pi)=1$. Such quotients $q$ are precisely the primes
in $[n/(2D),n/D)$ since $n\asymp X$ and
$Q\asymp m\exp(\sqrt B/4)$. Let $R$ count all hits in the
four remote columns through $L$ and put
$\Lambda=4\gamma m/B$. Then
$$
            \mathbb E_t R=(1+o(1))\Lambda,\qquad
            \mathbb E_t(R-\Lambda)^2=o(\Lambda^2).             \tag{3}
$$
For one address count multiples for each $q$, giving the
continuous scan average of the reciprocal sum over these
primes, with $O(Q/X)$ rounding error. By the prime number
theorem this sum is $(\gamma+o(1))/B$ uniformly.
In particular the slots after $L$ through $3m$ cost
$O(1/B)$ in total mean absolute turn since $D2^{-L}=1$.
The remaining tail is negligible by $V(n)\le n$.
For two distinct addresses $n,n+\Delta$, use the same
integral with the product of reciprocal sums by CRT on
distinct primes. The rounding costs $O(Q^2/X)$ and the
diagonal removed from the product costs $O(1/Q)$. A
shared prime divides $\Delta\ne0$, so these hits cost
$O(m/(BQ))=o(1/B^2)$ by the number of such primes.
At a single address the same second moment costs $O(1/B)$
including the diagonal. This proves (3).

Select indices $d=d_0p$ with prime $p>X^\beta$ for
$\beta=1/2+1/\sqrt B$. Such $p$ is unique. Require
$$
 \begin{gathered}
      \Omega(d_0)\le100 B,\qquad
      \Omega(l-1)\le100 B\quad(l\mid d_0,\ l\text{ prime}),\\
      e^{m^{.1}}<l\le e^{m^{.2}}\quad
      \text{for some prime }l\text{ dividing }d_0
                              \text{ exactly once},\\
      (d,\Pi)\le\exp(m^{.9}),
 \end{gathered}                                              \tag{4}
$$
where $\Omega$ counts prime factors with multiplicity.
The restrictions (4) discard only $o(D)$ indices of
the form $d_0p$ under consideration.
The $\Omega$ restrictions lose $o(1)$ proportion by the
$m^{-30}$ bound in [Digits §3](paired-intact-literal-digits.md)
on each dyadic interval. Indeed each $d_0$ allows at most
$O(D/(m d_0))$ primes. This also allows discarding
$d_0\le e^{m^{.3}}$. On each remaining dyadic range the
number of primes in the middle line of (4) dividing $d_0$
has mean $.1\ln m+O(1)$ and variance at most its mean
plus $o(1)$ by CRT. Repeated factors in this range cost
$o(1)$ proportion by counting their squares.

Finally the gcd restriction costs $o(1)$ by
[Literal Process §2](paired-intact-literal-process.md).

Weight each selected index by $w_p=\log_X p$. Let $R_w$
count the selected hits with these weights. We claim
$$
                  \mathbb E_t|R_w/\Lambda-1/2|=o(1).
$$
Initially sum $\log_X d=1+o(1)$ over all hits.
Subtract the total contribution $R_-$ from distinct prime
divisors $m^3<p\le X^{1/2-1/\sqrt B}$, weighting each by $w_p$.
For each address the quotient $q\asymp Q$ is then different from $p$.
Use the proof of (3) with modulus $pq$, summing weights over $p$. Mertens gives
$\sum_p w_p/p=1/2+o(1)$ in this range.
Pairs of addresses with four distinct primes give the same factor
squared in the second moment. The total rounding cost per pair is
$O(Q^2 X^{-2/\sqrt B})=o(B^{-2})$. Removing the two diagonals
from the product costs $O(1/Q+1/m^3)=o(B^{-2})$ per pair.
For distinct addresses with shift $\Delta\ne0$, shared $q$
costs $O(m/(BQ))=o(B^{-2})$ as in (3), and shared $p$ costs
$O(m/m^3)$ using $p\mid\Delta$. In each case the remaining
reciprocal sums, including any other shared prime, are bounded.
At identical addresses the weighted count is bounded by the full
count. Thus $R_-/\Lambda\to 1/2$ in mean square.

The other losses apart from the large primes $p>X^\beta$ are
$o(\Lambda)$ in mean. Indeed the sum over $D<d\le 2D$ of the
discarded weights is $o(D)$, which transfers to the scan by counting
at most $O(Q/B)$ possible quotients per index per address. For extra prime powers
the bound after division by $D$ is
$\ll\sum_p w_p/(p(p-1))\ll 1/\ln X$, using geometric summation
of divisibility by $p^a$ for $a\ge2$. For $p\le m^3$ the bound is
$O(B/\ln X)$, and for the intermediate strip
$X^{1/2-1/\sqrt B}<p\le X^\beta$ it is $O(1/\sqrt B)$ by Mertens.
The restrictions (4) already cost $o(D)$ indices. This proves
the claim by (3). Also the selected weighted reciprocal
sum is $\gamma/2+o(1)$ by partial summation, since for fixed
$1\le u<v\le2$ summing multiples of $p>X^\beta$ in $(uD,vD]$
gives $(v-u)D(1/2+o(1))$ by Mertens and $O(D/\ln D)$ rounding
from summing over primes at most $2D$.

## 3. A moment over depths

Fix a nonzero integer $a_0$. Using $\epsilon_j$ for the
sign attached to each hit in its column, write
$$
 T=\sum_{\text{selected hits}} w_p e(a_0\epsilon_j 2^{-j}\varphi(d)).
$$
We claim
$$
                     \mathbb E_t|T|^2=o(\Lambda^2).             \tag{5}
$$
In the expansion, same-address pairs are negligible by §2.
Order the depths as $j,j+s$ with $s\ge0$ and fix both
columns and the lag $s$. Trim within $w=\lceil m^{.9}\rceil$
of either endpoint at total cost $o(\Lambda^2)$ over all
pairs, by §2. As in Digits §2 put $n=t+b_1+j$ for the
first column offset $b_1$. The second input is $n+\Delta$
with $\Delta\ne0$ fixed at this lag. Use one common
translated scan in $n$, removing the shift $j$ of its
endpoints at total cost $X^{-1+o(1)}$ by the divisor bound.
Thus the hit requirements
$$
                n=q d_0p,\qquad n+\Delta=q'd_0'p'
$$
are independent of $j$. Their joint measure $\mu$ is the
count of these representations divided by the scan length,
of mass $O(B^{-2})$ at each lag.

The weight $w_p w_{p'}$ is independent of $j$ and bounded
by one, so can be dropped after taking absolute values
of the depth averages. For $a,a'\in\{-a_0,a_0\}$ set
$$
 U=a\varphi(d_0)(p-1)+2^{-s}a'\varphi(d'_0)(p'-1),\qquad
 S=\frac1m\sum_{w\le j\le L-s-w}e(2^{-j}U).
$$
These are the characters needed for (5), since $p>d_0$
and $p'>d'_0$. We show with $k=1000$ that
$$
                    \int |S|^{2k}\,d\mu\ll m^{-10}.            \tag{6}
$$
Hölder gives $\int|S|\,d\mu=o(B^{-2})$, sufficient after
multiplication by $m$ and summing over all lags.

By positivity enlarge to all integers $p,p'$ in the
two equations, keeping the displayed linear formula for $U$.
Retain $d_0,d'_0\le2D/X^\beta$, the first two lines of
(4) for these factors, and $q,q'\asymp Q$ prime. Write
$M=qd_0$, $M'=q'd'_0$, $g=(M,M')$. Then
$M,M'\ll X^{1-\beta}$. Each tuple with $g\mid\Delta$
gives $\asymp Xg/(MM')$ consecutive points in a single
progression. The enlarged measure has mass $O(m^{400})$ since
each $M$ has at most $2^{100B+1}\le m^{140}$ representations,
and after grouping by $g$ the harmonic sums cost
$O(m^2\sum_{g\mid\Delta}1/g)=O(m^2 B)$ before this loss.
Also $g>\exp(B^3)$ contributes $O_A(m^{-A})$ for every
fixed $A$ by Digits §3.

Expand the moment. Each term has coefficient $m^{-2k}$
and character $e(\lambda U)$ where $\lambda$ is the
difference of two sums of $k$ powers $2^{-j}$. Zero
frequencies number $O_k(m^k)$. Indeed each sum has at
most $k$ nonzero bits, and every representation by $k$
powers is obtained from its binary expansion by at most
$k$ binary splits and a permutation, with $O_k(1)$ choices.
Thus these terms cost $O_k(m^{400-k})$. Every other term
satisfies
$$
                  2^w/D\le 2^{-s}|\lambda|\le 2k 2^{-w}.        \tag{7}
$$

## 4. Varying the prime in (4)

Fix such a frequency, $g\le\exp(B^3)$ and dyadic sizes
$d_0\asymp A$, $d'_0\asymp A'$. Put
$$
      W_0=\frac{Xg}{Q^2 A A'}\gg X^{2/\sqrt B},
      \qquad E_0=\exp(m^{.05}).
$$
On the progression parameter in $n$ the phase slope is
$$
        \frac{\lambda}{g}
          (a\varphi(d_0)d'_0 q'+a'2^{-s}\varphi(d'_0)d_0 q).
$$
Unless its distance to an integer is at most $E_0/W_0$,
the geometric sum divided by the progression length is
$O(1/E_0)$, negligible even in the enlarged measure.
We bound the number of exceptional tuples by
$O(AA'Q^2 E_0^{-1/2})$. This suffices since each has
weight $\ll g/(AA'Q^2)$, and the number of choices of $g$
and dyadic sizes is at most $\exp(B^3)m^{O(1)}$.

Write $d'_0=yl$ with $l$ a prime as in (4), $l\nmid y$.
Choose a dyadic size $L_1$ for $l$ and put $A''=A'/L_1$.
For fixed $q,q',d_0,y$ the slope is now
$$
         a_1 l+b_1,\qquad
             b_1=-a'2^{-s}\lambda q d_0\varphi(y)/g.
$$
Fewer than $L_1/E_0$ exceptional choices of $l$ contribute
satisfactorily after summing. Otherwise some $1\le v\ll E_0$
satisfies
$$
       \|v a_1\|\ll E_0^3/(W_0 L_1),\qquad
       \|v b_1\|\ll E_0^3/W_0 ,
$$
where $\|\cdot\|$ denotes distance to the nearest integer.
The first estimate is the elementary inverse in
[Marked Slot §3](paired-intact-marked-slot.md), since
$L_1,W_0\gg E_0^4$. Use any one exceptional $l$ for the second.

Set $r_0=v2^{-s}|a'\lambda|q/g$. By (7) and $QD=X$,
$$
         0<r_0\ll E_0^{-100},\qquad
         r_0 AA'' W_0\gg 2^w/L_1\gg E_0^{100}.
$$
Also $A\gg\exp(m^{.1})$ from (4) on $d_0$,
and $A''\gg1$. For each fixed $v,q,q'$ the number of
possible integers $U_0=d_0\varphi(y)\ll AA''$ with
$\|r_0 U_0\|\ll E_0^3/W_0$ is therefore at most
$$
        O((1+r_0 AA'')(1+E_0^3/(W_0 r_0)))\ll AA'' E_0^{-20},
$$
by counting nearest integers and then interval lengths.

Each $U_0$ has multiplicity $\exp(O(B^3))$ because we have
$\Omega(U_0)=O(B^2)$ by (4), so choose the divisor $d_0$
and apply Digits §3 for the possible $y$ of prescribed
totient. Summing over $v$, all $l$ in range, and the
$O(m)$ dyadic sizes of $l$, gives the asserted exceptional
count. This proves (6) and hence (5).

## 5. Choosing the common set

Include each selected index independently with probability
$2b w_p/\Lambda$ and denote this expectation by $\mathbb E_*$.
By §2 the expected reciprocal sum and expected mean hit count
are those in (1). At each fixed row the probability over starts
that the same $d$ occurs twice is $X^{-1+o(1)}$ by the divisor
bound on nonzero address differences. Otherwise $\mathbb E_* W$
is the product over selected hits of
$$
         1+\frac{2b w_p}\Lambda
                (z e(a\epsilon_j 2^{-j}\varphi(d))-1).
$$
The sum of the principal logarithms is
$$
           \frac{2b}{\Lambda}(zT-R_w)+O_b(R/\Lambda^2),
$$
where $T$ uses $a_0=a$ for $a\ne0$ and $T=R_w$ for $a=0$.
Thus §2 and (5) give $\mathbb E_t|\mathbb E_*W-H|=o(1)$
by Cauchy, since exponentiation is $1$-Lipschitz on the
closed left half-plane.

Apply bounded differences as in Literal Process §3.
At fixed row each label costs $X^{-1+o(1)}$ in the mean
of any test, in the mean count and in the scaled reciprocal
sum, since $d\asymp D$. At fixed start each label costs
$X^{-.8+o(1)}$ in the row mean. Indeed the divisor occurs
on at most $O(m(1+N(2h,d)/d))=X^{o(1)}$ rows by the
gcd restriction. Moreover only $X^{.8+o(1)}$ indices have
any occurrence on the sampled rows by the divisor bound.
Thus the sums of squared influences are $X^{-1+o(1)}$
and $X^{-.8+o(1)}$ respectively, or smaller.

The resulting probabilities of deviation above $1/m$
from the label expectations are at most
$\exp(-X^{1-o(1)})$ and $\exp(-X^{.8-o(1)})$ respectively.
Take the union bound over all the prescribed tests
and all trial parameters, starts and rows, also including
$|a|\le m$ and a mesh of spacing $m^{-4}$ on the unit circle.
This suffices for every $z$ since deterministically
$K\le4L O(Q)=m^{2+o(1)}$. For the
row estimate in (2) use finally the average over $t$ of
$\mathbb E_r|\mathbb E_*W-H|$, which is $o(1)$ by
the fixed-row estimate. This proves (2) and completes
the selection.
