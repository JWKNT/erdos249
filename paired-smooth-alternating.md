# Alternating sums with a smooth weight

The truncation errors of the [disjoint proper-divisor lists](paired-disjoint.md)
have small alternating sums **without dividing by the number of terms**.
With a smooth weight the bound tends to zero uniformly and saves a power of
$X$ in root mean square over the initial start. The estimates on the
errors are unconditional. Rationality transfers them to integer labels
after division by their modulus. We do not know a contradictory lower
bound for those labels.

## 1. Bounds

Keep $X,m,P,\Pi,G,H,n,j,Z_k,D_k$ of the disjoint construction, including
the same strict pair and signs. Allow $N=\lfloor X^\theta\rfloor$ for any
fixed $.5\le\theta<.85$, including the original $.8$. Since
$H=X^{.1/\ln 2+o(1)}$, all the disjointness and scan requirements still
hold. Fix $i=0$ or $1$. For $N\le r<2N$ define
$$
 \begin{aligned}
 E_r &= (D_m(2r)-D_\infty(2r))-(D_m(i)-D_\infty(i)),\\
 R_r &= \operatorname{center}_{2^m}\big(2^m(D_m(2r)-D_m(i))\big),\\
 A_W(U)&=\sum_{N\le r<2N}(-1)^r W(r/N) U_r .
 \end{aligned}
$$
The centered interval is $[-2^{m-1},2^{m-1})$. Let $W$ be a fixed $C^2$
function compactly supported in $(1,2)$. Uniformly in the parameters,
$$
 \begin{aligned}
 |A_W(E)| &\ll 1/\ln P,\\
 \left(\mathbb E_n |A_W(E)|^2\right)^{1/2}
          &\ll N^{-1/2}+(N/X)^{1/2}\ln X.                     \tag{1}
 \end{aligned}
$$
Here $n$ ranges over the multiples of four in $[.852X,.878X]$, with the
gap, step and offsets fixed. The second bound gives $O(X^{-.1}\ln X)$
at the original length and $O(X^{-1/4}\ln X)$ at $N=\lfloor\sqrt X\rfloor$.
For the unsmoothed alternating sum with the last term dropped if $N$ is
odd, the root mean square is
$$
                    \ll (P\ln P)^{-1/2}+(N/X)^{1/2}\ln X .       \tag{2}
$$
All bounds may depend on $W,\theta$.

If $S$ is rational then $R_r/2^m=E_r$ at all sufficiently large scales.
Indeed $D_\infty(2r)-D_\infty(i)$ is integral by
[affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation)
and eventual integrality of $t_x$. The uniform truncation bound gives
$|E_r|=O(1/\ln m)<1/2$. Even without rationality, avoidance of forbidden outputs for all five
weights from each involved start through $m+2$ further
times gives $R_r/2^m=E_r+O(8^{-m})$ by the
[local estimate](paired-one.md#2-why-the-affine-terms-disappear).
This adds at most $O(N8^{-m})$ to the weighted sums.

## 2. One slot and the pointwise bound

The reference part of $E_r$ is constant in $r$. Its weight sum is
$O_W(1/N)$ by two finite differences, or zero in (2). For the other
terms it suffices to treat
$$
            \sum_r(-1)^r W(r/N)V(a_r)/2^m,\qquad
            a_r=3n+c+6Hr,
$$
where $c=-3+j+sG+3tH+m+h$, $s,t\in\{0,1\}$ and $1\le h\le 3m$.
Indeed the coefficients for these slots are $\pm 2^{-h}$, and the
later terms cost $O(N2^{-3m})$ by $V(a)\le a$. We have $2X<a_r<4X$.

Write $F=F_P(a_r)$ and $\chi=\mathbf1_{(a_r,\Pi)=1}$, both independent
of $r$. The exact expansion is
$$
 V(a_r)=-\chi-a_r F
         \sum_{\substack{d\mid a_r,\ d>1\\(d,\Pi)=1}}
                               \frac{\mu(d)}d.                 \tag{3}
$$
The $-\chi$ term costs $O(1/X)$ or less. For squarefree $d$ in (3)
put $d'=d/(d,6H)$. The divisibility condition on $r$ gives either no
solutions or a progression of odd step $d'$.

If $d'\le N$, alternating signs remain alternating on the progression.
The weighted sum of $W(r/N)a_r/2^m$ on it with these signs is
$O(d'/N)$. Indeed the weight as a function of $r/N$ has bounded
$C^2$ norm. Two differences on the progression supply a factor
$O((d'/N)^2)$ on $O(N/d')$ indices. Each $d'$ allows only $d=d'$
or $p_*d'$. Thus the total is
$$
       \ll N^{-1}\#\{d'\le N:(d',\Pi)=1\}\ll 1/\ln P.
$$
For this count, inclusion-exclusion costs $O(2^{\pi(P)})=X^{o(1)}$
in rounding, and $\prod_{p\le P}(1-1/p)\ll1/\ln P$ follows by
bounding the harmonic sum through $P$ by the reciprocal product.

For $d'>N$ switch to $e=a_r/d\le 4X/N$. Put $g_0=(a_r,\Pi)$,
which is fixed. The integer $e$ contains every prime of $g_0$ and
avoids every prime of $\Pi/g_0$. For each $e$ there are at most
$1+N(e,6H)/e$ choices of $r$ with $e\mid a_r$. Since $e\ll N$, the count
is $O(N(e,6H)/e)$. The cost of one occurrence is $O(Fe/X)$.
Since $(e,6H)\le 4g_0(1+p_*\mathbf1_{p_*\mid e})$, it suffices to count
the possible $e$ both without a further restriction and with $p_*\mid e$.
For $b=1,p_*$ write $e=g_0 b f$. We have
$$
 \#\left\{f\le \frac{4X}{Ng_0 b}:(f,\Pi/g_0)=1\right\}
 \ll \frac{X}{Ng_0 b F\ln P}.
$$
This is inclusion-exclusion again, since $X/(Ng_0 b)\ge X^{.005}$ for
large $X$ and the local density is $\prod_{p\le P}(1-1/p)/F$.
Consequently the total from $d'>N$ is
$O((FN/X)g_0 X/(Ng_0 F\ln P))=O(1/\ln P)$.
The switch to $e$ avoids summing the crude one-occurrence bound
$1/d$ over all $N<d\le 4X$.

## 3. Mean square over starts

This time pull $F$ outside the $r$ sum and use $F\le1$. Split
$a_r/2^m$ into a bounded factor depending on $n$ and a bounded
multiple of $r/N$, treating weights $W(u)$ and $uW(u)$ separately.
For the unsmoothed version the weights are correspondingly $1,u$
on the retained interval. Denote any of these weights by $w$ and set
$$
     K(\alpha)=\sum_r w(r/N) e(\alpha r),\qquad
     e(y)=\exp(2\pi i y).
$$
Then $|K(\alpha)|\ll N(1+N\|\alpha\|)^{-A}$, with $A=2$ for the smooth
weights and $A=1$ for the unsmoothed ones. This follows by finite
differences, using bounded total variation for the latter case.

Expand $\mathbf1_{d\mid a_r}=d^{-1}\sum_{k\bmod d} e(ka_r/d)$
in (3) with $d\le 4X$ and collect equal reduced fractions. With $n=4v$
the resulting exponential sum, apart from a sign, is
$$
 \sum_{q\le4X} c_q\sum_{k\bmod q}^{*}
         e(k(12v+c)/q) K(1/2+6Hk/q),\qquad
 c_q=\sum_{\substack{1<d\le4X,\ q\mid d\\(d,\Pi)=1}}
                            \frac{\mu(d)}{d^2}.
$$
The star means reduced residues. We have $|c_q|\ll q^{-2}$,
and the support consists of odd squarefree $q$ coprime to $\Pi$.
In particular the fractions $12k/q$ are distinct modulo one.
The $q=1$ contribution is $O(N^{-1})$ for smooth weights and
$O(P^{-1})$ for the others, using $|c_1|\le\sum_{d>P}d^{-2}$.

Put $q'=q/(q,6H)$. Taking all residues of $k$ instead of reduced ones,
the arguments of $K$ are $1/2+u/q'$ for $u\bmod q'$, with multiplicity
$q/q'$. Since $q'$ is odd their distances from an integer are at least
$1/(2q')$. Thus
$$
    \sum_{k\bmod q} |K(1/2+6Hk/q)|^2
        \ll Nq\min\{1,(q/N)^{2A-1}\}.                           \tag{4}
$$
Indeed for $q'\le N$ the sum before multiplicity is
$O(N^2(q'/N)^{2A})$ by summing a convergent series. For $q'>N$ it is
$O(Nq')$ by comparison with the integral.

For a dyadic band $D\le q<2D$, $q>1$, spacing modulo one is at least
$1/(4D^2)$. The additive large sieve therefore bounds the mean square
of the band by $O(1+D^2/X)$ times the sum of squared coefficients.
For completeness, majorize the interval of $v$ by a fixed constant
times $(\sin(\pi(v-v_0)/T)/(\pi(v-v_0)/T))^2$ with $v_0$ its midpoint
and $T=10(X+D^2)$. The Fourier transform is supported on $[-1/T,1/T]$
and has value $T$ at zero. By Poisson summation only diagonal terms
survive, yielding the stated bound after division by the interval size.

Using (4), the band has mean square
$$
            \ll (1+D^2/X)\frac{N}{D^2}
                          \min\{1,(D/N)^{2A-1}\}.              \tag{5}
$$
For $A=2$ sum the square roots by the triangle inequality. The part
from $1$ in the first factor sums geometrically on either side of
$N$, giving $O(N^{-1/2})$. The part from $D^2/X$ contributes
$O((N/X)^{1/2}\ln X)$. This proves (1).

For $A=1$ the latter part obeys the same bound. For $D<N$ the first
part gives $O(1/D)$ in mean square. When $D<P^2/2$ only primes
$q>P$ occur, so this improves to $O(1/(D\ln P))$ by the prime
counting upper bound. Summing square roots starting at $D>P/2$
gives $O((P\ln P)^{-1/2})$, including the contribution from
$D\ge P^2/2$. This proves (2).
