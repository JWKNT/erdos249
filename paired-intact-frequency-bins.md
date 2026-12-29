# Fourier energy after grouping neighboring frequencies

At every pair of consecutive starts the intact exponent bound
continues to hold after grouping the whole Fourier grid into
$n$ intervals, **adding the energies in each interval before
sorting**, and deleting any prescribed collection of intervals
up to the bound below. One may first multiply the frequencies
by any common integer through $N/n$. This puts no divisibility
restriction on the number or length of the intervals.

The proof uses a local estimate on **every** sufficiently long
arithmetic progression of the original rows. A short Fourier
transform with a smooth weight bounds the leakage between
intervals. Averaging the starting row then relates the local
estimates to the actual energies on all rows.

## 1. Frequency bins

Use [Incidence §1](paired-intact-incidence.md#1-statements) on
the original odd pairing with either of its factorizations
$w=\prod_{i=1}^d g_i$. In particular $d=3$ at two consecutive
starts, and $u=1/4$ gives the original intact first harmonics
with cutoff $L$. Their two reference rotations do not affect
the estimates. Use
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad T=\sqrt B,
 \quad N=\lfloor X^{.8}\rfloor,\quad
 \widehat g(s)=\mathbb E_{N\le b<2N}g(b)e(-sb/N),\\
 \exp(m e^{-V_0 T})\le n\le N,\quad v=T^{-1}\ln(m/\ln n),
 \qquad q=(u+v)/T,\quad Q=q\ln n
 \end{gathered}
$$
with $V_0>0$ fixed, $n$ integral and $e(x)=\exp(2\pi\mathrm i x)$.

Fix any integer $1\le D\le N/n$. On each list independently
choose any offset $\theta$ and group the frequencies into bins
$$
  I_y=\{s\bmod N:\lfloor n\{Ds/N+\theta\}\rfloor=y\},
        \quad 0\le y<n,\qquad
  t_y(g)^2=\sum_{s\in I_y}|\widehat g(s)|^2 .
$$
Take $0<\delta\le1$ fixed. Discard at most
$$
                M=\exp((2\delta/d+o(1))Q)
$$
bins on each list, arbitrarily and independently. Sort the
remaining values of $t_y$ in decreasing order $c_1^*,\ldots,c_n^*$,
padding by zeros. Write
$$
    R_r^*(g)=\sum_{\ell=1}^n\min(\ell,r)(c_\ell^*)^2,\qquad
    E_r^*(g)=\sum_{\ell>r}(c_\ell^*)^2.
$$
Then uniformly
$$
 \boxed{\displaystyle
   \max_{1\le i\le d,\ 1\le r\le n}
     \left(\tfrac12\ln R_r^*(g_i)-(1-\delta)q\ln r\right)
                   \ge(\delta/d-o(1))Q.}                       \tag{1}
$$
One can replace $R_r^*$ by $r E_r^*$ and use $r<n$.
Indeed $R_r^*=\sum_{l=0}^{r-1}E_l^*$, $E_0^*\le1$, so
$R_r^*\le1+(1+\ln n)\max_{1\le l<r}l E_l^*$, with an
empty maximum taken to be zero. We use $\ln0=-\infty$.

In particular even a union of $M$ arbitrary arcs of length
$1/n$ in the variable $Ds/N\bmod1$ can be discarded, since
each meets at most three bins. Setting $\delta=1$, at least
one of the lists has total remaining energy at least
$n^{-1}\exp((2/d-o(1))Q)$. These lower bounds do not establish
a departure from the true omission.

## 2. A local estimate on an arbitrary progression

Put $W=\lfloor n/3\rfloor$. Use any
$$
       b=b_0+D l,\qquad 0\le l<W,\qquad N\le b<2N.
$$
With $\psi$ the weight of [Energy (6)](paired-intact-wiener-energy.md#3-many-separated-tests-after-smoothing)
using length $W$, let $f_i(l)=\psi(l)g_i(b_0+D l)$.
Thus $0\le\psi\le1$ with total variation at most two.
Discard any $m^{O(1)}M$ frequencies from each normalized
$W$-point Fourier transform and write $R_r(f_i^-)$ for
the statistic on the remaining individual Fourier magnitudes.
We claim
$$
 \max_{i,\ 1\le r\le W}
   \left(\tfrac12\ln R_r(f_i^-)-(1-\delta)q\ln r\right)
                     \ge(\delta/d-o(1))Q.                      \tag{2}
$$

Here are the details of transferring
[Cosets §§2–5](paired-intact-incidence-cosets.md)
to this setting, with its deleted cosets just singletons.
Replacing $n$ by $W$ in $q,Q$ changes $q\ln r,Q$ by $o(Q)$,
and $O(\ln m)=o(Q)$ allows the additional polynomial cost
in the number discarded. Fix $0<\eta<1/2$ and use the
target rank $n'=\lfloor W^{1-\eta}\rfloor$ and corresponding
$q',Q'$ as there.

### The model and error on this interval

Write $Y=X2^{-j}\asymp m\exp(uT)$ as in Incidence.
Use the model of [Wiener §2](paired-intact-wiener.md#2-the-model-and-a-bound-for-all-numerators-at-one-denominator)
with $l$ as the row variable and fixed divisibility for
primes dividing $2hD$. Thus each label has row stride
$2hD$ and the same four offsets as before. The fixed product
at any label is $\gg 1/B$ by Mertens, since primes above
$P=m/10$ dividing the new stride have total reciprocal sum
$O(1/B)$ by the logarithm of the stride. The total amplitude
is $O(Y)$ and its total variation is $O(YhDW/X)$, still
$X^{-.055+o(1)}$ or smaller. The uniform tail cost after
$3m$ extra slots is $O(Y2^{-3m})$.

Stop the expansion at product $W$. For
$\epsilon_0=(u+V_0+3)/T$ the coefficient cost in Wiener §2
is at most
$$
    W^{\epsilon_0}m^{O(1)}
          \exp\big(O(Y e^{-\epsilon_0 B}/(\epsilon_0 B))\big)
                        =W^{o(1)}
$$
by $\ln W\gg m\exp(-V_0T)$. The extra primes made fixed
can only decrease the sum defining $v_0$ there. Thus
for a product $D'$ of variable primes the total absolute
transfer error over primitive characters at $D'$ is
$D' W^{-1+o(1)}$ by Wiener (4). This also holds with
$\psi^{d+1}$ in the averages by bounded variation.

### Lower model values and incidence

Take the primes and local characters of Incidence §2 using
the new coefficients and omitting primes of $D$. This additional
exclusion costs $O(m)$ primes out of $\asymp Y B^9$.
The four-column separation is unchanged, as one reindexes
the frequency at a prime $p$ by the unit $2hD\bmod p$.
In detail the column norm $A$ of
[Profile §1](paired-intact-wiener-profile.md#1-a-signed-functional-on-a-large-prime)
is still $\gg Y/B$ by its first coefficient. The sum of
absolute amplitudes is $O(A\ln B)$ by bounding the first
$O(\ln B)$ slots by $A$ per column and using geometric
decay thereafter. Hence the same lower bound for the mean
$F_p$ and upper bound on its maximum apply.

The pointwise model calculation of
[Quantiles §2](paired-intact-wiener-quantiles.md#2-pointwise-model-values)
therefore gives modulus at least
$\exp(-k\ln(Y B^{10})-o(Q'))$ at each of the targets
of Incidence §2 with $k$ primes. Indeed its smallness
bounds on the mixed differences only require the above
amplitude bounds and $k\le(\ln N)/B$. The other variable
primes have the same upper bounds for hits and for expected
reciprocal mass. The continuous average uses $\psi^{d+1}$
of mean bounded away from zero by Jensen, and the variation
estimate remains exponentially small. These are the same
inputs to the model calculation as for the original rows.
In particular the nonvanishing argument of
[Wiener §4](paired-intact-wiener.md#4-extracting-an-absolute-coefficient-sum-at-each-denominator)
still works. After freezing and linearizing, each local
expectation differs from one by $O_u(T/p)$ for retained
primes between $P$ and $m e^{(u+2)T}$. The sum of these
bounds is $O_u(1)$ by the reciprocal prime estimate,
and deleting primes of $D$ from this product preserves that
bound. The fixed factors enter in the coefficients and
the constant rotation.

Use the smoothed tests with weight $\psi$ on the product
of the $f_i$, which is $\psi^d w(b_0+D l)$. Thus the
combined weight in the preceding calculation is indeed
$\psi^{d+1}$. As in Cosets §2 the summed transfer error is
$W^{-1+o(1)}\sum_{D'}D'=o(1)$ since $n'\le W^{1-\eta}$.
The separation and target counts there apply with row count
$W$ and the trivial subgroup. The rest of Cosets §§3–5
uses only these tests, the bound $|f_i|\le1$, and the
frequency grid. In its recovery argument $\ln m=o(\ln n')$
and the same power slack holds between $n'$ and $W$.
Letting $\eta$ decrease to zero proves (2).

## 3. Passing from local lists to grouped energies

Fix one factor $g$ and its bins, and define $f$ as above
even on cyclic row translates, using $g$ periodically modulo
$N$. On the local grid of size $W$ delete a frequency
$a$ whenever
$$
          \|a/W-Ds/N\|\le m^2/W
$$
for some $s$ in a discarded bin. Each such bin costs
$O(m^2)$ local frequencies because its image lies on
an arc of length $1/n$. This deletion is fixed before
choosing $b_0$. We claim that for any $r\le W$
$$
     \mathbb E_{b_0\bmod N} R_r(f^-)
          \ll m^2 R_r^*(g)+W(C/m)^{2m}.                       \tag{3}
$$

For each undeleted $a$ the mean square of its Fourier
coefficient, by orthogonality in $b_0$, is
$$
          \sum_{s\bmod N}|\widehat g(s)|^2
                        |K(Ds/N-a/W)|^2,
   \qquad K(x)=\mathbb E_{0\le l<W}\psi(l)e(xl).
$$
For each $s$ the sum of the squared kernel over $a$ is
at most one by Parseval, and
$|K(x)|\le(C/m)^m$ for $\|x\|>m^2/W$ by Energy (6).

Give the undeleted $a$ the priority of the highest-ranked
retained bin within distance $m^2/W$ of $a/W$, using distance
to the set of images $Ds/N$ of its elements. Sort according
to this priority, putting frequencies without such a bin last.
If the bin containing $s$ has rank $\ell$ and $a$ is within
range of $s$, then $a$ has order at most $O(m^2\ell)$, by
the same interval count as for the deletion. Hence its weight
truncated at $r$ is at most $O(m^2)\min(\ell,r)$.
All undeleted frequencies are out of range for every $s$
in a discarded bin.
The weighted sum in this fixed order majorizes $R_r(f^-)$
since sorting in decreasing magnitude minimizes it.
Using the two kernel estimates and $\sum_s|\widehat g(s)|^2=1$
now gives (3).

At least half the cyclic origins $b_0$ give an ordinary
progression inside the original rows since $WD\le N/3$.
For each such origin (2) applies to the indicated deletions.
Round its maximizing rank up to the next dyadic rank capped
at $W$, losing at most $O(1)$ by monotonicity. Some one
index $i$ and rank $r$ then attain that lower bound on at
least a fraction $\gg1/\ln W$ of all cyclic origins.
Apply (3) there, using nonnegativity at all other origins.
Taking logarithms costs $O(\ln m)=o(Q)$, and the kernel
remainder tends to zero. This proves (1).
