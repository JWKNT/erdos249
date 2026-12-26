# An unconditional upper bound from the twelve offsets

Use the [disjoint-list statistic](paired-disjoint.md#1-the-statistic) and the [omitted-prime estimate](paired-poisson.md#1-statements). Keep the original two positions, signs and odd pairing. Put
$$
 b=\ln 2,\qquad B=\ln m,\qquad
 \rho=\exp(-1/(8b))=0.83498887288\ldots,\qquad h=3H.
$$
The indices $t=3n-3+j$ in the scan form a consecutive interval $[U,V]$ of integers since $4\mid n$ and $0\le j\le11$. Write $C_i(t)=C_i(n,j)$.

## 1. Results on the observed averages

* **Unconditionally**, at every sufficiently large integer scale, for every allowed strict pair and step, and **separately for each** $i=0,1$,
$$
             \min_{U\le t\le V} C_i(t)
                 \le \rho+O\left(\frac{\ln B}{\sqrt B}\right).      \tag{1}
$$
  The same upper bound holds on every subinterval of length $5Nh$. If $S$ is rational, the omitted-prime estimate gives equality up to the stated error for every individual test.
* If $S$ is irrational, at unbounded integer scales every allowed strict pair and step satisfies
$$
                 \min_{U\le t\le V} C_i(t)\le 500/B
                        \qquad (i=0,1).                           \tag{2}
$$
  Thus the threshold $1/2+o(1)$ in the earlier necessity argument drops to $o(1)$. The constant 500 is for convenience.
* **Unconditionally**, fix $0<\epsilon<1$. If a single $C_i(t)>\rho+\epsilon$ with $t\le V-5Nh$, there are $\gg \epsilon^3 N/\ln(2/\epsilon)$ distinct tests satisfying $C_{i'}\le 500/B$ for **each** choice $i'=0,1$. There are at least that many distinct times with forbidden outputs in the original scan.

The key point is that even weak positive lower bounds throughout an interval force a short period in the progression index for the phases of the long sums, to exponential precision. The unknown period can be accommodated by the uniform prime estimate. We have no unconditional proof of (2) at unbounded scales or of the excess required in the last assertion.

## 2. Moving arcs and gaps

Write $e(y)=\exp(2\pi i y)$ and set
$$
 d(t)=D_\infty(0),\qquad
 M(t)=\frac1N\sum_{N\le r<2N}e(D_L(2r)).
$$
In a formula at index $t$, all lists use that $n,j$. Translating by $a h$ translates their progression index by $a$. In particular $D_\infty(a)=d(t+ah)$. These definitions extend past the ends by using the same lists. Shifting $t$ by one drops one integer slot after doubling, so
$$
 d(t+1)\equiv 2d(t)\pmod1,\qquad
 |M(t+2a h)-M(t)|\le 2a/N\quad(0\le a\le N).                 \tag{3}
$$
The second bound just slides the averaging interval. For each reference we have $|D_m(i)-d(t+i h)|\le60/B$ eventually. Indeed the [elementary bound on the sieve](paired-disjoint.md#2-disjointness-and-exact-cancellation) gives $V(a)\le4X\ln(4X)/(P\ln P)$ through $4X$, and there are two positive and two negative terms per slot. Multiply by $2^{-m}$ and use $2^m>X$, $P=m/10$ and the negligible geometric remainder after another $m$ slots. Hence
$$
 \left|C_i(t)-\Re\big(M(t)e(-d(t+i h))\big)\right|
                        \le 120\pi/B .                         \tag{4}
$$

Put $D=\lceil\log_2(8B)\rceil$. Suppose for one fixed $i$ that $C_i(t)>500/B$ on an integer interval $[u,v]\subset[U,V]$ with $R=v-u-2Dh>D$. We claim that some $0\le a<a+k\le D$ satisfy
$$
 \left\|d(u+(2a+i+2k)h)-d(u+(2a+i)h)\right\|\le 2^{D-R}.       \tag{5}
$$
Here $\|\cdot\|$ denotes distance to an integer. Indeed at each $t=u,\ldots,u+R$ the $D+1$ points
$$
                      d(t+(2s+i)h)\bmod1,\qquad 0\le s\le D,
$$
all have projection greater than $1/B$ on the direction of $M(t)$ by (3), (4) and $|M(t)|\le1$. They lie in an arc of length at most $\arccos(1/B)/\pi\le 1/2-1/(\pi B)$.

If two points ever coincide, they already coincided initially since doubling is injective on each of these arcs. Otherwise doubling preserves their cyclic order. Label each circular gap by its ordered pair of endpoints. At each time exactly one gap has length at least $1/2+1/(\pi B)$. Call it large. All other lengths double at the next time, and the large length $g$ becomes $2g-1$. This follows by lifting the short containing arc to a real interval and doubling it.

Every time a label is large with at least $D$ further steps available, it must be large again within those steps. Otherwise its length after $D$ steps would be $2^D(g-1/2)>1$. Thus every label ever large up to time $u+R-D$ recurs among the last $D$ times. There are at most $D$ such labels. Some gap therefore only doubles for the first $R-D$ steps and starts at length at most $2^{D-R}$. This proves (5).

## 3. Averaging over the short period

By doubling (5), whenever $w\ge u+(2a+i)h$,
$$
            \|d(w+2kh)-d(w)\|
                  \le 2^{w-u-(2a+i)h+D-R}.                    \tag{6}
$$
In particular the error is at most $2^{D-2m}$ for
$$
            u+(2D+1)h\le w\le v-2Dh-2m .                       \tag{7}
$$
Whenever $w=t+2rh$ stays in (7) for a consecutive block of $r$ in $[N,2N)$, (6) shows that $e(d(w))$ differs by $O(N2^{D-2m})$ from a constant of modulus one on each class modulo $k$ in the block. This uses $k\le D$, so every prime dividing $k$ is at most $P$ for large $m$.

For (1), take any $[u,v]$ of length $5Nh$ inside the scan. If some $C_i\le500/B$ there, the upper bound follows. Otherwise (7) contains $w=u+2rh$ for every $N\le r<2N$. At $t=u$ write
$$
                 e(D_L(2r))=e(d(t+2rh))e(-T_j(r)),
\quad T_j(r)=D_\infty(2r)-D_L(2r).
$$
On each residue class modulo $k$, the second factor has mean $\rho+O((\ln B)/\sqrt B)$ by [the uniform prime estimate](paired-poisson.md#1-statements), since $N/D\gg\exp(2B^2)$. The triangle inequality yields $|M(u)|\le\rho+O((\ln B)/\sqrt B)$. Both observed averages at $u$ are at most $|M(u)|$. This proves (1).

## 4. Passing between scales

Apply (5) with $[u,v]=[U,V]$. The [affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation) gives
$$
 \|2^\mu Q_k S\|\le 2^{D-R},\qquad
 \mu=U+(2a+i)h,\qquad
 Q_k=(2^G-1)(2^h-1)(2^{2kh}-1).
$$
Here the affine part of $Z_\infty$ contributes the same first difference at both progression indices.

If (2) fails at every sufficiently large scale, choose such an offending gap, step and reference at each scale. The last bound gives rational approximants $p/(2^\mu Q_k)$ with errors at most $2^{D-R-\mu}/Q_k$. At consecutive scales write primes on the second set of parameters. We have
$$
 R=.078X+o(X),\qquad |\mu'-\mu|=o(X),\qquad
 \log_2 Q_k\le .075X+o(X)
$$
since $Dh=o(X)$. Multiplying the difference of the two approximants by $2^{\max(\mu,\mu')} Q_k Q'_{k'}$ gives an integer of absolute value at most $2^{-.003X+o(X)}$. They agree eventually and tend to $S$. This proves (2).

## 5. How one excess forces many small values

Take $t\le V-5Nh$ and fix $i'$ independently. We shall use only $|M(t)|>\rho+\epsilon$, which follows from the hypothesis of the third assertion.

### The omitted phases on consecutive pairs

Fix an integer $F\ge 2$ independent of $X$. For $r$ uniform in $[N,2N-F]$, the $F$ phases
$$
                         (T_j(r+s))_{0\le s<F}
$$
converge jointly modulo one to **independent** variables, each with mass $\rho$ at zero and the rest uniform. This holds for the omitted phases alone.

Indeed take any fixed integer Fourier vector $(k_s)$ with $\ell$ nonzero entries. In the [prime argument](paired-poisson.md#2-reduction-to-individual-large-primes) use $A=1$ and include the labels of each active coordinate, using its own multiplier $k_s$. The linearization errors sum to $o(1)$. With $a$ denoting the slot index, the possible differences between arguments now have the form
$$
     (2(s-s')+u-u')h+(v-v')G+a-a',
      \qquad u,u',v,v'\in\{0,1\}.
$$
Distinct labels give nonzero differences, by the exclusion at $p_*$ if $v\ne v'$, and by $h$ exceeding the slot range otherwise. There are still only $O_F(K)$ distinct differences for $K$ slots. Thus [discarding collision primes and replacing the prime record by independent residues](paired-poisson.md#3-which-primes-can-have-two-labels) costs $o(1)$ as before, replacing $4K$ by $4\ell K$ labels. In the logarithm of the resulting product the linear terms add over the active coordinates, with Taylor error $O_F(K^2\sum_{p>P}p^{-2})=o(1)$. Each coordinate contributes $\ln\rho+o(1)$ by [the prime sum estimate](paired-poisson.md#4-the-poisson-exponent-and-cancellation). This proves the joint Fourier limit $\rho^\ell$, uniformly in the original test.

### A restriction on cyclic order

Call a block starting at $r$ good if every test $C_{i'}$ on the integer interval
$$
                [\,t+(2r-i')h,\ t+(2r+2F-i')h\,]                 \tag{8}
$$
exceeds $500/B$. The interval lies in $[U,V]$. Put $y_s=d(t+2(r+s)h)\bmod 1$ for $0\le s<F$. On a good block, for every $0\le w\le 2h$ the points $2^w y_s$ lie in a common arc shorter than a semicircle, by (3) and (4) as in Section 2, using $2F/N=o(1/B)$. Hence multiplication by $2^{2h}$ preserves cyclic order and is injective on these points. It sends $y_s$ to $y_{s+1}$ through $s=F-2$.

It follows that the order of the $y_s$ going around the circle from $y_0$ is one of $O(F^2)$ permutations, using increasing index to break ties. To see this, first suppose all are distinct. Extend $y_s\mapsto y_{s+1}$ for $s<F-1$ to an increasing circle homeomorphism by linear interpolation on the arcs. After moving $y_0$ to zero, use an increasing lift $f$ satisfying $f(x+1)=f(x)+1$. Put $x_s=f^s(0)$, $a_s=\lfloor x_s\rfloor$. For $1\le l,s<F$,
$$
                         l a_s < x_{ls}< s(a_l+1),
$$
by iterating $a_s<x_s$ and $x_l<a_l+1$. Choose $\theta$ strictly between $\max_s a_s/s$ and $\min_l (a_l+1)/l$ over these positive indices. Then $\lfloor s\theta\rfloor=a_s$ and the order of the fractional parts of the $x_s$ equals that of the $s\theta$. Indeed for $s>l$ the position of $x_s$ relative to $x_l+z$ for any integer $z$ is the position of $x_{s-l}$ relative to $z$ by applying $f^{-l}$. The same comparisons hold for $s\theta$.

If any points coincide, injectivity allows us to pull the first repetition back to $y_0$. The sequence repeats a cycle of $p<F$ distinct points, and the shift acts by rotation on their cyclic ordering. Thus the same description holds with $\theta$ an integer multiple of $1/p$. As $\theta$ varies modulo one, the orders change only at rationals of denominator below $F$, giving the claimed count.

### Correlation with the ordered points

Put $Z_s=e(-T_j(r+s))-\rho$ and let $W$ be the largest absolute partial sum of the $Z_s$ in any of these orders, including the full sum. On every good block, summation by parts gives
$$
 \left|\frac1F\sum_{s=0}^{F-1}e(y_s)e(-T_j(r+s))\right|
                        \le \rho+\frac{1+2\pi}{F}W.              \tag{9}
$$
Indeed the total variation of $e(y_s)$ in cyclic order is at most $2\pi$.

As $W$ is a continuous function of the omitted phases alone, its mean over $r$ tends to the expectation for the independent limiting variables. This expectation is $O(\sqrt{F\ln(2F)})$. For each of the $O(F^3)$ partial sums in the maximum the real and imaginary parts have exponential moments at real $\lambda$ bounded by $\exp(F\lambda^2/2)$. Each independent summand is centered and supported in an interval of length two, so its log moment generating function has second derivative at most one by the variance bound under exponential tilting. The expected maximum of the signed real and imaginary parts is therefore at most $\ln(O(F^3))/\lambda+F\lambda/2$ for $\lambda>0$, by summing the exponential moments. Take $\lambda=\sqrt{\ln(2F)/F}$ and use the bound of $\sqrt{2}$ times that maximum for $W$.

Averaging the complex block sums in (9) over all $r$ reproduces $M(t)$ up to $O(F/N)$ by the endpoints. Using the trivial bound one on bad blocks yields
$$
 |M(t)|\le \rho+O\left(\sqrt{\frac{\ln(2F)}F}\right)
              +\Pr(\text{bad block})+o_F(1).
$$
Choose $F$ a sufficiently large constant multiple of $\epsilon^{-2}\ln(2/\epsilon)$, rounded up. For large scales at least $\epsilon/2$ of the blocks are bad. By greedily taking the earliest remaining bad block and skipping the next $2F$ possible starts each time, we obtain $\gg\epsilon N/F$ intervals (8) separated by at least $2Fh$. Each contains a distinct test with $C_{i'}\le500/B$.

For large scales each such value is below $.60$. The [disjoint-list implication](paired-disjoint.md#1-the-statistic) gives more than $.015N$ distinct hitting times if even one test has no reference hit. Otherwise all the selected tests have a reference hit. Their reference times are disjoint by the spacing, giving the claimed count in this case as well.
