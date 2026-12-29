# Simultaneous congruences at neighboring Möbius cutoffs

Use the **same fair bits** on the starts at every cutoff.
On a block of order $\sqrt X/\log X$ nearby cutoffs we obtain
a joint law with exponentially small relative error. For a
common length, only a bounded number of the isolated squarefree
cutoffs need be set aside. Differences from the first cutoff
require no such exceptions. We also treat varying lengths and
conditioning on earlier integer sums.

The bits aggregate the readings of one fixed original row.
The estimates preserve the original odd pairing. They allow
equality of the unmodified actual and omitted units.

## 1. Setup

Use [Aggregate Law §1](paired-intact-aggregate-law.md) at any
legal step, gap, row and reference. Write
$$
 \begin{gathered}
 M=\sqrt X,\quad m=1+\lfloor\log_2 X\rfloor,\quad
 I=[2.56X,2.60X]\cap\mathbb Z,\quad (Tf)(n)=f(n+1),\\
 \mathcal B(T)=(T^h-1)(T^G-1)(T^{2rh}-T^{ih}),\qquad
 f_d(n)=(n/d)\mathbf1_{d\mid n},\\
 R_D=\mathcal B(T)\left(\varphi-\sum_{d\le D}\mu(d)f_d\right),
 \qquad Z_D(t)=\sum_{v\ge1}2^{-v}R_D(t+v),\\
 c_{D,K}(t)=\sum_{v=1}^K 2^{K-v}R_D(t+v),\qquad
 B_{D,K}=\sum_{t\in I}\xi_t c_{D,K}(t)\pmod {2^K},
 \end{gathered}
$$
where $\xi_t$ are independent fair bits. Thus $Z_D(t)$ is
the complete large-divisor remainder and
$\theta_{D,t}\equiv Y_t+Z_D(t)\pmod1$ with $Y_t$ the unchanged
actual minus omitted reading.

Fix $A\ge1$, set $H=\lceil(2A+20)m\rceil$, and let
$[L,L+w]\subset[.01M,.011M]$ be any integer block with
$1\le w\le c M/m$. The positive constant $c$ is sufficiently
small in terms of $A$. Let $\nu_0=ih$, the first exponent of
$\mathcal B$ with coefficient $-1$. Call $L<D\le L+w$
eligible when

* $D$ is squarefree and $w\tau(D)\le cM$, where $\tau$ is the
  number of divisors,
* $D$ divides no nonzero $\nu-\nu_0+a$ with
  $\nu\in\operatorname{supp}\mathcal B$ and $|a|\le3H$.

Uniformly for $w\ge X^{.3}$ the eligible count is
$(6/\pi^2+o(1))w$. Indeed the second exclusion costs
$X^{o(1)}$ by the divisor bound and the squarefree count has
error $O(\sqrt M)$. For a uniform integer in the block, the
number of distinct prime factors $\le M^{1/4}$ has expectation
$\ln m+O(1)$ and variance $O(\ln m)$ by summing the single
and pair divisibility counts with total rounding error
$O(M^{1/2}/w)$. At most four further primes occur. Thus on all
but $o(w)$ squarefree integers $\tau(D)=2^{\omega(D)}\le m$.
For blocks with $w\max_{d\le M}\tau(d)\le cM$ the first
exclusion beyond squarefreeness is vacuous.

## 2. Joint laws

For **each** common $1\le K\le H$, put $Q=2^K$. Relative
error $\delta$ from uniform means that each atom has probability
$(1+O(\delta))$ times its uniform mass.

1. The vector $(B_{D,K}-B_{L,K})_D$ over **all** eligible
   cutoffs is exactly uniform. This also holds replacing $K$
   by an arbitrary prescribed length $1\le K_D\le H$ at
   each cutoff in both terms.
2. Given $0<\varepsilon<1/2$, discard at most
   $\lceil(10A+110)/\varepsilon\rceil+1$ eligible cutoffs.
   The vector $(B_{D,K})_D$ on all remaining indices is uniform
   with relative error at most $\exp(-X^{1/2-\varepsilon})$.
   The exceptions can depend on $K$.

There is also one set of $O_A(m^2)$ exceptions valid for
**every prescription** of one length $1\le K_D\le H$ per
remaining cutoff. The vector $(B_{D,K_D})_D$ has relative
error $\exp(-\Omega_A(M))$ on its full product. We prove
this in §5, with extra conditioning.

### Isolated jumps

As in [Sparse Supports §1](paired-intact-aggregate-sparse.md),
take quotients $u$ such that $n=Du-\nu_0$ lies in the middle
half of $I$. These are $\asymp M$ consecutive integers at
$u\asymp M$. For each eligible $D$ retain those $u$ satisfying
$$
 d\mid n+\nu+a,\quad L<d\le L+w,\quad
 \nu\in\operatorname{supp}\mathcal B,\quad |a|\le3H
     \quad\Longrightarrow\quad (d,\nu,a)=(D,\nu_0,0).
$$
At most $\epsilon_0 M$ are lost, where $\epsilon_0>0$ is
arbitrarily small fixed before $c$. For $d=D$ this follows
by eligibility and the spacing from $\nu_0$ to the other
exponents, at least $\min(h,G)\gg m^{1.08}$. For $d\ne D$
write $g=(d,D)$. There are $O_A(1+m/g)$ possible shifts
$a$ for each $\nu$, and $O(g)$ quotients per shift by the
congruence modulo $d/g$. The total loss is
$$
   O_A\left(\sum_{d\ne D}(m+(d,D))\right)
       \ll_A w(m+\tau(D))\ll_A cM,
$$
summing each divisor of $D$ over nonzero multiples among
the differences $d-D$.

All intervals $[n-H,n-1]$ from retained $(D,u)$ are disjoint.
At $t=n-j$ with $1\le j\le H$ we have the exact identity
$$
 R_d(t+v)-R_L(t+v)
   =\mu(D)u\,\mathbf1_{d\ge D}\mathbf1_{v=j}
       \qquad(L\le d\le L+w,\ 1\le v\le H).                 \tag{1}
$$

## 3. Common length and bounded exceptions

Put $\mathcal E(f)=\sum_{t\in I}\|f(t)\|^2$ for turns $f$,
with distance to integers. For a vector $k$ of residues
modulo $Q$ on the eligible cutoffs write
$$
   f_k(t)=\sum_D k_D c_{D,K}(t)/Q,\qquad u_k=\sum_D k_D\bmod Q.
$$
Every nonzero $k$ satisfies
$$
            \mathcal E(f_k-u_k c_{L,K}/Q)\ge\kappa M           \tag{2}
$$
for a fixed $\kappa>0$. In fact take the largest active $D$
and $j=1+\nu_2(k_D)\le K$. By (1) this turn is $1/2$
at every retained odd quotient for that $D$ and $j$.

Write $e(x)=\exp(2\pi\mathrm i x)$. Independence gives
$$
    |\mathbb E e(\sum_t\xi_t f(t))|
       =\prod_t|\cos(\pi f(t))|\le \exp(-2\mathcal E(f)).
$$
The relative error from uniform is bounded by the sum of
the moduli of the nontrivial Fourier coefficients. There
are at most $Q^w\le\exp(O_A(cM))$ coefficients. In part 1
each nontrivial coefficient is exactly zero by the half-turn
above, which still occurs at the largest active cutoff for
varying lengths.

Distinct vectors of energy $\mathcal E(f_k)<\kappa M/5$
have distinct $u_k$, by (2) and the triangle inequality
for $\sqrt{\mathcal E}$. To eliminate those of energy
below $X^{1/2-\varepsilon}$, whenever a nonzero such $k_i$
exists on the current set, remove a coordinate where $k_i$
has maximum additive order. Extend all vectors by zero
to the original set of coordinates. Put $o_i$ equal to
the order of $u_{k_i}$. We have $o_i\ge2$ and the deleted
coordinate has order at least $o_i$, since all orders are
powers of two.

Let $T_0=\lfloor X^{\varepsilon/4}\rfloor$. On any bounded
number of successive choices (bounded in terms of $A$ and
$\varepsilon$), the map
$$
 (b_i)\longmapsto \sum_i b_i u_{k_i}\pmod Q,
           \qquad 0\le b_i<\min(T_0,o_i)
$$
is injective. A collision gives a combination
$\sum_i(b_i-b'_i)k_i$ of total zero which is nonzero at
the first differing deleted coordinate. Its energy is
$O_{A,\varepsilon}(T_0^2 X^{1/2-\varepsilon})=o(M)$,
contradicting (2). At most one of these choices can have
$o_i\le T_0$, as two such totals generate a subgroup of
order the larger of their orders. And
$n=\lceil(10A+110)/\varepsilon\rceil$ choices of order
$>T_0$ are impossible since $T_0^n>2^H$. This proves the
deletion bound. The total relative error left is at most
$$
    Q\exp(-2X^{1/2-\varepsilon})
       +Q^w\exp(-2\kappa M/5)
       \le \exp(-X^{1/2-\varepsilon}),
$$
as required.

## 4. Earlier integer records and the complete remainder

For each eligible cutoff $D$ form the record
$$
 \mathcal R_D=
 \left(\left(\sum_{t\in I}\xi_t R_d(t+v)\right)_
                 {L\le d<D,\ 1\le v\le H},\
                    \sum_{t\in I}\xi_t v_t\right),             \tag{3}
$$
where $v_t$ are arbitrary fixed elements of a finite abelian
group $\mathcal F$ with $\log_2|\mathcal F|\le m^2$.
The exact integers cover **all** earlier cutoffs in the block.
Allow arbitrary fixed turns $y_t$ and write $Y_*=\sum_t\xi_t y_t$.

Outside $O_A(m^2)$ eligible cutoffs the following estimates
hold simultaneously with $\lambda_A>0$ independent of small
enough $c$. Take any record value $v_*$ and integer $|a|\le X^A$.
For $1\le K\le H$, $k\not\equiv0\bmod 2^K$,
$$
   \left|\mathbb E\mathbf1_{\mathcal R_D=v_*}
       e(k B_{D,K}/2^K+aY_*)\right|\le e^{-\lambda_A M}.        \tag{4}
$$
For integers $0<|\ell|\le X^A$,
$$
   \left|\mathbb E\mathbf1_{\mathcal R_D=v_*}
      e\left(\ell\sum_t\xi_t Z_D(t)+aY_*\right)\right|
                     \le e^{-\lambda_A M m}.                   \tag{5}
$$

For actual conditioning divide by the probability of the record.
Its number of values is at most $\exp(O_A(wm^2+m^2))$, since
the integer sums are polynomial in $X$. In (5) the conditional
estimate with half the exponent holds except on records of
total probability $\exp(-\Omega_A(Mm))$. In (4) we have the
same conclusion at scale $M$ if $w\le cM/m^2$, or in the full
block when retaining only one preassigned $B_{d,K_d}$ per earlier
cutoff plus the group observation. In the latter case there
are only $\exp(O_A(cM+m^2))$ record values.

### Character tests

Read the integer coordinates of (3) modulo $2^J$,
$J=H+5m$, preserving them exactly by their $O(X^3)$ size.
Inverting record conditions averages over characters, so
it suffices to bound the energy of every phase of the form
$$
 f_i(t)=\sum_{L\le d\le D_i}\sum_{v=1}^H
       \alpha_{idv} R_d(t+v)+a_i y_t+\chi_i(v_t),               \tag{6}
$$
where $\chi_i$ is an additive character into the circle and
all $\alpha_{idv}$ lie in $2^{-J}\mathbb Z/\mathbb Z$.
At the last index $d=D_i$ use

* $k_i2^{-v}\mathbf1_{v\le K_i}$ in (4), with
  $k_i\not\equiv0\bmod 2^{K_i}$,
* $\ell_i2^{-v}$ in (5), where $0<|\ell_i|\le X^A$.

The latter truncation of $\ell_i Z_{D_i}$ has uniform error
$O(X^{-10})$ by the polynomial growth of $R_{D_i}$ and the
choice of $H$. Apply the triangle inequality in
$\sqrt{\mathcal E}$ **before** estimating the exponential
products. Thus the error costs $o(1)$ in the norm.

### Canceling the common part

Treat each case separately. Suppose $n=\lceil C_A m^2\rceil$
eligible cutoffs $D_1<\cdots<D_n$ admit witnesses (6) with
energies below $\eta M$ in the first case, or $\eta Mm$ in
the second. Here $C_A$ is large and $\eta$ small.

Draw a fresh independent fair bit array $(b_i)_{1\le i\le n}$,
recording
$$
  \left(\sum_i b_i\sum_{d=L}^{D_i}\alpha_{idv}\pmod1
                                   \right)_{1\le v\le H},
          \quad\sum_i b_i a_i,\quad \sum_i b_i\chi_i .
$$
The record uses at most $HJ+O_A(m)+m^2\le n/4$ bits, since
the character group has the same cardinality as $\mathcal F$.
Resample the array independently conditional on this record
and put $\delta_i=b_i-b_i'$. The phase $\sum_i\delta_i f_i$
is unchanged if we remove both nuisance terms and replace
each $R_d$ by $R_d-R_L$. On the other hand
$$
 \mathbb E\mathcal E\left(\sum_i\delta_i f_i\right)
                       \le \tfrac12\sum_i\mathcal E(f_i).     \tag{7}
$$
Indeed choose centered representatives at each $t$.
The expected real square of their combination with the
$\delta_i$ equals twice the expected conditional variance
of the combination with the $b_i$, bounded by twice its
unconditional variance.

For each $j$, at $t=D_j u-\nu_0-v$ from (1) the new
combination is $\mu(D_j)u w_j(v)$ with
$$
       w_j(v)=\sum_{i\ge j}\delta_i
                         \sum_{d=D_j}^{D_i}\alpha_{idv}.
$$
Fix the first array. Given the later resampled bits $b'_i$
for $i>j$, the two choices of $b'_j$ give values differing
by the last coefficient $\alpha_{jD_jv}$ up to sign.

In (4), take $v=1+\nu_2(k_j)$. The difference is a half-turn,
so at least one choice has $\|w_j(v)\|\ge1/4$. In (5), use
every integer $v$ between $\log_2|\ell_j|+.1m$ and
$\log_2|\ell_j|+.2m$. The difference $\ell_j2^{-v}$ has
norm $\ge2X^{-.21}$. At least one choice has
$\|w_j(v)\|\ge X^{-.21}$ on at least half those positions.
Call a choice meeting the respective test successful.

With probability $1-o(1)$ at least $.05n$ indices succeed.
Indeed except with probability $2^{-n/4}$ the fiber of the
first array contains at least $2^{n/2}$ arrays. Given that
array, the resample is uniform in the fiber. In decreasing
order of $j$, a failure leaves at most one choice for the bit.
Thus at most $\sum_{s\le .05n}\binom ns2^s\le2^{.35n}$
arrays can give too few successes.

Whenever $\|w_j(v)\|\ge X^{-.21}$, geometric summation over
the original quotient interval gives $\sum_u e(uw_j(v))=o(M)$.
Removing at most $\epsilon_0 M$ terms leaves
$\sum_u\|uw_j(v)\|^2\gg M$ by $1-\cos(2\pi x)\le2\pi^2\|x\|^2$.
All these positions are disjoint by §2. In the two cases
the expected energy is therefore $\gg nM$ and $\gg nMm$,
respectively. Both contradict (7) when $\eta$ is small.
This proves the uniform character bounds and (4)–(5).

## 5. Prescribing a different length at each cutoff

Remove the exceptional indices in §4. At every remaining $D$
choose one $K_D$ between $1$ and $H$. In every nontrivial
Fourier coefficient for $(B_{D,K_D})_D$ use the largest
active index as the last index in (6). The earlier
coefficients are allowed on that grid. Thus each coefficient
has modulus at most $\exp(-\lambda_A M)$, also with any
additional character on $\sum_t\xi_t v_t$.
There are at most $2^{Hw}=\exp(O_A(cM))$ frequencies of
the vector. Inverting the additional character and the vector
therefore gives relative error $\exp(-\Omega_A(M))$, even
conditional on any value of $\sum_t\xi_t v_t$ having
probability at least $2^{-\sqrt M}$. This proves the
simultaneous assertion of §2. It does not assert joint
uniformity at multiple lengths of the same cutoff.
