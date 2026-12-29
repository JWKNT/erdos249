# Joint words for complete slots at every trial

At every legal start, step and gap, the four genuine inputs at
a common slot can have arbitrarily small joint discrepancy on
the original rows. The distance of the slot from the end can
be a **fixed positive fraction** of the bit length. The fraction
is chosen after the target accuracy. The words can then have
linear length. If the fraction tends to zero, there is also a
range with vanishing error and a growing number of complete slots.

We allow the true omissions, a linear row phase, and the prime
incidences determining each tested input to high accuracy except
for one missing prime per input. That prime is the least hit
in a prescribed band. A reciprocal prime sum controls its
contribution at the actual frequency and at all the frequencies
needed for the words.

The consequence in §6 concerns the intact comparison at one
start and a single matched deletion at the next. It leaves
open which of these comparisons gives a strict gain.

## 1. Statement

Use [Disjoint](paired-disjoint.md) with the original odd pairing
and the [Early Bits](paired-intact-early-bits.md) notation.
Write
$$
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad P=m/10,
 \quad h=2p_*\Pi,\quad H=2h,\quad N=\lfloor X^{.8}\rfloor .
$$
The uniform rows are $N\le r<2N$. In particular
$HN/X=X^{-.05573\ldots+o(1)}$. Write $e(x)=\exp(2\pi i x)$
and $[x]_u=\lfloor2^u\{x\}\rfloor$. All statements are
uniform in the legal trial.

There are absolute constants $c_0,c_1,c_2,C>0$ with the
following result. Choose integers $k,R$ and a real number
$\epsilon>0$ with
$$
      1\le k\le R,\qquad R\le \frac{\ln\nu}{10^5},\qquad
      \nu=\epsilon m\ge B^{20},\qquad \epsilon k\le c_0 .
$$
Use any $k$ distinct remote labels $(s_i,j_i)$ with
$$
       m-\nu\le j_i\le m-\nu/2,\qquad
       s_i\in\{0,h,G,G+h\}.
$$
Put
$$
       n_i=t+Hr+s_i+j_i,\qquad U^{(i)}=2^{-j_i}V_P(n_i),
              \qquad \mathbf U=(U^{(1)},\ldots,U^{(k)}).
$$
These are complete proper-divisor inputs inside the original
cutoff $L$. Their addresses are distinct by legality.
For example take all four columns of one slot, or of several
consecutive slots.

Set
$$
  u=\lfloor \nu 2^{-2000R}\rfloor,\qquad
  W=\lfloor c_1\sqrt\nu\rfloor,\qquad Z=2^{2\nu}.
$$
For any fixed real $\alpha$ the report $\mathcal R$ may give
all the following data.

* Give $r\bmod2^u$ and the cell in §2, which determines
  $\alpha r$ modulo one to $O(X^{-.10})$.
* Give all the prime incidences of
  [Early Bits §1](paired-intact-early-bits.md#1-statements-at-the-original-depths)
  before erasure at width $W$ with $a=.1$, and the true floors
  $\lfloor 2^W U_i(t+v)\rfloor$ and
  $\lfloor 2^W A_i(t+v)/X\rfloor$ at both references $i=0,1$
  and every ordinary shift $0\le v\le W$. Here $U_i$ with
  a subscript denotes the original omission.
* At every tested address give all prime incidences through
  $Z$ except for the **least** hit at an eligible prime in
  $$
                       2^{\nu/(12R)}<q\le 2^{\nu/12}.
  $$
  Give the flag of whether there is such an erasure.
  Eligibility excludes divisors of the modulus $D$ in §2
  and of the nonzero differences between tested addresses.

For arbitrary signs and arbitrary rotations of the coordinates
depending jointly on $\mathcal R$, denoting the rotated signed
vector by $\mathbf U'$ and using total variation in the
supremum-over-events convention, we have
$$
 \boxed{\displaystyle
 \left\|\mathcal L_r([\mathbf U']_u,\mathcal R)
       -\mathsf U_u^{\otimes k}\otimes\mathcal L_r(\mathcal R)
 \right\|_{\rm TV}
 \le C\left(\frac{k}{R}+
   \exp\left[-\frac{c_2}{\epsilon}
                  \ln\frac1{\epsilon k}\right]\right) .}       \tag{1}
$$
Here brackets act coordinatewise and $\mathsf U_u$ is uniform
on the $2^u$ words.

Two useful regimes follow.

* Given fixed $k$ and target error $\tau>0$, first choose
  $R$ sufficiently large, then $\epsilon>0$ sufficiently
  small, both fixed. For large scales (1) then gives error
  at most $\tau$ with $u$ a fixed positive fraction of $m$.
* If $\epsilon\to0$, $k=o(\ln\nu)$ and $\epsilon k\le c_0$,
  take $R=\lfloor(\ln\nu)/10^5\rfloor$. The error tends to
  zero and $u\ge\nu^{.98}$ for large scales. For example
  one can use $\nu=m/\ln m$ and all four columns at
  $\lfloor\sqrt{\ln m}\rfloor$ consecutive slots.

The small fixed tolerance in the first assertion need not
tend to zero at a fixed fractional depth.

## 2. Cells and prime records

Take a Dirichlet approximation
$$
        1\le d\le X^{.30},\qquad |d\alpha-a|\le 2X^{-.30},
                          \qquad a\in\mathbb Z.
$$
Give $r\bmod d$ and the piece index in a partition of the
row interval into consecutive pieces of lengths between
$dX^{.20}$ and $3dX^{.20}$. This is the stated cell.
Since $ar/d$ is fixed modulo one, the variation in
$\alpha r$ modulo one within the cell is $O(X^{-.10})$.
Also condition on $r\bmod2^u$. With
$D=\operatorname{lcm}(d,2^u)$, the row is then uniform on
a progression of step $D$ with at least $X^{.18}$ terms
when $c_0<.01$. Tests at primes dividing $DH$ are fixed.
All candidate primes exceed the factors of $H$ and $e^{3W}$.

At each other prime the combined incidence record before
erasure tests $s_p$ distinct residue classes of the
progression parameter. A hit records its class, including
all coincident addresses. We have
$$
  s_p\le 30W+k\quad(p\le e^{3W}),\qquad
  s_p\le k\quad(e^{3W}<p\le Z).
$$
In each cell and dyadic class we may replace the answers
by those from independent uniform residues at these primes
with total variation error
$$
 \ll e^{-cW}+\exp\left[-\frac c\epsilon
             \ln\frac1{\epsilon k}\right]+X^{-.1}             \tag{2}
$$
for an absolute $c>0$, which may decrease from line to line.

To prove this use the even Bonferroni majorants as in
[Early Band §2](paired-intact-early-band.md#2-a-distribution-estimate-for-many-simultaneous-prime-observations).
Split each range with logarithmic upper bound $L_0=3W$
or $2\nu\ln2$ into blocks
$$
              L_0 2^{-j-1}<\ln p\le L_0 2^{-j},
                       \qquad j\ge0,
$$
intersecting with the range in question. By Mertens the
expected number $\mu_j=\sum s_p/p$ of hits in a block
of the independent model is at most $C_0(30W+k)$ or
$C_0 k$, respectively, for an absolute $C_0$.

Let $A=\lfloor c_3/\epsilon\rfloor$. For a sufficiently
large absolute $C_1$ take the least even integer $n_j$
at least $C_1(30W+k+j+1)$ in the low range and at least
$A+C_1(j+1)$ in the high range. We choose $c_3$ small
and then $c_0$ so small that $A/k$ exceeds any required
absolute constant.

Retain lists of at most $n_j$ specified hits per block.
For each such list impose those hits and use the even
inclusion-exclusion sum through order $n_j$ to majorize
the avoidance of all remaining hits. This is nonnegative.
The expected excess summed over lists in the independent
model is at most
$$
                        e^{\mu_j}\mu_j^{n_j}/n_j!.
$$
In fact the hit probabilities of lists ignoring avoidance
sum to at most $e^{\mu_j}$, and the excess on the remaining
primes is bounded by their $n_j$th factorial moment divided
by $n_j!$. The probability of more than $n_j$ hits is itself
bounded by $\mu_j^{n_j}/n_j!$. By $n!\ge(n/e)^n$ the low
bounds sum to $O(e^{-cW})$ and the high ones sum to
$O(\exp[-c A\ln(A/k)])$. For the latter use
$\ln(n_j/(e\mu_j))\ge\tfrac12\ln(A/k)$ and absorb
$e^{\mu_j}$ by the choice of $A/k$. As $c_3$ is fixed
we may also take $\ln(A/k)\ge\tfrac12\ln(1/(\epsilon k))$
by decreasing $c_0$. Multiply the nonnegative majorants
over the blocks. Independence bounds their total excess
by the sum of the block errors up to an absolute factor.

Each expanded term specifies at most $2n_j$ primes per
block, with a class and a tag for hit or inclusion-exclusion.
The logarithm of the product of all specified primes is
at most
$$
                     O_{C_1}(W(W+k)+\nu(A+1))
                                     \le .02\ln X.             \tag{3}
$$
Indeed $\sum_{j\ge0}(1+j)2^{-j}$ is bounded. Choose $c_3,c_1$
sufficiently small after $C_1$ and then $c_0$ sufficiently small.
The number of terms across all retained lists is at most
$X^{.05}$ for large $X$, by summing over squarefree products
up to $X^{.02}$. Each product has at most its divisor count
of tag choices and at most the product itself of class choices.
By CRT each term has probability within $O(X^{-.18})$ of its
independent counterpart. The discarded-list probability in the
true model is bounded by the same factorial moments with the
same negligible rounding cost, using only $n_j$ factors per
block. Thus the total excess on the true rows is bounded by
the independent excess plus the discarded probabilities and
the rounding cost. Comparing the two laws through the expanded
majorants proves (2).

Before conditioning, the genuine floor words may be replaced
by their predictions from the low incidence records with
error probability $e^{-\Omega(W)}$ by
[Early Bits §2](paired-intact-early-bits.md#2-the-prime-records-and-the-exact-floor-observations).
That proof works at this smaller width. The logarithmic cost
of its lists is $O(W^2)$ with small constant relative to
$\ln X$, and $\ln m=o(W)$ for the floor and boundary errors.
We do not need the prediction to hold separately on a rare cell.

## 3. The reciprocal sum

For a dyadic size $2^{\nu/(12R)-1}\le C'\le 2^{\nu/12}$,
an arbitrary interval $I\subset[C',2C']$ and a real
$\Lambda$ with $2^{.44\nu}\le|\Lambda|\le 2^{1.1\nu}$,
we claim
$$
 \left|\sum_{\substack{q\in I\\q\ {\rm prime}}}
               \frac{e(\Lambda/q)}{q-1}\right|
                       \ll 2^{-\nu 2^{-1200R}} .               \tag{4}
$$
The exponents allow a direct derivative argument uniform
even for growing $R$.

### Integer sums

Take $2^{\nu/(100R)}\le V\le 2^\nu$ and a real $A_0$ with
$$
          2^{.2\nu}\le M_0=|A_0|/V\le 2^{2\nu}.
$$
On any interval $I'\subset[V,2V]$,
$$
        \frac1V\left|\sum_{x\in I'}e(A_0/x)\right|
                             \ll 2^{-\nu 2^{-1100R}}.          \tag{5}
$$
Put $r_0=1000R$, $v=\nu/(1000R)$ and
$$
               L_0=V(2^v/M_0)^{1/r_0},\qquad
               H_0=\lfloor L_0\rfloor .
$$
Then $2^{.007\nu/R}\le H_0\le V$ for large $\nu$.
Use van der Corput differencing $r_0$ times with positive
shifts $1\le h'\le H_0$. At every step the square of
the absolute sum normalized by $V$ is at most an absolute
constant times $H_0^{-1}$ plus an absolute constant times
the mean absolute normalized difference sum. This follows
by Cauchy on shifted averages with the summand extended
by zero. Each resulting interval is an intersection
of translates of the preceding interval.

At each step discard shifts below $L_0 2^{-v/(4r_0)}$,
a proportion $O(2^{-v/(4r_0)})$. For remaining shifts,
$$
              2^{3v/4}\le M_0\prod_{i=1}^{r_0}(h'_i/V)\le2^v .
$$
The second derivative of the final difference phase is
the integral over the shift box of the $(r_0+2)$nd
derivative of $A_0/x$. All arguments lie in $[V,2V]$.
This gives constant sign, monotone magnitude and magnitude
between $2^{v/2}/V^2$ and $2^{2v}/V^2$ for large scales.
Indeed the factors from $(r_0+2)!$ and $2^{r_0+3}$ cost
at most $2^{O(r_0\ln(2r_0))}$, and $r_0\ln(2r_0)=o(v)$.
The ratio of the actual upper and lower magnitudes is
at most $2^{r_0+3}$. Subdivide into $O(r_0+1)$ intervals
with ratio at most two. The second derivative test on
each bounds the whole normalized sum by
$$
             O((r_0+1)(2^v/V+2^{-v/4})).
$$
This is at most $2^{-v/5}$ for large $\nu$. Discarded
shifts and diagonal terms at each step cost
$O(2^{-v/(4r_0)})$ before taking square roots. Iterating,
the original normalized sum is at most
$O(1)\,2^{-v/(4r_0 2^{r_0})}$. The constant is absolute
since the exponents on the fixed constants form a
geometric series. This implies (5).

### Prime sums

Apply Vaughan's identity with truncation parameter
$D_0=(C')^{1/5}$ to the von Mangoldt function:
$$
 \Lambda_{\rm vM}=\mu_{\le}*\ln
   -\mu_{\le}*\Lambda_{{\rm vM},\le}*1
   +\Lambda_{{\rm vM},\le}
   +\mu_>*\Lambda_{{\rm vM},>}*1.
$$
In the first two terms fix the short product $d_1\le D_0^2$
and use (5) with $V=C'/d_1$, $A_0=\Lambda/d_1$.
A logarithm can be removed by partial summation and
the sum over $d_1$ loses only a power of $\nu$ relative
to the scale $C'$. The third term vanishes on $I$.

In the final term separate the Möbius variable and
convolve the other two. After dyadic subdivision the
variables $x\asymp U$, $y\asymp S$ satisfy $US\asymp C'$,
$U,S\gg D_0$ with coefficients bounded by $O(\nu)$.
Cauchy in $x$ followed by expansion in $y$ leaves
unweighted sums over $x$ on intersections of intervals,
with phase
$$
                    \Lambda(1/y-1/y')/x .
$$
Pairs with $|y-y'|<S 2^{-\nu/(500R)}$ cost
$O(2^{-\nu/(500R)})$ of the pair count. Otherwise
$|\Lambda(1/y-1/y')|/U$ lies between $2^{.2\nu}$
and $2^{2\nu}$, and $U\ge 2^{\nu/(100R)}$. Apply
(5) again. Removing prime powers costs
$O(\sqrt{C'}\,\nu^2)$ before normalization and
partial summation gives the prime weights in (4).
The loss of a square root and all polynomial factors
in $\nu$ are absorbed in (4), since
$\nu 2^{-1200R}\ge\nu^{.99}$ for large $\nu$.

## 4. Erasing the least hit

Replace the selected turns for now by
$$
    \widetilde U^{(i)}
       =2^{-j_i}(t+s_i+j_i)
                     \big(F_P(n_i)-F_Z(n_i)\big),               \tag{6}
$$
where $F_z(n)=\prod_{q\mid n,\,q\le z}(1-1/q)$ over primes.
These are determined by the complete prime record. On
the true rows, by the proper-divisor identity
$V_P(n)=nF_P(n)-\chi_P(n)-\varphi(n)$, the absolute
error per input is
$$
       O\left(2^\nu(HN/X+m/Z)+2^{-j_i}\right)
                                              \ll2^{-\nu/2}.   \tag{7}
$$
Here the linear factors have been frozen at row zero,
and there are only $O(m)$ distinct prime factors above
the cutoff.

In the independent prime model of §2 replace the eligible
tests by independent Bernoulli hits of probability $1/q$
at each tested address separately. These primes have
no low tests, and their hit classes are disjoint. The
total variation cost is
$$
       O\left(k^2\sum_{q>2^{\nu/(12R)}}q^{-2}\right)
                                      \ll k^2 2^{-\nu/(12R)} .
$$
The exclusions by the auxiliary modulus and the address
differences remove reciprocal mass
$O(k^2 m\,2^{-\nu/(12R)})$, since the logarithm of the
product of these integers is $O(k^2 m)$. This is
negligible because $\nu\ge B^{20}$. By Mertens, a given
address now has no erasure with probability
$(1+o(1))/R$. Thus the event $\mathcal E$ of erasures
at all $k$ addresses has complement of mass $O(k/R)$.

In this model use the predicted floors in the report.
For a nonzero integer vector $\mathbf b=(b_1,\ldots,b_k)$,
$|b_l|\le 2^{\nu/20}$, choose $i$ with $b_i\ne0$.
On $\mathcal E$, freeze all other labels, all noncandidate
tests and the list of eligible hits at $i$ after removing
the least hit. Start with the unconditional probability
of this configuration in which the removed hit is absent.
The probability multiplier to insert the prime $q$ is
$1/(q-1)$. It ranges through the eligible band below
the first remaining hit, or the whole band if none remain.
Every insertion gives the same report. In
$e(\sum_l b_l\widetilde U^{(l)})$ the only varying
factor is $e(\Lambda/q)$ where
$$
         \Lambda=b_i 2^{-j_i}(t+s_i+j_i)F_Z^{\rm rest}(n_i).
$$
The product omitting $q$ is fixed and lies between
a positive constant times $1/\nu$ and one by Mertens.
Thus $2^{.44\nu}\le|\Lambda|\le2^{1.1\nu}$ for large
scales. Apply (4) on each dyadic interval, removing
ineligible primes at their absolute cost. There are
$O(\nu)$ intervals. The probabilities of the configurations
after removal sum to at most one. This gives the bound
$$
       \sum_y\left|\mathbb E\left[
          \mathbf1_{\mathcal R=y}\mathbf1_{\mathcal E}
             e\left(\sum_l b_l\widetilde U^{(l)}\right)
                                    \right]\right|
                     \ll 2^{-\nu 2^{-1300R}} .                 \tag{8}
$$
The estimate is uniform in the cell, or holds after
averaging over them with their true weights.

## 5. Recovering the true words

First work in the independent model restricted to
$\mathcal E$. For any product of $k$ arcs compare to
the actual restricted report marginal times Haar.
Both the arcs and the signs may depend on the report.
Use upper and lower cutoff functions between zero and one,
equal to each arc indicator away from strips of width
$\lambda=2^{-(k+2)u}$ and linearly tapered across the
strips. Convolve with Fejér kernels of order
$J=\lfloor2^{(2k+6)u}\rfloor$ separately in each variable.
The integral error of the cutoff product is $O(k\lambda)$,
and the uniform approximation error of the convolution
is $O(k\ln(2J)/(\lambda J))$ by the kernel first moment.
All coefficients have modulus at most one. The zero
mode agrees identically and (8) bounds each nonzero
mode in the sum over reports, since $J\le2^{\nu/20}$.
For signs depending on the report, take the inverse
images of the arcs under the signed rotations, using
the original frequencies throughout.

Sum over the $2^{ku}$ word cells. The total error is
$$
 \ll 2^{ku}
   \left(k\lambda+\frac{k\ln(2J)}{\lambda J}
            +(2J+1)^k 2^{-\nu 2^{-1300R}}\right)
                                       \ll 2^{-u/2}.           \tag{9}
$$
Indeed $k\le R$ and $u\le\nu 2^{-2000R}$. The same
estimate on individual coordinates shows that the union
of strips of width $O(2^{-\nu/2})$ about the word
boundaries has restricted probability $O(2^{-u/2})$.
One can sum the corresponding one-dimensional discrepancies
over $k2^u$ strips and add their Haar masses.

Return to the genuine law once, keeping the predicted
floor words and (6) at this stage. Both the words and
boundary events are functions of the complete record,
so (2) and the Bernoulli replacement cost apply to
their entire laws. Restore the true turns by (7)
and the boundary estimate, then the true floors by
Early Bits. The mass where some erasure failed is
$O(k/R)$ plus the preceding comparison errors. The
cost to compare the joint laws and their marginals
is at most twice the total variation used in these
changes. All errors except $O(k/R)$ and the second
term of (2) are $o(1/R)$ uniformly. This proves (1).

## 6. The first harmonic and one matched deletion

Take $k=4$ with a fixed target error $\tau>0$ and the
fixed-parameter regime of §1. For the four columns of a
common allowed slot, every $|a|\le1$ on the report, every
real $\alpha$ and $b_0,b_1\in\{0,\pm1\}$, we have
$$
 \left|\mathbb E_r a(\mathcal R)e\left(
       2^{-j}\Delta_h\Delta_G V_P(t+Hr+j)
                +b_0U_0+b_1U_1+\alpha r\right)\right|
                                         \le 2\tau+o(1).       \tag{10}
$$
Indeed the omitted phases are given by the disclosed
true floors up to $O(2^{-W})$ and the linear phase
to $o(1)$. Use the original signs in the word test.
The assertion also holds with either complete
$\Delta_h$ alone, or any nonempty signed subset of
the four. Both references at this depth or at full
depth may be inserted as constants. Thus for this
single mixed slot compared to the true omission the
signed gain at both references is at least
$\rho-2\tau-o(1)$ by [Poisson](paired-poisson.md).

Here is a consequence retaining the rest of the actual
list. Take two consecutive legal starts $t,t+1$. At one
start use the intact comparison. At the other delete a
single slot on all four remote columns and at the reference.
Use the **same physical addresses** for that slot,
at depth $j$ at $t$ and $j-1$ at $t+1$. Only $j$
needs to lie in the stated interval. Keep all remaining
terms at both starts. Let $\mathcal M_0,\mathcal M_1$
be the moduli of the two actual complex means in time
order. Each modulus is independent of the reference.
Then in either order of the two choices,
$$
       \frac{2\mathcal M_0+\mathcal M_1}{3}
                \le \frac{3\sqrt3}{2\pi}+2\tau+o(1).           \tag{11}
$$
In fact the remote turn at $t+1$ is twice that at
$t$ plus or minus twice the mixed slot of (10),
modulo one and an $o(1)$ exponential error in row mean.
The departing first slot is integral after doubling.
For the entering slot put $Y=X2^{-L}=m\exp(\sqrt B/4+O(1))$.
At a given address a prime hit in $(P,Y]$ costs
$o(1)$ in probability by Mertens and the uniform row
bound $1/p+1/N$. Outside this event the first-moment
bound from [Disjoint (4)](paired-disjoint.md) is
$$
  O\left(Y\sum_{p>Y}p^{-2}+
         \frac YN\sum_{p\le5X}p^{-1}+\frac{Y}{p_*}\right)
                                                   =o(1)
$$
with sums over primes. Any changes to the references
or rotations of the means are constants.

Rotate each of the two means to its modulus. For any
angles $x,y$ in turns,
$$
       \frac{2\cos(2\pi y)+\cos(2\pi(2y+x))}{3}
                          \le \cos((2\pi/3)\|x\|).
$$
To see this maximize the cosine average at a fixed sum
of three angles, here $y,y,-2y-x$. At a maximum the
sines agree. Opposite cosine signs give mean at most
$1/3$. With all cosines positive the three angles agree
modulo one, and the best representative is closest to zero.
The integral on the right is
$2\int_0^{1/2}\cos(2\pi z/3)\,dz=3\sqrt3/(2\pi)$.
Apply (1) to the signed mixed slot with the doubling
map and a constant shift. The word approximation costs
$o(1)$ and the variation error at most $2\tau$. This
proves (11).

For example take $\tau=.001$. As $3\sqrt3/(2\pi)<.8271$,
one of these comparisons has signed gain exceeding $.005$
at both references for large scales, using the original
omission means $\rho+o(1)$ throughout. The deletion is
applied in both finite and continued lists, so the true
omission is unchanged. If the intact comparison has no
gain, it is the deletion that must gain.
