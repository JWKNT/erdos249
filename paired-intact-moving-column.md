# A moving cutoff in one column at every gap and step

We give two estimates on actual proper divisors in the original
odd pairing. Neither requires exceptional gaps or primes.

* On every short block of ordinary starts, keep three remote
  columns and both reference lists in full. In the fourth
  column use the [early band](paired-intact-early-band.md)
  with a moving end. The mean of the largest row Fourier
  coefficient in modulus is at most $.686+o(1)$.
* One can instead change **only one input in one remote column**,
  keeping every other slot in full. At each individual trial
  two prescribed cutoffs give a choice with modulus at most
  $2/\pi+o(1)$. A longer list gives a choice with modulus
  $o(1)$. There is also a deterministic sequence of cutoffs
  at the same physical input on consecutive starts, with
  block mean modulus at most $.686+o(1)$.

The estimates allow a separate linear phase in the row and
a multiplier of the genuine omission at every start. They
compare the modified sums to the true omission. The terms
still excluded could account for all of the improvement.
Strict separation for the intact comparison is open.

## 1. Notation and statements

Use the consecutive scan of [Disjoint §1](paired-disjoint.md#1-the-statistic)
at any integer scale $x$. Choose **any** legal strict gap $F$
and legal step prime $p$ there. Use
$$
 \begin{gathered}
 m=\lfloor\log_2 x\rfloor+1,\quad B=\ln m,\quad P=m/10,\quad
 H=2\prod_{q\le P}q,\quad h=pH,\\
 N=\lfloor x^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{x}{m\exp(\sqrt B/4)}\right\rfloor .
 \end{gathered}
$$
Products indexed by $q$ are over primes. In particular
$p\in[m^3,2m^3]$, $p\nmid F+j$ for every $|j|\le3m$
and $m^{1.08}\le F\le .075x$. Let $r$ be uniform on
$N\le r<2N$. Set
$$
 \begin{aligned}
 V_z(n)&=\sum_{\substack{1<d<n,\ d\mid n\\q\mid n/d\Rightarrow q>z}}
                                                \varphi(d),&
 T_k(u)&=\sum_{j=1}^k 2^{-j}V_P(u+j),\\
 D_k(u)&=\Delta_h\Delta_F T_k(u),&
 \Delta_a f(u)&=f(u+a)-f(u)
 \end{aligned}
$$
for $k=L,m,\infty$. At start $t$ and reference $i=0,1$ put
$$
 \begin{aligned}
 A_i(t,r)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_i(t,r)&=D_\infty(t+2rh)-D_\infty(t+ih),&
 U_i(t,r)&=A_i(t,r)-Y_i(t,r).
 \end{aligned}
$$
Here $U_i$ is the true omission of the full test. Fix one
$b\in\{0,h,F,F+h\}$, of sign $\varepsilon=1$ at $0,F+h$
and $-1$ at $h,F$. In the column at $t+2rh+b$ use a sublist
$V'_j$ at slot $j$, so
$$
 A'_i(t,r)=A_i(t,r)-\varepsilon\sum_{j=1}^L 2^{-j}
             (V_P-V'_j)(t+2rh+b+j).
$$
All sublists below have the original slot weights. The formula
$V_P-V_z$ keeps exactly the proper-divisor terms with a prime
factor of the complementary divisor in $(P,z]$.
Write $e(v)=\exp(2\pi\mathrm i v)$ and put
$$
  \mathcal D(t)=\sup_{\alpha\in\mathbb R,\ |\ell|\le m}
    \left|\mathbb E_r e\big(A'_i(t,r)-\ell U_i(t,r)+\alpha r\big)\right| .
$$
The supremum allows real $\ell$ and is independent of $i$,
since reference changes only rotate the row mean.

### A moving end in the fourth column

Fix $.1\le a<.1+.8\ln2$. Take $c>0$ sufficiently small in
terms of $a$ and let
$$
 W=\lfloor c\sqrt{\ln x}\rfloor,\qquad Y=e^W,\qquad
 K=\lfloor W/10\rfloor .
$$
Let $D\le W$ be any integer tending to infinity. At each start
the permitted choices are given by
$$
 \begin{array}{ll}
  1\le j\le W-D & V'_j=V_P-V_{z_j},\quad P\le z_j\le Y,\\
  W-D<j\le W & V'_j=V_P-V_Y,\\
  W<j\le L-W & V'_j=V_P-V_{a_jm},\quad .1\le a_j\le a,\\
  L-W<j\le L & V'_j=V_P\ \text{or}\ V_P-V_{a_jm},\quad .1\le a_j\le a .
 \end{array}                                                     \tag{1}
$$
For example $D=W$ uses $V_P-V_Y$ throughout the first $W$
slots. All decisions are fixed over the rows.

**Theorem A.** On every block of $K$ consecutive physical
starts in the scan we have
$$
   \boxed{\displaystyle
     \frac1K\sum_{s=1}^K\sup_{(1)}\mathcal D(t+s)
                                                \le .686+o(1).} \tag{2}
$$
The bound permits $|\ell|\le e^{.2W}$ in place of $m$.
In particular at least $.14$ of the starts have
$\mathcal D\le.8$ for every indicated choice. There the
two signed means $\Re\mathbb E_r(e(U_i)-e(A'_i))$ exceed
$.034$ for all large scales, by the uniform [omission mean](paired-poisson.md#1-statements)
$\rho+o(1)$, $\rho=\exp(-1/(8\ln2))>.83498$.

### Changing one slot only

Take an integer slot $j$ and prime cutoffs
$$
 \begin{gathered}
 .1m\le j\le .8m-m^{.95},\qquad
 Z_\nu=\exp(m^{.6}B^{12\nu}),\\
 0\le\nu\le k_*=\left\lfloor\frac{.2B}{12\ln B}\right\rfloor .
 \end{gathered}
$$
Use $V_P-V_{Z_\nu}$ at that slot alone and retain $V_P$
at every other slot. Denote the resulting supremum by
$\mathcal D_\nu(t,j)$. This changes the full test by
$\varepsilon 2^{-j}V_{Z_\nu}(t+2rh+b+j)$, of absolute size
$O(x^{.2+o(1)})$ in real turns at the deepest allowed slot.

**Theorem B.** At every individual start, uniformly in the
chosen slot,
$$
 \boxed{\displaystyle
    \sum_{\nu=0}^{k_*}\mathcal D_\nu(t,j)^2\le1+o(1),
    \qquad \mathcal D_\nu(t,j)+\mathcal D_\mu(t,j)
                    \le 4/\pi+o(1)\quad(\nu\ne\mu).}           \tag{3}
$$
There is also a conclusion with no choice made from the
data. Throughout any block $t+s$, $0\le s\le k_*$,
keep the input $n=t+2rh+b+j$ fixed for each row. Use slot
$j-s$ at time $s$ and cutoff $Z_s$. Then
$$
       \boxed{\displaystyle
       \frac1{k_*+1}\sum_{s=0}^{k_*}\mathcal D_s(t+s,j-s)
                                       \le .686+o(1).}         \tag{4}
$$
Here the notation for $\mathcal D_s$ uses the same one-slot
rule even if $j-s$ is just below $.1m$. All bounds are for
each fixed choice of the column. The favorable times can
differ between choices.

## 2. A bound for successive doubles

For a fixed positive integer $l$, write
$$
    \Phi_l(z)=\sup_{w\in\mathbb R/\mathbb Z}
       \frac1l\sum_{j=1}^l \cos(2\pi(2^j w+z_j)).
$$
This function is continuous on $l$ circles. The backward
recursion of [Remainder §6](paired-intact-remainder.md#6-optimizing-over-the-unknown-initial-turn)
gives, for product probability Haar measure,
$$
                       \limsup_{l\to\infty}\int\Phi_l\le .686 .\tag{5}
$$

We explain the common application. Choose maximizing
parameters and constant rotations making each row mean
real and nonnegative. On a subblock of $l$ times write
the rotated phases as
$$
                   2^j w(r)+\xi_j(r)+o(1)\pmod1,
                                 \qquad 1\le j\le l .         \tag{6}
$$
There is no restriction on $w(r)$. Suppose that for any
fixed finite set of nonzero integer vectors $k$ there is
a common indicator $G$ with
$$
                  \mathbb E_r G e\Big(\sum k_j\xi_j\Big)=o(1) \tag{7}
$$
for those vectors. For any fixed accuracy $\eta>0$ take
the frequencies in a uniform trigonometric approximation
to $\Phi_l$ with error $\le\eta$. The block mean of the
maximized moduli is then at most
$$
                  \int\Phi_l+2\eta+\Pr(G=0)+o(1).             \tag{8}
$$
Indeed on $G=1$ use (6) and the supremum over $w$ row by
row, then (7) for the approximating polynomial. The integral
of $\Phi_l$ is nonnegative by averaging over $w$.

## 3. The entering slots for Theorem A

Partition the $K$ times into consecutive subblocks of length
$l$ with a possible shorter piece at the end. Write
$s=s_0+j$, $1\le j\le l$, on a complete subblock. With
$z_s=t+s+2rh+b$, put
$$
 \begin{aligned}
    C_s&=\varepsilon\sum_{d=1}^W 2^{-d}(V_P-V_Y)(z_s+d),\\
    R_s&=\varepsilon 2^{-W}(V_P-V_Y)(z_s+W).
 \end{aligned}
$$
Integrality gives $C_s\equiv2C_{s-1}+R_s$ modulo one.
The three other remote columns extended through infinity
each double exactly modulo one.

Use the record of [Remainder §§2–3](paired-intact-remainder.md#2-comparing-prime-observations-with-independent-residues)
with the following choices. Observe the row class modulo
$$
                   M_*=2^{2W+2}\prod_{P<q\le am}q
$$
and hits by primes through $Y$ on the four remote bases
at offsets from $t$ in the ranges
$$
              1\le d\le W+K,\qquad L-W<d\le L+K+2W .
$$
The number of labels is $O(W)$, and the inputs are distinct
by legality. The number of rows per class of $M_*$ is
$x^{.8-(a-.1)/\ln2+o(1)}$. Thus the independent-residue
comparison of [Early Band §2](paired-intact-early-band.md#2-a-distribution-estimate-for-many-simultaneous-prime-observations)
applies on these classes, taking $c$ small. As in Remainder
the dyadic residue is independent of the odd-prime reports
in the comparison, since the residue classes themselves are
uniform up to negligible error.

Conceal one prime name at each of the $l$ input labels
$z_s+W$ on this subblock only. Use the bands
$$
           .3\cdot2^{-j-1}W<\ln q\le .3\cdot2^{-j}W,
                                    \qquad 0\le j<J_0 ,
$$
where $J_0$ is sufficiently large in terms of a fixed
$\delta>0$. Omit from these bands the prime divisors of
$2h$ and of every nonzero label difference. All eligible
primes exceed $am$ for large scales. Hide the unique name
in the first band with just one hit at the indicated input,
disclosing the band. If no such band exists give a null
symbol. Write $\mathcal R$ for the remaining record.

As in Remainder, in the independent model one can use
independent Bernoulli hits of probabilities $1/q$ at all
labels for these bands. The cost is
$O(W^2\sum_{q>e^{\beta_0 W}}q^{-2})=o(1)$ in total variation,
where $\beta_0=.3\cdot2^{-J_0}$. Given $\mathcal R$ the
hidden names are independent. A non-null name has probabilities
proportional to $1/(q-1)$ within its band.

We use the good-time test of Remainder §3 on this single
input. Given the other factors, the dependence of $R_s$
on a non-null hidden prime $q$ is, up to sign and a known
turn,
$$
                            2^{-W}(z_s+W) F_0\bar q ,
$$
where $F_0$ is the Euler product through $Y$ with this prime
left out and $\bar q$ denotes inversion modulo $2^W$. This
follows from the [product identity](paired-intact-early-band.md#1-statement),
clearing the possible denominator two first. The change from
$V_{am}-V_Y$ in Remainder to $V_P-V_Y$ does not affect the
dependence. Call the time good if the name is present, the
sum of $v_2(q'-1)$ for the other odd factors of $F_0$ is at
most $W/10$, and its conditional estimate
$$
      \left|\mathbb E_{\rm independent}
              [e(kR_s)\mid \mathcal R]\right|
                              \le e^{-\beta_0 W/5}              \tag{9}
$$
holds for the prescribed finite set of nonzero integer
multipliers. This is a test of the record alone.

The expected number of bad times in the actual row law,
summed over the complete subblocks, is $O(\delta K)+o(K)$.
Indeed the reciprocal mass in each band is $\ln2+o(1)$,
so the null probability is at most $\delta$ for large $J_0$.
The regularity estimate in Remainder §3 sums over the $K$
entering slots, using
$\sum_{q\le P}(K/q+1)v_2(q-1)=o(W^2)$ and the corresponding
first moment above $P$. Its dyadic calculation (7) applies
here unchanged. For distinct names the difference coefficient
in the dyadic variable has valuation at most
$v_2(k)+3+W/10+.3W/\ln2<W$, so the squared mean averaged
over that variable is $O(e^{-\beta_0W})$. This proves the
claim by Markov and the comparison of records. These estimates
require only one entering column.

The three complete columns differ from their infinite sums
by ordinary tails. These tails, the true omissions and the
full final slots are known to $O(e^{-.29W})$ in real turns
from $\mathcal R$ by [Early Band §§3,7](paired-intact-early-band.md#7-restoring-the-final-slots-in-full).
This suffices even after multiplication by $e^{.2W}$.
Since $D\ge l$ eventually, every change to $C_s$ in the
early slots of (1) uses only labels through $s_0+W$ relative
to $t$. Its residue modulo one is determined by $\mathcal R$.
The middle bands and optional affine bands at the end are
affine functions of the row on each $M_*$ class. Consequently
(6) holds with
$$
      \xi_j=\sum_{v=1}^j 2^{j-v}R_{s_0+v}
                       +c_j(\mathcal R)+\beta_j(r\bmod M_*)r . \tag{10}
$$
The initial turn $w(r)$ consists of the signed infinite
sums on the other three columns and $C_{s_0}$. The $c_j$
include the constant reference rotations. The real slopes
$\beta_j$ include the maximizing row frequencies and need
no size bound.

## 4. Linear phases in the moving-column estimate

Use $G$ indicating that every time in this subblock is good
for all nonzero component magnitudes of the vectors in (7).
We prove (7) for (10). On each $M_*$ class write $r=r_0+M_*v$
and approximate the single slope $\beta=M_*\sum k_j\beta_j(r_0)$
as in [Early Band §4](paired-intact-early-band.md#4-removing-the-linear-phase).
With $T=x^{(.8-(a-.1)/\ln2)/20}$ take a reduced $a'/d$
satisfying
$$
                   |\beta-a'/d|\le 2/(dT^8),\qquad 1\le d\le T^8 .
$$
The interval for $v$ has at least $T^{19}$ terms. For $d>T$
the minor-arc estimate there applies to the bounded function
of the full prime record, including the names, and gives
exponentially small error.

For $d\le T$ split the interval into blocks of lengths
between $T^3$ and $2T^3$ up to rounding, then split each
block modulo $d$. The linear phase is constant to within
$O(T^{-5})$ on each piece. Use the independent comparison
on the resulting progressions with at least $T$ terms,
freezing the primes dividing $d$.

Discard pieces on which an eligible prime dividing $d$
hits any recorded slot. This costs
$O(W\ln(2d)e^{-\beta_0 W})$ in total on this $M_*$ class since
$d$ was fixed on the class before subdividing, and each
such prime is coprime to $2hM_*$. On the remaining pieces
use the independent Bernoulli comparison on eligible primes
outside $d$. The probability weights of a non-null hidden name
are proportional to $1/(q-1)$ excluding the divisors of $d$.
This changes its law from the one used in (9) by
$O(\ln(2d)e^{-\beta_0 W})$ in total variation. Independence
of the hidden names given $\mathcal R$ still holds.

Take the last $j$ with $k_j\ne0$. In (10) only $k_jR_{s_0+j}$
in the sum $\sum k_j\xi_j$ involves that name. Conditional on
$\mathcal R$ and the other names, either $G=0$ or its average
has modulus $o(1)$ by (9) and the change of weights. This
proves (7), uniformly over the chosen masks, slopes and rotations.

Apply (8) on each complete subblock. The average of $\Pr(G=0)$
is $O(l\delta)+o_l(1)$ by §3, and the incomplete block costs
$O(l/K)$. Take the large-scale limit first, then let $\delta,\eta$
tend to zero at fixed $l$ and finally use (5). This proves (2).

### Consecutive starts

In fact on all but $o(K)$ adjacent pairs of times we have,
writing $d_s=\sup_{(1)}\mathcal D(t+s)$,
$$
             (2d_s+d_{s+1})/3\le 3\sqrt3/(2\pi)+o(1)<.8271 .   \tag{11}
$$
For a precise interpretation, the fraction violating the first
inequality with any fixed positive slack tends to zero.
Use the preceding proof on length-two subblocks, with both
partitions into adjacent pairs. It applies with the weighted
payoff $(2\cos(2\pi(2w+z_1))+\cos(2\pi(4w+z_2)))/3$.
For $v$ the centered representative of $2\pi(z_2-2z_1)$
in $[-\pi,\pi]$ its maximum is $\cos(v/3)$. Indeed the
stationary points of $2\cos u+\cos(2u+v)$ satisfy
$3u+v\equiv0$ or $u+v\equiv\pi$ modulo $2\pi$.
The second case gives at most one before division by three,
whereas the first gives a maximum of at least $3/2$.
Integrating $\cos(v/3)$ gives the stated constant.
The average exceptional probability in (8) can be made
arbitrarily small, which gives the assertion by Markov.
Thus on at least half the times up to $o(K)$ exceptions
both signed gains for every mask exceed $.007$.

## 5. One physical input with several cutoffs

We prove the following estimate used in both parts of Theorem B.
Take $n=t+2rh+b+j$ at the fixed slot of §1. For fixed $l$
use arbitrary integers $0\le s_d\le k_*$, possibly equal,
with starts $t+s_d$ in the scan. Take increasing cutoff
indices $0\le v_1<\cdots<v_l\le k_*$ and set
$$
       X_d=2^{s_d-j}(V_P-V_{Z_{v_d}})(n),\qquad 1\le d\le l .
$$
Fix integers $k_1,\ldots,k_l$, not all zero. Require only
that the largest index $v_d$ with $k_d\ne0$ be at least one.
Uniformly over real $\alpha$ and functions $f$ of the late
reports defined below with $|f|\le1$,
$$
        \left|\mathbb E_r f\,e\left(\alpha r+\sum_{d=1}^l k_d X_d\right)\right|
                     \ll_l B^{-6} .                            \tag{12}
$$
The implied constant may also depend on the fixed multipliers.

The late reports are hits by primes through $m^5$ at the
first $\lceil4\log_2 m\rceil$ slots beyond $L$ in all four
remote columns at these starts, taking the union. The number
of labels is $O(B)$, since $k_*=O(B)$. These records determine
each true omission $U_i$ in real turns to $O(m^{-3+o(1)})$
with references kept as constants. Indeed the difference
between $V_P$ and $V_P-V_{m^5}$ is $O(xm^{-4})$ by
[Early Band (4)](paired-intact-early-band.md#3-the-observed-terms-and-the-true-tails).
Freezing the linear factors at their row-zero values costs
$O(Nh 2^{-L})$. The remaining geometric tail costs
$O(x2^{-L}m^{-4})$ and $x2^{-L}=m^{1+o(1)}$.

### Removing the slope and counting observations

Write the summand without $e(\alpha r)$ as $a_r$. Average
the full summand over translates $r+w$ for $0\le w<m$.
Sliding the interval costs $O(m/N)$. Cauchy then bounds
the squared modulus in (12) by
$$
     1/m+O(m/N)+\frac1{m^2}\sum_{0\le w\ne w'<m}
                |\mathbb E_r a_{r+w}\overline{a_{r+w'}}| .
$$
The same label formulas define the summands on the short
extension of the interval. The two copies of $n$ are distinct.
To see that they are also disjoint from the late labels,
observe that on the same gap side the displacements are
multiples of $h$ with slot numbers well separated from $j$.
On opposite sides legality prevents a coincidence.

Split $r$ modulo $2^j$. Each class contains at least
$2^{m^{.95}-2}$ terms by the slot range. At the two copies
observe all prime hits through the largest cutoff used,
and at the late labels observe only those through $m^5$.
Apart from primes dividing $2h$, which are fixed, the joint
law may be replaced by independent uniform prime residues
and an independent uniform dyadic class, with total variation
error $o(B^{-20})$. To verify this, use the proof of
Early Band §2 with one group of primes. The number of
tested classes per prime is $O(B)$, so their total expected
hit count is $O(B^2)$ by Mertens since $Z_{k_*}\le e^{m^{.8}}$.
The largest individual hit probability is $O(B/P)=o(1)$.
Take even inclusion-exclusion order $2\lceil B^3\rceil$.
The factorial errors beat every power of $B$ even after
division by the avoidance probability $\ge e^{-O(B^2)}$.
The moduli and total term count are $\exp(O(B^3m^{.8}))$,
negligible compared to the available row length.

### One concealed prime

Let $v$ be the largest cutoff index with nonzero coefficient.
Use primes in $(Z_{v-1},Z_v]$. The reciprocal mass is
$12\ln B+O(1)$ by Mertens. Every such prime exceeds $m^5$
and none divides the difference $2h(w-w')$, so the two
labels are distinct modulo that prime. Replace the categorical
hit at each prime by independent Poisson counts with means
$1/q$ on the two copies. The total cost
$O(\sum_{q>Z_{v-1}}q^{-2})$ is negligible. At the first
copy the chance of no hit is $O(B^{-12})$. Otherwise
hide the first name in a random ordering of its hits.
Given the number of hits and all other names, its law is
proportional to $1/q$ on the interval. Repetitions have
negligible probability and one may use repeated factors
in the artificial Euler products.

For each label $n'$ use
$$
  V_P(n')-V_Z(n')=n'(F_P(n')-F_Z(n'))-\chi_P(n')+\chi_Z(n')
$$
with $F_z$ and $\chi_z$ as in Early Band. The low $j$ bits
are determined by these reports and $r\bmod 2^j$, since
the only even denominator in a product is a possible two
and $v_2(2h)=3$. In the comparison law the late reports have
no dyadic dependence. Averaging the exponential over the
dyadic residue thus gives zero unless
$$
                       v_2(C)\ge j-3,                         \tag{13}
$$
where $C$ is the signed combination of the products
$F_P-F_{Z_{v_d}}$ at the two copies with coefficients
$\pm k_d2^{s_d}$. Only the last active cutoff at the first
copy uses the hidden name $q$. Consequently $C=A+B'/q$
where $B'$ is up to sign the corresponding coefficient times
the product through $Z_v$ with that name removed.

Except with probability $O(B^2/m)$ one has $v_2(B')\le .02m$.
Indeed the fixed odd-prime valuation contribution is at most
$\sum_{q\le P}v_2(q-1)+O(B)=o(m)$ by the calculation in Early
Band §5. The coefficient adds $O(k_*+1)$. The mean contribution
from the other primes is
$O(\sum_{q\le Z_v}v_2(q-1)/q)=O(B^2)$.
For the latter estimate truncate at $2\lceil\log_2 m\rceil$
valuation levels using Mertens, and sum the higher levels by
counting all integers $\equiv1\bmod 2^a$ with reciprocal
sum $O(m^{.8}2^{-a})$ excluding one. This also applies to the
Poisson counts, and erasing a name can only lower the sum.

Two names satisfying (13) would differ by a multiple of
$2^{j-3-v_2(B')}$, larger than $e^{m^{.8}}$ on the retained
event. The one possible name has negligible probability.
Thus the squared estimate costs $O(B^{-12})$ including the
diagonal and all errors, proving (12).

## 6. The one-slot conclusions

For (3) choose the maximizing frequencies $\alpha_\nu$
and multipliers $\ell_\nu$. On the normalized row space
put
$$
        f_\nu(r)=e(-\varepsilon 2^{-j}V_{Z_\nu}(n)
                          -\ell_\nu U_i(t,r)+\alpha_\nu r).
$$
For distinct $\nu,\mu$, the products $f_\nu\overline{f_\mu}$
have every fixed nonzero harmonic $O(B^{-6})$ in expectation
by (12). Indeed the two $V_P$ terms cancel, the exponents
$s_d$ here are zero and the last active cutoff has index
at least one. The true omission rotations are given by the
late reports up to $m^{-2+o(1)}$ after multiplication. Thus
the Gram matrix of the $f_\nu$ has operator norm at most
$1+O(k_* B^{-6})$. Testing against $e(-A_i)$ proves the
sum of squares in (3).

Rotate $f_\nu,f_\mu$ separately to make the two means against
$e(A_i)$ real and nonnegative. Their sum is at most the
average of the modulus of the sum of the rotated units.
The same harmonic estimates and trigonometric approximation
give the limit $\int_0^1|1+e(u)|\,du=4/\pi$, uniformly
in the rotations. This proves the other assertion in (3).

Finally the one-slot phase at $t+s$, including a chosen
omission multiplier, is exactly
$$
 2^s\big(Y_i(t,r)-\varepsilon 2^{-j}V_P(n)\big)
    +(1-\ell_s)U_i(t+s,r)
    +\varepsilon 2^{s-j}(V_P-V_{Z_s})(n)\pmod1 ,
$$
by exact doubling of the complete difference. Add the
maximizing slope and a constant rotation at each time.
Ignore $s=0$ and split the remaining times into complete
subblocks of fixed length $l$, up to $O(l)$ end times.
In (6) take the initial turn from the first term of this
display, adjusted for the subblock origin. For any fixed
nonzero vector in (7) the last active cutoff is at least
one. The remaining terms therefore satisfy (7) with $G=1$
by (12) and the late approximation. Use (8), let the scale
tend to infinity, then decrease $\eta$ and increase $l$.
Equation (5) proves (4).

Even in the one-slot version the unobserved terms
$V_{Z_s}(n)$ can span many turns. The estimates do not
exclude their exact compensation of the measured gains.
