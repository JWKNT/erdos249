# Three complete columns with a separate test on each progression

The [three-column estimate](paired-intact-three-columns.md#5-a-sum-of-fourier-energies-over-all-legal-primes)
survives subdivision of the original rows into intervals, each
split into residue classes with its own modulus. The test on each
progression can use **prime observations on that row** to choose
the fourth-column sublist, omission multiplier and Fourier
frequency. We still sum over both orientations and all legal
step primes with an upper bound of one up to a vanishing error.

The proof uses the last $W$ slots of the fourth column. It places
no valuation conditions on the moduli, and the early part of the
sublist may be empty. At $W$ arbitrary middle positions the sublist
may include every proper-divisor term whose complementary divisor
has a prime factor up to $e^W$.

This gives a restriction on the remaining terms under exact
agreement of the original phases. We have no conflicting estimate
on those terms.

## 1. The progression and record tests

Use the notation of [Three Columns §§1,5](paired-intact-three-columns.md),
with $t$ uniform on the full interval $I$ of consecutive starts.
In particular
$$
 \begin{gathered}
 m=\lfloor\log_2 x\rfloor+1,\qquad P=m/10,\qquad
 H=2\prod_{l\le P}l,\qquad M=m^3,\qquad h=pH,\qquad
 N=\lfloor x^{.8}\rfloor,\\
 L=\left\lfloor\log_2\frac{x}{m\exp(\sqrt{\ln m}/4)}\right\rfloor,
 \qquad W=\lfloor c\sqrt{\ln x}\rfloor,\qquad Y=e^W .
 \end{gathered}
$$
The products here and below are over primes. Use an original
retained gap $F$, a step prime $p\in[M,2M]$ with
$p\nmid F+j$ for $|j|\le3m$, and $\sigma=0,1$.
The remote bases on row $N\le r<2N$ are
$u,u+h,u+F,u+F+h$ with $u=t+2rh$. Only the fourth column
$z=u+F+\sigma h$ is modified, with sign $\varepsilon=2\sigma-1$.
The original $A_i,Y_i,U_i=A_i-Y_i$ use the odd pairing
and both original lists as in Three Columns. We leave the
true omission $U_i$ unchanged.

Fix $.1\le a<.1+.8\ln 2$ and $\epsilon>0$. Choose a positive
integer $J$ and a nonempty menu $\mathfrak D$ of moduli at the
scale $x$, common to all trials. Require
$$
 Q_a=\prod_{P<l\le am}l,\qquad
 J\max_{d_1,d_2,d_3,d_4\in\mathfrak D}
               [Q_a,d_1,d_2,d_3,d_4]\le x^{.8-\epsilon},       \tag{1}
$$
where brackets denote the least common multiple. For example,
allow all divisors of $d_*$ if $J[Q_a,d_*]\le x^{.8-\epsilon}$,
or every modulus up to $d_*$ if $JQ_a d_*^4\le x^{.8-\epsilon}$.

At each $(p,F,t,\sigma)$ make the following choices.

1. Partition $[N,2N)$ into at most $J$ consecutive integer
   intervals. On each interval choose one $d\in\mathfrak D$ and
   split its rows into classes modulo $d$. On each resulting
   nonempty progression $\mathcal P$ designate up to $W$
   arbitrary **middle** indices $W<j\le L-W$.
2. Optionally subdivide $\mathcal P$ by any of the reports below,
   specified before reading the row. Each nonempty part with a
   given report is a cell $C$. Without reports $C=\mathcal P$.
   Use the actual row weight $|C|/N$.
3. On each cell choose a test as below. All its parameters may
   depend on that cell. Different trials and progressions need
   not use the same choices.

The permitted reports are the row modulo $2^{W+2}Q_a$ and
the prime hits through $Y$ at the following physical addresses.
A hit at an address means divisibility by the reporting prime.
On all four remote bases use slots $1\le j\le W$,
$L-W<j\le L+W$, and the designated middle indices.
There is one exclusion. On the fourth column at
$$
        .72W\le L-j\le .78W
$$
give **no information** about hits by the primes
$e^{.35W}<l\le e^{.40W}$, even about the existence of a hit
by any of them. Any subset of the permitted reports can be used.

For $n=z+j$ let
$$
 V_b(n)=\sum_{\substack{1<d<n,\ d\mid n\\
                     l\mid n/d\ \Rightarrow\ l>b}}\varphi(d)
$$
with $l$ prime. On the fourth column use the following $V'_j(n)$.

* At $1\le j\le W$ take $V_P-V_Y$ or zero.
* At $W<j\le L-W$ take $V_P-V_{b_j}$ with
  $P\le b_j\le am$. At the designated middle indices
  the upper limit on $b_j$ is instead $Y$.
* At $L-W<j\le L$ take the full $V_P$.

Write
$$
 \begin{aligned}
 E&=\varepsilon\sum_{j=1}^L 2^{-j}(V_P-V'_j)(z+j),&
 A'_i&=A_i-E,\qquad e(v)=\exp(2\pi\mathrm i v).
 \end{aligned}
$$
A single test is
$$
                 e(A'_i-\ell U_i+\alpha r),\qquad
         \alpha\in\mathbb R,\quad \ell=0,1 .                    \tag{2}
$$
One can even allow real $|\ell|\le e^{.005W}$.
The index $i=0,1$ is immaterial since a change of reference
only rotates each test by a constant.

For $\Lambda\ge1$ allow any finite linear combination $B_C$
of tests (2) on a cell, subject to
$$
       \sum |\text{coefficients}|\le\Lambda,\qquad
                   \mathbb E_{r\in C}|B_C(r)|^2\le1.            \tag{3}
$$
Masks and frequencies in this combination can be different.
Define, with zero for illegal primes,
$$
 D_\Lambda(p,F,t,\sigma)=
     \sup\sum_C\frac{|C|}{N}\left|\mathbb E_{r\in C}B_C(r)\right|^2 .
                                                                  \tag{4}
$$
The supremum includes all the indicated partitions and choices.
For $\Lambda=1$ the single test suffices by the triangle
inequality.

**Theorem.** For sufficiently small $c>0$ depending on
$\epsilon,a$ there exists $\kappa>0$ such that for all large
scales, $1\le\Lambda\le e^{\kappa W}$ and
$e^{-\kappa W}\le\delta\le1$,
$$
 \boxed{\displaystyle
 \sum_{p\ \mathrm{legal}}\sum_{\sigma=0,1}
                 \mathbb E_{t\in I}D_\Lambda(p,F,t,\sigma)
                       \le 1+\delta .}                         \tag{5}
$$
There are at most $O(mP_0^3\Lambda^2/\delta^2)$ exceptional
**distinct** retained gaps, with $P_0$ the number of step primes.
Thus the exceptional proportion of original retained pairs is
$x^{-\Omega(1)}$ by the atom bound in Three Columns §4.
In particular the menu and the range in (1) may grow with
the scale without a cost for the number of choices.

## 2. The diagonal and the intersection of four progressions

We prove (5) using [Three Columns (8)–(10)](paired-intact-three-columns.md#duality-in-the-physical-variable).
For a probability law on retained gaps let $\mathcal S$ denote
the mean left side of (5), taking maximizing choices in (4).
One can equivalently use arbitrarily close approximations with
$\mathcal S$ the corresponding attained mean and then take limits.

Write $q=\varepsilon p$ for the signed prime and
$y=t+(2r+1-\sigma)pH$. Conjugate the whole combination on
negative signed primes. The three unmodified remote columns
factor out of each adjusted $B_C$ as
$$
  f_F(y)g_q(y),\qquad
  f_F(y)=e(T_L(y)-T_L(y+F)),\quad
  g_q(y)=e(-T_L(y+qH)),\qquad
  T_L(y)=\sum_{j=1}^L 2^{-j}V_P(y+j).
$$
The adjusted fourth column has positive sign at $y+F+qH$.
Leave the full omission, frequency and reference factors in
the remaining combination $V_C$. Put
$$
    c_C=\overline{\mathbb E_{r\in C} f_F(y)g_q(y)V_C(r)},
    \qquad V_{q,F,t}(r)=c_C V_C(r) \quad(r\in C).
$$
These coefficients have modulus at most one. With $D$ the
attained value in (4), we have
$$
 \mathbb E_r f_F(y)g_q(y)V_{q,F,t}(r)=D,\qquad
 \mathbb E_r|V_{q,F,t}(r)|^2\le D,\qquad |V_{q,F,t}(r)|\le\Lambda .
                                                                  \tag{6}
$$
Indeed on each cell the first conditional mean is $|c_C|^2$
and the second is bounded by that quantity by (3). This step
requires no orthogonality between tests chosen on different cells.

Extend $I$ on the right by $10MNH$ to $I^+$, put
$Q=|I^+|/|I|=1+O(x^{-.05})$, and take $y$ uniform on $I^+$.
Use zero off legality and define
$$
 Z_{q,F}(y)=\mathbb E_r\mathbf1_{t\in I} V_{q,F,t}(r),\qquad
               t=y-(2r+1-\sigma)pH .
$$
Translate at fixed $r$ and use (6) to obtain
$$
 \mathcal S/Q=\mathbb E_{F,y} f_F(y)\sum_q g_q(y)Z_{q,F}(y),
 \qquad
 \sum_q\mathbb E_F d_{q,F}\le \mathcal S/Q,\qquad
 d_{q,F}=\mathbb E_y |Z_{q,F}(y)|^2 .                           \tag{7}
$$
For the inequality apply Jensen before translation.
Cauchy in $(F,y)$ now gives a diagonal at most $\mathcal S/Q$.
For each $q\ne q'$ another Cauchy inequality in $y$ gives the
following bound for the squared modulus of that off-diagonal term
with $G$ an independent gap from the same law.
$$
 \mathbb E_{F,G,y}
 Z_{q,F}(y)\overline{Z_{q',F}(y)Z_{q,G}(y)}Z_{q',G}(y).          \tag{8}
$$

### Separated offsets

Call $(q,q',F,G)$ good if the nine offsets
$\{0,F,G\}+\{0,qH,q'H\}$ have all mutual separations greater
than $3m$. The four fourth columns are the four distinct
offsets in $\{F,G\}+\{qH,q'H\}$. None occurs as an unmodified
column in another copy.

For fixed good data, expand the four row averages in (8)
and fix their starts $t_1,\ldots,t_4$. They agree modulo $H$
and lie within $10MNH$ of the first. There are at most
$|I|(21MN)^3$ choices. At any $y$ these starts specify the
four rows uniquely if admissible. Write $y=t_1+vH$. The row
conditions put $v$ in one interval in a single class modulo
$d_0=[2p,2p']$, $p=|q|$, $p'=|q'|$. Thus $v=v_0+d_0w$ with
$w$ in an interval of at most $N$ integers. Every row is affine
in $w$ with positive integer slope $d_0/(2p_i)$, where
$p_i$ is the absolute prime in that copy. This includes $q'=-q$.

Partition this interval at the endpoints of the four row
partitions. There are at most $4J+1$ pieces since each
endpoint gives at most one cut. On a piece let $d_i$ be the
four chosen moduli. Split $w$ into classes modulo
$$
                   2^{W+2}[Q_a,d_1,d_2,d_3,d_4] .
$$
This fixes all four progression labels, row residues, physical
residues through $am$ and low binary residues. In particular all
reporting address sets are now fixed. By (1) there are at most
$x^{.8-\epsilon+o(1)}$ resulting progressions for these starts.
Those of cardinality below $x^{\epsilon/2}$ contain at most
$Nx^{-\epsilon/2+o(1)}$ points in all.

On each longer progression §§3–4 below give a normalized
bound $O(e^{-\gamma W})$ for the product of four single
adjusted tests with the common arrays removed, for a fixed
$\gamma>0$. These tests may depend on their reports and may
include any report-dependent complex multipliers of modulus
at most one. Thus the bound for the product of the combinations
is $O(\Lambda^4 e^{-\gamma W})$. To see this without counting
the combinations, independently for each copy and cell select
a term with probability equal to the modulus of its coefficient
divided by $\Lambda$. Use zero in the remaining probability and
absorb the unit coefficient phase and $c_C$ into the multiplier.
For every fixed selection the single-test bound applies.
Average over selections and multiply by $\Lambda^4$.

Summing with the actual progression lengths costs at most $N$
times this bound per start quadruple. Estimate shorter progressions
trivially using (6). After division by $|I^+|N^4$ the good
contribution to (8) for each signed prime pair is
$$
            O\left(M^3\Lambda^4
                (e^{-\gamma W}+x^{-\epsilon/2+o(1)})\right).    \tag{9}
$$

### Exceptional gaps

Discard first the $O(mM)$ gaps within $3m$ of $bH$ for some
integer $|b|\le4M$. Take the uniform law on any $R_*$ remaining
distinct gaps violating (5). For fixed $q,q',F$, failure of
separation requires $F-G$ within $3m$ of one of the boundedly
many differences among $0,qH,q'H$. It has probability
$O(m/R_*)$ in $G$. Bound both $G$ factors in (8) by $\Lambda$
and apply Cauchy in $y$ to the $F$ factors. Summing the resulting
bounds uses
$$
        \mathbb E_F\left(\sum_q\sqrt{d_{q,F}}\right)^2
                               \le 2P_0\mathcal S/Q
$$
by (7). There are at most $4P_0^2$ ordered pairs. Cauchy
in this sum, (7) and (9) therefore yield
$$
 \left(\frac{\mathcal S}{Q}\right)^2
 \le \frac{\mathcal S}{Q}+
 O\left(\sqrt{\frac{mP_0^3\Lambda^2\mathcal S}{R_*}
       +P_0^4M^3\Lambda^4(e^{-\gamma W}+x^{-\epsilon/2+o(1)})}\right).
$$
Take $\kappa$ small enough that the second term inside the
square root is $o(\delta^2)$. Since $\mathcal S>1+\delta$
and $Q=1+o(\delta)$, the left side minus $\mathcal S/Q$
is $\gg\mathcal S\delta$. This proves the stated exception
count, including the initial discards.

## 3. The long progressions and a slope chosen after the reports

On one of the long progressions in §2 write $w'$ for its
consecutive integer parameter. All physical inputs are affine
in $w'$ with the same step, a multiple of $2^{W+2}H Q_a$.
Their total displacement is at most $10MNH$ and the inputs
lie between $x$ and $4x$. Use the full joint record of all
prime hits through $Y$ at the addresses specified in §1 for
all four copies, **including** the hidden hits. Merge repetitions.
There are $O(W)$ physical labels. Let $S$ be the part of
this record with the hidden hits left out, including all
permitted reports even if they were not requested. It is safe
to enlarge the record for this calculation since the tests
and coefficients have already been chosen. The original
second moment condition (3) is used only on its own cells in §2.

For
$$
 F_b(n)=\prod_{\substack{l\le b\\l\mid n}}(1-1/l),\qquad
 \chi_b(n)=\mathbf1_{\text{no prime }l\le b\text{ divides }n},
$$
the [Euler product identity](paired-intact-early-band.md#1-statement)
gives
$$
                V_P(n)-V_b(n)
           =n(F_P(n)-F_b(n))-\chi_P(n)+\chi_b(n).               \tag{10}
$$
The middle slots are affine in $w'$ once $S$ is fixed, also
for the scattered indices with cutoff up to $Y$. In the first
$W$ slots the residue modulo $2^j$ of (10) is known from $S$
and the low binary residue of $n$. Indeed the product
denominators have two-part at most two, and odd factors can
be inverted after clearing this two.

At the last $W$ slots of the modified columns and the first
$W$ omitted slots of all columns use (10) with $b=Y$ and
freeze the prefactor $n$ to its value at the start of the
progression. Keep the reference terms exactly and truncate
the remote omissions after $L+W$. By
[Early Band §§3,7](paired-intact-early-band.md#3-the-observed-terms-and-the-true-tails),
the total error in turns including the allowed omission
coefficients is
$$
 \ll e^{.005W}\left(2^W x2^{-L}(\ln x)e^{-W}
                   + 2^WMNH\,2^{-L}+x2^{-L-W}\right)
             \ll e^{-.28W}.
$$
Here $x2^{-L}=e^{o(W)}$ and $MNH/x\ll x^{-.05}$.
In particular each fourth-column final slot still occurs with
coefficient $\pm1$ before its binary weight in the four-copy
product. The omission terms on that base start strictly after $L$.

Consequently it suffices to bound
$$
             \mathbb E_{w'} e(\beta_S w') f(\mathcal R),
                 \qquad |f|\le1,                               \tag{11}
$$
where $\mathcal R$ is the full prime record. The slope
$\beta_S$ depends only on the disclosed part. The function
$f$ contains the frozen final and omitted exponentials, the
remaining record phases and an arbitrary multiplier of $S$.
On artificial records use the same formulas, extending the
choices for impossible disclosures arbitrarily within the
allowed family and assigning a zero multiplier there.

### Uniform comparison for individual patterns

Set $T=x^{\epsilon/100}$, so the interval in (11) has at
least $T^{50}$ terms. Omit primes dividing the current physical
step from the counting argument, keeping their deterministic
answers. At each other prime $am<l\le Y$ the observed labels
are specified by $h_l=O(W)$ distinct classes in $w'\bmod l$.
Coincident classes count once. Denote the independent uniform
residue law at these primes by $\pi$.

For a subprogression $\mathcal L$ of $w'$ write
$\pi_{\mathcal L}$ for the same law with answers additionally
frozen at primes dividing the new stride, using its actual
class. Partition the primes into groups
$W2^{-b-1}<\ln l\le W2^{-b}$, $b\ge0$. Retain a full
pattern $\mathcal R$ if at most $D_0=2\lceil C_1 W\rceil$
primes hit in each group, counting only primes in the original
independent law $\pi$. For every such pattern and every
$\mathcal L$ of at least $T$ terms we have
$$
 \Pr_{\mathcal L}(\mathcal R)
  =(1+O(e^{-\gamma_0 W}))\,\pi_{\mathcal L}(\mathcal R)
                        +O(N_{\mathcal R}/T),\qquad
          \sum_{\mathcal R\ \rm retained}N_{\mathcal R}\le T^{.1}
                                                                  \tag{12}
$$
for some $\gamma_0>0$. Crucially $N_{\mathcal R}$ is independent
of $\mathcal L$. On the original interval and under $\pi$
the total discarded mass is $e^{-\Omega(W)}$.

Here are the counting details extending
[Early Band §2](paired-intact-early-band.md#2-a-distribution-estimate-for-many-simultaneous-prime-observations).
Each group has $\sum h_l/l\le C_0W$ by Mertens' theorem,
and there are $O(\ln W)$ groups. The union bound over
$D_0$ hits gives at most $(C_0W)^{D_0}/D_0!$ per group in
the independent law. The original interval costs at most
twice this by CRT, since every product of $D_0$ such primes
is at most $e^{D_0W}$. Choose $C_1$ large and then $c$ small.

For a retained pattern first remove any newly forced answers.
An incompatibility gives zero on both sides. Impose the
remaining prescribed hits exactly. In each group use the
even Bonferroni sum through order $D_0$ as a nonnegative
majorant for avoiding the other primes, and the odd sum
through order $D_0+1$ as a minorant. The product of majorants
is an upper bound. For a lower bound subtract from this
product the sum, over groups, of the even-minus-odd difference
times all other majorants. This follows by telescoping the
difference from the product of the true avoidance indicators.
Under independent residues the mean difference in one group
is at most $(C_0W)^{D_0+1}/(D_0+1)!$, while its true
avoidance probability is at least $\exp(-2C_0W)$ since
$h_l/l=o(1)$. This gives the relative error in (12).

Count all expansion terms with multiplicity **before**
removing any forced primes, including the constant term
of every avoidance expansion. This gives admissible
$N_{\mathcal R}$. Forced hits remove prescribed factors and
forced misses remove avoidance terms, with no increase in
the count. Each term costs at most $1/T$ in rounding the
remaining CRT progression. Before restrictions each term
uses at most $2D_0+1$ primes per group. Its modulus is at
most $\exp((4D_0+2)W)$. Given the modulus, tag each prime
as a prescribed or expansion hit and choose one of $O(W)$
classes there. These tags recover the original pattern,
with all other primes misses. The tags and the choice of
a possible subtraction group give $\exp(o(W^2))$ descriptions
per modulus. Decreasing $c$ makes both the total count and
each modulus at most $T^{.1}$. This proves (12). The same
proof on the original interval gives summed excess
$e^{-\Omega(W)}$ for its nonnegative majorants.

### Different denominators for different records

Choose a Dirichlet approximation separately at every disclosed
record,
$$
        |\beta_S-b_S/d_S|\le 2/(d_ST^8),\qquad
              1\le d_S\le T^8,\quad (b_S,d_S)=1 .
$$
When $d_S>T$, discard unretained full patterns and replace
each retained pattern indicator by its original nonnegative
majorant. The total cost in (11) is $e^{-\Omega(W)}$ by the
summed excess and discarded mass just proved. Each expansion
progression has step $l\le T^{.1}$, so
$\|l\beta_S\|\ge1/(2d_S)$. Thus each unnormalized exponential
sum is $O(T^8)$ and the total divided by the interval length
is $O(T^{8.1-50})$.

For each other $S$ split the original interval into blocks of
length between $T^3$ and $2T^3$ up to rounding, and each block
into classes modulo $d_S$. On every resulting piece
$\mathcal L$, the character $e(\beta_S w')$ is constant to
$O(T^{-5})$ and there are at least $T$ terms. In each retained
pattern with this $S$, replace its piece probabilities by
$\pi_{\mathcal L}$ using (12). The weights
$\omega_{\mathcal L}=|\mathcal L|/|\text{original interval}|$
sum to one for each individual pattern, so the summed additive
errors are $O(T^{-.9})$.

The relative errors are controlled by a separate identity
for **each** full pattern with this $S$,
$$
        \sum_{\mathcal L}\omega_{\mathcal L}
                   \pi_{\mathcal L}(\mathcal R)
                  =(1+O(T^{-2}))\pi(\mathcal R).               \tag{13}
$$
Indeed uniform averaging over the $d_S$ classes in a block
restores the original independent probability exactly by
CRT on the newly forced primes. The within-block weights
differ relatively from $1/d_S$ by $O(T^{-2})$. Thus (13)
holds even when the denominator changes with the pattern.
It bounds the sum of relative errors by $O(e^{-\gamma_0 W})$.
It also permits restoring all unretained full patterns in
the independent calculation at cost $e^{-\Omega(W)}$.
We may still omit records $S$ with more than $D_0$
**disclosed** hit primes in any group since they had no
retained completions.

The remaining task is to bound the expectation of $f$ under
$\pi_{\mathcal L}$ conditional on a fixed such $S$ of positive
probability, uniformly on its major-arc pieces. The constant
character on a piece is harmless. By (13) the total weights
$\omega_{\mathcal L}\pi_{\mathcal L}(S)$ over these records
and their respective pieces are at most $1+O(T^{-2})$.

## 4. Contraction from the last slots

Under $\pi_{\mathcal L}$ the prime residues remain independent
after fixing $S$, since the disclosures are separate conditions
at each prime. Start with the pool
$e^{.35W}<l\le e^{.40W}$. Remove primes dividing the physical
step, the extra denominator $d_S$, or any nonzero difference
of recorded physical addresses. Remove also every prime with
a disclosed hit. Only polynomially many primes in $\ln x$ are
removed, by the sizes of these integers, the number of labels
and the bound on disclosed hits in §3.

For each remaining prime $l$ all hidden labels are distinct
modulo $l$ and disjoint from the disclosed labels. Indeed no
active fourth column occurs as an unmodified column in another
copy, and the nine bases are separated. Given the disclosed
misses at $h_l^*=O(W)$ distinct classes, a specified hidden
label is hit with probability $1/(l-h_l^*)$. At most one
such label is hit. Replace this law by independent Poisson
counts of the same mean at each hidden label. Comparing
zero, single and multiple hits costs in total variation at most
$$
       O\left(W^2\sum_{l>e^{.35W}}l^{-2}\right)=e^{-\Omega(W)} .
$$
Use the distinct prime factors at each label if there are
repeated counts. The replacement separates all the hidden
labels, with mean number of hits at each
$$
              \lambda=\sum_{l\ \mathrm{remaining}}\frac1{l-h_l^*}
                         =\ln(.40/.35)+o(1)
$$
by Mertens' theorem. Thus exactly one hit occurs with fixed
positive probability bounded away from zero. On that event
the name $l$ has probability $1/((l-h_l^*)\lambda)$.

Use the $\gg W$ hidden labels on one fourth column,
$.72W\le L-j\le .78W$. Condition on all data except their
remaining pool counts. At each such label with exactly one
hit, the dependence in turns on its name, up to sign and a
fixed translation, is
$$
       C_j/l,\qquad
       C_j=2^{-j}n_j^*
            \prod_{\substack{b\le Y\ \mathrm{hit\ at\ this\ label}\\
                              b\ \mathrm{outside\ the\ remaining\ pool}}}
                          (1-1/b),
$$
where $n_j^*$ is the frozen input. This follows from (10)
since $\chi_Y=0$ on a hit. The name affects no other term.
The product is $\gg1/W$ by Mertens' theorem even for artificial
records. Hence, using $x2^{-L}=e^{o(W)}$,
$$
                         e^{.49W}<C_j<e^{.56W}.
$$

For any dyadic range $R<l\le2R$ meeting the pool,
$C_j/R\gg e^{.09W}$ and $R^2/C_j\gg e^{.14W}$.
The inverse image of any fixed circular arc of length
$\theta>0$ under $C_j/l\bmod1$ is contained in
$O(C_j/R)$ intervals of length at most $4\theta R^2/C_j$
by monotonicity and the derivative. Extend clipped intervals
to this length. The ordinary interval bound for primes
([Brun–Titchmarsh](https://archimede.pages.math.cnrs.fr/tme-emt-wiki/_downloads/7c45357d156132d1bf94ff51ee6d5c75/tme-emt-wiki.pdf#page=67)
with modulus one) gives at most $O(\theta R/W)$ primes
in total, with absolute constant for all sufficiently large
scales depending on $\theta$. Multiply by $O(1/R)$ for the
name probabilities and sum over $O(W)$ dyadic ranges.
The probability of any such arc on a single hit is $O(\theta)$.
Choose $\theta$ small enough that this is at most $1/2$.
Projection on the direction of the mean gives a fixed strict
contraction in modulus.

The single-hit probability is bounded below and the conditional
expectation factors over the tested labels. This gives
$e^{-\Omega(W)}$ in the Poisson law and hence under the required
conditional independent law. By §3 this proves the long
progression estimate used in (9), completing the proof of (5).

## 5. Local spectra and the genuine remainder

### Several frequencies on a cell

For a progression $\mathcal P$ with no reports put
$r=r_{\mathcal P}+d u$, $0\le u<n_{\mathcal P}=|\mathcal P|$.
Fix a common sublist and $\ell$ on this progression. For
any $\beta\in\mathbb R$ and any set $\mathcal J$ of at most
$K$ distinct residues modulo $n_{\mathcal P}$ take
$$
 \sum_{j\in\mathcal J}
    \left|\mathbb E_{r\in\mathcal P}
     e\left(A'_i-\ell U_i+(\beta+j/n_{\mathcal P})u\right)
    \right|^2.                                                  \tag{14}
$$
The characters are orthogonal in the progression measure,
and the common factor has modulus one. By taking a unit
combination with coefficients proportional to the conjugate
means, (14) is realized by (3)–(4) with
$\Lambda=\sqrt K$. The zero case is immediate.
The use of $u$ in place of $r$ changes only the linear
slope and a constant rotation. Thus (5) applies to the
maximum of the sum of (14) weighted by $n_{\mathcal P}/N$,
with separate choices on every progression.

After conditioning on reports, use the actual conditional
second moment. For any $K$ single tests $u_b(r)$ on $C$
and any $\eta>0$ one may use
$$
 \sup_{\mathbf a\ne0}
 \frac{|\mathbb E_{r\in C}\sum_b a_b u_b(r)|^2}
      {\mathbb E_{r\in C}|\sum_b a_b u_b(r)|^2
                       +\eta\sum_b |a_b|^2}                     \tag{15}
$$
in (4), taking $\Lambda=\max(1,\sqrt{K/\eta})$ within the
theorem's range. Normalize the denominator to one and apply
Cauchy to the coefficients. No separation between masks is
required. Without normalization, ordinary frequencies can
coincide upon conditioning. For instance when $d=1$ and
$n_{\mathcal P}$ is even, disclosure of the row parity
makes modes $0$ and $n_{\mathcal P}/2$ collinear.

### More choices of actual middle terms

At a middle slot let $\mathcal B$ be the primes in $(P,am]$
or, for a designated slot, $(P,Y]$. The test may retain
terms according to **any collection of nonempty subsets**
of $\mathcal B$ occurring as
$\{l\in\mathcal B:l\mid n/d\}$. This includes the variable
cutoffs of §1. Indeed put $D=\{l\in\mathcal B:l\mid n\}$.
For $\varnothing\ne B\subseteq D$, the contribution with this
exact subset $B$ is
$$
       nF_P(n)\prod_{l\in B}\frac1l
               \prod_{l\in D\setminus B}(1-1/l)
                  -\chi_P(n)\mathbf1_{B=D}.                    \tag{16}
$$
To verify this, give each $d\mid n$ weight $\varphi(d)/n$.
The prime exponents are independent by multiplicativity and
$\sum_{d\mid n}\varphi(d)=n$. For each $l\mid n$ the probability
that $l\mid n/d$ is $1/l$. Exclude small complementary primes
through $P$ to obtain $F_P(n)$. The term $d=n$ cannot occur,
and the subtraction removes $d=1$. Formula (16) is affine
once the data of §3 are fixed. Hence the proof is unchanged.
The empty subset would require subtracting $\varphi(n)$
for $d=n$, which is generally unavailable from these data.

### A test on the terms left out of the fourth column

Fix any allowed partition, reports and sublists on its cells,
and let $E(r)$ denote the corresponding omitted fourth-column
sum in §1. Define
$$
 R_{\rm loc}^2=\sum_C\frac{|C|}{N}
             \sup_{\alpha\in\mathbb R}
              |\mathbb E_{r\in C}e(E(r)+\alpha r)|^2 .
$$
Use $D_1$ with the same collection of allowed sublists,
including (16) if used. For either reference and the original
uniform measure on all rows we have
$$
 \begin{aligned}
  \Re\mathbb E_r(e(U_i)-e(A_i))
       &\ge \rho-\sqrt{D_1}-\sqrt{1-R_{\rm loc}^2}-o(1),\\
  R_{\rm loc}&\le\sqrt{D_1}+2\pi\sqrt{\mathbb E_r\|Y_i\|^2},
  \qquad \rho=\exp(-1/(8\ln2)).
 \end{aligned}
$$
Here $\|\cdot\|$ denotes distance to the nearest integer.
Project $e(E)$ onto the span of the maximizing characters
$\mathbf1_C e(-\alpha_C r)$, whose supports are disjoint.
The projection of $e(-A'_i)$ onto the same space has norm
at most $\sqrt{D_1}$ using (2) with $\ell=0$. Cauchy and
the [true omission mean](paired-poisson.md#1-statements)
give the first line. For the second, compare $e(E)$ with
$e(U_i-A'_i)$ in row norm and use (2) with $\ell=1$.
Consequently at exact agreement modulo one the maximum of
$R_{\rm loc}^2$ itself obeys (5) with $\Lambda=1$. A lower
bound strong enough to contradict this consequence is missing.
