# Sharp limits for reports on the global deletion process

We give a quantitative variant of [Literal Process](paired-intact-literal-process.md).
The same nested sets of divisor indices work at every legal gap
and step of a scale. The change in the actual first harmonic
has a prescribed conditional mean, even given an arbitrary
report with $o(N)$ values on the rows at each start. At every
fixed row one can instead report $o(X/m)$ values on the starts.
Both thresholds are sharp for uniformity over prescribed menus
of reports. The proof uses a restriction on how many distinct
inputs can share divisor indices between two starts.

The changes remove individual terms in the original odd pairing.
They have negligible effect on the true omitted tails. These
estimates leave the gain on the unchanged lists open.

## 1. Statement

Use [Literal Band §1](paired-intact-literal-band.md) with the
ordinary uniform scan $t$, uniform rows $N\le r<2N$, and
$e(x)=\exp(2\pi\mathrm i x)$. In particular
$$
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,\quad
 \Pi=\prod_{p\le P}p,\quad v=\varphi(\Pi)/\Pi,\quad
 M=\lfloor m/2\rfloor,\quad D=\sqrt X\exp(-B^4).
$$
Here and below $p$ denotes a prime. The four remote columns
have offsets $b=2rh+\sigma$, $\sigma=0,h,G,G+h$, with
$h=2p_*\Pi$ and $m^3\le p_*\le2m^3$. In slots $1\le j\le L$
a hit of $d$ means $1<d<n$, $d\mid n$, $(n/d,\Pi)=1$
at $n=t+b+j$. Its turn is $\epsilon_b\varphi(d)/2^j$,
with signs $+,-,-,+$ in the order listed. Write $Z_E$
for the sum of these turns for indices $d\in E$.

At every scale prescribe two kinds of tests at each trial.
All functions have complex modulus at most one.

* Prescribe individual functions on starts for each fixed row,
  and on rows for each fixed start.
* Prescribe reports, meaning partitions of the starts into at
  most $K_t$ cells for each fixed row, and partitions of the
  rows into at most $K_r$ cells for each fixed start.
  Each report may come with a prescribed multiplier $\psi$
  on the full sample. Test by **all** functions $F=\psi f$
  with $f$ constant on each cell of the report.

Each of these lists of functions or partitions can have up to
$\exp(J)$ entries, $1\le J\le DB/m$. The test data are fixed
before selecting the deletion sets. They may use the full
original trial, including the true actual and omitted phases.

**Theorem.** There are increasing sets $E(c)$, $c\ge0$,
in $[D,D(1+1/B)]$, with $E(0)=\varnothing$ and, for bounded $c$,
$$
           \sum_{d\in E(c)}1/d=(c+O(1/m))/(4Mv).
$$
For any fixed $k,C$, bounded times $0=c_0<c_1<\dots<c_k$
and integers $|a_i|\le m^C$, put $E_i=E(c_i)\setminus E(c_{i-1})$.
Let $R_i$ count the hits of $E_i$ in the early slots $j\le M$.
With arbitrary real $\theta_i$, set
$$
 \begin{aligned}
 W&=\sum_{i=1}^k (a_i Z_{E_i}+\theta_i R_i),\qquad
 Q=\sqrt{Jm/(DB)},\\
 z&=\exp\left(\sum_i(c_i-c_{i-1})
                     (\mathbf1_{a_i=0}e(\theta_i)-1)\right).
 \end{aligned}
$$
The values $z$ are the joint Fourier coefficients of independent
Poisson counts of means $c_i-c_{i-1}$ and sums of that many
independent uniform circle turns, with all $\theta_i=0$
giving the test in Literal Process.
Uniformly over trials, with these same sets, the individual
tests satisfy
$$
 \boxed{\begin{aligned}
 \sup_r\sup_F|\mathbb E_t F(e(W)-z)| &\ll Q+m^{-3/8+o(1)},\\
 \mathbb E_t\sup_F|\mathbb E_r F(e(W)-z)| &\ll Q+m^{-3/8+o(1)} .
 \end{aligned}}                                               \tag{1}
$$
For the tests of reports we have
$$
 \boxed{\begin{aligned}
 \sup_r\sup_F|\mathbb E_t F(e(W)-z)|
        &\ll Q+\sqrt{mK_t/X}+m^{-3/16+o(1)},\\
 \mathbb E_t\sup_F|\mathbb E_r F(e(W)-z)|
        &\ll Q+\sqrt{K_r/N}+m^{-3/16+o(1)} .
 \end{aligned}}                                               \tag{2}
$$
The constants may depend on $k,C$ and an upper bound for $c_k$.
For example $J=DB/m^{7/4}$ gives $Q=m^{-3/8}$.

Taking $W=-Z_{E(c)}$ and $F=e(A_i)$ gives the multiplier
$e^{-c}$ on the actual finite harmonic against both original
references, with the errors of (1). With $\psi=e(A_i)$ the same
conclusion holds given any prescribed report, in mean
absolute error as in (2). The mean occurrence count
through $L$ at each row is $cL/M+O(1/m)$. Extending these
deletions to the true omission costs at most $X^{-1/2+o(1)}$
in the unit by [Literal Band §1](paired-intact-literal-band.md).
The reciprocal cost has the optimal order there for fixed
$c>0$.

## 2. Weighting the indices

Call integers coprime to $\Pi$ rough. Take as pool $\mathcal D$
the rough indices of the stated band, excluding all multiples
of primes in $[m^3,2m^3]$. Thus $(d,2h)=1$ for every legal
step, and a hit of a pool index means exactly $d\mid n$ and
$n$ rough. Set
$$
 Z=\exp(m/B^4),\quad w(n)=2^{-\sum_{2m^3<p\le Z}\nu_p(n)},\qquad
 \beta=\sum_{d\in\mathcal D}w(d)/d,\quad \Lambda=4Mv\beta .
$$
The weight is completely multiplicative. At fixed row use all
pool hits in the $4M$ early positions $1\le j\le M$, writing
$R$ for the weighted count and $T_a$ for the weighted sum of
$e(a\epsilon_b\varphi(d)/2^j)$ at those hits. For integers
$1\le |a|\le m^C$ we will prove
$$
  \Lambda=m^{1/2+o(1)},\qquad
  \mathbb E_t(R-\Lambda)^2+\mathbb E_t|T_a|^2\le m^{1/4+o(1)}.   \tag{3}
$$

For $u=1,2$,
$\sum_{d\in\mathcal D}w(d)^u/d=m^{2^{-u}-1+o(1)}$.
Indeed, up to the harmonic cost $O(m^{-3})$ of squares
of tested primes, the weight agrees with the product of
$1-(1-2^{-u})\mathbf1_{p\mid d}$ over the tested primes.
Include also $1-\mathbf1_{p\mid d}$ for the excluded primes.
Use Bonferroni through degrees $2\lceil B^2\rceil$ and one
less. Each monomial uses a distinct modulus at most
$Z^{O(B^2)}=X^{o(1)}$, so replacing divisibilities by independent
events of probabilities $1/p$ costs $X^{-1/2+o(1)}$ by
interval counting and partial summation. In this model the
truncation error is at most
$(O(B))^{2\lceil B^2\rceil}/(2\lceil B^2\rceil)!$.
Mertens gives the result since the tested primes have
reciprocal mass $B+O(\ln B)$, the excluded primes cost
$O(\ln B)$ and the interval has harmonic mass $\asymp 1/B$.

In particular $\beta=m^{-1/2+o(1)}$. Counting complete periods
modulo $d\Pi$ shows $\mathbb E_t R=\Lambda+O(X^{-.3})$,
and the expected sum of squared hit weights is $\le m^{1/4+o(1)}$.
For distinct hits at the same address we need the same bound
on the sum of products of hit weights.

For any interval $I$ of length $L'\asymp T$ or $L'\asymp T/B$,
$1\ll L'$, $1\le T\le X$, we have
$$
        (L')^{-1}\sum_{n\in I\cap\mathbb N}w(n)^u
                  \le m^{o(1)}(1+\ln T)^{2^{-u}-1}.             \tag{4}
$$
For $\ln T\le B^8$ this is trivial. Otherwise use the same
Bonferroni upper bound on just the primes
$2m^3<p\le\exp((\ln T)/B^4)$, of reciprocal mass
$\ln\ln T+O(\ln B)$. Replacing powers by distinct divisibility
tests gives an upper bound here, and rounding costs
$T^{O(1/B^2)}/L'$.

Write $d=gf$, $d'=gf'$, $g=(d,d')$ at one input.
Distinctness forces $g\le D/B$. The joint hit probability
is $O(1/(gff'))$ by divisibility by the lcm. Drop roughness
and coprimality. For a dyad $G_0\le g<2G_0$ use (4) on the
intervals for $f,f'$ of length $D/(Bg)\ge1$, and on $g$.
Since $w(d)w(d')=w(g)^2w(f)w(f')$, the expected sum at one
address is bounded by
$$
 m^{o(1)}\sum_{G_0}
          (1+\ln G_0)^{-3/4}(1+\ln(D/G_0))^{-1}
                         \le m^{-3/4+o(1)} .
$$
Split at $\sqrt D$. On the lower half summing the first
factor costs $O(m^{1/4})$, and on the upper half summing
the second costs $O(B)$. Summing over addresses proves the
assertion. In particular, writing $R_{\max}$ for the largest
weighted count at any one early position,
$$
                 \mathbb E_t R_{\max}^2\le m^{1/4+o(1)}.       \tag{5}
$$

## 3. Distinct addresses

At two inputs $n,n+\Delta$ with $\Delta\ne0$, write
$V(\Delta)$ for the rough pair density over one period
modulo $\Pi$. With $g=(d,d')$, the joint hit probability is
$$
       \frac{g\mathbf1_{g\mid\Delta}}{dd'}
                         (V(\Delta)+O(m^{-10})).
$$
Indeed the divisibilities give one progression if compatible,
of step coprime to $\Pi$ and length $\gg\exp(2B^4)$.
Each prime through $P$ forbids at most two residues,
so the same Bonferroni argument as in §2 uses
$\exp(O(B^3))$ progression indicators and gives the stated
precision, including the rounding costs.

In both second moments we can replace the probability by
$V(\Delta)/(dd')$ with total absolute error $m^{o(1)}$.
To check this, the cost of replacing $g\mathbf1_{g\mid\Delta}$
by one is bounded using
$$
       |g\mathbf1_{g\mid\Delta}-1|
           \le \sum_{\substack{l\mid g\\ l>1}}
                              (l\mathbf1_{l\mid\Delta}+1).
$$
Only rough $l$ occur. The sum of $w(d)/d$ for $l\mid d$
is $\le m^{-1/2+o(1)}/l$ for $l\le X^{.02}$ by (4)
after division by $l$, and $\ll 1/l$ otherwise by interval
counting. Thus at a given address pair the error costs
$$
 m^{-1+o(1)}\left(
    \sum_{l>P}\frac1{l^2}
          +\sum_{\substack{l\mid\Delta\\l>1,\ l\ {\rm rough}}}
                    \frac1l\right)+X^{-.02+o(1)}.
$$
For the last term use the divisor bound. The second sum
is $O(\sum_{p\mid\Delta,\ p>P}1/p)$ by Euler expansion,
since $\Delta$ has $O(m/B)$ primes above $P$. At each
first address, averaging over the distinct second
addresses costs
$$
            \ll\sum_{P<p\le 5X}(1/p+1/m)/p\ll B/m.
$$
This gives $m^{o(1)}$ after summation. The $O(m^{-10})$
sieve error is harmless by the same argument and the
bound $O(m^2\beta^2)$ for the sum with factor one.

For the count we use
$$
   V(\Delta)=v^2\prod_{p\le P}\left(1-\frac1{(p-1)^2}
                      +\frac{p\mathbf1_{p\mid\Delta}}{(p-1)^2}\right).
$$
As in [Literal Orders §2](paired-intact-literal-orders.md),
expanding the product into $\sum_{l\mid\Pi}c_l\mathbf1_{l\mid\Delta}$
gives $\sum_l c_l/l=1$ and $\sum_l |c_l|=1/v$.
For each column pair the number of depth pairs at distinct
addresses with $l\mid\Delta$ is $M^2/l+O(m)$. Thus the
resulting count sum is $\Lambda^2+O(mv\beta^2)$.

For $a\ne0$ use
$$
             F_{j,a}=\sum_{d\in\mathcal D}\frac{w(d)}d
                                         e(a\varphi(d)/2^j).
$$
For either column sign the modulus is the same. The sum
for the second moment of $T_a$ after the replacement costs
at most $(4\sum_j|F_{j,a}|)^2\le16M\sum_j |F_{j,a}|^2$.
We show this is $m^{o(1)}$.

Take $d$ with probabilities $w(d)/(d\beta)$. Each atom
has mass $\le 2^{-M}\exp(O(B^4))$.
As in [Literal Digits §§3–4](paired-intact-literal-digits.md)
discard $\Omega(d)>100B$ or $\Omega(p-1)>100B$ for a
prime $p\mid d$ at cost $O(m^{-20})$ in probability,
counting prime factors with multiplicity. The Euler bound
there applies through $2D$, and normalization costs
$m^{1/2+o(1)}$. Each remaining totient has at most
$\exp(O(B^2\ln B))$ preimages by the same factor assignment.
Thus the $M$ bits of $\varphi(d)$ in the normalized remaining
law have entropy deficit $O(B^4)$ in nats.

Put $l=\lceil(C+6)\log_2 m\rceil$. For $j\ge l$, the
leading $l$ fractional bits of $\varphi(d)/2^j$ determine
the unit to $O(m^{-6})$, and on the uniform grid it has
mean zero. By Pinsker the square of the mean is at most
a constant times the block entropy deficit plus $O(m^{-12})$.
Within each residue class of $j$ modulo $l$ the blocks are
disjoint, so subadditivity bounds their total deficit by
$O(B^4)$. This proves $\sum_j |F_{j,a}|^2\le\beta^2m^{o(1)}$
including the first $l$ depths and restored exceptions.
This finishes (3).

## 4. One selection for the scale

Give each $d\in\mathcal D$ an independent uniform label on
$(0,1)$, including $d$ by time $c$ if its label is at most
$c w(d)/\Lambda$. Denote label expectation by $\mathbb E_*$.
Write $Y$ for $e(W)$ using just early slots. Then
$$
          \sup_r\mathbb E_t|\mathbb E_*Y-z|\le m^{-3/8+o(1)}.  \tag{6}
$$
Indeed, at each row the starts with repeated indices have
probability $X^{-1/2+o(1)}$ by the divisor bound on each
nonzero address difference. Else $\mathbb E_*Y$ is a product
over hits. At a hit of turn $x$ the factor is
$$
       1+\frac{w(d)}{\Lambda}
            \sum_i(c_i-c_{i-1})(e(a_i x+\theta_i)-1).
$$
In its logarithm the linear terms sum over hits to
$\sum_i(c_i-c_{i-1})(e(\theta_i)T_{a_i}-R)/\Lambda$
with $T_0=R$. Their mean absolute error from the exponent
defining $z$ is $m^{-3/8+o(1)}$ by (3). The expected sum of remainder bounds is
$\ll_{c_k}m^{1/4+o(1)}/\Lambda^2$ by §2. Exponentiation
on the left half-plane proves (6). Later slots cost
$O(m^{C+1}D2^{-M})$ in mean over starts, even before
selection, by summing the divisibility probabilities $O(1/d)$.

One label affects a test average at fixed row by at most
$O(mv/D)$ by complete periods through $d\Pi$. At fixed
start the roughness of each input is constant over rows.
There are $O(m/B)$ rough addresses by the elementary sieve
of [Literal Incidence §2](paired-intact-literal-incidence.md),
whose support $m^{1/8}$ gives $O(m/B+m^{1/2})$ here.
Each such address costs $O(1/d+1/N)=O(1/D)$ in row mass
since $(d,2h)=1$. Thus in either case one label costs at
most $L_0=C_0 m/(BD)$ for an absolute constant $C_0$.
This holds for the supremum over tests of a fixed report too.

Expose the labels successively. A martingale difference of
a real or imaginary test average has magnitude $\le L_0$
and conditional variance $\le L_0^2 c_k w(d)/\Lambda$,
by comparison with a label giving no selection. The sum
of the variance bounds is $\ll c_k L_0$, since
$\sum_d w(d)\ll D\beta$. A deviation above $u\le1$ has
probability at most $4\exp(-c_*u^2/((1+c_k)L_0))$
for an absolute $c_*>0$. Apply $e^x\le1+x+x^2$ at
$|x|\le1$ with exponential parameter a sufficiently
small multiple of $u/((1+c_k)L_0)$ and iterate conditional
expectations.

Use threshold $1/m+C_1\sqrt{1+c_k}\,Q$ for sufficiently
large $C_1$, taking the trivial bound for thresholds
above one. Sum over all trial parameters, starts, rows and
prescribed menus. Include times on a mesh of step $1/m$
in $[0,B]$, $\theta_i\bmod1$ on the same mesh,
$k\le B$, and $|a_i|\le m^B$. The number
of choices is at most $\exp(J+O(m+B^3))$, so the union
cost tends to zero. For the reciprocal sum multiplied by
$4Mv$ and mean occurrence counts over starts use threshold
$1/m$ without test menus. Their one-label bounds are the
same, and their expectations through time $c$ on this mesh
are $c$ and $cL/M+O(X^{-.3})$ by normalization and complete
periods. Thus crossing any mesh interval costs $O(1/m)$
in both averaged tests, using the count for that interval
and the bound two per change. Approximating the $\theta_i$
costs $O_{c_k}(1/m)$ by the total count estimate. This
proves (1) by (6),
and supplies the cost and count estimates.

## 5. The variance given a report

Write $Y_u$ for the early unit times the prescribed
multiplier $\psi(u)$ at a sample $u$, either
a row at fixed start or a start at fixed row. For a report
with cells $C(u)$ the expected supremum over cell functions
of the absolute average against $Y_u-\mathbb E_*Y_u$ is
$$
   \mathbb E_*\mathbb E_u\left|
         \mathbb E_{u'\in C(u)}(Y_{u'}-\mathbb E_*Y_{u'})
                                     \right|.
$$
By Cauchy its square is bounded by the mean absolute
label covariance for a uniform first sample and uniform
second one from the same cell. Each such covariance is at most
$$
       \min\left(2,\frac{4c_k}{\Lambda}
                \sum_{d\ {\rm hitting\ both\ samples}}w(d)\right).
$$
Indeed replace the labels shared by the second sample
by independent copies and bound the probability that
either copy gives a selection. If the shared indices occur
at only $O(1)$ addresses at the first sample, this costs
$O_{c_k}(R_{\max}/\Lambda)$. By (5) its average in the scan
is $O_{c_k}(m^{-3/8+o(1)})$.

### Two rows at one start

Write $H=2h$ and
$\mathcal Z=\{\sigma+j:\sigma=0,h,G,G+h,\ 1\le j\le M\}$.
The inputs are $n=t+Hr+z_0$ for $z_0\in\mathcal Z$.
Except on a set of $(t,r)$-probability $O(X^{-.04})$,
for every $r'\ne r$ the shared pool indices occur on the
first row at a single address or nowhere.

Exclude a pair of hits on the first row at distinct
addresses with $\gcd(d,d')>X^{.05}$. As in Literal Incidence
§3 this costs $X^{-.05+o(1)}$. Indeed the gcd divides
the nonzero address difference and a given gcd $g$ allows
$O(D^2/g^2)$ divisor pairs of cost $O(g/D^2)$ each.
Now for fixed $r'\ne r$ and two address choices on each
row, the shared $d,d'$ must divide the corresponding
differences $H(r'-r)+z'_0-z_0$, both nonzero. Indeed a
gap term would force $p_*\mid G+l$ for some $|l|\le m$,
forbidden by legality, and without a gap term the coefficient
of $h$ is nonzero. Thus there are $X^{o(1)}$ choices.
For each choice the two congruences on $t$ from the first
row have joint probability at most
$O(1/[d,d']+1/X)\le X^{-.95+o(1)}$. This absorbs all
$N\le X^{.8}$ second rows and proves the assertion.

### Two starts at one row

Keep a fixed row. Write $x=t+b$ and $y=t'+b'$ for any pair
of remote column origins, with $b,b'$ including the row
offset. We will allow $t'$ close to $t$ after translation,
meaning that
$$
             |t+b-(t'+b')|\le m
                 \quad\text{for some such pair }b,b'.          \tag{7}
$$
For each $t$ this allows only $O(m)$ starts $t'$.
We claim that except for $O(X^{-.04})$ of the first starts,
for **every** $t'$ outside (7), the shared pool labels
occur on the first list at only $O(1)$ distinct addresses
in the early slots.

Exclude first starts with two early hits at different
addresses and gcd above $X^{.05}$ as above. Suppose more
than $16\cdot 30$ distinct first addresses have shared
labels. For each choose one shared label and one second
address. There are more than 30 matches with the same
column pair $b,b'$, and hence distinct first depths
$j_i$, with indices satisfying
$$
                d_i\mid x+j_i,\qquad d_i\mid y+j_i'
                        \qquad(1\le j_i,j_i'\le M).
$$
The $d_i$ are distinct by the gcd exclusion. Both inputs
are rough by the pool restriction.

Separate the matches by the ratio $(y+j_i')/(x+j_i)$.
If two have equal ratio, it equals
$(j_i'-j_l')/(j_i-j_l)$, hence its reduced denominator
is at most $M$. It cannot be an integer, since both inputs
are in $[2X,3X]$ and equality of the two inputs is excluded
by (7). The denominator divides the rough $x+j_i$,
so it exceeds $P=m/10$. Thus each such ratio class has
at most $1+M/P\le6$ members, by the spacing of first
depths. Choose three matches in distinct classes.

For each cyclic pair define a nonzero integer $k_{il}$ by
$$
   (x+j_i)(y+j_l')-(x+j_l)(y+j_i')
                          =k_{il} d_i d_l .
$$
All satisfy $|k_{il}|\ll Xm/D^2=X^{o(1)}$.
Summing cyclically yields
$$
            a d_1d_2+b_* d_2d_3+c d_3d_1 = J,\qquad
          J=\sum_{\rm cyc}(j_i j_l'-j_l j_i')=O(m^2),
$$
where $a=k_{12}$, $b_*=k_{23}$, $c=k_{31}$.
For each fixed $d_3$ this is a divisor equation
$$
              (a d_1+b_*d_3)(a d_2+c d_3)
                         =aJ+b_*c d_3^2 .
$$
The right side is nonzero since $|b_*c|\ge1$,
$d_3^2\ge X^{1-o(1)}$ and $aJ=X^{o(1)}$ in magnitude
or zero. Thus there are only $X^{o(1)}$ choices for
$d_1,d_2$ by the elementary divisor bound. Including all
columns, depths, coefficients and $d_3$ gives at most
$X^{1/2+o(1)}$ candidate triples.
But
$$
       [d_1,d_2,d_3]\ge
            \frac{d_1d_2d_3}{(d_1,d_2)(d_2,d_3)(d_3,d_1)}
                   \ge X^{1.35-o(1)} .
$$
Each triple therefore specifies at most one first start in
the scan, whether or not the second start exists. This
proves the claim.

### Conclusion of (2)

For rows the probability of equality inside one cell,
averaged over the first row, is at most $K_r/N$. For
starts the corresponding probability of (7) is
$O(mK_t/X)$. Thus the averaged squared bounds from the
covariance argument are respectively
$$
     \ll_{c_k} K_r/N+m^{-3/8+o(1)},\qquad
     \ll_{c_k} mK_t/X+m^{-3/8+o(1)} .
$$
For rows one may take the supremum over prescribed
reports at each start before averaging these bounds over
starts, since both the exceptional first samples and the
$R_{\max}$ estimates were independent of the partition.
Take square roots, use Cauchy again for the start average
if needed, and add (6) for the bias. The concentration
step in §4 applies to each report supremum, yielding (2).

## 6. Sharpness of the report thresholds

Take one time $c=1/8$, frequency one, $\theta_1=0$ and $\psi=1$. For $K_r,K_t\ge2$
polynomial-size menus force lower bounds in (2) of order
$\min(1,\sqrt{K_r/N})$ on rows and
$\min(1,\sqrt{mK_t/X})$ on starts, for any sets in the band
of the stated reciprocal cost.

First consider $n$ complex numbers bounded by two, at least
half having modulus $\ge (1-e^{-c})/2$. For $2\le K\le n$
assign them independent uniform colors from $1,\dots,K$.
The sum in each color has expected modulus $\gg\sqrt{n/K}$.
Indeed subtract an independent copy of that sum. The
difference is a sum of independent centered bounded variables
of variance sum $\asymp n/K$ and fourth moment
$O((n/K)^2)$ by expansion, since each contributing index
must occur at least twice. Interpolation and the triangle
inequality prove the assertion.

Thus the expected sum of absolute color sums divided by $n$
is $\gg\sqrt{K/n}$. A menu of $n^3$ partitions achieves this
lower bound for some partition for every such vector. Take
independent samples and apply bounded concentration to their
empirical mean at a sufficiently small constant times
$\sqrt{K/n}$. The failure probability $\exp(-\Omega(n^2))$
absorbs an internal $1/n$ net of size $\exp(O(n\ln n))$.
Extension from the net costs $O(1/n)$. The normalized sum is
exactly the supremum against unit-disk valued cell functions.
This proves the row assertion with $n=N$ and vector
$e(Z_E)-e^{-c}$ at each start.

For starts divide the scan of size $T$ into $n=\lfloor T/M\rfloor$
consecutive full blocks of length $M$ and a final remainder.
An eligible input in a given column affects at most two
full blocks through the early slots. The number of occurrences
across the physical input range of one column is at most
$$
        \sum_{d\in E}\left((T+M)v/d+O(\Pi)\right)
                        \le (c/4+o(1)) n
$$
by complete periods. Thus at most $(2c+o(1))n$ blocks have
an early occurrence. The later turns are negligible in start
mean, so on at least half the blocks the mean of
$e(Z_E)-e^{-c}$ has modulus $\ge(1-e^{-c})/2$. Apply the
color argument to these block averages, assigning the
remainder to any cell at cost $O(1/n)$. In either case
$K>n$ may be handled by using $n$ cells.

For individual tests there is a separate obstruction. At
fixed row use the constant test one and the indicators of
any early occurrence from each possible sublist of at most
$C_2 DB/m$ band indices. This family has size
$\exp(O(DB^2/m))$ by the binomial bound. For sufficiently
large fixed $C_2$ it includes the indicator for the actual
set $E$ of the stated cost. Its complement has mean at
least $1-c-o(1)$ by the first moment. On this complement
the early unit is one, so one of the two tests must give
discrepancy $\ge (1-c)(1-e^{-c})/2-o(1)$ after restoring
late turns. This leaves a factor of order $B$ between the
logarithms of this family size and the scale $DB/m$ in (1).
