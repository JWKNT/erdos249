# A positive logarithmic budget for arbitrary affine records

Use the original one-input test of
[Low Words §§1,10](paired-intact-low-words.md) at either stride.
In addition to the lower half of the row and totient words,
the observer may now see affine valuations of **positive linear
logarithmic cost**. Every odd numerator is allowed, including
one. We retain all original rows in the conditional conclusions.
No estimate on the entire intact first harmonic is implied.

## 1. Statements

Keep the notation of Low Words. Thus $m=1+\lfloor\log_2 X\rfloor$,
$P=m/10$, $\Pi$ is the product of primes through $P$,
$d_0=4p_*\Pi$ or $4\Pi$, and the input on $N=\lfloor X^{.8}\rfloor$
consecutive rows has form
$$
       z=z_*+d_0r=gW,\quad g=(z_*,d_0),\qquad
       W=x+Hr,\quad H=d_0/g,\quad X\le z\le5X .
$$
Put $G=\log_X g$, $a=1-G$, $C=g F_P(g)$,
$\nu=v_2$, $V(z)=CW-\varphi(z)-\chi_P(g)$ and
$e(t)=\exp(2\pi i t)$. Take
$$
   \xi=1/800,\quad 0<\zeta<.04,\qquad
   \zeta m\le j\le(.25+.55G)m,\qquad
   0\le k\le j/2+o(m),\qquad Q=2^j,\quad K=2^k.
$$
Give $R_k=(r\bmod K,\varphi(z)\bmod K)$.

**Affine records.** For fixed $c_0,c_1\ge0$ satisfying
$3c_0+c_1<\xi$, give a record $\mathcal R$ consisting of
the row modulo $D_0D_1$ and at each prime $q\le Y$ the
full valuations of $h_q$ prescribed integer affine forms
of $r$. Allow
$$
        \ln(2D_0)+\ln(2Y)=o(m),\qquad D_1\le X^{c_1},\qquad
        \sum_{q\le Y}h_q\,\frac{\ln q}q\le c_0\ln X .
$$
Assume all prime factors of $D_1$ exceed $m/\sqrt{\ln m}$
and all its prime power factors are $X^{o(1)}$.
In particular $D_1=1$ permits every fixed $c_0<1/2400$.
Then
$$
 \boxed{\displaystyle
  \mathbb E_{\mathcal R,R_k}\left|
    \mathbb E_r\left[e((lV(z)+br)/Q)\mid\mathcal R,R_k\right]\right|=o(1)}
                                                               \tag{1}
$$
for odd $l$ and integral $b$ with $\nu(lCH+b)=o(m)$,
including $b=0$. Both may be chosen from $\mathcal R$.
All adaptive digit conclusions of Low Words §10 hold
with this larger record.

**Common selection.** For every $\eta>0$ there are
$\sigma>0$ and a set $\mathcal S$ of rows of mass at
least $1-\eta$ with the following bound. Take any odd
$D\le X^\xi$ whose prime power factors are $X^{o(1)}$,
and a class $c\bmod D$ with $(x+Hc,D)=1$. Put
$r'=(r-c)/D$ on this class. Then
$$
 \boxed{\displaystyle
   \left|\frac1N\sum_{\substack{r\in\mathcal S\cap I\\r\equiv c\bmod D}}
     F(R_k)e\left(\frac{lV(z)+b'r'}Q+\theta r'\right)\right|
                  \ll_{\eta,\zeta} X^{-\sigma}/D.}             \tag{2}
$$
Here $|F|\le1$ is arbitrary, $l$ odd, $b'$ integral with
$\nu(lDCH+b')=o(m)$, $I$ any row interval and $\theta$
rational of denominator at most $X^\sigma$. All little-oh
rates may be prescribed. The selection is independent of the
test parameters, including the modulus, class and depth.

Use the unchanged selections and arguments of Low Words
with the changes below. On the progression the stride of
$W$ is $H_D=DH$, with $\nu(H_D)=\nu(H)\le3$ and
$(W,H_D)=1$ by the unit condition. Keep $g,C$ as before.
There are $N_D\asymp N/D$ rows in $r'$ with relative
scale $\tau=d_0N/X$ up to rounding. The factor $F$
is a bounded function of $r'\bmod K,\varphi(z)\bmod K$.

## 2. Large prime branches

Use $W=cp$ with $p=P^+(W)$, writing $c$ locally for
the cofactor. Take the prime split in base $X$ at
$$
        P_*=.2-G+(.8G+.2533a)/2,\qquad P_*/a\le.32665 .
$$
On $p>X^{P_*}$ impose the common selections of Low
Words §2, with arbitrarily small $\delta$ relative to
$\eta,\zeta$, $\epsilon=\delta^3$ and $\gamma=\epsilon^4$.

For $c<X^{.203-G}$ use the giant estimate of Low Words §5
with $H_D$ in place of $H$, $N_D$ in place of $N$ and
Vaughan cutoff $U_0=\lfloor X^{.203}/g\rfloor$.
The valuation loss test on
$l H_D(Cc-\varphi(gc))+b'c$ works unchanged by the
simple mark and $\nu(H_D)\le3$, using $O(N_D/c)$
rows per cofactor. We have
$T_c=N_D/c\gg X^{.595+G}$, $Y_c=X/(gc)\gg X^{.797}$,
$T_c/U_0\gg X^{.392+2G}$. In the bilinear argument
$T_i\gg X^{.0017}$ and $T_1T_2\gg X^{.394+2G}$.
These preserve the required margins since $j/m<.33$.
No smoothness of $H_D$ is needed here.

For $c\ge X^{.203-G}$ use the descent of Low Words §4
on this progression. Suppose the magnitude after normalization
by $N_D$ is $X^{-o(1)}$ along some sequence. At the chosen
dyads $p\asymp P_1$, $c\asymp A$, the initial bounds are
$$
        T=P_1\tau/H_D,\quad
         T/K\gg X^{.00015},\qquad A\tau/H_D\gg X^{.0017}
$$
by $.00165 a-\xi>.00016$. Allow any real row twist
as there. The scale $B$ of the descent has tolerance
$(KB/N_D)X^{o(1)}$. All removed primes are coprime to
$H_D$ since $W$ is a unit, and the center selection and
prime removals work unchanged with this stride.
Remove primes down to $B\le X^{.548a}$, then remove
the reserved simple prime $q$ of Low Words §2. If the
initial removals are needed $p\ll X^{.452a}$, permitting
removal of the smaller of two as there. The final
congruence is exact since $QX^{.548a}/N_D\ll X^{-.00045}$.
Thus we obtain a scale $U$ with $L_D=U\tau/H_D\gg X^{.001}$
and $U L_D X^{-o(1)}$ quotient pairs $n,n'\asymp U$ with
the surviving simple mark $q_0$ of Low Words §2, satisfying
$$
      n\equiv n'\pmod {H_D},\qquad|\ln(n/n')|\ll\tau,\qquad
      \frac{\varphi(gn)}{\varphi(g)}\equiv
        \frac{\varphi(gn')}{\varphi(g)}\pmod {2^{\lfloor\kappa m\rfloor}}
$$
with $\kappa=\min(\gamma^2/8,\zeta/10)$.

### Short dyadic conductors

Apply [Twisted Slots §5](paired-intact-twisted-slots.md#short-denominators)
to contradict this count. Split by dyad $q_0\asymp P_0$
and valuations as there, enlarging the positive count
to integer pairs with the same formal totient product.
The mean-square argument for the complementary sum there
is unchanged since $L_D/P_0$ exceeds a fixed power.
It remains to show a power saving in the normalized
integer mark sum at dyadic conductor $2^I$ with
$\kappa m/3\le I\le\kappa m$, since lower conductors
make up a power-small fraction. Write $q_0=1+2^{r_0}u$,
$u$ odd. The summand is
$$
           \chi(q_0)\psi(u)e(t\ln q_0),
     \qquad \chi\bmod H_D,\quad |t|\le1/\tau ,
$$
where $\psi$ has conductor $2^I$.

Use [Odd Numerators §12](paired-intact-odd-numerators.md#power-saving-in-every-ordinary-rank-case).
The dyadic part of $\chi$ has conductor at most eight.
Take $s=\lceil10/\gamma^2\rceil$ and $a_0=\lfloor I/(2s)\rfloor$.
Partition the odd part of $H_D$ into $s$ coprime factors
$d_i\le X^{.05\gamma^2}$ by greedy packing and padding by
ones, since $\log_X H_D<.146$ and all prime power factors
are subpower. Take differences with shifts
$$
     h_i=2^{a_0}d_i v_i,\quad
      d_i\le X^{.05\gamma^2},\qquad
      1\le v_i\le\lfloor X^{.1\gamma^2}\rfloor .
$$
Thus $h_i\le X^{.16\gamma^2}$ and the summation length
scale is $P_0/2^{r_0}\gg X^{\gamma^2-o(1)}$.
All periodic factors of $\chi$ drop by the successive
Cauchy steps there, including its dyadic part at the
first step. The real phase has variation
$O_s(X^{.061}X^{-.8s\gamma^2})=o(1)$ after differencing,
so partial summation still applies.
Outside tuples with $\sum_i\nu(v_i)>\kappa m/20$, a
power-small proportion by the same valuation count,
$$
       D'=I-sa_0-\sum_i\nu(v_i)-\nu(s!)
              \in[\kappa m/10,\gamma^2 m/4].
$$
The remaining $s$-fold difference of the character
$\psi(u)$ has period $2^{D'}$ and changes sign at
$2^{D'-1}$ by the multiplicative difference identity
in Odd Numerators §12. Hence each final interval costs
$O(2^{D'})$, saving a fixed power. The bounded number of
square roots leaves a power saving, yielding the required
mark estimate. This contradicts the lower count of quotient
pairs by Twisted Slots §5, now without any averaging in $D$,
and proves (2) on the large prime branches.

## 3. Smaller prime branches

Follow [Low Words §11](paired-intact-low-words.md#11-matching-the-quarter-extension-endpoint)
with $X_1=X^a$, $J'=(j/m-.8G)/a\le.25$. Use fixed cut
$J_c=.2515$ below the split of §2. Thus
$$
        \alpha=.4515+10\lambda,\qquad
        \beta=.5485-10\lambda,\qquad y=\beta-\alpha ,
$$
with $\lambda<10^{-12}$, excluding bands of radius
$10^5\lambda$ at $.097,1/7,P_*/a$ in base $X_1$.
Its partition works unchanged, since
$3(\alpha-y)/2<.532$, the six-prime interpolation
step is below $.13$ and the largest remaining prime
exponent $\rho$ in (11) there exceeds $.182$.

Use ordinary rank whenever both factors have exponent
above $.2+J'+.0015$. This includes all ordinary cases
with the fixed cut. Indeed
$HQ/\tau=X_1^{.2+J'+o(1)}$ and
$X_1^{.0015}/D\gg X^{.00003}$. Use Low Words §3 on the
progression with $H_D,N_D$ in place of $H,N$, taking
the separate tiny mark parameter $\epsilon$ sufficiently
small compared with this margin. For its collision
estimate use the proof of Odd Numerators §12, partitioning
the odd part of $H_D$ by the packing in §2 with $\epsilon$
in place of $\gamma$. The simple mark can be on either
factor. All losses from its removal and differencing
fit in the fixed margin. The resulting power saving
is relative to $N_D$.

### Other patterns

Here retain normalization by $N$ in the sum on a class.
Use (2) of Low Words with $H_D$, valid by the unit and
valuation assumptions. Cells on the lifted progression
refine the original cells, up to bounded multiplicity
in the log intervals. Thus before the rational twist,
the square is still bounded by (6) there with $H,N$
and the original collision counts. We show a saving
of $.003$ in exponent in base $X_1$, enough since
$.003a/2>\xi$. In place of Low Words (10), with
$z$ locally the exponent of the smaller factor,
$$
     .2-J'+(.2+J'-z)_+\le .4-z+.0015 .                         \tag{3}
$$

**Two and three primes.** For the two-prime case all
the margins in Low Words §9 exceed $.01$. For the last
one involving $J=j/m$, note that
$1-2(.32665)-o(1)\le z\le .2+J'+.0015$ gives $J'>.145$.

For three primes use (11)–(13) of Low Words.
Choose projected odd and dyadic modulus exponents
$(d,e)=(.005,0)$ if $G\le.08$ and $(0,.0025)$ otherwise,
as the original odd modulus has exponent at least
$.064$ in base $X$ in the former case.
Thus $t\le.2525+o(1)$ there. For $t<.02$ the principal
odd character saves $d+2e=.005$ in the normalized
collision estimate before the loss in (3). In the
nonprincipal case use $.025$ in place of $.022$
in the complete-period estimate. At higher conductors
$s>.006$ and $t/3-\pi_1<-.012$. With just one positive
part in the final comparison there,
$\pi_1+2\rho>.546$ exceeds $2t+2d$ by more than $.03$.
With both parts positive,
$$
    2t+\rho-2s\le
       \max(3(.2525)+.010-.182,\ .2525+.32665,\
                              7(.2525)/3+.005)+o(1)<.595 .
$$
This gives (12) there with $.005$ in place of $10\lambda$
on all bands, covering (3) and the desired saving.

**Four marks.** Use [Quarter Extension §§7–8](paired-intact-quarter-extension.md#7-contributions-to-the-collision-count)
with fixed cut $J_c$ and
$$
         s_i=.2531-.3+\pi_i/2+50\lambda>0 .
$$
Here both $A$ and $U/p_i$ have exponents at most
$.4515+20\lambda$. Thus the small-value estimate has
exponent at most
$2(.2515)-.6+\pi_i+50\lambda-2s_i\le-.0032$.
For the large-value bands aim at
$L\le(z-.4)/2-.0023$, sufficient by (3).
When at least five large primes remain, including the
$n\ge5$ pattern of Low Words §11, we have $\pi_1<.1129$
and $z>.4355$. Use $D_{\rm cos}=.015+2\sigma$ for
the coset exponent there. The smaller cut and smaller
threshold preserve its (14), and $L=.015$ suffices.

For exactly seven large primes in Quarter Extension
use $D_{\rm cos}=(.2515-\kappa\rho)_+$. Its threshold
estimates and (14) still hold using $.25315$ to bound
the cut in the upper bound on $\sigma_1$. When
$D_{\rm cos}>0$ the upper bound on $L+\Sigma/2$
at $\pi_1=1/7,\Sigma=4/7$ gains
$$
   (869/3430-.2515)+(38/11)(869/3430-.25315)>.00254
$$
from the coset cut and the threshold respectively,
before the $O(\lambda)$ error. Thus (16) there gives
the target. When $D_{\rm cos}=0$ use
$L=2\sigma_i-S\le\sigma_i$ and
$S\ge4\sigma_i-.1735(4\rho-\Sigma)$ by minimality.
Combining,
$$
     L\le .1735(4\rho-\Sigma)/3
       \le .1735(7z/3-1)/3+O(\lambda)<.0032
$$
by (16) there and $z\le .4515+20\lambda$.
This suffices since $z\ge3/7-6\lambda$.

Taking the common exponent $\sigma$ sufficiently small
pays for the rational twist by Low Words §3 and completes
(2). All selections above used the original rows.

## 4. Positive weights for the large prime reports

It remains to pass from (2) to (1). Discard the rows on
which $(W,D_1)>1$, of probability at most
$$
   \sum_{q\mid D_1}(1/q+1/N)
                \ll \frac{\ln X}{(m/\sqrt{\ln m})\ln m}=o(1)
$$
where $q$ runs over prime factors. Apply all preliminary
changes to bounded tests on the actual rows.

Normalize affine forms by dividing out common powers of
$q$, removing constant forms. Each further valuation level
is either impossible or prescribed by one class modulo that
power. There are $X^{o(1)}$ tests by the logarithmic budget.
At $q\le m/\sqrt{\ln m}$ give the row modulo the least
power of $q$ above $m^{10}$. Their combined log cost is
$o(m)$ by prime counting. Ignore deeper hits at negligible
cost, since in this range the number of tests is $O(m^2)$.

At the remaining primes $q>m/\sqrt{\ln m}$ level-two
hits cost $o(1)$, by summing $h_q/q^2$ and the rounding
errors. Indeed $\sum h_q\ln q/q\ll m$ and $q\ln q\gg
m\sqrt{\ln m}$. Merge identical first-level classes.
If there is a class with $W=0\bmod q$, put its indicator
into the sublinear record $\mathcal R_0$. This is one
test per prime and costs $O(\ln(2Y))=o(m)$ by Mertens.
When $q\mid H$ there is no such class. Thus the remaining
classes all preserve the unit condition at every hit.

This leaves the short record $\mathcal R_0$ including
all small prime classes, and the remaining reports
$\mathcal R_1$. Leave the row modulo $D_0D_1$ as a separate
argument.

Write $I_q$ for the hit indicator
and $a_q$ for its density in the independent uniform model.
Thus $a_q\le h_q/q$ and $\sum_q a_q\ln q\le c_0\ln X$.
Fix $c_0<\delta<(\xi-c_1)/3$, writing $L=X^\delta$.
In the independent model $\sum_q I_q\ln q$ exceeds
$\ln L$ with probability $o(1)$ by Chebyshev, since its
variance is at most $c_0\ln X\ln Y=o((\ln X)^2)$.
The same holds for every subfamily, uniformly. It also
holds on actual rows by CRT on pairs, since the total
number of tests is $X^{o(1)}$.

List all patterns $P'$ specifying a set $H_{P'}$ of hit
primes with $\prod_{q\in H_{P'}}q\le L$ and one hit class
at each of them. Require every prime with $a_q=1$
in $H_{P'}$. Let $I(P')$ test the specified classes
without the remaining misses. For $q\notin H_{P'}$ write
$$
         u_q=(a_q-I_q)/(1-a_q),\qquad v_q=a_q/(1-a_q).
$$
Put
$$
  T_{P'}=\sum_D\prod_{q\mid D}u_q,\qquad
  M_{P'}=\sum_D\prod_{q\mid D}v_q,\qquad
  \mathcal W_{P'}=I(P')(T_{P'}/M_{P'})^2,\qquad \mathcal W=\sum_{P'} \mathcal W_{P'}
$$
where both sums use all squarefree $D\le L$ supported
on these remaining primes. At the exact pattern $P'$,
$\mathcal W_{P'}=1$. Under independent uniform coordinates
$$
    M_{P'}=(1+o(1))\prod_{q\notin H_{P'}}(1-a_q)^{-1},\qquad
    \mathbb E T_{P'}^2=M_{P'} .
$$
The first identity uses the tail bound on the remaining
primes. The second follows by orthogonality since
$\mathbb E u_q=0$, $\mathbb E u_q^2=v_q$.
Consequently $\mathbb E \mathcal W=1+o(1)$, by summing over
patterns of total independent probability $1-o(1)$.

For each pattern the coefficients of $T_{P'}/M_{P'}$ upon
expanding into products of $I_q$ have modulus at most
one. Indeed fixing the active set $A$, sum absolute
values over possible extra constants.
For each set $B$ of those extra constants we have
$\prod_{q\in A\cup B}q\le L$ and numerator contribution
$\prod_{q\in A}(1+v_q)\prod_{q\in B}v_q$.
All terms here occur in $M_{P'}$ by deleting subsets of $A$.

Thus the expansion of $\mathcal W$ uses squarefree moduli
$D_*\le L^3$ testing one hit class at each prime of $D_*$.
At fixed modulus the allocation to $H_{P'}$ or either or
both of the two active sets costs at most $4^{\omega(D_*)}$.
Specifying the hit classes then costs at most
$\prod_{q\mid D_*}h_q$. In particular the modulus
contains all designated hits of its pattern. Keeping the
pattern labels, the absolute coefficients satisfy
$$
       \sum_\nu |c_\nu|/D_\nu
             \le\prod_{q>m/\sqrt{\ln m}}(1+4h_q/q)=X^{o(1)},      \tag{4}
$$
where $D_\nu$ is the modulus of a term. This follows
from the logarithmic budget.
The overall CRT rounding is $O(X^{3\delta+o(1)}/N)=o(1)$.
Hence $\mathbb E_r \mathcal W=1+o(1)$ on actual rows too.
For every $|f|\le1$, in mean absolute value,
$$
   f(\mathcal R_0,\mathcal R_1,\ldots)=
          \sum_{P'} \mathcal W_{P'} f(\mathcal R_0,P',\ldots)+o(1) .
$$
Indeed the pointwise error is at most $1+\mathcal W$ less twice
the indicator that the true pattern is listed.
All further arguments may vary arbitrarily with the row.

## 5. Overlap with the short record

In the independent model, after fixing arbitrary residues
at any set $A$ of primes to any positive depths, we have
$$
                  \mathbb E(\mathcal W\mid A)\le(1+o(1))5^{|A|}.      \tag{5}
$$
Ignore conditioned primes not involved in $\mathcal R_1$.
By orthogonality in all remaining primes,
$$
  \mathbb E(T_{P'}^2\mid A)\le
       \prod_{q\in A\setminus H_{P'}}(1+|u_q|)^2
                     \prod_{q\notin A\cup H_{P'}}(1-a_q)^{-1}.
$$
Indeed at each monomial in the remaining primes bound
its coefficient by summing absolutely over all subsets
of $A\setminus H_{P'}$. Divide by $M_{P'}^2$ and restore the
specified hit classes. Outside $A$ the resulting bound
uses the exact independent probabilities of all hits and
misses, up to a single factor $1+o(1)$.
At each prime in $A$ at most one specified hit is
consistent, with cost one. A prescribed miss costs at most
$(1-a_q)^2(1+|u_q|)^2\le4$. Summing proves (5).

Use [Interior Pair §9](paired-intact-interior-pair.md#9-the-record-expansion)
on $\mathcal R_0$, applying the small-prime caps before
the pattern approximation on bounded tests. Its remaining
error polynomial $E=\prod_i(1+E_i)-1$ is a nonnegative
sum of products of local hit indicators, independent
of all free arguments. For each such product (5) bounds
its integral against $\mathcal W$ by its independent probability,
multiplied by $1+o(1)$ and a factor five per active prime.
Thus in the group estimates there insert five at each
positive order. The bound
$$
            2(3/10)^{R_i} \exp(60\mu_i)\ll e^{-R-i}
$$
still holds with the same $R_i$. Hence $\mathbb E(\mathcal W E)=o(1)$.
CRT rounding to actual rows works also for $\mathcal W E$ since
the absolute coefficient cost for $E$ is $X^{o(1)}$.
This pays for expanding the first record on all candidate
patterns before expanding the weights $\mathcal W_{P'}$ themselves.

In each retained term split into residues modulo $D_1$
compatible with the class modulo $D_\nu$, keeping only
classes where $W$ is a unit at all primes of $D_1$.
The resulting modulus $D=[D_\nu,D_1]\le X^\xi$ meets
(2), including its prime power and unit conditions.
There are at most $D/D_\nu$ such classes. On each, give
$r'\bmod D_0$ to determine $r\bmod D_0D_1$, even when
the factors overlap. These classes and the short-record
classes in $r'$ can all be imposed by additive characters
of subpower denominator at subpower total cost.
Incompatible table entries may be assigned zero.

On the selected rows (2) now bounds the test of (1)
against any bounded function of $\mathcal R,R_k$.
Indeed, after choosing a candidate record, take $b'=Db$
in (2), using $\nu(lDCH+Db)=\nu(lCH+b)$. The total cost
per term after summing the lifted classes is at most
$X^{-\sigma+o(1)}/D_\nu$, paid by (4). The approximation
errors and omitted rows were charged on bounded original
tests. Taking compensating phases and letting $\eta$
decrease to zero proves (1).

For adaptive observations of Low Words §10, expand the
records on the bounded centered test before splitting
the paths. At each candidate record use the Fourier
envelopes there, with cost $X^{o(1)}$ and all normalized
coefficients bounded functions of $R_k$. The constant
term cancels. Each nonconstant term has odd numerator
and the required valuation bound by the distinct positions
and distinct adjusted positions there. Applying (2) at
its largest reduced position and summing by (4) proves
the same total variation conclusions.

## 6. Exact masks at earlier addresses

Here is a consequence for the original divisor lists.
Use prescribed translates $y_i=z+s_i$ in $[X,5X]$ at
positions $1\le j_i<j-\nu(CH)$ in any physical columns.
For each give a set $\mathcal P_i$ of primes $P<q\le Y$,
testing the divisibility $q\mid y_i$ within the affine
record. First-level tests already determined by $D_1$
are free. Count all other prescribed tests in the budget
of §1. There is no requirement that a tested prime avoid
differences of addresses.

In $V(y_i)$ retain any terms $\varphi(u)$ determined
by which primes of $\mathcal P_i$ divide the complementary
divisor $y_i/u$, requiring at least one such prime.
Write $M_i$ for their sum with original multiplicities.
For any signs $\varepsilon_i$ and odd $l$ we have
$$
   \boxed{\displaystyle
      \sup_{|B|\le1}\left|
          \mathbb E_r B(\mathcal R,R_k)
             e\left(\frac{lV(z)}{2^j}
                +\sum_i\varepsilon_i\frac{M_i}{2^{j_i}}\right)
                              \right|=o(1).}                     \tag{6}
$$
The rules for retaining terms, signs and $l$ may depend
on the record $\mathcal R$. The choice $l=1$ with the
original signs is allowed. We use the original row law.

To see this, let $g_i=(z_*+s_i,d_0)$. For squarefree
$d>1$ supported on the hit primes at $y_i$ we have
$$
   \sum_{\substack{1<u<y_i,\ u\mid y_i\\
                  (y_i/u,\Pi)=1,\ d\mid y_i/u}}\varphi(u)
       =\frac{y_i}{d} F_P(g_i)-\chi_P(g_i).                      \tag{7}
$$
Indeed the sum on $y_i/d$ includes its upper endpoint
and excludes $u=1$. By Boolean inclusion and exclusion
each $M_i$ is an integer linear combination of (7)
once the candidate record is fixed. Extend this affine
formula to all rows at the candidate, still a bounded
exponential test even on incompatible rows.

Apply the expansions of §§4–5. Every prime hit in
the candidate divides $D=[D_\nu,D_1]$ except possibly
hits assigned to the short record, including forced hits
at $p_*$. Their product of distinct primes $B_*$ can be
capped at $X^{o(1)}$ with suitably slow rate. Indeed all
such primes above $P$ other than $p_*$ divide $W$, and
the expected log of their product on true rows is
$O(\ln(2Y))+o(1)$ by Mertens. Include $p_*$ once for
free. Charge this cap on the bounded test before expansion.

On $r=c+Dr'$ the additional turns thus have the form
$\mathrm{constant}+A r'/(B_* Q)$ with $A$ integral
and $\nu(A)>\nu(CH)$ by (7) and the positions, since
$d_0 F_P(g_i)$ is integral. Choose $b'$ with
$b'B_*\equiv A\bmod Q$. The remaining twist in $r'$ has
denominator dividing $B_*$, and $\nu(lDCH+b')=\nu(CH)$.
Now (2) and (4) prove (6) as in §5.

For example, take $D_1$ to be the product of all primes
in $(P,P+\varepsilon m]$ for any fixed
$0<\varepsilon<(\ln2)/800$, reserving some slack for
other reports. This covers the union of all actual
complements meeting this interval at **every** earlier
address simultaneously, since these primes are coprime
to $d_0$. For an earlier stretch longer than $P+\varepsilon m$
in one column every such prime certainly hits a slot.
Consequently at least $\gg_\varepsilon m/\ln m$ distinct
actual terms are included per row, counting only the
individual complements equal to these primes.

### Terminal slots and omissions

One can simultaneously append complete terminal inputs
in the four columns of the original pairing. For instance
take slots $j'\ge m-c\sqrt m$ through $L$, with
$L=\lfloor\log_2(X/(m\exp(\sqrt{\ln m}/4)))\rfloor$
and fixed $c>0$ sufficiently small for the remaining
budget. Include also both complete reference lists as
constant rotations, and the true omissions if desired.
Here use signs with bounded coefficients. Test each
terminal input, including the next $\lceil10\ln m\rceil$
slots past $L$, through primes in $(P,2^{4c\sqrt m}]$.
This costs at most $(16c^2+o(1))\ln X$ in §1 by Mertens.

Indeed replace $V(y)$ there by
$y(F_P(y)-F_{2^{4c\sqrt m}}(y))-\chi_P(y)$, and freeze
the prefactor $y$ at the first row. The total error
in the turns is
$$
 O_c\left(\sqrt m\,2^{-m+c\sqrt m}
             (Xm2^{-4c\sqrt m}+d_0N)\right)=o(1)
$$
by the prime factor count. The remaining remote tail
past these slots is $O(X2^{-L-10\ln m})=o(1)$.
All resulting phases are record measurable. Thus (6)
still holds with these additions. The earlier terms
whose complements miss the tested primes, and the
intermediate slots, are uncontrolled here.

## 7. Depth and record size

All conclusions of §§1–6
including power bound (2), masks (6), and terminal slots
hold for fixed $\xi>0,\ J_0\ge\zeta$ satisfying
$$
      j/m\le J_0+.6G,\qquad J_0+\xi<.2,\qquad
                                     J_0+2\xi<4/15 .
$$
For example take $(J_0,\xi)=(.15,.049),(.095,.085),(.045,.11)$.
The main change is to group a factor from Vaughan's identity
with the cofactor $c$. After Cauchy in the other factor,
a positive count permits erasing all coefficient restrictions
on the grouped factor.

### Changes to the partition

Take $\epsilon_0>0$ so small that both strict inequalities
remain true with $10\epsilon_0$ added to their left sides.
Write
$$
 \begin{gathered}
    d=\log_XD,\quad J=j/m,\quad R=.2+d-G,\quad
    R_0=.2+\xi+\epsilon_0-G,\quad
    P_*=R_0+(J_0+.6G)/2,\\
    H_D/\tau=X^{R+o(1)},\qquad
    H_D Q/\tau\le X_1^{.2+\xi+J_0+o(1)},\qquad
    P_*/a<1/3 .
 \end{gathered}
$$
All changes in §§2–3 are detailed below.
All tiny parameters in the selections and in the short
conductor argument may be sufficiently small compared with
$\epsilon_0,\eta,\zeta$. Its greedy packing and that in
the ordinary rank bound still work since $\log_XH_D<.28$
and the prime power factors are subpower.

For $p>X^{P_*}$ and $c\ge X^{R_0}$, both $T/K$ and
$A\tau/H_D$ there exceed $X^{\epsilon_0/2}$. Stop
at $X_1^s$ with $s=\max(.6,.4+2\xi)+\epsilon_0$.
The descent always permits removing the smaller of two
and $L_D$ still exceeds $X^{\epsilon_0/4}$ because
$s/2>.2+\xi$ with slack $\epsilon_0/2$,
$H_D/\tau\ll X_1^{.2+\xi}$ and $R_0-R\ge\epsilon_0$.
The last congruence is exact since
$Q X_1^s D/N\ll X^{-\epsilon_0}$ by both inequalities
and $s\ge.6$.

For $p\le X^{P_*}$ use the ordinary selections of Low
Words §6 with total lower-endpoint error below
$\epsilon_0/10$ in base $X_1$. Append all primes above
the small part in decreasing bin order to the first
crossing of $\lambda_0=.2+\xi+J_0+2\epsilon_0$.
One prime does not suffice. On three or more the last
step is at most $\lambda_0/2$, giving sum below
$1-\lambda_0$. For any crossing at most $1-\lambda_0$,
both factor exponents exceed $.2+\xi+J_0+\epsilon_0$.
Apply ordinary rank as in §3 on the progression.

The remaining case uses two primes of sum above
$1-\lambda_0$. Apply Low Words §9 in base $X$
with $H_D,N_D$. Write $b=\pi_1+\pi_2$ in decreasing
dyad order. Then $b\ge (1-\lambda_0)a-o(1)$
and $\pi_1\le P_*+o(1)$. Every partner prime is a
unit modulo $H_D$. The pair count there gives a saving
provided
$$
    (\pi_2-J)_++(\pi_1-J-R)_+
          <\min(b-R-J,\ .6+G-2d-2J)
$$
with fixed slack, by replacing exponent $.2-G$ in (9)
there and in its odd-class count by $R$. Both targets
exceed $.16$. For the first positive part alone the
margins are $\pi_1-R$ and $.6+G-2d-J-\pi_2$, positive
with fixed slack since
$$
 \begin{aligned}
  \pi_1-R &\ge (.4-3\xi-J_0-2\epsilon_0)/2-o(1),\\
  .6+G-2d-J-\pi_2&\ge .4-3\xi-1.5J_0-\epsilon_0-o(1).
 \end{aligned}
$$
For the second positive part alone they are $\pi_2$
and $.8-d-J-\pi_1$, both above $.15$.
For the sum they are $J\ge\zeta$ and
$.8-d-b\ge.4-3\xi-J_0-2\epsilon_0-o(1)$.

### The giant prime branch

For $c<X^{R_0}$ take dyads $c\asymp A=X^\alpha$.
Apply the Vaughan decomposition of Low Words §5 with
$$
      Y=X/(gA),\quad y_*=\log_X Y=1-G-\alpha,\qquad
                       U_0=\lfloor Y^{1/3}\rfloor .
$$
We use the same cutoff for every cofactor on this dyad.
The margins are
$$
     y_*>2R+J+8\epsilon_0,\qquad
     T_c=N_D/c\asymp Y X^{-R}\gg Q X^{R+8\epsilon_0}.
$$
Indeed $y_*\ge .8-\xi-\epsilon_0$ and the excess
is at least $.4-3\xi-J_0-\epsilon_0$.
Thus prime powers cost a power saving.
In small Type I the free length satisfies
$T_c/U_0\gg Q X^{\epsilon_0}$ by
$$
  2y_*/3-R-J\ge 1/3-(5/3)\xi-J_0-2\epsilon_0/3+.4G .
$$

In larger Type I and Type II both factors have size
$\gg Y^{1/3}$, since the initial Type I product is at
most $U_0^2$. When both exceed $X^{R+\epsilon_0}$
use the bilinear bound of Low Words §5, valid by
$T_i\gg X^{\epsilon_0}$ and
$T_1T_2\gg X^{y_*-2R}$. In the remaining terms let
$y$ be the smaller factor and $w$ the larger, splitting
by their dyadic sizes. Thus $p=wy$ in the convolution,
$Y^{1/3}\ll y\ll X^{R+\epsilon_0}$ and
$w\gg X^{y_*-R-\epsilon_0}$. We group $y$ with $c$.

### Large contribution gives collisions

Keep the selection and the excision of
$\nu(L_c)\ge\delta m/100$ in Low Words §5 with
$L_c=l H_D(Cc-\varphi(gc))+b'c$. We may take
$\delta<\zeta/100$ arbitrarily small. Also remove
$y$ with $\nu(y)>\delta m$ at power cost. Indeed for
each $c$ it forces $wy$ divisible by $2^{\lfloor\delta m\rfloor}$,
which is either impossible by the unit restriction
or occurs in $O(1+X^{-\delta}T_c)$ terms before
divisor multiplicities.

Use dyads $y\asymp B=X^\beta$, $w\asymp E$.
We have
$$
 \begin{gathered}
    \beta\ge y_*/3-o(1),\qquad
    E\tau/H_D\gg X^{J+7\epsilon_0},\qquad
    AB\tau/H_D\gg X^{2\epsilon_0},\\
         2\beta+\min(\alpha,R)-2R>4\epsilon_0 .
 \end{gathered}                                                 \tag{8}
$$
Indeed $y_*>2R+J+8\epsilon_0$ for the second
inequality and $\alpha+\beta-R\ge(1-G)/3-R-o(1)$
for the third. For the last inequality minimize
$2(1-G-\alpha)/3+\min(\alpha,R)-2R$ over $[0,R_0]$.
The endpoint values are at least
$4/15-2\xi$ and $2(.8-\xi-\epsilon_0)/3-.2-\xi$
respectively.

Separate the reciprocal logarithm in Vaughan as in
Twisted Slots §6 at polynomial cost. The weights on
$w$ thus depend only on $w$ and those on $y$ only on
$y$, each subpower. The product interval in $w$ at
each $(c,y)$ is an interval or bounded union of intervals,
allowing the finitely many prime bands on $p$.
Split the rational twist into classes of $w$ and $cy$
modulo $H_D\operatorname{den}(\theta)$ within their
existing compatible classes modulo $H_D$. This costs
at most $\operatorname{den}(\theta)^2$, so we may omit
it while proving a fixed power saving.

Assume normalized size $X^{-o(1)}$. Use cells of unit
class modulo $H_D$ and log width $\tau$ in $w$ and
$cy$. There are $O(H_D/\tau)$ compatible pairs, each
of lengths $\ll T_w=E\tau/H_D$ and $\ll AB\tau/H_D$
respectively, apart from divisor multiplicities.
Cauchy in $w$ strips its weight,
including the refinement indicator, restoring the
original $w$ cell for the geometric sum. For fixed $c,y$
and $w=w_0+H_D v$, the phase is up to rotations
$$
                    e(y L_c v/Q)
$$
times a bounded function of $v\bmod K$ because the
formal totient is $\varphi(gc)(wy-1)$.
Thus in the expanded square on each cell, a pair
$(c,y),(c',y')$ costs $O(Q)$ instead of $O(T_w)$
unless
$$
                    y L_c\equiv y'L_{c'}\bmod Q/K ,
$$
by geometric summation separately in each class
modulo $K$. As $T_w/Q$ exceeds a power by (8),
there must be at least
$$
                   (AB)^2(\tau/H_D)X^{-o(1)}                    \tag{9}
$$
pairs satisfying this congruence,
$cy\equiv c'y'\bmod H_D$, $|\ln(cy/(c'y'))|\ll\tau$.
Indeed a single Cauchy across the union of $w$ cells
costs $\ll E X^{o(1)}$ in the square, and
$N_D\asymp AB T_w$. We may require equal values of
both $\nu(y)$ and $\nu(L_c)$ across pairs by splitting
the original sum first at polynomial cost.

### A short extra conductor

Take $0<\kappa<\min(\zeta/10,\epsilon_0)$ fixed. Dividing
out the fixed powers of two, the congruence above
implies equality of the odd parts of $yL_c,y'L_{c'}$
modulo $q=2^{\lfloor\kappa m\rfloor}$.
Enlarge the positive count to independent supports
for $c,y$ keeping only the indicated valuations,
the unit conditions modulo $H_D$, and the dyadic
ranges. Write $n_o=n/2^{\nu(n)}$.
For uniform characters $\chi\bmod H_D$, $\psi\bmod q$
set
$$
  Z_c=A^{-1}\sum_c\chi(c)\psi((L_c)_o)e(t\ln c),
       \qquad Z_y=B^{-1}\sum_y\chi(y)\psi(y_o)e(t\ln y).
$$
A squared sinc majorant of the log interval and
orthogonality as in Twisted Slots §5 bound the count
divided by $(AB)^2$ by
$$
             O\left(\tau\,\mathbb E_{\chi,\psi}
                 \int_{|t|\le 1/\tau}|Z_c Z_y|^2dt\right).
$$
For any fixed $\psi$, averaging the square over
$\chi,t$ gives $\ll X^{-R+o(1)}$ by expanding
with a squared sinc majorant in $\tau t$, since
each $cy$ has subpower multiplicity and each partner
is in an interval of length $O(\tau AB)$ in one
class modulo $H_D$. Thus $\psi$ of conductor below
$\sqrt q$ contribute negligibly to (9). The identical
argument for $Z_c$ alone gives
$$
         \tau\mathbb E_\chi\int_{|t|\le1/\tau}|Z_c|^2dt
                             \ll X^{-\min(\alpha,R)+o(1)} .
$$

On the remaining conductors we have
$$
     |Z_y|\ll B^{-1}X^{o(1)}\sqrt{H_D q/\tau}
                                  \le X^{(R+\kappa)/2-\beta+o(1)}.
$$
Indeed in the odd variable $n=y_o$, the combined
character has conductor $M\le H_Dq$ with dyadic part
at least $\sqrt q$ because $\nu(H_D)\le3$. Removing
the remaining unit conditions by inclusion and exclusion
costs $X^{o(1)}$ and leaves a primitive character modulo
$M$ times $e(t\ln n)$ on dyadic intervals.

For completeness, the sum on an interval inside $[Y,2Y]$
of such a primitive nonprincipal character times
$e(t\ln n)$ costs $\ll X^{o(1)}\sqrt{M(1+|t|)}$.
Expand the character additively by Gauss sums of normalized
size $M^{-1/2}$ at unit frequencies $u/M$.
For $\|u/M\|>2|t|/Y$ the first derivative estimate gives
$O(1/\|u/M\|)$, by monotonicity of $t/n+u/M$.
For the other $O(M|t|/Y)$ frequencies the second
derivative estimate gives $O(\sqrt{|t|}+Y/\sqrt{|t|})$
per frequency, which suffices if $|t|\le Y$.
If $|t|>Y$, use the same estimate over at most $M$
frequencies. At $t=0$ only the first case occurs.
This proves the displayed bound.

Combining both estimates and (8) shows that the high
conductors contribute at most $X^{-R-2\epsilon_0+o(1)}$,
contradicting (9). This proves a power saving for the
remaining convolution cases and completes the extension.
