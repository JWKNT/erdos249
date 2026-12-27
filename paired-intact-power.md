# A power lower bound on the number of simultaneous comparisons

Use the [original odd pairing](paired-disjoint.md) with all
$N$ rows and the original lengths $L,m$. Put
$$
 M=m^3,\quad h_0=2\Pi,\quad h=ph_0,\quad T=NMh_0,
 \quad B=\ln m,\quad P=m/10.
$$
Take any prescribed legal strict gap $G$ and any interval $I$
of $m^4 T$ consecutive starts inside the scan.

**Theorem.** For a proportion $1-o(1)$ of the individual
legal primes $p$, at least $X^{.0278}$ distinct starts in
$I$ satisfy
$$
            C_i^p(t)\le C_i^{o,p}(t)\qquad(i=0,1)
$$
simultaneously. Both comparisons can be taken strict if $S$
is irrational. On the full scan this gives $\gg X^{.0835}$
distinct starts for each of a proportion $1-o(1)$ of primes.

Here is a version including the sizes of the gains.
Use $J$ equal to the middle half of $I$ and write
$$
 \Delta_i=\max_{t\in J,\,q\ {\rm legal},\,N\le r<2N}
                    \|A_{r,i}^q(t)-U_{r,i}^q(t)\|,
 \qquad D_0=\lfloor X^{.14}\rfloor.
$$
At the counted starts in $I$ one can require simultaneously
$$
 C_i^{o,p}(t)-C_i^p(t)\ge
       \min\big(2^{-2D_0},\,2^{|I|/8}\Delta_i\big)
                    \qquad(i=0,1).                            \tag{A}
$$
Here $A,U$ are the actual and omitted angles in turns, and
$g_p=\min_i(C_i^{o,p}-C_i^p)$ as in
[the simultaneous theorem](paired-intact-simultaneous.md). These discrepancies are nonzero
for irrational $S$ by the full phase formula. They vanish
eventually under rationality, which is still possible.

## 1. A short list of significant rows

Argue on a contrary sequence with a fixed positive fraction
of primes each having fewer than $X^{.0278}$ starts satisfying
(A). Call the starts satisfying (A) exceptional at that prime. The total
number of exceptional pairs in the family is at most
$2M X^{.0278}$. At every other pair $g_p(t)<2^{-2D_0}$.
Apply [the sparse estimate](paired-intact-sparse.md) using
the middle $19/20$ of $I$ in its conclusion. This gives the
periodic model and a subfamily still of positive relative
density. For every prime in this subfamily,
$$
 \#\{t\text{ in the middle }19/20: |1-x_p(t)|>.1\}
                                      \le X^{.02781}.          \tag{1}
$$
Here $x_p(t)=U(t+h)/U(t)$ in the notation of that estimate,
so $x_p(t+1)=x_p(t)^2$. For some fixed $c\in(0,.1)$ we have
$$
             |\Im W_p(t)|=o(m^{-1}e^{-c\sqrt B}),\quad
 W_p(t)=\mathbb E_{N\le r<2N} w_p(t+2rh),\quad
 w_p(t)=e(D_L^t(0)-D_\infty^t(0)).                            \tag{2}
$$

Fix a prime in this subfamily and write $x=x_p$. Suppose
first there is a time $y$ in the middle $9/10$ of $I$ with
$|1-x(y)|>.1$. Write $H=\lfloor X^{.11}\rfloor$. We can
choose $z\in[y-D_0,y]$ so that none of
$$
                z+ih-s,\qquad i\in\mathbb Z,\quad 0\le s\le3H
$$
is among the errors counted by (1). Indeed $D_0<h$ so each
of those errors excludes at most $3H+1$ choices for $z$ by
reduction modulo $h$, and $.02781+.11<.14$.

Write $z_i=z+2ih$ and use centered turns
$$
       x(z_i)=e(\alpha_i),\qquad x(z_i+h)=e(\alpha'_i)
                        \qquad(|i|\le4N).
$$
All these sites have the needed buffers since $T=o(|I|)$.
Throughout $0\le s\le3H$ the angles at $z_i-s$ and
$z_i+h-s$ are $2^{-s}\alpha_i,2^{-s}\alpha'_i$ exactly,
by doubling without wrap on the chosen intervals.
Since $y$ is at most $D_0$ steps after $z$, the doubling
map has Lipschitz constant at most $2^{D_0}$ between the
two times. Thus
$$
                        |\alpha_0|\gg 2^{-D_0}.                \tag{3}
$$
Call an index marked for a list when its angle has magnitude
at least $2^{-D_0}X^{-5}$. The total number of marks in the
two lists is $\le X^{.02782}$. Indeed after each such origin
within $D_0+10m$ steps a large error in (1) must occur, or
forward doubling without wrap would contradict the lower
bound. These intervals have bounded overlap.

For an integer $j\in[N,2N)$ use a source at $z_{-j}-s$.
Its remote indices are $i=r-j$, $N\le r<2N$, and include
zero. Choose a consecutive subinterval $\mathcal J$ of such $j$ of
length $\lfloor N X^{-.06}\rfloor$ such that

* neither of the two source angles at index $-j$ is marked,
* the marked remote indices form one fixed set $\mathcal D$.

Indeed each mark changes the membership at most twice
and forbids at most two individual choices. There is thus
a suitable interval of length $\gg N X^{-.02782}$ before
shortening. Put
$$
     a=\max_{i\in\mathcal D}|\alpha_i|,\qquad
     c_i=\alpha_i/a,\qquad
     F(s)=\sum_{i\in\mathcal D} c_i w_p(z_i-s).
$$
Then $a\gg 2^{-D_0}$, $\max|c_i|=1$ and
$|\mathcal D|\le X^{.02782}$.

## 2. Simultaneous reference choices force a one-sided imaginary part

Fix $j_0\in \mathcal J$, put $W(s)=W_p(z_{-j_0}-s)$ and take integer
$s\in[H,2H]$. We prove
$$
                       \Im(F(s)\overline{W(s)})\le X^{-.02784}.  \tag{4}
$$
For each $j\in \mathcal J$ write $t=z_{-j}-s$, $W_j=W_p(t)$.
By sliding $|W_j-W(s)|\le 2X^{-.06}$. Put
$\lambda=2\pi a2^{-s}/N$. Dividing the actual remote mean by
its model phase $F_p(t)$ gives
$$
 R_j=\mathbb E_r w_p(z_{r-j}-s)x(z_{r-j}-s)
                       =W_j+\mathrm i\lambda F(s)+O(\lambda X^{-3}).
$$
The unmarked indices outside $\mathcal D$ cost
$O(NX^{-5})$ after division by $\lambda$ using (3).
All quadratic terms are negligible since $s\ge H$.
At reference $i=0,1$ let $T_i(t)=D_\infty^t(i)-D_m^t(i)$
and $v_i=e(T_i(t))$. The unmarked source errors
$|1-x(t+ih)|$ are $O(\lambda X^{-3})$. With
$Z_i=\Xi(t)^i$ fixed as $j$ varies, the two true gains are
$$
 C_i^{o,p}(t)-C_i^p(t)
      =\Re\left(v_i W_j
        \left[1-\overline{Z_i}
            (1+\mathrm i\lambda F(s)/W_j)\right]\right)
                         +O(\lambda X^{-3}).                   \tag{5}
$$
The model phase cancels exactly at the remote rows.

If (4) fails, put $B_i=1-\overline{Z_i}
(1+\mathrm i\lambda F(s)/W(s))$. Then
$$
          \Re B_i\ge1-|1+\mathrm i\lambda F(s)/W(s)|
                            \gg \lambda X^{-.02784}
$$
by taking the squared modulus, since $W(s)=\rho+o(1)$ and
$\lambda |F|^2$ is negligible. In (5) use $B_i$ inside the
brackets, at cost $O(\lambda X^{-.06}|F|)=o(\lambda X^{-.02784})$.

For any prescribed pair of signs there are $\gg |\mathcal J|$ indices
$j\in \mathcal J$ with $T_0,T_1$ of those signs and both magnitudes
between $m^{-1}e^{-(3c/4)\sqrt B}$ and $m^{-3/4}$. Indeed
use all six labels of the two references at displacement
$m+k$, with translations of step $2h$. On each of the two
**outer** columns $0,2h$ require one hit of prescribed sign
at cost between $c/5$ and $2c/5$, and no other hits on any
column up to cost $c/2$, in the
[first-prime calculation](paired-intact-joint.md#3-coupling-the-last-row-and-reference-tails).
Here the cost of a prime $l>P$ at slot $k$ is
$(\ln(l/P)+(k-1)\ln2)/\sqrt B$. These prescriptions have a
fixed positive limiting probability by disjointness, CRT and
the independent Poisson limits, since $|\mathcal J|=X^{.74+o(1)}$.
The step prime is above the cost range, and its entire
contribution is $O(1/p)$. The separated costs and the usual
tail bound give the claimed signs and sizes. The common
middle column has no winning hit.

Use signs opposite to $\Im B_i$, with either sign at zero.
By (2), $\Im(v_i W_j)$ has the prescribed sign and
$\Re(v_i W_j)=\rho+o(1)$. Thus (5) is $\gg \lambda X^{-.02784}>2^{-2D_0}$
for both references on $\gg |\mathcal J|$ starts. This contradicts
the bound on the number of exceptional pairs and proves (4).

## 3. Independent residues with one large prime prescribed

For $i\in\mathcal D$ average
$$
                   w_p(z_i-s)\overline{W(s)}                  \tag{6}
$$
over $H\le s\le2H$ in any single prescribed residue class
modulo a prime $X^{.02783}\le q\le2X^{.02783}$. Open the
second factor as an average over $N\le r<2N$. We claim
that up to $O(X^{-.0557})$ we may freeze and truncate as
specified below and use **independent uniform residues of**
$(s,r)$ **at each prime**, keeping only the prescribed
constraint on $s\bmod q$.

Write $Y=X2^{-L}=m^{1+o(1)}$. The two lists in (6) have sites
$$
 z+2ih-s+uh+vG+L+j,\qquad
 z+2(r-j_0)h-s+uh+vG+L+j
$$
for $u,v\in\{0,1\}$ and $1\le j\le K_0$. All occur in the
range $\asymp X$. The indicator $\chi$ cancels before any
approximation, since $\Pi\mid h$. Freezing just the linear
factor in $V$ at $z+vG$ on side $v$ leaves the exact site indicators. For
$K_0=\lfloor .07m\rfloor$, prime cutoff $X^b$, $b=.06$, $q<X^b$,
and interval length $H+O(1)$, the initial error is
$$
    O\left(Y\left(2^{-K_0}+\frac{T+H+m}X+X^{-b}
                                      +\frac{Bq}{H}\right)\right).
                                                               \tag{7}
$$
For the last two terms, fix $r$ and average over $s$.
Every prime $\ell>X^b$ meets a site with probability
$1/\ell+O(q/H)$ even on the specified class. Then sum with
weight $1/\ell$ through $4X$. This estimate also covers
coincident sites without an independence assumption.

Keep
$$
       F_0=pq\prod_{\ell\le\sqrt m}\ell=qX^{o(1)}
$$
as a fixed modulus throughout. The expansion
at other primes is deterministic. Choose a fixed total order,
first the high primes $P<\ell\le X^b$, then the middle primes
$\sqrt m<\ell\le P$. At each step replace
the function by its value with the coordinate absent plus its
difference. Stop a branch at its first selected product
$D>X^d,\ d=.065$. Each final selected set corresponds to at most one
branch. All other already-processed coordinates are absent.

For an unstopped branch the function only uses the residues of
$(s,r)$ modulo $F_0 D$. When $s\bmod q$ is prescribed, the other
coordinates of $s$ are specified by one class modulo $F_0 D/q$
of a variable ranging over $H/q+O(1)$ consecutive integers.
The relative error in its probability is $O(F_0 D/H)$. For $r$
it is $O(F_0 D/N)$ and the variables are sampled independently.
Thus whenever $F_0 D<N$ the joint probability differs from the
product model by at most $O(F_0 D/H)$ times the model probability.
This is valid also for $F_0 D>H$, when it is only an upper
bound. There is no condition on individual sites or their
collisions in this count. For a stopped branch we can use the
same estimate on a positive majorant if the majorant only
depends on the selected and fixed coordinates.

Here is a verification that such majorants suffice. With $u,v$
selected high and middle primes and $k=u+v$, differentiate in
the selected coordinates by the following rule. At each site replace a selected factor
$1-I_{\ell,a}/\ell$ by $1-s_\ell I_{\ell,a}/\ell$, where
$I_{\ell,a}$ indicates divisibility at site $a$. A mixed
difference is the integral of the mixed derivative over the
unit cube. The underlying phase is a sum of terms
$c_a F_a(1-B_a)$ with $F_a,B_a$ the products for primes
through $P$ and above $P$ respectively, and
$\sum |c_a|\ll Y$. Differentiating the exponential gives a sum over
partitions of the selected coordinates, with one factor of
$2\pi\mathrm i$ and a derivative of the phase for each block.
This follows by induction on $k$. In a nonempty derivative block $J$, a specified site contributes
at most its absolute phase coefficient times
$\prod_{\ell\in J}I_{\ell,a}/\ell$, with an extra multiplier
$(u+2)/P$ for middle-only blocks. The last multiplier is valid
because selection of any middle coordinate implies that all
high coordinates were processed. At most $u$ high primes and
the two fixed primes $p,q$ remain in the high product. A branch
stopped in the high stage never needs this multiplier.

Use these bounds at all derivative blocks, bounding the undifferentiated
outer exponential in modulus by one. This gives the required
positive majorant with no dependence on unexpanded coordinates.
For each term in its model expectation, every selected prime
appears exactly once, hence costs another $1/\ell$ by the unit
coefficient of $s$ modulo $\ell$. This is true even for middle
primes dividing $h$ and for the second copy. The specified
$q$ is not a selected coordinate. The sum over sites of the
absolute coefficients is $O(Y)$. Enumerating partitions by
inserting high elements first and then middle ones gives the
following bound for the model mean of a branch majorant.
$$
 A_D=(C Y+k)^u\big(CY(u+2)/P+k\big)^v D^{-2}.                 \tag{8}
$$
Joining an old block costs at most $k$ choices. Creating a new
block costs its indicated weight. Because $D\le X^{d+b}$,
$k=O(m/\ln m)$ uniformly. Thus
$$
  \sum_D A_D D^{.9}
  \le\sum_{u,v\ge0}\frac{(m^{.9+o(1)})^u}{u!}
           \frac{\big((u+v+1)m^{-.05+o(1)}\big)^v}{v!}
  =X^{o(1)}.                                                 \tag{9}
$$
Here one uses $\sum_{n>y}n^{-1.1}\ll y^{-.1}$ twice and
$(u+v+1)^v/v!\le e^{u+v+1}$. This verifies summability
without an order-dependent implicit constant.

Since $F_0D\le X^{.15283+o(1)}<N$, the total error for
unstopped terms and the total absolute cost of stopped terms
in both averages are bounded together by
$$
 \ll \sum_{D>X^d} A_D +\frac{F_0}H\sum_D D A_D
 \ll X^{-.9d+o(1)}+\frac qH X^{.1(d+b)+o(1)}
     =X^{-.0585+o(1)}.
$$
This uses (9) and the upper bound for $D$ even in the
stopped terms. In (7) the largest cost is freezing, since
$T/X=X^{-.2+.1/\ln2+o(1)}$ and $.2-.1/\ln2>.0557$.
This proves the claimed uniform error.

## 4. Forcing the opposite sign by one divisibility condition

Pick $i_*\in\mathcal D$ with $|c_{i_*}|=1$. Choose one of
the sites $z_{i_*}-s+u_*h+L+1$, $u_*=0,1$, so that the
coefficient in the **first** exponential in (6), multiplied
by $c_{i_*}$, is positive. The two possible coefficients
have opposite signs. Use a prime $q$ in §3's range for
which this site differs modulo $q$ from all other retained
sites of the first exponentials for $i\in\mathcal D$.
These sites have distinct integer offsets by legality and
disjointness. Each of the $O(mX^{.02782})$ differences has
only $O(1)$ prime divisors in the indicated band since its
size is $O(X)$. The prime number theorem supplies a suitable
$q$. Prescribe
$$
                  s\equiv z_{i_*}+u_*h+L+1\pmod q .
$$

In the model of §3 the two copies have the very same records
at primes dividing $h$, including $p$. At the other primes
the starting residues in the two copies are independent
since the map $(s,r)\mapsto(-s,-s+2hr)$ is invertible.
At $q$ the first is prescribed and the second remains free.

In the model conditioned on the common small-prime and
step-prime records, let $\Lambda_0$ be the mean first-copy
exponential with $q$ removed and $\Lambda$ the same with
$q$ free. They are independent of $i$ because all the shifts
between first copies are multiples of $h$. The second copy
still has free law with conjugated exponential. Uniformly
$$
                |\Lambda-\Lambda_0|\ll Y/q^2,
                 \qquad |\Lambda_0|\gg1 .                     \tag{10}
$$
The difference follows by summing the hit probabilities
times phase changes. For the second estimate the elementary
four-label no-hit bound suffices. Hits with $P<l\le Y2^{-j}$
have total probability at most $1/(8\ln2)+o(1)$ by reciprocal
summation. On the complement the expected unsigned remainder
with these hits deleted is $O(B^{-1/2}+Y/p)=o(1)$ by the
reciprocal-square estimate. Hence the mean differs from one
by at most $1/(4\ln2)+o(1)<1$.

Under the prescription, at all $i\ne i_*$ the first mean is
$\Lambda_0$, so the total change from these terms costs
$O(X^{.02782}Y/q^2)$. For the chosen term there is just one
new hit. After multiplication by $c_{i_*}$ the change in the phase in turns is
$$
           \frac{(z/X)Y}{2q}\,F_* B_* ,
$$
where $F_*$ is the fixed product through $P$ at the chosen
site, $F_*\gg1/B$, and $B_*$ is the high product excluding
$q$. We have $\mathbb E|1-B_*|\ll 1/(P\ln P)+1/p=o(1)$.
Expanding the exponential to first order, the imaginary part
of $c_{i_*}$ times its new mean times $\bar\Lambda$ differs from
$c_{i_*}\Im(\Lambda_0\bar\Lambda)$ by
$$
       \frac{\pi(z/X)Y F_*}q
               (|\Lambda_0|^2+o(1)).
$$
Indeed replacing $B_*$ by one inside the linear term costs
$o(1)$ inside the parentheses, and the quadratic error is
$O((Y F_*/q)^2)$. Thus, averaging the common records and using
the uniform error in §3 for each term, the mean of
$\Im(F(s)\overline{W(s)})$ on the prescribed class is at least
$$
       c_1\frac Y{Bq} -
       O\big(X^{.02782}(Y/q^2+X^{-.0557})\big)
                    \gg \frac Y{Bq}> X^{-.02784}
$$
for some fixed $c_1>0$ and all sufficiently large scales.
Here both $\Im(\Lambda_0\bar\Lambda)$ and the other unperturbed
imaginary parts cost $O(Y/q^2)$ by (10). This contradicts (4).

## 5. The remaining case

It follows that every prime in the retained subfamily has
$|1-x_p(t)|\le .1$ throughout the middle $9/10$ of $I$.
By exact doubling the small centered arguments double without
wrap, hence are exponentially small in $|I|$ on any fixed
strict interior of that interval. As in
[the propagation argument](paired-intact-simultaneous.md#7-a-second-selection-and-propagation-to-every-prime),
Bézout using two retained primes gives the same exponential
estimate for $x_1$ on such interiors.

Apply [the relative comparison proof](paired-intact-relative.md)
starting with its $x_1$ estimate. Take $b_*=\max J$ and use
the later interval beginning at $b_*+\lceil .15|I|\rceil$
of length $\lfloor .01|I|\rfloor$. This and $J$ are inside
the region of exponential accuracy even after allowing $O(T)$
extra starts. In that proof's notation the scalar $y(t)$
satisfies $|y(t)|\ge 2^{.15|I|}|y(b_*)|$ on the later interval.
If it vanishes, $S$ is rational and (A) holds everywhere at
all large scales. Otherwise $\Delta_0\le2^{8T}|y(b_*)|$.
When $\Xi=1$ the same holds for $\Delta_1$. The last-row
sine estimate of §2 there gives both gains at least
$|y(t)|/(2N\sqrt m)$ on a positive proportion of starts in
the counted part of a $5Nh$ block, enough for (A) since
$T=o(|I|)$. For nontrivial $\Xi$, §3 there gives the same
reference-zero gain and reference-one gain above $1.25$
on $\gg N$ starts in one class modulo $2h$. Either way each
prime has more than $X^{.0278}$ exceptional starts. This
contradicts the choice of the family and proves the local claim.

Finally tile the full scan by disjoint intervals of length
$m^4T$ up to a last fragment. The number of full intervals is
$X^{.2-.1/\ln2+o(1)}$. By uniformity and averaging, a
proportion $1-o(1)$ of primes have the stated number of
comparisons on a proportion $1-o(1)$ of these intervals.
This gives the full-scan assertion since
$.2-.1/\ln2+.0278>.0835$.
