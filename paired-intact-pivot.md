# The genuine remainder after a short prefix

Fix any legal gap, step $h=2p_*\Pi$, row $N\le r<2N$ and
reference $i=0,1$ of [the odd pairing](paired-disjoint.md).
Measure angles in turns. Write
$$
 A_i(t)=D_L^t(2r)-D_m^t(i),\quad F_i(t)=D_\infty^t(2r)-D_\infty^t(i),
 \qquad U_i(t)=A_i(t)-F_i(t).
$$
Use $E$ for translation by one, $\Delta_a=E^a-1$ and
$$
 W_i=\Delta_G\Delta_h(E^{2rh}-E^{ih}),\qquad
 F_i(t)=\sum_{j\ge1}2^{-j}W_iV(t+j).
$$
Here $V$ is the original proper-divisor table. The Euler
product terms in it are affine on the progression, giving
$W_iV=-W_i\varphi$ slot by slot. The ten columns for the
two references together are distinct and separated by more
than $3m$, by the step condition and the lower bound on $G$.

For a prefix length $J$ and divisor cutoff $H$ set
$$
 Z_{i,H}(t)=\sum_{j>J}2^{-j}W_i V_{>H}(t+j)
    =\left(A_i(t)-\sum_{j=1}^J2^{-j}W_iV(t+j)\right)_{>H}
       -U_{i,>H}(t).                                           \tag{1}
$$
Subscripts restrict the proper divisor, with its exact weight
and cofactor test. In particular $H=1$ compares the **entire
actual list after the first $J$ slots** to the true omission.
It uses the original remote cutoff $L$, reference cutoff $m$
and frequency one.

## 1. Statements

Take $2\le J\le K=\lfloor m^{2/5}\rfloor$ and fix
$0<\eta<1$. In the angular bounds below use $H=1$, or, when
$J\ge(\ln m)^2$, **all** $1\le H\le2^{(1-\eta)J}$ simultaneously.
All counts refer to interior starts in the original scan.

**Escape.** For any prescribed doubling trajectory
$w(t+1)=2w(t)\bmod 1$ and either sign $\epsilon$, there are
$X^{1-o(1)}$ starts with
$$
 \|Z_{i,H}(t)-w(t)\|\ge 1/4-o(1),\qquad
       \epsilon Z_{i,H}(t)\asymp X2^{-J}/m .                    \tag{2}
$$
For any constant target one obtains $1/6-2^{-J}/3-o(1)$ in place of
$1/4-o(1)$. These statements concern one prescribed reference.
They need no assumption on $S$.

**Simultaneous prescription.** For either $\sigma=\pm1$,
any even $a\bmod 2^{K+J}$, and independently chosen signs
$\epsilon_i=\pm1$, there are $X^{1-o(1)}$ common starts with
$$
 \begin{aligned}
 \sum_{j=1}^J2^{J-j}W_iV(t+j)&\equiv \sigma_i a\pmod {2^J},\\
 Z_{i,1}(t)&\equiv 2^K F_i(t-K)-2^{-J}\sigma_i a\pmod {2^K},\\
 \epsilon_i Z_{i,H}(t)&\asymp X2^{-J}/m,
                 \qquad (\sigma_0,\sigma_1)=(1,\sigma).
 \end{aligned}                                                 \tag{3}
$$
The second congruence also holds for $Z_{i,H}$ with an
additive error $O(2^{-\eta J})$. For any **one** prescribed
$H\le2^J$ the error can instead be taken $O(H2^{-J})$.
The real sign and size hold simultaneously through $2^J$.

**Consequence for exact cancellation.** If both full
comparisons are integral from the beginning of the scan, replace
$2^KF_i(t-K)$ in (3) by zero. This applies under rationality at
every sufficiently large scale since
$$
 F_i(t)\equiv
 -2^{t+ih}(2^G-1)(2^h-1)(2^{(2r-i)h}-1)S\pmod1
$$
and the order of two modulo any fixed odd denominator eventually
divides $G$. Thus the remaining sums must approach **any**
targets $(w,\sigma w)$ modulo $2^K$ to within $O(H2^{-J})$
for a prescribed $H$, with either pair of signs. Take $a$ even
nearest to $-2^Jw$. For $H=1$ all integer targets of this form
are attained exactly modulo $2^K$.

Unconditionally, if the stated approximation with sufficiently
large implied constant fails to have this multiplicity, one of
the two references satisfies
$$
         \sum_{t\ \mathrm{in\ the\ interior}}\|F_i(t)\|
                            \ge X^{1-o(1)} .                    \tag{4}
$$
Indeed if both errors at $t-K$ are at most $2^{-K-J}$,
the approximation follows. Otherwise charge that threshold at
a positive fraction of the witnesses for a failed prescription.
The interior can exclude a tenth of the scan at each end.
By [the excess theorem](paired-intact-excess.md), (4) forces
$X^{1-o(1)}$ positive reference-one gains outside any fixed
exceptional proportion of primes. If (4) holds for reference
zero it forces that many simultaneous gains above $1/N$.

## 2. Prime count and exclusion of a possible exceptional conductor

We use the following uniform form of the prime count. For a fixed
bounded interval $I$ of positive length compactly inside $(0,\infty)$, there is a
sufficiently small absolute exponent $\delta>0$ depending on $I$
such that for every $R\le X^\delta$ and every reduced class $b$,
$$
       \#\{x\in XI:\ x\text{ prime},\ x\equiv b\bmod R\}
                           \asymp_I X/(\varphi(R)\ln X),       \tag{5}
$$
where in the lower bound we omit multiples of at most one
exceptional conductor. This conductor, if present, has an odd
prime factor for large $X$. The upper bound holds with no
exception for $R\le X^{1/100}$.

Here are details. Use fixed smooth majorants and minorants as in
[the proof of the primitive twist estimate](prime-transfer.md)
§1, with the minorant nonnegative and of positive integral.
Take $Q_0=X^\delta$ with $\delta\le 1/100$ and use the
[Landau–Page theorem, Corollary 10](https://personal.science.psu.edu/rcv4/568s20/568chapter11.pdf#page=18)
for primitive characters of conductors and heights through $Q_0$.
After omitting the possible exceptional primitive real character,
every nontrivial zero in this range satisfies
$(1-\Re\rho)\ln X\ge c/\delta$ for an absolute $c>0$.
Primitive real characters supported on powers of two have
conductor dividing eight, so none can be exceptional eventually.

For $j\le (1-\Re\rho)\ln X<j+1$, $\Re\rho\ge1/2$,
the [log-free density estimate, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17)
bounds the number by $O(\exp(7.5\delta(j+1)))$, summing
over the full primitive family. Each zero costs $O_I(e^{-j})$
in the normalized smoothed explicit formula. The remaining
zero ranges and the prime powers cost $o(1)$ in total exactly
as in the primitive twist estimate. Thus after removal of the
possible exceptional character the sum of absolute errors
from the principal main terms is $O_I(e^{-c'/\delta})+o(1)$.
Choose $\delta$ sufficiently small, so this is less than half
the minorant integral. Character orthogonality now gives the
lower bound of (5), since for each primitive conductor dividing
$R$ there is just one induced character per primitive character
and the sampled primes exceed $R$. For the upper bound keep
every character and sum the geometric series from $j=0$,
using $Q_0=X^{1/100}$ for that upper bound.

## 3. Simultaneous residues

Put $B=K+J$. For equal residues take $d_0=(2r+1)h$,
where the coefficients in $(W_0,W_1)$ are $(-1,-1)$.
For opposite residues take $d_0=h$, where they are $(1,-1)$.
Write $x=t+J+d_0$ and translate the ten offsets by $-d_0$,
giving a set $\mathcal D$ containing zero. Put
$c_{i,d}=[E^{d+d_0}]W_i$. With $\alpha=-c_{0,0}a$, require
$x\equiv1+\alpha\bmod 2^B$ and $x$ prime.

First reserve a marker prime $p\asymp m$, distinct from $p_*$.
Take $d_*$ with $c_{i,d_*}=\epsilon_i$ for both references
(the remote columns supply either equal pair, and $h,h+G$ either
opposite pair before translation) and require
$$
                       x\equiv -1-d_*\pmod p .
$$
Choose $p\in[Dm,2Dm]$ avoiding all prime factors of $1+d_*$
and of the nonzero differences
$$
        1+d_*-j-d,\qquad 0\le j\le A,\quad d\in\mathcal D,
                  \quad(j,d)\ne(1,d_*).
$$
Here $A$ is a sufficiently large fixed integer and then $D$ a
sufficiently large fixed constant. These differences are nonzero
by disjointness. The logarithm of their product in absolute
value is $O(Am)$, and the prime interval has logarithmic mass
$\sim Dm$. There are enough choices even after forbidding one
specified prime. We forbid one odd prime factor of the exceptional
conductor in (5), if any.

For each $(k,d)\ne(0,0)$ with $0\le k<B$ take a distinct
prime $q_{k,d}\equiv1\bmod 2^{B}$ with
$\ln q_{k,d}=O(B)$ not dividing $k-d$. Also forbid the same
one odd prime as before. There are exponentially many choices
by (5) itself at scale $2^{C B}$ with $C$ large, since the
pure power of two has no exceptional factor.
There are only $O(mB)$ prime factors to avoid even counting
all the differences together.

Use in addition to the marker the congruences
$$
 x\equiv1+\alpha\pmod{2^{B}},\qquad
 x\equiv k-d\pmod{q_{k,d}} .
$$
These conditions give a reduced residue class modulo
$R=2^{B}p\prod q_{k,d}$ with $\ln R=O(B^2)=o(m)$,
free of the exceptional conductor. Formula (5) gives
$X^{1-o(1)}$ prime choices. At all the other addresses the
prime factor $q_{k,d}$ gives the required divisibility of
$\varphi$, even if it occurs to a higher power. At $x$ itself
$\varphi(x)=x-1$. Thus
$$
 P_i=\sum_{k=0}^{B-1}2^k W_iV(t+J-k)
      \equiv -c_{i,0}\alpha=\sigma_i a\pmod {2^B}.
$$
Reducing modulo $2^J$ gives the first line of (3). The second
follows from $2^KF_i(t-K)=2^{-J}P_i+Z_{i,1}(t)$.
The translation $d_0+J=o(X)$ keeps every trial in the interior
for $2.58X\le x\le2.60X$.

## 4. Real lower bound

Give the primes in this class the uniform distribution restricted
to $[2.58X,2.60X]$. For any extra divisibility condition
$b\mid x+n$ with $b\le 2^J+m^4$ and arbitrary $n$, (5) gives
$$
  \mathbb P(b\mid x+n)
       \ll \frac{\varphi(R)}{\varphi(\operatorname{lcm}(R,b))}
       =\frac{\varphi((R,b))}{\varphi(b)}.                    \tag{6}
$$
Indeed a compatible condition gives just one class on the
larger modulus, and a non-reduced class is impossible. The
constants here depend only on the fixed relative interval.

Write $y_*=x+1+d_*$. The expected sum of $1/\ell$ over prime
divisors $\ell\le P=m/10$ of $y_*$ is bounded by an absolute
constant, using (6) for odd primes. The sum on the larger
divisors is $O(1/\ln m)$ pointwise by counting prime factors.
Thus on at least $9/10$ of the primes $x$,
$\varphi(y_*/p)\ge c y_*/p$ for a fixed $c>0$, by the
Euler product. This summand belongs to $V_{>H'}(y_*)$
simultaneously for all $H'\le2^J$.

For $y=x+j+d$, $0\le j\le 2m$, we have
$$
    V(y)\le y\sum_{\ell>P,\ \ell\mid y}\frac1\ell .
$$
In this bound, apart from the marker $p$, the expected sum
of the reciprocals is
$$
  \ll \sum_{\ell>P,\ \ell\ \mathrm{prime}}\ell^{-2}
      +m^{-3}+ B2^{-B}
                        \ll 1/(m\ln m).
$$
Use (6) through $m^4$ and count factors beyond that point.
Sum over the ten columns and the geometric weights $2^{-j}$.
Markov's inequality gives $o(X/m)$ total absolute cost of all
nonmarker terms outside a vanishing proportion. More precisely
one can take the bound $X/(m\sqrt{\ln m})$.

The marker is absent from every other input through $A$, and
its possible contribution past $A$ is $O(2^{-A} X/p)$.
The total past $2m$ is $O(X2^{-2m})$ using $V(y)\le y$.
Choose $A$ large in terms of $c$, before choosing $D$.
At the marked input use the one displayed proper divisor
for the lower bound and the reciprocal estimate for the
upper bound. This proves (3) with the desired sign, losing
less than a fifth of the family. The estimate concerns the
full signed real sum and applies to every cutoff in (3).

## 5. Divisors through $H$

For fixed $y=x+j+d$ the power of two in any contributing divisor
must be its entire two-part because the cofactor is coprime to
$\Pi$. Since $H\le2^J$ and $x$ is fixed modulo $2^{K+J}$,
this power is fixed across the progression, or no divisor
through $H$ can contribute. No $q_{k,d}$ divides such a divisor.
For a possible divisor $b$ the gcd $(R,b)$ therefore has at
most two possible values, corresponding to presence or absence
of $p$. For each such gcd $g$, (6) gives
$$
  \sum_{\substack{b\le H\\(R,b)=g}}
              \varphi(b)\mathbb P(b\mid y)
                  \ll \varphi(g)\lfloor H/g\rfloor\le H .
$$
This is uniform in $j,d$. Summing with the geometric weights
and applying Markov gives $|Z_{i,H}(t)-Z_{i,1}(t)|\ll H2^{-J}$ outside
another fifth of the family, for both $i$. Use also the
nonnegative majorant obtained by replacing every coefficient
by its absolute value. Applying it at $H=\lfloor
2^{(1-\eta)J}\rfloor$ suffices for all the smaller cutoffs
in (3). This proves the simultaneous prescription.

## 6. Escape from a trajectory

Consider a single prescribed reference and write $Z=Z_{i,1}$.
Take $a=2^{J-1}$ in (3) with $\sigma=1$ and the chosen
real sign. For the candidates $t-1,t$ one has
$$
 Z(t)-2Z(t-1)=-2^{-J} W_i V(t+J)\equiv 1/2\pmod 1.             \tag{7}
$$
The real estimate persists at $t-1$ since the marker is
absent in slot zero and §4 bounds the other contributions.
The same nonnegative majorant of §5 controls both starts.
For a **constant** target $w$, instead choose $a$ even nearest
to $2^J(w-1/2)$. Then the difference of the two errors with
weights $1,-2$ is at distance at least $1/2-2^{-J}$ from
the integers. One candidate has distance at least
$(1/2-2^{-J})/3$ before removing small divisors. Each candidate
arises at most twice.

For a doubling trajectory we can do better. Let
$R_0=\lfloor\sqrt{\ln m}\rfloor$. Force the same totient
divisibilities also at $x+j+d$, $1\le j\le R_0$, by including
$k=-j$ in §3. This costs $O(BR_0)$ more in the logarithm
of the modulus. The centered errors
$e_j=Z(t+j)-w(t+j)\bmod 1$ satisfy
$$
     e_0-2e_{-1}\equiv 1/2,\qquad
      e_j-2e_{j-1}\equiv0\quad(1\le j\le R_0)\pmod1.
$$
If all have magnitude at most $1/4$, every zero congruence
is an equality. Hence $|e_0|\le2^{-R_0}/4$ and the first
congruence gives $|e_{-1}|\ge1/4-O(2^{-R_0})$. Otherwise one
of the candidates already works. Each resulting start is
charged at most $R_0+2$ times.

### Keeping the real sign throughout

Replace the single marker condition of §3 as follows.
At each of the $R_0+1$ positions
$x+k+d_*$ with $1\le k\le R_0+1$, mark a distinct prime of
size $\asymp m R_0$ by imposing $x\equiv-k-d_*$ modulo
that prime. Avoid divisors of $k+d_*$ and hits at every other address through
$0\le j\le 2R_0+2$ as well as the forbidden factor of §3.
One fixed sufficiently large dyadic multiple of $m R_0$
suffices, since for each $k$ the forbidden difference product
has logarithm $O(mR_0)$. Their total contribution to the
logarithmic modulus is $O(R_0\ln m)$.

To preserve the scale $X2^{-J}/m$, also impose $x\equiv1$
at each odd prime through $R_0$, omitting the one forbidden
factor of §3 if necessary. For $y_k=x+k+d_*$, let $f_k$ be
the Euler product on its now fixed small prime divisors,
including the determined two-part as a factor $1/2$ when
present. Thus $f_k\gg1/\ln(2R_0)$ by Mertens' estimate.
Assign $\lceil R_0/f_k\rceil$ different marker primes to
$y_k$ in place of one. All are distinct over the positions.
The new logarithmic modulus cost is
$O(R_0^2\ln(2R_0)\ln m)=o(m)$.

On all these marked inputs simultaneously,
$\varphi(y_k)/y_k\asymp f_k$ outside a vanishing proportion.
Indeed by (6) the expected sum over the $R_0+1$ positions
of the reciprocal masses of their prime divisors in
$(R_0,P]$ is $O(1/\ln(2R_0))$. The possible missing small
prime changes a product by a bounded factor, and primes
above $P$ have small reciprocal sum pointwise. Therefore
the assigned proper divisors at each position give a lower
bound $\gg X/m$ there. Their upper cost in the reciprocal
estimate is also $O(X/m)$ since one can use
$$
 V(y)\le y F_P(y)\sum_{p>P,\ p\mid y}1/p
$$
by the exact product formula. All assigned sites have the
same desired sign. Beyond $2R_0+2$ the total marker error
for each candidate is $O(2^{-R_0} R_0\ln(2R_0) X/m)$
before multiplying by $2^{-J}$. The unmarked prime
interference in §4 still has expectation $O(X/(m\ln m))$
for each of $R_0+2$ candidates before this multiplication.
It is negligible at every candidate by Markov. Thus the real estimate
holds throughout $t-1,\ldots,t+R_0$.

Finally in §5 there are at most
$2^{O(R_0^2\ln(2R_0))}$ possible gcds after these changes.
For $J\ge(\ln m)^2$ the total expected cost
over all $R_0+2$ candidates of removing every divisor through
$2^{(1-\eta)J}$, even in absolute values, is therefore
$2^{-\eta J+o(J)}$. Markov's inequality makes this $o(1)$
simultaneously on the same family after discarding a vanishing
fraction. When $H=1$ nothing is removed. This proves (2).

At $J=2$ and $H=1$, only slot two of the prefix can change the
angle, since $W_iV$ is always even here. A prefix of length one
would already ask for a bound on the full comparison. The
prescription and escape results do not exclude cancellation
by the actual second slot.
