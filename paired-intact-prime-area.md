# Two prime factors below the progression cutoff

We extend [Twisted Slots](paired-intact-twisted-slots.md)
to a larger set of rows at every physical start. The
bound on the remaining mass drops from Dickman's
$\mathcal D(5)$ to $.000109$. In the new range each
prime can have fewer than one expected representative in
the relevant short interval and residue class. We treat
their product by using the area of a lattice strip.

## 1. Statement

Use all the notation and hypotheses of
[Twisted Slots §1](paired-intact-twisted-slots.md#1-statement),
including either stride. In particular $z=gW$, $W=x+Hr$,
$H=d_0/g$ and $(x,H)=1$. Let $p\ge s$ be the largest two
prime factors of $W$ with multiplicities, setting $s=1$
if needed. Enlarge its event $\mathcal P$ to
$$
       \mathcal P_2=\{p>X^{.2}/g\}
                  \cup\{p s\ge (X/g)^{.352}\}.
$$
For $T=V$ or $\varphi$, $.04m\le j\le .94m$,
$Q=2^j$, $1\le |l|\le X^{.0001}$, every interval $I$,
and the full records and multipliers allowed there,
$$
 \boxed{\displaystyle
 \mathbb E_r\mathbf1_I\mathbf1_{\mathcal P_2}
              B_{\mathcal R}(r)e(l T(z)/Q)=o(1),\qquad
              \Pr(\mathcal P_2^c)\le .000109+o(1).}             \tag{1}
$$
In particular
$$
 \mathbb E\sup_{\beta\in\mathbb R}
     \left|\mathbb E_r\left[
       \mathbf1_I e(l T(z)/Q+\beta r)\mid\mathcal R\right]\right|
                         \le .000109+o(1).
$$
The common power-saving selection and the conclusion
allowing an extra $\eta$ in Twisted Slots §1 both hold
with this same replacement. The one-slot deletion inequality
(14) there holds with $.000109$ in place of $\mathcal D(5)$,
for the original odd pairing at frequency one.
The same assertions hold on the larger harmonic set of
[Twisted Slots §9](paired-intact-twisted-slots.md#9-larger-harmonics-away-from-dyadic-aliases)
for any fixed $0<\zeta<.04$,
$$
         0<|l|\le X^{.4-\lambda-\zeta},\qquad
         j-v_2(l)\ge\zeta m,\qquad \lambda=.1/\ln2.
$$
This does not bound the intact mean alone.

We need only prove the new part
$$
               p\le X^{.2}/g,\qquad ps\ge (X/g)^{.352}.          \tag{2}
$$
Use $G=\log_X g$, $\lambda=.1/\ln2=.1442695\ldots$,
$\tau=d_0N/X=X^{\lambda-.2+o(1)}$, and $C=g F_P(g)$.
By (2), $.176(1-G)\le .2-G$, so $G<.02913$ and
$$
           X^{.115}\le H=X^{\lambda-G+o(1)}\le X^{.14427}.
$$
Here $v_2(H)\le3$, its odd part is squarefree and each
prime factor is $X^{o(1)}$.

## 2. A common selection and the two-prime sum

On (2) write $W=bps$ and impose on $b$ all the cofactor
conditions imposed on $c$ in
[Twisted Slots §2](paired-intact-twisted-slots.md#2-selection-and-reduction-to-a-power-saving)
for fixed $0<\delta<10^{-4}$, including both marks, the
small-part and valuation caps and the divisor restrictions.
Require $p>s>P^+(b)$. The cost on all original rows is
$o_{\delta\downarrow0}(1)+o_X(1)$ by the same estimates,
since $s\ge X^{.152}$ and the marks are smaller than $s$.
In particular one may exclude every repeated prime above
$X^{\gamma^2}/2$ in $W$ for the $\gamma$ there. We need no
additional prime band exclusion here. All selection conditions
are independent of $l,j,\beta,I$.

We prove Twisted Slots (4) on these retained rows. Suppose
the power saving fails. As there, pass to a sequence with
normalized contribution $X^{-o(1)}$. We may take $\beta$
rational of polynomial height by reducing modulo one and
rounding to the nearest multiple of $1/\lceil X^3\rceil$,
up to a constant phase and error $O(N/X^3)$ on subtracting
any one index from $r$. Take dyadic scales $p\asymp A$,
$s\asymp S$, $b\asymp B$, with $A\ge S$ and left endpoints
$A,S,B$, yielding a normalized contribution of magnitude
$\Delta=X^{-o(1)}$. Put
$$
    d=.2-G-\log_X A,\qquad L=\tau A/H,\qquad
    R=LS,\quad L_B=\tau B/H .
$$
Then
$$
 \begin{gathered}
   0\le d\le .024-.824G+o(1),\quad
   S\gg X^{.152+.648G+d},\quad L\asymp X^{-d},\\
   B A S\asymp X/g,\quad X^{.6}/g\ll B\ll X^{.648},\quad
   L_B\gg X^{.4},\quad R\gg X^{.152},\quad BR\asymp N .
 \end{gathered}                                                   \tag{3}
$$

Take $Z=m^{10}\Delta^{-10}$ and use a common rectangular
grid for $p,s$ with side lengths $\tau A/Z,V_1=\tau S/Z$.
Truncate outer intervals on their dyads. At fixed $b$ remove
rectangles straddling the allowed interval for $bps$,
the cutoff $ps=(X/g)^{.352}$ or the ordering $p>s$.
This costs $o(\Delta)$. Indeed in the first case $W$ is
within $O(\tau X/(gZ))$ of an endpoint, costing $O(1/Z+1/N)$
by uniqueness. For either other cut, at fixed $p$ the
relevant $s$ lie in intervals of length $O(\tau S)$.
The cost is at most
$$
        O\big(A(1+\tau S)(1/(AS)+1/N)\big)
$$
by summing $1/(ps)+1/N$ over distinct primes, since both
are units modulo $H$. Keep the remaining cuts on $p$ and
$s$ individually as interval restrictions.

Apply Cauchy in $p,s$ retaining $b$ on the inside, and enlarge
the resulting nonnegative squares to integers $p,s$ via the
formal polynomial
$$
            C b p s-\varphi(gb)(p-1)(s-1)-\chi_P(g)
$$
for $V$. For any contributing pair $b,b'$ we must have
$$
          b\equiv b'\pmod H,\quad |\ln b-\ln b'|\ll\tau,\quad
                         (b,H)=1 .
$$
The product $ps$ lies in a fixed unit class $a\bmod H$
and an interval of length $O(\tau A S)$. Up to a constant
phase the inner sum on each rectangle is
$$
     \mathcal T=\sum_{ps\equiv a\bmod H}
               e(\theta ps/H+\gamma_1(p+s)),\qquad
 \begin{aligned}
       F(n)&=lH(Cn-\varphi(gn))/Q+\beta n,\\
       \theta&=F(b)-F(b'),\\
       \gamma_1&=l(\varphi(gb)-\varphi(gb'))/Q .
 \end{aligned}                                                   \tag{4}
$$
Indeed $\beta r=\beta(bps-x)/H$. Both parameters have
polynomial height. At a fixed $s$-interval there are
$O(Z)$ contributing rectangles by the product interval.
Thus the total number is $O(ZS/V_1)$ per pair.

Each pair costs at most $R X^{o(1)}$ trivially since $ps$
has $O(R)$ admissible values each with subpower divisor
count. There are $O(BL_B)$ pairs, and the normalization after
Cauchy is $AS\cdot BL_B\cdot R\asymp N^2$. Consequently at
least $BL_B X^{-o(1)}$ pairs satisfy
$$
                \sum_{\text{rectangles}}|\mathcal T|
                                     \ge R X^{-o(1)},            \tag{5}
$$
say with right side $R\Delta^3/C_1$ for a sufficiently large
absolute constant $C_1$.

## 3. A balanced two-dimensional estimate

Let $U\gg V$, $UV\ll H$, $V\ge H^{1/3}$, and let
$$
     s=h x+h' y+s_0,\qquad k=m_0x+m'_0 y+k_0
$$
have integral coefficients with $h m'_0-h'm_0=1$ and
$1\le h\ll V$. For any box of side lengths $O(U),O(V)$
and any real linear phase $L(x,y)$ we claim
$$
   \left|\sum_{x,y:\ (s,H)=1}
          e(a k\bar s/H+L(x,y))\right|
       \ll X^{o(1)} H^{1/3}\sqrt{UV},\qquad (a,H)=1.             \tag{6}
$$

Split $H=D F$ into coprime factors with $D\le H^{1/3}$,
$D=H^{1/3}X^{o(1)}$, taking all of the two-part in $D$.
Prioritize odd primes dividing $h$ before using the others.
This is possible by the prime-power bounds on $H$. Thus
$$
     (F,h)\le X^{o(1)}\max(1,h/D)\ll X^{o(1)}V/D .
$$
Set $A_1=U/D,B_1=V/D,M_1=F/U,N_1=F/V$.
These four sizes are bounded below up to constants, since
$UV\ll H$. In particular
$$
        A_1 N_1\gg \sqrt F X^{-o(1)},\qquad
        B_1 M_1\gg (F,h)^{1/2} X^{-o(1)} .                      \tag{7}
$$
Indeed $A_1 N_1=(U/V)F/D$ and
$B_1 M_1=(V/U)F/D\gg (V/D)^2$ by $UV\ll H$.
Here $\bar s$ in (6) denotes the inverse modulo $H$.

By Cauchy on residue pairs modulo $D$, discarding the
bounded periodic part at $D$, the squared sum is at most
$D^2$ times a sum over shifts $(D i,D j')$ with
$|i|\ll A_1$, $|j'|\ll B_1$ of absolute correlations
modulo $F$ on rectangular intersections. The constant
increment of the linear phase is harmless. The diagonal
costs $O(UV)$ inside this shift sum. We show that its
other terms have mean $O(F X^{o(1)})$ including normalization
by $A_1 B_1$. As $F\ll D^2 X^{o(1)}$ this proves (6).

Complete each intersection modulo $F$ by Fourier inversion.
For frequencies $(r,t)\bmod F$ the absolute coefficient
weights are bounded by
$$
    O\left(\min(1/M_1,1/(1+|r|))
             \min(1/N_1,1/(1+|t|))\right)
$$
using centered representatives and geometric sums. The
weight on any prescribed class modulo $b\mid F$ in the
first coordinate is $O(X^{o(1)}(1/b+1/M_1))$, and similarly
for the second.

At a prime $\ell\mid F$ change variables to $s,k$,
valid by the determinant. Let $u,v$ denote their respective
increments under the shift. The local phase modulo $\ell$
is, apart from a constant,
$$
      a'\left(\frac{k+v}{s+u}-\frac{k}{s}\right)+r's+t'k,
$$
where $a'$ is a unit and $t'$ a unit multiple of
$-h'r+h t$. Exclude $s=0,-u$. If $u\ne0$, summing over
$k$ leaves at most two values of $s$, so the complete cost
is at most $2\ell$. If $u=0$ then $t'=0$ is necessary.
For $v\ne0$ the remaining sum costs $O(\ell^{3/2})$ by
the
[additive Weil bound, Polymath Lemma 4.2](https://msp.org/ant/2014/8-9/ant-v8-n9-p03-p.pdf#page=32).
The phase has a simple pole so cannot be $u^\ell-u+c$.
If also $v=0$, the cost is $O(\ell)$ unless $r'=0$,
when the bound is $\ell^2$. Thus the full local product
costs at most
$$
                F X^{o(1)} c\sqrt{e_1e_2},
$$
where $c,e_1,e_2$ are pairwise coprime divisors of $F$.
Here $c$ uses the primes at which the shift and dual
frequency both vanish, so $c\mid i,j',r,t$.
The other bad primes require
$$
         h i+h' j'=0,\qquad -h'r+h t=0\pmod {e_1 e_2},
$$
where $(h,e_1)=1$ and $e_2\mid h$. Thus $e_2\mid j',r$.

For given $c,e_1,e_2$ the mean shift and dual weight of
these conditions is at most $X^{o(1)}$ times
$$
 \left(\frac1{ce_2}+\frac1{B_1}\right)
 \left(\frac1{ce_2}+\frac1{M_1}\right)
 \left(\frac1{ce_1}+\frac1{A_1}\right)
 \left(\frac1{ce_1}+\frac1{N_1}\right).
$$
Indeed first choose $j',r$, after which $i,t$ are in
prescribed classes modulo $ce_1$. Multiplying by
$c\sqrt{e_1 e_2}$ gives at most a constant times
$$
 c\left(\frac1c+\frac{\sqrt{e_2}}{B_1 M_1}\right)
  \left(\frac1c+\frac{\sqrt{e_1}}{A_1 N_1}\right)
                                            \ll X^{o(1)}.
$$
For the cross terms use (7), and for the last product use
$A_1B_1M_1N_1=F^2/D^2=F X^{o(1)}$ and $ce_1e_2\le F$.
There are only $X^{o(1)}$ choices of the three divisors.
This proves the asserted mean and (6).

## 4. The strip and its basis

By Fourier inversion on the class of $p$ in (4), write
$$
   \mathcal T=\sum_{(s,H)=1}\sum_k
          e(\gamma_1 s+a k\bar s/H)
           \frac1H\sum_{p\text{ in interval}} e(-z p/H),
    \qquad z=k-\theta s-H\gamma_1 ,
$$
using the unique representatives $-H/2<z\le H/2$ and
the local variable $z$ here and in this section.
Split the lattice strip into $|z|\le1$ with $K=1$,
and either sign of $K<|z|\le2K$ with dyadic $K\ge1$
and the last range truncated.

The geometric factor costs $O(\min(L,1/K))$ in absolute
value by the length bound on $p$ and geometric summation.
We can retain this cost when using cancellation on the
strip together with arbitrary linear twists. Indeed keeping
the individual $p$ exponentials gives linear twists of
total coefficient mass $O(L)$. Away from the central strip
write the geometric sum as two endpoint exponentials times
$1/(H(1-e(-z/H)))$. The latter multiplier has supremum plus
total variation $O(1/K)$ by the derivative bound $O(1/K^2)$.
Partial summation thus suffices with an extra interval cut
on $z$.

Put
$$
     K_1=\min(K,H/V_1),\qquad W_1=V_1 K_1,\qquad
     r_1=\min(d,\log_X K_1).
$$
By (3),
$$
     V_1\ge X^{.09626+d},\qquad
     V_1>H/V_1\ge 1/L,
$$
so $r_1=\min(d,\log_X K)+O(1/\ln X)$. Use
$O(K/K_1)$ substrips of width at most $K_1$.
Choose coprime $m_0,h$ by Dirichlet with
$$
  1\le h\le\sqrt{V_1/K_1},\qquad
          |h\theta-m_0|\le 2\sqrt{K_1/V_1}
$$
independently of the rectangle and substrip. Let
$$
    V=h K_1+|h\theta-m_0| V_1,\qquad U=W_1/V.
$$
Thus $V\ll\sqrt{W_1}$ and $h\le V/K_1$.

Complete the primitive direction $(h,m_0)$ in $(s,k)$ to
a unimodular basis $(h,m_0),(h',m_0')$, reducing the second
vector by the first in the coordinates
$(s/V_1,(k-\theta s)/K_1)$. In these coordinates the
first length is comparable to $1/U$ and the area is
$1/W_1$, so the perpendicular length of the second is
$O(1/V)$ and its parallel length may be taken $O(1/U)$.
Consequently in basis coordinates the integer points on
any one substrip are contained in a box of sides
$O(U),O(V)$ by inversion. We may translate the box by
integer coordinates.

The individual constraints on $s$ and $z=k-\theta s-H\gamma_1$
inside this box are interval indicators on rational affine
forms with denominators bounded by fixed powers of $X$ in
our application. Each can be separated on the two basis
coordinates into additive characters with total absolute
weight $O(\ln X)$ by finite Fourier inversion. Indeed clear
the denominator and use a cyclic group larger than twice
the entire range, an integer of polynomial size since the
basis coefficients, original coefficients and all interval
lengths are polynomially bounded. This also works for
subintervals in partial summation.

If $V\ge H^{1/3}$ then (6) bounds each substrip before
the geometric factor by
$$
    X^{o(1)} \sqrt{W_1}\, H^{1/3}
                         \ll W_1 X^{-r_1-.00001}.
$$
Indeed $W_1\ge X^{.09626+d+r_1}$ and
$H^{1/3}\le X^{.04809}$, so the available saving is at
least $.00004+(d+r_1)/2$ in the exponent before $o(1)$.

## 5. Elongated substrips

If $V<H^{1/3}$, then $U\ge X^{.04817+d+r_1}$.
Handle each line $hk-m_0s=d'$ separately. There are $O(V)$
possible $d'$ by the strip dimensions. On one line write
$s=s_0+hn$, $k=k_0+m_0 n$ with $n$ in a consecutive range
of $O(U)$ integers by the basis bound. The interval cut
from partial summation preserves this form.

Consider first lines with $(d',H)\le X^{.02405}$. Remove
from $H$ the odd primes dividing $h$, obtaining $H_1$ with
$$
  H_1\ge H/h\ge H^{2/3}K_1
     \ge X^{2(\lambda-G)/3+r_1+o(1)}.
$$
At every removed prime the denominator $s$ is constant.
If it vanishes there are no terms, otherwise the local
phase is linear in $n$. Absorb these phases by CRT into
the linear twist. Choose a divisor $D$ of $H_1$ containing
the entire two-part and all primes dividing $d'$ with
$$
       D=X^{o(1)}\min(H_1^{1/3},H_1 X^{-4r_1-.00006}).
$$
The forced product is at most $8X^{.02405}$. It fits since
$H_1^{1/3}\ge H^{2/9}\ge X^{.0255}$ and
$$
    2(\lambda-G)/3-3r_1-.00006\ge
     2\lambda/3-.072-.00006+o(1)>.02411
$$
by (3). Each prime power is $X^{o(1)}$ so greedy
accumulation suffices. Let $F=H_1/D$, odd and squarefree.

Split the phase and unit condition by CRT as a product
of bounded periodic factors for $D,F$ and a linear twist.
Use van der Corput with shifts $D v$, $1\le v\le
R_1=\lfloor X^{2r_1+.00004}\rfloor$. These fit since
$D R_1\le X^{.04813+2r_1+o(1)}$. The square of the sum
divided by $U^2$ is bounded by a constant times $1/R_1$
plus the mean absolute correlation at $F$ divided by $U$.
Indeed write the sum as the average of its translates on
an enlarged interval of length $O(U)$, extending the
indicator by zero. The $D$-factor is common and discarded
by Cauchy. Expand the square, using the trivial bound on
the diagonal. The linear twist contributes a constant
for each displacement, and every positive difference $v$
of shift indices occurs at most $R_1$ times.

For each prime $\ell\mid F$ we have $\ell\nmid a h d'$.
The local phase is a constant plus a nonzero multiple of
$(s_0+hn)^{-1}$ since $hk=m_0s+d'$. Thus if $\ell\nmid v$,
the correlation with any additive twist has two distinct
simple poles, and the complete cost is $O(\sqrt\ell)$
by the same Weil bound as in §3. Use the trivial bound
at the other primes. Complete periods and one remainder
by Fourier inversion give normalized cost
$$
     X^{o(1)}\sqrt{(F,v)}
                      \big(F^{-1/2}+\sqrt F/U\big).
$$
Here the normalized interval coefficients have absolute
sum $O(\ln F)$, and
$\mathbb E_{1\le v\le R_1}\sqrt{(F,v)}
\le\sum_{c\mid F}c^{-1/2}=X^{o(1)}$ by counting multiples.
Now
$$
    F^{-1/2}+\sqrt F/U\ll X^{-2r_1-.00003+o(1)}.
$$
Indeed $F\ge X^{4r_1+.00006+o(1)}$ and
$\sqrt F\le X^{o(1)}\max(X^{.04809},X^{2r_1+.00003})$
with $2r_1\le .048+o(1)$. Thus on these good lines the
sum is $\ll U X^{-r_1-.00001}$. Summing the $O(V)$ lines
gives the same bound as for a balanced substrip.

## 6. Bad lines at the actual strip width

After all $O(K/K_1)$ substrips and the geometric factor,
the estimates of §§4–5 cost at most
$$
   O\left(V_1\min(LK,1)X^{-r_1-.00001}\right)
                                   \ll V_1 L X^{-.00001}
$$
per rectangle and strip width. Summing over rectangles
and widths gives $R X^{-.00001+o(1)}$ since $Z=X^{o(1)}$.

For the bad lines of §5, count across the entire $s$ dyad
at fixed pair $b,b'$. For each substrip put
$$
               D_*=hK_1+|h\theta-m_0| S .
$$
The possible integers $d'=hk-m_0s$ lie in an interval of
length $O(D_*)$, its position depending in part on the
fixed number $hH\gamma_1$. There are at most
$X^{o(1)}(D_* X^{-.02405}+1)$ with $(d',H)>X^{.02405}$,
by counting multiples of each divisor of $H$. Each such
line contains at most $O(SK_1/D_*)$ points on the strip
over that dyad. Indeed the two coordinates $s$ and
$k-\theta s$ bound the admissible real length in $n$
by $O(S/h)$ and $O(K_1/|h\theta-m_0|)$ respectively,
omitting the second when its denominator vanishes.
The smaller is comparable to $SK_1/D_*$, which is
at least $U$.

Each point is counted in $O(Z)$ rectangles by §2. Its
absolute geometric weight is $O(\min(L,1/K))$. Thus
after all $O(K/K_1)$ substrips the bad cost is
$$
    \ll S X^{o(1)}\min(LK,1)
                       (X^{-.02405}+1/D_*).                    \tag{8}
$$
The first term is negligible because $L\gg X^{-.024}$.
Therefore for each pair satisfying (5) some width gives
$$
       D_*\le X^{o(1)}\min(K,1/L) .
$$
Since $K_1\ge\min(K,1/L)$, we conclude
$$
       h\le X^{o(1)},\qquad
       \|h\theta\|\le X^{o(1)}/(LS)
                         =(B/N)X^{o(1)}.                       \tag{9}
$$
Using the length bound $L$ in (8) at small $K$ is what
keeps $h$ subpower.

## 7. Return to the cofactor

Pigeonhole $h$ in (9) over the pairs from (5). Partition the first
coordinates $b$ by residue modulo $H$ and intervals of width
$\tau$ in $\ln b$. In each cell there are only $O(L_B)$
possible partners $b'$ over the whole cell by the restrictions
of §2, including partners just outside its log interval.
Fix a maximizing $b'$ for each cell and keep the corresponding
first coordinates. Their union has size $B X^{-o(1)}$, and
with $D=h$ satisfies
$$
        \|D F(b)-\xi_{\mathrm{cell}(b)}\|
                         \le (B/N)X^{o(1)} .
$$
This is exactly [Twisted Slots (7)](paired-intact-twisted-slots.md#4-removing-a-prime-factor-and-sharpening-the-tolerance) with its original function
$F$ and the retained cofactor constraints.

Apply Twisted Slots §4, removing simple primes above
$X^\epsilon$ while the dyadic cofactor size exceeds
$X^{.6-\delta}$. Every such prime is at most $X^{.2}$,
so each reduction leaves a size $\gg X^{.4-\delta}$
and in particular the required positive power in its
progression length. The small-part cap ensures availability.
If no step is taken then the original $L_B\gg X^{.4}$
suffices. Both marks remain. Remove the final mark $q$
as there and apply Twisted Slots §5 unchanged, including
the $q_0$ argument. Its contradiction proves a common
power saving on the retained rows.

For the larger harmonic set take $\delta<\zeta/4$.
Sections 2–6 require only polynomial height of $l$.
Twisted Slots §9 gives exactly the same contradiction
at the cofactor stage for these harmonics.

Finally use [Twisted Slots §8](paired-intact-twisted-slots.md#8-records-and-consequences-for-the-paired-comparison)
for the records, totient version, common selection and
deletion inequality. Take the union with the original
branch there. It remains to bound the complementary mass.

## 8. Counting the remaining rows

Put $a_g=1-G$. As $(.2-G)/a_g\le .2$, the complement
of $\mathcal P_2$ is contained in the union of two events.

* The largest prime has exponent $\log_X p<.176a_g$.
* The largest prime has normalized exponent
  $t=(\log_X p)/a_g$ in $[.176,.2]$, and all other
  prime factors have normalized exponents below $.352-t$.

Their total probability equals
$$
       \mathcal D(1/.176)+
         \int_{.176}^{.2}\mathcal D\left(
               \frac{1-t}{.352-t}\right)\frac{dt}t+o(1).       \tag{10}
$$
The first term is [Large Factor (1)](paired-intact-large-factor.md),
whose progression hypotheses (3) hold as in Twisted Slots §8.
For the second event mark one prime with exponent $t$ and
use inclusion-exclusion on all other primes with exponent
at least $.352-t$. The marked prime is unique on that event
since $.352-t\le t$. Repeated prime factors in this range
cost $o(1)$ by reciprocal squares and rounding. For a fixed
number $k$ of other primes use Large Factor (4) with one
named prime and $k$ additional ones and divide by $k!$.
All normalized exponents here are at least $.152$, so the
number of factors is bounded. The product cutoff and terminal
strip are treated as in its §5. A fixed mesh in these
normalized exponents suffices for the extra linear boundaries
as the limiting reciprocal-prime density is bounded there.
The integral in the other exponents has total exponent at
most $1-t$, giving the displayed Dickman function by the
same inclusion-exclusion formula. The argument is uniform
in $G$.

The [integer certificate](experiments/paired_intact_prime_area.py)
bounds (10) before its error term by $.000108912$.
It uses mesh $1/n=10^{-6}$ for Dickman values.
On $[(i-1)/n,i/n]$ for $i>n$, the fall of the function
lies between $\mathcal D((i-n)/n)/i$ and
$\mathcal D((i-n-1)/n)/(i-1)$ by its differential equation
and monotonicity. Round both endpoints outwards at each step.
For the integral use left endpoints on a mesh of width
$.0001$ since $(1-t)/(.352-t)$ increases. This proves (1).
