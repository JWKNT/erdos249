# Positive density of middle residues at one strict return

The [middle-level argument](chen-middle-levels.md) loses a
growing factor even after dividing out the power of two forced
by the construction. We obtain a positive proportion of the
remaining words with **two unit coefficients**. We also give
complete coverage of a subgroup with a bounded number of unit
coefficients. The positive proportion costs a constant rounding
tolerance. We quantify the loss for a tolerance tending to zero.

Two changes to the upper sieve are useful. A large power of two
in the step of the increment also prescribes the intercept.
We count both conditions at once. In the real estimate we average
the exceptional primes over lines and include the four prime
tests in the small-prime record.

## 1. Result

Put $L=\ln X$, $B=\ln L$, $D=\sqrt{B\ln B}$ and use
$$
 a_i=\varphi(i)/2,\quad P_2=0,\quad P_i=2P_{i-1}+a_i\ (i\ge3),
 \qquad T_i=\sum_{j\ge0}2^{-1-j}a_{i+j},\quad W_i=2a_i+a_{i+1}.
$$
Fix $w>0$. For sufficiently large fixed $\nu,C_0$, and
sufficiently small fixed $c>0$, let
$$
 s=\lfloor\nu D\rfloor,\qquad R_0=\lfloor 2B-C_0D\rfloor,
 \qquad k=R_0-s,\qquad H=\lfloor X\exp(-cL/D)\rfloor.
$$
Take any positive integers $Q,Z,F$, and $h\ge0$ integral, with
$$
                  U=QZF2^h=L^{o(1)}.
$$
Every interval of length $H$ in $[2.4X,2.7X]$ contains
$X^{1-o(1)}$ disjoint groups of centers. In each group fix
one anchor $i$. At $\gg X/L$ depths $K\in[X,1.03X]$ we
can select partners $j$ in the group so that the following
hold together.

* The position $i-1-K$ has odd half-totient, and every
  $j-1-K$ has even half-totient. All centers agree modulo
  $Q$ and have equal $W$. Write $P=P_{i-1}-P_{j-1}$,
  $A=a_i-a_j$, $T=T_i-T_j$. We have
  $$
  \begin{gathered}
    2^s\mid A,\quad r=1+v_2(A)\in[s+1,R_0],\qquad
    R_0+h<m=1+v_2(P)\ll X\exp(-3cL/D),\\
    \max(|i-j|,|A|)\ll X\exp(-4cL/D),\qquad
    XL^{-w-4}<4|T|\le XL^{-w},\quad
                  \operatorname{dist}(T,Z\mathbb Z)\le1/F .
  \end{gathered}                                                   \tag{1}
  $$
  Thus the three levels $m,r,m+2$ are visible on the same
  positions. Both individual prefix valuations are $2B+O(D)$.
* The values $A/2^s\bmod 2^k$ include $\gg 2^k/U$ distinct
  classes. The levels $r$ include all but
  $\log_2 U+O(1)$ of the integers in $[s+1,R_0]$.
  One partner for each of these levels can be fixed before
  choosing the depth. In particular with fixed $U$ there is
  a consecutive run of $\gg B$ levels.
* Allow sums of $O(U)$ disjoint two-site returns from the
  group, with the anchor used once with positive sign and
  every other position even in the pairing. We can prescribe
  $A\bmod 2^{R_0}$, now summed over the row, to be **any
  nonzero multiple** of $2^{s+\lceil\log_2 U\rceil+C_1}$
  modulo $2^{R_0}$, for a fixed integer $C_1$. The resulting
  row has a visible strict return with the same bounds on
  $m$ and the upper bounds on $|A|,|T|$ multiplied by $O(U)$.
  Its tail satisfies $4|T|> XL^{-w-4}/3$.
  The individual two-site summands satisfy (1), with odd
  pairing asserted for the summand containing the anchor.
  We claim only $O(U/F)$ for the distance of the summed
  tail to $Z\mathbb Z$.

One common depth works for $X^{1-o(1)}$ groups. The first two
assertions give, for example, $O(\ln B)$ missing levels with
$Q=1$, $Z=2$, $F=\lceil B\rceil$, $h=0$. Any $F\to\infty$
permits the [two-rectangle criterion](strict-rectangles.md#1-the-test)
on the two-site comparisons. These conclusions do not establish
a sign discrepancy or irrationality.

## 2. The upper bound to be proved

We use the sample in
[Sections 2–3 of the repeated-gap argument](chen-repeated.md#3-supply-and-collisions),
with its exclusions, factor ranges and hierarchy of small
positive constants. Choose $\nu$ with
$\zeta(2)\nu^2>20+w$ and $c$ as in that argument, decreasing
it to absorb fixed factors. With $G=2^sG_o$ the common divisor,
$G_o$ odd, $\mathfrak P=\sum_{c_1,d}1/(c_1d)$ the reciprocal
mass of multiplier pairs and $M=H\mathfrak P/L^2$, the supply is
$\gg M$ of one type, where
$$
 M=X^{1-o(1)},\qquad
                 G\mathfrak P/L^2\ge L^{17+w}.
$$
As in [the individual valuation restriction](chen-middle-levels.md#2-supply-and-bad-pairs)
we require $R_0\le v_2(P_{n-1})\le 2B+C_0 D$ by taking
$C_0$ sufficiently large. We may take a sample of size
$\asymp M$. All centers have $2^s\mid a_n$.

There are forced omissions even inside the stated range.
The three auxiliary primes are $9\bmod16$, and the remaining
cofactor of $n+1$ is an odd prime or a product of two such
primes. Consequently $2^{s+9}\mid a_{n+1}$ for each center.
Equal $W$ implies $2^{s+8}\mid A$, so the first eight levels
of $[s+1,R_0]$ cannot occur in this sample.

Here is the strengthened collision estimate. For $0\le b\le3B$
integral and $0\le\lambda\le(w+5)B$,
$$
 \begin{split}
 \#\{(n,v):\ &n\ne v,\ W_n=W_v,\quad
         2^b\mid 2(a_n-a_v)/G,\\
      &4|T_n-T_v|\le Xe^{-\lambda}\}
             \ll \frac{M^2G}{H}\,2^{-b}e^{-\lambda}.
 \end{split}                                                     \tag{2}
$$
The implied constant is independent of $X,b,\lambda$. Sections
3–5 prove (2), retaining the variable $b$ to clarify the
uniformity at two.

For Sections 3–5 use $c$ locally for the first multiplier.
As in [the variable multiplier notation](chen-variable.md#2-a-uniform-collision-bound)
we have
$$
 n=cp,\qquad cp+1=utq,\qquad
 u=d\prod_{i=1}^j z_i,\qquad C=\varphi(c)/G,\qquad B_*=\varphi(u)/G.
$$
Here $j=2,t=z_3$ for the prime type, $j=3$ and $t$ the
smaller remaining prime for the semiprime type. Both $p,q$
are prime. Put
$$
 x=C(p-1)=2a_n/G,\qquad
 Y=2W_n/G=2x+B_*(t-1)(q-1),\qquad
 A_*=2Cu+cB_*,\quad H_*=A_*t-cB_* .
$$
Use primes on symbols for the second tuple, so $x'=2a_v/G$.
On the common progression for $Y$ of step $H_*H_*'/g$,
$g=(H_*,H_*')$, the step of $x-x'$ is
$$
             e=CutH_*'/g-C'u't'H_*/g .
$$
Write $J=(2^b,e)$. If the condition $x\equiv x'\bmod 2^b$
is soluble it multiplies the step by $2^b/J$.

We use the [length and exceptional-line bounds](chen-short.md#3-the-length-and-determinant-estimates)
at [the shorter length](chen-interval.md#4-the-shortened-collision-count).
Cases of identical fixed tuples, $t=t'$ and parameter intervals
of length below $X^{\delta/2}$ have a fixed power saving in the
total count and can be dropped. Here $\delta>0$ is the fixed
semiprime margin. Every remaining contributing line has four
distinct prime roots, $4\Vert g$ and length at most a constant
times
$$
                     \frac{HG}{2^b}\,
                \frac{gJ}{cu c'u'tt'} .                        \tag{3}
$$
In particular $g\mid D_0$ with
$$
 \mathcal R=2C(1+1/c)-2CuB_*/A_*,\qquad
 D_0=(cA_*)(c'A_*')(\mathcal R-\mathcal R')\ne0 .
$$
This integer is independent of $t,t'$ with $|D_0|\le T_{\min}^{1/10}$,
where $T_{\min}$ is a fixed positive power of $X$ below or
equal to both lower endpoints for $t,t'$. The bound in (3)
comes from restricting $Y$ to an interval of length $O(H/G)$.
No additional truncation of the lines is needed.

## 3. The two-adic step and intercept

For a nonnegative function on contributing lines write
$$
      \int f\,d\rho
       =\mathbb E_*\sum_{t,t'}\frac{gJ}{tt'} f ,
$$
where $\mathbb E_*$ sums over the two tuples before $t,t'$
with weights $1/(\mathfrak P^2cu c'u')$. It has total mass
$O(1)$. We retain the solubility condition in this integral.

At fixed earlier data put $z=z_j$, $u=u_0z$ and $B_*=B_0(z-1)$.
In the ring of rationals with odd denominator we can write
$$
 \begin{aligned}
    Y&=\Lambda x+I,\qquad
    Z_1=(z-1)(t-1),\quad R_1=Z_1/(zt),\\
    \Lambda&=2+\frac{B_0c}{Cu_0}R_1=\frac{H_*}{Cut},\qquad
    I=B_0\left(\frac{c+1}{u_0}R_1-Z_1\right).
 \end{aligned}                                                   \tag{4}
$$
Indeed $2\Vert u_0$, $C,c$ are odd and $v_2(B_0)=3(j-1)$.
Since $e=(Cut C'u't'/g)(\Lambda'-\Lambda)$ with a unit
prefactor, $2^i\mid J$ implies
$$
             \Lambda\equiv\Lambda',\qquad I\equiv I'
                                       \pmod {2^i}.              \tag{5}
$$
For the second congruence use $x\equiv x'\bmod 2^b$ at a
solution. This extra constraint removes the growing loss from
summing possible valuations of $e$.

Let $f_i$ be the fraction of unit classes of $t,t'\bmod 2^i$
satisfying (5) for fixed earlier data, with $f_0=1$. We have
$$
               \mathbb E_* f_i\ll (i+1)^3 2^{-4i/3}.            \tag{6}
$$
In fact condition on the data before $z,z'$. For the four
variables $z,t,z',t'$ uniformly distributed on odd classes,
the probability in (5) is at most the geometric mean of the
two single-side collision probabilities for $(\Lambda,I)$
by Cauchy–Schwarz. A collision on one side forces equality
of $R_1,Z_1$ modulo $2^{\max(0,i-3(j-1))}$ by (4).
The [local second moment (7)](chen-linear-walk.md#3-a-local-second-moment-in-two-variables)
bounds each probability by $O((i+1)^3 2^{-4i/3})$, since
the number of lost powers is bounded. For the actual reciprocal
weights of $z,z'$ the same estimate holds up to an absolute
factor by Brun–Titchmarsh on dyadic intervals, dropping their
extra restrictions. The modulus $2^i\le 2^{3B}$ is below
the square root of both lower endpoints and the ratio of the
upper and lower logarithms in each prime range is bounded.
This proves (6).

## 4. Averaging exceptional primes

For a nonzero integer $D'$ write $S_a(D')=\prod_{r\mid D',\ r>8}
(1+a/r)$ with $r$ prime and $a>0$ fixed. Put
$$
                 D_*=D_0cuCB_*c'u'C'B_*'.
$$
Let $\Pi$ be the product of slopes and pairwise determinants
of the four prime forms on a line. This is nonzero. The extra
step $2^b/J$ changes no odd prime divisors of this product.

For $2\le l\le \lceil B^2\rceil+1$, include the forms
$n+h,v+h$ for $2\le h\le l$ with the four prime forms and
let $\Pi_l$ again be the product of slopes and pairwise
determinants. The roots correspond on each side to
$h=0,1,\ldots,l$, since $p=n/c$ and $q=(n+1)/(ut)$.
The root in $Y$ at $n+h$ is
$$
      -2C-B_*(t-1)+\frac{(1-h)B_*(t-1)}{ut}-\frac{2Ch}c .
$$
For $h\ne1$ its reduced denominator retains $t$, since
$t$ exceeds $c,u,B_*,l$ and is prime. The other side has
denominator dividing $c'u't'$, coprime to $t$ by the ranges
and the deletion $t=t'$. Cross coincidences with $h=1$ on
both sides were already excluded for the prime forms.
Thus $\Pi_l\ne0$, and $\ln(2|\Pi_l|)\ll(l+1)^2 L$ by the
polynomial sizes of the coefficients, using the first point
of the parameter interval as origin.

For every fixed $a>0$ and positive integer $d$ we claim
$$
 \begin{aligned}
     &\int S_a(\Pi)\,d\rho\ll_a 1,\\
     &\int\left(\sum_{r\mid\Pi_l,\ r>P}\frac1r\right)^d d\rho
                \ll_d (l+1)^{2d}P^{-d/2}
                \qquad(P>\max(8,l)).
 \end{aligned}                                                   \tag{7}
$$
Here and below such sums are over primes. We include details
for the simultaneous weights $g$ and $J$.

First, under $\mathbb E_*$,
$$
    \mathbb E_* S_a(D_*)\ll_a 1,\qquad
    \mathbb E_*\left(\sum_{r\mid D_*,\ P<r\le L^2}\frac1r\right)^d
                                                      \ll_d P^{-d}.
                                                                  \tag{8}
$$
For clarity, a prescribed set of distinct primes $8<r\le L^2$
with product $m\le X^\xi$ costs $O(1)^{\omega(m)}/m$
for $m\mid D_*$, taking $\xi$ smaller than one tenth the
least auxiliary exponent. This is the
[fixed determinant average](chen-fixed-walk.md#2-averaging-the-fixed-determinant-and-the-step-coefficient)
without the extra prime $\ell$. In detail, the ordinary factors
$c,d,C,\varphi(d)/G$ have no odd prime factors in the band.
Condition on them. For each $r$, a divisor of an auxiliary
prime or predecessor costs $O(1/r)$ in the uniform unit classes.
Away from the earlier factors, the coefficient of $z^2$ in
$D_0$ is $-2cc'Cu_0B_0 A_*'(z')$, with $A_*'(0)=-c'B'_0$
a unit. Thus $D_0$ vanishes on a fraction $O(1/r)$ of the
unit pairs by the polynomial root bound. Apply CRT and
Brun–Titchmarsh to the bounded number of auxiliary variables.
In the expansion of $S_a$ the tail $m>X^\xi$ on this band
costs $O_a(X^{-\xi/B} B^{O_a(1)})$ by inserting
$(m/X^\xi)^{1/B}$, and primes above $L^2$ cost a bounded
factor by size. This proves the first estimate. For the
second, expand the fixed power. A prime appearing $e$ times
costs $O(1/r^{e+1})$ including divisibility. Summing over
$r>P$ costs $O_e(P^{-e})$. Here all moduli are at most $L^{2d}$.

At fixed data before $t,t'$, majorize $g$ by summing $4m$
over odd $m\mid D_0$ with $m\mid H_*,H_*'$. This prescribes
one class in each variable modulo $m$ if possible, since
$(A_*,cB_*)=4$ and likewise on the other side.
Majorize $J$ by summing $2^i$ over $0\le i\le b$ with (5).
The two conditions cost at most a constant times
$f_i/\varphi(m)^2$ in reciprocal weight.

For any prime $8<r\le L^2$ outside $D_*$, with $r>l$,
divisibility of $\Pi_l$ costs $O((l+1)^2/r)$ in unit
classes of $t,t'$ modulo $r$. Indeed $H_*H_*'=0\bmod r$
costs $O(1/r)$. Otherwise the change of parameter is
invertible there, and the same-side roots are distinct.
For fixed $t'$ the formula above for any cross coincidence
is quadratic after multiplying by $t$, with unit leading
coefficient $-B_*$. For $\Pi$ alone use the same argument
with $l=1$.

Apply the expansions for (8) at these remaining primes,
now conditionally on the classes modulo $m2^i$. Combined
moduli are $\le T_{\min}^{1/10}2^{3B}X^\xi$, below the square
root of the lower endpoints for $\xi$ small enough. Thus the
same Brun–Titchmarsh bound includes the factor
$f_i/\varphi(m)^2$ throughout, using the bound for these
classes alone in the truncation error. For $S_a(\Pi)$
the conditional cost beyond this factor is $O_a(S_a(D_*))$.
For the moment in (7) restricted to $r\le L^2$ it is at most
a constant depending on $d$ times
$$
   (l+1)^{2d} P^{-d}
       +\left(\sum_{r\mid D_*,\ P<r\le L^2}\frac1r\right)^d .
$$
Summation of $m/\varphi(m)^2$ over $m\mid D_0$ costs at most
a constant times $S_{a'}(D_*)$ for an absolute $a'$ by the
Euler product. By (8) and Hölder these conditional costs,
including this last factor, have bounded eighth norm in the
first case and eighth norm $O_d((l+1)^{2d}P^{-d})$ in the
second. Finally $0\le f_i\le1$ and (6) give
$$
             \sum_{i=0}^b 2^i(\mathbb E_* f_i)^{7/8}\ll1 .
$$
This proves the required averages by Hölder. For primes above
$L^2$ add at most $O((l+1)^2 L/\max(P,L^2))$ to the reciprocal
sum, which is $O((l+1)^2 P^{-1/2})$. This proves (7),
including the bound $\int 1\,d\rho\ll1$.

## 5. The real window at constant cost

We explain the modifications to
[the real window proof](chen-windows.md#1-a-window-on-one-line).
On each contributing progression put $J_0=\lceil B^2\rceil$
and $Z_0=\exp(B^3)$. Split the parameter interval into
$\lceil\exp(B^2)\rceil$ nearly equal parts and on each part
freeze the prefactors at one point $n_*,v_*$. The record is
$$
 R=\sum_{h=2}^{J_0+1} 2^{-h}
 \left(\frac{n_*+h}{X}f_{Z_0}(n+h)
       -\frac{v_*+h}{X}f_{Z_0}(v+h)\right),
 \qquad f_{Z_0}(a)=\prod_{r\mid a,\ r\le Z_0}(1-1/r).
$$
It differs from $4(T_n-T_v)/X$ by
$O(2^{-J_0}+L/Z_0+\exp(-B^2))=o(e^{-\lambda})$
since $W_n=W_v$.

Include all four primality tests through $Z_0$ in this record,
excluding divisibility by any of those primes. Under independent
uniform residues of the parameter, conditioning on survival
leaves the primes independent, each uniform over the allowed
residues. Lines with zero survival can be ignored. By the
[record transfer](chen-windows.md#3-transferring-and-sieving-simultaneously),
the upper bound on each part of length $T_0$ is
$$
 \ll T_0 L^{-4} S_a(\Pi)
            \Pr(|R|\le2e^{-\lambda}\mid\text{survival})
       +O(T_0 e^{-B^3}+T_0^{1/2} X^{o(1)})                    \tag{9}
$$
for a fixed absolute $a$. Indeed there are just four extra
roots per prime, so the same nonnegative Bonferroni majorant
through degree $\lceil B^4\rceil$ and its negligible error
apply to the joint event. The small-prime survival probability
costs $O((\ln Z_0)^{-4})$ times the singular factor up to
$Z_0$. The four-form upper sieve above $Z_0$ costs
$O((\ln Z_0/L)^4)$ times the remaining singular factor.
At primes outside $\Pi$ there are four distinct forbidden
residues, and at the others we may use the trivial bound one.
The lengths $T_0\ge X^{\delta/3}$ and the fixed sieve cutoff
exponent sufficiently small give the indicated CRT error.

Write $e(x)=\exp(2\pi i x)$. Uniformly over choices of the
frozen points and for a sufficiently large constant $y_0$,
$$
    \int S_a(\Pi)
        \left|\mathbb E(e(yR)\mid\text{survival})\right|d\rho
                    \ll |y|^{-2}
              \quad(y_0\le |y|\le \exp((w+5)B)).               \tag{10}
$$
Here we may take the supremum over parts inside the integral.
We give the details at the small frequencies, where a uniform
bound on the number of exceptional primes per line would lose
a growing factor.

Set $v_0=|y|$, $l=\lceil 10\log_2 v_0\rceil$ and
$P=v_0^\alpha$ for a sufficiently small fixed $\alpha>0$.
Discard slots $h>l$ at phase error $O(v_0^{-8})$. We may
assume $l<P$, $l\le J_0+1$ by increasing $y_0$ and then $X$.
Call a line bad if
$$
                     \sum_{r\mid\Pi_l,\ r>P}1/r>P^{-1/4}.
$$
By (7), Markov and Cauchy–Schwarz its total $S_a(\Pi)$-weighted
measure is $O(v_0^{-5})$, taking the moment order sufficiently
large in terms of $\alpha$ and using $S_a^2\le S_{a'}$.

On a good line use the primes $P<r\le v_0^{1/2}$ outside
$\Pi_l$ for marking. Their reciprocal sum is
$\ln(1/(2\alpha))+o(1)$ as $v_0\to\infty$ uniformly.
After conditioning, each of the $b_0=2(l-1)$ roots has
probability $1/(r-4)$ there. No two roots coincide or
meet a prime test. Condition on all other primes. We may
assume that every frozen Euler factor in these $b_0$ slots
is $\gg1/\ln v_0$ outside conditional-model probability
$O(v_0^{-5})$. Indeed primes through $P$ cost at most the
Mertens product loss, and exceptional primes above $P$ have
bounded reciprocal sum. At the other unmarked primes above
$P$ each particular slot is hit with probability at most
$2/r$, independently across primes. The $d$th moment of the
sum of reciprocals of those hits is $O_d(P^{-d})$, by the
same expansion as for (8). Use a sufficiently large fixed $d$
and take a union over the $b_0$ slots.

Now apply the [marked-prime argument](chen-windows.md#2-fourier-estimate-with-excluded-primes)
with the following details. Among the slots of $n$ with
$2\le h\le\lfloor(\log_2 v_0)/4\rfloor$ take the first $a_0$
distinct hit slots, where $a_0$ is a large fixed integer.
The probability of fewer hits is $O_{a_0}(v_0^{-5})$ for
$\alpha$ small enough independently of $a_0$, by multiplying
the miss probabilities for the other slots and taking a union
over the possible lists. The total hit count in the band is
$O_\alpha(\ln v_0)$ except with probability $O(v_0^{-5})$
by the factorial moment bound. Choose one marked prime uniformly
at each selected slot and delete its hit. The remaining hits
in the band cost $O_\alpha(P^{-1}\ln v_0)$ in reciprocal sum,
so on restoration each marked phase factor is $e(\pm V/r)$ with
$$
                   v_0^{3/4}/\ln v_0\ll V\le 4v_0 .
$$
The ratio of the hit probability to the no-hit probability
is $1/(r-4-b_0)$. The marking weights, the hit-count cutoff
and the choice of first hit slots depend only on the counts
at the slots, unchanged when relabeling the deleted hits.
The [prime exponential-sum bound](carry-density.md#2-an-exponential-sum-over-primes)
on dyadic intervals, with partial summation, gives
$$
             \left|\sum_r\frac{e(\pm V/r)}{r-4-b_0}\right|
                              \ll v_0^{-\xi}
$$
for fixed $0<\xi<\alpha/5$, summing over available primes.
Indeed at dyadic scale $R'$ one has
$(R')^{1/4}\le V/R'\le (R')^{O(1/\alpha)}$ eventually.
The omitted exceptional primes cost $O(P^{-1/4})$ and
already occupied primes $O_\alpha(P^{-1}\ln v_0)$.
Inclusion-exclusion for distinct restored primes costs
$O_j(P^{1-j})$ for any block of $j\ge2$ equal labels.
Thus for a fixed list of slots one gains $O_{a_0}(v_0^{-\xi a_0})$,
since the probabilities of the assignments with deleted hits
sum to at most one. Taking $\xi a_0>5$ absorbs the
$O_{a_0}((\ln v_0)^{a_0})$ lists. Together with (7) this gives
(10).

Use the squared sinc majorant of the linked proof. Integrating
the conditional probability in (9) with weight $S_a(\Pi)$
against $d\rho$ costs $O(e^{-\lambda})$ by (7), (10) and the
integrable bound on the Fourier transform. The same estimate
holds for the supremum over parts, since the estimates on each
good line were uniform. Multiply by (3) and sum (9). Its error
terms are negligible since $T_0\ge X^{\delta/3}$ and
$L^4 e^\lambda=\exp(O(B))$. The normalization is
$HG\mathfrak P^2/L^4=M^2G/H$. This proves (2).

## 6. Groups with many copies of each word

Return to the notation of Section 1. Write $D_1=2^k$ and use
the key
$$
 \left(W_i,\ i\bmod Q,\ P_{i-1}\bmod 2^{R_0+h},
          \lfloor 4T_i L^w/X\rfloor,
          \lfloor ZF\{T_i/Z\}\rfloor\right).
$$
There are $O(N)$ keys with $N=(H/G)L^w U$, since all
prefixes vanish through $R_0$ bits and the $W_i$ span
$O(H)$ on the lattice $(G/2)\mathbb Z$ by the
[short-gap estimates](chen-repeated.md#3-supply-and-collisions).
Matching gives both upper bounds for $T$ in (1).
The bins may equivalently be taken at half the widths on
tails truncated after $\lceil2\log_2 X\rceil$ terms, using
the $O(1/X)$ truncation error.

Call $a_i/2^s\bmod D_1$ the word of $i$. Count ordered pairs
within keys, including the diagonal. By (2) the number with
equal word, and the number with
$4|T_i-T_j|\le XL^{-w-4}$, respectively, are
$$
           \ll (M^2/N)U/D_1,\qquad
           \ll (M^2/N)U L^{-4}.                              \tag{11}
$$
Use $(b,\lambda)=(k+1,wB)$ and $(0,(w+4)B)$ respectively.
Indeed multiplication by $G_o$ is invertible at two.
The diagonal is harmless since $M/N\ge L^{17}/U$.

As long as a fixed positive fraction of the sample remains,
there is a key with $n\gg M/N$ remaining members in which
the two counts are $O(n^2 U/D_1)$ and $O(n^2 U L^{-4})$.
To see this, omit keys with fewer than a sufficiently small
constant times $M/N$ members. The remaining sum of squares
of key sizes is $\gg M^2/N$ by Cauchy–Schwarz. The average
of the two normalized counts, weighted by these squares, is
bounded by (11). We may stop once half the sample is used,
so all constants are uniform.

In this key omit words with fewer than $n/(2D_1)$ members.
At least $n/2$ members remain, giving $\gg D_1/U$ words
by the first count and Cauchy–Schwarz. For each such word
choose $R=\lceil C_2 U\rceil$ distinct representatives
uniformly without replacement, independently across words.
Here $C_2$ will be a sufficiently large fixed constant.
The expected number of distinct chosen pairs violating the
real lower bound in (1) is
$$
               \ll R^2 D_1^2 U L^{-4}=o(1),
$$
since $D_1\le L^{2\ln2}$ and $U=L^{o(1)}$. Thus a choice
exists with separation even among copies of the same word.
These representatives make one group. Delete it and repeat.
Each group has size at most $RD_1$, giving $X^{1-o(1)}$
disjoint groups. In each, the short-gap estimates give
$|i-j|,|a_i-a_j|\ll X\exp(-4cL/D)$ for every pair.

## 7. Visibility, one odd position and all the residues

We first dispose of invisible combinations in advance.
Fix a sufficiently large constant $C_3$ and consider all rows
with at most $C_3 U$ distinct unit signs from a single group,
with $4|T|> XL^{-w-4}/3$. The visibility argument below
works for any fixed $C_3$. Put $V=\lceil X\exp(-3cL/D)\rceil$
and bin the largest centers in intervals of length $V$.
For a fixed bin all sites of all its rows lie in one interval
$[b_*,b_*+2V]$ by the gap bound. As in
[the visibility determinant](chen-tree.md#3-removing-invisible-combinations-in-advance),
for a row $y$ put $q_y=\sum_i y_i 2^{i-b_*}$. If two such
rows $y,z$ both have $2^{8V}\mid P$, then
$$
          q_zT(y)-q_yT(z)=q_yP(z)-q_zP(y)\in2^{8V}\mathbb Z
$$
by $P_{i-1}+T_i=2^{i-2}(S-3/4)$. The absolute value is
$O(UX2^{2V})<2^{8V}$, so the expression vanishes. For
largest site $l_y$ one has
$2^{l_y-b_*-C_3U}\le |q_y|\le 2^{l_y-b_*+1}$ by summing
the largest possible opposing powers. Thus all these invisible
rows have their largest centers in a span $O(U+B)$, by the
ratio of the upper and lower bounds for $|T|$. Discard every
group containing any such row. This costs at most
$O((1+X/V)(U+B))=X^{o(1)}$ groups by disjointness.

Read the distinct words of a remaining group in a tree from
the low end. A deepest leaf has at least
$\log_2(D_1/U)-O(1)$ splits by the number of leaves.
Use a representative of that leaf as anchor and protect one
partner from each opposite branch along the path. A split
at the bit numbered $j$ from zero gives $r=s+j+1$.
Also protect all the other representatives of the anchor word.
All the $O(B+U)$ protected positions can be kept even while
making the anchor position prime $3\bmod 4$, at $\gg X/L$
depths, by the
[translated-prime estimate](strict-rectangles.md#2-prescribing-the-gap-divisor-and-the-odd-position).
In fact each nonanchor site costs $O(XL^{-2+o(1)})$ depths.

At each such depth discard any nonanchor word having even
one odd site among its $R$ copies, retaining the protected
partners separately if necessary. On average the fraction of
discarded words is $O(RL^{-1+o(1)})=o(1)$ by the same estimate.
Hence at $\gg X/L$ depths the surviving set $\mathcal A$,
including the anchor word, has size $\gg D_1/U$.
Comparing the anchor to one representative of each different
surviving word gives this order of magnitude of distinct
increment residues, and the protected partners give all the
claimed levels. For each pair $P$ is divisible by
$2^{R_0+h}$ and $v_2(A)<R_0$, so $2P+A,4P$ give the next
two levels by the recurrence. All are visible since $8V+2=o(X)$.
Averaging the incidences over depths gives the common-depth
assertion.

For completeness, in $\mathbb Z/D_1\mathbb Z$ the subgroup
generated by $\mathcal A-\mathcal A$ has index at most
$D_1/|\mathcal A|\ll U$, since it contains a translate of
$\mathcal A$. Its index is a power of two. Every element
of this subgroup is a sum of $O(U)$ nonzero differences
from $\mathcal A$. Indeed on a shortest path from zero using
these differences, the translates of $\mathcal A$ at every
second vertex are disjoint, since an intersection would
shorten the path. Thus the length is at most
$2D_1/|\mathcal A|$. This proves the assertion with an
absolute multiple of $U$ once the sample constants have been
fixed.

Start with any comparison of the anchor to a different
surviving word. Subtract its normalized increment from the
desired normalized residue. The remainder is still in the
subgroup for $C_1$ large enough. Realize it by the path just
described. Use fresh copies at each occurrence, keeping the
anchor itself only in the first comparison. All constants
in the lower bound on $|\mathcal A|$ were independent of
$C_2,C_3$, so we can take $C_3$ larger than the required
support constant and $C_2>2C_3+10$. We have two choices
for the last nonanchor site. By the real separation of copies,
at least one gives $4|T|>XL^{-w-4}/3$ for the sum.
The visibility deletion now applies. The prescribed nonzero
residue guarantees the strict middle drop, and adding the
two-site upper bounds proves the remaining estimates.

In particular the subgroup conclusion does not require any
assumption of independence between the middle word and the
fractional part of the real tail. It uses extra sites. Prescribing
an arbitrary single level with two sites, even above the forced
initial bits, remains open here.
