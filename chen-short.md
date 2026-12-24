# Short gaps at a strict two-position return

Use the [notation and conclusions for the weighted sample](chen-tilt.md#1-statement).
Write $L=\ln X$, $B=\ln L$, $b=\ln B$, $Q=B^2/b$ and $Q_1=Q/\sqrt b$.
We can have the full endpoint estimate
$$
          \mathcal D=(\pi^2/3)Q+\xi Q_1,\qquad \xi<4\pi^3/9,
$$
while also keeping the distance between centers and the first increment small.
At every sufficiently large scale there are $X^{1-o(1)}$ disjoint
pairs in $[2.4X,2.7X]$ with all the conclusions there at any
$u,w\ge0$, $u+w=\mathcal D$, and in addition
$$
          \max(n-v,|\Delta a_0|)\le X\exp(-c_* L/B)             \tag{1}
$$
where both quantities are positive and $c_*>0$ is fixed. In
particular the gap and the nonzero increment cost none of the
saving available to the real error and the binary precision.
A second choice gives the right hand side
$X\exp(-c_* L/\sqrt{B\ln B})$ with any prescribed fixed
logarithmic saving at the endpoints.

The right side of (1) still exceeds $X^{1-\delta}$ for every fixed $\delta>0$ eventually. Section 7
gives a quantitative obstacle to a power saving from the same
construction. In particular it allows the input multipliers to
be as large as $X$.

## 1. A larger pool of primes

Use
$$
 s=\lfloor 2B+2\pi B/\sqrt b\rfloor
 \quad\text{or}\quad s=\lfloor\nu\sqrt{B\ln B}\rfloor
$$
for fixed $\nu>0$. Choose small positive fixed exponents
$\epsilon_0,\epsilon_1,\epsilon_2,\epsilon_3$, with each
sufficiently small compared to the next, and put
$$
 R=X^{\epsilon_0/s},\qquad Z_i=X^{\epsilon_i}\quad(1\le i\le3).
$$
All the smallness conditions below hold by first taking
$\epsilon_3$ sufficiently small and then each preceding exponent
sufficiently small in turn. We can exclude any prescribed set of
$L^{O(1)}$ primes from our choices of primes in $[R,R^2]$
and $[Z_i,Z_i^2]$.

Use the repeated-prime allocations of
[the common divisor construction](chen-divisors.md#5-an-improvement-using-repeated-small-primes),
with no excluded odd primes in the allocation. Denote the common
odd divisor by $G_o$ and the number of retained ordered allocations
by $\mathcal A$. Each allocation consists of $s$ squarefree odd
integers $u_i$ with product $G_o$, prime factors at most $s^2$,
and $\ln u_i\le6s$. Put $G=2^s G_o$. As in
[the refined count](chen-tilt.md#2-counting-multiplier-pairs),
$$
 \ln G=O(s^2),\qquad
 2\ln\mathcal A-\ln G_o\ge
 \frac{\zeta(2)s^2}{2\ln s}
      -O(s^2/\ln^2 s+s\ln^2 s).
$$

For each slot choose a prime $p\in[R,R^2]$ with
$$
              p=1+2u_i v,\qquad
              \ell\mid v\ \Longrightarrow\ \ell>L^{100}
              \quad(\ell\text{ prime}).
$$
We claim that the sum of $1/p$ over its choices is $\gg 1/(B u_i)$.
On any full dyadic interval $[T,2T]\subset[R,R^2]$, use the
[linear lower sieve](chen-divisors.md#1-primes-with-prescribed-small-part-of-the-predecessor)
at level $L^{300}$ on $(p-1)/(2u_i)$ through $L^{100}$.
The local densities are $1/\ell$ for $\ell\mid2u_i$ and
$1/(\ell-1)$ otherwise. The survival product is $\asymp1/B$.
All required moduli are $\le 2e^{6s}L^{300}\le (\ln T)^{400}$
eventually. [Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html)
with any sufficiently large fixed saving therefore gives a negligible
summed error. The lower function at parameter three is positive,
so this supplies $\gg T/(u_i B\ln T)$ primes. Summing their
reciprocal weights over the full dyadic intervals proves the claim,
even after the stated exclusions.

For a fixed allocation, choose primes independently in the slots
with probability proportional to their reciprocal. A fixed prime
$\ell>L^{100}$ divides a given residual $v$ with probability
$\ll BL/\ell$, since summing $1/(1+2u_i\ell h)$ even over
all integers $1\le h\le R^2$ costs $O(L/(u_i\ell))$. A given
prime in $[R,R^2]$ occurs as the chosen prime with probability
$\ll B e^{6s}/R$. Thus among the slots of two independent tuples,
even for different allocations, the following failures together
have probability $o(1)$ uniformly.

* Two residuals share a prime. Condition on the first, which
  has $O(L)$ prime factors, and use the preceding bound.
* Two chosen primes agree or a chosen prime divides a different
  residual. Condition on the chosen prime in the latter case.
  It cannot divide its own residual.

Let $c$ be the product in the first tuple and $d$ twice the
product in the second. Keep pairs with none of these failures.
Each prime $p$ recovers $u_i=((p-1)/2,G_o)$.
Permutation invariance gives exactly $(s!)^2$ representations
of each retained pair. The relevant size of the set of pairs is
its sum of reciprocal weights
$$
     \mathfrak P=\sum_{c,d}\frac1{cd}
        \gg \frac1{(s!)^2}
          \left(\frac{\mathcal A}{G_o(C_1B)^s}\right)^2
$$
for an absolute $C_1$. In particular $\mathfrak P\ge\exp(-O(B^2))$ and
$$
  \ln\frac{G\mathfrak P}{L^2}\ge
  \frac{\zeta(2)s^2}{2\ln s}-2B
  -O\left(\frac{s^2}{\ln^2 s}+s\ln^2 s+s\ln B\right).          \tag{2}
$$
They have $X^{\epsilon_0}\le c,d\le 2X^{2\epsilon_0}$,
$\varphi(c)=GC,\varphi(d)=GD$ with $C,D$ odd,
$(c,d)=(C,D)=(C,c)=(D,d)=1$ and $2\Vert d$.
The odd prime divisors of $cdCD$ all exceed $L^{100}$.
No comparability between $c$ and $d$ beyond these bounds is needed.

## 2. Large primes in the Chen multipliers

Choose $z_i\in[Z_i,Z_i^2]$ as in
[the variable multiplier supply](chen-variable.md#1-setup-and-supply),
including the $9\bmod16$ condition and all exclusions on $z_i-1$.
The reciprocal sum is still $\gg1$ at each stage. Indeed every
forbidden prime is at most $Z_i^{1/2}$, and the sum of reciprocals
over the forbidden primes is $o(1)$. Brun–Titchmarsh applies uniformly
as before. In addition take each $z_i-1$ to have at most $B^7$
distinct prime divisors in $(\exp(B^{1/3}),L^2]$. This loses $o(1)$
of the reciprocal sum by Brun–Titchmarsh and Markov, since the
reciprocal-weighted first moment is $O(\ln B)$.

We justify the use of the [extra progression estimate](chen-prog.md)
with multipliers $c,d z_1 z_2 z_3$. At scale $2X$ take the constants
$\kappa,\eta$, the prime $p_*$ and the cutoff $P$ of
[the large multiplier estimate](chen-large-uniform.md#1-the-smoothness-restriction-and-character-sums).
Require $10\epsilon_3<\eta$. Besides $p_*$, exclude from all slot
and auxiliary prime choices every prime factor above $P$ of every
conductor $f\le(2X)^\kappa$ of a primitive character having a zero in
$$
      (1-\Re\rho)\ln(2X)\le1000\ln\ln(2X),\qquad
      |\Im\rho|\le(\ln(2X))^{1000}.
$$
There are $L^{O(1)}$ such primes by the log-free density bound in
that proof. Call a conductor good if it has no primitive character with a
zero in this box. The unrestricted first and good second bounds
in (3) there follow by exactly the same summation. For either slope
$h$ (including the extra progression modulus $m$), a bad $f$ has
either zero weight $A_h(f)$ or $f/(f,h)>P$. Indeed if $P^+(f)\le P$
only the omitted exceptional character is possible, and otherwise
a prime above $P$ dividing $f$ is excluded from both slopes.
Here $P^+(m)\le X^{1/B^{10}}<P$ as usual. This proves (4) there
for our slopes. No other use of smoothness is needed.

For clarity, both slopes remain below $(2X)^\eta$, and
$x=\lfloor 2X/(cdz_1z_2z_3m)\rfloor$. The large conductor estimates
of [Section 2](chen-large-uniform.md#2-the-distribution-estimates-in-chens-argument)
are uniform in that range, with $U\asymp (d z_1 z_2 z_3m)x$
for the prime variable and $MN\asymp(c m)x$ for the switched product.
The [local factors](chen-prog.md) for primes dividing $m$ are
unchanged. Use the numerical margin of
[Section 3](chen-large-uniform.md#3-sieve-with-one-prime-omitted)
with the two slope logarithms divided by $\ln x$ bounded by $2\eta$.
The removal of semiprimes with smaller factor above $X^{1/2-\delta}$
costs $O(\delta)+o(1)$ relative to the natural lower bound, uniformly
when the slopes are this small. In fact the parameter length after
specifying that factor exceeds $X^{.49}$, and the local corrections
are the same as in the extra progression estimate. Take $\delta>0$
fixed sufficiently small and then reduce $\epsilon_3$ further if needed.

Consequently with the assignments and weights of
[the tilted count](chen-tilt.md#3-weights-on-individual-centers)
we get total mass $\gg M=X\mathfrak P/L^2$ of
$$
 n=cp,\qquad n+1=dz_1z_2z_3 w',\qquad
              2^{R_0}\mid P_{n-1},\quad \omega(n)\le\mathcal H. \tag{3}
$$
For the first choice of $s$ use $R_0=s+\lceil3B^{9/10}\rceil$
and $\ln\mathcal H=(2\pi^3/9+o(1))Q_1$ as there. All assignment
primes are now **below** the slot primes, hence still coprime
to both multipliers. All unassigned prime tests are unchanged.
The rounding error of the finite record comparison is
$X^{-1+O(\epsilon_3)+o(1)}$ instead of $X^{-1+o(1)}$, which
still suffices. For the second choice of $s$ use $\omega=\mathcal H=1$
and $R_0=\lfloor2B-B^{4/5}\rfloor$, by the
[ordinary predecessor test](two-unit-return.md#3-keeping-the-entering-prefixes-divisible)
with the same rounding change. The disjoint factor ranges and
the ordered factorization of $w'$ recover every representation
uniquely.

## 3. The length and determinant estimates

Keep the more massive of the prime and semiprime types for $w'$.
Use $j,t,q,Z_*,u,b,A,H,g,J,E,T,R,D_0$ locally as in
[the variable multiplier proof](chen-variable.md#2-a-uniform-collision-bound),
so $j=2$ or $3$, $u=dZ_*$, $b=D\prod_{i\le j}(z_i-1)$,
$H=(2Cu+cb)t-cb$ and $T=2W(n)/G$. In Sections 3–5 only, $R$ denotes
the rational number of Section 3 there. On each line of common
$T$ with
$$
                2^k\mid C(p-1)-C'(p'-1),\qquad k=O(Q),
$$
the interval of parameters has length at most
$$
      \ll \frac{XG}{cd c'd' 2^k}\frac{gJ}{Z_* Z_*' t t'}.       \tag{4}
$$
Indeed $H\asymp cdZ_*t/G$ since both totient ratios are bounded
away from zero. The right side exceeds $X^\delta$ even with
$gJ=1$, so rounding is harmless. We use here and below that
$\epsilon_3$ is sufficiently small compared to $\delta$.

All four prime roots are distinct on contributing lines. The
argument after (5) in the link applies since $C/c=O(1/G)$,
$b/u=O(1/G)$, the primes $p,q$ exceed both steps
$H,H'\le X^{1/2-\delta+O(\epsilon_3)}$, and $t$ exceeds every
fixed factor on either side as well as $u,b,u',b'$.
The [Laurent polynomial argument](chen-variable.md#3-a-fixed-determinant-and-its-zero-set)
also holds. Every cleared coefficient there is a polynomial of
bounded degree in inputs from the earlier scales. When eliminating
$z_h$ for $h=j,j-1$, its size is at most $X^{O(\epsilon_{h-1})}$,
whereas $z_h\ge X^{\epsilon_h}$. Consequently $D_0=0$ only for
identical fixed tuples, and otherwise $g\mid D_0$ with
$$
       |D_0|\le X^{O(\epsilon_j)}\le T_{\min}^{1/10},
       \qquad T_{\min}=Z_3\ (j=2),\quad X^{.09}\ (j=3).
$$
Here $T_{\min}$ is a lower bound on $t,t'$. All implicit constants
in these degree bounds are absolute, so the finite hierarchy of
exponents suffices.

In the case $D_0=0$ the argument for
[(10) of the line summation](chen-variable.md#4-summing-the-progression-weights)
still gives $\sum_{t\ne t'}g/(tt')\le L^{1+o(1)}$.
It uses only $A\le T_{\min}^{1/10}$, which ensures the smaller
divisors there are $\ll T_1^{.55}$ on a dyadic interval of scale
$T_1$. Summing the fixed prime weights with $1/Z_*^2$ saves
$O(1/Z_1)$ and
$\sum (cd)^{-2}\le\mathfrak P^2$ on this diagonal. Dropping
$J\le2^k$ into (4), the cap $\mathcal H^2$ and all losses of
$\exp(O(Q))$ are harmless. For $D_0\ne0$, the case $t=t'$ also
saves a fixed power by $g\le |D_0|$ and
$\sum_t t^{-2}\ll1/T_{\min}$. There are at most
$X^{1-2\delta+O(\epsilon_3)}$ lines in total by the ranges of
all factors. We may therefore also discard lines of length less
than $X^{\delta/2}$, even counting all their parameters with
the cap squared.

Otherwise use [(9) of the same summation](chen-variable.md#4-summing-the-progression-weights).
All moduli $m2^{k+O(1)}$ with $m$ an odd divisor of $D_0$
are below $T_{\min}^{1/5}$. Thus Brun–Titchmarsh on dyadic
intervals still gives
$$
       \sum_{t,t'}\frac{gJ}{tt'}\ll
          (k+1)\sum_{m\mid |D_0|}\frac m{\varphi(m)^2}
                                  \le B^{O(1)}.                 \tag{5}
$$
For the last bound split the prime factors of $D_0$ at $L^2$
and use $\ln|D_0|=O(L)$ and Mertens.

## 4. Bad lines with large determinants

There are two more exceptional cases in the
[weighted line estimate](chen-tilt.md#4-weighted-pairs-on-the-common-progression).
The crude uniform bound $g\le |D_0|$ is too expensive here.
We instead fix the **exact** odd part $m=g/4$ of the gcd
before counting exceptions. Thus $m\mid D_0$ and at least
the two classes modulo $m$ given by $m\mid H,H'$ hold, one
class for each variable, since $(A,cb)=(A',c'b')=4$.

First suppose that $n-i$ vanishes identically on the progression
modulo an assignment prime $\ell$ for some $1\le i\le R_0$.
The slope of $n$ has the form
$cut(H'/g)(2^k/J)$. Every odd prime factor of $cut$ exceeds
$X^{1/B^{10}}$, so $m\ell\mid H'$ is necessary. This strengthens
the condition on $t'$ to a single class modulo $m\ell$ even
if $\ell\mid m$. These moduli are at most $T_{\min}^{1/5}$.
Dropping $J\le2^k$ into the bound, Brun–Titchmarsh shows that
the contribution to the left side of (5), also allowing the
other orientation, is
$$
 \ll 2^k\sum_{m\mid |D_0|}\frac m{\varphi(m)^2}
        \sum_{\ell\in\mathcal P}\frac1{\ell-1}
$$
if one uses only the slope. To obtain a sufficient saving we
also use the intercept, as follows. Here $\mathcal P$ is the
assignment range $(\exp(B^{14}),X^{1/B^{10}}]$ with $p_*$
omitted.

For $\ell\mid m$ the extra factor $1/(\ell-1)$ is enough by
itself, since there are $O(L)$ prime factors of $D_0$.
The same is true if $\ell$ divides $b$, with $\ln b=O(L)$.
In the remaining case $\ell\nmid mb$,
$\ell\mid H'$ implies $\ell\nmid A'$ and
$T=-R'\bmod\ell$. Indeed $(A',c'b')=4$ ensures that $A'$
is a unit at any such prime, and $\ell\nmid c'$ by size.
The identity $A'H'q'=c'A'(T+R')+c'b'H'$ gives the claim on $T$.
Now
$$
 iH\equiv c\{ut(-R'+2C)+b(t-1)(ut-1)\}\pmod\ell
$$
is a quadratic in $t$ with unit leading coefficient $c u b$.
Thus we gain a second factor $1/(\ell-1)$ by prescribing at
most two classes of $t$ modulo $m\ell$ for each $i$.
Together these bounds cost at most
$$
      2^k B^{O(1)}(L+B)\exp(-B^{14})
$$
in (5), negligible even with both caps and all losses of
$\exp(O(Q))$. No condition on divisors of $C$ in this assignment
range is required.

Second, use the [real window determinant test](chen-windows.md#1-a-window-on-one-line),
with limit $B^{10}$ on exceptional primes. Put $U=\exp(B^{1/3})$.
We need an exceptional sum of $gJ/(tt')$ at most $\exp(-B^3)$.
For $m$ having at least $B^7$ distinct prime factors in
$(U,L^2]$, insert the factor $2$ per such prime in the divisor
sum of (5). The resulting product is still $B^{O(1)}$ since
each local factor is $1+O(1/\ell)$. This deals with such $m$
by paying $2^{-B^7}$.

For any other $m$, at most $O(B^7)$ primes in the band divide
$mbb'$. This uses the exclusions on the auxiliary primes and
the roughness of $D,D'$. At a remaining prime $\ell$ all of
$c,u,c',u',b,b'$ are units. Modulo $\ell$ the event $HH'=0$
costs at most $2/\ell$ over uniform residue pairs $(t,t')$
by coprimality. Otherwise the change from $T$ to the progression
variable is invertible. Include $tt'=0$ as exceptional as well.
The rational root of $n+h$ in $T$ is
$$
      -2C-b(t-1)+\frac{(1-h)b(t-1)}{ut}-\frac{2Ch}{c}.
$$
It has nonzero linear Laurent coefficient $-b$, so for each
fixed $t'$ the equality with a primed root holds for at most
two nonzero values of $t$ modulo $\ell$. Roots within one row
cannot coincide, since $\ell$ exceeds the number of shifts.
Thus the fraction of pairs yielding any of the slope or root
exceptions at $\ell$ is $O(B^4/\ell)$.

Failure of the test therefore requires at least
$h=\lceil B^7\rceil$ distinct such primes coprime to $m$.
On a full dyadic box $t\asymp T_1,t'\asymp T_2$ covering the
ranges, count all integers in the two classes modulo $m$.
The CRT moduli are $\le m L^{2h}\le T_{\min}^{1/5}$.
By a union bound the cost of failure in reciprocal weight
on the box is
$$
       \ll \frac{1}{m^2 h!}
              \left(C_2 B^4\sum_{\ell\le L^2,\ \ell\ {\rm prime}}
                                    \ell^{-1}\right)^h
                        \ll m^{-2}\exp(-B^6).
$$
Multiplication by $4m2^k$ and summation over $m\mid D_0$
and $O(L^2)$ boxes prove the required exceptional bound.
In particular even prime factors of $D_0$ outside the test band
cause no large loss.

## 5. Weighted collision bound

On the remaining lines the predecessor roots in the variable $T$
are pairwise distinct by the argument of
[the weighted estimate](chen-tilt.md#4-weighted-pairs-on-the-common-progression).
Here $t\ne t'$ and $t$ exceeds $u,b,c,u',b',c',R_0+1$,
so the denominator of the root at $n-i$ retains the prime $t$.
No predecessor vanishes identically modulo an assignment prime.
Thus expansion of the two weights gives at most one class for
each compatible pair of assignments modulo the product of
their distinct marked primes. This modulus is at most $X^{2/B^7}$
and coprime to every prime through $L^2$. The real window
test is unchanged, and the new parameter length is at least
$X^{\delta/3}$. The sum of the reciprocal moduli times their
assignment weights after normalization is $\le 1+o(1)$ as in
the link, since the determinant product for predecessor roots
still has logarithm $O(B^2L)$. In the unweighted case simply
omit all steps involving the assignments.

For $0\le\lambda=O(Q)$ the
[real window estimate](chen-windows.md#1-a-window-on-one-line)
with the [extended frequency range](chen-variable.md#5-the-real-window-on-the-lines)
therefore gives $L^{-4}\exp(-\lambda+O(\sqrt B))$ relative
to length, including primality of the four affine forms.
Summing (4) with (5) and the bounded reciprocal weights for
the auxiliary primes gives
$$
 \sum\omega(n)\omega(n')\ll
     \frac{XG\mathfrak P^2}{L^4}\,2^{-k}
                  \exp(-\lambda+O(\sqrt B)).                   \tag{6}
$$
Here the sum is over distinct centers of the retained type in
(3) with equal $W$, the congruence of Section 3, and
$|s_{n+1}-s_{n'+1}|\le Xe^{-\lambda}$. All exceptional sums above
are negligible in (6), since $G\mathfrak P^2\ge\exp(-O(B^2))$
and all fixed-factor summations carry the weights in (4).

## 6. Matching

Return to $R=X^{\epsilon_0/s}$ of Section 1. Every prime factor of $n$ and of $(n+1)/2$ is at least $R$.
There are $O(s)$ of them, so uniformly
$$
     W(n)/n=5/4+O(s/R),\qquad a_n/W(n)=2/5+O(s/R).
$$
Consequently every equal-$W$ pair has distance and increment
$O(Xs/R)$. No bins for ratios are necessary.

In the first case take $\mathcal D$ as stated, and in the
second take $\mathcal D=A_* B$ for any fixed $A_*>0$,
choosing $\nu$ with $\zeta(2)\nu^2>2+A_*$. In either case
put $r=R_0+\lceil u/\ln 2\rceil$, $u+w=\mathcal D$.
Use the key
$$
       \left(W(n),P_{n-1}\bmod 2^r,
                \left\lfloor s_{n+1}e^w/X\right\rfloor\right).
$$
Its count is $O(A_0)$ with $A_0=(X/G)2^{r-R_0}e^w$. By (2)
we have $M/(A_0\mathcal H)\to\infty$. Indeed in the first case
the logarithm of this ratio is at least
$(4\pi^3/9-\xi+o(1))Q_1$, and in the second it is at least
$(\zeta(2)\nu^2-2-A_*+o(1))B$.
Cauchy–Schwarz therefore gives $\gg M^2/A_0$ weighted off-diagonal
matches on every subset of mass at least a fixed multiple of $M$.

Take $k=\lfloor r-s-B^{9/10}\rfloor$. The estimate (6)
at $(k,w)$ and $(0,2\mathcal D)$ removes $o(M^2/A_0)$
weight, since $R_0-s\ge3B^{9/10}$. The remaining matches satisfy
$$
 \begin{gathered}
   Xe^{-2\mathcal D}<|\Delta s_1|\le Xe^{-w},
   \qquad s\le 1+v_2(\Delta a_0)\le r-B^{9/10},\\
   M_{-1}>r,\qquad M_0=1+v_2(\Delta a_0),\qquad
   M_1=M_{-1}+2.
 \end{gathered}
$$
This uses $\Delta a_0=(G/2)(C(p-1)-C'(p'-1))$ and
$\Delta P_0=2\Delta P_{-1}+\Delta a_0$. Equal $W$ gives
$\Delta P_1=4\Delta P_{-1}$ and $\Delta s_1=4\Delta s_{-1}$.
A maximal disjoint matching contains $\gg M/\mathcal H=X^{1-o(1)}$
pairs. The [visibility and odd pairing proof](chen-precision.md#4-visibility-and-odd-pairing)
uses intervals of length a large constant times $Xs/R$ here.
There are $X^{o(1)}$ intervals, and the ratio of the two
endpoint error bounds limits the visibility deletions to
$O(\mathcal D+1)$ pairs per interval. This proves the assertions,
including $M_1\ll Xs/R$ and odd pairing at $\gg X/L$
common depths. At each such depth $K$ the two current positions
$n-1-K,v-1-K$ carry $+1,-1$ respectively, with the first
half-totient odd and the second even. This uses the same
positions at all three levels. The bound $X\exp(-\mathcal D)$
on the common normalized endpoint error still grows with $X$.

## 7. Why the saving is still below a fixed power

There is an upper bound for the harmonic sum that imposes no
smallness restriction on $\ln c$ relative to the number of
slots. For $G\le X$ and $1\le s\le L$, put
$$
      H_s(G)=\sum_{c\le X,\ G\mid\varphi(c),\ v_2(\varphi(c))\le s}
                              \frac1c .
$$
For $r=s+2$,
$$
       H_s(G)\le\frac{\tau_r(G)}G\exp(O(r\ln B)).              \tag{7}
$$
To see this write $c=T\prod_{i=1}^t p_i$ with increasing
distinct primes, so $t\le s+1$ even allowing two and
$\varphi(c)=T\prod_i(p_i-1)$. Distribute $G$ among these
factors as in [the divisor upper bound](chen-divisors.md#6-a-matching-upper-bound-for-a-common-divisor).
For $g_0\mid T$ the harmonic sum in $T$ is $\ll L/g_0$.
To remove this extra $L$ factor when $s$ is small, keep the
restriction that $T$ is supported on the $p_i$. Then $g_0$
is also supported there, and
$$
       \sum_{T:\ g_0\mid T,\ P(T)\subseteq\{p_i\}}\frac1T
          \le\frac1{g_0}\prod_i(1-1/p_i)^{-1}
          \ll\frac B{g_0}
$$
by Mertens, where $P(T)$ denotes the set of prime factors.
The product is largest on the first $t$ primes.
For any other allocated divisor $g$,
$$
       \sum_{p\le X,\ p\equiv1\bmod g}\frac1p\ll B/\varphi(g).
$$
Indeed on $(g,2g]$ use at most one candidate and on
$(2^j g,2^{j+1}g]$, $j\ge1$, use Brun–Titchmarsh,
costing $O(1/(j\varphi(g)))$ per interval. Since
$g/\varphi(g)\ll B$, dropping distinctness and the ordering
of the $p_i$ now proves (7), including the sum over $t$.

In particular
$$
    \ln(G H_s(G)^2)\le
       (\zeta(2)+o(1))\frac{s^2}{2\ln s}+O(s\ln B)
                    \qquad (s\to\infty)
$$
by the same positive-increment calculation as in the link.
For a surplus of $GH_s(G)^2/L^2$ over one this requires
$s\ge (\sqrt{2/\zeta(2)}-o(1))\sqrt{B\ln B}$. Thus the
second choice of the number of slots is of the minimum order
for this harmonic count.

There is a stronger restriction on a power saving. Suppose
$G\le X^\delta$ with fixed $0<\delta\le1$ and
$GH_s(G)^2\ge X^\rho$ for fixed $0<\rho<\delta$. Then
$$
                 s\ge L^{(1+\rho/\delta)/2-o(1)}.               \tag{8}
$$
Indeed along any subsequence with $\ln s/B\to\alpha<1$,
take $\alpha<\theta<1$. At a prime $p$ each successive
factor in $\tau_r(G)/G^\theta$ is at most $r/p^\theta$, so
primes above $r^{1/\theta}$ cannot help. Bound the contribution
at each smaller prime by the full series $(1-p^{-\theta})^{-r}$.
Thus
$$
       \ln \tau_r(G)\le \theta\ln G+
            O_\theta\left(r\sum_{n\le r^{1/\theta}}n^{-\theta}\right)
               =\theta\ln G+o(L).
$$
Equation (7) implies $\rho\le\delta\max(0,2\theta-1)$.
Letting $\theta$ decrease to $\alpha$ proves (8).

For comparison, certifying $2^s\mid P_{n-1}$ by prime marks on
$n-i$ with $v_2(\varphi(n-i))\ge s+2-i$ at every $1\le i\le s$
requires a very large modulus if one uses only the marked primes
to certify those valuations. For distinct marks $p>s$ at each
slot, each such prime can mark only one of the slots, and
$v_2(p-1)\ln 2\le\ln p$. Even after allowing $O(B)$ unmarked
bits per slot, the product of the prime marks must therefore
have logarithm at least $(\ln 2)s^2/2-O(sB)$. Under (8) this
exceeds any constant multiple of $L$. This rules out a direct
extension with progression moduli of polynomial size and this
common-divisor count. It does not bound cancellations between
different slots of the entering prefix.
