# Real row twists chosen after a record of positive logarithmic budget

At one complete input of the original odd pairing we strengthen
[Twisted Slots](paired-intact-twisted-slots.md) and
[Prime Area](paired-intact-prime-area.md) to a fixed positive
fraction of $\ln X$ in the logarithmic record budget. The largest
tested prime is still subpower. In particular we can use the full
[Slot Rank](paired-intact-slot-rank.md) record with $J=c\sqrt m$
even when a real linear phase is chosen after seeing that record.

Expanding all tests and then using a power saving would spend a
fixed power against an arbitrarily small one. Instead we first
fix the positive hits, approximate the remaining misses relatively
and keep the approximating polynomial inside Cauchy. For a giant
prime a matrix estimate on residue classes and rational
frequencies replaces the absolute sum of coefficients.

## 1. Statement

Use [Odd Numerators §1](paired-intact-odd-numerators.md#1-statement),
including either stride $d_0=4p_*\Pi$ or $4\Pi$.
Thus $h=.1/\ln2$, $d_0=X^{h+o(1)}$, $m=1+\lfloor\log_2 X\rfloor$,
and $r$ is uniform on any $N=\lfloor X^{.8}\rfloor$ consecutive
rows with
$$
 \begin{gathered}
 z=z_*+d_0r=gW\in[X,5X],\quad g=(z_*,d_0),\quad G=\log_X g,
 \quad H=d_0/g,\quad W=x+Hr,\quad \tau=d_0N/X,\\
 V(z)=CW-\chi_P(g)-\varphi(z),\qquad C=g F_P(g).
 \end{gathered}
$$
Write $p\ge s$ for the two largest prime factors of $W$ with
multiplicities, using one for missing entries. Put $\eta=10^{-9}$
and take the event
$$
 \mathcal E=\{p>X^{.2+\eta}/g\}
       \ \cup\ \{p\le X^{.2}/g,\ ps\ge(X/g)^{.352}\}.
$$
By [Prime Area (10)](paired-intact-prime-area.md#8-counting-the-remaining-rows)
and summing $1/p+1/N$ over the extra strip,
$$
       \Pr(\mathcal E^c)\le.000108912+
                  \ln(1+\eta/.055)+o(1)<.000109+o(1).
$$

Fix $0<\zeta<.04$. The record $\mathcal R$ specifies $r\bmod D_0$
and, at each prime $q\le Y$, the full valuations of up to $h_q$
integer affine forms of $r$, with $v_q(0)=\infty$. Require
$$
  P^+(D_0)\le Y,\qquad \ln(2Y)=o(m),\qquad
  \ln(2D_0)+\sum_{q\le Y}h_q\frac{\ln q}q\le c_0\ln X .          \tag{1}
$$
The choices of tests and moduli must precede the row draw.
For each record value $a$ allow a function on all the initial rows
$$
 B_a(r)=\sum_\nu c_{a,\nu} e(\beta_{a,\nu}r),\qquad
 |B_a(r)|\le1,\qquad \sum_\nu |c_{a,\nu}|\le X^{o(1)},
$$
with arbitrary real frequencies and uniform coefficient bound.

**Theorem.** For sufficiently small fixed $c_0=c_0(\zeta)>0$,
each interval $I$ and $T=V$ or $\varphi$, uniformly
$$
     \mathbb E_r\mathbf1_I\mathbf1_{\mathcal E}
                 B_{\mathcal R}(r)e(lT(z)/2^j)=o(1) .          \tag{2}
$$
Here $e(t)=\exp(2\pi i t)$, $l\ne0$ is integral, and either
$$
 \begin{aligned}
 &.04m\le j\le .941m,\quad |l|\le X^{.4-h-\zeta},
                                  \quad j-v_2(l)\ge\zeta m,
       \qquad\text{or}\\
 &\zeta m\le j-v_2(l)\le (.6+G-\zeta)m .
 \end{aligned}
$$
Thus for the whole input
$$
 \mathbb E\sup_{\beta\in\mathbb R}
     \left|\mathbb E_r[\mathbf1_I e(l T(z)/2^j+\beta r)
                              \mid\mathcal R]\right|
                                   \le.000109+o(1),
$$
by choosing one twist and a unit phase per record. The full
Slot Rank record fits (1) for $J=\lfloor c\sqrt m\rfloor$
with sufficiently small fixed $c$ by Mertens. Capped
valuations are functions of the full ones. As in Twisted
Slots §8 this proves the same one-slot deletion inequality
there with $.000109$ in place of $\mathcal D(5)$ for these
records. The intact comparison remains open.

It suffices to treat $V$, since $V+\varphi$ is affine on
the rows. Put
$$
 \rho=\min(10^{-12},10^{-6}\zeta),\quad
 \sigma=\rho/10,\quad R=X^\sigma,\quad
 \lambda=\sigma/1000,\quad \Lambda_0=1000\rho .
$$

## 2. Fixing positive hits

At each prime remove the forced levels as in
[Slot Rank §6](paired-intact-slot-rank.md#6-truncating-the-record-at-odd-primes),
so that each further depth $v$ asks for one row class modulo
$q^v$ or is impossible. Ignore constant tests. For primes through
$m/\sqrt{\ln m}$ truncate these depths to
$\lceil6\ln m/\ln q\rceil$ and specify the full row residue to
that depth. This costs $o(m)$ in log modulus by prime counting.
The loss for reaching a cap is $o(1)$ on the initial rows
since $\sum h_q=O(m^2)$ here. At larger primes keep only
the first reduced level, at loss
$$
       \ll \sum_{q>m/\sqrt{\ln m}}h_q/q^2+\sum h_q/N
                       \ll 1/\sqrt{\ln m}+o(1)
$$
by (1). Merge duplicate hit classes at each such prime.
Write $v_q$ for the number of distinct classes and
$a_q=v_q/q$. For $a_q>1/10$ specify the full residue.
This costs at most $10c_0\ln X$ in log modulus.

Combine these moduli with $D_0$ by taking the least common
multiple, denoted $D_1\le X^{\lambda/3}$ if $c_0$ is small
enough. Among the remaining primes, excluding those dividing
$D_1$, specify the set of hits and the class at each hit.
A pattern consists of this information and the residue modulo
$D_1$. It fixes a class $r_0$ modulo $D$, the product of $D_1$
with the hit primes. All other remaining primes must miss.

We may require $D\le X^\lambda$ at loss $o(1)$.
Put $b=1/\ln(2Y)$ and expand
$\prod_q(1+(q^b-1)I_q)$ with $I_q$ the hit indicator,
keeping only terms whose squarefree product is $\le X^\lambda$.
On $D>X^\lambda$ a subproduct of hit primes first exceeds
$X^{\lambda/2}$ before that truncation. Thus the retained
positive sum is at least $X^{b\lambda/2}$ by including all
its divisors. Its independent-coordinate mean is at most
$\exp(2bc_0\ln X)$ since $q^b-1\le2b\ln q$. Rounding costs
at most
$$
             \frac{X^\lambda}N\prod_q(1+2a_q)=o(1),
$$
by counting residue choices and using $\sum a_q=o(m)$
from (1) above the small cutoff. This proves the assertion
since $b\ln X\to\infty$.

Let $\mathcal Q$ be the required miss primes of a pattern,
$\mathfrak m=\prod_{q\in\mathcal Q}q$ and
$P_*=\prod_{q\in\mathcal Q}(1-a_q)\ge X^{-o(1)}$.
Independence on the full product space gives
$$
                    \sum\frac{P_*}{D}\le1,\qquad
                    \sum\frac1D\le X^{o(1)}                   \tag{3}
$$
over the patterns. The truncated record is fixed at a pattern
on its required misses. Assign zero to unavailable tables.

### The polynomial for misses

Write $r=r_0+Dn$, with $n$ in an interval of
$N'=N/D+O(1)$ terms. Group $\mathcal Q$ by
$w_i/2<\ln q\le w_i$, $w_i=2^{-i}\ln(2Y)$,
$i\ge0$. Write $M_i(n)$ for the number of hits in group
$i$ and $\mu_i=\sum a_q$ there. Choose $L_*\to\infty$
so slowly that $L_*\ln(2Y)=o(m)$ and take an even order
$k_i$ just above $100(\mu_i+i+L_*)$. Use
$$
 G_i(n)=\sum_{j=0}^{k_i}(-1)^j\binom{M_i(n)}j,\qquad
 \mathcal G(n)=\prod_i G_i(n).
$$
The excess over the exact miss indicator in one block is
nonnegative and at most $\binom{M_i}{k_i}\le2^{-k_i}3^{M_i}$.
In any independent model with hit probabilities at most
$2a_q$ the latter has $L^2$ norm at most
$2^{-k_i}\exp(8\mu_i)$. The miss probability in that block
is at least $\exp(-3\mu_i)$. In particular
$$
                      \mathbb E\mathcal G^2\le1+o(1)          \tag{4}
$$
under all these models. For independent uniform classes
the mean of $\sum_i\binom{M_i}{k_i}\prod_{j\ne i}G_j$,
a positive upper bound on the total excess, is $o(P_*)$.

All these polynomials, including the square and error majorant,
expand into at most $R$ signed class indicators, of moduli at
most $R$ supported on $\mathcal Q$. Indeed per nonempty group
one chooses at most $2k_i$ primes with repetitions and a
class at each. The total logarithmic cost is
$$
     O\left(\sum_i k_i w_i\right)
       \ll c_0\ln X+(1+L_*)\ln(2Y).
$$
Take $c_0$ sufficiently small. The class expansions give
rounding cost $O(R)$ on integer intervals and additive Fourier
coefficient sum at most $R$ for $\mathcal G$, with denominators
$\le R$ dividing $\mathfrak m$.

Thus replacing the required miss indicator by $\mathcal G$
costs $o(N'P_*)+O(R)$ on the pattern rows, even with any
other bounded row restrictions and the unexpanded $B_a$.
Sum these errors by (3). Now expand $B_a$. It suffices by (3)
to save a fixed power against $N'$ at each pattern and arbitrary
real additive twist $\beta$ on $n$, after a selection of the
original rows with arbitrarily small fixed loss. The power
may depend on that loss.

## 3. Lift and selection

In a pattern put
$$
 g'=(z_*+d_0r_0,d_0D)=gd,\quad d\mid D,\qquad
 W'=W/d=x'+H'n,\quad H'=HD/d,\quad \tau'=g'H'N'/X\sim\tau .
$$
Here $(x',H')=1$, $g'H'=X^{h+o(1)}D$, and all primes of
$d_0D$ are $X^{o(1)}$. Put $C'=g'F_P(g')$.

For $p>X^{.2+\eta}/g$ let $c=W/p$. In the second part
of $\mathcal E$ take $c=W/(ps)$. Make the cofactor selection
of [Twisted Slots §2](paired-intact-twisted-slots.md#2-selection-and-reduction-to-a-power-saving)
on the original rows before the approximation of §2, with
$\epsilon=\delta^3<\rho/100$, $\delta<10^{-4}$ and
$\gamma=\epsilon^4$. Require $p>P^+(c)$ or $p>s>P^+(c)$
respectively. There is no extra prime band exclusion.
Specifically require all primes of $W$ above $X^{\gamma^2}/2$
simple, the part of $c$ through $X^\epsilon$ at most
$X^{\delta/10}$ and simple marks in each band
$$
 q\in[X^{\epsilon^2},X^{\epsilon/3}],\qquad
 q_0\in[X^{\gamma^2},X^{\gamma/3}].
$$
Keep the divisor, prime-count and valuation restrictions on
$c$ there as well. The proof there gives loss
$o_{\epsilon\downarrow0}(1)+o_X(1)$ on original rows.
Both bands have divergent reciprocal mass as $\epsilon$
decreases. Neither includes any removed prime $p$ or $s$.

Then $u=c/d$ is integral and both marks survive. For $a\mid u$
the integer label
$$
                   y(a)=\varphi(g'a)/\varphi(g')
$$
has $v_2(y(a))=o(m)$ and at most $X^{o(1)}$ preimages under
these restrictions. Indeed multiply it by $\varphi(gd)/\varphi(g)$
and use the corresponding statements in Twisted Slots §2
for $da\mid c$. Likewise $v_2(\varphi(g'))=o(m)$, while
$v_2(H')\le\lambda m+o(m)$. The constraints above are on $u$
apart from the interval and order restrictions on $p,s$.

At fixed $u$ put $w=p$ or $ps$ respectively. It must lie in a
single class $w=w_0+H'v$, and $n=n_0+uv$. Before replacing
the miss indicator discard any $u$ forcing a hit at any prime
of $\mathcal Q$ dividing $u$, an exact operation. Thus on
the progression in $v$ all constant coordinates are misses.
By (4) and rounding, on every interval of length $O(K)$ for
$K\ge R$ we have
$$
              \sum_v |\mathcal G(n_0+uv)|^2\ll K .            \tag{5}
$$

For the second harmonic range of §1 cancel all powers of two
in the numerator and reduce it modulo the denominator. Keep
the original numerator in the first range. In either case put
$Q=2^j$ with these conventions, $J=\log_X Q$ and
$\omega=\log_X|l|$. Put
$$
           F(u)=l H'(C'u-\varphi(g'u))/Q+\beta u .
$$

## 4. Two long factors and the two-prime case

In a sequence contradicting a power saving fix a dyad
$u\asymp A$ with normalized magnitude $X^{-o(1)}$.
Take first $p>X^{.2+\eta}/g$ and $u\ge X^{.201}/g'$.
Here $w=p$, $p\asymp P_1\asymp X/(g'A)$ and
$$
   T=N'/A\gg X^{\eta-\lambda},\quad
   L=A\tau'/H'\gg X^{.001-\lambda},\qquad A\ll X^{.8-\eta}.
$$
Partition $u$ into cells of one residue modulo $H'$ and
width $\tau'$ in $\ln u$. In one cell $p$ lies in one unit
class modulo $H'$ and in an enclosing interval containing
$O(T)$ terms of the class. The phase has frequency $F(u)$
in the progression parameter $v$, up to a constant, since
$V(z)=C'up-\chi_P(g')-\varphi(g'u)(p-1)$.

Use Cauchy in $p$ and enlarge the square to all integers
in the class and interval as in
[Late Factors §2](paired-intact-late-factors.md#2-prime-progression-and-the-record).
For a pair $u,u'$ in one cell the weight is the product of
two polynomials in $v$ as in (5). It costs $O(T)$ by Cauchy.
Its absolute Fourier cost and denominators are at most
$R^2<X^\rho$, so the geometric sum is $O(TX^{-\rho})$ unless
$$
       \|b_0(F(u)-F(u'))\|\le X^{4\rho}/T,
                   \qquad 1\le b_0\le X^{2\rho}.             \tag{6}
$$
There are $O(AL)$ candidate pairs. The normalization in the
square is $(H'/\tau')T\cdot ALT\asymp (N')^2$, so at least
$AL X^{-o(1)}$ pairs satisfy (6).

### Prime Area with the remaining record polynomial

Consider the second event in $\mathcal E$, so $W'=ups$.
In this subsection write $b=u$, $B$ for its dyadic scale
and $A$ instead for that of $p$. We prove the same (6)
with $T\asymp N'/B$, allowing $|\ln b-\ln b'|\ll\tau'$
and always $b\equiv b'\bmod H'$.

Use [Prime Area §§2–6](paired-intact-prime-area.md#2-a-common-selection-and-the-two-prime-sum).
We give the changes with its notation, avoiding conflicts by
writing $d_p=.2-\log_X g-\log_X A$ in place of its $d$,
$R_A=LS$ in place of $R$, and $h_0$ in place of its
primitive direction $h$. Relabel $H,\tau,N$ as $H',\tau',N'$.
Keep the original $G_g=\log_X g$ for the upper cut on $p$
and lower cut on $ps$. With $p\asymp A,s\asymp S,b\asymp B$
the useful sizes are
$$
 \begin{aligned}
  &G_g<.02913,\quad 0\le d_p\le .024-.824G_g+o(1),
        \quad S\gg X^{.152+.648G_g+d_p},\\
  &B A S\asymp X/g',\quad
    X^{.6}/g'\ll B\ll X^{.648},\quad L_B=\tau'B/H'\gg X^{.4-\lambda},\\
  &X^{-d_p-\lambda}\ll L=\tau' A/H'\ll X^{-d_p},
        \qquad R_A=LS\gg X^{.152-\lambda},\qquad BR_A\asymp N'.
 \end{aligned}
$$
Write $H'=E_0 H_f$, where $E_0$ is the full part on
repeated prime factors together with the full two-part.
Since $H$ is squarefree outside 2 with $v_2(H)\le3$,
$$
       E_0\le8D^2,\qquad
       X^{h-G_g-2\lambda+o(1)}\le H_f\le X^{h+\lambda+o(1)}.
$$
In particular $H_f$ is odd and squarefree.

Suppose a selected dyad has normalized magnitude
$\Delta=X^{-o(1)}$ on the $N'$ rows.
Round $\beta$ to the grid there, now with $\mathcal G$ in the
summand, by its mean square. With $Z=m^{10}\Delta^{-10}$,
use a grid of lengths $\tau'A/Z$ and
$$
                     V_1=\tau'S/(Z E_0).
$$
Removing boundary rectangles still costs $o(\Delta)$,
by Cauchy against the mean square and the same row counts
as in Prime Area §2. In the count using $1/(ps)+1/N'$
the primes are units modulo $H'$.
There are $O(Z)$ possible rectangles per $s$-interval at
fixed pair $b,b'$, since the $p$-length is unchanged.

Apply Cauchy as there and enlarge the nonnegative square
to integer pairs $p,s$. For fixed $b,b'$ the inner sum
has the weight
$$
                \mathcal G((bps-x')/H')\,\mathcal G((b'ps-x')/H').
$$
It is still bounded in absolute value by $R_A X^{o(1)}$,
including when the absolute values are taken separately
on each rectangle. Indeed $ps=w_0+H'v$ in a common
progression of $O(R_A)$ terms, with multiplicities
$X^{o(1)}$ by the divisor bound. At either $b$ or $b'$
the row argument is an integral affine function of $v$
with that slope. Its polynomial has second moment $O(1)$
averaged over the enclosing interval of length $\asymp R_A$,
by (5). Use Cauchy. Thus as in Prime Area (5) at least
$BL_B X^{-o(1)}$ pairs yield a sum of absolute rectangle
contributions $\ge R_A X^{-o(1)}$.

For each such pair expand both polynomials, of combined
absolute Fourier cost $R^2=X^{2\sigma}$. One choice of
frequencies $t,t'$ with denominators $\le R$ yields
at least $R_A X^{-2\sigma-o(1)}$ in this rectangle bound
for the unweighted sums of Prime Area (4) with
$$
           \theta=F(b)-F(b')+tb-t'b',
      \qquad \gamma_1=l(\varphi(g'b)-\varphi(g'b'))/Q ,
$$
where $F$ is the function from §3 above. Both parameters
still have polynomial height.

### The larger modulus in the strip

Invert the progression modulo $H'$ as in Prime Area §4.
Keep its individual geometric bound $O(\min(L,1/K))$.
Make its basis construction using
$$
    K_1=\min(K,H_f/V_1),\qquad
    r_1=\min(d_p,\log_X K_1).
$$
In fact $H_f/V_1=H'Z/(\tau'S)\ge1/L$, and
$V_1\ge X^{.09626+d_p}$ since
$.152+h-.2-2\lambda>.09626$.
Thus $V_1>H_f/V_1$, as needed.

After splitting the rational exponential and unit restriction
by CRT modulo $H'$ the $E_0$ part is a bounded periodic
function in both lattice variables. Expand it in additive
characters at absolute cost $\le E_0^2\ll X^{4\lambda}$.
The $H_f$ part is a unit coefficient times the same
reciprocal fraction modulo $H_f$ in the exponential,
with its unit condition. All remaining twists are linear.
The box and line estimates of Prime Area §§3–5 now apply
with modulus $H_f$. In particular $UV=V_1 K_1\le H_f$,
$H_f^{1/3}\le X^{.04809}$, and in the elongated case the
corresponding lower bound for the modulus after removing
primes dividing $h_0$ is
$X^{2(h-G_g-2\lambda)/3+r_1+o(1)}$, so
$$
      2(h-G_g-2\lambda)/3-3r_1-.00006>.02411 .
$$
Thus the same good-line cutoff $X^{.02405}$ on the gcd
with $H_f$, and the saving $X^{-r_1-.00001}$ before the
extra Fourier cost, hold. Summing the good estimates as
in Prime Area §6 incurs at most another $O(X^\lambda)$
in $\min(LK,1)X^{-r_1}\ll L X^\lambda$ by the size bounds above.
These terms are negligible compared with
$R_A X^{-2\sigma-o(1)}$.

For the bad lines use absolute values pointwise with the
original full modulus, without expanding its $E_0$ part.
The bad count by divisors now uses $H_f$ and is unchanged.
Consequently Prime Area (8) holds with
$$
          D_*=h_0 K_1+|h_0\theta-m_0|S .
$$
The term $X^{-.02405}$ is negligible since
$L\gg X^{-.024-\lambda}$. Some width gives
$D_*\le X^{2\sigma+o(1)}\min(K,1/L)$,
so $h_0\le X^{3\sigma}$ and
$\|h_0\theta\|\le X^{3\sigma}/R_A$.
Clearing the two denominators gives
$$
     \|b_0(F(b)-F(b'))\|\le X^{5\sigma}/R_A,
                       \qquad 1\le b_0\le X^{5\sigma}.
$$
This implies (6) since $5\sigma<\rho$. The multiplier may
vary with the pair in both branches.


## 5. Removing the real twist and a composite factor

Restore $A$ as the dyadic scale of $u$ in both branches,
$L=A\tau'/H'$ and $T=N'/A$. In either branch the powers
$X^{5\sigma}$ or $R^2$ used in deriving (6) have slack
so the stated exponents apply with this $T$. In each cell
of first coordinates $u$ choose one maximizing partner $u'$.
There are $O(L)$ possible partners across that cell, even
allowing the wider log interval in the second case. We
retain $A X^{-o(1)}$ first coordinates satisfying (6)
with a common target $F(u')$ in each cell.

Write $u=qn$ by assigning a first mark $q$ and keep one
dyad $q\asymp R_1$ retaining that lower bound. Put
$U_0=A/R_1$ and $L_0=\tau'U_0/H'\gg X^{.0009}$.
For each $q$ group $n$ in cells as before, refining by the
at most two target cells containing $qn$. Cauchy over
$O(R_1 H'/\tau')$ groups gives $U_0 L_0 R_1 X^{-o(1)}$
triples $n,n',q$ in common groups. Since $R_1$ grows at
least as a fixed power, at least $U_0 L_0 X^{-o(1)}$ pairs
$n,n'$ admit two distinct common primes $q,q'$.

Set $\alpha=|l|H'\varphi(g')/Q$.
For such a pair $F(qn)-F(qn')$ is $q(F(n)-F(n'))$
plus $(\operatorname{sgn}l)\alpha(y(n)-y(n'))$.
Cross multiplying (6) at $qn,qn'$ and subtracting
eliminates their target with a multiplier $\le X^{4\rho}$
and tolerance $2X^{6\rho}/T$. Do this also at $q'$
and cross multiply again, now also by the opposite prime.
This eliminates $F(n)-F(n')$ and gives
$$
    \|b_0\alpha(y(n)-y(n'))\|\le \Delta_0,\qquad
       1\le b_0\le X^{9\rho},\qquad
       \Delta_0=X^{11\rho}/T\ll U_0 X^{-.8+12\rho}.            \tag{7}
$$
The new multiplier contains $|q-q'|$.

We now derive the following estimates at some scale $U$.
There are at least $UL X^{-o(1)}$ pairs $a,a'\asymp U$
in the same cell with $L=\tau'U/H'$, satisfying
$$
 \begin{aligned}
   &U\ll X^{.54},\qquad L\gg X^{.0009},\\
   &\|b_1\alpha(y(a)-y(a'))\|\le U X^{-.8+\Lambda_0},
                 \qquad 1\le b_1\le X^{\Lambda_0}.
 \end{aligned} \tag{8}
$$
Both $a,a'$ are divisors of selected cofactors $u$,
each still containing a second mark. For $U_0\le X^{.54}$
simply take (7).

For $U_0>X^{.54}$ select one maximizing $n'$ per cell in
(7). This gives a set of $U_0 X^{-o(1)}$ first coordinates
$n$, with one common target $y(n')$ per cell. Factor each
such $n=a v$ as follows. For $a$ keep the full part of $n$
on primes $\le X^\epsilon$, then append larger primes in
descending order through the first crossing of $X^{.24}$.
The small part is $\le X^{.001}$, and the largest prime
is $\ll X^{.46}$ since $A\ge U_0>X^{.54}$.
Thus $X^{.24}\le a\ll X^{.48}$.
Indeed if the first appended prime does not give a crossing,
all further primes are below $X^{.24}$. We have
$(v,g'a)=1$, $y(n)=y(a)\varphi(v)$, and $q_0$ stayed in $a$.
Pigeonhole a dyad $v\asymp B\gg X^{.06}$ and take
$U=U_0/B$, so the size conditions of (8) hold.

For each $v$ group $a$ in cells as above and refine each
by the at most two possible target cells of $av$.
Cauchy over $O(BH'/\tau')$ groups, using
$U_0 X^{-o(1)}$ retained elements, gives
$UL B X^{-o(1)}$ triples $(a,a',v)$ in common groups.
Subtract the successful inequalities (7) after cross
multiplication, giving
$$
 \|b_2\alpha(y(a)-y(a'))\varphi(v)\|
           \le 2X^{9\rho}\Delta_0,\qquad 1\le b_2\le X^{18\rho}.
$$
At least $UL X^{-o(1)}$ pairs occur with $B X^{-o(1)}$
values of $v$. For each such pair one multiplier $b_2$
allows at least $B X^{-19\rho}$ distinct integer values
of $\varphi(v)$ by the preimage bound. Use the quantitative
inverse lemma below, there
with $R=X^\rho$, $a=19$, since
$B\gg X^{.06}$ and
$2X^{9\rho}\Delta_0\ll X^{-\eta+21\rho}$.
We obtain (8), as the new multiplier is at most
$X^{38\rho}$ and the error at most
$2X^{49\rho}\Delta_0/B\ll U X^{-.8+61\rho}$.
In particular this final step does not lose any fixed power
in the number of pairs.


**Quantitative inverse lemma.** If
$\|w n+b\|\le e_0$ on at least $L R^{-a}$ integers
$|n|\ll L$, where $a\ge1$ is fixed, $R\to\infty$,
$L\ge R^{2a+3}$ and $0<e_0\le R^{-a-3}$,
then some $1\le d\le R^{a+1}$ satisfies
$$
                 \|dw\|\le R^{2a+2}e_0/L.                     \tag{9}
$$
Take a positive difference $d\ll R^a$ between two solutions,
so $\theta=\|dw\|\le2e_0$. If $\theta>0$ count on each
progression modulo $d$ by successive levels, getting at most
$O((d+L\theta)(1+e_0/\theta))$ solutions in total.
All terms but $de_0/\theta$ are $o(LR^{-a})$, proving (9).
For $\theta=0$ it is immediate.

## 6. Counting the final pairs

Let $Q_1$ be the reduced denominator of $\alpha$,
so $Q_1\ge X^{\zeta-\lambda-o(1)}$ by §3.
If $X^{.23}\le Q_1\le X^{.6+G-\zeta/2}$, fix $a'$ and $b_1$
in (8). The denominator $Q_2$ of $b_1\alpha$ is at least
$X^{.23-\Lambda_0}$. Count integer labels $y\ll U$
by periods as in Twisted Slots §5 and divide by $L$.
With $E=U X^{-.8+\Lambda_0}$ the four costs are
$$
      O\left(L^{-1}+X^{.2-G+\lambda+o(1)}
                    (Q_2^{-1}+E+EQ_2/U)\right).
$$
This is $O(X^{-.0008}+X^{-\zeta/2+2\lambda+2\Lambda_0+o(1)})$,
leaving a power after multiplying by $X^{\Lambda_0}$ and the
preimage bound. For $Q_1>X^{.6+G-\zeta/2}$ we are in the
first harmonic range of §1 and
$1/\alpha\ge X^{.2+G+\zeta/2-\lambda-o(1)}$. If
$1/\alpha\le X^{.6+G-\zeta/2}$ the same proof works using
$1/(b_1\alpha)$ in place of $Q_2$ and counting integer levels.

For still larger $1/\alpha$ there is no wrap in (8).
Thus as in Twisted Slots §5,
$$
 \left|\frac{y(a)}a-\frac{y(a')}{a'}\right|
     \ll \tau'+E/(U\alpha)\ll X^{-.003},
$$
using $J-\omega\le .941+o(1)$ and
$H'\varphi(g')\ge X^{h-o(1)}$.
Use the small-part count there at the reserved mark $q_0$.
The product of the distinct primes in $a$ up to $X^\gamma$
outside $g'$ has size at most $X^{\delta/10}$, so fits
inside $L$ and is prime to $H'$. Removing $q_0$ from
that product leaves a factor which determines $q_0$ by ratio
spacing, and summing its reciprocal gives the upper bound
$O(Lm X^{-\gamma^2})$ at fixed $a'$. Here there is no union
over $b_1$.

When $Q_1<X^{.23}$ we have $EQ_1=o(1)$,
so $Q_1\mid b_1(y(a)-y(a'))$. Hence
$2^{\lfloor\zeta m/2\rfloor}\mid y(a)-y(a')$
independently of $b_1$.
Apply [Twisted Slots §5](paired-intact-twisted-slots.md#5-counting-the-remaining-pairs)
for short denominators with $g',H',y$.
The valuation and preimage bounds are in §3, the
second mark remains and $L\gg X^{.0009}$, so the cofactor
length in the hybrid mean square is sufficient. The
orthogonality step uses only $H'/\varphi(H')=X^{o(1)}$
and the second-mark dyad $P_0\le X^{\gamma/3}$ with
$L/P_0$ still a positive power. Low conductors of the
dyadic character still save a power by their proportion.
We give the needed high-conductor estimate to accommodate
all prime powers of $H'$.

### A mixed character sum

For $P_0\gg X^{\gamma^2}$, $1\le b=o(m)$,
$|t|\le1/\tau'$, any $\chi\bmod H'$ and any dyadic
character $\psi$ of conductor $2^{J_*}\ge X^\kappa$
for fixed $\kappa>0$, $J_*\le m$, we need
$$
 \sum_{\substack{p\in\mathcal I\\v_2(p-1)=b}}
   \chi(p)\psi((p-1)/2^b)e(t\ln p)\ll P_0 X^{-c}
$$
over integers in a subinterval of $[P_0,2P_0]$.
Write $p=p_0+2^{b+1}n$ in this class. Put
$0<\theta<\min(\kappa/100,\gamma^2/10,.001)$.
Let $2^I$ be the conductor of the dyadic part of $\chi$.
Choose a fixed order from $s=\lceil10^4/\theta\rceil$
and $s+1$ so that
$$
        E=\max(I-(s+1)(b+1),\ J_*-(s+1))
$$
is attained uniquely, relabeling the chosen order as $s$.
This is possible as $b>0$.
Write the odd part of $H'$ as $M_1 M_2$ with $M_2$ the
product of all full powers $\ell^k>X^{\theta/100}$.
There are at most $100/\theta$ of them and their radical
$L_2$ has size $X^{o(1)}$. Group the remaining prime powers
into $s$ coprime periods $d_i\le X^{\theta/20}$ by greedy
packing, allowing periods one. Set
$$
 \begin{aligned}
  D_*&=\prod_{\ell^k\parallel M_2}\ell^{\lceil k/s\rceil}
                    \le X^{1/s} L_2,\qquad
  a=\lfloor(E-\theta m/4)/s\rfloor,\\
  h_i&=2^a D_* d_i v_i,\qquad
              1\le v_i\le Z=\lfloor X^{\theta/10}\rfloor .
 \end{aligned}
$$
Here $a\gg_{\kappa,\theta}m$ and $h_i\ll X^{\theta/5}$.

Apply the repeated differencing inequality of
[Activation §6](paired-intact-activation.md#6-a-character-sum-on-a-short-interval)
in $n$, removing each bounded periodic factor at $d_i$
before its Cauchy square since all those translates agree.
The $2^s$ power of the sum normalized by $P_0$ is
$O_s(1/Z)$ plus $O_s(1)$ times the mean absolute final
sum normalized by $P_0$. The remaining real phase has
total variation $O_s(X^{1+o(1)}\prod_i(h_i/P_0))=o(1)$
by repeated integration of the log derivatives, so use
partial summation.

At any $\ell\mid M_2$ nonunits remain nonunits.
At units the $s$-fold multiplicative difference of $p$ is
$1\bmod\ell^k$. Indeed in the product
$$
 \prod_{S\subseteq\{1,\ldots,s\}}
   \left(1+\frac{2^{b+1}}p\sum_{i\in S} h_i\right)^{
                                                 (-1)^{s-|S|}}
$$
every nonconstant monomial contains every shift, as setting
any one to zero gives one. Expansion is valid modulo $\ell^k$
since all shifts are multiples of $\ell$, and their product
is divisible by $\ell^k$. Thus only the unit indicator at
$L_2$ remains from the odd part.

Put $E'=E-sa-\sum_i v_2(v_i)-v_2(s!)$. Outside a proportion
$O(X^{-\theta/8+o(1)})$ of shift tuples we have
$E'\ge\theta m/10$, by counting the $O_s(m^s)$ possible
valuation tuples. For these good shifts the dyadic product
has period $2^{E'}$ and negates itself at its half period.
Indeed take one extra translation by either period or
half period in the analogous product of $s+1$ shifts
for each odd affine argument. Its first nonconstant
coefficient, on the product of all shifts, is
$(-1)^s s!$ times the $(s+1)$st power of the ratio of slope to
argument, by expanding the formal logarithm. All higher
terms have strictly larger valuation since all shifts have
valuation tending to infinity. The slope valuations are
$b+1$ and $1$, so the unique dominant character contributes
a sign at the half period by primitivity, and both are
unchanged at the period. With the odd unit indicator
included we can multiply the period by $L_2$ and retain
the sign property. Hence the good final sums cost
$O(L_2 2^{E'})\ll X^{\theta/4+o(1)}$. This proves the
required power saving and completes §6.

## 7. Giant primes and two inverse constraints

It remains to consider $p>X^{.2+\eta}/g$ and
$u<X^{.201}/g'$. Here $p\gg X^{.799}$, so the prime
cutoff and $p>P^+(c)$ are automatic. Fix $u\asymp A$,
put $K=N'/u$, and write $p=p_0+H'v$.
As in [Giant Late §1](paired-intact-giant-late.md#1-statement-and-reduction)
smooth the physical cutoff in $W'=up$ with edges at
relative width $\tau'X^{-.001}$, inside the desired interval,
using the zero cutoff when it is shorter than twice that width.
This saves a power in the
error by (4) on the row interval and Cauchy. Apply Vaughan
at $U_*=\lfloor X^{.261}/g'\rfloor$, replacing the prime
indicator by $\Lambda(p)/\ln p$ without a further unit
restriction. Prime powers cost $O(R\sqrt{X/(g'u)}m)$
per cofactor, negligible against $K\gg X^{.599-\lambda}$.
Keep $\mathcal G(n_0+uv)$ in both types.

At fixed $u$ each Vaughan box costs at most $K X^{o(1)}$
by divisor multiplicity and (5), using Cauchy in $p$.
This avoids a pointwise bound on individual factorizations.
A contribution $N'X^{-o(1)}$ requires $A X^{-o(1)}$
cofactors in one dyad with individual sums at least
$K X^{-o(1)}$ in a common dyadic box of one type.
For each such cofactor we claim, for some $1\le b\le R^{25}$,
$$
     \|bH'F(u)\|\le R^{46}H'/(\tau' K).                       \tag{10}
$$
In Type I we also have $\|b F(u)\|\le R^{46}/K$.

Expand the polynomial in $v$. One frequency $t$ of
denominator at most $R$ gives a sum of size at least
$K R^{-2}$. In Type I take the initial product
$w\asymp L$, $w\le U_*^2$. If $(w,H')>1$ there is no term since $p$ belongs to a unit class.
Otherwise the free integer progression has step $H'$, and partial summation gives a bound
$m^{O(1)}\min(K/L,1/\|w(F(u)+t)\|)$ per product.
Thus at least $L R^{-7}$ values satisfy
$\|w(F(u)+t)\|\le R^8 L/K$. Since $U_*^2/K\ll X^{-.076}$,
apply (9) with $a=7$ for $L\ge R^{17}$. At smaller $L$
one such product suffices. Clearing the denominator of
$t$ gives the stronger Type I claim.

For Type II use [Twisted Slots §6](paired-intact-twisted-slots.md#6-the-giant-prime-range).
Take $p=ab$, with $a,b$ of sizes $A_1,A_2\gg U_*$ and
$T_i=\tau'A_i/H'\gg X^{.061-\lambda}$.
By Cauchy in $a$, pairs $b,b'$ must have $b-b'=H'w$,
$|w|\ll T_2$. For each $w$ there are $O(A_2)$ pairs
and the inner sum costs
$O(\min(T_1,1/\|H'(F(u)+t)w\|))$ by partial summation.
The smooth product cutoffs have bounded variation, and
the reciprocal logarithm separates as there. Since
$K^2\asymp A_1 A_2 T_1 T_2$, at least $T_2 R^{-13}$
integers $w$ satisfy $\|H'(F(u)+t)w\|\le R^{15}/T_1$.
Use (9) with $a=13$ and clear the denominator, using
$T_1 T_2\asymp\tau' K/H'$, to get (10).

### The range before the late Mellin step

Take a common dyad $q\asymp R_1$ for the first mark.
As in §5 at least $B X^{-o(1)}$ values $n=u/q$,
$B=A/R_1$, admit two different primes $q,q'$ with (10).
Use $F(qn)=qF(n)+lH'\varphi(g'n)/Q$.
Cross multiplication as there gives
$$
 \|b_2\alpha_2 y(n)\|\le E_2,\qquad
  1\le b_2\le X^{\Lambda_0},\quad
  \alpha_2=|l|(H')^2\varphi(g')/Q,\quad
  E_2=(A/g')X^{-.6+\Lambda_0}.
$$
Indeed $H'/(\tau'K)\ll (A/g')X^{-.6+2\lambda}$
and $R_1\ll X^{\epsilon/3}$.

For $J\le .6+G-\zeta/2$, if $B<X^{\zeta/4}$ then
$E_2 Q=o(1)$, forcing exact divisibility. This is impossible
by the valuation bounds in §3. For $B\ge X^{\zeta/4}$,
fix $b_2$ and use the period count on the integer labels.
The reduced denominator $Q_2$ of $b_2\alpha_2$ is at least
$X^{\zeta-2\lambda-\Lambda_0-o(1)}$. The count divided by
$B$ is
$$
              O(B^{-1}+Q_2^{-1}+E_2+E_2 Q_2/B),
$$
with $E_2 Q_2/B\ll X^{-\zeta/2+\epsilon+\Lambda_0}$.
The multiplier union and preimage loss fit.

Otherwise we are in the first harmonic range of §1, and
$\alpha_2\ll X^{.4+h-\zeta+2\lambda-.6+\zeta/2+o(1)}
\ll X^{-.05}$. As long as $J-\omega\le .887$,
$$
        E_2/(B\alpha_2)\ll X^{J-\omega-.6-2h+
                         \epsilon+\Lambda_0+o(1)}\ll X^{-.001}.
$$
For $B<X^{.005}$ there is no wrap and this contradicts
$y(n)\gg B/m$. Otherwise use the level count above with
$1/(b_2\alpha_2)$ replacing $Q_2$. This again saves a
power after the union.

## 8. Localized real twist at the giant prime

Suppose $J-\omega>.887$. Pigeonhole $b$ in (10),
retaining at least $A R^{-30}$ cofactors with
$$
          \|b H'\beta u\|\le (A/g')X^{2h-.8869} R^{51}.
$$
Indeed $H'/(\tau'K)\ll (A/g')X^{-.6+2\lambda}$ and
$|l|(H')^2g'/Q\le X^{2h-.887+2\lambda+o(1)}/g'$.
For $A\ge R^{65}$ use (9) with $a=30$.
Otherwise take one $u$. In both cases
$$
      \beta=\frac{a_0}{d_1H'}+\theta,\qquad
      1\le d_1\le R^{91},\quad
      |\theta|\le X^{h-.8869}R^{125}
$$
for integers $a_0,d_1$. Return to the original dyadic box.

Write $D_u=C'u-\varphi(g'u)$ and
$b_u=lH'D_u/Q+\theta u$, so $|b_u|\le X^{-.53}$.
For the $A X^{-o(1)}$ contributing cofactors in Type I,
(10) in its stronger form implies
$\|b(b_u+a_0u/(d_1 H'))\|\le R^{46}/K$.
The rational part has denominator at most
$d_1 H'\le X^{.145}$ so it must be integral.
Hence $K|b_u|\le R^{46}$. But at $u=qn$ with $n$ fixed
the varying part of $K b_u$ is
$$
                    \frac{l H'N'\varphi(g'n)}{Q n q}.
$$
Distinct first marks separate the values by at least
$X^{h+.8-.941-2\epsilon-o(1)}>2R^{46}$, since
$H'N'g'\sim d_0N$. Thus at most one is possible per
$n\ll A X^{-\epsilon^2}$, a contradiction.

### Type II

Write $p=ab$ with the coefficients and sizes of §7.
Separate the reciprocal logarithm as there. Denote the
smooth cutoff by $w(W')$ and take $Z\asymp X/g'$ at
the left endpoint of the full physical interval of $W'$.
For the real phase at $W'=uab$ use
[Giant Late §6](paired-intact-giant-late.md#6-the-mellin-localization-and-the-sparse-real-coefficients)
with
$$
 \lambda_u=2\pi Z\left(\frac{lD_u}{Qu}+\frac{\theta}{H'}\right),
 \quad T=X^{.114},\qquad
 \widehat w_u(v)=\int w(y)\exp(i\lambda_u y/Z)y^{-iv}\frac{dy}y .
$$
The multiplier $e(\theta n)$ contributes also a harmless
constant. We have $|\lambda_u|\ll X^{.11311}$, so
$|\widehat w_u|\ll\tau'$ and (8) there applies outside
$|v-\lambda_u|\le X^{.058}$ with arbitrarily large power
saving in the integrated tail. Indeed
$|\lambda_u|\tau'\ll X^{.0575}$.
The localized range lies in $|v|\le T$. At fixed $v$ at
most $O(A X^{-\epsilon^2})$ cofactors contribute. As in (9)
there fix $u/q$. The extra shift is independent of $u$,
so distinct marks separate the centers by
$\gg X^{1-.941-2\epsilon-o(1)}$.

It remains to handle the rational part and the polynomial.

Write $p=ab$ and split
$$
          a=A_0+H' i,\qquad b=B_0+H' k
$$
with $A_0,B_0$ unit classes modulo $H'$. For each $u$ they
are paired by the permutation $u A_0B_0\equiv x'\bmod H'$.
The row parameter $n=(u a b-x')/H'$ is then a bilinear
integer polynomial in $i,k$. On these two progressions
we need the weight
$$
                \mathcal G(n)e\left(\frac{a_0(uab-x')}{d_1(H')^2}\right).
$$
Remove into the two separate coefficient sequences
the linear characters
$$
    e\left(\frac{a_0 x'\bar A_0 i}{d_1 H'}\right),\qquad
    e\left(\frac{a_0 x'\bar B_0 k}{d_1 H'}\right),
$$
where the bars denote fixed inverses modulo $H'$.
They are independent of $u$ and of the opposite class.
Since $uB_0\equiv x'\bar A_0\bmod H'$ and likewise for
$uA_0$, the remaining exponential is periodic in $i,k$
separately modulo $d_1$.

Expand the remaining kernel on two copies of the cyclic
group of order $d_1\mathfrak m$ in orthonormal additive
characters, using probability counting measure. Each side
has frequencies of denominator at most $d_1 R\le R^{92}$,
since every additive term in $\mathcal G$ has denominator at most
$R$ dividing $\mathfrak m$. By (4) the squared sum of
absolute Fourier coefficients in the sense of
$\sum_{\alpha,\beta'}|c_{\alpha,\beta'}|^2$ is $\le1+o(1)$.
Indeed independent uniform $i,k$ are independent across
prime coordinates in $\mathfrak m$. At $q\mid u$ there
are only constant misses. At $q\mid H'$ the coefficient of
$i$ is a unit modulo $q$ when $q\nmid u$. In the remaining
case a specified residue of $n$ requires a prescribed
product of two uniform residues modulo $q$, with
probability at most $2/q$. This verifies (4).

Thus each matrix of Fourier coefficients has operator
norm bounded by an absolute constant. Joining these matrices
over the class permutation for one $u$ still gives operator
norm $O(1)$ between the two spaces indexed by a unit class
and a frequency. We use counting measure on these indices,
and zero entries on all nonparticipating pairs.
For each Mellin variable $v$ the sum of these operators
over $u\asymp A$, with its Mellin weights and constants,
therefore has norm $O(A X^{-\epsilon^2}\tau')$, by the spacing
of centers above.

For the first factor of dyadic size $A_1$ and coefficients
$c_a$ bounded by powers of $m$, including the removed
linear phase, the evaluation vector has entries
$$
       P_{A_0,\alpha}(v)
       =\sum_{a=A_0+H'i} c_a a^{iv} e(\alpha i).
$$
On $|v|\le T=X^{.114}$ we have
$$
  \int_{-T}^T \sum_{A_0,\alpha}|P_{A_0,\alpha}(v)|^2\,dv
    \ll \big(A_1/H'+T R^{184}\ln(2R)\big)
             \sum_a|c_a|^2
    \ll A_1^2 X^{o(1)}/H' .
$$
Indeed separately within each class use the log interval
averaging and additive large sieve of Giant Late §4,
at frequency spacing $R^{-184}$. The length requirement
holds by $H'TR^{184}\ln(2R)\ll X^{.2585}/g'$.
The same bound holds on the second side. Consequently
Cauchy in $v$ and the operator estimate bound the box by
$$
       \ll A X^{-\epsilon^2}\tau' A_1 A_2 X^{o(1)}/H'
                                \ll N' X^{-\epsilon^2+o(1)} .
$$

All discarded tails save arbitrarily high powers even after
trivial polynomial bounds, since each side has at most
$O(H' R^{184})$ indices. This contradicts the required
large Type II sum. Summing over the patterns as in §2 and
then letting $\epsilon$ decrease to zero proves (2).
