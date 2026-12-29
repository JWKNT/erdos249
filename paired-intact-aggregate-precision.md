# The size of the rational part after one Möbius congruence

An integer combination of at most $5m+1$ physical starts can
make the contribution of the first $5m$ residual slots integral
and still leave variation of the low Möbius sum as large as
the bound for the entire remaining tail, up to a factor
$1-O(X^{-1/8})$. This holds at every sufficiently large
integer scale, for every legal gap, step, row and reference,
and for almost every squarefree cutoff in a band near $\sqrt X$.
A version also preserves each actual proper-divisor term
through $X^\alpha$, $\alpha<1/4$, in every slot.

The proof uses two consecutive integer quotients to establish
a gcd of one. A duality argument then shows that if the variation
is small, every residue in the congruence can be corrected at
low cost. Under exact agreement with the omitted phase, variation
up to the tail bound is possible. We do not prove a strict excess
over that bound.

## 1. Setup and estimates

Keep the original odd pairing of [Disjoint §1](paired-disjoint.md#1-the-statistic).
Use any legal gap $G$, step prime $p_*$ and physical step
$h=3H=2p_*\Pi$, where
$$
 m=\lfloor\log_2 X\rfloor+1,\qquad
 \Pi=\prod_{p\le m/10}p .
$$
The product is over primes. Fix a row $N\le r<2N$,
$N=\lfloor X^{.8}\rfloor$, and a reference $i=0$ or $1$.
Use the notation of [Weighted §1](paired-intact-weighted.md#1-statement).
Thus $Y_i(t,r)$ is the difference of the actual angle and
its true omission at physical start $t$, equivalently the
complete comparison $D_\infty(t+2rh)-D_\infty(t+ih)$.
We keep the same row and reference at all starts.

Let $S=\sum_{n\ge1}2^{-n}\varphi(n)$ and use an integer
Möbius cutoff $D$. Write
$$
 \begin{gathered}
  \mathcal B=(T^h-1)(T^G-1)(T^{2rh}-T^{ih}),\qquad
     (Tf)(n)=f(n+1),\\
  C_D=\sum_{d\le D}\mu(d)2^d/(2^d-1)^2,\qquad
  f_d(n)=(n/d)\mathbf1_{d\mid n},\\
  R_D=\mathcal B\left(\varphi-\sum_{d\le D}\mu(d)f_d\right),
  \qquad \theta_{D,t}=-2^t\mathcal B(2)C_D,\\
  Z_D(t)=\sum_{j\ge1}2^{-j}R_D(t+j).
 \end{gathered}
$$
The complete actual discrepancy is
$$
          Y_i(t,r)\equiv\theta_{D,t}-Z_D(t)\pmod1 .           \tag{1}
$$
In fact [Disjoint (3)](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives $Y_i(t,r)\equiv-2^t\mathcal B(2)S$. Meanwhile
$\sum_{n\ge1}2^{-n}f_d(n)=\sum_{l\ge1}l 2^{-dl}=2^d/(2^d-1)^2$.
Each translation multiplies the infinite sum by the corresponding
power of two modulo one, since the discarded prefix is integral
after that multiplication. Thus $Z_D(t)\equiv
2^t\mathcal B(2)(S-C_D)$.

Take integers $K=5m$ and $L=X$, where $L$ denotes the
coefficient budget in this note. More generally fix
$0<\epsilon\le1/2$ and allow $3m\le K\le m^{O(1)}$,
$X^{.5+\epsilon}\le L\le X^{1.4}$. The example in the
opening paragraph uses $\epsilon=1/2$. Use cutoffs in the band
$$
               .01\sqrt X\le D\le .011\sqrt X .
$$

For each of **all but $o(\sqrt X)$ squarefree cutoffs** in
this band there is a consecutive interval $I$ starting at
$a=\lceil2.56X\rceil$ and ending between $2.61X$ and $2.62X$.
Write
$$
 \begin{gathered}
     c_t=\sum_{j=1}^K 2^{K-j}R_D(t+j)\pmod{2^K},\\
     \mathcal W=\left\{w\in\mathbb Z^I:
       \#\operatorname{supp}w\le K+1,\quad \sum_{t\in I}|w_t|\le L,\quad
                       \sum_{t\in I}w_t c_t=0\bmod2^K\right\},\\
     \Delta_D=\max_{w\in\mathcal W}\left\|\sum_t w_t\theta_{D,t}\right\|,
     \qquad M_D=\max_{t\in I}|Z_D(t+K)|,\qquad
                      \mathcal T_D=2^{-K} L M_D .
 \end{gathered}
$$
Here $\|\cdot\|$ denotes circle distance in turns.
We impose one congruence and a total absolute coefficient budget
on at most $K+1$ starts. By (1) every such $w$ satisfies
$$
    \sum_t w_t Y_i(t,r)\equiv
        \sum_t w_t\theta_{D,t}
                  -2^{-K}\sum_t w_t Z_D(t+K)\pmod1 .          \tag{2}
$$
Thus $\mathcal T_D$ is the elementary upper bound on the
absolute value of the actual last term in (2).

**Theorem.** Uniformly on the indicated cutoffs,
$$
  \boxed{\displaystyle
        M_D=X^{1/2+o(1)},\qquad
              \Delta_D\ge(1-O(X^{-\epsilon/4}))\mathcal T_D .}               \tag{3}
$$
In fact if $\Delta_D<.01$, there is a nonzero signed integer
$k_D$ with $|k_D|\le2^K$ and
$$
 \begin{aligned}
     \|\theta_{D,t}-k_D Z_D(t)\|&\le 2^{-.01X}
                &&(a\le t\le 2.59X),\\
     \Delta_D&\ge (1-O(X^{-\epsilon/4}))
                      \min(.1,|k_D|\mathcal T_D).
 \end{aligned}                                                \tag{4}
$$
If this small-variation alternative holds for two distinct
indicated cutoffs at the same trial, then both $k_D$ are
**exactly one**. Consequently either $\Delta_D\ge .01$
for all but at most one of the indicated cutoffs or
$\|Y_i(t,r)\|\le 2^{-.01X}$ throughout $a\le t\le2.59X$.

The bound (3) concerns the low rational signal on the original
physical starts before any additional shift. It is compatible
with exact agreement. Under such agreement $\Delta_D\le
\mathcal T_D$ by (2). The missing issue is to exceed this
upper bound or otherwise separate the two terms on the right
of (2).

## 2. Gcd one and a large entry simultaneously

Let
$$
      I_*=[a,\lfloor 2.60X\rfloor]\cap\mathbb Z,\qquad
      J=\lfloor m^{1.04}\rfloor .
$$
We claim that apart from the stated exceptions,
$$
    \gcd_{t,t+1\in I_*} R_D(t+K+1)=1,\qquad
    \max_{t,t+1\in I_*}|R_D(t+K+1)|\gg\sqrt X .               \tag{5}
$$
For clarity the gcd uses absolute values, and is zero for an
identically zero list. Uniformly on the scan,
$R_D(n)\ll X^{1/2+o(1)}$. Indeed by Möbius inversion the unshifted residual is
$$
 \varphi(n)-\sum_{d\le D}\mu(d)f_d(n)
     = \sum_{u\mid n,\ n/u>D}u\mu(n/u).
$$
Every surviving $u$ is at most $4X/D$ on our range,
and the divisor count $\tau(n)$ is $X^{o(1)}$. The same bound holds through $O(m^{O(1)})$
extra positions and gives $Z_D(t+K)\ll X^{1/2+o(1)}$
by geometric decay and the trivial polynomial tail bound.

Partition the cutoff range into blocks of at most $J$
consecutive integers. Discard every squarefree $d$ dividing
$Gh(2r-i)$ or dividing a nonzero difference of two shift
exponents of $\mathcal B$. This costs $X^{o(1)}$ exclusions
by the divisor bound and legality. In any one block list the
remaining squarefree indices in increasing order $D_1,\ldots,D_n$.

For each listed $d=D_j$ find two consecutive integers $u,u+1$
so that $z=du-ih$ and $z'=d(u+1)-ih$ are both of the form
$t+K+1$ with $t,t+1\in I_*$. At either such $z$, require
that among all the inputs $z+\nu$ with
$\nu\in\operatorname{supp}\mathcal B$ no integer $d'$
of the block divides any of these inputs except for
$d'=d,\nu=ih$. Indeed the $d'=d$ exclusions hold by
the discard above. For any $d'\ne d$, the condition
$d'\mid du+\nu-ih$ costs at most one class of $u$ modulo
$d'/(d',d)\gg\sqrt X/J$, and similarly for $u+1$.
There are $\asymp\sqrt X$ possible consecutive pairs
before these exclusions, of which only $O(J^2)$ are lost.

Hence for any $D_l<d\le D_{l'}$ the two differences
$R_{D_l}-R_{D_{l'}}$ at these two arguments equal
$\pm u,\pm(u+1)$ with the same sign. In particular the gcds
for any two listed cutoffs are coprime, and at most one cutoff
can fail the maximum estimate with a sufficiently small constant.

If $b$ of the listed cutoffs have gcd bigger than one,
choose a listed jump $d$ separating these $b$ cutoffs into
two groups of sizes at least $\lfloor b/2\rfloor$ for $b\ge2$.
On the witness $z$ attached to $d$, every member of each
group has exactly the same value, with the two group values
differing by $\pm u$. At least one group has a nonzero
common value. The product of its pairwise coprime gcds
divides that value, so $2^{\lfloor b/2\rfloor}\le X^{1/2+o(1)}$.
Thus $b=O(m)$. There is at most one cutoff with gcd zero.
Since $m=o(J)$, summing over blocks proves (5).

## 3. The rational grid and the choice of endpoint

For each retained $D$, the reduced denominator of
$\theta_{D,a}$ is odd, at most
$\prod_{d\le D}(2^d-1)^2\le 2^{.0002X}$,
and at least $2^{X^{.49}}$ for large $X$.
For the lower estimate let $Q_d=2^d-1$ and
$$
    R_d^{\rm prim}=\prod_{\substack{p\mid Q_d\\
                   \operatorname{ord}_p(2)=d}}p^{v_p(Q_d)}.
$$
Then $\log_2 R_d^{\rm prim}=\varphi(d)+O(\ln d)$. Indeed the
cyclotomic value $\Phi_d(2)=\prod_{b\mid d} Q_b^{\mu(d/b)}$
has logarithm to base two $\varphi(d)+O(1)$ because
$\sum_{b\ge1}|\ln(1-2^{-b})|$ converges. For a prime $p$
at which the order of two is $e$, the valuation is zero
unless $e\mid d$. By
$v_p(Q_{eu})=v_p(Q_e)+v_p(u)$ for odd $p$ and Möbius
inversion, the valuation of $\Phi_d(2)$ is $v_p(Q_e)$
at $d=e$, one at $d=ep^j$, $j\ge1$, and zero otherwise.
Hence the product of the nonprimitive factors divides $d$.
In particular $\log_2 R_D^{\rm prim}\ge X^{1/2-o(1)}$
by $\varphi(D)\ge D/\tau(D)$ and the divisor bound.
Only the last summand of $C_D$ has any of
these primes in its denominator, $\mu(D)\ne0$ and
$D\nmid Gh(2r-i)$ ensures the prefactor is a unit there.
No smaller cutoff has any such prime in its denominator.

Take $I=[a,b]\cap\mathbb Z$ with $b$ in the stated range.
We can arrange
$$
   \max_{a\le t\le b-K-10m}|Z_D(t+K)|
                              \ge (1-X^{-\epsilon/3}) M_D .               \tag{6}
$$
Indeed the maximum on $I_*$ is $\gg\sqrt X$ by (5) and
$Z_D(t+K+1)=2 Z_D(t+K)-R_D(t+K+1)$.
Starting at $2.61X$ increase the endpoint in steps of
$K+10m$. If (6) failed with this relative loss
at every such step before $2.62X$, the maximum would
grow by a factor larger than $X$ in total, contrary
to the preceding upper bound. This proves the first part of (3).

## 4. Two elementary consequences of a short-relation estimate

Write $Q=2^K$. For an integer budget $H\gg K^3$
and a family of residues $c_t\bmod Q$ use a maximal
subfamily indexed by $J_0$ whose subset sums are all
distinct modulo $Q$. Then $|J_0|\le K$ and every $c_t$
is a signed sum of these basis residues, with coefficients
in $\{-1,0,1\}$. Put $h_0=\lfloor H/K^2\rfloor$ and
$$
     F(x)=\left|\mathbb E_{0\le l<h_0}e(lx)\right|^{2K},
             \qquad e(x)=\exp(2\pi i x).
$$
We need two facts.

1. Suppose all integer relations $\sum w_t c_t=0\bmod Q$
   with $\sum |w_t|\le H$ on at most $K+1$ indices have
   $\|\sum w_t y_t\|\le .01$. Then there is
   $\beta\in Q^{-1}\mathbb Z/\mathbb Z$ such that
   $$
              \max_t\|\beta c_t-y_t\|\ll K^3/H.                \tag{7}
   $$
   Indeed average $\prod_{t\in J_0}F(\beta c_t-y_t)$ over
   the $Q$ choices. Expanding gives only short relations,
   with nonnegative Fourier weights. Taking real parts
   gives at least half the average with $y=0$, thus
   at least $1/(2Q)$ by $\beta=0$ in that latter average.
   At a maximizing $\beta$ each factor is at least $1/(2Q)$.
   The geometric-sum bound gives distance $O(1/h_0)$
   at the basis indices. For every signed representation
   of another $c_t$, the error in the corresponding $y$
   relation is $O(K/H)$ modulo one. Indeed every multiple
   through $\lfloor H/(K+1)\rfloor$ has distance $\le .01$
   from an integer, so the least absolute representatives
   of these multiples add without a wrap. This proves (7).

2. If no **nonzero** $\beta\in Q^{-1}\mathbb Z/\mathbb Z$
   satisfies $\max_t\|\beta c_t\|\le 100 K^3/H$, then
   every residue modulo $Q$ is $\sum u_t c_t$ for integers
   with $\sum |u_t|\le H$ on at most $K$ indices. To prove this form the random
   combination with Fourier transform
   $\prod_{t\in J_0}F(\beta c_t)$. It uses the sum of
   $K$ independent differences of two uniform integers
   in $[0,h_0)$ at each basis index. For nonzero $\beta$
   at least one basis distance exceeds $100K^2/H$, by
   the signed representations. Hence the product is
   bounded by $2^{-2K}$ by geometric summation.
   Fourier inversion gives strictly positive mass
   to every residue.

## 5. Rigidity of translations

Fix an indicated $D$ and omit this subscript temporarily.
If $\Delta_D<.01$, apply (7) on $I$ with $H=L$ and
$y_t=\theta_t$. We also analyze (7) with $y=0$ and
$H=L_0=\lfloor L X^{-\epsilon/3}\rfloor$, allowing the constant $100$
from the second fact, on the interval
$I'=[a,b-K-10m]\cap\mathbb Z$.

In either case $y_{t+1}=2y_t\bmod1$ and
$$
          c_{t+1}-2c_t\equiv R(t+K+1)\pmod Q .
$$
Thus $\|\beta R(t+K+1)\|\ll K^3/H$ for every consecutive
pair in the corresponding interval. Let $n_t$ be the
nearest integer to $\beta R(t+K+1)$ for one real lift
of $\beta$. All determinants
$n_t R(t'+K+1)-n_{t'}R(t+K+1)$ have absolute value
$O(X^{1/2+o(1)}K^3/H)=o(1)$ and hence vanish.
The gcd in (5) is one. Consequently $n_t$ is a common
integer multiple of $R(t+K+1)$, and the maximum in
(5) shows that after subtracting this integer from $\beta$
we can write
$$
       \beta=k/Q,\qquad
                |k|/Q\ll K^3/(H\sqrt X).                       \tag{8}
$$
Then
$$
       \|y_t-k Z(t)\|\ll K^3/H+|k|M_D/Q
                                   \le X^{o(1)}/H              \tag{9}
$$
since $Q Z(t)\equiv c_t+Z(t+K)\bmod Q$.
These differences double modulo one, so the small
representatives double exactly along the interval. In
particular their distance at $a$ is $\le 2^{-.04X}$.

In the first case write $k=k_D$. It cannot vanish, by
the denominator estimates in §3. Exact doubling through
$b$ gives the first inequality in (4). In the second case,
if $k'\ne0$ satisfied (8)–(9), eliminating $Z(a)$ would give
$$
       \|k'\theta_a\|\le 2Q\,2^{-.04X}.
$$
The upper denominator bound implies that this is exactly
zero, and the lower bound excludes it since $0<|k'|\le Q$.
Thus the second fact of §4 applies on $I'$ with $H=L_0$:
**every** residue has a correction of norm at most $L_0$
supported in $I'$.

## 6. Reaching the actual tail bound

Take $t_*\in I'$ with $|Z(t_*+K)|\ge(1-X^{-\epsilon/3})M_D$ as
in (6), and use
$$
      N_*=\min\left(L-L_0,
                   \left\lfloor\frac{Q}{10|k_D|M_D}\right\rfloor
             \right).
$$
Then $N_*\ge L X^{-o(1)}$ by (8) with $H=L$ and thus
$L_0/N_*\le X^{-\epsilon/3+o(1)}$.

Take $N_*$ copies of the coordinate $t_*$, and correct
their congruence by a vector of norm at most $L_0$ as at
the end of §5. The resulting $w$ uses at most $K+1$ indices and belongs to $\mathcal W$.
On its support (9) and doubling to $b$ in the first case
give errors at most $2^{-K-10m}$. Thus
$$
       \sum_t w_t\theta_t\equiv
                 (k_D/Q)\sum_t w_t Z(t+K)+O(L2^{-K-10m})
                                              \pmod1 .
$$
The main term has absolute value
$(1+O(X^{-\epsilon/4}))N_*|k_D|M_D/Q\le .1+o(1)$, so there is no
wrap. The floor and additive error cost $o(X^{-\epsilon/4})$ in relative terms since $N_*\ge L X^{-o(1)}$ and $M_D\gg\sqrt X$.
This proves the second bound in (4), and (3)
follows since $\mathcal T_D=o(1)$.

Finally suppose $D_1<D_2$ are two small-variation
cutoffs. By (1) and (4),
$$
     (1-k_{D_j})\theta_{D_j,a}+k_{D_j}Y_i(a,r)
                                 \equiv O(2^{-.01X})\pmod1 .
$$
Eliminate $Y_i(a,r)$ by multiplying across by the integer
coefficients $k_{D_1},k_{D_2}$. The common denominator
divides the product in §3 at $D_2$, and the resulting
error is $O(Q2^{-.01X})$. Thus the remaining rational
is integral. The primitive denominator at $D_2$ cannot
be canceled by the smaller cutoff or by a nonzero
coefficient of size $\le2Q^2$. This forces $k_{D_2}=1$,
and then $k_{D_1}=1$. This proves the final alternative.


## 7. Exact preservation of small divisors in every slot

The same relative bound holds with every actual divisor
contribution through $X^\alpha$ preserved separately, for
any fixed $0<\alpha<1/4$. This version uses translates of
one integer polynomial $V$. In (1)–(4) make the following
changes throughout.

* Replace $\mathcal B$ by $\mathcal B V$, and $Y_i(t,r)$ by
  $V(T)Y_i(t,r)$, without changing the row or reference.
  Thus the $w$ in (2) stand for combinations of translates
  of $V$, and the actual coefficient budget on the original
  starts is $L\|V\|_1$.
* Use $L=\lfloor X^{1/2+2\alpha+\epsilon}\rfloor$ with
  fixed sufficiently small $\epsilon>0$. Replace the first
  estimate of (3) by
  $\sqrt X\ll M_D\le X^{1/2+2\alpha+o(1)}$.
  In particular the total budget is at most $X^{1/2+4\alpha+\epsilon+o(1)}$,
  which is below $X^{1.4}$ for $\alpha<.225$ and small enough $\epsilon$.

Here is the construction. Put $Z=\lfloor X^\alpha\rfloor$
and $J_*= \lceil 100 Z^2\ln Z\rceil$. On binary vectors of
length $J_*$ record their counts on all residues modulo
$\ell\le Z$. There are at most
$(J_*+1)^{Z(Z+1)/2}<2^{J_*}$ possible records.
Subtract two different vectors giving the same records and
remove the initial monomial from their difference polynomial,
arranging constant coefficient one. Substituting $T^\Pi$ gives
the required $V$,
$$
 \|V\|_1\le J_*=X^{2\alpha+o(1)},\qquad
 \deg V\le \Pi J_*=X^{.1/\ln 2+2\alpha+o(1)},\qquad
             T^{\Pi\ell}-1\mid V\quad(1\le\ell\le Z).
$$
Indeed a nontrivial actual proper-divisor contribution at
$\ell\le Z$ is a constant times
$\mathbf1_{\ell\mid n}\mathbf1_{(n/\ell,\Pi)=1}$
at all the arguments here. Its period divides $\Pi\ell$.
Hence the polynomial annihilates each such term at every
slot. The degree is $o(X)$, so all starts are still legal.
The support cap $K+1$ here counts translates of $V$.

To repeat §2, the earliest exponent $ih$ in $\mathcal B V$
still has coefficient $-1$. Discard only those $d$ dividing
$Gh(2r-i)$ or some nonzero difference **from this exponent**.
There are $X^{2\alpha+o(1)}=o(\sqrt X)$ exclusions by the
divisor bound. For each remaining witness the number lost
from the possible consecutive quotient pairs is
$O(J^2\|V\|_1)=o(\sqrt X)$. Thus (5) holds with the same lower
bound and the enlarged upper bound, which still costs
$O(m)$ in the logarithm.

To repeat §3, the primitive parts at different $d$ are
pairwise coprime. Discard any $d$ for which
$\log_2\gcd(R_d^{\rm prim},V(2))\ge X^{.49}$.
Since $V(2)$ is a nonzero odd integer of bit length
at most $X^{.1/\ln 2+2\alpha+o(1)}$, this deletes
$o(\sqrt X)$ indices. Thus the retained primitive denominator
still exceeds $2^{X^{.49}}$ and is coprime to the denominators
at smaller cutoffs. The choice of endpoint giving (6)
is unchanged.

Finally use $L_0=\lfloor L X^{-\epsilon/3}\rfloor$.
In §5 the determinants still vanish because
$K^3 X^{1/2+2\alpha+o(1)}/L_0=o(1)$.
On $I'$ it suffices in (9) that the right side be
$O(K^3 X^{2\alpha+o(1)}/L_0)=o(1)$, which follows
from the same bound (8). On the full $I$, sharpen (8)
to $|k|M_D/Q\ll K^3/L$.
Indeed (6) and the geometric sum for $Z_D(t+K)$ through
$K+10m$ more slots give
$$
       (1-o(1))M_D\le
               \max_{a\le t<b}|R_D(t+K+1)|+o(1).
$$
Use a maximizing entry here after unwrapping with the
integer gcd. This proves $N_*\gg L/K^3$ in §6, sufficient
for the same lower bound with the relative constant
$1-O(X^{-\epsilon/4})$. The argument eliminating two different cutoffs
also persists, with the same filter on both.
