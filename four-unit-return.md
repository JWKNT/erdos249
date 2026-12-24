# A strict drop and exact recovery with four unit signs

There is an unconditional way to replace the two
[bounded weights](bounded-return.md) by **four unit weights**.
It gives visible levels, nonzero increments and exact recovery.
The signed sum of four two-step blocks vanishes. The individual
pairs used in this construction do not have equal weighted sums.

The point is that matching two **differences** of parameters
is easier than prescribing the ratio of two parameters. To
read the starting level we also need these differences to
come from different progressions. We use a fixed number of
progressions with different divisibilities at the predecessors.
An upper sieve counts how often the same progression pair could
account for the match.

## 1. Statement

Let $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$
and $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$. For four centers write
$$
 D_j(f)= f_{n_1+j}-f_{n_2+j}-f_{n_3+j}+f_{n_4+j},
 \qquad M_j=1+v_2(D_j(P)),\quad e_j=D_j(s)/2^{M_j}.
$$
Fix $0<\eta<.01$. For every sufficiently large scale $X$,
put $L=\ln X$ and $T=c\sqrt L$ with $c>0$ sufficiently small.
There is a constant $C$ and one common triple of levels
such that at each of $\gg X/\ln X$ common depths
$K\in[X/C,CX]$ there are at least $X^{1-\eta}$ disjoint
quadruples of distinct centers $n_i\asymp X$ satisfying
$$
 \begin{gathered}
   D_{-1-K}(a)\text{ odd},\qquad
       2D_0(a)+D_1(a)=0,\qquad |D_0(a)|\asymp X,\\
   T\le M_{-1}\le CT,\qquad M_0=O(1),\qquad M_1=M_{-1}+2,\\
   D_1(P)=4D_{-1}(P),\qquad D_1(s)=4D_{-1}(s),\\
   |D_{-1}(s)|\asymp Xe^{-T},\qquad |D_0(s)|\asymp X,
                           \qquad e_1=e_{-1}.
 \end{gathered}                                                   \tag{1}
$$
The positions $n_i-1-K$ with signs $+,-,-,+$ remain fixed and
legal at depths $K,K+1,K+2$. All three levels are actual
midpoints. This is a strict drop followed by exact recovery.
The normalized endpoint errors still grow as
$X\exp(-\Theta(\sqrt L))$.

## 2. A fixed tuple and several progressions

Use [Sections 2 and 3 of the bounded-weight construction](bounded-return.md#2-a-tuple-with-close-gaps-and-different-ratios)
with ratio tolerance $.005$. We recall the features we need.
There are a fixed sufficiently large $k$, integers $b_i$ and $F$,
and candidates $p_i(t)=1+Ft/b_i$. For an edge $e=(i,j)$, $i<j$,
set
$$
 g_e=b_j-b_i,\quad u_e=b_i/g_e,\quad n_e(t)=(Ft+b_i)/g_e,\quad
 f(a)=\varphi(a)/a,\quad C_e=2f(u_e)+f(u_e+1).
$$
Both $u_e$ and $F/g_e$ are integers. Write
$$
 \alpha_e=\frac{F f(u_e)}{2g_e},\qquad
 \omega_e=\frac{F C_e}{2g_e},\qquad W(n)=2a_n+a_{n+1}.
$$
When $p_i(t),p_j(t)$ are prime and $t$ is large, the identities
$n_e=u_e p_i$, $n_e+1=(u_e+1)p_j$ give
$$
             a_{n_e(t)}=\alpha_e t,\qquad
             W(n_e(t))=\omega_e t.                              \tag{2}
$$
For $e=(i,j)$ and $f'=(i,l)$ with $i<j<l$, the two gaps
and also the two $\omega$'s are within a ratio $1.01$,
with $\omega_e\ne\omega_{f'}$ by the private prime in the
[weighted cancellation argument](bounded-return.md#3-the-weighted-cancellation).
Also $\alpha_e/\omega_e\ne\alpha_{f'}/\omega_{f'}$.
Give each edge a distinct positive rank $r_e\le s=\binom k2$.

Take a large **fixed** integer $B$ of progressions. We choose
$B$ after the tuple and before choosing $c$. For $1\le i\le B$
we will use
$$
    t=t_i+Qz,\quad 0\le t_i<Q,\quad x\le z<1.05x,\quad
    x=\lceil X/Q\rceil,\qquad t_i\equiv t_*+i h\pmod Q.         \tag{3}
$$
Here $Q\le X^{\min(.0005,\eta/4)}$ and $v_2(Q)=3$.
The indices in (3) label progressions independently of the
vertex indices in (2). Put $Y=\exp(8T)$. At every prime
$p\le Y$ outside $Q$ exclude the roots of the $k$ candidates
and the additional $j_p=O_k(T)$ distinct roots of
$n_e(t)+1+l$ for $1\le l\le\lceil6T\rceil$ and all edges.
The number $j_p$ does not depend on the progression.
Use
$$
 \mu=\prod_{p\le Y,\ p\nmid Q}\left(1-\frac{j_p}{p-k}\right),
 \qquad \lambda_X=\mu\left(\frac Q{\varphi(Q)}\right)^k L^{-k}
                    =X^{-o(1)} .
$$
We obtain at least $c_0 x\lambda_X$ parameters per progression,
each giving at least three prime hits and every candidate free
of prime factors through $X^\rho$. The constants $c_0,\rho>0$
can be fixed independently of $B$. For these parameters we have,
simultaneously on every edge,
$$
 \begin{aligned}
  1+v_2(P_{n_e(t)-1})&=m_{e,i}+O_{k,F}((\ln L)^2),
       &m_{e,i}&=\lceil(1+(i-1)s+r_e)T\rceil,\\
  \frac{2s_{n_e(t)+1}}{n_e(t)+1}
       &=C_e(\lambda+r_e e^{-T})+O(e^{-2T}) .
 \end{aligned}                                                   \tag{4}
$$
Here $\lambda>0$ is a small fixed constant. In particular the
level ranges for different pairs $(e,i)$ are disjoint.

## 3. Constructing the progressions

We detail the changes to
[Sections 4–6 of the bounded-weight proof](bounded-return.md#4-prescribing-the-tails-after-the-return).
The forward prescriptions are identical in every progression.
Reserve one fixed prime $p_0$ larger than the numerators and
denominators of all the reduced ratios $\omega_e/\omega_{f'}$
above and their nonzero differences from one in numerator form.
Require $t\equiv1\bmod p_0$ on all progressions. Take $p_0$
larger than the finitely many vertex and first predecessor
values at $t=1$, and impose this condition before the fixed
forward adjustments. It costs one fixed Euler factor at worst.
Use the same tuning with the following slightly larger cutoffs.
Include all primes through $Z_1=L^{.80}$ in $Q$ and use primes
through $L^{.85}$ for the first part of the fine adjustment.
The available reciprocal mass per edge is now
$\ln(.85/.80)/s+o(1)$, still a positive constant. Take the
small tolerance in that argument accordingly. The short-interval
part of the correction is unchanged. This gives the second
line of (4) once the extra roots are excluded.

For the conductor list of the [relative sieve](avoidance-transfer.md#1-setting-and-conclusion)
use uniqueness of a possible exceptional conductor through
$\exp(L^{.95})$ and include it if at most $\exp(L^{.90})$.
This extension of the cutoff follows from exactly the
[zero-free region argument](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid).
The lcm of two such conductors is at most $\exp(2L^{.95})$,
and $J_0\ln L/L=o(L^{-.95})$ for the fixed list parameter $J_0$.
The exceptional character is real and the sign prescription in
the original proof is unchanged. The proof of the relative sieve
uses only uniqueness and the indicated sign for this exception.
Before adding the backward primes the modulus $Q_1$ has
$$
     \ln Q_1\le L^{.90}+O_{F,k}(L^{.85}+T)
$$
with the first term omitted if no conductor is included. Since
all new primes avoid every conductor on the list, any conductor
$d$ with $d/(d,QF/b_j)\le L^{J_0}$ must be at most
$Q_1 F L^{J_0}$. As in the original proof this forces it to
be the included exception, or rules it out if none was included.

Put $R=\lceil(Bs+5)T\rceil$. For distinct roots of $n_e(t)-l$,
$2\le l\le R$, use the same fixed classes in every progression
with a fresh prime $q\in(\exp(20R),2\exp(20R)]$ having
$v_2(q-1)=R+1$. For $l=1$ give **each** $(e,i)$ a separate
prime $q_{e,i}$ from that interval with
$v_2(q_{e,i}-1)=m_{e,i}$. These choices are available by the
[prime estimate in Section 5](bounded-return.md#5-setting-the-levels-before-the-two-steps).
Avoid the divisors of $Q_1$ and all listed conductors.
The first predecessor roots are distinct from one another,
from all other backward roots and from the candidate roots.

At $q_{e,i}$ assign the affine function $t_*+j h$ of the
progression label $j$ to hit the root of $n_e-1$ at $j=i$.
Choose its local slope nonzero so that at every other label
it misses all vertex and first predecessor roots. There are
only $O_k(B)$ forbidden slopes and $q_{e,i}>B$.
At all primes of the other prescriptions take the local
slope zero. The Chinese remainder theorem gives (3), with
$Q$ the product of $Q_1$ and all the fresh primes.
We have $\ln Q\le\ln Q_1+O_{k,B}(T^2)$, allowing the required
bound by decreasing $c$.

Apply the relative sieve on each progression. Its constants
are uniform in the progression and the modulus, with the same
$k$, fixed candidate slopes and bound for $j_p/T$. The
[remaining-factor estimate](bounded-return.md#6-controlling-the-other-factors-in-the-predecessors)
discards $o(x\lambda_X)$ parameters per progression. Indeed,
at $n_e(t)-1$ the only large prime of $Q$ that divides it is
$q_{e,i}$. Its contribution to the valuation of the totient is
exactly $m_{e,i}$ even if repeated. The small fixed primes
contribute $O_{F,k}(1)$ and the primes outside $Q$ contribute
$O_{F,k}((\ln L)^2)$ by that estimate. Earlier terms vanish
in the prefix modulo $2^R$. This gives the first line of (4).
The constants in the lower bound for the retained number can
be chosen before $B$ since the loss is a vanishing proportion
for each fixed $B$.

## 4. An upper bound for four parameters

Choose one successful triple of vertices at each retained
parameter. By two applications of pigeonholing there is a
set $\mathcal I$ of $\gg_k B$ progression labels and a single
triple of vertices such that for each $i\in\mathcal I$ we have
a set $\mathcal T_i$ of $\gg_{k,F} x\lambda_X$ parameters on
that progression giving that triple. Call the two edges from
its smallest vertex $e,f'$ and write
$$
                         \frac{\omega_e}{\omega_{f'}}=\frac uv
$$
in lowest terms. The finitely many possible $u,v$ are fixed
independently of $B$.

For any **fixed** four progression labels count solutions
$t_1,t_2,t_3,t_4$ from their respective sets to
$$
                     u(t_1-t_2)=v(t_3-t_4).                     \tag{5}
$$
Here the subscripts on the four variables denote slots, not
the residue representatives of (3). The bound is
$$
                         \ll_{k,F} x^3\lambda_X^4.              \tag{6}
$$
With the additional restriction $|t_1-t_2|\le\delta X$ for
fixed $0<\delta<1$ we can insert a factor $\delta$.
With $2^b\mid t_1-t_2$ for a fixed $b>3$ we can instead insert
a factor $2^{3-b}$. All leading constants are independent
of $B,\delta,b$.

To see this, use the three free integer coordinates
$z_1,z_2,z_3$ from (3). Equation (5) determines the last
parameter $t_4=t_3-(u/v)(t_1-t_2)$. Drop its interval,
integrality and progression conditions, retaining its modular
tests at primes $p\nmid Q$. Here $p>Z_1$ so both $u,v$
are invertible. Any three of the four parameter residues
are independent uniform residues for uniform inputs modulo $p$.
Set $j_p=0$ for $p>Y$. At primes $p\le X^{\rho'}$ outside
$Q$, where $\rho'\le\rho$ is sufficiently small and fixed,
we require all four slots to miss the $k+j_p$ forbidden
classes. With $d_p=(k+j_p)/p$, the local survival probability is
$$
                        (1-d_p)^4+O(d_p^3).
$$
This follows by inclusion-exclusion through the triple terms,
since the fourfold intersection has probability at most $d_p^3$.
The increase of $Z_1$ is useful here. We have
$$
          \sum_{p\nmid Q,\ p\le X^{\rho'}}d_p^3
                      \ll_k (1+T)^3/Z_1^2=o(1).
$$
Consequently the product of local probabilities is
$\ll_{k,F}\lambda_X^4$. Indeed the one-slot product is
$$
    \mu\prod_{p\le X^{\rho'},\ p\nmid Q}(1-k/p)
                      \ll_{k,\rho'}\mu (Q/\varphi(Q))^k L^{-k}
$$
by Mertens' estimate. Factors of $Q$ beyond the cutoff
can only increase this upper bound.

Here are details transferring this product upper bound to
the box. Treat failure at a prime as one residue event in
three variables. For $p\le Y$ use the
[band upper polynomials](avoidance-transfer.md#3-relative-polynomial-estimates)
with hit probability at most $4d_p$. Their mean is at most
twice the product of the local probabilities in these bands,
and the support moduli are at most $X^{.001}$ for sufficiently
small $c$. For $Y<p\le X^{\rho'}$ divide the log primes into
bands with endpoints $2^{-j}\rho' L$, starting at $j=0$,
truncating at $\ln Y$. The sum of hit probabilities is
$O_k(1)$ in each band and individual probabilities are $o(1)$.
Take the even Bonferroni order $2(C_1+j)$ there. The mean of
the upper polynomial exceeds the exact survival probability
by at most
$$
      \left(\frac{O_k(1)}{2(C_1+j)}\right)^{2(C_1+j)} .
$$
Each band has survival probability bounded below in terms of
$k$. For large fixed $C_1$ the relative errors are summable.
The product of the nonnegative upper polynomials therefore has
mean $O_k(1)$ times the independent survival probability.
Its moduli have log at most
$2\rho' L\sum_{j\ge0}(C_1+j)2^{-j}$, so $\rho'$ can be chosen
to keep all combined moduli below $X^{.01}$.

Each squarefree modulus $d$ in the expansion occurs at most
once, with a coefficient of magnitude one on a union of residue
classes modulo $d$. In a fixed class the count in the three
intervals is the volume divided by $d^3$ with error
$O((x/d+1)^2)$. The same estimate holds with the strip
$|t_1-t_2|\le\delta X$ by counting boundary cubes, with
volume $O(\delta x^3)$. For the divisibility restriction either
there are no solutions or $z_1-z_2$ belongs to one class
modulo $2^{b-3}$ since $v_2(Q)=3$. This is independent of the
odd modulus $d$ by CRT, giving the claimed volume factor with
an error constant allowed to depend on $b$. Summing over at
most $d^3$ classes for each $d\le X^{.01}$ costs
$O_b(x^2 X^{.02})$, negligible against $x^3\lambda_X^4$ even
with either fixed extra factor. This proves (6) and its variants.

## 5. Matching across progressions

Put $\mathcal T=\bigcup_{i\in\mathcal I}\mathcal T_i$.
The progressions are disjoint by the first predecessor
prescriptions. Take the values
$$
                         u t-v t',\qquad t,t'\in\mathcal T.
$$
Modulo $Q$ these occupy $O_{k,F}(B)$ classes, since the residue
depends only on the integer $ui-vj$ in (3) for the two labels
$i,j$. The values have magnitude $O_{k,F}(X)$, so they occupy
$O_{k,F}(Bx)$ integers in all. By Cauchy–Schwarz the number
of ordered collisions, equivalently solutions of (5), is
$$
          \gg_{k,F}\frac{(Bx\lambda_X)^4}{Bx}
                       =B^3 x^3\lambda_X^4.                     \tag{7}
$$
If the first two progression labels coincide so do the last
two, and conversely. Indeed reduce (5) at any one $q_{e,i}$
where the local slope in (3) is nonzero and the prime exceeds
$B,u,v$. Cancelling the slope gives the same equation on the
four labels modulo this prime. A vanishing label difference
on one side forces zero modulo the prime on the other, hence
zero as an integer. These cases occupy at most $B^2$ label choices, thus
contribute $O_{k,F}(B^2 x^3\lambda_X^4)$ by (6). Fix $B$
large enough to discard them with at least half of (7) left.
Now use the two variants of (6), even summing over $B^4$
choices, to retain a positive proportion with
$$
               |t_1-t_2|>\delta X,\qquad v_2(t_1-t_2)<b        \tag{8}
$$
for sufficiently small fixed $\delta>0$ and sufficiently
large fixed $b$. These constants can be chosen after $B$.

Use centers
$$
             n_1=n_e(t_1),\quad n_2=n_e(t_2),\quad
             n_3=n_{f'}(t_3),\quad n_4=n_{f'}(t_4).
$$
The four edge and progression combinations are distinct.
By (4) the four starting valuations are separated by
$\ge T-O_{k,F}((\ln L)^2)$, which also proves the centers
distinct. The minimum gives $M_{-1}$ exactly.
By (2) and (5),
$$
  D_0(W)=0,\qquad
  D_0(a)=\left(\alpha_e-\frac uv\alpha_{f'}\right)(t_1-t_2).
$$
The four $W$ values are distinct. Within each type use (8)
and (5). Across types $ut-vt'\equiv u-v\ne0\bmod p_0$ by
the fixed prescription. The fixed factor in $D_0(a)$ is
nonzero. Thus (8) gives $|D_0(a)|\asymp X$
and $v_2(D_0(a))=O(1)$. The recurrences give
$M_0=1+v_2(D_0(a))$ and both exact recoveries in (1).
For the real differences use (4) and cancel the common
$\lambda$ term by (5), obtaining
$$
 D_1(s)=\omega_e(t_1-t_2)(r_e-r_{f'})e^{-T}
                                      +O(Xe^{-2T}+1).
$$
The ranks differ. This proves the size at both endpoints and
$D_0(s)=2D_{-1}(s)-D_0(a)$ gives the middle size.

For fixed centers in any one slot, the remaining equation has
$O_{k,F,B}(x^2)$ possibilities, by choosing two parameters
freely and solving for the third. A greedy disjoint selection
therefore gives $\gg_{k,F,B}x\lambda_X^4$ quadruples.
Keep the most frequent level triple at a loss $O_{k,F,B}(T)$.
There are still $\ge X^{1-\eta/2}$ quadruples. Within each,
the centers have ratio at most $1.07$ for large $X$. With
$N=\min_i n_i$ take $.38N\le K\le .40N$. The positions are
legal at all three depths and the levels lie below $K$.
The [translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
makes the first current position prime $3\bmod4$ and the other
three half-totients even at $\gg X/\ln X$ depths per quadruple.
Counting incidences over $O_{k,F}(X)$ depths proves (1).

## 6. An example with small multipliers

For a finite version of the difference matching, take
$P=1+575t$ and require $P,1+552t,1+550t$ to be prime.
At $n=24P$ and $n=22P$ the successors are respectively
$25(1+552t)$ and $23(1+550t)$. The two $W$ slopes are
$10120$ and $11800$, in ratio $253/295$.
Take the first type twice and the second twice with parameters
$$
             (967596,923346,1057728,1019778).
$$
The parameter differences are $295\cdot150$ and $253\cdot150$.
The four individual starting levels are $7,6,5,4$.
With signs $+,-,-,+$ the two increments are $-7331250,14662500$
and the levels are $4,2,6$. The
[exact checker](experiments/adjacent/returns/check.py)
verifies the primes, distinct weighted sums, levels and odd
pairing at $K=5096869932$. This illustrates (2) and (5)
without imposing the asymptotic interval or tail conditions.

## 7. Why removing two signs is a separate problem

The two edge types here give positive weighted sums.
Three signed terms cannot cancel within this particular family
because their largest and smallest values have ratio less than
two. For two terms of the same type, equality forces identical
parameters. Across types we need $ut=vt'$ exactly. The argument
in Section 5 matches two values of $ut-vt'$ and gives no reason
one should be zero. Substituting $t=vz$, $t'=uz$ into the two
edge tests leaves simultaneous prime conditions in one variable.
In fact the prescribed progressions deliberately exclude that
equality modulo $p_0$. Even if we remove this prescription, the
common first vertex at $vz$ and $uz$ gives two distinct candidates. See also the
[shared-prime identities](experiments/adjacent/returns/shared.md)
for some three-candidate versions. Infinitude of strict returns
with just the two unit signs remains open here.
