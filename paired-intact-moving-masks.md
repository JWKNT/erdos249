# The same deleted positions at adjacent starts

Work at frequency one throughout, with the actual
[disjoint trial](paired-disjoint.md#1-the-statistic).
Consider deleting arbitrary subsets of a final interval
of common slots. We show that large means at two consecutive
starts force the two choices to delete the **same physical
inputs** up to a short terminal interval. This holds
simultaneously for all choices of the two subsets, even if
they are chosen after seeing the means.

In particular, on every pair of consecutive starts there is
one start with both moduli below $.830$ for more than
$66\%$ of all subsets at once, with the subsets specified in
advance. We can also test **all** subsets whose first deletion
is outside the short terminal interval at a common start in
each run of $O(\sqrt m)$ starts. These comparisons keep the
true omitted phases unchanged. If one such deletion has
modulus at least $.830$, we obtain fixed gains for the
**unmodified** test at that start and both neighbors.
We cannot force such a large deletion mean.

## 1. Statement

Use [the notation of Neighbors](paired-intact-neighbors.md#1-changes-at-a-bounded-number-of-boundaries).
Fix
$$
  0<\gamma<\sqrt{.8/6},\quad D_0=\lfloor\gamma\sqrt m\rfloor,
  \quad a=m-D_0,\qquad b=m-\lceil 3\log_2m\rceil .
$$
Take any legal step and gap. At a physical start $t$ choose
any set $S\subseteq[a,L]$ of integers, possibly empty.
We delete $S$ at both lengths in all columns. In particular
we retain every term of every slot outside $S$.
For $i=0,1$ define the actual and complete comparisons by
$$
 \begin{aligned}
  V(y)&=\sum_{1<d<y,\ d\mid y,\ (y/d,\Pi)=1}\varphi(d),\qquad
  B_k^S(y)=\sum_{\substack{1\le j\le k\\j\notin S}}2^{-j}V(y+j),\\
  A_i^S(t)&=\Delta_h\Delta_G B_L^S(t+2rh)
               -\Delta_h\Delta_G B_m^S(t+ih),\\
  Y_i^S(t)&=\Delta_h\Delta_G B_\infty^S(t+2rh)
               -\Delta_h\Delta_G B_\infty^S(t+ih).
 \end{aligned}
$$
Here $h=2p_*\Pi$, $\Delta_c F(y)=F(y+c)-F(y)$.
Use all rows $N\le r<2N$, $N=\lfloor X^{.8}\rfloor$.
The true omissions $U_i=A_i^S-Y_i^S$ do not depend on $S$.

Give $\mathcal R_t$, the prime incidences through
$Y_{\rm low}=m\exp(2\sqrt{\ln m})$ at the four remote
inputs for every slot in $[a,L+\lceil4\sqrt{\ln m}\rceil]$.
Write $e(x)=\exp(2\pi i x)$ and set
$$
 M_S(t)=\max_{\substack{i=0,1\\ Z=A_i^S,Y_i^S}}
          \mathbb E_r|\mathbb E_r[e(Z(t))\mid\mathcal R_t]|.
$$

**Theorem.** Let $q=0$ or $1$. Suppose $t,t+q$ are in
the scan and $S,T\subseteq[a,L]$ satisfy
$$
          S\cap[a,b]\ne (q+T)\cap[a,b].                       \tag{1}
$$
Then for every sufficiently large scale
$$
 \boxed{\begin{aligned}
   M_S(t)+M_T(t)&<2\cdot.642 &&(q=0),\\
   2M_S(t)+M_T(t+1)&<3\cdot.830 &&(q=1).
 \end{aligned}}                                                \tag{2}
$$
The thresholds are uniform for fixed $\gamma$, including
over the choice of $S,T$.

### Consequences for the original comparison

Call a set high at $t$ if $M_S(t)\ge .830$. All high sets
at a given start agree through $b$. If any high set meets
$[a,b]$, then
$$
        M_\varnothing(t)<.454,\qquad
        M_\varnothing(t-1),\ M_\varnothing(t+1)<.830             \tag{3}
$$
for the neighbors in the scan. Indeed (1) holds against
the empty set in both orders at the same start, and against
the empty set at the next start. At the preceding start
one must check the end of the interval. If the first deletion
is exactly $b$ at $t$, it occurs at index $b+1$ relative
to $t-1$. The proof of (2) also works with $b$ replaced
by $b+1$, since $m-(b+1)=(3+o(1))\log_2m$. This gives
the remaining bound in (3).

In particular both original cosine means beat their true
omitted means by more than $.380$ at the middle start and
by more than $.0049$ at the neighbors, by
[the omission estimate](paired-poisson.md).
Conversely if $M_\varnothing(t)\ge .830$, all sets meeting
$[a,b]$ give $M_S(t)<.454$.

### Simultaneous sets at a common start

Consider a run where at each start we can choose a high set
meeting $[a,b]$. By (1)–(2), the first deletion has the same
physical position $t+\min S$ throughout the run, so its slot
number decreases by one at every step. Hence in every
$b-a+2$ consecutive starts, at some start **every** set
meeting $[a,b]$ gives $M_S<.830$.

More generally, fix $k\ge2$. Prescribe all sets with
$\min S\le b$ and $\min S-a\not\equiv k-1\pmod k$.
In every $k$ consecutive starts, some start gives
$M_S<.830$ for all these sets. Otherwise the first deletion
would traverse all residues. The prescribed fraction among
the $2^{L-a+1}$ sets is
$$
   \sum_{\substack{0\le j\le b-a\\j\not\equiv k-1\bmod k}}2^{-j-1}
          =1-\frac1{2^k-1}+O(2^{-(b-a)}).
$$
For $k=2$ it tends to $2/3$. Every one fixed set meeting
$[a,b]$, irrespective of this residue restriction, gives
$M_S<.830$ at one of each two consecutive starts, by (2)
with $S=T$.

## 2. The only new inputs come from the symmetric difference

By [Neighbors §2](paired-intact-neighbors.md#2-eliminating-the-initial-angle),
the finite and complete mean conditional moduli at each start
differ by $o(1)$. This is uniform over $S$ since the omission
is unchanged. The complete references differ only by a
deterministic rotation. Write $x=Y_0^S(t)$, $y=Y_0^T(t+q)$.
The original complete comparison doubles under advancing
one start, modulo one. Consequently
$$
  y-2^q x\equiv c+
    \sum_{j\in E}\sigma_j2^{q-j}\sum_{u,v=0}^1(-1)^{u+v}
          V(z_{juv})\pmod 1,                                   \tag{4}
$$
where $E=S\triangle(q+T)$, $\sigma_j=\mathbf1_{j\in S}-
\mathbf1_{j\in q+T}$, $z_{juv}=t+j+(2r+u)h+vG$,
and $c$ is deterministic.

Choose record-dependent rotations attaining the mean
conditional moduli separately at $t,t+q$. Projecting onto
these directions, as in Neighbors, gives
$$
 \frac{2^q M_S(t)+M_T(t+q)}{2^q+1}
     \le \mathbb E_r F_q(y-2^qx+\omega)+o(1),\qquad
 F_q(v)=\cos\frac{2\pi\|v\|}{2^q+1},                           \tag{5}
$$
where $\|v\|$ is distance to the nearest integer and $\omega$
is a function of $\mathcal R_t,\mathcal R_{t+q}$. For $q=0$
the maximum is the length of the average of two units at the
indicated spacing. For $q=1$ this is the weighted maximum
proved there.

## 3. Simultaneous prime observations on the final interval

Use a cap
$$
           Y_j=2^{m-j}m^2
$$
at each of the four inputs for $j\in E$. Freeze the real
prefactor at $r=N$ in the Euler product for $V$, truncating
that product at $Y_j$ but always keeping the deterministic
step prime $p_*$ if applicable. Exactly as in
[Neighbors §4](paired-intact-neighbors.md#4-the-actual-boundary-terms),
the total error in (4) in mean absolute value is
$$
   \ll \sum_{j\in E}2^{m-j}\left(Nh/X+Y_j^{-1}
                            +(\ln m)/N\right)=o(1).
$$
The functions in (5) are Lipschitz.

At each nondeterministic prime $p$ collect all requested
residues of $r$, including both records in (5), merging
coincidences. Let $\nu_p$ be their number. Write $C,C'$
for the products of hit primes on the rows and in the
independent residue model respectively, with the samples
independent. For any fixed $6\gamma^2<\beta<.8$, the total
variation of the entire observation law from the independent
residue model satisfies
$$
     d_{\rm TV}\le\Pr\{C(C')^2>X^\beta\}+o(1).                 \tag{6}
$$
We justify the larger numbers of classes in this use of
[Neighbors (5)](paired-intact-neighbors.md#3-a-comparison-of-residue-records).
Use $X^\beta$ there in place of $D_*$. The Selberg calculation
is identical. For squarefree $d$ put $\nu(d)=\prod_{p\mid d}\nu_p$,
so that
$$
 \sum_d\frac{\nu(d)}d
     =\prod_p(1+\nu_p/p)
     \le\exp(O(\sqrt m\ln m))=X^{o(1)}.
$$
Here $\nu_p\ll\sqrt m$ and all caps are below $X$.
For a prescribed product $C\le X^\beta$ the square has
indices $l,k\le W=(X^\beta/C)^{1/2}$. Over all choices of
classes the rounding error for this product is bounded by
$$
  N^{-1}\nu(C)\left(\sum_{l\le W}\nu(l)\right)^2
       \le N^{-1}\nu(C)(X^\beta/C)X^{o(1)} .
$$
Indeed the class count at $[l,k]$ is at most $\nu(l)\nu(k)$.
Summing over $C$ proves (6).

In the model
$$
 \mathbb E\log_2 C'
   =\sum_p\nu_p\frac{\log_2 p}p
   \le 4\sum_{j=a}^{L+1}(m-j)+O(\sqrt m\ln m)
   \le (2\gamma^2+o(1))m.
$$
Indeed each address contributes at most its log cap plus
$O(1)$ by prime summation. The extra low records cost
$O(\sqrt m\ln m)$. Independence bounds the variance by
$O(\sqrt m)$ times the mean since the largest log cap is
$O(\sqrt m)$. These first two moments for $\log_2 C$ agree
with the model up to $o(1)$ by CRT for one and two primes.
There are only $2^{O(\sqrt m)}$ pairs of residue tests.
Chebyshev's inequality now makes the right side of (6) $o(1)$.
In particular we may use the independent residue model in (5)
for any pair of rotations, at a uniform cost $o(1)$.

## 4. The first differing position

Let $j_*=\min E$ and $u_*=m-j_*$. By (1),
$u_*\ge 3\log_2m$, or $u_*\ge3\log_2m-1$ in the extended
version used for (3). Use dyadic prime intervals inside
$$
       [Z,2^{.99u_*}],\qquad
       Z=\max(Y_{\rm low},2^{u_*/3}).
$$
Only four addresses, those at $j_*$, need fresh primes.
For each prime of these intervals other than $p_*$ we
can replace their hits by independent Bernoulli variables
of parameter $1/p$, independent also of the remaining
addresses of (4). We explain the $o(1)$ cost since the
number of other positions can grow.

There are $O(u_*)$ differences of an address at $j_*$ from
any other address in (4). Each is constant on the progression,
nonzero by the legal step condition and $O(X)$. The sum of
reciprocals of primes above $Z$ dividing any such difference
is $O(u_*m/Z)=o(1)$. For $u_*\le 9\log_2m$ use $Y_{\rm low}$
in this estimate, otherwise $2^{u_*/3}$. At these primes
replacing just the four hits costs $O(1/p)$ each, by the
probability of any such hit in either model. Elsewhere
these four classes are mutually exclusive and disjoint
from all remaining classes. Separating them costs
$O(u_*/p^2)$ per prime, by the sum of pairwise products
of probabilities involving one of the four classes.
The sum is $o(1)$. The low records request no primes in
the open range above $Z$.

Now apply the [one-prime argument](paired-intact-neighbors.md#5-one-hidden-prime-at-the-first-boundary).
The four addresses have individual caps above $2^{.99u_*}$.
With probability at least $1-(100/297)^4-o(1)$, some one
of them has exactly one hit in some complete dyadic interval.
This follows by Mertens' theorem since
$\ln Z\le(1/3+o(1))u_*\ln 2$, and the sum of the squared
dyadic reciprocal masses tends to zero. Hide the identity
of that prime as there, disclosing counts before selecting
the address and interval. In the argument of $F_q$ its only
nonconstant term is $T_*/p$ with
$$
           2^{u_*}/\ln Y_{j_*}\ll |T_*|\ll 2^{u_*}.
$$
Indeed the coefficient in (4) is nonzero and Mertens bounds
the product of all remaining Euler factors from below.

For a fixed nonzero harmonic $k$ and the chosen interval
$[Q,2Q)$, the bounds
$Q^{.005}\le |kT_*|/Q\le Q^4$ hold uniformly for large
scales, since $\ln Y_{j_*}=O(u_*)$. Thus the
[reciprocal prime sum](carry-density.md#2-an-exponential-sum-over-primes)
with partial summation for the conditional weights $1/(p-1)$
gives the uniform integral of $F_q$ plus $o(1)$ by
trigonometric approximation. On failure use $F_q\le1$.
The resulting upper bound in (5) is
$$
     I_q+(1-I_q)(100/297)^4+o(1),\qquad
     I_0=\frac2\pi,\qquad I_1=\frac{3\sqrt3}{2\pi}.
$$
These are below $.642$ and $.830$, respectively, proving
(2). For the two unchanged lists $E$ is empty and there
is no prime in (4) to vary.
