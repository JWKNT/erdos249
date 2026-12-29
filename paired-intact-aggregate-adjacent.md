# Conditioning on two adjacent Möbius cutoffs

Fix one row and one reference of the odd pairing. Apply
the same random binary coefficients to consecutive starts
at two adjacent squarefree Möbius cutoffs. At each cutoff
record a single congruence of the large-divisor contributions.
We condition on **both** congruences, with arbitrary prescribed
residues.

The corrected small-divisor sums have two different scales.
Their common component retains the original actual-minus-omitted
turns. Their difference cancels those turns and fluctuates
on a smaller scale. Without any irrationality assumption,
even after the two residues are given, every tested integer
linear combination retaining a nonzero multiple of the original
discrepancy has probability at most $X^{-1/4+o(1)}$ in any
arc on the smaller scale. This separation of directions allows
the actual and omitted turns themselves to coincide.

## 1. Joint local law

Use [Aggregate Law §1](paired-intact-aggregate-law.md) with
a legal gap $G$, physical step $h=2p_*\Pi$, row
$N\le r<2N$ and reference $i\in\{0,1\}$. Put
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\qquad
 I=[2.557X,2.633X]\cap\mathbb Z,\quad a=\min I,\quad n=|I|,\\
 \mathcal B(U)=(U^h-1)(U^G-1)(U^{2rh}-U^{ih}),\quad
 (Uf)(t)=f(t+1),\quad B=\mathcal B(2),\quad
 e(x)=\exp(2\pi\mathrm i x).
 \end{gathered}
$$
Use the original first harmonic. The actual proper-divisor
turn $A_i(t,r)$ minus its true omitted turn $U_i(t,r)$ is
$$
 Y_t=A_i(t,r)-U_i(t,r)\equiv-2^t BS\pmod1,\qquad
       S=\sum_{j\ge1}\varphi(j)2^{-j}.
$$

Fix $0<\delta<1/2$, put $A=\exp(X^\delta)$ and allow
all integers $3m\le K\le X^\delta$. Set $Q=2^K$.
Use adjacent cutoffs $D,D+1$, both squarefree in
$[.01\sqrt X,.011\sqrt X]$. There are $\gg\sqrt X$
such pairs by excluding squares of primes up to a fixed
$P_0$ by CRT with density $\prod_{p\le P_0}(1-2/p^2)$
and paying $O(1/P_0)+o(1)$ for the rest by counting multiples.

At cutoff $D$ put
$$
 \begin{aligned}
 C_D&=\sum_{d\le D}\frac{\mu(d)2^d}{(2^d-1)^2},
                 &\theta_t&=-2^t B C_D,\\
 R(x)&=\mathcal B(U)
      \left(\varphi(x)-\sum_{d\mid x,\ d\le D}\mu(d)x/d\right),
                 &z_t&=Q^{-1}\sum_{j\ge1}2^{-j}R(t+K+j),\\
 c_t&=\sum_{j=1}^K2^{K-j}R(t+j)\pmod Q,
                 &\theta_t-c_t/Q&\equiv Y_t+z_t\pmod1 .
 \end{aligned}                                                  \tag{1}
$$
The last identity follows by Möbius inversion as in
Aggregate Law (1). Use primes on quantities for cutoff
$D+1$ and $\Delta$ for the forward difference across
these cutoffs. With independent fair bits $\xi_t$,
the **same** at both cutoffs, write
$$
 \mathcal T=\sum_{t\in I}\xi_t\theta_t,\qquad
 C=\sum_{t\in I}\xi_t c_t\bmod Q,\qquad
 W=\sum_{t\in I}\xi_tY_t .
$$
Set
$$
 \mu_0=\tfrac12\sum z_t,\quad s^2=\tfrac14\sum z_t^2,\qquad
 \nu_0=\tfrac12\sum\Delta z_t,\quad
                  v^2=\tfrac14\sum(\Delta z_t)^2 .
$$
For a random turn $V$, let $\mathcal Q_V(d)$ be the
supremal mass of an arc of length $d$. Define
$$
 \mathcal R(V,w,d)=
 \begin{cases}
 \mathcal Q_V(\max(d,w))\min(1,d/w),&0<w\le1,\\
 d/w,&w>1.
 \end{cases}
$$

**Theorem.** Apart from $o(\sqrt X)$ adjacent pairs,
simultaneously for all stated $K$ and all residues
$b,b'\bmod Q$,
$$
    s=X^{1+o(1)}/Q,\qquad v\asymp X^{3/4}/Q,\qquad
   \Pr(C=b,C'=b')=Q^{-2}(1+O(e^{-m^2})).                       \tag{2}
$$
In this cell denote conditional probability by $\Pr_b$.
Compare the corrected sum and its jump
$$
 E=\mathcal T-b/Q,\qquad J=\mathcal T'-\mathcal T-(b'-b)/Q
$$
with the random variables
$$
 E_0=W+\mu_0+s\mathcal N,\qquad J_0=\nu_0+v\mathcal N',
$$
using the **unconditional** $W$ and two independent standard
normals independent of $W$. For circle arcs $I_j$ of lengths
$u_j\ge1/A$,
$$
 \Pr_b(E\in I_1,J\in I_2)
     =\Pr(E_0\in I_1)\Pr(J_0\in I_2)
       +o\big(\mathcal R(W,s,u_1)\min(1,u_2/v)\big).             \tag{3}
$$
For every nonzero integer pair $(L,M)$ with
$\max(|L|,|M|)\le A$, set $\sigma^2=L^2s^2+M^2v^2$.
Then
$$
 \Pr_b(LE+MJ\in I_3)=
    \Pr(LE_0+MJ_0\in I_3)+o(\mathcal R(LW,\sigma,u_3)).       \tag{4}
$$
All bounds are uniform. The exceptional cutoffs may depend
on the trial, row and reference. The arcs and slopes may be
chosen after seeing both residues.

In particular a jump interval of model probability
$\gg\min(1,u_2/v)$, even one much narrower than $v$,
leaves the same first-coordinate profile to error
$o(\mathcal R(W,s,u_1))$. Also
$$
   \boxed{\displaystyle
      \sup_{|I_3|\le c v}\Pr_b(LE+MJ\in I_3)
                         \le X^{-1/4+o(1)}\qquad (L\ne0) .}   \tag{5}
$$
Indeed for fixed $c>0$ test arcs of length $cv$, eventually
$\ge1/A$, using $\sigma\ge s$ and the density bound
$O(1+1/\sigma)$ of a wrapped normal. If $L=0$ only bounded
nonzero multiples of $J$ can have nonvanishing concentration
at this scale, and $M=1$ attains it. Thus a linear combination
of the two corrected sums can concentrate at the jump scale
only by cancelling $W$.

The exponent $1/2$ in the range of $\delta$ is sharp by
§7. Section 6 describes $W$ by one finite subgroup and
a uniform real drift, or by Haar measure. Across all trials
and nearby scales these data are constrained by a single
rational approximation to $S$.

## 2. The inverse estimate with the jump retained

Use $R_t^+=R_D(t+K+1)$ and $J_t^+=\Delta R_t^+$
on the consecutive pairs $t,t+1\in I$.
Discard $D$ if either index divides $Gh(2r-i)$ or any
nonzero exponent difference of $\mathcal B$. This loses
$X^{o(1)}$ cutoffs. At $d=D+1$, every term of $J_t^+$
is supported on a class
$$
                       d\mid t+K+1+\omega
$$
for an exponent $\omega$ of $\mathcal B$. These classes
are disjoint. On any one the values of $J_t^+$ are
$\pm u$ with fixed sign and $u$ ranging over $\asymp
\sqrt X$ consecutive integers of size $\asymp\sqrt X$.
In particular
$$
       |\operatorname{supp}J^+|\ll \sqrt X,\qquad
       \|J^+\|_2\asymp X^{3/4}.
$$

Fix $\delta<\tau<1/2$ and $T=X^{\tau/2}$. For all but
$o(\sqrt X)$ pairs we claim, for every real $\beta,\chi$,
$$
 \sum_{t,t+1\in I}\|\beta R_t^++\chi J_t^+\|^2
       \le16T^2
 \quad\Longrightarrow\quad
 \|\beta\|\le X^{-1+\tau/2+o(1)},\qquad
 \|\chi\|\le X^{-3/4+\tau/2+o(1)}.                              \tag{6}
$$
Here scalar distances are circular and vector norms are
Euclidean. For the first assertion shift the index to
$t'=t+K-5m$ and use only $2.57X\le t'\le2.59X$,
available for every $K$. On this fixed subinterval use
$R(t'+5m+1)$ with entries set to zero on the support
of its jump. Call the resulting integer vector $V_D$.
By [Aggregate Inverse §§1–2](paired-intact-aggregate-inverse.md)
its norm is $X^{1+o(1)}$ apart from $o(\sqrt X)$ cutoffs.
Indeed removing $O(\sqrt X)$ entries bounded by
$X^{1/2+o(1)}$ costs at most $X^{3/4+o(1)}$ in norm.

Choose
$$
 \max(.25,\tau)<a_0<b_0<1/2,\qquad u>1/4,\qquad
                   \tau+2u<1/2+a_0 .
$$
Partition the band into blocks of length $\lfloor X^{b_0}\rfloor$.
For $D_1<D_2$ in the same block with $D_2-D_1\ge X^{a_0}$,
the difference $V_{D_2}-V_{D_1}$ has isolated jumps at
$\gg X^{.5+a_0}$ positions in total.
Indeed use the squarefree $d$ with $D_1+1<d\le D_2$
avoiding divisors of nonzero exponent differences. There
are $\gg X^{a_0}$ by elementary squarefree counting with
error $O(X^{1/4})$. At a fixed exponent take the consecutive
quotients for $d$ as above, forbidding all hits at other
indices $d'$ of the block extended by one on the right.
This includes $D_1+1,D_2+1$ so neither vector suffers
erasure. The loss per $d$ is
$$
    \ll \sum_{d'\ne d}(1+\gcd(d,d'))
      \le X^{b_0+o(1)}=o(\sqrt X)
$$
as in Aggregate Inverse §2, leaving the signed quotient
as the difference. Outside the union of all hits in the
extended block, of size $O(X^{.5+b_0})$, all its vectors
have the same entries.

If $\|\beta\|>4X^{\tau/2}/\|V_D\|_2$ in (6), some
nonzero entry of $V_D$ gives by weighted averaging
a rational approximation
$$
       |\beta-b_D/q_D|\le 4X^{\tau/2}/\|V_D\|_2,\qquad
                       2\le q_D\le X^{.5+o(1)}
$$
in lowest terms. Outside $O(X^{\tau+2u})$ positions
the distance for $\beta V_D(t)$ is at most
$X^{-u}/4$. Since $u<.5-\tau/2$, the corresponding
rational distance is below $X^{-u}/3$.

For $q_D\le X^u$ this gives exact divisibility by
$q_D$. The small denominators on mutually separated
cutoffs must be coprime by isolated jumps, since
$\tau+2u<.5+a_0$. In fact the jump may avoid
multiples of any common prime on a positive proportion
of its consecutive quotients, even after the other
jump exclusions. There are fewer than $m$ such
mutually separated cutoffs. Outside the combined
exceptions for $m$ cutoffs and all hits of the block
there must still be a common nonzero entry by the
norm lower bound, since the deleted squared norm
is $O((mX^{\tau+2u}+X^{.5+b_0})X^{1+o(1)})=o(X^{2-c})$
for some $c>0$. That entry cannot be divisible by a
product of size $2^m$ or more.

For $q_D>X^u$ there are at most
$$
 O((1+X^{.5+o(1)}/q_D)(1+q_D X^{-u}))
                     \le X^{.5-u+o(1)}
$$
distinct allowed entries. Two separated cutoffs of
this type would allow $X^{1-2u+o(1)}=o(\sqrt X)$
distinct differences. Yet at least one retained jump
loses at most $O(X^{\tau+2u-a_0})=o(\sqrt X)$
further positions, and so yields $\gg\sqrt X$
distinct differences. This contradiction proves that
only $O(m X^{a_0})$ offending cutoffs per block are
possible. This establishes the first bound in (6).

On the support of $J^+$ the squared cost of the centered
lift of $\beta$ is now $O(X^{-1/2+\tau+o(1)})$. Thus
$\sum_j\|\chi j\|^2=O(T^2)$ over an interval of
$k\asymp\sqrt X$ consecutive quotients. The geometric sum
has magnitude at least $k-O(T^2)$, giving $\|\chi\|\le1/k$.
Taking differences at distance $\lfloor k/4\rfloor$ and
summing gives $k\lfloor k/4\rfloor^2\|\chi\|^2\ll T^2$,
as required.

Finally $Q(2z_t-z_{t+1})=R_t^+$, so $6Qs\ge\|V_D\|_2$,
and likewise $6Qv\ge\|J^+\|_2$. The opposite bounds use
the pointwise divisor estimate and the jump counts above,
summed with geometric weights through lag $10m$. Later
lags are negligible by polynomial growth as in Aggregate
Law §2. This gives the scales in (2), and
$$
 \begin{gathered}
 \max|z_t|\le X^{.5+o(1)}/Q,\qquad
 \max|\Delta z_t|\ll\sqrt X/Q,\qquad
             \sum|\Delta z_t|\ll X/Q,\\
    \sum|z_t\Delta z_t|\le s v X^{-1/4+o(1)}.
 \end{gathered}                                                \tag{7}
$$

## 3. Frequencies after conditioning

Put $H=A^{10}$. For integers $|l|,|h'|\le H$ and
$-Q/2<k,k'\le Q/2$ write
$$
       F=l\theta+h'\Delta\theta-(kc+k'\Delta c)/Q.
$$
Discarding another $o(\sqrt X)$ pairs we claim
$\sum_{t\in I}\|F_t\|^2>T^2$ whenever
$(l,h')\ne(k,k')$ as integer pairs.

Otherwise apply (6) to the doubling difference
$F_{t+1}-2F_t$, using $c_{t+1}-2c_t\equiv R_t^+\bmod Q$
and the doubling of $\theta_t,\Delta\theta_t$. Then by (7)
$$
     \max|kz_t+k'\Delta z_t|\le X^{-1/4+\tau/2+o(1)}=o(1).
$$
By (1) the doubling phase
$$
             (l-k)\theta+(h'-k')\Delta\theta+kY
$$
has distance at most $1/8$ at all but $O(T^2)$ positions.

Use blocks of length $\lfloor X^\gamma\rfloor$ with
$0<\gamma<.5-\tau$. Suppose three failing pairs with
disjoint endpoints lie in one block of starting cutoffs,
allowing each its own $K$. They have a common good run
of length $n_0\gg X/T^2$, so at its first position $t_*$
all three distances are at most $2^{-n_0}$. As in Aggregate
Law §3 take integers $b_j=O(H^2)$, not all zero,
annihilating the three $k_j$ and the three $l_j-k_j$
as two linear equations. The common $Y$ disappears, giving
$$
 \left\|2^{t_*}B\sum_{j=1}^3 b_j
      ((l_j-k_j) C_{D_j}
         +(h'_j-k'_j)(C_{D_j+1}-C_{D_j}))\right\|
                          \ll H^2 2^{-n_0}.
$$
The common prefix of the Möbius sums cancels. All remaining
denominators divide a product of size $2^{O(X^{.5+\gamma})}$,
so the rational is an integer. Take the last pair with
$b_j\ne0$. If $h'_j-k'_j\ne0$, the final nonzero jump has
index $d=D_j+1$. Otherwise it has index $d=D_j$ by
disjointness and $l_j-k_j\ne0$. As in
[Aggregate Precision §3](paired-intact-aggregate-precision.md)
the product of full prime powers in $2^d-1$ at primes
where two has order $d$ has binary logarithm
$\varphi(d)+O(\ln d)=X^{.5+o(1)}$.
These primes do not divide $B$ by the exclusions of §2,
or earlier denominators. The final coefficient has size
$O(H^3)$, too small to cancel this denominator. This
contradiction leaves at most four failing pairs per block.

Write
$$
 P(u)=\prod_{t\in I}\frac{1+e(u_t)}2,\qquad
 |P(u)|\le\exp\left(-2\sum_{t\in I}\|u_t\|^2\right).
$$
Fourier inversion on $C,C'-C$ now gives the residue
law of (2) and
$$
   \mathbb E_b e(l E+h'J)
      =\mathbf1_{\{-Q/2<l,h'\le Q/2\}}
            P(lY+u)+O(e^{-T^2}),\qquad u=lz+h'\Delta z .       \tag{8}
$$
Indeed each of the $Q^2$ off-diagonal terms costs at most
$e^{-2T^2}$, and the phase from the prescribed residues
cancels on the diagonal.

Call $|l|s,|h'|v\le T$ the low range. It lies within
the indicator in (8). Outside it (8) is $O(e^{-T^2})$.
To see this, suppose the indicator is one and
$\sum\|lY_t+u_t\|^2\le T^2$. Applying (6) again gives
$\max|u_t|\le X^{-1/4+\tau/2+o(1)}$. Remove the $O(T^2)$
positions where $\|lY_t\|>1/8$ and the last $10m$ positions
of each remaining run. The removed squared norm of $u$
is $O(T^2 m X^{-1/2+\tau+o(1)})=o(T^2)$. At surviving
positions $\|lY_t\|\le2^{-10m}$ by doubling, whereas
$\|u\|_2^2\ge(4-o(1))(l^2s^2+(h')^2v^2)$ by (7).
This is impossible outside the low range.

## 4. The unconditioned word and a partition of its bits

Writing $\alpha=Y_a\bmod1$, the independent fair bits give the exact identity
$$
        W\ \stackrel{\rm law}{=}\ \alpha J_*,\qquad
          J_*\text{ uniform on }\{0,\ldots,2^n-1\}.            \tag{9}
$$
There are two cases.

* **No approximation.** If
$$
       \|l\alpha\|>2^{-n}H^{10}\qquad(1\le l\le H),           \tag{10}
$$
then the absolute values of all these Fourier coefficients
of $W$ are at most $H^{-10}$ by the geometric sum.
* **A unique approximation.** Otherwise there is a unique
reduced $p/q\bmod1$, $1\le q\le H$, with
$\alpha=p/q+\zeta\bmod1$, $|\zeta|\le2^{-n}H^{10}/q$.
Indeed reduce any approximation contradicting (10), and
use separation of distinct reduced fractions. In this
case $W$ can be coupled to
$$
        W_0=V_q+2^n\zeta\,V,                                  \tag{11}
$$
where $V_q$ is uniform on $q^{-1}\mathbb Z/\mathbb Z$ and
$V$ is independent uniform on $[0,1]$, with mean circular
error $O(2^{-n}H^{10})$. To see this, write
$J_*=q\lfloor 2^n V/q\rfloor+J_q$ with independent
$J_q$ uniform on $\{0,\ldots,q-1\}$, correcting its law
at total variation cost at most $q/2^n$. Take
$V_q=pJ_q/q\bmod1$ and use $q|\zeta|\le2^{-n}H^{10}$.

We later use the arc smoothing of
[Aggregate Law §5](paired-intact-aggregate-law.md), with
width $A^{-4}$ and truncation $A^7$. On one axis the
absolute coefficient sum is $O(1+\ln A)$, with tail
$O(A^{-6})$. In particular under (10),
$\mathcal Q_{LW}(d)\ll d$ for $0<|L|\le A$, $d\ge1/A$,
since all retained nonzero frequencies after multiplication
are at most $H$ in magnitude. The same holds for any turn
with all those Fourier coefficients bounded by $H^{-8}$.

### Reserving a short set of digits

There is a deterministic set $D_*$ of at most two
intervals of length $O(X^\delta)$ each such that the
turn
$$
                 W_D=\sum_{t\in D_*}\xi_tY_t
$$
satisfies
$$
  \mathcal Q_{L W_D}(d)\ll \mathcal Q_{L W}(d)
     \qquad(\exp(-X^\delta)\le d\le1,\quad
                    |L|\le\exp(X^\delta)).                    \tag{12}
$$
Here $L$ is an integer as in (4), including one for
the first marginal. Put $m_*=\lceil100\log_2 H\rceil$,
with $H$ from §3.

Under (10), some block of $m_*$ consecutive bits beginning
at $t$ satisfies
$$
          \|lY_t\|>2^{-m_*}H^8\qquad(1\le l\le H).
$$
Otherwise at every possible block start the turn is within
$2^{-m_*}H^8$ of a rational of denominator at most $H$.
Successive rationals must double exactly modulo one by
separation. Consequently the errors double as real numbers.
At the first start their size is at most $2^{-n}H^8$,
contrary to (10) after multiplying by the first denominator.

Take this block for $D_*$. Then (12) follows from its
geometric sum and the preceding smoothing for $L\ne0$;
$L=0$ is immediate.

In the other case take the first and last $m_*$ bits.
In (9) the first bits determine the low part of $J_*$,
which supplies a uniform residue modulo $q$ independent
of the other bits at total variation cost $q2^{-m_*}$.
The last bits approximate $2^{-n}J_*$ by a uniform real
on $[0,1]$ with error $O(2^{-m_*})$, using independent
jitter. Thus both $W_D$ and $W$ can be coupled to (11)
with mean circular error $O(H^{10}2^{-m_*})$, even
conditioning arbitrarily on the middle bits. The unknown
middle residue merely translates the uniform subgroup
by one of its elements. Multiplying by $L$, applying
Markov at distance $d/4$, and using
$\mathcal Q_{LW}(\min(2d,1))\le2\mathcal Q_{LW}(d)$ and
$\mathcal Q_{LW}(d)\ge d$ prove (12).

Include $D_*$ in the exceptional set from the start.
Its contributions to the two centered shifts, in units
$s,v$, are $o(1)$ **deterministically**, since
$X^\delta X^{-1/2+o(1)}=o(1)$ and each of the two
intervals has jump sum $O(\sqrt X/Q)$ by §2. At any lag
through $10m$ each column has at most one jump per interval.

### Replacing most bits by independent copies

Use subscripts $E,B$ on $s,v,P$ to restrict their defining
sums or products to the corresponding sets below.

We will partition $I$ into $E_*\supset D_*$ and
$B_*=I\setminus E_*$ such that
$$
 \begin{gathered}
        s_E/s,\ v_E/v=o(1),\\
  P(lY+u)=P_E(lY+u)P_B(lY)P_B(u)
                              +O(\exp(-c T^2))                 \tag{13}
 \end{gathered}
$$
for every $|l|s,|h'|v\le T$, where $u=lz+h'\Delta z$
as before. The partition may depend on the cutoff, but
not on the tested frequencies or the bits.

If no $1\le l_0\le T/s$ has
$\sum_t\|l_0Y_t\|^2\le100T^2$, take $E_*=D_*$ and
observe that for every nonzero $l$ in range, both products
in (13) are exponentially small. Indeed the circular norm
of $lY$ exceeds $10T$, while $\|u\|_2\le4T$ even before
restriction to $E_*$. When $l=0$ the identity is exact.
Otherwise fix one
such $l_0$, in particular $l_0<Q$. Delete from $I$
into $E_*$ the reserved positions and those with
$\|l_0Y_t\|>1/8$. In each of the resulting $O(T^2)$
intervals delete also the last $\lceil100T^2\rceil$
and first $K$ positions, or the entire interval if shorter.
At the remaining positions,
$$
   Y_t=p_t/l_0+O(\exp(-50T^2))\pmod1,
       \qquad p_{t+1}\equiv2p_t\pmod {l_0}
$$
on each interval, by doubling on the previous untrimmed run.
The reduced denominator $q_j$ is a constant odd divisor
of $l_0$ throughout interval $j$, since the first $K$
doublings absorb the dyadic part. In every low frequency
product we can replace these $Y_t$ by $p_t/l_0$ at cost
$O(\exp(-40T^2))$, using
$\ln Q=o(T^2)$. We do so for the rest of the construction.

We now extract $\lceil T^2\rceil$ disjoint groups of
bits from the starts of the remaining intervals. Before
each extraction discard any interval remnants shorter
than $1000(K+100m)$. Denote by $g_i$ the least common
multiple of the available $q_j$ at extraction $i$,
using one for the empty list. Thus $g_i\mid l_0$,
and later least common multiples divide earlier ones.

Construct one group as follows. Start with $b=1$. While
$b<g_i$ choose an available $q_j$ not dividing $b$,
put $d=q_j/(q_j,b)$ and use a block of
$\lceil\log_2 d\rceil+30m$ consecutive bits in interval $j$.
Replace $b$ by $bd$ and continue. Each chosen interval is
used at most once in this group. The sum of $\log_2 d$
over the choices is $\log_2 g_i\le K$, with at most $K$
choices. The group has $O(Km)$ bits.

Each block must avoid all positions $t$ for which
$D+1$ divides some $t+K+k+\omega$, where $1\le k\le10m$
and $\omega$ runs over the eight physical exponents.
Use the earliest possible block in the interval remnant,
discarding any positions passed over. Such a block exists
within its first $1000(K+100m)$ positions. These have
length $o(\sqrt X)$ and intersect at most eight forbidden
intervals of length $10m$ each, one per column. On every
used bit $\Delta z_t$ is negligible, indeed
$O(X^{-8}/Q)$ by summing the remaining tail.
All discards and used groups go to $E_*$.

For clarity we bound the total loss including skipped
positions. In each original remaining interval only a
prefix is eventually used or discarded. Write $F$ for
the sum of these prefix lengths. The total size of used
groups and discarded short remnants is $O(T^2 K m)$.
The prefixes intersect $O(T^2+F/\sqrt X)$ forbidden
intervals, counting all eight columns. Each nonempty
skip can be charged to a distinct such interval: it
intersects one, and the ensuing used block lies beyond
it. Each skip costs $O(K+m)$. Consequently
$$
     F\ll T^2 K m+(T^2+F/\sqrt X)(K+m)\ll T^2 K m
$$
after absorption in the first inequality.

Together with the initial deletions the exceptional set
has size $O(T^2(Km+T^2))=o(X^{1-c_0})$ for some $c_0>0$,
and is a union of $O(T^2)$ intervals.
Thus $s_E/s=o(1)$. It contains only
$O(T^2+|E_*|/\sqrt X)=o(\sqrt X)$ multiples for any
given lag and exponent above. Applying Minkowski to the
geometric tail through $10m$ and bounding the rest as
before gives $v_E/v=o(1)$.

For $g_i\nmid l$ the pure rational product on group $i$
is $O(2^{-30m})$. Indeed take the first step in that
group with $b\mid l$ but $bd\nmid l$. Over the block
the group character is a geometric progression in the
binary integer encoded by its bits, with nontrivial
frequency of denominator dividing $d$. This follows
from $q_j/(q_j,l)\mid d$ and $q_j\nmid l$. Its average
has modulus at most $d\,2^{-\lceil\log_2d\rceil-30m}$.

Adding the perturbations $u$ still gives modulus below
$1/2$ for all large $X$. In fact removing their constant
mean rotation, the change costs at most $\pi$ times
the Euclidean norm on the group by independence and
Cauchy. This norm is
$$
       O(T\sqrt{Km}\, X^{-1/2+o(1)})+o(1)=o(1)
$$
since all selected bits avoid the jump intervals and
$\delta+\tau<1$.

Let $g$ be the least common multiple of the denominators
on the final remaining set $B_*$. If $g\mid l$, all
bulk rational turns multiplied by $l$ are integral.
Thus the required factorization in (13) is exact for
the replacements. Otherwise $g_i\nmid l$ in every
group, so both products in (13) are
$O(2^{-\lceil T^2\rceil})$. Restoring the rational
replacement errors proves (13).

## 5. Filtering and comparison on arcs

Write
$$
   (Z_E,Z'_E)=\sum_{t\in E_*}(\xi_t-1/2)(z_t,\Delta z_t)
$$
and let $(\widehat Z_B,\widehat Z'_B)$ be the analogous
centered pair on $B_*$ with fresh independent bits,
independent of all original bits. By (8) and (13),
the Fourier transform of
$$
       (W+\mu_0+Z_E+\widehat Z_B,\quad
                   \nu_0+Z'_E+\widehat Z'_B)
$$
agrees with the conditional transform to $O(e^{-cT^2})$
in the low range. Use on its fresh pair, in units $s,v$,
the Fourier multiplier
$$
       \psi(x/T)\psi(y/T),\qquad x=ls,\quad y=h'v,
$$
where $\psi$ is smooth, real and even, one on $[-1,1]$
and zero off $[-2,2]$. This produces a signed density on
the plane before reducing modulo one. The transform
comparison now holds throughout the tested range. Indeed
on the support the fresh-pair transform is bounded by
$\exp(-c(x^2+y^2))$, since
$$
 \max_{t\in B_*}|x z_t/s+y\Delta z_t/v|
           \le X^{\tau/2-1/4+o(1)}=o(1)
$$
and its squared norm is $(4+o(1))(x^2+y^2)$ by (7)
and the exceptional estimates. This also controls the
transition region outside the low range.

The filtered density of the centered pair in units $s,v$
is, on $\mathbb R^2$,
$$
            \phi(z)\phi(z')+
                 o(1)(1+z^2)^{-1}(1+(z')^2)^{-1},             \tag{14}
$$
where $\phi$ is the standard Gaussian density. To prove
this, the transform on the support, before multiplying by
the smooth factors, has logarithm
$$
     \sum_{t\in B_*}\log\cos\left(\pi(xz_t/s+y\Delta z_t/v)\right).
$$
On compact sets this converges with derivatives through
order four to $-2\pi^2(x^2+y^2)$ by Taylor expansion with
maximal entry tending to zero and covariance tending to
zero. On the full support the first derivatives of the
logarithm are $O(|x|+|y|)$ by Cauchy, and its next three
orders are $O(1)$ by the squared norm bounds. Gaussian
decay therefore dominates every derivative through order
four of the filtered transform by integrable functions
independent of $X$. Dominated convergence and Fourier
inversion, integrating by parts up to twice in each
coordinate, prove (14).

Use the smoothed arc tests of §4 in one dimension or their
products in two. Every retained frequency stays within $H$
on both axes even after applying the slopes $(L,M)$.
The filtered signed law has bounded total variation by
(14), so transform comparison and truncation cost
$O((1+\ln A)^2(e^{-cT^2}+A^{-6}))=o(A^{-2})$.
All error factors in (3)–(4) are at least $A^{-2}$,
since $\mathcal Q_V(d)\ge d$ and $\sigma\le A$ eventually.

When $\sigma>1$ we compare on the line directly in Fourier
space. The filtered transform differs from the target
transform by $o(1)e^{-c'(x^2+y^2)}$ with some $c'>0$.
Indeed both have Gaussian decay, and on compact sets
convergence follows from the preceding expansion and
$\mathbb E|Z_E|/s+\mathbb E|Z'_E|/v=o(1)$ by (13).
The zero mode is exact, so the error for either smoothed
arc test is
$$
        o(u_3)\sum_{j\ge1}e^{-c'j^2\sigma^2}=o(u_3/\sigma).
$$

For rectangles and the remaining lines we use the error
envelope in (14). This is a constant times the density of
two independent standard Cauchy variables. At scale $w>0$
the expected arc probability over a random center $V$
independent of the Cauchy variable, for length $d$, is
$$
   O\big(\mathcal Q_V(\max(d,\min(w,1)))\min(1,d/\min(w,1))\big).
$$
For $w\ge1$ use the uniformly bounded wrapped density.
For $d\ge w$ condition on the Cauchy variable.
For $d<w<1$ partition real displacements in units of
$w$ into unit intervals and use the summable supremal
densities there together with
$\mathcal Q_V(\min(2w,1))\le2\mathcal Q_V(w)$.
Handle the jump axis by the simpler uniform bound
$O(\min(1,u_2/v))$. On a line the Cauchy variables
combine to one of scale $|L|s+|M|v\asymp\sigma$ by
their characteristic functions.

First absorb in (14) the shifts contributed by $D_*$,
of normalized size $o(1)$ deterministically, using the
Gaussian derivative bounds and stability of the envelope
under bounded translations. Condition on the original
bits outside $D_*$. The remaining shifts in units $s,v$
are constants with mean absolute values $o(1)$ on averaging
the conditioning data. The random contribution to $W$
is now $W_D$. Thus the envelope bound just proved, with
(12), gives exactly the error of (3) or (4) at arbitrary
translated centers, including on the smoothed arcs whose
enlarged lengths at most double.

To remove the remaining center shifts from the main term
integrate its gradient along their segment. Both derivatives
in normalized coordinates are bounded by a constant times
the product Cauchy envelope. At each point of the segment
average over the reserved bits as above. This gives the
error factor of (3) or (4) times a constant times the sum
of absolute normalized shifts. Its multiplier has mean
$o(1)$ as required.

Finally the smoothed upper and lower tests sandwich the
actual arc probabilities. Their errors against the target
law from smoothing alone are
$O(A^{-4}(1/s+1/v))$ for rectangles and
$O(A^{-4}(1+1/\sigma))$ for lines, both $o(A^{-2})$
since $Q\le A^{\ln2}$. This proves the theorem.

## 6. One rational approximation across nearby scales

In (3)–(4) we may replace the unconditional $W$ in the
main terms by (11) in the approximation case, and by
independent Haar measure in case (10). Indeed at all
frequencies up to $H$ the errors are $O(H^{-10})$
by §4. Use the same smoothed arc tests as in §5.
In particular in case (10) we get
$$
 \begin{aligned}
   \Pr_b(E\in I_1,J\in I_2)
      &=u_1\Pr(J_0\in I_2)+o\big(u_1\min(1,u_2/v)\big),\\
   \Pr_b(LE+MJ\in I_3)&=(1+o(1))u_3\qquad (L\ne0).            \tag{15}
 \end{aligned}
$$
Here the relative precision follows from §4's bounds on
$\mathcal Q_{LW}$.

For each legal trial $B$ is nonzero and
$\log_2|B|\le .075X+o(X)$ since $rh=o(X)$.
In the approximation case there is
a rational $S^\flat$ of the form
$$
       S^\flat=\frac{u}{2^a q B},\qquad
       |S-S^\flat|\le
                     \frac{H^{10}}{2^{a+n}q|B|},             \tag{16}
$$
where $a,n$ are from §1. Indeed take
$u=-p\bmod q$ and the integer lift given by
$\alpha=-2^a BS\bmod1$.

All such rationals are identical, even between any two
sufficiently large scales of ratio at most $1.0001$,
allowing all choices of parameters. Write tildes for the
other scale. Clearing
$2^{\max(a,\tilde a)} q\tilde q B\tilde B$
from the difference of the approximants gives an integer
bounded in absolute value by
$$
       2^{\max(a,\tilde a)-a-n}H^{10}\tilde q|\tilde B|
       +2^{\max(a,\tilde a)-\tilde a-\tilde n}
                     \tilde H^{10}q|B|=o(1),
$$
since $1.0001(2.557+.075)<2.633$.

This is the rational comparison of [Disjoint §5](paired-disjoint.md)
with small denominators $q,\tilde q$ also allowed. In particular
the modulus $q$ in every exceptional profile is the reduced
denominator of $2^a BS^\flat$, and every drift in (11) is
$$
                 -2^{a+n}B(S-S^\flat).
$$
These equalities are deterministic, without any independence
between trials. They also give a finite test using a common
word of the totient series. For instance replacing $S$ by
its sum through $\lfloor 3X\rfloor$ changes $\alpha$ by
$O(X2^{a+.075X+o(X)-3X})$, smaller than $2^{-n}H^{-20}$.
One may therefore test (10) with a factor-two margin by
finite arithmetic.

Consequently either $S$ is rational, or at unbounded scales
**all** trials satisfy (10). In the latter case there are
even unbounded intervals $[X_0,1.00004X_0]$ of integer
scales with this property. Otherwise every sufficiently
large such interval contains a scale of type (16), so the
ratio of consecutive such scales is at most $1.0001$.
The approximants would then coincide from some point on
and tend to $S$. On the intervals where all trials satisfy
(10), (15) holds for every choice of trial and all but
$o(\sqrt X)$ adjacent squarefree cutoff pairs for that
trial. Conversely if $S$ is rational, the discrepancy turns
vanish at every sufficiently large trial, so the first
marginal has concentration bounded below by a positive
constant on a suitable arc of length $s$, by (3). This is
incompatible with (15), since $s\ge\exp(-X^\delta)$ and
$s=o(1)$.

The argument does not exclude the common rational alternative.
Even at a single scale the shared modulus and drift are
consistent with all the arithmetic tail estimates above.

## 7. Exact resonance at the next exponent

Take $K=5m$ and put $d=D+1$ and $M_d=(2^d-1)^2$. Then
$M_d(\mathcal T'-\mathcal T)$ is an integer for every coefficient word,
by the single Möbius jump. Since $\ln M_d<.016\sqrt X$,
the direction $(L,M)=(0,M_d)$ is allowed at
height $\exp(\sqrt X)$, yet its conditional law is a
point mass while the proposed model has
$\sigma=M_d v\to\infty$. This rules out (4) there.
Similarly in the second axis of (3) the conditioned jump
is confined to a translate of $M_d^{-1}\mathbb Z$.
There is an empty arc of length $1/(2M_d)$ within
$2/M_d$ of $\nu_0$. Its Gaussian probability is
$\gg1/(M_d v)$, contradicting (3) at resolution
$\exp(-\sqrt X)$ with $I_1$ the entire circle.
