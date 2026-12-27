# Individual cosine means at the scale of one row

Use the [disjoint trial](paired-disjoint.md) with the full
physical scan $I$, of length $.078X+O(1)$, and the masks of
[the crossing theorem](paired-intact-cross.md). Thus for
$J=\lfloor c\sqrt m\rfloor$ a mask $S$ deletes any subset of
the bands $(2^{j-1},2^j]$, $J\le j\le 2J$, and optionally also
$1<d\le 2^{J-1}$. Use a sufficiently small absolute $c>0$.
The empty mask gives the original uncut comparison. All masks
retain the original lengths $L,m$, cofactor tests, odd pairing
and $N$ rows at frequency one.

**Theorem.** There are constants $a>0$ and $D_*<\infty$ such
that at every sufficiently large scale, apart from at most
**one mask** common to all legal gaps and steps, the following
hold at **every** legal gap and step.

* For each reference $i=0,1$ separately, at least $aX$ starts
  satisfy $C_{i,S}\le D_*/N$.
* At least $aX$ starts satisfy $\max_i C_{i,S}<.8319$.

Here $C_{i,S}$ are the actual finite cosine means. The first
conclusion gives a gain of at least $\rho-o(1)$ against the
true omission, with $\rho=\exp(-1/(8\ln 2))$. Its successful
starts may depend on the reference. The second conclusion
is [the simultaneous estimate](paired-intact-every.md) with
the same possible exception.

If the **first** conclusion fails at mask $S$ and gap $F$,
every other mask has the following properties.

* At every legal gap and step at least $.0007X$ starts have
  both actual and both complete cosine means of absolute
  value below $.58$.
* At gap $F$, at **every** legal step, at least $.019X$
  starts have **both actual means below $-1/N$**.

In particular the signs in the second assertion would apply
to the uncut comparison if $S$ were nonempty. We do not prove
that a failure occurs or exclude the empty mask as the sole
exception.

## 1. A short list of possible complete angles

Write $h=h_p=2p\Pi$ for the step in the physical start,
$E$ for advance by one, $\Delta_v=E^v-1$ and $e(x)=\exp(2\pi i x)$.
For the retained table put
$$
 Z_{k,S}(t)=\sum_{n=1}^k2^{-n}V_S(t+n),\qquad
 Y_S=Z_{\infty,S},\qquad f=\Delta_h\Delta_F Y_S\pmod1 .
$$
The complex remote mean at this step and gap is
$$
 M_S(t)=\mathbb E_{N\le r<2N}
           e(\Delta_h\Delta_F Z_{L,S}(t+2rh)).
$$
Then $C_{i,S}(t)$ is its real projection on the unit
$e(\Delta_h\Delta_F Z_{m,S}(t+ih))$. This reference unit
differs from $e(f(t+ih))$ by $o(1)$ uniformly by the
[reference tail estimate](paired-disjoint.md), since deleting
these bands changes the tail by $O(2^{4J-m})$. The complete
turn $f$ doubles exactly at an ordinary advance by integrality.

Work along any sequence of scales with a choice of $S,F,h,i$
such that for some $D_X\to\infty$,
$$
       \Pr_{t\in I}\{C_{i,S}(t)\le D_X/N\}=o(1).             \tag{1}
$$
For every fixed pair of integers $K,R\ge1$, at all but
$o(X)$ starts $s\in I$ the list
$$
                    f(s+2lh),\qquad 0\le l<R,                \tag{2}
$$
is covered by at most $C_K=10(K+1)^2$ arcs of radius
$2^{-K}$ in turns. The centers may depend on $s,K,R$.

Indeed use (1) at all the starts $s+2lh-ih+u$ for
$0\le u<K$, losing $o(X)$ points including endpoints.
The corresponding complex means have modulus $>D_X/N$.
At a given $u$ they differ by at most $2R/N$ by sliding the
row interval. Their **unit directions** therefore differ
by $O(R/D_X)$, using
$|z/|z|-w/|w||\le2|z-w|/|z|$ for nonzero $z,w$.
The actual reference units project positively onto those
directions. Replace the reference units by the complete
ones after this normalization, at cost $o(1)$ without any
division by the remote modulus. For sufficiently large scales
all $2^u f(s+2lh)$ at this $u$ belong to a common closed
arc $A_u$ of length at most $1/2+2^{-K-3}$.

For any such arcs, consider the angles $x$ with $2^u x\in A_u$
for $0\le u<K$. Fix the final angle $y=2^Kx\bmod1$.
Work backwards retaining only predecessors in the prescribed
arcs. The parents with both predecessors in an arc of length
$1/2+v$ lie in an arc of length $2v$ for $v\ge0$, and there
are none for shorter arcs than a half-circle. At each level
the candidate parents belong to one translated dyadic grid
of spacing at least $2^{-K}$. Thus at most one parent can
have both predecessors retained. Each backward step adds
at most one to the list size, giving at most $K+1$ initial
angles for each $y$.

Label the preimages $(b+y)/2^K$ by $0\le b<2^K$, taking
$y\in[0,1)$. As $y$ varies, admissibility can change only
at the images of the arc endpoints under the respective
maps $x\mapsto2^{K-u}x\bmod1$, at most $2K$ points.
Counting the open pieces and the endpoints separately,
including zero, gives at most $4K+3$ pieces with constant
admissible indices. This bounds the number of occupied
dyadic cells of length $2^{-K}$ by $C_K$ and proves (2).

The rest of the argument uses only this covering property.
It also holds under either hypothesis of
[the crossing theorem §2](paired-intact-cross.md), by its
estimate (1) and the triangle inequality for finitely many
shifts, in that case with just one center.

## 2. A conditional joint law over the rows

Fix any other mask $T\ne S$, any legal gap $G$ and any
legal step $h'=h_q$ for it. Put
$$
 B_T=\Delta_{h'}\Delta_GY_T,\quad y=t+2rh',\quad
 I_0=I\cap(I-\max(F,G)).
$$
Use any interval of length $\asymp X$ inside the indicated
domain in one of the following cases.

| Hypothesis | Turn $B$ | Domain |
| --- | --- | --- |
| Always | $\Delta_F B_T$ | $I_0$ |
| $G=l_0F$ for a fixed positive integer $l_0$ | $B_T$ | $I\cap(I-(G-F))$ |
| $F=o(X)$ | $B_T$ | $I\cap(I-G)$ |

In particular $G=F$ allows the entire scan. Choose at most
sixteen distinct integer positions $0\le d\le 5N$, possibly
depending on the scale. At every column of $B(y+dh')$,
before cancellations, record valuations through $2^{.9J}$
at the first $20J$ slots and at slots
$L+1,\ldots,L+\lceil5\log_2m\rceil+2$.
Cap at $1+\lfloor\log_\ell 2^{2J}\rfloor$ at prime $\ell$.
Call their union $\mathcal R$. For every fixed nonzero
integer vector $(k_d)$ on these positions, put
$Q=\sum_d k_d E^{dh'}$. We claim
$$
    \mathbb E_{t,r}\left|\mathbb E[
              e(QB(y))\mid t,\mathcal R]\right|=o(1).         \tag{3}
$$
Thus the vector of turns has limiting product Haar law
over the rows in probability over $t$. The same holds on
replacing the complete length at any chosen positions by
$L$ or $m$. Indeed the length-$L$ rotation is determined
by $t,\mathcal R$ to uniform error $o(1)$ by
[the crossing theorem §5](paired-intact-cross.md), with
the numerical prefactor shifted by $dh'$. The length-$m$
rotation is uniformly $o(1)$. Finite Fourier approximation
now suffices. Distinct positions need not have disjoint
sets of underlying columns.

### 2.1. Differencing and averaging the ordinary advances

By duality insert any multiplier $g(t,\mathcal R)$ of
modulus at most one before averaging the character in (3).
Difference in $t$ with $r$ unchanged. In the third case of
the table first apply van der Corput with increment $F$.
In all cases apply van der Corput with increment $h$.
Specifically, at increment $v=o(X)$ for a bounded test
$|u|\le1$ use
$$
 |\mathbb E_{t,r}u|^2\le \frac1A+
 \frac2{A^2}\sum_{b=1}^{A-1}(A-b)
 \left|\mathbb E_{t,r} u(t+bv,r)\overline{u(t,r)}\right|+o(1)
$$
by translation and Cauchy for fixed $A$. It suffices to
prove vanishing of every final correlation for fixed
positive multipliers of the increments, sending the
averaging lengths to infinity from the last step backwards.

These correlations have the form
$$
          \mathbb E_{t,r} g_0(t,r)e(P_0Y_T(y)),               \tag{4}
$$
where $g_0$ is a product of translated multipliers and
their conjugates. In the three cases respectively,
$$
 P_0=\Delta_{bh}Q\Delta_{h'}\Delta_G
       \begin{cases}
         \Delta_F,\\
         1,\\
         \Delta_{aF},
       \end{cases}
$$
with fixed positive $a,b$ as applicable. Put
$X_0=P_0Y_S$ and $Z_0=P_0(Y_T-Y_S)$.
Only in $X_0$ telescope $\Delta_{bh}$ in steps of $h$,
and telescope $\Delta_{aF}$ or $\Delta_{l_0F}$ in steps
of $F$ when needed. Thus $X_0$ is a sum of a fixed
number $D$ of integer multiples of translates of $f$.
All translated bases lie inside $I$ up to $o(X)$ boundary
loss uniformly in $r$. Indeed besides shifts $o(X)$ the
first and third cases need only the shift $G$, and the
second needs shifts $0,F,\ldots,G-F$. Here $Nh'=o(X)$.

Average (4) further by $t\mapsto t+2lh+u$, $0\le l<R$,
$0\le u<K$, for fixed $R,K$. Write
$$
 X_l'=X_0(y+2lh),\qquad Z_l'=Z_0(y+2lh),\qquad
 g_{lu}=g_0(t+2lh+u,r).
$$
The average becomes
$\mathbb E_{t,r,l,u}g_{lu} e(2^u(X_l'+Z_l'))+o(1)$
by exact doubling. By (2) at precision $3K$, outside a
vanishing fraction of $(t,r)$ the $X_l'$ lie within
$O_{P_0}(2^{-3K})$ of at most
$C_{3K}^D=O_D(K^{2D})$ centers $x_i$, using just the
fixed coefficients and number of translates in the error.
Choose the centers for the entire list at $(t,r)$,
padding with unused ones if necessary. They may depend on
all the data. Put
$$
           A_i(l)=\mathbb E_u g_{lu}e(2^u(Z_l'+x_i)).
$$
The modulus of (4) is at most
$\mathbb E_{t,r,l}\max_i|A_i(l)|+O_{P_0}(2^{-2K})+o(1)$.

### 2.2. A moment bound uniform in the centers

Fix an integer $s>2D$. The $2s$-th power of the first term
in this last bound is at most
$\sum_i\mathbb E_{t,r,l}|A_i(l)|^{2s}$. In each expansion
write
$$
                 b_0=\sum_{j=1}^s(2^{u_j}-2^{v_j}).
$$
Only $O_s(K^s)$ tuples have $b_0=0$. Given the $u_j$, every
representation of their sum by $s$ powers of two comes from
its binary expansion by at most $s$ splittings of one power
into two equal halves and then a permutation. At each split
there are at most $s$ choices.

For $b_0\ne0$ the factor $e(b_0x_i)$ disappears by taking
the modulus **after averaging over $l$**. Thus the tuple
contributes in modulus at most
$$
        \mathbb E_{t,r}\left|\mathbb E_l
                       G_l(t,r)e(b_0Z_l')\right|,              \tag{5}
$$
where $G_l$ is the product of the corresponding $2s$
multipliers with conjugations. By Cauchy the square is
bounded by the mean over $l,l'$ of the correlations.
The diagonal costs $1/R$. At distinct $l,l'$ the phase
up to sign is
$$
 b_0\Delta_{2|l-l'|h}P_0(Y_T-Y_S)(y+2\min(l,l')h).
$$
The smallest position $d$ with $k_d\ne0$ gives a unique
least column of nonzero coefficient. All increments are
positive and exceed $20J$, and different positions differ
by at least $h'>20J$. Thus no other active early column
meets its first $20J$ slots. Coincidences among later
columns do not affect this argument.

Apply the [signed band estimate](paired-intact-bands.md)
exactly as in [the crossing proof §4](paired-intact-cross.md).
For clarity, the coupling in $r$ has at most $16\cdot2^5$
spatial columns including the record copies. At each such
column the union over all the ordinary advances uses at
most $20J+K$ early slots and $O(\log m)+K$ late slots.
So the number of labels is $O(J)$ with an absolute constant
for sufficiently large scales, independently of the fixed
$s,K,R,a,b,l_0$. Choose $c$ sufficiently small for this
absolute bound in the [record coupling](paired-intact-information.md).
The compulsory-part test at the least column holds with
probability $1-o(1)$ averaged over $t$ and the coupled
residues. For fixed $r$ the expected logarithm of the
compulsory part at each slot is $O(\ln m)$ by counting
prime powers over the interval in $t$. Markov's inequality
and the capped record transfer this assertion just as in
the crossing proof. The multiplier in (5) and its paired
copy use only exposed primes and $t$. Excluding factors of
nonzero label differences costs only polynomially many
primes. The designated hits at the least column change
only its early band contribution. This gives $o(1)$
for each off-diagonal correlation, also for a difference
only in the initial band by [the progression estimate
§2](paired-intact-gram.md). All harmonics here are fixed
before the scale grows.

Consequently (5) is at most $R^{-1/2}+o(1)$. The upper
limit of the modulus of (4) is at most
$$
 \left[C_{3K}^D\big(O_s(K^{-s})+R^{-1/2}\big)\right]^{1/(2s)}
                           +O_{P_0}(2^{-2K}).
$$
Set $R=\lceil K^{2s}\rceil$ and let $K$ tend to infinity.
This gives the required vanishing of (4) and proves (3).

## 3. A single possible failure among the individual tests

A useful consequence of (3) is the same joint product Haar
limit over **ordinary starts** $t$ at the specified positions
$t+dh'$, without the row translation. Indeed first average
over $t,r$ and then remove $2rh'$ by translation inside the
interval of starts. The cost is $O(Nh'/X)=o(1)$. This works
for any of the finite and complete choices in §2.

Suppose a second mask $T$ has property (2) for its own
step $h'$ and gap $G$. Use $t$ uniform on $I_0$, whose
length is at least $.003X+O(1)$. At $t$ and at $t+F$
apply the second mask's covering property to its complete
turn $B_T$. Outside $o(X)$ choices of $t$ the list
$$
                  \Delta_F B_T(t+2jh'),\qquad 0\le j<R,
$$
is then covered by $C_K^2$ arcs of radius $2^{1-K}$.
Among two independent uniform indices with replacement,
the probability of lying in the same arc is at least
$C_K^{-2}$ by assigning each point to one arc and using
Cauchy. Their circular distance in this case is at most
$2^{2-K}$. On the other hand, for any two distinct indices
the limiting probability of this distance bound is $2^{3-K}$
for $K\ge4$, by the first case of (3) over ordinary starts.
Hence $C_K^{-2}\le 1/R+2^{3-K}$. Take $K$ sufficiently
large, then $R$ sufficiently large, for a contradiction.

Thus along any sequence satisfying (1) there cannot be
a second distinct mask satisfying it, even at a different
gap, step and reference.

## 4. When the gap difference can be removed

Use either of the last two cases in §2, and let starts be
uniform on any interval of length $\asymp X$ in the stated
domain. In particular this includes the entire scan when
$G=F$. Define the two unit functions
$$
 f_T(x)=e(B_T(x)),\qquad
 a_T(x)=e(\Delta_{h'}\Delta_G Z_{L,T}(x)).
$$
For the actual complex remote mean $M_T(t)$ at $G,h'$,
we claim
$$
 \begin{split}
 |M_T|&\longrightarrow0,\qquad N|M_T|\longrightarrow\infty
                         \quad\text{in probability},\\
 \left(\frac{C_{0,T}}{|M_T|},\frac{C_{1,T}}{|M_T|}\right)
       &\ \Rightarrow\ (\cos U,\cos V),
 \end{split}                                                   \tag{6}
$$
where $U,V$ are independent uniform angles in $[0,2\pi)$.
Use any convention at zero. In particular for every fixed
$D>0$ a proportion $1/4+o(1)$ of starts have both actual
cosine means below $-D/N$, and each separately has proportion
$1/2+o(1)$. These limits are conditional on the short-list
property of §1 at $S$.

### 4.1. A bounded moving sum is impossible

The first limit in (6) follows from (3) at position zero
with length $L$. Put $W_j=NM_T(t+2jh')$. Sliding the actual
rows gives the exact identity
$$
 W_{j+1}-W_j=g_j
 =a_T(t+(4N+2j)h')-a_T(t+(2N+2j)h').                         \tag{7}
$$
Take a joint subsequential limit for all fixed $j\ge0$,
compactifying each $W$ by $W\mapsto W/(1+|W|)$ in the
closed disk. Include both endpoint units of (7) and the
two complete reference units $f_T(t+(2j+i)h')$. The law
is stationary in $j$, since translating by $2h'=o(X)$
costs $o(1)$ at the interval endpoints. In this limit a
finite $W_j$ stays finite and obeys (7), and an infinite
one retains its boundary direction. Both assertions follow
by continuity of translation by a bounded increment on
this compactification. Thus the event $A$ that $W_0$ is
finite is invariant.

Suppose $\Pr(A)>0$. For any fixed bounded measurable
function of at most four indexed endpoint pairs, let
$Z_j$ be its translate by $j$ in the limiting system.
Translates with disjoint index sets are pairwise independent
by §3, requiring at most sixteen positions. Indeed for
distinct fixed indices the incoming and outgoing positions
are all distinct at sufficiently large scales and lie
between $0$ and $5N$. Thus
$R^{-1}\sum_{j<R} Z_j$ tends to its expectation in $L^2$,
since only $O(R)$ pairs of translates have intersecting
index sets. By stationarity and invariance of $A$,
$\mathbb E[Z_0\mid A]=\mathbb E Z_0$.

Consequently conditional on $A$, the second and fourth
absolute moments of $W_b-W_0=\sum_{j<b}g_j$ agree with
those of a sum of $2b$ independent Haar units for every
positive integer $b$. Each monomial uses at most four
indexed pairs. The two moments are $2b$ and $2(2b)^2-2b$
by matching the indices of the units with their conjugates.
Cauchy gives conditional probability at least $1/8$ of
$|W_b-W_0|\ge\sqrt b$. This contradicts tightness as
$b\to\infty$, since under this conditioning $W_b$ and
$W_0$ are identically distributed finite variables.
Thus $\Pr(A)=0$. Every subsequential limit is supported
on the boundary, proving the second limit in (6).

### 4.2. The two reference signs

The boundary direction is now invariant. Apply the same
$L^2$ argument to translates of a bounded function of
the two reference units. The limiting pair of independent
Haar units is independent even of the boundary direction,
by testing against any bounded function of that direction.
Multiply the conjugate units by it and take real parts.
The length-$m$ reference directions differ from the
complete ones by $o(1)$ uniformly. This proves (6).
The sign counts follow by continuity since
$D/(N|M_T|)\to0$ in probability.

## 5. Uniform constants and the simultaneous estimate

Along any sequence with (1), for every $T\ne S$ at any
legal gap and step, the first case of (3) includes precisely
the conditional estimate needed in [the crossing proof
§§5–6](paired-intact-cross.md). Its two-time argument
therefore gives at least $.0007X$ starts with all four
actual and complete cosine means of absolute value below
$.58$. At the original gap $F$, (6) gives at least
$.019X$ starts where both actual means are below $-1/N$,
since $.078/4>.019$.

Take trial constants $D_*=n$, $a=1/n$ for integers $n$
tending to infinity. If no such pair of constants works
for the individual conclusion and its two implications,
choose arbitrarily large scales at each $n$ with either
two distinct individual failures or an individual failure
violating an implication for another mask. Along a
subsequence this gives (1) and contradicts §3 or the
preceding paragraph. No summation over masks or steps
is needed.

Finally shrink $a$ to at most $.0007$ and to the constant
of [the every-step theorem](paired-intact-every.md), using
$c$ sufficiently small for both proofs. If there is an
individual failure, its $.58$ implication supplies the
simultaneous assertion at every other mask. If there is
none, use the sole possible exception of the every-step
theorem. This proves the stated common exception.

## 6. A consequence for the series

The scalar conclusion of [the crossing theorem
§7](paired-intact-cross.md) also holds under (2) when
$S$ is nonempty. For $\mathcal S=\sum_{n\ge1}2^{-n}\varphi(n)$
and uniform $t$ on any subinterval of $I$ of length
$\asymp X$, the turns
$$
                       2^t(2^F-1)\mathcal S
$$
tend to Haar measure. If $F=o(X)$, the turns $2^t\mathcal S$
themselves tend to Haar measure there.

Indeed test any fixed nonzero harmonic, using just $t$
without a row or record multiplier. Difference by van der
Corput with increments $h,2h$, adding the increment $F$
for the second assertion. As in the linked proof, the two
differences at multiples of $h$ kill the affine part of
the uncut table, leaving the same differences applied to
$-Y_\varnothing$ modulo one, with the $F$ difference already
present in the first test. Now repeat §§2.1–2.2 with
$T=\varnothing$ and the resulting product of differences.
The $Y_S$ part is still a fixed linear combination of
translates of $f$ by telescoping the $h$ and $F$ factors.
For the signed band part use the ordinary start coupling
of [the crossing proof §6](paired-intact-cross.md).
There is still a unique least column and every increment
exceeds $20J$. The same moment estimate gives vanishing
at the tested harmonic, proving both limits.
