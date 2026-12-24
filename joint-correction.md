# Exact labels and real corrections on nine signed columns

Write
$$
 a_n=\varphi(n)/2\quad(n\ge3),\qquad
 P_i=\sum_{j=3}^i 2^{i-j}a_j,\qquad
 s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad
 S=\sum_{j\ge1}2^{-j}\varphi(j).
$$
At depth $K$ take distinct positions $K+3\le n\le2K+2$ and signs
$y_n=\pm1$. Their endpoints are $e=K+n$. Write
$$
   P(y)=\sum_n y_n P_{K+n},\qquad s(y)=\sum_n y_n s_{K+n}.
$$
Modulo $M=2^m$ with $1\le m\le K$, $P(y)$ is also the signed
sum of the weighted columns $W_K(n)=\sum_{j=1}^K2^{K-j}a_{n+j}$.
The parity at a position refers to $a_n$. Put
$$
   L=\ln K,\qquad V=\ln L,\qquad Q=\exp(CV^2\ln V)
$$
for a sufficiently large absolute $C$.

## 1. Statements

**Unconditional integer correction.** There is an absolute $c>0$
such that, for every sufficiently large $K$, every dyadic
$2\le M\le K^2$ and every integer $|z|\le0.99K$, we can find
exactly **nine distinct signed positions**, all even, with
$$
             P(y)\equiv z\bmod M,\qquad
             |s(y)+z|\ll \frac M K\exp(-c L^{1/9}).          \tag{1}
$$
We may avoid an arbitrary list of at most $\lfloor K/Q^2\rfloor$
positions. Thus any word modulo $M\le1.98K$ can be realized with
a real sum within the stated error of the negative of its centered
representative. The integer offset in (1) matters. At the midpoint
itself this gives normalized error $1/2+o(1)$, far from a proof
of irrationality.

**Conditional simultaneous midpoints.** Suppose $S$ is irrational.
For arbitrarily large $K$, let $d=\lfloor2\log_2 K\rfloor$.
At each of the $d$ successive depths $K-h$, $0\le h<d$, take
$M=2^{d-h}$. There are **eleven** distinct signed positions with
$$
             P(y)\equiv M/2\bmod M,\qquad
                        |s(y)|/M\ll 1/K,                     \tag{2}
$$
where the endpoints in $P(y),s(y)$ are evaluated at depth $K-h$.
Two positions with opposite signs are fixed through the entire
run. One fixed position is prime $3\bmod4$ and supplies the only
odd current entry. The other nine positions can be chosen disjoint
across all the depths. At each depth there can even be
$K^{1-o(1)}$ such solutions with the same two positions and
pairwise disjoint extra supports across all these solutions.

Alternatively, for unbounded scales $X$ there are intervals of
$\gg X$ depths $K\asymp X$ on which the following assertions hold
without moving the depth. At each $K$, for every
$1\le m\le \lfloor2\log_2 K\rfloor$ one can attain (2) at $M=2^m$
with at most **fourteen** distinct signed positions and odd pairing.
At all but $o(X)$ depths one can have exactly one odd entry
simultaneously for all these choices of $m$. For each individual
$m$ there are $\gg X/\ln X$ depths at which **eleven** suffice
with exactly one odd entry.

Conversely even (2) at just one precision per scale with $o(1)$
in place of $O(1/K)$ implies irrationality. Indeed
$$
                      P_i+s_i=2^{i-1}S-3\cdot2^{i-3}.
$$
If $S$ were rational with odd denominator part $q$, then for
all large $K$ we would have $q(P(y)+s(y))\equiv0\bmod M$
throughout this range. The midpoint forces $q s(y)$ to be
an odd multiple of $M/2$.

The correction proof extends [the nine even columns](even-nine.md).
The new feature is the real tolerance at every modulus, especially
at $M=2$. The implication from irrationality uses
[the descending precisions](all-midpoints.md) and preserves
the two columns producing that descent. All statements leave
irrationality open.

## 2. Encoding the real sum and residue together

Let $H=\exp(\sigma L^{1/9})$ with $\sigma>0$ sufficiently small
as in [the progression argument](eleven.md#1-a-progression-bound).
Take $D=\exp(cL^{1/9})$ with $0<c<\sigma/10$, and put
$$
  \Delta=M/(KD),\quad U_e=P_e\bmod M\in[0,M),\quad
  T_e=\lfloor s_e/\Delta\rfloor,\quad Z_e=U_e+100M T_e.
$$
Use an ambient cyclic group of order $N$, the least power of two
at least $10^5 K^2D$. The labels $Z_e$ are integers in
$[0,201K^2D]$, since $s_e\le(e+2)/2<2K$. Count copies of these
labels only among the allowed physical columns.

Whenever the paired endpoints $e-1,e$ are used, write
$$
        L_e=Z_{e-1},\qquad R_e=Z_e,\qquad B_e=R_e-2L_e .
$$
Here $B_e$ denotes the actual integer difference before reduction.
By $P_e-2P_{e-1}=a_e$ and $s_e-2s_{e-1}=-a_e$,
$$
 \begin{gathered}
 B_e=u_e+100M t_e,\qquad
       |u_e|\le2M,\quad u_e\equiv a_e\bmod M,\\
                    |t_e+a_e/\Delta|\le2 .                  \tag{3}
 \end{gathered}
$$
These bounds replace an exact derivative identity in the cyclic
group. Here are the facts that will be used.

* In any signed sum of three derivatives $B_e$ with the same
  signed sum $z$ of the integers $a_e$, the code belongs to
  the fixed set
  $$
    \mathcal Z_z=\{u+100M t:\ u,t\in\mathbb Z,\quad
        |u|\le6M,\quad u\equiv z\bmod M,\quad
                                      |t+z/\Delta|\le6\}.
  $$
  There are at most $13^2$ possibilities. A realization of any
  one modulo $N$ on nine distinct signed columns proves (1).
  In fact neither sum can wrap on comparison since their combined
  absolute bounds are below $N$. The low parts differ by less
  than $100M$, so they and the high parts coincide individually.
  Rounding the nine real coordinates then costs at most $9\Delta$
  on top of the $6\Delta$ already allowed.
* Equality of $B_e,B_f$ modulo $N$ implies $a_e=a_f$.
  The same size and low-part argument gives equal $u$ and $t$.
  Thus $a_e-a_f$ is a multiple of $M$ of magnitude at most
  $4\Delta<M$.
* An expression $B_g\pm2B_e$ takes only $O(K)$ values over
  all choices. Indeed the integer $a_g\pm2a_e$ is $O(K)$ and
  each fixes at most $13^2$ codes by (3), allowing repeated terms.

These facts permit the use of the integer prime equations without
any independence assumption on the rounding errors.

## 3. The color restriction with the new labels

Suppose (1) fails with tolerance $15\Delta$. In all the
arguments below a solution means nine distinct signed columns
with code in $\mathcal Z_z$. Restrict to a physical pool of
even positions with the prescribed exclusions, optionally
trimming a margin $o(K)$ at the ends. A column label is heavy
if it occurs more than $H$ times in this pool. A vertex $e$ with
both columns allowed has color $C$ if $L_e$ is heavy, $D_1$
if both labels are light, and $E$ otherwise. Thus $D_1$ denotes
color $D$ of [the color restriction](colors.md).

We verify the same conclusion as there. For any fixed family of
endpoints with bounded multiplicity per **integer** value $a_e$,
outside $O(K^2/H)$ exceptional ordered triples every triangle
$$
         \epsilon_e a_e+\epsilon_f a_f+\epsilon_g a_g=z,
                          \qquad \epsilon_i=\pm1,             \tag{4}
$$
has colors $CCD_1,D_1EE$ or $EEE$ up to permutation.
As there, discard the $O(K)$ triples with an overlap in their
six columns. We may take injective roles and disjoint role
pools by finite partition and a random six-coloring of physical
positions. The coloring need only keep a constant fraction of
any proposed exceptional set of triples. Copies of heavy labels
are always taken at the end in the full allowed pool.

For each sign pattern further partition the triples by the
**value**
$$
          z'=\epsilon_e B_e+\epsilon_f B_f+\epsilon_g B_g
                                                 \bmod N.
$$
There are $O(1)$ choices. In one such class, with
$x_e=-\epsilon_e L_e$ and $r_e=\epsilon_e R_e$ and similarly for
the other roles, we have exactly
$$
                2(x_e+x_f+x_g)+r_e+r_f+r_g=z'\bmod N.         \tag{5}
$$
Any two endpoints determine the third by (4), even after this
partition.

### The ambient size in the progression estimates

The [progression bound](eleven.md#1-a-progression-bound)
still applies to subsets of $\mathbb Z/N$ of size at least
$N/H^4$. In the proof there, the auxiliary prime is now in
$(2N,4N)$ and the sampled length is still $\lfloor K^{1/4}\rfloor$.
Thus the density threshold on the sampled progressions is
unchanged. The proof using
[Bloom and Sisask, Theorem 1](https://arxiv.org/pdf/2309.02353#page=1)
gives $\gg N^2 K^{-1/2}/H^4$ ordered progressions, more than
the $O(K^3)$ possible conflicts for representative lists with
$O(K)$ occurrences per column. The group is dyadic, so an outer
pair still gives at most two middle residues.

Consequently the [two-role proof](eleven.md#2-doubling-the-sums-of-two-roles)
excludes all but $O(N/H^3)$ triples in which a designated pair
of light left roles has unusable sum. For a light pair the
representations of an unusable sum form a star of size at most
$H$, and each pair determines the third vertex. All $CCC$
triangles give solutions directly by copies. With exactly one
$C$, the two other left labels can therefore be doubled on four
columns outside these exceptions. Adding the two heavy copies
and the three right terms gives a solution.

With no $C$ and at least two $D_1$ roles, apply
[the recombination of three roles](eleven.md#3-recombining-equal-sums-of-three-roles)
to (5). The only equality it uses from the target is that
$Y_t=z'-2X_t$ is fixed when $X_t$ is fixed, where $X_t$ and
$Y_t$ are the left and right sums in (5). Uniqueness of
completions in (4) gives the same degree and recovery bounds.
In particular there are fewer than $N/H^4$ classes of left sums
and the sum of $s(s-1)$ over classes of size $s>4$ is $O(NH)$
by the count of lists with no rich subsum. The total loss,
including the pair discards, is
$$
           O(N/H^3+N/H^4+N/H^{3/2})=O(K^2/H).               \tag{6}
$$

### Two heavy left labels and one heavy right label

For completeness, consider the remaining excluded color $CCE$,
with $g$ of color $E$. For a common value $r_g$ form the sets
$$
   \mathcal B_g=\{x_g+\epsilon_e B_e\bmod N:
                         (e,f,g)\text{ in this class}\}.
$$
For fixed $g$ the members correspond injectively to the triples,
by injectivity in each role on integer values, (3) and (4).
If sets for $g\ne g'$ intersect, substituting the equal codes gives
$$
                 z'=r_g+x_g+x_{g'}+\epsilon_e B_{e'}
                                            +\epsilon_f B_f .
$$
The first three terms use distinct columns. We may realize the
last two by their right columns and four fresh heavy left
copies. This contradicts failure.

Twice any element of these disjoint sets lies among the residues
$$
                 \epsilon_g B_g+2\epsilon_e B_e-r_g .
$$
There are only $O(K)$ possibilities for fixed $r_g$ by the
last fact of Section 2. Since doubling has kernel of size two,
each heavy right class accounts for $O(K)$ triples. There are
$O(K/H)$ such classes. This completes the color restriction,
including the finite partition by $z'$.

## 4. Completing the correction

The remaining prime estimates can be used without changes.
Here are the dependencies to distinguish the integer targets from
the codes.

Reverse signs to suppose $0\le z\le0.99K$ and take a hypothetical
sequence of failures with $z/K\to\tau$. Apply
[the seed interval](seed.md) and [propagation](propagate.md)
to the four ordinary endpoint types $bp$, $b=1,2,3,6$, and the
fixed auxiliary types in those arguments. Each type has
$a_{bp}=\varphi(b)(p-1)/2$, so Section 3 applies. The prime
constructions use only the **integer** equation (4), the common
coloring, and the $O(K^2/H)$ bound on exceptional triangles.
In particular different triangles in one configuration do not
need to have the same $z'$. Removing the prescribed exclusions
and odd positions is valid by
[the physical pool argument](even-nine.md#3-restricting-the-physical-columns).
It gives $o(K/L)$ vertices of color $C$ on the four types.

Apply [the quantitative estimate](bootstrap.md) with
[its even version](even-nine.md#3-restricting-the-physical-columns)
to the interior window $2.002K<e<2.998K$. This step only
needs that a triangle through a $C$ has another $C$ outside
$O(K^2/H)$ exceptions. Hence fewer than $K/Q^2$ vertices have
heavy left label. Restricting to the allowed prime and
twice-prime pairs in this window and counting multiplicities
there can only decrease the left counts.

We detail the final [one-sided argument](shifts.md), where
the successor derivative also needs to carry its real coordinate.

* Use [the initial prime triples](shifts.md#1-a-supply-of-free-adjustments)
  in the smaller window, with $a_{e+1}\le K/10$ on all roles.
  There are $\gg K^2/L^3$ triples, with the three consecutive
  positions at each prime endpoint allowed and even and with
  the overlap exclusions of that argument. Delete the triples
  touching heavy left labels at cost $O(K^2/Q^2)$. With the
  multiplicities now counted on the retained right and left
  pools, the two-light-sided estimate (6) applies again, after
  partitioning by $z'$. Hence outside $O(K^2/H)$ exceptions at
  least two right labels are heavy. The second moment bound
  [(3) there](eleven.md) gives $\gg K/L$ distinct such
  endpoints $e$.
* For each, $w_e=a_{e+1}$ has code
  $B_{e+1}=Z_{e+1}-2R_e$, available on three terms using
  two fresh copies of the heavy right label. Use
  [the multiplicity estimate](shifts.md#2-completing-a-ternary-adjustment)
  to retain $\gg K/L$ of these with at most $Q^{1/100}$
  occurrences per integer $w_e$. Apply the same
  [even prime pair count](even-nine.md#3-restricting-the-physical-columns)
  to $p_1-p_2=2(z-w_e)$. This gives
  $\gg K^2 Q^{-1/4}/L$ triples $(e,f,g)$ with light left
  labels at the complementary endpoints $f,g$ of type $p$
  or $2p$. The five positions for $Z_{e+1},R_f,L_f,R_g,L_g$
  are distinct and allowed. As there, keep a fixed positive
  fraction assigning those positions to disjoint color pools.
* For $s=-L_f+L_g$ the unusable sums, where $2s$ lacks
  a realization by four distinct columns of the two left
  pools, number less than $N/H^4$. The same star argument as
  in Section 3 bounds the number of pairs in each such sum
  by $H$. Every pair fixes the integer $w_e$ and hence costs
  at most $Q^{1/100}$ choices of $e$. We therefore lose at most
  $$
                     (N/H^3)Q^{1/100}=o(K^2 Q^{-1/4}/L).
  $$
  On a surviving triple use the four columns for $2s$,
  $R_f,-R_g,Z_{e+1}$ and then two fresh negative copies
  of $R_e$. Their code is $B_f-B_g+B_{e+1}\in\mathcal Z_z$.

This contradiction proves (1). In particular the use of a
larger ambient group did not change the integer prime equations
or the number of forbidden positions allowed by the sieve.

## 5. The run with eleven signed positions

Use [the descent from the folded pair](all-midpoints.md#1-following-the-first-hit)
under irrationality. We recall the output on arbitrarily large
scales $X$. There is an interval of length $\gg X$ of depths
$K\asymp X$ with $d=\lfloor2\log_2 K\rfloor$ constant. There
are fixed endpoints $t,t+p$, $p>0$, and integers $E_{t-h}$
for $0\le h<d$, with
$$
 \begin{gathered}
    P_{t+p-h}-P_{t-h}\equiv2^{d-h-1}+E_{t-h}\pmod{2^{d-h}},\\
    E_{j-1}=(E_j-a_{j+p}+a_j)/2 .
 \end{gathered}                                                \tag{7}
$$
The endpoints $t-h,t+p-h$ are legal throughout. We can take
$|E_{t-h}|<0.99(K-h)$ as well. Indeed in the notation of the
linked descent $K\ge0.998V_t$. Its estimates give
$|E_{t-h}|<0.988 V_t$ when $t-h\ge2X$, and otherwise
$|E_{t-h}|\le (5/4)(149/189)V_t+1+o(1)$.
Both constants are strictly below $0.99\cdot0.998$, while
$h=O(\ln X)$. The endpoints have a fixed relative margin
from the boundaries at the smaller depths $K-h$, since
$t\ge2V_t$, $t+p\le2.5V_t$, and $K\le0.9995V_t$.

For $D_j=s_{j+p}-s_j$ the same backward recurrence with
opposite integer term gives the important real estimate
$$
       D_{t-h}+E_{t-h}=2^{-h}(D_t+E_t)=O(2^{-h}K)
                                             =O(2^{d-h}/K).   \tag{8}
$$
Here $D_t=O(K)$ and $2^d\asymp K^2$.

Choose $K$ in this interval with $t+p-K$ prime $3\bmod4$
and $a_{t-K}$ even. There are $\gg X/\ln X$ choices by
[the two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
That argument applies in either orientation here. The depth
interval has length $\gg X$, both indices are $\asymp X$,
and the gap is nonzero and $O(X)$.
Now use those **same** two physical positions with respective
signs $+1,-1$ at depths $K-h$. Their endpoints are exactly the
ones in (7). For $h>0$ we have $2^{d-h}\le K^2/2<(K-h)^2$.
Apply (1) at each depth $K-h$ with $M=2^{d-h}$ and $z=-E_{t-h}$,
avoiding the initial pair and previously used positions.
Its real contribution is $E_{t-h}+O(M/K)$, as required by (8).
This proves (2) with eleven terms. The number of applications
per depth can for instance be $\lfloor K/Q^3\rfloor$ since
$9dK/Q^3+2$ remains below the allowed exclusion count at all
these depths.

If the original depth is kept fixed instead, use the two
positions with endpoints $t-h,t+p-h$ at that depth. For each
fixed $h$ they have exactly one odd entry at $\gg X/\ln X$
such depths by the same sieve. Equations (7)–(8) and the even
correction still give the eleven-term assertion there.

## 6. All precisions at one depth

For odd pairing at *each* depth a three-term preliminary
correction suffices when the initial pair is even in total.
We include the rounding argument so the real precision does not
have to be weakened.

For $M\le K^2$ and an endpoint $i$ let $v_i\in[0,M)$ represent
$P_i+s_i\bmod M$ as a real number. Bin $v_i$ in widths
$M/(1000K)$, and independently bin $s_i$ in widths $K/1000$.
Except at $O(Ke^{-c_0L^{1/9}})$ even physical positions $i-K$
we can replace two copies of this position by two **distinct**
other even positions with endpoints $u,v$, avoiding any ten
specified positions, so that
$$
 \begin{gathered}
   2P_i-P_u-P_v\equiv b\bmod M,\qquad |b|<K/100,\\
             |2s_i-s_u-s_v+b|\le M/(500K)
 \end{gathered}                                                \tag{9}
$$
for some integer $b$.

To see this, require all three $s$ values to belong to the same
bin and their $v$-bin indices to form a progression centered at
the given endpoint, allowing three identical indices. The latter
condition bounds the distance of $2v_i-v_u-v_v$ to zero by
$M/(500K)$ before even taking residues. Hence
$2(P_i+s_i)-(P_u+s_u)-(P_v+s_v)$ is within this distance of
an integer multiple of $M$. Subtract this multiple from
$2P_i-P_u-P_v$ to get $b$. Its size follows from
$|2s_i-s_u-s_v|\le K/500$ and $M\le K^2$.
For the exceptional count use
[the blocker argument](odd-adjustment.md#1-doubling-at-two-resolutions)
inside each of the boundedly many $s$ bins. An independent
subfamily of at least a $1/21$ fraction of the bad positions has
at most two copies of each $v$ bin and no progression of distinct
occupied indices. There are only $1000K$ such indices, giving
the claimed count by the same Bloom–Sisask theorem.

For a required integer correction $z$ with $|z|\le0.99K$,
choose an endpoint $e$ with odd current entry, even predecessor
and $0.55K<a_e<0.65K$, avoiding the initial pair. There are
$\gg K/L$ such endpoints by
[the placement of the odd entry](odd-adjustment.md#2-placing-the-odd-entry).
Take one for which (9) holds at $i=e-1$. Choose the two even
replacement columns avoiding the initial pair and $e$. The
three terms with endpoint signs $+e,-u,-v$ have label
$a_e+b\bmod M$ and real sum $-a_e-b+O(M/K)$. Orient these
three terms with the sign of $z$ (either sign if zero).
The remaining integer correction has magnitude below $0.67K$,
so (1) applies on nine fresh even positions. This gives the
twelve-term correction with one odd entry at the real precision
$O(M/K)$.

Use this correction for $z=-E_{t-h}$ at fixed depth $K$ whenever
the original two entries have even pairing. Otherwise use (1)
alone. Together with (7)–(8) this proves the fourteen-term
assertion. Both initial entries are odd at only
$O(X(\ln\ln X)^2/(\ln X)^2)$ depths for each $h$, by
[the same two-residue estimate](halfway.md#2-two-positions-within-42k-of-the-target).
Their union over $h<d$ costs $o(X)$ depths.
