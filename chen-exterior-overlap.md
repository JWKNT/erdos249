# Overlaps of exterior predictions and a multiplicative obstruction

A family of [exterior predictions](chen-exterior-sieve.md) can
have shared centers and many visible drops at once. We prove
two limitations of deriving a contradiction just from these
overlaps.

* For a common multiplier, cancellation of the forward slots
  within classes of proportional arguments gives only the usual
  incidence relations at the centers. The predicted residues
  obey every one of those relations.
* In a simultaneous construction, the forward observation at
  **each distinct center** can be set to any integer residue,
  up to exponentially small error, by changing a very sparse
  set of prime values. One multiplicative function suffices
  on infinitely many scales. All the original odd pairings
  and all the visible drop levels in this construction survive.

The second statement is a comparison, not an assertion of
freedom in the actual totient values. It keeps the rule for
passing from the value at a prime to its powers. It does not
keep the value $p-1$ at every prime.

## 1. The exact incidence relations

Write $a_i=\varphi(i)/2$ for $i\ge3$. Take distinct positive
integer slopes $s$ and at each vertex form the observation
$$
         E_s(w)= Q\sum_{j=t+1}^F 2^{-j}a_{sw+j}.                \tag{1}
$$
We use the same $Q,t,F$ at all vertices. Think of $w$ as
variable. A comparison on an oriented edge $s\to s'$ uses
$E_{s'}-E_s$. Reversing orientation changes the sign. The
form of the one-sided prediction under rationality is
$$
           E_{s'}-E_s\ \,\text{near}\ \, -Q(a_{s'w}-a_{sw})
                                  \pmod{2^h}.                 \tag{2}
$$
Section 2 constructs the hypotheses giving this prediction.

An edge family with $s'/s=9/8$ always gives a forest after
removing repeated edges. In any finite cycle the largest vertex
would need two different smaller neighbors, but its only possible
one is $8/9$ times that vertex. More generally, even for arbitrary
ratios, weights adding to zero at every vertex with the incidence
signs give zero on the right of (2) as an exact integer identity.
This applies also when the same numerical centers are represented
using different multipliers. One must align the window lengths
and any overall weights when adding the measurements themselves.

Here is the converse for formal cancellation under multiplication.
Take $H$ large, $1\le s\le H^A$ for fixed $A$, $t\asymp\sqrt H$,
$F\ge3t$. In **any** linear combination of the edge observations,
group slots whose arguments are positive rational multiples as
functions of $w$. This grouping even allows the actual multiplicative
ratios to be used at a chosen positive integer $w$. If a vertex
has nonzero net coefficient, at least $\gg t/\log t$ of these
classes have nonzero contributions. Indeed at the largest such
slope $s$, take the primes $j\in(2t,3t)$ not dividing $s$.
There are that many by the prime number theorem, since $s$
has $O_A(1)$ prime factors in this range. If $s'w+j'$ is
proportional to $sw+j$, then $s\mid s'$ by $(s,j)=1$.
No other contributing vertex or slot belongs to this class.
Thus cancellation in every class is equivalent to zero
incidence. This is a direct special case of the
[primitive argument method](affine-limit.md#1-setup).

When $w$ is exponentially large in $H$ and $F=O(H)$ this
also covers coincidences after multiplying actual slots by
positive integers of any fixed polynomial size in $H$.
Indeed a nonzero slope in such a difference cannot be balanced
by its polynomially bounded constant term. Furthermore
$$
 \gcd(sw+j,s'w+j')\mid sj'-s'j.
$$
Thus sharing even one prime factor exceeding $2H^A F$ requires
proportionality. The argument says nothing about genuine
additive cancellation between different classes at a numerical
value of $w$.

## 2. Visible drops with shared centers

Use base two logarithms except for $\ln$. Fix $r\ge2$ and
$A\ge2$. At a large integer $H$ take $r$ distinct even slopes
in $[1,H^A]$ with largest to smallest ratio at most $4/3$ and
with distinct totients. Put
$$
 \begin{gathered}
 X=2^{\lfloor H/16\rfloor},\quad h=\lfloor c\sqrt H\rfloor,
 \quad t=8rh,\quad Q=\text{odd part of }\lfloor\sqrt{\log H}\rfloor!,\\
                 F=\lceil\log(128QXH^{A+1})\rceil ,
 \end{gathered}
$$
where $c>0$ is sufficiently small depending on $r,A$.
A concrete triangle has slopes $64m,72m,81m$ with $m=6H$.
The first two successive edges are both of type $8N,9N$,
with $N=8mw,9mw$ respectively. The third compares the
outside vertices. Their increments on the increasing edges are
$8a_{mw},9a_{mw},17a_{mw}$ by multiplicativity.

On one common progression at the odd primes, for **every**
$0\le u<2^{h-1}$ we can choose a prime
$$
          X<w=w_u\le2X,\qquad w\equiv3+4u\pmod{2^{h+1}} .
$$
The following hold simultaneously on all edges. Use
$P_2=0$, $P_i=2P_{i-1}+a_i$, and, for $s<s'$,
$$
   C_i=P_{s'w+i-1}-P_{sw+i-1},\qquad
   A_i=a_{s'w+i}-a_{sw+i},\qquad b=1+v_2(A_0).
$$
Then
$$
 \begin{gathered}
    t/2<1+v_2(C_0)<t,\quad
    A_0=(\varphi(s')-\varphi(s))(w-1)/2\ne0,\quad b=O_A(\log H),\\
    2^{t+h}\mid A_i\ (1\le i\le t),\qquad
    1+v_2(C_{i+1})=b+i\ (0\le i\le t).
 \end{gathered}                                                \tag{3}
$$
All levels are visible with two unit signs. For example, take
the larger position at a prime $3\bmod4$ in
$[.636s'w,.640s'w]$, the other position smaller by $(s'-s)w$
with even half-totient. The [translated prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
supplies the choice since the gap is even and nonzero. At depth
$s'w-1$ minus the larger position, the lower position exceeds
the depth by at least $.02s'w$ eventually, and the upper
position is below twice the depth. There is slack through
all the asserted steps.

To see (2), set $T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}$.
The prefix $P_{sw-1}$ will itself be divisible by $2^h$.
Each of the next $t$ entries after $sw$ is divisible by
$2^{t+h}$. Thus $P_{sw+t}\equiv2^t a_{sw}\pmod{2^{t+h}}$.
If $S=\sum_{i\ge1}\varphi(i)2^{-i}$ is rational then
$$
 Q(P_{sw+t}+T_{sw+t+1})=Q2^{sw+t-1}(S-3/4)
                              \in 2^{t+h}\mathbb Z
$$
eventually. The part omitted in replacing
$Q2^{-t}T_{sw+t+1}$ by $E_s(w)$ is $O(1/H)$ uniformly by
$a_i\le i/2$ and the choice of $F$. Consequently even the
individual vertex predictions
$$
                E_s(w)\equiv -Q a_{sw}+O(1/H)\pmod{2^h}         \tag{4}
$$
would hold. This implies (2).

### Making the entering levels distinct

Index the vertices by $i=0,\ldots,r-1$, in any fixed order.
For vertex $s$ of index $i$ choose a prime
$$
          (4r+2i)h<j_s<(4r+2i+.2)h,\qquad j_s\nmid s.
$$
This is possible by the prime number theorem since $r$ is
fixed. Use the [two-list prescription](chen-exterior-sieve.md#2-a-common-prescription-at-the-odd-primes)
at every $sw+j$ for $1\le|j|\le t$ except $j=-j_s$.
Each assigned prime $l$ is $1\bmod 2^{t+h+1}$, of size
$2^{O_r(h)}$ by Linnik's theorem with distinct lifts. Take
all assigned primes distinct, including between the two lists.
Each condition fixes one unit class of $w$ and supplies
$2^{t+h}\mid a_{sw+j}$.

The unassigned arguments $sw-j_s$ are units at every assigned
prime of the selected list. A collision with an assigned
$s'w+j$ would give $sj+s'j_s=0$ since the bound on the
determinant is polynomial in $H$. Then $s\mid s'$, forcing
$s=s'$ by the ratio restriction, and this slot was excluded.
The combined log modulus, including $2^{h+1}$, is $O_r(h^2)$.
The same [prime interval argument](chen-exterior-sieve.md#2-a-common-prescription-at-the-odd-primes)
therefore gives one list of odd product $R_*$ with
$\gg X/(2^h R_*\log X)$ primes per dyadic class. The chosen
list is the same for all classes.

By the [single exceptional predecessor estimate](chen-exterior-sieve.md#3-visibility-on-every-dyadic-class),
outside a proportion $O_D(H^{-D})$ of the **integer**
parameters per class for each fixed $D$,
$$
                     v_2(\varphi(sw-j_s))\le1.3h .
$$
Indeed each affine form on the progression is primitive, odd,
of size $X^{1+o(1)}$, and its slope has two-adic valuation
$h+O_A(\log H)$. The small-prime and large-prime bounds there
apply verbatim with cutoff $2^{\lceil1.2h\rceil}$ for the latter.
The same estimate applies to the six extra positive offsets per
vertex chosen in Section 3. All losses are negligible compared
with the prime supply.

The individual entering level at vertex $s$ is exactly
$j_s+v_2(a_{sw-j_s})$, since all other terms in the low $t$
bits vanish. These levels are in disjoint intervals of length
$1.5h$ inside $(t/2,t)$. Their minimum on an edge gives its
entering level. The remaining levels in (3) follow by the
prefix recurrence.

## 3. Choosing a private prime for every vertex

In each dyadic class we can select a representative $w_u$
so that every vertex has a slot $sw_u+j$, $2t<j<3t$,
with a prime divisor
$$
             2^{100t}<p<X^{1/(\ln H)^5}                        \tag{5}
$$
that divides **no other** argument $s'w_{u'}+j'$ with
$-t\le j'\le F$ in the selected family. We can require
$v_2(\varphi(sw_u+j))\le1.3h$ at that slot.

For a vertex take six distinct prime candidate offsets
$j\in(2t,3t)$ not dividing $s$. They are primitive in the
preceding progression by the same determinant argument as
for the exceptional predecessors, since no such offset was
assigned. A prime in (5) hitting one candidate cannot hit
another slot of the same multiplier by the determinant bound
of Section 1, as $s\mid s'$ would force $s=s'$.

Select representatives successively. Skip all primes dividing
$R_*$ or any argument in the previously selected windows and
protected portions. At most $2^h H^{O_A(1)}$ primes are skipped.
This costs $o(1)$ in reciprocal sum in (5). Also reject a new
representative if any previously selected private prime divides
any of its $O_r(F)$ arguments. Since all those primes exceed
the slopes and are coprime to the progression step, the latter
deletion costs at most
$$
          2^h H^{O_A(1)}
                 (2^{-100t}+1/T)=o(H^{-2})
$$
in proportion of integer parameters, where
$T\asymp X/(2^h R_*)\gg X^{.98}$ is the parameter length.

For the six candidates at one vertex and a remaining prime
in (5), there are six distinct forbidden residues for avoiding
all hits. Thus the proportion of parameters giving no hit at
that vertex is at most
$$
   \prod_{p\ \mathrm{remaining}}(1-6/p)+o(H^{-3})
                       =H^{-3+o(1)}.
$$
Indeed Mertens gives reciprocal sum
$(1/2+o(1))\ln H$ between the endpoints of (5).
For the upper bound use Bonferroni through the nearest even
order above $(\ln H)^2$. The factorial remainder for mean
$O(\ln H)$ is smaller than every fixed inverse power of $H$,
and the total CRT rounding error is
$X^{o(1)}/T$ by the upper cutoff in (5). The estimates are for
integers, so no prime distribution theorem beyond the original
supply is involved. After a union bound on the fixed vertices
and the valuation exceptions, each successive class still has
$\gg T/\log X$ prime choices.

## 4. The multiplicative comparison

Give an arbitrary target integer $Z_{s,u}$ modulo $2^h$ to
every vertex of every selected multiplier. There exists a
positive multiplicative function $f$ with
$$
 \begin{gathered}
  f(1)=f(2)=1,\quad f(p^a)=p^{a-1}f(p)\quad(a\ge1),\qquad
  f(n)\le\varphi(n),\\
  v_2(f(n))=v_2(\varphi(n))\quad\text{for every }n,
 \end{gathered}                                                 \tag{6}
$$
such that on replacing $a_i$ by $a_i^f=f(i)/2$ in (1),
$$
        \operatorname{dist}(E_s^f(w_u)-Z_{s,u},2^h\mathbb Z)
                                     \le2^{-h}.               \tag{7}
$$
The actual center values and all the drop and rise levels in
(3) are unchanged. **All odd pairings are preserved globally**,
since $a_i^f\equiv a_i\pmod2$ for every $i\ge3$.
In particular this holds for arbitrary integer coefficients
on arbitrary physical positions, including any common choices
of positions at different depths.

Start with the true prime values. For a selected private prime
$p$ at $sw_u+j=p^a b$, $(p,b)=1$, change
$$
                   f(p)=p-1-2^{2h}z
$$
with $z$ a nonnegative integer to be determined. Set the values
on its powers by (6). By privacy only the one observed slot
is affected. When setting this prime, the change in its
vertex measurement is
$$
                  -2^{2h-j-1}Qp^{a-1} f(b) z .                \tag{8}
$$
Write $v=v_2(f(b))$. We have $v\le1.3h$ from the valuation
bound at the slot, and $v_2(p-1)\le1.3h$ too. Set
$D=j+1-2h-v$, which exceeds $h$. The coefficient of $z$
in (8) is an odd integer divided by $2^D$. For
$0\le z<2^{D+h}$ these changes give the entire mesh
$2^{-D}\mathbb Z$ modulo $2^h$. Choose the nearest point
to the desired correction. The change in prime value is below
$2^{j+1+h}<2^{4t}$, so $f(p)>0$ by (5) and its two-adic
valuation is unchanged. This verifies (6) and (7) independently
in every slot selected for adjustment. All protected arguments
and centers were excluded from every other use of the private
primes. Although earlier unobserved terms of the prefixes may
change, they do not enter the low $t$ bits at the centers.

For example we can set $Z_{s,u}=-Q a_{sw_u}$ at all vertices.
Then every edge prediction holds within $2^{1-h}$ for the
modified finite observations. Alternatively offset any one
vertex by $2^{h-1}$, preserving (6) and (3), and every incident
edge now differs from the original prediction by the midpoint
up to $2^{1-h}$. More generally every system of edge residues
with zero signed sum on each cycle is achievable to that
accuracy. To see this set one vertex residue per connected
component and propagate the others along a spanning tree.
Zero cycle sums give the remaining edge residues. Thus the
incidence relations in Section 1 describe exactly the compatible
integer assignments, up to the stated observation error.

### The original two rows

This construction also applies with the original $t=3h$,
$N=6Hw_u$, slopes $8\cdot6H,9\cdot6H$ and the
[original two-row prescription](chen-exterior-sieve.md#1-the-family-and-a-comparison-independent-of-the-target).
Use its single exceptional predecessor and take the common
last offset on each pair to be
$F=\lceil\log(128QN)\rceil$. In Section 3 the candidate primes
$j\in(2t,3t)$ still give private slots and cannot be proportional
to a prescribed slot. Although the negative protected offsets
go down to $-4h$, the same argument excludes them too.
The bound $D>h$ in (8) still holds. Thus this obstruction
applies to the adaptive midpoint test at its stated shifts and
precision, including the exact odd pairing at both multipliers.

## 5. One function at infinitely many scales

For the triangle of Section 2 take $H$ through sufficiently
separated powers of two. More generally take a fixed list of
slopes times $H$, satisfying the hypotheses there. The original
two-row case works in the same way. At each new scale arrange
that the lower bound in (5) exceeds every previously used
argument. This makes new adjustments harmless at earlier scales.

For the new center values there is no interference from old
adjustments. The slopes use only a fixed finite prime support,
avoided by starting sufficiently late, and each new $w_u$ is a
prime above all earlier arguments. Other slots can contain old
modified primes. Their valuations are still the true ones by
(6), so the protected levels follow as before. Formula (8)
uses the current $f(b)$, and works without any hypothesis on
its odd part. Thus an induction gives a **single** function for
any prescribed choices of targets over infinitely many scales.

We can arrange additionally, for every fixed $\epsilon>0$,
$$
     (1-\epsilon)\varphi(n)\le f(n)\le\varphi(n)
                                      \qquad(n\ge1),
$$
with $x^{o(1)}$ or fewer changed primes through $x$ and
$|f(p)-(p-1)|\le p^{o(1)}$ as $p\to\infty$.
Indeed raise the lower cutoff in (5) to $2^{t\ln H}$ for
sufficiently large $H$. The reciprocal sum is still
$(1/2+o(1))\ln H$, so the selection is unchanged. There are
at most $r2^{h-1}$ adjustments per scale, each below $2^{4t}$
in absolute value. The sum of their relative sizes can be
made less than $\epsilon$ over the entire sequence by starting
late. Multiplication of the prime ratios gives the uniform
lower bound. The same bounds and the separation of the scales
give the count and size assertions.

We have made no assertion that the series of $f$ is rational.
The comparison rules out forcing failure from these overlaps,
the indicated levels, parity and prime-power recurrence alone.
A proof for the actual totients can still use the exact prime
values, arithmetic of other slots, or consistency between
observations over many more scales.
