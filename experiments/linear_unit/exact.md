# A bounded exact-unit test at the quadratic modulus

Write $a_n=\varphi(n)/2$, $I_K=[K+3,2K+2]\cap\mathbb Z$,
$M=2^{\lfloor2\log_2 K\rfloor}$, and
$$
 F_0([n])=a_n,\qquad
 W_K([n])=\sum_{j=1}^K2^{K-j}a_{n+j}.
$$

**Theorem.** Irrationality of $S=\sum_{n\ge1}\varphi(n)/2^n$
is equivalent to the existence at unbounded depths $K$ of
at most **85 distinct signed columns** of $I_K$ giving
$$
                     F_0=1,\qquad W_K\equiv M/2\pmod M.
$$
This is a strengthening of the pairing requirement in the
[eleven-column test](../../eleven-test.md), at a cost in support.
The approximation to the midpoint is still open.

**Unconditional adjustment.** At almost every depth on the
fixed progression of [the four-bit improvement](larger.md),
any two integers
$$
               |d|\le .001K,\quad d\equiv1\pmod {3780},
               \qquad |r|\le1.5K                             \tag{1}
$$
can be realized as $F_0=d$ and $W_K\equiv r\bmod M$ by at most
**83 distinct signed columns**. We can avoid any bounded number
of positions. Here almost every means with $o(X)$ exceptions
in $[X,1.01X]$ as $X\to\infty$. This includes an unconditional
unit with weighted residue zero.

[The arithmetic check](exact_check.py) verifies the fixed congruences,
interval margins and counts of active roles.

## 1. Changing the current pairing

Let $D(h)=[h]-2[h-1]$. For a prime $t\equiv1891\bmod3780$ set
$$
 \begin{aligned}
  (h_1,h_2,h_3,h_4)&=
     (7t,(70t+2)/12,(70t+2)/9,10t),\\
  U(t)&=D(h_1)-D(h_2)+D(h_3)-D(h_4).
 \end{aligned}
$$
Then
$$
    F_0(U(t))=t-1,\qquad
    W_K(U(t))\equiv V(t)=a_{K+h_1}-a_{K+h_2}
                                      +a_{K+h_3}-a_{K+h_4}\pmod M.
                                                               \tag{2}
$$
Indeed $u=(7t-1)/6$, $v=(70t+2)/36$ and $w=(10t-1)/9$
are integers with $2\mid u$, $(u,15)=1$, $(v,6)=1$ and
$(w,21)=1$. The pairs of arguments $(h_1-1,h_2-1)=(6u,5u)$,
$(h_2,h_3)=(3v,4v)$ and $(h_3-1,h_4-1)=(7w,9w)$ therefore
have equal totients within each pair. The survivors give
$a_{7t}-a_{10t}=2a_t=t-1$. In particular both doubled left
pairs have zero pairing separately. The second identity follows
from $W_K(D(h))\equiv a_{K+h}\bmod M$.

Take $.180K<t<.190K$. All eight positions are legal with
proportional margins. The depths under consideration are odd.
Since $h_1,h_2$ are odd, the corresponding terms in $V$ are
at most $(K+h_i)/4$, and the others are at most $(K+h_i)/2$.
The positive part is below $1.83K$ and the negative part below
$1.98K$ in magnitude for large $K$. Thus $|V(t)|<2K$.

## 2. One prime to set the congruence

Choose a prime $p$ with
$$
 \begin{gathered}
 1.4K<p<1.401K,\qquad p\equiv3779\bmod7560,\\
 3780\mid\varphi(p-1),\qquad
        .103<\varphi(p-1)/(p-1)<.107.
 \end{gathered}                                                \tag{3}
$$
There are $\gg K/\ln K$ choices. To see this, use a fixed
finite set of primes above 10000, including one $1\bmod3780$,
with $\tfrac12\prod(1-1/\ell)\in(.1049,.1051)$. Such a set
exists by the divergence of the reciprocal prime sum in
[a reduced class](https://kskedlaya.org/ant/chapter-11.html),
taking sufficiently large primes for small increments.
Require each to divide $p-1$. The congruence in (3) excludes
$3,5,7$ from $p-1$. Up to a sufficiently large fixed cutoff
$Z$ above the set, choose $p$ at all other primes above 7 to
avoid $0,1$. This is one reduced progression with fixed modulus
$R$.

On this progression the mean of
$\sum_{\ell>Z,\ \ell\mid p-1}1/\ell$ over prime divisors is
$O(1/Z)+o(1)$. For $Z<\ell\le K^{1/4}$ the relative frequency
of the extra class is $O(1/\ell)$ with absolute constant by
[Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
at modulus $R\ell$ and the prime number theorem at fixed modulus
$R$. Larger prime divisors together contribute $O(K^{-1/4})$
per $p$. Take $Z$ large enough and use Markov's inequality.
This proves (3) in the claimed quantity.

We will include $-D(p)$ at a cost of at most seven distinct
signed columns, with both coordinates unchanged. Take $J$ to be
the odd part of the common divisor in the
[prime-center block estimate](../../prime-collisions.md#1-a-common-divisor-on-a-short-block)
at scale $K$. It exceeds every fixed power of $\ln K$, and all
but $o(K/\ln K)$ primes in (3) have $J\mid a_{p-1}$.
On the pool $J\mid a_n$ in $I_K$, label a position by
$(a_n,W_K(n)\bmod M)$. Three-sums take $O(KM/J)$ values.
By the [replacement lemma](../../sparse-interpolation.md#1-a-replacement-lemma)
all but $O((KM/J)^{1/3})=o(K/\ln K)$ positions allow replacement
by at most five signed others avoiding any given bounded number
of exclusions. Choose $p$ avoiding the exceptions and exclusions,
keep $-[p]+[p-1]$ and replace the extra $[p-1]$ off these positions.
Fix these at most seven columns for the rest of the proof.

Write $\gamma=(p-1)/2-\varphi(p-1)$, so $F_0(-D(p))=-\gamma$.
By (1) and (3),
$$
       T=3+d+\gamma\equiv3\cdot1891\bmod3780,
             \qquad .183K<T/3<.187K
$$
for large $K$. Indeed $.393(p-1)<\gamma<.397(p-1)$.

## 3. Six rows with two independent constraints

Use three primes $t_i$ as in Section 1 with $t_1+t_2+t_3=T$.
There are $\gg K^2/(\ln K)^3$ choices, uniformly in $T$ as
above. Substitute the prescribed progressions in $t_1,t_2$.
The three affine forms $t_1,t_2,T-t_1-t_2$ have pairwise
nonproportional gradients, fixed coefficients and constant
terms $O(K)$. A box near $T/3$ has area $\gg K^2$ inside all
three prime intervals. At primes dividing 3780 all three forms
are units, and at every other prime $\ell\ge11$ at most three
lines are excluded. By pairwise independence their normalized
local factor is $1+O(1/\ell^2)$ uniformly. Thus
[Tao and Teräväinen, Theorem 1.6](https://arxiv.org/pdf/2107.02158#page=5)
gives the count. Proper prime powers cost $O(K^{3/2}\ln K)$
tuples before logarithmic weights, by fixing one form.

Now $-D(p)+\sum_i U(t_i)$ gives $F_0=d$. For the weighted
coordinate the remaining error has an integer representative
$$
        r+a_{K+p}-\sum_i V(t_i)
$$
of magnitude less than $(1.5+.61+6)K<67K/8$, by (2) and
$K+p$ even. At each depth of the theorem, for **each** triple
we therefore have $\gg K^2/(\ln K)^{12}$ ways to choose three
further rows $Y_1,Y_2,Y_3$ as in
[the larger interval proof](larger.md#5-obtaining-distinct-columns),
before removing repetitions. They correct this error with
$F_0=0$. Pass to a fixed choice of configuration and signs
among the finitely many possibilities, retaining
$\gg K^4/(\ln K)^{15}$ six-tuples. For fixed $t_1,t_2,t_3$,
any two parameters of the $Y$ rows determine the third.

Fixing any two parameters from distinct roles leaves $O(K^2)$
six-tuples. Indeed two $t$ parameters determine all three $t$'s
and leave two free $Y$ parameters. One of each kind leaves one
free $t$ and then one free $Y$ parameter. Two $Y$ parameters
leave just two free $t$ parameters. Greedily select a six-tuple
and remove every six-tuple agreeing with it in at least two
roles. This leaves a selected family of size
$\gg K^2/(\ln K)^{15}$ in which **any two roles determine all
six**.

## 4. Removing repetitions jointly

The six rows together cost at most **76** distinct signed columns.
Here are the details of how the
[40-column proof](forty.md) applies. Every row has two doubled
left pairs $P,Q$ of zero current pairing. The right positions
of a $U$ row must stay fixed, since that row has nonzero pairing.
Only a $Y$ row may be used as a whole in a replacement.

First exclude the prescribed positions and the seven or fewer
positions already used. Discard collisions and perform the
random selection of disjoint vertex pools in
[Section 1](forty.md#1-separate-the-parameters) there.
Each position map is injective in its parameter. Thus each
vertex meets only boundedly many others, and a vertex occurs
in $O(K)$ selected six-tuples. Each collision of vertices in
different roles costs at most one six-tuple. The discards cost
$O(K)$ in total and the random selection keeps a constant
fraction. Use the same definition of active vertices, active
parts and $d_i\in\{1,2\}$ for the number of active pairs in
an active row. Fix a frequent pattern, including the types
that are light.

The [doubling argument](forty.md#2-doubling-across-two-or-three-copies)
still applies. The representative lists use two or three
distinct roles, with each vertex in $O(K)$ lists. A bad pair
of vertices costs only one six-tuple. The loss
$O(M/\exp(4\sigma(\ln K)^{1/9}))$ is negligible even with
the logarithmic exponent 15. We can double any two light
parts from different roles together. Handle inactive repetitions
by fresh copies of their heavy pairs or heavy sums at the end.

* For an even number of active roles, pair them arbitrarily
  and match their active parts.
* For an odd number at least three, group three and pair the
  rest. If a role in the group has two active pairs, match
  these separately to the active parts of the other two.
  Otherwise all three have one active pair. Apply
  [Section 4](forty.md#4-three-active-copies-with-one-light-pair-each)
  there. Explicitly, under failure with two spare pairs, a
  fresh representation of one active pair by three pairs
  would suffice after doubling the other two together and
  matching the rest. For each vertex choose one such tuple
  and record the bounded set of vertices used. Outside these
  blockers its pair sums with the other two roles are poor.
  Thus apart from $O(K)$ tuples all three pair sums are poor.
  A rich triple sum would replace one occurrence of each,
  so each triple sum has bounded multiplicity by the poor-sum
  count. The progression argument doubles a remaining triple.
* For a single active role use two **inactive $Y$ roles**.
  Such roles exist even when the active role itself is a $Y$.
  Their full labels have bounded multiplicity by the nonzero
  affine steps. Apply
  [Section 5](forty.md#5-a-single-active-copy) there to these
  three roles. The projection onto them preserves the number
  of tuples, since any two determine all six. The other three
  roles have only heavy repetitions. In the argument with
  two tuples sharing an inactive role, the extra vertex $x'$
  is in the active role and differs from $x$, so it avoids
  all five other roles as well. The cost is at most two extra
  pairs.

Every matching or replacement of light parts uses only left
pairs, except for the explicitly permitted whole $Y$ rows.
The bounds on the numbers of forbidden vertices in the rich
and heavy substitutions still suffice, since the final list
has at most 38 pairs. This proves the cost $6\cdot12+4=76$.
Adding the at most seven positions from Section 2 proves the
unconditional assertion.

## 5. Applying the adjustment to the midpoint

Assume irrationality. The [folded pair](../../folded-pair.md#4-returning-to-the-original-columns)
provides unbounded proportional intervals of depths with fixed
endpoints $i,j$ and modulus $M$, such that the opposite signs on
$i-K,j-K$ give a residue within $.99K$ of the midpoint. We may
restrict to depths in the fixed progression of our construction.
At two disjoint finite sets of fresh primes $\ell\equiv1\bmod7560$
impose $K\equiv i$ and $K\equiv j$ respectively. Use primes
outside the fixed progression modulus, with the product of
$1-1/\ell$ over each set below $.0005$. This is possible by
divergence in a reduced progression.

By CRT this retains a fixed positive fraction of the depths,
uniformly in the endpoints since the additional moduli are
fixed. Both $a_{i-K}$ and $a_{j-K}$ are multiples of 3780 and
below $.0006K$ for large $K$. Thus $d=1-F_0(\text{pair})$
satisfies (1). The exceptional depths in Section 3 cost only
$o(X)$ on each interval at scale $X$, by covering with a
bounded number of intervals of relative length $.01$. At
each remaining depth use the adjustment off the two original
positions. This gives the stated 85.

Conversely, if $S$ had odd denominator part $q$, the
[midpoint estimate](../../halfway.md#1-why-the-midpoint-is-special)
would give $M\le85q(3K+4)$ eventually at successful depths,
contrary to $M>K^2/2$.
