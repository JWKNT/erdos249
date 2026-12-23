# Propagating a prime interval with few heavy left labels

Use the colors and exceptional triangles of [the color reduction](colors.md).
We use the [prime extension lemma](extensions.md) for a fixed root.
The root varies over a proportional interval of primes. A point in a
real interval always refers to the **normalized value** $a_e/K$ and
we work inside the endpoint window $2K<e<3K$ with any bounded
number of physical columns forbidden. Omit vertices touching a forbidden
column or outside the original column range. We may also trim
$o(K)$ endpoints from each end of the window and restrict all
label counts and witnesses to this smaller pool. Every fixed
interior interval used below survives this trimming.

Take any sequence of failed nine-column adjustments with
$0\le z\le0.99K$, passing to a subsequence with
$z/K\longrightarrow \tau\in[0,0.99]$.
Use the endpoints $e=bp$ for a prime $p$ and $b\in\{1,2,3,6\}$,
so $a_e=\varphi(b)(p-1)/2$. The open limiting value intervals are
$$
   A=(1/2,3/4)\quad(b=2),\qquad B=(1,3/2)\quad(b=1),
$$
$$
   I_3=(2/3,1),\qquad I_6=(1/3,1/2).
$$
Call $A,B$ ordinary. Vertices of different types are distinguished
even when their value intervals overlap. We use further fixed
multipliers as auxiliary vertices. Color by multiplicities on the
full allowed physical columns, independently of which auxiliary
vertices are used.

**Proposition.** Suppose some nonempty open subinterval of $A$
or $B$ contains $o(K/\ln K)$ vertices of color $C$ of its ordinary
type. Then the total number of $C$ vertices for all four types is
$o(K/\ln K)$.

## 1. Auxiliary multipliers

For any nonempty open subinterval of $(0,1)$, one can take
a fixed $m>1$ such that $F=\varphi(m)$ is coprime to $105$,
has either prescribed nonzero residue modulo three, and
$F/m$ belongs to the given interval.

Indeed by the prime number theorem in progressions the sum of
reciprocals of primes congruent to $-1$ modulo $105$ diverges.
Multiply sufficiently large such primes, stopping when the product
of $1-1/p$ first drops below the upper endpoint. The factors can
start close enough to one that the product stays above the lower
endpoint. Every factor $p-1$ is coprime to $105$. Squaring one
prime in the product for $m$ multiplies $F$ by that prime, so
it flips the sign modulo three without changing $F/m$.

In particular, given any $\eta>0$, choose
$\omega\in(0,1)$ with $|\omega-\tau|<\eta$. Choose $m$ so that
$$
          F/m<\omega<3F/(2m),\qquad 3\nmid F(2z+F).           \tag{1}
$$
A fixed finite list of choices suffices by treating $z\bmod3$
separately. The auxiliary endpoint $mq$ with $q$ prime can then
have normalized value near $\omega$. At $\tau=0$ take $\omega$
small and strictly positive.

## 2. Passing from a known interval to a neighbor

Call a point *good* for its type if some open neighborhood in
the corresponding interval contains $o(K/\ln K)$ vertices of
color $C$. Suppose $t$ in any of the four intervals has a real
relation
$$
              \epsilon_t t+\epsilon_u u+\epsilon_v v=\tau,
                                                               \tag{2}
$$
where $u,v$ are interior ordinary points, $u$ is good, and the
three signs are fixed in $\{1,-1\}$. We claim $t$ is good.

Let $b$ be the type of $t$, $d=\varphi(b)$ and
$T=dx$ with $2x+1$ the root prime. Take the two additional free
integer variables $U,q$ and write
$$
 \begin{aligned}
 W&=F(q-1)/2, & h&=W-z, & U'&=U-h,\\
 V&=\epsilon_v(z-\epsilon_t T-\epsilon_u U),&
 V'&=\epsilon_v(z-\epsilon_t T-\epsilon_u U').
 \end{aligned}
$$
Here $F$ is even. Require the six forms
$$
           2x+1,\quad 2U+1,\quad 2V+1,\quad
                    2U'+1,\quad 2V'+1,\quad q               \tag{3}
$$
to be prime. The values $U,U'$ correspond to the type of $u$,
and $V,V'$ to the type of $v$. For $W$ use type $m$. Choose
$\eta$ in Section 1 small enough that $u-(\omega-\tau)$ stays
in the good neighborhood of $u$, and
$v+\epsilon_v\epsilon_u(\omega-\tau)$ stays in its ordinary
interval. There is then a fixed product of open intervals for
$x/K,U/K,q/K$ about $t/d,u,2\omega/F$ where all these conditions
hold for large $K$, shrinking the intervals to have fixed positive
margins. This uses $z/K\to\tau$ and the interior choices above.
If $m$ depends on $z\bmod3$, take a common root interval for
these finitely many choices. The three triangles are
$$
       \epsilon_t T+\epsilon_u U+\epsilon_v V=z,\qquad
       \epsilon_t T+\epsilon_u U'+\epsilon_v V'=z,\qquad
                                W-U+U'=z.                    \tag{4}
$$

The linear parts in (3), up to nonzero scalar multiples, are
the six pairwise differences of the four points
$$
                   0,\quad U,\quad U',\quad
                      -\epsilon_t\epsilon_u T
$$
viewed as linear parts. These points are affinely independent
since $U,U',T$ have independent linear parts. Thus the forms are
pairwise nonproportional and have complexity at most one. For
each target edge split the others according as they touch its
first endpoint or not. Each part omits one endpoint of the target,
so its differences cannot span the target difference. The
[prime extension lemma](extensions.md) explains why gluing
two copies at a single form preserves the complexity bound.

At any prime $\ell$ and any root class $x$ with
$2x+1\ne0\bmod\ell$ there are classes $U,q$ making every form
nonzero. At two take $q$ odd. At three take $q=1+2z/F$, a
nonzero class by (1). Then $h=0$ modulo three, and $U$ has at
most two forbidden classes. For $\ell\ge5$ choose any nonzero
$q$ and avoid at most four classes of $U$. Thus the root-wise
local hypothesis holds.

Apply the extension lemma to (3). Every triangle of (4)
contains two independent linear parts. Hence we can discard
configurations with any exceptional triangle, and also those
with $U$ or $U'$ of color $C$, by goodness of the neighborhood
of $u$ and the final estimates in the lemma. A bounded number of
forbidden positions or coincidences of physical columns in a
triangle cost $O(K^2)$ configurations, since distinct endpoint
forms have nonproportional linear parts. This too is negligible
compared with $K^3/(\ln K)^6$.

If a root of color $C$ has a surviving extension, then in each
of the first two triangles the other colors must be $C,D$.
Both $U,U'$ must therefore be $D$. Their common triangle is
impossible. All but $o(K/\ln K)$ roots have surviving extensions,
so $t$ is good.

## 3. The real intervals

Join two ordinary points by an edge whenever they can occur
together in a relation (2) completed by any third ordinary
point. The relation of adjacency is open, since the third
point can absorb a small change. Goodness passes in either
direction along every edge by Section 2.

Every $t\in A$ has an edge. Indeed $|\tau-t|<3/4$, which can
be written as a signed sum of two ordinary points using
$B-B=(-1/2,1/2)$ and $B-A=(1/4,1)$. Therefore every connected
component of the graph which meets $A$ meets it in a relatively
open set. At each point use one edge to reach all nearby points
via its other vertex. As $A$ is a real interval, all its points
belong to a single graph component.

Moreover every $t$ in $B,I_3,I_6$ can be completed using one
vertex of $A$ and one ordinary vertex except possibly when
$|\tau-t|$ equals $1/4$ or $1$. Indeed $|\tau-t|<3/2$ and
we can use
$$
        A-A=(-1/4,1/4),\quad B-A=(1/4,1),\quad
        A+A=(1,3/2).
$$
A nonempty seed interval in $B$ therefore reaches $A$, and
once $A$ is good these same completions give goodness throughout
all four intervals up to finitely many points.

Finally remove fixed neighborhoods of arbitrarily small total
length around the exceptions and interval boundaries. A finite
subcover of good neighborhoods suffices on the remaining compact
pieces. On the removed intervals the prime number theorem gives
an arbitrarily small upper limit for the number of vertices in
units of $K/\ln K$. This proves the proposition.
