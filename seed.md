# An interval where the preceding labels rarely repeat

Consider a sequence of failures of nine-column adjustment for
$0\le z\le0.99K$ with $z/K\to\tau$. Use the colors in
[the restriction on triangles](colors.md). For $e=2p,p$ with
$p$ prime, the integer value $a_e=(p-1)/2$ divided by $K$
ranges respectively in
$$
                   A=(1/2,3/4),\qquad B=(1,3/2)
$$
up to endpoint rounding. We work strictly inside the intervals,
where the endpoint and its preceding column are both available
apart from a bounded list of exclusions.

**Claim.** There is a fixed open subinterval of $A$ on which
there are $o(K/\ln K)$ endpoints of color $C$. Recall that $C$
means the preceding label has more than $H$ copies among the
allowed columns.

## 1. Five primes and their pair sums

Choose $x\in A$ with $2x-\tau\in A\cup B$. This is possible
since $2A-B=(-1/2,1/2)$ and $2A-A=(1/4,1)$, where $2A$
denotes the doubled interval. Take five variables $X_i$ near
$xK$. Use the five integer values $X_i$ from endpoints of type
$A$ and the ten values
$$
                    Y_{ij}=X_i+X_j-z,\qquad i<j,
$$
from the type containing $2x-\tau$. Also use
$$
                   W_1=z+X_2-X_3,\qquad W_2=z+X_4-X_5 .
$$
Realize the latter two as $a_{mp}=F(p-1)/2$ where $F=\varphi(m)$
for an auxiliary multiplier $m$ from
[the multiplier construction](propagate.md#1-auxiliary-multipliers).
We need $(F,105)=1$ and $F\not\equiv z\bmod 3$. According to
$z\bmod 3$ we may use either of two fixed choices.

For $\tau>0$ take $F/m$ sufficiently close to $4\tau/5$ that
$\tau$ is interior to $(F/m,3F/(2m))$. If $\tau=0$ choose
$F/m$ small and center both $(X_2-X_3)/K$ and $(X_4-X_5)/K$
at $5F/(4m)$, by moving their centers slightly from $x$.
All variables may now range independently in a product of
fixed open intervals times $K$, with positive margins at
every endpoint. Use the same interval about $x$ for $X_1/K$
for both choices of $m$.

The required prime forms are
$$
             2X_i+1,\qquad 2Y_{ij}+1,\qquad 1+2W_j/F .
$$
They have pairwise nonproportional linear parts and complexity
at most two. For a target supported on two coordinates, group
the other forms by omitting the first coordinate, omitting the
second, or using both, assigning ties arbitrarily. The last
group contains at most one form, independent of the target.
For a singleton target group the others by omitting that
coordinate, sums involving it, and differences involving it.
The incident sums cannot span the target since their remaining
coordinates are distinct. There is at most one incident difference.

Use the [extension lemma](extensions.md) with root $X_1$,
subject to the local check below. We may avoid all exceptional
triangles and the bounded list of excluded columns. The triangles
are the ten triples $X_i,X_j,Y_{ij}$ with signs $+,+,-$ and
the two additional equations
$$
                W_1-Y_{12}+Y_{13}=W_2-Y_{14}+Y_{15}=z .
$$
Each involves independent forms in any two positions. The loss
from a bounded list of forbidden positions is also negligible
since each fixes at least one nonconstant form.

Suppose $X_1$ has color $C$. In the ten triangles no two $X_i$
can be $D$, and none can be $E$ because of the edge to $X_1$.
Thus one of the pairs $(X_2,X_3),(X_4,X_5)$ consists of two
$C$ vertices. For the first pair this forces both $Y_{12},Y_{13}$
to be $D$. For the second pair it forces both $Y_{14},Y_{15}$
to be $D$. Either contradicts the two additional equations.
This proves the claim once local feasibility is verified.

## 2. Every allowed root extends locally

Use common denominator $F$. At 2 impose
$X_2-X_3=X_4-X_5\equiv-z\bmod 2^{v_2(F)}$. This gives odd
values of both auxiliary forms and the other forms are odd
automatically.

At an odd prime $\ell$ let $r=X_1$ be the pinned residue,
$c=-1/2$ and $b=z+c$ in the residue field. We have $r\ne c$.
Put $X_2=X_4=s$ and $X_3=X_5=t$ modulo $\ell$.
The ordinary forms require
$$
        s,t\notin\{c,b-r,b/2\},\qquad s+t\ne b .           \tag{1}
$$
If $\ell\mid F$ then $\ell\ge11$. Set $s-t=-z$, leaving
at most seven excluded choices for $s$. Lift both differences
to $-z\bmod \ell^{1+v_\ell(F)}$ so the auxiliary forms are
one modulo $\ell$.

Otherwise take $s=t$ unless $2z+F=0\bmod\ell$. A permitted
common value always exists. At $\ell=3$ take $s=r$ if
$2r\ne b$ and otherwise take the residue other than $r,c$.
Our choice of $F$ ensures $2z+F\ne0\bmod3$.

In the remaining case $\ell\ge5$ we need distinct $s,t$
satisfying (1), since the auxiliary forms are then nonzero.
Three allowed residues suffice, as at most one partner of a
chosen residue has forbidden sum. If only two remain then
$\ell=5$ and all three exclusions are distinct. The two
remaining residues cannot sum to $b$. Otherwise reflection
$u\mapsto b-u$ preserves the three exclusions too, fixes
$b/2$ and swaps $c,b-r$, which implies $r=c$. This completes
the local check.
