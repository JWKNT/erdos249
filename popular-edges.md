# Using repeated differences of the adjacent labels

A [second weighting argument](neighbor-energy.md) improves the bounds in this note.

In the [setting of the adjacent-prime argument](joint-edges.md),
put $R=|A|$ and $D_\pm=|A\pm A|$. The following estimates hold at
every sufficiently large scale, uniformly in the depth and modulus
and after any $o(X)$ deletions in the specified endpoint interval.
$$
\begin{aligned}
 D_-&\ge X^{-o(1)}\max\{X^{31/41},X^{11}/R^{20}\},\\
 D_+&\ge X^{-o(1)}\max\{X^{27/40},X^{14}/R^{26}\}.
\end{aligned}                                                     \tag{1}
$$
The key is to count the representations of one coordinate of
an injective map. A reflection lets us reuse that count for sums.

## 1. Popular differences

Use [Sections 1–2 of the graph argument](joint-edges.md#1-a-dense-graph-at-every-scale).
There are $N$ edges $(u,v)$ with $v-2u$ distinct modulo $M$ and
$w=rv+su+t$ in the ordinary representatives, $rs\ne0$.
Suppose each of $u,v,w$ takes at most $H$ distinct values. Write
$\delta=N/H^2$, $d=\delta^{-3}$. We prove
$$
              D_-\gg N\delta^{10},\qquad D_+\gg N\delta^{13}. \tag{2}
$$

Take the sets $C\subset T$ constructed there, $n=|C|\ge |T|/2$.
Then $n\gg\delta H$, each $u\in C$ has degree at least $\delta H/2$,
and $|C-C|\ll H\delta^{-5}\ll nd^2$. Each $z\in C$ has at
least $n/2$ partners $u\in C$ with at least $\eta\delta^2 H$
common neighbors, since it has at most $|T|/4$ bad partners in $T$.

The differences of these good pairs belong to a set $\Delta$
of size $\ll H/\delta^2\ll nd$. Indeed each common neighbor $v$
provides an ordered pair of edge labels with difference $s(u-z)$.
These ordered pairs are distinct as $v$ varies since $r\ne0$.
Different integer differences $u-z$ require disjoint pairs since
$s\ne0$. There are at most $H^2$ pairs to spend. Now reduce all
differences modulo $M$, which can only decrease the size of $\Delta$.

Write $r_-(a)$ for the number of ordered representations of $a$
in $C-C$ in the cyclic group. For a sufficiently small absolute
$\gamma>0$ at most $n^2/32$ good pairs have
$r_-(u-z)<\gamma n/d$, by the size of $\Delta$. Thus there is
a set $G\subset C$ of size at least $7n/8$ such that
$$
        \sum_{u\in C}r_-(u-z)\gg n^2/d\qquad (z\in G).        \tag{3}
$$
Indeed remove each $z$ with more than $n/4$ such pairs.

At least a constant times $n^2$ ordered pairs in $G^2$ are still
good. Cauchy–Schwarz on their differences gives
$$
 \sum_a r_{G+G}(a)^2=\sum_a r_{G-G}(a)^2\gg n^3/d.
$$
The equality counts the same quadruples by rearrangement. Since
$\sum_a r_{G+G}(a)=|G|^2$, there is a residue $b$ such that
$$
                  |G\cap(b-G)|\gg n/d .                      \tag{4}
$$

## 2. Weighting the second coordinate

In the cyclic group let
$$
   F(y)=\#\{x\in C:y-x\in C-C\},\qquad
   \sum_y F(y)=n|C-C|\ll n^2d^2 .
$$
For $u,z\in C$ we have $F(2u-z)\ge r_-(u-z)$. In fact every
$u-z=x-z'$ with $x,z'\in C$ gives $2u-z=x+(u-z')$,
and the $x$ are distinct.

For each edge out of $u\in C$ and each $z\in G$, record
$$
                         (v-z,\,2u-z).
$$
Subtracting the coordinates determines $v-2u$, hence the edge and
then $z$. Count these distinct pairs with weight $F$ on the second
coordinate. Using (3) and the degree bound gives
$$
        D_- n^2d^2 \gg \delta H |G|\, n^2/d .
$$
For sums take $z\in G\cap(b-G)$ and record instead
$$
                       (v+(b-z),\,2u-z).
$$
The difference is now $v-2u+b$, again injective on edges. Since
$b-z\in C$, (3) and (4) give
$$
        D_+ n^2d^2 \gg \delta H (n/d)\, n^2/d .
$$
Substitute $\delta H n\gg N\delta$ and $d=\delta^{-3}$ to
obtain (2).

## 3. Substitution and parity

Use the [joint Dickman sample](joint-edges.md#1-a-dense-graph-at-every-scale)
with $N=X^{1-o(1)}$. First put $H=R$ to get the terms involving
$R$ in (1). Next use the [frequency bounds](joint-edges.md#3-forcing-small-projections-if-ordinary-differences-are-scarce)
at the three indices, retaining a fixed positive fraction of the
sample. For differences we can take $H\ll D_-^2/N$, and for sums
$H\ll(D_+^3/N)^{1/2}$. The new densities in (2) are at least
constant multiples of $N^3/D_-^4$ and $N^2/D_+^3$ respectively.
This yields
$$
                  D_-^{41}\gg N^{31},\qquad D_+^{40}\gg N^{27},
$$
as asserted.

The [same parity transfer](joint-edges.md#4-sums-and-the-odd-pairing)
gives at least $X^{31/41-o(1)}$ differences or $X^{27/40-o(1)}$
sums at $\gg X/\ln X$ depths per scale, separately for each sign.
One position is a positive prime $3\bmod4$, and the other current
entry is even. These exponents are below one. They leave open
whether even the two-position count divided by $K$ is unbounded.
