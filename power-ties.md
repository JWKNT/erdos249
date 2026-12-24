# Repeated jumps of logarithmic size with a power saving on the tails

Take two positions with coefficients $+1,-1$. We get arbitrarily
many jumps on this fixed pair, each of size at least $c\log_2 X$
and each lowering the **actual normalized error** by a factor
of at least $X^c$. The absolute errors at all tested positions
are at most $X^{1-c}$. Between jumps there are also large drops
in the level. The positive constant $c$ can be extremely small.

The [previous construction](successive-ties.md) can prescribe
where the jumps occur and keeps prime predecessors. Here their
locations are found inside a bounded interval, and we use
composite neighbors. An equal-totient step still gives exact
doubling at the start. There can be one exceptional slot where
we have no split at logarithmic precision. We get a whole run
of large jumps away from that slot. The exception can include
the initial doubling, as detailed below.

## 1. Result

Use $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$
and $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$. For $n>v$ use the differences
and levels
$$
 \Delta f_j=f_{n+j}-f_{v+j},\qquad M_j=1+v_2(\Delta P_j),
 \qquad e_j=\Delta s_j/2^{M_j}.
$$
Fix an integer $r\ge1$ and $\eta>0$. There is an integer
$k=k(r)$ and $c=c(r,\eta)>0$ such that the following holds for
all sufficiently large $X$. Write $\ell=\log_2 X$.

At each of $\gg X/\ln X$ common depths $K\in[X,1.03X]$ we have
at least $X^{1-\eta}$ disjoint pairs $n,v\in[2.4X,2.7X]$ with
$$
 \begin{gathered}
  \varphi(n)=\varphi(v),\qquad
  a_{n-1-K}\text{ odd},\qquad a_{v-1-K}\text{ even},\\
  \Delta P_0=2\Delta P_{-1},\qquad
  \Delta s_0=2\Delta s_{-1},\\
  X^c<n-v\le X^{1-c},\qquad
                |\Delta s_j|\le X^{1-c}\quad(-1\le j<k).
 \end{gathered}                                                  \tag{1}
$$
On a common interval $[A,B]\subseteq[1,k-1]$ of offsets we have
common levels and the estimates
$$
   c\ell\le M_j\le\ell+O_k(1),\qquad
   |\Delta s_j|\asymp_k |\Delta s_0|+(n-v),\qquad
   |e_j|\le X^{1-2c}.                                            \tag{2}
$$
There are common indices
$$
         A<d_1<t_1<d_2<t_2<\cdots<d_r<t_r\le B
$$
such that
$$
 \begin{aligned}
 M_{d_i}&\le M_{d_i-1}-c\ell,
       & |e_{d_i}|&\ge X^c|e_{d_i-1}|,\\
 M_{t_i}&\ge M_{t_i-1}+1+c\ell,
       & |e_{t_i}|&\le X^{-c}|e_{t_i-1}|.
 \end{aligned}                                                    \tag{3}
$$
At $t_i$ the two inputs $2\Delta P_{t_i-1}$ and $\Delta a_{t_i}$
have identical valuation. At depth $K+1+j$ throughout $[A,B]$
the **same positions** $n-1-K,v-1-K$ give the exact midpoint
at $M_j$ with odd pairing. We may take one single value of
$\varphi(n)$ on a sublist of at least $X^c$ pairs at each depth.

Among slots $0,\ldots,k-1$ at most one has $M_j>\ell+O_k(1)$,
with an explicit cutoff in Section 3. If this slot is zero,
the exact doubling in (1) holds but we do not assert a midpoint
at the initial two depths. At unbounded scales if the series is
irrational, those two depths also give midpoints, possibly at
larger precision, by Section 5.

## 2. Forming groups of centers

Use the [prime cofactor construction](prime-cofactors.md) with
its parameter $r$ replaced by $b-1$, where $b=6r+6$. It uses
$k$ fixed in terms of $b$, $l=16b$, and a sufficiently small
constant $\delta>0$ which we take below $\min(\eta,1/100)$.
Write
$$
          H=\left\lfloor\frac{\delta\ell}{4b}\right\rfloor,
          \qquad h=\left\lfloor\frac{\delta\ell}{100k}\right\rfloor.
$$
It gives at least $X^{1-\delta-o(1)}$ parameters
$u=X^{1-\delta+o(1)}$, with at least $X^{.65\delta-o(1)}$
centers $n$ per parameter. The centers at each $u$ are multiples
of $u$ with one common totient and satisfy
$$
 \varphi(n+j)=\frac{\varphi(|j|)}{|j|}(n+j)+O_k(X^{1-2\delta})
 \quad (j=-1,1,\ldots,k-1).                                      \tag{4}
$$
There is a common list of $bl$ positive offsets such that
the joint residues of the totients modulo $2^H$ at any $l$
of them separate all the centers for fixed $u$.

Divide this increasing list into $b$ consecutive batches of
$l$ offsets. Write $j_i$ for the last offset in batch $i$.
Group the centers separately at each parameter by

* $P_{n+j_i}\bmod 2^{2H+k}$ for $1\le i\le b$,
* $P_{n+j}\bmod 2^h$ for $-1\le j<k$,
* the intervals of width $X2^{-h}$ containing $n$ and $s_n$.

There are at most
$$
        O_k(2^{b(2H+k)+(k+3)h})\le X^{.53\delta}
$$
groups per parameter for large $X$. The following estimates
apply to any two distinct members of a group.

## 3. Three observations inside one group

**The real differences.** Set $g=n-v$ and $V=|\Delta s_0|+g$.
We have $g\ge u\ge X^{1-\delta}$ by the upper bound on multipliers
in the supply proof and the chosen interval for $u$. Also
$V\le 2X2^{-h}$. For $1\le i<k$, (4) gives
$$
    \Delta a_i=\frac{\varphi(i)}{2i}g+O_k(X^{1-2\delta})
                        \asymp_k g>0 .                          \tag{5}
$$
Use
$$
        2^{-j}\Delta s_j=\Delta s_0-
                          \sum_{i=1}^j2^{-i}\Delta a_i .
$$
All $|\Delta s_j|$ for $0\le j<k$ are $O_k(V)$. At most one
of them can be smaller than $c_k V$ for some fixed $c_k>0$.
Indeed the right sides decrease in steps $\gg_k g$ and span
$O_k(g)$. If $|\Delta s_0|$ exceeds twice that span, all
have magnitude $\gg_k V$ since the span is also $\gg_k g$.
Otherwise $V=O_k(g)$ and the spacing proves the assertion.
This also explains why a jump lowers the actual error after
normalization, provided its two ends avoid this exception.

**The high precision exception.** Put $D=\lceil\ell\rceil+k+4$.
For $0\le i<j<k$,
$$
      0<\Delta P_j-2^{j-i}\Delta P_i
           =\sum_{l'=i+1}^j2^{j-l'}\Delta a_{l'}<2^D .         \tag{6}
$$
The strict sign follows from (5). The upper bound follows
even from $a_w\le w/2$. Hence at most one slot in $[0,k-1]$
can have $M_j>D$. More generally, for any such $i,j$ the two
labels $(P_{n+i},P_{n+j})\bmod2^D$ determine $n$ within the
group. We exclude the slot $-1$ here because its label is
linked to the one at zero by exact doubling.

**The low point in each batch.** For each $2\le i\le b$ consider
the block $[j_{i-1},j_i]$. Both endpoint levels exceed $2H+k$
by construction. Somewhere in the interior there is a level
at most $H$. Indeed at one of the $l$ chosen offsets $w$ in
batch $i$ the totients differ modulo $2^H$, so $2^H\nmid\Delta a_w$.
As $\Delta a_w=\Delta P_w-2\Delta P_{w-1}$, at least one
of $M_{w-1},M_w$ is at most $H$. It cannot be a boundary level.

## 4. Selecting the run and the common depths

One may simply pair within each group. We give the version that
also keeps large odd denominators on the whole selected run.
For $0\le j<k$ define
$$
     Q_j=\operatorname{den}\left(
             \frac{P_{n+j}-2^gP_{v+j}}{2^g-1}\right)
$$
in lowest terms. Call a slot bad for a pair if $M_j>D$, or if
either of
$$
        Q_j>2^{(1/2-1/\ln X)g},\qquad
                  \operatorname{ord}_{Q_j}(2)=g                 \tag{7}
$$
fails. We may require (7) at every slot in $[A,B]$.

Fix one center and one slot. The labels of partners giving a bad
slot take only $O_k((\ln X)^2)$ values modulo $2^D$. Indeed the
first reason for being bad specifies a single label. For the
other reasons apply the [fixed endpoint bound](full-order-errors.md#2-a-fixed-endpoint-on-either-side)
with parameter $1/\ln X$ separately on each side and in gap
intervals of ratio $1+1/\ln X$. Its proof needs spacing
$\gg(\ln X)^2$ with a sufficiently large constant and $D$
below that spacing, both automatic from $g\ge u$. It bounds
the number of labels per interval by five. The same estimate
works with an endpoint shifted by a bounded amount.
By (6), partners causing two or more bad slots therefore
number only $O_k((\ln X)^4)$ per fixed center.

Take a maximal disjoint matching within each group avoiding
pairs with more than one bad slot. At most $O_k((\ln X)^4)$
members per group stay unmatched, since any two remaining
members must be forbidden partners. Thus almost all centers
per parameter are matched.

For each pair remove every block meeting its bad slot or its
possible small real difference from Section 3. At most four
blocks are lost since only adjacent blocks can share a point.
Of the $b-1$ blocks at least $b-5$ remain, forming at most
five strings. As $b=6r+6$, some $r$ consecutive blocks remain.
Take their union as $[A,B]$. By the low point observation,
in each such block some single step down has size at least
$H/k$, and a later single step up has size at least $1+H/k$.
This follows by averaging on the two sides of the low point,
since each side has at most $k$ steps and the total change
on each side exceeds $H+k$. At a step increasing by more
than one, unequal valuations of the two summands would give
the smaller valuation, which proves the tie assertion.

Throughout this interval $|\Delta s_j|\asymp_k V$ and
$h<M_j\le D$. The ratios of successive absolute errors are
bounded above and below by positive constants depending only
on $k$. Dividing by $2^{M_j}$ therefore gives (2) and (3),
for instance with $c=\delta/(1000bk)$ once $X$ is sufficiently
large. The two recurrences give (1) at $-1,0$.

The matchings over all parameters have at least
$X^{1-.35\delta-o(1)}$ pairs. A center can occur for only
$X^{o(1)}$ parameters, by the divisor bound, so a greedy
selection gives that many disjoint pairs up to another
$X^{o(1)}$ factor. Pigeonhole the interval, the indices in
(3) and the exact levels on the interval. This costs at
most $O_k(D^k)=X^{o(1)}$.

For each selected pair the [translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/\ln X$ depths $K\in[X,1.03X]$ with the required
odd pairing, by taking $n-1-K$ prime $3\bmod4$. Both positions
are legal throughout the fixed range of depths, and the finite
columns agree with the prefixes modulo $2^{M_j}$ for $j\in[A,B]$
since $M_j\le D<K$. Counting incidences gives
$X^{1-.35\delta-o(1)}\ge X^{1-\eta}$ pairs at each of
$\gg X/\ln X$ depths. There are at most $X^{1-\delta+o(1)}$
parameters $u$, so each depth has a sublist of
$X^{.65\delta-o(1)}$ or more pairs with just one parameter
and hence one common totient.

## 5. Size of the missing step

Suppose $S=\sum_{i\ge1}\varphi(i)2^{-i}$ is rational with
odd denominator part $q$. The identity
$$
        P_w+s_w=2^{w-1}(S-3/4)
$$
gives $q\Delta s_j\equiv-q\Delta P_j\bmod 2^D$ for all large
$X$. Thus each slot with $M_j\le D$ has $|e_j|\ge 1/(2q)$.
On the selected run put $V=|\Delta s_0|+g$. Equivalently the
levels on that run satisfy
$$
                    M_j\le\log_2 V+O_{q,k}(1).                 \tag{8}
$$
Any excess tending to infinity at even one selected peak would
prove irrationality. The construction guarantees some levels
of order $\log X$ but the coefficient is very small. Also
$V\ge X^{1-\delta}$, so (3) alone does not approach (8).

If a slot among $0,\ldots,k-1$ has $M_j>D$, its difference
$\Delta s_j$ must vanish exactly under rationality. Indeed
$2^D\mid q\Delta s_j$ and $|q\Delta s_j|=o(2^D)$ by (1).
This also forces agreement of the two prefixes modulo $2^{K+2k}$
for every indicated depth eventually. Conversely a single exact
equality of real tails at different indices implies rationality
by the displayed identity.

If $S$ is irrational, arbitrarily large integer scales have
all pairs in (1) split at every slot $-1\le j<k$ by precision
$T=Y+\lceil10\log_2 X\rceil$, with
$N=\lfloor2.4X\rfloor-1$ and $Y=\lceil .3X\rceil+k+2$.
To see this apply the [successive-scale estimate (1)](narrow-prime-collisions.md#1-an-exact-test)
with these $N,Y,T$. The proof there needs only bounded increments,
$N-1-T\to\infty$ and $X\to\infty$. For endpoints $f<e$
in $[N,N+Y]$, take the multiplier $2^{e-N}-2^{f-N}$.
Agreement through $T$ would give
$$
  \|(2^{e-N}-2^{f-N})2^{N-1-T}S\|
          \le |s_e-s_f|/2^T\ll X/2^T ,
$$
contradicting that estimate. Since $T<K$ this proves the
assertion about the initial two depths, with no implication
that their levels are logarithmic in this case.
