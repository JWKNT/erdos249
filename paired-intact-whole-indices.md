# Deleting whole divisor indices at prescribed slots on many starts

At frequency one, [One Cell](paired-intact-one-cell.md) gives
the largest possible gain per changed row up to vanishing
relative error, by removing a **single occurrence** of a summand.
Here the same margin holds when each chosen divisor index
is deleted **everywhere**, even in both reference lists and
in the true omissions. One choice works simultaneously on
at least $X^{.08}$ starts. We prescribe the remote column,
almost any slot and almost any prime quotient in a fixed
interval. All changes use the original signs and odd pairing.
The index size is that of [Literal High](paired-intact-literal-high.md).

## 1. Statement

Use the trial, notation and permitted reference menus
$\mathcal D$ of [One Cell §1](paired-intact-one-cell.md#1-statement).
In particular $t$ is a start of the consecutive scan,
$N=\lfloor X^{.8}\rfloor$, $N\le r<2N$, $h=2p_*\Pi$,
$m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$, $P=m/10$ and
$\Pi=\prod_{p\le P}p$ over primes. Set
$$
 \begin{gathered}
  H=2h,\quad x=t+Hr,\quad
  L=\lfloor\log_2(X/(m e^{\sqrt B/4}))\rfloor,\quad
  D=2^L,\quad Q=X/D,\quad a=X^{-.05},\\
  A_i=D_L(x)-D_m(t+ih),\quad
  Y_i=D_\infty(x)-D_\infty(t+ih),\quad U_i=A_i-Y_i,\\
  H_i=\mathbb E_r\|Y_i\|,\qquad
  g_i=\Re\mathbb E_r(e(U_i)-e(A_i))
                          \qquad (i=0,1).
 \end{gathered}
$$
Write $g_{i,k}$ for the gains with reference tail ending
at $m+k$, $k\in\mathcal D$. A deletion of an index $d$
removes $\varphi(d)$ from every input $V(n)$ where
$d\mid n$, $1<d<n$, $(n/d,\Pi)=1$. Superscript $E$
denotes gains after deleting all indices of a set $E$.

**Theorem.** At each legal strict gap $G$, for all but
$o(1)$ of its legal step primes and every permitted menu,
prescribe any column $\sigma\in\Sigma=\{0,h,G,G+h\}$.
For all but $o(m)$ slots $1\le j\le L$, and each prime
$q\in[1.5Q,2Q]$ outside $o(Q/B)$ exceptions, there are
$\lceil X^{.08}\rceil$ starts satisfying
$$
       g_i\ge aH_i,\qquad g_{i,k}\ge aH_i+2^{-k}m^{-3}.
$$
These starts can be partitioned into groups. Each group
has a list of $N^{1-o(1)}$ indices in $(D,2D]$, with
the lists pairwise disjoint. Choose **any**
$1\le s\le X^{.74}$ indices from each list, with $E$
their union. At each of the indicated starts, through
depth $3m$ the only changes are at $s$ distinct
rows, each losing one summand at $x+\sigma+j$ with
quotient $q$. At both references and every requested
finite tail,
$$
 \boxed{\begin{aligned}
      g_i^E&\ge (1-1/m)aH_i+(2-o(1))s/N,\\
      g_{i,k}^E&\ge (1-1/m)aH_i+2^{-k}m^{-3}+(2-o(1))s/N .
 \end{aligned}}                                                   \tag{1}
$$

For example $s=1$ uses at most $\lceil X^{.08}\rceil$
indices in total. In (1) the errors $H_i$ refer to the
intact inputs, and the bounds hold also if the deletions
are confined to the finite actual lists. The intact gains
can still both be zero.

## 2. Almost half turns on rows with small omissions

Fix any start, $\sigma$, and an interval of rows of length
at least $N/2$. Write $n=x+\sigma+j$ and $g=(n,H)$.
Fix $0<\eta<.01$ and suppose
$$
 \eta m\le j\le(1-\eta)m,\qquad g\le X^{\eta/4}.
$$
Exclude from $[1.5Q,2Q]$ all primes dividing a difference
$$
       \sigma'+L+u-\sigma-j,\qquad
       \sigma'\in\Sigma,\quad 1\le u\le 10B .
$$
By legality and the slot restrictions these are nonzero,
so only $O(m)=o(Q/B)$ primes are excluded. For any remaining
prime $q$, condition on $q\mid n$ within the interval.
There are $\gg N/q$ rows by coprimality, and
$d=n/q\in(D,2D]$ since $2X<n<3X$ throughout the scan.
We show that for any fixed small $\xi>0$
a proportion $\gg\xi$ of the conditional rows have
$$
      \|\varphi(d)2^{-j}-1/2\|<\xi,\qquad
      |D_L(x)-D_\infty(x)|<\xi.                                \tag{2}
$$

Take the common selection $\mathcal S$ of
[Odd Numerators §§1–2](paired-intact-odd-numerators.md)
at input $n$ with $\zeta=\eta/4$ and sufficiently small
fixed $\delta$ there. On the conditional rows its mass
is at least $1/2$. Indeed $W=n/(gq)$ runs in a unit
class of step $H/g$. The expected $\log_X$ of its part
supported on primes through $X^{.39}$ is at most
$.39+o(1)$ by Mertens, counting each $p^b\le 5X$ with
probability at most $1/p^b+O(q/N)$. Thus
$P^+(W)>X^{.39}$ on at least $1-\eta/4-.39-o(1)$
of these rows, by subtracting from $\log_X W$
and bounding the remaining weight by one.

Here the one-prime branch of the selection on $qW$
applies. Its additional losses are
$o_{\delta\downarrow0}(1)+o_X(1)$ by the same counts as in
[Twisted Slots §2](paired-intact-twisted-slots.md#2-selection-and-reduction-to-a-power-saving).
Indeed the forced $q$ meets neither marking interval
nor any excluded large-prime band. The first and second
moments of the mark counts have rounding cost
$O(X^{2\delta^3}q/N)$. The prime powers, repeated factors,
excluded band and divisor and valuation tests on cofactor
primes cost $O(m\sqrt X q/N)$ in rounding. Primes dividing
$H/g$ cannot occur in $W$, and the extra $q$ in $qW$
costs only $O(B)$ in the log of the small part and one
distinct factor, with $q-1$ meeting both predecessor tests.
This proves the claimed lower bound.

For each fixed integer $l\ne0$,
$\alpha=l/(2^j(q-1))$ satisfies Odd Numerators (2).
Indeed for every $1\le b\le X^\zeta$ the numerator of
$b\varphi(g)\alpha$ has dyadic valuation at most
$2\zeta m+O_l(1)<j$, and the nonzero spacing
$1/(2^j(q-1))$ is at least $gX^{-1+\zeta}$.
On $q\mid n$, $q^2\nmid n$ we have
$\varphi(n)/(q-1)=\varphi(d)$. Restricting to those rows
and to any one further congruence costs at most two
in the sum of absolute coefficients of linear twists.
Thus on $\mathcal S$ with these restrictions the
conditional mean of $e(l\varphi(d)2^{-j})$, including
the indicators, is $O_l(q X^{-c_l})$ for some $c_l>0$
by Odd Numerators (1). We can discard $q^2\mid n$
throughout, at conditional cost $o(1)$.

At omitted inputs $x+\sigma'+L+u$ for $1\le u\le 10B$
forbid each prime $P<p\le Q2^{-u}$. The conditional
sum of their hit probabilities over the four columns
is at most $1/(8\ln2)+o(1)$ by
[Disjoint (7)](paired-disjoint.md#3-why-the-other-lists-can-be-shorter),
since $q$ is excluded and CRT rounding is now $O(q/N)$.
Apply the preceding harmonic estimate to the signed
measure on $\varphi(d)2^{-j}$ on the selection without
$q^2\mid n$, weighted by one minus the number of forbidden
hits. The mass is at least $.3$ and total variation is
bounded. Each nonzero harmonic tends to zero since there
are only $X^{o(1)}$ congruences. Thus every subsequential
weak limit is a multiple of Haar of mass at least $.3$.
Testing with a continuous bump supported on the first
arc in (2), between zero and one with integral $\xi$,
gives a proportion $\gg\xi$ there with no forbidden hits.

All remaining contributions to the absolute omission
have mean $o(1)$ as in Disjoint §3. In fact $p_*$
costs $O(Q/p_*)$, the forced $q$ cannot hit, and with
$z_u=\max(P,Q2^{-u})$ the other primes have total cost
$$
    \ll\sum_{u\le10B} Q2^{-u}
          \left(\frac1{z_u\ln z_u}+\frac{q B}N\right)=o(1).
$$
Later slots cost $O(Q2^{-10B})$ directly. This proves (2).

## 3. Separating the indices

Use [Abundant Menus](paired-intact-abundant-menus.md)
with $\gamma=.0245,\ \beta=.05,\ \lambda=1/m$.
The intact bounds hold at least $X^{.0802}$ times since
$.2-.1/\ln2+.0245>.0802$. Let $\eta,\xi$ decrease
to zero sufficiently slowly in §2. Each start loses
$o(m)$ slots to the restrictions there since
$\sum_j\ln g\ll mB$ by counting multiples of the prime
powers of $H$. Thus for all but $o(m)$ slots we can
retain $1-o(1)$ of the starts by Markov.

Partition the scan into intervals of length
$\lfloor NH/8\rfloor$, shortening the last one.
Use offsets
$$
              \Sigma_*=\{b h+vG:b=0,1,2,\quad v=0,1\}
$$
to include every reference. Any common index in $(D,2D]$
at two addresses through $3m$ has prime quotients
$q,q'\in[Q,4Q]$, since each quotient is coprime to $\Pi$
and $4Q<P^2$. Within the same interval, with left endpoint
$t_*$ and offsets $\sigma,\sigma'$, we have
$$
        q'/q=(t_*+\sigma')/(t_*+\sigma)+O(X^{-.055}).
$$
Here $NH/X=X^{-.2+.1/\ln2+o(1)}$. If $q'\ne q$,
the ratio determines both primes and distinct ratios
are spaced by $\gg Q^{-2}$. Thus for each interval we
can exclude boundedly many primes $q$ to avoid all such
conflicts there. By averaging, outside $o(Q/B)$ primes
$q\in[1.5Q,2Q]$ we retain $1-o(1)$ of the starts.
Make also the global exclusions of §2.

Join distinct intervals with endpoints $t_*,t_*'$
if in either orientation
$$
       |(q'/q)(t_*+\sigma)-(t_*'+\sigma')|\le100 NH
$$
for some $\sigma,\sigma'\in\Sigma_*$ and any integer
$Q\le q'\le 4Q$. All possible repeated indices across
intervals with first quotient $q$ give edges, since
inputs differ from their centers by at most $5NH$.
The degree is $O(Q)$ by the grid spacing of the endpoints.
Color greedily and keep the color containing most starts.

In each surviving interval join distinct residue classes
of starts modulo $H$ if their difference equals a difference
of offsets modulo $H$ plus an integer in $[-3m,3m]$.
The degree is $O(m)$. Again keep the most populous color
in a greedy coloring. Both steps together lose a subpower
factor, leaving at least $\lceil X^{.08}\rceil$ starts.
Keep that many and group by interval and residue class.

Any repetition of a chosen index through $3m$ therefore
requires equal quotients and equal inputs in the same
group. Since $p_*\mid h$ and $p_*\nmid G+u$ for
$|u|\le3m$, it must be at the same depth and on the
same side of the gap. A remote site cannot then coincide
with a reference site since the starts vary by at most
$NH/8$ and $r\ge N$. Two remote offsets on the same
side differ by at most $h$, hence coincide if equal
modulo $H$. Thus all repetitions of a selected remote
hit must be at the same base site $x$, column and slot.

## 4. Choosing the common changes

In each group the base-site windows $\{t+Hr:N\le r<2N\}$
overlap in at least $7N/8$ sites. Use §2 there with any
one representative. This gives $N^{1-o(1)}$ sites
satisfying (2), before testing the discrepancies.

Consider starts and references in this group for which
$H_i\le4mX^{.74}/(aN)$. If any exist, impose
$\|Y_i\|\le X^{-.003}$ for just one such choice.
This eliminates $O(mX^{.793})$ sites by Markov.
All other such choices now have $\|Y_i\|=o(1)$ on
the remaining sites. Indeed the corresponding
$D_\infty(t+ih)$ differ modulo one by at most twice
the sum of the two discrepancies, by the triangle
inequality averaged over the common window.

Use $d=(x+\sigma+j)/q$ on these sites for the list
of the group. Section 3 gives the claimed disjointness
and all effects through $3m$. At each reference
meeting the threshold above, (2) and the uniform
$O(1/B)$ reference tail of [Disjoint (5)](paired-disjoint.md)
give $\cos(2\pi A_i)=1-o(1)$ there. The change by
a near half turn improves the numerator by $2-o(1)$.
At other references the loss is at most $2s/N$ and
$aH_i/m>4s/N$, as in One Cell §3.
The total omission change beyond $3m$ is
$O(X2^{-3m})=o(1/N)$ by positivity within each
proper-divisor sum. This proves (1).
