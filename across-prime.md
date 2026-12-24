# A high first bit before the prime and any lower bit at the prime

We combine [the conditional law before a prime](prime-backward-law.md)
with [groups realizing every odd class](short-prime-groups.md#5-all-odd-classes-at-once).
The same two signed positions work before the prime, at the prime,
and through a block after it. The bit at the prime can be prescribed
**after** the first endpoint and depth are fixed.

## 1. Statement

Use $a_i=\varphi(i)/2$, $P_i=\sum_{j=3}^i 2^{i-j}a_j$,
$V_i=1+v_2(P_i)$ and $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$. Put
$$
  I=[2.41X,2.69X],\quad L=\ln X,\quad B=\ln L,\qquad
  k=\lfloor2B-20\sqrt{2B\ln B}\rfloor-1 .
$$
Fix $7/12<\gamma<1$ and $0<\epsilon<1$.
For every sufficiently large $X$, at all but $o(X)$ integer
depths $K\in[X+1,1.05X]$ the following holds.

There are $\gg X/L^2$ primes $p\in I$ with $a_{p-K}$ odd.
All but $o(X/L^2)$ of these primes have the following property.
Write $m=V_{p-1}$, so that
$$
                 k<m=(2+o(1))B.
$$
For **each** $1\le d\le k$ there are at least
$\lfloor L^{1-\epsilon}\rfloor$ partner primes $r\in I$ with
$$
   0<|p-r|\le\lceil X^\gamma\rceil,\qquad
   a_{r-K}\ \text{even},\qquad V_{r-1}>m .
$$
The partners may be chosen without reuse across the entire list
of first primes and levels at $K$.

For the positions $u=p-K,v=r-K$ let
$W_D(n)=\sum_{l=1}^D2^{D-l}a_{n+l}$. At the following depths
use the indicated precisions.
$$
 \begin{array}{c|c}
       D& m_D\\ \hline
       K-1 & m\\
       K+j,\quad 0\le j\le k-d & d+j
 \end{array}
$$
Then for some $c_\gamma>0$ depending only on $\gamma$,
$$
 \begin{gathered}
   W_D(u)-W_D(v)\equiv2^{m_D-1}\pmod{2^{m_D}},\\
       |s_{u+D}-s_{v+D}|\le X\exp(-c_\gamma\sqrt L).
                                                               \tag{1}
 \end{gathered}
$$
The columns are legal at every displayed depth and $a_u-a_v$
is odd throughout. For example taking $d=1$ gives a first bit
above $k$, followed by the full list $1,2,\ldots,k$.

The real tolerance in (1) still greatly exceeds $2^{m_D}$.
The result gives no vanishing normalized error.

## 2. Finding a higher level without changing the residue

Partition $I$ into intervals of $H=\lceil X^\gamma\rceil$
integers, discarding the final incomplete interval at cost
$o(X/L)$ primes. For the forward record in
[the conditional law](prime-backward-law.md#1-what-can-be-conditioned-on)
take $M=1$ there and replace the location coordinate by this
interval index, decreasing the positive constant $c$ there as
necessary.

Equation (2) of that law still holds with this substitution.
Indeed, replace (5) there by the first
[short-interval twist bound](short-prime-groups.md#2-short-interval-prime-averages)
applied on each interval and summed with weight $H/X$.
Use the same fixed smooth approximation to the interval indicator
in each interval, with $L^1$ error at most $\zeta>0$.
By the unweighted prime count on subintervals of any fixed
positive relative length, the boundary strips of relative width
$\zeta$ cost $O(\zeta X/L)$ primes in total. Equivalently one
can use smooth majorants of those strips and the principal
character estimate. For each fixed $\zeta$ the twist bound is
$O_\zeta(1)$ on summing. Reduce the conductor cutoff to $X^\eta$
as in that bound. Since the residue modulus here is just
$2^{\lceil4B\rceil+4}$, all approximating conductors fit after
decreasing $c$ in terms of $\gamma$, independently of $\zeta$.
The remaining coefficient and approximation errors tend to zero.
Taking $\zeta\downarrow0$ proves the same total variation comparison.
The omitted-prime estimates are needed only on the full interval
$I$, so no short-interval estimates for omitted factors are necessary.

Fix a large constant $A>0$ temporarily, and write
$$
        b_0=\sqrt{6B/\ln B},\qquad
        a_0=2B-b_0\big(\ln B-\ln\ln B+\tfrac12\ln(3/\pi)\big),
        \qquad T=a_0+Ab_0,\qquad \rho=\exp(-e^A).
$$
By the conditional law all but $o(X/L)$ primes lie in records
where a fraction at least $\rho/2$ have $V_{r-1}>T$. Assign
each prime $q$ there an image $r=R(q)$ from that upper fraction
in the same record, cycling through the list. Every image has
at most $C_A=\lceil2/\rho\rceil$ preimages. Delete from the domain
the primes whose images fail the screen of
[Section 1 of the grouping theorem](short-prime-groups.md#1-result).
This costs $o(X/L)$ primes, by bounded multiplicity.
For every remaining $q$,
$$
 \begin{gathered}
 R(q)\equiv q\bmod 2^{k+1},\qquad V_{R(q)-1}>T,\\
  |s_{q+j}-s_{R(q)+j}|\le X\exp(-c'\sqrt L)
                                  \quad(-1\le j\le k).          \tag{2}
 \end{gathered}
$$
Both primes belong to the same interval of length $H$.
The real estimate follows as in (1) of the conditional law,
using $H=o(X\exp(-c'\sqrt L))$.

## 3. Keeping all choices of the bit

In each length-$H$ interval use complete groups from the
[grouping theorem](short-prime-groups.md#5-all-odd-classes-at-once)
with a dyadic modulus $Q$ in
$[2^{k+1}L^5,2^{k+2}L^5)$. This is in its allowed range.
These disjoint groups cover all but $o(X/L)$ primes in total.
Each group consists of $Q/2$ screened primes, one in each
odd class modulo $Q$. The real estimate in (2) holds between
any two members, possibly with a smaller positive exponent
constant.

Within a group use the binary tree of the residues through
$2^{k+1}$, starting with their common odd bit. Each of the
$k$ splits divides a node into two equal children. A leaf has
at least $L^5$ members. Delete as first primes all members of
any node for which more than one quarter of its members are
outside the domain of $R$. This costs $o(X/L)$ first primes.
Indeed the maximal such nodes are disjoint and have total size
at most four times the number outside the domain. The deletion
does not restrict the use of the remaining domain as a source
of partners.

For each surviving first prime $p$ and each $1\le d\le k$ let
$S(p,d)$ be the opposite child at the split from $2^d$ to
$2^{d+1}$. At least half of its members are in the domain of
$R$, since its parent contains $p$ and the children are equal.
For any such $q$, set $r=R(q)$. Then $v_2(p-r)=d$.
Restrict the first primes further to $k<V_{p-1}\le T$, losing
at most $(\rho+o(1))$ of all primes by the same limiting law
since $(k-a_0)/b_0\to-\infty$.

Now $V_{r-1}>T$ gives the stated first bit at $p-1,r-1$.
Both $p,r$ are screened, hence for $0\le j\le k$,
$$
           P_{p+j}-P_{r+j}\equiv2^j(p-r)/2\bmod 2^k.
$$
This gives precisely $d+j$ while $d+j\le k$. The real estimates
follow by adding the two bounds along $p,q,r$ and decreasing
the exponent constant. There is no factor growing with the
number of depths. Since both endpoints stay in the interior
of $[2.4X,2.7X]$, and all relevant precisions are below $K-1$,
this proves (1) once parity is arranged.

## 4. Assigning distinct even partners at one depth

Mark a position $i$ if $a_{i-K}$ is odd. By
[the prime difference count](prime-run-matching.md#3-odd-pairing-at-almost-every-starting-depth)
with starting depth $K-1$, almost every $K$ has $\gg X/L^2$
marked primes in $I$. The expected number of marks on all first
primes discarded above is $O((\rho+o(1))X/L^2)$ by the uniform
one-position estimate there.

Put $\delta=\epsilon/3$. Outside a family of groups containing
in total $o(X/L^2)$ members, we can require simultaneously at
every node $S$ in a remaining group that
$$
 \begin{aligned}
  \#\{i\in S:i\text{ marked}\}&\le |S|L^{-1+\delta},\\
  \#\{q\in S\cap\operatorname{dom}R:R(q)\text{ marked}\}
                                           &\le |S|/4.        \tag{3}
 \end{aligned}
$$
This holds for all but $o(X)$ depths. To see it first ignore
higher prime powers and twice higher powers. For each node apply
[the simultaneous mark bound](prime-pair-candidates.md#2-uniform-control-in-the-depth-block)
to its members and separately to its distinct images. Use thresholds
$|S|L^{-1+\delta}$ and $|S|/(4C_A)$ respectively.
At moment order $\lceil B\rceil$ the two failure probabilities
are bounded by
$$
       (O(B^4)L^{-\delta})^{\lceil B\rceil}
                  +(O_A(B^4)/L)^{\lceil B\rceil},
$$
smaller than every fixed power of $1/L$. This uses
$|S|\ge L^5$ and the multiplicity bound for $R$.
There are only $L^{O(1)}$ nodes per group, so summing the
expected sizes of failed groups and applying Markov proves
the assertion. At each depth discard also the groups affected
by higher powers or twice higher powers, as members or images.
This costs at most $O_A(Q\sqrt X L)=o(X/L^2)$ members.

In each remaining group take every eligible marked $p$ as
first prime. For a demand $(p,d)$ there are at least
$|S(p,d)|/4$ choices of $q$ in the domain with $R(q)$ unmarked.
Give this demand $\lfloor L^{1-\epsilon}\rfloor$ copies,
and let each copy spread one unit equally over all its choices,
crediting the final images $R(q)$. For a fixed $q$ and a fixed
$d$ the possible first primes lie in the sibling of the node
of $q$ at that split. Thus by the first bound in (3) the total
credit via this $q$ for this $d$ is at most $4L^{\delta-\epsilon}$.
The total credit to any image across all groups is at most
$4C_A k L^{\delta-\epsilon}=o(1)$. In particular every set of
demand copies has at least as many neighboring images as copies,
by summing its credits. Hall's marriage theorem supplies the
desired disjoint assignment. All images are unmarked and hence
different from every marked first prime.

Finally take $A$ arbitrarily large. The expected discarded marks
bound loses at most $O(\sqrt\rho)X/L^2$ marks outside
$O(\sqrt\rho)X$ depths in the limit by Markov's inequality.
Sending $A\to\infty$ sufficiently slowly gives the two little-oh
bounds and $T=(2+o(1))B$. Neither exponent constant in the
real estimates depends on $A$.
