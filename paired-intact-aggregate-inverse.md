# A single-row inverse estimate for the actual residual

Use the setup of [Aggregate Precision §1](paired-intact-aggregate-precision.md#1-setup-and-estimates),
with the original fixed legal gap, step, row and reference.
Take any interval $I$ of at least $.001X$ consecutive
original starts in $[2.556X,2.634X]$, and $K=m^{O(1)}$.
Here $m=1+\lfloor\log_2 X\rfloor$, $T$ is the forward shift
and $f_d(n)=(n/d)\mathbf1_{d\mid n}$. Write
$$
 \begin{aligned}
 P(T)&=(T^h-1)(T^G-1)(T^{2rh}-T^{ih}),\\
 R_D&=P(T)\left(\varphi-\sum_{d\le D}\mu(d) f_d\right),\\
 A_D(t)&=R_D(t+K+1),\qquad t\in I.
 \end{aligned}
$$
In particular $|A_D(t)|\le X^{.5+o(1)}$ for
$.01\sqrt X\le D\le .011\sqrt X$ by Möbius inversion. Indeed
each divisor $d>D$ costs $O(X/d)$ and the number of
divisors of each physical argument is $X^{o(1)}$.

## 1. Result

For all but $o(\sqrt X)$ integer cutoffs $D$ in this band,
$$
    \sigma_D:=\left(\sum_{t\in I}A_D(t)^2\right)^{1/2}=X^{1+o(1)}
$$
and, for **every** real $\beta$,
$$
   \sum_{t\in I}\|\beta A_D(t)\|^2\le m^2
                \ \Longrightarrow\
              \|\beta\|\le m/\sigma_D.                          \tag{1}
$$
More generally, fix **any** signs $s_t\in\{-1,1\}$ on $I$,
the same for all cutoffs. Write $B_D(t)=s_t A_D(t)$,
let $\bar B_D$ be its mean, and set
$$
          v_D=\left(\sum_{t\in I}(B_D(t)-\bar B_D)^2\right)^{1/2}.
$$
For all but $o(\sqrt X)$ of the cutoffs, $v_D=X^{1+o(1)}$.
Simultaneously for all $\alpha,\beta$ with
$$
             \sum_{t\in I}\|\beta A_D(t)+s_t\alpha\|^2\le m^2,
$$
the centered representatives $\beta_0,\alpha_0$ modulo one satisfy
$$
 v_D^2\beta_0^2+|I|(\alpha_0+\beta_0\bar B_D)^2
     =\sum_{t\in I}\|\beta A_D(t)+s_t\alpha\|^2.
$$
In particular $\|\beta\|\le m/v_D$. Taking $\alpha=0$
gives the exact bound (1) since $\sigma_D^2=v_D^2+|I|\bar B_D^2$.

The same proof works for $m$ replaced in these estimates by any fixed positive power
of $m$. This statement and all error estimates are uniform in
the specified parameters. The exceptional cutoffs may depend
on the trial, interval and sign word.

## 2. Isolated jumps give large energy

Fix $0<\eta<.005$. Partition the cutoff band into blocks
of size $\lfloor X^{.5-\eta}\rfloor$, discarding an incomplete
block. Restrict attention to squarefree jumps $d$ in each
block, excluding divisors of nonzero differences between
exponents of $P$, at a total cost of $X^{o(1)}$ jumps.
The least exponent $\nu_0=ih$ has coefficient $-1$.

For each such $d$, take all $u$ with $t=du-K-1-\nu_0\in I$.
These form an interval of $\gg\sqrt X$ consecutive integers
of size $\asymp\sqrt X$. Permit no other integer $d'$ in
the block to divide any $du+\nu-\nu_0$ at an exponent
$\nu$ of $P$. This costs only $o(\sqrt X)$ choices.
Indeed at each exponent the lost count is
$$
  \ll\sum_{d'\ne d}(1+(d,d'))
   \ll X^{.5-\eta}\big(1+\tau(d)\big)
    =X^{.5-\eta+o(1)}
$$
by summing over divisors of $d$ dividing $|d'-d|$.
No other exponent has a hit at $d$ itself by the exclusions.

Take two cutoffs $D<D'$ in this block at distance at least
$X^{.5-2\eta}$. There are $\gg X^{.5-2\eta}$ remaining
jumps $d$ in $(D,D']$, by the elementary squarefree
count with error $O(X^{.25})$ from Möbius inversion.
Each contributes
$$
                    A_D(t)-A_{D'}(t)=-\mu(d)u                    \tag{2}
$$
on the corresponding retained positions, disjoint between
jumps. The difference $B_D-B_{D'}$ equals $\pm u$ there.
For any real constant $c$, each such jump still gives
a sum of $(B_D(t)-B_{D'}(t)-c)^2$ of order at least
$X^{3/2}$, since $|u-|c||\gg\sqrt X$ for $\gg\sqrt X$
of the retained $u$. Taking $c=\bar B_D-\bar B_{D'}$
gives $v_D^2+v_{D'}^2\gg X^{2-2\eta}$.
The cutoffs with $v_D^2<X^{2-3\eta}$ in each block
have diameter at most $X^{.5-2\eta}$, so their number
overall is $o(\sqrt X)$. Taking $\eta$ to zero sufficiently
slowly gives the claimed energy estimate. Below write
$\mathcal G$ for the set where $v_D^2\ge X^{2-o(1)}$.

The same argument for a block of size $\lfloor X^{.4}\rfloor$
and cutoffs at distance at least $X^{.3}$ gives (2)
on $\gg X^{.8}$ positions in total. For each retained jump,
the set of $u$ in (2) is still an interval of
$\gg\sqrt X$ consecutive integers with $o(\sqrt X)$
exceptions. For any prime $p$ and residue $l\bmod p$,
we may insist $u\not\equiv\pm l\bmod p$ and still retain
$\gg X^{.8}$ positions in total. Indeed this loses at most
two residue classes for $p\ge3$ and at most one for $p=2$.

## 3. Inverse estimate

Take one block of size $\lfloor X^{.4}\rfloor$ and keep
cutoffs $D\in\mathcal G$ there admitting $\alpha,\beta$
as in §1 with $\|\beta\|>m/v_D$. For each choose one
such pair. Let $z_t$ be the centered representative of
$\beta B_D(t)+\alpha$. We have
$$
  \sum_{t,u\in I}(z_t-z_u)^2\le 2|I|m^2,\qquad
  \sum_{t,u\in I}(B_D(t)-B_D(u))^2=2|I|v_D^2 .
$$
Thus some nonzero difference of entries gives a rational
approximation, by subtracting centered representatives
and reducing,
$$
   |\beta-a_D/q_D|\le m/v_D=X^{-1+o(1)},\qquad
               2\le q_D\le X^{.5+o(1)} .
$$
The case $q_D=1$ is excluded by the assumption.

First take $q_D\le X^{.3}$. Outside at most $16m^2 q_D^2
\le X^{.6+o(1)}$ positions we have $|z_t|<1/(4q_D)$,
so $\|a_D B_D(t)/q_D+\alpha\|<1/(3q_D)$.
Thus $B_D(t)$ lies in a single residue class modulo $q_D$
there. For two such cutoffs at distance at least $X^{.3}$,
their denominators must be coprime. Otherwise take a common
prime $p$ and use (2) on $\gg X^{.8}$ positions where
neither $u$ nor $-u$ has the prescribed difference residue
modulo $p$, a contradiction.

A mutually $X^{.3}$-separated set of such cutoffs has
fewer than $m$ members. Otherwise take $m$ of them.
All entries are identical across the block off a set of
$O(X^{.9})$ positions, by counting all divisibility hits
from integers in the block. Also only $X^{.6+o(1)}$
positions fail any of the $m$ residue conditions. Since
$v_D^2\ge X^{2-o(1)}$ and entries are $\le X^{.5+o(1)}$
in modulus, there are two positions away from both exceptional
sets with distinct common values of $B_D$. Indeed if they
all agreed, taking that value as center would bound the
variance sum by $X^{1.9+o(1)}$. The nonzero difference
is divisible by the product
of these pairwise coprime denominators, at least
$2^m>X$, which is impossible.

Finally take $q_D>X^{.3}$. Outside $O(m^2 X^{.56})$
positions we have $|z_t|\le X^{-.28}$,
so $\|a_D B_D(t)/q_D+\alpha\|\le2 X^{-.28}$.
This restricts $B_D(t)$ to a set of integers of size
$$
  \ll(1+X^{.5+o(1)}/q_D)(1+q_D X^{-.28})
                         \le X^{.22+o(1)}.
$$
Two such cutoffs at distance at least $X^{.3}$ would
therefore have at most $X^{.44+o(1)}$ distinct differences
outside their exceptional positions. But among
the $\gg X^{.3}$ jumps in (2), some jump loses only
$O(m^2X^{.26})=o(\sqrt X)$ of its positions, by disjointness.
It gives $\gg\sqrt X$ distinct differences, a contradiction.

Consequently there are $O(m X^{.3})$ offending cutoffs
in a block, by taking maximal $X^{.3}$-separated subsets
in each denominator range. Summing over blocks gives
$o(\sqrt X)$ offending cutoffs. Thus $\|\beta\|\le m/v_D$ outside
the stated exceptions. Since $\max_t|\beta_0 B_D(t)|\le
X^{-.5+o(1)}$ and some $|z_t|\le m/\sqrt{|I|}$, also
$|\alpha_0|\le X^{-.5+o(1)}$. Consequently the centered
representatives are exactly $\beta_0 B_D(t)+\alpha_0$.
Expanding their sum of squares proves §1.
