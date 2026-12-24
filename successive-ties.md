# Many jumps on the same two positions

We can prescribe **where** the extra jumps occur, including a
growing run of consecutive jumps. The two positions, their signs,
the incoming totient equality and the odd current pairing stay
fixed. We can also prescribe the total number of extra bits at
the end. Intermediate jump sizes have a controlled uncertainty.

Choose the partner using a **sum** of observed totients. After
each cancellation the first term still missing from that sum
gives the new level. A single congruence then handles all the
jumps. To keep its modulus small enough for the
[packing bound](tie-density.md#2-ordered-valuation-ranges-and-a-packing-bound),
we need sharper concentration than for one jump.

The [direct scan](experiments/adjacent/tie-runs/README.md)
found two runs of five consecutive jumps below $2^{29}$.
It also gives an elementary lower bound on the larger of the
errors on either side of any single jump.

## 1. Result

Use $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$,
$s_i=\sum_{l\ge1}2^{-l}a_{i+l}$ and $\nu=v_2$. Write
$$
 L=\ln X,\qquad B=\lceil\ln L\rceil,\qquad
 h=\lfloor\sqrt L/B\rfloor,\qquad s=\lfloor h^{.62}\rfloor,
 \qquad R=\lfloor h/4\rfloor ,
$$
$$
 G=\lfloor\log_2(h/B^4)\rfloor,\qquad
 D=\lceil C\sqrt{B\ln B}\rceil
$$
for a sufficiently large absolute $C$. Take any marked offsets
and integer targets
$$
 1\le i_1<\cdots<i_t\le R,\qquad
 0=E_1<E_2<\cdots<E_t\le G-2D-1,\qquad E_{a+1}-E_a>2D.
$$
In particular we can mark any $\lfloor c\sqrt{B/\ln B}\rfloor$
offsets with sufficiently small absolute $c>0$, for instance
the first that many, and take $E_a=4D(a-1)$.

At every sufficiently large scale $X$ there are $\gg h/B^3$
choices of $m$ in $(h/4,2h/3)$. For each separately there are
common integers
$$
 0=F_1<F_2<\cdots<F_t,\qquad |F_a-E_a|\le 2D .
$$
For each of $\gg X/L$ common depths $K\in[X,1.03X]$ there are
$X^{1-o(1)}$ disjoint sets, each containing one anchor $n$ and
a partner $v_g$ for **every** $F_t<g\le G$. All centers in a set
belong to $[2.4X,2.7X]$, have equal totients and have prime
predecessors. With $v=v_g$ and $F_{t+1}=g$ write
$$
 \Delta f_j=f_{n+j}-f_{v+j},\qquad M_j=1+\nu(\Delta P_j).
$$
Then $\nu(n-v)=m$, $a_{n-1-K}$ is odd and $a_{v-1-K}$ is even.
The two positions $n-1-K,v-1-K$ with signs $+1,-1$ give the
following exact levels at depths $K+1+j$.
$$
 \begin{aligned}
  M_{-1}&=m,\qquad M_0=m+1,\\
  M_j&=M_{j-1}+1+
       \begin{cases}
        F_{a+1}-F_a & j=i_a,\\
        0 & 1\le j\le R,\ j\text{ unmarked}.
       \end{cases}
 \end{aligned}                                                    \tag{1}
$$
Both differences double exactly at zero. At each marked offset
the two summands of $\Delta P_j=2\Delta P_{j-1}+\Delta a_j$
have equal valuation. In particular $M_R=m+1+R+g$, and $g=G$
is always available. We also have
$$
 |n-v|\ll Xe^{-3h},\qquad
 \frac{|\Delta s_j|}{2^{M_j}}\ll X2^{-m-s}\quad(-1\le j\le R).   \tag{2}
$$
The right side of (2) still grows. We have no proof that these
normalized errors can be made to tend to zero.

## 2. One congruence for all the jumps

Suppose the prefixes through $n-2,v-2$ vanish modulo $2^h$.
At all unmarked positive offsets through $R$ suppose the two
totients vanish modulo $2^{h+1}$. At marked offsets put
$$
       U_a=\varphi(n+i_a)/2^{i_a+1},\qquad T_a=\nu(U_a).
$$
We will have $T_a=m+F_a$ and
$\nu(\varphi(v+i_a))\ge i_a+1+m+G+1$. Choose the partner by
$$
           v\equiv n+\sum_{a=1}^t U_a-2^{m+g}
                                   \pmod {2^{m+g+1}} .          \tag{3}
$$
The first $U_a$ has strictly smallest valuation, so
$\nu(n-v)=m$. The classes in (3) for different $g$ are disjoint.

The prime predecessors give $2\Delta P_{-1}\equiv n-v\bmod2^h$.
Equal totients then give $\Delta P_0=2\Delta P_{-1}$ and
$\Delta s_0=2\Delta s_{-1}$. For $0\le j\le R$,
$$
 \begin{aligned}
  2^{-j}\Delta P_j
   &=2\Delta P_{-1}+
        \sum_{i=1}^j\frac{\varphi(n+i)-\varphi(v+i)}{2^{i+1}}\\
   &\equiv 2^{m+g}-\sum_{i_a>j}U_a\pmod {2^{m+g+1}} .
 \end{aligned}
$$
All divided terms are integers and $h-R>m+G+1$.
If any term is left, the first remaining one has strictly
smallest valuation. Otherwise the valuation is $m+g$. This
proves (1). The two valuations at a marked step are both
$i_a+T_a$ before addition.

## 3. Preparing the marked offsets

We give the changes to the [construction for one jump](close-prime-ties.md).
Keep $z=L/B$, $Y=e^{2h}$, the bounded omitted prime set
$\mathcal B$, the $J\asymp h/B^3$ bands with base numbers
$d_j\in[h/3,h/2]$ spaced by $B^3$, and the binary classes there.
Write $b=\lceil\log_2(4h)\rceil$. In the progression for $u$
replace $4$ in $W$ by $2^b$ and impose $cu\equiv2\bmod2^b$.
All multipliers $c$ agree modulo $2^b$, so this gives one class
with $\nu(u)=1$. At every odd prime through $z$ outside
$\mathcal B$ still require $u=0$ modulo that prime. Thus the
known contribution to $\nu(\varphi(cu+i))$ at these primes and
two is
$$
   b_i=\max(0,\nu(2+i)-1)+
       \sum_{\substack{p\mid i,\ 2<p\le z\\ p\notin\mathcal B}}
                     \nu(p-1)=O(B)\qquad(1\le i\le R).
$$

Use the following auxiliary primes in the odd modulus of
[Sections 2 and 3](close-prime-ties.md#2-binary-classes-and-the-common-odd-modulus).

* Keep the $h$ backward primes forcing $cu-l$ to vanish at its
  prime for $2\le l\le h+1$. For each unmarked $1\le i\le R$
  add a distinct prime $1\bmod 2^{h+1}$, with $c=1,u=-i$
  modulo it, to force the high forward valuation.
* Replace the single prime per band by one prime $q_{ja}$ per
  band and marked offset, with
  $$
       \nu(q_{ja}-1)=d_j+E_a+i_a+1-b_{i_a} .
  $$
  Put $u=-i_a$ at this prime. Require $c=1$ in band $j$
  and $c=R+2$ in every other band, modulo $q_{ja}$.

The assigned valuations in the second item lie strictly between
zero and $h$. All primes are taken in the original pool interval
$[\exp(10^7h),2\exp(10^7h)]$. Sample without replacement for
each common exponent. There are at most $h+R+Jt<2h$ primes
altogether. The same inclusion probabilities and log modulus
bound apply, so the two product chains and character estimates
there are unchanged. No auxiliary prime hits $cu-1$. Among the
auxiliary primes, exactly $q_{ja}$ hits the marked entry
$cu+i_a$ in band $j$, by the choice $R+2$ on the other bands
and the sizes of the primes. No odd prime dividing $c$ can
divide $cu+i_a$ since all exceed $R$.

Use the set of positive offsets
$$
   \mathcal I=\{1,\ldots,s+1\}\cup\{i_1,\ldots,i_t\},\qquad
                       J_0=|\mathcal I|\sim s .
$$
Call a parameter a hit if $cu-1$ is prime and
$$
       p\nmid cu+i\quad(i\in\mathcal I,\ z<p\le Y,\ p\nmid c).
$$
As in the [first moment estimate](close-prime-ties.md#5-retaining-the-prime-hits)
there are $\gg N_0\mu B/L$ hits per fixed multiplier, where
$N_0\asymp X/(W c_*)=X^{1-o(1)}$ is the length in the progression
parameter, $c_*$ is the least multiplier and
$$
         \mu=\prod_{z<p\le Y}(1-J_0/(p-1)).
$$
Indeed the prime progression is reduced, avoids the specified
exceptional factors and has modulus $X^{o(1)}$ with the same
prime product bound. The $J_0$ additional roots are distinct
and disjoint from the predecessor root as $R+1<z$. The
coprimality loss to $(c,u)>1$ remains negligible.

The [overlap bound](close-prime-ties.md#4-overlaps-of-the-forbidden-classes)
and [joint upper bound](close-prime-ties.md#6-occupancy-and-selection)
apply with $\{-1\}\cup\mathcal I$ as shift set. The cardinality
is still $(1+o(1))s$, and $ic'-jc$ for any two shifts and
distinct multipliers is nonzero because $c'/c=1+O(e^{-3h})$
and the shifts have absolute value at most $h$. These are
the only properties needed for the overlap argument besides
the bound $O(h^2)$ on the log sizes.

## 4. The residual valuations

For each marked offset $i=i_a$ we claim that, except on
$O(N_0\mu(B/L)B^{-6})$ hits for each $c$ in band $j$,
$$
 \left|\nu(\varphi(cu+i))-i-1-(d_j+E_a+B)\right|\le D .        \tag{4}
$$
The known small factors together with $q_{ja}$ contribute
exactly $d_j+E_a+i+1$. Repeated odd prime factors give no
additional bits. The remaining contributions are as follows.

* Among the boundedly many omitted primes in $\mathcal B$
  through $z$, those through $B^{10}$ cost $O(\ln B)$ bits.
  Each larger one $p$ hits $cu+i$ in just one extra parameter
  class modulo $p$, since $p\nmid cW$. The
  [upper sieve for hits](marked-valuation.md#sieve-factors)
  costs $O(N_0\mu(B/L)/p)$ in this class. The same rounding
  bound applies since the sieve uses only primes above $z$.
* There are no divisors in $(z,Y]$. The primes outside $cW$
  in $(Y,X^{.01}]$ contribute $B+O(\sqrt{B\ln B})$ by
  [the centered moment estimate](marked-valuation.md).
* There are at most 101 larger prime divisors. Each contributes
  $O(\ln B)$ bits outside the exceptional set from
  [the cofactor estimate](marked-cofactor.md). It applies since
  $\nu(cu+i)=\nu(2+i)<b$ and $i\in\mathcal I$.

This proves (4) on taking $C$ sufficiently large. Its exceptional
counts sum to $o(N_0\mu B/L)$ over all $t$ marks. We retain
hits satisfying (4) simultaneously and $(c,u)=1$.

## 5. Choosing the partners

The [second moment argument](close-prime-ties.md#6-occupancy-and-selection)
therefore still gives $\gg N_0 J\,2^{h-\lfloor h/5\rfloor}$
occupied cells in total over $u$. For each $u$ select one
representative from each occupied band and center residue
modulo $2^{h+1}$. All centers for that $u$ have the same
totient by multiplicativity. For an anchor $n$ in band $j$
the quantities in Section 2 satisfy
$$
    T_a=d_j+E_a+B+\epsilon_a,\qquad |\epsilon_a|\le D .
$$
They increase strictly. Take $m=T_1$, $F_a=T_a-m$.
We have $|F_a-E_a|\le2D$ and $F_t<G$. Every higher band has
all its $T_a$ greater than $m+G$ by the spacing $B^3$.
The levels $m$ lie in the original intervals
$[d_j-2,d_j+\lfloor B^3/2\rfloor-2]$ for large $X$.

Request (3) in a higher band for every $F_t<g\le G$. Each
residue agrees with the anchor below bit $m$ and differs at
bit $m$, and specifies a subtree at most $G+1$ steps below
the split. Thus the [same packing bound](tie-density.md#2-ordered-valuation-ranges-and-a-packing-bound)
applies, losing at most $2^{G+1}2^{h-\lfloor h/5\rfloor}$
representatives per parameter. This is negligible since
$2^G=o(J)$. The argument uses only the position and depth of
each requested subtree, allowing requests to vary with the anchor.

Consequently $\gg J$ bands each have a successful anchor
at $\gg N_0$ parameters. Separately within each such band
pigeonhole the whole vector $(T_1,\ldots,T_t)$ at cost
$(2D+1)^t=X^{o(1)}$, and take one set per remaining parameter.
The resulting $m$ are distinct across bands. As in
[the depth argument](tie-density.md#5-checking-the-three-levels),
each center occurs only $X^{o(1)}$ times by the divisor bound.
Greedy matching still leaves $X^{1-o(1)}$ disjoint sets.
At $\gg X/L$ depths per set, $n-1-K$ is prime $3\bmod4$
and all $O(B)$ partner positions have even half-totient.
Counting incidences gives the claimed number of common depths.
All positions are legal through depth $K+1+R$ by the prescribed
ranges, and the weighted columns agree with the prefixes at
all required levels since $M_j=O(h)=o(K)$. Section 2 proves (1).

Finally the forward Euler factors through $Y$ coincide at
offsets $1,\ldots,s+1$ by the same small-prime prescriptions
and exclusions as in the one-jump proof. The centers differ
by $O(Xe^{-3h})$. Hence for $0\le j\le s$,
$$
           |\Delta s_j|\ll X(e^{-3h}+L/Y+2^{j-s}).
$$
For $s<j\le R$ use the trivial $O(X)$ bound. Since
$M_j\ge m+1+j$ and $\Delta s_{-1}=\Delta s_0/2$, this proves (2).
