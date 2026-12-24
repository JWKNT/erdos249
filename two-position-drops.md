# Choosing when the midpoint level drops on one pair

With just $+1,-1$ on the same two positions we can force a
drop after the [equal-totient doubling step](equal-split.md).
In fact we can choose a whole sequence of drops and increases by
one. At a drop, a single new totient determines the exact level.
The case where its valuation ties the old contribution and the
level increases by **more** than one is a separate question.

[The direct scan](experiments/adjacent/single_pair.md) checks all three cases at the third depth.

## 1. Statement

Use $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$,
$s_i=\sum_{l\ge1}2^{-l}a_{i+l}$. Write $\Delta f_j=f_{n+j}-f_{v+j}$
for two centers $n,v$. The midpoint level at offset $j$ is
$M_j=1+v_2(\Delta P_j)$. Fix any $\eta>0$, and take
$$
 L=\ln X,\quad h=\lfloor c_\eta\sqrt L\rfloor,\quad
 B=\lceil\ln L\rceil,\quad r=\lfloor h/B^4\rfloor
$$
with a sufficiently small $c_\eta>0$. Prescribe **any** subset
$E\subseteq\{1,\ldots,r\}$.

For every sufficiently large $X$ and at $\gg X/L$ common depths
$K\in[X,1.03X]$ there are at least $X^{1-\eta}$ disjoint ordered
pairs $n,v\in[2.4X,2.7X]$ with

* $n-1,v-1$ prime, $\varphi(n)=\varphi(v)$ and
  $P_{n-2}\equiv P_{v-2}\equiv0\bmod 2^{2h}$,
* $a_{n-1-K}$ odd and $a_{v-1-K}$ even,
* common levels $M_j$ for $-1\le j\le r$ satisfying
$$
 \begin{aligned}
 h/4\le M_{-1}&=v_2(n-v)\le h+O(\ln h),\qquad M_0=M_{-1}+1,\\
 M_j&=M_{j-1}+1 &&(1\le j\le r,\ j\notin E),\\
 M_j&=v_2(\varphi(n+j))<v_2(\varphi(v+j))
                    &&(j\in E),\\
 h/6\le M_j&\le h/5,\qquad M_j\le M_{j-1}-B^3 &&(j\in E).
 \end{aligned}                                                   \tag{1}
$$
The signs $+1,-1$ at positions $n-1-K,v-1-K$ give an exact
midpoint at level $M_j$ at depth $K+1+j$ throughout. The
differences double exactly from $-1$ to zero, and
$$
 |\Delta s_j|\ll XB^2/L^{.6},\qquad
       |\Delta s_j|/2^{M_j}\ll X\exp(-c'_\eta\sqrt L)
                          \quad(-1\le j\le r).                    \tag{2}
$$
The bound still grows with $X$. To prove irrationality it would
suffice to get a normalized error tending to zero at even one
of these levels along unbounded scales.

For example take $E=\{1\}$. The third level is controlled by
$\varphi(n+1)$ alone. With $m=M_{-1}$ the exact identity
$$
 2\Delta P_1=8\Delta P_{-1}+\varphi(n+1)-\varphi(v+1)             \tag{3}
$$
shows why. The first term has valuation $m+2$, the second
strictly less. The other strict inequality gives $M_1=m+2$
and is obtained with $E$ empty. In the tied case $M_1>m+2$
or the difference vanishes. Our construction avoids ties. For the tied case see the
[prime predecessor proof](tie-density.md) and the
[larger jump at odd centers](third-level-gain.md).

## 2. A close tuple of multipliers

Use [the prime tuple estimate and conductor exclusions](short-dyadic-collisions.md#2-prime-tuples-in-a-shrinking-interval)
with fixed $k$ large enough for three prime hits. We use a
fixed relative interval, as in [the deletion argument](lift-deletion.md#2-prime-samples-with-movable-large-factors).
Use its list $\mathcal D$ with height cutoff $X^{.1}$, exponent
$J=10000k^2$ and reserved odd primes $\mathcal R$ as in
[the conductor argument](gain-scale.md#3-choosing-the-core-progression).
The primes in $\mathcal R$ exceed $\ln L$, and their product
before the final prime is at most $L^J$. Write $z=L^{.6}$ and
$R_z=\prod_{p\in\mathcal R,\ p\le z}p\le L^{J+.6}$.

Take one block of budget $w=h\ln 2$ in the
[product construction](prime-fiber-levels.md#1-a-product-with-a-flexible-length).
Exclude $\mathcal R$ from its pool, costing $O_J(\ln L)$ primes.
There are at least $2^{.68h}$ odd products $c\le2^h$ with
one common totient, with all prime factors in
$(w^{3.25},2w^{3.25}]$, hence above $z$. Partition by
$c\bmod 2^{\lceil h/4\rceil}R_z$ and by $\ln c$ in intervals
of width $2^{-.2h}$. There are at most $2^{.45h+o(h)}$ parts.
Choose $k$ distinct products $c_1,\ldots,c_k$ in one part.
In particular
$$
   \lceil h/4\rceil\le v_2(c_i-c_l)<h\quad(i\ne l).
$$

We shall take $n_i=c_i u$. At the prime two impose
$u\equiv 2^b\bmod 2^{b+1}$, $b=\lceil\log_2(4h+4)\rceil$.
At each odd prime through $z$ outside $\mathcal R$ impose
$u\equiv0$. At each prime of any $c_i$ impose one nonzero
class of $u$ avoiding $c_lu+j\equiv0$ for all $l$ and
$|j|\le 2h+1$, $j\ne0$. There are $O_k(h)$ forbidden residues
at a prime much larger than $h$. Thus $(u,c_i)=1$ for every
$i$, and multiplicativity makes all the $\varphi(n_i)$ equal.

## 3. Assigning a valuation to each new argument

For each $1\le i\le k$ and $j\in[-2h-1,-2]\cup[1,r]$ choose
a different prime $q_{ij}\in[e^{15h},2e^{15h}]$ with
$$
 v_2(q_{ij}-1)=d_{ij}=
 \begin{cases}
 \lfloor h/5\rfloor-((k+1)j-i)B^3,&j\in E,\\
 3h,&j\notin E.
 \end{cases}
$$
Use the class $1+2^{d_{ij}}\bmod 2^{d_{ij}+1}$ and the
[power-of-two progression bound](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
at exponent $1/3$. There are exponentially many choices in $h$,
so we can exclude every divisor prime of every listed conductor,
which costs $L^{O_k(1)}$ choices. Impose $c_i u+j=0\bmod q_{ij}$.
This creates no other hit among all forms $c_l u+t$ with
$0<|t|\le 2h+1$. Indeed $t c_i-j c_l$ has smaller absolute value
than $q_{ij}$ and is nonzero except for the identical form, by
the ratio bound on the $c_i$. In particular $c_l u-1$ stays a unit.

Let $W$ be the product of all moduli, using each prime of the
$c_i$ once. We have
$$
 \ln W\le 50 k h^2+O_k(z+h+\ln L).
$$
Choose $c_\eta$ so that $W\max c_i\le X^{\min(.001,\eta/4)}$.
All slopes $Wc_i$ avoid $\mathcal R$, and for every
$d\in\mathcal D$ we have $d/(d,Wc_i)>L^J$. For the possible
small conductor this follows from the reserved primes, and for
$d>\exp(L^{2/3})$ the log gcd is $O_k(z+h+\ln L)$ because all
$q_{ij}$ avoid $d$.

Take $u=u_0+Wl$ with $u_0$ in the chosen class within $W$ of
$2.5X/c_1$ and let $x\le l<2x$, $x=\lfloor .01X/(Wc_1)\rfloor$.
Every $n_i$ lies in $[2.4X,2.7X]$. The forms $n_i-1$ are
admissible, since they are units on primes dividing $W$ and
every other prime exceeds $k$ eventually. They meet the slope,
length and conductor hypotheses above. Thus $\gg x/L^k$ values
of $l$ have at least two prime hits.

## 4. The uncontrolled factors cost few bits

We check this on **all** $x$ parameters before restricting to
the prime hits. For each $A=n_i+j$ with $1\le j\le2h$ put
$F=c_i W$ and $g=(A,F)$, constant in $l$. Outside a set of
$o(x/L^k)$ parameters, simultaneously for all these arguments,

* the number of distinct prime factors not dividing $F$ is $O_k(B)$,
* each odd prime factor $p\nmid F$ satisfies $v_2(p-1)=O_k(B)$.

For the first assertion let $a=\lceil C B\rceil$ with $C$ large
in terms of $k$. If there are at least $4a$ such primes, the
smallest $a$ have product at most $(3X)^{1/4}$. For each such
squarefree product $d$ the divisibility condition has at most
$2x/d$ solutions. Thus the exceptional proportion is at most
$$
    2\left(\sum_{p\le3X}1/p\right)^a/a!\le L^{-k-5}
$$
for $C$ sufficiently large, by Mertens' estimate.

For the second assertion put $T=\lceil C'B\rceil$. The primes
$p\le\sqrt X$ with $2^T\mid p-1$ cost at most
$2\sum_{s\le\sqrt X}1/(1+2^T s)\ll L 2^{-T}$ in proportion.
For $p>\sqrt X$ write $A=pw$, $w\le3\sqrt X$. We have $g\mid w$
since $p\nmid F$, and
$$
                   A\equiv w\pmod{2^T w}.
$$
As $(F,w)=g$ and $v_2(F)=b+1$, the number of parameters for
each $w$ is at most $x2^{b+1}g/(2^T w)+1$. Summing over the
multiples of $g$ gives proportion
$O(2^{b+1}L2^{-T}+\sqrt X/x)$. Choose $C'$ so the total is
$O(L^{-k-5})$ and take a union bound over $O_k(h)$ arguments.

At the slope primes, the factor two contributes $O(\ln h)$
to the valuation since $v_2(A)=v_2(j)$. The small odd slope
primes that divide $A$ divide $j$, and in total contribute
at most $\log_2 j$. The primes of the multipliers cannot divide
$A$. The only possible remaining slope factor is the prescribed
$q_{ij}$, contributing exactly $d_{ij}$ even if its square divides
$A$. Consequently on the remaining prime hits we have
$$
              v_2(\varphi(n_i+j))=d_{ij}+O_k(B^2)
                       \qquad(1\le j\le r).                      \tag{4}
$$

## 5. Reading the levels on one pair

Choose two hit indices $i<l'$ and use $n=n_i$, $v=n_{l'}$.
All $a_{n-t},a_{v-t}$ for $2\le t\le2h+1$ are zero modulo
$2^{2h}$ by the assigned divisors. Therefore
$\Delta P_{-1}\equiv(n-v)/2\bmod 2^{2h+1}$. This gives the first
level in (1). At the incoming equality both differences double.
At $j\notin E$ the entering half-totients are divisible by
$2^{3h-1}$, while no level so far exceeds $h+O(\ln h)+1+r$,
so the level increases by exactly one. At $j\in E$ the two
values in (4) are strictly ordered. The smaller lies below
$M_{j-1}$ by at least $B^3$, by the spacing of the prescribed
values and the initial level. In
$$
                  \Delta P_j=2\Delta P_{j-1}+\Delta a_j
$$
the second term therefore has strictly lower valuation. Its
valuation plus one is the first value in (4), giving (1).

For each $1\le j\le2h$ the primes through $z$ dividing $n_i+j$
are identical across all $i$, by the common conditions on $u$
and the common class of $c_i\bmod R_z$. Above $z$ there are
$O_k(B)$ prime factors by Section 4 and the slope conditions.
The Euler products for $\varphi(n_i+j)/(n_i+j)$ thus differ by
$O_k(B/z)$. Also $|n-v|\ll X2^{-.2h}$. Summing with the real
weights and bounding the rest by $O(X2^{r-2h})$ gives (2) for
$j\ge0$. Exact doubling gives it at $-1$.

Fix the two hit indices and the whole level sequence by
pigeonholing. There are at most $k^2(3h)^{r+2}=X^{o(1)}$
possibilities. Each center occurs at most twice for fixed indices,
so a greedy matching loses only a constant factor.
The [prime translate sieve](pair-split.md#4-obtaining-the-odd-pairing)
supplies $\gg X/L$ depths per pair with just the first current
entry odd. Counting incidences leaves $\gg X/L$ depths with at
least $X^{1-\eta}$ pairs each. The positions remain legal
through depth $K+1+r$. The weighted column ending at $n+j$
then agrees with $P_{n+j}$ modulo $2^{M_j}$ since the column
length exceeds $M_j$, and similarly for $v$. This proves the
midpoint assertion.

Finally, for rational $S=\sum_{i\ge1}2^{-i}\varphi(i)$ with odd
denominator part $q$, the identity $P_i+s_i=2^{i-1}(S-3/4)$
forces $q\Delta s_j\equiv 2^{M_j-1}\bmod 2^{M_j}$ eventually.
Thus every normalized error would be at least $1/(2q)$.
