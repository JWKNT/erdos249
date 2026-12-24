# A test using just the next totient

The [gap and block decomposition](experiments/adjacent/lift_scan.md)
has two contributions from before the block if we read several
extra bits. We can make **both** vanish for a positive fraction
of $\log_2 X$ bits. We can also make the later real differences
agree to within a negative power of $X$, even for a block of
length one after the initial equality.

Here is a concrete case. Put $J=\lfloor .075\log_2 X\rfloor$,
$a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$ and
$s_i=\sum_{l\ge1}2^{-l}a_{i+l}$. At every sufficiently large
scale we can form lists of at least $X^{.005}$ disjoint pairs
$e=(n,v)$ with prime predecessors, equal incoming totients
and odd current pairing at a common depth. The lists satisfy

* $n-v\bmod 2^{J+1}$ and $P_{n-2}-P_{v-2}\bmod 2^{J-1}$ are constant,
* $s_{n+1}-s_{v+1}$ ranges over an interval of length $X^{-.01}$.

**If the series is rational**, then eventually the ordinary integer
$$
                     \varphi(n+1)-\varphi(v+1)                    \tag{1}
$$
must be constant modulo $2^{J+3}$ on every such list. A disagreement
on unbounded scales would suffice. We have not proved one.
The selection can leave every bit of (1) unprescribed. Alternatively
we can ask that some initial bits agree and test the rest. The
coarse real bound on $s_n$ below does involve $\varphi(n+1)$.
If that bound is dropped, the selection at $D=1,d=0$ needs
no values of (1), since the bin for $s_n$ can simply be omitted.

[Two finite checks](experiments/adjacent/one_step_scan.md) cover the one-step test and the longer blocks.

## 1. The general result

Write $L=\ln X$, $h=\lfloor L^{1/5}\rfloor$, $\sigma=10^{-6}$.
Fix positive $\alpha,\beta,\gamma$ with
$$
                 2\alpha+\beta+2\gamma<.174
$$
and put $J=\lfloor\alpha\log_2 X\rfloor$. Prescribe integers
$$
    1\le D\le\lceil1.1\log_2 X\rceil,\quad
    0\le d\le\min(D+1+J,\ \lceil\log_2(8X)\rceil+20h).
$$
For any pair write
$$
 \begin{aligned}
 U_D(e)&=\sum_{j=0}^D2^{D-j}(a_{n+j}-a_{v+j}),\\
 R_D(e)&=P_{n+D}-P_{v+D}=2^{D+1}(P_{n-1}-P_{v-1})+U_D(e),\\
 H_D(e)&=s_{n+D}-s_{v+D}.
 \end{aligned}
$$

At each of $\gg X/L$ depths $K\in[X,1.03X]$ there is a list
of at least $X^\gamma$ disjoint pairs in $[2.4X,2.7X]$ with
$$
 \begin{gathered}
  n-1,v-1\text{ prime},\quad \varphi(n)=\varphi(v),\qquad
  a_{n-1-K}\text{ odd},\quad a_{v-1-K}\text{ even},\\
  P_{n-2},P_{v-2}\equiv0\pmod{2^h},\qquad
  m=v_2(n-v)=1+v_2(P_{n-1}-P_{v-1}),\quad \sigma h<m\le h,\\
  |n-v|,\ |s_n-s_v|\le Xe^{-2\sigma h}.
 \end{gathered}                                                  \tag{2}
$$
The individual labels $P_{n-1},P_{v-1}\bmod 2^h$ and $m$ are
fixed. The gaps eventually are multiples of each fixed integer.
Thus at depths $K,K+1$ the **same two positions** $n-1-K,v-1-K$
with signs $+1,-1$ give exact midpoints at levels $m,m+1$.
The first follows by reducing the weighted columns modulo $2^m$.
The incoming equality doubles both the weighted difference and the
tail difference exactly.

For any two rows in a list, denote subtraction by $\Delta$. Then
$$
 \begin{gathered}
   2^{J+1}\mid\Delta(n-v),\qquad
   2^{J-1}\mid\Delta(P_{n-2}-P_{v-2}),\\
   2^d\mid\Delta U_D,\qquad |\Delta H_D|\le 2^d X^{-\beta}.
 \end{gathered}                                                   \tag{3}
$$
There is also a common marker delay $D_*$ between
$\lceil\log_2(8X)\rceil$ and $\lceil\log_2(8X)\rceil+16h$
and a common prime $p\in[e^{\sigma h},17e^{\sigma h}]$ with
$$
          p\mid n+D_*+1,\qquad p\mid v+D_*+2,\qquad
                        -H_{D_*}(e)\asymp X/p.
$$
We may instead take $D=D_*$ and prescribe $d$ as a function of
the selected delay within the indicated bounds. In particular
taking $d=D_*+1+h$ recovers the common late residue there.
For a separate prescribed delay the low match in (3) concerns
only that delay.

## 2. Which bits are left?

Primality gives $P_{n-1}=2P_{n-2}+n/2-1$. Thus (3) gives
$$
           \Delta R_D\equiv\Delta U_D\pmod{2^{D+1+J}}.            \tag{4}
$$
Both contributions before $n$ vanish separately. If
$S=\sum_{i\ge1}\varphi(i)2^{-i}$ is rational with odd denominator
part $q$, the identity $P_i+s_i=2^{i-1}(S-3/4)$ yields
$$
             q(\Delta R_D+\Delta H_D)\in2^{D+1+J}\mathbb Z
$$
for all large $X$. Hence $q\Delta H_D$ is a multiple of $2^d$
strictly smaller in absolute value. It vanishes, giving
$2^{D+1+J}\mid\Delta U_D$ by oddness. With $D=1$, equal incoming
totients leave just half of (1) in $U_1$. Take the displayed
$\alpha=.075,\gamma=.005$ with $\beta=.011$ and either $d=0$
or $d=h+2$ to get the opening example, since $2^{h+2}=X^{o(1)}$.

If (4) detects a discrepancy, let $t=1+v_2(\Delta U_D)\le D+1+J$.
The four positions for the two rows with signs $+1,-1,-1,+1$
give an exact midpoint at precision $t$ at depth $K+D+1$,
with normalized error $|\Delta H_D|/2^t\le X^{-\beta}/2$.
Here the original two odd pairings add to an even pairing.
For this four-position test choose a **different** starting depth
in the same interval. The [prime translate sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ choices with just the first current entry odd
by excluding three nonzero translates. All positions are legal
through depth $K+D+1$ with room to spare. This comparison uses
two rows. The error bound in (3) does not bound either
$|H_D(e)|$ separately by the same quantity.

## 3. More equal-totient pairs

Here are the changes to the [signed prime construction](sign-prime-collisions.md#2-preparing-the-products-and-the-markers).
Use its notation for the two chains of products, words and records.
Use exponent $.415<5/12$ in the
[uniform progression estimate](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
and exclude the corresponding bounded set of odd prime divisors.

In each chain take the same geometric budgets through the last
cumulative budget $W_b\le .20L$, starting at $\sigma h/10$.
Append a block of budget $.207L-W_b\ge .007L$. For each block of
budget $w$ use $y=w^{3.49}$ and primes in $(y,2y]$ with
$P^+(p-1)\le y^{.286}$. As in the
[product proof](prime-fiber-levels.md#1-a-product-with-a-flexible-length),
[Lichtman, Theorem 1.1](https://arxiv.org/pdf/2211.09641#page=1)
applies since $.286>15/(32\sqrt{\mathrm e})$. The smallest pool
has $L^{.698-o(1)}$ primes, so the exclusions of $O(h\ln L)$ primes
and the partition into disjoint pools still allow $y^{1-o(1)}$
choices. Products of $\lfloor w/\ln(2y)\rfloor$ primes have at least
$\exp((1-1/3.49-o(1))w)$ possibilities and at most
$\exp(O(w^{.99814}\ln w))$ different totients. Retain a common
totient on at least $\exp(.712w)$ products in each block.
This gives
$$
       c\le X^{.414},\quad N=|C|\ge X^{.414\cdot .712}\ge X^{.294},
       \qquad \sum_{r\mid c,\ r\text{ prime}}1/r\ll h^{-2.49}.
$$
All prime factors exceed $L^{.64}$ for large $X$.

The character bounds (1) and (2) of the signed prime construction
use only the original prefixes, which still reach $2\ln Q$ for
$Q\le X^{.08}$ and have at least the old mass. Extra independent
blocks multiply character averages by factors of modulus at most
one. Its record estimates in Section 3 apply unchanged, since
$h\sum_{r\mid c,\ r\text{ prime}}1/r=o(1)$ and the same small primes
were excluded. In Section 4 the prime progression modulus is
$4cMWB\le X^{.414+o(1)}$ and the coprimality loss still tends to
zero. Thus the multiplier count there is now at least
$X^{.586-o(1)}$, and for each multiplier $u$ the group
$\mathcal G$ in Section 5 has size at least $X^{.294-o(1)}$.
Its vertices $n=cu$ have equal totients by $(c,u)=1$.

We use the following feature of [Section 5](sign-prime-collisions.md#5-four-choices-at-each-cut).
The two colors at each slot can be assigned **arbitrarily**.
The proof removes unpopular triples of color, early label and
symbol. If each color allowed only one early label or one symbol
among the remaining triples at every good slot, removing those
single labels would leave at most two of four symbols per good
slot, contradicting the word cap. Thus for some slot there are
two sets of size at least $|\mathcal G|e^{-2h}$, of the same
color there but distinct early labels and distinct symbols,
each fixed on its set. The sign estimate of Section 6 holds on
every cross pair after orienting by the first differing marker.
It gives the stated $D_*,p$ and all the conditions in (2) except
the choice of depth.

## 4. Selecting the lists

Choose $\gamma'>\gamma$ still satisfying the strict inequality
and put $B_*=\lceil X^{\gamma'}\rceil$. At each slot use the
prescribed $D,d$, or that slot's values in the variable version.
Put $w=2^d X^{-\beta}/4$ and truncate each $s_{n+D}$ after
$\lceil4\log_2 X\rceil$ terms, with error $O(X^{-3})$. Define
$$
 \begin{aligned}
 C_D(n)&=\sum_{j=0}^D 2^{D-j} a_{n+j},\\
 x(n)&=\left(n/2\bmod 2^J,\ P_{n-2}\bmod 2^{J-1},\
 C_D(n)\bmod 2^d,\ \lfloor s_{n+D}^{\rm trunc}/w\rfloor\right).
 \end{aligned}
$$
Color a vertex heavy if its label occurs at least $B_*$ times
in $\mathcal G$, light otherwise. Equality of label differences,
using the indicated cyclic groups and ordinary subtraction in
the last coordinate, implies (3). The real error is at most
$2w+O(X^{-3})$. There are at most
$$
       O(2^{2J}2^d(1+X/w))\le X^{1+2\alpha+\beta+o(1)}
$$
differences, using $2^d\le X^{1+o(1)}$.

If any multiplier gives two heavy sets as above, each set has
at most $|\mathcal G|/B_*$ labels. Match a largest class on
each side to obtain at least $B_* e^{-2h}$ disjoint pairs.

Otherwise the two light sets per multiplier yield at least
$X^{.586+2\cdot .294-o(1)}=X^{1.174-o(1)}$ pair occurrences.
Fix the slot, symbols and early labels at cost $X^{o(1)}$, then
the label difference at the cost just computed. At an endpoint
$n$ there are at most $X^{o(1)}$ multipliers, because $u\mid n$.
For each orientation the opposite label is determined, with
fewer than $B_*$ choices in the group. Greedy matching therefore
leaves at least $X^{.174-2\alpha-\beta-\gamma'-o(1)}$ disjoint pairs.
Both exponents exceed $\gamma$ with room to spare.
The prime translate sieve gives $\gg X/L$ legal depths with
the required odd pairing for each pair. Counting incidences
gives the claimed depths and list sizes.

**Variant.** If we only want the sum of the two earlier contributions
to vanish, replace the first two label coordinates by
$P_{n-1}\bmod2^J$. The same argument gives (4) under the weaker
restriction $\alpha+\beta+2\gamma<.174$. For example $\alpha=.15$
works with the same $\beta=.011$ and $\gamma=.005$.
