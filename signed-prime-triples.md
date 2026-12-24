# Prescribing the sign after a collision using three centers

Here the [interval of centers](narrow-prime-collisions.md)
has length $X^{.995}$. We can prescribe the sign of the later
difference and make its size encode two primes. A sum over
**the middle of the block** recovers them under rationality.
We replace prime predecessors by controlled powers of two in
their totients.

## 1. Result

Put $a_j=\varphi(j)/2$ for $j\ge3$, $P_2=0$,
$P_j=2P_{j-1}+a_j$, $s_j=\sum_{i\ge1}2^{-i}a_{j+i}$.
For a large integer $X$ set
$$
 \begin{gathered}
 L=\ln X,\quad h=\lfloor\sqrt L/\ln L\rfloor,\quad
 N=\lfloor 2.5X\rfloor,\quad Y=\lfloor X^{.995}\rfloor,\\
 D=\lceil\log_2(8X)\rceil,\quad B=2^{D+1+4h},\quad
 C=\frac N4\prod_{\substack{q\le 300h\\q\mid D+1}}
                                     (1-1/q),
 \end{gathered}
$$
where $q$ runs over primes. Choose either sign. At every
sufficiently large scale there is a list of disjoint ordered
pairs $(n,n')$ from $[N,N+Y]$ as follows.
Write $\Delta f_i=f_{n+i}-f_{n'+i}$. There are common integers
$h\le m<m'\le4h$, a prime $p\in[X^{.017},2X^{.017}]$
and primes $t,t'$ in $[e^h,6e^h]$ with
$|t-t'|\ge e^h$. Throughout the list,
$$
 \begin{aligned}
   &\varphi(n)=\varphi(n'),\qquad
     1+v_2(P_{n-1})=m,\quad 1+v_2(P_{n'-1})=m',\\
   &p\mid n+D+1,\quad p\mid n'+D+2,\qquad
     t\mid n+D+1,\quad t'\mid n'+D+1,\\
   &|\Delta s_0|\le Xe^{-17h},\qquad
     \left|\Delta s_D-C(1/t'-1/t)\right|\le Xe^{-17h}.
                                                               \tag{1}
 \end{aligned}
$$
The three primes miss both earlier blocks of offsets
$0,\ldots,D$. Each gap is divisible by all integers through
$300h$. The sign of $1/t'-1/t$ is chosen in advance,
and $|\Delta s_D|\gg Xe^{-h}/\ln h$ by Mertens' estimate.

Both individual residues $P_{n-1},P_{n'-1}\bmod 2^{4h}$
are common, and so is
$$
                 R=\Delta P_D\bmod B .                        \tag{2}
$$
For each of $\gg X/L$ depths $K\in[X,1.03X]$ at least
$X^{.015}$ pairs in the list have $a_{n-1-K}$ odd and
$a_{n'-1-K}$ even. With signs $+1,-1$ these same two
positions have first differing bit $m+b$ at depth $K+b$
for **every** $0\le b\le32h+1$. At the first step both
differences double exactly. The normalized error bound
still grows with $X$.

In fact at each of $\gg X/L$ common depths we get lists
as above for $\exp((2-o(1))h)$ different ordered pairs
$(t,t')$, with the same $p,m,m'$ across those lists. Each
list has at least $X^{.015}$ disjoint pairs with the indicated
odd pairing at that depth. The residue $R$ may depend on the
list. Section 7 proves this stronger assertion.

## 2. Predicting two primes

Use only the entries at offsets $32h<j\le D-12h$ in
$$
 W=\left\{\sum_{j=32h+1}^{D-12h}
                     \frac{\Delta a_j}{2^{j+1+m}}\right\}.
$$
Braces mean fractional part. If
$S=\sum_{i\ge1}\varphi(i)2^{-i}$ is rational, then eventually
on every such pair from the construction
$$
       \left|2^{D+1+m}(W-1/2)-C(1/t-1/t')\right|
                                   \le Xe^{-8h}.               \tag{3}
$$
Thus one can predict the sign by which side of $1/2$ the
middle sum occupies. One can even recover the **ordered**
primes $t,t'$ from $X,m,W$. Different fractions $1/t-1/t'$
are separated by at least $(6e^h)^{-4}$, since their reduced
denominators are the products of the two primes and reversal
changes the sign. This spacing times $C$ exceeds twice the
error in (3). A failure at unbounded scales would suffice
for irrationality.

We use two further properties proved below, namely
$$
  2^{40h}\mid a_{n+j},a_{n'+j}\quad(1\le j\le32h),
  \qquad |\Delta a_j|\le Xe^{-18h}
                                  \quad(D-12h<j\le D).          \tag{4}
$$
The odd part of a fixed denominator divides $2^{|n-n'|}-1$
eventually by the gap condition. Hence $\Delta s_{-1-m}$
is integral since $s_v\equiv2^{v-1}S\bmod1$. The recurrence
for $P_v+s_v$ gives $\Delta s_{-1}/2^m\equiv1/2\bmod1$.
But
$$
  \frac{\Delta s_{-1}}{2^m}
  =\sum_{j=0}^D\frac{\Delta a_j}{2^{j+1+m}}
       +\frac{\Delta s_D}{2^{D+1+m}}.
$$
The first $32h+1$ terms are integral. Removing the last $12h$
terms costs at most $2^{12h}Xe^{-18h}$ after multiplication
by $2^{D+1+m}$. Together with (1) this proves (3), since
the normalized correction tends to zero, precluding wraparound.

The [bit comparison](narrow-prime-collisions.md#1-an-exact-test)
also applies with this $Y$ and $T=Y+\lceil10\log_2 X\rceil$.
Irrationality is equivalent to two pairs in one list having
different $\Delta P_D$ modulo $2^T$ at unbounded scales.
Its proof uses only the common residue (2), $B/X\to\infty$,
the bounds on the interval and bounded change of $Y$ in a step.
This equivalence concerns the longer comparison. Equation (3)
alone is a necessary condition for rationality.

## 3. Uniform residues in a narrow set of equal totients

Use the two independent product chains in
[the adjacent prime argument](adjacent-prime-collisions.md#2-a-set-of-multipliers-with-a-uniform-sieve-bound)
with initial budget $h\ln2$ and last budget at most $.20L$
per chain. Use just the products, before selecting any
modulus. The counting proof using
[Lichtman's Theorem 1.1](https://arxiv.org/pdf/2211.09641#page=1)
is unchanged since the smallest budget is $\gg h$.
The resulting set $\mathcal C$ has at least $X^{.259}$ odd
integers $c\le X^{.4}$ with one common totient. Their prime
divisors are $\gg h^{3.25}$ and $O(L^{3.25})$,
in particular above $D+32h$.

Let $\delta=X^{-.005}/100$, partition the logarithms into
intervals of length $\delta$, and choose one of maximum
occupancy. Use weights $0\le w(c)\le1$ from a fixed smooth
bump equal to one on this interval and supported on its
concentric triple, by translation and scaling in $\ln c$.
Write $Z$ for the exponential of the center. The total weight
satisfies $W_0\gg |\mathcal C|\delta/L$.
For $X^{.016}\le Q\le X^{.06}$ we have
$$
   \sum_{d\le Q}^{\rm sf}\sum_{\chi\bmod d}^*
     \left|\frac{1}{W_0}\sum_{c\in\mathcal C} w(c)\chi(c)\right|
               \ll L\delta^{-1}Q^{.672}.                     \tag{5}
$$
Here $d$ is squarefree and the characters primitive.
Indeed the [two-prefix estimate (5)](adjacent-prime-collisions.md#2-a-set-of-multipliers-with-a-uniform-sieve-bound)
holds unchanged for the unweighted mean twisted by $c^{iv}$
for any real $v$. The twist factors across the chains and has
absolute value one. Fourier inversion now gives (5), because
the Fourier transform of the translated and scaled bump has
bounded integral of its absolute value.

Choose three distinct primes $p_{12},p_{13},p_{23}$ uniformly
from $[P,2P]$, $P=X^{.017}$, and put $M=p_{12}p_{13}p_{23}$.
The probability that a fixed product of $j$ such primes
divides $M$ is $O((L/P)^j)$ for $1\le j\le3$. A primitive
character with conductor dividing $M$ induces exactly one
character on $M$, with unchanged values on $\mathcal C$.
By (5) the expected sum of absolute weighted means over all
nonprincipal characters modulo $M$ is
$$
    \ll L\delta^{-1}\sum_{j=1}^3 (L/P)^j(2P)^{.672j}
                        =o(1),
$$
since $.017(1-.672)>.005$. Fix a choice with sum $o(1)$.
By orthogonality every unit class modulo $M$ then carries
weight $(1+o(1))W_0/\varphi(M)$, uniformly.

For each unit $v\bmod M$, form three sets $\mathcal C_i(v)$
from the support of the bump. At the prime $p_{ij}$ for
$i<j$ require
$$
    c_i v\equiv-D-1,\qquad c_j v\equiv-D-2
                                    \pmod{p_{ij}}.             \tag{6}
$$
For the remaining index $k$ require only $c_k v\not\equiv kh$
at this prime. The exclusions keep the special predecessor
in Section 4 free of these primes. Each set has size
$\gg W_0/P^2$ since only two primes specify residues. Trim
each to exactly $F=\lfloor X^{.219}\rfloor$ elements. The
sets for different indices are disjoint for fixed $v$ by (6).

## 4. A simultaneous sieve for any triple

Fix $v$ and one $c_i\in\mathcal C_i(v)$ for each $i=1,2,3$.
Let $u\equiv v\bmod M$ range over
$$
            N+Y/3\le Zu\le N+2Y/3 .
$$
Every $n_i=c_i u$ lies in $[N,N+Y]$ by the support width.
Write $U=Y/(ZM)\gg X^{.544}$. For each triple we produce
at least $U X^{-o(1)}$ choices of $u$ fulfilling all the
individual conditions below.

Require $u$ divisible by
$\operatorname{lcm}(1,\ldots,300h)\prod_{q\le300h}q$.
At primes $q\mid c_1c_2c_3$ require $q\nmid u$ during
the sieve. Thus $\varphi(n_i)=\varphi(c_i)\varphi(u)$,
independent of $i$.

Consider $c_i u+j$ for $-40h\le j\le D+32h$, $j\ne0$.
They have distinct rational roots. For distinct centers a
coincidence would require $c_i j'=c_{i'}j$.
All prime divisors of $c_i c_{i'}$ exceed both absolute
offsets, forcing $c_i=c_{i'}$. The product of the nonzero
pairwise determinants has logarithm $O(L^3)$.

Assign three primes $t_i$, one from each of
$[e^h,2e^h],[3e^h,4e^h],[5e^h,6e^h]$, in increasing order
for negative sign and decreasing order for positive sign.
Force $t_i\mid c_i u+D+1$. At each negative offset for
center $i$ **except** $-ih$, and at each of its offsets
$1,\ldots,32h$, force divisibility by a fresh prime
$\ell\in[e^{120h},2e^{120h}]$ congruent to $1\bmod 2^{40h+1}$.
There are $\gg e^{120h}/(h2^{40h})$ such primes by
[the uniform progression estimate](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
at this scale with exponent $1/3$. The modulus is a power of
two. Choose all assigned primes avoiding the determinants,
so that each hits just the intended form. All exceed the
prime factors of the slopes and are smaller than $P$.
The added product of moduli has logarithm $O(h^2)=o(L)$.
These congruences give the first condition in (4) and its
counterpart at all negative offsets except the three special ones.

Write $u=u_0+W_* b$ in this progression including $M$, and
let $z=e^{20h}$. For primes $300h<q\le z$ outside $W_*$,
forbid zeros of the forms at the following offsets:
$$
     -ih\text{ at center }i,\qquad
     1,\ldots,32h,\qquad D-12h+1,\ldots,D+32h .
$$
Also forbid $u=0$ at prime divisors of $c_1c_2c_3$.
When $q\mid c_i$ the corresponding forms are nonzero
constants because their offsets are smaller than $q$.
There are at most $228h+4$ forbidden residues per prime,
below $.8q$ for large $X$. The independent surviving
proportion $V$ is at least $\exp(-O(h\ln L))$ by Mertens'
bound.

For any progression in $b$ of step coprime to the sieve
primes and containing $U_1\ge X^{.025}$ terms, the surviving
count is $(1+o(1))U_1 V$. Indeed truncate inclusion-exclusion
at adjacent orders near $C_1 h\ln L$ with $C_1$ a sufficiently
large constant. The sum of the forbidden proportions is
$O(h\ln L)$, so the exponential series tail is $o(V)$.
Counting all choices of primes and forbidden classes up to
these orders gives rounding error $\exp(O(h^2\ln L))=X^{o(1)}$.

For any of the screened positive offsets the factors through
$300h$ of $n_i+j$ contribute exactly
$\prod_{q\le300h,\,q\mid j}(1-1/q)$ to $\varphi(n_i+j)/(n_i+j)$.
The only additional factor through $z$ is $(1-1/t_i)$ at $j=D+1$.
All larger primes combined give relative error $O(L/z)$.
Replacing $n_i+j$ by $N$ therefore costs $O(Y+L+XL/z)$
in the half-totient including that relative error. Truncating
the two tails at $32h$ costs $O(X2^{-32h})$. This proves the
real comparisons (1) and (4), since the exceptional factor
has weight $1/2$ in $s_{n_i+D}$.

## 5. The first levels

The number $A_i=(n_i-ih)/(ih)$ is integral and is coprime
to $c_i W_*$ and every prime through $z$. This follows
from the small-prime divisibility of $u$, the sieve, the
determinant exclusions and (6), including the spare-prime
exclusion. Apply the [valuation argument](equal-split.md#4-sifting-and-bounding-the-exceptional-valuation)
to each $A_i$ on the survivors. Here are the size checks.

For $z<q\le\sqrt X$ a prime outside $c_iW_*$, the condition
$q\mid A_i$ cuts out one progression of step $q$ in $b$.
It has length at least $X^{.044-o(1)}$, so its relative
frequency among survivors is at most $2/q$. Therefore the
expected contribution to $v_2(\varphi(A_i))$ from these primes
is $O((\ln L)^2)$ by summing $v_2(q-1)/q$. For powers of two
up to $L^3$ use Mertens' bound separately at each power, and
above that sum over all integers $1+2^k d$ for each power $2^k$.

There is at most one prime divisor $q>\sqrt X$, since $A_i<X$.
If $2^{b_0}\mid q-1$ with $b_0=\lceil5\log_2 L\rceil$, write $A_i=q w$.
Then $w\le\sqrt X$ is free of primes through $z$ and
$A_i\equiv w\bmod 2^{b_0}w$. The slope $c_iW_* /(ih)$ is
coprime to $w$ and has 2-part at most $600h$. This leaves
at most one progression of step between
$2^{b_0}w/(600h)$ and $2^{b_0}w$, still of length at least
$X^{.044-o(1)}$ and step coprime to the sieve primes. Summing
the relative upper bounds costs $O(hL/2^{b_0})=o(1)$.

The $A_i$ are odd. Thus on a positive fraction of survivors
all three valuations $v_2(\varphi(A_i))$ are $O((\ln L)^2)$
by Markov's inequality. Since $(A_i,ih)=1$, the same bound
holds for $v_2(a_{n_i-ih})$. All other negative offsets in
the first $40h$ places have half-totient divisible by $2^{40h}$.
It follows that
$$
      1+v_2(P_{n_i-1})=ih+v_2(a_{n_i-ih})
                 =ih+O((\ln L)^2).
$$
These levels strictly increase with $i$. This completes
the count $U X^{-o(1)}$ per triple.

## 6. Selecting disjoint pairs

At a fixed $u$ in our interval with $v=u\bmod M$ a unit,
call a triple good if it has all the properties just proved.
Use its three *indices* as three vertex classes, each of size
$F$. Summing the good triples over all $u$ gives at least
$\varphi(M)U F^3 X^{-o(1)}$ occurrences. There are
$O(\varphi(M) U)$ possible $u$. Hence at least
$\varphi(M) U X^{-o(1)}$ of them each have $F^3 X^{-o(1)}$
good triples, by discarding counts below half the average.

Label a vertex in class $i$ by $x=P_{c_i u+D}\bmod B$.
Call it heavy if the label occurs at least $G=\lceil X^{.016}\rceil$
times in that class, and light otherwise. Every good triple has
two vertices of the same color. Some fixed two indices $i<j$
and color therefore give at least $F^2X^{-o(1)}$ distinct good
edges for each retained $u$, since any edge extends in at most
$F$ ways. Orient them from $i$ to $j$.

If this gives heavy edges at any retained $u$, the number
of heavy labels in either class is at most $F/G$. By averaging
with weights the products of the class sizes, there are two
heavy labels whose cross edges have density at least $X^{-o(1)}$.
A maximal matching then has size at least $G X^{-o(1)}$,
since all edges meet its endpoints. This fixes $R$.

Otherwise we have at least
$$
      \varphi(M) U F^2 X^{-o(1)}
        \ge X^{.595+2\cdot.219-o(1)}=X^{1.033-o(1)}
$$
light edge occurrences. Fix $i,j,R$ at cost $O(B)=X^{1+o(1)}$.
At each $u$ every endpoint has at most $G$ partners, since
its partner label is fixed. A center occurs for at most
$X^{o(1)}$ choices of $u$ by the divisor bound. Greedy matching
leaves $X^{.017-o(1)}$ disjoint edges.

In both cases $p=p_{ij}$ is common. Choose one witnessing
triple for each edge. Fix $t_i,t_j$ and both early residues
at cost $X^{o(1)}$. This fixes the levels $m,m'$ as well.
The [odd pairing argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ depths per pair, by taking $n-1-K$ prime
$3\bmod4$ and excluding odd half-totients at the other position.
Double counting gives the asserted bound at $\gg X/L$ depths.
Both positions stay in the legal range at all indicated depths.
Their weighted columns reduce to the corresponding prefixes at
the tested precisions. The incoming equality and (4) now give
the first differing bits by the prefix recurrence.

This proves the claims for either chosen sign. The two
constructions can have different $R$. Forcing opposite signs
at a common $R$ remains open.


## 7. Many different pairs of prime factors

In Section 4, choose the ordered triple of primes $t_i$
**before** the triple of slopes, using the same three
separated intervals in the chosen order. Keep $M$ and all
the sets $\mathcal C_i(v)$ fixed. For any slope triple the
fraction of prime triples ruled out by the determinants
is $O(L^3 h e^{-h})=o(1)$. The primes $\ell$ can always be
chosen afterwards. Averaging over the $\varphi(M)F^3$ choices
of $v$ and the slopes shows that at least half the prime
triples retain at least half those choices. Only a constant
factor is lost in the total good triple count of Section 6.
Apply that argument separately to each such prime triple.

There are $\gg e^{3h}/h^3$ retained triples. Fixing $i,j$
and $m,m'$ loses at most $O(h^2)$ choices in pigeonholing.
This fixes $p=p_{ij}$. Each ordered output $(t_i,t_j)$ can
come from only $O(e^h/h)$ triples, so at least
$\gg e^{2h}/h^4$ different outputs remain. Select one list
for each. Each list has $\gg X/L$ good depths. Another count
of incidences retains $\gg e^{2h}/(h^4 L)$ lists at each of
$\gg X/L$ depths. Since $\ln L=o(h)$ this proves the claim.

Sampling one pair per list with equal weight therefore gives
success at most $O(Jh^4 L e^{-2h})$ for any rule with $J$
possible outputs predicting the ordered primes. This counting
bound alone cannot rule out (3), since the middle sum has
many more possible values.
