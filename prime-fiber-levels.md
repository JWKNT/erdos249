# Many first splits at one prime in a single totient fiber

Let $L=\ln X$, $h=\lfloor\sqrt L/50\rfloor$, $A=2^h$, and use
$a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$,
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$. A fiber consists of integers with
the same totient. We construct one in which the low bits of the prefix
are determined by the location of the preceding prime.

**Theorem.** At every sufficiently large scale $X$ one can fix a
single value of $\varphi(n)$, a set of $\lfloor h/4\rfloor$ levels
$$
                 0.15h<m\le h,
$$
and a set of $\gg X/\ln\ln X$ starting depths $K\in[X,1.05X]$.
At each of these depths at least $X^{0.24}$ centers $n$ in the fiber
have the following property. For **each** of the fixed levels $m$,
there are at least $X^{0.24}$ partners $n'$ in the same fiber, with

* $n,n'\in[2.4X,2.7X]$ and $n-1,n'-1$ prime,
* $P_{n-2}\equiv P_{n'-2}\equiv0\pmod A$ and
  $m=v_2(n-n')$,
* $a_{n-1-K}$ odd and $a_{n'-1-K}$ even,
* $|n-n'|\le XA^{-0.10}$ and
  $|s_{n+i}-s_{n'+i}|\le XA^{-0.10}$ for $i=-2,-1,0$.

At depths $K,K+1$ the same positions $n-1-K,n'-1-K$, with
coefficients $+1,-1$, give exact midpoints at $m,m+1$. The two
prefix differences double exactly, as do the two tail differences.
Both normalized errors are thus at most $XA^{-0.25}$. We can require
the full-order conclusion of [equal fibers, Section 4](equal-fibers.md#4-denominators-and-parity)
at both depths. The levels can have gaps and are selected in the proof. At each of the listed
depths we may select $\lceil X^{0.24}\rceil$ anchors and one partner
per anchor and level with no partner reused.

The proof also gives $X^{0.24}$ centers each working at $\gg X/L$
depths of its own with these same levels and multiplicities.
The error bound still grows with $X$. The purpose of this result is
simultaneous control of a common anchor, a common totient, the
preceding prime and a growing number of exact levels. It does not
give the vanishing normalized error that would settle the irrationality
question.

## 1. A product with a flexible length

Use the [uniform progression bound](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
with exponent $0.41<5/12$ for primes in $[2.45X,2.55X]$. From each of
its boundedly many exceptional moduli choose one odd prime divisor.
Throughout exclude these primes from the construction of odd factors
at scale $X$.

Put $w_0=\ln A$ and $W_i=(1.05)^i w_0$ for $i\ge0$.
Take the greatest $b$ with $W_b\le 0.4L$. For $1\le i\le b$
put $w_i=W_i-W_{i-1}$, so $\sum_{i=0}^j w_i=W_j$.
For each $i$ take a set of primes in $(y_i,2y_i]$ with
$$
        y_i=w_i^{3.25},\qquad P^+(p-1)\le y_i^{0.30}.
$$
[Lichtman, Theorem 1.1](https://arxiv.org/pdf/2211.09641#page=1)
gives $\gg y_i/(\ln y_i)^C$ such primes for an absolute $C$,
since $0.30>15/(32\sqrt{\mathrm e})$. We can use disjoint pools of
$y_i^{1-o(1)}$ primes in the different blocks. For example, after
the bounded exclusions independently assign each prime to a random
block among all $b+1=O(\ln L)$ blocks, keeping it only if eligible.
The binomial variance bound and a union bound give suitable pools.

In block $i$ take squarefree products of
$r_i=\lfloor w_i/\ln(2y_i)\rfloor$ primes. The number of products is
at least $\exp((1-1/3.25-o(1))w_i)$ by the binomial coefficient
bound. The totient is supported on primes through $w_i^{0.975}$,
each exponent $O(w_i)$. Hence the possible totients number only
$\exp(O(w_i^{0.975}\ln w_i))$. Keep one largest class $C_i$.
All errors here are uniform since $\min_i w_i\gg h\to\infty$.
Thus $|C_i|\ge\exp(0.68 w_i)$ and every element is at most $e^{w_i}$.

Let $C$ consist of all products of one choice per block. Unique
factorization and disjointness give one common $\varphi(c)$,
$c\le X^{0.4}$, and
$$
 N=|C|\ge\exp(0.68 W_b)\ge X^{0.259}.
$$
A prefix of blocks through $j$ similarly gives at least
$\exp(0.68 W_j)$ products bounded by $\exp W_j$.
In particular the first block gives at least $A^{0.68}$ distinct
residues modulo $A$, since these products are odd and at most $A$.
Also
$$
   \sum_{p\mid c}1/p\le\sum_i w_i^{-2.25}
        \ll h^{-2.25}=o(1/L).                                \tag{1}
$$

## 2. Keeping many residues after an odd congruence

Set $R=\exp(10h)$. There is a pool $\mathcal R$ of at least
$R^{0.92}$ primes in $[R,2R]$ congruent to $1\bmod 2A$, after
the bounded exclusions. Indeed apply the same uniform progression
bound at scale $R$ with exponent $1/3$. The modulus $2A<R^{1/3}$
is a power of two, hence is never exceptional, and
$R/(A\ln R)\gg R^{0.92}$. The primes in $\mathcal R$ exceed all
prime factors used in $C$.

We claim there is a product $M$ of $h$ distinct members of
$\mathcal R$ and a class $b_0\bmod M$ such that
$C'=\{c\in C:c\equiv b_0\bmod M\}$ has
$$
 |C'|\ge N/(2\varphi(M)),\qquad
 \sum_{r\bmod A}|\{c\in C':c\equiv r\bmod A\}|^2
      \ll |C'|^2 A^{-0.68}.                                \tag{2}
$$
Here $M\le(2R)^h=X^{0.004+o(1)}$.

For clarity the large sieve estimate used below, for squarefree
conductors, is
$$
  \sum_{d\le D}^{\rm sf}\ \sum_{\chi\bmod d}^{*}
       \left|\sum_{n\le T}u_n\chi(n)\right|^2
      \ll (T+D^2)\sum_{n\le T}|u_n|^2,                      \tag{3}
$$
where the star denotes primitive characters. Indeed for
$F(t)=\sum_{n\le T}u_n e^{2\pi i n t}$ the inner sum is bounded by
$\sum_{(a,d)=1\bmod d}|F(a/d)|^2$ by the primitive Gauss sum identity
and character orthogonality. For squarefree $d$ the identity follows
by factoring into nonprincipal prime Gauss sums, each of modulus
$\sqrt p$ by orthogonality. The reduced fractions have spacing
at least $D^{-2}$ on the circle. Bound each $|F|^2$ by its average
on a disjoint interval of length $D^{-2}$ about that point plus the
integral there of $2|FF'|$. Summing and applying Cauchy–Schwarz and
Parseval proves (3).

Choose $M$ uniformly by sampling $h$ primes without replacement.
For a fixed character $\psi\bmod A$, write
$$
    S(\chi,\psi)=N^{-1}\sum_{c\in C}\chi(c)\psi(c).
$$
If $\chi\bmod M$ is nonprincipal its conductor $d$ is a product
of some $k\ge1$ of the chosen primes. The primitive character
$\chi^*\bmod d$ has the same values on $C$. For fixed $k$ put
$D=(2R)^k$ and choose the first $j$ with $W_j\ge2\ln D$.
This is possible since $2h\ln(2R)< W_b$, and
$D^2\le T=\exp W_j\le D^{2.10}$.
The normalized sum factors across the blocks. Bound all factors
after $j$ trivially by one. Applying (3) to the prefix, weighted by
$\psi$ and divided by its cardinality, bounds the sum of the squared
prefix averages over all primitive characters through $D$ by
$$
                   \ll (T+D^2)T^{-0.68}\ll D^{0.672}.
$$
For any given product $d$ of $k$ pool primes,
$\Pr(d\mid M)\le(h/|\mathcal R|)^k$. Each primitive character of
such conductor induces only one character on $M$. Consequently
$$
 \mathbb E\sum_{\psi\bmod A}\sum_{\chi\bmod M,\ \chi\ne1}
           |S(\chi,\psi)|^2
   \ll A\sum_{k=1}^h\left(\frac{h(2R)^{0.672}}{R^{0.92}}\right)^k=o(1).
$$
For the principal character modulo $M$, the sum over $\psi$ is
at most $\varphi(A)/|C_0|$ by retaining only the first block and
its distinct residues. Thus by orthogonality some $M$ satisfies
$$
  \sum_{b'\bmod M,r\bmod A}
      |\{c\in C:c\equiv b'\bmod M,\ c\equiv r\bmod A\}|^2
           \ll N^2/(\varphi(M)A^{0.68}).
$$
Classes of size at least $N/(2\varphi(M))$ carry at least $N/2$
elements, hence have sum of squared sizes at least
$N^2/(4\varphi(M))$. A weighted average gives (2).

## 3. A single multiplier and prime predecessors

Partition $C'$ into $O(L)$ intervals of the form $[Z,2Z)$ and
take one largest part $C''$. Assign the primes dividing $M$
bijectively as $\ell_j$ for $2\le j\le h+1$. Fix one class of $u$
modulo $4M$ by
$$
   u\equiv 2\pmod4,\qquad b_0u\equiv j\pmod{\ell_j}
                        \quad(2\le j\le h+1).
$$
For each $c\in C''$ ask that $p=cu-1$ be prime in
$[2.45X,2.55X]$. This is a reduced progression modulo $4Mc$.
Indeed $p$ is odd, is $-1$ at factors of $c$, and is
$j-1\not\equiv0\bmod\ell_j$. The modulus is below $X^{0.41}$ and
avoids the exceptional moduli by Section 1. Thus each $c$ supplies
$\gg X/(MZL)$ admissible $u$. We may impose $(c,u)=1$ as well.
The loss is
$$
  \ll \frac{X}{MZ}\sum_{p\mid c}\frac1p + O(L)
           = o(X/(MZL))
$$
by (1), since $c$ is coprime to $4M$.

There are $O(X/(MZ))$ possible $u$ in total. Fix one common $u$
working for $\gg |C'|/L^2$ choices of $c$. The resulting set
$\mathcal N$ of $n=cu$ has size $N_1\ge X^{0.253}$, and
$\varphi(n)=\varphi(c)\varphi(u)$ is constant. By the divisors
$\ell_j$ each $a_{n-j}$ for $2\le j\le h+1$ vanishes modulo $A$.
Consequently
$$
       P_{n-2}\equiv0,\qquad
       P_{n-1}\equiv n/2-1=(u/2)c-1\pmod A.                  \tag{4}
$$
The latter map on residues of $c$ is a bijection since $u/2$
is odd. By (2), the multiplicities $N_r$ of the labels
$P_{n-1}\bmod A$ satisfy
$$
             \sum_r N_r^2\ll L^4 N_1^2 A^{-0.68}.
$$
Discard labels with multiplicity exceeding $N_1 A^{-0.65}$.
This loses $o(N_1)$ members.

## 4. Many partners at many levels for each anchor

Take a largest group that agrees on all three records below.

* bins for $n$ and $s_n$ of width $XA^{-0.10}$,
* the first $\lfloor0.15h\rfloor$ low bits of $P_{n-1}$.

There are $O(A^{0.35})$ choices as $s_n\le2X$. Discard any label
with fewer than $X^{0.25}$ members of this group, losing at most
$AX^{0.25}$. At least $\gg N_1 A^{-0.35}$ members remain, on
at least $\gg A^{0.30}$ distinct labels by the multiplicity bound.
Any two satisfy the desired real estimates since
$$
 s_{n-1}=(s_n+a_n)/2,\qquad
 s_{n-2}=(s_{n-1}+n/2-1)/2.
$$
The $n$ are more than $L^3$ apart since all are multiples of
$u\gg X^{0.6}$.

Read the distinct labels from the lowest bit upwards in a binary
tree of height $h$. Call a node large if it has more than $L^4$
leaves below it. Call a fork good if both children are large.
Some path has at least $\lfloor h/4\rfloor$ good forks. Indeed
the tree of large nodes has at most $2^s$ terminal nodes if
every path has at most $s$ good forks, by suppressing single-child
chains. It then has $O((h+1)2^s)$ nodes. Each original leaf first
exits this tree at one of at most twice as many small children,
each accounting for at most $L^4$ leaves. This contradicts the
label count for $s\le h/4$.

Fix a label below such a path and take its members as the anchors.
Use the bit positions of $\lfloor h/4\rfloor$ of the good forks as
our fixed levels $m$. At each such fork an opposite child offers
more than $L^4$ labels, each with at least $X^{0.25}$ partners.
By (4) the split at $n-1,n'-1$ has level exactly $m=v_2(n-n')$.
Equality of the incoming totients gives
$$
 P_n-P_{n'}=2(P_{n-1}-P_{n'-1}),\qquad
 s_n-s_{n'}=2(s_{n-1}-s_{n'-1}).
$$
For any fixed anchor at most $O(L^2)$ opposite labels are lost
when requiring the full-order conclusion at each of the two slots.
This follows directly from [equal fibers, Section 4](equal-fibers.md#4-denominators-and-parity)
using its precision $D$ at $-1$ and $D+1$ at zero, both larger
than needed to distinguish our labels by the doubling identity.
Fix for each anchor and level at least $X^{0.25}$ eligible partners.

## 5. Many depths simultaneously

For two distinct centers $n,n'$, the number of depths in
$[X,1.05X]$ with both $n-1-K,n'-1-K$ prime is
$O(X\ln L/L^2)$. Indeed in the [progression upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
use two forbidden classes at each odd prime through $X^\alpha$
and just one at primes dividing $n-n'$. The proof there is unchanged
with $r$ allowed to vary between one and two at each prime, as
the bound for the mean logarithm only uses $r\le2$. Relative to
the usual product $\ll L^{-2}$, the loss is
$$
 \prod_{p\mid n-n',\ p>2}\frac{p-1}{p-2}\ll\ln L
$$
by Mertens through $L$ and the elementary count of larger factors.

Fix an anchor $n$. At $\gg X/L$ depths its current position
$n-1-K$ is prime congruent to $3\bmod4$. For any one designated
partner the number of these depths with odd $a_{n'-1-K}$ is
$O(X\ln L/L^2)$ by the preceding upper bound and the
$O(\sqrt X\ln X)$ exceptional prime powers. Indeed both current
positions are odd, so an odd half-totient requires a prime power.
At a fixed level the number of such depths losing half the
partners is still $O(X\ln L/L^2)$ by averaging. Even after summing
over all $h$ possible levels this is $o(X/L)$. Thus each anchor
works at $\gg X/L$ depths with all the stated levels at once.

Let $T\ge X^{0.25}$ be the number of anchors, and $B_K$ the number
working at $K$ with the prime condition. Then
$$
 \sum_K B_K\gg TX/L,\qquad
 \sum_K B_K^2\ll TX+T^2X\ln L/L^2\ll T^2X\ln L/L^2.
$$
Depths with $B_K<X^{0.24}$ contribute $o(TX/L)$ to the first
sum. Cauchy–Schwarz gives $\gg X/\ln L$ remaining depths. At any
one of them we may select distinct partners greedily as
$h\lceil X^{0.24}\rceil=o(X^{0.25})$, and the anchors all have odd
current entry so cannot be selected as partners.
Both positions lie in $[K+3,2K+2]$ and remain legal at $K+1$.
As $h+1<K$, their weighted columns equal the endpoint prefixes
at the stated precisions, completing the proof.
