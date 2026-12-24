# Two pairs agree through bit 26 and split on bit 27

Here is a finite instance of the comparison in
[the adjacent prime construction](../../adjacent-prime-collisions.md).
It gives **unequal later differences inside one class**. The
modulus exceeds the entire possible range of those differences.
The construction at unbounded scales still needs this last step.

Take $X=19{,}526{,}906$, $K=19{,}527{,}828$, $D=23$, $m=h=2$.
The four centers all lie in $[2.4X,2.7X]$. I searched by grouping
even centers with prime predecessors by their totients. For each
ordered pair in a group, I factored the gcd of the two proposed
marker arguments and matched on the prime, first level, earlier
labels and difference modulo $B=2^{D+1+h}=2^{26}$. I then tested
depths for the two pairs together.

| $n$ | $n'$ | $\varphi(n)=\varphi(n')$ | $(n+24)/37$ | $(n'+25)/37$ |
|---:|---:|---:|---:|---:|
| 51,509,600 | 49,434,380 | 19,641,600 | 1,392,152 | 1,336,065 |
| 49,317,128 | 52,722,644 | 20,901,888 | 1,332,896 | 1,424,937 |

All four predecessors are prime. The prime 37 misses each block
of offsets $0,\ldots,23$ and hits the indicated slot just after it.
Let $a_j=\varphi(j)/2$ for $j\ge3$, $P_2=0$, $P_j=2P_{j-1}+a_j$,
$s_j=\sum_{i\ge1}2^{-i}a_{j+i}$. At each row take signs $+1,-1$
at $u=n-1-K$, $v=n'-1-K$.

| $u$ | $v$ | $a_u$ | $a_v$ | $P_{n-1},P_{n'-1}\bmod4$ |
|---:|---:|---:|---:|---:|
| 31,981,771 | 29,906,551 | 15,990,885 | 14,166,252 | 3, 1 |
| 29,789,299 | 33,194,815 | 14,894,649 | 13,079,616 | 3, 1 |

Both current pairings are odd. Both gaps have 2-adic valuation
two, and their gcd is 12. The prefix differences are $2\bmod4$.
At depth $K+1$ they double exactly by the incoming equality, as
do the tail differences. Thus the same signed positions split
at levels 2 and 3. Here the centers are $0\bmod4$, whereas the
particular multiplier construction uses $2\bmod4$. This is a
test of the resulting identities with a small prime and level.

## A single additional bit

In each row let $R=P_{n+D}-P_{n'+D}$, $H=s_{n+D}-s_{n'+D}$.
The two blocks give
$$
 \left\{-\sum_{i=0}^D\frac{a_{n+i}-a_{n'+i}}{2^{i+1+h}}\right\}
      =\frac{8029159}{8388608},\qquad
 R\equiv36{,}430{,}024\equiv-30{,}678{,}840\pmod {2^{26}} .
$$
At the next bit the residues of $R$ modulo $2^{27}$ are
$103{,}538{,}888$ and $36{,}430{,}024$. Only the first is the
lift of the signed representative $-30{,}678{,}840$.

In fact $|H|\le(52{,}722{,}644+D+2)/2<30{,}678{,}840$.
Thus the common target is out of range even **before** using
the extra bit. These checks only exclude denominators satisfying
the relevant divisibility conditions at this scale.

## Six later entries already suffice

Truncate $H$ after $J$ terms. The error is at most
$(\max(n,n')+D+J+2)/2^{J+1}$ by nonnegativity of each tail
and $a_j\le j/2$. At $J=6$ the two closed intervals have centers
and radii
$$
 \frac{10676615}{32}\ \pm\ \frac{51509631}{128},
 \qquad
 -\frac{35225689}{32}\ \pm\ \frac{52722675}{128}.
$$
They are disjoint. At $J=7$ they even give opposite signs,
$H_1>135{,}180$ and $H_2<-911{,}599$. The prime 37 is only
one of several changing factors. These inequalities do not
isolate its contribution.

## A finite odd-denominator bound

Write the centers in row order as $n,v,y,z$ with $y$ the smallest.
For $S=\sum_{j\ge1}\varphi(j)2^{-j}$ put
$$
  U=2^{n-y}-2^{v-y}-1+2^{z-y}.
$$
The agreement modulo $B$ gives
$$
        \theta=\frac{H_1-H_2}{B}
          \equiv 2^{y-h-2} U S\pmod1
$$
by $P_j+s_j=2^{j-1}(S-3/4)$. If $S$ has reduced denominator
$2^a q$ with $q$ odd and $a\le49{,}317{,}124$, then $\theta$
has denominator $q/\gcd(q,U)$. We obtain
$$
 \boxed{\displaystyle
      \frac{q}{\gcd(q,U)}\ge 28{,}366{,}961{,}578{,}620{,}418{,}523.}
$$
In particular $2^{12}-1$ divides $U$. This removes any common
factor of $q$ with that number before applying the bound.

Indeed the interval for $\theta$ from $J=128$ lies strictly
between
$$
   \frac{361182565739925055}{16592235694623854957},\qquad
   \frac{128157102633377138}{5887362941998281783}.
$$
They have determinant of absolute value one. Their mediant lies
inside the interval and has even denominator. On each side of
that mediant the bounding fractions are again neighbors with
unit determinant. A rational strictly between two such neighbors
has denominator at least the sum of theirs, by adding the two
positive integral cross products with the appropriate weights.
The smaller of the two sums gives the displayed bound. The
mediant on that side is inside the interval and attains it.

Run `python3 -B experiments/adjacent/check_prime_37.py` for the
[exact verifier](check_prime_37.py). It uses trial division and
rational arithmetic and needs no search data. The bound is finite.
