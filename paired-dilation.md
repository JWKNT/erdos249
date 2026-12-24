# One odd pair giving strict returns at two scales

Use $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ and
$s_i=\sum_{k\ge1}2^{-k}a_{i+k}$. Write
$W_h(i)=\sum_{j=0}^{h-1}2^{h-1-j}a_{i+j}$.
For odd $n>v$ suppose
$$
 W_2(n)=W_2(v),\qquad a_{2n+1}=a_{2v+1},\qquad d=a_n-a_v\ne0.
                                                                    \tag{1}
$$
By multiplicativity $a_{2n}=a_n$ and $a_{2n+2}=2a_{n+1}$.
Thus $W_3(2n)=W_3(2v)$ and the increment lists are
$$
                    (d,-2d),\qquad(d,0,-4d).                    \tag{2}
$$
This puts an exact equal-totient step between the two nonzero
increments in the second return.

In either list with centers $b,c$ and length $h$, let
$\Delta f_j=f_{b+j}-f_{c+j}$, $m_j=1+v_2(\Delta P_j)$.
Both $\Delta P_{h-1}$ and $\Delta s_{h-1}$ are $2^h$ times
their values at $-1$, giving identical signed normalized errors
$\Delta s_j/2^{m_j}$ at the ends. From (2), if the two entering
levels are $x,y$ and $t=1+v_2(d)<\min(x,y)$, then the level lists are
$$
                    (x,t,x+2),\qquad(y,t,t+1,y+3).
$$

There is a common way to keep the **same signs and odd pairing**.
Use depth $K$ on the original pair and $2K+1$ on the doubled pair.
The positions at the second scale are exactly twice the first
positions $n-1-K,v-1-K$. If the first pair is legal for the
three depths, the doubled positions are legal for the four
depths. In fact doubling $[K+5,2K+2]$ gives a subset of
$[2K+7,4K+4]$. If $v-1-K$ is prime $3\bmod4$ and $a_{n-1-K}$
is even, doubling both arguments preserves these parities.
Indeed $a_{2i}$ is either $a_i$ or $2a_i$, the former for odd $i$.
For $n/v\le9/8$ and $v$ large the
[prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
supplies $\gg v/\ln v$ such choices at $.41v\le K\le.43v$.

## 1. Two checked examples

| $n$ | $v$ | $K$ | $d$ | Original levels | Doubled levels |
|---:|---:|---:|---:|---|---|
| 1327171 | 1294453 | 539365 | 14490 | 7, 2, 9 | 7, 2, 3, 10 |
| 39224606143 | 39224606131 | 15689842499 | 6 | 5, 2, 7 | 8, 2, 3, 11 |

The [scan](experiments/adjacent/returns/dilated.cpp) partitions
$[241,30000000)$ into disjoint intervals, advancing each left
endpoint $u$ to $\lfloor9u/8\rfloor$ and truncating the last interval.
It compares odd starts **within each interval**. There are 109
matches for the two equalities in (1), 108 with $d\ne0$.
Of these 108, there are 36 strict drops in the first list,
27 in the second and [17 in both](experiments/adjacent/returns/dilated.tsv).
These counts do not include pairs across the interval boundaries.
The second displayed example comes separately from the family
below. The [independent checker](experiments/adjacent/returns/dilated.py)
uses trial division, verifying all intermediate levels and both pairings.

~~~sh
cd experiments/adjacent/returns
c++ -std=c++17 -O3 dilated.cpp -o /tmp/dilated249
/tmp/dilated249 | diff -u dilated.tsv -
python3 -B dilated.py
~~~

## 2. A six-prime family

Fix any positive integer $h=0,1,-1\bmod5$, and put
$$
      L=16^h,\quad H=(L-1)/5,\quad g=4H,\quad n=4Lu-1,\quad v=n-g .
$$
Here $H$ is odd, $H=3\bmod4$ and $3\mid H$. Require the six
large primes
$$
           n,\quad v,\quad u,\quad Lu-H,\quad
           r=\frac{2n+1}{9H},\quad 9r-8.                         \tag{3}
$$
Then $v+1=4(Lu-H)$ and $2v+1=H(9r-8)$. Since
$\varphi(9H)=9\varphi(H)$, we have
$$
      \varphi(2n+1)=9\varphi(H)(r-1)=\varphi(2v+1).
$$
Also $d=g/2=2H$, and
$$
       a_{n+1}-a_{v+1}=L(u-1)-(Lu-H-1)=-4H.
$$
This proves (1) with $t=2$ independently of any predecessor
conditions. In particular the second example above uses
$h=1,u=612884471,r=2905526381$ and $g=12$.

To see admissibility, restrict to $u$ odd and $8Lu=1\bmod9H$.
The coefficient $8L$ is a unit at the odd modulus. At two all
six candidates are odd. At any odd prime $\ell\mid9H$, both
$n,v$ are $-1/2$ modulo $\ell$, both $u,Lu-H$ are units, and
$r$ varies freely since the step in $u$ is $18H$. Thus the two
last candidates can simultaneously avoid zero. At five when
$5\nmid H$, use $H=3h\bmod5$ by the binomial theorem, so
$g=2h\bmod5$ is $2$ or $3$. The excluded residues of $n$ are
$\{0,-1,-1/2\}$ and their translates by $g$, missing $3$ or
$1$, respectively. At any remaining prime at most six classes
are excluded and the prime is at least seven. The roots in
coordinate $n$ are $0,g,-1,g-1,-1/2,g-1/2$, all distinct.
This proves admissibility without asserting any simultaneous hit.

## 3. Forcing both strict drops and endpoints

We have
$$
      W_2(n)=L(5u-1)-2,\qquad W_3(2n)=2W_2(n)+2a_{2n+1}.
$$
Because $9H=3\bmod4$ and $2n+1=3\bmod4$, we have
$r=1\bmod4$ and $4\mid a_{2n+1}$. The displayed sums therefore
have valuations one and two respectively.

For $(b,c,G,l)=(n,v,g,2)$ and $(2n,2v,2g,3)$, impose
$$
         2^G\mid a_{b-j}\qquad
                (1\le j\le G-l\ \text{or}\ G+1\le j\le2G).
$$
In either case these shifts avoid all six prime roots, including
after rescaling. At each one choose a new sufficiently large prime
$1\bmod 2^{G+1}$ and impose divisibility of $b-j$ by that prime.
Such primes exist by Dirichlet's theorem. Their size can avoid
all fixed nonzero determinants with the prime candidates and
all primes of the original modulus. The Chinese remainder
theorem leaves an admissible progression. Thus
$$
    P_{b-1}-P_{c-1}\equiv 2^{G-l} W_l(c)\pmod{2^G}.
$$
The prescribed valuations give entering levels $g$ and $2g$.
Dickson's conjecture for six forms would therefore give
infinitely many simultaneous strict returns at each such gap,
with levels
$$
                   (g,2,g+2),\qquad (2g,2,3,2g+3)
$$
and the joint odd pairing of Section 1. The finite examples
use their own entering levels.

## 4. Real errors at the two scales

On a further progression impose
$$
 \frac{\varphi(w)}w\le 2^{-4g}\qquad
    (c+l\le w\le b-1\quad\text{or}\quad
                     b+l\le w\le b+l+4g)
$$
for both choices of $(b,c,G,l)$. These affine shifts still
avoid the six roots. Use fresh finite sets of large primes
whose factors $1-1/p$ have product below $2^{-4g}$, possible
by divergence of the prime reciprocal sum. Impose divisibility
as in Section 3. This again preserves admissibility.

The tail at $b+l-1$ is $O(n2^{-4g})$. In the tail at $c+l-1$
the intermediate shifts have this same bound in total, while
the $l$ entries at $b$ through $b+l-1$ contribute
$2^{-G}W_l(b)$. Therefore
$$
 \Delta s_{l-1}=-2^{-G}W_l(b)+O(n2^{-4g}).
$$
For $n$ sufficiently large at each gap, $W_l(b)\asymp n$
with absolute constants. As $h$ increases, choosing sufficiently
large hits under Dickson gives outer normalized error magnitudes
$\asymp n4^{-g}$ and $\asymp n4^{-2g}$, respectively. The second
is smaller by a factor of order $4^g$ on the same example.
All unnormalized real differences are $o(n)$ if $n/g\to\infty$,
by (2). We lack any upper bound on how large $n$ must be to
meet the prime and divisibility conditions. These estimates alone
do not make the normalized errors tend to zero.

A [different construction](dilated-matching.md) uses a large
set of equal totients to produce both identities in (1)
without a prime-tuple conjecture. It uses a smooth-prime input
and does not establish a strict drop.
