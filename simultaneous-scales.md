# Synchronized strict returns at arbitrarily many dilations

This extends [the paired dilation](paired-dilation.md).
Write $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$,
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$W_l(i)=\sum_{j=0}^{l-1}2^{l-1-j}a_{i+j}$.
Use a single pair of odd centers $n,v=n-60$. At scale $k$
the two starts $b,c$ are
$$
 (b,c)=
 \begin{cases}
 (2n,2v)&k=2,\\
 (k(n+1)-1,k(v+1)-1)&k\ne2.
 \end{cases}
$$
The signs are always $+1,-1$. The depth is always $D=k(K+1)-1$, with
the **same** $K$ for the whole list, and the positions are
$b-1-D,c-1-D$. Write $m_j=1+v_2(P_{b+j}-P_{c+j})$.
A return of length $l$ means $W_l(b)=W_l(c)$. This multiplies
both the prefix and real tail differences by $2^l$ from
offset $-1$ to $l-1$, preserving signed normalized error.

Assuming Dickson's conjecture one can take **any finite number
of scales**, including $1,2,3,4,8$, all with strict drops and
odd current pairing. The following table gives the prescribed
increments $a_{b+j}-a_{c+j}$ and all levels from offset $-1$.
Extra scales are sufficiently separated powers of two specified below.

| $k$ | Increments | Levels |
|---:|---|---|
| 1 | $30,-60$ | $60,2,62$ |
| 2 | $30,0,-120$ | $120,2,3,123$ |
| 3 | $90,-180$ | $4,2,6$ |
| 4 | $120,-240$ | $6,4,8$ |
| 8 | $240,-480$ | $6,5,8$ |
| $2^a>8$ | $30k,-60k$ | $a+q-1,a+2,a+q+1$ |

Here $q=k/k'$ for the preceding dyadic scale $k'$. At scale
four one also has a longer return at $4n+2,4v+2$ on the
**same two positions** by going back one depth. Its list
is $(0,120,-240)$ and the levels are $5,6,4,8$.

The extra dilations thus translate the start to put the last
increment at $k(n+1)$. This does not give a length-five return
starting at $4n$. Infinitude is conditional and does not imply
the needed real error bound for irrationality.

## 1. Certified examples

There are unconditional simultaneous hits at three scales with
their own entering levels. The [verifier](experiments/adjacent/returns/scales.py) factors the
needed predecessors, verifies primality by trial division or a
recursive certificate of full multiplicative order, and checks
levels, legality and odd pairing. Run `python3 -B experiments/adjacent/returns/scales.py`.

| $n$ | $K$ | Scales | Entering levels in order |
|---:|---:|---|---|
| 42313428751856687 | 18194774363253587 | $1,2,3$ | $3,4,4$ |
| 1562797385456687 | 672002875673807 | $1,2,4$ | $3,4,6$ |

Both have all the indicated strict drops. The second has the
longer return at $4n+2$ with its four displayed levels as well.

## 2. Prime construction

Take $n=432u-1$, $v=n-60$, and require the six primes
$$
       u,\quad 36u-5,\quad n,\quad v,\quad
       r=(2n+1)/125,\quad 25r-24 .
$$
Then $v+1=12(36u-5)$ and $2v+1=5(25r-24)$.
At large hits, $a_n-a_v=30$ and
$$
 a_{n+1}-a_{v+1}=72(u-1)-2(36u-6)=-60,\qquad
 a_{2n+1}=50(r-1)=a_{2v+1}.
$$
These give the first two rows by multiplicativity. Also
$a_{4n+2}=a_{4v+2}$, giving the extra zero increment at scale four.

For every $k\ge3$ in the list require both starts $b,c$ prime.
Since $k$ is supported on $2,3$, which divide both $n+1,v+1$,
the totients at the last slot simply multiply by $k$.
The first difference is $30k$ by primality. This gives all the
remaining increment lists. For entering levels we require two
further primes on the larger side,
$$
               F=(4n+1)/(3\pi),\qquad R=8n+3,                   \tag{1}
$$
where $\pi$ is a fixed sufficiently large prime $13\bmod16$.

Let $m\ge0$ be the number of extra scales. Choose $A\ge8$
divisible by $l-1$ for every odd prime $l\le100+10m$.
Use $2^A,2^{2A},\ldots,2^{mA}$ as the extra scales. First
impose odd $u$ with $864u=1\bmod125$, and choose $\pi$
larger than the small-prime cutoff and avoiding every nonzero
slope and determinant needed to keep all other candidates units
at the root of $4n+1$. Impose $4n+1=\pi\bmod\pi^2$.
The roots in coordinate $n+1$ are
$$
 0,60,\qquad 1/k,60+1/k\quad(\text{all scales, including }2),
         \qquad 3/4,5/8 .
$$
They are distinct. Here and below when $k=2$ the roots $1/2$
and $60+1/2$ come from the two central prime quotients.

At two every candidate is odd. At three take $u$ a unit, so
$36u-5$ is a unit, $r=1\bmod3$ and $25r-24$ is a unit.
The numerator $4n+1=1728u-3$ has valuation exactly one at
three. All other tests at three follow from $n+1,v+1=0\bmod3$.
At five we have $n=v=2\bmod5$. Both prime quotients at
$n+1,v+1$ are units and $r$ can be any unit modulo five.
The extra powers of two equal one modulo five. The remaining
base tests are units directly. At $7,11,13$ take respectively
$n=2,9,2$ modulo those primes. These give units on all base
candidates by substitution. At every remaining prime through
$100+10m$, the extra powers equal one, so only the fourteen
base candidates have to be tested. At larger primes away from
the prescribed modulus there are fewer candidates than residues.
This proves admissibility.

## 3. Forcing the entering levels

For a pair $b,c$ and a precision $H$ we use
$$
 P_{b-1}-P_{c-1}\equiv
   \sum_{j=1}^H 2^{j-1}(a_{b-j}-a_{c-j})\pmod{2^H}.             \tag{2}
$$
Terms without a common root with a prime candidate can all be
made zero individually modulo $2^H$. For each such affine argument
impose divisibility by a fresh prime $l=1\bmod2^{H+1}$, avoiding
the old moduli, slopes and nonzero determinants. Existence
follows from Dirichlet's theorem. The Chinese remainder theorem
lets us do this for every scale at once, preserving admissibility.

For scales one and two use the prescription of
[the paired construction](paired-dilation.md#3-forcing-both-strict-drops-and-endpoints).
With $G=b-c$ and length $l$, prescribe vanishing modulo $2^G$
at $b-j$ for $1\le j\le G-l$ and $G+1\le j\le2G$.
The roots in $n+1$ are $1+j$ at scale one and $1+j/2$ at
scale two. The given ranges avoid every root above.
Thus the entering difference modulo $2^G$ is
$2^{G-l}W_l(c)$. Now $W_2(n)=504u-74$ has valuation one,
and $W_3(2n)=2W_2(n)+2a_{2n+1}$ has valuation two since
$4\mid a_{2n+1}$. This forces the stated entering levels.

For $k\ge3$ take $H$ equal to the claimed entering level in
the table. The roots for (2) are $(j+1)/k$ and $60+(j+1)/k$.
The only exceptions to individual vanishing are as follows.

* At $k=3$, the terms with $j=2$ are $3n,3v$, giving
  $2\cdot2\cdot30=120$ after weighting. This has valuation three.
* At $k=4$, the terms with $j=1$ have equal totients.
  For $j=2$ the larger argument is $4n+1=3\pi F$.
  The smaller argument can be forced to vanish since the
  corresponding root $60+3/4$ is absent. As $4n+1=13\bmod16$
  we have $F=11\bmod16$ and $a_{4n+1}=(\pi-1)(F-1)=24\bmod32$.
  The terms with $j=3$ are $4n,4v$. In total the entering
  difference is $2\cdot24+4\cdot2\cdot30=32\bmod64$.
* At $k=8$, $j=1$ gives $120$ since the arguments are twice
  the scale-four primes. At $j=3$ the arguments are four times
  the equal-totient centers $2n+1,2v+1$, so cancel. For $j=4$
  the larger argument is $R$ and the smaller one can be forced
  to vanish. As $R=11\bmod16$, $a_R=5\bmod8$.
  At $j=5$ the larger argument is $2(4n+1)$ and its weighted
  contribution vanishes modulo $64$ by the previous calculation.
  Force the smaller one to vanish. Thus the entering difference
  is $120+8\cdot5=32\bmod64$.
* At an extra scale $k=2^a$, every earlier dyadic scale divides
  $k$. The first exceptional index is $j=q-1$ from the preceding
  scale $k'$. The arguments are $q$ times its two odd primes.
  Their weighted difference has valuation
  $q-2+v_2(\varphi(q))+v_2(30k')=q+a-2=H-1$.
  All other possible coincidences are at $j+1\ge 2q$.
  For those from earlier dyadic scales the same formula with
  $q$ replaced by $k/k''$ gives valuation at least $H$, with
  exact cancellation for the equal-totient scale. The root
  $1/3$ cannot occur. The two roots in (1) have $j+1$ at
  least $5k/8$, larger than $H+1$ since $k'\ge8$, $a\ge8$.

This proves every entering valuation. Applying the prefix
recurrence gives the full level lists. The zero increment
immediately before scale four divides its entering difference
by two when stepping backwards one place.

## 4. Synchronizing the odd pairing

We can realize the indicated depth relation under the same
qualitative prime-tuple conjecture, adding some prime conditions.
Let $h=3(v-2)/5+\beta$, where $\beta$ is a fixed integer to be
chosen and $K=v-1-h$. This is integral as $v=2\bmod5$.
Except at scale two the smaller position is
$h_k=k(h+1)-1$ and the larger one $h_k+60k$.
At scale two they are $2h,2(h+60)$.

For each $k\ne2$ require $h_k$ prime, including $h_1=h$.
At all primes in the previous moduli and at all primes through
$100+10m$ first fix a progression with all old candidates
units. Require $h=-1$ locally at each of these primes and
$h=3\bmod4$. This can be done by choosing $\beta$ by CRT,
fixing $v$ modulo $25$ at five and modulo four at two.
The added prime candidates are now units at all these primes.

For each $k\ne2$ take a fresh large prime $l=1\bmod4$.
Choose a local class of $n$ preserving all old units and
set $h=k^{-1}-1-60\bmod l$ by the choice of $\beta$.
This makes $l\mid h_k+60k$. It keeps every $h_j$ a unit by
avoiding the prime divisors of the nonzero integers
$j-60jk-k$ for all the finitely many $j$. Choose $\beta$
in the resulting progression outside the finite list making
any added form proportional to an old one. The new forms have
distinct roots from one another. At every remaining prime the
slopes are units and there are fewer candidates than residues.
Thus the entire fixed system is admissible.

Dickson's conjecture would now give arbitrarily large simultaneous
prime values. All $h_k$ are $3\bmod4$, giving odd half-totient,
and each larger position has even half-totient. Doubling the
positions at scale two preserves the desired parities. Since
$h/v\to3/5$ and $K/v\to2/5$,
the positions are legal at all indicated depths for large hits.
This completes the conditional construction.

## 5. The real tail at every scale

A further choice of congruences in the conditional construction
gives, simultaneously and with absolute constants,
$$
    s_{k(n+1)}-s_{k(v+1)}
       =-2^{-59k}\varphi(k)\frac{n-1}{2}
          +O\big(kn\,2^{-59k-k/4}\big).                         \tag{3}
$$
The difference is negative with magnitude $\asymp kn2^{-59k}$
even at the small scales. These are the ending tails for every
listed return, including the longer one at scale four. The
common magnitude of the two outer normalized errors at a given
scale is consequently $\asymp kn2^{-59k-m_{l-1}}$.

To arrange this, insert a step **after Section 3 and before
Section 4**. In each pair of windows
$$
                 k(n+1)+j,\qquad k(v+1)+j,
                    \qquad 1\le j\le120k,
$$
require $\varphi(w)/w\le2^{-120k}$ at every listed argument
$w$ whose root differs from every prime root of Section 2.
Each such argument can be assigned its own fresh finite set
of primes with product of $1-1/p$ less than $2^{-120k}$, by
divergence of the sum of reciprocal primes. Exclude primes
dividing earlier moduli, slopes or the nonzero determinants
with prime candidates. Impose $w=0$ at the assigned primes
by CRT. This preserves all previous conditions. Even if two
prescribed shifts share a root, their disjoint prime sets
are compatible. Section 4 can now use the enlarged modulus,
so all its extra prime candidates are units there as well.

Use $n+1$ as coordinate again. In the larger window all
roots are negative. In the smaller window a root is $60-j/k$,
which cannot coincide with a candidate root at least $60$.
Among all remaining candidate roots, the largest is one,
and the next largest is $3/4$. Thus the first unavoidable
entry is $kn$ at $j=59k$ in the smaller window. Its
half-totient is exactly $\varphi(k)(n-1)/2$, since $n$ is
prime and $(k,n)=1$. Every later exceptional term has
$j\ge59k+k/4$. Their total contribution is
$O(kn2^{-59k-k/4})$ by geometric summation. The prescribed
terms and both window remainders cost only $O(kn2^{-120k})$.
This proves (3). For the sign and lower bound, keep just
the $kn$ term in the smaller tail and use the bound on the
entire larger tail, together with $\varphi(k)\ge k/2$ on
these scales.

Taking successively larger extra scales under the conjecture
therefore makes the leading term in (3) asymptotically exact.
The normalized errors can shrink very rapidly relative to the
first scale. This does not bound $n$ in terms of $k$, so their
absolute magnitudes need not tend to zero.
