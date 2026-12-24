# Simultaneous separation beyond a single tail

Write $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$,
$T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}$ and $S=\sum_{i\ge1}2^{-i}\varphi(i)$.
Then
$$
     2T_i-T_{i+1}=a_i,\qquad P_{i-1}+T_i=2^{i-2}(S-3/4).
$$
The point is to bound simultaneous repetitions of $T_i$ at two
nearby offsets. The intermediate block is a positive weighted sum
of totients. Its concentration can be bounded at much finer
resolution than that of an individual real tail, by recording
only the small factors of the block.

## 1. A statement at prime starts

Put $L=\ln X$, $B=\ln L$ and take any integers $R\to\infty$ with
$R\le B$. Define
$$
   y=X^{1/(1000R)},\qquad H=\lfloor(\log_2 y)/40\rfloor.
$$
At every sufficiently large integer scale $X$ we can partition
all but a vanishing fraction of the primes in $[2.45X,2.60X]$
into groups of $\lfloor y^{1/20}\rfloor$ primes. For each group
there is a common set $J\subseteq[0,H]\cap\mathbb Z$ missing
$O(H/R)$ offsets. Every two distinct primes $p,p'$ in the group
have integer predictions $d_h$ satisfying
$$
 \begin{split}
 |T_{p+h}-T_{p'+h}-d_h| &\le 2^{-2H} &&(0\le h\le H),\\
 |d_h| &\ge X/y &&(h\in J),\\
 2^H &\mid d_{h_*} &&(h_*=\min J).
 \end{split}                                                    \tag{1}
$$
In particular for each prime and each good offset all the partners
give **different** predictions, separated from each other by at
least $X/y$. The grouping and predictions use only $O(\log X)$
successive totients per prime.

If $S$ is rational with odd denominator part $q$, eventually every
prediction in (1) is exact, since $qT_i$ is then integral. At
each good offset it predicts the exact visible level
$$
             m_h=1+v_2(d_h)\le \log_2 X+O(1).
$$
Indeed $P_{p+h-1}-P_{p'+h-1}\equiv-d_h\pmod{2^{m_h}}$ by the
second identity above. The [translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/\ln X$ choices of $K\in[X,1.03X]$ with odd current
pairing at $p-1-K,p'-1-K$. These same two sites are legal at all
the depths $K+h$ used here. Failure of any predicted residue at
unbounded scales implies irrationality. Conversely exactness of
one real prediction forces rationality by the nonzero difference
of the two powers of two.

The predictions at different offsets are linked by the recurrence.
In particular they are not independent tests. We have not proved
a residue failure or excluded the repeated prime tails required
in [the one-tail argument](prime-collisions.md).

## 2. How many small factors need recording?

Let $v(n)$ be the part of $n$ supported on primes $\le y$, with
all exponents. For any fixed offset $0\le b\le H$ and prime start $p$
as above put
$$
          V=\operatorname{lcm}_{0\le j<R}v(p+b+j).
$$
Uniformly in $b$, the proportion of primes with $V>X^{1/2}$ is
$O(e^{-460R})$.

Here is a truncated positive moment proof. Put $\sigma=1/\ln y$
and let $J_\sigma$ be multiplicative with
$J_\sigma(l^k)=l^{k\sigma}-l^{(k-1)\sigma}$ at prime powers.
Then $\sum_{d\mid n}J_\sigma(d)=n^\sigma$. If $V>X^{1/2}$,
multiply prime factors of $V$ with multiplicity up to the first
product exceeding $X^{1/2}$. This product is at most
$X^{1/2}y\le X^{3/4}$, so
$$
              \sum_{d\mid V,\ d\le X^{3/4}}J_\sigma(d)
                         \ge X^{\sigma/2}=e^{500R}.
$$
For each prime power exactly dividing $d$, some one of the $R$
arguments is a multiple of that prime power. Thus at most
$R^{\omega(d)}$ classes modulo $d$ occur for $p$. Only unit
classes contribute since $p>d$. By
[Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
up to $3X$, using $d\le X^{3/4}$, and the prime number theorem,
the average of the left hand side is at most an absolute constant
times
$$
 \prod_{l\le y\ \mathrm{prime}}
     \left(1+R\frac{l}{l-1}\frac{l^\sigma-1}{l-l^\sigma}\right)
     \le e^{32R}.
$$
Indeed $l^\sigma-1\le 2\sigma\ln l$, $l-l^\sigma\ge l/4$
for large $X$, and $\sum_{l\le y}(\ln l)/l\le2\ln y$ over
primes follows by counting their multiples in $\lfloor y\rfloor!$.
This proves the proportion bound.

## 3. A common upper bound for positive blocks

At any integer start $n\in[2X,3X]$ suppose now that
$V=\operatorname{lcm}_{0\le j<R}v(n+j)\le X^{1/2}$. For
arbitrary fixed $c_j\ge0$, $\sum_{j<R}c_j=1$, and any interval
of length at most $20X/y$, we have
$$
  \#\left\{n:\ V\le X^{1/2},\quad
         \sum_{j<R}c_j a_{n+j}\text{ belongs to the interval}\right\}
          \le X y^{-1+o(1)}.                                    \tag{2}
$$
The bound is uniform in the weights and interval. Primality is
unnecessary here.

For each $V$ there are at most $R^{\omega(V)}$ possible classes
modulo $V$, as in Section 2. Each such class determines the list
$v(n+j)$ completely, since it is $\gcd(n+j,V)$ at the starts
under consideration. On this class
$$
     a_{n+j}=\frac{n+j}{2}\frac{\varphi(v(n+j))}{v(n+j)}
                         +O(XL/y).
$$
In fact at most $O(L)$ distinct prime factors were omitted and
each exceeds $y$. The weighted main term is linear in $n$ with
slope $\gg1/L$. To see this, for $v\le 4X$ use
$v/\varphi(v)\le\zeta(2)\sum_{d\mid v}1/d\ll L$.
Thus at most $O(1+XL^2/(yV))$ integers in this class can work.
Sum using
$$
 \sum_{V\le X^{1/2}}\frac{R^{\omega(V)}}V
      \le \prod_{l\le X^{1/2}\ \mathrm{prime}}
                 (1+R/(l-1))\le \exp(O(RB))=y^{o(1)}.
$$
For instance the sum of prime reciprocals up to $X$ is bounded
by $e\ln\zeta(1+1/L)=O(B)$. The term summed without $1/V$
costs at most $X^{1/2}y^{o(1)}$. This proves (2).

In particular fixing two intervals of lengths $X/y$ and two
offsets $0\le i<j<R$, at most $X y^{-1+o(1)}$ such starts have
$T_{n+i}$ and $T_{n+j}$ in those respective intervals. Indeed
$$
       T_{n+i}-2^{i-j}T_{n+j}
          =\sum_{k=i}^{j-1}2^{i-k-1}a_{n+k},                   \tag{3}
$$
whose weights sum to at least $1/2$. The same conclusion holds
for intervals of length $2X/y$ or for tails truncated with error
$O(X^{-3})$.

## 4. Extracting the groups

Use $\widehat T_i$ truncated after $\lceil4\log_2 X\rceil$ terms,
so the error is $O(X^{-3})$. At each offset $h\in[0,H]$ bin
all $\widehat T_{p+h}$ in intervals of length $X/y$. Call an
offset good for $p$ if its bin contains at most $Xy^{-3/10}$
primes. At most $O(y^{3/10})$ bins at each offset exceed that
cutoff.

Partition the offsets into successive blocks of $R$, allowing
a shorter last block. For each block with start $b$, Section 2
discards at most $O(e^{-460R})$ of the primes for that block.
Among the others, if two offsets in the block fail to be good,
there are $O(R^2y^{6/10})$ possible pairs of offsets and large
bins. Apply (3) with $n=p+b$ to bound their total number of
primes by $Xy^{-4/10+o(1)}$. As $\ln y\gg L/B$, these estimates
together imply that the average proportion of bad offsets is
$O(1/R)$. More precisely, the expected fraction of blocks with
more than one bad offset is $O(e^{-450R})$. Markov's inequality
therefore leaves all but $o(X/L)$ primes with $O(H/R)$ bad
offsets, using $H/R\to\infty$.

For each surviving prime $p$ record its set $J$ of good offsets
and put
$$
    z_{p,0}=\lfloor\widehat T_p\rfloor,\qquad
    z_{p,h+1}=2z_{p,h}-a_{p+h}.
$$
In addition record the fractional part of $\widehat T_p$ in
bins of width $2^{-4H}$ and the residue $z_{p,h_*}\bmod 2^H$.
The number of classes is at most $2^{6H+1}\ll y^{3/20}$.
For any two primes in a common class put
$d_h=z_{p,h}-z_{p',h}$. The first bound of (1) follows by
doubling the initial error at most $H$ times, and the indicated
divisibility holds by construction.

Within a class make two primes adjacent when at some good offset
their bins of width $X/y$ have indices differing by at most two.
The maximum degree is $O((H+1)Xy^{-3/10})$. At each offset a
neighboring bin which is too large cannot contain any member of
the class, since $J$ is common. Partition greedily into independent
sets of size $s=\lfloor y^{1/20}\rfloor$, stopping when fewer than
$s(1+\text{maximum degree})$ remain. In total the unused
primes number
$$
                  O((H+1)X y^{3/20+1/20-3/10})=o(X/L).
$$
The truncated values at good offsets in a group are at least
$2X/y$ apart, which implies the lower bound in (1). This
completes the construction.
