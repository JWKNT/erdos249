# Trading coefficient height for dyadic precision on two positions

Let $S=\sum_{n\ge1}\varphi(n)2^{-n}$,
$a_n=\varphi(n)/2$, $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and
$A_m(n)=\sum_{j=0}^{m-1}2^j a_{n-j}\bmod 2^m$.
Use endpoints in $[2.4X,2.7X]$. The test at precision $m$ asks
for two endpoints $i<t$ and coprime positive integers $A,B$
with a starting parameter $h\ge0$ such that
$$
    A A_m(t)-B A_m(i)=2^{m-1}\pmod{2^m},\qquad
                |A s_t-B s_i|\le \epsilon 2^h,\qquad m>h.              \tag{1}
$$
At least one coefficient is odd. Choose that endpoint for the
prime position. By [the two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
there are $\gg X/\ln X$ depths $K\in[X,1.05X]$ at which the
chosen position is prime $3\bmod4$ and the other has even
half-totient. Thus the current pairing is odd and the labels
are exactly the weighted columns modulo $2^m$ when $m\le X$.

Put $\ell=\lceil\log_2 X\rceil$. The following tests, each
required at unbounded integer scales, are equivalent to
irrationality.

* With $h=0$, $X^{-1}\le\epsilon=o(1)$ and any prescribed
  $1\le M\le\ell$, use $1\le m\le M$ and height
  $$
                   \max(A,B)\ll X^2/(2^M\epsilon).
  $$
  The anchor $t$ may be **any** prime $3\bmod4$ in
  $[2.55X,2.6X]$, and $a_i$ is even. This includes the
  [one-bit height](two-heights.md) and costs $O(X/\epsilon)$
  at $M=\ell$. The error bound here is **absolute** $\epsilon$,
  even if the successful precision is larger than one.
* Fix $0<\alpha<1$. With $h=\lfloor c_\alpha\sqrt{\ln\ln X}\rfloor$
  and $\epsilon=2^{-h/2}$ one can use
  $$
        h<m\le\ell+(\ln X)^\alpha,\qquad
                     \max(A,B)\ll X2^{-h/2}.                   \tag{2}
  $$
  The same statement with $h=\lfloor c_\alpha\sqrt{\ln X}\rfloor$
  holds if the upper precision is increased to $\ell+X^\alpha$.

These results target the **exact** midpoint with weighted tails.
For comparison, the [two unit coefficients](unit-pairs.md)
give an approximate midpoint at a shorter precision.
The proof below uses each available bit to rule out a small,
nonzero integer in a backward recurrence.

## 1. A list of test indices

Let $N=\lceil2.5X\rceil$, and take $2.55X\le t\le2.6X$.
For $h\ge0$ suppose
$$
       A_{h+1}(t)=2^h\bmod 2^{h+1}.
$$
Use a nonempty list of tested indices $i$ in $[N,t)$ with
$A_{h+1}(i)=0\bmod 2^{h+1}$. Require consecutive gaps, including
those from $N$ and to $t$, at most $J$, with $J=o(X)$.
For $h<M\le X$, set
$$
  E=2^h\epsilon,\qquad Q=\lceil16X/E\rceil,\qquad
  T=\left\lceil 2^{10} Q\max(1,X2^{2J-M})\right\rceil.          \tag{3}
$$
Use only the ranges $X^{-1}\le\epsilon=o(1)$, $h=O(\sqrt{\ln X})$.

Suppose (1) fails for this anchor and the entire list, for
$h<m\le M$ and $\max(A,B)\le T$. For every tested $i$,
[Dirichlet approximation and Bézout](two-heights.md#1-a-two-coordinate-alternative)
give coprime positive $u_i,v_i\le Q$ with
$$
    u_i\text{ even},\quad v_i\text{ odd},\qquad
                   |u_i s_t-v_i s_i|\le8X/T .                 \tag{4}
$$
Indeed the alternative with an odd coefficient on $s_t$ and
error at most $E/2$ would solve (1) at $m=h+1$. That proof
applies even when $E>1$ since the initial error $8X/T$
is $O(E)\le X^{o(1)}$ and both tails are
$\gg\sqrt X$ by $\varphi(n)\gg\sqrt n$, so neither initial
coefficient can vanish. The Bézout step retains its bound
$2X/Q+16X/T<E/2$.

The same small approximants necessarily satisfy
$$
                u_i A_M(t)=v_i A_M(i)\pmod {2^M}.              \tag{5}
$$
Otherwise the first differing bit gives exactly the midpoint
at some $h<m\le M$ since both labels vanish modulo $2^h$.
The error in (4) is below $E$. In this alternative the odd
coefficient $v_i$ puts the prime current position at $i-K$.

## 2. A determinant divisible by the full modulus

Let $i_0=t-j$ be the last tested index, $1\le j\le J$, and put
$$
 R=2^j s_{i_0}-s_t=\sum_{k=1}^j2^{j-k}a_{i_0+k},\qquad
 D=2^j u_{i_0}-v_{i_0},\qquad H_t=v_{i_0}R.
$$
Then $D$ is odd, $|D|\le 2^{J+1}Q$, and
$|D s_t-H_t|\le2^j8X/T$ by (4). In particular $D>0$, since
$R\gg 2^j\sqrt X$. The label recurrence and (5) give
$$
   H_t+D A_M(t)\equiv
    2^j(u_{i_0} A_M(t)-v_{i_0}A_M(i_0))\equiv0\pmod {2^M}.
$$
For all preceding indices down to $N$ define rational coordinates
$H_i=(H_{i+1}+D a_{i+1})/2$. Thus
$$
             D s_i-H_i=2^{i-t}(D s_t-H_t).
$$

We claim at **every** tested $i$ that $H_i$ is an integer
and $H_i+D A_M(i)\equiv0\bmod 2^M$. Suppose these hold at
the next larger tested index $i+l$ or at $t=i+l$. Then
$$
      2^l H_i\in\mathbb Z,\qquad
            2^l(H_i+D A_M(i))\equiv0\bmod 2^M,
$$
by iterating the recurrences. Hence by (5)
$$
                   2^l(v_iH_i-u_iH_t)\in 2^M\mathbb Z .
$$
On the other hand, by (3) and (4),
$$
 \begin{aligned}
 |v_i H_i-u_i H_t|
 &\le |D|\cdot 8X/T+(v_i+u_i)2^J8X/T\\
 &\le 32\cdot2^J Q X/T <2^{M-J}.
 \end{aligned}
$$
As $l\le J$ the difference vanishes. Odd $v_i$ forces $H_i$
integral since its denominator divides $2^l$. Finally
$$
   v_i(H_i+D A_M(i))\equiv u_i(H_t+D A_M(t))\equiv0\bmod2^M,
$$
which restores the full precision without a cumulative loss.
This proves the claim.

In particular $2^J H_N$ is integral. Since
$s_N-2^{N-1}S$ is integral, there is a rational $R_X$ of
denominator dividing $2^{N-1+J}D$ with
$$
           |S-R_X|\ll 2^{-t+J}X/T.
$$
If some eligible anchor and list fail at every sufficiently
large integer scale, choose one at each such scale. Consecutive
approximants have least common denominator at most
$2^{2.5X+o(X)}$, since $J=o(X)$, $\ln D=o(X)$ and the
powers of two are shared. Their errors are at most
$2^{-2.55X+o(X)}$, forcing equality. Hence $S$ is rational.
This proves the required simultaneous success at unbounded scales
under irrationality, provided eligible lists exist.

Conversely, for rational $S$ with odd denominator part $q$,
$qA_m(i)\equiv-q s_i\bmod2^m$ at the indicated endpoints
by [the tail identity](prescribed-pair.md#1-the-digit-at-a-position).
Thus (1) implies $q\epsilon\ge2^{m-1-h}\ge1$, impossible at large scales.

## 3. Producing the indices by multiplicativity

For $h=0$, take $t$ to be any of the stated primes and test
every multiple of four in $[N,t)$. This gives $J=4$ and the
first bound from (3).

For the two other tests take $h$ as in the statements, choosing
$c_\alpha>0$ small enough. By [the construction of matched chains](matched-chain.md)
at $d\ge h+1$, there is a prime $p\equiv3\bmod4$ with
$2^{j+1}\mid a_{p+j}$ for $1\le j\le h$. Here use
$[2.56X,2.58X]$ as the prime interval instead, which is allowed
by [the prime-center estimate](prime-center.md) with parameter
$d\asymp\sqrt{\ln X}$ and the same shifts and exponents.
Then $t=p+h$ has $A_{h+1}(t)=2^h$.

For $0\le j\le h$ take distinct primes $r_j\equiv1\bmod 2^{h+2}$
of size at most $2^{4(h+2)}$. For example,
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
on the upper dyadic half of this range gives more than $h+1$
choices, since $3/4>17/30$ and higher prime powers are negligible.
Test all $i\in[N,t)$ with $i\equiv j\bmod r_j$ for every $j$.
Then $2^{h+1}\mid a_{i-j}$ for every $0\le j\le h$ by the
prime-power formula. The Chinese remainder theorem gives gaps
at most $J=\prod_j r_j\le 2^{4(h+1)(h+2)}$.
Taking $c_\alpha$ small makes $2J$ at most $(\ln X)^\alpha$
or $X^\alpha$, respectively. Use $M=\ell+2J$ in (3) to get
$T\ll X/(2^h\epsilon)$, as claimed.
