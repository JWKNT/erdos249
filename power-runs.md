# Exact midpoint runs from one prime

Write $a_n=\varphi(n)/2$ for $n\ge3$ and put
$$
 s_n=\sum_{j\ge1}2^{-j}a_{n+j},\qquad
 A_b(n)=\sum_{j=0}^{b-1}2^j a_{n-j}\pmod{2^b}.
$$
Fix $0<\eta<1$. For large $X$ put $\ell=\log_2 X$ and take any
integer $h$ with
$$
 2\le h\le \frac{\sqrt{\eta\ell}}{1000},\qquad
 d=\left\lfloor\frac{\eta\ell}{1000h}\right\rfloor,\quad
 r=\left\lfloor\frac{d}{10h}\right\rfloor,\quad
 P=\prod_{q\le(\eta/8)\ln X}q
$$
where the product is over primes.

**Theorem.** At every sufficiently large $X$ there are an endpoint
$e$ and a precision $d/5\le m\le d$ with the following property.
There is a set of partners $f$, each satisfying
$$
 e,f\in[2.5X,2.55X],\qquad 0<f-e\le X^\eta,\qquad P\mid f-e.
$$
For each partner and every $0\le i<h$,
$$
 \begin{aligned}
 A_{m+i}(e+i)-A_{m+i}(f+i)&=2^{m+i-1}\pmod{2^{m+i}},\\
 |s_{e+i}-s_{f+i}|&\le X2^{-r}.
 \end{aligned}                                                   \tag{1}
$$
At $\gg X/\ln X$ starting depths $K\in[X,1.04X]$, the position
$e-K$ is prime $3\bmod4$ and at least $2^{d/4}$ partners have
$a_{f-K}$ even. For each such partner the same two positions
with coefficients $+1,-1$ give odd current pairing and the exact
midpoints in (1) at the consecutive depths $K+i$.

The precision is of order $(\log X)/h$ and the real error is at
most $X^{1-c\eta/h^2}$ for an absolute $c>0$. In particular both
exponents improve on [valuation words](valuation-words.md) over
its range $2\le h\le(\ln\ln X)/100$. Here an entire run uses
the neighboring shifts of one prime. Its half-totient
$(p-1)/2$ distinguishes many residues even among centers with
identical low bits and close real tails. The estimate on the
tails is still much larger than $2^m$, so the theorem does not
settle irrationality.

## 1. A prime with highly divisible neighbors

We have $d\ge1000h$ and $d\ge\sqrt{\eta\ell}-1$. Put $b=d+h$.
We will construct an odd modulus $Q\le 2^{9hd}$ coprime to $P$,
and a reduced class modulo $Q$ containing
$\gg X/(Q\ln X)$ primes $p\in[2.51X,2.54X]$, such that
$$
                   2^b\mid a_{p+j}\qquad(0<|j|<h).              \tag{2}
$$

Use the smooth prime average $\mathcal P_X$ from
[prime transfer](prime-transfer.md) with a fixed nonnegative
nonzero weight $w$ supported inside $(2.51,2.54)$. For primes $q$
put
$$
 B_q=\sum_{\substack{f\le X^{1/100}\\q\mid f}}
              \sum_{\chi\bmod f}^{*}|\mathcal P_X\chi|.
$$
The star denotes primitive characters. By
[estimate (1) there](prime-transfer.md#1-a-summable-estimate-for-primitive-twists),
$\sum_q B_q\ll\ln X$, since each conductor has $O(\ln X)$
distinct prime factors.

As in [the gap-two construction](gap-two-labels.md#1-choosing-auxiliary-primes-with-small-total-character-sums),
choose distinct primes $q_j$ for $0<|j|<h$ with
$$
   2^{4d}<q_j\le2^{4d+1},\qquad q_j\equiv1\bmod 2^{b+1},
                   \qquad B_{q_j}\le2^{-d}.
$$
Indeed [Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
applies at $x=2^{4d}$ with interval length $x$ and modulus
$2^{b+1}$. The quotient $x/\varphi(2^{b+1})=2^{3d-h}$ exceeds
$x^{17/30+1/10}$. Higher prime powers contribute only
$O(d^2 2^{2d})$ to the weighted count. Thus there are
$\gg 2^{3d-h}/d$ candidates, of which at most $O(2^d\ln X)$
fail the character bound. This leaves more than $2h$ choices.

Put $Q=\prod_{0<|j|<h}q_j$. This is coprime to $P$ since
$2^{4d}\gg\ln X$, and
$$
 Q\le 2^{9hd}\le X^{9\eta/1000}\le X^{1/100}.
$$
Specify $p\equiv-j\bmod q_j$ for every $j$ in the product.
This gives one reduced class $a\bmod Q$. Each $q_j$ divides
$p+j$, so $q_j-1$ divides $\varphi(p+j)$ even if $q_j^2$
divides $p+j$. This proves (2).

Expand $\varphi(Q)1_{p\equiv a\bmod Q}$ in characters modulo
$Q$. Each coefficient has absolute value one. Every character
has the same values on our primes as its primitive character,
and each primitive character has at most one lift to modulus $Q$.
Every nonprincipal conductor is divisible by some $q_j$, so the
total contribution of the nonprincipal terms to the average is
$O(h2^{-d})=o(1)$. The principal term tends to $\int w>0$ by the
prime number theorem. Since each prime has weight $O(\ln X/X)$
before multiplying by the class indicator, this gives the claimed
lower bound on the number of primes.

## 2. Counting the different residues left in one class

Take $k=\lfloor d/4\rfloor$. Classify these primes by the following
data.

* Their interval in a partition into intervals of length at most
  $X^\eta$ using $O(X^{1-\eta})$ intervals, and their residue modulo $P$.
* The two residues $A_k(p-1)$ and $p\bmod 2^{k+1}$.
* The integers $\lfloor s_{p+j}/(X2^{-r})\rfloor$ at
  $-h\le j\le h-1$.

As $0<s_n\le(n+2)/2<2X$ in this range, the number of classes is
$$
           O\left(X^{1-\eta} P\,2^{2k+1+2h(r+1)}\right).
$$
In each class, fixing $p\bmod 2^d$ as well restricts $p$ to
one progression of modulus $PQ2^{d-1}$, since $P$ contains
two exactly once. The prime number theorem gives
$P=X^{\eta/8+o(1)}$, so $PQ2^d=o(X^\eta)$. Hence each such
progression supplies at most $O(X^\eta/(PQ2^d))$ integers
in the recorded interval.

Let $N$ be the largest number of distinct residues modulo $2^d$
in one class. Comparing the product of these bounds with the
prime count from Section 1 gives
$$
          N\gg \frac{2^{d-2k-2h(r+1)}}{\ln X}
                  \ \ge\ 2^{0.28d}
$$
for all sufficiently large $X$.
Indeed $2hr\le d/5$, $2h\le d/500$ and $\ln\ln X=o(d)$.
In a maximizing class keep one prime per such residue and take
the least as $p$.

## 3. A forward or backward run

For each other retained prime $p'>p$ put
$$
 C_j=A_b(p+j)-A_b(p'+j)\pmod{2^b},\qquad
 \lambda_j=\max\{0\le t\le b: C_j\equiv0\bmod 2^t\}.
$$
Thus $\lambda_j=b$ for the zero residue.
The recurrence for these residues is
$$
       C_j=2C_{j-1}+a_{p+j}-a_{p'+j}\pmod{2^b}.
$$
Our matching data give $\lambda_{-1}\ge k$ and
$$
      k\le v=v_2((p-p')/2)\le d-2.
$$
At $j=0$ the new term is exactly $(p-p')/2$. Thus
$\lambda_0\ge k$, and either $\lambda_0\le v$ or
$\lambda_{-1}=v-1$. The latter equality follows because a sum
can be divisible by $2^{v+1}$ only if its two summands have
equal valuation when one has valuation $v$.

At each $0<|j|<h$, (2) gives
$\lambda_j=\min(\lambda_{j-1}+1,b)$.

* If $\lambda_0\le v$, put $u=0$ and $m=\lambda_0+1$.
  The next $h-1$ steps give $\lambda_i=m+i-1$ for $0\le i<h$,
  since $\lambda_0+h-1<b$.
* Otherwise $\lambda_{-1}=v-1<b$. Going backward from $-1$
  through $-h$ loses exactly one bit per step. In fact
  $\lambda_j<b$ implies $\lambda_{j-1}=\lambda_j-1$ at each
  such step. Hence $\lambda_{-h}=v-h\ge k-h+1$.
  Put $u=-h$ and $m=\lambda_{-h}+1$. We again have
  $\lambda_{u+i}=m+i-1$ for $0\le i<h$.

In both cases $d/5\le k-h+2\le m\le d$. Set $e=p+u$ and
$f=p'+u$. Reducing $C_{u+i}$ modulo $2^{m+i}$ gives exactly
the midpoint. The recorded real bins give the second part of
(1), and the first classification data give the gap and its
divisibility. Among at most $2d$ choices for $(u,m)$, retain
one occurring for at least $2^{0.27d}$ partners. This fixes
$e$ and $m$ simultaneously for all of them.

## 4. One prime position and many even partners

For each retained partner the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/\ln X$ integers $K\in[X,1.04X]$ with $e-K$ prime
$3\bmod4$ and $a_{f-K}$ even, uniformly in the nonzero gap.
The prime number theorem bounds the number of $K$ with that
prime condition alone by $O(X/\ln X)$. Summing over the
partners, $\gg X/\ln X$ depths therefore have the
prime condition and at least $2^{d/4}$ even partners. Indeed
the contribution from smaller lists is $O(2^{d/4}X/\ln X)$,
negligible compared to the total.

For these depths the positions $e-K,f-K$ lie in
$[K+i+3,2(K+i)+2]$ for every $0\le i<h$. With
$W_D(n)=\sum_{j=1}^D 2^{D-j}a_{n+j}$, the last $m+i$ terms
of $W_{K+i}(e-K)$ reduce to $A_{m+i}(e+i)$ modulo $2^{m+i}$,
and likewise for $f$. The current pairing is odd since the
half-totient at a prime $3\bmod4$ is odd. This proves the theorem.
