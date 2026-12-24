# How many primes can be paired for a run of two-position midpoints?

Use $a_i=\varphi(i)/2$, $P_i=\sum_{j=3}^i2^{i-j}a_j$,
$A_m(i)=P_i\bmod 2^m$, $V_i=1+v_2(P_i)$ and
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$. Put
$$
  L=\ln X,\quad B=\ln L,\quad b=\sqrt{6B/\ln B},\qquad
  a=2B-b\left(\ln B-\ln\ln B+\tfrac12\ln(3/\pi)\right).
$$

## 1. Result

For **every** sufficiently large scale $X$ consider the primes
in $I=[2.41X,2.69X]$. Fix any integer $M\le X^{1/500}$, $M\ge1$.
Let $h$ be a positive integer with $h/b\to t\in[0,\infty)$.
One can match a proportion
$$
              2e^{-t}(1-2^{-e^t})+o(1)                       \tag{1}
$$
of the primes in disjoint pairs $p,p'$ with the following properties.
Write $e=p-1$, $f=p'-1$, $m=\min(V_e,V_f)$. We have
$M\mid p-p'$, $0<|p-p'|<X^{99/100}$ and $m=(2+o(1))B$.
Simultaneously for every $0\le j\le h$,
$$
 \begin{aligned}
 A_{m+j}(e+j)-A_{m+j}(f+j)&\equiv2^{m+j-1}\pmod{2^{m+j}},\\
 |s_{e+j}-s_{f+j}|&\le X\exp(-c\sqrt L)                       \tag{2}
 \end{aligned}
$$
with an absolute $c>0$. For each pair at $\gg X/L$ starting
depths $K\in[X,1.05X]$, the **same two positions**
$u=e-K,v=f-K$ have odd current pairing $a_u-a_v$ and the exact
midpoints at depths $K+j$ with coefficients $+1,-1$.
Indeed the [two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
supplies the starting depths and both positions remain legal,
with $W_{K+j}(u)=\sum_{l=1}^{K+j}2^{K+j-l}a_{u+l}$
reducing to $A_{m+j}(e+j)$, likewise for $v$.

In particular for $h=o(b)$, even with $h\to\infty$, the
matching covers **almost every prime**. At $h\sim b\ln2$
the proportion in (1) is $3/4$. This is the sharp limit under
the sufficient conditions of Section 2. Unrestricted matching
may do better. We use ordinary primes with no assumption on
$(p+1)/2$.

For $h=o(b)$, the same preselected matching gives a further
conclusion. At almost every starting depth $K$ in the indicated
interval it gives $\gg X/L^2$ disjoint pairs with odd current
pairing, at all their respective levels in (2). In fact it covers
all but $o(X/L^2)$ of the primes $p$ with $a_{p-1-K}$ odd, with
even partners at that depth.

The error bound in (2) exceeds $2^{m+j}$ by a growing factor.
To prove irrationality one would like an unbounded sequence
of such pairs with $|s_e-s_f|/2^m\to0$.

## 2. Matching in a given forward record

Use the [conditional law](prime-backward-law.md), with its
record $\mathcal F$, threshold $W$ and record approximation $W_*$.
Match only within the same record. Require $V_e\ne V_f$,
$m\le\lfloor3B\rfloor$ and
$$
                    m\le\min(W(p),W(p')).                    \tag{3}
$$
Then (2) holds at $j=0$ by the distinct first levels, and all
the real estimates and restrictions on the gap hold by the
definition of the record. At $j=1$ the new term
$a_p-a_{p'}=(p-p')/2$ is divisible by $2^{m+1}$ by the
recorded residue. At $2\le j\le h$ both new terms $a_{p-1+j}$
and $a_{p'-1+j}$ are divisible by $2^{m+j}$ by (3).
Thus the recurrence $P_i=2P_{i-1}+a_i$ propagates the midpoint.

Inside a record of size $n$ use the sufficient common cutoff
$w=\min(W_*,\lfloor3B\rfloor)$. Let $A$ count primes there with
$V_{p-1}\le w$, and $H$ be the largest multiplicity of one
level. At most $\min(n,2A)$ endpoints can be covered with this
cutoff. To approach that bound order the primes by $V_{p-1}$
and pair the lowest $l=\min(A,\lfloor n/2\rfloor)$ with the
highest $l$ in reverse order. Equal values in such a pair must
belong to a single level spanning the middle, costing at most
$H$ endpoints. Thus we cover $\min(n,2A)+O(H)$ endpoints.

By (2) of the conditional law, averaged over records with weight
proportional to $n$, we have
$$
       \mathbb E(H/n)=o(1),\qquad
       \mathbb E\left|A/n-F((W_*-a)/b)\right|=o(1),
       \quad F(x)=1-\exp(-e^x).
$$
Indeed each atom is bounded by twice the supremum difference
from the continuous law, and $(3B-a)/b\to\infty$. Set
$F(+\infty)=1$. Using the actual cutoffs in (3) instead
could only improve coverage by $o(1)$ in total proportion,
since $W-W_*=O(\ln B)=o(b)$ off a negligible set when finite.
More explicitly, every pair uses an endpoint with its own
$V_{p-1}\le W(p)$. The extra eligible endpoints in a record
are bounded by those in the interval $(W_*,W_*+O(\ln B)]$
plus the exceptions. The same conditional law and uniform
continuity of $F$ bound their total proportion by $o(1)$.

By (3) of the conditional law, $Z=\exp((W_*-a)/b)$ has limiting
survival probability $\exp(-(e^t-1)z)$ at every $z>0$.
Integrate the derivative of $\min(1,2(1-e^{-z}))$ to get
$$
 \lim\mathbb E\min(1,2F((W_*-a)/b))
      =2\int_0^{\ln2} e^{-z}\exp(-(e^t-1)z)\,dz
      =2e^{-t}(1-2^{-e^t}).
$$
This also holds for $t=0$, when $Z$ tends to infinity in
probability. Finally discard pairs involving primes with
$|V_{p-1}-a|>b\ln B$, losing only $o(1)$ in proportion by
tightness. This gives the claimed uniform range of $m$.

## 3. Odd pairing at almost every starting depth

Let $h=o(b)$. At a uniform starting depth $K$ a fixed endpoint
has probability $O(1/L)$ of an odd current entry. Indeed the
[parity classification](seven.md#1-prime-endpoints-with-even-current-entries)
requires a prime power or twice one here. For two different
endpoints, the probability both give odd entries is $o(1/L)$
uniformly, by the [two-shift bound](exceptional-depths.md#1-simultaneous-marks)
and the $O(\sqrt X L)$ higher powers. Thus unmatched endpoints
or pairs with both entries odd cost an expected $o(X/L^2)$
odd endpoints. By Markov's inequality the cost is $o(X/L^2)$
at almost every depth, decreasing the relative tolerance
sufficiently slowly.

We include a proof that there are $\gg X/L^2$ odd endpoints
at almost every depth, to account for both parities of $K$.
Write $k=K+1$, and take $d=1$ when $k$ is even and $d=2$ when
$k$ is odd. It suffices to count prime solutions
$$
           p=k+dr,\qquad p\in I,\quad r\equiv3\bmod4
$$
with $r$ also prime, since $a_r=a_{2r}$ is odd. For each choice
of $d$ take a fixed interval $J=[0.6X,2X]$ containing every
possible $r$. Write $\vartheta(n)=(\ln n)\mathbf1_{n\ {\rm prime}}$
and
$$
     T=\lfloor L^{3000}\rfloor,\qquad
     V(n)=\sum_{q\le T}\frac{\mu(q)}{\varphi(q)}c_q(n),
     \qquad c_q(n)=\sum_{a\bmod q}^{*}\exp(2\pi ian/q).
$$
The [finite Fourier approximation](translated-depths.md#a-finite-fourier-approximation)
gives, for $H=I,J$,
$$
 \sup_\alpha\left|\sum_{n\in H}(\vartheta(n)-V(n))
                                      e^{2\pi i\alpha n}\right|
                           \ll X L^{-1000}.
$$
Indeed its proof works for either endpoint comparable to $X$
with the same $T$, by subtraction. The constraint $3\bmod4$
is a linear combination of four frequency shifts and does not
affect the estimate. Each of $\vartheta,V$ on either interval
has squared norm $O(XL^2)$. For $V$ expand in reduced fractions.
The diagonal costs $O(X\sum_{q\le T}1/\varphi(q))=O(X\ln T)$,
and off-diagonal geometric sums cost $O(T^6)$ in total by
separation. Here the standard bound for the sum of reciprocal
totients also follows by expanding $q/\varphi(q)$ over divisors.

In the weighted count at $k$, replacing both $\vartheta$ factors
by $V$ therefore gives error $o(X)$ outside $o(X)$ integers $k$.
Indeed Parseval applied after each replacement bounds the sum
of squared errors by $O(X^3L^{-1998})$ using one supremum and
one squared norm. The dilation $r\mapsto dr$ preserves the
integrated squared norm.

For our parity choice both arguments of $V$ are odd. Hence on
these arguments only odd squarefree $q$ need be used, with
coefficient doubled for $q\le T/2$, by $c_{2q}(n)=-c_q(n)$.
Average each product over $r\equiv3\bmod4$ in $(I-k)/d$.
By the Chinese remainder theorem, at a prime dividing just one
modulus the mean vanishes. At an odd prime $\ell$ dividing
both, the mean of $c_\ell(k+dr)c_\ell(r)$ is $c_\ell(k)$,
by expanding $c_\ell(v)=\ell\mathbf1_{\ell\mid v}-1$.
Thus the main count is
$$
 \frac{|I|}{4d}\sum_{\substack{q\le T\\q\ {\rm odd}}}
   (1+\mathbf1_{q\le T/2})^2
     \frac{\mu(q)^2 c_q(k)}{\varphi(q)^2} + O(T^4).
$$
The error covers one incomplete period per pair of moduli,
using $|c_q|/\varphi(q)\le1$.

We may complete the sum with factor four throughout, with
error $o(1)$ inside the sum at almost every $k$. For squarefree
$q$, $|c_q(k)|\le(q,k)\le\sum_{l\mid q,\ l\mid k}l$ has mean
$O(2^{\omega(q)})$ over all positive $k\le 2X$, uniformly even
for $q>2X$. The series with terms
$\mu(q)^2 2^{\omega(q)}/\varphi(q)^2$ converges by its Euler
product. Its tail controls the mean absolute error. The
completed series without the factor four is
$$
    \prod_{\ell>2}\left(1+\frac{c_\ell(k)}{(\ell-1)^2}\right)
       \ge\prod_{\ell>2}\left(1-\frac1{(\ell-1)^2}\right)>0 .
$$
This proves the lower bound on the weighted count and hence
$\gg X/L^2$ odd endpoints at almost every $K$. Together with
the loss estimate it proves the assertion for the preselected
matching.
