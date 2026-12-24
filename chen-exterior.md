# Two exterior windows predicting every half-totient

There is a fixed set of just $O((\log Y)^2)$ indices up to
$Y$ on which to test Erdős #249. At each sufficiently large
$n$ one difference of two windows predicts $a_n=\varphi(n)/2$.
We omit both centers. **No exact query for this prediction is
a multiple of $n$.** The two signs are $+1,-1$ and admit odd
pairing. The predictions can be checked against one another
without supplying the true $a_n$.

The cost is the location of the windows, exponentially far out
in $n$. The bound counts distinct indices up to the largest
argument, not bit operations. There is no assertion of a strict
return at these two sites. In contrast with the
[prime lifts of strict returns](chen-prime-lifts.md) we use the
difference between the two omitted contributions to *retain*
the unknown coefficient. The final section explains the
nonvanishing problem.

## 1. The two sites

Use base two logarithms in this note. Put
$$
 S=\sum_{i\ge1}2^{-i}\varphi(i),\qquad
 T_i=\sum_{h\ge0}2^{-1-h}a_{i+h}\quad(i\ge3).
$$
At each sufficiently large integer $n$ put
$$
 j=\lfloor\sqrt{\log n}\rfloor,\qquad Q=Q_n=\text{odd part of }j!,
 \qquad H=\lceil4\log n\rceil .
$$
Choose any fixed rule $3\le z=z_n\le n/128$ with $z$ an
integer. One can simply take $z=3$ throughout. Define
$$
 \begin{aligned}
 V&=2^{\lfloor n/16\rfloor}
         \prod_{p\le z}p^{\lceil\log_p(2n)\rceil},\qquad N=Vn,\\
 \lambda&=V\prod_{p\le z,\ p\nmid n}(1-1/p),\\
 r&=\lceil\log(32QN)\rceil,\qquad D=r+H .
 \end{aligned}                                                  \tag{1}
$$
Products indexed by $p$ use primes. These data require knowing
which primes through $z$ divide $n$. In particular with $z=3$
only the residue of $n$ modulo six is used for those divisibilities.

Use the following **one** number modulo one, with the indicated
term left out before evaluation.
$$
 E_n=Q\sum_{\substack{0\le i<D\\i\ne r}}
             2^{-1-i}\big(a_{9N-r+i}-a_{8N-r+i}\big).           \tag{2}
$$
For an integer $b$ in $1\le b\le n/2$, require
$$
      \|E_n+\tau_n b\|\le n^{-3},\qquad
                 \tau_n=\frac{Q\lambda}{2^{r+1}} .             \tag{3}
$$
Here $\|\cdot\|$ denotes distance to an integer. There is at most
one candidate for large $n$. Record it as $b_n$, or report
failure if none exists.

Indeed $V/n\le\lambda\le V$, by bounding the product below
using every integer $2,\ldots,z$. Thus
$$
        \frac1{128n^2}<\tau_n\le\frac1{64n}.
$$
The whole candidate arc has length below $1/128$ and its
spacing exceeds twice the tolerance eventually. The test
is particularly simple in one respect. If $E_n$ has centered
representative in $[0,1/2)$, no $b$ can work for large $n$.

## 2. Rationality forces the correct prediction

For all $m\ge3$ we have
$$
 T_m\equiv 2^{m-2}(S-3/4)\pmod1,\qquad T_m\le(m+1)/2 .
$$
If $S$ is rational, $Q$ absorbs its fixed odd denominator part
eventually. Hence $Q(T_{9N-r}-T_{8N-r})$ is an integer.
Multiplicativity gives $a_{Vn}=\lambda a_n$. Since $6\mid N$,
$$
                 a_{9N}-a_{8N}=(9-8)a_N=\lambda a_n.           \tag{4}
$$
Restoring the missing term in (2) adds exactly $\tau_n a_n$.
The two positive remainders cost in total at most
$$
               Q(9N+D+1)2^{-D}\le n^{-4}
$$
for large $n$. Thus rationality forces $b_n=a_n$ eventually.
For $1\le b\le n/2$ the same argument shows that changing
$E_n$ by at most $n^{-3}/2$ preserves uniqueness and the
rational prediction.

## 3. The inputs and odd pairing

We have $D<n/4$ eventually. Indeed $\log Q=o(\log n)$, and
each factor in (1) besides the leading power of two is at
most $2n^2$. By the prime number theorem the product contributes
at most $(2/(128\ln 2)+o(1))n$ to the base two logarithm,
where $\ln$ denotes the natural logarithm. Also $\log N\ge n/16$
eventually.

In (2) for $t=i-r\ne0$ form $u=\prod_{p\le z}p^{v_p(|t|)}$.
For $c=8,9$ compute the entry by
$$
             a_{cN+t}=\varphi(u)a_{(cN+t)/u}.
$$
Indeed $|t|<n/4$ and every $p\le z$ occurs in $N$ to a
power exceeding $|t|$. Thus its valuation in $cN+t$ is exactly
its valuation in $t$. The small factor $\varphi(u)$ is obtained
directly from the specified powers, including $\varphi(1)=1$.
All exact half-totient queries are at arguments
$$
            y=(cN+t)/u,\qquad P^-(y)>z,\qquad y>2^{\lfloor n/16\rfloor},
$$
where $P^-$ denotes the least prime factor. No such argument can
be a multiple of $n$ since $n\mid cN$ and $0<|t|<n$.
Nor can it be the part of $n$ left after removing small primes,
by size. This exclusion of multiples is per prediction.

Form the set of all these exact query indices for all large
$n$. Its counting function is $O((\log Y)^2)$ since $y\le Y$
requires $n\le16\log Y+O(1)$ and there are $O(n)$ queries for
each $n$. Even the unstripped windows satisfy this count. For
$z=\lfloor n/128\rfloor$ every sufficiently large exact query
satisfies $P^-(y)>c_0\log y$ for an absolute $c_0>0$. This
choice uses more small-prime information in (1). The query
count excludes that elementary divisibility data and the
optional choice of physical positions.

The signs in (2) refer to two positions at distance $N$.
Choose $u_0$ prime $3\bmod4$ in $[5.4N,5.5N]$ such that
$a_{u_0-N}$ is even. There are $\gg N/\log N$ choices by the
[translated prime estimate](pair-split.md#4-obtaining-the-odd-pairing)
at this nonzero shift. At depth $K=9N-r-1-u_0$ the positions
$u_0,u_0-N$ reach the indicated starts. Both lie in
$[K+3,2K+2]$ with slack of order $N$ since
$K\in[3.5N-o(N),3.6N]$. Their half-totient difference is odd
and $Q$ is odd. The existence of these positions requires no
extra observations in (2).

## 4. Two multiplicativity checks suffice to identify the sequence

For $k\ge0$ let $p_k$ be the $k$th odd prime starting at
$p_0=3$. Set
$$
 p(n)=p_{v_2(v_2(n)+1)}.
$$
For each $n$ check just
$$
 b_{2n}=(1+\mathbf1_{2\mid n})b_n,\qquad
 b_{p(n)n}=(p(n)-1+\mathbf1_{p(n)\mid n})b_n .                  \tag{5}
$$
A missing prediction anywhere in the test counts as a failure.
All true half-totients satisfy (5).

**Rigidity.** If the predictions exist in the stated range
and (5) holds for every sufficiently large $n$, they equal
$a_n$ for every sufficiently large $n$. This implication
does not use rationality or the way the predictions were made.

To see this put $\rho_n=b_n/a_n$. Then $\rho_{2n}=\rho_n$
and $\rho_{p(n)n}=\rho_n$. Fix any odd prime $p=p_k$ and
any sufficiently large $n$. Choose $s\ge0$ such that
$v_2(v_2(n)+s+1)=k$, possible since integers of valuation $k$
are unbounded. Following doubling, the odd-prime check and
doubling in reverse gives
$$
              \rho_n=\rho_{2^sn}=\rho_{p2^sn}=\rho_{pn}.
$$
Thus $\rho$ is constant from some point on, by moving any
two indices to a common multiple. Its reduced denominator
divides both $a_{2^j}=2^{j-2}$ and $a_{3^j}=3^{j-1}$ for
large $j$. So it is a positive integer, and the bound at
$3^j$ puts it at most $3/2$. This forces $\rho=1$.

## 5. An equivalent criterion

In addition to (3) and (5) test
$$
      \left\|Q_n\sum_{i=0}^{H-1}2^{-1-i} b_{n+i}\right\|
                                      \le\frac1{16(j+1)}.       \tag{6}
$$
Every input $b$ here comes from its own (2). Each full test
therefore uses $O(\log n)$ two-position observations.
The three tests pass for all sufficiently large $n$ **if and
only if $S$ is rational**.

In the rational case we proved the predictions correct, and
the truncation error in (6) is $O(Q_n n^{-3})$. Conversely
if there are no late failures then Section 4 applies. Let
$e_n$ be the centered representative of $Q_n T_n$.
By (6) and the same error bound, $|e_n|\le1/(8(j+1))$
eventually. The integer ratio $Q_{n+1}/Q_n$ is at most $j+1$.
Hence
$$
             e_{n+1}=2(Q_{n+1}/Q_n)e_n
$$
as real numbers, since this holds modulo one and the right
side has absolute value at most $1/4$. A bounded sequence
growing in absolute value by a factor of at least two at
every step must vanish. Thus $Q_n T_n$ is integral at some
large $n$, giving rationality.

This is a reduction of the needed data. It does not prove
that any late test must fail. A simpler sufficient target
is a nonnegative centered representative in (2) at unbounded
$n$. This target does not involve decoding, (5) or (6).

## 6. An integer check

The [checker](experiments/adjacent/returns/exterior.py) evaluates
(2) for every $64\le n\le128$ with $z=3$. At these small
parameters $Q=1$. The asymptotic restriction $z\le n/128$ is
not needed for this calculation. The script checks the relevant
inequalities directly, including that the offsets have absolute
value less than $n$ and that the truncation bound is at most
$n^{-4}$. It uses 6834 distinct exact entries, all coprime to
six, between $9437183$ and $55037657113$. It also checks the
physical positions separately at five of the indices.

There were 30 nonnegative centered representatives. None of
the 65 tests admitted any candidate in (3). Even the closest
miss, at $n=126$, had distance at least $1312$ times the
tolerance. The rational prediction is eventual, so this finite
result gives no contradiction.
