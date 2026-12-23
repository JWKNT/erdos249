# Prescribing the pairing and early shifts at the quadratic modulus

Put $a_n=\varphi(n)/2$,
$F_j(y)=\sum_n y_n a_{n+j}$ and
$$
    M=2^{\lfloor2\log_2 K\rfloor},\qquad
    W(n)=\sum_{j=1}^K 2^{K-j}a_{n+j},\qquad
    W_K(y)=\sum_n y_n W(n).
$$
We use the original interval $I_K=[K+3,2K+2]\cap\mathbb Z$.

**Theorem.** Fix $0<c<(\ln2)/2$. Choose any integer function
$$
       1\le d=d(K)\le\exp\left(c\frac{\ln\ln K}{\ln\ln\ln K}\right)
$$
at large $K$. Irrationality of $S=\sum_{n\ge1}\varphi(n)/2^n$
is equivalent to the existence at unbounded $K$ of ternary
vectors on $I_K$ satisfying
$$
     F_0(y)=1,\qquad F_1(y)=\cdots=F_d(y)=0,\qquad
     W_K(y)\equiv M/2\pmod M,                              \tag{1}
$$
with support at most $B(d)$, for a function satisfying
$$
          \ln B(d)\le(4/\ln2+o(1))\ln d\,\ln\ln d.
$$
In particular a bounded number of terms suffices for each
fixed $d$, and at the top of the range the number of terms
is at most $(\ln K)^{4c/\ln 2+o(1)}$. At the successful depths
one can prescribe **every** list of integer targets of magnitude
at most $K$ in place of the first $d+1$ values in (1), with a
separate vector for each list.

[Small exact searches](experiments/unit_halfway/README.md) give
the minimum number of terms with the unit pairing at 22 choices
of depth and number of cancellations.

Without the last congruence the [sparse interpolation theorem](sparse-interpolation.md)
is unconditional. For just an odd pairing and the congruence,
the [thirteen-column criterion](thirteen.md) has a much smaller
explicit support bound.

## 1. A common choice of depth

Assume irrationality. By [the two-position approximation](halfway.md#2-two-positions-within-42k-of-the-target)
there are unbounded integers $X$ such that for **every** integer
$K\in[X,1.01X]$ two distinct positions in $I_K$, with signs
$+1,-1$, have weighted sum within $4.2K$ of $M/2$ modulo $M$.
We use only this part of that result and impose no parity
condition on the two positions. Denote the two-term vector
by $y^0$.

We need the optional shift in
[Section 2 of sparse interpolation](sparse-interpolation.md#2-the-projection-and-the-allowed-shifts).
There is a minor uniformity issue since the function $d(K)$
need not vary regularly. Take $c<c_1<c_2<(\ln2)/2$ and put
$$
       d_*=\left\lceil\exp\left(c_1
                         \frac{\ln\ln X}{\ln\ln\ln X}\right)\right\rceil.
$$
For each integer $1\le r\le d_*$ take the initial primes
$e_x$ of that construction for $d=r+1$, interval
$[1.2K,1.8K]$, and exponent bound $c_2$. Use the same
constant $C_0$ and lower cutoff for all these constructions.
They depend on $r$ but the primes are independent of $K$.
Let $P$ be the product of all distinct such primes. Uniformly
the logarithm of each individual product is
$O((\ln X)^{1-\delta})$ for some $\delta>0$, and
$d_*=(\ln X)^{o(1)}$, so $P=X^{o(1)}$.

Choose any $K\equiv-2\bmod P$ in $[X,1.01X]$. This enforces
condition (5) there for the shift set
$$
                     J=\{0,\ldots,d(K)+1,\ K+1\}.
$$
Indeed $K+1-j\equiv-1-j\bmod e_x$ and every multiplier in
the relevant construction exceeds $d(K)+2$. The choice works
for all the targets.

## 2. Adjusting the halfway residue

For the desired list $t_j$ put $z_j=t_j-F_j(y^0)$ for
$0\le j\le d$. Take an integer $z$ of magnitude $\le4.2K$
representing $M/2-W_K(y^0)$ modulo $M$.

Write $[n]$ for a formal column index. The effect of
$[n+1]-2[n]$ in the weighted coordinate is
$$
       W(n+1)-2W(n)=a_{n+K+1}-2^K a_{n+1}
                       \equiv a_{n+K+1}\pmod M.
$$
For its early coordinates the effect is $a_{n+j+1}-2a_{n+j}$.
We can therefore use sparse interpolation on $J$ with targets
$$
  b_{K+1}=z,\qquad b_{j+1}=2b_j+z_j\quad(0\le j\le d).
$$
Choose $b_0$ nearest to $-\sum_{j=0}^d 2^{-j-1}z_j$. Then
$$
           |b_i|\le 2^{i-1}+
                \sum_{j=i}^d2^{i-j-1}|z_j|=O(K)
                 \qquad(0\le i\le d+1)
$$
because $d=o(\ln K)$. If an integer combination of indices
$n\in[1.2K,1.8K]$ realizes the $b$ list, applying
$[n]\mapsto[n+1]-2[n]$ gives precisely the required corrections.

## 3. Keeping the coefficients ternary

Perform the [replacement lemma](sparse-interpolation.md#1-a-replacement-lemma)
on $I_K$ minus the two original positions, with vectors
$$
           (a_n,\ldots,a_{n+d}, W(n)\bmod M)
                     \in\mathbb Z^{d+1}\times\mathbb Z/M\mathbb Z .
$$
Use $s=d+4$, $L=\lceil(\ln K)^5\rceil$. The number of possible
$s$-sums is at most $(O(sK))^{d+1}K^2$, so there are
$O(Ls^2K^{1-1/(d+4)})$ bad positions. Exclude an index $n$
from interpolation whenever either $n$ or $n+1$ is bad or
one of the two original positions. Both lie in $I_K$ for
large $K$. The count of these exclusions is below
$K^{1-1/(5(d+3))}$.

Thus (4) of the linked proof gives an integer combination for
the $b$ list of cost $O((d+3)^2N^2)$, where $N$ is the parameter
there for $d+1$. Applying the formal column operation triples
this bound. Every position used for the correction is good.
Its repeated copies can be replaced on the physical columns
in the stated abelian group, since the blocking allowance
dominates $2s$ times the cost. We get a ternary correction
on $O((d+3)^3N^2)$ positions disjoint from $y^0$. Adding it
to $y^0$ proves the forward assertion and the bound on $B$.

Conversely, if $S$ is rational with odd denominator part $q$,
the [rational lower bound](halfway.md#1-why-the-midpoint-is-special)
requires at least $M/(q(3K+4))$ terms for the midpoint alone
at all large $K$. This contradicts the polylogarithmic bound.

The unconditional construction supplies the adjustment once
a pair within $O(K)$ of the midpoint is known. Establishing
such an approximation at unbounded scales independently of
irrationality is the missing step in this approach.
