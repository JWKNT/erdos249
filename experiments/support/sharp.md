# A smaller leading constant from longer differences

Write $a_n=\varphi(n)/2$, $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$,
$F_0(y)=\sum_n y_na_n$ and
$$
 W(n)=\sum_{j=1}^K2^{K-j}a_{n+j},\qquad W_K(y)=\sum_n y_nW(n).
$$
Use distinct signed columns in $I_K=[K+3,2K+2]\cap\mathbb Z$.
For a power of two $M$, let $D(K,M;z)$ be the minimum support
with $F_0(y)=1$ and $W_K(y)\equiv z\bmod M$, with value $+\infty$
if necessary. Put $D_*(K,M)=\max_{z\bmod M}D(K,M;z)$.

**Theorem.** For each $\epsilon>0$ there are constants
$c_\epsilon>0$, $C_\epsilon$ and a fixed arithmetic progression
such that for every sufficiently large $K$ in that progression,
simultaneously for all powers of two $M\le c_\epsilon K^2$,
$$
         D_*(K,M)\le \left(\frac1{3B}+\epsilon\right)
                                    \frac MK+C_\epsilon.       \tag{1}
$$
Here $1/(3B)=0.42669173720766421977\ldots$ is determined by
the largest normalized totient tail. This improves the asymptotic
coefficient in [the growing support result](../../experiments/linear_unit/growing.md).
The earlier bound has a much better explicit additive constant.
[The support law](law.md) relates the sharp limit to rationality.

## 1. The constant

For $r\ge1$ define
$$
 B_r=\max_{(t_p\bmod p)_{p\le r}}
          \sum_{j=1}^r2^{-j}
             \prod_{\substack{p\le r\\ j\equiv t_p\bmod p}}(1-1/p),
 \qquad B=\lim_r B_r .
$$
The maximum is over primes. New primes above $r$ can avoid all
the first $r$ shifts, so $B_r\le B_{r+1}$ and
$B_r\le B\le B_r+2^{-r}$. For every $n$,
$$
                      2s_n\le Bn+2,                           \tag{2}
$$
by taking $t_p=-n\bmod p$, using the upper bounds from the
truncated products and $\sum j2^{-j}=2$. The constructions
below attain $2s_n/n$ arbitrarily close to $B$.

Run [maximum.py](maximum.py) with argument 80. It uses exact
integer arithmetic and gives
$$
 .78120409716559660963<B<.78120409716559660964 .
$$
For the search, given the weights $w_j$ after earlier primes,
the loss for the next prime $p$ at a candidate class $a$ is
proportional to $L_a=\sum_{j\equiv a\bmod p} w_j$.
After fixing the later primes arbitrarily, this sum is between
$L_a\prod_{p<q\le r}(1-1/q)$ and $L_a$. If the lower endpoint
exceeds $\min_b L_b$ the candidate cannot be optimal, by changing
only $p$. This proves the pruning test. The final bounds use
$B_{80}$ and $B_{80}+2^{-80}$.

## 2. Exact bounded corrections

For any fixed $C$ there is a fixed product $P$ of odd primes
such that $(K(K+1),P)=1$ ensures the following for all large
$K$. At every power of two $M\le K^2$ we can attain any pair
$$
          F_0(y)=a,\qquad W_K(y)\equiv b\pmod M,
          \qquad |a|,|b|\le CK                               \tag{3}
$$
on $O_C(1)$ distinct signed positions in $[1.1K,1.8K]$.
The prime factors of $P$ can be required to exceed any fixed
threshold, with the constants then also depending on it.
We can avoid any $K^{1/2}$ positions in advance.

This is the unconditional part of
[the sparse correction](../../sparse-halfway.md#2-adjusting-the-halfway-residue).
Here are the details for this case. Use
[sparse interpolation](../../sparse-interpolation.md#2-the-projection-and-the-allowed-shifts)
with $d=1$, optional shift $K+1$, on $[1.2K,1.7K]$.
Take $P$ to be the product of the fixed prime multipliers there,
increasing the fixed lower cutoff in their construction if needed.
Then (5) there holds since none of these primes divides $K(K+1)$.
Realize the targets $0,a,b$ at shifts $0,1,K+1$ respectively.
Applying $[n]\mapsto[n+1]-2[n]$ gives (3) by
$$
        W(n+1)-2W(n)\equiv a_{K+n+1}\pmod M.                 \tag{4}
$$
To remove repeated coefficients apply the
[replacement lemma](../../sparse-interpolation.md#1-a-replacement-lemma)
on $[1.1K,1.8K]$ after the given exclusions with labels
$(a_n,W(n)\bmod M)$, subset size 4 and blocking allowance
$\lceil(\ln K)^5\rceil$. Four-sums take $O(KM)=O(K^3)$ values.
The $O(K^{3/4}(\ln K)^5)$ bad positions, their predecessors
and the prescribed exclusions with their predecessors may all
be omitted before interpolation, by its exclusion bound.
The bounded number of repeated copies after (4) can therefore
be replaced by distinct signed positions. In particular targets
of size $O(d'K)$ with $d'=O(\ln K)$ can be handled on $O(d')$
positions for $d'\ge1$, splitting both targets into $O(d')$
bounded parts and using (3) successively while avoiding all
previously used positions.

In fact $P$ may be chosen so that the density of depths lost
to this coprimality condition is arbitrarily small. In the
construction of the multipliers take a sufficiently large
**fixed** size parameter $k$ in the formulas for $R,m,H,N$,
keeping the actual three shifts. The multiplier primes are
all in $[C_0N,(C_0+3)N]$ and there are $O(N/\ln N)$ of them.
The union of their two forbidden classes has density
$O(1/\ln N)$. With fixed $k$ the interpolation cost remains
bounded in $K$, and its exclusion allowance still exceeds
$O(K^{3/4}(\ln K)^5)$.

## 3. Two sets of positions

Fix an integer $r\ge1$ and a sufficiently small fixed $\delta>0$
depending on $r$. Write $b=2^r$, $d(n)=\varphi(n)/n$.
There is a fixed progression of $K$, compatible with §2, on
which each of two disjoint sets $\mathcal A_+,\mathcal A_-$
has at least $\eta K$ elements for a fixed $\eta>0$. Their elements
$n$ are in $[(2-\delta)K,(2-\delta/2)K]$, and for both sets
$$
 \sum_{j=1}^r 2^{-j} d(K+n+j)\ge B_r-\delta,\qquad
             d(n+r)\ge d(r+1)-\delta.                        \tag{5}
$$
They satisfy in addition
$$
       d(n)\le d(r+1)/(4b)\quad(n\in\mathcal A_+),\qquad
       d(n)\ge 1-\delta\quad(n\in\mathcal A_-).
$$
All positions $n,n+r$ from these sets are distinct.

To prove this, fix maximizing residues in $B_r$ and take a
sufficiently large fixed $Z>r+1$. At all primes $p\le Z$
impose $n\equiv1\bmod p$. Choose $K$ so that
$K+n\equiv-t_p\bmod p$ for $p\le r$, and $K+n\equiv0\bmod p$
for $r<p\le Z$. Hence the products through $Z$ give exactly
$B_r$, $d(r+1)$ and 1 in (5) and for $d(n)$.
Use primes of §2 all larger than $Z$.
For the primes of §2 set $K\equiv-2$ modulo each. Choose a finite product $Q$ of other distinct primes above $Z$
with $d(Q)\le d(r+1)/(4b)$, by divergence of the reciprocal
prime sum. Require $K\equiv0\bmod Q$ and take $n\equiv0\bmod Q$
for the plus set, $n\equiv1\bmod Q$ for the minus set. These
primes miss $n+r$ and all $K+n+j$ for $1\le j\le r$.
Distinctness follows already from the classes modulo
$\prod_{p\le Z}p>r$.

For each set, average the omitted reciprocal prime sums at the
$r+2$ arguments over its one progression of $n$. Each prime
$p>Z$ outside $Q$ gives one class for each argument. The mean
total omitted sum is therefore at most
$$
       (r+2)\sum_{p>Z}p^{-2}+O_{r,Z,Q,\delta}((\ln K)/K).
$$
All relevant primes are at most $4K$. Taking $Z$ sufficiently
large and then $K$ large leaves at least half the progression
with total omitted sum below $\delta$. This proves the assertion.

## 4. A long difference

For $n$ as in §3 consider $[n+r]-b[n]$. Its weighted residue is
represented by
$$
       T(n)=b\sum_{j=1}^r2^{-j}a_{K+n+j}
               \ge b(3-\delta)(B_r-\delta)K/2,               \tag{6}
$$
by iterating (4). To make a signed vector, choose $b$ distinct
parameters $n_1,\ldots,n_b$ in the same set as $n$, including $n$,
whose labels $W(n_i)\bmod M$ lie together in an interval of length
$\delta K$. Such a choice exists in either remaining set while
its size exceeds $(b-1)(1+M/(\delta K))$, by partitioning the
least nonnegative residues. Use the $b+1$ distinct columns
$$
                        [n+r]-\sum_{i=1}^b[n_i].
$$
Their weighted residue is represented by an integer between
$gK$ and $2bK$, where
$$
                   g=b((3-\delta)(B_r-\delta)/2-\delta)>0 .
$$
Indeed the changes to (6) cost at most $b\delta K$, and
$T(n)\le b(3K+3)/2$ for large $K$. The current pairing has
magnitude at most $2bK$ and sign positive or negative according
to the chosen set. In the plus case $a_{n+r}>Kd(r+1)/2$
for $\delta$ sufficiently small, and $\sum a_{n_i}\le Kd(r+1)/4$.
In the minus case each $a_{n_i}>.8K$ and $a_{n+r}\le K$.

Start from a centered representative of the desired residue.
While the absolute remainder exceeds $2bK$, subtract one such
change with the same sign as that remainder. Choose its set
so that the current pairing change opposes the running pairing,
starting at zero. This keeps the total pairing in $[-2bK,2bK]$.
Each step uses $b$ parameters, which we discard. The number
of steps is at most $M/(2gK)$. Thus if $M\le cK^2$ with $c>0$
sufficiently small depending on $r,\delta,\eta$, either set always
has enough remaining parameters. Finish by (3) with $C=2b+1$,
using positions disjoint from these steps.

The support is at most $(b+1)M/(2gK)+O_{r,\delta}(1)$.
For fixed $r$ the coefficient tends to
$(1+2^{-r})/(3B_r)$ as $\delta\to0$. Already $r=1$ gives a
coefficient arbitrarily close to 1. Taking $r$ sufficiently large
and then $\delta$ sufficiently small proves (1).
