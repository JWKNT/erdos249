# Every residue up to almost the full width with simultaneous exact rows

Put $a_n=\varphi(n)/2$ for $n\ge3$, $F_j(y)=\sum_n y_na_{n+j}$,
$W_K(y)=\sum_{j=1}^K2^{K-j}F_j(y)$ and
$S=\sum_{n\ge1}2^{-n}\varphi(n)$. Work on exactly the original
$K$ positions $I_K=[K+3,2K+2]\cap\mathbb Z$. Let
$$
 \eta_K=\exp(-\sqrt{\ln K}),\qquad
 m=K-\lceil 4K\eta_K\rceil,\qquad M=2^m.
$$

**Theorem.** Fix $0<\epsilon<1/2$ and any prescribed unbounded
sequence of integer depths with bounded gaps. The sum $S$ is
irrational if and only if at unbounded depths $K$ on this
sequence, the following holds **simultaneously for every choice**
of

* a residue $z\bmod M$,
* a set $J\subseteq\{0,\ldots,K-1\}$ with
  $|J\cup(J+1)|\le(1/2-\epsilon)\log_2\ln K$,
* integers $|t_j|\le K$ for $j\in J$.

For each choice there is a ternary $y$ on $I_K$ with
$$
                   F_j(y)=t_j\ (j\in J),\qquad
                   W_K(y)\equiv z\pmod M.                    \tag{1}
$$
In particular one can impose $F_0=1$ and any fixed number of
initial zeros, or instead prescribe a fixed number of scattered
rows. The condition at $M$ implies all smaller dyadic moduli by
reduction. It also allows targets of size $O(K)$ in the exact
rows, with any fixed implied constant.

The proof uses the growing-dimensional
[multiplicative cube](../../cube.md#6-a-growing-number-of-arbitrary-cuts)
and the binary grid argument from that work. Here the free digits
and the adjustment pairs fit inside $I_K$, and the adjustment restores
all the prescribed rows exactly. This is an equivalence, with an
unconditional construction whenever the finite grid condition below
holds.

## 1. The grid at a common depth

Take $x_K=2^{2K+2-m}S$. For irrational $S$ at unbounded depths
on the given sequence,
$$
  \text{for each }v\in\mathbb R\text{ some }0\le U<2^m
  \text{ satisfies }\|Ux_K-v\|\le 2K/M,\qquad U\in\mathbb Z. \tag{2}
$$
Here $\|\cdot\|$ denotes distance to the nearest integer.
Indeed choose a reduced fraction $p_K/q_K$ by pigeonholing, with
$1\le q_K\le M$ and $|q_K x_K-p_K|\le1/M$.
At $q_K\ge M/K$ the first $q_K$ multiples of $x_K$ are within
$1/M$ of a permuted grid of mesh $1/q_K$, proving (2).

If $q_K<M/K$ eventually, take successive depths $K,K'$ in the
sequence, with corresponding exponents $m,m'$, and let
$r=2K'+2-m'-(2K+2-m)$. Then $0\le r=O(1)$ and $m'-m=O(1)$
because the derivative of $u\exp(-\sqrt{\ln u})$ tends to zero
from above. Consequently
$$
  |2^r p_K q_{K'}-p_{K'}q_K|
      \le 2^r q_{K'}/M+q_K/2^{m'}=O(1/K).
$$
The integer vanishes eventually. The rationals
$p_K/(2^{2K+2-m}q_K)$ would then stabilize with limit $S$,
a contradiction. This proves (2) independently of all target data.

## 2. The switches and their center

Use the [subset sum lemma](../../cube.md#61-size-of-the-cube-and-the-prime-progressions)
with $Y=K+1$, interval $[2K-2K\eta_K,2K]$, and shift set
$$
                    H=J\cup(J+1)\cup\{K+1\}.
$$
The interval endpoints divided by $Y$ remain in a compact
subinterval of $(0,\infty)$ and its normalized length exceeds
$\exp(-\sqrt{\ln Y})$. Also $d=|H|\le1+(1/2-\epsilon)\log_2\ln Y$.
We obtain disjoint pairs $(n,n+1)$ in this interval, indexed
by $n\in\mathcal N$. For any signs $\sigma_n$ the subset sums
of
$$
              b_n=\sigma_n(a_{n+i})_{i\in H}
$$
contain **all** integer vectors within Euclidean distance $Y^{7/4}$
of $c=\tfrac12\sum_{\mathcal N} b_n$. This is precisely the lemma
with its starting indices $n$ and signs $-\sigma_n$.

Initially put $(\sigma_n,0)$ on each pair, giving a vector $y^0$.
Switching a pair to $(-\sigma_n,\sigma_n)$ adds
$\sigma_n([n+1]-2[n])$. If the switched subset has sum $b$ in
the above coordinates, the changes in the desired quantities are
$$
          \Delta F_j=b_{j+1}-2b_j,\qquad
          \Delta W_K\equiv b_{K+1}\pmod M,                    \tag{3}
$$
since $M\mid 2^K$. The center for the early rows is therefore
$$
  F_j(y^0)+c_{j+1}-2c_j
               =\tfrac12\sum_{n\in\mathcal N}\sigma_n a_{n+j+1}.
$$
Choose signs making this vector have norm $O(\sqrt d\,K^{3/2})$,
which follows immediately by averaging independent signs and
taking the second moment. No condition on the weighted coordinate
at the center is needed.

## 3. Free digits, then one simultaneous adjustment

Write $s_n=\sum_{u\ge1}2^{-u}a_{n+u}$. Use the $m+1$ positions
beginning at $B=K+3$, disjoint from the pairs since
$B+m<2K-2K\eta_K$ for large $K$. For signed digits $y^1$
on these positions of moment $U=\sum_i 2^i y^1_{B+i}$,
the prefix identity gives
$$
 W_K(y^1)\equiv M U x_K -\sum_n y^1_n s_{K+n}\pmod M.         \tag{4}
$$
Take $U$ from (2) with
$v=(z-W_K(y^0)-c_{K+1})/M$.
Represent its $m$ bits with signed digits and one final carry,
as in [the signed representation](../../cube.md#5-one-adjustment-for-each-cut).
At an input bit plus carry of zero or two take digit zero, and
at a sum of one take a fair random sign. Pass half the difference
between the sum and digit as the next carry. This preserves $U$
and keeps the carry in $\{0,1\}$. The first $m$ signed digits
have zero conditional mean, so their vector sum with weights
$((a_{n+j})_{j\in J},s_{K+n})$ has expected squared norm
$O(d K^3)$. The terminal carry contributes $O(\sqrt d\,K)$
in norm. Some representation thus has
$$
     \left|\left((F_j(y^1))_{j\in J},\sum_n y^1_n s_{K+n}\right)\right|
                                \ll \sqrt d\,K^{3/2}.
$$

Let $y^*=y^0+y^1$. By (2) and (4) there is an integer
$b_{K+1}\equiv z-W_K(y^*)\pmod M$ differing from $c_{K+1}$
by $O(\sqrt d\,K^{3/2})$. For the other coordinates solve
$$
                    b_{j+1}=2b_j+t_j-F_j(y^*)\quad(j\in J).
$$
On each consecutive run of $J$ start with $b_j$ a nearest integer
to $c_j$ at its first index. Distinct runs have disjoint lists
of required coordinates, all at most $K$. By Section 2 each
recursion for $b_{j+1}-c_{j+1}$ has an additive term bounded
by $O(\sqrt d\,K^{3/2})$. Hence the whole integer vector $b$
satisfies
$$
               |b-c|\ll 2^d d K^{3/2}<Y^{7/4}
$$
for large $K$. Switch the subset supplied by the lemma. Equations
(3) give (1) with all positions distinct and ternary.

Conversely suppose $S$ rational with odd denominator part $q$.
Then $qs_n$ is integral for all sufficiently large $n$ and
$qW(n)\equiv-qs_{K+n}\pmod M$ because $M\mid2^K$.
Taking $z=M/2$ forces $M/2\le q\sum_{n\in I_K}s_{K+n}=O_q(K^2)$,
impossible eventually. This proves the reverse implication.
