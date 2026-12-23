# What rationality would require of the lattice minima

Write $a_n=\varphi(n)/2$. Take $B=K+3$ and the $3K$ consecutive columns $K+3\le n\le4K+2$ used in [the experiments](experiments/profiles). By [binary rank](binary-rank.md) the $K+1$ rows $(a_{n+j})_n$, $0\le j\le K$, are independent modulo two at **every depth**. The arguments also apply to any $3K$ distinct columns from $[B,C_0 K]$ with that independence, with constants depending only on $C_0$. For columns as large as $K^{1+o(1)}$ replace the additive $O(K)$ in the log sum by $o(K\log K)$.

Let $A$ consist of rows $1,\ldots,K$ on the selected columns, $L=\ker A\cap\mathbb Z^{3K}$ and $d=2K$. The reduction of $L$ modulo two is exactly the binary kernel of $A$. Indeed it has dimension $d$ by saturation, equal to the nullity of $A$ over $\mathbb F_2$ by hypothesis. In particular the current row gives a nonzero functional on it.

For each $1\le i\le d$, let $H_i$ be the smallest height $H$ for which the vectors in $L$ of maximum coefficient at most $H$ span at least $i$ dimensions modulo two. This is the mod-two version of successive minima. Put $H_0=1$. Our question concerns the first height at which the current row has an odd pairing. This is at most $H_d$.

## A bound for almost all parity conditions

The [counting inequality](parity.md) gives

$$
 \sum_{i=1}^d \lfloor\log_2 H_i\rfloor
 =\sum_{t\ge1}h_t\le\log_2 D(A)
 \le K\log_2 K+O(K) .
$$

The equality holds because $H_i\ge 2^t$ exactly when the vectors of height $<2^t$ span fewer than $i$ dimensions. The last bound uses [the determinant estimate](determinants.md) and $\binom{3K}K\le 2^{3K}$. Thus

* The geometric mean of the $H_i$ is $O(\sqrt K)$.
* Coefficients bounded by $C K$ span at least $K$ dimensions modulo two for a sufficiently large constant $C$. Otherwise $K+1$ heights exceed $C K$, contradicting the log sum. Thus at most a $2^{-K}$ fraction of binary linear functionals on the kernel vanish on every such vector.
* For any fixed $c>0$, coefficients bounded by $2^{cK}$ miss at most $(\log_2 K)/c+O_c(1)$ dimensions.

The current row is a specific arithmetic functional. The fraction in the second bullet gives no probability estimate for it.

## A large jump is necessary

If $S$ is rational with odd denominator part $q$, [the prediction estimate](short-distance.md) forces every odd witness to have height $\gg 2^K/(qK^{3/2})$ for sufficiently large $K$. Hence $H_d$ is at least this large. We can give a stronger structural condition on how the heights reach it.

**Proposition.** Under rationality, for every selection as above and all sufficiently large $K$,

$$
 \max_{1\le i\le 2K}\log_2\frac{H_i}{H_{i-1}}
 \ \ge\ \left(\tfrac12-o(1)\right)\frac{K}{\log_2 K}.
$$

One can take the jump among the last $O(\log K)$ dimensions if one replaces $1/2$ by any fixed smaller positive constant.

**Proof.** Let $b_i=\log_2 H_i$, $M=b_d$, $J=\max_i(b_i-b_{i-1})$. The first part gives $\sum b_i\le(1+o(1))K\log_2 K$. On the other hand $b_{d-j}\ge\max(0,M-jJ)$, and $dJ\ge M$. By the area of the triangle beneath these terms,

$$
 \sum b_i\ge M^2/(2J).
$$

Rationality implies $M\ge K-O(\log K)$ and the stated bound follows. To restrict the location, fix $0<\delta<1$ and let $i_0$ be the last index with $b_{i_0}\le\delta K$. Only $O_\delta(\log K)$ indices follow it by the sum bound. Apply the same argument to $b_i-\delta K$ on this final segment, starting at zero, to get the constant $(1-\delta)^2/2$.

**A concrete sufficient condition.** To prove irrationality it would suffice to exhibit one sequence of admissible column sets at unbounded depths for which all adjacent ratios are at most $2^{(1/2-\epsilon)K/\log_2 K}$ for some fixed $\epsilon>0$. Polynomial bounds on the ratios would be more than enough. This is a condition on the entire kernel, with no privileged parity functional. Its proof is open. The [comparison construction](comparison.md) explains why the rank and small-prime identities alone cannot guarantee it.

## Reading the finite certificates

Each file in [profiles](experiments/profiles) gives $2K$ kernel vectors on $3K$ consecutive indices. The verifier computes all shifted dot products as integers, checks the ranks of the future rows and of the saved vectors over $\mathbb F_2$, and checks there is an odd witness. In particular, if the largest saved coefficient is $H$, **every** functional on the binary kernel other than zero takes the value one on some saved vector of height at most $H$. This does not require adding the vectors, nor does it assert that they are an integer basis. It gives upper bounds on the minima, without certifying the true adjacent ratios.

## A version that avoids parity during the search

Let $L_i$ be the least height at which the kernel contains $i$ vectors linearly independent over the reals. Then

$$
 L_i\le H_i\le iL_i.
$$

For the first inequality use an odd minor. For the other direction, choose $i$ real-independent vectors $u_1,\ldots,u_i$ of height at most $L_i$ in the integer kernel. Their real span intersected with $\mathbb Z^{3K}$ is a saturated lattice of rank $i$, and thus has $i$ independent directions modulo two. For any representative $z$ in this lattice, write $z=\sum t_j u_j$ and replace each $t_j$ by its difference from the nearest even integer. The resulting vector is integral, has the same parity pattern as $z$, and has height at most $iL_i$ by the triangle inequality. This proves the claim even if the chosen vectors generate a proper sublattice.

Consequently the same necessary jump holds for the $L_i$. Their log sum has the same upper bound, and $L_d\ge H_d/d$ still forces $\log_2 L_d\ge K-O(\log K)$ under rationality. It is enough to prove the adjacent-ratio bound for ordinary real independence. Alternatively a proof of $L_d=o(2^K/K^{3+\epsilon})$ for a fixed $\epsilon>0$ along an unbounded sequence would already suffice.

There is a sharper direct argument for the last minimum. Under rationality $q\sum y_n T_n$ is an integer for all $y\in L$ at large $K$, with $T_n$ as in [interpolation](interpolation.md). The [short-interval estimate](short-distance.md) gives
$$
 \left|q\sum y_n T_n\right|\ll q 2^{-K} K^{3/2}\|y\|_\infty .
$$
If $d$ real-independent vectors all make this less than one, the linear functional vanishes on the whole kernel. An odd vector exists by binary rank, and on it the functional is two modulo four. Thus even $L_d=o(2^K/K^{3/2})$ would suffice along an unbounded sequence. This argument requires no parity test on the independent outputs.
