# Two exceptional widths between depths 50 and 5000

Use the [scalar ternary problem and notation](../minwidth.md). For a witness on $m$ columns starting at $K+3$ define
$$
 G=K-m,\qquad H=\frac{2^{K-m}}{K^2}.
$$
Thus $\log_2 H$ is the saving in columns relative to $K-2\log_2 K$. This normalization comes from the candidate rectangle in [the minimum-width proof](../minwidth.md#2-a-necessary-approximation-on-a-finite-interval). Its area divided by the lattice determinant is $O(2^m K^2/2^K)$ when $m\le K$.

**Certified records.** In the entire range $50\le K\le5000$, the maximum of $H$ occurs at depth 2149 and the maximum of $G$ occurs at depth 4281. The latter depth also gives the second-largest $H$ when each depth is counted once.

| $K$ | Minimum $m$ | $G$ | $\log_2 H$ | Odd pairing | Cost |
|---:|---:|---:|---:|---:|---:|
| [2149](2149.json) | 2119 | 30 | 7.8611 | 385493 | 7546443 |
| [4281](4281.json) | 4250 | 31 | 6.8725 | 1818849 | 31353373 |

The [scan](scan.py) uses the standard library and the existing [minimum-width verifier](../minwidth.py). Run from the directory containing `certificate.py`.

```sh
python3 -B experiments/outliers/scan.py
```

Add `--records-only` to check just the two minima or `--rebuild` to regenerate the two vectors before verification. For construction we use the exact necessary bound of the minimum-width verifier to supply candidate moments to the [signed-digit search](../scalar.py), bypassing its usual smaller heuristic cutoff.

## Exact range check

For each $K$ the union of the two conditions
$$
 G\ge31\qquad\text{or}\qquad H\ge 2^{31}/4281^2
$$
is precisely
$$
 m\le M(K):=K-31+\max\left(0,\left\lfloor\log_2(4281^2/K^2)\right\rfloor\right).
$$
The cutoff uses only integer division and bit length. At the two recorded depths it is the width in the table, verified minimal by checking the vector and excluding width one less. For every other depth it suffices to exclude width $m=M(K)$, since shorter vectors can be padded with zeros.

In the notation of the minimum-width proof, $D=2^{m+K-1}$. Each finite tail $s_{i+K}$ is at most $(2K+m+2)/2$ since every term $a_j$ used is at most this large. The residual $r=UQ-pD$ from (3) there satisfies
$$
 |r|\le\left\lfloor\frac{D m(2K+m+2)}{2^{K+1}}\right\rfloor.
$$
The first pass uses this coarse bound and the same exhaustive rectangle enumeration. To avoid recomputing each numerator separately, form the prefixes
$$
 P_n=\sum_{j=3}^n 2^{n-j}\varphi(j)/2 .
$$
Then $Q=P_{2K+m+2}-2^{m+K}P_{K+2}$, so one can use $P_{2K+m+2}$ modulo $2D$. Changing $Q$ by a multiple of $2D$ preserves the lattice and the requirement that $(UQ-r)/D$ be odd.

Of the 4949 other depths only 38 have a point surviving this coarse check. On these the verifier uses the sharper slope bound (4) of the minimum-width proof. Only two points then need the optimization over all signed-digit paths, and both fail. Hence every other depth falls strictly below both thresholds. Comparing the two rational values of $H$ proves the record claims.

## Why the parity of the depth affects the test

Both records have odd depth. Here is one provable effect of parity on the slope test. It concerns the size of the available coefficients in the test and does not by itself predict which depths have good approximation points.

Fix $\lambda>0$ and take any $m=m(K)$ with $m/K\to1$. Then
$$
 V_K=\frac1{K^3}\sum_{i=0}^{m-1}(s_{i+K}-\lambda s_i)^2
$$
has $\liminf$ over odd depths **strictly larger** than its $\limsup$ over even depths. In particular this applies to the slope $13/8$. For any witness, (3) of the minimum-width proof and Cauchy–Schwarz give
$$
 (1-\lambda 2^{-K})\frac{2^K|r|}{DK^2}
 \le \sqrt{(m/K)V_K}
$$
for large $K$. The actual tests use the stronger sum of absolute values and the digit constraints.

**Proof of the separation.** Write $f(n)=\varphi(n)/n$ and
$$
 A(h)=\prod_p\left(1-\frac2{p^2}+\frac{\mathbf1_{p\mid h}}{p^3}\right).
$$
For any interval $J$ of integers with $n,n+h\in[1,6K]$ throughout,
$$
 \sum_{n\in J} f(n)f(n+h)=|J|A(h)+O(\log^2(2K)).
$$
Indeed expand both functions by $f(n)=\sum_{d\mid n}\mu(d)/d$. The count for $d\mid n,e\mid n+h$ is zero unless $\gcd(d,e)\mid h$, and otherwise equals $|J|\gcd(d,e)/(de)+O(1)$ by the Chinese remainder theorem. Summing the errors up to $6K$ costs $O(\log^2(2K))$. The absolutely convergent main sum gives the stated product. Extending it to infinity costs $O(\log(2K))$ after the factor $|J|$, since
$$
 \sum_{e\ge1}\frac{\gcd(d,e)}{e^2}
 \ll \sum_{b\mid d}\frac1b\ll\log(2d).
$$

Define
$$
 g(n)=\sum_{j\ge1}2^{-j} f(n+j),\qquad
 C(h)=\sum_{j,l\ge1}2^{-j-l} A(h+l-j).
$$
For $B=K+3$, $n=B+i$, one has
$$
 s_i=\tfrac12 n g(n)+O(1+K2^{-(m-i)}),\qquad
 s_{i+K}=\tfrac12 (n+K)g(n+K)+O(1+K2^{-(m-i)}).
$$
This follows by extending the finite tails and using $\sum j2^{-j}=2$. In $V_K$ the total error is $O(1/K)$. Truncating $g$ after $K$ terms costs $O(2^{-K})$ per factor. Apply the interval estimate to each pair of terms and use partial summation for the bounded polynomial weights in $n/K$ on this interval. For the square terms the mean of the product is $C(0)$, and for the cross term it is $C(K)$, up to errors tending uniformly to zero. Integrating the weights on $[1,2]$ gives
$$
 V_K=\frac{(19+7\lambda^2)C(0)-23\lambda C(K)}{12}+o(1).
$$

It remains to show that $C(h)$ is uniformly larger at even arguments. Put $P=\prod_p(1-2/p^2)>0$, $c_p=1/(p^3-2p)$ and $c_d=\prod_{p\mid d}c_p$ for squarefree $d$, including $c_1=1$. Expanding $A$ gives
$$
 C(h)=P\sum_{d\ {\rm squarefree}} c_d B_d(h),\qquad
 B_d(h)=\frac{2^{-a}+2^{-(d-a)}}{3(1-2^{-d})},\quad a=h\bmod d,\quad 0\le a<d.
$$
Indeed the total weight $2^{-j-l}$ for $j-l=t$ is $2^{-|t|}/3$. Summing over $t\equiv h\bmod d$ gives $B_d$. Its range has length at most $1/3$ because the numerator is at most $1+2^{-d}$ by convexity and at least $2\cdot2^{-d}$.

The $d=2$ term, before multiplying by $P$, contributes $c_2(5/9-4/9)=1/36$ to the even-minus-odd difference. All terms with $d\ge3$ together can change this difference by strictly less than $1/36$. In fact
$$
 \sum_{p\ge3}c_p\le
 \frac1{21}+\frac1{115}+\frac1{329}
 +\frac{121}{119}\left(\frac1{11^3}+\frac1{4\cdot11^2}\right)
 <\frac1{16},
$$
by majorizing the tail with all odd integers starting at 11 and using the integral bound. Consequently
$$
 \sum_{d\ge3,\ d\ {\rm squarefree}}c_d
 \le\frac54(e^{1/16}-1)<\frac1{12},
$$
where $e^{1/16}<16/15$ by the geometric series. The range bound on $B_d$ proves the separation with a fixed positive margin. The formula for $V_K$ now gives the assertion.
