# Numerical Hankel bounds on every row progression

At one of two consecutive starts, arbitrary complex exponential
bases on a chosen progression of rows leave a quantitative
error in fitting the intact first harmonic. The estimate
persists for general low-rank matrix fits. This gives a numerical
counterpart to [Exact Support](paired-intact-exact-support.md)
over a smaller range of ranks.

## 1. Estimates

Keep the notation and both factorizations of
[Frequency Bins §1](paired-intact-frequency-bins.md#1-frequency-bins).
Thus $m$ is the bit length of $X$, $B=\ln m$, $T=\sqrt B$,
$N=\lfloor X^{.8}\rfloor$, and
$$
   \exp(m e^{-V_0T})\le n\le N,\qquad q=\frac{u+T^{-1}\ln(m/\ln n)}T,
               \qquad Q=q\ln n
$$
with $u,V_0>0$ fixed. For $d=3$, $u=1/4$ the two distinct
lists among the $g_i$ are the actual first harmonics of the
original odd pairing at consecutive starts, allowing conjugation
and constant rotations for the two references.

Take any integer $1\le D\le N/n$ and any progression
$$
        b_0+D l\in[N,2N)\qquad(0\le l<W=\lfloor n/3\rfloor).
$$
For $P=\lfloor W/2\rfloor$, $R=W+1-P$ use the Hankel matrices
$$
         H_i(a,b)=\frac{g_i(b_0+D(a+b))}{\sqrt{PR}},
                        \qquad 0\le a<P,\quad 0\le b<R .
$$
Write $\sigma_l$ for singular values in decreasing order,
padded by zeros. Put
$$
   R_r(H)=\sum_{l\ge1}\min(l,r)\sigma_l(H)^2,\quad
   E_s(H)=\sum_{l>s}\sigma_l(H)^2
           =\inf_{\operatorname{rank}(Z)\le s}\|H-Z\|_F^2 ,
$$
where $\|\cdot\|_F$ denotes the Frobenius norm.
For any fixed $0<\delta\le1$, uniformly in all these choices,
$$
 \begin{aligned}
   \max_{i,\ 1\le r\le W}
     \left(\tfrac12\ln R_r(H_i)-(1-\delta)q\ln r\right)
                   &\ge(\delta/d-o(1))Q,\\
   \max_{i,\ 1\le s<W}
     \left(\tfrac12\ln(s E_s(H_i))-(1-\delta)q\ln s\right)
                   &\ge(\delta/d-o(1))Q .
 \end{aligned}                                                \tag{1}
$$
Here $\ln0=-\infty$.

In particular take any fixed $0<\epsilon<2/d$ and
$M=\lfloor\exp((2/d-\epsilon)Q)\rfloor$. At least one
index $i$ has
$$
          E_M(H_i)\ge W^{-1}\exp((2/d-o(1))Q).                 \tag{2}
$$
Indeed $R_W(H_i)\le M+W E_M(H_i)$ since the matrices have
squared Frobenius norm one. Use (1) at $\delta=1$ and
monotonicity. Thus, on that same list, for every sum
$F(l)=\sum_{t=1}^M c_t z_t^l$ with arbitrary complex
coefficients and bases,
$$
 \sum_{0\le l<W}|g_i(b_0+D l)-F(l)|^2
                             \ge \exp((2/d-o(1))Q).            \tag{3}
$$
Each summand in $F$ contributes at most one to matrix rank
and each row position occurs in at most $\min(P,R)$ entries.
This is an unnormalized sum of squared errors. It persists
after changing $M$ arbitrary entries to any other values
in the unit disk, by the triangle inequality in Euclidean
norm and $2\sqrt M=o(\exp((1/d-o(1))Q))$.
Neither bound proves a strict difference from the omission.

## 2. From the matrix to the local Fourier transform

We give the details so the smoothing and normalization
in [Frequency Bins §2](paired-intact-frequency-bins.md#2-a-local-estimate-on-an-arbitrary-progression)
are explicit. Let $p_a$ be the indicator of
$0\le a<P$ and let $v_b$ be the distribution of the sum
of $m$ independent uniforms on
$[0,\lfloor W/(4m)\rfloor)\cap\mathbb Z$.
Thus $p*v=\psi$ is precisely the local weight there, and
$v$ is supported inside $[0,R)$ with maximum $O(m/W)$.

On $P$ by $R$ matrices use the map
$$
      L(Z)_s=\frac{\sqrt{PR}}W\sum_{a,b}
                     Z(a,b)v_b e(-s(a+b)/W),\qquad s\bmod W .
$$
In particular $L(H_i)$ consists of the normalized grid
coefficients of $\psi(l)g_i(b_0+D l)$.
With counting norms on the grid,
$$
       \|L(Z)\|_1\ll m\|Z\|_*,\qquad
       \|L(Z)\|_2\ll m\|Z\|_F,                                \tag{4}
$$
where $\|Z\|_*$ is the sum of the singular values.
For the first bound take a unit rank-one matrix $xy^\top$
with both vectors of Euclidean norm one. The Fourier sums
of $x$ and $(v_b y_b)_b$ have norms $\sqrt W$ and
$O(m/\sqrt W)$ by Parseval. Use Cauchy on their product,
then the singular value decomposition. For the second,
apply Parseval after grouping by $a+b$, then Cauchy and
$\sum_b v_b^2\ll m/W$.

For a vector $x$ let $R_r(x)$ use its decreasing absolute
values. Then $R_r(x)^{1/2}$ is the Euclidean norm of the
$r$ distances to vectors supported on at most $s$ coordinates,
$0\le s<r$. Each distance is 1-Lipschitz. Also
$R_r(x)\le\|x\|_1^2$ by sorting. Split $H_i=A+B'$ into
the first $r$ singular terms and the remainder. By (4),
$$
 \begin{aligned}
  R_r(L(H_i))^{1/2}
     &\le \|L(A)\|_1+\sqrt r\|L(B')\|_2\\
     &\ll m\sqrt{1+\ln r}\ R_r(H_i)^{1/2}.
 \end{aligned}
$$
Indeed use Cauchy with the harmonic weights $1/l$ on
the first $r$ singular values. Frequency Bins (2), with
no deletions, now proves the first assertion of (1) since
$\ln m=o(Q)$. Use $R_r(H)=1+\sum_{1\le s<r}E_s(H)$ and
the harmonic sum exactly as in Frequency Bins §1 to get
the other assertion.
