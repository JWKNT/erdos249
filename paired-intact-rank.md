# Linear rank for the intact first harmonic at every scale

Keep both signs and the strict odd pairing of the
[original comparison](paired-disjoint.md#1-the-statistic).
Fix any legal gap, auxiliary prime, row and reference, and write
$$
       h=3H,\qquad A_K(t)=D_K^t(2r)-D_m^t(i),\qquad
       e(x)=\exp(2\pi i x),\qquad K\in\{L,m\}.
$$
For each of the three sequences
$$
          e(A_K(t)),\qquad \cos(2\pi A_K(t)),\qquad
                       \operatorname{ctr}(A_K(t)),
$$
there is an absolute $\delta>0$ such that at every sufficiently
large $X$ the consecutive translates
$$
               (f(t+j))_{t\in I,\ t+d\in I},\qquad
                 0\le j\le d=\lfloor\delta X\rfloor               \tag{1}
$$
are linearly independent over $\mathbb C$. Here $I$ is the
[whole consecutive start scan](paired-alternating.md#1-statement).
In particular every nonzero complex linear combination of these
translates is nonzero somewhere. The result applies to the
ordinary harmonic itself, with no change of frequency.

The proof uses an isolated entry one bit above parity. Two odd
primes allow the smaller exponent to stay bounded independently
of $X$. We recover that bit from **two separate reductions**
of the first harmonic.

## 1. The shift and the distinguished input

Write $I=[a,b]$ and $H_f=(f(a+u+v))_{0\le u,v\le n}$,
$n=\lfloor(b-a)/2\rfloor$. Set $Q=2^{m-1}$, $\zeta=e(1/Q)$,
$Y(t)=Q\operatorname{ctr}(A_K(t))$, $R=(2r-i)h$ with $i$ the
reference, $B(x)=\Delta_G\Delta_h V(x)$. The integer $Y$ is
well-defined since $\Delta_h V=hF_P-\Delta_h\varphi$ is even.
With $y=t+ih+m+1$ we have
$$
 Y(t+1)-2Y(t)\equiv 2^{m-K-1}B(t+2rh+K+1)-B(y)/2\pmod Q .
$$
This follows directly by subtracting the two finite numerator sums.
For $K=L$ the first term vanishes modulo four eventually. For
$K=m$ it equals $B(y+R)/2$.

Choose $z=3^s7^c\in[2.589,2.591]X$ with $1\le c\le C$ for an
absolute constant. Indeed a finite initial segment of the positive
multiples of $\log_3 7$ meets every arc of length
$\log_3(2.591/2.589)$, since the step is irrational,
and $s$ is positive for large $X$.
Put $D=6\cdot7^{c+1}$ and $M=7^c$. Eventually $D\mid G$ since
$Q_X\mid G$. Also $D\mid Mh,MR$ since $42\mid h$.
Take $J=\lfloor.001 X/D\rfloor$ and $y=z+D(u-v)$ for
$0\le u,v<J$. Test the congruence at
$t'=y-ih-m-1+kh+lR$, $0\le k<M$, with $0\le l<M$ at $m$
and only $l=0$ at $L$. The relevant arguments of $B$ and
their subset shifts are odd multiples of 21 since $42\mid h,G$.
At such inputs $16\mid hF_P$ since $4\mid h$ and the factors for
3 and 7 have even numerators. Also $4\mid\varphi$. In particular
$Y(t'+1)$ is even. Divide by two and reduce modulo two. The resulting
integer $Y(t'+1)/2-Y(t')$ reduces to
$\Delta_G\Delta_h\Delta_R\varphi(y+kh+lR)/4$ at length $m$,
or $\Delta_G\Delta_h\varphi(y+kh)/4$ at $L$, where signs
are immaterial in the residue field.

Summing over $k,l$ telescopes $h,R$ to $Mh,MR$ (only $Mh$
at $L$). Every surviving argument has exact 7-adic valuation $c$.
For an odd multiple of 21 with this valuation the quarter-totient
is odd precisely at $3^{s'}7^c$, by multiplicativity. All final
arguments lie in $[2.58,2.68]X$ since $M(h+R)=o(X)$, so the
only candidate is $z$. The diagonal has exactly one occurrence
and $u>v$ has none, giving a unit upper triangular matrix.

## 2. Two reductions of the first harmonic

For exponent $d=1,2$ write $N_d(s)=(1-f(s))/(1-\zeta^d)$ in
the exponential case and replace the denominator by
$1-\cos(2\pi d/Q)$ in the cosine case. Whenever $d\mid Y(s)$
this is integral in $\mathbb Z[\zeta]$ and reduces to $Y(s)/d$
at $(1-\zeta)$, with residue field $\mathbb F_2$ since the
cyclotomic polynomial takes value two at one. This follows from the Laurent geometric sum in $\zeta^d$ or
its product with its conjugate. Hence
$$
 \left(\sum_{k,l}\big[N_2(t'+1)-N_1(t')\big]\right)_{u,v}
$$
has nonzero determinant. It matters that $N_2$ is used only at
$t'+1$. No reduction of a ratio with odd exponent is needed.

All these entries use **the same columns** of $H_f$. Take a column
offset $j_0=\lfloor.016X\rfloor$ and column indices $j_0-Dv$.
The row indices are
$$
 z-ih-m-1-\min I-j_0+Du+kh+lR+\epsilon,\qquad\epsilon=0,1.
$$
They lie between $.015X$ and $.021X$ eventually, and both index
ranges fit the half-scan. Each displayed sum is a fixed linear
combination of those rows of the matrix $\mathbf1-H_f$ restricted
to the chosen columns, with the two scalar normalization factors.
Thus $J\le \operatorname{rank}(\mathbf1-H_f)\le1+\operatorname{rank}H_f$.
For $f=\operatorname{ctr}(A_K)$ one can use the integer differences
directly, giving $J\le\operatorname{rank}H_f$.

## 3. From the rank to consecutive translates

Take $\delta=10^{-5}/(6\cdot7^{C+1})$. Suppose there were
a nonzero relation in (1) with last nonzero index $l\le d$.
Remove the last $d$ rows of $H_f$. Each remaining column $j\ge l$
is a linear combination of earlier columns by applying (1) with
start translated by $j-l$. Indeed the largest tested index is
at most $a+(n-d)+n+d\le b$. Hence the shortened matrix has rank
at most $l$, and restoring the rows costs at most $d$ in rank.
Thus $\operatorname{rank}H_f\le 2d$, contradicting $J-1>2d$.

This argument concerns exact relations. A single start can occur
along a whole diagonal, and there is no estimate here for the
least singular value. For the [omitted comparison](paired-alternating.md#1-statement)
$U_K=A_K-D_\infty^t(2r)+D_\infty^t(i)$, rationality would give
$e(A_K)=e(U_K)$ at every sufficiently large scale. The rank
calculation alone is compatible with this possibility.
