# A uniform tail bound for the smooth part on a row progression

## 1. Statement

Use the progression of [Large Factor §1](paired-intact-large-factor.md).
Thus $m=\lfloor\log_2 X\rfloor+1$, $\Pi=\prod_{p\le m/10}p$,
$d_0=4p_*\Pi$ with the step prime $p_*\in[m^3,2m^3]$ or $p_*=1$, and
$r$ is uniform on any $N=\lfloor X^{.8}\rfloor$ consecutive
rows. Write
$$
       z=z_*+d_0r\in[X,5X],\qquad g=(z_*,d_0),\quad W=z/g .
$$
Translating the row interval changes $z_*$ by a multiple
of $d_0$ and leaves $g$ unchanged. The case $p_*=1$ satisfies
the same hypotheses (3) of Large Factor, including the
prime-power condition on the reduced stride. Its proof
of (4) and the terminal strip estimate therefore apply.

Put $\kappa=.1/\ln 2$ and let $n_d$ denote the full
$X^{d/2}$-smooth part of $W$, including multiplicities. Define
$$
   C_1(d)=gX^{.999-2\max(.2,\kappa+d/2)-2d}.
$$
For each fixed $d_*$ in the table and any $0\le d\le d_*$
we have, uniformly over all allowed progressions,
$$
       \boxed{\displaystyle
       \limsup_{X\to\infty}\Pr(n_d>C_1(d))<E(d_*).}           \tag{1}
$$

| $d_*$ | $E(d_*)$ |
|---:|---:|
| .136 | $3.30\cdot10^{-4}$ |
| .135 | $2.68\cdot10^{-4}$ |
| .130 | $8.65\cdot10^{-5}$ |
| .125 | $2.45\cdot10^{-5}$ |
| .120 | $5.93\cdot10^{-6}$ |
| .114 | $8.57\cdot10^{-7}$ |
| .1131 | $6.26\cdot10^{-7}$ |
| .1121 | $4.37\cdot10^{-7}$ |
| .110 | $2.19\cdot10^{-7}$ |
| .100 | $5.77\cdot10^{-9}$ |
| .090 | $5.32\cdot10^{-11}$ |
| .080 | $1.10\cdot10^{-13}$ |
| .070 | $2.45\cdot10^{-17}$ |
| .0601 | $1.98\cdot10^{-22}$ |
| .0591 | $4.66\cdot10^{-23}$ |
| .05575 | $2.35\cdot10^{-25}$ |
| .050 | $3.72\cdot10^{-30}$ |
| .040 | $1.98\cdot10^{-42}$ |

Only the event probability is estimated here. In a row sum
normalized by $N$ with weights bounded by one, imposing or
removing the restriction $n_d\le C_1(d)$ costs at most this
probability, even on a subinterval.

## 2. Limiting law

By monotonicity of both the prime cutoff and the event, take
$d=d_*$. Write $b=d_*/2$ and pass to any subsequence on which
$1-\log_X g$ tends to $A$. We have $.855\le A\le1$ since
$d_0=X^{\kappa+o(1)}$. For each prime factor $q>X^b$ of $W$
record $v=\ln q/(b\ln X)$. Repeated primes in this range
have probability $o(1)$ by summing $1/q^2+O(1/N)$ up to
$\sqrt{5X}$, since these primes are coprime to the stride.

By [Large Factor §§2 and 5](paired-intact-large-factor.md#5-the-law-of-the-largest-factor),
the mean sum over ordered distinct $k$-tuples of such labels
converges, on boxes or sets cut out by fixed linear inequalities,
to the measure
$$
        \mathbf1_{v_i>1,\ \sum v_i\le A/b}
                   \prod_{i=1}^k\frac{dv_i}{v_i}.
$$
Indeed (4) there counts the tuples in boxes with product up to
$X^{1-\log_X g-\epsilon}$. The terminal strip estimate of §5
discards the rest with vanishing cost as $\epsilon\downarrow0$.
The reciprocal prime sums converge by Mertens' theorem, and
subdivision gives the additional inequalities since boundary
hyperplanes have zero measure.

To obtain exactly $k$ labels, exclude every further label by
inclusion and exclusion, and divide by $k!$ when testing symmetric
functions. All sums are finite with lengths bounded in terms of
$b$. The alternating integrals in the additional labels give
Dickman's function $\mathcal D(A/b-\sum v_i)$ by the last
calculation in Large Factor §5. Thus for
$$
        T=\frac{\ln n_{d_*}}{b\ln X}
                = A/b-\sum v_i+o(1)
$$
the limiting law has an atom $\mathcal D(A/b)$ at $A/b$
from $k=0$, and otherwise density
$$
       \mathcal D(t)\mathcal W(A/b-t)\quad(0<t<A/b),\qquad
       \mathcal W(v)=\sum_{k\ge1}
       \frac1{k!}\left(\frac{\mathbf1_{[1,\infty)}(v)}v\right)^{*k}.
$$
Here $*k$ denotes the $k$-fold additive convolution.
The series for Buchstab's function $\mathcal W$ is locally
finite. Multiplying by $v$ and using symmetry among the
convolution variables gives $v\mathcal W(v)=1$ on $[1,2]$
and
$$
       v\mathcal W(v)=1+\int_1^{v-1}\mathcal W(u)\,du
                        \qquad(v\ge2).
$$
In particular $\mathcal W\le1$ everywhere and $\mathcal W\le.57$
from two onwards. On $[2,3]$ the latter follows by maximizing
$1+\ln(v-1)-.57v$, whose largest value is
$-\ln(.57)-.57<0$. The recurrence then propagates this bound
one unit interval at a time using $(v\mathcal W(v))'=\mathcal W(v-1)$.

## 3. Numerical certificate

Since $\kappa<.144270$ and $g\ge1$, the event in (1) requires
$T>s/b$ where
$$
         s=.999-2\max(.2,.144270+b)-4b .
$$
This threshold lies below the atom. For
$t\le .855/b-2$ use $\mathcal W(A/b-t)\le.57$, and for
larger $t$ use the bound one. By monotonicity of $\mathcal D$
every subsequence as above gives the same upper bound
$$
    .57\int_{s/b}^{.855/b-2}\mathcal D(t)\,dt
      +\int_{.855/b-2}^{1/b}\mathcal D(t)\,dt
      +\mathcal D(.855/b).                                   \tag{2}
$$

The [integer certificate](experiments/paired_late_tail.py)
checks (2) against every entry of the table with rational
arithmetic. To see the rounding direction, use
$u\mathcal D(u)=\int_{u-1}^u\mathcal D(t)\,dt$ for $u>1$,
which follows from the Dickman differential equation and
$\mathcal D=1$ on $[0,1]$. With $M=10000$ and $S=10^{75}$,
put $D_j=S$ for $0\le j\le M$ and
$$
             D_j=\left\lceil
                \frac1j\sum_{i=j-M}^{j-1}D_i\right\rceil
                         \quad(j>M).
$$
The left endpoint rule gives $D_j/S\ge\mathcal D(j/M)$
inductively. In (2) round the initial point and the split
point down to the mesh, the final endpoint up, and the
atom argument down. Decreasing the split point enlarges
the portion with coefficient one. Use the same left endpoint
rule for both integrals. The resulting rational upper bounds
are strictly below the displayed values.
