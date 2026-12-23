# Adjacent weighted pairs at powers of two

The [nearest-parity scan](dyadic.py) tests the dyadic construction in
the [adjacent criterion](../../adjacent-criterion.md) for all
$11\le j\le50$. With $1\le\ell\le j$, the best relative error
was below $1/j$ in **36 of 40** cases. It missed at $j=23,28,39,41$.

## What was minimized

Take $n=2^j$, $k=j-2$, $a_i=\varphi(i)/2$ and
$s_i=\sum_{r\ge1}2^{-r}a_{i+r}$. Write
$$
 x=s_{n-1},\qquad C=\sum_{i=1}^j2^{i-1}a_{n-i},\qquad
 t=\min(k,v_2(C)).
$$
For each positive integer $\ell\le j$, put $u=\ell 2^{k-t}$ and
choose $v$ nearest to $\ell x/2^t$ subject to
$v\equiv1-\ell (C/2^t)\pmod 2$. Write $w=2v-u$.
Since $a_n=2^k$, the coefficients $+v,-w$ at $n,n-1$ give
$$
 v A_{k+1}(n)-w A_{k+1}(n-1)\equiv uC+v2^k
              \equiv 2^k\pmod{2^{k+1}},
$$
where $A_m(i)=\sum_{r=0}^{m-1}2^r a_{i-r}\bmod 2^m$.
The relative error is
$$
 R_\ell=\frac{|v s_n-w s_{n-1}|}{2^{k+1}}
       =\frac12\left|\frac{\ell x}{2^t}-v\right|.
$$
Every tested $v,w$ was positive.

The scanner reduces each winner to coprime coefficients $v/d,w/d$
with $d=\gcd(v,w)$. At a strict minimum in any of the four lists
below, $d$ is a power of two. Indeed an odd prime divisor of $d$
also divides $\ell$, and dividing $\ell,u,v$ by that prime preserves
the parity condition, the list membership and the nearest choice.
This would lower the nonzero error. Dividing out $d$ and using
precision $m=k+1-v_2(d)$ preserves both the exact midpoint and the
relative error. In the scan $t<k$ always, so odd $\ell$ makes both
initial coefficients even. Even $\ell$ keeps the full precision.

For $X=\lfloor 2n/5\rfloor$ the program supplies a depth
$X\le K\le1.05X$ with both positions in $[K+3,2K+2]$. It chooses
an endpoint whose reduced coefficient is odd and requires its
current position to be prime $3\bmod4$ and the other current
half-totient to be even. This gives odd current pairing.

## Results

The medians and minima are rounded. Each list uses $1\le\ell\le j$.

| Multipliers | Scales below $1/j$ | Median minimum | Smallest minimum | Best $j$ |
|---|---:|---:|---:|---:|
| $\ell=1$ | 2 | 0.304948 | 0.01687319 | 27 |
| Odd | 32 | 0.019110 | 0.00243492 | 34 |
| Even | 31 | 0.016188 | 0.00027454 | 32 |
| All | 36 | 0.011986 | 0.00027454 | 32 |

At $j=32$, $t=1$ and $\ell=14$ give $v=9{,}401{,}927{,}585$,
$w=11{,}287{,}662{,}402$, $d=1$, $m=31$ and $K=1{,}717{,}986{,}993$.
The relative error is below $0.000274537$. The other minimum below
$1/j^2$ occurred at $j=30$, $t=3$, $\ell=30$, with error below
$0.001023$. At $j=44$, $t=4$, even $\ell=6$ gave an error below
$0.000861391$.

At the opposite extreme, $j=41$ gave $R_1>0.49899062$. Indeed, for
$S=\sum_i 2^{-i}\varphi(i)$ one has
$$
 R_\ell=\left\|\ell\,2^{n-t-3}S-\tfrac12\right\|,
$$
where the norm is distance to an integer. This follows from
$x+C\equiv 2^{n-2}S\pmod{2^{t+1}}$ and the prescribed parity.
At $j=41$ the phase is within $0.00100938$ of an integer, so
even the best of the 41 choices has error above $0.4586$.

The observed $t$ ranged from zero to nine. Its zeros were
$j=13,17,19,31$. In fact $t=0$ exactly when $2^j-1$ is prime:
odd $a_{n-1}$ would require $2^j-1=p^b$ with $p$ prime
$3\bmod4$ and $b$ odd. For $b>1$, $(p^b+1)/(p+1)$ is odd
and greater than one, impossible. The numerical results do not
show that the relative errors approach zero on any unbounded
sequence of exponents.

## Exact checks and reproduction

Run with Python 3 and a C++17 compiler in this directory.

~~~sh
python3 -B dyadic.py
python3 -B dyadic.py --tsv
~~~

The program compiles a temporary helper using [the local totient
routines](gap_segment.hpp). It computes every input totient by both
segmented sieving and trial division. The Python code uses integers
for every decision. If $z=\sum_{i=0}^{159}2^{159-i}a_{n+i}$, then
$$
             0<2^{160}x-z=s_{n+159}\le(n+161)/2 .
$$
The resulting intervals certify a unique nearest choice, disjoint
winning and competing errors, and the threshold counts. The code
also checks the reduced midpoint directly using both label sums.
In the TSV output, `v,w` are the original positive weights,
`divisor` gives $d$, `m` is the reduced precision, and the error
is between `lo/denom` and `hi/denom`.
