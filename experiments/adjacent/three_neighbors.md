# Exact minima for three possible neighbors

This checks the [three-neighbor inequalities and finite obstruction](../../three-neighbors.md)
at individual primes. Run from the repository root with Python 3.9 or newer.

```sh
python3 -B experiments/adjacent/three_neighbors.py
python3 -B experiments/adjacent/three_neighbors.py --table > /tmp/three_neighbors.tsv
diff -u experiments/adjacent/three_neighbors.tsv /tmp/three_neighbors.tsv
```

Each [row](three_neighbors.tsv) gives a minimum-height pair, a legal depth
$K$ with odd pairing, and any initial obstruction $h/D$. The table includes
all primes $p\equiv3\bmod8$ in $(2.47X,2.50X]$ with even half-totients
at $p-1,p-2,p+1$ and with the two numerical filters
$$
     \gcd(W_1,W_2,W_f)\ge X^{11/320},\qquad
     \operatorname{lcm}(W_1,W_2,W_f)\ge X^{331/160}.
$$
Here $a_j=\varphi(j)/2$, $W_1=a_p$, $W_2=a_p+2a_{p-1}$ and
$W_f=a_{p+1}$. We took constant one for the lcm threshold.
These are tests of the local identities. We do not assume the
asymptotic cluster theorem holds at these small scales.

## Results

Use $D_{\max}=\lfloor\sqrt{(X-1)/2}\rfloor$ to stress the test
with a larger range of denominators than in the theorem. Minimize
$\max(A,B)$ over $i\in\{p-1,p-2,p+1\}$ and coprime positive
$A,B$ with $A$ odd, requiring
$$
         |A s_p-Bs_i|<1/D_{\max},\qquad
         s_n=\sum_{j\ge1}2^{-j}a_{n+j}.
$$

| $X$ | $D_{\max}$ | primes | smallest height | median | largest height | candidates at $k_0$ |
|---:|---:|---:|---:|---:|---:|---:|
| 65,536 | 181 | 13 | 72,269 | 1,290,448 | 6,590,621 | 4 |
| 262,144 | 362 | 47 | 874,297 | 16,822,859 | 55,176,891 | 8 |
| 1,048,576 | 724 | 165 | 3,445,297 | 174,233,855 | 1,055,409,167 | 34 |

All 225 primes gave a pair. The chosen partner was $p-1$ in 56
rows, $p-2$ in 89, and $p+1$ in 80. At $p=2{,}596{,}123$ the
minimum used $i=p-2$, $A=3{,}445{,}297$, $B=3{,}273{,}641$ and
$K=1{,}048{,}580$. The error is strictly below $1/724$.

At $k_0=\lceil2\log_2 X\rceil$, 179 primes had no candidate
in (7). Of the remaining 46, the counts failing at the first
through fifth extra bits were respectively **23, 13, 6, 2, 2**.
The two longest survivors occurred at $p=650779$ and $2615051$.
Each candidate was tested by extending the *same* $h,D$. This
finite calculation does not bound the survival time in general.

## Why the minima are exact

For $b=112$ the integer $P_n=\sum_{j=1}^b 2^{b-j}a_{n+j}$ gives
$$
           0\le 2^{b+1}s_n-2P_n\le n+b+2
$$
by summing the geometric tail with $a_j\le j/2$. Set
$T=\lfloor X^{63/32}\rfloor$ and
$C=D_{\max} T (p+i+2b+4)$. For each partner use
$x=2D_{\max}P_p$ and $y=2D_{\max}P_i$.
Every true solution of height at most $T$ satisfies
$|Ax-By|<2^{b+1}+C$. Find the minimum for this wider window,
then verify $|Ax-By|+C<2^{b+1}$ for the output, which suffices
for the real tails. The script stops if this verification fails.
The winning height is always below the cap.

The integer search starts with vectors $L=(1,0)$ and $R=(0,1)$,
whose signed errors are $u,-v$ with $u,v$ at least the window
width $w$. Their determinant is one. Every remaining candidate
is a positive integer combination of them. If $u-v\ge w$,
the vector $L+R$ and the whole cone between $L$ and $L+R$ have
errors at least $w$. Replace $L$ by $L+R$, batching equal steps
by division. The negative case is symmetric.

Once $M=L+R$ is inside the window it is coordinatewise minimal.
If its first coordinate is odd we are done. Otherwise both
endpoints have odd first coordinates by the determinant.
If $M$ has zero error, only multiples of $M$ can work, which
all fail parity. For nonzero error only the side with endpoint
$P$ of opposite sign can work. All candidates there are
$sP+tM$ with positive integers $s,t$. The smallest possible $t$
occurs at $s=1$ and is the first positive integer with
$t\,|\mathrm{error}(M)|>|\mathrm{error}(P)|-w$. This step
cannot overshoot since $|\mathrm{error}(M)|<w$. It gives a
primitive pair with odd first coordinate and minimizes both
coordinates. The script also checks this search by exhaustive
enumeration for small inputs.
