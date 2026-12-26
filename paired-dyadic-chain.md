# Testing every binary shift of one totient prefix

Let $S=\sum_{j\ge1}\varphi(j)2^{-j}$. For **each** of
$N=2\,000\,128$, $50\,000\,000$ and $100\,000\,128$, the
[calculation](experiments/paired_dyadic_chain.cpp) proves the following
finite estimate for all integers $0\le n\le N$ and $u$:
$$
 \boxed{\quad
 1\le |u|\le 2^{\lceil n/2\rceil-29}
 \quad\Longrightarrow\quad
 \|2^{N-n}uS\|_{\mathbb R/\mathbb Z}>2^{-\lfloor n/2\rfloor-3}.
 \quad}                                                        \tag{1}
$$
In particular a possible denominator $2^b u$ with $u$ odd and positive
satisfies $b+2\log_2 u>100\,000\,070$. Each bit of the power of two
increases the lower bound on $\log_2(2^b u)$ by half a bit until
the estimate is vacuous. The calculation gives no bound for an
unbounded sequence of $N$.

## 1. Integer lattice and exact data

Use the *same* integer $T=\sum_{j=1}^N2^{N-j}\varphi(j)$ for every
depth $n$ in one run. The lattice
$$
      \Lambda_n=\{(u,r)\in\mathbb Z^2:uT\equiv r\bmod 2^n\}
$$
has index $2^n$ by surjectivity. Start with the identity row basis
$B_0$ and let $d_n=2^{-n}B_n(T,-1)^{\mathsf T}$. At least one
entry is odd since $(0,2^n)$ belongs to this lattice. Swap the
corresponding row to the top, subtract it from the bottom row if
the second defect is odd, and double the top row. Both defects are
now even and the determinant has doubled. This gives a basis of
$\Lambda_{n+1}$ by the index, with new defects obtained by halving.
Further swaps and integer row additions preserve the basis. Floating
point only suggests which of these unimodular operations to perform.

A node processing $s$ steps needs the input defects modulo $2^s$.
After the first $\ell$ steps with cumulative integer matrix $A$, the
next input is $A d_n/2^\ell$ modulo $2^{s-\ell}$, independent of
the initial representatives. Thus the routine `visit` can process the
two halves successively and return the product of the second matrix
times the first. In a leaf of at most 32 steps unsigned wraparound
preserves all required bits. Each right shift discards one bit
after checking evenness. The final determinant and both residues
are checked again in full precision.

For each descending block ending at $H$ the sieve starts with
$\varphi(j)$ provisionally equal to $j$. It removes the fraction
$1/p$ at every multiple of each prime $p\le\sqrt H$, stripping all
copies of $p$ from a separate residual. A residual above one is
a single larger prime, whose fraction is removed as well.
Descending from $N$ it adds each totient to a carry, emits the low
bit and halves. The remaining carry belongs above the $N$ emitted
bits. The carry before halving is at most $2N$. Each signed product
plus one entry in a leaf fits in the signed 128-bit intermediate.
Narrowing checks the range, excluding the most negative signed
64-bit value so that absolute values are safe.

## 2. Bounding the basis despite rounding

Write $D=\operatorname{diag}(2^{13},2^{-13})$ and put
$b_n=2^{-\lfloor n/2\rfloor}B_n D$. Its absolute determinant is
one or two. The simulated point matrix $\widehat b_n$ uses units of
$2^{-46}$ and starts at $D$. Integer operations act on both
matrices identically. Truncating after division by two at even
depth $i$ adds an error $R_i$ of entry maximum at most $2^{-47}$.
At odd depth $R_i=0$. Multiplication on the left by the same
step matrices gives the exact identity
$$
     \widehat b_n-R_n=b_n(I+F_{n-1}),\qquad
     F_{n-1}=\sum_{i=1}^{n-1} b_i^{-1} R_i .
$$
Use $\|\cdot\|_{\max}$ for the largest absolute entry and
$\|\cdot\|_1$ for the maximum absolute column sum. Use $M=16768$ for the
two smaller runs and $M=8350$ for the longest. If all earlier
$\|b_i\|_{\max}\le M$, the adjugate formula gives the same bound
for their inverses. Hence
$$
       \|F_{n-1}\|_1\le 4M\cdot2^{-47}\cdot(N/2)<.012 .
$$
The program checks $\|\widehat b_n\|_{\max}\le P$ with $P=16510$
for the smaller runs and $P=8192$ for the longest. Consequently
$\|b_n\|_{\max}\le(P+2^{-47})/(1-.012)<M$, closing the induction.
The last error was split off to use only earlier inverse bounds.

For a nonzero $(u,r)\in\Lambda_n$, take its determinant with an
independent basis row. The magnitude is a positive multiple of
$2^n$ and multiplying both rows by $D$ preserves it. We get
$$
   \max(2^{13}|u|,2^{-13}|r|)
       \ge 2^{\lceil n/2\rceil}/(2M).
$$
Under the multiplier bound in (1), the second coordinate must
attain this maximum. Take $r=uT-2^n v$ for any integer $v$.
Since $0<2^N S-T<N+2$ and
$$
       \frac{2^{13}}{2M}-\frac{N+2}{2^{29}}>\frac18,
$$
we obtain (1).

## 3. Reproduction

With C++17, 64-bit long, a signed 128-bit integer type and GMP
including the C++ bindings, run from the repository root

~~~sh
c++ -O3 -std=c++17 experiments/paired_dyadic_chain.cpp $(pkg-config --cflags --libs gmpxx) -o /tmp/dyadic_chain
/tmp/dyadic_chain 2000128
/tmp/dyadic_chain 50000000
/tmp/dyadic_chain 100000128
~~~

| $N$ | Low 64 bits of $T$, hexadecimal | Peak fixed-point magnitude | First depth |
| ---: | --- | ---: | ---: |
| 2,000,128 | `d3e374fcdc9ea3c0` | 576460752303423488 | 0 |
| 50,000,000 | `f2e19e6934d9c910` | 1161758887744004068 | 33198899 |
| 100,000,128 | `e416fc91df24fe34` | 576460752303423488 | 0 |

The low bits are diagnostic. The proof uses the whole numerator.
For all three runs the entire integer also agreed with the output
of the [odd-index Möbius expansion](lambert-certificate.md).
