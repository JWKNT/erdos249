# An independent denominator certificate from a Lambert sum

Let $S=\sum_{k\ge1}2^{-k}\varphi(k)$. The
[integer calculation](experiments/lambert_certificate.cpp) uses a Möbius expansion and
two enclosing fractions of determinant one. If $S$ is rational,
its positive denominator exceeds $2^{50{,}000{,}024}$. For every integer $i$
and $1\le j\le2^{50{,}000{,}024}$ the calculation gives
$|jS-i|>2^{-50{,}000{,}026}$. Irrationality remains open.

## 1. Exact prefix by odd indices

For an integer bit target $B$ set $N=2B+128$ and
$t=\sum_{k=1}^N 2^{N-k}\varphi(k)$. From
$\varphi(k)=\sum_{d\mid k}\mu(d)k/d$ we have
$$
 t=\sum_{\substack{d\le N\\d\ {\rm odd}}}\mu(d)
       \sum_{1\le j\le N/d} b_j 2^{N-dj},
 \qquad b_j=
       \begin{cases} j & j\ {\rm odd},\\ j/2 & j\ {\rm even}.
       \end{cases}
$$
Indeed $\mu(2d)=-\mu(d)$ for odd $d$ and $\mu(4d)=0$.
The series in $y=2^{-d}$ inside the sum, before truncation
and scaling, is $y/(1-y)^2-y^2/(1-y^2)^2$.

The program sieves only the odd Möbius coefficients. At each
odd prime it negates the coefficients of the odd multiples
and sets those of multiples of the square to zero. Each
composite odd index has been marked by a smaller prime when
it is reached. For each nonzero coefficient the inner sum
is deposited directly into buckets of 32 consecutive binary
positions. No list of totients is computed.

The buckets use unsigned arithmetic modulo $2^{64}$. This is
exact here because after all contributions the bucket value is
a sum of at most 32 totients with their local powers of two.
It lies between zero and $N(2^{32}-1)$. The carry from a
preceding bucket is at most $N$ by induction. Thus for
$N\le100{,}000{,}128$ the recovered bucket with carry is below
$2^{64}$. The sieve and loop indices also fit in 32 bits,
since the square loop is entered only at $p^2\le N$ and
increments can take an index at most to $2N$.

## 2. Bracket and integer checks

The tail satisfies
$$
                    t<2^N S<t+N+2
$$
by $0<\varphi(N+j)<N+j$ and geometric summation. For
positive $q,s$, the program verifies
$$
   qr-ps=1,\qquad
   L=qt-p2^N>0,\qquad U=r2^N-s(t+N+2)>0 .
$$
Consequently $p/q<S<r/s$. It also verifies the bit bounds
$$
               2^E<q+s,\qquad \min(L,U)\ge2^{N-D}.
$$
These imply
$$
         \boxed{\quad |jS-i|>2^{-D}
                      \quad(1\le j\le2^E,\ i\in\mathbb Z).\quad}
$$
Indeed write $(i,j)=a(p,q)+b(r,s)$ with $a,b$ integers by
the determinant. Since $0<j<q+s$, one coefficient is positive
and the other nonpositive. The two terms in
$a(qS-p)+b(sS-r)$ therefore have the same weak sign, and
at least one has magnitude strictly above $2^{-D}$. This
also proves that every possible positive rational denominator
is at least $q+s>2^E$.

For the search start with $x=t-2^N$ and $y=2^{N+1}-t$.
The code reduces the larger positive remainder by subtracting
multiples of the smaller and retains the matrix
$$
       \begin{pmatrix}a&-b\\-c&d\end{pmatrix}
$$
of these operations. With this sign convention the candidate
fractions are $(a+2b)/(a+b)$ and $(c+2d)/(c+d)$. A recursive
block of steps uses leading bits, checking the two full
residual signs and strict decrease before acceptance. An
unsuitable block falls back to one exact Euclidean step.
The search stops at a bit threshold. Its choice of steps
does not enter the proof, which uses the exact checks above.

## 3. Reproduction

Use C++17 with 64-bit unsigned long, GMP with its C++ bindings
and OpenSSL libcrypto. From the repository root,
run

~~~sh
c++ -O3 -std=c++17 experiments/lambert_certificate.cpp -o /tmp/lambert_certificate $(pkg-config --cflags --libs gmpxx libcrypto)
env MallocLargeCache=0 MallocMediumZone=0 MallocNanoZone=0 /tmp/lambert_certificate 1000000
env MallocLargeCache=0 MallocMediumZone=0 MallocNanoZone=0 /tmp/lambert_certificate 50000000
~~~

The environment variables limit allocator caching on macOS.
The smaller run also checks the low depths used in Section 4.
At $N=2{,}000{,}128$ its prefix numerator has SHA-256
`98ac085ea08402473366573b2f42c42ad88b6c14a1883d865c1b19683cedd117`,
matching the original certificate. Digests use unsigned
big-endian bytes with no leading zero bytes. They identify
the run and are independent of the integer inequalities.

The $50{,}000{,}000$-bit run took 33.25 seconds on arm64 macOS.
The measured maximum resident set was 163,381,248 bytes with
the allocator settings above. The output was

~~~
terms = 100000128
prefix numerator | 100000129 bits | SHA-256 d595b5a0d4d4d40500d5e57a5e7b2c9a88514eb4a6ffffd85036d9de5647f85c
p | 50000016 bits | SHA-256 4770ed23da61508bfb410d0aeb86ba4713f7f596eb91628bc6a8db3be5f6e798
q | 50000016 bits | SHA-256 f883ee3a1f039656974c4b5d816c2c2c1726ff9fe8e3bbfa979b064d9a4f5a20
r | 50000026 bits | SHA-256 ea164e1fa4b6d71f4d52f2289cb83c7fbcc74ead63a160933e985d2d8f24f6de
s | 50000025 bits | SHA-256 0cc3a0963150286567144f00836de037c384581e94ee7fc1919132160643a932
Verified p/q < S < r/s with q*r - p*s = 1.
Verified |j*S-i| > 2^(-50000026) for all integers i and 1 <= j <= 2^50000024.
If S is rational its positive denominator exceeds 2^50000024.
Verified binary-factor ranges from 85 through 24999886, 131072, 364816 respectively.
~~~

## 4. Consequences for the binary factor

For the exact relations and row bounds of Sections 3 and 4 of
[the binary-factor note](binary-factor.md), these calculations extend the finite
exclusions as follows. The order matches the last line of
the program's output.

| Hypotheses | Verified depths |
|---|---|
| Section 3, including its coefficient bounds | $32\le K\le24{,}999{,}886$ |
| Section 4 with $1\le d\le K$ | $32\le K\le131{,}072$ |
| Section 4 with $1\le d\le4\lceil\log_2 K\rceil$ | $32\le K\le364{,}816$ |

Write $h=\lceil\log_2 K\rceil$. For the first row use
$2K+1+10h\le E$ and $K^4-5K\ge D$. For the other two
rows the upper bound for the multiplier exponent is
$L=7h(K+2d)+4K$. It suffices to have $L\le E$ and
$K^4-L\ge D$. In every case the existing propagation
inequality would contradict the strict separation in
Section 2.

On $32\le K\le84$ use $(E,D)=(1{,}000{,}016,1{,}000{,}018)$
from the small run. From $K=85$ use
$(E,D)=(50{,}000{,}024,50{,}000{,}026)$ from the large run.
For the second and third rows substitute the right endpoint
value $h_*$ in the bounds $(21h_*+4)K$ and
$(7h_*+4)K+56h_*^2$ respectively. On the larger ranges
these give $47{,}316{,}992$ and $50{,}000{,}008$ at the
right endpoints. In the first row the exponent there is
$50{,}000{,}023$. The code checks all right endpoints,
the left endpoint lower bounds, and monotonicity of the
quartic minus each linear bound. These are finite exclusions
for the indicated relations only.
