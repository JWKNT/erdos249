# Reconstructing an omitted block with a two-dimensional lattice

Let
$$
 S=\sum_{n\ge1}2^{-n}\varphi(n),\qquad
 T_i=\sum_{j\ge1}2^{-j}\varphi(i+j).
$$
For a window of $Y$ starts $n\in[X,X+Y)$, take either $Y=X$ or
$Y=\lfloor(\log_2 X)/4\rfloor$. Write $L=\ln\ln Y$.
We omit the entire block $n,\ldots,n+h$, with $h\sim L^2/2$.
A predictor reads exactly $r$ totients immediately before the block
and $r$ immediately after, where
$$
       r=\log_2 X-\frac{L}{2\ln 2}
                    (\ln L-\ln\ln L+O(1)).
$$
The same $h,r$ work at every start in the window.
The prediction for the zero residue uses the two exterior sums alone.
We score it against the actual omitted sum, counting abstentions
as errors.

* If $S$ is rational, for **all sufficiently large $X$** this
  predictor is correct at all but $o(Y)$ starts. At every start where
  the omitted weighted sum is divisible by the chosen modulus,
  it reconstructs that entire integer exactly.
* If $S$ is irrational, for the **short window** at unbounded
  $X$ it is wrong at **every** start. Even allowing an error of
  $2^h X^{1/3}$ and supplying the true residue as a hint would
  not give one correct prediction there.

Thus a positive fraction of errors along a sequence of short
windows is equivalent to irrationality. Whether this happens
is open. For the long window the modulus is larger, and there
is a separate [prediction at prime translates](#5-locating-a-prime-in-the-block).
These results concern exact weighted sums. They do not recover
the individual totients in a long omitted block.

## 1. Parameters and the lattice

Use the odd part of the [common divisor](prime-collisions.md#1-a-common-divisor-on-a-short-block)
at scale $Y$,
$$
 M=\prod_{3\le p\le L/(2000\ln L),\ p\ {\rm prime}}
   p^{\left\lfloor L/(p-1)-20\sqrt{(L/(p-1))\ln L}\right\rfloor},
 \qquad
 \ln M=L(\ln L-\ln\ln L+O(1)).
$$
Set
$$
   N=\left\lfloor\frac{\sqrt M}{L^{10}}\right\rfloor,\qquad
   r=\left\lceil\log_2\frac{XL^{20}}{\sqrt M}\right\rceil,\qquad
   Q=2^r,\qquad h_0=\lfloor L^2/2\rfloor .
$$
All assertions are for sufficiently large $X$. Choose the smallest
$h\ge h_0$ such that the lattice
$$
   \Lambda_h=\{(u,v)\in\mathbb Z^2:
                     v\equiv 2^{h+1}Q u\bmod M\}
$$
contains no nonzero point in $[-N,N]^2$. Its determinant is $M$.
Such an $h$ exists with $h\le h_0+2\lceil\log_2 N\rceil+1$.

Indeed if every $h$ in this range failed, take a point with
$1\le u\le N$ and $0<|v|\le N$ for each $h$. Neither coordinate
can vanish alone since $M$ is odd and $N<M$. At consecutive
indices $uv'-2u'v$ is divisible by $M$ and has size at most
$3N^2<M$. Hence $v'/u'=2v/u$. These ratios cannot keep doubling
in magnitude from at least $1/N$ to at most $N$ for that many
steps. This proves the bound and $h\sim L^2/2$.

## 2. The exterior test

Compute
$$
 A_n=\sum_{i=1}^r2^{i-1}\varphi(n-i)\bmod Q,\qquad
 B_n=\sum_{i=1}^r2^{-i}\varphi(n+h+i).
$$
Given a residue $c\bmod M$, look for a rational pair
$(x,y)=(z/b,w/b)$ with integers $z,w$, odd $1\le b\le L$,
satisfying
$$
 \begin{gathered}
  0\le x\le 3X,\quad B_n\le y\le B_n+4X/Q,\quad
                         z\equiv-bA_n\bmod Q,\\
                   2^{h+1}x-y\in c+M\mathbb Z .              \tag{1}
 \end{gathered}
$$
The zero test is (1) with $c=0$. Success means existence.
When successful, return $2^{h+1}x-y$ as the predicted sum.

There is at most one rational pair for a given residue, even
allowing $|x|\le 5XL^3$ and $|y-B_n|\le 10XL^3/Q$.
In fact for two pairs write
$$
       u=bb'(x-x')/Q,\qquad v=bb'(y-y').
$$
These are integers by the left congruence and the denominators.
Both have absolute value $\le20XL^5/Q<N$. Subtraction puts
$(u,v)$ in $\Lambda_h$, so both vanish. This is why the two
exterior lengths can be shortened together.

Write the omitted integer as
$$
 C_n=\sum_{j=0}^h 2^{h-j}\varphi(n+j)
       =2^{h+1}T_{n-1}-T_{n+h}.                              \tag{2}
$$
If $S$ is rational with odd part of the denominator $b$, then
$bT_i$ is integral for all sufficiently large $i$ and $b\le L$
eventually. The recurrence $T_i=2T_{i-1}-\varphi(i)$ gives
$bT_{n-1}\equiv-bA_n\bmod Q$. Also
$0<T_i\le i+2$ and $T_{n+h}-B_n=T_{n+h+r}/Q<4X/Q$.
Consequently (1) with $c=C_n\bmod M$ recovers the actual tails
$x=T_{n-1}$ and $y=T_{n+h}$, proving exact reconstruction.

## 3. Accuracy in the two cases

In either window the common divisor estimate gives
$$
       M\mid\varphi(n+j)\qquad(0\le j\le h)
$$
simultaneously for all but $o(Y)$ starts. For clarity, the
[integer proof](prime-collisions.md#1-a-common-divisor-on-a-short-block)
at scale $Y$ only counts residue classes of integers in an interval
of length $Y$. Its error of at most one per simultaneous class is
uniform in the initial point. It works also for shift zero by
translation. The auxiliary prime factors used there are all below
$Y$, and counting only these factors always gives a lower bound
on each valuation. There are $O(L^2)$ shifts, as required.
Thus in the rational case the prediction with $c=0$ is correct
except at $o(Y)$ starts.

Now suppose $S$ irrational. At unbounded integers $z$, with
$D_z=2^{\lfloor(\log_2 z)/2\rfloor}$, one has
$$
           \|u2^z S\|\ge1/(8D_z)\qquad(1\le u<D_z),          \tag{3}
$$
where the norm is distance to the nearest integer.
Indeed if $|u2^z S-a|<1/(8D_z)$ were possible for all large $z$,
consecutive choices would give $|2au'-a'u|<(4+1)/8<1$.
Then $a/(2^zu)$ would eventually be constant with limit $S$,
a contradiction.

Use $X=z+\lceil\log_2 z\rceil+2$ and the short window.
Throughout this window
$$
             0\le n-1-r-z\le(1/4+o(1))\log_2 z
$$
for large $z$ by the definition of $r$. Consider **any** pair
satisfying the first line of (1), whether or not its residue agrees
with (2). The identity $T_{n-1}=Q T_{n-1-r}-A_n\bmod Q$ and
the congruence for $bx$ give
$$
 \frac{b|T_{n-1}-x|}{Q}
   \ \ge\ \|b T_{n-1-r}\|
   \ =\ \|b\,2^{n-1-r-z} 2^z S\|
   \ \ge\ \frac1{8D_z}.
$$
Indeed the multiplier of $2^z S$ is a positive integer less
than $D_z$ since $b\le L$. Therefore $|T_{n-1}-x|\ge
X^{1/2-o(1)}$ while $|T_{n+h}-y|\le4X/Q=X^{o(1)}$.
The prediction differs from (2) by more than $2^h X^{1/3}$.
This proves the stated equivalence. Even one wrong prediction
at a start with $M\mid C_n$ at unbounded scales suffices.

Existence of a candidate in (1) and correctness of its returned
integer are different tests. This separation argument for an
irrational input allows candidates that give wrong answers.

## 4. Compatibility of nearby answers

If the zero test succeeds at $n$ and $n+d$ with
$1\le d\le\log_2 L$ and $M$ divides the totients at
$n,\ldots,n+d-1$ and $n+h+1,\ldots,n+h+d$, the answers are
consistent with exact recurrence across this shift. To see this
write $F_i(t)=2t-\varphi(i)$. Starting with the candidate at $n$,
advance $x$ through $F_n,\ldots,F_{n+d-1}$ and $y$ through
$F_{n+h+1},\ldots,F_{n+h+d}$ in this order.

The resulting pair satisfies the congruences at $n+d$, since
$A_{n+1}=2A_n+\varphi(n)\bmod Q$ and the steps preserve the
zero residue in (1) modulo $M$. Its first coordinate has size
$O(X2^d)$ by summing the geometric weights, and the second differs
from $T_{n+h+d}$ by at most $4X2^d/Q$. Thus both belong to the
enlarged bounds of Section 2, forcing equality with the candidate
at $n+d$. Compatibility on short runs alone does not justify
identifying these values with the actual tails.

## 5. Locating a prime in the block

Use $Y=X$. In addition to the zero test try (1) with the
$h+1$ residues
$$
        c_j(n)=2^{h-j}(n+j-1)\bmod M\qquad(0\le j\le h).     \tag{4}
$$
Use only the exterior sums and $n\bmod M$, with the parameters
fixed at scale $X$. If exactly one hypothesis succeeds return its
index (or the zero hypothesis) and its predicted integer.

**Consequence of rationality.** At all but $o(X)$ starts the unique
answer is the zero hypothesis. For **each** prescribed offset
$j\in[0,h]$, among starts with $p=n+j$ prime, all but $o(X/\ln X)$
have unique answer $j$. Both predictions include the correct
integer $C_n$. The exceptional estimate is uniform in $j$.
This is a statement about two different samples. It does not bound
the false-positive count among all starts by $o(X/\ln X)$.

Indeed in the prime sample almost all these primes satisfy
$M\mid\varphi(n+i)$ for all $0\le i\le h$ other than $j$, by the
[prime form of the block estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block).
Translating the sample interval by $j$ changes at most $O(L^2)$
endpoints. Hence $C_n\equiv c_j(n)$, since $\varphi(p)=p-1$.
Together with Sections 2–3 this gives existence of the indicated
answers. We prove that competing answers are rare **without**
any assumption on $S$.

### Bounding the common factors of slopes

Uniformly for $1\le d\le L^2$,
$$
                 (M,2^d-1)=M^{o(1)} .                       \tag{5}
$$
To see this, fix $0<\delta<1$. The primes $p\le L^\delta$
contribute at most $L(\delta\ln L+O(1))$ to the logarithm by
$\sum_{p\le t}(\ln p)/(p-1)=\ln t+O(1)$. In a dyadic interval
$U<p\le2U$ above that cutoff, the multiplicative order $a$ of
two modulo any contributing prime divides $d$. There are at most
$L^{o(1)}$ choices by the elementary divisor bound. For $a\le
\sqrt U$ the prime divides $2^a-1$, giving $O(\sqrt U)$ choices.
For $a>\sqrt U$ the prime is one modulo $a$, again giving
$O(\sqrt U)$ choices. Thus the sum of $(\ln p)/(p-1)$ over all
larger contributing primes is $O(L^{-\delta/2+o(1)})$. Multiply
by $L$, then let $\delta$ tend to zero to get (5).

### Counting ambiguous answers

For two different hypotheses write their difference as $an+d_0$
before reduction. Its nonzero slope is a signed power of two or
a difference of two distinct powers of two. If both succeed, the
subtraction of Section 2 gives integers $|u|,|v|\le N$ with
$$
            2^{h+1}Qu-v\equiv bb'(an+d_0)\pmod M .           \tag{6}
$$
For fixed $b,b'$ let $g=(M,bb'a)\le L^2 M^{o(1)}=M^{o(1)}$
by (5). For each $u$ the possible $v$ fall in one class modulo
$g$, so only $O(N^2/g)$ pairs are possible, since $g<N$ eventually.
For each pair (6) restricts $n$ to one class modulo $M/g$.
Thus at most $O(XN^2/M)$ integers occur. When $n+j$ must be
prime we get instead
$$
          \ll \frac{X N^2}{M\ln X}\frac{M/g}{\varphi(M/g)}
          \ll \frac{X N^2 \ln L}{M\ln X}
$$
by [Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
and Mertens, since $M=X^{o(1)}$ and its prime factors are at most
$L$. Nonunit classes cannot contain the primes in this range.
Summing over $O(L^2)$ denominator pairs and $O(L^4)$ hypothesis
pairs proves the claimed negligible counts since $N^2/M\le L^{-20}$.

The congruence screen in (6) is itself independent of all
the totients. Hence one can discard every potentially ambiguous
start in advance. No lower bound on actual prediction errors
at unbounded scales is proved here without assuming irrationality.

## 6. Finite checks

The [standard-library script](experiments/outside_lattice.py) checks
[24 small parameter choices](experiments/outside_lattice.tsv) on four
intervals. Run `python3 -B experiments/outside_lattice.py --check`.
These are finite variants, since the asymptotic common divisor is
unavailable at these sizes. Take $X=2^k$ with $k=12,14,16,18$,
$r=k-1,k,k+1$, $h=1$ and odd denominators through $b_{\max}=1,3$.
At each start in $[X,2X)$ the omitted sum is
$2\varphi(n)+\varphi(n+1)$.

Use the sharper finite boxes $0\le x\le 2X$ and
$0\le y-B_n\le(2X+h+r+1)/Q$ from the tail bounds.
Choose the least odd $M\ge3$ with no nonzero lattice point in
the rectangle
$$
  |u|\le b_{\max}^2(2X)/Q,\qquad
  |v|\le b_{\max}^2(2X+h+r+1)/Q .
$$
Direct enumeration in $u$ tests this, including $u=0$.
This makes the candidate unique for each residue by exactly
the subtraction in Section 2. The script computes the possible
answers for all residues using only the exterior sums before
consulting the two omitted values.

| Input residue | No candidate | Incorrect integer | Exact integer |
|---|---:|---:|---:|
| Zero | 1,732,635 | 356,325 | 0 |
| Actual residue | 1,731,171 | 357,775 | 14 |

The counts include the same start at multiple settings.
A second calculation with the whole block verifies the 14 exact
cases. In detail put $F=Q C_n+Q B_n$. For each admissible $b$
an exact answer requires an integer $z\equiv-b A_n\bmod Q$,
$0\le z\le 2Xb$, with
$$
          0\le 4Qz-b F\le b(2X+h+r+1).
$$
This is also sufficient with the true residue by taking
$w=4z-bC_n$. These small moduli have no guarantee that most
omitted sums are divisible by them. Neither count is evidence
of an asymptotic error bound.
