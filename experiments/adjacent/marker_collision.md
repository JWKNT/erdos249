# Same earlier fraction, different positions for 107

The following two pairs were found by enumerating small gaps and
matching earlier fractional parts at $X=2^{24}$. They use the
same signs $+1,-1$, depth $K=16{,}777{,}226$, gap $d=10$, delay
$A=16$ and exponent $M=1$. Write the two starts as $n<w$.

| Start $b$ | $b/10$ | $(b+10)/20$ | Equal totient | $b-1-K$ | Where 107 divides |
|---:|---:|---:|---:|---:|---:|
| 36,267,730 | 3,626,773 | 1,813,387 | 14,507,088 | 19,490,503 | $b+d+A+1$ |
| 48,384,730 | 4,838,473 | 2,419,237 | 19,353,888 | 31,607,503 | $b+d+A+2$ |

The two factors in columns two and three are primes $p$ and
$(p+1)/2$. Hence $\varphi(b)=4(p-1)=\varphi(b+10)$ by
multiplicativity. Both left current entries are primes $3\bmod4$
and both right half-totients are even. The prefix levels at
$b-1,b+d-1$ are 2 and 4 in each row, giving first splits at 2
and 3 on consecutive depths. Also $420\mid w-n$, so the earlier
blocks agree in divisibility by $2,3,5,7$ at every corresponding
position. Neither includes a multiple of 107.

## What the two blocks give

Put $a_i=\varphi(i)/2$, $s_j=\sum_{i\ge1}2^{-i}a_{j+i}$ and
$$
 V(b)=\sum_{i=0}^{A}2^{-i-1}(a_{b+i}-a_{b+d+i}),\qquad
 R(b)=\frac{s_{b+A}-s_{b+d+A}}{2^{A+1+M}} .
$$
The earlier sums agree **exactly modulo one** after normalization,
$$
       \{-V(n)/2^M\}=\{-V(w)/2^M\}=\frac{96427}{131072}.
$$
For the later sums the 64-term approximations have fractional
parts $0.04121356031838\ldots$ and $0.25308809311679\ldots$.
The absolute error in each $R(b)$ is at most
$(b+d+A+66)/2^{66+A+M}$ by the geometric sum and $a_j\le j/2$.
These figures use all the actual later terms. The two starts
are far apart and many other factors change besides 107.
This is a finite check of the comparison, outside the common
short interval in [the construction](../../marker-words.md).

## An odd-denominator consequence

Since $(s_{b-1}-s_{b+d-1})/2^M=V(b)/2^M+R(b)$, subtracting
the two identities cancels the earlier sums modulo one.
Set $\theta=\{R(w)-R(n)\}$. For
$S=\sum_{j\ge1}\varphi(j)2^{-j}$ one gets
$$
 \theta\equiv
   2^{n-M-2}(2^{w-n}-1)(1-2^d) S\pmod1 .
$$
Indeed $s_v\equiv 2^{v-1}S\bmod1$ for $v\ge3$ and
$s_{b-1}/2^M\equiv s_{b-1-M}\bmod1$ here, because the
prefix at $b-1$ vanishes modulo $2^M$. The same holds at $b+d-1$.

If $S$ has reduced denominator $2^a q$, $q$ odd,
$a\le36{,}267{,}727$, it follows that
$$
       \boxed{\displaystyle
       \frac{q}{\gcd(q,(2^{10}-1)(2^{12{,}117{,}000}-1))}
                    \ \ge\ 672{,}644{,}603 .}
$$
To check the number, the verified interval for $\theta$ is centered at
$$
 \frac{256140593218789889679791}{1208925819614629174706176}
 \quad\text{with radius}\quad
 \frac{21163161}{2417851639229258349412352}.
$$
It contains the middle fraction below and lies strictly between
the outer two.
$$
 \frac{121653130}{574175331}
   < \frac{20863131}{98469272}
   < \frac{128704442}{607455933}.
$$
The adjacent determinants equal one. A rational strictly between
two such neighbors has denominator at least the sum of theirs,
by adding the two positive cross-product bounds after scaling
to a common denominator. The middle denominator is even.
The smaller sum is $672644603$ and the left mediant actually
lies in the interval with that odd denominator.

Run `python3 -B experiments/adjacent/check_marker_collision.py` for
the [exact verification](check_marker_collision.py). The finite bound
allows arbitrarily large denominators. To force a contradiction
from the cancellation alone it would suffice to produce such
collisions with separated later fractions at unbounded starts,
where either the gap or the distance between starts eventually
takes multiples of every fixed positive integer.
