# Rare bits and many words in the Möbius prediction

Consider the [base-eight digit test](mobius-digit.md#2-a-finite-square-and-the-test).
Put
$$
 L=\ln X,\quad B=\ln L,\quad \rho=6/\pi^2,\quad
 Q_X=\operatorname{lcm}(1,\ldots,\lfloor\sqrt B\rfloor),\quad
 I_X=[\lceil .85X\rceil,\lfloor .88X\rfloor]\cap\mathbb Z.
$$
Use any $1\le g\le .025X$ divisible by $Q_X$. All the estimates
are uniform in the allowed gap, which may change at every scale.
The predicted parity at $n$ is
$$
     w_n=(\mu(n)-\mu(n+g))\bmod2
          =\mathbf1_{\mu^2(n)\ne\mu^2(n+g)}.
$$
For a sequence $u$ on $I_X$ write $p_u(k)$ for the number of
different consecutive words of length $k$ entirely in the scan.

## 1. Results

* Only $o(X)$ predicted bits are one. Nevertheless, for every
  fixed $0<c<\pi^2/9$ and $k\to\infty$ with $k\le cL/B$,
  $$
                      \log_2 p_w(k)=(\rho+o(1))k.              \tag{1}
  $$
  At fixed $k$ the eventual language is exact. A binary word
  occurs if and only if for every prime $p$ its ones miss some
  residue class modulo $p^2$.
* Let $r_n$ be the exact rounded output modulo eight of the digit
  test, using its fixed square $C_Y$ throughout the scan. Write
  $p_S(m)$ for the number of distinct length-$m$ blocks anywhere
  after the binary point of $S=\sum_{n\ge1}\varphi(n)2^{-n}$,
  using trailing zeros in case of termination. Unconditionally,
  $$
         p_w(k)\ \le\ 1+2p_r(k+1)\,p_S(3k+5)^2.                \tag{2}
  $$
  Thus if the binary expansion has zero entropy, meaning
  $\log p_S(m)=o(m)$, the actual output has at least
  $2^{(\rho-o(1))k}$ distinct words of length $k+1$.
  Conversely, an output exponent below $\rho$ by a fixed
  $\delta>0$ on any unbounded subsequence in (1) forces binary
  entropy at least $\delta/6$ bits per digit for $S$.
* If $S$ is rational, the actual output **parity** obeys (1),
  the rarity estimate and the exact fixed-length language.
  These statements also apply to the allowed perturbed readings
  in that case. An entropy deficit in the parity alone forces
  many misses, quantified in Section 5. We have no proof of
  such a deficit or of any discrepancy with the prediction at
  unbounded scales.

The word counts are about distinct blocks, without weighting
by frequency. The proof allows the two windows to overlap
when $g<k$. No information on correlations of Möbius signs
is required.

## 2. Upper bound and rarity

For $p^2\mid g$, the bit at $n+j$ vanishes if
$j\equiv-n\bmod p^2$. In particular this applies to every
$p\le B^{1/4}$. A one at $n$ therefore needs $p^2$ to divide
$n$ or $n+g$ for some $p>B^{1/4}$. The union bound gives
$O(X/B^{1/4}+\sqrt X)$ ones. For fixed $k$ the necessary
condition in Section 1 follows since missing a residue class is
automatic for $p^2>k$.

For growing $k$ put $Z=\min(B^{1/4},\ln k)$.
For fixed $n\bmod\prod_{p\le Z}p^2$ the number of available
positions in a word is
$$
 k\prod_{p\le Z}(1-p^{-2})+O(2^{\pi(Z)})=(\rho+o(1))k
$$
by inclusion-exclusion and the Euler product. There are
$\exp(O(Z))=2^{o(k)}$ choices for the residue of $n$.
This proves the upper bound in (1).

## 3. A squarefree count on a progression

Suppose $n$ ranges over one residue class modulo $M$ on an
interval of length $\asymp X$ with $n+v\in[1,2X]$ at all of
at most $2k$ specified offsets $v$. Suppose $M\le X^{2/3-\eta}$
for some fixed $\eta>0$, and $\omega(M)=o(L)$, where $\omega$
counts distinct prime factors. Assume all primes through $100k$
have their squares dividing $M$. We can keep $\gg X/M$ values of
$n$ with **no extra square divisor** at any specified offset,
in the sense that $p^2\nmid n+v$ for all $p\nmid M$.
Here $1\le k\ll L$, and the implicit constant in the lower
bound may depend on the interval length factor.

Indeed for $p\le X^{1/3}$ with $p\nmid M$, of the $N\asymp X/M$
parameters at most $N/p^2+1$ are forbidden per offset.
The total cost is at most
$$
        2kN\sum_{j>100k}j^{-2}+O(kX^{1/3})
                      \le N/50+o(N).
$$
For a larger prime put $n+v=mp^2$, $m\le 2X^{1/3}$. Write
$b$ for the fixed residue of $n+v$ modulo $M$, and $d=(b,M)$.
Since $p\nmid M$, necessarily $(m,M)=d$. For each such $m$ the
prime $p$ belongs to at most $4\cdot2^{\omega(M)}$ classes
modulo $M/d$, by solving the square-root congruence between units
after division by $d$. Indeed at each odd prime power there are
at most two roots and at a power of two at most four, by factoring
a difference of squares against one root.
Even counting integer candidates for $p$, the number of
possibilities per offset satisfies
$$
 \#\{(m,p)\}\ll 2^{\omega(M)}
       \sum_{\substack{m\le 2X^{1/3}\\d\mid m}}
             \left(1+\frac dM\sqrt{X/m}\right)
       \ll X^{o(1)}(X^{1/3}+X^{2/3}/M)
$$
Summing over the offsets still costs $o(N)$.

## 4. Assigning bits from right to left

Start the word at $n$ with $n,\ldots,n+k-1\in I_X$. First
impose $n\equiv0\bmod p^2$ for each prime $p\le100k$.
Let $E\subset[0,k-1]\cap\mathbb Z$ be the set of offsets $j$
at which neither $j$ nor $j+g$ is divisible by any of those
squares. For growing $k$ we have
$$
                       |E|=(\rho+o(1))k.                       \tag{3}
$$
Indeed use Section 2 through $Z$, where $p^2\mid g$, and lose
at most $2\sum_{Z<p\le100k}(k/p^2+1)=o(k)$ more offsets.

Choose a large fixed $A$ depending on $c$. Take primes $p$ in
$[AL,2AL]$ with $p^2\nmid g$. At most $L/(2\ln(AL))$ primes
there are excluded, and the prime number theorem gives
$(A+o(1))L/B$ primes before exclusions. Thus we can assign
a different such prime $p_j$ to each $j\in E$, all with
the **same sign** of the least absolute residue $b_j$ of
$g$ modulo $p_j^2$. They exceed $100k$ eventually.

For each $j\in E$ we have the option of imposing one further
congruence. For the positive sign impose $p_j^2\mid n+j$.
It affects no other offset on that side. If it affects $n+g+l$
on the other side, we must have $j-l=b_j$ since $p_j^2>2k$,
so $l<j$. For the negative sign impose $p_j^2\mid n+g+j$.
Any affected $n+l$ then has $l-j=b_j$, again $l<j$.
In particular a chosen square never divides both arguments at
its own slot. This also handles coincident arguments when the
two windows overlap.

Select any subset $U\subset E$ of options and use the Chinese
remainder theorem, imposing precisely these extra congruences.
The modulus is
$$
       M=\prod_{p\le100k}p^2\prod_{j\in U}p_j^2,\qquad
       \ln M=2|U|B+O_c(k).                                    \tag{4}
$$
Whenever $M\le X^{2/3-\eta}$, Section 3 gives $\gg X/M$ starts
with no other prime squares on either window, including none
of the unselected primes. At those starts the word is determined
by $U$. Distinct subsets give distinct words even on restriction
to $E$. In fact at the largest offset where the choices differ,
the selected side was free of earlier square conditions apart
from its own option, and the opposite side is the same in both
assignments. The bit therefore toggles.

For fixed $0<\alpha\le1/2$ with $2\alpha\rho c<2/3$, use
subsets of size $\lfloor\alpha|E|\rfloor$. Equations (3)–(4)
give the required fixed margin $\eta>0$. We get
$$
 \begin{aligned}
   \#\{\text{distinct words}\}&\ge 2^{(\rho h_2(\alpha)+o(1))k},\\
   \#\{\text{starts per such word}\}&\ge X\exp(-(2\alpha\rho+o(1))kB),
 \end{aligned}                                                  \tag{5}
$$
where $h_2$ is binary entropy in bits. This follows by Stirling's
formula and the progression count. At $\alpha=1/2$ it proves
the lower bound in (1), since $2/(3\rho)=\pi^2/9$.
For $c<1/(3\rho)=\pi^2/18$ we can even use **all** subsets
and realize every assignment of the $|E|$ coordinates.

For a fixed word whose support misses a residue at every prime
square, choose for each $p\le100k$ a class of $n\bmod p^2$
avoiding a hit on its support in the first window. Eventually
all these squares divide $g$, so the same holds on the second
window. Define $E$ using these chosen classes. All positions
outside $E$ have both arguments nonsquarefree. All subsets are
available since $M=L^{O_k(1)}$. The distinct restrictions to
$E$ fill $\{0,1\}^E$, proving the fixed-length assertion.

## 5. From the prediction to the actual readings

Let $x_n=8^n(8^g-1)S$ and $b_n=8^n(8^g-1)C_Y$ with $C_Y$
from [the digit identity](mobius-digit.md#3-why-the-digit-detects-irrationality).
For the exact readings that identity gives
$$
 b_n-x_n\equiv\mu(n)-\mu(n+g)+u_n\pmod8,\qquad
                 |u_n|\le2/7+o(1).
$$
Write $b_n\equiv r_n+e_n\bmod8$ with $-1/2\le e_n<1/2$.
Since $b_{n+1}=8b_n$,
$$
      e_n=\left\langle(r_{n+1}+e_{n+1})/8\right\rangle ,
$$
where the brackets take the representative in $[-1/2,1/2)$.
The single bit $\mathbf1_{e_{n+1}<0}$ together with $r_{n+1}$
determines the branch and the bit $\mathbf1_{e_n<0}$.
Digit zero keeps the bit, digit four flips it, and the other
digits determine it outright. Replacing $e_{n+1}$ by zero
**on the chosen branch** costs at most $1/16$ in $e_n$.
Thus $k+1$ digits $r$ and one terminal bit give all $k$ values
of $b_n$ modulo eight to $1/16$.

Two binary words of $S$ of length $3k+5$, starting at fractional
positions $3n-2$ and $3(n+g)-2$, determine $x_n,\ldots,x_{n+k-1}$
modulo eight to $1/16$. Keep the low three integral bits and
five fractional bits at each shift. The total error in recovering
the Möbius differences is at most $2/7+1/16+1/16+o(1)<1/2$,
so rounding recovers all $k$ predicted parities. The final
$k$-word in the scan may lack the extra output digit. Allowing
one exception proves (2). The entropy consequence uses the
existence of $\lim_m m^{-1}\log_2 p_S(m)$ by subadditivity.

Finally, suppose the parity of any readings allowed by the
digit test has at most $2^{(\rho h_2(\alpha)-\delta)k}$ different
$k$-words, for some $\delta>0$ and parameters as in (5).
Then the number of individual misses is at least
$$
                      X\exp(-(2\alpha\rho+o(1))kB).
$$
Indeed at least one word in (5) is absent. Every occurrence of
that word in the prediction contains a miss and a miss belongs to
at most $k$ windows. For example subexponential parity word counts
along an unbounded sequence with $k\to\infty$, $k\le cL/B$,
force $X^{1-o(1)}$ misses there by taking arbitrarily small fixed
$\alpha$. In this argument the observed digits may be perturbed
before rounding as in the digit test. The decoding in (2) uses
the exact recurrence.
