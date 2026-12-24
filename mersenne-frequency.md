# Simultaneous gaps in the Mersenne square

The [two-position square](mersenne-square.md#3-a-two-position-criterion)
permits a gap chosen separately in each block. Here we keep track
of all gaps **at the same square**. The following conclusions are
conditional on irrationality of $S=\sum_{n\ge1}\varphi(n)2^{-n}$.
Each conversely implies irrationality.

* With the original multiplier, at unbounded $Y$ the gaps failing
  the test are more than $3Y$ apart. In particular a proportion
  tending to one of the available distinct strict gaps succeed at
  the very same $Y$.
* Allowing one additional prime multiplier, at unbounded $Y$ almost
  every prime in a specified interval gives distance $>Y^{-4}$ for
  every gap through $.001Y^2$ at **every** square from $Y$ through
  $1.0001Y$.
* Alternatively one can select a single prime to get within
  $2^{-G}$ of a half-integer for all gaps through $G$ simultaneously
  at $\gg Y^2/G$ of these squares, for any $Y\le G\le .001Y^2$.
  This works even on replacing each Mersenne factor by any of its
  divisors. The prime can be coprime to every modulus of every square in the interval.

The first assertion is elementary given the strip identity and
denominator bounds. The prime assertions use a classical exponential
sum estimate. We do not know how to prove that any of these events
occurs at unbounded scales for the actual totients.

## 1. Two precisions

Use either version of the square independently. Put
$$
 B_Y=\sum_{a,d\le Y}\frac{\varphi(a)\mu(d)}{2^{ad}-1},\qquad
 D_Y=\prod_{\substack{j\le Y\\j\ \mathrm{squarefree}}}\Phi_j(2)^2,
 \qquad M_Y=Y!D_Y,\qquad t_Y=\lfloor .5Y^2\rfloor.
$$
For the [composite-exponent version](mersenne-square.md#5-optional-omission-of-the-first-hyperbola),
multiply $M_Y$ by $\prod_{j\le Y,\ j\ \mathrm{not\ squarefree}}\Phi_j(2)$
and instead take $t_Y=\lfloor .4Y^2\rfloor$. Write
$$
 A_Y=2^{t_Y-1}M_Y,\qquad \alpha_Y=A_YB_Y\bmod1,\qquad
 Z(Y,g)=(2^g-1)\alpha_Y\bmod1.
$$
Terms with $ad\le Y$ may be omitted from the composite version.
From [the two strips](mersenne-square.md#1-two-finite-strips) and
the denominator estimates there,
$$
 A_Y\mid A_{Y+1},\qquad
 .79Y\le\log_2(A_{Y+1}/A_Y)\le 3Y+O(\ln Y),\qquad
              \|\alpha_Y+A_YS\|\le 2^{-.070Y^2}                 \tag{1}
$$
for large $Y$. The lower ratio bound uses only the dyadic part.
For the error, $\log_2 A_Y\le(.9285+o(1))Y^2$ in either version,
and one multiplies the corner bound $O(Y2^{-(Y+1)^2})$ by $A_Y$.
Here and below $\|\cdot\|$ denotes distance to the nearest integer.

Suppose $S$ is irrational. At unbounded integers $Y$ we have
$$
               \min_{1\le j\le 2^{aL_Y}}\|j\alpha_Y\|
                               >2^{-bL_Y}.                     \tag{2}
$$
This holds separately for each of the following choices.

1. $L_Y=Y,\quad a=3,\quad b=6.5$.
2. $a=.020,\quad b=.022$, and any fixed sequence satisfying
   $L_Y/Y\to\infty$, $L_Y\le Y^2$ and $L_{Y+1}/L_Y\to1$.
   Our main choice will be $L_Y=Y^2$.

Indeed, if (2) fails at every sufficiently large $Y$, choose a
witness $j_Y$ to failure. By (1) and $(a+b)L_Y\le .069Y^2$
eventually, there is a rational $r_Y$ of denominator dividing
$j_Y A_Y$ such that
$$
               |S-r_Y|\le 2^{1-bL_Y}/(j_Y A_Y).
$$
The integer $j_Yj_{Y+1}A_{Y+1}(r_{Y+1}-r_Y)$ has absolute value at most
$$
        2^{1-bL_Y+aL_{Y+1}} A_{Y+1}/A_Y
                   +2^{1-bL_{Y+1}+aL_Y}=o(1)
$$
in both cases. The approximants are therefore eventually equal,
contrary to their irrational limit. This proof allows the witness
to change arbitrarily from one square to the next.

In the reverse direction, if $S$ is rational, then $A_YS$ is
eventually integral by the factorial. Consequently
$\|j\alpha_Y\|\le j2^{-.070Y^2}$ for all positive integers $j$.
For gaps through $.001Y^2$ this rules out late successes in all
the tests below, even with the extra prime. No such assertion
about rationality is needed at arbitrarily large gaps for fixed $Y$.

## 2. Spacing with the original multiplier

Use the first choice in (2). Call $g$ bad if
$\|Z(Y,g)\|\le2^{-10Y}$. There is no bad $1\le g\le3Y$.
If both $g$ and $g+d$ are bad with $1\le d\le3Y$, then
$$
 \|Z(Y,d)\|=\|Z(Y,g+d)-2^d Z(Y,g)\|
              \le(1+2^d)2^{-10Y}<2^{-6.5Y},
$$
again impossible. Hence at most $1+G/(3Y)$ of the gaps through
any $G$ are bad.

There is also an elementary tradeoff if the two centers may be
translated by a common further $s\in[0,7Y]$. For every integer
$12\le k\le10Y$ one can choose a single such $s$ so the gaps
with $\|2^s Z(Y,g)\|\le2^{-k}$ are more than $k/4$ apart.
To prove this, suppose that at each $s$ some $d_s\in[1,k/4]$ has
$\|2^s Z(Y,d_s)\|\le 2^{-k/2}$. Approximate $2^s\alpha_Y$ by
$r_s$ with denominator $b_s=2^{d_s}-1$ and error at most
$2^{-k/2}/b_s$, using a fixed real representative of $\alpha_Y$.
Then
$$
 b_sb_{s+1}|r_{s+1}-2r_s|
          \le 3\cdot 2^{-k/4}<1 .
$$
Integrality forces $r_{s+1}=2r_s$. The last error now gives
$\|Z(Y,d_0)\|\le 2^{-7Y-k/2} b_0/b_{7Y}<2^{-6.5Y}$,
contradicting (2). Thus some $s$ has no such $d_s$.
The subtraction above at this $s$ proves the claimed spacing,
since $(1+2^{k/4})2^{-k}<2^{-k/2}$.

For the strict gaps take $X=\lfloor Y^2/5.16\rfloor$ in the
first version and $X=\lfloor Y^2/6.45\rfloor$ in the second.
The [supply of repeated strict gaps](chen-fixed-translates.md#1-result)
gives at least $X^\rho$ distinct gaps for some fixed $\rho>1/2$,
all $o(X)$. Retain one original pair for each gap. The proportion
bad at the original threshold is $O(Y^{1-2\rho})$. Even with
$k=\lceil Y^{1-\delta}\rceil$ for fixed
$0<\delta<\min(1,2\rho-1)$ the proportion bad after one common
translation is $O(Y^{1+\delta-2\rho})$. These are counts over
distinct gaps, with no assumption about their relative multiplicities.

## 3. A prime multiplier

Use the second choice in (2), set $L=L_Y$, and write
$$
 P=2^{.05L},\qquad \mathcal P=\{p\ \mathrm{prime}:P<p\le2P\}.
$$
Give each prime weight $\ln p$ and normalize to total mass one.
For every arc $I$ of the unit circle,
$$
      \mathbb P\{p\alpha_Y\in I\}=|I|+O(2^{-.003L}).            \tag{3}
$$

Here is a proof with slack in the exponents. For
$1\le h\le 2^{.006L}$ take a reduced Dirichlet approximation
$a/q$ to $h\alpha_Y$ with $q\le R=\lfloor2^{.024L}\rfloor$
and $|qh\alpha_Y-a|\le1/R$. By (2), $qh>2^{.020L}$, so
$q>2^{.014L}$. Write $e(x)=\exp(2\pi i x)$. The
[Vaughan estimate, Lemma 3.1](https://people.dmi.unipr.it/alessandro.zaccagnini/psfiles/didattica/circle.pdf#page=11)
at $N=P,2P$ gives
$$
 \left|\sum_{p\le N}(\ln p)e(ph\alpha_Y)\right|
       \ll (\ln N)^4\left(Nq^{-1/2}+N^{4/5}+\sqrt{Nq}\right).
$$
Indeed $q\le N$ and the approximation error is at most $q^{-2}$.
The prime number theorem therefore bounds every normalized
Fourier coefficient in this range by $O(2^{-.0065L})$.

For completeness, enlarge the arc by $\Delta=2^{-.003L}$ at
both ends and convolve its indicator with the uniform probability
on $[-\Delta,\Delta]$ to majorize the original indicator.
Shrinking instead gives a minorant, using the empty or full arc
at the extremes. Their integrals differ from $|I|$ by at most
$2\Delta$ and their nonconstant Fourier coefficients are
$O(\min(1/|h|,1/(\Delta h^2)))$. Summing to $2^{.006L}$ costs
$O(L2^{-.0065L})$ and the remaining tail costs $O(2^{-.003L})$.
This proves (3).

Every probability upper bound below transfers to a proportion of
primes up to a constant factor since $\ln p\asymp\ln P$. The same is true for
lower bounds. We may always discard primes dividing any
$2^m-1$ for $m\le 2Y^2$. There are only $O(Y^4)$ of them by
taking the logarithm of the product, negligible even for the
smallest positive counts used below. Thus the added multiplier
is a unit modulo all the original moduli.

## 4. One prime throughout an interval of squares

Put
$$
 D=\lfloor .0001 L/Y\rfloor,\qquad Y\le y\le Y+D,\qquad
 R_y=A_y/A_Y .
$$
We have $R_y\le2^{.0004L}$ by (1). For every integer
$1\le j\le2^{.001L}$ and $p\in\mathcal P$,
$$
     \|pj\alpha_y-pjR_y\alpha_Y\|
       \le pj(1+R_y)2^{-.070Y^2}\le 2^{-.018L}.               \tag{4}
$$
This is where we use the very small omitted corner.

For fixed $y$ and $1\le g\le.001L$, take $j=2^g-1$.
The event $\|p Z(y,g)\|\le Y^{-4}$ requires
$\|jR_y p\alpha_Y\|\le 2Y^{-4}$. This is a union of at most
$jR_y$ arcs in $p\alpha_Y$ of total length $4Y^{-4}$.
Equation (3) bounds its probability by
$4Y^{-4}+O(2^{-.0016L})$. There are $O(Y^3)$ choices of $(y,g)$.
Consequently a proportion $1-O(1/Y)$ of the primes work for all
these tests simultaneously. With $L=Y^2$ this gives the full
interval in the introduction.

One can include every divisor of every $2^g-1$ in the same
argument at a smaller threshold. For example all $1\le j\le
2^{.001L}$ satisfy $\|pj\alpha_y\|>2^{-.0012L}$ simultaneously
for a proportion $1-o(1)$ of the primes, by a union bound over
$j$ and $y$. A much larger threshold for odd $j$ is possible if
we select the squares as follows.

## 5. Near a half-integer simultaneously

Fix any integer $Y\le G\le .001L$. Use squares in the progression
$$
 y=Y,\ Y+d,\ Y+2d,\ldots\le Y+D,\qquad d=\lceil 5G/Y\rceil.
$$
There are $\gg L/G$ such squares, counting the first one.
For consecutive elements of the progression the ratio of their
$R_y$ is at least $2^{.79Yd}\ge 2^{3.95G}$. There is an interval
$I$ of length at least $2^{-2G}/2^{.0004L}$ on which
$$
                     \|R_y x-1/2\|\le 2^{-2G-1}
$$
for every selected $y$. Indeed, start with the interval of length
$2^{-2G}$ centered at $1/2$. At each step fit an interval of
length $2^{-2G}/R_y$ centered at some $(k+1/2)/R_y$ inside the
previous interval. This is possible because the previous length
is at least $2^{1.95G}/R_y$, whereas the new centers have spacing
$1/R_y$.

Since $|I|\ge 2^{-.0024L}$, (3) supplies
$\gg P2^{-.0024L}/\ln P$ primes with $p\alpha_Y\in I$.
For each such prime, (4) and the oddness of $j$ give
$$
 \boxed{\displaystyle
      \|pj\alpha_y-1/2\|\le 2^{-G}
         \quad(1\le j\le2^G,\ j\ \mathrm{odd}) .}
$$
In particular this holds for every $2^g-1$ with $1\le g\le G$
and every positive divisor of it. The latter assertion concerns
the finite residue with the factor replaced. The two-position
tail interpretation uses the full factor $2^g-1$.

For $L=Y^2$ we may take $G=o(Y^2)$ large enough to contain the
entire strict gap list of Section 2. All these observations can use the same original
pairs throughout, with one common prime. In detail, for each
pair $n>v$ with chosen odd-pairing depth $K$, keep the physical
positions $n-1-K,v-1-K$ and use depth $K+t_y-v$ at the new
square. We have $2.579<t_y/X<2.581$ here for all large $Y$,
also after the optional further $O(Y)$ translation in Section 2.
The [geometry check](mersenne-square.md#4-keeping-the-original-strict-return)
applies unchanged. The multiplier on the observed difference
is $2pM_y$, and its distance modulo one from $-pZ(y,g)$ is
at most $p(2^g-1)2^{-.070y^2}$ by (1). The two signs remain
$+1,-1$. No further strict drop is asserted.

The prime cost can be subquadratic in bits. For example take
$L_Y=Y^2/\ln Y$ in Sections 3–5. The strict gap bound from the
linked supply is $X\exp(-c_0\ln X/\sqrt{\ln\ln X\,\ln\ln\ln X})$,
so these gaps still fit inside $.001L_Y$ eventually. The interval
of squares shortens to length $\lfloor .0001Y/\ln Y\rfloor$.
