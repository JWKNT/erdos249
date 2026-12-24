# Optimizing the strict two-position return to all orders

Write $L=\ln X$, $B=\ln L$, $b=\ln B$. Define the finite sum and the
one-sided rate function
$$
\begin{aligned}
 A(s)&=\sum_{j\ge1}\ \sum_{\ell\le s^2/j^2\ \mathrm{prime}}
                   \ln\frac{s^2}{j^2\ell},\\
 K(t)&=\sum_{a\ge1}2^{-a}(e^{ta}-1)=\frac{e^t}{2-e^t}-1,\\
 I(x)&=\sup_{0\le t<\ln 2}\{xt-K(t)\},\qquad
 J_B(s)=B^2\int_2^{s/B} I(x)\,dx,\\
 D_*&=\max_{s\ge1\ \mathrm{integer}}\{A(s)-J_B(s)\}.
\end{aligned}                                                     \tag{1}
$$
Here $I(x)=0$ for $x\le2$. Write $t(x)=0$ in this case, and otherwise
let $t(x)$ solve $K'(t(x))=x$.

**Theorem.** In [the tilted two-position theorem](chen-tilt.md#1-statement)
take any maximizer $s$ in (1), replace $B^{9/10}$ throughout the
statement by $E=C_0\sqrt{B b}$ for a sufficiently large fixed $C_0$,
and take
$$
                    \mathcal D=D_*-C_1 B^{3/2}/\sqrt b           \tag{2}
$$
for a sufficiently large fixed $C_1$ depending on $C_0$. In particular,
for every sufficiently large $X$ there are $X^{1-o(1)}$ disjoint pairs
$2.4X\le v<n\le2.7X$ satisfying
$$
\begin{gathered}
 2a_n+a_{n+1}=2a_v+a_{v+1},\qquad
 v_2(a_n-a_v)<v_2(P_{n-1}-P_{v-1}),\\
 0<|s_{n+1}-s_{v+1}|\le Xe^{-\mathcal D},
\end{gathered}
$$
with the odd pairing at $\gg X/L$ legal depths per pair. Here
$a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$,
and $s_i=\sum_{h\ge1}2^{-h}a_{i+h}$. The division of savings among
the four parameters in the linked theorem is also available.

The first three coefficients are
$$
 \frac{D_*}{B^2}=\frac{\pi^2}{3b}+\frac{4\pi^3}{9b^{3/2}}
    +\frac{1}{b^2}\left(
       \frac{\pi^4}{3}+\frac{13\pi^4}{162}
       +2\zeta(2)(1-\ln2)-2\zeta'(2)\right)
    +O(b^{-5/2}).                                                 \tag{3}
$$
Section 1 gives a rule to every fixed order, and Section 4 proves
a matching upper bound on a particular counting quantity used here.
The real bound still grows as $X^{1-o(1)}$. The argument leaves
irrationality open.

## 1. The maximization

For real $s$ the one-sided derivatives of $A$ are bounded by
$$
 \frac{2}{s}\sum_{j\le s/\sqrt 2}\pi(s^2/j^2)\ll\frac{s}{\ln(2+s)}.
$$
Indeed split at $\sqrt s$ and use the usual prime counting upper
bound in the first part. Thus $A(s)\ll s^2/\ln(2+s)$. For $s\ge3B$
we have $J_B(s)\gg s^2$ since $I$ is increasing above $2$ and grows
at least linearly for large arguments by any fixed $0<t<\ln2$.
Below $2B$ the objective is nondecreasing. On $[2B,3B]$,
$$
 J_B'(s)=B I(s/B)\gg B(s/B-2)^2
$$
since $K'(0)=2$, $K''(0)=6$. Thus the maximizing integer is within
$O(B/\sqrt b)$ of $2B$ and is at least $\lfloor 2B\rfloor$. In fact
it exceeds $2B$ by the expansion below.

Put $u=b^{-1/2}$, $z=2+du$ and $s=Bz$ with $d\ge0$ bounded.
To any fixed order in $u$, the expansion of $A(s)/B^2$ is the
formal series
$$
 z^2\sum_{\nu\ge1}\frac{\nu!}{2^\nu}u^{2\nu}
     \sum_{j\ge1}\frac{1}{j^2}
                   (1+u^2\ln(z/j))^{-\nu}.                     \tag{4}
$$
In (4) expand inside the $j$ sum before summing. Indeed, by the
[prime number theorem with remainder, Theorem 11.5 at modulus one](https://kskedlaya.org/ant/chapter-11.html)
and integration by parts,
$$
 \sum_{\ell\le Y\ \mathrm{prime}}\ln(Y/\ell)
   =\int_2^Y\pi(t)\frac{dt}{t}
   =Y\sum_{\nu=1}^N\frac{\nu!}{\ln^\nu Y}
          +O_N(Y/\ln^{N+1} Y).
$$
For instance, differentiating the displayed main term gives the
expansion for $\pi(Y)/Y$ to the indicated accuracy. Use this
estimate for $Y=s^2/j^2$, $j\le\sqrt s$. The omitted larger $j$
in $A$ contribute $O(s^{3/2})$ by the bound $O(Y)$.
On the retained range $|u^2\ln(z/j)|\le0.6$ for large $B$,
so Taylor remainders at each fixed order sum uniformly by convergence
of $\sum_j j^{-2}(1+\ln j)^m$ for fixed $m$. Extending the resulting
coefficient sums to infinity costs $O_m(s^{-1/2}(1+\ln s)^m)$
in each coefficient. This proves (4) with an error of the next
order after any fixed truncation, uniformly on compact $d$ intervals.

For $y\ge0$ small, $K'''(0)=26$ gives
$t(2+y)=y/6-13y^2/216+O(y^3)$ by inversion, and $I'(2+y)=t(2+y)$.
These right-hand expansions are analytic at zero. Thus
$$
 \int_2^{2+du} I(x)\,dx
     =\frac{d^3u^3}{36}-\frac{13d^4u^4}{2592}+O(u^5).
$$
Subtracting from (4) gives
$$
 \frac{A(s)-J_B(s)}{B^2}
 =2\zeta(2)u^2+F_0(d)u^3+F_1(d)u^4+O(u^5),
$$
where
$$
\begin{aligned}
 F_0(d)&=2\zeta(2)d-d^3/36,\\
 F_1(d)&=\zeta(2)d^2/2+2\zeta(2)(1-\ln2)-2\zeta'(2)
                       +13d^4/2592 .
\end{aligned}
$$
The unique maximum of $F_0$ on $d\ge0$ is $2\pi$, with negative
second derivative there. This localizes all maximizers to
$d=2\pi+o(1)$, by comparison also with $A(2B)$ for the possible
integer just below $2B$. For each fixed truncation of
$F_0(d)+uF_1(d)+\cdots$, solve its derivative equation near $2\pi$
by the implicit function theorem. The solution is a strict maximum
on a fixed neighborhood by uniform negativity of the second derivative.
Rounding the resulting $s$ to the nearest integer costs less than every
fixed power of $u$ in the normalized value. Uniform approximation gives
the expansion of the maximum itself to every fixed order. It gives
the argument to every fixed order as well, by using twice the desired
order of accuracy in the objective after dividing out $u^3$, since
the loss for the truncated objective is at least a constant times the
squared displacement. In particular every maximizing integer satisfies
$$
 s=B\left(2+\frac{2\pi}{\sqrt b}
              +\frac{40\pi^2}{27b}+O(b^{-3/2})\right)
$$
from $-F_1'(2\pi)/F_0''(2\pi)=40\pi^2/27$. Evaluating $F_0,F_1$
at $2\pi$ gives (3).

## 2. Removing the cutoff on the prime allocations

Use the [repeated-prime construction](chen-divisors.md#5-an-improvement-using-repeated-small-primes)
with $m_\ell=\lfloor s/\sqrt\ell\rfloor$ at every allowed odd prime
$\ell\le s^2$, with the same bounded exclusions. Let $G_o$ be the
product of $\ell^{m_\ell}$, and let $G=2^sG_o$. We have
$\ln G_o=(\zeta(2)+o(1))s^2$ by summing the prime number theorem
at $s^2/j^2$ and using the summable majorant $O(1/j^2)$ after
normalization. The logarithms of the products in individual slots
still have expectations below $2s$, so the exponential Markov
argument there retains a proportion $1-o(1)$ of allocations.
If their number is $\mathcal A$, then
$$
 2\ln\mathcal A-\ln G_o=A(s)+O(s\ln s).
$$
Indeed $m_\ell\le s/\sqrt3$, so expanding
$\ln\binom{s}{m_\ell}=m_\ell\ln s-\ln(m_\ell!)+O(m_\ell^2/s)$
has total error $O(s\sum_{\ell\le s^2}1/\ell)=O(s\ln s)$.
Each excluded prime including $2$ contributes $O(s)$ to $A(s)$ by
summing $2\ln(s/j)$ up to $s$. Sections 1, 3 and 4 of that construction
therefore give the same multiplier hypotheses as
[the tilted theorem, Section 2](chen-tilt.md#2-counting-multiplier-pairs),
now with $P$ multiplier pairs at scale $V$ satisfying
$$
                     \ln\frac{PG}{V^2L^2}\ge A(s)-O(Bb).         \tag{5}
$$
All slot products are still squarefree and at most $e^{6s}$.

## 3. The selection cost

Keep the [individual weights](chen-tilt.md#3-weights-on-individual-centers)
and their notation, with $R_0=s+\lceil3E\rceil$ and
$$
              x_i=(R_0+2-i+3E)/B,\qquad \theta_i=t(x_i).
$$
Thus $\theta_i\ll1/\sqrt b$ and only $O(B/\sqrt b)$ indices are
active. We claim the same supply for any $P_0$ selected multiplier
pairs with cap
$$
            \ln\mathcal H=J_B(s)+O(B^{3/2}/\sqrt b).             \tag{6}
$$
For clarity, for primes $\ell$ of $\mathcal P$ between $\exp(B^{14})$
and $X^{1/B^{10}}$ with the exceptional prime omitted, write
$f_\ell=\min(v_2(\ell-1),\lceil3\log_2 B\rceil)$,
$x_{\ell i}=e^{\theta_i f_\ell}-1$ and
$V_i(n)=\sum_{\ell\in\mathcal P,\ \ell\mid n-i} f_\ell$.
For $0\le t\le t(3)<(\ln2)/4$ and $j=0,1,2$, the
[weighted prime sums](prime-poisson.md#1-weighted-prime-sums)
give
$$
 \sum_{\ell\in\mathcal P}
        \frac{\partial_t^j(e^{tf_\ell}-1)}{\ell}
                   =B K^{(j)}(t)+O(b).                         \tag{7}
$$
Indeed the range has length $B-O(b)$ in $\ln\ln$ coordinates.
The error $O(2^{-a/2})$ at mark $a$ is summable against
$(1+a^2)e^{ta}$, and the geometric tail replaced at the cap costs
$O(B(1+b^2) B^{-9/4})$. Changing the denominator from $\ell-1$
to $\ell$ and omitting one exceptional prime cost $o(1)$ here.

Under the independent assignment probabilities proportional to
$\prod_{(\ell,i)}(x_{\ell i}/\ell)$, the expected assigned sum at
$i$ equals
$$
 m_i=\sum_{\ell\in\mathcal P}
           \frac{f_\ell x_{\ell i}}{\ell+\sum_j x_{\ell j}}
        =B(K'(\theta_i)-2)+O(b).
$$
The variance is $O(B)$ by (7). The replacement of local denominators
by $\ell$ costs $o(1)$ since $\sum_j x_{\ell j}\le B^{1+o(1)}$.
The expected number of assigned primes is $O(B^2)$, so restricting
to at most $B^3$ loses probability $o(1)$. Bernstein's inequality
for summands bounded by $O(b)$ gives simultaneous deviations from
$m_i$ at most $E/2$ outside probability
$O(B e^{-c C_0^2 b})$, with an absolute $c>0$ for all sufficiently
large $X$.

For each retained assignment the [extra progression estimate](chen-prog.md)
applies as before since the product of assigned primes is at most
$X^{1/B^7}$. The unassigned sums can each be required to lie within
$E/2$ of $2B$. Indeed, in the independent model conditioned on
avoiding the prime and rough candidate residues the hit probabilities
are $1/(\ell-2)$, so (7) at zero gives means $2B+O(b)$ and variances
$O(B)$ even after deleting assigned primes. Bernstein gives the same
failure bound with a possibly smaller $c$. Choose $C_0$ to make it
$o(B^{-48})$. This absorbs the factor $O(B^{48}/L^2)$ for avoidance
relative to the $L^{-2}$ lower bound in
[the supply proof](chen-tilt.md#3-weights-on-individual-centers).
The finite record comparison there has error
$\exp(-\Omega(B^3\ln B))+X^{-1+o(1)}$ unchanged. Summing as there
gives mass $\gg M=XP_0/(V^2L^2)$ on centers with
$$
 |V_i(n)-BK'(\theta_i)|\le 2E,\qquad
 V_i(n)\ge R_0+2-i\qquad(1\le i\le R_0).
$$
Here $K'(\theta_i)=\max(2,x_i)$. These inequalities ensure
$2^{R_0}\mid P_{n-1}$ by the prefix recurrence.

For the weight cap use the normalizer
$Z=\prod_\ell(1+\sum_i x_{\ell i}/\ell)$. By (7) we have
$\ln Z=\sum_i B K(\theta_i)+O(Bb)$, since the quadratic errors
sum to $o(1)$. The normalized weight $\omega(n)$ summed over
assignments of size at most $B^3$ therefore satisfies
$$
 \begin{aligned}
  \ln\omega(n)
  &\le \sum_i\theta_i V_i(n)-\ln Z\\
  &\le B\sum_i I(x_i)+O(Bb+EB/b)
   =J_B(s)+O(B^{3/2}/\sqrt b).
 \end{aligned}
$$
Indeed $\sum_i\theta_i=O(B/b)$. The Riemann sum costs $O(B)$
by monotonicity, with an endpoint shift of size $O(E/B)$ in
the integral where $I(x)=O(1/b)$, giving an additional $O(EB/b)$.
This proves (6).

The [weighted pair bound](chen-tilt.md#4-weighted-pairs-on-the-common-progression)
continues to hold. Its proof uses $R_0=O(B)$, the assignment cutoff,
$x_{\ell i}\le B^{o(1)}$, the product normalizer, and
$\ln\mathcal H=o(B^2/b)$, all verified above. The estimates on
the exceptional lines and the local sums at coincident roots
therefore give the same $\exp(O(\sqrt B))$ loss. In
[the matching argument](chen-tilt.md#5-matching-and-the-odd-pairing)
take $r=R_0+\lceil u_0/\ln2\rceil$, where $u_0,w,g_0,h_0\ge0$
sum to (2) and $u_0$ denotes the precision saving. For retained
groups of $P_0\gg P e^{-g_0-h_0}$ multiplier pairs the number of
keys is $O(A_0)$ with $A_0=(X/G)2^{r-R_0}e^w$. By (5) and (6),
$$
     \ln\frac{M}{A_0\mathcal H}
       \ge D_*-\mathcal D-O(B^{3/2}/\sqrt b)\longrightarrow\infty
$$
on taking $C_1$ sufficiently large. At $k=\lfloor r-s-E\rfloor$
the cost of the two discarded events relative to the matched mass
is bounded by
$$
 2^{r-R_0}\exp(O(\sqrt B))(2^{-k}+e^{w-2\mathcal D})=o(1)
$$
since $R_0-s\ge3E$ and $u_0+w\le\mathcal D$. The disjoint matching,
visibility and odd pairing now follow from the same proof, with
$\mathcal D\asymp B^2/b$ as required.

## 4. A limitation of forcing the individual marks

Here is a converse for the count used in this argument. Fix
$V\ge1$, $\ln V=O(B^2)$, $1\le s=O(B^2)$ integral and any integer $G\ge1$.
Take a set of distinct coprime multiplier pairs $c,d\asymp V$, $c$ odd and
$2\Vert d$, with $G$ dividing both totients and both totients of
two-adic valuation at most $s$. Let $N_*$ count triples $(c,d,n)$
with $n\in[2.4X,2.7X]$, $c\mid n$, $d\mid n+1$ and
$$
                   V_i(n)\ge s+2-i\qquad(1\le i\le s).          \tag{8}
$$
There is no prime or almost-prime requirement on the quotients.
Even in this larger set we have
$$
                    N_*G/X\le\exp(D_*+O(Bb)).                   \tag{9}
$$
Conversely the construction for the theorem attains
$N_*G/X\ge\exp(D_*-O(B^{3/2}/\sqrt b))$ already with the Chen
conditions, by applying the mass and cap estimates to $P_0=P$.

To prove (9), the [common divisor upper bound argument](chen-divisors.md#6-a-matching-upper-bound-for-a-common-divisor)
applied to $c,d/2$ bounds the number $P$ of pairs by
$$
                  PG/V^2\le\exp(A(s)+O(sb)).
$$
Indeed the harmonic product bound there costs $O(sb)$ in the
logarithm since $\ln V=O(B^2)$. Replacing $(s/j)^2$ by
$(1+s/j)^2$ in the positive logarithmic sum for $A(s)$ adds at
most $2\ln(1+j/s)\pi((1+s/j)^2)=O(s/j)$ for each $j\ll s$,
including newly positive terms. Larger $j$ give zero.

For each such pair the possible $n$ before (8) lie in one progression
of length $\asymp X/V^2$. All $\ell\in\mathcal P$ are coprime to
its step and each has $s$ distinct tested residues. Compare (8)
with the independent model using the
[finite record argument](chen-tail.md#2-independence-with-a-sufficiently-small-error)
at truncation $\lceil B^5\rceil$. The mean number of hits is
$O(B^3)$, the factorial error $\exp(-\Omega(B^5\ln B))$ and the
CRT rounding cost $X^{-1+o(1)}$, since twice the truncation length
still gives products of size $X^{o(1)}$.

In the independent model set $y_i=(s+2-i)/B$ and
$\theta_i=t(\min(3,y_i))$. Write $\widetilde I$ for $I$ up to $3$
and continue linearly thereafter with slope $t(3)$. Exponential
Markov and (7) bound the probability of (8) by
$$
 \begin{aligned}
 \exp\left(-B\sum_i y_i\theta_i\right)
     \prod_{\ell\in\mathcal P}
       \left(1+\frac{\sum_i (e^{\theta_i f_\ell}-1)}{\ell}\right)
 &\le\exp\left(-B\sum_i \widetilde I(y_i)+O(sb)\right)\\
 &\le\exp\left(-B^2\int_2^{s/B}\widetilde I(x)\,dx+O(sb)\right)
 \end{aligned}
$$
by monotonicity. For $s\le3B$ the integral gives precisely $J_B(s)$
after scaling. For $s>3B$ the scaled integral is $\gg s^2$, more
than $A(s)+O(sb)$ for large $B$. The record errors are negligible
even after multiplication by $\exp(A(s)+O(sb))$ since $s=O(B^2)$.
This proves (9).

Thus (1) describes to all orders the logarithm of the available
sample size relative to $X/G$ when we impose (8). This limitation
only concerns the indicated count. It allows further gains through
nonuniform occupancy of the keys, cancellation in the entering
prefix, or contributions of prime factors outside the recorded marks.
