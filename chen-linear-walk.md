# A nearly linear bound for the signed distance

Fix any integer $1\le F\le B=\ln\ln X$. At every sufficiently
large $X$ there is a walk on an absolutely bounded number of
disjoint strict returns with
$$
  |T(e)-J_e|\le 1/F,\qquad J_e\in 2\mathbb Z\setminus\{0\},
  \qquad 1\le d=\sum_e \sigma_e(n_e-v_e)
                   \ll F(\ln(2F))^{C}.                        \tag{1}
$$
Here $C$ is absolute. Keep all the other conditions of
[the gap walk](chen-gap-walk.md#1-result), including the common
odd position, the three visible levels, and gaps individually
larger than $X/B^{C_0}$ for an absolute $C_0$. In particular,
the tolerance $1/B$ there gives $d\le B^{1+o(1)}$.

The [fixed-tolerance argument](chen-fixed-walk.md) gave a
large fixed power of $F$. Counting the slope and intercept
**together** makes it possible to pay for the reduction in
sample size just once, up to logarithms. We give the details
because an estimate for the slope alone can lose a factor
for every divisor of a large composite modulus.

## 1. Restricting the lines

Use the notation, parameters and estimates of
[the fixed-distance proof](chen-fixed-walk.md#1-setup).
Write $L=\ln X$, $Y=B^a$, and choose integers
$$
               Q=\lceil(C_1F)^K\rceil,\qquad
               M=\operatorname{lcm}(1,\ldots,Q).
$$
Here $K$ and then $C_1$ are sufficiently large absolute
constants. Take $a>10K+20$, so $Q<Y$ eventually. The powers
$\delta,\rho,\gamma$ and moment order $k_0$ of that proof
can all be chosen independently of $a,K,C_1$. All uses of
$Y$ in the power margins need only $Y=L^{o(1)}$. In
particular $M\le Q^Q=X^{o(1)}$.

We start with $\gg E_0/F$ actual edges as in
[Section 4 of that proof](chen-fixed-walk.md#4-the-measure-on-gaps),
including the deletion $|\ell-\ell'|<\delta_2Y/F^2$.
Fix $\xi>0$ sufficiently small compared with all the auxiliary
prime exponents and $\delta$. We may further assume
$$
 g\le X^\xi,\qquad p\mid g\ \Longrightarrow\ p\le Q,\qquad
               \sum_{p\mid\Pi,\ p>Q}1/p\le 1,                 \tag{2}
$$
where $\Pi$ is the nonzero product of slopes and pairwise
determinants of the four prime forms. Here and in prime sums
$p$ denotes a prime.

Here are details of the deletion. Use the measure on lines
$$
 \int f\,d\lambda=\mathbb E_*\sum_{t,t'} \frac{g}{tt'}f .
$$
The sum is on contributing lines before the new deletions.
The [sieve estimates](chen-fixed-walk.md#3-averaging-the-line-sieve-conditional-on-divisibility)
give $\int S_A(\Pi)^2\,d\lambda\ll_A1$, where
$S_A(D)=\prod_{p\mid D,\,p>8}(1+A/p)$. Thus a set of lines
of measure $b$ costs $O(E_0\sqrt b)+O(E_0 L^4 X^{-\gamma/2})$
edges by the zero-frequency bound. At fixed earlier tuples the
weight of $g>X^\xi$ is at most a constant times
$$
 \sum_{m\mid |D_0|,\ 4m>X^\xi}m/\varphi(m)^2
                           \le X^{-\xi+o(1)}
$$
by the divisor bound and the two prescribed classes modulo
$m=g/4$.

Put $D_*=D_0 c C_* u b_* c' C_*' u' b_*'$ as in the
[determinant average](chen-fixed-walk.md#2-averaging-the-fixed-determinant-and-the-step-coefficient).
For $Q<p\le L^2$ its proof gives
$\mathbb E_*\mathbf1_{p\mid D_*}\ll p^{-.9}$. Indeed the
ordinary slots and their residuals have no such divisors,
each $\ell,\ell-1$ has this bound, the auxiliary slots have
bound $O(1/p)$, and away from these divisors the polynomial
test on $z,z'$ costs $O(1/p)$. Consequently
$$
 \mathbb E_* S_A(D_*)\sum_{p\mid D_*,\,p>Q}1/p
          \ll_A Q^{-.4}+L^{-1}
$$
by Cauchy–Schwarz separately at each prime, bounding the
tail above $L^2$ by $\ln(2|D_*|)/L^2$ times a constant.

If $p>Q$ divides $g$, sum $m/\varphi(m)^2$ over the divisors
of $D_0$ divisible by $p$. The cost is
$O(S_A(D_*)/p)$ for a sufficiently large $A$, and zero
unless $p\mid D_0$. For $p\mid \Pi$ with $p\mid D_*$ use
the same bound on the full divisor sum times $1/p$.
For $Q<p\le L^2$ outside $D_*$ the cross-root calculation
in the line sieve gives fraction $O(1/p)$ of unit pairs
$t,t'$ modulo $p$, independently of their prescribed classes
modulo $m\mid D_0$. Brun–Titchmarsh applies at modulus $pm$
since $|D_0|\le T_{\min}^{.001}$. Thus the reciprocal-weighted
sum here costs $O(\sum_{p>Q}p^{-2})$ after averaging.
The primes above $L^2$ cost $O(1/L)$ by the size of $\Pi$.
This proves that the deleted measure is
$O(Q^{-.4}+1/L+X^{-\xi+o(1)})$, sufficient for (2).

Take one dyadic band $|\ell-\ell'|\asymp U$ with
$\gg E_0/(F\ln(2F))$ remaining edges. There are only
$O(\ln(2F))$ bands. On this band put $N=XU/Y^2$.
The [gap slope formula](chen-gap-walk.md#3-the-step-of-the-gap)
gives
$$
                 d_e\asymp N,\qquad V|E/g|\asymp N.            \tag{3}
$$
In particular $N=X^{1-o(1)}$.

## 2. The joint congruence

Let $D=E/g$ be the signed step of a line and $d_*$ any one
of its integer gap values. We prove the uniform estimate
$$
   \int (M,D)\,\mathbf1_{\,d_*\equiv r\bmod (M,D)}\,d\lambda
                         \ll (\ln(2Q))^{C_2}                  \tag{4}
$$
for every integer $r$, restricting to the lines in (2).
The exponent $C_2$ is absolute.

Write $z=z_j$, $u=u_0z$ and $b_*=b_0(z-1)$. The common
weight on one side of a line has the expression
$$
 \begin{aligned}
 2W_n/G&=\Lambda(n+1)-I,\\
 \Lambda &= H/(cut)
   =2C_*/c+(b_0/u_0)(1-1/z)(1-1/t),\\
 I &=2C_*(1+1/c)+b_0(z-1)(t-1).
 \end{aligned}                                                 \tag{5}
$$
This follows by substituting $p=n/c$ and $q=(n+1)/(ut)$
in $2C_*(p-1)+b_*(t-1)(q-1)$. All entries are integral at
every prime through $Q$. At two use $2\Vert u_0$ and
$v_2(b_0)=1+3(j-1)$.

Take $m=g/4$ and $h=(M,D)$. For odd primes $p\le Q$ the
denominators $cut,c'u't'$ are units. By
$\Lambda'-\Lambda=E/(cut\,c'u't')$ the two slopes agree
modulo the $p$-part of $mh$. At two the denominator consumes
just the factor four in $g$. Further $m\mid\Lambda'$ in these
local rings since $m$ is odd and divides $H'$. For a gap
$d_*\equiv r\bmod h$ use $W_n=W_v$ at that parameter value
in (5) to get
$$
           \Lambda\equiv\Lambda',\qquad
           I\equiv I'+r\Lambda'\pmod{mh}.                     \tag{6}
$$
In particular the product $mh$ occurs even at primes common
to $m,h$. We may upper bound (4) by summing the constraints
(6) with weight $4mh$ over all $Q$-smooth $m\le X^\xi$ and
$h\mid M$, dropping the exact gcd conditions. Here $Q$-smooth
means every prime factor is at most $Q$.

Condition on the earlier data before $z,t,z',t'$, relaxing
the coprimality filters as in the fixed-distance proof.
Among these four reciprocal prime variables we can use the
fraction of unit classes modulo $mh$ satisfying (6), up to
an absolute constant. Indeed $mh\le X^{\xi+o(1)}$ is below
the square root of each lower endpoint. Sum Brun–Titchmarsh
on dyadic intervals and enlarge the prime ranges to remove
any ordering conditions. We can drop the fixed classes
modulo 16 for this upper bound. The class fraction now
factors over the prime powers in $mh$.

## 3. A local second moment in two variables

Let $z,t$ be independent uniform units modulo $p^e$ and set
$$
                Z=(z-1)(t-1),\qquad R=Z/(zt).
$$
Write $c_e$ for the square root of the probability that two
independent copies have the same $(Z,R)$ modulo $p^e$.
We have $c_0=1$ and, uniformly for $e\ge1$,
$$
                 c_e^2\ll(e+1)^3p^{-e-\lceil e/3\rceil}.       \tag{7}
$$
Indeed put $s=\min(v_p(Z),e)$. The event $p^s\mid Z$ has
probability $O((s+1)p^{-s})$, by assigning the power between
the two factors. For a prescribed $Z$ of valuation $s<e$,
a second pair attains it with probability $O((s+1)p^{-e})$.
Condition on $v_p(z'-1)=i\le s$ and solve for $t'-1$
modulo $p^{e-i}$ to see this. When $s=e$ the first bound
gives the same estimate for a second pair and the total
cost is $O((e+1)^2p^{-2e})$.

For $s<e$, put $b=e-s$. Equality of $R$ and $Z$ also
determines $z't'$ modulo $p^b$, and hence $z'+t'$ since
$Z=z't'-z'-t'+1$. Thus $z'$ is a root of
$(x-z)(x-t)=0\bmod p^b$. It agrees with $z$ or $t$
modulo $p^{\lceil b/2\rceil}$, and then for each $z'$
the sum determines $t'$ modulo $p^b$. The second pair
therefore costs at most $O(p^{-b-\lceil b/2\rceil})$.
Use the better of the two bounds and include the first
pair's cost. The exponent saved beyond $e$ is at least
$\max(s,\lceil(e-s)/2\rceil)\ge\lceil e/3\rceil$.
Summing over $s$ proves (7).

For $p^e\Vert mh$, put $l_p=\min(e,v_p(b_0))$ and
define $l'_p$ on the other side. At odd $p$ the Euclidean
norm of the probability vector of $(\Lambda,I)$ is
$c_{e-l_p}$ by (5). Indeed this norm squared is the collision
probability, and multiplication of both coordinates by $b_0$
loses exactly $l_p$ powers. At two this is an upper bound,
since the slope coordinate loses one fewer power when
$v_2(b_0)\le e$. The map
$(\Lambda',I')\mapsto(\Lambda',I'+r\Lambda')$ permutes
the target classes for every $r$. Cauchy–Schwarz now bounds
the local fraction in (6) by
$$
                         c_{e-l_p}c_{e-l'_p}.                  \tag{8}
$$

### Averaging the earlier factors

We spell out the uniformity when the modulus contains many
small primes. Put $\eta=1/\ln(2Q)$. For any odd $Q$-smooth
divisor $d\mid mh$ the reciprocal mass of the earlier choices
on one side satisfying $d\mid b_0$ is at most
$$
             O\big(\ln(2Q)\,C_3^{\omega(d)}
                   \tau(d)^3 d^{-1+\eta}\big).                \tag{9}
$$
Here $\omega(d)$ counts distinct prime factors and $\tau$
is the divisor function. At primes through $Q$, $b_0$ has
only the factors $\ell-1$ and $z_i-1$ for $i<j$. Assign
the prime powers of $d$ between them in at most $\tau(d)^3$
ways. For each earlier auxiliary variable a divisor $d_i$
costs $O(1/\varphi(d_i))$ by Brun–Titchmarsh since
$d\le X^{\xi+o(1)}$. For the divisor $d_0'$ assigned to
$\ell-1$ use the same bound if $d_0'\le Y^{1/3}$.
Otherwise counting integers costs $O((\ln Y)/d_0')$.
The inequality
$\ln Y\le 3\ln d_0'\ll \eta^{-1}(d_0')^\eta$
gives (9) in both cases. These bounds hold before the
bounded-cost coprimality deletions, conditional on any
ordinary slot allocations, so the two sides can be estimated
independently.

Sum (8) over the possible truncated valuations using (9)
for $d=\prod_{p>2}p^{l_p}$ and similarly on the other side.
Up to $O(\ln^2(2Q))$, each odd prime power contributes at most
$$
 \left(c_e+C_3\sum_{l=1}^e(l+1)^3p^{-l(1-\eta)}c_{e-l}\right)^2
 \ll
 \begin{cases}
   p^{-2}, & e=1,\\
   p^{-3}, & e=2,\\
   (e+1)^{12}p^{-4e/3}, & e\ge3 .
 \end{cases}                                                   \tag{10}
$$
The implicit constants are local absolute constants. We used
$c_1\ll p^{-1}$, $c_2\ll p^{-3/2}$ and $p^\eta\le\exp(1)$
for $e\le2$, and $1-\eta\ge 2/3$ otherwise, increasing $C_1$
as necessary. At two the bounded valuation of $b_0$ gives
the last estimate with a larger constant for all $e\ge1$.

For a given $p^e\Vert mh$ there are at most $e+1$ choices
of the two exponents. Include the weight $p^e$ from $mh$
and extend the resulting positive local sums to all $e$.
Each odd local sum is $1+O(1/p)$ since
$\sum_{e\ge3}(e+1)^{13}p^{-e/3}\ll1/p$.
The factor at two converges. Mertens' bound proves (4).
The extensions to infinite sums are made only after (9)
has been applied in its allowed range.

## 4. Measuring short intervals in a residue class

Write $\mu$ for the probability distribution of gaps among
the selected edges. Let $\nu$ be the nonnegative
[four-form upper sieve](chen-bounded-sums.md#3-fourier-estimate-on-one-line)
on their lines, divided by $E_0$, now omitting also **all**
primes through $Q$. Thus with $H_0=\ln(2Q)$ we have
$$
    \mu\le D_1\nu,\qquad D_1\ll F H_0,\qquad
    \nu(\mathbb Z)\ll H_0^4.                                  \tag{11}
$$
In fact the independent mean on each line is
$O(H_0^4 L^{-4})$ by (2) and the product of survival
probabilities at the primes above $Q$. The Bonferroni
truncations still give an upper bound with this mean
up to an absolute constant. Removing primes only reduces
the sums of local densities in the truncation error estimates.
The total number of terms, counting classes separately, is
$\le X^{\gamma/4}$ on each line as before.

For any interval $\mathcal I$ of length $w$ with
$N/Q^2\le w\le N$, and any residue $r\bmod M$, we have
$$
 \nu\{d\in\mathcal I:d\equiv r\bmod M\}
                  \ll H_0^{C_4}\frac{w}{NM}.                 \tag{12}
$$
Indeed on a line, the parameter interval has length at most
$O(Vw/N)$ by (3). If consistent the residue condition prescribes
one class modulo $M/(M,D)$. Every expanded sieve modulus is
coprime to $M$, so the independent mean contribution is at most
$$
  O\left(V\frac wN\frac{(M,D)}M L^{-4}H_0^4\right)
                      \mathbf1_{\,d_*\equiv r\bmod(M,D)} .
$$
The rounding cost per line is $O(X^{\gamma/4})$.
Summing and using $V\ge X^\delta$,
$\sum V\ll E_0 L^4$, the normalized rounding cost is
$O(L^4X^{\gamma/4-\delta})$. This is negligible even for
the largest $M$ and smallest $w$. The main terms give (12)
by (4) since $V/E_0\asymp L^4$ times the line weight
in $\lambda$.

Use $\widehat\nu(\alpha)=\sum_d\nu(d)\exp(2\pi i\alpha d)$.
The [transform bound](chen-fixed-walk.md#4-the-measure-on-gaps)
now reads, for $2\le R\le X^\rho$,
$$
 \begin{gathered}
 |\widehat\nu(\alpha)|\ll H_0^4 R^{-1/128}
 \quad\text{outside}\quad
 \bigcup_{q\le R}\bigcup_{a\bmod q}
       \{\alpha:\|\alpha-a/q\|\le C_5 R^{1/32}/N\},\\
             \int_0^1|\widehat\nu|^{2k_0}
                          \ll H_0^{8k_0}/N .                  \tag{13}
 \end{gathered}
$$
Indeed the line mean bound costs $H_0^4$ in the transform
and the same $O(C^{\omega(h)}/h)$ bound for prescribed
primes of a rational denominator $h$ holds. If a prescribed
prime was omitted the corresponding coefficient is zero.
The large-denominator count is unchanged, and the integrated
bound for $q\mid E$ still applies since it preceded the sieve.
The arc width uses $|E|/(GHH')\asymp N/X$ from (3).
Sum over dyadic $R$ as in that proof for the second bound.

## 5. Paying for the rounding just once

Let $\psi$ be a fixed smooth function between zero and one,
supported on $[-2,2]$ and equal to one on $[-1,1]$.
Use $\Delta=C_5 Q^{1/32}/N$ and put
$$
                \Psi(\alpha)=\sum_{a\in\mathbb Z}
                    \psi((\alpha-a/M)/\Delta).
$$
The bumps are disjoint since $M\Delta=o(1)$. This function
equals one on all the arcs in (13) at $R=Q$. For the
decomposition $\widehat\nu=K_1+K_2$ with
$K_1=\Psi\widehat\nu$ we claim
$$
  \|K_2\|_\infty\ll H_0^4 Q^{-1/128},\qquad
  \sup_{j\in\mathbb Z}\left|\int_0^1K_1(\alpha)
          \exp(-2\pi i j\alpha)\,d\alpha\right|
                        \ll H_0^{C_4}/N.                       \tag{14}
$$
The first bound is (13). The coefficient of $\Psi$ at
frequency $h$ vanishes unless $M\mid h$, and otherwise
is $O(M\Delta(1+\Delta|h|)^{-2})$ by two integrations
by parts. Hence the second quantity is bounded by a constant
times
$$
 M\Delta\sum_{d\equiv j\bmod M}
                 \nu(d)(1+\Delta|d-j|)^{-2}.
$$
Apply (12) in consecutive intervals of length $1/\Delta$
on both sides of $j$, summing the squared reciprocal weights.
Use $C_5\ge1$ and $C_1$ large enough that $Q^{2-1/32}\ge C_5$. This proves (14).

For $0<\eta_0\le1$ let $\mathcal H$ be the set on the circle
where $|\widehat\mu|\ge\eta_0$. Take $f$ supported on
$\mathcal H$ with $|f|=\mathbf1_{\mathcal H}$ and
$\widehat\mu\overline f=|\widehat\mu|$ there. Cauchy–Schwarz
with the probability measure $\mu$, then (11), gives
$$
 \begin{aligned}
  \eta_0^2|\mathcal H|^2
  &\le \left|\int_0^1 \widehat\mu\,\overline f\right|^2\\
  &\le D_1\iint \overline{f(\alpha)} f(\beta)
                           \widehat\nu(\alpha-\beta)\,d\alpha\,d\beta\\
  &\ll D_1\left(H_0^{C_4}|\mathcal H|/N+
                         H_0^4 Q^{-1/128}|\mathcal H|^2\right).
 \end{aligned}
$$
For $K_1$ use Parseval and the uniform coefficient bound
in (14). For $K_2$ use the supremum bound. Choose $K$
sufficiently large compared with $k_0$, and $C_1$ large,
so the last term can be absorbed whenever
$\eta_0\ge (2F)^{-2k_0}$. Then
$$
             |\mathcal H|\ll \frac{F H_0^{C_4+1}}{N\eta_0^2}.
$$
The constants can be chosen in this order. All the prime
range estimates above use absolute bounds uniform for
fixed $a>10K+20$ once $X$ is sufficiently large.

Integrate this estimate at exponent $2k_0+2$ above that
threshold. Below it, use positivity in the collision count
to get $\int|\widehat\mu|^{2k_0}\le
D_1^{2k_0}\int|\widehat\nu|^{2k_0}$ and multiply by
$(2F)^{-4k_0}$. Thus for some absolute $C$,
$$
             \int_0^1|\widehat\mu|^{2k_0+2}
                       \ll F(\ln(2F))^C/N.                    \tag{15}
$$
In particular the power of $F$ in this bound does not
grow with the number of summands.

Take $k=k_0+41$ in the
[disjoint sampling argument](chen-gap-walk.md#5-disjoint-pairs-and-the-short-distance).
The site incidence bound still holds after the logarithmic
loss of picking the band. When at most 40 sampled slots
are common to the two $k$-subsets, (15) bounds the probability
of any specified difference on the remaining slots by Fourier
inversion. More common slots cost $O_k(X^{-2.05})$ as before.
Thus there is a site-disjoint sample giving
$\gg N/(F(\ln(2F))^C)$ distinct sums in an interval of length
$O(N)$. Subtract consecutive distinct sums at minimum distance
and cancel shared slots. This gives (1). The same translated
prime argument supplies a common odd positive position and
even partners on every edge.

## 6. Where the dependence on the tolerance enters

Even for a set of integers with very uniform counts in short
intervals, a freely chosen fraction about $1/F$ could consist
of multiples of $F$. All signed distances in this subset
would then be divisible by $F$. The majorant argument alone
therefore has a natural limitation. This example makes no
assertion about the actual tails.

If the odd part of the rational denominator were $q$,
then at $F>q$ the tolerance would force every retained
$T(e)$ to be exactly integral. Thus the order of two
modulo $q$ would divide $d$. The upper bound (1)
still allows this. To force a fixed distance as $F$ grows,
one needs information on how the true rounding classes
interact with gap residues, beyond the density bound (11).
