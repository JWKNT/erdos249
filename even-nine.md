# Nine signed columns with every current entry even

Use the notation of [the eleven-column test](eleven-test.md).
At every sufficiently large depth $K$, each integer $|z|\le0.99K$
admits a representation
$$
 z\equiv\sum_{n\in J} y_n W_K(n)\pmod{2^{\lfloor 2\log_2 K\rfloor}},
 \qquad |J|=9,\qquad y_n\in\{-1,1\},\qquad
                         a_n\equiv0\pmod2\quad(n\in J).
$$
The columns are distinct with endpoints inside
$((2+\delta)K,(3-\delta)K)$ for an absolute $\delta>0$.
We can also avoid any specified $\lfloor K/Q^2\rfloor$ positions,
where
$$
 L=\ln K,\qquad V=\ln L,\qquad Q=\exp(C V^2\ln V)
$$
and $C$ is a sufficiently large absolute constant.

The [previous avoidance result](disjoint-nine.md#1-avoiding-previously-used-columns)
left the current parities free. Simply adding the odd entries to
the forbidden list would use too many exclusions. Here we build
the required parity into the prime pairs used in the proof.

## 1. Prime pairs with four even current entries

Take the intervals and hypotheses of
[the prime pair estimate](bootstrap.md#1-completing-one-fixed-vertex).
In particular we count solutions of
$$
  p_1+\epsilon q p_2=h,\qquad p_1\in I,\quad p_2\in J,\qquad
            q\in\{1,2\},\qquad \epsilon\in\{-1,1\}.
$$
The primes lie in fixed proportional intervals at scale $K$,
$h\equiv1+q\bmod2$ and $|I\cap(h-\epsilon q J)|\gg K$.
Allow either orientation of the difference when $q=1$.
Fix any bounded positive integer multipliers $b_1,b_2$ with
$2K<b_i p_i<3K$ on these intervals. Require
$$
                  a_{b_i p_i-t}\equiv0\pmod2
                    \quad(i=1,2,\quad t=K,K+1).                 \tag{1}
$$

* Except for $O(K/L^{20000})$ values of $h$, there are
  $\gg K/L^2$ such pairs.
* For $L^{1000000}\le R\le Q^{200}$, except for
  $O(KR^{-1/40})$ values of $h$, there are
  $\gg KR^{-1/1000}$ such pairs.

For the first assertion, apply the unweighted proof in
[Section 3 of the prime pair estimate](bootstrap.md#3-prime-pairs-with-multiplier-one-or-two)
with major arc parameter $L^{1000000}$. Siegel–Walfisz
applies for every fixed power, and the exceptional bound there
before weakening is $O(KR^{-1/30}+KR^{-1/2})$.
Failure of (1) requires a prime or twice a prime at one of
the four indices, apart from $O(\sqrt K L)$ higher powers
per $h$ by [the totient formula](seven.md#1-prime-endpoints-with-even-current-entries).
Outside a bounded list of $h$, this costs $O(KV^3/L^3)$ pairs.
Indeed in the variable $p_1$ the three required prime values
have three distinct roots modulo all primes above a fixed constant
except divisors of a nonzero integer of size $K^{O(1)}$.
The only possible coincidences over the rationals have
$b_1 h=t$ or $b_2 h=\epsilon q t$, or $h=0$.
Use [the progression sieve](odd-valuations.md#11-a-sieve-in-one-progression)
with three forbidden residues, omitting those exceptional primes.
Its proof works unchanged for three residues at primes greater
than three. The omitted primes through $L$ cost $O(V^3)$ and
the larger ones a bounded factor, as in
[the two-residue estimate](seven.md#1-prime-endpoints-with-even-current-entries).

For the second assertion the error from this removal could exceed
the lower bound. Instead force an odd prime divisor of each
$b_i p_i-t$ using four distinct primes $\ell\le 4L$ larger than
$3,b_1,b_2$. For role one choose $\ell\nmid t(b_1h-t)$,
and for role two choose $\ell\nmid t(b_2h-\epsilon q t)$.
Again omit the bounded list of degenerate $h$. There are enough
primes by the prime number theorem, since the product to be avoided
at each choice, including previously chosen primes, is
$O(K^2 L^3)$. Prescribing $p_i\equiv t/b_i\bmod\ell$ forces
**both** prime variables nonzero at $\ell$. The four conditions
together are just
$$
       p_1\equiv r\bmod W,\qquad W\le L^5,\quad
        W\text{ squarefree},\quad (W,6)=1,\quad (r(r-h),W)=1 .
                                                               \tag{2}
$$
Then none of the four indices can be prime or twice a prime for
large $K$. The higher powers cost $O(\sqrt K L)$ as before.

## 2. One prime in a prescribed class

We verify the weighted estimate needed for (2), allowing all
these $W,r$ simultaneously. Use the weights $w$, prime sums
$S_I,S_J$, integrals $U_I,U_J$ and possible exceptional
conductor $D$ of
[the weighted proof](bootstrap.md#31-progressions-and-weights).
The range $\ln R=O(V^2\ln V)$ is inside the one used there.
Restrict the first sum by using
$$
 S_{I,r}(\alpha)=W^{-1}\sum_{j\bmod W}e(-jr/W)
                                 S_I(\alpha+j/W).
$$
Here $e(x)=\exp(2\pi i x)$. On the complement of the usual
major arcs $|\alpha-a/b|\le R/K$, $(a,b)=1$, $b\le R$, use
the minor arc estimate there for $S_J(\epsilon q\alpha)$.
For the factor $q=2$ use Dirichlet approximation through
$\lceil K/R\rceil$ after the change of argument. A denominator
$\le R/(qD)$ after a translation by $j/D$ would put $\alpha$
on a major arc, so only a constant factor changes. Take $D=1$
here if there is no weight twist. Parseval for $S_{I,r}$
costs no more than for $S_I$. This gives total squared integral
$\ll K^3 R^{-1/2}$ on these minor arcs.

On a major arc write $\alpha=a/b+u$ and $b'=b/(q,b)$.
The main term of the product $S_{I,r}(\alpha)S_J(\epsilon q\alpha)$
is
$$
 C_{b,W,r}(a)\frac{\mu(b')}{\varphi(b')}
                        U_I(u)U_J(\epsilon q u),\qquad
 C_{b,W,r}(a)=\frac1{\varphi([b,W])}
       \sum_{\substack{x\bmod[b,W]\\(x,[b,W])=1\\x\equiv r\bmod W}}
                         e(ax/b).                             \tag{3}
$$
Here $[b,W]$ is the least common multiple. In fact the proof of (7) of
[the major arc calculation](bootstrap.md#32-major-and-minor-arcs)
applies to each translated rational $a/b+j/W$ of reduced
denominator $b_0\le bW$. The progression moduli still lie below
$R^2$, even after including a conductor $D\le R^{1/10}$ since
$[b_0,D]\le R^{1.1}W<R^2$.
Averaging the main terms gives the reduced-class average in (3)
by character orthogonality on $\mathbb Z/W\mathbb Z$.

For clarity the squared error in replacing the product by (3)
on all major arcs is $\ll K^3R^{-1/15}$. The ordinary errors
$O(KR^{-20})$ from each sum are negligible even using the
trivial bounds for the other sum and total arc length $O(R^3/K)$.
If a large exceptional conductor $D>R^{1/10}$ occurs,
$b\mid b_0W$ and $D\mid b_0$ imply respectively
$\varphi(b_0)\ge\varphi(b)/W$ and $D\mid bW$.
Thus the extra error for the first sum is at most
$$
 \ll \mathbf1_{D\mid bW}\frac{W\sqrt D}{\varphi(b)}
                                   \frac K{1+K|u|}.
$$
The second has the same bound without $W$ in the numerator,
up to a constant. The main factors are bounded using
$|C_{b,W,r}(a)|\le W/\varphi(b)$ from the translated sums
and $\varphi(b')\ge\varphi(b)/2$. Integrating the squared errors
of the product therefore costs at most
$$
 \ll K^3 W^2 D^2\sum_{\substack{b\le R\\D\mid bW}}\varphi(b)^{-3}
 \ll K^3 W^5 D^{-1}(\ln R)^3\ll K^3 R^{-1/15},
$$
since $D/(D,W)$ divides $b$.

Bessel's inequality leaves error $O(KR^{-1/60})$ in every
coefficient except $O(KR^{-1/30})$ of them. Extending the
integrals in (3) to the full line costs
$O(K W(\ln R)^2/R)$ for each $h$. Fourier inversion supplies
the same overlap factor as in
[the unrestricted count](bootstrap.md#33-singular-series-and-exceptions).
We detail the change to the singular series.

Only squarefree $b$ contribute. Indeed at a prime power
$\ell^j\Vert b$, $j\ge2$, the top digit of $x$ is free even
under (2), and summing the primitive additive character gives
zero. For squarefree $b$ factor the reduced-class average
and the character $e(-ah/b)$ by the Chinese remainder theorem,
summing over the primitive characters at each divisor prime.
Away from $W$ this gives the original factors. At a prime
$\ell\mid W$ the two contributions, according as $\ell\nmid b$
or $\ell\mid b$, total
$$
   \frac1{\ell-1}-\frac{c_\ell(r-h)}{(\ell-1)^2}
               =\frac{\ell}{(\ell-1)^2},
$$
where $c_\ell$ is the Ramanujan sum and (2) gives the equality.
In particular the full product is $\gg 1/W$.
For $b=dv$ with $d\mid W$, $(v,W)=1$, the factor from all
primes in $W$ for this choice of $d$ has absolute value at
most one. The other part has magnitude at most
$(v,h)/\varphi(v)^2$ for squarefree $v$, including the factor
at two. Summing the absolute tail $dv>R$ over $0<|h|=O(K)$
therefore costs
$$
 \ll \sum_{d\mid W}\sum_{v>R/d}
                 \frac{K\,\tau(v)}{\varphi(v)^2}
 \ll K W^2 R^{-1+o(1)}
$$
by the divisor bound, with $\tau$ the number of divisors.
We can allow another $O(KR^{-1/2})$ exceptions to make this
tail $O(R^{-1/60})$ per remaining $h$.

There are at most $L^{10}$ choices of $W,r$ in (2). Even after
taking their union the exceptional count is $O(KR^{-1/40})$.
For all other compatible $h$ the weighted count is $\gg K/W$.
Each pair has weight $O(L^2 R^{1/5000})$ by the bound on $w$,
giving $\gg KR^{-1/1000}$ actual pairs. This completes
Section 1.

## 3. Restricting the physical columns

Follow [the avoidance proof](disjoint-nine.md#1-avoiding-previously-used-columns)
with a sequence of failures and shrinking endpoint margins.
From the start count multiplicities **only on allowed even
current entries**, removing the extra forbidden positions too.
For any fixed multiplier $b$ the requirement that both columns of
$bp$ be even in the current row removes $O_b(K V^2/L^2)$ primes,
by the same two-residue sieve as in Section 1. This also works
for the auxiliary fixed multipliers. The following checks show
where this loss matters.

1. The [color restriction](colors.md) uses only the allowed
   physical pool, including in all replacements of labels.
   In the [seed](seed.md) and [propagation](propagate.md)
   we may discard any $o(K/L)$ primes in each form by the
   [extension lemma](extensions.md), including its last
   second-moment argument for non-root forms. Thus the number
   $m$ of retained heavy-left vertices on the four types
   in $(2.002K,2.998K)$ is $o(K/L)$.
2. In [the quantitative estimate](bootstrap.md) use the two
   conclusions of Section 1 here. For $m\ge K/L^{10000}$
   the first loses $o(m)$ vertices because each $h$ has
   bounded multiplicity. The additional forbidden positions
   cost $O(K/Q^2)=o(K/L^2)$ pairs at a time. The fourth moment
   still gives $m\gg K/L$, a contradiction. For
   $K/Q^2\le m<K/L^{10000}$ take $R=(K/m)^{100}$.
   This lies in the second range of Section 1, with $o(m)$
   exceptional vertices. The supply per remaining vertex is
   $\gg K(m/K)^{1/10}\ge K/Q^{1/5}$. The same additional
   exclusions are negligible. Thus the triangle count
   $\gg mK(m/K)^{1/10}$ still contradicts $O(m^2)$.
   The progression losses $O(K^2/H)$ are negligible here
   since $H=\exp(\sigma L^{1/9})$ dominates every fixed
   power of $Q$.
3. In [the final adjustment](shifts.md) count left labels
   on the prime and twice-prime pairs in the full interior
   window **that are allowed and have both entries even**.
   This is a subcount of the pool just treated, so the number
   of heavy-left endpoints is at most $K/Q^2$ at the same
   or a larger threshold. The initial step there already
   asks for three even entries, including the successor.
   Its $O(K/Q^2)$ extra excluded endpoints and $O(K^2/Q^2)$
   extra excluded triples are harmless. All copies giving
   the successor adjustment come from this retained pool.
   In completing it by $p_1-p_2=2(z-w_e)$ apply Section 1
   with $R=Q$ and $q=1$. It supplies the four even entries
   for the complementary primes, with at most $O(KQ^{-1/40})$
   exceptional differences. As there, these exceptions cost
   $o(K/L)$ successors after the totient multiplicity bound.
   For every remaining successor the $\gg KQ^{-1/1000}$
   choices absorb the forbidden positions, heavy-left
   endpoints and overlaps, leaving at least $KQ^{-1/4}$
   pairs. The five-color argument and doubling of a pair
   now work entirely inside the allowed even pool.

These steps give the same contradiction as in the avoidance
proof. Each successful construction has exactly nine distinct
columns, including for $z=0$, as checked there. This proves
the theorem. By reduction it holds for every smaller power of
two as well.

[Finite checks](experiments/support/even_audit.py) compare the
modified local factors with direct residue counts through 23
and test the four simultaneous divisibility conditions for
9,600 choices of parameters. These checks concern the local
algebra only.
