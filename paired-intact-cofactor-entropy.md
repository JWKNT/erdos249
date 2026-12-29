# Entropy from the cofactors of the largest primes

Consider the actual proper-divisor turns in the
[disjoint trial](paired-disjoint.md). At either reference we estimate
the entropy of a prescribed block of binary digits of the turn.
We take the entropy over the full set of rows at a fixed start,
then average over a bounded number of consecutive starts.
For almost all blocks of starts the lower bound is $.0608$ bits
per digit throughout the middle range. Closer to the low end
of the integer numerator the rate increases to $.16515$.
Both bounds allow information from the opposite side of the
gap, including digits of the actual and omitted terms there.

The proof counts how many consecutive increments can be handled
together, using just the marginal law of each largest prime.
For a group of increments the product of their cofactors
determines the size of the arithmetic progression to be tested.
A Fourier estimate in §8 permits products up to $X^{.9-\eta}$
with only $\lfloor X^{.8}\rfloor$ rows in the trial.
The estimates also hold for the genuine omissions, leaving
strict separation at frequency one open.

Use an integer scale $X$, $m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$,
$P=m/10$ and $\Pi=\prod_{p\le P}p$ over primes. Write
$e(y)=\exp(2\pi i y)$, $\|y\|$ for distance to the nearest integer,
$\Delta_b f(x)=f(x+b)-f(x)$ and $P^+(z)$ for the largest prime
factor of $z>1$. Let $\mathcal D$ denote the Dickman function,
one on $[0,1]$ and satisfying $s\mathcal D'(s)=-\mathcal D(s-1)$
for $s>1$. Put
$$
    \lambda=1-\int_1^\infty \frac{\mathcal D(s)}{s^2}\,ds,
               \qquad \lambda>.62432
$$
with a numerical check in §7. Use Shannon entropy in bits.
For integers $1\le w\le J$, let
$$
       [Z]_{J,w}=\lfloor 2^{w-J}Z\rfloor\bmod 2^w .
$$
This word reads positions $J-w,\ldots,J-1$ of the integer
part rounded down, starting at position zero. In all results
$w/B\to\infty$.

For $z>1$ the proper-divisor sum is
$$
 V(z)=\sum_{\substack{d\mid z,\ 1<d<z\\(z/d,\Pi)=1}}\varphi(d)
     =zF_P(z)-\mathbf1_{(z,\Pi)=1}-\varphi(z),\qquad
 F_P(z)=\prod_{p\le P,\ p\mid z}(1-1/p).
$$
Indeed, write $z=uv$ with $u$ the full part supported on
primes $\le P$. Including both possible endpoints gives
$\varphi(u)\sum_{d\mid v}\varphi(d)=zF_P(z)$.

## 1. Statements

### Integer words, including the low end

Take $n$ uniform in an interval of $\asymp X$ integers and set
$$
 \begin{aligned}
  f(n)&=\sum_{j=1}^l c_j f_j(n+d_j),\qquad l=1\text{ or }2,\\
  T_f(n)&=\sum_{j\ge1}2^{-j}f(n+j),\qquad
  W_{D,f}(n)=\sum_{j=1}^D 2^{D-j}f(n+j).
 \end{aligned}
$$
The $c_j$ are fixed nonzero integers, the $f_j$ may each be
$\varphi,\varphi/2$ or $V$, and any two shifts are spaced by
more than $m$. Require $n+d_j\asymp X$ throughout the interval.
For $W_{D,f}$ take $J\le D\ll X$. The shifts and $D$ may depend
on $X$. In particular one can take $\Delta_F V$ for every legal
strict gap $F$. Write $Z$ for either observable, optionally
multiplied by an odd integer prescribed at this scale.

For any $\epsilon>0$ there exists $c>0$ such that
for $w\le J\le c m$ and $w/B\to\infty$,
$$
 \boxed{H([Z(n)]_{J,w}\mid n\bmod 2^J)
       \ \ge\ (1-l(1-\lambda)-\epsilon)w.}                    \tag{1}
$$
Thus the coefficients are $.62432$ for one address and
$.24864$ for a signed pair, with sufficiently small $c$.
This improves the $1/2$ rate of
[Middle Entropy](middle-entropy.md) on this range for the
unpaired totients and adds conditioning on the index.
One may give any additional record of entropy $o(w)$ by the chain rule.

### The complete row sample, with both original differences

Use the [strict pairs with multiplicity](paired-gap-correlation.md#3-a-majorant-for-strict-gaps)
and write $F$ for the positive gap of a pair. These are the
pairs selected in that construction, preserving the original
two positions and odd pairing. They satisfy
$$
 m^{1.08}\le F\le .075X,\qquad
 3Q_X\mid F,\qquad Q_X=\operatorname{lcm}
        (1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor).
$$
Take a legal prime $p_*\in[m^3,2m^3]$, meaning that it divides
none of $F+v$ for integers $|v|\le 3m$. Put
$$
 \begin{gathered}
 h=2p_*\Pi,\qquad d_0=2h,\qquad N=\lfloor X^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt{B}/4)}\right\rfloor .
 \end{gathered}
$$
The scan consists of the consecutive starts $t=3a-3+j$ for
$4\mid a$, $.852X\le a\le .878X$, $0\le j\le 11$. Take
$r$ uniform over $N\le r<2N$ and $x=t+d_0r$. Write
$$
 \begin{aligned}
  Z_D(x)&=\sum_{j=1}^D2^{-j}V(x+j),\\
  A_i(t,r)&=\Delta_F\Delta_h Z_L(x)-\Delta_F\Delta_h Z_m(t+ih),\\
  Y_i(t,r)&=\Delta_F\Delta_h Z_\infty(x)
                            -\Delta_F\Delta_h Z_\infty(t+ih),\\
  U_i(t,r)&=A_i(t,r)-Y_i(t,r),\qquad i=0,1.
 \end{aligned}
$$
Thus $A_i$ is the actual turn and $U_i$ is the omitted turn
with the sign used in the cosine comparison. The
original lengths, signs and all $N$ rows of the disjoint trial
are used, with $h$ equal to $3H$ there. By the prime number
theorem $d_0=X^{\gamma+o(1)}$, $\gamma=.1/\ln 2$, so
$d_0N=X^{\Lambda+o(1)}$, $\Lambda=.8+\gamma<1$.

Fix $\epsilon>0$ and any sufficiently large fixed $K$ depending
on $\epsilon$. For sufficiently small $c>0$, take
$$
         R=\min(J,m-J),\qquad w/B\to\infty,\qquad w\le cR.
$$
Outside a proportion $o(1)$ of the strict pairs, at **every**
legal step, all but $o(X)$ blocks of $K$ consecutive starts
$t,\ldots,t+K-1$ in the scan satisfy
$$
 \boxed{
 \frac1K\sum_{s=0}^{K-1}
   H_r\big([2^L A_i(t+s,r)]_{J,w}\big)
      \ \ge\ \Big(1-\frac{2(1-\lambda)}{.8}-\epsilon\Big)w
          \qquad (i=0,1) .}                                  \tag{2}
$$
The rate on the right exceeds $.0608$ when $\epsilon$ is small enough.
For $J\le c_3 m$ the rate improves to $.16515$ by (13) of §8.
The starts may depend on the step. Both references may be replaced
at every time by arbitrary real constants. Also the **whole** upper
side of the gap in the remote term may be replaced by any fixed
real function $b(x+F)$ prescribed before selecting the strict pair
and physical start. One may prescribe $m^{O(1)}$ choices per step.
The four remote columns in the unmodified test are covered.
Reversal of the two gap sides is allowed.

After fixing $t$, the entropy in (2) is taken only over $r$.
The word reads fractional bits in positions $L-J+1,\ldots,L-J+w$
of the ordinary first harmonic turn, since $L=m-O(B)\ge J$.
For some fixed $a_0>0$, reducing $c$ if needed,
one may take every entropy in (2) conditional on the common data
$$
               G(x+F),\qquad D(r),\qquad r\bmod q
                \qquad (1\le q\le 2^{a_0R}).                 \tag{2a}
$$
Here $G,D$ are arbitrary functions prescribed as for $b$,
each with at most $2^{a_0R}$ values. They must be fixed before
the choice of pair and physical start. The same data at the
base $x=t+d_0r$ are disclosed throughout the block. The modulus
$q$ may be chosen after seeing the pair and start.
For instance $G$ can record individual words at all $K$ times
in **both** complete upper columns, for both the actual terms
and their true omissions, even to a total of $\lfloor a_0R\rfloor$
bits. This budget can exceed the combined tested word lengths
by an unbounded factor if $w=o(R)$. The row code $D$ may use
ordinary intervals, residues, or any prescribed partition of
the rows with the indicated number of cells.

The conclusion survives adding arbitrary side information of
entropy $o(w)$ at each start. In particular one may reveal the
first $o(w)$ binary digits of all actual and omitted turns and
both references at all $K$ times, and any fixed collection of
divisibility records with $o(w)$ entropy.

### Why the estimates permit exact agreement

All conclusions in (2) and (13) hold also with $U_i$ in place
of $A_i$. Indeed $Y_i(t+1,r)-2Y_i(t,r)$ is an integer by the
recurrence for $Z_\infty$ and integrality of $V$. Thus the
increments used in §2 for $2^L U_i$ and $2^L A_i$ agree
modulo $2^J$. This allows the digits of the omission to supply
all the entropy detected in the actual turn.

More precisely, for $S=\sum_{n\ge1}2^{-n}\varphi(n)$ we have
$$
   Y_i(t,r)\equiv
    -2^t(2^F-1)(2^h-1)(2^{d_0r}-2^{ih})S\pmod1 .
$$
The terms $zF_P(z)-\mathbf1_{(z,\Pi)=1}$ are affine in the
index of translation by $h$, so cancel upon taking the
differences. For $\varphi$ drop the integral prefixes of
$2^z S$ as in [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation).
If $S$ is rational, the order of two modulo the odd part of
its denominator divides $Q_X$ eventually, and any power of two
in the denominator divides $2^t$. Then $Y_i$ is integral and
all the words of $A_i$ and $U_i$ in (2) agree exactly.

## 2. Why a single marginal yields the rate

Consider a path of $K$ observations $Z_s$ with $K-1$ increments
$Z_s-2Z_{s-1}$ taken modulo $2^J$. Each increment is a signed
sum of entering terms plus a known constant. For $T_f$ this
uses $T_f(n+1)-2T_f(n)=-f(n+1)$. For $W_{D,f}$ use
$$
             W_{D,f}(n+1)-2W_{D,f}(n)
                  = f(n+D+1)-2^Df(n+1).
$$
For $2^L A_i$ the reference rotation is fixed over $r$ and the
remote increment is $\Delta_F\Delta_h V(x+L+s)$ modulo $2^J$.
A pair of vertex words allows at most three possibilities for
the increment word, by the two floor errors. Adding a known real
constant costs at most another binary choice.

At each edge $s$ take the $l$ marked inputs $z_{s,j}$. In
(1) these are all the entering terms. In (2) use **only**
$z_{s,1}=x+L+s$, $z_{s,2}=z_{s,1}+h$ on the lower side,
so $l=2$. The upper side will enter as a bounded factor
in the Fourier argument, without restrictions on its cofactors.
In (1) put $g_{s,j}=1$ and in (2) take $g_{s,j}=(z_{s,j},d_0)$.
Define the cost
$$
 u_s=\sum_{j=1}^l\log_X \frac{z_{s,j}/g_{s,j}}{P^+(z_{s,j}/g_{s,j})}.
$$
For the marginal distribution use the ordinary largest-prime law
or [Large Factor (1)](paired-intact-large-factor.md#1-statement)
on the progression in (2). In either case
$\mathbb E u_s\le l(1-\lambda)+o(1)$ uniformly. Indeed if
$a=1-\log_X g_{s,j}\le1$, the contribution has limiting mean
$a(1-\lambda)$ up to $o(1)$ by boundedness and integration of
$\mathcal D(1/x)$ on $(0,1]$. The ordinary version follows by the
same inclusion and exclusion with primes $>X^\theta$ for fixed
$\theta$. Products up to $X^{1-\eta}$ have individual rounding
errors summing to $O_\theta(X^{1-\eta})$. For larger products
through $CX$ use the trivial upper bound $O_C(X/\text{product})$
on the count of multiples, whose total normalized cost is
$O_\theta(\eta)+o(1)$ by reciprocal prime summation. This gives
the same factorial measures and the same Dickman law as in Large Factor.

Here is the entropy step. Write $A=1$ in (1) and $A=.8$ in (2).
Fix $\eta>0$ small. Start with a running sum of zero and accept
successive edges while the added cost would give sum $\le A-\eta$.
When this fails, skip that edge and restart with running sum zero.
Each skip pays for more than $A-\eta$ in disjoint sets of edges.
The expected number accepted is therefore at least
$$
      (K-1)\big(1-l(1-\lambda)/(A-\eta)-o(1)\big).             \tag{3}
$$
There is no joint-distribution assumption here. Each accepted run
of $k$ edges has $k+1$ vertices, disjoint from all other such runs.

Here is the estimate needed for each fixed interval $I$ of
$k$ edges. Let $\mathcal R$ be $n\bmod 2^J$ in (1) or the
data of (2a) in (2). There is an exceptional event $\mathcal E$
of arbitrarily small fixed probability $\le\delta$, common to
the finitely many intervals. For every function $g$ of the
record with values in tuples of $k$ words,
$$
 \Pr\left(
    \mathcal E^c,\ \sum_{s\in I}u_s\le A-\eta,\quad
    ([Z_s-2Z_{s-1}]_{J,w})_{s\in I}=g(\mathcal R)
             \right)\le 2^{-kw+o(w)} .                       \tag{4}
$$
In (2) the probability is over $r$ only and the prediction
function can depend also on the chosen pair and start.

Disclose the acceptance pattern and whether $\mathcal E$ occurred.
On a pattern of mass $\pi>0$ outside $\mathcal E$, each maximal
accepted run has tuple entropy at least $kw-o(w)+\log_2\pi$
conditionally on $\mathcal R$. Indeed the best conditional
point guess succeeds with probability at most $2^{-kw+o(w)}/\pi$
by (4). Entropy is at least the negative logarithm of that
probability by Jensen's inequality.
Thus the sum of vertex entropies on that run is at least this
lower bound minus $O(K)$, by the floor errors. Sum disjointly
and average over the finitely many patterns. Conditioning on
the pattern and $\mathcal E$ can only decrease entropy on
average. The $\log_2\pi$ terms cost $O_K(1)$ in total, and
the discard loses at most $K\delta w$. By (3) we get
$$
   \frac1{Kw}\sum_{s=0}^{K-1} H([Z_s]_{J,w}\mid\mathcal R)
    \ \ge\ (1-1/K)\left(1-\frac{l(1-\lambda)}{A-\eta}\right)
          -\delta-o(1).
$$
Choose $\eta$ small, $K$ large, $\delta$ small, in that order.
In (1) stationarity up to bounded end losses
gives the bound on the individual entropy. To see this for
conditional entropy too, at vertex $s$ the information
$n\bmod2^J$ is equivalent to $(n+s)\bmod2^J$, and the shifted
joint distributions differ by $O(K/X)$ in total variation on
at most $2^{J+w}$ atoms. The entropy loss is
$O_K((J+w+\ln X)/X)$, by coupling the two indices to agree
off the end intervals and disclosing the disagreement flag.
This proves both statements given (4).

## 3. Hiding one prime at each input for (1)

### Two valuation estimates

For $z$ uniform on an interval of $\asymp X$ integers with
$z\asymp X$, we will use
$$
 \mathbb E\big(v_2(z)+v_2(\varphi(z))\big)\ll B,\qquad
 \Pr\big(\Omega(z)+\Omega(\varphi(z))>B^5\big)=o(1),
$$
where $v_2$ is the exponent of two and $\Omega$ counts prime
factors with multiplicity.
The first follows by summing reciprocal powers of two and
$\sum_{p\le CX}v_2(p-1)/p\ll B$. For the latter sum, at
$Y<p\le 2Y$ count primes $1\bmod 2^j$. For $2^j\le\sqrt Y$
there are $O(Y/(2^j\ln Y))$ by Brun–Titchmarsh. For larger
$2^j$ use the trivial $O(Y/2^j+1)$ through $2Y$.
Sum over $j$ and dyadic ranges. The same bound and proof
appear in [Pair Deficit §2](paired-intact-pair-deficit.md#cofactor-restrictions).

For the second estimate, $\mathbb E\Omega(z)\ll B$ by summing
reciprocal prime powers, and
$$
 \sum_{p\le CX,\ \Omega(p-1)>B^2}1/p
  \le (3/2)^{-B^2}\prod_{p\le CX}(1-3/(2p))^{-1}
  \ll (3/2)^{-B^2}m^{O(1)}.
$$
Thus except on probability $o(1)$ we have $\Omega(z)\le B^2$
and $\Omega(p-1)\le B^2$ for each $p\mid z$. The prime-power
formula gives the claim.

Both estimates also hold averaged over starts and rows at
any one of the marked inputs in (2), since at fixed row
the start runs over an ordinary interval. Thus outside $o(X)$
starts per step we may discard $o(1)$ of the rows to require
$$
        v_2(z),v_2(\varphi(z))\le D_1=\lfloor\sqrt{BR}\rfloor,
       \qquad\Omega(z)+\Omega(\varphi(z))\le B^5
$$
at all $2(K-1)$ lower inputs. Indeed the joint failure probability
is $o(1)$ by Markov and $R/B\to\infty$. Apply Markov once more
to the conditional failure probability at a given start.

### Prime selection and congruences

Fix an interval of $k$ edges, and index its $b=lk$ distinct
addresses by $\nu$. Write $z_\nu=n+d_\nu$ after absorbing shifts.
Choose $0<\alpha<\sigma\ll\eta$ sufficiently small with
$\sigma/\alpha$ sufficiently large, all depending only on the
fixed data and the permitted loss. We may require
$$
 z_\nu=a_\nu q_\nu p_\nu,\qquad
 p_\nu=P^+(z_\nu)>X^\sigma,\qquad
 X^\alpha<q_\nu\le X^\sigma
$$
with $p_\nu,q_\nu$ simple primes (each of exponent one)
and each $q_\nu$ dividing no other address. The loss from $p_\nu$ uses the Dickman law at
fixed $\sigma$ and $\mathcal D(u)\to0$.
For existence of $q_\nu$, the count of primes in the indicated
band dividing $z_\nu$ has mean $\ln(\sigma/\alpha)+o(1)$ and
variance at most the same up to $o(1)$, by the Chinese remainder
theorem and $X^{2\sigma}=o(X)$. Repeated large factors cost
$o(1)$ by the square count, and at shared primes sum $1/p+O(1/X)$
over the $O_K(m)$ prime factors of differences. These exclusions
fit the permitted loss by Chebyshev, since
$\ln(\sigma/\alpha)$ can be arbitrarily large.

We may also suppose $v_2(a_\nu),v_2(\varphi(a_\nu))\le C B$
for sufficiently large $C$ by the first estimate and Markov,
since $a_\nu\mid z_\nu$ implies $\varphi(a_\nu)\mid\varphi(z_\nu)$.
Put $D_*=\lfloor\sqrt{Bw}\rfloor$.
Discard $v_2(p_\nu-q_\nu)>D_*$ as well.
Indeed for fixed $a,q$, the number of $p$ to consider is
$O(X/(aq2^{D_*})+1)$ and $aq\le C X^{1-\sigma}$.
Summing the two terms over all integers $a,q$ costs
$O(Xm^2 2^{-D_*}+X^{1-\sigma}m)=o(X)$.

Fix the $a_\nu$ and write $M=[a_1,\ldots,a_b]$ for their lcm.
Then $\prod a_\nu q_\nu\le X^{1-\eta}$ on the required cost
event. Let $D'=J+2+\lceil CB\rceil$. For each choice of $q_\nu$
and $n\bmod 2^{D'}$, the divisibilities $a_\nu q_\nu\mid z_\nu$
leave at most
$$
         \frac{X\,2^{O(B)}}{2^{D'} M\prod_\nu q_\nu}          \tag{5}
$$
choices, by the Chinese remainder theorem, since
$2^{D'}\le X^{\eta/2}$ for $c$ small. Here the $q_\nu$ are
distinct and coprime to $M$, and $(M,2^{D'})\le 2^{CB}$.
Now consider the sum over $q_\nu$ in (5) for fixed $a_\nu$
and residue of $n$. The quantity $c_\nu=z_\nu/a_\nu\bmod 2^{J+1}$
is determined at every compatible choice. Both $q_\nu,p_\nu$
are odd, and
$$
 \varphi(z_\nu)
    \equiv \varphi(a_\nu)(q_\nu-1)(c_\nu/q_\nu-1)
                                          \pmod{2^{J+1}}.     \tag{6}
$$
The affine part and indicator for $V$ are determined modulo
$2^{J+1}$ since both large primes exceed $P$ and
$z_\nu F_P(z_\nu)=(a_\nu F_P(a_\nu))(z_\nu/a_\nu)$.
The same congruence therefore controls the actual proper-divisor
reading, including all its terms.

Fix the $q_\nu$ at all but one address per edge.
A specified word at an edge leaves at most $O(2^{J-w})$
possible residues for $(q_\nu-1)(c_\nu/q_\nu-1)$ modulo
$2^{J-O(B)}$, with the fixed valuations and coefficients included.
This follows by first completing the word by all its low bits,
then solving the resulting single linear congruence.
More explicitly, multiply the congruence by two to cover
$\varphi/2$. The coefficient of the displayed product is
$\pm c_j\varphi(a_\nu)$ times an odd multiplier and possibly
two, so has valuation $O(B)$. Division fixes the product modulo
$2^{J+1}$ divided by this power of two. For each
residue there are $\le 2^{O(D_*+B)}$ possible $q_\nu\bmod 2^{J+1}$.
Indeed given one solution $q$, a second $q'$ at precision $d$
satisfies
$$
                 2^d\mid(q'-q)(q'-c_\nu/q).
$$
The two centers have difference of valuation $\le D_*$.
One factor must be divisible by $2^{d-D_*}$.
As $2^{J+1}<X^\alpha$ for sufficiently small $c$, summing
$1/q_\nu$ over integers in the resulting classes costs
$\le2^{-w+o(w)}$ on each marked address, including the
$O(m)$ cost of dyadic intervals. On all other addresses use
the harmonic sum.

Finally
$$
 \sum_{a_1,\ldots,a_b\le 5X}\frac1{[a_1,\ldots,a_b]}
  \le \prod_{p\le5X}\left(1+\sum_{v\ge1}(v+1)^b p^{-v}\right)
  \le m^{O_b(1)}.                                               \tag{7}
$$
Replace $5$ by any fixed upper ratio when needed.
Summing (5) over $a_\nu$ and the $2^{D'}$ possible residues of $n$
gives (4), since $B=o(w)$.

## 4. A joint majorant for (2)

Here we extend the [two-address majorant](paired-intact-pair-middle.md)
to any fixed number of entering slots with total cofactor cost
below $.8-\eta$. The mass may grow as a power of $m$, since
only word entropy is needed. Thus we can omit the sieve. This
also lets us use more than two addresses without introducing
a new sieve constant.

Put $R=\min(J,m-J)$ and take $0<\eta<.005$ in §2.
All letters $O,\ll$ below may depend on $K,\eta,\delta$.
Fix a run of $k$ edges and use its $b=2k$ lower-side inputs
$z_\nu=x+c_\nu$, with $c_\nu=L+s$ or $L+s+h$.
On each residue of $x\bmod d_0$, put
$$
   g_\nu=(z_\nu,d_0),\quad H_\nu=d_0/g_\nu,\quad
   W_\nu=z_\nu/g_\nu,\quad f_\nu(v)=\varphi(g_\nu v)/\varphi(g_\nu).
$$
In row coordinates $W_\nu$ has stride $H_\nu$ in a reduced
class. Set $\xi=\eta/10000$ and require
$\log_2 g_\nu\le\xi R$ for every input. This costs $o(X)$
starts since the average $\ln g_\nu$ over the start scan
is $O(B)$, by summing $\ln p/(p-1)$ for $p\mid d_0$ and
paying $O(m/X)$ for rounding, and $R/B\to\infty$.
Set the measures below to zero on classes failing this test.

Call $J\ge(\Lambda-\eta/4)m$ late.
Put $Y=X$ if not late, $Y=2^{m-J}$ otherwise.
Fix $0<\alpha<\sigma<\xi$ sufficiently small, the ratio
$\sigma/\alpha$ sufficiently large. Also remove the exceptional starts of §3.
The following requirements then discard a fraction at most
$\delta$ of the original rows, simultaneously over all intervals
in the block, on every remaining start.
They are needed only on intervals of total
cost $\le .8-\eta$.

* At each input take $p_\nu=P^+(W_\nu)$,
  $b_\nu=W_\nu/p_\nu$. Then
  $\prod b_\nu\le X^{.8-\eta}$ by assumption, and
  $p_\nu>X^{.19}$ for large $X$. Require $p_\nu$ simple.
  Designate a simple prime $\ell_\nu$ in
  $(Y^\alpha,Y^\sigma]$ dividing $b_\nu$ and no other $b_i$.
  The square and shared-prime counts and the second moment
  used in §3 apply. Specifically a prime in the band is
  prime to $d_0$ eventually, the error per congruence is
  $O(1/N)$, and $Y^\alpha$ exceeds every fixed power of $m$.
  The second moment uses $O(Y^{2\sigma})$ congruences. For
  repeated primes in the band or above $X^{.19}$, sum over
  $p\ll\sqrt X$ with $p^2\mid W_\nu$, paying
  $O(\sqrt X/N)$ for rounding.
* Require $\ln\gcd(b_i,b_j)\le m^{2/3}$ for $i\ne j$.
  A common divisor divides the fixed nonzero $c_i-c_j$.
  For its prime powers the progression probability is
  at most $1/p^d+O(1/N)$ when possible, by testing just
  one $W_i$. The expected log gcd is $O(B)$ by summing
  $\ln p/(p-1)$ over the prime divisors of $c_i-c_j$,
  separating at $m^2$, and paying $O(m/N)$ for rounding.
* Put $B_\nu=b_\nu/\ell_\nu$. Require
  $v_2(B_\nu),v_2(f_\nu(B_\nu))\le D_1$ and
  $\Omega(B_\nu)+\Omega(f_\nu(B_\nu))\le B^5$.
  These hold on the retained rows by §3, since $B_\nu\mid z_\nu$
  and $f_\nu(B_\nu)\mid\varphi(z_\nu)$.

For fixed $g_\nu$, the last test gives $X^{o(1)}$ admissible
preimages of each value of $f_\nu$. Indeed a complete prime
power $p^a$ in $B_\nu$ contributes $p^a$ if $p\mid g_\nu$,
and $p^{a-1}(p-1)$ otherwise. Distribute at most $B^5$ output
prime factors among at most $B^5$ ordered groups, allowing empty
groups. In each group choose $a=O(m)$ and one of the two formulas.
The prime is then determined by strict monotonicity. This gives
$\exp(O(B^6))$ possibilities in all, as in the
[multiplicity estimate](paired-intact-chirp.md#a-multiplicity-estimate-for-theorem-1).

Now form a positive measure at each $x$ using **all** tuples
$B_\nu,\ell_\nu$ subject to these tests on the tuple, with the
size, shared prime, simplicity of $\ell_\nu$, gcd, valuation
and prime count tests and $\prod b_\nu\le X^{.8-\eta}$.
Require $b_\nu\mid W_\nu$ and $(b_\nu,H_\nu)=1$, but make
no tests on $W_\nu/b_\nu$. Insert mass one at the vector
of $k$ turns, whose component at edge $s$ is
$2^{-J}(\widetilde V_{s,1}-\widetilde V_{s,2})$ for the
two lower addresses in their order in §2. Use
$$
   \widetilde V_\nu=z_\nu F_P(g_\nu)-\mathbf1_{(g_\nu,\Pi)=1}
        -\varphi(g_\nu b_\nu)(W_\nu/b_\nu-1) .                 \tag{8}
$$
The signs are those of the lower side of $\Delta_F\Delta_h$.
The true vector occurs with mass at least one on the retained
event of the required cost. Indeed $p_\nu$ is large and simple,
and $F_P(z_\nu)=F_P(g_\nu)$ since $\Pi\mid d_0$.
An edge gets the opposite-side contribution from $x+F$ separately
in §6.

For $\mathbf k\in\mathbb Z^k$ let $\mathcal F_{\mathbf k}(x)$
be the integral of $e(\mathbf k\cdot\mathbf z)$ against this
measure in turns $\mathbf z$. Its mass $\mathcal F_{\mathbf0}$
has fourth moment $m^{O(1)}$ over the ordinary interval of $x$,
since it is bounded by $\prod_\nu\tau(z_\nu)^2$. Here $\tau$
counts divisors and $\tau_s$ counts ordered products of $s$
positive integers. Use Hölder and
$\tau(a)^d\le\tau_{2^d}(a)$ by grouping the $d$ divisor
exponents at each prime according to the subsets of coordinates
above successive levels. The inequalities
$\sum_{a\le Y}\tau_s(a)\le Y(1+\ln Y)^{s-1}$ follow by harmonic
summation.

On a block of $N$ rows on a single residue put
$M=[b_1,\ldots,b_b]$. The divisibilities give at most one
class modulo $M$. Thus the mean mass is $m^{O(1)}$ by (7)
and $M\le X^{.8-\eta}$, allowing at most $O(m)^b$ choices
for the marked primes at fixed $b_\nu$.
We will use uniformly on such blocks
$$
 \sup_{\beta\in\mathbb R}
 \left|N^{-1}\sum_r\mathcal F_{\mathbf k}(x_0+d_0r)e(\beta r)\right|
                        \le 2^{-c_1 R},
 \qquad 0<\|\mathbf k\|_\infty\le 2^{\xi R},                   \tag{9}
$$
for some fixed $c_1>0$ and inputs of size $\asymp X$.

## 5. Proof of (9)

This is the resonance and late reciprocal estimate from
[Pair Middle §§3–4](paired-intact-pair-middle.md#3-the-first-two-depth-ranges)
with the following product bounds. Choose an input 1 with
nonzero signed coefficient $k_1$ and write $\ell=\ell_1$.
The affine pieces of (8) on the residue can be put into the
arbitrary additive twist. Put $Q=2^J$, $T=\prod b_i$.
In all cases $X^{-o(1)}T\le M\le T$ by the gcd tests.

For fixed $B_1$ and all other $b_i,\ell_i$, the frequency
on the row class in its free index is of the form
$$
              L_\ell=\beta'\ell+\frac{k_1 H_1\varphi(g_1) v}{Q}
              ,\qquad
              v=(M/b_1) f_1(B_1).                            \tag{10}
$$
Indeed $M=P_0\ell$ with $P_0=[B_1,b_2,\ldots,b_b]$ independent
of $\ell$, and $\varphi(g_1 b_1)=(\ell-1)\varphi(g_1 B_1)$.
The step in (8) for every other input is a multiple of $\ell$
with quotient independent of $\ell$. The term $v$ is a positive
integer independent of $\ell$, at most $T$.
The geometric sum costs $\ll\min(N/M,1/\|L_\ell\|)$.

### Small $J$

Suppose $J\le(\eta/4)m$. Since $N/M\gg X^\eta$, the
terms with $\|L_\ell\|>X^{-\eta/2}$ save $X^{-\eta/2}$ against $N/M$,
up to an absolute factor. At two exceptional primes
$\ell,\ell'$ cross multiplication puts
$$
        (\ell-\ell') k_1 H_1\varphi(g_1)v/Q
$$
within $2X^{\sigma-\eta/2}<1/Q$ of an integer. It is integral.
The reduced denominator of the intercept is at least
$2^{J-2\xi R-O(D_1)}$ since $v_2(H_1)\le3$,
$v_2(\varphi(g_1))\le\xi R$ and
$v_2(M/b_1)\le\max_i v_2(b_i)\le D_1$. Thus all exceptional
primes for these fixed data lie in one class modulo this
denominator. Summing their reciprocal mass dyadically gives
$\ll m(2^{-J+2\xi R+O(D_1)}+X^{-\alpha})$.
Apply (7) with $B_1$ replacing $b_1$ to obtain (9).

### Intermediate $J$

Suppose $(\eta/4)m<J<(\Lambda-\eta/4)m$.
Use dyadic ranges $U\le T<2U$. Discard the nonresonant
terms with $\|L_\ell\|>X^\sigma T/N$, saving $X^{-\sigma}$
against $N/M$. Fixed data with just one remaining $\ell$
in a range cost $X^{-\alpha}$ in reciprocal mass.
For all others, put $C=|\ell-\ell'|\, |k_1| H_1\varphi(g_1)$
using a second such prime $\ell'$ in the same range. Then
$$
                  \|Cv/Q\|\le 4X^{2\sigma} U/N=:\zeta .
$$
For fixed $\ell,\ell',v$ there are $X^{o(1)}$ choices of
the other data. Indeed factor $v$ into $M/b_1$ and
$f_1(B_1)$, recover $B_1$ with $X^{o(1)}$ choices, then
each other $b_i$ divides the known $M$ and each $\ell_i$
divides $b_i$. Use the standard subpower divisor bound.
All constants can depend on the number of inputs.

The number of admissible positive $v\le2U$ divided by $U$
is bounded by each of
$$
      O(\zeta+(C,Q)/Q+\zeta Q/U),\qquad
      O(\zeta+C/Q+\zeta Q/(CU)).                            \tag{11}
$$
For the first estimate put $Q'=Q/(C,Q)$. The zero residue
modulo $Q'$ costs at most $2U/Q'$ points, and all the nonzero
residues together cost at most $2\zeta Q'(2U/Q'+1)$.
For the second estimate use intervals of radius $\zeta Q/C$
about multiples of $Q/C$. The interval about zero costs at
most $\zeta Q/C$ positive integers and there are $O(UC/Q)$
other relevant centers since $\zeta<1/2$.
We have
$$
   (C,Q)\le X^{3\xi+o(1)},\qquad
   X^{\gamma-\xi+o(1)}\le C\le X^{\gamma+2\xi+o(1)}
$$
by the tests and the bounds for $d_0$.
When $J\le(.8-\eta/4)m$ use the first estimate in (11).
Otherwise use the second. Each gives $O(X^{-\eta/5})$,
since $U\le X^{.8-\eta}$. This pays for $X^{2\sigma}$
choices of $\ell,\ell'$, the $X^{o(1)}$ multiplicities,
dyadic partition and the loss in replacing $1/M$
by $X^{o(1)}/U$. This proves (9) here.

### Late $J$

Here $Y=2^{m-J}$ and $R=m-J$. Keep $B_1,b_2,\ldots,b_b$
and the other marks fixed. Before imposing $\ell\mid W_1$,
the divisibilities give one class $r=r_0+P_0j$ if compatible.
The possible primes $\ell$ lie in a subinterval of
$(Y^\alpha,Y^\sigma]$ with at most $O_K(m)$ exclusions.
Indeed impose the product upper bound, exclude primes
dividing $P_0$, and then the remaining tests are independent
of $\ell$. In particular the pairwise gcd tests do not vary.
Split into dyadic intervals. On the imposed class the
totient term of (8) before its minus sign equals
$$
 \varphi(g_1 B_1)
     \big(W_1/B_1-W_1/(B_1\ell)-(\ell-1)\big).
$$
The last term after scaling costs at most
$X^{.8-\eta+2\xi+\sigma-J/m+o(1)}$, a power saving.
The remaining phase is
$$
       \beta'' j + T_j/\ell+\text{constant},\qquad
       T_j=k_1 \varphi(g_1 B_1) W_1/(Q B_1)=T_0+\nu j.
$$
Changing the sign of $k_1$ if necessary is harmless.
We have $Y^{1/2}<|T_j|\ll Y^{1+\xi}$ for large $X$,
using $\varphi(g_1B_1)/(g_1B_1)\gg1/\ln m$ and $R/B\to\infty$.
For that totient bound, prime divisors through $m^2$ cost
a factor $O(\ln m)$ by Mertens and larger primes have
reciprocal sum $O(1/m)$.
Also $|\nu|\le |k_1|d_0P_0/Q\le X^{-\eta/2}$.

Expand the class selecting $\ell\mid W_1$ in additive
characters modulo $\ell$ with absolute coefficients $1/\ell$.
For the nonzero residues the frequencies in $j$ are
$\beta''+v'/\ell+\nu/\ell$, $1\le v'<\ell$.
They are separated by $\gg Y^{-2\sigma}$, so at most one is
closer to an integer than $Y^{-2\sigma}/4$. Its cost
is $O((N/P_0)Y^{-\alpha})$. The others together cost
$O(Y^{3\sigma})$ by geometric summation.
At the zero residue reverse the sums. For each $j$ the prime
sum $\sum_\ell e(T_j/\ell)/\ell$ is $O(Y^{-c_2})$
for a fixed $c_2>0$ by
[Carry Density Lemma 1](carry-density.md#2-an-exponential-sum-over-primes)
on the dyadic interval, partial summation and the exclusion
cost $O_K(mY^{-\alpha})$. Indeed the frequency divided by
the dyadic prime scale is between a fixed positive and a
fixed finite power of that scale. Since $N/P_0\gg X^\eta$,
the total over these primes saves a fixed power of $Y$
against $N/P_0$. Sum over the other data by (7) and absorb
polynomial losses by $R/B\to\infty$. This establishes (9).

## 6. Transfer to the original signed lists

### Fourier mass of the progression

Here is the common transfer argument for (2) and (13). Work on
$\mathbb Z/(16X)$ with normalized Fourier coefficients at
frequencies $a/(16X)$. We restrict the measures to $X\le x\le 4X$
and set them to zero elsewhere. Fix an interval of edges and
a nonzero $\mathbf k$ as in (9). Write $f=\mathcal F_{\mathbf k}$.
The only cancellation bound we need is
$$
  \sup_{\beta\in\mathbb R}\mathbb E_{t\bmod16X}
      \left|\mathbb E_r f(t+d_0r)e(-\beta r)\right|^2
                     \le 2^{-2c_5R}                         \tag{11a}
$$
for some $c_5>0$. For (2) this follows from (9), since at most
$O(d_0N)$ starts are within $2d_0N$ of a support boundary and
$|f|\le X^{o(1)}$ by the divisor bound. This contribution is
$X^{\Lambda-1+o(1)}$, with $\Lambda<1$. Section 8 gives (11a)
for a larger family of cofactors by averaging directly.

By Parseval, for each interval $I$ on the circle of length
$1/(4N)$ we have
$$
                 \sum_{d_0\theta\in I}|\widehat f(\theta)|^2
                              \ll 2^{-2c_5R}.               \tag{11b}
$$
Indeed take $\beta$ at the center of $I$ in (11a). The geometric
sum $\mathbb E_r e((d_0\theta-\beta)r)$ has modulus bounded
below when $d_0\theta\in I$.

Put $\partial_j f(x)=f(x+d_0 j)\overline{f(x)}$. For every
frequency $u$ we obtain
$$
       N^{-1}\sum_{|j|<N}
             |\widehat{\partial_j f}(u)|^2
                         \ll m^{O(1)} 2^{-2c_5R}.           \tag{11c}
$$
Indeed
$$
 \widehat{\partial_j f}(u)=
 \sum_\theta \widehat f(\theta)\overline{\widehat f(\theta-u)}
                 e(jd_0\theta).
$$
Majorize the weight of $j$ by $2(1-|j|/(2N))_+/N$.
After squaring and summing, the nonnegative kernel in
$\theta,\theta'$ is $\ll(1+N\|d_0(\theta-\theta')\|)^{-2}$.
By the arithmetic-geometric mean inequality and symmetry
it suffices to bound
$$
   \sum_{\theta,\theta'}
     |\widehat f(\theta)|^2|\widehat f(\theta'-u)|^2
                     (1+N\|d_0(\theta-\theta')\|)^{-2}.
$$
At fixed $\theta'$ the inner sum in $\theta$ is $O(2^{-2c_5R})$
by (11b) on successive intervals. Sum the other factor by
Parseval and the second moment from §4.

### Averaging over strict pairs

For the step, interval of edges and $\mathbf k$ fixed, let
$b_*(x+F)$ be the exponential of the corresponding vector
character of the opposite-side increment vector in the same
turns. This function of the opposite base is bounded by one
and fixed independently of $t,F$. Reference increments are
constants at each start over the rows.

Write $\lambda_{\rm gap}$ for the measure from
[Gap Correlation §3](paired-gap-correlation.md#3-a-majorant-for-strict-gaps).
It is positive with mass $m^{O(1)}$, giving at least
$1/X$ per occurrence of a selected strict pair. There are
at least $X m^{-O(1)}$ such pairs. Its Fourier sums
$\sum_F\lambda_{\rm gap}(F)e(\theta F)$ are at most
$m^{O(1)}T_*^{-1/2}$ in absolute value except at $O(T_*^2)$
frequencies. Here $T_*=2^{a'R}$, with $a'>0$ sufficiently
small. This choice is allowed since $R/B\to\infty$. Indeed
as observed in [Pair Middle §6](paired-intact-pair-middle.md#6-transfer-arcs-and-conditional-words),
the proof of the gap majorant only needs $T_*$ to exceed
a sufficiently large fixed power of $m$ at the lower end.

For a sufficiently small fixed $a>0$ we claim
$$
 \sum_F\lambda_{\rm gap}(F)\mathbb E_{t\bmod16X}
 \left|\mathbb E_r
    \mathcal F_{\mathbf k}(t+d_0r)b_*(t+d_0r+F)\right|^2
                                 \le 2^{-aR}.                \tag{12}
$$
Expand the square and translate $t$. Each $|j|<N$ contributes
with scalar coefficient of modulus at most $1/N$ times
$$
  \sum_F\lambda_{\rm gap}(F)\mathbb E_x
                  \partial_j f(x)\partial_j b_*(x+F).
$$
In the Fourier expansion the ordinary frequencies together cost
$m^{O(1)}T_*^{-1/2}$ by Parseval, Cauchy and the fourth moment
from §4, since $\|\partial_j f\|_2\le \|f\|_4^2$. At any
exceptional frequency use (11c), Cauchy in $j$ and the total
mass of the gap majorant. The combined cost is
$m^{O(1)}T_*^2 2^{-c_5R}$. Taking $a'<c_5/4$ proves (12).
The reversed orientation uses $-F$ and a translation of $t$
by $F$ for each fixed gap. The support interval covers either
choice of base.

The same estimate holds with an extra arbitrary factor of
modulus at most one depending only on $r$ inside the row
average. Indeed the coefficients of the correlations are
still at most $1/N$ in modulus, because this factor does
not depend on the translating variable $t$. Apply this
version separately on every cell of (2a), multiplying
$b_*$ by the indicator for $G$ and using the extra row
weight for the other two indicators. Over all $q$ these
give at most $2^{4a_0 R}$ tests per choice of the data.

Choose a fixed $a''>0$ with $K a''<a/20$ and $a''<\xi$,
and take $4a_0<a/20$.
By Markov and the lower mass per occurrence in the majorant,
outside a proportion $2^{-\Omega(R)}$ of the strict pairs and
then $O(X2^{-\Omega(R)})$ starts, the row means in (12) have
modulus at most $2^{-aR/5}$ simultaneously for all
$0<\|\mathbf k\|_\infty\le2^{a''R}$, intervals of edges, steps,
prescribed functions and data cells. Indeed the test count
is at most $2^{aR/10}m^{O(1)}$ and the loss from the supply
of pairs is $m^{O(1)}$. Thus the proportion of pair-start
combinations that fail is $\le m^{O(1)}2^{-aR/2}$, and a
second application of Markov suffices.
The separate exclusions of §§3–4 affect $o(X)$ starts
at each step.

### From characters to word probabilities

For each of the $k$ increment words use an arc of length $2^{-w}$
on the circle. Enlarge it by $2^{-w}$ at both ends and convolve
its indicator with the normalized Fejér kernel of degree
$\lfloor2^{a''R}\rfloor$. Multiply by two to majorize the
indicator, valid for small $c$ since the kernel mass outside
$[-2^{-w},2^{-w}]$ is $O(2^{w-a''R})$. Multiply the $k$
majorants, allowing the arcs to vary arbitrarily by cell.
Sum over the data cells for the selected $q$. They partition
the rows, so the constant term costs $m^{O(1)}(6\cdot 2^{-w})^k$
by the mean mass from §4. The nonzero frequencies cost
$O_K(2^{K a''R+4a_0R-aR/5})$, which is $O(2^{-2Kw})$ after
decreasing $c$. Arbitrary translations of the arcs preserve
these bounds, so the reference increments impose no condition.
The true vectors have mass at least one in the positive
majorant, proving (4). For the replacement by $b(x+F)$,
use its exact entering increment
$2^L(b(x+F+s)-2b(x+F+s-1))$ in the opposite function above.

## 7. Checking the numerical lower bound on $\lambda$

For the integral defining $\lambda$, integrate the equation
$-\mathcal D'(s)=\mathcal D(s-1)/s$ on a grid of step $1/N_0$.
Use monotonicity to enclose $\mathcal D(i/N_0)$ between
$\mathrm{lo}[i]/S$ and $\mathrm{hi}[i]/S$. On each interval
the integral of $1/s^2$ is $N_0/(i(i+1))$. Beyond 9 use
$\mathcal D(9)/9$ as the integral upper bound. All rounding
is outward. This check gave $b=37567640235664$.

```python
N0 = 100000
S = 10**14
lo = [S] * (N0+1)
hi = lo[:]
b = 0
for i in range(N0, 9*N0):
    b += (N0*hi[i]+i*(i+1)-1)//(i*(i+1))
    lo.append(max(0, lo[-1]-(hi[i-N0]+i-1)//i))
    hi.append(max(0, hi[-1]-lo[i+1-N0]//(i+1)))
b += (hi[-1]+8)//9
assert b == 37567640235664
assert 100000*b < 37568*S
```

## 8. Beyond the number of rows by averaging frequencies

For sufficiently small fixed $c_3>0$, on the range $J\le c_3m$
one can replace (2), including all of (2a), by
$$
 \boxed{\displaystyle
 \frac1K\sum_{s=0}^{K-1}
   H_r\big([2^L A_i(t+s,r)]_{J,w}\mid G(x+F),D(r),r\bmod q\big)
      \ \ge\ \Big(1-\frac{2(1-\lambda)}{.9}-\epsilon\Big)w .}  \tag{13}
$$
The limiting coefficient exceeds $.16515$. The constants in
(2) and (2a) may be decreased here. We can also multiply $A_i$
by an arbitrary prescribed odd integer. The gain over (2)
comes from cofactor products exceeding the number of rows.
The proof estimates the mass of narrow intervals of frequencies
on the physical progression. This permits more than one slot
and leaves the entire opposite side arbitrary as before.

### A measure on the ordinary integers

In §2 take $A=.9$ and the cost $u_s$ with $g_{s,j}=1$,
using the full inputs, even in the row trial. For the retained
starts the largest-prime law there still gives the required
upper bound on the mean. Indeed if $(z_{s,j},d_0)\le 2^{J/100}$
the full cost exceeds the old one by at most
$\log_X (z_{s,j},d_0)$. Require this last quantity to be $o(1)$
as well, for instance by bounding $\log_2 (z_{s,j},d_0)$ by
$\sqrt{BJ}$ outside $o(X)$ starts as in §4. We keep $0<\eta<.005$
and the notation $b=2k$ for a run of $k$ edges.

At the marked inputs $z_i=x+c_i$ put
$$
              b_i=z_i/P^+(z_i),\qquad M=[b_1,\ldots,b_b].
$$
On the cost event $\prod b_i\le Y_0=X^{.9-\eta}$ the largest
primes exceed $X^{.099}$. Require them simple. At every $b_i$
mark a simple prime $\ell_i$ in $(X^\alpha,X^\sigma]$ dividing
no other $b_j$, with $0<\alpha<\sigma<.01$ and $\sigma/\alpha$
sufficiently large. Put $a_i=b_i/\ell_i$. Require
$$
    (M,d_0)\le 2^{J/100},\qquad
    v_2(b_i),\ v_2(\varphi(a_i))\le J/100 .                    \tag{14}
$$
The first follows for large $X$ on our retained starts since
$(M,d_0)\le\prod_i(z_i,d_0)\le 2^{b\sqrt{BJ}}$ and $b$ is
fixed. The valuation bounds follow from §3, as $b_i\mid z_i$,
$\varphi(a_i)\mid\varphi(z_i)$ and $D_1=o(J)$.
The marked prime test and simplicity of the largest prime
follow as in §4 as well. These restrictions fit any prescribed
small discard over rows, by fixing the constants according to
the permitted loss.

As in §4 use all compatible tuples $b_i,\ell_i$ with their
marked prime tests, (14) and the product bound. Require
$b_i\mid z_i$ but make no test on $z_i/b_i$. Use the extension
$$
       \widetilde V_i =
         (b_i F_P(b_i)-\varphi(b_i))\,z_i/b_i
                    -\mathbf1_{(b_i,\Pi)=1}+\varphi(b_i).
$$
This is exact on true occurrences. Take the same positive unit
masses as in §4. Work on $\mathbb Z/(16X)$ with the measures
supported on $X\le x\le 4X$ so no trial inputs are lost.
Their total mass as a function of $x$ has fourth moment
$m^{O(1)}$ by the same divisor bound. In particular its row
mean is at most $m^{O(1)}$ outside $o(X)$ starts by Markov,
uniformly over the polynomial number of steps and intervals.

### Fourier mass on a narrow interval

Write $f=\mathcal F_{\mathbf k}$ for the integral of a nonconstant
vector character against this measure, $0<\|\mathbf k\|_\infty\le 2^{J/100}$.
Let $k_i'$ be the coefficient at the input $i$, incorporating
the sign and any prescribed odd multiplier. The odd multiplier
may depend on the scale and step and must be fixed before the
pair and start are chosen. For $Q=2^J$ the
full exponential expansion before the support restriction is
$$
      f_*(x)=\sum_\theta C_\theta e(\theta x),\qquad
      \theta=(v+A_*/Q)/M \pmod 1,\quad 0\le v<M,
$$
where $v$ is integral and
$$
         A_*=\sum_i k_i'(M/b_i)
                   (b_i F_P(b_i)-\varphi(b_i)).
$$
Indeed the tuple restricts $x$ to one class modulo $M$, if
compatible. Expanding its indicator gives coefficients of
modulus $1/M$. Combine equal frequencies in $C_\theta$.

For fixed $\gamma$ we claim
$$
         \sum_{d_0\theta=\gamma\bmod1}|C_\theta|
                    \ll 2^{-.8J}.                            \tag{15}
$$
Choose input 1 with nonzero coefficient and put $\ell=\ell_1$.
For fixed $a_1$ and the other $b_i,\ell_i$ we have
$M=M_0\ell$, $M_0=[a_1,b_2,\ldots,b_b]$. The integer $A_*$
is affine in $\ell$, with intercept
$C_*=k_1'(M_0/a_1)\varphi(a_1)$, since $\ell>P$.
Each admissible prime must satisfy
$$
                  M_0\ell\gamma-d_0 A_*/Q\in\mathbb Z.
$$
Cross multiplication puts all such primes in a single residue
class modulo $Q/(Q,d_0 C_*)$, which is at least $2^{.95J}$
for large $X$ by (14) and $v_2(d_0)\le 3$. For fixed tuple
there are at most $(M,d_0)\le2^{J/100}$ choices of $v$ giving
$\gamma$. The reciprocal sum over the candidate primes costs
$O(m(2^{-.95J}+X^{-\alpha}))$. Sum $1/M_0$ by (7) and pay
the possible other markings by $m^{O(1)}$. This proves (15)
when $c_3<\alpha/2$, since $J/B\to\infty$.

We prove for some $c_4>0$ that
$$
   \sup_\beta\mathbb E_{t\bmod16X}
      \left|\mathbb E_r f(t+d_0r)e(-\beta r)\right|^2
                          \le 2^{-c_4 J}.                    \tag{16}
$$
For $t$ within $2d_0N$ of a support boundary the cost is at
most $O(d_0N X^{o(1)}/X)$ by the divisor bound. On all remaining
starts it suffices to use $f_*$ and average the square over
the ordinary interval $0\le t<16X$.

Write $s(\theta)$ for the reduced denominator of $\theta$.
For $s(\theta)\le X^{.39}$ the distinct $d_0\theta\bmod1$
have spacing at least $X^{-.78}$. Thus every interval of
length $1/N$ contains at most one. By (15) and the geometric
sum estimate, the corresponding terms contribute at most
$O(m 2^{-.8J})$ to the row mean in absolute value, uniformly
in $t,\beta$. This uses $O(\log N)$ for summing the inverse
distances measured in units of $1/N$.

For a dyadic range $D\le s(\theta)<2D$ above $X^{.39}$ we
have $D\le QY_0$ and
$$
             |C_\theta|\ll X^{o(1)}Q/D.
$$
In fact $s(\theta)/(s(\theta),Q)\mid M$ and a fixed $M$
permits just $X^{o(1)}$ tuples since every $b_i$ divides it.
Each permits at most one $v$ for this frequency. Sum $1/M$
over those multiples. The frequencies $\theta$ are separated
by $1/(4D^2)$, and so are the distinct images $d_0\theta$
since their denominators are still at most $2D$. The
multiplicity of any given image is at most $O(2^{J/50})$.
Indeed if its reduced denominator is $u$, then
$s(\theta)=u(s(\theta),d_0)$ and the gcd here is at most
$(QM,d_0)\le 8\cdot2^{J/100}$ by (14). For each possible
gcd there are at most that many preimages at this denominator.
Summing the squared geometric sum bound over the images gives
$$
   \sum_{\theta\text{ in range}}
       |\mathbb E_r e((d_0\theta-\beta)r)|^2
              \ll 2^{J/50}(1+D^2/N).
$$
Apply the elementary large sieve over $t$ at spacing $1/(4D^2)$.
The contribution of this range to (16) is bounded by
$$
        X^{o(1)} (1+D^2/X)(1+D^2/N)2^{3J}/D^2.                \tag{17}
$$
For the sieve bound just expand the square. The absolute row
sums of the normalized geometric kernel in $t$ are
$O(1+(D^2/X)\log X)$ by the spacing. The four terms in
(17), before the common factor, are
$1/D^2,1/X,1/N,D^2/(XN)$ and the last is at most
$2^{2J}X^{-2\eta+o(1)}$. Choose $c_3<\eta/10$ as well.
Summing the norms over $O(m)$ ranges and including the earlier
terms proves (16).

Equation (16) gives (11a) with $R=J$ and $c_5=c_4/2$.
Now §6 applies, using the typical bound on the row mean mass
here for the constant term. Thus (4) holds for $A=.9$ in §2,
which gives (13) by the same argument on consecutive runs.

As with (2), the improvement still permits exact agreement
of the actual and omitted turns. The complete omitted list has
the same entering increments modulo $2^J$ on these words.
