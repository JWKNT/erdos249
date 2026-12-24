# Six bounded coefficients at every precision through the quadratic scale, conditional on irrationality

Let
$$
 S=\sum_{n\ge1}2^{-n}\varphi(n),\qquad
 a_n=\varphi(n)/2\quad(n\ge3),\qquad
 P_e=\sum_{n=3}^e2^{e-n}a_n,\qquad
 s_e=\sum_{h\ge1}2^{-h}a_{e+h}.
$$
We index the columns by their endpoints $e$. For integer $X$ large take
$$
 2.4X\le e\le2.7X,\qquad X\le K\le1.05X,\qquad
 1\le m\le\lfloor2\log_2(1.05X)\rfloor.
$$
Then $e-K\in[K+3,2K+2]$ and the last $m$ entries give
$$
 W_K(e-K)=\sum_{h=1}^K2^{K-h}a_{e-K+h}\equiv P_e\pmod{2^m}.
$$

**Theorem.** If $S$ is irrational, there is an unbounded sequence of
integer scales $X$ with both of the following properties.

* For each $m$ there is an integer vector $y$ on at most **six**
  endpoints such that
  $$
  \sum_e y_eP_e\equiv 2^{m-1}\pmod{2^m},\qquad
  2^{-m}\left|\sum_e y_e s_e\right|\ll X^{-1}.                 \tag{1}
  $$
  For this same vector at least $\gg X/\ln X$ different depths $K$ satisfy
  $$
                \sum_e y_e a_{e-K}\equiv1\pmod2.               \tag{2}
  $$
* For every $m$ and every $K$ one can satisfy (1) and (2) with at most
  **eight** endpoints. The vector may now depend on both $m$ and $K$.

All coefficients are bounded by one absolute constant, which can be
very large. The estimates are uniform over the displayed ranges.
In particular, at $m=1$ the absolute tail error is $O(X^{-1})$.
The proof uses the binary argument of [the midpoint test](halfway.md)
and a correction by two adjacent pairs with prime endpoints.

Conversely, (1) at even one choice of $m$ per scale along an unbounded
sequence implies irrationality, with $o(1)$ in place of $O(X^{-1})$.
Indeed,
$$
        P_e+s_e=2^{e-1}S-3\cdot2^{e-3}.                       \tag{3}
$$
If $S$ is rational with odd part of its denominator $q$, then
$q(P_e+s_e)$ is an integer divisible by $2^m$ for all large $X$.
The midpoint congruence would force $q\sum_e y_e s_e$ to be an odd
multiple of $2^{m-1}$. The normalized error would be at least $1/(2q)$.

## 1. A common pair of binary positions

Suppose $S$ is irrational and let $b_i=\lfloor2^iS\rfloor\bmod2$.
For unbounded integers $X$ there are $i<j$ in $[2.41X,2.49X]$ with
opposite bits $b_i,b_j$ and identical following $d$ bits, where
$d=\lfloor\log_2(X/1000)\rfloor$.

Otherwise, for every large integer $X$ the state $(b_{i+1},\ldots,b_{i+d})$
determines the preceding bit $b_i$ throughout this interval. Reading
backwards from the right edge, each state thus determines the next
state in the scan. After at most $2^d$ positions the scan is periodic
for the rest of the interval, with period at most $2^d$. Thus the
bits on $[2.42X,2.47X]$ have a period of length at most $X/1000$.
For consecutive $X$ these stretches overlap in more than the sum of
their periods $p,p'$. Their periodic extensions agree everywhere.
Indeed, the first extension agrees with its translate by $p'$ on
$p$ consecutive positions, hence everywhere, and both extensions now
agree on a full period $p'$. This gives eventual periodicity of $S$,
a contradiction.

Fix such $X,i,j$. Then
$$
   2^{i-1}S-2^{j-1}S\in\mathbb Z+1/2+\delta,\qquad
   |\delta|\le 2^{-d-1}\le 1000/X .
$$
For each allowed $m$ put $e=i+m$ and $f=j+m$. Both lie in
$[2.4X,2.5X]$ for large $X$. By (3) there is an integer $z$ with
$$
       s_e-s_f=z+2^m\delta,\qquad
       P_e-P_f+z\equiv 2^{m-1}\pmod{2^m}.                       \tag{4}
$$
Since $0<s_e\le(e+2)/2$ and $2^m\le(1.05X)^2$, we have $|z|\le1200X$.
The next lemma allows us to subtract this integer from the real
difference and add it to the residue, after multiplying by a bounded
odd integer.

## 2. Representing every correction by two primes

**Lemma.** Uniformly for large $X$, integers $|z|\le2000X$ and
$X\le K\le1.05X$, there are distinct primes $p_i,p_j$ in
$[2.55X,2.65X]$ and bounded positive integers $A,B,c$, with $A$
even and $B,c$ odd, such that
$$
                     A a_{p_j}-B a_{p_i}=c z.                 \tag{5}
$$
For both selected primes $p$, the numbers $a_{p-K}$ and $a_{p-1-K}$
can be required to be even.

**Choice of forms.** Fix a sufficiently large absolute $k$ as specified
below using [Maynard, *Dense clusters of primes in subsets*, Theorem 3.1
and Hypothesis 1](https://arxiv.org/pdf/1405.2593#page=2).
Use indices $0\le i<k$. Take a fixed sufficiently large $D\ge10^8 2^k$
and choose primes
$$
       \ell_i\in[D/2^i,1.001D/2^i],\qquad D_i=2^i\ell_i .
$$
They are distinct and greater than $k$. At each odd prime $r\le k$ put
all $\ell_i$ in one class different from $0$ and $-2z$ modulo $r$.
Also require, for each ordered pair $i\ne h$,
$$
           \ell_h\nmid D_i+(2^{i+1}-2^{h+1})z.               \tag{6}
$$
Here $D$ can be fixed before $z$ is given. By the
[prime number theorem in progressions](https://dlmf.nist.gov/27.12.E8)
each list with the small residue restrictions has
$\gg_k D/\ln D$ choices uniformly in $z$. Choose from them
independently and uniformly. Given $\ell_h$, failure of (6) excludes
one class for $\ell_i$ modulo $\ell_h$, containing $O_k(1)$ integers
of its interval. The sum of the failure probabilities is less than
one for sufficiently large $D$.

For an integer $T$ consider the values
$$
                   p_i=1+\frac{T+2^{i+1}z}{D_i}.
$$
Impose
$$
 T\equiv0\pmod{2^{k+1}\prod_{2<r\le k,\ r\ {\rm prime}}r},
 \qquad
 T\equiv-2^{i+1}z\pmod{\ell_i}\quad(0\le i<k).                 \tag{7}
$$
All $p_i$ are odd integers. At every odd prime $r\le k$,
$D_i p_i\equiv2^i(\ell_i+2z)\not\equiv0\pmod r$.
At $\ell_h$ every $p_i$ with $i\ne h$ is a unit by (6).
The roots $-D_i-2^{i+1}z$ of the affine functions of $T$ are
pairwise distinct, also by reducing their differences modulo $\ell_h$.

For each $i$ and each $t\in\{K,K+1\}$ choose two auxiliary primes
$r$ in $[\ln X,(\ln X)^2]$, all $4k$ primes distinct and coprime to
the moduli in (7). For each of the two primes impose
$$
                 T\equiv D_i(t-1)-2^{i+1}z\pmod r              \tag{8}
$$
to make $r\mid p_i-t$. In choosing $r$ avoid the prime divisors of
$$
             D_i(t-1)+D_h+(2^{h+1}-2^{i+1})z\qquad(0\le h<k).
$$
These integers are positive by the choice of $D$ and are
$O_k(X)$, so only $O_k(\ln X)$ primes are excluded. The prime number
theorem supplies the requisite choices. Thus (8) keeps every $p_h$
a unit at each auxiliary prime. Two distinct odd prime divisors
of $p_i-t$ will ensure $4\mid\varphi(p_i-t)$.

Let $F$ be the product of the coprime moduli in (7) and (8), and
$0\le C<F$ a solution. We have $D\le F\ll_k(\ln X)^{8k}$. Put
$$
       x=\lfloor0.01DX/F\rfloor,\qquad
       n_0=\lfloor2.57DX/F\rfloor,\qquad
       T=C+F(n_0+n),\qquad x\le n<2x.
$$
Here $T/(DX)$ lies between $2.58-o(1)$ and $2.59+o(1)$.
Since $|2^{i+1}z|/D\le0.001X$, the resulting integer linear forms
$L_i(n)=p_i$ lie in $[2.55X,2.65X]$. Their slopes $F/D_i$ are
positive and $\ll_k(\ln X)^{8k}$, their intercepts are positive
and $O_k(X)$, and the distinct roots give nonproportional forms.

For every prime dividing $F$ the forms are all units except possibly
$L_h$ at $\ell_h$. There its slope $F/D_h$ is a unit since $\ell_h$
occurs only once in $F$. Thus at most one class is excluded at such
a prime. At each prime outside $F$ all slopes are units and the
prime exceeds $k$, so at most $k$ classes are excluded. The forms
are primitive and the family is admissible.

**Prime values.** Apply the cited theorem with all integers, all primes,
$B_{\rm Maynard}=1$, $\alpha=2$, $\theta=1/4$ and density parameter
$1/2$. Take $k$ fixed large enough that the theorem applies and
$(\ln k)/(2C_{\rm Maynard})\ge2$. We have $\ln x\sim\ln X$, and all
form coefficients and $k$ are within the theorem's bounds $x^2$ and
$(\ln x)^2$, respectively. We check the uniform distribution hypotheses
since the forms vary with $z,K,X$.

The integer counts in progressions are $x/q+O(1)$, giving parts 1
and 3 of Hypothesis 1. For a form $L(n)=a n+b$, the prime count $N_L$
comes from a reduced progression modulo $a$ in the interval
$[L(x),L(2x))$ of length $ax\asymp X$. By
[Siegel–Walfisz, Theorem 11.5](https://kskedlaya.org/ant/chapter-11.html),
$$
                 N_L\sim \frac{ax}{\varphi(a)\ln X}
$$
uniformly, giving the required normalized density. Restricting $n$ to
a class $u\bmod q$ with $(L(u),q)=1$ gives exactly one reduced
progression $L(u)\bmod aq$ in the same interval. Write $N_L(q,u)$ for
its count. For any fixed $H>0$,
$$
 \sum_{q\le x^{1/4}}
 \max_{(L(u),q)=1}
 \left|N_L(q,u)-\frac{\varphi(a)}{\varphi(aq)}N_L\right|
 \ll_{H,k} X(\ln X)^{-H}.                                   \tag{9}
$$
Indeed [Bombieri–Vinogradov, as stated in Maynard, *Counting primes*,
Theorem 13](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
at the two interval endpoints gives this bound with the total prime
count in the interval divided by $\varphi(aq)$ as main term. The
moduli $aq$ are distinct for the fixed form and at most $X^{1/3}$.
Replacing that total count divided by $\varphi(a)$ by $N_L$ costs
a Siegel–Walfisz error times at most
$\sum_{q\le x^{1/4}}1/\varphi(q)\ll\ln X$, since
$\varphi(aq)\ge\varphi(a)\varphi(q)$. The last sum bound follows by
expanding $q/\varphi(q)=\sum_{d\mid q}\mu^2(d)/\varphi(d)$.
Taking $H>100k^2+8k+3$ in (9) supplies part 2 of Hypothesis 1.

Hence $\gg_k x/(\ln x)^k$ integers $n$ give at least two prime values.
Even after excluding the $O(k^2)$ possible coincidences of form values,
choose such an $n$ and indices $i<j$ giving primes. Subtracting the
identities $D_h(p_h-1)=T+2^{h+1}z$ at $h=j,i$ and dividing by
$2^{i+1}$ gives
$$
           2^{j-i}\ell_j a_{p_j}-\ell_i a_{p_i}
                =(2^{j-i}-1)z .
$$
This proves (5), including the parity and uniform bounds on its
coefficients. The extra conditions follow from (8).

## 3. The two constructions

Write $[t]$ for the unit vector at endpoint $t$ and put
$R_t=2[t-1]-[t]$. The two recurrences give the exact identities
$$
                     R_t\cdot s=a_t,\qquad R_t\cdot P=-a_t .
$$
First fix $m$ and the $z$ of (4). Use the lemma with any auxiliary
depth, say $K=X$, and form
$$
               y=c([e]-[f])-A R_{p_j}+B R_{p_i}.
$$
The two prime endpoints are distinct and odd, so the adjacent pairs
are disjoint. They are also disjoint from $e,f$. Equations (4) and
(5) give
$$
 y\cdot s=c2^m\delta,\qquad
 y\cdot P\equiv c2^{m-1}\equiv2^{m-1}\pmod{2^m},
$$
as desired.

Now vary the depth $K$ for this fixed vector. There are $\gg X/\ln X$
choices such that $u=e-K$ is prime and $u\equiv3\bmod4$, making
$a_u$ odd. For any other selected endpoint $g$ the shift $g-e$ is
nonzero of size at most $X$. Among these choices of $u$,
only $o(X/\ln X)$ have $a_{u+g-e}$ odd, uniformly in the shift.
Indeed, apart from $O(\sqrt X\ln X)$ prime powers of exponent at
least two and their doubles, an argument of this size with odd
half-totient must be prime or twice a prime. The
[two-residue upper sieve](seven.md#1-prime-endpoints-with-even-current-entries)
then gives $O(X(\ln\ln X)^2/(\ln X)^2)$ choices, by excluding
$0,e-g$ at odd primes not dividing $g-e$. Taking the union over at most
five other endpoints leaves the asserted number of depths with (2),
since $c$ is odd.

Finally fix both $K$ and $m$. Choose $t\in[2.51X,2.53X]$ with
$t-K$ prime congruent to $3\bmod4$, possible by the prime number
theorem in progressions. Then $R_t$ has odd current pairing. Take
$\rho=0$ if $a_{e-K}-a_{f-K}$ is odd and $\rho=1$ otherwise.
Apply the lemma to $z'=z+\rho a_t$ with the actual depth $K$.
We have $|z'|\le2000X$. Set
$$
        y=c([e]-[f]+\rho R_t)-A R_{p_j}+B R_{p_i}.
$$
The same two identities hold for $y\cdot s$ and $y\cdot P$ by the
choice of $z'$. Both prime pairs have even current pairing by the
lemma, so (2) holds. The additional pair is disjoint from all the
other endpoints and all positions remain in the allowed range.
This proves the eight-position assertion.
