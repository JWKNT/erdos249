# Three signed columns with an exact prescribed pairing

**Precision update.** The [near-frequency count](precision.md) extends this theorem
to $0<c<0.6711763498\ldots$ with the same counts.

The two positive columns will be twice primes and the negative one
a prime. The identity $\varphi(2p)=\varphi(p)=p-1$ lets us prescribe
the current pairing by the displacement of the middle column from
the average of the other two.

Use $a_n=\varphi(n)/2$, $F_j(y)=\sum_n y_n a_{n+j}$ and
$$
 W_K(y)=\sum_{j=1}^K 2^{K-j}F_j(y),\qquad
 A_m(e)=\sum_{j=0}^{m-1}2^j a_{e-j}\pmod{2^m}.
$$
For $m\le K$ the label of a column $n$ is $A_m(n+K)$.

**Theorem.** Put $\theta=0.4736$ and take any
$$
 0<c<\sqrt{2\theta(2-\theta)/(4-\theta)}=0.640308\ldots,
 \qquad m=\lfloor c\sqrt{\log_2 X}\rfloor .
$$
For all sufficiently large $X$ and **every** integer $|t|\le X/100$
there are at least
$$
             X^2\,2^{-3m^2/2-O_c(m\log m)}
$$
distinct increasing endpoint triples $e_1,e_2,e_3$, each with
$\gg X/(\ln X)^3$ different depths $K\in[.59X,.72X]$ for which
the three columns $n_i=e_i-K$ lie in $[K+3,2K+2]$ and
$y=[n_1]-[n_2]+[n_3]$ satisfies
$$
               F_0(y)=t,\qquad W_K(y)\equiv 2^{m-1}\pmod{2^m}. \tag{1}
$$
The triples and depths may depend on $t$. In particular $t=1$
gives the exact unit with height one. At the largest successful
depth $K_*$ for any one triple, the same vector also has
$F_{K_*-K}=t$ at every other successful depth $K$.

Taking $X=2^{((m+1/2)/c)^2}$ along integer $m$ ensures
$m=\lfloor c\sqrt{\log_2 K}\rfloor$ throughout. This is the
[three-block precision](large-sieve.md) with one fewer column.
The full irrationality test asks for much higher precision.

## 1. The prime identity and the number of shapes

Set $b=2t+1$. Use the independent integer variables
$$
       .045X\le a\le .055X,\qquad .42X\le v\le .425X .
$$
When the three forms
$$
             v,\qquad v+a,\qquad 2v+a-b                    \tag{2}
$$
are prime, take columns $2v,2v+a-b,2v+2a$ in this order.
Then
$$
          2F_0=(v-1)-(2v+a-b-1)+(v+a-1)=b-1=2t .
$$
Their offsets from the first column are $0,a-b,2a$.
The gaps exceed $.02X$ for large $X$. With first endpoint
$e=E+O_c(\log m)$, $1.45X\le E\le1.55X$, the depth $K=e-2v$
belongs to the claimed interval. All columns are between $.84X$
and $.96X$ and hence in the required range.

Write $R(a)$ for the number of successful $v$. Uniformly in $t$,
$$
       \sum_a R(a)\gg X^2/(\ln X)^3,\qquad
       \sum_a R(a)^2\ll X^3/(\ln X)^6.                       \tag{3}
$$
For the first estimate apply [Green and Tao, *Linear equations in
primes*, Corollary 1.7 and (1.8)](https://arxiv.org/pdf/math/0606088#page=10)
to (2). The three gradients are pairwise nonproportional. For the
second use two copies with $v,v'$ independent and $a$ shared.
These six forms have complexity at most two. For any target, put
the other copy of its role alone in one class, and put both
copies of each other role in a class of their own. The target
lies outside the first linear span by the base variables. For
the other two classes restrict to $v=v'$ and use the original
nonproportionality. All values are comparable to $X$ and the
systems have bounded size at scale $X$ in the sense of (1.1)
of the same paper, since $|b|=O(X)$.

In both systems the local factors are $1+O(\ell^{-2})$ uniformly
for primes $\ell>2$, by pairwise independence of the linear parts
modulo $\ell$ and inclusion-exclusion up to pairs. The first
product is bounded below. At 2 take $v$ odd and $a$ even, and at
any odd prime take $a=0$ and $v$ avoiding $0,b/2$. This proves
(3). Discarding values below a sufficiently small constant times
$X/(\ln X)^3$ and applying Cauchy–Schwarz gives $\gg X$ shapes
$a$ with at least that many prime translations.

## 2. Imposing the three labels

For all but $o(X)$ shapes in the entire interval there are at least
$$
                   X\,2^{-3m^2/2-O_c(m\log m)}
$$
choices of $e$ as above with
$$
   A_m(e)=2^{m-1},\qquad A_m(e+a-b)=A_m(e+2a)=0\pmod{2^m}.    \tag{4}
$$
Here are the details of the reduction to the
[averaging proof, Sections 1–4](large-sieve.md#1-the-shapes-and-the-crt).
Use its $B=3$, $s=1$ construction, with the three blocks based
at $0,a-b,2a$. The middle block is single, so each block has
cost $m^2/2+O_c(m\log m)$. Only the block at zero needs a unit
class in the distinguished progression. For a request at relative
shift $h$ with assigned odd prime $P$ in the other blocks, the
congruence for $E$ is respectively
$$
            E\equiv b-h-a\pmod P,\qquad E\equiv-h-2a\pmod P.
$$
Thus the two slopes in (3) there are still $-1,-2$. The constant
term changes only a phase of modulus one in (6) there. The
freezing, spacing and multiplicity estimates depend only on the
slopes and prime assignments. The shape interval has length
comparable to $X$, as required in (8) there. At fixed $E$ the
last two blocks still prescribe a single class of $a$ modulo
$Q_1Q_2<X$, so the bound on losses at exceptional centers in
Section 4 applies unchanged. The final shift from $E$ to $e$
selects one surviving term in the first label. All requests
are at positive integers $O(X)$, uniformly in $b$, so the same
multiplicity bound yields (4).

Intersect with the $\gg X$ good shapes of Section 1. Each triple
recovers $e$ and $a$ from the two outer endpoints. Each prime
translation gives a different $K$ and the same labels (4), proving
(1).
