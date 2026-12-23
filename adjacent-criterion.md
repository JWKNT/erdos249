# An exact test on adjacent positions

Write $S=\sum_{n\ge1}\varphi(n)2^{-n}$,
$a_n=\varphi(n)/2$, $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and
$A_m(n)=\sum_{i=0}^{m-1}2^i a_{n-i}\bmod 2^m$. Put $A_0=0$.
We seek coprime positive $v,w$ at a common depth with
$$
 v A_m(n)-w A_m(n-1)\equiv 2^{m-1}\pmod{2^m},
 \qquad D=v s_n-w s_{n-1}.                                      \tag{1}
$$

**Adjacent criterion.** For any fixed $b>0$, irrationality is
equivalent to the existence of arbitrarily large $n$ satisfying
(1) with odd current pairing and
$$
 m\le \lceil\log_2 n\rceil+10,\qquad
 \max(v,w)\ll n(\ln n)^b,\qquad |D|\le(\ln n)^{-b}.
$$
We can also take $m\le\lceil\log_2 n\rceil$ at a larger absolute
constant in the height. Section 3 allows a further trade.

**Sublinear height.** For $0<\alpha<1$, an equivalent test uses
$h=\lfloor c_\alpha\sqrt{\ln\ln n}\rfloor$ and
$$
 h<m\le\lceil\log_2 n\rceil+(\ln n)^\alpha,\qquad
 \max(v,w)\ll n2^{-h/2},\qquad |D|\le 2^{h/2}.                   \tag{2}
$$
We can replace $\sqrt{\ln\ln n}$ and $(\ln n)^\alpha$ by
$\sqrt{\ln n}$ and $n^\alpha$, respectively.
These give $|D|/2^m\le 2^{-1-h/2}$. They remove the gap allowance
in the [height and precision tests](height-precision.md), at
the cost of giving up a prescribed prime **endpoint**.

## 1. A common depth and a single real phase

There are $\gg n/\ln n$ suitable integer depths
$0.38n\le K\le0.40n$. Write $r=n-K$, so $r,r-1$ are both in
$[K+3,2K+2]$. For $v$ odd take $r$ prime $11\bmod 20$.
Then $a_r$ is odd and $a_{r-1}$ even since $5\mid r-1$.
Otherwise $w$ is odd. Take $r-1$ prime $3\bmod4$, so $4\mid r$
and $a_r$ is even for large $r$. Both counts follow from the prime
number theorem in fixed progressions. Thus $v a_r-w a_{r-1}$
is odd. For $m\le K$ the depth-$K$ weighted columns at $r,r-1$
reduce to the two labels in (1).

Set $x=s_{n-1}$, $a=a_n$, $u=2v-w$ and $C=A_M(n-1)$.
The adjacent recurrences give
$$
 D=ux-va,\qquad
 v A_M(n)-w A_M(n-1)\equiv uC+va\pmod{2^M}.                    \tag{3}
$$
For $d=n-M-2\ge1$ summing the series through $n-1$ gives
$$
           C+x\equiv 2^{d+M}S\pmod{2^M}.                       \tag{4}
$$
Here and below a real congruence means an integer multiple of
the stated modulus. The half-integral initial terms make no
difference since $d\ge1$. If the label in (3) vanishes, then
$$
                    \|u2^d S\|\le |D|/2^M,                    \tag{5}
$$
where $\|\cdot\|$ is distance to the nearest integer. If it does
not vanish, the first nonzero bit gives (1) at some $m\le M$.
In the other direction, if $S$ has reduced denominator $2^e q$
with $q$ odd and $n-m-2\ge\max(1,e)$, (1) implies
$$
                      qD\equiv 2^{m-1}\pmod{2^m}.              \tag{6}
$$
In particular $|D|/2^m\ge1/(2q)$, proving necessity of
irrationality in both tests.

## 2. Simultaneous success on an interval

Let $Q_d$ be positive integers with $Q_{d+1}\le4Q_d$ and
$Q_d\le4Q_{d+1}$ eventually. For irrational $S$ there are
arbitrarily large $d$ such that
$$
          \min_{1\le u\le Q_d}\|u2^d S\|\ge 1/(16Q_d).          \tag{7}
$$
Indeed, otherwise choose $u_d,p_d$ giving a strict violation
for every large $d$. The integer
$2p_du_{d+1}-p_{d+1}u_d$ has magnitude less than
$(2Q_{d+1}/Q_d+Q_d/Q_{d+1})/16<1$. Hence the rational numbers
$p_d/(2^d u_d)$ eventually coincide and their limit is $S$.

Take $0<E_d\le d^{1/3}$ with $E_{d+1}/E_d\in[1/3,3]$ eventually.
Use $Q_d=\lceil 4d/E_d\rceil$ in (7). At **every** such good $d$,
for **every**
$$
            d+\lceil\log_2 d\rceil+10\le n\le 3d/2
$$
put $M=n-d-2$. Dirichlet approximation to
$\min(x,a)/\max(x,a)$ gives a primitive pair $1\le u,v\le Q_d$
with $|ux-va|\le 2d/Q_d\le E_d$. Indeed the larger of $x,a$
is at most $2d$, and each of $x,a,s_n$ is $\gg\sqrt d$ by
$\varphi(k)\ge\sqrt{k/2}$ from the prime-power formula.
So neither coefficient can vanish and $2v-u>0$ since
$2x-a=s_n$. Removing a common factor can only decrease the error.
With $w=2v-u$ the height is at most $2Q_d$ and the pair is
coprime. Also $M\le K$. The label cannot vanish since
$2^M\ge256d>16Q_d E_d$, contradicting (5) and (7) if it did.
This works for every such approximant. If both labels vanish
through bit $h$, the first nonzero bit necessarily gives $m>h$.

Take $E_d=(\ln(2d))^{-b}$ at the left endpoint to get the first
criterion. For (2) take $H=\lfloor c_\alpha\sqrt{\ln\ln d}\rfloor$
and $E_d=2^{H/2}$. As in the
[prime progression construction](height-precision.md#3-producing-the-indices-by-multiplicativity),
choose distinct primes $r_i\equiv1\bmod 2^{H+2}$ of size at
most $2^{4(H+2)}$ for $0\le i\le H+1$. Require $n\equiv i\bmod r_i$.
Then $2^{H+1}\mid a_{n-i}$ at all those shifts, so both labels
vanish through $H+1$. The first such $n$ in the interval is
within $2^{4(H+2)^2}$ of its left endpoint. Take $c_\alpha$
small enough that this is $o((\ln d)^\alpha)$. Now $h$ is
$H$ or $H+1$, proving (2). The same argument with
$H=\lfloor c_\alpha\sqrt{\ln d}\rfloor$ gives the other bound.

## 3. Fewer bits at greater height

For fixed $b>0$ and $0\le\gamma\le1$, an equivalent test keeps
$|D|\le(\ln n)^{-b}$ and allows
$$
 m\le\left\lceil\log_2\frac{n}{(\ln n)^\gamma}\right\rceil,
 \qquad \max(v,w)\ll n(\ln n)^b\exp(O((\ln n)^\gamma)).
$$
In particular $\gamma=0$ removes the ten extra bits, and
$\gamma=1$ costs polynomial height. The issue in reducing $M$
is that the two labels may both be zero. Multiples of an odd
prime power avoid this.

Use (7) with $E=E_d=(\ln(2d))^{-b}$ and $Q=Q_d=\lceil4d/E\rceil$.
Take $G=(\ln(2d))^\gamma$, $M=\lceil\log_2(d/G)\rceil-1$ and
let $J$ be the smallest power of three at least $9G$.
Choose the last multiple $n$ of $J$ at or before $d+M+2$.
Then $d'=n-M-2=d-j$ for some $0\le j<J$.
Since $J/3$ divides $a_n$, the odd part of $a_n$ is at least
$3G$, and $2^M\nmid a_n$ since $2^M\ge d/(2G)$ and $a_n\le d$.
Since $d/2\le n\le 2d$, the precision cap holds.

Apply Dirichlet as in Section 2 at
$T=\lceil128Q G2^J\rceil$ in place of $Q$. Thus
$1\le u,v\le T$, $\gcd(u,v)=1$ and $|D|\le2d/T$.
If $u\le Q$ and the label vanishes, (5) at $d'$ gives
$$
             \|u2^d S\|\le 2^j\frac{2d}{T2^M}<1/(16Q),
$$
which is impossible. If $u>Q$, choose $u',v'$ with
$uv'-u'v=1$ and $|u'|\le u/2$ by Bézout. Then
$|v'|\le v/2+1/u\le T$ and
$$
                 |u'x-v'a|\le |D|/2+a/u\le E.
$$
Since $x,a,s_n\gg\sqrt d$, after a simultaneous sign change
both $u',v'$ and $w'=2v'-u'$ are positive. The two labels
$uC+va$ and $u'C+v'a$ cannot both vanish modulo $2^M$,
as the determinant is a unit and $2^M\nmid a$.
Either gives (1) when nonzero. This proves the assertion.
